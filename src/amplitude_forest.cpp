#include "amplitude_forest.hpp"

#include <cvode/cvode.h>
#include <nvector/nvector_openmp.h>
#include <nvector/nvector_serial.h>
#include <sunnonlinsol/sunnonlinsol_fixedpoint.h>

#ifdef _OPENMP
#include <omp.h>
#endif

#include <algorithm>
#include <chrono>
#include <cmath>
#include <stdexcept>

namespace amp {

namespace {

// x at w_x, -x at -w_x (g = 0); in each triplet the highest-|w| mode keeps its sign, the other two take the opposite.
Network copies (const Network& net) {
    const int n = net.size();
    const auto& md = net.modes();
    std::vector<Mode> modes = md;
    for (const Mode& x : md) modes.push_back(Mode{"-" + x.name, -x.omega, 0.0});
    std::vector<Triplet> ts;
    for (Triplet tr : net.triplets()) {
        int* s[3] = {&tr.a, &tr.b, &tr.c};
        int top = 0;
        for (int i=1 ; i<3 ; i++) if (std::abs(md[*s[i]].omega) > std::abs(md[*s[top]].omega)) top = i;
        const bool up = md[*s[top]].omega > 0.0;
        for (int i=0 ; i<3 ; i++) if (i != top && (md[*s[i]].omega > 0.0) == up) *s[i] += n;
        ts.push_back(tr);
    }
    return Network(std::move(modes), std::move(ts));
}

}  // namespace

Forest::Forest (const Network& net)
    : net_(net), ext_(copies(net)), A2_(2 * size_t(net.size())), D2_(2 * size_t(net.size())) {
    const int n = size();
    omega_.resize(n);
    gamma_.resize(n);
    for (int i=0 ; i<n ; i++) {
        omega_[i] = modes()[i].omega;
        gamma_[i] = modes()[i].gamma;
    }
    for (const Triplet& tr : ext_.triplets()) delta_.push_back(ext_.detuning(tr));
}

double Forest::detuning (size_t j) const {
    return delta_[j];
}

State Forest::dA_dt (double t, const State& A) const {
    State out(A.size());
    dA_dt(t, A, out);
    return out;
}

void Forest::dA_dt (double t, const State& A, State& out) const {
    const int n = size();
    for (int x=0 ; x<n ; x++) { A2_[x] = A[x]; A2_[n + x] = std::conj(A[x]); }
    ext_.dA_dt(t, A2_, D2_);
    for (int x=0 ; x<n ; x++) out[x] = D2_[x] + std::conj(D2_[n + x]);
}

/* --------------------
    The ODE Integrator
   -------------------- */
namespace {

struct SysParams {
    const Forest* net;
    const Options* opt;
    State y, dydt;                               // scratch, so the rhs never allocates
    long rhs_calls = 0;
};

/* The solvers work with raw doubles, y[2n] = {Re q_0, Im q_0, Re q_1, ...};
   std::complex<double> has exactly that layout, so a cast converts. */
std::complex<double>* as_complex (double* y) {
    return reinterpret_cast<std::complex<double>*>(y);
}

// Threads for SUNDIALS' vector operations: they are a few flops per element,
// so threading only pays once the state is large. Below that the serial vector,
// not OpenMP with one thread: every OpenMP vector operation still opens a
// parallel region, ~1 us each, dozens per CVODE step -- 10x the whole step on
// a small network.
int threads (int n) {
#ifdef _OPENMP
    // ponytail: fixed cut; measure on the cluster once networks reach it
    return n > 5000 ? omp_get_max_threads() : 1;
#else
    (void)n;
    return 1;
#endif
}

// Full right-hand side, dA/dt (or dq/dt), with frozen modes held.
void full_rhs (double t, const double* y, double* dydt, SysParams* p) {
    ++p->rhs_calls;
    const size_t n = p->y.size();
    std::copy_n(reinterpret_cast<const std::complex<double>*>(y), n, p->y.begin());

    p->net->dA_dt(t, p->y, p->dydt);
    for (int i : p->opt->frozen) p->dydt[size_t(i)] = 0.0;

    std::copy_n(p->dydt.begin(), n, as_complex(dydt));
}

// CVODE: the whole right-hand side.
int rhs (sunrealtype t, N_Vector y, N_Vector ydot, void* params) {
    full_rhs(t, N_VGetArrayPointer(y), N_VGetArrayPointer(ydot), static_cast<SysParams*>(params));
    return 0;
}

/* Error weight per mode, not per real component: |A_i| sets the tolerance on
   both Re A_i and Im A_i. Per component, a phase that puts one of them at 0
   asks for atol absolute there, and a real start with Delta != 0 fails its
   first step. */
int ewt (N_Vector y, N_Vector w, void* params) {
    const auto* p = static_cast<SysParams*>(params);
    const double* yd = N_VGetArrayPointer(y);
    double* wd = N_VGetArrayPointer(w);
    for (size_t i = 0; i < p->y.size(); ++i)
        wd[2 * i] = wd[2 * i + 1] = 1.0 / (p->opt->rtol * std::hypot(yd[2 * i], yd[2 * i + 1]) + p->opt->atol);
    return 0;
}

}  // namespace

ForestSolution Forest::integrate (State y0, double t_end, Options opt) const {
    const int n = size();
    if (int(y0.size()) != n)
        throw std::invalid_argument("amp::Forest::integrate: y0 has the wrong length");

    SysParams params{this, &opt, State(size_t(n)), State(size_t(n))};

    // The state vector: 2n doubles (real + imaginary parts).
    SUNContext ctx;
    SUNContext_Create(SUN_COMM_NULL, &ctx);
    N_Vector y = threads(n) > 1 ? N_VNew_OpenMP(2 * n, threads(n), ctx) : N_VNew_Serial(2 * n, ctx);
    double* yd = N_VGetArrayPointer(y);
    std::copy_n(y0.begin(), n, as_complex(yd));

    /* First trial step well inside the fastest rate. Too large a step overflows
       to NaN, every error comparison against NaN is false, and the driver then
       accepts it and runs on to t_end on garbage. q: omega too, else the corrector
       fails ten times at t = 0. */
    double rate = 0.0;
    for (int i=0 ; i<n ; i++) rate = std::max({rate, std::abs(gamma_[i]), opt.slow ? 0.0 : std::abs(omega_[i])});
    for (double d : delta_) rate = std::max(rate, std::abs(d));
    const double h0 = rate > 0.0 ? std::min(t_end / (10.0 * opt.n_out), 0.01 / rate)
                                 : t_end / (10.0 * opt.n_out);

    void* mem = CVodeCreate(CV_ADAMS, ctx);
    CVodeInit(mem, rhs, 0.0, y);
    CVodeSetUserData(mem, &params);
    CVodeWFtolerances(mem, ewt);
    CVodeSetInitStep(mem, h0);
    CVodeSetMaxNumSteps(mem, -1);                // no cap on steps per output interval
    SUNNonlinearSolver NLS = SUNNonlinSol_FixedPoint(y, 0, ctx);
    CVodeSetNonlinearSolver(mem, NLS);

    /* The integration loop: n_out outputs evenly spaced over [0, t_end]. With
       a cap, energy is also checked every e-folding of the fastest driven mode,
       so a runaway stops near the crossing instead of overflowing inside one
       long output interval; the crossing state is then the last output. */
    double grow = 0.0;
    for (int i=0 ; i<n ; i++) grow = std::max(grow, -2.0 * gamma_[i]);
    const double check = opt.e_max > 0.0 && grow > 0.0 ? 1.0 / grow : t_end;
    ForestSolution sol;
    State out(static_cast<size_t>(n));
    double t = 0.0;
    auto energy_now = [&] {
        std::copy_n(as_complex(yd), n, out.begin());
        double e = 0.0;
        for (const auto& z : out) e += std::norm(z);
        return e;
    };
    auto frozen = [&](int i) { return std::find(opt.frozen.begin(), opt.frozen.end(), i) != opt.frozen.end(); };
    auto remove = [&] {                          // past e_max: set to 0, frozen
        bool any = false;
        for (int i=0 ; i<n ; i++)
            if (std::norm(out[i]) > opt.e_max && !frozen(i)) {
                sol.removed.push_back({t, i, std::norm(out[i])});
                as_complex(yd)[i] = 0.0;
                opt.frozen.push_back(i);
                any = true;
            }
        return any;
    };
    auto driven_left = [&] {
        for (int i=0 ; i<n ; i++) if (gamma_[i] < 0.0 && !frozen(i)) return true;
        return false;
    };
    const auto clock0 = std::chrono::steady_clock::now();
    auto out_of_time = [&] {
        return opt.max_seconds > 0.0 && std::chrono::duration<double>(
                   std::chrono::steady_clock::now() - clock0).count() > opt.max_seconds;
    };
    // CVodeReInit zeroes CVODE's counters, so they are added up before each restart.
    auto collect = [&] {
        long v = 0;
        CVodeGetNumSteps(mem, &v);               sol.steps += v;
        CVodeGetNumErrTestFails(mem, &v);        sol.failed_steps += v;
        CVodeGetNumNonlinSolvConvFails(mem, &v); sol.failed_steps += v;
        CVodeGetNumNonlinSolvIters(mem, &v);     sol.nonlin_iters += v;
    };
    /* Restarts keep the solver's t below one output interval: a stage time
       near t ~ 1e12 s is rounded to its ulp, which puts noise ~Delta eps t
       into exp(i Delta t), and the error estimate cannot get below it. The q
       equations carry no explicit t, so from t0 on A_x(t0 + s) = B_x(s)
       exp(i w_x t0), where B obeys the same dA_dt from s = 0 with B(0) = q(t0).
       The solver integrates B; the equations are untouched. */
    double t0 = 0.0, s = 0.0;                    // t = t0 + s, s the solver's t
    bool done = false;
    for (int step=0 ; step<opt.n_out && !done ; step++) {
        const double t_target = t_end * step / (opt.n_out - 1);
        if (s > 0.0) {
            collect();
            if (opt.slow) std::copy_n(to_q(s, State(as_complex(yd), as_complex(yd) + n)).begin(), n, as_complex(yd));
            CVodeReInit(mem, 0.0, y);            // GSL: gsl_odeiv2_driver_reset
            t0 = t;
            s = 0.0;
        }

        // advance from t to t_target, updating t and y in place; flag < 0 is a failure
        int flag = 0;
        double e = energy_now();
        while (t < t_target && flag == 0) {
            const double t_next = std::min(t_target, t + check);
            flag = CVode(mem, t_next - t0, y, &s, CV_NORMAL);
            t = t0 + s;
            e = energy_now();
            if (!std::isfinite(e)) { flag = -1; break; }
            if (opt.e_max > 0.0 && remove()) {
                collect();
                CVodeReInit(mem, s, y);
                e = energy_now();
                if (!driven_left()) { sol.no_driven = done = true; break; }
            }
            if (out_of_time()) { sol.out_of_time = done = true; break; }
        }
        if (flag < 0) { sol.failed = true; break; }
        sol.t.push_back(t);
        sol.y.push_back(opt.slow ? to_q(-t0, out) : out);   // A = B exp(i w t0)
    }

    sol.rhs_calls = params.rhs_calls;
    collect();
    CVodeFree(&mem);
    SUNNonlinSolFree(NLS);
    N_VDestroy(y);
    SUNContext_Free(&ctx);
    return sol;
}


}  // namespace amp
