/* Checks amplitude_forest against Network and the physics of a sign per triplet.

   ./compile.sh test_forest && build/test_forest   */
#include "amplitude_forest.hpp"

#include <cassert>
#include <cmath>
#include <cstdio>

using amp::State;

static void close (double a, double b, double tol, const char* what) {
    if (std::abs(a - b) > tol * (1.0 + std::abs(b))) {
        std::fprintf(stderr, "FAIL %s: %.17g != %.17g\n", what, a, b);
        assert(false);
    }
}

static void same_state (const State& a, const State& b, const char* what) {   // relative to the largest |b_i|
    assert(a.size() == b.size());
    double big = 0.0;
    for (const auto& z : b) big = std::max(big, std::abs(z));
    for (size_t i=0 ; i<a.size() ; i++)
        if (std::abs(a[i] - b[i]) > 1e-12 * big) {
            std::fprintf(stderr, "FAIL %s: mode %zu, |difference| %.3g of %.3g\n", what, i, std::abs(a[i] - b[i]), big);
            assert(false);
        }
}

int main () {
    const State y = {{1.0e-6, -3.0e-7}, {2.0e-7, 5.0e-8}, {-4.0e-7, 1.5e-7}};
    const double W[3] = {2.0e-3, 1.1e-3, 0.9e-3}, G[3] = {-4e-9, 3e-9, 5e-9};
    const double KAPPA = 417.3, T = 1234.5;

    /* --- signs by generation already right: the forest is Network, damping once --- */
    {
        const amp::Network n({{"a", -2.0e-3, -4e-9}, {"b", 1.1e-3, 3e-9}, {"c", 0.9e-3, 5e-9}, {"d", 1.0e-3, 2e-9}},
                             {{0, 1, 2, KAPPA}, {0, 3, 3, 0.5 * KAPPA}});
        const amp::Forest f(n);
        const State y4 = {y[0], y[1], y[2], {2e-7, 3e-7}};
        same_state(f.dA_dt(T, y4), n.dA_dt(T, y4), "forest = network, two generations");
        close(f.detuning(0), n.detuning(n.triplets()[0]), 1e-14, "detuning");
    }

    /* --- all three at +w: the forest flips b and c, the conjugate of the (-, +, +) triplet --- */
    {
        const amp::Forest f(amp::three_mode({W[0], W[1], W[2]}, {G[0], G[1], G[2]}, KAPPA));
        const amp::Network g = amp::three_mode({-W[0], W[1], W[2]}, {G[0], G[1], G[2]}, KAPPA);
        const State dg = g.dA_dt(T, y);
        same_state(f.dA_dt(T, {std::conj(y[0]), y[1], y[2]}), {std::conj(dg[0]), dg[1], dg[2]}, "flipped triplet");
        close(f.detuning(0), W[0] - W[1] - W[2], 1e-14, "detuning, signs per triplet");
    }

    /* --- integrate matches Network::integrate where no sign changes and nothing is removed --- */
    {
        const amp::Network n = amp::three_mode({-W[0], W[1], W[2]}, {G[0], G[1], G[2]}, KAPPA);
        amp::Options o;
        o.n_out = 50;
        o.rtol = 1e-10;
        const auto a = n.integrate({1e-5, 1e-7, 1e-7}, 2e8, o);
        const auto b = amp::Forest(n).integrate({1e-5, 1e-7, 1e-7}, 2e8, o);
        assert(a.t.size() == b.t.size());
        for (size_t j=0 ; j<a.t.size() ; j++)
            for (int i=0 ; i<3 ; i++) close(std::norm(b.y[j][i]) / std::norm(a.y[j][i]), 1.0, 1e-6, "integrate");
    }

    /* --- one generation: a damped d1 (+w) held above threshold feeds d3, d4 (+w), which grow --- */
    {
        const amp::Forest f(amp::Network({{"d1", 1.2e-3, 1e-9}, {"d3", 0.7e-3, 1e-9}, {"d4", 0.5e-3, 1e-9}},
                                         {{0, 1, 2, KAPPA}}));
        amp::Options o;
        o.n_out = 2;
        o.frozen = {0};
        const eig::ArrayXd E = f.energy(f.integrate({1e-6, 1e-12, 1e-12}, 2e7, o).y.back());
        assert(E[1] > 1e6 * 1e-24 && E[2] > 1e6 * 1e-24);
    }

    /* --- removal: a parent past e_max is set to 0 and stays there while the run goes on;
       with no driven mode left the run stops --- */
    {
        const amp::Forest f(amp::Network({{"a", -W[0], -1e-6}, {"b", W[1], 1e-9}, {"c", W[2], 1e-9},
                                          {"d", -W[0], -1e-9}}, {{0, 1, 2, KAPPA}}));
        amp::Options o;
        o.e_max = 1e-8;
        auto sol = f.integrate({1e-5, 1e-6, 1e-6, 1e-6}, 1e8, o);
        assert(!sol.no_driven && sol.removed.size() == 1 && sol.removed[0].mode == 0 && sol.removed[0].e > 1e-8);
        assert(sol.t.back() == 1e8 && sol.y.back()[0] == 0.0 && sol.y.back()[1] != 0.0);
        sol = amp::Forest(amp::three_mode({-W[0], W[1], W[2]}, {-1e-6, 1e-9, 1e-9}, KAPPA))
                  .integrate({1e-5, 1e-6, 1e-6}, 1e8, o);
        assert(sol.no_driven && sol.t.back() < 1e8);
    }

    std::printf("forest: all checks passed\n");
    return 0;
}
