#pragma once
#include "amplitude.hpp"

/* The forest: Network's equations (amplitude.hpp, unchanged) with a sign per
   triplet. A triplet resonates when its three signed omegas sum to ~0, so its
   highest-|w| mode carries the sign opposite to the other two; in a forest one
   mode needs -|w| in some triplets and +|w| in others. Each mode x enters
   twice, x at w_x and -x at -w_x, with q_{-x} = conj(q_x) (the same real
   oscillation; Schenk et al. 2002) and g_{-x} = 0, and each triplet takes the
   copies its signs need. Network's dA_dt on the 2n copies gives (dA/dt)_x and
   (dA/dt)_{-x}, and

       dA_x/dt = (dA/dt)_x + conj((dA/dt)_{-x})

   g_{-x} = 0, so -g_x A_x enters once. Slow amplitudes A only.

   Runaway removal: with e_max > 0, a mode with |A_x|^2 > e_max at an energy
   check is set to 0 and frozen, and the run goes on; no stop on the total. It
   ends at t_end, at max_seconds, or once every driven mode is removed. */

namespace amp {

struct Removal { double t; int mode; double e; };

struct ForestSolution : Solution {
    std::vector<Removal> removed;
    bool no_driven = false;                      // stopped: every driven mode removed
};

class Forest {
public:
    explicit Forest (const Network& net);

    int size () const { return net_.size(); }
    const std::vector<Mode>& modes () const { return net_.modes(); }
    const std::vector<Triplet>& triplets () const { return net_.triplets(); }
    double detuning (size_t j) const;            // triplet j, with its signs

    State dA_dt (double t, const State& A) const;
    void dA_dt (double t, const State& A, State& out) const;

    eig::ArrayXd energy (const State& y) const { return net_.energy(y); }
    State to_q (double t, const State& A) const { return net_.to_q(t, A); }

    ForestSolution integrate (State y0, double t_end, Options opt = Options{}) const;

private:
    Network net_, ext_;                          // ext_: the 2n copies, x then -x
    mutable State A2_, D2_;                      // scratch, so the rhs never allocates
    eig::ArrayXd omega_, gamma_;
    std::vector<double> delta_;                  // one per triplet, with its signs
};

}  // namespace amp
