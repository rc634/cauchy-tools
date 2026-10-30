#pragma once
#include "Surface.hpp"

class Spacetime;

class AHFChase : public Surface {
public:
    AHFChase(int npoints);

    void chase();
    void mutate();

    // a pass is converged once |res| drops below this
    double m_tol = 1e-10;

    // give up on a pass after this many iterations and carry on regardless
    int m_max_iters = 2000001;

    // how many times to double the resolution, each followed by another
    // relaxation. 0 means a single pass at the starting resolution
    int m_mutations = 1;

    // progress print interval, in iterations
    int m_print_every = 50000;

    // a surface that shrinks below m_r_min has collapsed to a point, and one
    // that grows past m_r_max has run away. either way there is no horizon to
    // find, and res goes to zero as the surface degenerates, which would
    // otherwise read as a false convergence. both are far outside anything the
    // grid could resolve, so neither can reject a real horizon
    double m_r_min = 1e-4;
    double m_r_max = 1000.;

    // set by run() when the surface failed rather than converging
    bool m_no_horizon = false;

    // relax to tolerance, mutate, relax again, m_mutations times over
    void run(const Spacetime& spacetime);

    void hello() const;

private:
    // one relaxation at the current resolution, see PassResult
    PassResult relax_pass(const Spacetime& spacetime, int pass);
};
