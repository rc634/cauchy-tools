#include "AHFPollax.hpp"
#include "Spacetime.hpp"
#include "params.hpp"
#include <iostream>
#include <cmath>
#include <vector>

AHFPollax::AHFPollax(int npoints) : Surface(npoints) {}

void AHFPollax::relax() {
    double term1, term2, term3, dfds, R;
    for (int i = 0; i < num_points; ++i) {
        dfds  = d(f, i);
        R     = f[i];
        term1 = (dfds + pow(dfds,3)/R/R) * (cos(sigma[i])/sin(sigma[i]) + 4.*dpsi_dQ[i]/psi[i]);
        term2 = -dfds * dfds * (4.*dpsi_dR[i]/psi[i] + 3./R);
        term3 = -2.*R - 4.*R*R*dpsi_dR[i]/psi[i];
        dfdt[i] = d2(f,i) + term1 + term2 + term3;
    }
    for (int i = 0; i < num_points; ++i)
        f[i] += dfdt[i] * dt;
}

void AHFPollax::refine(const Spacetime& spacetime) {
    int    N_old  = num_points;
    double ds_old = ds;

    Surface::mutate();   // double the resolution, interpolate f, refresh

    refresh(spacetime);  // in case mutate had no spacetime stored yet
    std::cout << " - * - Pollax refine : N " << N_old << " -> " << num_points
              << ",  ds " << ds_old << " -> " << ds << "\n";
}

// one relaxation at the current resolution, stops on tolerance
PassResult AHFPollax::relax_pass(const Spacetime& spacetime, int pass) {
    for (int i = 0; i < m_max_iters; ++i) {
        refresh(spacetime);
        relax();

        // res(), r(), area() and eccentricity() each sweep the whole surface,
        // which costs more than the step itself. only pay for them on a print
        // iteration, so the convergence test lands on the same cadence
        if (i % m_print_every != 0) continue;

        double radius   = r();
        double residual = res();   // signed, so the print says which way it moves

        // collapsed to a point, or run away? either way res is about to go
        // to zero for the wrong reason. nan counts as run away
        if (!std::isfinite(radius) || radius < m_r_min || radius > m_r_max) {
            std::cout << " - * - Pollax pass " << pass
                      << (radius < m_r_min ? " COLLAPSED" : " DIVERGED")
                      << " at iter : " << i
                      << ",  r ~ " << radius << "   no horizon found\n";
            return PassResult::NO_HORIZON;
        }

        // converged?
        if (std::abs(residual) < m_tol) {
            std::cout << " - * - Pollax pass " << pass << " converged at iter : " << i
                      << ",  r ~ "   << radius
                      << ",  A ~ "   << area()
                      << ",  M ~ "   << mass_irr()
                      << ",  e ~ "   << eccentricity()
                      << ",  res ~ " << residual << "\n";
            return PassResult::CONVERGED;
        }

        std::cout << " - * - Pollax pass " << pass << " iter : " << i
                  << ",  r ~ "   << radius
                  << ",  A ~ "   << area()
                  << ",  M ~ "   << mass_irr()
                  << ",  e ~ "   << eccentricity()
                  << ",  res ~ " << residual << "\n";
    }

    // out of iterations but still a well behaved surface. this is not a
    // failure - keep the shape we have and let the solve carry on
    std::cout << " - * - Pollax pass " << pass << " NOT converged in " << m_max_iters
              << " iters,  res ~ " << res() << ",  carrying on regardless\n";
    return PassResult::MAX_ITERS;
}

// relax, double the resolution, relax again, and so on
void AHFPollax::run(const Spacetime& spacetime) {
    m_no_horizon = false;

    for (int pass = 0; pass <= m_refinements; ++pass) {
        if (pass > 0) refine(spacetime);

        // only a collapsed or runaway surface means there is no horizon to
        // find - zero it so the state printout and the saved file read as
        // zeros. merely running out of iterations leaves a usable shape, so
        // that case falls through and the next pass proceeds as normal
        if (relax_pass(spacetime, pass) == PassResult::NO_HORIZON) {
            m_no_horizon = true;
            nullify();
            std::cout << " - * - Pollax giving up, no usable horizon\n";
            return;
        }
    }
}

void AHFPollax::hello() const {
    std::cout << "Hello from AHFPollax!\n"
              << " - Number of horizon points = " << num_points << "\n";
}
