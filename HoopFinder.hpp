#pragma once
#include <string>
#include "Surface.hpp"

class Spacetime;

// owns three surfaces f(sigma), one per hoop type:
//  - equatorial surface   : azimuthal hoops, circles of constant sigma, circular by axisymmetry
//  - meridional surface   : closed curve through both poles, f(sigma) itself, generally non-spherical
//  - frankenstein surface : the meridional hoop again, but forbidden from entering the
//                           matter ellipse, so it actually encircles the matter. part
//                           relaxed geodesic, part stitched onto the a,b ellipse, hence
//                           the name
class HoopFinder {
public:
    HoopFinder(int npoints, const Spacetime& spacetime);

    Surface m_equatorial;
    Surface m_meridional;
    Surface m_frankenstein;

    // the matter surface: the a,b ellipse itself, hugging the perimeter of the
    // matter. never relaxed - initialize() builds it straight from m_a and m_b
    // and refresh() samples psi and W onto it, so its circumferences, curvatures
    // and enclosed-mass integrals are all proper quantities of the matter rim.
    // built at 8x the hoop resolution because that rim (curvature radius a^2/b)
    // is much sharper than the hoops
    Surface m_matter;

    void announce(const std::string& label) const;
    void hello() const;

    // define the inner allowed ellipse
    double m_a = 4.0; // polar half height
    double m_b = 0.5; // equatorial radius

    // coordinate spherical radius of the ellipse at angle theta from the z-axis
    double ellipse_radius(double theta) const;

    // a hoop is converged once its error drops below this
    double m_tol = 1e-10;

    // give up if a hoop radius collapses below this, and keep the last good surface
    double m_r_min = 1e-8;

    // largest |dr/dt| on the meridional surface, zero on a closed geodesic
    double meridional_hoop_error() const;

    // same for the frankenstein hoop, but points pinned to the ellipse are skipped:
    // they sit on the obstacle and keep a nonzero residual by construction
    double frankenstein_hoop_error() const;

    // geodesic condition for the equatorial hoop, zero on a closed geodesic
    //   (dpsi/dR)/psi + 1/(2R), evaluated at the equator of m_equatorial
    double equatorial_hoop_error() const;

    // starting coordinate radius for both hoops
    double m_r0 = 5.;

    // put both surfaces on a sphere of radius m_r0, call before run()
    void initialize();

    // search for the circular equatorial geodesic
    void find_equatorial_geodesic();

    // relax the meridional surface towards a closed geodesic, from wherever it is now
    void find_polar_geodesic();
    void relax_meridional();

    // same, with the curve projected back out onto the matter ellipse each sweep
    void find_frankenstein_geodesic();
    void relax_frankenstein();

    // coordinate radius extrapolated onto the axis / the equator
    double f_pole(const Surface& S) const;
    double f_equator(const Surface& S) const;

    // print hoop-specific info, styled like Surface::cout_state
    void cout_hoop_info();

    // the hoop conjecture ratios C / (4 pi M), styled the same way. the horizon
    // rows need whichever finder actually ran, so it is passed in; everything
    // else comes from this object
    void cout_hoop_conjecture(Surface& horizon);

    // write the meridional hoop out, like Surface::save does for horizons
    std::string save_path = "data";
    void save(const std::string& filename);

    // the smallest hoop around a found horizon through the equator, topping out at n latitudes
    // from 0 (the equator) to pi/2 (the pole), over 4 pi M_H. writes inclined_hoops.dat, see the .cpp,
    // and returns the largest of them: Rt in the worst direction
    double inclined_hoops(Surface& horizon, int n = 32);
    double m_Rt_girth = 0.;   // widest parallel over 4 pi M_H, set by inclined_hoops

    // main run func
    void run();

private:

    const Spacetime* m_st = nullptr;   // set by the constructor, never null
};
