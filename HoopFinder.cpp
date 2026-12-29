#include "HoopFinder.hpp"
#include "Spacetime.hpp"
#include "params.hpp"
#include <iostream>
#include <iomanip>
#include <cmath>
#include <algorithm>
#include <fstream>

HoopFinder::HoopFinder(int npoints, const Spacetime& spacetime)
    : m_equatorial(npoints), m_meridional(npoints), m_frankenstein(npoints),
      m_matter(8 * npoints), m_st(&spacetime) {}

void HoopFinder::announce(const std::string& label) const {
    m_equatorial.announce(label);
}

// x^2/b^2 + y^2/a^2 = 1 with x = R sin(theta), y = R cos(theta)
// R(theta) = ab / sqrt(a^2 sin^2 + b^2 cos^2), matches Surface::initialize(a, b)
double HoopFinder::ellipse_radius(double theta) const {
    double s = sin(theta);
    double c = cos(theta);
    return m_a * m_b / sqrt(m_a*m_a*s*s + m_b*m_b*c*c);
}

// vanishes when the azimuthal hoop 2 pi psi^2 R is stationary in R,
// i.e. when the circle of constant R is a closed geodesic
// needs m_equatorial refreshed first (psi and dpsi_dR are sampled there)
double HoopFinder::equatorial_hoop_error() const {
    int i = m_equatorial.num_points - 1;   // equator
    return 2.* m_equatorial.f[i] * m_equatorial.dpsi_dR[i] / m_equatorial.psi[i] + 1;
}

// max norm rather than Surface::res, whose signed mean can cancel to zero
// on a curve that is still moving
double HoopFinder::meridional_hoop_error() const {
    double e = 0.;
    for (int i = 0; i < m_meridional.num_points; ++i)
        e = std::max(e, std::abs(m_meridional.dfdt[i]));
    return e;
}

// max norm as above, but skipping points held on the ellipse: those are pinned
// by the obstacle and keep a nonzero residual however well converged the curve is
double HoopFinder::frankenstein_hoop_error() const {
    double e = 0.;
    for (int i = 0; i < m_frankenstein.num_points; ++i) {
        double bound = ellipse_radius(m_frankenstein.sigma[i]);
        if (m_frankenstein.f[i] <= bound) continue;   // sitting on the obstacle
        e = std::max(e, std::abs(m_frankenstein.dfdt[i]));
    }
    return e;
}

// put all three surfaces on a sphere of radius m_r0
// call once before run(), which then only relaxes and mutates
void HoopFinder::initialize() {
    m_equatorial.initialize(m_r0);
    m_equatorial.refresh(*m_st);

    m_meridional.initialize(m_r0);
    m_meridional.refresh(*m_st);

    m_frankenstein.initialize(m_r0);
    m_frankenstein.refresh(*m_st);

    // matter ellipse, a = polar half height, b = equatorial radius
    // set here rather than in the constructor so it picks up any change to m_a, m_b
    m_matter.initialize(m_a, m_b);
    m_matter.refresh(*m_st);
}

// search for the circular equatorial geodesic, from wherever the surface is now
void HoopFinder::find_equatorial_geodesic() {

    // local vars
    double dr = 0.5;
    int    ihoops = 1000000;
    double r_old = m_equatorial.f[m_equatorial.num_points - 1];
    double new_hoop = m_equatorial.equatorial_circumference();
    double modifier = 1.;

    // loop hoops 
    for (int i = 0; i < ihoops; i++)
    {
        // new radius attempt
        // modifier * |modifier| keeps the quadratic size but retains the sign:
        // the residual is positive outside the geodesic and negative inside,
        // so squaring it outright would only ever step inwards
        //
        // the step is a fixed dr, NOT i * dr: scaling it by the loop counter
        // makes every step bigger than the last, which took 16 iterations to
        // overshoot the origin and land on a negative radius
        double r = r_old - dr * modifier * std::abs(modifier);

        // collapsing onto the origin means there is no circular geodesic to find
        // here. bail out before applying r, so the surface keeps its last good radius
        if (r < m_r_min) {
            std::cout << " - * - Equat hoop ABORTED at iter : " << i
                      << ",  radius collapsed to "  << r
                      << ",  keeping r ~ " << r_old << "\n";
            m_equatorial.initialize(r_old);
            m_equatorial.refresh(*m_st);
            break;
        }

        // rest surf
        m_equatorial.initialize(r);
        m_equatorial.refresh(*m_st);
        new_hoop = m_equatorial.equatorial_circumference();
        modifier = equatorial_hoop_error();
        // print 

        if (i % 20000 == 0) {
            std::cout << " - * - Equat hoop relax iter : " << i
                      << ",  r ~ "    << r
                      << ",  hoop ~ " << new_hoop
                      << ",  err ~ "  << equatorial_hoop_error() << "\n";
        }

        // converged?
        if (std::abs(equatorial_hoop_error()) < m_tol) {
            std::cout << " - * - Equat hoop converged at iter : " << i
                      << ",  r ~ "    << r
                      << ",  hoop ~ " << new_hoop
                      << ",  err ~ "  << equatorial_hoop_error() << "\n";
            break;
        }

        // new hoop
        r_old = r;

        // out of iterations?
        if (i == ihoops - 1)
            std::cout << " - * - Equat hoop NOT converged in " << ihoops
                      << " iters,  err ~ " << equatorial_hoop_error() << "\n";
    }

}

// search for the non=circular polar geodesic, from wherever the surface is now
//
// the meridional hoop is not circular, so it needs the geodesic equation itself.
// writing the curve as R(theta) with v = dR/dtheta, and eliminating the affine
// parameter, the system is
//
//   dR/dtheta = v
//
//   dv/dtheta = v [ v^2 Gam^th_rr + 2 v Gam^th_rth + Gam^th_thth ]
//                 - [ v^2 Gam^r_rr  + 2 v Gam^r_rth  + Gam^r_thth  ]
//
// Gam are the Christoffels of the meridional 2-metric psi^4 (dR^2 + R^2 dtheta^2)
void HoopFinder::find_polar_geodesic() {

    // local vars
    int    iters = 1000001;

    // loop relaxation
    for (int i = 0; i < iters; i++)
    {
        m_meridional.refresh(*m_st);
        relax_meridional();

        // converged?
        if (meridional_hoop_error() < m_tol) {
            std::cout << " - * - Polar hoop converged at iter : " << i
                      << ",  r ~ "    << m_meridional.f[0]
                      << ",  hoop ~ " << m_meridional.polar_circumference()
                      << ",  err ~ "  << meridional_hoop_error() << "\n";
            break;
        }

        if (i % 100000 == 0) {
            std::cout << " - * - Polar hoop relax iter : " << i
                      << ",  r ~ "    << m_meridional.f[0]
                      << ",  hoop ~ " << m_meridional.polar_circumference()
                      << ",  err ~ "  << meridional_hoop_error() << "\n";
        }

        // out of iterations?
        if (i == iters - 1)
            std::cout << " - * - Polar hoop NOT converged in " << iters
                      << " iters,  err ~ " << meridional_hoop_error() << "\n";
    }
}

// one relaxation sweep, dr/dt = r'' - geom, with v = dr/dtheta and q = v/r
//   geom = r (1 + 2q^2) + 2 (1 + q^2) (r^2 dpsi/dR - v dpsi/dtheta) / psi
// dpsi_dQ is the coordinate derivative dpsi/dtheta at fixed R, hence r^2 (not r)
// on the radial term. flat space leaves r'' = r + 2v^2/r, a straight line in
// polar form, and a constant-r curve leaves r (1 + 2 r dpsi/dR / psi), the same
// condition as equatorial_hoop_error.
// the even-reflection stencils in d and d2 give r' = 0 at the axis and at the equator
void HoopFinder::relax_meridional() {
    Surface& S = m_meridional;

    for (int i = 0; i < S.num_points; ++i) {
        double r = S.f[i];
        double v = S.d(S.f, i);
        double q = v / r;
        double geom = r * (1. + 2.*q*q)
                    + 2. * (1. + q*q) * (r*r * S.dpsi_dR[i] - v * S.dpsi_dQ[i]) / S.psi[i];
        S.dfdt[i] = S.d2(S.f, i) - geom;
    }

    for (int i = 0; i < S.num_points; ++i)
        S.f[i] += 0.25 * S.ds * S.ds * S.dfdt[i];
}

// the same search, but the curve may not enter the matter ellipse
// this is an obstacle problem: the minimiser is a geodesic wherever it is free
// of the obstacle, and follows the ellipse wherever the free geodesic would cut
// inside. the projection below is what pins it there.
void HoopFinder::find_frankenstein_geodesic() {

    // local vars
    int    iters = 200001;

    // loop relaxation
    for (int i = 0; i < iters; i++)
    {
        m_frankenstein.refresh(*m_st);
        relax_frankenstein();

        // converged?
        if (frankenstein_hoop_error() < m_tol) {
            std::cout << " - * - Frankenstein hoop converged at iter : " << i
                      << ",  r ~ "    << m_frankenstein.f[0]
                      << ",  hoop ~ " << m_frankenstein.polar_circumference()
                      << ",  err ~ "  << frankenstein_hoop_error() << "\n";
            break;
        }

        if (i % 100000 == 0) {
            std::cout << " - * - Frankenstein hoop relax iter : " << i
                      << ",  r ~ "    << m_frankenstein.f[0]
                      << ",  hoop ~ " << m_frankenstein.polar_circumference()
                      << ",  err ~ "  << frankenstein_hoop_error() << "\n";
        }

        // out of iterations?
        if (i == iters - 1)
            std::cout << " - * - Frankenstein hoop NOT converged in " << iters
                      << " iters,  err ~ " << frankenstein_hoop_error() << "\n";
    }
}

// as relax_meridional, plus a projection step: any point that has been pushed
// inside the matter ellipse is put back onto it
void HoopFinder::relax_frankenstein() {
    Surface& S = m_frankenstein;

    for (int i = 0; i < S.num_points; ++i) {
        double r = S.f[i];
        double v = S.d(S.f, i);
        double q = v / r;
        double geom = r * (1. + 2.*q*q)
                    + 2. * (1. + q*q) * (r*r * S.dpsi_dR[i] - v * S.dpsi_dQ[i]) / S.psi[i];
        S.dfdt[i] = S.d2(S.f, i) - geom;
    }

    for (int i = 0; i < S.num_points; ++i) {
        S.f[i] += 0.25 * S.ds * S.ds * S.dfdt[i];
        S.f[i] = std::max(S.f[i], ellipse_radius(S.sigma[i]));   // obstacle
    }
}

// the grid is cell-centred, so f[0] sits at ds/2 and f[N-1] at pi/2 - ds/2,
// neither on the axis nor on the equator. r'=0 holds at both ends, so f is even
// there and (9 f_near - f_next)/8 extrapolates onto them with O(ds^4) error
double HoopFinder::f_pole(const Surface& S) const {
    if (S.num_points < 2) return S.f[0];
    return (9. * S.f[0] - S.f[1]) / 8.;
}

double HoopFinder::f_equator(const Surface& S) const {
    int i1 = S.num_points - 1;
    if (i1 < 1) return S.f[i1];
    return (9. * S.f[i1] - S.f[i1 - 1]) / 8.;
}

void HoopFinder::cout_hoop_info() {
    // the azimuthal circle encircles the matter if it clears the ellipse equator
    double r_az = f_equator(m_equatorial);

    std::cout << "\n* =========== Azimuthal Hoop ========== *\n";
    std::cout << "| Hoop length        = " << m_equatorial.equatorial_circumference() << "\n";
    std::cout << "| Hoop radius        = " << r_az << "\n";
    std::cout << "| Enclosing          = " << (r_az >= m_b ? "yes" : "no") << "\n";
    std::cout << "|\n* ========== Meridional Hoop ========== *\n";
    std::cout << "| Hoop length        = " << m_meridional.polar_circumference() << "\n";
    std::cout << "| Radius pole        = " << f_pole(m_meridional) << "\n";
    std::cout << "| Radius equator     = " << f_equator(m_meridional) << "\n";
    std::cout << "|\n* ========= Frankenstein Hoop ========= *\n";
    std::cout << "| Hoop length        = " << m_frankenstein.polar_circumference() << "\n";
    std::cout << "| Radius pole        = " << f_pole(m_frankenstein) << "\n";
    std::cout << "| Radius equator     = " << f_equator(m_frankenstein) << "\n";
    std::cout << "|\n* =========== Matter Surface ========== *\n";
    std::cout << "| Ellipse a (polar)  = " << m_a << "\n";
    std::cout << "| Ellipse b (equat)  = " << m_b << "\n";
    // sigma runs from the axis to the equator, so f must come back as a at the
    // pole and b at the equator. if these two read swapped the ellipse was
    // built inside out and every matter quantity below is on the wrong axis
    std::cout << "| f at pole          = " << f_pole(m_matter)    << "   (= a)\n";
    std::cout << "| f at equator       = " << f_equator(m_matter) << "   (= b)\n";
    std::cout << "* ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ *\n";

    // the full surface breakdown for the matter rim - the same block the
    // horizon finders print for theirs. the circumferences printed above are
    // in here too, alongside the curvatures and the enclosed-mass integrals
    m_matter.cout_state();
}

// the hoop conjecture in its own dimensionless form: a horizon is expected
// wherever a mass M is squeezed inside a region whose circumference in EVERY
// direction obeys C <= 4 pi M. so each ratio below at or under 1 is consistent
// with the conjecture, and a configuration clearing 1 in every direction while
// still holding a horizon would be the counterexample.
//
// two masses are in play, and which one belongs with which hoop is the whole
// point of the split. the horizon hoops are measured against the horizon's own
// Hawking mass, the way the conjecture is usually checked a posteriori. the
// matter hoops are measured against the ADM mass, the integral of the effective
// source over the whole grid, because a hoop drawn around the matter is a
// statement about the total mass it encircles.
void HoopFinder::cout_hoop_conjecture(Surface& horizon) {

    // ---- formatting -------------------------------------------------------

    auto row = [](const std::string& label, double v) {
        std::cout << "| " << std::left << std::setw(22) << label << " = "
                  << std::right << v << "\n";
    };

    auto head = [](const std::string& title) {
        const int W = 36;                       // matches the outer banner
        int pad = W - (int)title.size() - 2;
        if (pad < 0) pad = 0;
        int l = pad / 2, r = pad - l;
        std::cout << "|\n* " << std::string(l, '-') << " " << title << " "
                  << std::string(r, '-') << " *\n";
    };

    // guarded quotient, so a missing horizon reads as a clean zero rather than
    // an inf or a nan
    auto ratio = [](double C, double C_ref) {
        return (std::abs(C_ref) > 1e-300) ? C / C_ref : 0.;
    };

    // ---- the conjecture test itself ---------------------------------------
    //
    // HoopConj = circumference / (4 pi M), at or under 1 being consistent with
    // the conjecture; a configuration clearing 1 in every direction while still
    // holding a horizon would be the counterexample. the mass is named by the
    // caller, since the horizon measures against its own Christodoulou mass and
    // the matter against the mass contained inside the hoop.
    //
    // for the matter the CONTAINED mass is the one to use. the conjecture is a
    // statement about the mass inside the hoop, and the global ADM mass carries
    // W energy spread over the whole grid which grows with spin - dividing by it
    // makes a faster spinning run look more compact, so the test comes out
    // anti-correlated with horizon formation. on the contained mass the ratio is
    // monotonic across the v0 sweep and separates the horizon runs cleanly.
    //
    // Schwarzschild only: the Kerr yardstick n pi M was tried in both blocks and
    // dropped. for the matter it was wrong at both ends of the sweep - it called
    // the v05 horizon absent, then crossed back under 1 at v25 and predicted one
    // that never came. for the horizon it is not a criterion at all, since no
    // axisymmetric conformally flat slicing of Kerr exists and so these horizons
    // are never Kerr; the 6.4% excess it reported at chi = 0.87, against 0.0% at
    // chi = 0, measures the distortion of the ansatz rather than anything about
    // the conjecture. Surface::kerr_polar_hoop remains if that diagnostic is
    // wanted back
    auto schw_block = [&](double C_eq, double C_pol, double M,
                          const std::string& mtag) {
        double C_s = 4. * Params::pi * M;
        row("4 pi " + mtag,   C_s);
        row("HoopConj eq",    ratio(C_eq,  C_s));
        row("HoopConj polar", ratio(C_pol, C_s));
    };


    // ---- horizon ----------------------------------------------------------

    // a nullified horizon has f = 0 everywhere, so its mass and circumferences
    // are meaningless rather than merely small. report zeros, as cout_state does
    bool   found = !horizon.nullified;
    double M_H   = found ? horizon.mass_irr()                : 0.;
    double M_C   = found ? horizon.mass()                    : 0.;  // Christodoulou
    double J_H   = found ? horizon.J_H()                     : 0.;
    double chi_H = found ? horizon.chi_H()                   : 0.;  // J / M_C^2
    double C_eqH = found ? horizon.equatorial_circumference(): 0.;
    double C_poH = found ? horizon.polar_circumference()     : 0.;

    // ---- matter -----------------------------------------------------------

    double C_eqE = m_matter.equatorial_circumference();
    double C_poE = m_matter.polar_circumference();

    // the ADM mass over the whole grid, both terms, computed here from the
    // loaded fields so this tool stands on its own rather than needing polly to
    // hand the W piece across. the surface these are called on is irrelevant -
    // nothing is enclosed
    double M_rho = m_matter.integrate_src_eff_flat();
    double M_W   = m_matter.integrate_W_mass();
    double M_ADM = M_rho + M_W;

    // ...and the same two terms over only what the matter surface encloses. the
    // density has compact support so its contained value saturates; the W term
    // does not, and typically only a fraction of it is inside. reported as
    // stats rather than used below - see the note on which mass the test takes
    double M_rho_E = m_matter.integrate_src_enclosed_eff_flat();
    double M_W_E   = m_matter.integrate_W_mass_enclosed();
    double M_enc_E = M_rho_E + M_W_E;

    // angular momentum. J is a surface integral and the matter is its only
    // source, so any hoop drawn outside the matter encloses all of it and the
    // contained value equals the global one - unlike the mass, J localises
    // cleanly and there is nothing to choose between the two
    double J_ADM   = m_matter.integrate_J_eff_flat();
    double chi_ADM = (M_ADM > 0.) ? J_ADM / (M_ADM * M_ADM) : 0.;

    // ---- output -----------------------------------------------------------

    std::cout << "\n* ========= Hoop Conjecture =========== *\n";

    head("Horizon stats");
    row("Hawking mass",       M_H);
    row("Christodoulou mass", M_C);
    row("Angular momentum J", J_H);
    row("Spin chi",           chi_H);
    row("C equatorial",       C_eqH);
    row("C polar",            C_poH);
    if (!found)
        std::cout << "| no horizon found, rows above are zeroed\n";

    head("Horizon hoop conjecture");
    schw_block(C_eqH, C_poH, M_C, "M-Christodoulou");

    // the global quantities first: integrals over the whole grid, independent of
    // any surface. the matter circumferences sit here too since they are the
    // ones the conjecture is tested on
    head("ADM quantities");
    row("ADM rho integral",   M_rho);
    row("ADM W integral",     M_W);
    row("ADM mass",           M_ADM);
    row("ADM J",              J_ADM);
    row("ADM chi",            chi_ADM);
    // the Christodoulou mass is the full mass of the hole, rotational energy
    // included, so it cannot exceed the ADM mass. if it does, the W term is the
    // first thing to suspect
    if (found && M_C > M_ADM)
        std::cout << "| *** Christodoulou exceeds ADM, energy budget is broken ***\n";

    // ...then the same integrals restricted to what the matter surface encloses.
    // the rho term has compact support so it saturates and matches the global
    // value above; the W term does not, and the gap between the two is the
    // rotational field energy sitting outside the matter
    head("Matter surface quantities");
    row("C equatorial (a,b)", C_eqE);
    row("C polar (a,b)",      C_poE);
    row("ADM rho contained",  M_rho_E);
    row("ADM W contained",    M_W_E);
    row("ADM mass contained", M_enc_E);

    head("Matter hoop conjecture");
    schw_block(C_eqE, C_poE, M_enc_E, "M-contained");

    // ---- frankenstein ------------------------------------------------------
    //
    // the same two blocks for the frankenstein hoop, which encircles the matter
    // from further out and so contains more of the W tail than the ellipse.
    // left commented until we decide we want it in the output
    //
    // double C_eqF   = m_frankenstein.equatorial_circumference();
    // double C_poF   = m_frankenstein.polar_circumference();
    // double M_rho_F = m_frankenstein.integrate_src_enclosed_eff_flat();
    // double M_W_F   = m_frankenstein.integrate_W_mass_enclosed();
    // double M_enc_F = M_rho_F + M_W_F;
    //
    // head("Frankenstein stats");
    // row("C equatorial (frank)", C_eqF);
    // row("C polar (frank)",      C_poF);
    // row("ADM rho integral",     M_rho);
    // row("ADM W integral",       M_W);
    // row("ADM mass",             M_ADM);
    // row("ADM rho contained",    M_rho_F);
    // row("ADM W contained",      M_W_F);
    // row("ADM mass contained",   M_enc_F);
    // row("ADM J",                J_ADM);
    // row("ADM chi",              chi_ADM);
    //
    // head("Frankenstein hoop conjecture");
// schw_block(C_eqF, C_poF, M_enc_F, "M-contained");

    std::cout << "* ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ *\n";
}

// write the hoops in the same format Surface::save uses for horizons
void HoopFinder::save(const std::string& filename) {
    m_meridional.save_path = save_path;
    m_meridional.save(filename);

    m_frankenstein.save_path = save_path;
    m_frankenstein.save(filename + "_frankenstein");

    m_matter.save_path = save_path;
    // the file keeps its "_ellipse" name: the polly vis scripts and every run
    // already on disk refer to meridional_hoop_ellipse.dat
    m_matter.save(filename + "_ellipse");
}

void HoopFinder::run() {

    // circular hoop, only the equator point matters so resolution buys nothing
    find_equatorial_geodesic();

    // non-circular hoop, relax then double the resolution and relax again
    find_polar_geodesic();
    // m_meridional.mutate();
    // find_polar_geodesic();

    // same again, but kept outside the matter ellipse
    find_frankenstein_geodesic();
    // m_frankenstein.mutate();
    // find_frankenstein_geodesic();
    // m_frankenstein.mutate();
    // find_frankenstein_geodesic();
}

void HoopFinder::hello() const {
    std::cout << "Hello from HoopFinder!\n"
              << " - Equatorial surface points = " << m_equatorial.num_points << "\n"
              << " - Meridional surface points = " << m_meridional.num_points << "\n";
}

// the smallest hoop around a found horizon in each orientation, for n orientations, each over
// 4 pi M_H. a hoop is pinned at two points: the equator at phi = 0 and the top at phi = pi/2,
// latitude lam (lam = 0 the equator ... pi/2 the pole, i.e. the meridian). by the reflections in
// the meridian phi = pi/2 and through the equator, four copies of the shortest arc between those
// two points close it: smooth through the equator, with a corner at the top unless the arc
// happens to arrive there along phi (then the hoop is a closed geodesic). the shortest arc is a
// geodesic, found by shooting from the equator and bisecting its inclination chi until it lands
// at lam. for comparison:
//  - plane: the horizon cut by the coordinate plane through the origin inclined at lam, which
//    tops out at the same point but is not a geodesic, so never shorter
// kink is the arc's angle to phi at the top: > 0 still climbing there, < 0 it went higher first
// f and psi on the horizon are even about the axis and the equator, so a cosine series in
// 2 sigma through the cell-centred points interpolates them and their derivatives spectrally
// the 2-metric is E dsigma^2 + G dphi^2, E = psi^4 (f^2 + f'^2), G = psi^4 f^2 sin^2 sigma
double HoopFinder::inclined_hoops(Surface& horizon, int n) {
    if (horizon.nullified) return 0.;
    horizon.refresh(*m_st);
    const int N = horizon.num_points;
    const double pi = Params::pi;

    // DCT-II of f and psi: g(sigma) = sum_k c_k cos(2 k sigma) through every sample
    std::vector<double> cf(N, 0.), cp(N, 0.);
    for (int k = 0; k < N; ++k) {
        for (int i = 0; i < N; ++i) {
            double c = cos(2. * k * horizon.sigma[i]);
            cf[k] += horizon.f[i] * c;
            cp[k] += horizon.psi[i] * c;
        }
        cf[k] *= (k ? 2. : 1.) / N;
        cp[k] *= (k ? 2. : 1.) / N;
    }

    // f, f', f'', psi, psi' at sigma, cos(2 k s) and sin(2 k s) by recurrence
    auto series = [&](double s, double& F, double& F1, double& F2, double& P, double& P1) {
        double c1 = cos(2. * s), s1 = sin(2. * s), ck = 1., sk = 0.;
        F = F1 = F2 = P = P1 = 0.;
        for (int k = 0; k < N; ++k) {
            F  += cf[k] * ck;
            F1 -= 2. * k * cf[k] * sk;
            F2 -= 4. * k * k * cf[k] * ck;
            P  += cp[k] * ck;
            P1 -= 2. * k * cp[k] * sk;
            double t = ck * c1 - sk * s1;
            sk = sk * c1 + ck * s1;
            ck = t;
        }
    };

    // E, G and their sigma derivatives
    auto metric = [&](double s, double& E, double& G, double& E1, double& G1) {
        double F, F1, F2, P, P1;
        series(s, F, F1, F2, P, P1);
        double P3 = P * P * P, P4 = P3 * P, sn = sin(s), cs = cos(s);
        E  = P4 * (F*F + F1*F1);
        G  = P4 * F*F * sn*sn;
        E1 = 4. * P3 * P1 * (F*F + F1*F1) + 2. * P4 * F1 * (F + F2);
        G1 = 4. * P3 * P1 * F*F * sn*sn + 2. * P4 * F * sn * (F1 * sn + F * cs);
    };

    // the plane hoop, 4 x the quarter with cos(sigma) = sin(al) sin(t), t in [0, pi/2]
    auto plane = [&](double al) {
        const int M = 4096;
        double L = 0.;
        for (int j = 0; j < M; ++j) {
            double t = (j + 0.5) * 0.5 * pi / M;
            double s = acos(sin(al) * sin(t));
            double st = -sin(al) * cos(t) / std::max(sin(s), 1e-300);
            double F, F1, F2, P, P1;
            series(s, F, F1, F2, P, P1);
            L += P * P * sqrt(F*F + F1*F1 * st*st);
        }
        return 4. * L * 0.5 * pi / M;
    };

    double MH = horizon.mass_irr(), C_H = 4. * pi * MH;

    // the arc: RK4 in proper length for (sigma, phi, sigma'), with phi' = c / G from Clairaut's
    // integral c = sqrt(G) cos(chi) and sigma'' from the geodesic equation, from the equator at
    // inclination chi to phi = pi/2. the last step is resized to land on it. returns the hoop,
    // four arcs
    auto geodesic = [&](double chi, double& lat, double& kink) {
        double E, G, E1, G1;
        metric(0.5 * pi, E, G, E1, G1);
        const double c = sqrt(G) * cos(chi), h = 2e-4 * C_H;
        auto rhs = [&](const double* y, double* k) {
            metric(y[0], E, G, E1, G1);
            double ph = c / G;
            k[0] = y[2];
            k[1] = ph;
            k[2] = (G1 * ph * ph - E1 * y[2] * y[2]) / (2. * E);
        };
        auto step = [&](const double* y, double hh, double* yn) {
            double k1[3], k2[3], k3[3], k4[3], t[3];
            rhs(y, k1);
            for (int i = 0; i < 3; ++i) t[i] = y[i] + 0.5 * hh * k1[i];
            rhs(t, k2);
            for (int i = 0; i < 3; ++i) t[i] = y[i] + 0.5 * hh * k2[i];
            rhs(t, k3);
            for (int i = 0; i < 3; ++i) t[i] = y[i] + hh * k3[i];
            rhs(t, k4);
            for (int i = 0; i < 3; ++i) yn[i] = y[i] + hh / 6. * (k1[i] + 2.*k2[i] + 2.*k3[i] + k4[i]);
        };
        double y[3] = {0.5 * pi, 0., -sin(chi) / sqrt(E)}, yn[3], s = 0.;
        while (s < 50. * C_H) {
            step(y, h, yn);
            if (yn[1] >= 0.5 * pi) {                      // crossed phi = pi/2: land on it
                double hh = h * (0.5 * pi - y[1]) / (yn[1] - y[1]);
                for (int it = 0; it < 3; ++it) {
                    step(y, hh, yn);
                    metric(yn[0], E, G, E1, G1);
                    hh += (0.5 * pi - yn[1]) * G / c;
                }
                step(y, hh, yn);
                metric(yn[0], E, G, E1, G1);
                lat  = 0.5 * pi - yn[0];
                kink = asin(std::max(-1., std::min(1., -sqrt(E) * yn[2])));
                return 4. * (s + hh);
            }
            for (int i = 0; i < 3; ++i) y[i] = yn[i];
            s += h;
        }
        lat = kink = NAN;
        return lat;
    };

    // the smallest hoop topping out at latitude lam: the landing latitude grows with chi, so bisect
    auto hoop = [&](double lam, double& chi, double& kink) {
        double lo = 0., hi = 0.5 * pi, C = 0., lat;
        for (int it = 0; it < 40; ++it) {
            chi = 0.5 * (lo + hi);
            C = geodesic(chi, lat, kink);
            (lat < lam ? lo : hi) = chi;
        }
        return C;
    };

    std::ofstream out(save_path + "/inclined_hoops.dat");
    out << std::scientific << std::setprecision(Params::save_precision);
    out << "# M_H = " << MH << ", 4 pi M_H = " << C_H << "\n"
        << "# lam  z_top  C_plane  Rt_plane  C_hoop  Rt_hoop  chi  kink  C_par  Rt_par\n";
    std::cout << "\n* ========== Inclined Hoops =========== *\n"
              << "| lam(deg)  z_top   Rt_plane   Rt_hoop  chi(deg)  kink(deg)  Rt_par\n";
    double best = 0., lam_best = 0.;
    for (int j = 0; j < n; ++j) {
        double lam = 0.5 * pi * j / std::max(n - 1, 1);
        double F, F1, F2, P, P1;
        series(0.5 * pi - lam, F, F1, F2, P, P1);
        double z = F * sin(lam), Cp = plane(lam), chi = 0.5 * pi, kink = 0.;
        // lam = pi/2 is the meridian through the pole, C_P, which the shooting cannot reach
        double Ch = (j == n - 1) ? Cp : hoop(lam, chi, kink);
        double Cz = 2. * pi * P * P * F * cos(lam);   // the parallel z = z_top, horizontal hoop
        out << lam << "  " << z << "  " << Cp << "  " << Cp / C_H << "  " << Ch << "  " << Ch / C_H
            << "  " << chi << "  " << kink << "  " << Cz << "  " << Cz / C_H << "\n";
        std::cout << "| " << std::fixed << std::setprecision(4) << std::setw(8) << lam * 180. / pi
                  << std::setw(8) << z << std::setw(11) << Cp / C_H << std::setw(10) << Ch / C_H
                  << std::setw(10) << chi * 180. / pi << std::setw(11) << kink * 180. / pi
                  << std::setw(9) << Cz / C_H << "\n" << std::defaultfloat;
        if (Ch > best) { best = Ch; lam_best = lam; }
    }
    // the widest parallel: the smallest horizontal hoop that can be slipped over the horizon
    m_Rt_girth = 0.;
    double lam_girth = 0.;
    for (int j = 0; j <= 4000; ++j) {
        double lam = 0.5 * pi * j / 4000., F, F1, F2, P, P1;
        series(0.5 * pi - lam, F, F1, F2, P, P1);
        double Rt = 2. * pi * P * P * F * cos(lam) / C_H;
        if (Rt > m_Rt_girth) { m_Rt_girth = Rt; lam_girth = lam; }
    }
    std::cout << "| max over orientations of the smallest hoop: Rt = " << best / C_H
              << " at lam = " << lam_best * 180. / pi << " deg\n"
              << "| widest parallel (horizontal girth):     Rt = " << m_Rt_girth
              << " at lam = " << lam_girth * 180. / pi << " deg\n"
              << "* ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ *\n";
    return best / C_H;
}
