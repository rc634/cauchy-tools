#ifndef SHOOTER_HPP
#define SHOOTER_HPP

#include <vector>

class Spacetime;

class Shooter {
public:
    // 1D horizon representation
    std::vector<double> sigma;     // parameter / angular coordinate
    std::vector<double> f;         // horizon radius
    std::vector<double> g;         // f prime
    std::vector<double> W;         // curvature
    std::vector<double> psi; // psi evaluated on horizon
    std::vector<double> dpsi_dR; // spherical radial derivative (not cylindrical radius)
    std::vector<double> dW_dR; // spherical radial derivative (not cylindrical radius)
    std::vector<double> dfdt; // for relaxation time updates

    // points 
    int num_points;
    double dt; // relaxation time stepper
    double ds; // delta parameter/angle

    // limits
    double rmax = 8.;
    double rmin = 10e-6;
    bool OOB = false; // out of bounds for shooter!
    double g_END = 0.; // last g value from pi/2 - epsilon

    Shooter(int npoints);

    // high level function that calls many shoots
    void interval_bisection(const Spacetime& spacetime);
    // shoot !
    void shoot(const Spacetime& spacetime, double rH0);
    // rhs for shooter
    double DGDS(const Spacetime& spacetime, const double F, const double G, const double TH);

    // area infinitessimal on surface
    double dA(const int i);

    // returns geometric horizon area
    double area();

    // returns flat metric area
    double area_flat();

    // irreducible horizon mass
    double mass_irr();
    // full mass 
    double mass();

    // horizon angular momentum
    double J_H();
    double a_H(); // normalised by M
    double chi_H(); // normalised by M^2

    // Misner Sharp mass isotropic
    double mass_MS();

    // Misner Sharp mass sc gauge
    double mass_SC();

    // circumferences
    double polar_circumference();
    double equatorial_circumference();

    // ODE error / residual
    double res();

    // approx horizon radius
    double r();

    // approx horizon psi
    double psi_h();

    // currently simple a/b, not root(1-aa/bb)
    double eccentricity();

    // partial derivs
    double d(const std::vector<double> &field, int i);
    double d2(const std::vector<double> &field, int i);

    void initialize(const double f0);

    void update(const Spacetime& spacetime);

    void relax();

    void refresh(const Spacetime& spacetime);

    void refresh_pureBH();

    void refresh_Nakamura();

    double beta_external(double x, double y, double c, double e);

    void save(const std::string &filename);

    void hello() const;
};

#endif

