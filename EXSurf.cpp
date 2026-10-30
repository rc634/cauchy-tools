#include "EXSurf.hpp"
#include <iostream>
#include <fstream>
#include <sstream>
#include <iomanip>

EXSurf::EXSurf(int npoints) : Surface(npoints) {}

void EXSurf::set_sphere(double r) {
    nominal_r = r;
    initialize(r);
}

void EXSurf::set_ellipsoid(double a, double b) {
    initialize(a, b);
}

void EXSurf::extraction_output() {
    std::cout << "\n* ========= Extraction Surface ======== *\n";
    std::cout << "| Proper Area        = " << area() << "\n";
    std::cout << "| Coord Radius Avg   = " << coord_r() << "\n";
    std::cout << "| Psi Avg            = " << psi_avg() << "\n";
    std::cout << "| Isotropic Mass     = " << 2. * coord_r() * (psi_avg() - 1.) << "\n";
    std::cout << "| ADM Mass (dpsi/dR) = " << mass_ADM() << "\n";
    std::cout << "* ====================================== *\n";
}

void EXSurf::write_extraction() {
    std::ostringstream rss;
    rss << nominal_r;
    std::string filename = save_path + "/extraction_r" + rss.str() + ".txt";

    std::ofstream out(filename);
    out << std::scientific << std::setprecision(10);
    out << "proper_area,coord_radius_avg,psi_avg,isotropic_mass,mass_ADM\n";
    out << area() << ","
        << coord_r() << ","
        << psi_avg() << ","
        << 2. * coord_r() * (psi_avg() - 1.) << ","
        << mass_ADM() << "\n";
    out.close();

    std::cout << "Extraction written to " << filename << "\n";
}
