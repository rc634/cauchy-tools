#pragma once
#include "Surface.hpp"

class EXSurf : public Surface {
public:
    EXSurf(int npoints);

    double nominal_r = 0.0;

    void set_sphere(double r);
    void set_ellipsoid(double a, double b);

    void extraction_output();
    void write_extraction();
};
