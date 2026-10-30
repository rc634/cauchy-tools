#pragma once
#include <vector>
#include "Spacetime.hpp"

class Line {
public:
    int N;
    double xmin, xmax, dx;

    std::vector<double> x;
    std::vector<double> psi;

    double coeffs[4] = {1., 1., 1., 1.};
    double grad[4]   = {0., 0., 0., 0.};

    Line(int N, double xmin, double xmax, const Spacetime& spacetime);

    double model(int i) const;
    double residual() const;
    void compute_gradient(double delta = 1e-6);
    void gradient_descent(double lr = 1e-4);
    void fit();
    void fit4x4();

    void print() const;
    void save_csv() const;
};
