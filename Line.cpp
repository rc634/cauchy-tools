#include <cmath>
#include <fstream>
#include <iostream>
#include "Line.hpp"

Line::Line(int N, double xmin, double xmax, const Spacetime& spacetime)
    : N(N), xmin(xmin), xmax(xmax),
      dx((xmax - xmin) / N),
      x(N), psi(N)
{
    for (int i = 0; i < N; ++i) {
        x[i]   = xmin + (i + 0.5) * dx;
        psi[i] = spacetime.get_val_bicubic(spacetime.psi, x[i], 0.0);
    }
}

double Line::model(int i) const {
    double xi = x[i];
    return coeffs[0] + coeffs[1]/xi + coeffs[2]/(xi*xi) + coeffs[3]/(xi*xi*xi);
}

double Line::residual() const {
    double sum = 0.;
    for (int i = 0; i < N; ++i) {
        double r = model(i) - psi[i];
        sum += r * r;
    }
    return sum;
}

void Line::compute_gradient(double delta) {
    double res0 = residual();
    for (int i = 0; i < 4; ++i) {
        coeffs[i] += delta;
        grad[i] = (residual() - res0) / delta;
        coeffs[i] -= delta;
    }
}

void Line::gradient_descent(double lr) {
    compute_gradient();
    for (int i = 0; i < 4; ++i)
        coeffs[i] -= lr * grad[i];
}

void Line::print() const {
    std::cout << "  coeffs:  A0 = " << coeffs[0]
              << "  A1 = " << coeffs[1]
              << "  A2 = " << coeffs[2]
              << "  A3 = " << coeffs[3]
              << "  res = " << residual() << "\n";
}


/////////////////////////////

void Line::save_csv() const {
    std::ofstream out("data/gerry_psi.csv");
    out << "# x  psi\n";
    for (int i = 0; i < N; ++i)
        out << x[i] << "  " << psi[i] << "\n";
    out.close();
    std::cout << "  saved line data to data/gerry_psi.csv\n";
}

void Line::fit() {
    int    iterations = 5000000;
    double lr_start   = 1e-2;
    double lr_end     = 1e-8;
    double decay      = std::log(lr_start / lr_end) / iterations;

    for (int i = 0; i <= iterations; ++i) {
        double lr = lr_start * std::exp(-decay * i);
        gradient_descent(lr);
        if (i % 1000000 == 0) {
            std::cout << "  iter " << i << "  lr = " << lr << "  ";
            print();
        }
    }
    save_csv();
}

void Line::fit4x4() {
    // Normal equations: (Phi^T Phi) a = Phi^T b
    // Phi_ij = basis_j(x_i) = { 1, 1/x, 1/x^2, 1/x^3 }
    double AtA[4][4] = {};
    double Atb[4]    = {};

    for (int k = 0; k < N; ++k) {
        double xi     = x[k];
        double phi[4] = { 1., 1./xi, 1./(xi*xi), 1./(xi*xi*xi) };
        for (int r = 0; r < 4; ++r) {
            for (int c = 0; c < 4; ++c)
                AtA[r][c] += phi[r] * phi[c];
            Atb[r] += phi[r] * psi[k];
        }
    }

    // Gaussian elimination with partial pivoting on augmented matrix [AtA | Atb]
    double aug[4][5];
    for (int r = 0; r < 4; ++r) {
        for (int c = 0; c < 4; ++c) aug[r][c] = AtA[r][c];
        aug[r][4] = Atb[r];
    }

    for (int col = 0; col < 4; ++col) {
        int pivot = col;
        for (int r = col + 1; r < 4; ++r)
            if (std::abs(aug[r][col]) > std::abs(aug[pivot][col])) pivot = r;
        for (int c = 0; c < 5; ++c) std::swap(aug[col][c], aug[pivot][c]);
        for (int r = 0; r < 4; ++r) {
            if (r == col) continue;
            double f = aug[r][col] / aug[col][col];
            for (int c = col; c < 5; ++c) aug[r][c] -= f * aug[col][c];
        }
    }

    for (int r = 0; r < 4; ++r)
        coeffs[r] = aug[r][4] / aug[r][r];

    print();
    save_csv();
}

