#ifndef PARAMS_HPP
#define PARAMS_HPP

#include <cmath>

namespace Params {

    // 4096 8192 12288 16384
    constexpr int NX = 4096; 
    constexpr int NY = 4096;

    // coords of x/y axes, may not be cartesian, 40 80 120 160
    constexpr double XL = 0.;
    constexpr double XU = 64.;
    constexpr double YL = 0.;
    constexpr double YU = 64.;

    // courant friedrich lewis thingy 
    constexpr double CFL = 0.25; 
    
    // legendre coefficient order max
    constexpr int PL_LMAX = 16; 

    // sample points
    constexpr int AH_NPOINTS = 256; // relax
    constexpr int SP_NPOINTS = 512;  // spectral
    constexpr int CH_NPOINTS = 32;  // chase
    constexpr int PX_NPOINTS = 32;  // pollax
    constexpr int EX_NPOINTS = 2048; // extraction
    constexpr int SH_NPOINTS = 128; //shoot
    constexpr int HP_NPOINTS = 32;  // hoop

    // initial radii
    constexpr double RH = 5.;
    constexpr double RX = 5.;
    constexpr double RS = 5.;

    // matter source ellipse, semi-axes of the region the density occupies
    // matches a and b in polly, which writes them to params.dat per run
    constexpr double SRC_A = 1.;  // polar half height,  y / z semi-axis
    constexpr double SRC_B = 1.;  // equatorial radius,  x semi-axis

    // consts 
    constexpr double pi = M_PI;

    // surface resolution
    // constexpr int SURFACE_N_POINTS = 16;

    // save precision
    constexpr int cout_precision = 8;
    constexpr int save_precision = 12;

}

#endif

