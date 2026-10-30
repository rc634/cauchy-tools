//////////////////////////////////////////////////////////////


    std::cout << "\n";
    std::cout << "*======================*\n";
    std::cout << "| Relaxation Method <> ! |\n";
    std::cout << "*======================*\n\n";

    // load spacetime
    ahfinder.initialize(spacetime,r_horizon);
    ahfinder.save("before");

    ///////////////////////
    // relaxation iterations for AH solver          
    for (size_t i = 0; i < 2000001; i++)      
    {
        // ahfinder.refresh_Nakamura();
        ahfinder.refresh(spacetime);
        ahfinder.relax();
        if (i%50000==0) {
            // a breather step, we can do more expensice things here
            std::cout << " - * - Relax iter : " << i << ", ";
            std::cout << " r ~ " << ahfinder.r() << ", ";
            std::cout << " A ~ " << ahfinder.area() << ", ";
            std::cout << " psi ~ " << ahfinder.psi_h() << ", ";
            std::cout << " M ~ " << ahfinder.mass() << ", ";
            std::cout << " e ~ " << ahfinder.eccentricity() << ", ";
            std::cout << " res ~ " << ahfinder.res() << "\n";
        }
    }

    // output from AHFinder
    std::cout << "\n* ============ A H Finder ============= *\n";
    std::cout << "| Horizon R0 = " << ahfinder.f[0] << "\n";
    std::cout << "| Horizon RE = " << ahfinder.f[ahfinder.num_points-1] << "\n";
    std::cout << "| Horizon Area = " << ahfinder.area() << "\n";
    std::cout << "| Horizon Irreducible Mass = " << ahfinder.mass_irr() << "\n";
    std::cout << "| Horizon Radius = " << ahfinder.r() << "\n";
    std::cout << "| Horizon Eccentricity = " << ahfinder.eccentricity() << "\n";
    std::cout << "| Horizon Spin = " << ahfinder.a_H() << "\n";
    std::cout << "| Horizon Dimensionless Spin = " << ahfinder.chi_H() << "\n";
    std::cout << "* ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ * \n";

    // save relaxation solution
    ahfinder.save("relaxed");



    //////////////////////////////////////////////////////////////

    std::cout << "\n";
    std::cout << "*======================*\n";
    std::cout << "| Shooting Method <> ! |\n";
    std::cout << "*======================*\n\n";

    // original shooter
    // RK4 shooter
    Shooter shooter(Params::SH_NPOINTS);
    shooter.initialize(r_horizon);
    shooter.interval_bisection(spacetime);
    shooter.refresh(spacetime);

    std::cout << "\n* ============ Shooter (original) ===== *\n";
    std::cout << "| Horizon R0 = " << shooter.f[0] << "\n";
    std::cout << "| Horizon RE = " << shooter.f[shooter.num_points-1] << "\n";
    std::cout << "| Horizon Area = " << shooter.area() << "\n";
    std::cout << "| Horizon Irreducible Mass = " << shooter.mass_irr() << "\n";
    std::cout << "| Horizon Radius = " << shooter.r() << "\n";
    std::cout << "| Horizon Eccentricity = " << shooter.eccentricity() << "\n";
    std::cout << "| Horizon Spin = " << shooter.a_H() << "\n";
    std::cout << "| Horizon Dimensionless Spin = " << shooter.chi_H() << "\n";
    std::cout << "* ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ * \n";
    shooter.save("shot");


    //////////////////////////////////////////////////////////////


    // // spectral stuff
    // std::cout << "\n";
    // std::cout << "*======================*\n";
    // std::cout << "| Spectral Solver <> ! |\n";
    // std::cout << "*======================*\n\n";
    // spectral solver
    // SpectralSolver spectral(Params::SP_NPOINTS, Params::PL_LMAX);
    // spectral.initialize(spacetime, r_spectral);
    // spectral.refresh(spacetime);
    // spectral.gradient_descent(spacetime);
    // spectral.residual(); // to update the residual
    // spectral.save("spectral");
    // std::cout << "Spec res : " << spectral.res() << "\n";

    // // output from shooter
    // std::cout << "\n* ============ Spectral ================ *\n";
    // std::cout << "| Horizon R0 = " << spectral.f[0] << "\n";
    // std::cout << "| Horizon RE = " << spectral.f[spectral.num_points-1] << "\n";
    // std::cout << "| Horizon Area = " << spectral.area() << "\n";
    // std::cout << "| Horizon Res = " << spectral.res() << "\n";
    // std::cout << "| Horizon Irreducible Mass = " << spectral.mass_irr() << "\n";
    // std::cout << "| Horizon Radius = " << spectral.r() << "\n";
    // std::cout << "| Horizon Eccentricity = " << spectral.eccentricity() << "\n";
    // std::cout << "| Horizon Spin = " << spectral.a_H() << "\n";
    // std::cout << "| Horizon Dimensionless Spin = " << spectral.chi_H() << "\n";
    // std::cout << "* ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ * \n";




