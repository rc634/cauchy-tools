#include <iostream>
#include <string>
#include <stdexcept>

#include "params.hpp"
#include "Spacetime.hpp"
#include "DataLoader.hpp"
#include "Surface.hpp"
#include "AHFShooter.hpp"
#include "AHFChase.hpp"
#include "AHFPollax.hpp"
#include "EXSurf.hpp"
#include "Line.hpp"
#include "HoopFinder.hpp"
#include "BatchParamLoader.hpp"

int main(int argc, char* argv[]) {

    ///////////////////////////
    // Hello World!!
    
    std::cout << "\n";
    std::cout << "*========================*\n";
    std::cout << "| Starting Cauchy Tools! |\n";
    std::cout << "*========================*\n\n";

    ////////////////////////////
    // Objects

    // spacetime holds 2d fields and 2d manifold information
    Spacetime spacetime;

    // data_path is read from in batch mode, and written to in both
    std::string data_path = (argc > 1) ? argv[1] : "data";

    // the batch script globs directories, so they arrive with a trailing
    // slash, which would show up as a double slash in every path built from it
    while (data_path.size() > 1 && data_path.back() == '/') data_path.pop_back();

    // batch mode is asked for with a trailing --batch, which is what
    // AH_batch.sh passes. only then is anything read off disk: the per-run
    // parameters and the fields that polly wrote into the run directory.
    // a serial run is untouched by all of it, and keeps using analytic data
    // and the hard coded parameters, which is what dev and debugging want
    bool batch_mode = false;
    for (int i = 2; i < argc; i++)
        if (std::string(argv[i]) == "--batch") batch_mode = true;

    BatchParamLoader batch_params;
    if (batch_mode) batch_params.load(data_path);
    batch_params.hello();

    if (batch_mode) {

        // the polly run we were pointed at
        DataLoader loader;
        try {
            loader.loadCSV(spacetime,
                data_path + "/psi.dat",
                data_path + "/W.dat",
                data_path + "/rho-raw.dat",
                data_path + "/v-raw.dat",
                data_path + "/rho-eff.dat",
                data_path + "/v-eff.dat");
        } catch (const std::exception& e) {
            // report and bail, so one bad run does not abort the whole sweep
            std::cerr << "\nError loading " << data_path << "\n"
                      << " - " << e.what() << "\n";
            return 1;
        }

    } else {

        // nakamura comparisons
        // spacetime.set_data_nakamura_prolate();
        // spacetime.set_data_nakamura_oblate();

        // perturbed BH test (controlled by small param epsilon internally)
        // spacetime.set_data_BH();

        // or load a polly directory by hand, the same way batch mode does
        // above. pass the directory as the first argument
        DataLoader loader;
        loader.loadCSV(spacetime,
            data_path + "/psi.dat",
            data_path + "/W.dat",
            data_path + "/rho-raw.dat",
            data_path + "/v-raw.dat",
            data_path + "/rho-eff.dat",
            data_path + "/v-eff.dat");
    }

    /////////////////////////////////////////////////
    // initial radii
    double r_horizon = Params::RH;
    double r_extraction = Params::RX;
    double r_spectral = Params::RS;

    //////////////////////////////////////////////////////////////
    // extraction surfaces
    EXSurf exsurf(Params::EX_NPOINTS);
    exsurf.save_path = data_path;

    // // flat space (no spacetime loaded)
    // exsurf.announce("Spherical Surface");
    // exsurf.set_sphere(1.0);
    // exsurf.cout_state();

    // exsurf.announce("Spheroidal Surface");
    // exsurf.set_ellipsoid(2.0, 1.0);
    // exsurf.cout_state();

    // same surfaces with spacetime metric
    exsurf.announce("Spherical Surface (curved)");
    exsurf.set_sphere(50.0);
    exsurf.refresh(spacetime);
    exsurf.extraction_output();
    exsurf.write_extraction();

    // exsurf.announce("Spheroidal Surface (curved)");
    // exsurf.set_ellipsoid(2.0, 1.0);
    // exsurf.refresh(spacetime);
    // exsurf.cout_state();

    //////////////////////////////////////////////////////////////
    // x-axis line sample

    // Line line1(100, 20.0, 30.0, spacetime);
    // line1.fit();
    // Line line2(100, 20.0, 30.0, spacetime);
    // line2.fit4x4();

    // //////////////////////////////////////////////////////////////

    // Hoop Finder
    HoopFinder hoop(Params::HP_NPOINTS, spacetime);
    hoop.save_path = data_path;
    // matter ellipse the frankenstein hoop is not allowed to enter
    // set before initialize(), which is what builds m_matter from these
    // from params.dat on a batch run, else the hard coded values
    hoop.m_a = batch_params.get("a", Params::SRC_A);
    hoop.m_b = batch_params.get("b", Params::SRC_B);
    hoop.announce("HoopFinder");
    hoop.initialize();
    hoop.run();
    hoop.cout_hoop_info();
    hoop.save("meridional_hoop");

    // //////////////////////////////////////////////////////////////

    // AHF Shooter Method
    AHFShooter shooter(Params::SH_NPOINTS);
    shooter.save_path = data_path;
    shooter.announce("AHFShooter");
    shooter.initialize(r_horizon);
    shooter.interval_bisection(spacetime);
    shooter.refresh(spacetime);
    shooter.cout_state();
    shooter.save("shot_surf");

    // //////////////////////////////////////////////////////////////

    // AHF Chase Method
    AHFChase chaser(Params::CH_NPOINTS);
    chaser.save_path = data_path;
    chaser.announce("AHFChase");
    chaser.initialize(r_horizon);

    chaser.run(spacetime);

    chaser.cout_state();
    chaser.save("chased_surf");

    // //////////////////////////////////////////////////////////////

    // AHF Pollax Method (polygrid relaxation)
    AHFPollax pollax(Params::PX_NPOINTS);
    pollax.save_path = data_path;
    pollax.announce("AHFPollax");
    pollax.initialize(r_horizon);

    pollax.run(spacetime);

    pollax.cout_state();
    pollax.save("pollax_surf");

    // //////////////////////////////////////////////////////////////

    // Hoop conjecture summary, last so it can quote the horizon the chaser
    // found alongside the hoops the finder relaxed earlier
    hoop.cout_hoop_conjecture(chaser);
    hoop.inclined_hoops(chaser);

    ///////////////////////////
    // Close Program
    
    std::cout << "\n";
    std::cout << "*=================*\n";
    std::cout << "| Shutting Down ~ |\n";
    std::cout << "*=================*\n\n";

    return 0;
}

