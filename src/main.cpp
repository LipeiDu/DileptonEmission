/////////////////////////////////////////////////////////////////////////
//                      hydrodynamics analysis
//                          photon emission
//
//              author: Chun Shen <shen@mps.ohio-state.edu>
//              copyright: Chun Shen
//
//  This entry point integrates thermal dilepton emission over hydrodynamic cells.
/////////////////////////////////////////////////////////////////////////

#include <iostream>
#include <sstream>
#include <fstream>
#include <cmath>
#include <iomanip>
#include <cstdlib>
#include <memory>
#include <omp.h>

#include "./PhotonEmission.h"
#include "./Hydroinfo_h5.h"
#include "./Hydroinfo_MUSIC.h"
#include "./Stopwatch.h"
#include "./Arsenal.h"
#include "./ParameterReader.h"

using namespace std;

int main(int argc, char** argv) {
    Stopwatch sw;

    sw.tic();
    cout << "----------------------------------------" << endl;
#ifdef _OPENMP   
    double start_time, end_time;
    start_time = omp_get_wtime();
    printf("OpenMP acceleration is on...\n");
#endif
    std::shared_ptr<ParameterReader> paraRdr(new ParameterReader());
    paraRdr->readFromFile("parameters.dat");
    paraRdr->readFromArguments(argc, argv);

    const double hydro_flag = paraRdr->getVal("hydro_flag");
    if (hydro_flag != 2.0) {
        cerr << "[parameters]: hydro_flag must be 2; got " << hydro_flag << endl;
        return 1;
    }

    PhotonEmission thermalPhotons(paraRdr);

    // Accept keys from older parameter files that no longer affect the run,
    // and decomposition bin counts supplied for inclusive runs.
    paraRdr->warnUnused({"hydro_nskip_tau", "hydroinfovisflag",
                         "hydroinfobuffersize", "t_cuthigh", "t_cutlow",
                         "neta", "eta_i", "eta_f", "xmin", "ymin", "dx", "dy",
                         "dtau", "t_sw_high", "t_sw_low", "tau_start", "tau_end",
                         "calhgidflag", "ntcut", "n_tau_cut"});

    {
        Hydroinfo_MUSIC hydroinfo;
        hydroinfo.readHydroData(12, 1);
        thermalPhotons.calPhotonemission_3d(&hydroinfo);
    }

    // sum up all channels and compute thermal photon spectra and vn
    thermalPhotons.calPhoton_SpvnpT_individualchannel();
    thermalPhotons.calPhoton_total_Spvn();

    // output results
    thermalPhotons.outputPhotonSpvn_individualchannel();
    thermalPhotons.outputPhoton_total_SpMatrix_and_SpvnpT();

#ifdef _OPENMP
    end_time = omp_get_wtime();
    double total_time = end_time - start_time;
    printf("Total wall time: %f seconds.\n", total_time);
#endif

    sw.toc();
    cout << "Total CPU time: " << sw.takeTime() << " seconds. Bye!" << endl;

    return(0);
}

