#!/usr/bin/env python3
"""
    Generate a numeric DileptonEmission parameter file from optional overrides.
"""

from os import path, makedirs
import sys
import argparse

dilepton_dict = {
    'hydro_flag': 2,                # must be 2: native-endian float32 MUSIC mode-12
                                    # evolution in results/evolution_all_xyeta.dat


    ##### emission rate #####

    'dilepton_emission_rate': 2,    # 0: analytical emission rate; PRC. 93, 044902, 2016
                                    # 1: LO rate; (2.4) of 1910.09567
                                    # 2: resummed NLO table with LO/AMY/OPE continuations
                                    #    (equilibrium only; see tests/README.md)

    'alpha_s': 0.3,                 # strong coupling, works for dilepton_emission_rate = 2

    'use_running_coupling': 0,      # if off, then use alpha_s given above, otherwise alpha_s(Q) runs
    'nlo_momentum_extrapolation': 1, # 1: linear extrapolation beyond the k/T table
                                     #    (setting used for the published spectra);
                                     # 0: stop with a domain error outside the table


    ##### hydro profile #####

    # The space-time grid comes from the MUSIC file.
    'ETAmax': 2.0,                  # cells with |eta_s| > ETAmax are not considered

    'T_dec': 0.105,                 # cells below this temperature (GeV) are skipped;
                                    # cells emit above T_sw(muB) = 0.166 - 0.139 muB^2 - 0.053 muB^4


    ##### medium corrections #####

    'include_baryondiff_deltaf': 0, # baryon diffusion correction (LO rate, selector 1, only)
    'include_shearvisc_deltaf': 0,  # shear viscous correction (LO rate, selector 1, only)
    'turn_off_transverse_flow': 0,  # 1: ignore the cell flow velocity in the emission
    'turn_on_muB': 1,               # 0: evaluate rates at muB = 0

    'test_code_flag': 0,            # 1: replace every cell by the constant test values below
    'T_test': 0.2,
    'muB_test': 0.3,
    'rhoB_eplusp_test': 2.0,
    'inv_eplusp_test': 1.0,


    ##### photon kinematics #####

    'np': 20,                       # Gauss-Legendre points in pT
    'nphi': 20,                     # Gauss-Legendre points in azimuth
    'nrapidity': 1,                 # observed-rapidity points; >1 averages over [y_i, y_f]
    'nm': 3,                        # invariant-mass samples

    'photon_q_i': 0.001,            # the smallest photon momentum to be calculated
    'photon_q_f': 4.0,              # the largest photon momentum to be calculated
    'photon_phi_q_i': 0.0,          # the smallest angle of photon momentum
    'photon_phi_q_f': 6.2831853,    # the largest angle of photon momentum
    'photon_y_i': 0.0,              # the smallest photon rapidity
    'photon_y_f': 0.0,              # the largest photon rapidity
    'dilepton_mass_i': 0.1,         # the smallest dilepton invariant mass
    'dilepton_mass_f': 3.6,         # the largest dilepton invariant mass

    'use_logarithmic_mass_grid': 1, # Choose between equal steps and logarithmically spaced mass grid

    'norder': 3,                    # harmonics n = 0 .. norder-1 are computed

    ##### differential setting #####

    'differential_flag': 0,         # 0: inclusive output only
                                    # 1: also bin contributions in temperature and proper time
    'n_tau_cut': 50,                # proper-time bins (bounds taken from the hydro file)
    'nTcut': 30,                    # temperature bins (bounds taken from the hydro file)

}

Parameters_list = [
    (dilepton_dict, "parameters.dat", 1)
]

path_list = [
    'model_parameters/'
]


def update_parameters_dict(par_dict_path):
    """This function update the parameters dictionaries with user's settings"""
    par_diretory = path.dirname(par_dict_path)
    sys.path.insert(0, par_diretory)
    print("\U0001F375  User's parameter file found in {}".format(par_diretory))

    parameters_dict = __import__(par_dict_path.split('.py')[0].split('/')[-1])
    
    dilepton_dict.update(parameters_dict.dilepton_dict)


def output_parameters_to_files(workfolder="."):
    """This function outputs parameters in dictionaries to files"""
    workfolder = path.abspath(workfolder)
    
    for idict, (parameters_dict, fname, itype) in enumerate(Parameters_list):
        #output_folder = path.join(workfolder, path_list[idict])
        output_folder = path.join(workfolder)
        if not path.exists(output_folder):
            makedirs(output_folder)
        f = open(path.join(output_folder, fname), "w")
        for key_name in parameters_dict:
            if itype == 1:
                f.write("{parameter_name} = {parameter_value}\n".format(
                    parameter_name=key_name,
                    parameter_value=parameters_dict[key_name]))
        f.close()

        print("\U0001F375  Output input parameter files to {}...".format(
                                                                output_folder))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
            description='\U0000269B Welcome to dilepton parameter master',
            formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument('-path', '--path', metavar='',
                        type=str, default='.',
                        help='output folder path')
    parser.add_argument('-par', '--par_dict', metavar='',
                        type=str, default='parameters_dict_user',
                        help='user-defined parameter dictionary filename')

    args = parser.parse_args()

    update_parameters_dict(path.abspath(args.par_dict))
    output_parameters_to_files(args.path)


