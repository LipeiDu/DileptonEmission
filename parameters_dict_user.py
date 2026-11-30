"""Portable analytic-equilibrium example for the parameter-file generator.

Generate parameters.dat with config/parameters_dict_master.py. These overrides
select a small dilepton calculation without external rate tables; provide your
own MUSIC evolution and choose settings appropriate to the intended physics.
"""

dilepton_dict = {
    "hydro_flag": 2,
    "dilepton_emission_rate": 0,
    "test_code_flag": 0,
    "differential_flag": 0,
    "use_running_coupling": 0,
    "nlo_momentum_extrapolation": 1,
    "include_shearvisc_deltaf": 0,
    "include_baryondiff_deltaf": 0,
    "turn_on_muB": 0,
    "nm": 3,
    "np": 8,
    "nphi": 24,
    "nrapidity": 1,
    "norder": 3,
    "photon_q_i": 0.4,
    "photon_q_f": 2.0,
    "photon_y_i": 0.0,
    "photon_y_f": 0.0,
    "dilepton_mass_i": 0.4,
    "dilepton_mass_f": 1.2,
}
