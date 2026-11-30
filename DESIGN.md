# DileptonEmission design

## 1. Purpose and scope

`DileptonEmission` converts a relativistic hydrodynamic evolution from MUSIC into thermal dilepton spectra and flow harmonics. The active executable reads a sparse binary MUSIC evolution, evaluates a QGP dilepton emission rate in each accepted fluid cell for every requested momentum point, integrates those contributions over space-time, and writes text tables under `results/`.

The project was adapted from a thermal-photon emission interface. Class, method and some parameter names say “photon” (for example `PhotonEmission`, `photon_q_i`): thermal dileptons are produced by virtual photons, and the code treats them as photons with an invariant mass. The observables are dilepton spectra and harmonics.

This document describes the behavior of the code as it exists in this repository. It distinguishes the active path from older or currently unreachable infrastructure.

## 2. System context

The program sits between a MUSIC hydrodynamic calculation and downstream physics analysis:

```mermaid
flowchart LR
    A["MUSIC binary evolution"] --> B["Hydroinfo_MUSIC"]
    C["parameters.dat"] --> D["ParameterReader"]
    E["QGP NLO and coupling tables"] --> F["ThermalPhoton rate model"]
    B --> G["PhotonEmission integrator"]
    D --> G
    D --> F
    F --> G
    G --> H["Spectra and flow .dat files"]
    H --> I["hdf5_zip_results.py"]
    I --> J["Compressed event HDF5 file"]
```

Required runtime inputs for the active path are:

- `parameters.dat` in the process working directory.
- `results/evolution_all_xyeta.dat`, in the newer MUSIC binary format.
- `ph_rates/rate_QGP_NLO_total_eqrate.dat` and `ph_rates/table_Coupling_clipped.dat` when the NLO rate is selected.
- An existing writable `results/` directory.

The active program does not read `results/music_input`; that file is used only by older MUSIC reader modes.

## 3. Repository layout

| Path | Responsibility | Active status |
| --- | --- | --- |
| `src/main.cpp` | Process entry point and top-level orchestration | Active |
| `src/PhotonEmission.*` | Hydrodynamic cell loop, kinematics, reductions, spectra, harmonics, and top-level output | Active |
| `src/ThermalPhoton.*` | Momentum grids, rate dispatch, differential accumulators, and differential output | Active |
| `src/QGP_LO_analytic.*` | Simple analytic QGP rate | Selectable |
| `src/QGP_LO.*` | Finite-baryon LO rate with shear and diffusion corrections | Selectable |
| `src/QGP_NLO.*` | Tabulated resummed NLO equilibrium rate and running coupling | Default |
| `src/Hydroinfo_MUSIC.*` | Readers for several MUSIC formats and hydrodynamic cell storage | Mode 12 is active |
| `src/data_struct.h` | Physical constants and hydrodynamic cell representations | Active |
| `src/tensor_trans.*` | Lorentz boosts and tensor/vector transforms | Partly active |
| `src/gauss_quadrature.*` | Gaussian quadrature generation and trapezoidal weights | Active |
| `src/Arsenal.*` | Interpolation, parsing, allocation, and numerical utility functions | Active |
| `src/Hydroinfo_h5.*` | Gridded HDF5 hydro reader/writer | Compiled, not reachable from `main` |
| `src/Table2D.*` | Two-dimensional table wrapper | Compiled, not used by active rates |
| `ph_rates/` | NLO spectral and running-coupling tables | Used by rate selector 2; selectors 0/1 use formulas |
| `config/parameters_dict_master.py` | Default numeric parameters and file generator | Optional input preparation |
| `parameters_dict_user.py` | Portable analytic-equilibrium overrides | Optional input preparation |
| `hdf5_zip_results.py` | Packs selected result tables into compressed HDF5 and removes the packed text files | Operational tooling |
| `notebooks/` | Publication model plots, compact reference CSVs and optional user-output analysis | Python analysis; independent of CTest |

## 4. Runtime architecture

### 4.1 Entry point

`main.cpp` performs the following sequence:

1. Read `parameters.dat` with `ParameterReader`.
2. Apply command-line overrides. Each override must be a single shell argument of the form `name=value`.
3. Validate that `hydro_flag` is 2.
4. Construct `PhotonEmission`, which reads most physics/grid settings, creates the chosen rate object, and allocates output arrays.
5. Construct `Hydroinfo_MUSIC` and call `readHydroData(12, 1)`.
6. Integrate all accepted hydrodynamic cells.
7. Derive spectra and harmonic coefficients, then write output files.

The MUSIC file provides the space-time rapidity grid used for cell integration.

### 4.2 Component relationships

```mermaid
classDiagram
    class ParameterReader {
      +readFromFile(filename)
      +readFromArguments(argc, argv)
      +getVal(name)
    }
    class Hydroinfo_MUSIC {
      -vector~fluidCell_3D_new~ lattice_new_
      +readHydroData(whichHydro, skip)
      +get_hydro_cell_info_3d(id, cell)
    }
    class PhotonEmission {
      -unique_ptr~ThermalPhoton~ dilepton_QGP_thermal
      +calPhotonemission_3d(hydro)
      +calPhoton_total_Spvn()
      +outputPhoton_total_SpMatrix_and_SpvnpT()
    }
    class ThermalPhoton {
      +getPhotonemissionRate(...)
      +calThermalPhotonemission_3d(...)
      +calPhoton_Spectra_dTdtau()
      +calPhoton_Spvn_dTdtau()
    }
    class QGP_LO_analytic
    class QGP_LO
    class QGP_NLO

    PhotonEmission --> ParameterReader
    PhotonEmission --> Hydroinfo_MUSIC
    PhotonEmission *-- ThermalPhoton
    ThermalPhoton <|-- QGP_LO_analytic
    ThermalPhoton <|-- QGP_LO
    ThermalPhoton <|-- QGP_NLO
```

`PhotonEmission` is the application service and accumulator. `ThermalPhoton` is both the rate-model base class and a second owner of differential-analysis arrays. The three QGP subclasses select the physical rate implementation through virtual `FiniteBaryonRates`, except that the NLO path is enabled by a table flag and dispatched by the base class itself.

## 5. Hydrodynamic input

### 5.1 Active MUSIC mode 12

Mode 12 reads `results/evolution_all_xyeta.dat` as native-endian 32-bit floating-point values. The first 16 floats are a header:

| Index | Meaning |
| ---: | --- |
| 0 | Initial proper time `tau0` |
| 1 | Proper-time spacing `dtau` |
| 2 | Number of transverse x/y grid points |
| 3 | Transverse spacing `dx` |
| 4 | Transverse extent; absolute value becomes `xmax` |
| 8 | Number of space-time-rapidity points |
| 9 | Rapidity spacing `deta` |
| 10 | Rapidity extent; absolute value becomes `eta_max` |
| 11 | Baryon-density fields present |
| 12 | Shear-stress fields present |
| 13 | Bulk-pressure field present |
| 14 | Baryon-diffusion fields present |
| 15 | Number of floats in each cell record |

Each following cell begins with:

`itau, ix, iy, ieta, energy_density, pressure, temperature, cs2, ux, uy, ueta`

Optional fields follow in this order:

1. `rhoB, muB` when baryon density is enabled.
2. `pi11, pi12, pi13, pi22, pi23` when shear is enabled.
3. `bulkPi` when bulk viscosity is enabled.
4. `qx, qy, qeta` when baryon diffusion is enabled.

The reader stores records in `std::vector<fluidCell_3D_new>`. It also builds a dense index map for interpolation routines, although the active emission path iterates the sparse vector directly and does not use that map.

### 5.2 Cell acceptance and phase selection

For each stored cell, `PhotonEmission` computes

- `tau = tau0 + itau * dtau`,
- `eta = -eta_max + ieta * deta`, and
- the Milne volume element `tau * dtau * dx^2 * deta`, including the reader's skip factors.

A cell is rejected when its temperature is below `T_dec` or when `abs(eta) > ETAmax`. The absolute-value comparison is required because `ETAmax` specifies a symmetric magnitude acceptance.

The QGP switching temperature is calculated per cell as

`T_sw(muB) = 0.166 - 0.139 muB^2 - 0.053 muB^4`.

Only cells with `T > T_sw(muB)` emit. There is no hadron-gas emission branch or interpolation between phases.

## 6. Momentum grids and numerical integration

`ThermalPhoton` owns the dilepton kinematic grids:

- `pT` and azimuth `phi` use Gauss-Legendre quadrature over their configured intervals.
- Momentum rapidity `y` uses an evenly spaced grid and trapezoidal weights when more than one point is requested. A one-point grid receives unit weight. Multi-point spectra are averages over the observed-rapidity interval, not interval-integrated yields.
- Invariant mass `M` is either evenly spaced or logarithmically spaced. Mass values are sample points; the program does not numerically integrate over mass.

For every accepted hydrodynamic cell, the hot loop has complexity

`O(Ncells * Ny * Nphi * NpT * NM)`.

For each kinematic point, the program:

1. Forms the dilepton four-momentum in the lab frame and in Milne coordinates.
2. Reconstructs the missing shear-stress components using orthogonality and tracelessness constraints.
3. Converts the cell flow to Minkowski coordinates.
4. Builds the Lorentz boost from the lab frame to the local rest frame.
5. Computes the local-rest-frame energy and momentum magnitude.
6. Contracts the momentum with the shear tensor and diffusion current.
7. Evaluates the selected rate and multiplies it by the cell volume.
8. Accumulates equilibrium, transverse/longitudinal, viscous, diffusion, and total channels.

The code uses `hbarC = 0.19733 GeV fm` to convert the rate to the expected mixed natural/femtometer units.

## 7. Emission-rate models

The `dilepton_emission_rate` setting selects one implementation:

| Value | Implementation | Characteristics |
| ---: | --- | --- |
| 0 | `QGP_LO_analytic` | Compact analytic expression based on PRC 93, 044902 (2016); equilibrium only |
| 1 | `QGP_LO` | Finite-`muB` LO spectral rate; can compute shear and baryon-diffusion corrections |
| 2 | `QGP_NLO` | Resummed NLO transverse/longitudinal spectral functions from a four-dimensional table |

### NLO tables

The NLO table axes are `alpha_s`, `muB/T`, `M/T`, and `k/T`; stored values are transverse and longitudinal spectral functions divided by `T^2`. The runtime performs four-dimensional multilinear interpolation and reconstructs

`rate_total = 2 * rate_T + rate_L`.

Outside the table:

- below the mass range, the rate blends toward an AMY approximation;
- above the mass range, it uses an OPE approximation;
- below the coupling range, it blends toward LO;
- beyond the momentum range, it extrapolates linearly when `nlo_momentum_extrapolation=1` (the shipped value) and stops with an error when it is 0 or missing;
- above the coupling range, outside the chemical-potential range, or outside the running-coupling scale range, it stops with an error.

Table lookups use the baryon argument muB/T; the analytic LO, AMY and OPE formulas use the quark chemical potential muB/(3T). Coordinates within roundoff of a table edge are snapped to it. The [rate-table guide](tests/README.md#local-spectral-tables-and-rate-domains) gives the exact rules.

When `use_running_coupling == 1`, the scale is

`Q = sqrt(M^2 + 4 pi^2 T^2 + muB^2 / 9)`

and `alpha_s(Q)` is linearly interpolated from `table_Coupling_clipped.dat` using `Lambda_QCD = 0.343 GeV`.

The NLO path currently sets neither a shear correction nor a diffusion correction. Therefore, with rate model 2, the files labeled `visc` and `diff` contain the equilibrium spectrum, and `tot` is also equilibrium. The correction flags affect the LO model, not the NLO table path; setting them with rate model 2 prints a warning.

### Channel semantics

The accumulated channel names mean:

- `eq`: equilibrium contribution.
- `eqT` and `eqL`: transverse and longitudinal equilibrium components when supplied by the model.
- `visc`: equilibrium plus the shear correction, not the correction alone.
- `diff`: equilibrium plus the diffusion correction, not the correction alone.
- `tot`: equilibrium plus shear and diffusion corrections.

Bulk pressure is read and passed through the API, but the active emission-rate implementations do not add a bulk-viscous contribution.

## 8. Parallelism and memory model

OpenMP parallelizes the hydrodynamic-cell loop. Cells are assigned cyclically by thread slot (`cell_id = slot + local_index * thread_count`). Each slot writes to a private slice of flattened accumulation arrays, avoiding atomics in the hot loop. A second parallel pass sums the per-slot arrays into the final spectra.

This design trades memory for low-contention writes. Without differential output, the principal thread-local storage is proportional to

`6 * threads * Ny * Nphi * NpT * NM` doubles.

With `differential_flag == 1`, four additional thread-local arrays scale as

`4 * NT * Ntau * threads * Ny * Nphi * NpT * NM` doubles.

The same four six-dimensional differential spectra are also allocated once in both `PhotonEmission` and `ThermalPhoton`. A useful leading-order estimate for differential storage is therefore

`8 bytes * (8 + 4 * threads) * NT * Ntau * NM * NpT * Nphi * Ny`.

For a large grid (`NT=50`, `Ntau=100`, `NM=10`, `NpT=20`, `Nphi=40`, `Ny=7`, 40 threads), this term alone is approximately 376 GB before allocator overhead and other arrays. Thread count is therefore both a performance parameter and a dominant memory parameter.

The multidimensional arrays are manually allocated pointer trees by `Arsenal`. This makes ownership and dimensions implicit and produces substantial allocation overhead for large differential grids.

## 9. Derived observables

After the cell loop, `calPhoton_total_Spvn` integrates over azimuth and momentum rapidity. It produces:

- `dN / (2 pi pT dpT M dM dy)` as a function of mass and transverse momentum.
- `dN / (dM dy)` after integrating over transverse momentum.
- Cosine and sine Fourier components at each `(M, pT)`.
- Transverse-momentum-integrated Fourier components for each mass.

The code reports each harmonic as `(cosine component, sine component, magnitude)`, where magnitude is the Euclidean norm of the two components. `norder` is an exclusive upper bound: with `norder = 3`, stored orders are 0, 1, and 2, while most differential output prints orders 1 and 2. A harmonic whose normalization yield is zero or nonfinite is defined as zero. For finite nonzero yields, normalization uses the yield without an additive constant, including temperature/time bins.

When differential output is enabled, the cell contributions are binned by temperature and proper time. The configured numbers of bins are used, but the active path replaces the configured temperature/time bounds with the minimum/maximum read from the hydro file (expanded by one `dtau` for time).

## 10. Outputs

All native outputs are whitespace-separated text under `results/`. No column header is written.

The always-generated `Total_dilepton_*` families are:

| Suffix | Content |
| --- | --- |
| `*_SpMatrix.dat` | Azimuth-by-`pT` spectra, repeated for each invariant mass |
| `*_Spvn.dat` | `M`, `pT`, spectrum, then differential harmonic components |
| `*_Spvn_inte.dat` | `M`, mass-differential yield, then `pT`-integrated harmonics |
| `*_eq_TL_*.dat` | Separate transverse and longitudinal equilibrium pieces |

Separate `eq`, `visc`, `diff`, and `tot` files are emitted.

With `differential_flag == 1`, `QGP_<model>_total_*` files add spectra, yields, and harmonics binned in:

- temperature and proper time,
- temperature only, and
- proper time only.

Joint spectrum rows contain T, tau and the pT samples, in temperature/time/mass order. Joint mass-yield rows contain T, tau and one contribution per mass. Marginal rows contain the corresponding coordinate and contributions per mass. Stored yields are contributions per bin; sum them without applying bin widths again. Harmonics are signed cosine/sine components normalized by each bin yield, with empty-bin components zero.

`hdf5_zip_results.py EVENT_ID` requires inclusive `Total_dilepton_*.dat` tables and includes any `QGP_*.dat` decomposition tables. It writes each table as a gzip-compressed dataset, places the completed archive at `results/dilepton_results_EVENT_ID.h5`, and then deletes the packed text files. If conversion fails before the archive is complete, the text files and any previous archive are preserved.

## 11. Configuration model

`ParameterReader` accepts numeric values only. Parameter names are trimmed and compared case-insensitively. Later assignments overwrite earlier ones, so command-line values override `parameters.dat`. After configuration, `main` warns about any supplied name that was never read, except the legacy keys listed below and decomposition bin counts supplied for inclusive output.

On/off switches (`turn_on_muB`, `turn_off_transverse_flow`, `test_code_flag`, `use_logarithmic_mass_grid`, `use_running_coupling`, `include_shearvisc_deltaf`, `include_baryondiff_deltaf`, `nlo_momentum_extrapolation`) accept only 0 or 1. With `differential_flag=1`, `PhotonEmission` requires integer `nTcut` and `n_tau_cut` of at least 2 before allocating the decomposition arrays. `ThermalPhoton` requires `nm`, `np`, `nphi`, `nrapidity` and `norder` to be positive integers. Kinematic ranges must be ordered and pT and mass bounds must be nonnegative. A logarithmic mass grid needs a positive lower bound, and a one-point grid samples `dilepton_mass_i`.

The Python configuration workflow merges dictionaries in this order:

1. Defaults from `config/parameters_dict_master.py`.
2. Keys from the selected user Python module.
3. Serialization to an event-local `parameters.dat`.

Other points:

- `hydro_flag` must be 2; the reader mode is fixed to MUSIC mode 12.
- `differential_flag=0` (the shipped default) gives inclusive output and ignores `nTcut` and `n_tau_cut`; `differential_flag=1` adds the temperature/proper-time decomposition, whose bounds come from the hydro file.
- Keys from older parameter files are accepted but have no effect: `hydro_nskip_tau`, `neta`, `eta_i`, `eta_f`, `Xmin`, `Ymin`, `dx`, `dy`, `dTau`, `T_sw_high`, `T_sw_low`, `tau_start`, `tau_end`, `T_cuthigh`, `T_cutlow`, `HydroinfoVisflag`, `HydroinfoBuffersize` and `calHGIdFlag`. The MUSIC file supplies the space-time grid, and the switching temperature follows the curve in §5.2.

## 12. Build and execution

The maintained build description is CMake:

```bash
cmake -S . -B build
cmake --build build --parallel
ctest --test-dir build --output-on-failure
```

The build requires a C++11 compiler, HDF5, GSL and OpenMP; CMake links OpenMP through its imported target. The shared library and executable are created under `build/src/` and are run from the build tree. All runtime paths are relative to the working directory, so run from a prepared directory as described in [RUNNING.md](RUNNING.md#prepare-a-run-directory).

## 13. Inactive components

The repository retains substantial infrastructure inherited from the photon interface:

- `Hydroinfo_MUSIC` modes 6, 8, 9, 10, and 11.
- `HydroinfoH5`, including gridded HDF5 buffering and trilinear interpolation.
- The `Table2D` wrapper, outside the active analytic/NLO rate implementations.
- Commented-out per-channel spectrum routines.

These C++ interfaces compile as part of the shared library but are not selected by the current executable. Additional emission channels require rate data or formulas, an entry-point path and integration tests.

## 14. Scope and limitations

- The executable computes QGP dilepton emission only: there is no hadron-gas emission and no real-photon output.
- The NLO rate is equilibrium only. Transverse/longitudinal output is meaningful only for rate models that supply those components.
- Rate continuations outside the NLO table are approximations; their rules are in [the rate-table guide](tests/README.md#local-spectral-tables-and-rate-domains). The tests check the implementation of interpolation and continuation formulas, not the physics of the rates themselves.
- Input checks cover file format (finite values, grid indices, record lengths), not physical consistency of the evolution.
- Memory use is dominated by per-thread copies of the spectra (§8). Output files have no column headers; their layouts are given in §10.

## 15. Extension points

### Add a rate model

For an analytic model, derive from `ThermalPhoton`, override `FiniteBaryonRates`, add the source to `src/CMakeLists.txt`, and add a validated selector branch in `PhotonEmission::InitializePhotonEmissionRateTables`. Initialize every output reference on every path.

For a tabulated model, prefer encapsulating table loading and interpolation inside the derived class rather than adding another base-class flag. Validate all axes and define a documented extrapolation policy.

### Add a hydro source

Introduce a typed interface that exposes grid metadata and iteration over `fluidCell_3D_new` records. `PhotonEmission::calPhotonemission_3d` currently takes `void*` and immediately casts it to `Hydroinfo_MUSIC`; replacing that with an interface would make alternate readers reachable without unsafe casts.

### Add an observable

Accumulate it at one of two levels:

- Per cell and kinematic point inside `calPhotonemission_3d` when it depends on local hydro fields.
- After the cell reduction in `calPhoton_total_Spvn` when it is derived only from the final spectrum.

Avoid adding another full-rank per-thread array unless its memory scaling has been measured for production grid sizes.
