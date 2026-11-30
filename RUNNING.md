# Building and running

## Build and test

The build needs CMake 3.12 or newer; the `ctest --test-dir` command below needs CMake 3.20 (with older versions, run `ctest --output-on-failure` inside `build/`). You also need a C++11 compiler with OpenMP and the HDF5 and GSL development libraries. The tests need Python 3.9 or newer and no extra Python packages.

From the repository root:

```bash
cmake -S . -B build -DBUILD_TESTING=ON
cmake --build build --parallel 4
ctest --test-dir build --output-on-failure
```

This builds `build/src/dilepton_emission.e` and its shared library; run the executable from the build tree. The tests create small inputs in temporary directories and need no collision data. See [tests/README.md](tests/README.md) for what they cover. Use `-DBUILD_TESTING=OFF` to skip them.

**macOS.** Apple Clang needs the OpenMP runtime from Homebrew. Install `libomp` and pass its prefix when configuring:

```bash
cmake -S . -B build -DBUILD_TESTING=ON -DOpenMP_ROOT="$(brew --prefix libomp)"
```

Alternatively, set `CC` and `CXX` to an installed GCC before configuring. For dependencies in non-standard locations, add `-DCMAKE_PREFIX_PATH=/path/to/prefix`. Use a fresh build directory whenever you change compilers, and keep compiler and library architectures consistent.

## Prepare a run directory

The executable reads its inputs relative to the current directory:

```text
run/
  parameters.dat
  ph_rates/                       # NLO tables (rate selector 2 only)
  results/
    evolution_all_xyeta.dat       # MUSIC evolution
```

For example:

```bash
code_dir=/absolute/path/to/DileptonEmission
hydro_file=/absolute/path/to/evolution_all_xyeta.dat
mkdir -p run/results
cp "$code_dir/parameters.dat" run/parameters.dat
ln -s "$code_dir/ph_rates" run/ph_rates
ln -s "$hydro_file" run/results/evolution_all_xyeta.dat
cd run
OMP_NUM_THREADS=4 "$code_dir/build/src/dilepton_emission.e"
```

Outputs are written to `results/`. Any `name=value` argument overrides the file, for example `ETAmax=1.5`; each assignment must be a single shell argument.

## Key settings

The comments in `parameters.dat` describe every setting. The most important:

- **Rate** — `dilepton_emission_rate`: `0` analytic, `1` LO with finite baryon chemical potential, `2` resummed NLO table (the default). Only selector 2 needs `ph_rates/`.
- **Coupling** — fixed `alpha_s`, or `use_running_coupling=1` for `alpha_s(Q)` from the bundled table.
- **NLO momentum range** — `nlo_momentum_extrapolation=1` (the shipped value) extends the NLO table linearly in k/T; see [below](#nlo-momentum-range).
- **Kinematics** — pT, azimuth, observed rapidity and invariant-mass grids (`np`, `nphi`, `nrapidity`, `nm` and their ranges).
- **Cell selection** — `ETAmax` must be nonnegative and bounds |eta_s|. Cells below `T_dec` or below the muB-dependent switching temperature do not emit.
- **Chemical potential** — `turn_on_muB=0` evaluates the rate at muB = 0 while still using the cell's muB for the switching temperature.
- **Corrections** — `include_shearvisc_deltaf` and `include_baryondiff_deltaf` apply to the LO rate only. The NLO rate is equilibrium only and warns if they are set.
- **Decomposition** — `differential_flag=1` additionally bins the emission in temperature and proper time using `nTcut` × `n_tau_cut` bins. It is off by default because its memory grows with the bin counts, the momentum grid and the thread count; see the estimate in [DESIGN.md](DESIGN.md#8-parallelism-and-memory-model).

Start with modest grids, few threads and the decomposition off.

### NLO momentum range

The NLO table covers 0.05 ≤ k/T ≤ 65, where k is the dilepton momentum in the fluid rest frame. Realistic runs leave that range: at low pT, and for cells far from the observed rapidity. With `nlo_momentum_extrapolation=1`, the setting used for the published spectra, the table is extended linearly using its two nearest momentum points. With `0`, or if the key is missing, such a request stops the run with an error naming this setting. Parameter files from earlier versions of the code lack the key, so add `nlo_momentum_extrapolation = 1` to keep their behaviour. The coupling, chemical-potential and running-scale ranges are enforced either way. Details are in the [rate-table guide](tests/README.md#optional-momentum-extrapolation).

### Input checks

The run stops before reading the hydro file if a setting is invalid: grid counts must be positive integers, pT and mass ranges must be ordered and nonnegative, on/off switches must be 0 or 1, and the decomposition needs at least two bins in each direction. A setting the code never reads, usually a misspelling, produces a warning. Keys from older parameter files that no longer affect the run are accepted silently.

The MUSIC reader (`hydro_flag=2`, native-endian float32 mode-12 records) rejects truncated or empty files, nonfinite values, out-of-grid indices and negative temperatures. The rate-table readers reject malformed or incomplete tables. These are format checks; they do not establish that an evolution is physically sensible. File formats are described in [DESIGN.md](DESIGN.md#51-active-music-mode-12) and the [input requirements](tests/README.md#input-file-requirements).

## Optional parameter generator

`config/parameters_dict_master.py` writes a `parameters.dat` from its defaults plus your overrides. The included `parameters_dict_user.py` selects the analytic rate, a small momentum grid and inclusive output, so it needs a MUSIC evolution but no rate tables:

```bash
python3 config/parameters_dict_master.py \
  --par_dict parameters_dict_user.py --path run
```

## Outputs

Results are whitespace-separated `.dat` files without headers:

- `Total_dilepton_*_Spvn_inte.dat` — invariant-mass spectrum dN/(dM dy) and pT-integrated harmonics.
- `Total_dilepton_*_Spvn.dat` — spectrum and harmonics versus M and pT.
- `QGP_*_total_*.dat` — temperature/time decomposition (only with `differential_flag=1`).

If an output file cannot be written (for example, `results/` is read-only or the disk is full), the run stops with an error naming the file.

The `eq`, `visc`, `diff` and `tot` labels mean equilibrium, equilibrium plus shear correction, equilibrium plus diffusion correction, and all combined. With the NLO rate all four are equal. Column layouts are in [DESIGN.md](DESIGN.md#10-outputs).

Masses are sample points; pT and azimuth use Gauss-Legendre quadrature. With one observed-rapidity point the spectrum is at that rapidity; with several it is the average over the rapidity interval.

## Batch jobs and result packing

Use the same run directory and command inside a batch script for your scheduler, with `OMP_NUM_THREADS` matching the allocated cores.

After the calculation finishes, run the packer from the run directory. It needs NumPy and h5py.

```bash
python3 "$code_dir/hdf5_zip_results.py" EVENT_ID
```

It packs the inclusive tables and any decomposition tables into `results/dilepton_results_EVENT_ID.h5`. It **deletes** the packed text files only after the complete archive is in place. Keep copies if you need them.

## Plotting

The [publication notebooks](notebooks/README.md) plot the bundled reference spectra or your own `Total_dilepton_*_Spvn_inte.dat` files, including centrality averaging, multiplicity normalization and temperature fits. Their Python dependencies are listed in `notebooks/requirements.txt` and are not needed to build or test the code.
