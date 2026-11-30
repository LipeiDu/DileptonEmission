# Changes

## Since the 2024 version

These changes matter if you used the code before this release.

### Published results

In every published calculation we reran, the invariant-mass spectra are unchanged. With `nlo_momentum_extrapolation = 1`, the current code reproduces all six NLO spectra in Fig. 9 of [Phys. Rev. C 109, 044915](https://doi.org/10.1103/PhysRevC.109.044915) (40–50% Au+Au at 7.7 and 19.6 GeV, all 60 mass points) to the precision of the stored output, with identical fitted temperatures. A separate rerun of a 20–30% Au+Au event at 7.7 GeV reproduced its inclusive mass and pT spectra and integrated v2 at saved precision. In that event, the corrected seven-node temperature/time decomposition changed the shape of the emission-temperature profile and raised its yield-weighted mean bin temperature by about 3–5 MeV.

### Results that can change

- **Space-time rapidity cut.** `ETAmax` now bounds |eta_s| on both sides. Previously only cells at positive eta_s were cut. Results change only when `ETAmax` is smaller than the extent of the hydro grid.
- **Temperature/time decomposition with several rapidity points.** The rapidity weights in the binned mass yields are now applied per point; previously they accumulated, which distorted the binned yields when `nrapidity > 1`. The binned harmonics are now normalized without an additive offset, which biased very small bins. Inclusive spectra are unaffected.
- **NLO rate at finite baryon chemical potential.** Near the low-mass and low-coupling edges of the NLO table, the continuation now uses the correct baryon chemical-potential argument. This can change local rates in those regions when muB > 0.

### Behaviour

- **NLO table edges.** Unsupported rate coordinates now stop the run with an error. The low-mass, high-mass and low-coupling continuations remain available. The supplied `parameters.dat` sets `nlo_momentum_extrapolation = 1` to extend the nearest momentum interval linearly, as in the published replays above. Add this setting when migrating inputs that relied on implicit momentum extrapolation.
- **Input checks.** MUSIC files, rate tables and parameter values are checked before the calculation starts; invalid input stops the run with a message. Unrecognized parameter names produce a warning.
- **Defaults.** The supplied `parameters.dat` now has the temperature/time decomposition off (`differential_flag = 0`). Settings that had no effect were removed from it; older files containing them still work.
- **Output errors.** A run whose output files cannot be written now stops with an error instead of finishing silently without results.
- **Zero yield.** Harmonics are reported as zero when the corresponding yield is zero, instead of dividing by zero.
- **Output format.** `*_SpdTdtau_visc.dat` now starts each row with the temperature and proper-time columns, like the other decomposition files.

### Build and repository

- CMake is the only supported build; it requires OpenMP. Tests run with `ctest` (see [RUNNING.md](RUNNING.md)).
- Added the test suite, design and run guides, and the publication notebooks.
- Removed cluster-specific job scripts and the unused photon and hadron-gas rate tables.
