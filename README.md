# DileptonEmission

**AI assistance.** The main code structure was developed before the widespread use of generative AI coding tools. More recent maintenance—including code refinements, optimization, numerical validation, tests, documentation and plotting examples—has benefited from AI assistance.

DileptonEmission computes thermal dilepton spectra and flow harmonics from MUSIC hydrodynamic evolution. It is adapted from the [photon-emission hydro interface](https://github.com/chunshen1987/photonEmission_hydroInterface). It supports analytic, finite-baryon-density LO and tabulated NLO QGP dilepton rates. Because thermal dileptons come from virtual photons, the code's classes and some parameters use “photon” names. Hadron-gas and real-photon emission are not included.

**License.** Lipei Du's contributions are licensed under GPL-3.0-or-later. The full distribution's upstream licensing permissions remain under review. See [licensing scope and third-party notices](LICENSING.md) and the [license text](LICENSE).

**Citation and acknowledgment.** If you use this code in research, please cite both [Phys. Rev. C 109, 044915 (2024)](https://doi.org/10.1103/PhysRevC.109.044915) and [Phys. Rev. Lett. 132, 172301 (2024)](https://doi.org/10.1103/PhysRevLett.132.172301), and acknowledge **DileptonEmission** by name or include a link to [the code repository](https://github.com/LipeiDu/DileptonEmission). [Full references and additional relevant studies](#relevant-studies) are listed below.

## Build and test

Install a C++11 compiler with OpenMP, CMake 3.12 or newer (3.20 for the `ctest --test-dir` command below), and the HDF5 and GSL development libraries. Python 3.9 or newer enables the generated-input tests. On macOS with Apple Clang, install `libomp` and add `-DOpenMP_ROOT=$(brew --prefix libomp)` to the first command; see [the run guide](RUNNING.md#build-and-test) for other toolchains.

```bash
cmake -S . -B build -DBUILD_TESTING=ON
cmake --build build --parallel 4
ctest --test-dir build --output-on-failure
```

The 47 tests run the executable on small generated inputs and compare with independent analytic references. They need no event data or Python packages; see [what they cover](tests/README.md).

## Publication notebooks

The [publication notebooks](notebooks/README.md) recreate the NLO mass spectra and ratios, normalized thermal model curves, and virtual-photon temperature comparison from the papers below. Compact numerical reference tables are included, so the notebooks run without cluster access or evolution files. They also accept spectra from your own calculations. Analysis dependencies are separate from the standard-library-only executable tests.

![Publication mass-spectrum example](notebooks/previews/nlo_mass_spectra.png)

The example shows 40–50% Au+Au at 7.7 and 19.6 GeV. The curves distinguish observed-rapidity acceptance and the chemical potential used in the rate; lower panels give ratios to the finite-chemical-potential window result. The notebooks explain the measures, normalization and fit procedure.

## Run a calculation

Prepare a working directory containing `parameters.dat`, the required rate tables under `ph_rates/`, and the MUSIC mode-12 binary evolution at `results/evolution_all_xyeta.dat`. Then run the built executable from that working directory:

```bash
OMP_NUM_THREADS=4 /absolute/path/to/build/src/dilepton_emission.e
```

Results are written to `results/`. Arguments such as `ETAmax=1.5` override `parameters.dat`. Set `differential_flag=1` to also bin the emission in temperature and proper time (this needs more memory).

- [Build, input preparation and batch use](RUNNING.md)
- [Numerical conventions, architecture and output formats](DESIGN.md)
- [Executable tests and validation figures](tests/README.md)
- [Publication plots, data definitions and notebook instructions](notebooks/README.md)
- [Changes since the 2024 version](CHANGES.md)

For batch execution, use the same prepared run directory and executable command inside a scheduler script configured for your computing environment.

## Relevant studies

Selected relevant studies by L. Du and collaborators are listed below. This is not a complete bibliography of work using DileptonEmission: the code has also been used in studies without L. Du on the author list.

- **Dilepton production at next-to-leading order and intermediate invariant-mass observables**\
  J. Churchill, **L. Du**, C. Gale, G. Jackson, S. Jeon, *Phys. Rev. C* **109**, 044915 (2024) · [arXiv:2311.06675](https://arxiv.org/abs/2311.06675) · [DOI](https://doi.org/10.1103/PhysRevC.109.044915)

- **Virtual Photons Shed Light on the Early Temperature of Dense QCD Matter**\
  J. Churchill, **L. Du**, C. Gale, G. Jackson, S. Jeon, *Phys. Rev. Lett.* **132**, 172301 (2024) · [arXiv:2311.06951](https://arxiv.org/abs/2311.06951) · [DOI](https://doi.org/10.1103/PhysRevLett.132.172301)

- **Probing the equilibration of the QCD matter created in heavy-ion collisions with dileptons**\
  X.-Y. Wu, **L. Du**, C. Gale, S. Jeon, *Phys. Rev. C* **110**, 054904 (2024) · [arXiv:2407.04156](https://arxiv.org/abs/2407.04156) · [DOI](https://doi.org/10.1103/PhysRevC.110.054904)

- **Multimessenger study of baryon-charged QCD matter in heavy-ion collisions**\
  **L. Du**, *Phys. Lett. B* **861**, 139270 (2025) · [arXiv:2408.08501](https://arxiv.org/abs/2408.08501) · [DOI](https://doi.org/10.1016/j.physletb.2025.139270)

- **Electromagnetic Tomography of Radial Flow in the Quark-Gluon Plasma**\
  **L. Du**, U. Heinz, *Phys. Rev. Lett.* **136**, 102301 (2026) · [arXiv:2505.20752](https://arxiv.org/abs/2505.20752) · [DOI](https://doi.org/10.1103/ptyq-cs9m)
