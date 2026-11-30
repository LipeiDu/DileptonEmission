# Publication figures

These notebooks recreate selected published model plots using compact numerical reference tables. They also accept spectra from your own DileptonEmission runs. No cluster account, raw evolution file, HDF5 package or data download is required for the reference figures.

| Notebook | Figures and calculations |
| --- | --- |
| [NLO mass spectra](01_nlo_mass_spectra.ipynb) | PRC 109, 044915, Fig. 9: 40–50% Au+Au spectra and ratios at 7.7/19.6 GeV; finite/zero chemical potential in the rate and window/midrapidity acceptance |
| [Virtual-photon thermometer](02_dilepton_thermometer.ipynb) | PRL 132, 172301, Fig. 2 model curves and Fig. 3 temperature comparison: centrality averaging, charged normalization, mass-spectrum fits and hydro temperature moments |

The temperature notebook includes the model results and hydro reference points; it does not redistribute the STAR experimental points or cocktail estimates. The figures reproduce the numerical content rather than the papers' typography. See [data definitions and citations](data/README.md).

## Run the notebooks

Use Python 3.10 or newer. From the repository root, an isolated environment can be prepared with:

```bash
python3 -m venv .venv
.venv/bin/python -m pip install -r notebooks/requirements.txt
.venv/bin/jupyter lab notebooks
```

Select the environment's Python kernel and run all cells in order. Alternatively, install the requirements into an existing scientific Python environment and launch Jupyter there. The notebooks contain no machine-specific paths. Their reference analysis has been checked with Python 3.12, NumPy 1.26.4, SciPy 1.16.3 and Matplotlib 3.10.8.

Set `SAVE_FIGURES=True` in a notebook to export PNG and vector-PDF figures to `notebooks/figures/`. Generated files and notebook checkpoints are ignored by Git. The previews below are supplied for readers who do not run Jupyter.

## Use your own calculation

The notebooks read the first two columns of an executable mass-spectrum output: `M` and `dN/(dM dy)`. Harmonic columns are retained in the files but not used. The NLO notebook takes `Total_dilepton_eq_Spvn_inte.dat`; the thermometer notebook takes `Total_dilepton_tot_Spvn_inte.dat`. These coincide for equilibrium NLO runs.

- Set `OUTPUT_PATHS` to the text-output files in the notebook's documented mapping.
- Supply all three scenarios at each chosen energy for NLO ratios.
- Supply all eight centralities and corresponding `CHARGED_MULTIPLICITIES` at each chosen energy for the thermometer calculation.
- Use consistent mass nodes, units, observed-rapidity averaging and normalization.

Reference curves remain visible and provided calculations are labeled separately. No missing output is silently replaced by a reference curve or multiplicity. To generate spectra, use [the run guide](../RUNNING.md). Reference grid settings are in [publication_settings.json](data/publication_settings.json); matching settings do not supply the original hydro evolution. The grid uses explicitly selected linear momentum extrapolation (`nlo_momentum_extrapolation=1`). See [its numerical contract](../tests/README.md#optional-momentum-extrapolation).

Notebook execution performs analysis and plotting, not emission or hydro simulation. Implementation checks live in [the test suite](../tests/README.md), which remains independent of these reference tables and notebook dependencies.

## NLO mass spectra

![NLO invariant-mass spectra and acceptance/chemical-potential ratios](previews/nlo_mass_spectra.png)

All curves use the same 40–50% backgrounds. The green curve sets the chemical potential to zero only in the emission rate. The blue curve evaluates observed rapidity at zero; the red and green curves average over seven nodes in |y|<1. Each lower-panel ratio uses the red curve at its own beam energy. Lines connect the sampled masses and do not imply a mass-bin integral.

## Normalized thermal model curves

![Thermal QGP model mass spectra normalized by charged multiplicity](previews/thermometer_mass_spectra.png)

Each spectrum averages eight equal-width centrality bins before dividing by the averaged charged multiplicity. Multiplication by 0.02 GeV gives the yield per 20 MeV. Powers of ten separate energies for display. These are the QGP model curves from the experimental-comparison figure, without experimental points.

## Temperature comparison

![Initial/final hydro temperature and mass-spectrum fitted temperature](previews/thermometer_temperatures.png)

Red and blue points show the published hydro means and spatial spreads for 40–50% centrality. Green points are fitted directly from the four original mass nodes between 0.8 and 3 GeV. Their error bars come from fit covariance and have a different meaning from the hydro spreads. The notebook explains the fit measure, selection and averaging, and can overlay a provided calculation.
