# Numerical publication references

These compact tables provide the model values needed by the notebooks. They contain spectra, charged multiplicities and hydro temperature moments, with no raw evolution or particle-event files. They are publication reference data; executing a notebook analyzes those values and does not calculate new emission.

## Sources

- J. Churchill, L. Du, C. Gale, G. Jackson and S. Jeon, [Dilepton production at next-to-leading order and intermediate invariant-mass observables](https://doi.org/10.1103/PhysRevC.109.044915), Phys. Rev. C **109**, 044915 (2024), [arXiv:2311.06675v3](https://arxiv.org/abs/2311.06675v3).
- J. Churchill, L. Du, C. Gale, G. Jackson and S. Jeon, [Virtual Photons Shed Light on the Early Temperature of Dense QCD Matter](https://doi.org/10.1103/PhysRevLett.132.172301), Phys. Rev. Lett. **132**, 172301 (2024), [arXiv:2311.06951v2](https://arxiv.org/abs/2311.06951v2).

Please cite the corresponding publication when using its numerical reference values. No experimental STAR points or cocktail estimates are supplied here.

## Files and columns

| File | Rows | Columns and units |
| --- | ---: | --- |
| `nlo_mass_spectra.csv` | 60 | `energy_GeV`, `centrality`, `scenario`, `mass_GeV`, `dN_dM_dy` [GeV^-1] |
| `centrality_mass_spectra.csv` | 640 | `energy_GeV`, `centrality`, `mass_GeV`, `dN_dM_dy` [GeV^-1] |
| `charged_multiplicities.csv` | 64 | `energy_GeV`, `centrality`, `dNch_dy` [dimensionless] |
| `hydro_temperatures.csv` | 8 | `energy_GeV`, `centrality`, initial/final `temperature_GeV` and `spread_GeV` |
| `publication_settings.json` | — | Common rate/momentum/acceptance settings for the reference spectra |

The spectra have ten geometric mass samples from 0.1 to 3 GeV. Mass nodes are points, not bin edges. Their stored coordinates and yields retain the numerical output precision. `centrality` is a percent range encoded as `00_10` through `70_80`. `40_50` means 40–50%, not two independent coordinates.

The NLO scenarios for PRC Fig. 9 are:

| `scenario` | Definition |
| --- | --- |
| `finite_muB_window` | Chemical potential retained in rate; seven-node observed-y average in [-1,1] |
| `zero_muB_rate_window` | Chemical potential set to zero in rate, same background and observed-y window |
| `finite_muB_midrapidity` | Chemical potential retained in rate; one observed-y node at zero |

The centrality table for the thermometer uses the finite-muB window result at eight energies: 7.7, 19.6, 27, 39, 54.4, 62.4, 130 and 200 GeV. The model energy is 19.6 GeV even where a published experimental legend uses 19 GeV. These are equilibrium QGP contributions; hadronic emission, cocktails and experimental acceptance filtering are not added.

## Measures and normalization

`dN_dM_dy` is per unit observed rapidity. Window values are trapezoidal averages over [-1,1], with no additional factor of two. Source space-time rapidity and observed momentum rapidity are different coordinates.

The 0–80% model spectrum is the equal average of eight 10%-wide centrality spectra. Normalize that average by the average of their `dNch_dy` values: use a ratio of averages, not the mean of individually normalized spectra. The charged estimator sums pi+, pi-, K+, K-, p and pbar midrapidity yields, using the center rapidity row of the pT=0.01–10 GeV species tables in the published analysis. It is not the separate all-charged-hadron output channel. Multiplication by 0.02 GeV converts a per-GeV spectrum to yield per 20 MeV. The figure's display offsets are not part of the CSV values.

Hydro temperature means/spreads are the published 40–50% reference moments, rounded to the precision used in the figure analysis. The spread columns represent spatial standard deviations, not standard errors on an ensemble. The dilepton temperatures and fit errors are recomputed by the notebook; they are not stored as independent hydro measurements.

## Fit convention

Select the original samples satisfying 0.8 <= M <= 3 GeV, giving four nodes: 0.9654894, 1.408874, 2.055875 and 3.0 GeV. Fit `log[(dN/dMdy)*M^(-3/2)] = a*M + b` without weights; `Teff=-1/a`. The fit uncertainty uses SciPy's default residual-scaled covariance, `sqrt(cov[a,a])/a^2`. No interpolation or alternate mass window is introduced. Fit the averaged spectrum for a 0–80% temperature; averaging fitted centrality temperatures is a different observable.
