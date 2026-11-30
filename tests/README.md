# Executable validation

These tests check the executable and the rate library against independent references, using small generated inputs. (The [publication notebooks](../notebooks/README.md) are a separate analysis workflow.)

- [Coverage and commands](#coverage)
- [Independent references and tolerances](#independent-references-and-tolerances)
- [Figure generation](#generate-validation-figures)
- [Illustrated validation examples](#validation-examples)
- [Local spectral tables and rate domains](#local-spectral-tables-and-rate-domains)

Build the code, then run all CTest groups:

```bash
ctest --test-dir build --output-on-failure
```

`BUILD_TESTING=ON` (the default) registers the groups when Python 3.9 or newer is available. The tests use only the Python standard library. They write small MUSIC mode-12 files to temporary directories and run the real executable; a small linked program (`emission_rate_table_probe`) calls the NLO rate functions directly with generated tables. Test settings come from `fixtures/parameters.dat`, independent of your own `parameters.dat`. No event data or downloaded rate tables are needed.

## Coverage

| Group | Properties |
| --- | --- |
| `emission_executable_properties` (8 tests) | Absolute static-cell normalization; volume scaling and cell additivity; symmetric source-rapidity acceptance; zero-emission harmonics; threading with fewer cells than threads; isotropy/channel semantics; malformed MUSIC rejection; degenerate diagnostic-grid rejection |
| `emission_numerical_properties` (6 tests) | Absolute moving-cell angular/averaged spectra; signed harmonic rotation; joint/marginal mass-yield and harmonic closure; consistent coordinate columns; empty bins and source-scale invariance; separate midpoint-time and source-rapidity convergence |
| `emission_rate_tables` (13 tests) | Multilinear interpolation; finite-baryon continuations; mass/coupling endpoints; strict domains and explicit linear momentum extrapolation; running-scale interpolation/selection; absolute rates and pair thresholds |
| `emission_input_validation` (20 tests) | Malformed MUSIC files and rate tables; failure on unwritable output; parameter values, grid counts, ranges and on/off switches; `turn_on_muB` behaviour; warnings for unused or ignored settings; the shipped `parameters.dat` running for mid- and forward-rapidity cells; momentum-extrapolation setting |

There are 47 tests across these four groups. The input tests also confirm that valid edge cases are accepted, such as zero-temperature cells, large flow velocities, optional hydro fields and comments in tables. The shipped-settings test uses generated rate tables and smaller grids, with all other settings as shipped.

Run each group directly with the executable from your build:

```bash
python3 tests/test_emission_executable.py --executable build/src/dilepton_emission.e
python3 tests/test_numerical_properties.py --executable build/src/dilepton_emission.e
python3 tests/test_rate_tables.py --probe build/emission_rate_table_probe
python3 tests/test_input_validation.py --executable build/src/dilepton_emission.e --probe build/emission_rate_table_probe
```

Each executable run has a 30-second timeout and each CTest group 180 seconds. The source tests use the analytic rate; the input and rate-table tests also exercise the NLO code with generated tables. The tests verify the implementation and its conventions. They do not test the physics of the NLO tables, viscous/diffusion corrections or the QGP–hadron transition, nor make collision predictions.

## Independent references and tolerances

The moving-cell reference evaluates

```text
q.u = sqrt(M^2+pT^2) * [utau*cosh(y-eta_s) - (tau*ueta)*sinh(y-eta_s)]
      - pT * [ux*cos(phi) + uy*sin(phi)]
V4 = tau * dtau * dx^2 * deta_s
```

It evaluates the analytic invariant rate at that energy and multiplies by V4. A composite Simpson integral supplies the azimuth average independently of the executable's boost matrix and Gaussian azimuth quadrature. Inputs are decoded at float32 precision. Rotating the source by angle a must preserve the spectrum and transform each signed harmonic as `(c,s) -> (c*cos(n*a)-s*sin(n*a), s*cos(n*a)+c*sin(n*a))`.

The decomposition test sums joint and marginal bin contributions directly: no extra bin-width factor applies to the stored values. Yield-weighted signed bin harmonics must recover inclusive components. Empty-bin components are zero; nonzero components are invariant under overall source-volume scaling.

The cooling source has `T(tau)=0.4*(0.5/tau)^(1/3)` GeV on `0.5 <= tau <= 2.5` fm/c, unit transverse area and `-2 <= eta_s <= 2`. Time and rapidity refinements are tested separately, holding the other sampled dimension fixed. Each reference integrates only the refined dimension, with 256/512-panel Simpson agreement checked to 1e-7 relative. Finest-grid spectrum errors must be below 0.2% and at least six times smaller than the coarsest-grid errors. This is a controlled manufactured source, not a hydrodynamic solution or a prescription for the time support of a MUSIC event.

Typical ASCII-output comparisons allow 3–10 ppm relative error and up to 3e-8 absolute error for small harmonic components; individual tests state their tolerances explicitly. These are implementation tolerances, not physical error estimates. Positive masses and momenta keep the analytic reference away from singular limiting expressions.

## Generate validation figures

With Matplotlib installed, the numerical suite can save five PNG/vector-PDF pairs and a CSV containing their data:

```bash
python3 tests/test_numerical_properties.py \
  --executable build/src/dilepton_emission.e \
  --figures build/validation-figures
```

The figures show moving-cell model/reference spectra, harmonic rotation, temperature/time-bin closure, and independent time/rapidity convergence. They are generated only when all numerical tests pass. Ordinary CTest runs neither require Matplotlib nor write persistent figure files.


## Validation examples

These figures show the analytic model and generated sources used by the numerical suite. Lines connect sampled reference values; open circles show executable results where both are plotted. They illustrate numerical correctness for these specified fixtures, rather than predictions for a heavy-ion collision. The PNGs below are checked in so they can be viewed without building the code; the command above regenerates them, vector PDFs and their numerical CSV from the current executable. Run that command with `--figures tests/figures` to refresh this gallery.

### Moving fluid cells

![Moving-cell analytic spectrum and executable comparison](figures/moving.png)

At mass M=0.8 GeV and observed rapidity y=0.35, the curves show the spectrum as a function of transverse momentum for four fluid-cell configurations. Each cell has T=0.3 GeV. In the legend, `eta` is the cell's space-time rapidity and `u=(ux,uy,tau*ueta)` lists its dimensionless spatial four-velocity components. The spectrum has units GeV^-4 in the stated measure. Its normalization includes the cell's four-volume, not just the local rate.

Reference lines use a direct evaluation of q.u and an independent azimuth integral. The executable uses its Lorentz-boost and Gaussian-quadrature paths. Overlapping circles and lines check that both routes give the same absolute spectrum for stationary, transversely moving and longitudinally moving cells. The test also checks the full angular spectrum and all three sampled masses.

### Rotation of flow harmonics

![Signed sine harmonics after rotating the source](figures/rotation.png)

The fluid's transverse flow is rotated by 0.47 radians. The lines show the predicted signed sine components of v1 and v2 from the rotation law above; the circles show the rotated executable output. The plot uses M=0.8 GeV. A rotated source changes the orientation of its anisotropy, while preserving the angle-averaged spectrum. The test checks that invariance, both signed cosine/sine components and their pT-integrated counterparts. Agreement tests the harmonic convention and angular integration, not a fitted flow model.

### Temperature/time-bin closure

![Temperature/time-bin sums relative to inclusive mass yield](figures/closure.png)

Each point is the sum of joint temperature/time mass-yield bins divided by the corresponding inclusive yield, minus one. The vertical scale is parts per million: 1 ppm means a relative difference of 1e-6. Values near zero mean that the decomposition preserves the total emission without dropping or duplicating contributions. The one-node case is at y=0; the three- and seven-node cases average over -0.4 <= y <= 0.4. Each ratio uses its own matching acceptance.

The curves are within about 0.06 ppm of zero in this example. Small residuals reflect printed-output precision. The test additionally checks temperature-only and time-only marginals, pT spectra, signed harmonic reconstruction, empty bins, coordinate columns and unchanged inclusive output when decomposition is enabled. The four channel labels coincide here because microscopic corrections are off.

### Refinement in proper time

![Midpoint-time refinement against independent integration](figures/convergence_time.png)

The cooling source described above is sampled at 8, 16 and 32 proper-time midpoints, while its 64 source-rapidity samples stay fixed. The reference integrates time independently while retaining that same discrete rapidity grid. Each curve shows the largest relative spectrum error over the four pT points at one mass. Downward curves show reduced time-discretization error; the finest sample has a maximum error of about 0.0172%. This tests a known smooth cooling profile, rather than establishing a universal time step for MUSIC evolution.

### Refinement in source rapidity

![Source-rapidity refinement against independent integration](figures/convergence_rapidity.png)

Here the source-rapidity grid has 4, 8, 16 and 32 midpoint samples over the same fixed interval, while the 64 proper-time samples stay fixed. The independent reference integrates only source rapidity. The maximum pT error is shown at each mass; the finest grid's largest error is about 0.00237%. Holding the interval fixed separates resolution error from changing the source's size. Individual kinematic points may reach the float32/input or ASCII/output precision floor, so uniform monotonic improvement is not expected indefinitely.


### Local-rate continuation checks

![Generated-table local-rate continuations](figures/rate_continuations.png)

These panels use a generated spectral table with known polynomial values, not an extracted collision spectrum or a physical NLO table. The plotted quantity is the dimensionless combination `(2*rhoT+rhoL)/T^2`, at k/T=3 and three baryon chemical potentials. The left panel crosses the lower mass boundary at M/T=0.25; the right crosses the lower coupling boundary at alpha_s=0.05. Dotted lines mark those boundaries. Above them the curves use the generated table; below them they use the documented AMY or LO blend.

Lines are independently evaluated references and circles are production-library results. The lower panels resolve the relative numerical differences in ppm. Their overlap checks interpolation, continuation weights and baryon/quark chemical-potential conventions. The ordering and magnitudes of these synthetic curves have no interpretation as physical chemical-potential dependence.

Regenerate this figure, its vector PDF and comparison CSV with Matplotlib:

```bash
python3 tests/test_rate_tables.py \
  --probe build/emission_rate_table_probe \
  --figures tests/figures
```

The [rate-table guide](#local-spectral-tables-and-rate-domains) defines endpoint tolerances, supported continuations and rejected coordinates, and explains the finite model step at the upper-mass OPE transition. Tests also cover these properties, running coupling and lepton-pair thresholds beyond the examples plotted here.


## Local spectral tables and rate domains

### Input file requirements

Parameter assignments require one finite numeric value after `=`, optionally followed by a `#` comment. Scientific notation is supported. Empty, malformed, nonfinite and out-of-representation values are rejected rather than converted to zero. Selector values must also satisfy their documented choices. Grid counts (`nm`, `np`, `nphi`, `nrapidity`, `norder`) must be positive integers, and kinematic ranges must be ordered. A supplied name that the executable never reads is reported as a warning rather than an error.

The spectral file starts with one `#` header line, followed by six numeric columns per data row: `alpha_s muB/T M/T k/T rhoT rhoL`. It must describe a complete rectangular grid, ordered with k varying fastest, then M, muB and alpha_s. Duplicate, missing and reordered coordinate rows are rejected. Each axis needs at least two anchors. Coupling, mass and momentum anchors must be positive; signed finite chemical-potential anchors and spectral values are permitted.

The running-coupling file starts with two `#` header lines and has three numeric columns per data row. Scale anchors must be positive and strictly increasing, with at least two rows; the selected coupling in column three must be nonnegative (column two is read but not used). In both formats, values must be finite, rows must have exactly the stated number of columns, and blank lines, full-line comments and trailing `#` comments are supported after the required headers. A malformed final row is an error even without a final newline.

MUSIC mode-12 checks include all header/record values being finite, positive integral grid dimensions, consistent optional-field flags and record length, nonnegative integral indices within the declared spatial grid, and nonnegative temperature. Partial records, including trailing bytes, and empty streams are rejected. These are format checks, not a full physical-consistency audit or a resource limit for arbitrarily large inputs. See [the binary schema](../DESIGN.md#51-active-music-mode-12).

The `emission_rate_tables` CTest group links a small adapter to the production library. Python generates compact spectral and running-coupling tables, so no external rate data is needed.

```bash
python3 tests/test_rate_tables.py --probe build/emission_rate_table_probe
```

The generated spectral values are multiaffine polynomials in all four axes, including mixed terms. Their exact values test node and interior interpolation independently of table lookup. Separate references evaluate the low-mass AMY blend, high-mass OPE and low-coupling LO blend; the LO reference uses numerical Fermi-Dirac integrals rather than the library's GSL functions. Absolute-rate checks include phase space, units and fixed/running coupling selection. These are tests of formulas and conventions, not validation of the physical spectral function represented by a synthetic table.

### Coordinate conventions

The spectral table columns are

```text
alpha_s  muB/T  M/T  k/T  rhoT/T^2  rhoL/T^2
```

The baryon argument remains muB/T at every recursive table-boundary call. The analytic LO, AMY and OPE formulas use the quark argument muB/(3T). Mixing those two conventions changes the finite-baryon boundary contribution.

Interpolation uses the ranges of the loaded table, not hard-coded bounds. The included production table spans alpha_s=0.05–0.55, muB/T=0–6, M/T=0.25–30 and k/T=0.05–65. The running-coupling file uses Q/Lambda as its first coordinate; the code uses Lambda=0.343 GeV and `Q=sqrt(M^2+4*pi^2*T^2+muB^2/9)`.

### Supported continuations and rejection

| Coordinate / region | Behavior |
| --- | --- |
| All spectral coordinates in range | Four-dimensional multilinear interpolation |
| 0 <= alpha_s < alpha_min | Linear blend between LO and the alpha_min boundary at fixed baryon argument |
| M/T < mass_min | AMY transverse blend and longitudinal contribution tending to zero, matched to the lower mass boundary |
| M/T > mass_max | OPE expression; a hard branch change, not a guaranteed smooth match to the table |
| alpha_s > alpha_max | Domain error |
| muB/T outside its loaded range | Domain error |
| k/T outside its loaded range | Linear extrapolation with `nlo_momentum_extrapolation=1` (supplied `parameters.dat`); domain error when it is 0 or omitted |
| Q/Lambda outside the loaded running-coupling range | Domain error |
| Nonfinite coordinates, negative alpha_s or nonpositive spectral k/T | Domain error |

The selected momentum policy and the restrictions on coupling and baryon chemical potential also apply when a mass continuation is selected. If both coupling and mass need continuation, the low-coupling blend is the outer branch: it blends LO with the mass-continued alpha_min result. A raw table interpolation request never applies physical continuation formulas.

An undefined extrapolation terminates the process with a nonzero exit and a `[NLO rate]: domain error` diagnostic naming the coordinate. There is no silent clamping of a materially out-of-range request. With running coupling, both its scale and the resulting spectral coupling must be supported. A scale inside the coupling table does not guarantee that its alpha_s is inside the spectral model's allowed range.

### Optional momentum extrapolation

The supplied `parameters.dat` sets `nlo_momentum_extrapolation=1`, which extends the table linearly in k/T using the nearest two momentum anchors. When the parameter is `0` or omitted, out-of-table k/T is a domain error whose message names this setting. Other coordinates are interpolated at their requested values as usual. The same rule is used for both spectral components and recursive continuation calls. There is no clamping, and the other axis/running scale restrictions remain in force. k/T must still be finite and positive; this option does not supply a k=0 limit. No extrapolation is applied inside the table, apart from the same endpoint roundoff tolerance used in strict mode.

The selected policy is printed when the NLO tables load. Linear extrapolation is a numerical continuation rather than additional microscopic rate data; it can yield negative spectral values and does not clip them. Assess the contribution from outside the table for the intended integration grid. Tests use a known multiaffine polynomial to check both momentum edges, continuation recursion and rejection on other axes. Executable checks verify parameter wiring, identical in-range results and `total = 2*T + L` output.

The dimensionful dilepton rate requires finite energy/momentum/chemical potential, positive temperature and nonnegative lepton mass. It returns zero for spacelike/lightlike pair kinematics or mass at/below the lepton-pair threshold, before evaluating the singular dilepton prefactor. The low-level spectral helper retains a zero result for spacelike energy/momentum and can evaluate its light-cone spectral limit at positive k/T; that is not a real-photon rate interface.

### Endpoint tolerance

Let epsilon be machine epsilon for double precision. Direct interpolation coordinates within

```text
64 * epsilon * max(1, abs(lower_bound), abs(upper_bound))
```

of either endpoint are snapped to that endpoint, from inside or outside. This is solely a roundoff tolerance. For example, it admits a reconstructed upper mass coordinate of 30.000000000000004 without selecting another model.

The spectral helper reconstructs mass from energy and momentum using `M2=(omega-k)*(omega+k)` in units of T^2. Its endpoint comparison therefore uses squared mass and a kinematic roundoff budget:

```text
64 * epsilon * max(1, omega^2, k^2, mass_max^2)
```

A reconstructed M2 within that budget of either squared mass endpoint uses the table's exact endpoint. This accounts for loss of relative mass precision near the light cone. Values genuinely beyond that budget use the stated mass continuation. The same 64-epsilon rule governs both lower and upper coupling endpoints and the one-dimensional running-coupling scale. Tests check exact endpoints, adjacent representable energies and distinct points on both sides.

Lower-mass and lower-coupling blends approach their table boundaries. The OPE branch is a separate approximation and can have a finite step at the upper mass boundary; endpoint snapping does not remove that model difference.

For the dimensionful lepton threshold, the squared-mass roundoff budget is `64*epsilon*max(omega^2,k^2,4*m_l^2)` in GeV^2. A reconstructed mass squared within that budget above `4*m_l^2` is treated as threshold and returns zero. This prevents a nominal threshold point from acquiring a small spurious rate through mass reconstruction. The local-rate function's integer running-coupling selector accepts only 0 or 1.
