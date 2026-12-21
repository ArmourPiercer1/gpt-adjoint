# `spacecharge3Dtree` surrogate-gradient error study

This report measures how well the available **weak `spacecharge3D` pairwise
adjoint** approximates the finite-difference gradient of GPT's
`spacecharge3Dtree` model.  GPT's treecode has no derivative-capable interface
(see [space-charge.md](space-charge.md#tree-mesh-solver-interface-findings));
therefore the 3D pairwise adjoint is a **surrogate**, not the derivative of the
Barnes-Hut force.  A separate nonlinear reverse-perturbation path
(`gradient_reverse`; see [reverse-perturbation.md](reverse-perturbation.md))
now supplies a tree-model gradient for external static field parameters
without differentiating the tree, at the cost of a tuned small perturbation
and time grid; this report remains the reference for the weak-3D surrogate
comparison.  The target of the study is the practical question:

> When does that surrogate gradient differ from the tree finite-difference
> gradient by more than 1%?

All results below are from **valid, non-overlapping local-element
geometries** unless explicitly marked otherwise.  The previous exploratory
multi-quadrupole decks with `b1=0.5` had overlapping fringe ranges and are
**not** used; see [Local-element overlap](#local-element-overlap-and-why-it-matters).

A follow-up precision retest with an explicit maximum GPT timestep `dtmax` and
higher `accuracy` is documented in
[Maximum-timestep and precision retest](#maximum-timestep-and-precision-retest).
The main change from the first scan is that the **strong-solenoid current scan
has no stable scalar current threshold**: its error is non-monotonic, finite-N
sensitive, and finite-difference-step sensitive.  Explicit `dtmax` and higher
accuracy converge the base integration, but do not remove that behaviour.

## Definitions

For a scalar metric and a central-difference step `h` around the base value
`G`:

* `g_tree`: central difference of stock `spacecharge3Dtree(theta)`;
* `g_3d`: central difference of stock `spacecharge3D` (exact pairwise);
* `g_ad3d`: gradient of the weak `spacecharge3D` adjoint.

Reported errors are relative to the tree gradient:

```
E_model   = |g_3d   - g_tree| / |g_tree|   # model gap, available for any N
E_surr    = |g_ad3d - g_tree| / |g_tree|   # weak 3D adjoint used as tree surrogate
E_adj_num = |g_ad3d - g_3d  | / |g_3d|     # numerical error of the weak 3D adjoint
```

For `N > 64`, the weak adjoint is not available (the current cap is 64
particles), so only `E_model` is measured.  Unless stated otherwise the metric
is `rms_x` and the differentiated parameter is the first quadrupole's field
gradient `quad1.G`.

## Setup

* Low-energy beam: `G0 = 1.1`, `p0 = sqrt(G0^2-1) = 0.4583`, `N = 64`,
  `n = 0.02` per macro-particle, `accuracy(12,12)` for the broad initial
  scans.  The precision retest explicitly sets `dtmax` and uses
  `accuracy(14,14)` or higher; the data files record the setting per row.
* Initial beam: 4x4x4 grid, `x,y in [-2,2] um`, `z = -0.05 +/- 2 um`.
  Fixed-total-charge `N>64` retests use the documented 4x4x8 (`N=128`),
  4x8x8 (`N=256`), and 8x8x8 (`N=512`) grids.
* Two equal streams in longitudinal momentum:
  `pz = p0 + dp` and `pz = p0 - dp`, alternating.
* Energy spread is the two-stream population value
  `sigma_G/mean_G = (G_hi-G_lo)/(G_hi+G_lo)`, where
  `G_hi,lo = sqrt(1+(p0 +/- dp)^2)`.
* Base optics: one fringe quadrupole
  `quadrupole("wcs","z",0.05,0.1,5.0,0.5)` and `T = 1 ns`, except where a
  variation says otherwise.
* Finite-difference steps: `dG = 0.005` for `G = 5`, `dG = 0.0005` for
  `G = 0.05` in the localized-quadrupole lattice.  Step-convergence checks
  down to `h = 0.00015625` for `G=5` are in the precision-retest section.

## 1% boundary summary

The following summarizes the measured cases.  These are **not universal
thresholds**; the error is strongly optics-, metric-, parameter-, FD-step-,
and (in complex N-body decks) particle-count-dependent.

| Condition | Measured >1% boundary | Basis |
|---|---|---|
| Reference single fringe quad (`b1=0.5`, `G=5`, `T=1 ns`) | `sigma_G/mean_G > ~9.8%` (`dp > ~0.271`, rest-frame stream separation `~0.48 c`, max rest-frame `G ~1.03`) | `E_model`; threshold point rechecked with `dtmax=1e-12/1e-13` and `accuracy(14,14)` gives `0.995247%` (unchanged) |
| Short localized quad (`b1=500`, `G=0.05`, `T=0.8 ns`) | Already `1.18%` at `sigma_G/mean_G = 3.76%` | `E_model`; `dtmax=1e-12/1e-13`, accuracy 14: `1.1771%` (unchanged) |
| Strong localized FODO (`b1=500`, `G=0.05`, `k=1..8`, `T=0.8k ns`) | `k=1` 1.18%; `k=2,3,4,6,8` 0.0014--0.1605% | `E_model`; `dtmax=1e-12`, accuracy 14; non-monotonic with lattice length |
| Long single quad (`T=1..16 ns`) at 3.76% spread | 0.146--0.646%, **not** >1% in tested range | `E_model` from initial scan (not all points dtmax-retested) |
| Single quad + solenoid (`T=2.5 ns`, 3.76% spread) | **No stable current threshold.** Error is non-monotonic and changes with `N` and FD step; for example at `N=256` it is `0.073%` at `I=3500` and `196.6%` at `I=15000`, while `N=128` gives `20.6%` and `11.2%`. | `E_model`; dtmax/accuracy retest plus N and FD-step checks; see complex section |
| Same, zero initial spread | initial `N=64` scan stayed below `0.12%` to `I=30000`; `I>=35000` was step-sensitive; not revalidated at large `N` | not used as a clean boundary |
| High charge density (single quad, 3.76% spread) | `n=10` (500x baseline) 0.54%; zero initial spread <`7e-8` | `E_model`; high density alone not sufficient |
| Large `N` at fixed total charge, baseline single quad, 3.76% spread | `N=512` 0.27% | `E_model`; tree-theta grouping error negligible |
| Large `N` at fixed total charge, baseline single quad, 10.7% spread | `N=64..512` 1.14--2.31% | spread-driven; no weak adjoint above `N=64` |
| Large energy spread, reference quad | 2.15% at 14.7% spread | reference curve |
| Weak 3D adjoint numerical error, strong complex deck | `I=10000`, `dp=0`: `10.1%` without explicit max step; `dtmax=1e-12` reduces it to `~2e-6` relative. At `dp=0.1`, `I=4000/10000` is still not converged at `dtmax=1e-12` with accuracy 12/14/16. | `E_adj_num`; validate, do not assume an accuracy-only fix |

## Energy-spread curve

![spacecharge3Dtree error vs initial energy spread](spacecharge3d-tree-spread.svg)

The full numeric table is in
[spacecharge3d-tree-spread.csv](spacecharge3d-tree-spread.csv).

| `dp` | `sigma_G/mean_G` | `E_model` | `E_surr` (weak 3D adjoint) |
|---:|---:|---:|---:|
| 0.000 | 0.000% | 0.0000% | 0.0008% (weak-adjoint residual) |
| 0.020 | 0.757% | 0.0059% | 0.0048% |
| 0.050 | 1.890% | 0.0367% | 0.0365% |
| 0.100 | 3.762% | 0.1462% | 0.1461% |
| 0.150 | 5.595% | 0.3252% | 0.3244% |
| 0.200 | 7.372% | 0.5679% | 0.5674% |
| 0.250 | 9.077% | 0.8646% | 0.8643% |
| 0.260 | 9.408% | 0.9292% | -- |
| 0.265 | 9.573% | 0.9620% | -- |
| 0.268 | 9.671% | 0.9819% | -- |
| 0.270 | 9.736% | 0.9952% | -- |
| 0.280 | 10.060% | 1.0626% | -- |
| 0.290 | 10.380% | 1.1311% | -- |
| 0.300 | 10.696% | 1.2005% | 1.1979% |
| 0.350 | 12.216% | 1.5547% | 1.5529% |
| 0.400 | 13.628% | 1.8997% | 1.8981% |
| 0.440 | 14.675% | 2.1462% | 2.1448% |

Key observations:

* The reference single-quad curve crosses 1% at
  `sigma_G/mean_G ~= 9.76%` (`dp ~= 0.271`).  At that point the two streams
  have rest-frame velocity separation `|Delta beta_rest| ~= 0.48 c`; their
  maximum rest-frame Lorentz factor is only `~1.03`.
* The threshold point `dp=0.27` was rechecked with explicit
  `dtmax=1e-12` and `dtmax=1e-13` at `accuracy(14,14)`: `E_model` is
  `0.995247%` in all three settings, so this boundary is not a max-step
  artifact.
* The built-in tree warning checks a rest-frame `Gmax=2`.  It will **not**
  warn in the 1% error region of this study; it is not an accuracy bound for
  gradient use.
* The weak adjoint error is close to the model gap at the sampled points
  (mostly `~1e-5` relative; at zero spread the weak adjoint itself has an
  `8e-6` residual).  The error there is dominated by the
  common-rest-frame/tree model difference, not by the weak adjoint ODE.

## Local-element overlap and why it matters

GPT's fringe quadrupole has field support
`|z-z0| <= L/2 + 10/b1` (`CUTOFFSIGMA=10` in `quad.c`).  With `b1=0.5` and
`L=0.1` this is `+/-20 m`; a sequence of such local quadrupoles **overlaps**
even when their nominal lengths are separated by centimetres.  GPT's local
elements do not superpose; AD providers do, so invalid overlap makes AD and
stock GPT disagree.

All multi-quadrupole results in this report use localized `b1=500`
quadrupoles (`L=0.04`, support `+/-0.04 m`, centers 0.1 m apart), which do not
overlap.  A single local quadrupole with `b1=0.5` is valid because there is no
other local element; the solenoids in the complex case are global elements and
superpose legally.

## Maximum-timestep and precision retest

GPT's `tmax` keyword sets the **maximum simulation time** (a stop time), not
the integration step.  The maximum timestep keyword is `dtmax`.  To improve
time integration we added a top-level `dtmax = ...;` to the deck (and raised
`accuracy(...)`); `tmax` was left at the requested final time.  The retest
data are in
[spacecharge3d-tree-dtmax.csv](spacecharge3d-tree-dtmax.csv).

### Stock integration convergence

Explicit `dtmax` makes the base trajectories converge, but the strong-solenoid
model gap does not disappear.  For example, at `I=10000`, `dp=0.1`, the
`spacecharge3D` `rms_x` at `G=5` converges to
`7.93095e-6` (the spread across accuracy 14/16/18 and `dtmax` 1e-12/1e-13/1e-14
is about `8e-12` absolute).  Fixed-step stock-FD model gaps are stable under
`dtmax`:

| `I`, `dp` (`h=.005`) | no dtmax, acc 12 | `dtmax=1e-12`, acc 12 | `dtmax=1e-13`, acc 12 |
|---|---:|---:|---:|
| 4000, 0.1 | 1127.7% | 1127.9% | 1128.0% |
| 10000, 0.1 | 512.6% | 512.6% | 513.0% |

These fixed-step percentages are **not** the converged error; the next
subsection shows why.

### Finite-difference step and finite-N sensitivity

At strong solenoid currents the central-difference derivative itself is a
poorly conditioned function of `h`, and the N-body result changes with `N`.
At `N=64`, `dtmax=1e-12`, `accuracy(14,14)`:

| `I` | `E_model` over `h = 0.00015625 ... 0.0025` |
|---:|---:|
| 3500 | 3.468--3.471% (stable) |
| 4000 | 1257--1307% (all huge; sign-flip regime) |
| 10000 | 145--1866% (all huge; h-dependent) |

At `I=3500`, `N=128` gives `20.6%` at `h=0.000625` but `7.6%` at
`h=0.00125`; at `I=10000` `N=128` gives `0.60%` at `h=0.000625` but
`N=64` gave `>100%`.  At `N=256` the `I=3500` error is `0.073%` at both
steps and `I=15000` is about `197%` (stable), while `I=20000` changes
from `28.4%` to `36.0%` between the two steps.  `N=512` spot checks give yet
another map (e.g. `I=3000` 172%, `I=10000` 921%).  The complete table is in
[spacecharge3d-tree-complex.csv](spacecharge3d-tree-complex.csv).

This is the origin of the poor `E_model`-versus-`I` fit: it is **not** a
maximum-timestep error.  It is a combination of intrinsic nonlinear
focusing/resonant sensitivity, finite-N macro-particle dynamics, and a
near-zero/caustic derivative in places.  A single current threshold is not
defensible; use local FD/N convergence checks.

### Weak-adjoint maximum-step dependence

The weak 3D adjoint has its own integration sensitivity.  For `I=10000`,
`dp=0`, the 3D FD reference is `7.91821e-7`:

| setting | weak 3D adjoint | error vs 3D FD |
|---|---:|---:|
| `accuracy(12,12)`, no dtmax | `7.12118e-7` | 10.07% |
| `dtmax=1e-12`, `accuracy(12,12)` | `7.918227e-7` | `1.7e-6` relative |
| `dtmax=1e-12`, `accuracy(14,14)` | `7.918228e-7` | `1.9e-6` relative |

Thus the earlier 10% error at this point was primarily a **max-step** error,
not an accuracy-only error.  However, at `dp=0.1`, `I=4000`, even with
`dtmax=1e-12`, the adjoint changes from `3.849e-6` (accuracy 12) to
`3.384e-6` (14) to `3.798e-6` (16); at `I=10000` it changes from
`-1.58e-5` (12) to `-9.90e-5` (14).  Those strong-complex, finite-spread
cases are **not converged** at the tested settings.  Do not assume that an
`accuracy(14,14)`/`accuracy(16,16)` setting alone fixes them; validate the
adjoint against FD/3D, and treat its numerical error separately from the
model gap.  Full rows are in
[spacecharge3d-tree-adjoint-accuracy.csv](spacecharge3d-tree-adjoint-accuracy.csv).

### Fringe-field retest

The localized strong-fringe FODO chain and the reference threshold point were
rechecked with explicit `dtmax=1e-12/1e-13`, `accuracy(14,14)`
([spacecharge3d-tree-fringe-precision.csv](spacecharge3d-tree-fringe-precision.csv)):

| case | `E_model` with `dtmax=1e-12` | `dtmax=1e-13` |
|---|---:|---:|
| localized FODO `k=1` | 1.177% | 1.177% |
| localized FODO `k=2` | 0.089% | -- |
| localized FODO `k=3` | 0.00140% | 0.00140% |
| localized FODO `k=4` | 0.0629% | -- |
| localized FODO `k=6` | 0.0986% | -- |
| localized FODO `k=8` | 0.1605% | 0.1605% |
| reference quad `dp=0.27` | 0.99525% | 0.99525% |

The fringe-field checks are stable under maximum-step reduction; the previous
`k=3` and `k=8` small values change only at the `1e-5` level, with no
classification change.

## Long transport

Single fringe quadrupole, fixed `dp=0.1` (3.76% spread), increasing final time
`T`:

| `T` | `E_model` | weak 3D adjoint vs 3D FD |
|---:|---:|---:|
| 1 ns | 0.1462% | ~`1e-5` |
| 2 ns | 0.2841% | ~`4.5e-6` |
| 4 ns | 0.4603% | ~`3.8e-6` |
| 8 ns | 0.6459% | ~`4.0e-6` |
| 16 ns | 0.6132% | not measured |

Valid localized FODO chain (`b1=500`, `G=0.05`, alternating sign, `T=0.8k ns`,
`dp=0.1`), updated with `dtmax=1e-12`, `accuracy(14,14)`:

| quads `k` | `T` | `E_model` |
|---:|---:|---:|
| 1 | 0.8 ns | 1.1771% |
| 2 | 1.6 ns | 0.0890% |
| 3 | 2.4 ns | 0.0014% |
| 4 | 3.2 ns | 0.0629% |
| 6 | 4.8 ns | 0.0986% |
| 8 | 6.4 ns | 0.1605% |

The `k=1` result is a short, localized strong-fringe quadrupole, not a long
lattice; it reaches 1% already at 3.76% spread.  For the longer chains the
relative error is below 1% in these tests and is non-monotonic in length.  The
FODO gradient is dominated by the external focusing variation, so the
relative SC model difference is not a simple increasing function of transport
length.  Long transport alone is therefore **not** sufficient to exceed 1% in
these valid low-spread cases, but it amplifies the energy-spread error.

## Complex transport: single quad + solenoid

A valid complex deck:

```
quadrupole("wcs","z",0.05,0.1,5.0,0.5);
solenoid("wcs","z",0.15,0.05,I);
```

One local quadrupole (no other local element), one global solenoid,
`T=2.5 ns`, `N=64` initially, `n=0.02`; retests keep the total charge fixed
(`N*n = 1.28`).  At `dp=0.1` (3.76% spread).

The initial `N=64`, `h=0.005` scan was strongly non-monotonic and was the
original motivation for the precision retest.  That table is superseded: its
derivative is FD-step- and N-sensitive, and the exact percentages at
`I=4000/10000` should not be used.  What is robust is that the strong complex
decks can produce large `E_model` (`>>1%`) in several current bands.

After explicit `dtmax`/accuracy retesting, the fixed-total-charge maps are
still non-monotonic and **not N-converged**:

| `I` | `N=128`, `E_model` | `N=256`, `E_model` | `N=512` spot, `E_model` |
|---:|---:|---:|---:|
| 0 | 0.319% | 0.326% | 0.505% |
| 1000 | 0.364% | -- | -- |
| 2000 | 0.450% | -- | -- |
| 3000 | 0.701% | 28.36% | 172.1% |
| 3500 | 20.57%* | 0.073% | 2.44% |
| 4000 | 4.35% | 0.398% | -- |
| 5000 | 1.16% | 0.298% | -- |
| 7500 | 0.277% | 3.57% | 27.46% |
| 10000 | 0.603% | 20.98% | 921% |
| 15000 | 11.18% | 196.6% | 121.3% |
| 20000 | 43.92% | 28.4--36.0% | -- |

`*` `N=128`, `I=3500` is h-sensitive: `20.6%` at `h=0.000625`, `7.6%` at
`h=0.00125`.  `N=256` is mostly h-stable between `0.000625` and `0.00125`
(except `I=20000`, shown as a range).  `N=512` is a spot check at
`h=0.00125`; it is not an exhaustive map.  The complete tabulation is in
[spacecharge3d-tree-complex.csv](spacecharge3d-tree-complex.csv).

The N-dependence is large: at `I=10000` the `N=128` error is `0.60%` while
`N=64` was `>100%` and `N=512` is `921%`.  At `I=3000`, `N=128` is `0.70%`
and `N=512` is `172%`.  Consequently **there is no defensible single
current threshold** in this geometry; a local check with the actual N, FD
step, and integration settings is required.  The bars at `I=3500/5000` in the
regime overview are illustrative `N=64` points, not a boundary.

![complex transport current scan](spacecharge3d-tree-complex.svg)

Zero initial energy spread (`dp=0`) was only scanned at `N=64` with the
earlier coarse settings:

| `I` | `E_model` |
|---:|---:|
| 0 | `1.4e-10` |
| 1000 | `3.4e-10` |
| 10000 | `8.4e-7` |
| 20000 | `0.018%` |
| 25000 | `0.037%` |
| 30000 | `0.110%` |
| 35000 | 35.9% (step-sensitive; not used) |
| 40000 | 2.15% at `h=0.005` (step-sensitive; not used) |

Because the finite-spread complex map is N- and FD-sensitive, these zero-spread
`N=64` values should not be promoted to a general threshold either.

## High charge density

Baseline single quad, `N=64`; varying macro charge `n` (baseline `n=0.02`):

| `n` | `E_model` at 3.76% spread | `E_model` at zero spread |
|---:|---:|---:|
| 0.02 | 0.1462% | `2.1e-10` |
| 0.05 | 0.2580% | -- |
| 0.1 | 0.3475% | -- |
| 0.2 | 0.4234% | `2.7e-9` |
| 0.5 | 0.4905% | `5.1e-9` |
| 1 | 0.5180% | `1.2e-8` |
| 2 | 0.5315% | `2.6e-8` |
| 5 | 0.5366% | `6.8e-8` |
| 10 | 0.5354% | -- |

`n=10` is 500x the baseline charge per macro-particle.  The error grows
weakly and saturates near 0.54%; it never exceeds 1% in this simple geometry.
At zero initial spread it remains below `1e-7`.  High charge density alone is
therefore **not** a sufficient condition for >1% in this setup; it interacts
with energy spread/optics.  This scan was not the focus of the maximum-step
retest.

## Large particle count

Fixed total macro charge (`N*n = 64*0.02`), baseline quadrupole:

| `N` | `n` | `E_model` at 3.76% spread | `E_model` at 10.7% spread (`dp=0.3`) |
|---:|---:|---:|---:|
| 64 | 0.02 | 0.1462% | 1.2005% |
| 128 | 0.01 | 0.1397% | 1.1426% |
| 256 | 0.005 | 0.1458% | 1.2001% |
| 512 | 0.0025 | 0.2671% | 2.3144% |

For `N=512`, `tree(0.5)` vs `tree(0.0)` agrees to `1.2e-7` relative at
`dp=0.3` and to `1.2e-7` at `dp=0.1`; the tree grouping error is negligible
compared with the common-rest-frame/model gap.  Large `N` does not remove the
>1% error at high energy spread.  At 3.76% spread it remains below 1% up to
`N=512` in this **single-quad** geometry.  The weak 3D adjoint is capped at 64
particles; `N>64` rows are `E_model` from stock FD, not an available adjoint
gradient.  The complex-solenoid map above is different and strongly N-sensitive.

## Regime overview at 3.76% spread

![representative regime errors](spacecharge3d-tree-regimes.svg)

All bars are `E_model` at `dp=0.1` (3.76% spread) except where the label says
otherwise; geometry varies per case.  FODO and reference bars use the updated
`dtmax`/accuracy retest; the solenoid `I=3500/5000` bars are illustrative
`N=64` points (see the N-sensitive complex table).  The 1% line separates the
safe and unreliable examples; this is an illustration, not a universal law.
The full table is in [spacecharge3d-tree-regimes.csv](spacecharge3d-tree-regimes.csv).

## What is actually being measured

* There is **no true tree adjoint**.  `E_model` is the gap between stock
  `spacecharge3Dtree` and the exact 3D pairwise model, both evaluated by
  central differences.  `E_surr` additionally includes the weak 3D adjoint's
  numerical error.
* The tree grouping approximation (`theta=0.5` vs `theta=0.0`) is negligible
  in the tested cases; the dominant gap is the common-rest-frame
  approximation plus trajectory sensitivity.
* **Time integration is not the cause of the complex-solenoid nonlinearity.**
  Explicit `dtmax` and higher accuracy converge the base single-particle
  trajectories and fixed-h gradients, but the finite-N/finite-difference
  sensitivity remains.
* `tmax` is a stop time in GPT; the maximum timestep is `dtmax`.  Use explicit
  `dtmax` when testing strong-focusing decks, and treat any weak-adjoint
  accuracy claim separately from the tree/model gap.
* Relative errors become meaningless near a zero gradient.  The strong
  complex cases show this explicitly; always inspect the absolute gradient
  and run an FD-step and N-convergence check near cancellations.
* All thresholds were measured for `metric=rms_x`, derivative wrt the first
  quadrupole `G`, and mostly `N=64`; other metrics/parameters, different beam
  energies, and other particle counts need their own FD check.  In strong
  complex N-body optics, even the sign of the gradient can be N/FD-sensitive.

## Local files

* [spacecharge3d-tree-spread.csv](spacecharge3d-tree-spread.csv) — energy-spread scan (including weak-adjoint points).
* [spacecharge3d-tree-dtmax.csv](spacecharge3d-tree-dtmax.csv) — explicit-`dtmax`/accuracy/FD-step retest data and weak-adjoint numerical rows.
* [spacecharge3d-tree-complex.csv](spacecharge3d-tree-complex.csv) — fixed-total-charge `N=128/256/512` complex-current retest.
* [spacecharge3d-tree-fringe-precision.csv](spacecharge3d-tree-fringe-precision.csv) — FODO and reference-threshold fringe retest.
* [spacecharge3d-tree-regimes.csv](spacecharge3d-tree-regimes.csv) — long transport, localized FODO, charge density, and `N` scans.
* [spacecharge3d-tree-adjoint-accuracy.csv](spacecharge3d-tree-adjoint-accuracy.csv) — weak-adjoint accuracy/max-step rows.
* [spacecharge3d-tree-spread.svg](spacecharge3d-tree-spread.svg) — energy-spread error curve.
* [spacecharge3d-tree-complex.svg](spacecharge3d-tree-complex.svg) — complex-current retest (N-dependent, non-monotonic).
* [spacecharge3d-tree-regimes.svg](spacecharge3d-tree-regimes.svg) — regime overview.
* [tests/run_spacecharge3d_tree_error.py](../tests/run_spacecharge3d_tree_error.py) — stock-GPT reproduction script for the tree-vs-3D model-gap tables; it needs an explicit `dtmax`/higher accuracy for strong-focusing cases (the precision retest used separate runs).
* [space-charge.md](space-charge.md) — method and tree/mesh interface findings.
