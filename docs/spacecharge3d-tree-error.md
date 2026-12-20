# `spacecharge3Dtree` surrogate-gradient error study

This report measures how well the available **weak `spacecharge3D` pairwise
adjoint** approximates the finite-difference gradient of GPT's
`spacecharge3Dtree` model.  GPT's treecode has no derivative-capable interface
(see [space-charge.md](space-charge.md#tree-mesh-solver-interface-findings));
therefore the 3D pairwise adjoint is a **surrogate**, not the derivative of the
Barnes-Hut force.  The target of the study is the practical question:

> When does that surrogate gradient differ from the tree finite-difference
> gradient by more than 1%?

All results below are from **valid, non-overlapping local-element
geometries** unless explicitly marked otherwise.  The previous exploratory
multi-quadrupole decks with `b1=0.5` had overlapping fringe ranges and are
**not** used; see [Local-element overlap](#local-element-overlap-and-why-it-matters).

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
  `n = 0.02` per macro-particle, `accuracy(12,12)`.
* Initial beam: 4x4x4 grid, `x,y in [-2,2] um`, `z = -0.05 +/- 2 um`.
* Two equal streams in longitudinal momentum:
  `pz = p0 + dp` and `pz = p0 - dp`, alternating.
* Energy spread is the two-stream population value
  `sigma_G/mean_G = (G_hi-G_lo)/(G_hi+G_lo)`, where
  `G_hi,lo = sqrt(1+(p0 +/- dp)^2)`.
* Base optics: one fringe quadrupole
  `quadrupole("wcs","z",0.05,0.1,5.0,0.5)` and `T = 1 ns`, except where a
  variation says otherwise.
* Finite-difference steps: `dG = 0.005` for `G = 5`, `dG = 0.0005` for
  `G = 0.05` in the localized-quadrupole lattice.  Step-convergence spot
  checks are in the [complex-transport section](#complex-transport-single-quad--solenoid).

## 1% boundary summary

The following summarizes the measured cases.  These are **not universal
thresholds**; the error is strongly optics-, metric-, and parameter-dependent.

| Condition | Measured >1% boundary | Basis |
|---|---|---|
| Reference single fringe quad (`b1=0.5`, `G=5`, `T=1 ns`) | `sigma_G/mean_G > ~9.8%` (`dp > ~0.271`, rest-frame stream separation `~0.48 c`, max rest-frame `G ~1.03`) | `E_model`; weak-adjoint runs track it within a few `1e-5` (fraction) at sampled points (e.g. `1.1979%` vs `1.2005%` at `dp=0.3`) |
| Short localized quad (`b1=500`, `G=0.05`, `T=0.8 ns`) | Already `1.18%` at `sigma_G/mean_G = 3.76%` | `E_model`; optics dependence |
| Strong localized FODO (`b1=500`, `G=0.05`, `k=1..8`, `T=0.8k ns`) | `k=1` 1.18%; `k=2..8` 0.007--0.17% | `E_model`; non-monotonic with lattice length |
| Long single quad (`T=1..16 ns`) at 3.76% spread | 0.146--0.646%, **not** >1% in tested range | `E_model`; weak adjoint matches FD |
| Single quad + solenoid (`T=2.5 ns`, 3.76% spread) | `I=3000` 0.37%, `I=3500` 3.48%, `I>=3500` non-monotonic and often huge; `I=4000` sign flip | `E_model`; near-zero gradients make relative errors unstable |
| Same, zero initial spread | up to `I=30000` <0.12%; `I>=35000` finite differences step-sensitive | not used as a clean boundary |
| High charge density (single quad, 3.76% spread) | `n=10` (500x baseline) 0.54%; zero initial spread <`7e-8` | `E_model`; high density alone not sufficient |
| Large `N` at fixed total charge, 3.76% spread | `N=512` 0.27% | `E_model`; tree-theta grouping error negligible |
| Large `N` at fixed total charge, 10.7% spread | `N=64..512` 1.14--2.31% | spread-driven; no weak adjoint above `N=64` |
| Large energy spread, reference quad | 2.15% at 14.7% spread | reference curve |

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
* The built-in tree warning checks a rest-frame `Gmax=2`.  It will **not**
  warn in the 1% error region of this study; it is not an accuracy bound for
  gradient use.
* The weak adjoint error is very close to the model gap at the points where it
  was run (difference mostly `~1e-5` relative; at zero spread the weak adjoint
  itself has an `8e-6` residual).  The error is therefore dominated by the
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
`dp=0.1`):

| quads `k` | `T` | `E_model` |
|---:|---:|---:|
| 1 | 0.8 ns | 1.1750% |
| 2 | 1.6 ns | 0.0845% |
| 3 | 2.4 ns | 0.0069% |
| 4 | 3.2 ns | 0.0676% |
| 6 | 4.8 ns | 0.1003% |
| 8 | 6.4 ns | 0.1713% |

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
`T=2.5 ns`, `N=64`, `n=0.02`.  At `dp=0.1` (3.76% spread):

| solenoid `I` | `g_tree` | `g_3d` | `E_model` |
|---:|---:|---:|---:|
| 0 | `4.7704e-6` | `4.7544e-6` | 0.336% |
| 1000 | `3.6690e-6` | `3.6547e-6` | 0.389% |
| 2000 | `1.8728e-6` | `1.8636e-6` | 0.490% |
| 2500 | `1.2347e-6` | `1.2272e-6` | 0.609% |
| 3000 | `7.9965e-7` | `7.9667e-7` | 0.373% |
| 3500 | `7.2992e-7` | `7.0453e-7` | 3.479% |
| 4000 | `-3.4454e-7` | `3.5408e-6` | 1127.7% (sign flip) |
| 4500 | `1.4626e-6` | `1.4861e-6` | 1.601% |
| 5000 | `1.6662e-6` | `1.9460e-6` | 16.79% |
| 7500 | `1.2924e-6` | `2.2588e-6` | 74.78% |
| 10000 | `-9.7277e-7` | `-5.9593e-6` | 512.6% |
| 15000 | `6.8827e-7` | `6.7088e-7` | 2.527% |
| 20000 | `2.3350e-7` | `9.7249e-8` | 58.35% |

The error is strongly non-monotonic with `I`; around `I=4000` the tree
gradient crosses zero, so the relative error is dominated by cancellation.
Above `I~3500` the error is generally >1% in this setup, but with a
near-zero-gradient caveat.  The full table, including `dp=0` and `dp=0.05`
rows, is in
[spacecharge3d-tree-complex.csv](spacecharge3d-tree-complex.csv).

![complex transport current scan](spacecharge3d-tree-complex.svg)

Zero initial energy spread (`dp=0`):

| `I` | `E_model` |
|---:|---:|
| 0 | `1.4e-10` |
| 1000 | `3.4e-10` |
| 10000 | `8.4e-7` |
| 20000 | `0.018%` |
| 25000 | `0.037%` |
| 30000 | `0.110%` |
| 35000 | 35.9% (needs step check; not used as clean boundary) |
| 40000 | 2.15% at `h=0.005`; step-sensitive, not used as clean boundary |

At `dp=0.05` (1.89% spread), `I=10000` already gives a sign flip and `E_model
~190%`.  Thus a complex focusing lattice can move the >1% boundary well below
the 9.8% energy-spread boundary of the reference short quad.

### Weak-adjoint numerical convergence in strong complex optics

The weak 3D adjoint itself needs sufficiently high GPT accuracy in strong
solenoid fields.  For `I=10000`, `dp=0`, the stock 3D FD gradient is
`7.91821e-7`:

| GPT accuracy | weak 3D adjoint | error vs 3D FD |
|---|---:|---:|
| `accuracy(12,12)` | `7.12118e-7` | 10.07% |
| `accuracy(14,14)` | `7.93997e-7` | 0.275% |
| `accuracy(16,16)` | `7.91227e-7` | 0.075% |

For `I=5000`, `dp=0.1`, `accuracy(12,12)` gives `1.91258e-6` vs 3D FD
`1.94598e-6` (1.72% numerical error), while the tree-vs-3D model gap is 16.8%.
So in strong complex transport **both** the tree model gap and weak-adjoint
numerical error can exceed 1%.  Use at least `accuracy(14,14)` (prefer 16)
when the weak 3D adjoint is used as a surrogate in such decks, and still
expect model-gap errors.  Details are in
[spacecharge3d-tree-adjoint-accuracy.csv](spacecharge3d-tree-adjoint-accuracy.csv).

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
with energy spread/optics.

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
`N=512`.  The weak 3D adjoint is capped at 64 particles; `N>64` rows are
`E_model` from stock FD, not an available adjoint gradient.

## Regime overview at 3.76% spread

![representative regime errors](spacecharge3d-tree-regimes.svg)

All bars are `E_model` at `dp=0.1` (3.76% spread) except where the label says
otherwise; geometry varies per case.  The 1% line separates the safe and
unreliable examples; this is an illustration, not a universal law.  The full
table is in [spacecharge3d-tree-regimes.csv](spacecharge3d-tree-regimes.csv).

## What is actually being measured

* There is **no true tree adjoint**.  `E_model` is the gap between stock
  `spacecharge3Dtree` and the exact 3D pairwise model, both evaluated by
  central differences.  `E_surr` additionally includes the weak 3D adjoint's
  numerical error.
* The tree grouping approximation (`theta=0.5` vs `theta=0.0`) is negligible
  in the tested cases; the dominant gap is the common-rest-frame
  approximation plus trajectory sensitivity.
* Relative errors become meaningless near a zero gradient.  The `I=4000`
  complex case and some zero-spread high-`I` runs show this explicitly; always
  inspect the absolute gradient and run a step-size check near cancellations.
* All thresholds were measured for `metric=rms_x`, derivative wrt the first
  quadrupole `G`, and mostly `N=64`; other metrics/parameters and different
  beam energies need their own FD check.

## Local files

* [spacecharge3d-tree-spread.csv](spacecharge3d-tree-spread.csv) — energy-spread scan (including weak-adjoint points).
* [spacecharge3d-tree-complex.csv](spacecharge3d-tree-complex.csv) — quad+solenoid current scan, including zero/high-spread cases.
* [spacecharge3d-tree-regimes.csv](spacecharge3d-tree-regimes.csv) — long transport, localized FODO, charge density, and `N` scans.
* [spacecharge3d-tree-adjoint-accuracy.csv](spacecharge3d-tree-adjoint-accuracy.csv) — weak-adjoint GPT-accuracy convergence.
* [spacecharge3d-tree-spread.svg](spacecharge3d-tree-spread.svg) — energy-spread error curve.
* [spacecharge3d-tree-complex.svg](spacecharge3d-tree-complex.svg) — complex current scan.
* [spacecharge3d-tree-regimes.svg](spacecharge3d-tree-regimes.svg) — regime overview.
* [tests/run_spacecharge3d_tree_error.py](../tests/run_spacecharge3d_tree_error.py) — stock-GPT reproduction script for the tree-vs-3D model-gap tables (the weak-adjoint columns are measured separately).
* [space-charge.md](space-charge.md) — method and tree/mesh interface findings.
