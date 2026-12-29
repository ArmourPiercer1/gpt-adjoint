# Changelog

## 0.4.3

* Replaced the uniform panel-doubling quadrature with an adaptive
  Gauss-Kronrod 7/15 rule that carries a local error estimate.  Each interval
  reports the error of all 12 components (`A` and `dA/dr`) from the embedded
  7-point Gauss rule (QUADPACK `resasc` scaling, round-off floor), and the
  worst interval is bisected until the summed estimate satisfies `gauge_tol`
  or the interval cap is reached.  A smooth deck now costs about the same as
  the old scheme's minimum, while a short field far from the particle costs
  `O(log(|r|/w))` intervals instead of `O(|r|/w)` uniform panels.
* Added a boundary-layer guard at `lambda=0`: a localized element whose gauge
  origin is its field centre peaks at `lambda=0`, and a rule whose smallest
  node lies outside a very narrow layer would return a small error estimate.
  The guard compares the integrand scale at the rule's smallest node with the
  origin and bisects the leftmost interval until a node is inside the layer.
  An unresolved layer at the cap marks the run unconverged even when the
  sampled estimate looks tiny.
* `gauge_panels > 0` keeps the previous fixed composite 8-point
  Gauss-Legendre rule for diagnostics and A/B comparisons.
* Updated the envelope: the default cap of 256 intervals certifies
  `|r|/w = 180` (11 intervals, residual `3.7e-8`) and `|r|/w = 900`
  (13 intervals, `1.7e-9`, matching a fixed 1024-panel rule); a manual sweep
  to `|r|/w = 3e5` used 32 intervals.  A cap set too small now warns and
  reports `quadrature_ok=false`.
* The warning now reads "did not converge within gauge_max_panels=... "
  (estimated relative error), is emitted once per run at the point with the
  largest `|dA/dr|`, and the relative-error filter no longer masks a missed
  boundary layer by absolute size.
* Extended `tests/run_gauge_quadrature_validation.py` for the new rule
  (180 and 900 ratio certified at the default cap, the warning at a small
  cap, recovery when it is raised, and agreement with a fixed 1024-panel
  reference) and updated the configuration, design, status, performance,
  README and skill documentation.

## 0.4.2

* Made the Poincare-gauge quadrature state its own limits.  Refinement that
  stops at `gauge_max_panels` while `A`/`dA/dr` are still changing now emits
  one `AD warning:` on stderr (panel count, last relative change, `|A|`,
  `|dA/dr|`) instead of returning silently; the Python side carries it into
  `SymplecticReport.warnings` and the new `quadrature_ok` flag, so a script
  can tell "the transport is not symplectic" from "the quadrature could not
  resolve the field".  `gpt-ad check` prints the warning to stderr.
* Raised the default `gauge_max_panels` from 64 to 256 (C++, `Config`, the
  example TOML and the docs).  Measured envelope for a lens at a
  distance/width ratio `|r|/w` with the transport itself symplectic to
  `1e-9`: 18 -> `4.0e-10`, 90 -> `1.6e-8`, 180 -> `3.7e-8`, 900 ->
  `1.2e-5` at the default cap but `2.0e-9` with 512 panels.  The 4f relay of
  issue #1 still stops at 8 panels, so decks that are already resolved pay
  nothing.
* Added an odd-panel cross-check before the warning, so a doubling that is
  only moving because a node sits near the field does not warn; the warning
  is deferred to the end of the run and reports the point with the largest
  `|dA/dr|`, so a field-free point cannot raise it.
* A zero from the coarsest rule is now only trusted when no provider can
  produce a magnetic field.  Previously a bump narrower than one panel could
  read as exactly zero and drop the canonical transform (the gate then
  reported the mechanical residual); now refinement continues and warns if
  it cannot resolve the field.  Field-free points cost one extra rule
  evaluation.
* Extended `tests/run_gauge_quadrature_validation.py` with the envelope
  cases: a 180 ratio certified at the default cap, a small cap reported as a
  warning, and a 900 ratio failing at the default cap and passing at 512.
* Documented the envelope, the warning text and the residual verification
  procedure in `docs/design.md`; updated `docs/status.md`,
  `docs/performance.md`, `docs/configuration.md` and the README.

## 0.4.1

* Fixed the Poincare-gauge quadrature that builds the canonical momentum
  (GitHub issue #1).  `A(r) = int_0^1 lambda B(lambda r) x r dlambda` was
  evaluated with one 16-point Gauss-Legendre panel on `[0,1]`.  A field
  localized on a scale `w` seen from a distance `d` is a bump of width
  `w/d` in `lambda`, so a distant element is under-resolved: in the reported
  two-`bzgauss` 4f relay the gate residual was `4.10e-4` and a transport
  that is symplectic to `2.9e-6` was rejected.
* The rule is now composite 8-point Gauss-Legendre with an adaptive panel
  count (`1, 2, 4, ...` until `A` and `dA/dr` stop changing).  The same
  residual is now `2.91e-6` and the gate passes; the value matches an
  independent 8-panels-x-16-point reference.
* Exposed the quadrature as `[numerics] gauge_panels/gauge_min_panels/
  gauge_max_panels/gauge_tol` (`GPT_AD_GAUGE_*` environment variables, also
  honoured by the C++ controller when it is run directly).  `Config.gauge_env`
  forwards the settings to every GPT run.
* Fixed environment forwarding on WSL: `run_gpt_ad(env=...)` now adds the
  names to `WSLENV`, without which Windows children silently ignored them.
* Added `tests/run_gauge_quadrature_validation.py`: the reported deck passes
  the `1e-5` gate, a coarse fixed rule still fails, the panel sweep converges
  monotonically, and four `bzgauss` amplitude/width gradients from the
  continuous adjoint and from the reverse-perturbation path agree with
  stock-GPT central differences to `1e-7` or better.

## 0.4.0

* Added the nonlinear small-peak reverse-perturbation gradient
  (`gradient_reverse`, `gpt-ad reverse`, `--mode base|reverse`): one
  nonlinear base run plus one nonlinear reverse-perturbed run, no tangent or
  costate ODE.  It supports stock `spacecharge3Dtree` dynamics, for which no
  derivative-capable tree interface exists.
* Documented the derivation, the `epsilon`/`dtmax` accuracy protocol and the
  measured tree comparison in `docs/reverse-perturbation.md`.
* Added `tests/run_reverse_validation.py` and
  `tests/run_reverse_tree_study.py`.

## 0.3.0

* Clarified the space-charge support matrix:
  * `spacecharge3Dclassic` — full coupled canonical adjoint;
  * `spacecharge3D` — weak ODE adjoint exact for its own pairwise model;
  * `spacecharge3Dtree` — no true adjoint; weak 3D is only a surrogate and is
    documented as risky;
  * `spacecharge3Dmesh` — intentionally unsupported.
* Added the `dtmax`/accuracy/FD-step/N-convergence retest for the complex
  solenoid and fringe-field studies.
* Added source-only packaging metadata, Apache-2.0 licensing, `NOTICE`,
  installation/licensing/release docs, version reporting, and a public-release
  checklist.  GPT binaries/libraries and the private build tree remain outside
  the distributed source.
* Made study-script stock-GPT paths configurable (`GPT_STOCK`, `--gpt-exe`) and
  removed machine-local paths from public docs/skills.

## 0.2.0

* Added explicit TOML/environment/CLI configuration, selector wildcards,
  opt-in field-map and analytic RF support, and the weak `spacecharge3D` path.
* Added the canonical-momentum symplecticity checker and the coupled N-body
  `spacecharge3Dclassic` path (up to 64 particles).
* Added RF and tree/space-charge validation studies.

## 0.1.0

* Initial continuous-adjoint implementation for fringe quadrupole, solenoid,
  uniform field, Gaussian lenses, dipoles, and beam emittance metrics.
