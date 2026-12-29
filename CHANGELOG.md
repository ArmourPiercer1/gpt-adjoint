# Changelog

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
