# Changelog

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
