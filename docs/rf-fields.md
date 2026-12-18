# Analytic RF field support

The continuous-adjoint framework now accepts **analytic time-dependent RF
elements created in GPT**.  This is separate from the static field-map path:
imported numerical RF maps (`map1D_TM`, `map25D_TM`, `map3D_TM`, complex
maps, ...) are still not supported.

Enable this first RF pass with:

```bash
python3 -m gpt_ad gradient examples/rf_tm010.in work_rf \
    --metric mean_z --selectors tm010cyl1.A --rf
```

or with `Config(enable_rf=True)` / `features.rf = true`.

## Time dependence

The existing `ADProvider` interface already carried a time argument, and the
controller already calls the field providers at the base time for the
forward tangent and at `tbase = T - t` for the adjoint.  RF support uses that
interface:

* the element's field callback evaluates `E(r,t)` and `B(r,t)`;
* the local provider stores spatial and scalar-parameter derivatives at the
  current time (the parameter derivatives are derivatives at fixed `t`);
* the adjoint evaluates the same provider at the stored base time.

The canonical-momentum transformation uses

```
P(r,t) = GB + q/(m c) A(r,t)
```

where the Poincare gauge now uses the time-dependent magnetic field at the
initial or final time.  The symplectic gate therefore checks a
time-dependent flow at fixed initial/final times.  The forward and adjoint
equations themselves are the same continuous costate equations as for the
static elements; no finite difference in time, position, or parameter is
used.

## Supported elements and parameters

| GPT element | AD element | differentiable scalar parameters |
|---|---|---|
| `TM010cylcavity` | `adTM010cylcavity` | `R`, `A`, `phi` |
| `TE011cylcavity` | `adTE011cylcavity` | `L`, `R`, `A`, `phi` |
| `TM110cylcavity` | `adTM110cylcavity` | `R`, `A`, `phi` |
| `TM010gauss` | `adTM010gauss` | `A`, `sigma`, `phi`, `omega` |
| `TE011gauss` | `adTE011gauss` | `A`, `sigma`, `phi`, `omega` |
| `TE110gauss` | `adTE110gauss` | `A`, `sigma`, `phi`, `omega` |
| `TM110gauss` | `adTM110gauss` | `A`, `sigma`, `phi`, `omega` |
| `TMrectcavity` | `adTMrectcavity` | `a`, `b`, `L`, `const`, `phi` |
| `TErectcavity` | `adTErectcavity` | `a`, `b`, `L`, `const`, `phi` |
| `trwcell` | `adtrwcell` | `Ezef`, `phi`, `w`, `L` |

The integer mode indices of rectangular cavities and the field-profile
definitions are fixed.  For the cylindrical TM modes (`TM010cylcavity`,
`TM110cylcavity`) the length `L` only changes the support boundary, not the
field inside, so it is not exposed as a differentiable parameter.  The
converter labels the elements (`tm010cyl1`, `tmrect1`, `trwcell1`, ...);
selectors use the names in the table, e.g. `tmrect1.const`.

The field formulas are the same analytic GPT 3.55 formulas used by the stock
executable, including the Gaussian mode expansions, the `TM110cylcavity`
small-radius branch, and the travelling-wave-cell Bessel functions.  A
separate, larger first-order dual number carries up to six scalar parameter
derivatives for the rectangular modes and five for the others.

## Hard boundaries and the gate

The pillbox and rectangular elements have sharp field boundaries.  The
derivative of the exact field is not defined at a face, so a trajectory that
crosses a cavity face cannot be certified by the symplectic gate; the
converter does not silently ignore that jump.  Keep the beam inside the
cavity or use a Gaussian-profile element (which provides fringe-like axial
falloff) for a beam that passes through.

The current canonical form still assumes a common particle mass.  Users with
mixed-species beams should treat a passing gate as a numerical diagnostic
only until the mass-weighted form is implemented.

The validation decks use a finite transverse offset for the modes that have
a nonzero magnetic field on the axis.  In the current generic
Poincare-gauge tangent path, an exactly on-axis probe in an axisymmetric
field with a nonzero axial field can produce a spurious gate residual (the
same effect is visible with the pre-existing static `bzgauss` path at
`x=y=0`).  Use a small transverse offset when probing such a mode, or keep
the probe on-axis only for elements such as `TM010cylcavity` whose magnetic
field vanishes on the axis.

## Validation

[tests/run_rf_validation.py](../tests/run_rf_validation.py) tests every
supported RF element, its amplitude gradient, and one additional
geometry/frequency/width gradient per element.  The reference values were
obtained from central differences of full stock-GPT runs.  The AD gradients
agree to better than `1e-3` relative (most are better than `1e-4`), and all
ten gates pass.  For example:

| element / parameter | metric | adjoint result | central difference |
|---|---|---:|---:|
| `TM010cylcavity.A` | `mean_z` | `-2.93249e-10` | `-2.93078e-10` |
| `TE011cylcavity.A` | `mean_x` | `-2.13658e-4` | `-2.13658e-4` |
| `TM010gauss.A` | `mean_z` | `-6.5220e-10` | `-6.5220e-10` |
| `TMrectcavity.const` | `mean_z` | `-6.22831e-12` | `-6.22831e-12` |
| `trwcell.Ezef` | `mean_z` | `-4.06042e-11` | `-4.06040e-11` |

The base field values were also compared with stock GPT for all ten elements;
the final states agreed to machine precision in the test decks.

## Not implemented

* **Numerical RF maps**: `map1D_TM`, `map25D_TM`, `map3D_TM`,
  `map3D_Ecomplex`, `map3D_Hcomplex`, `map1D_GH`, and the other harmonic
  map variants are rejected.  The current field-map provider is static and
  treats map samples as fixed; harmonic complex-map interpolation,
  frequency/phase parameters, and RF-map data differentiation are future
  work.
* `trwlinac`, `trwlinbm`, `GLmm`, undulator elements, and `wakefield` are not
  supported.  They need additional field-profile parameters and, for
  beam-loading/wake fields, more history/configuration.
* RF geometry beyond the listed scalar parameters, ECS/rotation, and
  time-dependent/self-consistent RF fields are not differentiated.
* The hard-boundary jump term is not included; the gate rejects a trajectory
  that crosses a cavity face.

These gaps, together with the product roadmap, are tracked in
[status.md](status.md).  The first RF pass is deliberately opt-in because it
extends the model from static fields to time-dependent fields.
