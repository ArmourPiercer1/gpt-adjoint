# Configuration and parameter selection

The library API works with plain Python calls and no configuration file.  The
CLI loads configuration in this order:

1. `--config PATH`;
2. `GPT_AD_CONFIG`;
3. `gpt-ad.toml` in the current directory;
4. built-in defaults.

`--config` is a top-level option and is written before the subcommand, e.g.
`python -m gpt_ad --config gpt-ad.toml gradient ...`.

Explicit command-line flags override the file.  Environment variables
override the file too, so the same checkout can be driven from a test harness.
See [gpt-ad.toml.example](../gpt-ad.toml.example) for a documented template.

## Switches

| key | default | meaning |
|---|---|---|
| `backend.exe` | `null` | `gpt_ad.exe` path; otherwise `GPT_AD_EXE` or the repo build |
| `backend.timeout` | `null` (0 in the example means none) | subprocess timeout in seconds |
| `backend.threads` | `0` | 0 lets GPT/OpenMP choose; positive values pass `-j N` and cap the controller's OpenMP loops |
| `symplectic.enabled` | `true` | run the canonical gate before the adjoint |
| `symplectic.tol` | `1e-5` | relative Frobenius tolerance of `M^T Ω M - Ω` |
| `features.space_charge` | `false` | enable the experimental `spacecharge3Dclassic` path |
| `features.weak_space_charge` | `false` | enable the weak, non-symplectic `spacecharge3D` path |
| `features.field_maps` | `false` | enable the experimental `map2D_B/E`, `map3D_B/E` paths |
| `features.rf` | `false` | enable the experimental analytic RF elements |
| `adjoint.final_record_only` | `true` | Python reads only the last trajectory record for the terminal seed |
| `numerics.gauge_panels` | `0` | Poincare-gauge quadrature: `0` = adaptive Gauss-Kronrod 7/15; `>0` = fixed composite Gauss-Legendre with that many panels (diagnostics) |
| `numerics.gauge_min_panels` | `1` | initial number of intervals for the adaptive rule |
| `numerics.gauge_max_panels` | `256` | interval cap per integrand; the run warns and sets `quadrature_ok=false` if it is reached without convergence |
| `numerics.gauge_tol` | `1e-11` | relative error estimate of `A`/`dA/dr` accepted as converged |
| `selectors.parameters` | `[]` | default selector list; empty means all differentiable parameters |

Environment overrides:

* `GPT_AD_EXE`
* `GPT_AD_ENABLE_SPACE_CHARGE=1|0`
* `GPT_AD_ENABLE_WEAK_SPACE_CHARGE=1|0`
* `GPT_AD_ENABLE_FIELD_MAPS=1|0`
* `GPT_AD_ENABLE_RF=1|0`
* `GPT_AD_SYMPLECTIC=1|0`
* `GPT_AD_SYMPLECTIC_TOL`
* `GPT_AD_THREADS`
* `GPT_AD_GAUGE_PANELS`, `GPT_AD_GAUGE_MIN_PANELS`,
  `GPT_AD_GAUGE_MAX_PANELS`, `GPT_AD_GAUGE_TOL`

The feature opt-ins are deliberately off by default.  A deck containing
`spacecharge3Dclassic`, weak `spacecharge3D`, an analytic RF element, or a
supported field map is rejected with a clear message until the corresponding
switch is enabled.

Example:

```toml
[backend]
threads = 8

[features]
space_charge = true
field_maps = true

[selectors]
parameters = ["quad*.G", "map3d1.Bfac", "map3d1.dx"]
```

The Python API accepts the same object:

```python
from gpt_ad import Config, gradient

cfg = Config(threads=8, enable_field_maps=True,
             default_selectors=["map3d1.Bfac", "map3d1.dx"])
r = gradient("examples/fieldmap3d.in", "work_map", "mean_x", config=cfg)
```

`Config()` has the safe defaults (features off).  The CLI uses
`load_config()` automatically.

## Selecting parameters

Every converted element has a deterministic label (`quad1`, `solenoid1`,
`map3d1`, `spacecharge1`, ...).  Its selectors are
`label.parameter`.  Examples:

```bash
# All differentiable parameters of every converted element
python -m gpt_ad gradient deck.in work --metric mean_x

# Exact subset
python -m gpt_ad gradient deck.in work --metric mean_x \
    --selectors quad1.G quad1.b1

# Wildcards and comma-separated form
python -m gpt_ad list-parameters deck.in \
    --selectors 'quad*.G' 'map3d1.*'

# The same list in configuration
[selectors]
parameters = ["quad*.G", "map3d1.Bfac"]
```

Wildcards use Python `fnmatch` syntax (`*`, `?`, `[...]`).  A pattern that
matches no parameter is an error; it is never silently dropped.  The
resulting order is stable and is the order used in `param_names` and the
gradient vector.

Use `list-parameters` to inspect a deck before running it:

```bash
python -m gpt_ad list-parameters examples/fieldmap3d.in --field-maps
```

## Feature-specific syntax

* Space charge: use `spacecharge3Dclassic` in the source deck and enable
  `--space-charge` / `features.space_charge = true`.  See
  [space-charge.md](space-charge.md).
* Weak space charge: use `spacecharge3D` and enable `--weak-space-charge` /
  `features.weak_space_charge = true`.  This path is **not** certified by
  the canonical gate; normally combine it with `--no-symplectic`.  It is a
  reference gradient, not a Hamiltonian sensitivity guarantee.  See
  [space-charge.md](space-charge.md).
* Field maps: use `map2D_B/E` or `map3D_B/E` and enable `--field-maps` /
  `features.field_maps = true`.  Relative GDF paths are copied beside the
  generated work deck.  See [field-maps.md](field-maps.md).
* Analytic RF: use a supported `TM*`, `TE*`, or `trwcell` element and enable
  `--rf` / `features.rf = true`.  See [rf-fields.md](rf-fields.md).  Numerical
  RF maps are not enabled by this switch.

## Threads and memory

`backend.threads = 0` leaves GPT's `-j` default and the controller's OpenMP
thread count at the GPT default.  A positive value passes `-j N` to GPT and
also limits the controller's OpenMP loops.  On the measured 20,000-particle
quadrupole test, the adjoint pass went from about 3.7 s at one thread to
about 1.4–1.5 s at the default multi-thread setting; see
[performance.md](performance.md).  `adjoint.final_record_only = false`
restores full-trajectory Python loading when an analysis script needs every
frame; the C++ adjoint always reads the full trajectory.
