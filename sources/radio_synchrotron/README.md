# `sources/radio_synchrotron/` — resolved magnetic-field profiles

**Why this folder exists.** Planck's ~5′ beam, projected at SPARC distances, is usually wider than
the galaxy disk, so Planck Stokes amplitudes toward a SPARC galaxy trace Milky Way dust in the
foreground. Radio continuum maps (VLA, WSRT, LOFAR, Effelsberg) resolve the target disk, and the
energy-equipartition assumption turns synchrotron intensity into a total field strength B_tot(r).
This folder collects published B_tot(r) profiles for SPARC galaxies. Only published values go here:
every row names its paper (ADS bibcode) and where in the paper the value sits.

## Files

| File | Content |
| --- | --- |
| `b_field_profiles.csv` | One row per radius (`tabulated`), one row per exponential fit (`exponential`) or one disk average (`integrated`). Columns below. |

| Column | Meaning |
| --- | --- |
| `galaxy` | SPARC name (file stem of `*_rotmod.dat`, e.g. `NGC6946`) |
| `component` | `total` (used by the physics) or `ordered` (provenance only) |
| `profile_type` | `tabulated`, `exponential` or `integrated` |
| `r_kpc`, `b_ug`, `b_err_ug` | Radius (paper distance) and field in µG, for `tabulated` rows |
| `b0_ug`, `b0_err_ug`, `scale_length_kpc`, `scale_length_err_kpc` | Exponential fit `B0·exp(-r/l_B)` |
| `r_min_kpc`, `r_max_kpc` | Radial range covered by the fit; the code never extrapolates outside it |
| `distance_mpc_assumed` | Distance the paper used; radii are rescaled to the SPARC distance |
| `method` | e.g. equipartition with K0 = 100, path length, spectral index |
| `reference_bibcode`, `location` | ADS bibcode and table / section / figure |
| `value_origin` | `table`, `text` or `figure_read` (read off a plot; flagged `warn_figure_read`) |
| `notes` | Assumptions of the paper, briefly |

## Caveats

- Equipartition is an assumption, not a measurement of B; reported uncertainties of order 30–50 %
  are typical and do not include the equipartition assumption itself.
- B is taken as independent of distance; the weak path-length dependence (B ∝ L^(−1/(3+α))) is neglected.
- `integrated` rows carry no radial gradient and cannot test the model (`fail_integrated_only`).

## Consumers

- [`src/providers/radio_bfield.py`](../../src/providers/radio_bfield.py) — `RadioMagneticFieldProvider`.
- [`src/pipeline/resolved_field_runner.py`](../../src/pipeline/resolved_field_runner.py) — `python -m src.resolved_field`.
