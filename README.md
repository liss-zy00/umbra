# Umbra — How much of the "dark matter" in galaxies could magnetic fields explain?

Umbra is a personal research project. It takes the rotation curves of 175 galaxies and asks one
quantitative question: **what share of the missing centripetal acceleration, usually attributed
to dark matter, could the galaxies' own magnetic fields supply?**

**Short answer: almost none.** With magnetic fields as they are actually measured, the share is
about **0–1 %** of the dark-matter gap. Only very favourable assumptions push it to about **5 %**,
and only in the outer disk.
Details, caveats and how to reproduce every number are below.

---

## 1. The question

Stars and gas in the outer parts of spiral galaxies orbit faster than the visible (baryonic) mass
can explain. At each radius *r* the **acceleration gap** is

```
gap(r) = V_obs²(r)/r − V_bar²(r)/r ,      V_bar² = V_gas² + Υ_disk V_disk² + Υ_bulge V_bulge²
```

The standard explanation is a halo of dark matter. The **E-G hypothesis** behind this project
(see [`docs/theory/EG_MODEL_THEORY_EN.md`](docs/theory/EG_MODEL_THEORY_EN.md)) asks whether part of
the gap could instead be a magnetic (Lorentz) force acting on the interstellar gas. Galaxies do
have magnetic fields of a few microgauss, and in magnetohydrodynamics (MHD) the force per unit
volume is

```
f = (∇×B)×B/μ₀ = −∇(B²/2μ₀)  +  (B·∇)B/μ₀
              magnetic pressure   magnetic tension
```

The project is built as a **falsification test**: a "no" is reported with the same care as a "yes".

## 2. Data

| Data | Use | Source |
|---|---|---|
| SPARC rotation curves (175 galaxies) | `V_obs`, `V_gas`, `V_disk`, `V_bulge` per radius | Lelli, McGaugh & Schombert 2016, AJ 152, 157 |
| Radio-synchrotron field profiles B(r) (18 galaxies, 7 usable) | measured total field strength along the radius | published papers, listed per row in [`sources/radio_synchrotron/b_field_profiles.csv`](sources/radio_synchrotron/b_field_profiles.csv) |
| Regular-field measurements (6 galaxies) | share of the field that is large-scale and ordered (from Faraday rotation) | [`sources/radio_synchrotron/regular_field_ratios.csv`](sources/radio_synchrotron/regular_field_ratios.csv) |
| Planck thermal-dust polarisation (HEALPix) | the original field estimate (see §6) | Planck Legacy Archive (not in git; see [`sources/planck/`](sources/planck/README.md)) |
| NED, Cosmicflows distances, morphology | coordinates, distances, sample cuts | see [`sources/`](sources/README.md) |

Stellar mass-to-light ratios follow the SPARC convention (Υ_disk = 0.5, Υ_bulge = 0.7 at 3.6 µm).

## 3. The calculations

### 3.1 Which part of the field can help

Only a force that points **inward** can stand in for missing gravity.

- **Pressure** `−dU/dr` (with `U = B²/2μ₀`) pushes **outward** wherever the field weakens with
  radius, which is everywhere it has been measured. It makes the gap **larger**.
- **Tension** of a field wound around the galaxy (azimuthal field) pulls **inward**:
  `f_r = −dU/dr − 2U/r = −(1/r²) d(r²U)/dr`.
- Only the **regular** (large-scale, coherent) field has net tension. The **turbulent**, tangled
  field acts as an isotropic pressure `U/3`, which again pushes outward where it weakens.
- A field `B ∝ 1/r`, the field around a current-carrying filament, has constant `r²U`. Its pressure
  and tension cancel and it exerts **no force at all**.

### 3.2 Test 1 — resolved radio field (forward test)

For the 7 galaxies with a radially resolved radio field, the measured B(r) gives a magnetic
acceleration at each radius. This is compared with the gap over the outer 20 % of the overlapping
radii:

```
coverage = (−a_B,outward) / gap        (+1 = closes the gap, 0 = nothing, < 0 = makes it worse)
```

Code: [`src/physics/resolved_field.py`](src/physics/resolved_field.py),
[`src/pipeline/resolved_field_runner.py`](src/pipeline/resolved_field_runner.py).

### 3.3 Test 2 — the weakest field that would close the gap (inverse test)

For every SPARC galaxy, the force balance for an azimuthal field gives a first-order equation:

```
d(r²U)/dr = r² ρ_gas(r) gap(r)
```

Its smallest non-negative solution is a **lower bound** on the field that would explain the whole
gap. The gas density comes from SPARC's `V_gas` (helium included), placed in a layer of
half-thickness h = 1 kpc. That thickness is generous: thinner gas is denser and needs a stronger
field.

Because the equation is exact between any two radii, the **share of the gap** that a given field
explains is

```
share = Σ min(Δ(r²U), ΔI) / Σ ΔI ,      I(r) = ∫ r² ρ_gas gap dr
```

Each interval is capped at what it needs, so excess support where there is little gas cannot
cover a deficit elsewhere. The share is computed three ways:

- **total field**, treated as if all of it were regular. This was the first, generous version.
- **regular field only**: `B_reg = (B_reg/B_tot) × B_tot`, the only part with tension.
- **regular + tangled**: regular tension plus the outward pressure of the turbulent rest.

Code: [`src/physics/required_field.py`](src/physics/required_field.py),
[`src/pipeline/required_field_runner.py`](src/pipeline/required_field_runner.py). Derivations:
theory §3.6 and §5.9.

## 4. Results

### 4.1 Measured fields

- Total field at the outer edge of the radio data: median **7.8 µG**, with a scale length of
  ~13–57 kpc (median 29 kpc).
- Regular / total field (Faraday rotation, 6 galaxies): median **0.11**, range 0.03–0.39. In
  energy, the regular field is only about **1 %** of the magnetic energy.
- M31 and M33: regular field ~2 µG, measured only out to ~14 kpc (M31) and ~7.5 kpc (M33). There
  are no measurements of the regular field at 20–40 kpc, where the dark matter dominates.

### 4.2 Test 1 — resolved field (9 profiles, 7 galaxies)

| Geometry | Median coverage | Sign |
|---|---:|---|
| Pressure only | −3.0 % | outward (worse) in 8 of 9 |
| Azimuthal (total field treated as ordered) | +3.4 % | inward in 9 of 9 |
| Isotropic tangled | −1.0 % | outward in 8 of 9 |

### 4.3 Test 2 — required field (173 of 175 galaxies with a positive outer gap)

| Quantity | Median (p16–p84) |
|---|---|
| Field needed to close the gap at the last radius, whole disk | **12.2 µG** (5.8–21.9) |
| Field needed, outer disk only | **10.2 µG** (4.3–16.8) |
| Same with the theory's own spherical gas density | 4.5 µG (dilutes the disk; too low) |
| Alfvén speed the field would need, `√(gap·r)` | **85 km/s** (47–155), against ~10 km/s observed |
| Magnetic energy needed / turbulent gas energy | **73×** (22–241) |

**Share of the outer-disk gap** explained by a typical measured field (7.8 µG):

| Field in the outer disk | Total field | Regular only | Regular + tangled |
|---|---:|---:|---:|
| Held constant out to the last radius (upper bound) | 33 % | **0.4 %** | 0.4 % |
| Decaying as measured | 16 % | **0.2 %** | **−2.4 %** |
| Same, with the largest measured regular/total ratio (0.39) | — | 2.5–5.3 % | 0.5–5.3 % |

Inside the radio range, with each galaxy's own measured profile, the regular field explains
0.01–0.5 % of the gap (0.1–6 % with ratio 0.39).

Full tables per galaxy: [`results/required_field/required_field_report.md`](results/required_field/required_field_report.md),
[`results/required_field_ratio039/required_field_report.md`](results/required_field_ratio039/required_field_report.md),
[`results/resolved_field/resolved_field_report.md`](results/resolved_field/resolved_field_report.md).

## 5. Conclusions

1. **Magnetic fields explain about 0–1 % of the dark-matter gap.** Only the regular field can pull
   gas inward, and it carries about 1 % of the magnetic energy. The turbulent part, and the
   pressure of any field that weakens outward, push the other way.
2. **Closing the gap would take ~10–12 µG of ordered field in the outer disk.** That is several
   times the regular fields measured anywhere (~0.5–2.5 µG), with ~70 times the energy of the gas
   turbulence. Gas that thin cannot hold such a field in place.
3. **The filament field of the original hypothesis (`B ∝ 1/r`) is force-free.**
4. **The magnetic force acts on gas only, not on stars.** Even a large magnetic effect would leave
   the stellar rotation unexplained.
5. **One loophole remains open.** No one has measured the regular field at 20–40 kpc. A
   non-decaying regular field of ~3 µG there would raise the share to ~5 %; closing the gap would
   take ~10 µG. Rotation-measure
   grids of background radio sources behind nearby disks (LOFAR, SKA) can close this question.
   The code here only needs the new numbers.

These conclusions agree with the literature since the 1990s: Battaner et al. (1992, *Nature*)
proposed magnetic support; [Sánchez-Salcedo & Reyes-Ruiz 2004](https://arxiv.org/abs/astro-ph/0402022)
bounded it at ≲ 10–20 km/s; [Elstner, Beck & Gressel 2014](https://arxiv.org/abs/1407.6998) found
the field likely *impedes* rotation; and [Ruiz-Granados et al. 2010](https://arxiv.org/abs/1010.0270)
(M31) and [Khademi et al. 2023](https://arxiv.org/abs/2205.09069) (NGC 6946) still need dark
matter. We found no previous study that computes the minimum field across the full SPARC sample
and separates the regular field measured by Faraday rotation. A web search cannot prove there is
none.

## 6. History: corrections made in December 2026

The first version of the pipeline estimated the field from Planck polarisation and reported much
larger numbers. A review found these problems, all now fixed:

| # | Problem | Fix |
|---|---|---|
| 1 | The Planck beam (5′) is 4.7–78 kpc at the galaxies' distances, wider than the disks, so it mostly measures the **Milky Way** | beam gate `fail_beam_unresolved`; the radio tests above measure the galaxy itself |
| 2 | Field strength in µG was set by the CMB anchor by construction | band test switched off on that path (`warn_b_anchored`) |
| 3 | One gradient per galaxy, so the "radial profile" was just 1/ρ_gas | Pearson shape test only where the field is resolved |
| 4 | The sign was ignored (absolute ratio) | signed coverage; outward forces count as negative |
| 5 | Free knobs (ionisation fraction 0.1–10 %, Δx) with the best-matching scenario selected | f_ion = 1 (gas is coupled), physical Δx, scenario fixed in advance |
| 6 | Stellar mass-to-light Υ = 1 made the gap negative in massive spirals | SPARC convention Υ_disk = 0.5, Υ_bulge = 0.7 |
| 7 | The total field was treated as if all of it were regular | regular/total ratio from Faraday-rotation measurements |

The Planck outputs under `results/galaxy_analysis/`, `results/graphs/`, `results/grid_results/`,
`results/step_discovery/` and `results/step_validation/`, and the documents in `docs/academic/`,
`docs/educational/` and `docs/results_interpretation/`, **predate these corrections**. They are
kept for the record. Rerunning the Planck path needs the Planck FITS maps (not in git).

## 7. Reproduce

```bash
python -m venv .venv && . .venv/bin/activate        # Windows: .venv\Scripts\activate
pip install -r requirements.txt
python -m pytest tests -q

python -m src.resolved_field                        # Test 1  → results/resolved_field/
python -m src.required_field                        # Test 2  → results/required_field/
python -m src.required_field --regular-ratio 0.39 --output-dir results/required_field_ratio039
```

The radio tests need only the files in `sources/`. The original Planck pipeline
(`python src/main.py`) also needs the Planck FITS maps and `healpy`. `healpy` does not build on
Windows, so use Linux, macOS or Docker there. Its operator guide is
[`docs/SOFTWARE_GUIDE.md`](docs/SOFTWARE_GUIDE.md).

## 8. Repository layout

```
src/physics/       force balance, gas density, resolved and required field
src/providers/     SPARC, NED, Planck, radio-field and distance readers
src/pipeline/      runners for the Planck pipeline and the two radio tests
sources/           input data with provenance READMEs
results/           outputs (see §6 for which are current)
docs/theory/       the model and its limits (EG_MODEL_THEORY_EN.md)
tests/             physics-consistency and pipeline tests
```

## License

MIT; see [LICENSE](LICENSE). The input catalogues remain under their original terms; cite the
sources listed in §2 and in `sources/` when you use them.
