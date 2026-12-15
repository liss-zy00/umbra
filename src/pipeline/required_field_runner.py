"""
Inverse test over every SPARC galaxy: how strong would the field have to be, and how much of the
gap ("dark matter") could a measured-strength field explain in the outer disk?

For each rotation curve the weakest azimuthal field that supplies ``ρ_gas g`` inward is computed
(see :mod:`src.physics.required_field`) in three variants:

- ``slab_whole``: gas in a layer of half-thickness ``h`` (the physical density), balance imposed
  over the whole measured curve;
- ``slab_outer``: same gas, balance imposed only in the outer disk (``r ≥ OUTER_DISK_START_FRACTION
  · r_last``) and with no field required inside it; the most favourable physical case;
- ``spherical_whole``: the theory's own spherical-shell density, which dilutes a thin disk by
  ``h/r`` and therefore gives the lowest number.

Because the balance equation is linear in the gap, a field with energy density ``U_avail`` covers
about ``U_avail / U_req = (B_avail / B_req)²`` of it. This is the "fraction of the dark matter" the
field could explain. Two fields are used for ``B_avail``:

- for galaxies with a radio profile, the measured field at the outer edge of the radio range, held
  constant out to the last rotation point (measured profiles only fall outward, so this is an
  upper bound);
- for every galaxy, the median of those radio-edge fields ("typical measured field").

Nothing is fitted; the only inputs are SPARC and the published radio profiles.
"""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from astropy import units as u

from src.config.thresholds import REQUIRED_FIELD
from src.physics.kinematics import BaryonicGapCalculator
from src.physics.required_field import (
    DENSITY_SLAB,
    DENSITY_SPHERICAL,
    energy_density_to_microgauss,
    enclosed_gas_mass_kg,
    azimuthal_support_increments,
    capped_fraction_from_increments,
    isotropic_pressure_support_increments,
    microgauss_to_energy_density,
    minimum_azimuthal_energy_density,
    required_alfven_speed_kms,
    required_support_integral,
)
from src.physics.resolved_field import field_microgauss_at
from src.pipeline.constants import (
    RADIO_FIELD_PROFILES_CSV,
    REGULAR_FIELD_RATIOS_CSV,
    REQUIRED_FIELD_REPORT_FILENAME,
    REQUIRED_FIELD_SUMMARY_FILENAME,
    RESULTS_DIRNAME,
    RESULTS_REQUIRED_FIELD_DIRNAME,
    SPARC_DIR,
)
from src.providers.radio_bfield import PROFILE_EXPONENTIAL, RadioFieldProfile, RadioMagneticFieldProvider
from src.providers.sparc import SparcProvider

FAIL_NO_POSITIVE_GAP = "fail_no_positive_gap"
FAIL_TOO_FEW_POINTS = "fail_too_few_points"

_KPC_IN_M = float((1.0 * u.kpc).to_value(u.m))
_EDGE_FRACTION = 0.2
_MIN_POINTS = 4


def _outer_median(values: np.ndarray) -> float:
    arr = np.asarray(values, dtype=float)
    n = max(1, int(np.ceil(arr.size * _EDGE_FRACTION)))
    tail = arr[-n:]
    tail = tail[np.isfinite(tail)]
    return float(np.median(tail)) if tail.size else float("nan")


def _resolved(profiles: list[RadioFieldProfile], distance_mpc: float | None) -> list[RadioFieldProfile]:
    return [p.rescaled_to_distance(distance_mpc) for p in profiles if p.is_radially_resolved]


def _radio_edge_field(profiles: list[RadioFieldProfile]) -> tuple[float, float]:
    """Strongest measured field at the outer edge of any (already rescaled) radio profile: (µG, kpc)."""
    best = (float("nan"), float("nan"))
    for profile in profiles:
        _lo, hi = profile.radial_range_kpc()
        b = float(field_microgauss_at(profile, np.array([hi]))[0][0])
        if np.isfinite(b) and not (b <= best[0]):
            best = (b, float(hi))
    return best


def _own_scale_length_kpc(profiles: list[RadioFieldProfile]) -> float:
    """Longest measured exponential scale length of the total field (slowest decay; µG falls as e^{-r/l})."""
    lengths = [p.scale_length_kpc for p in profiles if p.kind == PROFILE_EXPONENTIAL and np.isfinite(p.scale_length_kpc)]
    return float(max(lengths)) if lengths else float("nan")


FIELD_VARIANTS = ("total", "regular", "regular_turbulent")


def _fractions_for_field(
    r_kpc: np.ndarray, support: np.ndarray, start: int, end: int, b_total_ug: np.ndarray, regular_ratio: float
) -> dict[str, float]:
    """
    Capped share of the gap between rotation points ``start``..``end`` for one total-field profile.

    - ``total``: the whole equipartition field treated as ordered and azimuthal (old upper bound);
    - ``regular``: only the regular (Faraday-rotation, large-scale) part, ``B_reg = ratio · B_tot``,
      the only part with net tension;
    - ``regular_turbulent``: the regular part plus the isotropic pressure of the tangled rest,
      ``U_turb = U_tot − U_reg`` (it pushes outward where the field weakens outward).
    """
    if end <= start:
        return {v: float("nan") for v in FIELD_VARIANTS}
    sl = slice(start, end + 1)
    r_m = r_kpc[sl] * _KPC_IN_M
    needed = np.diff(support[sl])
    u_tot = microgauss_to_energy_density(b_total_ug)
    u_reg = regular_ratio**2 * u_tot
    reg = azimuthal_support_increments(r_m, u_reg)
    return {
        "total": capped_fraction_from_increments(azimuthal_support_increments(r_m, u_tot), needed),
        "regular": capped_fraction_from_increments(reg, needed),
        "regular_turbulent": capped_fraction_from_increments(
            reg + isotropic_pressure_support_increments(r_m, u_tot - u_reg), needed
        ),
    }


def _store(row: dict[str, Any], key: str, fractions: dict[str, float]) -> None:
    for variant, value in fractions.items():
        row[f"fraction_explained_{key}_{variant}"] = value


def _decayed(b_ref_ug: float, r_ref_kpc: float, length_kpc: float, r_kpc: np.ndarray) -> np.ndarray:
    return b_ref_ug * np.exp(-(np.asarray(r_kpc, dtype=float) - r_ref_kpc) / length_kpc)


def evaluate_galaxy(
    name: str,
    rotation_dataframe: pd.DataFrame,
    distance_mpc: float | None,
    radio_profiles: list[RadioFieldProfile] | None = None,
    regular_ratio: float = float("nan"),
) -> dict[str, Any]:
    """Required-field numbers for one galaxy (pure function; no I/O). ``regular_ratio`` = B_reg/B_tot."""
    df = BaryonicGapCalculator().compute(rotation_dataframe.copy()).sort_values("radius_kpc")
    df = df[np.isfinite(df["radius_kpc"]) & (df["radius_kpc"] > 0)].reset_index(drop=True)
    row: dict[str, Any] = {"galaxy_name": name, "sparc_distance_mpc": distance_mpc, "audit_flags": []}
    if len(df) < _MIN_POINTS:
        row["audit_flags"].append(FAIL_TOO_FEW_POINTS)
        return row

    r_kpc = df["radius_kpc"].to_numpy(dtype=float)
    r_m = df["radius_m"].to_numpy(dtype=float)
    gap = df["acceleration_gap"].to_numpy(dtype=float)
    mass = enclosed_gas_mass_kg(r_m, df["gas_velocity_kms"].to_numpy(dtype=float))
    h_m = REQUIRED_FIELD.GAS_HALF_THICKNESS_KPC * _KPC_IN_M
    outer_start = int(np.searchsorted(r_kpc, REQUIRED_FIELD.OUTER_DISK_START_FRACTION * r_kpc[-1]))

    row.update(
        {
            "r_last_kpc": float(r_kpc[-1]),
            "outer_disk_start_kpc": float(r_kpc[min(outer_start, r_kpc.size - 1)]),
            "gap_outer_median_m_s2": _outer_median(gap),
            "gas_fraction_of_v_bar_sq_outer": _outer_median(
                df["gas_velocity_kms"].to_numpy(dtype=float) ** 2
                / np.maximum(df["baryonic_velocity_kms"].to_numpy(dtype=float) ** 2, 1e-30)
            ),
        }
    )
    if not row["gap_outer_median_m_s2"] > 0:
        row["audit_flags"].append(FAIL_NO_POSITIVE_GAP)
        return row

    variants = {
        "slab_whole": {"density_model": DENSITY_SLAB, "half_thickness_m": h_m, "start_index": 0},
        "slab_outer": {"density_model": DENSITY_SLAB, "half_thickness_m": h_m, "start_index": outer_start},
        "spherical_whole": {"density_model": DENSITY_SPHERICAL, "start_index": 0},
    }
    b_req: dict[str, np.ndarray] = {}
    for key, kwargs in variants.items():
        b_req[key] = energy_density_to_microgauss(minimum_azimuthal_energy_density(r_m, mass, gap, **kwargs))
        row[f"b_required_{key}_ug"] = float(b_req[key][-1])

    v_a = required_alfven_speed_kms(r_m, gap)
    row["alfven_speed_required_outer_kms"] = _outer_median(v_a)
    row["energy_over_turbulence_outer"] = (
        row["alfven_speed_required_outer_kms"] / REQUIRED_FIELD.TURBULENT_DISPERSION_KMS
    ) ** 2

    support = required_support_integral(r_m, mass, gap, density_model=DENSITY_SLAB, half_thickness_m=h_m)
    row["_support"], row["_r_kpc"], row["_outer_start"] = support, r_kpc, outer_start
    row["regular_to_total_ratio"] = regular_ratio

    resolved = _resolved(radio_profiles or [], distance_mpc)
    b_edge, r_edge = _radio_edge_field(resolved)
    row["radio_edge_field_ug"] = b_edge
    row["radio_edge_radius_kpc"] = r_edge
    row["radio_scale_length_kpc"] = _own_scale_length_kpc(resolved)
    if not np.isfinite(b_edge):
        return row

    # Inside the radio range: the measured profile itself (paper with the largest total-field share).
    best: dict[str, float] | None = None
    for profile in resolved:
        lo, hi = profile.radial_range_kpc()
        idx = np.flatnonzero((r_kpc >= lo) & (r_kpc <= hi))
        if idx.size < 2:
            continue
        b_prof = field_microgauss_at(profile, r_kpc[idx[0] : idx[-1] + 1])[0]
        fr = _fractions_for_field(r_kpc, support, int(idx[0]), int(idx[-1]), b_prof, regular_ratio)
        if np.isfinite(fr["total"]) and (best is None or not (fr["total"] <= best["total"])):
            best = fr
    _store(row, "radio_range", best or {v: float("nan") for v in FIELD_VARIANTS})

    # Outer disk with this galaxy's own field: held constant (upper bound) and decaying at its own scale length.
    last = r_kpc.size - 1
    outer_r = r_kpc[outer_start:]
    _store(
        row,
        "outer_own_constant",
        _fractions_for_field(r_kpc, support, outer_start, last, np.full(outer_r.shape, b_edge), regular_ratio),
    )
    length = row["radio_scale_length_kpc"]
    if np.isfinite(length):
        _store(
            row,
            "outer_own_decaying",
            _fractions_for_field(
                r_kpc, support, outer_start, last, _decayed(b_edge, r_edge, length, outer_r), regular_ratio
            ),
        )
    return row


def add_typical_field_fraction(rows: list[dict[str, Any]]) -> tuple[float, float]:
    """
    Outer-disk share explained by a *typical* measured field, for every galaxy.

    ``B_typ``: median of the radio-edge fields; ``l_typ``: median measured exponential scale length.
    Two cases: the field held at ``B_typ`` through the whole outer disk (upper bound), and the field
    starting at ``B_typ`` where the outer disk begins and decaying with ``l_typ``.
    """
    edges = [r["radio_edge_field_ug"] for r in rows if np.isfinite(r.get("radio_edge_field_ug", np.nan))]
    lengths = [r["radio_scale_length_kpc"] for r in rows if np.isfinite(r.get("radio_scale_length_kpc", np.nan))]
    b_typ = float(np.median(edges)) if edges else float("nan")
    l_typ = float(np.median(lengths)) if lengths else float("nan")
    for r in rows:
        support = r.pop("_support", None)
        r_kpc = r.pop("_r_kpc", None)
        start = r.pop("_outer_start", None)
        if support is None or not np.isfinite(b_typ):
            continue
        last = r_kpc.size - 1
        outer_r = r_kpc[start:]
        ratio = r.get("regular_to_total_ratio", np.nan)
        _store(
            r,
            "outer_typical_constant",
            _fractions_for_field(r_kpc, support, start, last, np.full(outer_r.shape, b_typ), ratio),
        )
        if np.isfinite(l_typ):
            _store(
                r,
                "outer_typical_decaying",
                _fractions_for_field(r_kpc, support, start, last, _decayed(b_typ, r_kpc[start], l_typ, outer_r), ratio),
            )
    return b_typ, l_typ


def _fmt(value: Any, spec: str = ".3g") -> str:
    try:
        f = float(value)
    except (TypeError, ValueError):
        return "—"
    return format(f, spec) if np.isfinite(f) else "—"


def _pct(value: Any) -> str:
    try:
        f = float(value)
    except (TypeError, ValueError):
        return "—"
    return f"{100 * f:.2g}%" if np.isfinite(f) else "—"


def _finite(rows: list[dict[str, Any]], key: str) -> np.ndarray:
    vals = np.array([r.get(key, np.nan) for r in rows], dtype=float)
    return vals[np.isfinite(vals)]


def _dist(rows: list[dict[str, Any]], key: str, fmt: Any = _fmt) -> str:
    vals = _finite(rows, key)
    if not vals.size:
        return "—"
    return f"median **{fmt(np.median(vals))}** (p16 {fmt(np.quantile(vals, 0.16))}, p84 {fmt(np.quantile(vals, 0.84))}; n = {vals.size})"


def build_report(rows: list[dict[str, Any]], b_typical: float, l_typical: float, regular_note: str = "—") -> str:
    """Markdown report; population summary first, then the radio galaxies, then every galaxy."""
    tested = [r for r in rows if np.isfinite(r.get("b_required_slab_whole_ug", np.nan))]
    h = REQUIRED_FIELD.GAS_HALF_THICKNESS_KPC
    f0 = REQUIRED_FIELD.OUTER_DISK_START_FRACTION
    lines = [
        "# Required-field test (inverse): how much of the gap could a magnetic field explain?",
        "",
        "Regenerated by `python -m src.required_field`. Inputs: SPARC rotation curves (Υ_disk = 0.5,",
        "Υ_bulge = 0.7), `sources/radio_synchrotron/b_field_profiles.csv` (total field) and",
        "`sources/radio_synchrotron/regular_field_ratios.csv` (measured B_reg/B_tot).",
        "",
        "All numbers use a purely azimuthal field, the only axisymmetric geometry whose tension pulls",
        "inward, i.e. the most favourable one. Gas from SPARC's V_gas (helium included).",
        "",
        f"- **Gas density**: `slab` = gas in a layer of half-thickness {h:g} kpc (generous: a thicker layer",
        "  means less dense gas and a weaker field needed); `spherical` = the theory's shell density,",
        "  which spreads the disk over a sphere (diluted by h/r) and gives the lowest number.",
        f"- **Outer disk**: r ≥ {f0:g}·r_last. `whole`: balance from the first rotation point.",
        "- **B required**: the weakest field that closes the whole gap (a lower bound for this geometry).",
        "- **Fraction explained** (the share of the dark-matter gap): between consecutive rotation points",
        "  the field supplies `Δ(r²U)` of inward support (exact for any azimuthal profile) and the gap needs",
        "  `ΔI = ∫ r² ρ g dr` (slab). Each interval counts `min(Δ(r²U), ΔI)` (excess support where gas is",
        "  scarce cannot cover a deficit elsewhere); the result is `Σ min / Σ ΔI`. Negative = the field",
        "  pushes outward on balance (its pressure wins).",
        "- **v_A required** = `√(gap·r)`: the Alfvén speed a tension-held field needs, independent of the",
        f"  density. Interstellar fields sit near v_A ≈ σ ≈ {REQUIRED_FIELD.TURBULENT_DISPERSION_KMS:g} km/s.",
        "",
        "## Population",
        "",
        f"Galaxies with a positive outer gap: **{len(tested)}** of {len(rows)}.",
        "",
        f"- B required at r_last, slab, whole disk: {_dist(tested, 'b_required_slab_whole_ug')} µG.",
        f"- B required at r_last, slab, outer disk only: {_dist(tested, 'b_required_slab_outer_ug')} µG.",
        f"- B required at r_last, spherical (theory's density): {_dist(tested, 'b_required_spherical_whole_ug')} µG.",
        f"- v_A required (outer 20%): {_dist(tested, 'alfven_speed_required_outer_kms')} km/s; "
        f"magnetic / turbulent energy: {_dist(tested, 'energy_over_turbulence_outer')}×.",
        "",
        f"Typical measured field: B_typ = **{_fmt(b_typical)} µG** (median radio-edge field), "
        f"l_typ = **{_fmt(l_typical)} kpc** (median measured exponential scale length).",
        "",
        f"Regular/total ratio: {regular_note}",
        "",
        "Field variants: `total` = the whole equipartition field treated as ordered and azimuthal (the",
        "old, generous upper bound); `regular` = only the regular (Faraday-rotation, large-scale) part,",
        "the only part with net tension; `regular + tangled` = regular tension plus the isotropic",
        "pressure of the tangled rest (`U_tot − U_reg`), which pushes outward where the field weakens.",
        "",
        "| outer disk, B_typ | total | regular | regular + tangled |",
        "|---|---|---|---|",
    ]
    for key, label in (("outer_typical_constant", "held **constant** to r_last (upper bound)"),
                       ("outer_typical_decaying", "starting at the outer disk, **decaying** with l_typ")):
        lines.append(
            f"| {label} | "
            + " | ".join(_dist(tested, f"fraction_explained_{key}_{v}", _pct) for v in FIELD_VARIANTS)
            + " |"
        )
    lines += [
        "",
        "## Galaxies with a measured radio field",
        "",
        "`B_edge`: strongest measured field at the outer edge of the radio range (any paper).",
        "`radio range`: share of the gap the measured profile explains where it is measured.",
        "`outer, constant`: B_edge held to r_last (upper bound). `outer, decaying`: B_edge decaying",
        "with the galaxy's own measured scale length l_B (what the measured profile predicts).",
        "Each cell: `total / regular / regular + tangled`. `ratio`: B_reg/B_tot used (`*` = measured",
        "for this galaxy, otherwise the sample median).",
        "",
        "| galaxy | ratio | r_edge (kpc) | B_edge (µG) | l_B (kpc) | radio range | r_last (kpc) | B_req outer (µG) | outer, constant | outer, decaying |",
        "|---|---:|---:|---:|---:|---|---:|---:|---|---|",
    ]

    def trio(r: dict[str, Any], key: str) -> str:
        return " / ".join(_pct(r.get(f"fraction_explained_{key}_{v}")) for v in FIELD_VARIANTS)

    for r in sorted(tested, key=lambda x: x["galaxy_name"]):
        if not np.isfinite(r.get("radio_edge_field_ug", np.nan)):
            continue
        lines.append(
            f"| {r['galaxy_name']} | {_fmt(r.get('regular_to_total_ratio'), '.2f')}"
            f"{'*' if r.get('regular_ratio_measured') else ''} | {_fmt(r['radio_edge_radius_kpc'])} | "
            f"{_fmt(r['radio_edge_field_ug'])} | {_fmt(r.get('radio_scale_length_kpc'))} | {trio(r, 'radio_range')} | "
            f"{_fmt(r['r_last_kpc'])} | {_fmt(r['b_required_slab_outer_ug'])} | "
            f"{trio(r, 'outer_own_constant')} | {trio(r, 'outer_own_decaying')} |"
        )
    lines += [
        "",
        "## Every galaxy",
        "",
        "| galaxy | r_last (kpc) | B_req slab whole (µG) | B_req slab outer (µG) | B_req spherical (µG) | v_A req (km/s) | outer, B_typ constant (regular) | outer, B_typ decaying (regular) | flags |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---|",
    ]
    for r in sorted(rows, key=lambda x: x["galaxy_name"]):
        lines.append(
            f"| {r['galaxy_name']} | {_fmt(r.get('r_last_kpc'))} | {_fmt(r.get('b_required_slab_whole_ug'))} | "
            f"{_fmt(r.get('b_required_slab_outer_ug'))} | {_fmt(r.get('b_required_spherical_whole_ug'))} | "
            f"{_fmt(r.get('alfven_speed_required_outer_kms'))} | {_pct(r.get('fraction_explained_outer_typical_constant_regular'))} | "
            f"{_pct(r.get('fraction_explained_outer_typical_decaying_regular'))} | {', '.join(r.get('audit_flags') or []) or '—'} |"
        )
    lines.append("")
    return "\n".join(lines)


def load_regular_ratios(path: Path) -> tuple[dict[str, float], float, str]:
    """
    Measured B_reg/B_tot per galaxy and the sample median (used where a galaxy has no measurement).

    Returns (per-galaxy ratios keyed by normalized name, median, one-line description for the report).
    """
    if not path.exists():
        return {}, float("nan"), "no ratio file; regular variants not computed."
    table = pd.read_csv(path, comment="#")
    table = table[np.isfinite(table["b_reg_ug"]) & np.isfinite(table["b_tot_ug"]) & (table["b_tot_ug"] > 0)]
    ratios = (table["b_reg_ug"] / table["b_tot_ug"]).to_numpy(dtype=float)
    per_galaxy: dict[str, list[float]] = {}
    for name, ratio in zip(table["galaxy"], ratios):
        per_galaxy.setdefault(str(name).replace(" ", "").upper(), []).append(float(ratio))
    by_name = {k: float(np.median(v)) for k, v in per_galaxy.items()}
    median = float(np.median(list(by_name.values()))) if by_name else float("nan")
    note = (
        f"median **{median:.2f}** over {len(by_name)} galaxies with a Faraday-rotation regular field "
        f"(range {min(by_name.values()):.2f}–{max(by_name.values()):.2f}); in energy, (B_reg/B_tot)² ≈ {median**2:.2f}."
        if by_name
        else "no measured ratios."
    )
    return by_name, median, note


def run_required_field(
    *,
    project_root: Path,
    galaxies: list[str] | None = None,
    output_dir: Path | None = None,
    regular_ratio_override: float | None = None,
) -> list[dict[str, Any]]:
    """
    Evaluate every SPARC rotation curve; write the summary CSV and the report.

    ``regular_ratio_override`` replaces every B_reg/B_tot (sensitivity runs).
    """
    profiles = RadioMagneticFieldProvider(project_root / RADIO_FIELD_PROFILES_CSV).load_profiles()
    by_galaxy: dict[str, list[RadioFieldProfile]] = {}
    for p in profiles:
        by_galaxy.setdefault(p.galaxy, []).append(p)
    files = sorted((project_root / SPARC_DIR).glob("*_rotmod.dat"))
    if galaxies:
        wanted = {g.replace(" ", "").upper() for g in galaxies}
        files = [f for f in files if f.name.replace("_rotmod.dat", "").upper() in wanted]

    ratios, ratio_median, ratio_note = load_regular_ratios(project_root / REGULAR_FIELD_RATIOS_CSV)
    if regular_ratio_override is not None:
        ratios, ratio_median = {}, float(regular_ratio_override)
        ratio_note = f"**{ratio_median:.2f}** for every galaxy (sensitivity override; `--regular-ratio`)."
    sparc = SparcProvider()
    rows: list[dict[str, Any]] = []
    for f in files:
        name = f.name.replace("_rotmod.dat", "")
        rotation_df, distance_mpc = sparc.load_rotation_curve(f)
        key = name.upper()
        row = evaluate_galaxy(
            name, rotation_df, distance_mpc, by_galaxy.get(key, []), ratios.get(key, ratio_median)
        )
        row["regular_ratio_measured"] = key in ratios
        rows.append(row)
    b_typ, l_typ = add_typical_field_fraction(rows)

    out_dir = output_dir or (project_root / RESULTS_DIRNAME / RESULTS_REQUIRED_FIELD_DIRNAME)
    out_dir.mkdir(parents=True, exist_ok=True)
    table = pd.DataFrame(rows)
    table["audit_flags"] = table["audit_flags"].apply(lambda v: ";".join(v or []))
    table.to_csv(out_dir / REQUIRED_FIELD_SUMMARY_FILENAME, index=False)
    (out_dir / REQUIRED_FIELD_REPORT_FILENAME).write_text(build_report(rows, b_typ, l_typ, ratio_note), encoding="utf-8")
    return rows


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Inverse test: weakest field that would close the rotation gap.")
    parser.add_argument("--galaxies", nargs="*", default=None, help="SPARC names; default: all.")
    parser.add_argument("--project-root", type=Path, default=Path.cwd())
    parser.add_argument("--output-dir", type=Path, default=None)
    parser.add_argument(
        "--regular-ratio", type=float, default=None, help="Override B_reg/B_tot for every galaxy (sensitivity)."
    )
    args = parser.parse_args(argv)
    rows = run_required_field(
        project_root=args.project_root.resolve(),
        galaxies=args.galaxies,
        output_dir=args.output_dir,
        regular_ratio_override=args.regular_ratio,
    )
    tested = sum(1 for r in rows if np.isfinite(r.get("b_required_slab_whole_ug", np.nan)))
    print(f"Required-field test: {tested} of {len(rows)} galaxies with a positive outer gap.")
    return 0
