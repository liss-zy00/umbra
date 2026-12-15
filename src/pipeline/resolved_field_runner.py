"""
Resolved-field test: SPARC kinematics + radio-synchrotron B(r) → signed radial Lorentz balance.

This is the path that answers the five problems of the 14/12 review together:

1. the field comes from radio maps that resolve the target disk, not from Planck pixels that are
   wider than the galaxy;
2. |B| is a measured equipartition strength, not ``√(2 μ₀ u_CMB) · S/median(S)``;
3. the gradient follows B(r) along the radius, so the Pearson shape test compares the field with
   the gap (it is only reported with enough shells);
4. coverage is signed: an outward magnetic push counts as negative, never as coverage;
5. the inertial density is the total gas density and the gradient scale is the measured profile;
   there are no knobs to tune.

Nothing is fitted. A galaxy without a radially resolved total-field profile is listed with
``fail_no_radial_profile`` and no coverage number. When several papers measured the same galaxy,
each paper is a separate row: the spread between them is part of the result.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from astropy import units as u

from src.config.thresholds import RELIABILITY_CUTS, RESOLVED_FIELD, UNCERTAINTY
from src.physics.diagnostics.statistics import pearson_correlation_coefficient
from src.physics.gas_density import GasDensityEstimator
from src.physics.kinematics import BaryonicGapCalculator
from src.physics.resolved_field import (
    field_microgauss_at,
    microgauss_to_tesla,
    radial_magnetic_accelerations,
)
from src.pipeline.constants import (
    RADIO_FIELD_PROFILES_CSV,
    RESOLVED_FIELD_REPORT_FILENAME,
    RESOLVED_FIELD_SUMMARY_FILENAME,
    RESULTS_DIRNAME,
    RESULTS_RESOLVED_FIELD_DIRNAME,
    SPARC_DIR,
)
from src.pipeline.per_galaxy.metrics_builder import signed_coverage_ratio
from src.providers.radio_bfield import (
    PROFILE_EXPONENTIAL,
    PROFILE_TABULATED,
    RadioFieldProfile,
    RadioMagneticFieldProvider,
)
from src.providers.sparc import SparcProvider

FAIL_NO_RADIAL_PROFILE = "fail_no_radial_profile"
FAIL_NO_ROTATION_CURVE = "fail_no_rotation_curve"
FAIL_TOO_FEW_SHELLS = "fail_too_few_shells"
WARN_FIGURE_READ = "warn_figure_read"
WARN_NO_SHAPE_TEST = "warn_no_shape_test"
WARN_STELLAR_DOMINATED = "warn_stellar_dominated"
FAIL_NO_POSITIVE_GAP = "fail_no_positive_gap"

_KPC_IN_M = float((1.0 * u.kpc).to_value(u.m))

GEOMETRIES = ("pressure", "azimuthal", "isotropic")


@dataclass
class ResolvedGalaxyResult:
    summary: dict[str, Any]
    shells: pd.DataFrame | None


def _usable_mask(df: pd.DataFrame) -> np.ndarray:
    """
    Shells inside the radio range whose gas density is measured (not clamped to the floor).

    Stellar-dominated shells are kept, unlike on the Planck path: ρ_gas comes from SPARC's V_gas
    (the HI-based gas curve), which stars do not change, and the gap a_obs - a_bar is already net
    of the stellar pull. Radio disks overlap the optical disk, so excluding those shells would
    leave nothing to test. Their share is reported and flagged ``warn_stellar_dominated``.
    """
    return (
        np.isfinite(df["field_microgauss"].to_numpy(dtype=float))
        & np.isfinite(df["gas_mass_density"].to_numpy(dtype=float))
        & ~df["density_floor_clamped"].to_numpy(dtype=bool)
    )


def _edge_median(values: np.ndarray) -> float | None:
    """Median of the outer ``EDGE_FRACTION`` of finite values (radius-sorted input)."""
    arr = np.asarray(values, dtype=float)
    arr = arr[np.isfinite(arr)]
    if arr.size == 0:
        return None
    n = min(arr.size, max(RESOLVED_FIELD.MIN_SHELLS_IN_FIELD_RANGE, int(np.ceil(arr.size * RESOLVED_FIELD.EDGE_FRACTION))))
    return float(np.median(arr[-n:]))


def _coverage(outward: np.ndarray, gap: np.ndarray) -> float:
    """
    Signed edge coverage over the outer ``EDGE_FRACTION`` of usable shells (sorted by radius).

    Medians, not means: the spherical-shell inversion of V_gas (theory §5.2) gives a near-zero
    ρ_gas on shells where the enclosed gas mass barely grows, and one such shell can inflate a_B
    by orders of magnitude. A gap whose edge median is not positive has no deficit to cover; the
    ratio is then NaN and the galaxy is flagged ``fail_no_positive_gap``.
    """
    gap_edge = _edge_median(gap)
    if gap_edge is None or not np.isfinite(gap_edge) or gap_edge <= 0:
        return float("nan")
    return signed_coverage_ratio(_edge_median(outward), gap_edge)


def _accelerations_for_profile(
    profile: RadioFieldProfile,
    radius_kpc: np.ndarray,
    radius_m: np.ndarray,
    rho: np.ndarray,
    **overrides: Any,
) -> tuple[np.ndarray, dict[str, np.ndarray]]:
    b_ug, dlnb_per_kpc = field_microgauss_at(profile, radius_kpc, **overrides)
    acc = radial_magnetic_accelerations(
        radius_m=radius_m,
        field_tesla=microgauss_to_tesla(b_ug),
        dlnb_dr_per_m=dlnb_per_kpc / _KPC_IN_M,
        gas_mass_density_kg_m3=rho,
    )
    return b_ug, acc


def _monte_carlo_band(
    profile: RadioFieldProfile,
    radius_kpc: np.ndarray,
    radius_m: np.ndarray,
    rho: np.ndarray,
    usable: np.ndarray,
    gap: np.ndarray,
) -> dict[str, tuple[float, float]]:
    """p16/p84 of the signed coverage from the published B errors (band collapses without errors)."""
    rng = np.random.default_rng(int(UNCERTAINTY.MC_DEFAULT_SEED))
    n = int(UNCERTAINTY.MC_DEFAULT_SAMPLES)
    draws: dict[str, list[float]] = {g: [] for g in GEOMETRIES}
    for _ in range(n):
        if profile.kind == PROFILE_EXPONENTIAL:
            b0_err = profile.b0_err_ug if np.isfinite(profile.b0_err_ug) else 0.0
            l_err = profile.scale_length_err_kpc if np.isfinite(profile.scale_length_err_kpc) else 0.0
            overrides = {
                "b0_ug": max(rng.normal(profile.b0_ug, b0_err), np.finfo(float).tiny),
                "scale_length_kpc": max(rng.normal(profile.scale_length_kpc, l_err), np.finfo(float).tiny),
            }
        elif profile.kind == PROFILE_TABULATED:
            err = np.where(np.isfinite(profile.b_err_ug), profile.b_err_ug, 0.0)
            sample = rng.normal(profile.b_ug, err)
            overrides = {"b_tabulated_ug": np.maximum(sample, np.finfo(float).tiny)}
        else:
            return {g: (float("nan"), float("nan")) for g in GEOMETRIES}
        _, acc = _accelerations_for_profile(profile, radius_kpc, radius_m, rho, **overrides)
        for g in GEOMETRIES:
            draws[g].append(_coverage(acc[f"accel_{g}_m_s2"][usable], gap[usable]))
    band: dict[str, tuple[float, float]] = {}
    for g in GEOMETRIES:
        arr = np.asarray(draws[g], dtype=float)
        arr = arr[np.isfinite(arr)]
        band[g] = (
            (float(np.quantile(arr, 0.16)), float(np.quantile(arr, 0.84)))
            if arr.size
            else (float("nan"), float("nan"))
        )
    return band


def evaluate_galaxy(
    profile: RadioFieldProfile,
    rotation_dataframe: pd.DataFrame,
    distance_mpc: float | None,
) -> ResolvedGalaxyResult:
    """Run the resolved-field balance for one galaxy (pure function; no I/O)."""
    flags: list[str] = []
    base = {
        "galaxy_name": profile.galaxy,
        "profile_kind": profile.kind,
        "reference_bibcode": ";".join(profile.references),
        "value_origin": ";".join(profile.value_origins),
        "sparc_distance_mpc": distance_mpc,
        "paper_distance_mpc": profile.distance_mpc_assumed,
    }
    if profile.figure_read:
        flags.append(WARN_FIGURE_READ)
    if not profile.is_radially_resolved:
        flags.append(FAIL_NO_RADIAL_PROFILE)
        return ResolvedGalaxyResult({**base, "is_reliable": False, "audit_flags": flags}, None)

    scaled = profile.rescaled_to_distance(distance_mpc)
    df = BaryonicGapCalculator().compute(rotation_dataframe.copy())
    radius_kpc = df["radius_kpc"].to_numpy(dtype=float)
    radius_m = df["radius_m"].to_numpy(dtype=float)
    rho, _thickness, clamped, _stellar_fraction, stellar_dominated, _residual = (
        GasDensityEstimator().shell_gas_mass_density(
            radius_m,
            df["gas_velocity_kms"].to_numpy(dtype=float),
            radius_kpc,
            disk_velocity_kms=df["disk_velocity_kms"].to_numpy(dtype=float),
            bulge_velocity_kms=df["bulge_velocity_kms"].to_numpy(dtype=float),
            baryonic_velocity_kms=df["baryonic_velocity_kms"].to_numpy(dtype=float),
            observed_velocity_kms=df["observed_velocity_kms"].to_numpy(dtype=float),
        )
    )
    b_ug, acc = _accelerations_for_profile(scaled, radius_kpc, radius_m, rho)
    df["gas_mass_density"] = rho
    df["density_floor_clamped"] = np.asarray(clamped, dtype=bool)
    df["stellar_dominated"] = np.asarray(stellar_dominated, dtype=bool)
    df["field_microgauss"] = b_ug
    for g in GEOMETRIES:
        df[f"accel_{g}_m_s2"] = acc[f"accel_{g}_m_s2"]
        # Inward-positive copy, directly comparable with the inward gap.
        df[f"accel_{g}_inward_m_s2"] = -acc[f"accel_{g}_m_s2"]
    usable = _usable_mask(df)
    df["usable_shell"] = usable
    gap = df["acceleration_gap"].to_numpy(dtype=float)

    n_in_range = int(np.count_nonzero(np.isfinite(b_ug)))
    n_usable = int(np.count_nonzero(usable))
    lo, hi = scaled.radial_range_kpc()
    summary: dict[str, Any] = {
        **base,
        "field_range_kpc_min": lo,
        "field_range_kpc_max": hi,
        "rotation_curve_r_max_kpc": float(np.nanmax(radius_kpc)) if radius_kpc.size else float("nan"),
        "n_shells_in_field_range": n_in_range,
        "n_shells_usable": n_usable,
        "field_microgauss_median": float(np.nanmedian(b_ug[usable])) if n_usable else float("nan"),
        "stellar_dominated_fraction": (
            float(np.mean(df["stellar_dominated"].to_numpy(dtype=bool)[usable])) if n_usable else float("nan")
        ),
    }
    if n_usable and summary["stellar_dominated_fraction"] > RELIABILITY_CUTS.MAX_STELLAR_DOMINANCE_FRACTION_FOR_RELIABILITY:
        flags.append(WARN_STELLAR_DOMINATED)
    if n_usable < RESOLVED_FIELD.MIN_SHELLS_IN_FIELD_RANGE:
        flags.append(FAIL_TOO_FEW_SHELLS)
        summary.update({"is_reliable": False, "audit_flags": flags})
        return ResolvedGalaxyResult(summary, df)

    summary["gap_edge_median_m_s2"] = _edge_median(gap[usable])
    if summary["gap_edge_median_m_s2"] is None or summary["gap_edge_median_m_s2"] <= 0:
        # Inside the radio range the baryons already explain the rotation: nothing to cover.
        flags.append(FAIL_NO_POSITIVE_GAP)
        summary.update({"is_reliable": False, "audit_flags": flags})
        return ResolvedGalaxyResult(summary, df)
    for g in GEOMETRIES:
        summary[f"coverage_{g}"] = _coverage(acc[f"accel_{g}_m_s2"][usable], gap[usable])
    band = _monte_carlo_band(scaled, radius_kpc, radius_m, rho, usable, gap)
    for g in GEOMETRIES:
        summary[f"coverage_{g}_p16"], summary[f"coverage_{g}_p84"] = band[g]

    if n_usable >= RESOLVED_FIELD.MIN_SHELLS_FOR_SHAPE_TEST:
        summary["pearson_pressure_vs_gap"] = pearson_correlation_coefficient(
            gap[usable], -acc["accel_pressure_m_s2"][usable]
        )
        summary["pearson_azimuthal_vs_gap"] = pearson_correlation_coefficient(
            gap[usable], -acc["accel_azimuthal_m_s2"][usable]
        )
    else:
        flags.append(WARN_NO_SHAPE_TEST)
        summary["pearson_pressure_vs_gap"] = None
        summary["pearson_azimuthal_vs_gap"] = None

    summary.update({"is_reliable": not any(f.startswith("fail_") for f in flags), "audit_flags": flags})
    return ResolvedGalaxyResult(summary, df)


def _format(value: Any, spec: str = ".3g") -> str:
    if value is None:
        return "—"
    try:
        f = float(value)
    except (TypeError, ValueError):
        return str(value)
    return format(f, spec) if np.isfinite(f) else "—"


def build_report(rows: list[dict[str, Any]]) -> str:
    """Markdown table regenerated every run; definitions only, no interpretation."""
    lines = [
        "# Resolved-field test (radio-synchrotron B(r))",
        "",
        "Regenerated by `python -m src.resolved_field`. Inputs: SPARC rotation curves and the",
        "published total-field profiles in `sources/radio_synchrotron/b_field_profiles.csv`.",
        "",
        "**Coverage is signed**: `(-med(a_B)_edge) / med(gap)_edge` over the outer 20% of usable",
        "shells, with `a_B` outward-positive (medians: one shell with a near-zero shell-inverted",
        "gas density cannot drive the result).",
        "`+1` closes the gap, `0` adds nothing, negative means the magnetic force pushes gas",
        "outward and makes the gap larger. Three geometries bracket the field:",
        "",
        "- `pressure`: pressure gradient only (the ansatz of eq. 2.5 in the theory file);",
        "- `azimuthal`: fully ordered azimuthal field (pressure plus hoop tension, the most inward case);",
        "- `isotropic`: fully tangled field (net stress = one third of the pressure).",
        "",
        "Density is the total gas density from the SPARC gas curve; density-clamped shells are",
        "excluded. Stellar-dominated shells are kept (V_gas does not depend on the stars and the",
        "gap is already net of them) and flagged `warn_stellar_dominated` when they are most of",
        "the overlap. The field is never extrapolated outside the radio range. `[p16, p84]`",
        "comes from the published B errors only (not from the equipartition assumption).",
        "",
        "| galaxy | profile | shells | stellar share | B median (µG) | pressure [p16, p84] | azimuthal [p16, p84] | isotropic | Pearson (pressure) | flags | reference |",
        "|---|---|---:|---:|---:|---|---|---:|---:|---|---|",
    ]
    for r in rows:
        def band(g: str) -> str:
            return (
                f"{_format(r.get(f'coverage_{g}'))} "
                f"[{_format(r.get(f'coverage_{g}_p16'))}, {_format(r.get(f'coverage_{g}_p84'))}]"
            )

        lines.append(
            "| {g} | {k} | {n} | {st} | {b} | {p} | {a} | {i} | {pe} | {f} | {ref} |".format(
                st=_format(r.get("stellar_dominated_fraction"), ".2f"),
                g=r.get("galaxy_name"),
                k=r.get("profile_kind"),
                n=r.get("n_shells_usable", "—"),
                b=_format(r.get("field_microgauss_median")),
                p=band("pressure") if "coverage_pressure" in r else "—",
                a=band("azimuthal") if "coverage_azimuthal" in r else "—",
                i=_format(r.get("coverage_isotropic")),
                pe=_format(r.get("pearson_pressure_vs_gap"), ".2f"),
                f=", ".join(r.get("audit_flags") or []) or "—",
                ref=r.get("reference_bibcode") or "—",
            )
        )
    tested = [r for r in rows if r.get("is_reliable")]
    lines += [
        "",
        f"Profiles with a usable radial field: **{len(tested)}** of {len(rows)} listed "
        f"({len({r['galaxy_name'] for r in tested})} galaxies; one row per paper).",
    ]
    if tested:
        for g in GEOMETRIES:
            vals = np.array([float(r[f"coverage_{g}"]) for r in tested if np.isfinite(float(r[f"coverage_{g}"]))])
            if vals.size:
                lines.append(
                    f"- `{g}`: median {np.median(vals):.3g}; negative in {int(np.sum(vals < 0))} of {vals.size}."
                )
    lines.append("")
    return "\n".join(lines)


def run_resolved_field(
    *,
    project_root: Path,
    profiles_csv: Path | None = None,
    galaxies: list[str] | None = None,
    output_dir: Path | None = None,
) -> list[dict[str, Any]]:
    """Evaluate every galaxy that has a radio profile; write summary CSV, shells CSVs and report."""
    profiles_path = profiles_csv or (project_root / RADIO_FIELD_PROFILES_CSV)
    profiles = RadioMagneticFieldProvider(profiles_path).load_profiles()
    if galaxies:
        wanted = {g.replace(" ", "").upper() for g in galaxies}
        profiles = [p for p in profiles if p.galaxy in wanted]
    out_dir = output_dir or (project_root / RESULTS_DIRNAME / RESULTS_RESOLVED_FIELD_DIRNAME)
    shells_dir = out_dir / "galaxies"
    shells_dir.mkdir(parents=True, exist_ok=True)

    sparc = SparcProvider()
    rows: list[dict[str, Any]] = []
    for profile in profiles:
        name = profile.galaxy
        reference = profile.references[0] if profile.references else "noref"
        rotmod = project_root / SPARC_DIR / f"{name}_rotmod.dat"
        if not rotmod.exists():
            rows.append(
                {
                    "galaxy_name": name,
                    "profile_kind": profile.kind,
                    "reference_bibcode": reference,
                    "is_reliable": False,
                    "audit_flags": [FAIL_NO_ROTATION_CURVE],
                }
            )
            continue
        rotation_df, distance_mpc = sparc.load_rotation_curve(rotmod)
        result = evaluate_galaxy(profile, rotation_df, distance_mpc)
        rows.append(result.summary)
        if result.shells is not None:
            safe_ref = "".join(ch if ch.isalnum() else "_" for ch in reference)
            result.shells.to_csv(
                shells_dir / f"{name}_{safe_ref}_{profile.kind}_resolved_field.csv", index=False
            )

    summary_df = pd.DataFrame(rows)
    if "audit_flags" in summary_df.columns:
        summary_df["audit_flags"] = summary_df["audit_flags"].apply(lambda v: ";".join(v or []))
    summary_df.to_csv(out_dir / RESOLVED_FIELD_SUMMARY_FILENAME, index=False)
    (out_dir / RESOLVED_FIELD_REPORT_FILENAME).write_text(build_report(rows), encoding="utf-8")
    return rows


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Resolved-field (radio-synchrotron) magnetic balance test.")
    parser.add_argument("--galaxies", nargs="*", default=None, help="SPARC names; default: every profile.")
    parser.add_argument("--profiles", type=Path, default=None, help="Override the profiles CSV path.")
    parser.add_argument("--project-root", type=Path, default=Path.cwd())
    parser.add_argument("--output-dir", type=Path, default=None)
    args = parser.parse_args(argv)
    rows = run_resolved_field(
        project_root=args.project_root.resolve(),
        profiles_csv=args.profiles,
        galaxies=args.galaxies,
        output_dir=args.output_dir,
    )
    tested = sum(1 for r in rows if r.get("is_reliable"))
    print(f"Resolved-field test: {tested} of {len(rows)} profiles usable (one row per paper).")
    return 0
