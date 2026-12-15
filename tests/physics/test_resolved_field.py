"""Physical-consistency tests for the radio-synchrotron (resolved-field) path."""

import numpy as np
import pandas as pd
import pytest

from src.config.thresholds import UNIVERSAL_CONSTANTS
from src.physics.resolved_field import (
    field_microgauss_at,
    microgauss_to_tesla,
    radial_magnetic_accelerations,
)
from src.pipeline.resolved_field_runner import (
    FAIL_NO_RADIAL_PROFILE,
    FAIL_TOO_FEW_SHELLS,
    WARN_FIGURE_READ,
    build_report,
    evaluate_galaxy,
    run_resolved_field,
)
from src.providers.radio_bfield import (
    PROFILE_EXPONENTIAL,
    PROFILE_INTEGRATED,
    PROFILE_TABULATED,
    RadioFieldProfile,
    RadioMagneticFieldProvider,
)

KPC = 3.0856775814913673e19
MU0 = UNIVERSAL_CONSTANTS.MU0_SI


def _exp_profile(b0=10.0, length=5.0, r_max=12.0, **kw):
    return RadioFieldProfile(
        galaxy="SYN",
        kind=PROFILE_EXPONENTIAL,
        b0_ug=b0,
        scale_length_kpc=length,
        r_min_kpc=0.0,
        r_max_kpc=r_max,
        distance_mpc_assumed=10.0,
        **kw,
    )


def _gas_dominated_rotation_curve(n=12):
    r = np.linspace(1.0, 12.0, n)
    v_obs = 60.0 * (1.0 - np.exp(-r / 2.0))
    v_gas = 0.6 * v_obs
    v_disk = 0.2 * v_obs
    df = pd.DataFrame(
        {
            "radius_kpc": r,
            "observed_velocity_kms": v_obs,
            "gas_velocity_kms": v_gas,
            "disk_velocity_kms": v_disk,
            "bulge_velocity_kms": np.zeros(n),
        }
    )
    df["baryonic_velocity_kms"] = np.sqrt(v_gas**2 + v_disk**2)
    return df


# --- physics -------------------------------------------------------------------------------------


def test_zero_field_gives_zero_acceleration():
    r_m = np.array([1.0, 2.0, 3.0]) * KPC
    acc = radial_magnetic_accelerations(
        radius_m=r_m,
        field_tesla=np.zeros(3),
        dlnb_dr_per_m=np.full(3, -1.0 / (5 * KPC)),
        gas_mass_density_kg_m3=np.full(3, 1e-21),
    )
    for key in ("accel_pressure_m_s2", "accel_azimuthal_m_s2", "accel_isotropic_m_s2"):
        assert np.allclose(acc[key], 0.0)


def test_exponential_field_pressure_pushes_outward_with_analytic_si_value():
    length_kpc = 5.0
    r_kpc = np.array([2.0, 5.0, 8.0])
    b_ug, dlnb = field_microgauss_at(_exp_profile(length=length_kpc), r_kpc)
    rho = np.full(3, 1e-21)
    acc = radial_magnetic_accelerations(
        radius_m=r_kpc * KPC,
        field_tesla=microgauss_to_tesla(b_ug),
        dlnb_dr_per_m=dlnb / KPC,
        gas_mass_density_kg_m3=rho,
    )
    u_b = microgauss_to_tesla(b_ug) ** 2 / (2 * MU0)
    expected = (2 * u_b / (length_kpc * KPC)) / rho  # outward, m/s²
    assert np.all(acc["accel_pressure_m_s2"] > 0)
    assert np.allclose(acc["accel_pressure_m_s2"], expected, rtol=1e-12)
    assert np.allclose(acc["accel_isotropic_m_s2"], expected / 3.0, rtol=1e-12)


def test_azimuthal_hoop_stress_is_inward_only_inside_the_scale_length():
    length_kpc = 5.0
    r_kpc = np.array([2.0, 4.0, 6.0, 9.0])
    b_ug, dlnb = field_microgauss_at(_exp_profile(length=length_kpc), r_kpc)
    acc = radial_magnetic_accelerations(
        radius_m=r_kpc * KPC,
        field_tesla=microgauss_to_tesla(b_ug),
        dlnb_dr_per_m=dlnb / KPC,
        gas_mass_density_kg_m3=np.full(4, 1e-21),
    )
    az = acc["accel_azimuthal_m_s2"]
    assert np.all(az[r_kpc < length_kpc] < 0)  # inward
    assert np.all(az[r_kpc > length_kpc] > 0)  # outward


def test_tabulated_log_interpolation_reproduces_an_exponential():
    r_tab = np.array([1.0, 4.0, 7.0, 10.0])
    profile = RadioFieldProfile(
        galaxy="SYN",
        kind=PROFILE_TABULATED,
        r_kpc=r_tab,
        b_ug=10.0 * np.exp(-r_tab / 5.0),
        b_err_ug=np.full(4, 1.0),
        distance_mpc_assumed=10.0,
    )
    r = np.array([2.5, 6.0, 9.9])
    b, dlnb = field_microgauss_at(profile, r)
    assert np.allclose(b, 10.0 * np.exp(-r / 5.0), rtol=1e-12)
    assert np.allclose(dlnb, -1.0 / 5.0, rtol=1e-12)


def test_field_is_never_extrapolated_outside_the_radio_range():
    b, dlnb = field_microgauss_at(_exp_profile(r_max=6.0), np.array([3.0, 6.5, 20.0]))
    assert np.isfinite(b[0]) and np.isnan(b[1]) and np.isnan(b[2])
    assert np.isnan(dlnb[2])


# --- provider ------------------------------------------------------------------------------------

HEADER = (
    "galaxy,component,profile_type,r_kpc,b_ug,b_err_ug,b0_ug,b0_err_ug,scale_length_kpc,"
    "scale_length_err_kpc,r_min_kpc,r_max_kpc,distance_mpc_assumed,method,reference_bibcode,"
    "location,value_origin,notes\n"
)


def test_provider_keeps_one_profile_per_paper_and_ignores_ordered(tmp_path):
    csv_path = tmp_path / "profiles.csv"
    csv_path.write_text(
        HEADER
        + "NGC 1234,total,exponential,,,,12,1,6,1,0,15,8,eq,2000XXX..000..000A,T1,table,\n"
        + "NGC 1234,total,tabulated,1,14,2,,,,,,,8,eq,2001YYY..000..000B,T2,table,\n"
        + "NGC 1234,total,tabulated,3,10,2,,,,,,,8,eq,2001YYY..000..000B,T2,table,\n"
        + "NGC 1234,ordered,tabulated,1,5,1,,,,,,,8,eq,2001YYY..000..000B,T2,table,\n"
        + "DDO 1,total,integrated,,4,1,,,,,,,3,eq,2002ZZZ..000..000C,T3,figure_read,\n"
        + "NGC 9,total,projected,2,9,1,,,,,,,9,eq,2003WWW..000..000D,T4,table,\n"
        + "NGC 9,total,projected,4,8,1,,,,,,,9,eq,2003WWW..000..000D,T4,table,\n",
        encoding="utf-8",
    )
    profiles = {(p.galaxy, p.kind): p for p in RadioMagneticFieldProvider(csv_path).load_profiles()}
    assert set(profiles) == {
        ("NGC1234", PROFILE_EXPONENTIAL),
        ("NGC1234", PROFILE_TABULATED),
        ("DDO1", PROFILE_INTEGRATED),
        ("NGC9", "projected"),
    }
    assert np.allclose(profiles[("NGC1234", PROFILE_TABULATED)].b_ug, [14.0, 10.0])
    assert profiles[("NGC1234", PROFILE_TABULATED)].references == ("2001YYY..000..000B",)
    assert not profiles[("DDO1", PROFILE_INTEGRATED)].is_radially_resolved
    assert profiles[("DDO1", PROFILE_INTEGRATED)].figure_read
    assert not profiles[("NGC9", "projected")].is_radially_resolved


def test_exponential_without_b0_is_anchored_by_a_point_of_the_same_paper(tmp_path):
    csv_path = tmp_path / "profiles.csv"
    csv_path.write_text(
        HEADER
        + "NGC 1,total,exponential,,,,,,14,0.2,3,10,5.5,eq,2007AAA..470..539B,S3,text,\n"
        + "NGC 1,total,tabulated,5,15,,,,,,,,5.5,eq,2007AAA..470..539B,S3,text,\n",
        encoding="utf-8",
    )
    (profile,) = RadioMagneticFieldProvider(csv_path).load_profiles()
    assert profile.kind == PROFILE_EXPONENTIAL
    assert profile.b0_ug == pytest.approx(15.0 * np.exp(5.0 / 14.0))
    assert "derived_b0" in profile.value_origins
    b, _ = field_microgauss_at(profile, np.array([5.0]))
    assert b[0] == pytest.approx(15.0)


def test_missing_csv_gives_no_profiles(tmp_path):
    assert RadioMagneticFieldProvider(tmp_path / "absent.csv").load_profiles() == []


def test_rescaling_moves_radii_with_distance_but_not_the_field():
    scaled = _exp_profile(b0=10.0, length=5.0, r_max=12.0).rescaled_to_distance(20.0)
    assert scaled.scale_length_kpc == pytest.approx(10.0)
    assert scaled.r_max_kpc == pytest.approx(24.0)
    assert scaled.b0_ug == pytest.approx(10.0)


# --- runner --------------------------------------------------------------------------------------


def test_exponential_field_widens_the_gap_in_pressure_only_geometry():
    result = evaluate_galaxy(
        _exp_profile(b0=10.0, length=5.0, r_max=12.0, b0_err_ug=1.0, scale_length_err_kpc=1.0),
        _gas_dominated_rotation_curve(),
        10.0,
    )
    s = result.summary
    assert s["is_reliable"] is True
    assert s["n_shells_usable"] >= 3
    assert s["coverage_pressure"] < 0
    assert s["coverage_isotropic"] == pytest.approx(s["coverage_pressure"] / 3.0, rel=1e-9)
    assert s["coverage_pressure_p16"] <= s["coverage_pressure_p84"]
    assert s["pearson_pressure_vs_gap"] is not None


def test_integrated_profile_is_reported_without_coverage():
    profile = RadioFieldProfile(
        galaxy="SYN", kind=PROFILE_INTEGRATED, b_ug=np.array([5.0]), value_origins=("figure_read",)
    )
    s = evaluate_galaxy(profile, _gas_dominated_rotation_curve(), 10.0).summary
    assert s["is_reliable"] is False
    assert FAIL_NO_RADIAL_PROFILE in s["audit_flags"] and WARN_FIGURE_READ in s["audit_flags"]
    assert "coverage_pressure" not in s


def test_profile_outside_the_rotation_curve_has_too_few_shells():
    profile = RadioFieldProfile(
        galaxy="SYN",
        kind=PROFILE_EXPONENTIAL,
        b0_ug=10.0,
        scale_length_kpc=5.0,
        r_min_kpc=30.0,
        r_max_kpc=40.0,
        distance_mpc_assumed=10.0,
    )
    s = evaluate_galaxy(profile, _gas_dominated_rotation_curve(), 10.0).summary
    assert FAIL_TOO_FEW_SHELLS in s["audit_flags"]


def test_run_writes_summary_report_and_shell_tables(tmp_path):
    sparc_dir = tmp_path / "sources" / "sparc" / "rotation_curves"
    sparc_dir.mkdir(parents=True)
    df = _gas_dominated_rotation_curve()
    lines = ["# Distance = 10.0 Mpc"] + [
        f"{r} {v} 2.0 {g} {d} 0.0"
        for r, v, g, d in zip(df.radius_kpc, df.observed_velocity_kms, df.gas_velocity_kms, df.disk_velocity_kms)
    ]
    (sparc_dir / "SYN002_rotmod.dat").write_text("\n".join(lines) + "\n", encoding="utf-8")
    profiles = tmp_path / "profiles.csv"
    profiles.write_text(
        HEADER + "SYN002,total,exponential,,,,10,1,5,1,0,12,10,eq,2000XXX..000..000A,T1,table,\n",
        encoding="utf-8",
    )
    rows = run_resolved_field(project_root=tmp_path, profiles_csv=profiles)
    out = tmp_path / "results" / "resolved_field"
    assert (out / "resolved_field_summary.csv").exists()
    assert list((out / "galaxies").glob("SYN002_*_resolved_field.csv"))
    report = (out / "resolved_field_report.md").read_text(encoding="utf-8")
    assert "SYN002" in report and "signed" in report
    assert rows[0]["coverage_pressure"] < 0
    assert "SYN002" in build_report(rows)
