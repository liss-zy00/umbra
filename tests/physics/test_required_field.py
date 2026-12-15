"""Inverse test: analytic checks of the minimum azimuthal field."""

from __future__ import annotations

import numpy as np
import pytest

from src.config.thresholds import UNIVERSAL_CONSTANTS
from src.physics.required_field import (
    DENSITY_SLAB,
    DENSITY_SPHERICAL,
    energy_density_to_microgauss,
    enclosed_gas_mass_kg,
    minimum_azimuthal_energy_density,
    required_alfven_speed_kms,
)

KPC = 3.0856775814913673e19


def _uniform_sphere(rho: float, r: np.ndarray) -> np.ndarray:
    return 4.0 / 3.0 * np.pi * rho * r**3


def test_spherical_matches_analytic_uniform_density_and_gap() -> None:
    # d(r²U)/dr = r² ρ g with constant ρ, g from r0 → r²U = ρ g (r³ - r0³)/3.
    rho, g = 1e-22, 3e-11
    r = np.linspace(2.0, 30.0, 4001) * KPC
    u_num = minimum_azimuthal_energy_density(r, _uniform_sphere(rho, r), np.full_like(r, g))
    u_exact = rho * g * (r**3 - r[0] ** 3) / (3.0 * r**2)
    assert np.allclose(u_num[1:], u_exact[1:], rtol=1e-4)
    assert u_num[0] == 0.0


def test_slab_is_denser_than_spherical_by_r_over_h() -> None:
    # Same dM/dr: slab ρ = sphere ρ · r/h, so U_slab/U_sph → about r/h for a growing integral.
    rho, g, h = 1e-22, 3e-11, 1.0 * KPC
    r = np.linspace(10.0, 11.0, 2001) * KPC
    m = _uniform_sphere(rho, r)
    u_sph = minimum_azimuthal_energy_density(r, m, np.full_like(r, g), density_model=DENSITY_SPHERICAL)
    u_slab = minimum_azimuthal_energy_density(
        r, m, np.full_like(r, g), density_model=DENSITY_SLAB, half_thickness_m=h
    )
    assert u_slab[-1] / u_sph[-1] == pytest.approx(10.5, rel=0.01)


def test_negative_gap_never_gives_negative_energy() -> None:
    r = np.linspace(1.0, 20.0, 200) * KPC
    g = np.where(r < 5 * KPC, -2e-11, 1e-11)
    u_min = minimum_azimuthal_energy_density(r, _uniform_sphere(1e-22, r), g)
    assert np.all(u_min >= 0)
    assert np.min(u_min) == pytest.approx(0.0, abs=1e-30)


def test_start_index_imposes_nothing_inside() -> None:
    r = np.linspace(1.0, 20.0, 50) * KPC
    u_min = minimum_azimuthal_energy_density(r, _uniform_sphere(1e-22, r), np.full_like(r, 1e-11), start_index=25)
    assert np.all(np.isnan(u_min[:25]))
    assert u_min[25] == 0.0 and u_min[-1] > 0


def test_linear_in_gap() -> None:
    r = np.linspace(1.0, 20.0, 50) * KPC
    m = _uniform_sphere(1e-22, r)
    u1 = minimum_azimuthal_energy_density(r, m, np.full_like(r, 1e-11))
    u2 = minimum_azimuthal_energy_density(r, m, np.full_like(r, 2e-11))
    assert np.allclose(u2[1:], 2 * u1[1:])


def test_slab_requires_thickness_and_known_model() -> None:
    r = np.array([1.0, 2.0]) * KPC
    with pytest.raises(ValueError):
        minimum_azimuthal_energy_density(r, r, r, density_model=DENSITY_SLAB)
    with pytest.raises(ValueError):
        minimum_azimuthal_energy_density(r, r, r, density_model="cube")


def test_enclosed_mass_is_monotone_and_ignores_central_hole() -> None:
    r = np.array([1.0, 2.0, 3.0, 4.0]) * KPC
    v = np.array([-5.0, 20.0, 18.0, 25.0])
    m = enclosed_gas_mass_kg(r, v)
    assert m[0] == 0.0
    assert np.all(np.diff(m) >= 0)
    assert m[1] == pytest.approx((20e3) ** 2 * r[1] / UNIVERSAL_CONSTANTS.G_SI)


def test_microgauss_and_alfven_speed() -> None:
    b_t = 1e-9  # 10 µG
    u_b = b_t**2 / (2 * UNIVERSAL_CONSTANTS.MU0_SI)
    assert energy_density_to_microgauss(np.array([u_b]))[0] == pytest.approx(10.0)
    v = required_alfven_speed_kms(np.array([10 * KPC, 10 * KPC]), np.array([1e-10, -1e-10]))
    assert v[0] == pytest.approx(np.sqrt(1e-10 * 10 * KPC) / 1e3)
    assert np.isnan(v[1])


def test_capped_fraction_counts_only_what_each_interval_needs() -> None:
    from src.physics.required_field import capped_fraction_explained

    r = np.array([1.0, 2.0, 3.0])
    needed = np.array([0.0, 1.0, 2.0])  # ΔI = 1, 1
    # Field supplies Δ(r²U) = 3 then 0.5: the first interval is capped at 1 → (1 + 0.5) / 2.
    u_field = np.array([0.0, 3.0 / 4.0, 3.5 / 9.0])
    assert capped_fraction_explained(r, u_field, needed) == pytest.approx(0.75)
    # Outward push (Δ(r²U) < 0) counts against.
    u_out = np.array([1.0, 0.0, 0.0])
    assert capped_fraction_explained(r, u_out, needed) == pytest.approx(-0.5)
    # Nothing needed: undefined.
    assert np.isnan(capped_fraction_explained(r, u_field, np.zeros(3)))


def test_tangled_field_pressure_pushes_outward_when_it_decays() -> None:
    from src.physics.required_field import (
        azimuthal_support_increments,
        capped_fraction_from_increments,
        isotropic_pressure_support_increments,
    )

    r = np.array([1.0, 2.0, 3.0])
    u_decay = np.array([3.0, 2.0, 1.0])
    assert np.all(isotropic_pressure_support_increments(r, u_decay) < 0)
    assert np.allclose(isotropic_pressure_support_increments(r, np.ones(3)), 0.0)
    # B ∝ 1/r: r²U constant, an ordered azimuthal field exerts no net force.
    assert np.allclose(azimuthal_support_increments(r, 1.0 / r**2), 0.0)
    assert capped_fraction_from_increments(np.array([2.0, -1.0]), np.array([1.0, 1.0])) == pytest.approx(0.0)
