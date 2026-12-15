"""
Radial Lorentz-force accelerations from a radially resolved magnetic-field profile B(r).

This is the physics behind the radio-synchrotron path. Unlike the Planck path, the field
amplitude is measured (equipartition, not a CMB anchor: problem 2), and the gradient comes from
how B changes along the galaxy radius instead of one sky-pixel contrast per galaxy (problem 3).
Every acceleration is returned **signed and outward-positive**, the convention of the rest of
the engine; the kinematic gap is an inward requirement, so a magnetic term only helps when it is
negative here (problem 4). The inertial density is the total gas density: ions and neutrals are
collisionally coupled far faster than an orbital period (problem 5).

With ``U = B²/(2μ₀)`` the magnetic energy density, three geometries bracket the radial force per
unit volume:

* pressure only (the ansatz of eq. 2.5):        f_r = -dU/dr
* purely azimuthal, ordered field (hoop stress):  f_r = -dU/dr - 2U/r
* isotropic tangled field (stress -U/3 δ_ij):     f_r = -(1/3) dU/dr

and ``a_r = f_r / ρ_gas``. A field that falls outward (dU/dr < 0) makes the pressure term push
gas *outward*, i.e. it reduces the rotation speed instead of supporting it; only the hoop stress
of an ordered azimuthal field pulls inward, and only where ``r < l_B`` for an exponential field
with scale length ``l_B`` (because dU/dr = -2U/l_B there).
"""

from __future__ import annotations

import numpy as np

from src.config.thresholds import UNIVERSAL_CONSTANTS
from src.providers.radio_bfield import (
    PROFILE_EXPONENTIAL,
    PROFILE_TABULATED,
    RadioFieldProfile,
)

from .diagnostics.plasma import TESLA_PER_MICROGAUSS

__all__ = [
    "field_microgauss_at",
    "radial_magnetic_accelerations",
]

MU0 = UNIVERSAL_CONSTANTS.MU0_SI


def field_microgauss_at(
    profile: RadioFieldProfile,
    radius_kpc: np.ndarray,
    *,
    b0_ug: float | None = None,
    scale_length_kpc: float | None = None,
    b_tabulated_ug: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Evaluate ``B(r)`` (µG) and ``d ln B / dr`` (1/kpc) on the rotation-curve radii.

    Radii outside the measured range return NaN: the field is never extrapolated beyond the
    radio data. Tabulated profiles are interpolated linearly in ``ln B`` (piecewise exponential,
    the natural shape of synchrotron disks). The optional overrides feed Monte-Carlo draws.
    """
    r = np.asarray(radius_kpc, dtype=float)
    b = np.full_like(r, np.nan, dtype=float)
    dlnb = np.full_like(r, np.nan, dtype=float)
    lo, hi = profile.radial_range_kpc()
    if not (np.isfinite(lo) and np.isfinite(hi)) or hi <= lo:
        return b, dlnb
    inside = np.isfinite(r) & (r >= lo) & (r <= hi)

    if profile.kind == PROFILE_EXPONENTIAL:
        b0 = float(profile.b0_ug if b0_ug is None else b0_ug)
        length = float(profile.scale_length_kpc if scale_length_kpc is None else scale_length_kpc)
        if not (np.isfinite(b0) and b0 > 0 and np.isfinite(length) and length > 0):
            return b, dlnb
        with np.errstate(over="ignore", divide="ignore"):
            # Monte-Carlo draws can make l_B tiny; exp(-r/l) then underflows to 0 (B → 0).
            b[inside] = b0 * np.exp(-r[inside] / length)
        dlnb[inside] = -1.0 / length
        return b, dlnb

    if profile.kind == PROFILE_TABULATED:
        values = np.asarray(profile.b_ug if b_tabulated_ug is None else b_tabulated_ug, dtype=float)
        ok = np.isfinite(profile.r_kpc) & np.isfinite(values) & (values > 0)
        r_tab = profile.r_kpc[ok]
        ln_b = np.log(values[ok])
        if r_tab.size < 2:
            return b, dlnb
        b[inside] = np.exp(np.interp(r[inside], r_tab, ln_b))
        # Slope of the interpolant: constant on each tabulated interval.
        slopes = np.diff(ln_b) / np.diff(r_tab)
        idx = np.clip(np.searchsorted(r_tab, r[inside], side="right") - 1, 0, slopes.size - 1)
        dlnb[inside] = slopes[idx]
        return b, dlnb

    return b, dlnb


def radial_magnetic_accelerations(
    *,
    radius_m: np.ndarray,
    field_tesla: np.ndarray,
    dlnb_dr_per_m: np.ndarray,
    gas_mass_density_kg_m3: np.ndarray,
) -> dict[str, np.ndarray]:
    """
    Outward-positive radial accelerations (m/s²) for the three field geometries.

    ``dU/dr = 2U · d ln B/dr`` uses the analytic slope of the profile rather than a finite
    difference on the (uneven) rotation-curve grid.
    """
    r = np.asarray(radius_m, dtype=float)
    b = np.asarray(field_tesla, dtype=float)
    dlnb = np.asarray(dlnb_dr_per_m, dtype=float)
    rho = np.asarray(gas_mass_density_kg_m3, dtype=float)

    energy_density = b**2 / (2.0 * MU0)
    d_energy_dr = 2.0 * energy_density * dlnb
    with np.errstate(divide="ignore", invalid="ignore"):
        valid_rho = np.where(np.isfinite(rho) & (rho > 0), rho, np.nan)
        pressure = -d_energy_dr / valid_rho
        azimuthal = (-d_energy_dr - 2.0 * energy_density / r) / valid_rho
        isotropic = -(d_energy_dr / 3.0) / valid_rho
    return {
        "magnetic_energy_density_j_m3": energy_density,
        "accel_pressure_m_s2": pressure,
        "accel_azimuthal_m_s2": azimuthal,
        "accel_isotropic_m_s2": isotropic,
    }


def microgauss_to_tesla(b_ug: np.ndarray) -> np.ndarray:
    """Convert µG to T (1 µG = 1e-10 T)."""
    return np.asarray(b_ug, dtype=float) * TESLA_PER_MICROGAUSS
