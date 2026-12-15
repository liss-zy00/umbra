"""
Inverse test: the weakest magnetic field that would close the rotation gap by itself.

The forward tests (Planck path, resolved radio path) take a field and ask how much of the gap it
covers. This module turns the question around: given the gap ``g(r) = a_obs - a_bar`` and the gas
that must carry the force, what is the *minimum* field that supplies ``ρ_gas g`` inward at every
radius? The answer can then be compared with fields that are measured.

Geometry. An axisymmetric, purely azimuthal field ``B_φ(r)`` is the most favourable case: it is the
only axisymmetric configuration whose tension points inward. With ``U = B²/2μ₀`` its radial
Lorentz force per volume is (theory eq. 3.11, azimuthal)

    f_r = -dU/dr - 2U/r = -(1/r²) d(r² U)/dr .

Asking ``-f_r = ρ_gas g`` gives the first-order equation

    d(r² U)/dr = r² ρ_gas(r) g(r) ,

whose smallest non-negative solution from a starting radius ``r_s`` is

    r² U(r) = C + I(r),   I(r) = ∫_{r_s}^{r} r'² ρ_gas g dr',   C = max(0, -min I) .

Any other azimuthal field that balances the gap has ``U`` at least this large at every radius,
so ``B_min = √(2 μ₀ U)`` is a lower bound for this geometry.

Gas. ``r² ρ_gas dr`` is written through the enclosed gas mass ``M_gas(r) = V_gas |V_gas| r / G``
(SPARC's gas curve, helium included), which avoids differencing a noisy density shell by shell:

- ``spherical`` (the theory's own estimator, §3.2): ``ρ = dM/dr / (4π r²)`` → ``d(r²U) = g dM / 4π``.
  Spreading a thin disk over a sphere dilutes the gas by ``h/r``, so this is the low (favourable)
  bound once ``r > h``.
- ``slab`` (gas in a layer of half-thickness ``h``): ``ρ = dM/dr / (4π r h)`` →
  ``d(r²U) = g r dM / (4π h)``. This is the physical case; ``h`` is an input.

Local tension-only balance ``B²/(μ₀ r) = ρ g`` fixes the Alfvén speed the field would need,
``v_A = B/√(μ₀ ρ) = √(g r)``, independent of the density. ``√(g r)`` is the velocity the gap
represents (``V_obs² - V_bar²`` under the square root), so a field that holds the rotation up must
have an Alfvén speed of that order.
"""

from __future__ import annotations

import numpy as np

from src.config.thresholds import UNIVERSAL_CONSTANTS

DENSITY_SPHERICAL = "spherical"
DENSITY_SLAB = "slab"

TESLA_PER_MICROGAUSS = 1.0e-10


def enclosed_gas_mass_kg(radius_m: np.ndarray, gas_velocity_kms: np.ndarray) -> np.ndarray:
    """
    ``M_gas(<r) = V_gas |V_gas| r / G``, clipped at zero and made non-decreasing.

    SPARC lists negative V_gas where the gas has a central hole (net outward pull); the enclosed
    mass there is taken as zero. The running maximum stops a dip in V_gas² r (measurement noise)
    from counting as negative gas.
    """
    r = np.asarray(radius_m, dtype=float)
    v = np.asarray(gas_velocity_kms, dtype=float) * 1.0e3
    mass = np.clip(v * np.abs(v) * r / float(UNIVERSAL_CONSTANTS.G_SI), 0.0, None)
    mass = np.where(np.isfinite(mass), mass, 0.0)
    return np.maximum.accumulate(mass)


def minimum_azimuthal_energy_density(
    radius_m: np.ndarray,
    enclosed_gas_mass_kg: np.ndarray,
    gap_m_s2: np.ndarray,
    *,
    density_model: str = DENSITY_SPHERICAL,
    half_thickness_m: float | None = None,
    start_index: int = 0,
) -> np.ndarray:
    """
    Smallest ``U = B²/2μ₀`` (J m⁻³) of an azimuthal field that supplies ``ρ_gas g`` inward.

    Radii must be sorted ascending. Entries before ``start_index`` are NaN (no requirement is
    imposed there). The integral uses shell-midpoint values of ``g`` (and ``r`` for the slab).
    """
    r = np.asarray(radius_m, dtype=float)
    m = np.asarray(enclosed_gas_mass_kg, dtype=float)
    g = np.asarray(gap_m_s2, dtype=float)
    out = np.full(r.shape, np.nan)
    if r.size == 0 or start_index >= r.size:
        return out
    if density_model == DENSITY_SLAB:
        if half_thickness_m is None or not half_thickness_m > 0:
            raise ValueError("slab density needs a positive half_thickness_m")
    elif density_model != DENSITY_SPHERICAL:
        raise ValueError(f"unknown density_model: {density_model!r}")

    s = int(start_index)
    integral = required_support_integral(
        r, m, g, density_model=density_model, half_thickness_m=half_thickness_m, start_index=s
    )[s:]
    constant = max(0.0, -float(np.min(integral)))
    out[s:] = (constant + integral) / r[s:] ** 2
    return out


def required_support_integral(
    radius_m: np.ndarray,
    enclosed_gas_mass_kg: np.ndarray,
    gap_m_s2: np.ndarray,
    *,
    density_model: str = DENSITY_SPHERICAL,
    half_thickness_m: float | None = None,
    start_index: int = 0,
) -> np.ndarray:
    """
    ``I(r) = ∫_{r_s}^{r} r'² ρ_gas g dr'`` (N m⁻¹), NaN before ``start_index``.

    This is the total inward support the gap demands between ``r_s`` and ``r`` (per steradian,
    weighted by r²). It only uses differences of the enclosed gas mass, never a per-shell density.
    """
    r = np.asarray(radius_m, dtype=float)
    m = np.asarray(enclosed_gas_mass_kg, dtype=float)
    g = np.asarray(gap_m_s2, dtype=float)
    out = np.full(r.shape, np.nan)
    s = int(start_index)
    if r.size == 0 or s >= r.size:
        return out
    rs, ms, gs = r[s:], m[s:], np.where(np.isfinite(g[s:]), g[s:], 0.0)
    dm = np.diff(ms)
    g_mid = 0.5 * (gs[1:] + gs[:-1])
    if density_model == DENSITY_SLAB:
        r_mid = 0.5 * (rs[1:] + rs[:-1])
        increments = g_mid * r_mid * dm / (4.0 * np.pi * float(half_thickness_m))
    else:
        increments = g_mid * dm / (4.0 * np.pi)
    out[s:] = np.concatenate([[0.0], np.cumsum(increments)])
    return out


def azimuthal_support_increments(radius_m: np.ndarray, energy_density_j_m3: np.ndarray) -> np.ndarray:
    """Inward support ``Δ(r²U)`` of an ordered azimuthal field between consecutive radii (exact)."""
    r = np.asarray(radius_m, dtype=float)
    return np.diff(r**2 * np.asarray(energy_density_j_m3, dtype=float))


def isotropic_pressure_support_increments(radius_m: np.ndarray, energy_density_j_m3: np.ndarray) -> np.ndarray:
    """
    Inward support of a tangled (isotropic, direction-less) field between consecutive radii.

    A tangled field has no net tension; its stress is an isotropic pressure ``U/3``, so its inward
    force per volume is ``(1/3) dU/dr`` and the r²-weighted support is ``r_mid² ΔU / 3``. A field
    that weakens outward gives negative support (it pushes the gas outward).
    """
    r = np.asarray(radius_m, dtype=float)
    r_mid = 0.5 * (r[1:] + r[:-1])
    return r_mid**2 * np.diff(np.asarray(energy_density_j_m3, dtype=float)) / 3.0


def capped_fraction_from_increments(supplied: np.ndarray, needed: np.ndarray) -> float:
    """
    ``Σ min(supplied, needed) / Σ needed`` over intervals where the gap needs inward support.

    Support beyond what an interval needs (e.g. where there is little gas) cannot cover a deficit
    elsewhere; outward support (negative) counts against. NaN when nothing is needed.
    """
    supplied = np.asarray(supplied, dtype=float)
    needed = np.asarray(needed, dtype=float)
    mask = np.isfinite(supplied) & np.isfinite(needed) & (needed > 0)
    if not np.any(mask):
        return float("nan")
    return float(np.sum(np.minimum(supplied[mask], needed[mask])) / np.sum(needed[mask]))


def capped_fraction_explained(
    radius_m: np.ndarray, energy_density_j_m3: np.ndarray, required_support_n_m: np.ndarray
) -> float:
    """
    Share of the gap an ordered azimuthal field explains over consecutive rotation points.

    The inward force per volume of an azimuthal field is ``(1/r²) d(r²U)/dr``, so between two
    points it supplies ``Δ(r²U)`` exactly, whatever the profile in between; the gap needs
    ``ΔI = ∫ r² ρ g dr``. See :func:`capped_fraction_from_increments` for the capping.
    """
    return capped_fraction_from_increments(
        azimuthal_support_increments(radius_m, energy_density_j_m3),
        np.diff(np.asarray(required_support_n_m, dtype=float)),
    )


def microgauss_to_energy_density(b_ug: np.ndarray | float) -> np.ndarray:
    """``U = B²/2μ₀`` (J m⁻³) from µG."""
    b_t = np.asarray(b_ug, dtype=float) * TESLA_PER_MICROGAUSS
    return b_t**2 / (2.0 * float(UNIVERSAL_CONSTANTS.MU0_SI))


def energy_density_to_microgauss(energy_density_j_m3: np.ndarray) -> np.ndarray:
    """``B = √(2 μ₀ U)`` in µG (NaN stays NaN)."""
    u_arr = np.asarray(energy_density_j_m3, dtype=float)
    return np.sqrt(2.0 * float(UNIVERSAL_CONSTANTS.MU0_SI) * u_arr) / TESLA_PER_MICROGAUSS


def required_alfven_speed_kms(radius_m: np.ndarray, gap_m_s2: np.ndarray) -> np.ndarray:
    """Local tension-only requirement ``v_A = √(g r)`` in km/s; NaN where the gap is not positive."""
    g = np.asarray(gap_m_s2, dtype=float)
    r = np.asarray(radius_m, dtype=float)
    with np.errstate(invalid="ignore"):
        return np.where(g > 0, np.sqrt(g * r) / 1.0e3, np.nan)
