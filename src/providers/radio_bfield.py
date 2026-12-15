"""
Radio-synchrotron magnetic-field profiles resolved along the galaxy radius.

Why this provider exists (problem 1 of the 14/12 review): Planck's ~5' beam projected at the
SPARC distances (5-80 kpc) is wider than most disks, so Planck Stokes amplitudes toward a galaxy
measure Milky Way dust in the foreground. Radio continuum maps (VLA, WSRT, LOFAR, Effelsberg)
resolve the target disk, and the equipartition assumption turns synchrotron intensity into a
total field strength B_tot(r) in microgauss. Those published profiles are the input here.

Single responsibility: read ``sources/radio_synchrotron/b_field_profiles.csv`` and return one
:class:`RadioFieldProfile` per galaxy. No physics policy lives here.

CSV columns (one header row, UTF-8)::

    galaxy,component,profile_type,r_kpc,b_ug,b_err_ug,b0_ug,b0_err_ug,scale_length_kpc,
    scale_length_err_kpc,r_min_kpc,r_max_kpc,distance_mpc_assumed,method,reference_bibcode,
    location,value_origin,notes

* ``component``: ``total`` (used by the physics) or ``ordered`` (kept as provenance).
* ``profile_type``: ``tabulated`` (one row per radius), ``exponential`` (one row with
  ``b0_ug`` and ``scale_length_kpc`` over ``[r_min_kpc, r_max_kpc]``), ``integrated`` (one
  disk-averaged value) or ``projected`` (edge-on line-of-sight averages at projected offsets).
  The last two carry no radial gradient and therefore cannot test the model.

Every (galaxy, paper, profile type) becomes its own profile: when two papers measured the same
galaxy, both are evaluated and reported side by side; nothing is averaged or chosen.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass, field, replace
from pathlib import Path

import numpy as np

__all__ = [
    "PROFILE_EXPONENTIAL",
    "PROFILE_INTEGRATED",
    "PROFILE_PROJECTED",
    "PROFILE_TABULATED",
    "RadioFieldProfile",
    "RadioMagneticFieldProvider",
]

PROFILE_TABULATED = "tabulated"
PROFILE_EXPONENTIAL = "exponential"
PROFILE_INTEGRATED = "integrated"
PROFILE_PROJECTED = "projected"
VALUE_ORIGIN_DERIVED_B0 = "derived_b0"
_KINDS = (PROFILE_TABULATED, PROFILE_EXPONENTIAL, PROFILE_INTEGRATED, PROFILE_PROJECTED)
COMPONENT_TOTAL = "total"

_REQUIRED_COLUMNS = (
    "galaxy",
    "component",
    "profile_type",
    "r_kpc",
    "b_ug",
    "b_err_ug",
    "b0_ug",
    "b0_err_ug",
    "scale_length_kpc",
    "scale_length_err_kpc",
    "r_min_kpc",
    "r_max_kpc",
    "distance_mpc_assumed",
    "reference_bibcode",
    "value_origin",
)


def _to_float(value: str | None) -> float:
    if value is None:
        return float("nan")
    text = str(value).strip()
    if not text:
        return float("nan")
    try:
        return float(text)
    except ValueError:
        return float("nan")


def normalize_galaxy_name(name: str) -> str:
    """Match SPARC file stems: upper case, no spaces (``NGC 6946`` → ``NGC6946``)."""
    return str(name).replace(" ", "").strip().upper()


@dataclass(frozen=True)
class RadioFieldProfile:
    """Published total-field profile of one galaxy, in the paper's own distance scale."""

    galaxy: str
    kind: str
    r_kpc: np.ndarray = field(default_factory=lambda: np.array([], dtype=float))
    b_ug: np.ndarray = field(default_factory=lambda: np.array([], dtype=float))
    b_err_ug: np.ndarray = field(default_factory=lambda: np.array([], dtype=float))
    b0_ug: float = float("nan")
    b0_err_ug: float = float("nan")
    scale_length_kpc: float = float("nan")
    scale_length_err_kpc: float = float("nan")
    r_min_kpc: float = float("nan")
    r_max_kpc: float = float("nan")
    distance_mpc_assumed: float = float("nan")
    references: tuple[str, ...] = ()
    value_origins: tuple[str, ...] = ()

    @property
    def is_radially_resolved(self) -> bool:
        """True when the profile carries a radial gradient (tabulated or exponential)."""
        if self.kind == PROFILE_TABULATED:
            return int(np.count_nonzero(np.isfinite(self.b_ug) & np.isfinite(self.r_kpc))) >= 2
        if self.kind == PROFILE_EXPONENTIAL:
            return bool(
                np.isfinite(self.b0_ug)
                and np.isfinite(self.scale_length_kpc)
                and self.scale_length_kpc > 0
            )
        return False

    @property
    def figure_read(self) -> bool:
        return "figure_read" in self.value_origins

    def rescaled_to_distance(self, distance_mpc: float | None) -> RadioFieldProfile:
        """
        Move radii to the SPARC distance. Angular sizes are what the radio map measures, so
        physical radii scale linearly with the adopted distance. Surface brightness, and hence
        the equipartition B, does not depend on distance (the weak path-length dependence,
        B ∝ L^(-1/(3+α)), is neglected and documented).
        """
        if (
            distance_mpc is None
            or not np.isfinite(float(distance_mpc))
            or float(distance_mpc) <= 0
            or not np.isfinite(self.distance_mpc_assumed)
            or self.distance_mpc_assumed <= 0
        ):
            return self
        factor = float(distance_mpc) / float(self.distance_mpc_assumed)
        return replace(
            self,
            r_kpc=self.r_kpc * factor,
            scale_length_kpc=self.scale_length_kpc * factor,
            scale_length_err_kpc=self.scale_length_err_kpc * factor,
            r_min_kpc=self.r_min_kpc * factor,
            r_max_kpc=self.r_max_kpc * factor,
            distance_mpc_assumed=float(distance_mpc),
        )

    def radial_range_kpc(self) -> tuple[float, float]:
        """Range where the field was measured; the physics never extrapolates beyond it."""
        if self.kind == PROFILE_TABULATED:
            finite = self.r_kpc[np.isfinite(self.r_kpc) & np.isfinite(self.b_ug)]
            if finite.size == 0:
                return float("nan"), float("nan")
            return float(np.min(finite)), float(np.max(finite))
        lo = self.r_min_kpc if np.isfinite(self.r_min_kpc) else 0.0
        return float(lo), float(self.r_max_kpc)


class RadioMagneticFieldProvider:
    """Load radio-synchrotron B-field profiles keyed by normalised SPARC galaxy name."""

    def __init__(self, csv_path: str | Path) -> None:
        self.csv_path = Path(csv_path)

    def load_profiles(self) -> list[RadioFieldProfile]:
        """
        Return every total-field profile, one per (galaxy, reference, profile type).

        An exponential fit published without ``B0`` gets its amplitude from a tabulated value of
        the **same paper** inside the fit range (``B0 = B(r_a)·exp(r_a/l_B)``, origin tagged
        ``derived_b0``), but only when that paper has no tabulated profile of its own (otherwise
        the tabulated profile already carries the information and the fit is skipped).
        """
        if not self.csv_path.exists():
            return []
        with self.csv_path.open(encoding="utf-8", newline="") as handle:
            rows = [row for row in csv.DictReader(handle) if any((v or "").strip() for v in row.values())]
        if rows:
            missing = [c for c in _REQUIRED_COLUMNS if c not in rows[0]]
            if missing:
                raise ValueError(f"{self.csv_path}: missing columns {missing}")

        grouped: dict[tuple[str, str, str], list[dict[str, str]]] = {}
        for row in rows:
            if (row.get("component") or "").strip().lower() != COMPONENT_TOTAL:
                continue
            name = normalize_galaxy_name(row.get("galaxy", ""))
            kind = (row.get("profile_type") or "").strip().lower()
            reference = (row.get("reference_bibcode") or "").strip()
            if not name or kind not in _KINDS:
                continue
            grouped.setdefault((name, reference, kind), []).append(row)

        profiles: list[RadioFieldProfile] = []
        for (name, reference, kind), group in grouped.items():
            if kind == PROFILE_EXPONENTIAL:
                for row in group:
                    profile = self._build(name, kind, [row])
                    if np.isfinite(profile.b0_ug):
                        profiles.append(profile)
                        continue
                    tab = grouped.get((name, reference, PROFILE_TABULATED), [])
                    if len(tab) >= 2:
                        continue  # the same paper's tabulated profile is evaluated instead
                    anchored = self._anchor_b0(profile, [self._build(name, PROFILE_TABULATED, [t]) for t in tab])
                    profiles.append(anchored)
            elif kind == PROFILE_TABULATED and len(group) < 2 and (name, reference, PROFILE_EXPONENTIAL) in grouped:
                continue  # a single point only anchors the same paper's exponential fit
            else:
                profiles.append(self._build(name, kind, group))
        return sorted(profiles, key=lambda p: (p.galaxy, p.references, p.kind))

    @staticmethod
    def _anchor_b0(profile: RadioFieldProfile, anchors: list[RadioFieldProfile]) -> RadioFieldProfile:
        lo, hi = profile.radial_range_kpc()
        for anchor in anchors:
            r_a, b_a = float(anchor.r_kpc[0]), float(anchor.b_ug[0])
            if (
                np.isfinite(r_a)
                and np.isfinite(b_a)
                and b_a > 0
                and np.isfinite(profile.scale_length_kpc)
                and profile.scale_length_kpc > 0
                and lo <= r_a <= hi
            ):
                b0 = b_a * float(np.exp(r_a / profile.scale_length_kpc))
                b_err = float(anchor.b_err_ug[0]) if anchor.b_err_ug.size else float("nan")
                return replace(
                    profile,
                    b0_ug=b0,
                    b0_err_ug=b_err * b0 / b_a if np.isfinite(b_err) else float("nan"),
                    value_origins=tuple(sorted(set(profile.value_origins) | {VALUE_ORIGIN_DERIVED_B0})),
                )
        return profile

    @staticmethod
    def _build(name: str, kind: str, rows: list[dict[str, str]]) -> RadioFieldProfile:
        reference = (rows[0].get("reference_bibcode") or "").strip()
        origins = tuple(sorted({(r.get("value_origin") or "").strip() for r in rows} - {""}))
        distance = _to_float(rows[0].get("distance_mpc_assumed"))
        if kind in (PROFILE_TABULATED, PROFILE_PROJECTED):
            pts = sorted(
                (
                    (_to_float(r.get("r_kpc")), _to_float(r.get("b_ug")), _to_float(r.get("b_err_ug")))
                    for r in rows
                ),
                key=lambda t: t[0],
            )
            arr = np.array(pts, dtype=float).reshape(-1, 3)
            return RadioFieldProfile(
                galaxy=name,
                kind=kind,
                r_kpc=arr[:, 0],
                b_ug=arr[:, 1],
                b_err_ug=arr[:, 2],
                distance_mpc_assumed=distance,
                references=(reference,) if reference else (),
                value_origins=origins,
            )
        row = rows[0]
        return RadioFieldProfile(
            galaxy=name,
            kind=kind,
            b_ug=np.array([_to_float(row.get("b_ug"))], dtype=float),
            b_err_ug=np.array([_to_float(row.get("b_err_ug"))], dtype=float),
            b0_ug=_to_float(row.get("b0_ug")),
            b0_err_ug=_to_float(row.get("b0_err_ug")),
            scale_length_kpc=_to_float(row.get("scale_length_kpc")),
            scale_length_err_kpc=_to_float(row.get("scale_length_err_kpc")),
            r_min_kpc=_to_float(row.get("r_min_kpc")),
            r_max_kpc=_to_float(row.get("r_max_kpc")),
            distance_mpc_assumed=distance,
            references=(reference,) if reference else (),
            value_origins=origins,
        )
