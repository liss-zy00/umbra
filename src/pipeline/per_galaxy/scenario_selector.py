"""Pick the reference scenario row for the per-galaxy headline (fixed a priori, never by fit)."""

from __future__ import annotations

from typing import Any

import numpy as np

from src.physics import IONIZATION_FRACTIONS


def select_reference_scenario(all_scenario_metrics: list[dict[str, Any]]) -> dict[str, Any]:
    """
    Return the scenario row that carries the headline, chosen **before** looking at results.

    Earlier versions minimised ``|log10(ratio)|`` over the (Δx, f_ion) grid, i.e. they kept the
    knob setting that landed closest to unity. Nine tries per galaxy with the best one kept
    inflates apparent agreement (problem 5 of the 14/12 review). The headline now uses the
    physical Δx and the total gas density, so it no longer depends on the grid; the grid rows
    differ only in the ``scenario_dx_gap_coverage_ratio`` sensitivity column.

    The reference is the first row whose ionization fraction equals the fixed physical value
    (``IONIZATION_FRACTIONS[0]`` = 1.0); otherwise the first row.
    """
    if not all_scenario_metrics:
        raise ValueError("No scenario metrics to select from.")
    reference_ion = float(IONIZATION_FRACTIONS[0])
    for metrics in all_scenario_metrics:
        ion = metrics.get("ionization_fraction")
        if ion is not None and np.isclose(float(ion), reference_ion):
            return metrics
    return all_scenario_metrics[0]


# Backwards-compatible name: callers and notebooks imported ``select_best_scenario``.
select_best_scenario = select_reference_scenario
