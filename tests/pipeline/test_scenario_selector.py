import numpy as np
import pytest

from src.pipeline.per_galaxy.scenario_selector import select_best_scenario, select_reference_scenario


def test_reference_scenario_ignores_how_close_the_ratio_is_to_unity():
    # The row closest to 1 must NOT win: selection is fixed before looking at results.
    metrics = [
        {"is_reliable": True, "ionization_fraction": 1.0, "theoretical_gap_coverage_ratio": 50.0},
        {"is_reliable": True, "ionization_fraction": 0.01, "theoretical_gap_coverage_ratio": 1.0},
    ]
    assert select_reference_scenario(metrics) is metrics[0]


def test_reference_scenario_prefers_total_gas_row_wherever_it_sits():
    metrics = [
        {"is_reliable": True, "ionization_fraction": 0.001, "theoretical_gap_coverage_ratio": 1.0},
        {"is_reliable": False, "ionization_fraction": 1.0, "theoretical_gap_coverage_ratio": np.nan},
    ]
    assert select_reference_scenario(metrics) is metrics[1]


def test_reference_scenario_falls_back_to_first_row():
    metrics = [{"is_reliable": False, "theoretical_gap_coverage_ratio": np.nan}]
    assert select_reference_scenario(metrics) is metrics[0]


def test_legacy_name_is_the_same_function():
    assert select_best_scenario is select_reference_scenario


def test_empty_grid_raises():
    with pytest.raises(ValueError):
        select_reference_scenario([])
