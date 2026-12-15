"""Regular/total field ratio loader for the inverse test."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from src.pipeline.required_field_runner import load_regular_ratios


def test_load_regular_ratios_median_and_names(tmp_path: Path) -> None:
    csv = tmp_path / "r.csv"
    csv.write_text(
        "# comment\n"
        "galaxy,b_reg_ug,b_tot_ug,r_min_kpc,r_max_kpc,method,reference,location\n"
        "M 31,2.0,6.3,8,12,RM,ref,loc\n"
        "M33,2.5,6.4,0,7.5,RM,ref,loc\n"
        "IC342,0.5,15,,,RM,ref,loc\n"
        "BAD,,10,,,RM,ref,loc\n",
        encoding="utf-8",
    )
    by_name, median, note = load_regular_ratios(csv)
    assert set(by_name) == {"M31", "M33", "IC342"}
    assert by_name["M31"] == pytest.approx(2.0 / 6.3)
    assert median == pytest.approx(2.0 / 6.3)
    assert "3 galaxies" in note


def test_missing_ratio_file_gives_nan(tmp_path: Path) -> None:
    by_name, median, _ = load_regular_ratios(tmp_path / "none.csv")
    assert by_name == {} and np.isnan(median)


def test_shipped_ratio_file_parses() -> None:
    root = Path(__file__).resolve().parents[2]
    by_name, median, _ = load_regular_ratios(root / "sources" / "radio_synchrotron" / "regular_field_ratios.csv")
    assert len(by_name) == 6
    assert 0.05 < median < 0.2
