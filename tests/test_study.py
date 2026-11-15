"""Tests for the study-level helpers: DFC paths, spatial blocks and the forecast guard."""

import json

import numpy as np
import pandas as pd
import pytest

from aquifer_monitoring import forecast, gma
from aquifer_monitoring.config import Paths

CFG = {"dfc": {"path_ft": {2020: 0, 2030: 8, 2040: 13}, "county_2030_ft": {"Castro": 19}}}


def test_dfc_path_reads_the_schedule_at_the_end_of_the_previous_year():
    assert gma.dfc_path(CFG, 2021) == 0.0                # winter 2021 = end of 2020
    assert np.isclose(gma.dfc_path(CFG, 2026), 4.0)      # end of 2025: half of 8 ft
    assert np.isclose(gma.dfc_path(CFG, 2036), 10.5)     # end of 2035: 8 + 5 x 0.5, linear
    assert np.isclose(gma.county_path(CFG, "Castro", 2026), 9.5)


def test_spatial_blocks_keep_blocks_together_and_balance_folds():
    rng = np.random.default_rng(0)
    df = pd.DataFrame({"x": rng.uniform(0, 500_000, 2000), "y": rng.uniform(0, 300_000, 2000)})
    folds = gma.spatial_blocks(df, 50_000, 5, 0)
    block = (df["x"] // 50_000).astype(int).astype(str) + "_" + (df["y"] // 50_000).astype(int).astype(str)
    assert pd.Series(folds).groupby(block).nunique().max() == 1   # a block is never split
    counts = np.bincount(folds, minlength=5)
    assert counts.min() > 0.8 * counts.max()


def test_forecast_refuses_once_the_target_winter_is_in_the_panel(tmp_path):
    p = Paths(*(tmp_path / n for n in ("raw", "cache", "processed", "results", "figures",
                                       "models", "web")))
    for d in (p.processed, p.results):
        d.mkdir()
    pd.DataFrame({"site_id": ["a"] * 3, "winter": [2025, 2026, 2027], "z": [1.0, 0.5, 0.2],
                  "date": ["2025-01-01", "2026-01-01", "2027-01-01"]}).to_csv(
        p.processed / "panel.csv", index=False)
    pd.DataFrame({"site_id": ["a"], "x": [0.0], "y": [0.0]}).to_csv(
        p.processed / "wells.csv", index=False)
    with pytest.raises(RuntimeError, match="not be blind"):
        forecast.issue({"trend": {"max_gap": 4, "chains": 4}}, p, target=2027)
    # And it never overwrites an issued forecast.
    (p.results / "forecast_2026").mkdir()
    (p.results / "forecast_2026" / "forecast.json").write_text(json.dumps({}))
    with pytest.raises(RuntimeError, match="issued once"):
        forecast.issue({"trend": {"max_gap": 4, "chains": 4}}, p, target=2026)
