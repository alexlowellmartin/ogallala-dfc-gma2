"""Tests for the well-by-winter panel helpers (synthetic data)."""

import numpy as np
import pandas as pd

from aquifer_monitoring.data.panel import paired_changes, spike_residuals


def test_spike_residuals_flag_only_the_spike():
    t = np.arange(2000, 2010)
    z = 3000 - 1.0 * (t - 2000)
    z[5] += 40  # one bad reading
    pw = pd.DataFrame({"StateWellNumber": "w1", "winter": t, "z": z})
    r = spike_residuals(pw, window=2)
    assert abs(r[5] - 40) < 2
    others = np.delete(r, 5)
    assert np.nanmax(np.abs(others)) < 25  # neighbours of the spike are shifted far less


def test_spike_residuals_need_two_neighbours():
    pw = pd.DataFrame({"StateWellNumber": ["a", "a", "b"], "winter": [2000, 2005, 2000],
                       "z": [1.0, 2.0, 3.0]})
    assert np.isnan(spike_residuals(pw, window=2)).all()


def test_paired_changes_use_wells_measured_in_both_winters():
    pw = pd.DataFrame({"site_id": ["a", "a", "b", "b", "c"],
                       "winter": [2020, 2021, 2020, 2021, 2021],
                       "z": [100.0, 98.0, 50.0, 49.0, 10.0]})
    ch = paired_changes(pw)
    row = ch[ch["winter"] == 2021].iloc[0]
    assert row["wells"] == 2 and abs(row["mean_change_ft"] - (-1.5)) < 1e-9
