"""Tests for the GMA 2 trend model helpers and the replay's greedy step (synthetic)."""

import numpy as np
from scipy.stats import norm

from aquifer_monitoring import trend
from aquifer_monitoring.replay import choose_greedy


def test_detrend_basis_is_orthogonal_to_constant_and_line():
    Q = trend.detrend_basis(12)
    t = np.arange(12.0)
    assert Q.shape == (12, 10)
    assert np.allclose(Q.T @ np.ones(12), 0, atol=1e-10)
    assert np.allclose(Q.T @ (t - t.mean()), 0, atol=1e-10)
    assert np.allclose(Q.T @ Q, np.eye(10), atol=1e-10)


def test_centred_basis_averages_zero_over_fitted_points():
    rng = np.random.default_rng(0)
    X = rng.uniform(0, 300, (500, 2))
    B = trend.make_basis(X, 8)
    assert np.allclose(B.phi(X).mean(0), 0, atol=1e-12)
    assert B.omega().shape == (64, 2)


def test_crps_samples_matches_gaussian_closed_form():
    rng = np.random.default_rng(1)
    y = np.array([0.3, -1.2])
    X = rng.standard_normal((40_000, 2))
    z = y
    exact = z * (2 * norm.cdf(z) - 1) + 2 * norm.pdf(z) - 1 / np.sqrt(np.pi)
    assert np.allclose(trend.crps_samples(y, X), exact, atol=0.01)


class _Tiny:
    """Minimal surrogate: theta has 3 entries, each 'well' observes one direction."""

    def __init__(self):
        self.s_eff = 0.5
        self.winters = [2000, 2001]
        self.dirs = np.array([[1.0, 0, 0], [0, 1, 0], [0.9, 0.1, 0], [0, 0, 1]])

    def noise_var(self, gap, wells=None, t=None):
        return 2 * self.s_eff**2 + 0 * np.asarray(gap, float)

    def row(self, i, t, t0):
        return self.dirs[i]


class _State:
    def __init__(self, s):
        self.s = s
        self.S = np.diag([4.0, 1.0, 9.0])
        self.last = np.zeros(4, int)          # every well last measured at winter index 0


def test_greedy_matches_brute_force_first_pick_and_avoids_redundancy():
    s = _Tiny()
    st = _State(s)
    g = np.array([1.0, 1.0, 0.0])
    picks = choose_greedy(st, np.arange(4), 1, 2, g)

    def var_after(S, r):
        Sr = S @ r
        return S - np.outer(Sr, Sr) / (2 * s.s_eff**2 + r @ Sr)

    gains = [g @ st.S @ g - g @ var_after(st.S, s.dirs[i]) @ g for i in range(4)]
    assert picks[0] == int(np.argmax(gains))
    # Well 2 nearly duplicates well 0, so the second pick should be well 1.
    assert picks[1] == 1


def _toy_data():
    import pandas as pd

    panel = pd.DataFrame({"site_id": ["a"] * 4 + ["b"] * 3,
                          "winter": [2000, 2001, 2003, 2009, 2000, 2001, 2002],
                          "z": [100.0, 99.0, 97.0, 90.0, 50.0, 49.5, 49.0]})
    wells = pd.DataFrame({"site_id": ["a", "b"], "x_km": [0.0, 10.0], "y_km": [0.0, 5.0]})
    return trend.subset(trend.Data(panel, wells, np.array([]), 0.0), panel)


def test_changes_pairs_consecutive_readings_within_max_gap():
    d = _toy_data()
    ch = trend.changes(d, max_gap=4)
    # Well a: 2000->2001 (k=1), 2001->2003 (k=2); 2003->2009 (k=6) is dropped. Well b: two k=1.
    assert ch.k.tolist() == [1, 2, 1, 1]
    assert np.allclose(ch.dz, [-1.0, -2.0, -0.5, -0.5])
    years = trend.inc_years(d)
    assert years[ch.t1].tolist() == [2001, 2003, 2001, 2002]
    # Sum of (year - t_ref) over 2002 and 2003 for the k=2 change.
    assert np.isclose(ch.tsum[1], (2002 - d.t_ref) + (2003 - d.t_ref))


def test_predict_wells_adds_rate_and_year_increments_to_last_reading():
    d = _toy_data()
    X = d.wells[["x_km", "y_km"]].to_numpy()
    Bb, Bu = trend.make_basis(X, 2), trend.make_basis(X, 2)
    years = trend.inc_years(d).tolist()
    S = 3
    post = {"b0": np.full(S, -1.0), "b1": np.zeros(S), "w_b": np.zeros((S, 4)),
            "d": np.tile([0.5, 0.0], (S, 1)), "c": np.zeros((S, len(years))),
            "U": np.zeros((S, len(years), 4)), "sigma_c": np.zeros(S),
            "sqrt_psd_u": np.zeros((S, 4)), "tau": np.ones(S),
            "meta": {"site_ids": ["a", "b"], "t_last": [2009, 2002], "z_last": [90.0, 49.0],
                     "t_ref": d.t_ref, "inc_years": years,
                     "Bb": [Bb.center, Bb.L, 2, Bb.col_mean],
                     "Bu": [Bu.center, Bu.L, 2, Bu.col_mean]}}
    y = trend.predict_wells(post, ["a", "b"], X, np.array([2011, 2005]),
                            np.random.default_rng(0), noise=False)
    # a: 2 winters at -1 + 0.5; b: 3 winters at -1 (out-of-range years have zero spread here).
    assert np.allclose(y[:, 0], 90.0 - 1.0)
    assert np.allclose(y[:, 1], 49.0 - 3.0)


def test_batch_update_equals_sequential_updates():
    from aquifer_monitoring.replay import State

    rng = np.random.default_rng(2)

    class S:
        P, nw = 5, 4
        winters = [2000, 2001, 2002]
        prior_var = np.ones(5)
        prior_mean = np.zeros(5)
        Z = rng.normal(size=(4, 3))
        D = rng.normal(size=(4, 5))

        def row(self, i, t, t0):
            return self.D[i] * (t - t0)

        def noise_var(self, gap, wells=None, t=None):
            return 0.3 + 0.1 * np.asarray(gap, float)

    s = S()
    a, b = State(s), State(s)
    for st in (a, b):
        st.add_batch(range(4), 0)                 # first readings: no change yet
    a.add_batch(range(4), 1)
    for i in range(4):
        b.add_batch([i], 1)
    assert np.allclose(a.m, b.m) and np.allclose(a.S, b.S)


def test_ppc_draw_index_and_lag1():
    from aquifer_monitoring import ppc

    idx = ppc.draw_index(2000, 4, 100)
    assert len(idx) == 400 and len(set(idx)) == 400
    assert all(((idx >= c * 500) & (idx < (c + 1) * 500)).sum() == 100 for c in range(4))
    w = np.array([0, 0, 0, 1, 1, 1])
    ch = trend.Changes(w, w * 0, w * 0 + 1, np.zeros(6), np.zeros(6))
    v = np.array([[1.0, 2.0, 3.0, 1.0, 2.0, 3.0]])
    assert np.isclose(ppc._lag1(ch, v)[0], 1.0)
