"""V5: monitoring replay (study/DESIGN.md, section 6).

Each winter from ``replay.start`` a strategy chooses which N wells to measure, using only
earlier data; the model is updated with the chosen wells' real values; the next winter
repeats. Every network well was actually measured, so the result of any choice is known and
can be scored against the full-network answer.

Repeating full MCMC every winter is not feasible, so the replay uses a linear-Gaussian
version of the trend model (``trend.py``) with its hyperparameters fixed at the full-fit
posterior means:

- observations are changes of a well between consecutive measured winters, as in the
  MCMC model;
- parameters: b0, b1, the decline-rate basis weights, one slope deviation per well, the
  region-wide year increments and the year-increment basis weights (the year terms are
  independent a priori here, without the MCMC model's orthogonality constraint);
- the Student-t error is written as a scale mixture: a change over g winters is Gaussian
  with variance (2 sigma_e^2 + g sigma_p^2) / lambda, and lambda is set to its expectation
  given the change's residual from the full MCMC fit, (nu + 1) / (nu + r^2 / scale^2). This
  down-weights the readings the MCMC model treats as outliers. It uses the full fit, so
  which readings are outliers is known in advance in the replay; the strategies do not use
  it to choose wells. For choosing wells, the expected error variance uses a scale matched
  to the Student-t interquartile range;
- the correlation that a shared reading induces between consecutive changes is ignored, as
  in the MCMC model.

The full-network answer of this surrogate is compared with the MCMC answer before it is
used (``fidelity``). Winters before ``replay.start`` are given to every strategy in full.
"""

from __future__ import annotations

import json
import time

import numpy as np
import pandas as pd
from scipy.stats import norm
from scipy.stats import t as student_t

from aquifer_monitoring import gma, trend
from aquifer_monitoring.config import Paths


class Surrogate:
    def __init__(self, cfg: dict, p: Paths, post: dict):
        o = cfg["replay"]
        self.cfg = cfg
        d = trend.load(p)
        self.panel, self.wells = d.panel, d.wells
        self.winters = [int(w) for w in d.winters]
        self.T = len(self.winters)
        if self.winters != list(range(self.winters[0], self.winters[-1] + 1)):
            raise ValueError("the replay assumes consecutive winters")
        self.t_ref = d.t_ref
        X = self.wells[["x_km", "y_km"]].to_numpy()
        self.Bb, self.Bu = trend.make_basis(X, o["m_rate"]), trend.make_basis(X, o["m_anom"])
        self.phi_b, self.phi_u = self.Bb.phi(X), self.Bu.phi(X)
        self.Mb, self.Mu, self.nw = self.phi_b.shape[1], self.phi_u.shape[1], len(self.wells)

        # Hyperparameters at posterior means.
        import pymc as pm

        def psd(eta, ls, B):
            return float(eta) ** 2 * pm.gp.cov.Matern52(2, ls=float(ls)).power_spectral_density(
                B.omega()).eval()

        self.psd_b = psd(post["eta_b"].mean(), post["ls_b"].mean(), self.Bb)
        self.psd_u = psd(post["eta_u"].mean(), post["ls_u"].mean(), self.Bu)
        self.tau, self.sig_c = float(post["tau"].mean()), float(post["sigma_c"].mean())
        nu = float(post["nu"].mean())
        self.nu = nu
        self.s2_e = 2 * float(post["sigma_e"].mean()) ** 2
        self.s2_p = float(post["sigma_p"].mean()) ** 2
        f = student_t.ppf(0.75, nu) / norm.ppf(0.75)
        self.v_e, self.v_p = f**2 * self.s2_e, f**2 * self.s2_p
        self.M = self._mcmc_increments(post, X)
        # Noise multiplier per well and winter (posterior means; 1 for constant noise).
        self.mult = np.ones((self.nw, self.T))
        if "a" in post:
            yrs = [int(y) for y in post["meta"]["inc_years"]]
            gi = trend.gcd_of(post, self.wells["gcd"])
            gm = np.where(gi >= 0, post["g"].mean(0)[np.maximum(gi, 0)], 0.0)
            for k in range(1, self.T):
                self.mult[:, k] = np.exp(post["a"].mean(0)[yrs.index(int(self.winters[k]))] + gm)

        # Parameter layout: [b0 | b1 | w_b (Mb) | d (nw) | c (T) | U (T x Mu)]; year-term
        # slot k is the increment ending at winter index k (slot 0 is unused).
        self.i_b0, self.i_b1, self.i_w = 0, 1, slice(2, 2 + self.Mb)
        self.o_d = 2 + self.Mb
        self.o_c = self.o_d + self.nw
        self.o_U = self.o_c + self.T
        self.P = self.o_U + self.T * self.Mu
        prior_var = np.concatenate([[1.0, 0.01], self.psd_b, np.full(self.nw, self.tau**2),
                                    np.full(self.T, self.sig_c**2), np.tile(self.psd_u, self.T)])
        self.prior_var = prior_var
        self.prior_mean = np.zeros(self.P)
        self.prior_mean[0] = -1.0

        pts, _, _ = gma.averaging_area(cfg, p)
        Xg = pts[["x_km", "y_km"]].to_numpy()
        self.gb, self.gu = self.Bb.phi(Xg).mean(0), self.Bu.phi(Xg).mean(0)
        self.widx = {s: i for i, s in enumerate(self.wells["site_id"])}
        self.tidx = {w: i for i, w in enumerate(self.winters)}
        # Value of each well in each winter (NaN if not measured).
        self.Z = np.full((self.nw, self.T), np.nan)
        self.Z[self.panel["w"].to_numpy(), self.panel["t"].to_numpy()] = self.panel["z"].to_numpy()

    def _mcmc_increments(self, post: dict, X: np.ndarray) -> np.ndarray:
        """Posterior-mean yearly increment of each well (nw x T; slot k = winter k-1 to k)."""
        Bb, Bu = trend.bases(post)
        ids = {sid: j for j, sid in enumerate(post["meta"]["site_ids"])}
        j = np.array([ids[sid] for sid in self.wells["site_id"]])
        r = (post["b0"].mean() + Bb.phi(X) @ post["w_b"].mean(0) + post["d"].mean(0)[j])
        yt = post["c"].mean(0)[None, :] + Bu.phi(X) @ post["U"].mean(0).T    # nw x years
        years = [int(y) for y in post["meta"]["inc_years"]]
        M = np.zeros((self.nw, self.T))
        for k in range(1, self.T):
            y = self.winters[k]
            M[:, k] = r + post["b1"].mean() * (y - self.t_ref) + yt[:, years.index(y)]
        return M

    def obs_var(self, i: int, t: int, t0: int, dz: float) -> float:
        """Error variance of an observed change under the scale mixture (see module doc)."""
        g = self.winters[t] - self.winters[t0]
        sc2 = (self.s2_e + g * self.s2_p) * self.mult[i, t] ** 2
        r = dz - self.M[i, t0 + 1:t + 1].sum()
        return sc2 * (self.nu + r**2 / sc2) / (self.nu + 1)

    # -- rows and targets
    def noise_var(self, gap, wells=None, t: int | None = None) -> np.ndarray:
        v = self.v_e + np.asarray(gap, float) * self.v_p
        if wells is not None and t is not None:
            v = v * self.mult[np.asarray(wells), t] ** 2
        return v

    def _common(self, t1: int, t0: int, phi_b: np.ndarray, phi_u: np.ndarray,
                d_slot: int | None) -> np.ndarray:
        g = self.winters[t1] - self.winters[t0]
        r = np.zeros(self.P)
        r[self.i_b0] = g
        r[self.i_b1] = sum(self.winters[k] - self.t_ref for k in range(t0 + 1, t1 + 1))
        r[self.i_w] = phi_b * g
        if d_slot is not None:
            r[self.o_d + d_slot] = g
        for k in range(t0 + 1, t1 + 1):
            r[self.o_c + k] = 1.0
            r[self.o_U + k * self.Mu: self.o_U + (k + 1) * self.Mu] += phi_u
        return r

    def row(self, i: int, t1: int, t0: int) -> np.ndarray:
        """Design row for the change of well i from winter index t0 to t1."""
        return self._common(t1, t0, self.phi_b[i], self.phi_u[i], i)

    def g_drawdown(self, t0: int, t1: int) -> np.ndarray:
        """Area-mean drawdown (positive = fall) from winter index t0 to t1, as a linear form."""
        return -self._common(t1, t0, self.gb, self.gu, None)

    def g_rate(self) -> np.ndarray:
        g = np.zeros(self.P)
        g[self.i_b0] = 1.0
        g[self.i_w] = self.gb
        return -g


class State:
    """Gaussian posterior (covariance form). All changes observed in one winter are
    conditioned on together (one matrix update per winter, the same result as one change at
    a time because the observations are jointly Gaussian)."""

    def __init__(self, s: Surrogate):
        self.s = s
        self.S = np.diag(s.prior_var)
        self.m = s.prior_mean.copy()
        self.last = np.full(s.nw, -1)            # last measured winter index per well

    def copy(self) -> State:
        new = State.__new__(State)
        new.s, new.S, new.m, new.last = self.s, self.S.copy(), self.m.copy(), self.last.copy()
        return new

    def add(self, i: int, t: int) -> None:
        self.add_batch([i], t)

    def add_batch(self, wells, t: int) -> None:
        from scipy.linalg import cho_factor, cho_solve

        s = self.s
        rows, y, var = [], [], []
        for i in wells:
            t0 = self.last[i]
            self.last[i] = t
            if t0 < 0:
                continue
            rows.append(s.row(i, t, t0))
            y.append(s.Z[i, t] - s.Z[i, t0])
            var.append(s.obs_var(i, t, t0, y[-1]) if hasattr(s, "obs_var")
                       else float(s.noise_var(s.winters[t] - s.winters[t0])))
        if not rows:
            return
        R = np.stack(rows)                                # n x P
        SR = self.S @ R.T                                 # P x n
        A = R @ SR
        A[np.diag_indices_from(A)] += np.asarray(var)
        c = cho_factor(A)
        self.m += SR @ cho_solve(c, np.asarray(y) - R @ self.m)
        self.S -= SR @ cho_solve(c, SR.T)
        self.S = 0.5 * (self.S + self.S.T)

    def qoi(self, g: np.ndarray) -> tuple[float, float]:
        return float(g @ self.m), float(np.sqrt(max(g @ self.S @ g, 0)))


def choose_greedy(st: State, cand: np.ndarray, t: int, N: int, g: np.ndarray) -> list[int]:
    """Greedy: wells whose change observation most reduces the variance of g'theta.
    Candidates without an earlier measurement give no change and are skipped."""
    s = st.s
    ok = [i for i in cand if st.last[i] >= 0]
    if not ok:
        return []
    R = np.stack([s.row(i, t, st.last[i]) for i in ok])          # n x P
    SR = st.S @ R.T                                               # P x n
    gS = g @ st.S
    num = (gS @ R.T)                                              # n
    gaps = np.array([s.winters[t] - s.winters[st.last[i]] for i in ok])
    den = s.noise_var(gaps, ok, t) + np.einsum("ij,ji->i", R, SR)        # n
    chosen: list[int] = []
    avail = np.ones(len(ok), bool)
    for _ in range(min(N, len(ok))):
        gain = np.where(avail, num**2 / den, -np.inf)
        k = int(np.argmax(gain))
        chosen.append(ok[k])
        avail[k] = False
        sk = SR[:, k].copy()
        dk = den[k]
        coef = (R @ sk)                                            # n: r_j' S r_k
        num = num - (g @ sk) * coef / dk
        den = den - coef**2 / dk
        SR -= np.outer(sk, coef) / dk
    return chosen


def balanced_subset(s: Surrogate, cand: np.ndarray, N: int, rng) -> list[int]:
    """Spatially balanced fixed subset: farthest-point sampling from a random start."""
    xy = s.wells[["x_km", "y_km"]].to_numpy()[cand]
    out = [int(rng.integers(len(cand)))]
    d = np.hypot(*(xy - xy[out[0]]).T)
    for _ in range(min(N, len(cand)) - 1):
        k = int(np.argmax(d))
        out.append(k)
        d = np.minimum(d, np.hypot(*(xy - xy[k]).T))
    return [int(cand[k]) for k in out]


def history(s: Surrogate, t_start: int) -> State:
    """State after the winters before ``t_start``, full network (shared by all strategies)."""
    st = State(s)
    for t in range(t_start):
        st.add_batch([int(i) for i in np.where(~np.isnan(s.Z[:, t]))[0]], t)
    return st


def run_strategy(s: Surrogate, name: str, N: int, rng, unavailable: dict, t_start: int,
                 targets: dict, hist: State) -> dict:
    st = hist.copy()
    fixed = None
    if name == "fixed_balanced":
        fixed = balanced_subset(s, np.where(~np.isnan(s.Z[:, t_start]))[0], N, rng)
    elif name == "longest_records":
        n_hist = (~np.isnan(s.Z[:, :t_start])).sum(1) + rng.random(s.nw) * 0.1
        fixed = list(np.argsort(-n_hist)[:N])
    calls = {}
    measured = 0
    for t in range(t_start, s.T):
        avail = np.where(~np.isnan(s.Z[:, t]) & ~unavailable[t])[0]
        if name == "random":
            pick = list(rng.choice(avail, min(N, len(avail)), replace=False))
        elif name == "greedy":
            g = targets["g"](t)
            pick = choose_greedy(st, avail, t, N, g)
            if len(pick) < N:                                      # fill with random wells
                rest = np.setdiff1d(avail, pick)
                pick += list(rng.choice(rest, min(N - len(pick), len(rest)), replace=False))
        elif name == "full":
            pick = list(avail)
        else:
            aset = set(avail.tolist())
            pick = [i for i in fixed if i in aset]
        st.add_batch([int(i) for i in pick], t)
        measured += len(pick)
        if s.winters[t] in targets["call_winters"]:
            mu, sd = st.qoi(targets["gq"](t))
            calls[s.winters[t]] = (mu, sd, float(norm.cdf((targets["path"](t) - mu) / sd)))
    mu, sd = st.qoi(targets["g_final"])
    return {"mean": mu, "sd": sd, "calls": calls, "measured": measured}


def call_of(p_on: float) -> str:
    return "on path" if p_on > 0.9 else ("off path" if p_on < 0.1 else "undetermined")


def replay(cfg: dict, p: Paths, log=print) -> dict:
    o = cfg["replay"]
    post = trend.load_post(p, "full")
    s = Surrogate(cfg, p, post)
    t_start = s.tidx[o["start"]]
    tb = s.tidx[cfg["dfc"]["baseline_winter"]]
    tN = s.T - 1
    call_winters = [w for w in s.winters if w > cfg["dfc"]["baseline_winter"]]
    targets = {
        "g": lambda t: s.g_drawdown(tb, t) if t > tb else s.g_rate(),
        "gq": lambda t: s.g_drawdown(tb, t),
        "path": lambda t: gma.dfc_path(cfg, s.winters[t]),
        "g_final": s.g_drawdown(tb, tN), "call_winters": call_winters,
    }
    rng0 = np.random.default_rng(o["seed"])
    no_mask = {t: np.zeros(s.nw, bool) for t in range(s.T)}
    t0 = time.time()
    hist = history(s, t_start)
    truth = run_strategy(s, "full", 0, rng0, no_mask, t_start, targets, hist)
    mc = json.loads((p.results / "q1_summary.json").read_text())["gma2"]
    log(f"  V5 surrogate full network: drawdown {truth['mean']:.2f} +/- {truth['sd']:.2f} ft; "
        f"MCMC {mc['mean_ft']:.2f} [{mc['q05_ft']:.2f}, {mc['q95_ft']:.2f}] "
        f"({time.time() - t0:.0f}s)")
    rows = []
    for rep in range(o["replicates"]):
        rng = np.random.default_rng(o["seed"] + 1 + rep)
        mask = {t: rng.random(s.nw) < o["unavailable_frac"] for t in range(s.T)}
        ref = run_strategy(s, "full", 0, rng, mask, t_start, targets, hist)
        for N in o["budgets"]:
            for name in o["strategies"]:
                t1 = time.time()
                r = run_strategy(s, name, N, np.random.default_rng(rep * 1000 + N), mask,
                                 t_start, targets, hist)
                agree = np.mean([call_of(r["calls"][w][2]) == call_of(ref["calls"][w][2])
                                 for w in call_winters])
                rows.append({"replicate": rep, "budget": N, "strategy": name,
                             "mean_ft": r["mean"], "sd_ft": r["sd"],
                             "ref_mean_ft": ref["mean"], "ref_sd_ft": ref["sd"],
                             "abs_error_ft": abs(r["mean"] - ref["mean"]),
                             "sd_ratio": r["sd"] / ref["sd"], "call_agreement": agree,
                             "measured": r["measured"], "seconds": time.time() - t1})
            log(f"  V5 replicate {rep} budget {N} done ({time.time() - t0:.0f}s)")
        pd.DataFrame(rows).to_csv(p.results / "v5_replay.csv", index=False)
    res = pd.DataFrame(rows)
    out = summarize(res, o)
    out["surrogate_full_network"] = {"mean_ft": truth["mean"], "sd_ft": truth["sd"]}
    out["mcmc_full_network"] = {"mean_ft": mc["mean_ft"], "q05_ft": mc["q05_ft"],
                                "q95_ft": mc["q95_ft"]}
    (p.results / "v5_replay.json").write_text(json.dumps(out, indent=2, default=float))
    return out


def summarize(res: pd.DataFrame, o: dict) -> dict:
    g = res.groupby(["budget", "strategy"])
    tab = g.agg(abs_error_ft=("abs_error_ft", "mean"), sd_ratio=("sd_ratio", "mean"),
                call_agreement=("call_agreement", "mean"), n=("replicate", "size")).reset_index()
    tab["sufficient"] = ((tab["abs_error_ft"] <= o["max_abs_error_ft"])
                         & (tab["sd_ratio"] <= o["max_sd_ratio"])
                         & (tab["call_agreement"] >= o["min_call_agreement"]))
    comps = []
    for N in sorted(res["budget"].unique()):
        sub = res[res["budget"] == N].pivot_table(index="replicate", columns="strategy",
                                                  values="abs_error_ft")
        for c in [c for c in sub.columns if c != "greedy"]:
            diff = sub[c] - sub["greedy"]
            comps.append({"budget": int(N), "vs": c, "mean_gain_ft": float(diff.mean()),
                          "se": float(diff.std(ddof=1) / np.sqrt(len(diff))),
                          "beats": bool(diff.mean() > 2 * diff.std(ddof=1) / np.sqrt(len(diff)))})
    return {"table": tab.round(4).to_dict("records"), "greedy_vs": comps}
