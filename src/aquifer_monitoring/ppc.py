"""Posterior predictive checks and PSIS-LOO for the GMA 2 change model (study/DESIGN.md, s. 5).

The fitted model is asked to reproduce the data it was fitted to. For a thinned set of
posterior draws, every observed change gets a replicate drawn from the model's likelihood
(Student-t around the draw's mean, with the draw's scale), and summaries of the observed
changes are compared with the same summaries of the replicates:

- per-year median and interquartile range of one-winter changes (the regional signal and
  its spread between wells);
- overall quantiles of the changes and the share beyond +/-10 ft (the tails);
- spread of per-well median changes (how much wells differ in their own trend);
- lag-1 rank correlation of a well's consecutive changes, which the model treats as
  independent given the latent terms although a shared reading makes them negatively
  correlated;
- in-sample calibration: the probability integral transform (PIT) of each change and the
  coverage of 50% and 90% predictive intervals, overall, by gap, by period, by county and
  by the reading methods at the two ends of a change;
- the spread of residuals by reading method within each period, and the mean residual in
  the winters that Q1 sums (a bias there would shift the Q1 drawdown).

Quantile-based summaries are used because the fitted Student-t has nu below 2, so sample
variances of replicates are unstable. A posterior predictive p-value is the share of
replicates whose summary is at or above the observed one; values near 0 or 1 flag a misfit.

PSIS-LOO (arviz) uses the pointwise Student-t log likelihood of each change.
"""

from __future__ import annotations

import json

import numpy as np
import pandas as pd
from scipy import stats

from aquifer_monitoring import trend
from aquifer_monitoring.config import Paths


def draw_index(n_total: int, chains: int, per_chain: int) -> np.ndarray:
    """Evenly thinned draws, ``per_chain`` from each chain (draws are stored chain-major)."""
    n = n_total // chains
    step = max(n // per_chain, 1)
    return np.concatenate([c * n + np.arange(0, n, step)[:per_chain] for c in range(chains)])


def change_moments(post: dict, d: trend.Data, ch: trend.Changes, idx: np.ndarray):
    """Mean and scale (draws x changes) of each observed change under the fitted model."""
    X = d.wells[["x_km", "y_km"]].to_numpy()
    Bb, Bu = trend.bases(post)
    r = (post["b0"][idx, None] + post["w_b"][idx] @ Bb.phi(X).T + post["d"][idx])  # S x nw
    phi_u = Bu.phi(X)
    k = ch.k.astype(float)
    mu = k[None] * r[:, ch.w] + post["b1"][idx, None] * ch.tsum[None]
    c, U = post["c"][idx], post["U"][idx]                                        # S x T (x M)
    yt = (c[:, :, None] + np.einsum("stm,nm->stn", U, phi_u, optimize=True))  # S x T x nw
    for j in range(int(ch.k.max())):
        m = ch.k > j
        mu[:, m] += yt[:, ch.t1[m] - j, ch.w[m]]
    s2e, s2p = post["sigma_e"][idx, None] ** 2, post["sigma_p"][idx, None] ** 2
    sc = np.sqrt(2 * s2e + k[None] * s2p)
    if "a" in post:
        sub = {**{v: post[v][idx] for v in ("a", "g", "tau_a")}, "meta": post["meta"]}
        years = np.asarray(post["meta"]["inc_years"])[ch.t1]
        gi = np.asarray(post["meta"]["gcd_idx"])[ch.w]
        sc = sc * trend.noise_mult(sub, gi, years, np.random.default_rng(0))
    return mu, sc


def change_methods(d: trend.Data, max_gap: int) -> np.ndarray:
    """Reading methods at the start and end of each change, in ``trend.changes`` order
    (e.g. "Steel Tape / Electric Line")."""
    pw = d.panel.sort_values(["w", "winter"])
    w, yr = pw["w"].to_numpy(), pw["winter"].to_numpy()
    m = pw["method"].fillna("unknown").astype(str).to_numpy()
    k = yr[1:] - yr[:-1]
    keep = (w[1:] == w[:-1]) & (k >= 1) & (k <= max_gap)
    return np.char.add(np.char.add(m[:-1][keep].astype(str), " / "), m[1:][keep].astype(str))


def _lag1(ch: trend.Changes, V: np.ndarray) -> np.ndarray:
    """Spearman correlation of consecutive changes of the same well, per row of V."""
    same = np.flatnonzero(ch.w[1:] == ch.w[:-1])
    return np.array([stats.spearmanr(x[same], x[same + 1])[0] for x in V])


def summaries(ch: trend.Changes, years: np.ndarray, v: np.ndarray) -> dict[str, np.ndarray]:
    """Summaries of changes v (n, or draws x n). Returns name -> value(s) (last axis = draws)."""
    V = np.atleast_2d(v)
    one = ch.k == 1
    out = {}
    for t, y in enumerate(years):
        m = one & (ch.t1 == t)
        if m.sum() >= 30:
            q = np.quantile(V[:, m], [0.25, 0.5, 0.75], axis=1)
            out[f"median_{y}"] = q[1]
            out[f"iqr_{y}"] = q[2] - q[0]
    for qq in [0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99]:
        out[f"q{int(qq * 100):02d}"] = np.quantile(V, qq, axis=1)
    out["share_abs_gt_10ft"] = (np.abs(V) > 10).mean(1)
    per_well = pd.DataFrame(V.T).groupby(ch.w).median().to_numpy()             # wells x S
    pq = np.quantile(per_well, [0.1, 0.9], axis=0)
    out["well_median_p90_minus_p10"] = pq[1] - pq[0]
    out["lag1_spearman"] = _lag1(ch, V)
    return out


def run(cfg: dict, p: Paths, tag: str = "full", log=print) -> dict:
    import arviz as az

    o = cfg.get("ppc", {})
    post = trend.load_post(p, tag)
    d = trend.load(p)
    assert d.wells["site_id"].tolist() == post["meta"]["site_ids"], "data and fit differ"
    ch = trend.changes(d, int(cfg["trend"]["max_gap"]))
    years = np.asarray(post["meta"]["inc_years"])
    chains = int(cfg["trend"]["chains"])
    idx = draw_index(post["b0"].shape[0], chains, int(o.get("draws_per_chain", 100)))
    rng = np.random.default_rng(int(o.get("seed", 0)))
    log(f"  ppc: {len(ch.dz)} changes, {len(idx)} draws")

    mu, sc = change_moments(post, d, ch, idx)
    nu = post["nu"][idx, None]
    ll = stats.t.logpdf(ch.dz[None], nu, mu, sc)
    loo = az.loo(az.from_dict(posterior={"nu": nu.reshape(chains, -1)},
                              log_likelihood={"dz": ll.reshape(chains, -1, ll.shape[1])}),
                 pointwise=True)
    kh = np.asarray(loo.pareto_k)
    loo_out = {"elpd_loo": float(loo.elpd_loo), "se": float(loo.se), "p_loo": float(loo.p_loo),
               "elpd_per_change": float(loo.elpd_loo) / len(ch.dz),
               "pareto_k_gt_0.7": int((kh > 0.7).sum()), "pareto_k_gt_1": int((kh > 1).sum()),
               "n": len(ch.dz)}
    log(f"  ppc: elpd_loo {loo_out['elpd_loo']:.0f} (SE {loo_out['se']:.0f}), p_loo "
        f"{loo_out['p_loo']:.0f}, Pareto k > 0.7: {loo_out['pareto_k_gt_0.7']}")

    rep = mu + rng.standard_t(nu, size=mu.shape) * sc
    pit = (stats.t.cdf(ch.dz[None], nu, mu, sc)).mean(0)          # in-sample PIT per change
    del ll

    obs, sim = summaries(ch, years, ch.dz), summaries(ch, years, rep)
    rows = []
    for name in obs:
        s, x = sim[name], float(obs[name][0])
        rows.append({"statistic": name, "observed": x, "rep_q05": float(np.quantile(s, 0.05)),
                     "rep_median": float(np.median(s)), "rep_q95": float(np.quantile(s, 0.95)),
                     "p_value": float((s >= x).mean())})
    tab = pd.DataFrame(rows)
    tab.to_csv(p.results / "ppc_statistics.csv", index=False)

    winter = years[ch.t1]
    cal = pd.DataFrame({"pit": pit, "k": ch.k, "winter": winter,
                        "county": d.wells["county"].to_numpy()[ch.w],
                        "period": np.where(winter <= 2013, "2001-2013",
                                           np.where(winter <= 2019, "2014-2019", "2020-2026"))})
    cal["in50"] = (cal.pit > 0.25) & (cal.pit < 0.75)
    cal["in90"] = (cal.pit > 0.05) & (cal.pit < 0.95)

    def cover(g):
        return (cal.groupby(g).agg(n=("pit", "size"), cover50=("in50", "mean"),
                                   cover90=("in90", "mean"), mean_pit=("pit", "mean"))
                .reset_index().rename(columns={g: "group"}).assign(by=g))

    cal["methods"] = change_methods(d, int(cfg["trend"]["max_gap"]))
    cov = pd.concat([cover("k"), cover("period"), cover("county"), cover("methods")],
                    ignore_index=True)
    cov.to_csv(p.results / "ppc_calibration.csv", index=False)
    hist = np.histogram(pit, bins=20, range=(0, 1))[0] / len(pit) * 20

    # Residual (observed minus posterior-mean model change) by reading method and period,
    # one-winter changes only, and the residual mean in the Q1 winters.
    cal["resid"] = ch.dz - mu.mean(0)
    one = cal[cal.k == 1]
    meth = (one.groupby(["period", "methods"]).resid
            .agg(n="size", iqr=lambda x: x.quantile(0.75) - x.quantile(0.25)).reset_index())
    meth = meth[meth.n >= 100]
    meth.to_csv(p.results / "ppc_residual_by_method.csv", index=False)
    b = int(cfg["dfc"]["baseline_winter"])
    q1_res = one[one.winter > b].groupby("winter").resid.mean()

    extreme = tab[(tab.p_value < 0.025) | (tab.p_value > 0.975)]
    out = {"n_changes": len(ch.dz), "draws": len(idx), "loo": loo_out,
           "q1_winters_mean_residual_ft": q1_res.round(4).to_dict(),
           "q1_winters_mean_residual_sum_ft": float(q1_res.sum()),
           "coverage": {"cover50": float(cal.in50.mean()), "cover90": float(cal.in90.mean())},
           "pit_hist_density": hist.round(3).tolist(),
           "n_statistics": len(tab), "n_extreme_p": len(extreme),
           "extreme": extreme.round(3).to_dict("records")}
    (p.results / "ppc_summary.json").write_text(json.dumps(out, indent=2, default=float))
    log(f"  ppc: in-sample coverage 50% {out['coverage']['cover50']:.3f}, "
        f"90% {out['coverage']['cover90']:.3f}; {len(extreme)} of {len(tab)} statistics "
        f"with p outside [0.025, 0.975]")
    figure(p, tab, years, pit, sim)
    if "a" in post:
        noise_table(post, d).to_csv(p.results / "noise_multipliers.csv", index=False)
        noise_figure(p, pd.read_csv(p.results / "noise_multipliers.csv"))
    return out


def noise_table(post: dict, d: trend.Data) -> pd.DataFrame:
    """Posterior mean and 90% interval of the noise multipliers of the varying-noise model:
    exp(a_t) per winter and exp(g) per groundwater district, each relative to the
    geometric mean over winters or districts. ``wells`` counts the wells in each district."""
    rows = []
    for y, a in zip(post["meta"]["inc_years"], np.exp(post["a"]).T, strict=True):
        rows.append({"kind": "winter", "name": str(int(y)), "wells": np.nan})
        rows[-1].update(mean=a.mean(), q05=np.quantile(a, 0.05), q95=np.quantile(a, 0.95))
    n = pd.Series(post["meta"]["gcd_idx"]).value_counts()
    for i, (name, g) in enumerate(zip(post["meta"]["gcd_levels"], np.exp(post["g"]).T,
                                      strict=True)):
        rows.append({"kind": "district", "name": name, "wells": int(n.get(i, 0))})
        rows[-1].update(mean=g.mean(), q05=np.quantile(g, 0.05), q95=np.quantile(g, 0.95))
    return pd.DataFrame(rows)


def noise_figure(p: Paths, nt: pd.DataFrame) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from aquifer_monitoring.gma import BLUE

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 3.8), width_ratios=[1.6, 1])
    w = nt[nt.kind == "winter"]
    yr = w.name.astype(int)
    a1.fill_between(yr, w.q05, w.q95, color=BLUE, alpha=0.2, lw=0, label="90% interval")
    a1.plot(yr, w["mean"], color=BLUE, marker="o", ms=4, lw=1.5, label="Posterior mean")
    a1.axhline(1, color="#6b7280", lw=1, ls="--")
    a1.set_xlabel("Winter (change from the previous winter)")
    a1.set_ylabel("Noise scale relative to average")
    a1.legend(frameon=False, fontsize=8)
    g = nt[(nt.kind == "district")].sort_values("mean")
    y = np.arange(len(g))
    a2.hlines(y, g.q05, g.q95, color=BLUE, lw=5, alpha=0.3)
    a2.plot(g["mean"], y, "o", color=BLUE, ms=6)
    a2.axvline(1, color="#6b7280", lw=1, ls="--")
    labels = [f"{n.replace(' UWCD', '').replace('GCD Does Not Exist', 'No district')}"
              f" ({int(k):,})" for n, k in zip(g.name, g.wells, strict=True)]
    a2.set_yticks(y, labels, fontsize=8)
    a2.set_xlabel("Noise scale relative to average (wells)")
    for a in (a1, a2):
        a.spines[["top", "right"]].set_visible(False)
    fig.suptitle("Noise in year-to-year changes, by winter and by measuring district",
                 x=0.01, ha="left", fontsize=11)
    fig.tight_layout()
    fig.savefig(p.results / "figures" / "noise_multipliers.png", dpi=160)
    plt.close(fig)


def figure(p: Paths, tab: pd.DataFrame, years, pit: np.ndarray, sim: dict) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from aquifer_monitoring.gma import BLUE, ORANGE

    t = tab.set_index("statistic")
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.4))
    for ax, key, lab in [(axes[0, 0], "median", "Median one-winter change (ft)"),
                         (axes[0, 1], "iqr", "Spread between wells, IQR (ft)")]:
        ys = [y for y in years if f"{key}_{y}" in t.index]
        r = t.loc[[f"{key}_{y}" for y in ys]]
        ax.fill_between(ys, r.rep_q05, r.rep_q95, color=BLUE, alpha=0.2, lw=0,
                        label="90% of replicated data")
        ax.plot(ys, r.observed, color=ORANGE, marker="o", ms=4, lw=1.2, label="Observed")
        ax.set_ylabel(lab)
        ax.set_xlabel("Winter (change from the previous winter)")
        ax.legend(frameon=False, fontsize=8)
    ax = axes[1, 0]
    ax.hist(pit, bins=20, range=(0, 1), density=True, color=BLUE, alpha=0.6,
            edgecolor="white")
    ax.axhline(1, color="#6b7280", lw=1, ls="--")
    ax.set_xlabel("PIT of observed change under the model (uniform = calibrated)")
    ax.set_ylabel("Density")
    ax = axes[1, 1]
    names = ["q01", "q05", "q25", "q50", "q75", "q95", "q99", "share_abs_gt_10ft",
             "well_median_p90_minus_p10", "lag1_spearman"]
    labels = ["1%", "5%", "25%", "50%", "75%", "95%", "99%", "|change| > 10 ft",
              "well spread", "lag-1 corr."]
    y = np.arange(len(names))[::-1]
    for yi, n in zip(y, names, strict=True):
        s = sim[n]
        lo, hi = np.quantile(s, [0.05, 0.95])
        sd = max(hi - lo, 1e-9)
        ax.plot([(lo - np.median(s)) / sd, (hi - np.median(s)) / sd], [yi, yi], color=BLUE,
                lw=6, alpha=0.3, solid_capstyle="round")
        ax.plot((t.loc[n, "observed"] - np.median(s)) / sd, yi, "o", color=ORANGE, ms=6)
    ax.axvline(0, color="#6b7280", lw=1)
    ax.set_yticks(y, labels, fontsize=8)
    ax.set_xlabel("Observed relative to replicates (units of the 90% replicate range)")
    for a in axes.flat:
        a.spines[["top", "right"]].set_visible(False)
    fig.suptitle("GMA 2 change model: posterior predictive checks", x=0.01, ha="left",
                 fontsize=11)
    fig.tight_layout()
    fdir = p.results / "figures"
    fdir.mkdir(parents=True, exist_ok=True)
    fig.savefig(fdir / "ppc_checks.png", dpi=160)
    plt.close(fig)


def loo_compare(cfg: dict, p: Paths, log=print) -> dict:
    """Paired PSIS-LOO comparison of model A (archived, constant noise) and model B (current
    full fit), on the same 400 thinned draws per model. Writes ``loo_model_a_vs_b.json``."""
    import arviz as az

    d = trend.load(p)
    ch = trend.changes(d, int(cfg["trend"]["max_gap"]))
    chains = int(cfg["trend"]["chains"])
    years = None
    loo = {}
    for name, cache, res in [("model_a", p.models / "model_a",
                              p.results / "model_a_constant_noise"),
                             ("model_b", p.models, p.results)]:
        z = np.load(cache / f"{p.processed.name}_trend_full.npz")
        post = {**{k: z[k].astype(float) for k in z.files},
                "meta": json.loads((res / "trend_full_meta.json").read_text())}
        idx = draw_index(post["b0"].shape[0], chains, 100)
        mu, sc = change_moments(post, d, ch, idx)
        nu = post["nu"][idx, None]
        ll = stats.t.logpdf(ch.dz[None], nu, mu, sc)
        idata = az.from_dict(posterior={"nu": nu.reshape(chains, -1)},
                             log_likelihood={"dz": ll.reshape(chains, -1, ll.shape[1])})
        loo[name] = az.loo(idata, pointwise=True)
        years = np.asarray(post["meta"]["inc_years"])[ch.t1]
    diff = np.asarray(loo["model_b"].loo_i) - np.asarray(loo["model_a"].loo_i)
    period = np.where(years <= 2013, "2001-2013", np.where(years <= 2019, "2014-2019",
                                                           "2020-2026"))
    out = {"n_changes": len(diff),
           "elpd_loo": {k: float(v.elpd_loo) for k, v in loo.items()},
           "se": {k: float(v.se) for k, v in loo.items()},
           "b_minus_a": float(diff.sum()),
           "b_minus_a_se": float(np.sqrt(len(diff)) * diff.std(ddof=1)),
           "b_minus_a_by_period": {k: {"sum": float(diff[period == k].sum()),
                                       "per_change": float(diff[period == k].mean()),
                                       "n": int((period == k).sum())}
                                   for k in sorted(set(period))}}
    (p.results / "loo_model_a_vs_b.json").write_text(json.dumps(out, indent=2))
    log(f"  LOO B - A: {out['b_minus_a']:.0f} (SE {out['b_minus_a_se']:.0f})")
    return out
