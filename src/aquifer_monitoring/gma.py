"""GMA 2 study analyses (study/DESIGN.md): V1 forward test, Q1 drawdown against the DFC
path, Q2 decline-rate map, V2 block CV of annual changes."""

from __future__ import annotations

import json
import time

import numpy as np
import pandas as pd

from aquifer_monitoring import trend
from aquifer_monitoring.config import Paths

# --------------------------------------------------------------------------- V1


def baselines(train: pd.DataFrame, test: pd.DataFrame, S: int, rng) -> dict[str, np.ndarray]:
    """Sample forecasts (S x len(test)) from simple per-well baselines fitted on ``train``."""
    g = train.groupby("site_id")
    st = pd.DataFrame({"n": g.size(), "tbar": g["winter"].mean(), "zbar": g["z"].mean()})
    tr = train.join(st, on="site_id")
    tr["dt"], tr["dz"] = tr["winter"] - tr["tbar"], tr["z"] - tr["zbar"]
    agg = tr.assign(dtdz=tr["dt"] * tr["dz"], dt2=tr["dt"] ** 2).groupby("site_id")
    st["Sxx"], st["Sxy"] = agg["dt2"].sum(), agg["dtdz"].sum()
    st["slope"] = st["Sxy"] / st["Sxx"]
    tr = tr.join(st[["slope"]], on="site_id")
    tr["res"] = tr["dz"] - tr["slope"] * tr["dt"]
    st["ssr"] = tr.assign(r2=tr["res"] ** 2).groupby("site_id")["r2"].sum()
    st["s_own"] = np.sqrt(np.maximum(st["ssr"] / (st["n"] - 2), 0.01))
    s_pool = float(np.sqrt(st["ssr"].sum() / (st["n"] - 2).sum()))
    last = train.sort_values("winter").groupby("site_id").tail(1).set_index("site_id")

    srt = train.sort_values(["site_id", "winter"])
    gap = srt.groupby("site_id")["winter"].diff()
    ch = srt.groupby("site_id")["z"].diff()[gap == 1]
    s_rw, m_ch = float(ch.std()), float(ch.mean())

    T = test.join(st, on="site_id").join(last[["winter", "z"]].rename(
        columns={"winter": "t_last", "z": "z_last"}), on="site_id")
    t = T["winter"].to_numpy(float)
    mean_tr = (T["zbar"] + T["slope"] * (t - T["tbar"])).to_numpy()
    lev = np.sqrt(1 + 1 / T["n"] + (t - T["tbar"]) ** 2 / T["Sxx"]).to_numpy()
    df = (T["n"] - 2).to_numpy(float)
    h = (t - T["t_last"]).to_numpy()
    zl = T["z_last"].to_numpy()
    n = len(T)
    return {
        "per-well trend (own residual SD, t)":
            mean_tr + (T["s_own"].to_numpy() * lev) * rng.standard_t(df, size=(S, n)),
        "per-well trend (pooled residual SD, normal)":
            mean_tr + s_pool * lev * rng.standard_normal((S, n)),
        "last value (random walk)":
            zl + s_rw * np.sqrt(h) * rng.standard_normal((S, n)),
        "last value + mean annual change":
            zl + h * m_ch + s_rw * np.sqrt(h) * rng.standard_normal((S, n)),
    }


def forward_test(cfg: dict, p: Paths, log=print, refit: bool = True, split: int | None = None,
                 end: int | None = None, tag: str = "forward", out: str = "v1_forward") -> dict:
    """Fit on winters <= ``split``; forecast each well's readings in (split, end]."""
    v = cfg["validation"]
    split = v["forward_split"] if split is None else split
    d = trend.load(p, max_winter=split)
    if refit:
        trend.fit(d, cfg["trend"], tag, p, log)
    post = trend.load_post(p, tag)
    rng = np.random.default_rng(1)
    S = min(v["pred_draws"], post["b0"].shape[0])
    sel = rng.choice(post["b0"].shape[0], S, replace=False)
    post = {k: (val[sel] if isinstance(val, np.ndarray) else val) for k, val in post.items()}

    full = pd.read_csv(p.processed / "panel.csv", dtype={"site_id": str})
    train = d.panel[["site_id", "winter", "z"]]
    if end is not None:
        full = full[full["winter"] <= end]
    test = full[(full["winter"] > split) & full["site_id"].isin(d.wells["site_id"])]
    test = test[["site_id", "winter", "z"]].reset_index(drop=True)
    xy = d.wells.set_index("site_id")[["x_km", "y_km"]]
    y = test["z"].to_numpy()

    preds = {}
    chunks = []
    for i in range(0, len(test), 2000):
        part = test.iloc[i:i + 2000]
        chunks.append(trend.predict_wells(post, part["site_id"], xy.loc[part["site_id"]].to_numpy(),
                                          part["winter"].to_numpy(), rng))
    preds["Bayesian spatio-temporal model"] = np.concatenate(chunks, axis=1)
    preds.update(baselines(train, test, S, rng))

    rows, per = [], []
    h = test["winter"].to_numpy() - split
    for name, X in preds.items():
        crps = trend.crps_samples(y, X)
        c90, c50 = trend.interval_cover(y, X, 0.9), trend.interval_cover(y, X, 0.5)
        med = np.median(X, axis=0)
        rows.append({"model": name, "n": len(y), "crps": crps.mean(),
                     "mae": np.mean(np.abs(med - y)), "cover_50": c50.mean(),
                     "cover_90": c90.mean()})
        for k in np.unique(h):
            m = h == k
            per.append({"model": name, "years_ahead": int(k), "n": int(m.sum()),
                        "crps": crps[m].mean(), "cover_90": c90[m].mean()})
    res = pd.DataFrame(rows)
    bh = pd.DataFrame(per)
    res.round(4).to_csv(p.results / f"{out}_scores.csv", index=False)
    bh.round(4).to_csv(p.results / f"{out}_by_horizon.csv", index=False)

    model = res.iloc[0]
    best = res.iloc[1:].sort_values("crps").iloc[0]
    verdict = {
        "fit_winters": [int(d.winters[0]), split],
        "test_winters": [split + 1, int(test["winter"].max())],
        "n_test": len(y), "n_wells_test": int(test["site_id"].nunique()),
        "n_test_excluded_new_wells": int(((full["winter"] > split)
                                          & ~full["site_id"].isin(d.wells["site_id"])).sum()),
        "model_crps": float(model["crps"]), "model_cover_90": float(model["cover_90"]),
        "best_baseline": best["model"], "best_baseline_crps": float(best["crps"]),
        "crps_improvement_pct": float(100 * (1 - model["crps"] / best["crps"])),
        "criterion_coverage": "0.85 <= cover_90 <= 0.95",
        "criterion_crps": "model CRPS at least 10% below the best baseline",
        "pass_coverage": bool(0.85 <= model["cover_90"] <= 0.95),
        "pass_crps": bool(model["crps"] <= 0.9 * best["crps"]),
        "diagnostics": post["meta"]["diagnostics"],
    }
    verdict["pass"] = verdict["pass_coverage"] and verdict["pass_crps"]
    (p.results / f"{out}.json").write_text(json.dumps(verdict, indent=2))
    log(f"  {out}: model CRPS {model['crps']:.3f}, cover90 {model['cover_90']:.3f}; best baseline "
        f"{best['model']} CRPS {best['crps']:.3f}; pass={verdict['pass']}")
    return verdict


# --------------------------------------------------------------------------- area


def averaging_area(cfg: dict, p: Paths):
    """Ogallala outline within the counties of the DFC table, with a point grid and each
    point's county. Stand-in for the active HPAS model cells (see study/DESIGN.md)."""
    import geopandas as gpd

    from aquifer_monitoring.data import gis

    counties = gpd.read_file(f"zip://{gis.counties_zip(p.raw)}")
    names = list(cfg["dfc"]["county_2030_ft"])
    counties = counties[(counties["STATEFP"] == "48") & counties["NAME"].isin(names)]
    counties = counties.to_crs(cfg["crs"])[["NAME", "geometry"]].rename(columns={"NAME": "county"})
    aq = gis.aquifer_domain(p.raw, "OGALLALA", cfg["crs"]).geometry.iloc[0]
    clipped = counties.assign(geometry=counties.geometry.intersection(aq))
    clipped = clipped[~clipped.geometry.is_empty]
    region = clipped.union_all()
    s = cfg["dfc"]["grid_m"]
    xmin, ymin, xmax, ymax = region.bounds
    gx, gy = np.meshgrid(np.arange(xmin + s / 2, xmax, s), np.arange(ymin + s / 2, ymax, s))
    pts = gpd.GeoDataFrame(geometry=gpd.points_from_xy(gx.ravel(), gy.ravel()), crs=cfg["crs"])
    pts = gpd.sjoin(pts, clipped, predicate="within", how="inner").drop(columns="index_right")
    pts["x_km"], pts["y_km"] = pts.geometry.x / 1000, pts.geometry.y / 1000
    return pts.reset_index(drop=True), clipped, counties


def dfc_path(cfg: dict, winter: int) -> float:
    """DFC (Scenario 23) path in ft at a winter (winter t = end of year t - 1), linear within
    each decade."""
    path = {int(k): float(v) for k, v in cfg["dfc"]["path_ft"].items()}
    yrs = sorted(path)
    return float(np.interp(winter - 1, yrs, [path[y] for y in yrs]))


def county_path(cfg: dict, county: str, winter: int) -> float:
    v2030 = float(cfg["dfc"]["county_2030_ft"][county])
    return v2030 * (winter - 1 - 2020) / 10.0


# --------------------------------------------------------------------------- Q1, Q2


def drawdown_draws(post: dict, X: np.ndarray, t0: int, t1: int, rng) -> np.ndarray:
    """Drawdown (positive = water level fell) from winter t0 to t1, draws x points."""
    return -trend.latent_change(post, X, t0, t1, rng)


def q1_q2(cfg: dict, p: Paths, tag: str = "full", log=print) -> dict:
    rng = np.random.default_rng(2)
    post = trend.load_post(p, tag)
    pts, clipped, _ = averaging_area(cfg, p)
    X = pts[["x_km", "y_km"]].to_numpy()
    winters = [int(w) for w in post["meta"]["winters"]]
    t0, tN = cfg["dfc"]["baseline_winter"], max(winters)

    # Trajectory of the GMA-wide mean drawdown, winter by winter.
    traj = []
    for t in range(t0, tN + 1):
        dd = drawdown_draws(post, X, t0, t, rng).mean(1) if t > t0 else np.zeros(1)
        path = dfc_path(cfg, t)
        traj.append({"winter": t, "path_ft": path, "mean_ft": float(dd.mean()),
                     "q05_ft": float(np.quantile(dd, 0.05)),
                     "q95_ft": float(np.quantile(dd, 0.95)),
                     "p_at_or_below_path": float(np.mean(dd <= path)) if t > t0 else 1.0})
    traj = pd.DataFrame(traj)
    traj.round(3).to_csv(p.results / "q1_gma2_trajectory.csv", index=False)

    D = drawdown_draws(post, X, t0, tN, rng)            # draws x points
    rows = [summarize("GMA 2", D.mean(1), dfc_path(cfg, tN), len(pts))]
    for cty in sorted(pts["county"].unique()):
        m = (pts["county"] == cty).to_numpy()
        rows.append(summarize(cty, D[:, m].mean(1), county_path(cfg, cty, tN), int(m.sum())))
    q1 = pd.DataFrame(rows)
    nw = pd.read_csv(p.processed / "wells.csv", dtype={"site_id": str})["county"].value_counts()
    q1["wells"] = q1["unit"].map(nw).fillna(0).astype(int)
    q1.loc[q1["unit"] == "GMA 2", "wells"] = int(nw.sum())
    q1.round(3).to_csv(p.results / "q1_drawdown_vs_dfc.csv", index=False)

    # 2016 DFC sensitivity (constant pace; an assumption).
    o = cfg["dfc"]["dfc_2016"]
    D16 = drawdown_draws(post, X, o["baseline_winter"], tN, rng).mean(1)
    yrs = (tN - 1) - (o["baseline_winter"] - 1)
    span = o["end_year"] - (o["baseline_winter"] - 1)
    s16 = {"baseline_winter": o["baseline_winter"], "winter": tN,
           "mean_ft": float(D16.mean()), "q05_ft": float(np.quantile(D16, 0.05)),
           "q95_ft": float(np.quantile(D16, 0.95)),
           "path_low_ft": o["low_ft"] * yrs / span, "path_high_ft": o["high_ft"] * yrs / span}
    s16["p_at_or_below_low"] = float(np.mean(D16 <= s16["path_low_ft"]))
    s16["p_at_or_below_high"] = float(np.mean(D16 <= s16["path_high_ft"]))

    # Q2: decline-rate map over the fitted record and recent drawdown.
    R = -trend.rate(post, X)                             # positive = decline, ft/yr
    thr = cfg["dfc"]["decline_threshold_ft_per_yr"]
    q2 = pts[["county", "x_km", "y_km"]].copy()
    q2["decline_ft_yr_mean"], q2["decline_ft_yr_sd"] = R.mean(0), R.std(0)
    q2["p_decline_gt_thr"] = (R > thr).mean(0)
    q2["drawdown_since_baseline_mean"] = D.mean(0)
    q2["drawdown_since_baseline_sd"] = D.std(0)
    q2.round(4).to_csv(p.results / "q2_grid.csv", index=False)
    cty = (q2.groupby("county").agg(decline_ft_yr=("decline_ft_yr_mean", "mean"),
                                    share_area_p_gt_0_9=("p_decline_gt_thr",
                                                         lambda v: float(np.mean(v > 0.9))))
           .reset_index())
    cty.round(3).to_csv(p.results / "q2_county_decline.csv", index=False)

    out = {"baseline_winter": t0, "latest_winter": tN, "grid_points": len(pts),
           "gma2": rows[0], "dfc_2016_sensitivity": s16,
           "decisive_rule": "P(on path) < 0.10 or > 0.90",
           "rate_gma2_mean_ft_yr": float(R.mean(1).mean()),
           "rate_gma2_q05_q95": [float(np.quantile(R.mean(1), 0.05)),
                                 float(np.quantile(R.mean(1), 0.95))]}
    (p.results / "q1_summary.json").write_text(json.dumps(out, indent=2))
    figures(cfg, p, traj, q1, q2, clipped)
    g = rows[0]
    log(f"  Q1: GMA 2 drawdown {t0}->{tN}: {g['mean_ft']:.2f} ft "
        f"[{g['q05_ft']:.2f}, {g['q95_ft']:.2f}] vs path {g['path_ft']:.2f}; "
        f"P(on path) {g['p_at_or_below_path']:.3f} ({g['call']})")
    return out


def summarize(unit: str, dd: np.ndarray, path: float, n_points: int) -> dict:
    pr = float(np.mean(dd <= path))
    call = "on path" if pr > 0.9 else ("off path" if pr < 0.1 else "undetermined")
    return {"unit": unit, "grid_points": n_points, "mean_ft": float(dd.mean()),
            "q05_ft": float(np.quantile(dd, 0.05)), "q95_ft": float(np.quantile(dd, 0.95)),
            "path_ft": path, "p_at_or_below_path": pr, "call": call}


# --------------------------------------------------------------------------- figures


BLUE, ORANGE, AQUA, INK, MUTED = "#2a78d6", "#eb6834", "#1baf7a", "#1f2328", "#6e7781"


def figures(cfg, p, traj, q1, q2, clipped) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fdir = p.results / "figures"
    fdir.mkdir(parents=True, exist_ok=True)

    # Trajectory vs DFC path.
    fig, ax = plt.subplots(figsize=(6.4, 4))
    ax.fill_between(traj["winter"], traj["q05_ft"], traj["q95_ft"], color=BLUE, alpha=0.2,
                    lw=0, label="90% credible interval")
    ax.plot(traj["winter"], traj["mean_ft"], color=BLUE, lw=2, marker="o", ms=5,
            label="Estimated area-average drawdown")
    ax.plot(traj["winter"], traj["path_ft"], color=ORANGE, lw=2, ls="--",
            label="DFC path (Scenario 23)")
    ax.set_xlabel("Winter")
    ax.set_ylabel("Drawdown since winter 2021 (ft)")
    ax.set_title("GMA 2: measured drawdown vs. the desired future condition path",
                 fontsize=10, loc="left")
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="#e5e7eb")
    ax.legend(frameon=False, fontsize=8, loc="upper left")
    fig.tight_layout()
    fig.savefig(fdir / "q1_trajectory.png", dpi=160)
    plt.close(fig)

    # County drawdown vs path.
    c = q1[q1["unit"] != "GMA 2"].sort_values("path_ft")
    fig, ax = plt.subplots(figsize=(6.4, 6.2))
    y = np.arange(len(c))
    ax.hlines(y, c["q05_ft"], c["q95_ft"], color=BLUE, lw=2, alpha=0.6)
    ax.plot(c["mean_ft"], y, "o", color=BLUE, ms=6, label="Estimated drawdown (90% interval)")
    ax.plot(c["path_ft"], y, "D", color=ORANGE, ms=6, label="DFC path value")
    ax.set_yticks(y, [f"{u} ({w} wells)" for u, w in zip(c["unit"], c["wells"], strict=True)],
                  fontsize=8)
    ax.set_xlabel(f"Drawdown, winter {cfg['dfc']['baseline_winter']} to "
                  f"{int(traj['winter'].max())} (ft)")
    ax.axvline(0, color=MUTED, lw=0.8)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, fontsize=8, loc="lower right")
    ax.set_title("Drawdown by county vs. the county DFC path", fontsize=10, loc="left")
    fig.tight_layout()
    fig.savefig(fdir / "q1_counties.png", dpi=160)
    plt.close(fig)

    # Decline-rate map and probability map.
    fig, axes = plt.subplots(1, 2, figsize=(11, 5.2))
    for ax, col, title, cmap, vmin, vmax in [
        (axes[0], "decline_ft_yr_mean", "Decline rate, 2000-2026 trend (ft/yr)", "Blues", 0,
         None),
        (axes[1], "p_decline_gt_thr",
         f"P(decline > {cfg['dfc']['decline_threshold_ft_per_yr']:g} ft/yr)", "Oranges", 0, 1)]:
        s = ax.scatter(q2["x_km"], q2["y_km"], c=q2[col], s=9, marker="s", cmap=cmap,
                       vmin=vmin, vmax=vmax, lw=0)
        b = clipped.boundary
        for geom in b.geometry:
            for part in getattr(geom, "geoms", [geom]):
                xx, yy = part.xy
                ax.plot(np.asarray(xx) / 1000, np.asarray(yy) / 1000, color="#9ca3af", lw=0.5)
        ax.set_aspect("equal")
        ax.set_axis_off()
        ax.set_title(title, fontsize=10, loc="left")
        fig.colorbar(s, ax=ax, shrink=0.7)
    fig.tight_layout()
    fig.savefig(fdir / "q2_decline_maps.png", dpi=160)
    plt.close(fig)


# --------------------------------------------------------------------------- V3


def cross_check(cfg: dict, p: Paths, tag: str = "full", log=print) -> pd.DataFrame:
    """V3: area-average annual change from the model, the raw mean change of panel wells
    measured in both winters, and HPWD's published averages (its own network and area, so
    differences are expected and reported, not tuned away)."""
    rng = np.random.default_rng(5)
    post = trend.load_post(p, tag)
    pts, _, _ = averaging_area(cfg, p)
    X = pts[["x_km", "y_km"]].to_numpy()
    pw = pd.read_csv(p.processed / "panel.csv", dtype={"site_id": str})
    wide = pw.pivot_table(index="site_id", columns="winter", values="z")
    hp = {int(k): float(v) for k, v in cfg["cross_check"]["hpwd_mean_change_ft"].items()}
    rows = []
    for t in [int(w) for w in post["meta"]["inc_years"]]:
        ch = trend.latent_change(post, X, t - 1, t, rng).mean(1)
        raw = (wide[t] - wide[t - 1]).dropna() if t - 1 in wide else pd.Series(dtype=float)
        rows.append({"winter": t, "model_area_mean_ft": float(ch.mean()),
                     "model_q05_ft": float(np.quantile(ch, 0.05)),
                     "model_q95_ft": float(np.quantile(ch, 0.95)),
                     "raw_well_mean_ft": float(raw.mean()), "raw_wells": int(len(raw)),
                     "hpwd_published_ft": hp.get(t, np.nan)})
    out = pd.DataFrame(rows)
    out.round(3).to_csv(p.results / "v3_annual_change_cross_check.csv", index=False)
    m = out.dropna(subset=["hpwd_published_ft"])
    for _, r in m.iterrows():
        log(f"  V3 {int(r['winter'])}: model {r['model_area_mean_ft']:.2f} "
            f"[{r['model_q05_ft']:.2f}, {r['model_q95_ft']:.2f}], raw wells "
            f"{r['raw_well_mean_ft']:.2f}, HPWD {r['hpwd_published_ft']:.2f}")
    return out


# --------------------------------------------------------------------------- V2


def spatial_blocks(df: pd.DataFrame, block_m: float, folds: int, seed: int) -> np.ndarray:
    """Assign each row to a fold by square spatial block. Blocks are shuffled and dealt
    to folds greedily by size so folds hold similar numbers of points."""
    bx = np.floor(df["x"].to_numpy() / block_m).astype(int)
    by = np.floor(df["y"].to_numpy() / block_m).astype(int)
    block = pd.Series(list(zip(bx, by, strict=False)))
    sizes = block.value_counts()
    rng = np.random.default_rng(seed)
    order = rng.permutation(len(sizes))
    load = np.zeros(folds)
    fold_of = {}
    for i in order:
        f = int(np.argmin(load))
        fold_of[sizes.index[i]] = f
        load[f] += sizes.iloc[i]
    return block.map(fold_of).to_numpy()


def block_cv(cfg: dict, p: Paths, log=print) -> dict:
    """V2: hold out 50 km blocks of wells; predict their one-winter changes."""

    v = cfg["validation"]
    d = trend.load(p)
    folds = spatial_blocks(d.wells, v["block_m"], v["block_folds"], 0)
    opts = {**cfg["trend"], **v.get("cv_trend", {})}
    rng = np.random.default_rng(3)
    rows = []
    for f in range(v["block_folds"]):
        hold = set(d.wells.loc[folds == f, "site_id"])
        keep = d.panel[~d.panel["site_id"].isin(hold)][["site_id", "winter", "z"]]
        trend.fit(trend.subset(d, keep), opts, f"cv{f}", p, log)
        post = trend.load_post(p, f"cv{f}")
        S = min(v["pred_draws"], post["b0"].shape[0])
        sel = rng.choice(post["b0"].shape[0], S, replace=False)
        post = {k: (x[sel] if isinstance(x, np.ndarray) else x) for k, x in post.items()}
        te = d.panel[d.panel["site_id"].isin(hold)].sort_values(["site_id", "winter"])
        te = te.assign(dz=te.groupby("site_id")["z"].diff(),
                       gap=te.groupby("site_id")["winter"].diff())
        te = te[(te["gap"] == 1) & (te["winter"] - 1 >= min(post["meta"]["winters"]))]
        xy = d.wells.set_index("site_id").loc[te["site_id"], ["x_km", "y_km"]].to_numpy()
        win = te["winter"].to_numpy()
        gcd = d.wells.set_index("site_id").loc[te["site_id"], "gcd"].to_numpy()
        X = trend.predict_changes(post, xy, win, rng, new_wells=True, gcd=gcd)
        y = te["dz"].to_numpy()
        rows.append(pd.DataFrame({"fold": f, "site_id": te["site_id"].to_numpy(), "winter": win,
                                  "dz": y, "crps": trend.crps_samples(y, X),
                                  "cover_90": trend.interval_cover(y, X, 0.9),
                                  "pred_mean": X.mean(0)}))
        log(f"  V2 fold {f}: {len(te)} changes, cover90 {rows[-1]['cover_90'].mean():.3f}")
    res = pd.concat(rows, ignore_index=True)
    res.round(4).to_csv(p.results / "v2_block_cv_changes.csv", index=False)
    cov = float(res["cover_90"].mean())
    out = {"n_changes": len(res), "n_wells": int(res["site_id"].nunique()),
           "crps": float(res["crps"].mean()), "cover_90": cov,
           "rmse": float(np.sqrt(np.mean((res["pred_mean"] - res["dz"]) ** 2))),
           "criterion": "0.85 <= cover_90 <= 0.95", "pass": bool(0.85 <= cov <= 0.95),
           "by_fold": res.groupby("fold")["cover_90"].mean().round(3).tolist()}
    out.update(v2_reference(res))
    (p.results / "v2_block_cv.json").write_text(json.dumps(out, indent=2))
    return out


def v2_reference(res: pd.DataFrame) -> dict:
    """Reference forecast for V2 (not a pass criterion): a held-out change is Normal with the
    mean and SD of that winter's changes at wells in the other blocks."""
    from scipy.stats import norm

    crps, cov = [], []
    for f in res["fold"].unique():
        te, tr = res[res["fold"] == f], res[res["fold"] != f]
        t = te.join(tr.groupby("winter")["dz"].agg(["mean", "std"]), on="winter")
        z = ((t["dz"] - t["mean"]) / t["std"]).to_numpy()
        sd = t["std"].to_numpy()
        crps.append(sd * (z * (2 * norm.cdf(z) - 1) + 2 * norm.pdf(z) - 1 / np.sqrt(np.pi)))
        cov.append(np.abs(z) <= norm.ppf(0.95))
    return {"reference": "winter mean of other blocks, normal",
            "reference_crps": float(np.concatenate(crps).mean()),
            "reference_cover_90": float(np.concatenate(cov).mean())}


# --------------------------------------------------------------------------- V4


def dropout_panel(p: Paths, cfg: dict) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Panel with imputed values for wells that stopped being measured after a falling
    trend (possibly dry): each such well's own linear trend is continued to the latest
    winter."""
    o = cfg["validation"]["dropout"]
    pw = pd.read_csv(p.processed / "panel.csv", dtype={"site_id": str})
    last_all = int(pw["winter"].max())
    g = pw.groupby("site_id")
    st = pd.DataFrame({"last": g["winter"].max(), "n": g["winter"].nunique()})
    st["slope"] = g.apply(lambda x: np.polyfit(x["winter"], x["z"], 1)[0], include_groups=False)
    st["z_last"] = pw.sort_values("winter").groupby("site_id").tail(1).set_index("site_id")["z"]
    drop = st[(st["last"] <= last_all - o["min_gap_winters"]) & (st["last"] >= o["first_last"])
              & (st["n"] >= o["min_winters"]) & (st["slope"] <= -o["min_decline_ft_yr"])]
    add = [{"site_id": sid, "winter": t, "z": r["z_last"] + r["slope"] * (t - r["last"])}
           for sid, r in drop.iterrows() for t in range(int(r["last"]) + 1, last_all + 1)]
    out = pd.concat([pw[["site_id", "winter", "z"]], pd.DataFrame(add)], ignore_index=True)
    return out, drop


def dropout_sensitivity(cfg: dict, p: Paths, log=print) -> dict:
    panel, drop = dropout_panel(p, cfg)
    base = trend.load(p)
    trend.fit(trend.subset(base, panel), cfg["trend"], "dropout", p, log)
    rng = np.random.default_rng(4)
    post = trend.load_post(p, "dropout")
    pts, _, _ = averaging_area(cfg, p)
    t0, tN = cfg["dfc"]["baseline_winter"], int(max(post["meta"]["winters"]))
    dd = drawdown_draws(post, pts[["x_km", "y_km"]].to_numpy(), t0, tN, rng).mean(1)
    out = {"wells_imputed": len(drop), "rows_added": int(len(panel) - len(base.panel)),
           **summarize("GMA 2 (dropouts imputed)", dd, dfc_path(cfg, tN), len(pts))}
    (p.results / "v4_dropout_sensitivity.json").write_text(json.dumps(out, indent=2))
    drop.round(3).to_csv(p.results / "v4_dropout_wells.csv")
    log(f"  V4: {len(drop)} wells imputed; GMA 2 drawdown {out['mean_ft']:.2f} ft, "
        f"P(on path) {out['p_at_or_below_path']:.3f}")
    return out


def run(cfg: dict, p: Paths, what: str, log=print) -> None:
    t = time.time()
    if what == "v1":
        forward_test(cfg, p, log)
    elif what == "v1b":
        o = cfg["validation"]["forward_extra"]
        forward_test(cfg, p, log, split=o["split"], end=o["end"], tag="forward_extra",
                     out="v1b_forward_extra")
    elif what == "fit":
        trend.fit(trend.load(p), cfg["trend"], "full", p, log)
    elif what == "q1":
        q1_q2(cfg, p, "full", log)
    elif what == "v2":
        block_cv(cfg, p, log)
    elif what == "v3":
        cross_check(cfg, p, "full", log)
    elif what == "v4":
        dropout_sensitivity(cfg, p, log)
    log(f"  {what} done in {time.time() - t:.0f}s")
