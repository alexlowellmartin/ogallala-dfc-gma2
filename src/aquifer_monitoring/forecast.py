"""Blind forecast of winter 2027 (study/DESIGN.md, changes log, 2026-11-14).

Model B (varying noise) was adopted after its checks had been seen on all data through
winter 2026, so no held-back window is left to test it on (RESULTS.md, "Before and after
the refit"). This module makes the test that is still possible: forecasts of the next
winter, issued before any of its readings exist, scored when they arrive.

``issue`` (run once, in November 2026, from the fits on winters 2000-2026):

- for every well whose last reading is in winters 2023-2026, predictive draws of its
  water-level elevation in winter 2027 (December 2026 to March 2027) from model A, model B
  and the four simple baselines of the V1 test;
- the GMA-wide area-average drawdown from winter 2021 to winter 2027 under models A and B,
  against the 2026 DFC path for 2027 (4.8 ft).

The draws go to ``results/ogallala_gma2/forecast_2027/``, with a SHA-256 of the draws file,
and are committed to the repository; the commit date is the issue date. ``issue`` refuses
to run if the panel already contains winter 2027 or if a forecast already exists.

``score`` (run once winter 2027 is in the TWDB database, about mid-2027): re-downloads the
TWDB files, rebuilds the panel with the same QA into a separate folder, checks the draws
file against its SHA-256, and scores each forecast on the wells measured in winter 2027.
The rules below were fixed at issue time:

1. Score: CRPS of the elevation (ft), averaged over wells; 90% interval coverage.
2. Model B is better than model A if its mean CRPS is lower by more than two standard
   errors of the paired per-well difference; worse if higher by more than two; otherwise
   a tie.
3. Each model passes against the baselines if its CRPS is at least 10% below the best
   baseline's and its 90% coverage is in 0.85-0.95 (the V1 criteria).
4. GMA-wide: the 90% interval of each model's 2021-2027 forecast is compared with the
   2021-2027 estimate from a refit of model B that includes winter 2027 (reported, no pass
   mark, because that estimate is itself a model output).
"""

from __future__ import annotations

import dataclasses
import datetime as dt
import hashlib
import json

import numpy as np
import pandas as pd

from aquifer_monitoring import gma, trend
from aquifer_monitoring.config import Paths

TARGET = 2027
DRAWS = 400          # thinned posterior draws kept per model (100 per chain)
MODELS = {"model_a": "model A (constant noise)", "model_b": "model B (varying noise)"}


def out_dir(p: Paths, target: int = TARGET):
    return p.results / f"forecast_{target}"


def _posts(p: Paths) -> dict[str, dict]:
    """Full-data fits of both models. Model A's draws and meta are the archived copies."""
    def one(cache, res):
        z = np.load(cache / f"{p.processed.name}_trend_full.npz")
        meta = json.loads((res / "trend_full_meta.json").read_text())
        return {**{k: z[k].astype(float) for k in z.files}, "meta": meta}

    return {"model_a": one(p.models / "model_a", p.results / "model_a_constant_noise"),
            "model_b": one(p.models, p.results)}


def _thin(post: dict, chains: int, per_chain: int) -> dict:
    from aquifer_monitoring.ppc import draw_index

    idx = draw_index(post["b0"].shape[0], chains, per_chain)
    return {k: (v[idx] if isinstance(v, np.ndarray) else v) for k, v in post.items()}


def _sha(path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def issue(cfg: dict, p: Paths, target: int = TARGET, log=print) -> dict:
    o = out_dir(p, target)
    if (o / "forecast.json").exists():
        raise RuntimeError(f"{o / 'forecast.json'} exists; a blind forecast is issued once")
    d = trend.load(p)
    if d.winters.max() >= target:
        raise RuntimeError(f"panel already contains winter {target}; forecast would not be blind")
    max_gap = int(cfg["trend"]["max_gap"])
    chains = int(cfg["trend"]["chains"])
    rng = np.random.default_rng(target)
    posts = {k: _thin(v, chains, DRAWS // chains) for k, v in _posts(p).items()}
    for k, post in posts.items():
        assert post["meta"]["site_ids"] == d.wells["site_id"].tolist(), f"{k}: data and fit differ"

    t_last = np.asarray(posts["model_b"]["meta"]["t_last"])
    keep = t_last >= target - max_gap
    wells = d.wells[keep].reset_index(drop=True)
    ids = wells["site_id"].tolist()
    X = wells[["x_km", "y_km"]].to_numpy()
    when = np.full(len(ids), target)
    draws = {k: trend.predict_wells(post, ids, X, when, rng).astype(np.float32)
             for k, post in posts.items()}
    test = pd.DataFrame({"site_id": ids, "winter": target})
    for name, v in gma.baselines(d.panel[["site_id", "winter", "z"]], test, DRAWS, rng).items():
        draws[name] = v.astype(np.float32)

    o.mkdir(parents=True, exist_ok=True)
    keys = list(draws)
    np.savez_compressed(o / "draws.npz", site_id=np.array(ids), names=np.array(keys),
                        **{f"d{i}": draws[k] for i, k in enumerate(keys)})

    zl = np.asarray(posts["model_b"]["meta"]["z_last"])[keep]
    tab = pd.DataFrame({"site_id": ids, "county": wells["county"], "gcd": wells["gcd"],
                        "t_last": t_last[keep], "z_last": zl})
    for k in ("model_a", "model_b"):
        q = np.quantile(draws[k], [0.05, 0.5, 0.95], axis=0)
        tab[f"{k}_q05"], tab[f"{k}_median"], tab[f"{k}_q95"] = q
    tab.round(2).to_csv(o / "wells.csv", index=False)

    # GMA-wide area-average drawdown since the DFC baseline.
    pts, _, _ = gma.averaging_area(cfg, p)
    G = pts[["x_km", "y_km"]].to_numpy()
    b = int(cfg["dfc"]["baseline_winter"])
    path = gma.dfc_path(cfg, target)
    area = {}
    for k, post in posts.items():
        dd = gma.drawdown_draws(post, G, b, target, rng).mean(1)
        one = -trend.latent_change(post, G, target - 1, target, rng).mean(1)
        area[k] = {"drawdown_ft_mean": float(dd.mean()),
                   "drawdown_ft_q05": float(np.quantile(dd, 0.05)),
                   "drawdown_ft_q95": float(np.quantile(dd, 0.95)),
                   "p_at_or_below_path": float(np.mean(dd <= path)),
                   "change_2026_2027_ft_mean": float(-one.mean()),
                   "change_2026_2027_ft_q05": float(np.quantile(-one, 0.05)),
                   "change_2026_2027_ft_q95": float(np.quantile(-one, 0.95))}
    out = {"target_winter": target,
           "target_months": f"December {target - 1} to March {target}",
           "issued": dt.date.today().isoformat(),
           "data_through": str(pd.to_datetime(d.panel["date"]).max().date()),
           "fits": "full-data fits, winters 2000-2026 (model A archived, model B primary)",
           "wells_forecast": len(ids), "wells_rule": f"last reading in winters "
           f"{target - max_gap}-{target - 1}",
           "draws_per_forecast": DRAWS, "forecasts": keys,
           "draws_sha256": _sha(o / "draws.npz"),
           "gma2": {"baseline_winter": b, "dfc_path_ft": path, **area},
           "scoring_rules": __doc__.split("The rules below were fixed at issue time:")[1]
           .strip()}
    (o / "forecast.json").write_text(json.dumps(out, indent=2))
    log(f"  forecast {target}: {len(ids)} wells, {len(keys)} forecasts; GMA 2 drawdown "
        f"{b}->{target}: A {area['model_a']['drawdown_ft_mean']:.2f}, "
        f"B {area['model_b']['drawdown_ft_mean']:.2f} ft vs path {path:.1f}")
    return out


def _load_draws(o) -> tuple[list[str], dict[str, np.ndarray]]:
    z = np.load(o / "draws.npz")
    names = [str(n) for n in z["names"]]
    return [str(s) for s in z["site_id"]], {n: z[f"d{i}"].astype(float)
                                             for i, n in enumerate(names)}


def score(cfg: dict, p: Paths, target: int = TARGET, download: bool = True,
          log=print) -> dict:
    from aquifer_monitoring.data import panel, twdb

    o = out_dir(p, target)
    meta = json.loads((o / "forecast.json").read_text())
    if _sha(o / "draws.npz") != meta["draws_sha256"]:
        raise RuntimeError("draws.npz does not match the SHA-256 recorded at issue time")
    cfg2 = json.loads(json.dumps(cfg))
    cfg2["dataset"]["years"] = [cfg["dataset"]["years"][0], target]
    p2 = dataclasses.replace(p, processed=p.processed.parent / f"{p.processed.name}_{target}")
    p2.processed.mkdir(parents=True, exist_ok=True)
    if download:
        twdb.download(p.raw, force=True)
    panel.build(cfg2, p2)
    pw = pd.read_csv(p2.processed / "panel.csv", dtype={"site_id": str})
    obs = pw[pw["winter"] == target].set_index("site_id")["z"]

    ids, draws = _load_draws(o)
    m = np.array([s in obs.index for s in ids])
    y = obs.loc[np.array(ids)[m]].to_numpy()
    if len(y) == 0:
        raise RuntimeError(f"no winter {target} readings for the forecast wells yet")
    crps = {k: trend.crps_samples(y, v[:, m]) for k, v in draws.items()}
    rows = [{"forecast": k, "n": len(y), "crps": float(c.mean()),
             "cover_90": float(trend.interval_cover(y, draws[k][:, m]).mean())}
            for k, c in crps.items()]
    tab = pd.DataFrame(rows)
    tab.to_csv(o / "scores.csv", index=False)

    diff = crps["model_b"] - crps["model_a"]
    se = float(diff.std(ddof=1) / np.sqrt(len(diff)))
    verdict = ("model B better" if diff.mean() < -2 * se
               else "model A better" if diff.mean() > 2 * se else "tie")
    base = tab[~tab["forecast"].isin(list(MODELS))].sort_values("crps").iloc[0]
    vs = {}
    for k in MODELS:
        r = tab.set_index("forecast").loc[k]
        vs[k] = {"crps_improvement_pct": float(100 * (1 - r["crps"] / base["crps"])),
                 "pass": bool(r["crps"] <= 0.9 * base["crps"]
                              and 0.85 <= r["cover_90"] <= 0.95)}
    out = {"target_winter": target, "scored": dt.date.today().isoformat(),
           "wells_forecast": len(ids), "wells_measured": int(m.sum()),
           "b_minus_a_crps": float(diff.mean()), "b_minus_a_se": se, "verdict": verdict,
           "best_baseline": base["forecast"], "best_baseline_crps": float(base["crps"]),
           "vs_baseline": vs}
    (o / "scores.json").write_text(json.dumps(out, indent=2))
    log(f"  score {target}: {int(m.sum())} wells; B - A CRPS {diff.mean():+.3f} "
        f"(SE {se:.3f}): {verdict}")
    return out
