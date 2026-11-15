"""Explanatory figures for the GMA 2 study (the write-up and the walkthrough notebooks).

They are drawn from the processed panel, the saved results and the model B posterior; no
model is refitted. ``build_all`` writes them to ``results/ogallala_gma2/figures/explain/``.
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from aquifer_monitoring import config, gma, trend
from aquifer_monitoring.style import (
    AQUA,
    BLUE,
    GREEN,
    GREY,
    INK,
    INK2,
    MAGENTA,
    MUTED,
    ORANGE,
    YELLOW,
    map_axes,
    save,
    scalebar,
    style,
)

CONFIG = str(config.ROOT / "configs" / "ogallala_gma2.yaml")
DISTRICTS = [  # (name in the TWDB well file, label, colour); the rest are grey
    ("High Plains UWCD #1", "High Plains UWCD #1", BLUE),
    ("Mesa UWCD", "Mesa UWCD", ORANGE),
    ("South Plains UWCD", "South Plains UWCD", AQUA),
    ("Llano Estacado UWCD", "Llano Estacado UWCD", YELLOW),
    ("Permian Basin UWCD", "Permian Basin UWCD", MAGENTA),
    ("Sandy Land UWCD", "Sandy Land UWCD", GREEN),
]
LUBBOCK = (-101.855, 33.578)
STRATEGY = {"greedy": ("Chosen to cut uncertainty", BLUE), "random": ("Random", AQUA),
            "fixed_balanced": ("Fixed list, evenly spread", YELLOW),
            "longest_records": ("Longest records", ORANGE)}


class Study:
    """Config, paths, data and the thinned model B posterior, loaded once."""

    def __init__(self, path: str = CONFIG, draws_per_chain: int = 100):
        from aquifer_monitoring.ppc import draw_index

        self.cfg = config.load(path)
        self.p = config.paths(self.cfg)
        self.d = trend.load(self.p)
        post = trend.load_post(self.p, "full")
        idx = draw_index(post["b0"].shape[0], int(self.cfg["trend"]["chains"]),
                         draws_per_chain)
        self.post = {k: (v[idx] if isinstance(v, np.ndarray) else v) for k, v in post.items()}
        self.pts, self.clipped, self.counties = gma.averaging_area(self.cfg, self.p)
        self.G = self.pts[["x_km", "y_km"]].to_numpy()
        self.rng = np.random.default_rng(0)

    def area_change(self, t0: int, t1: int) -> np.ndarray:
        """Draws of the area-average water-level change (ft, negative = fell), t0 to t1."""
        return trend.latent_change(self.post, self.G, t0, t1, self.rng).mean(1)


def _outline(ax, s: Study, fill: bool = False) -> None:
    s.counties.boundary.plot(ax=ax, color=GREY, lw=0.6, zorder=1)
    s.clipped.plot(ax=ax, color="#eceae4" if fill else "none", edgecolor="none", zorder=0)


def _county_labels(ax, s: Study) -> None:
    for _, r in s.counties.iterrows():
        if r["county"] == "Lubbock":                    # the city label stands in for it
            continue
        c = r.geometry.representative_point()
        ax.text(c.x, c.y, r["county"], fontsize=6.5, color=MUTED, ha="center", va="center",
                zorder=2)


def context_map(s: Study):
    import geopandas as gpd

    w = s.d.wells.copy()
    fig = plt.figure(figsize=(8.6, 7.4))
    ax = fig.add_axes([0.0, 0.0, 0.78, 0.94])
    _outline(ax, s, fill=True)
    _county_labels(ax, s)
    named = {n for n, _, _ in DISTRICTS}
    other = w[~w["gcd"].isin(named)]
    ax.scatter(other["x"], other["y"], s=7, color=GREY, lw=0, zorder=3,
               label=f"Garza UWCD or no district ({len(other):,})")
    for name, lab, col in DISTRICTS:
        sub = w[w["gcd"] == name]
        ax.scatter(sub["x"], sub["y"], s=7, color=col, lw=0, zorder=3,
                   label=f"{lab} ({len(sub):,})")
    lub = gpd.GeoSeries(gpd.points_from_xy([LUBBOCK[0]], [LUBBOCK[1]]), crs=4326)
    lub = lub.to_crs(s.cfg["crs"]).iloc[0]
    ax.plot(lub.x, lub.y, "*", color=INK, ms=11, zorder=4, mec="white", mew=0.8)
    ax.annotate("Lubbock", (lub.x, lub.y), xytext=(7, 6), textcoords="offset points",
                fontsize=9, color=INK, zorder=4)
    map_axes(ax)
    scalebar(ax, 50)
    h, lab = ax.get_legend_handles_labels()
    order = list(range(1, len(h))) + [0]
    ax.legend([h[i] for i in order], [lab[i] for i in order], loc="upper left",
              bbox_to_anchor=(1.0, 0.62), fontsize=8.5, markerscale=2.2,
              title="Monitoring wells by district", title_fontsize=9, alignment="left")
    ax.set_title(f"GMA 2: the Ogallala in 23 counties of the Southern High Plains, and the "
                 f"{len(w):,} wells in this study", fontsize=10.5)

    inset = fig.add_axes([0.77, 0.66, 0.22, 0.26])
    from aquifer_monitoring.data import gis

    tx = gpd.read_file(f"zip://{gis.counties_zip(s.p.raw)}")
    tx = tx[tx["STATEFP"] == "48"].to_crs(s.cfg["crs"])
    tx.dissolve().boundary.plot(ax=inset, color=INK2, lw=0.6)
    s.clipped.dissolve().plot(ax=inset, color=BLUE)
    map_axes(inset)
    inset.set_title("Texas", fontsize=8.5, color=INK2, fontweight="normal")
    return fig


def dfc_schedules(s: Study):
    """Both DFC schedules on one axis (drawdown since end-2012) with the measured decline."""
    o = s.cfg["dfc"]["dfc_2016"]
    b13 = int(o["baseline_winter"])                      # winter 2013 = end-2012
    winters = list(range(b13, int(s.d.winters.max()) + 1))
    obs = [np.zeros(len(s.post["b0"]))] + [-s.area_change(b13, t) for t in winters[1:]]
    m = np.array([v.mean() for v in obs])
    lo, hi = np.array([np.quantile(v, [0.05, 0.95]) for v in obs]).T
    yrs = np.array(winters) - 1                         # calendar year at the end of which
    off = float(m[winters.index(int(s.cfg["dfc"]["baseline_winter"]))])
    path = {int(k): float(v) for k, v in s.cfg["dfc"]["path_ft"].items()}
    py = np.array(sorted(path))

    fig, ax = plt.subplots(figsize=(8.6, 4.8))
    x16 = np.array([b13 - 1, o["end_year"]])
    span = o["end_year"] - (b13 - 1)
    ax.fill_between(x16, [0, o["low_ft"]], [0, o["high_ft"]], color=ORANGE, alpha=0.18, lw=0,
                    label=f"2016 DFC: {o['low_ft']}-{o['high_ft']} ft by {o['end_year']} "
                    "(even pace assumed)")
    ax.plot(py, off + np.array([path[y] for y in py]), color=BLUE, lw=2, ls="--",
            marker="o", ms=4, label="2026 DFC, starting from the measured 2020 level")
    ax.fill_between(yrs, lo, hi, color=INK, alpha=0.15, lw=0)
    ax.plot(yrs, m, color=INK, lw=2, label="Measured area-average decline (90% interval)")
    end = off + path[max(path)]
    ax.annotate(f"{end:.0f} ft by 2080", (max(path), end), xytext=(-4, -16),
                textcoords="offset points", fontsize=8.5, color=INK2, ha="right")
    k = winters.index(int(s.d.winters.max()))
    ax.annotate(f"{m[k]:.1f} ft by 2025;\nan even 2016 pace allows "
                f"{o['low_ft'] * (yrs[k] - b13 + 1) / span:.1f}-"
                f"{o['high_ft'] * (yrs[k] - b13 + 1) / span:.1f}",
                (yrs[k], m[k]), xytext=(14, -26), textcoords="offset points", fontsize=8.5,
                color=INK2, arrowprops={"arrowstyle": "-", "color": MUTED, "lw": 0.8})
    ax.set_xlim(2011, 2082)
    ax.set_ylim(0, None)
    ax.invert_yaxis()
    ax.set_xlabel("End of year")
    ax.set_ylabel("Decline since end-2012 (ft, down = lower water)")
    ax.legend(loc="lower left", fontsize=8.5)
    ax.set_title("Two schedules for the same aquifer: the 2026 DFC restarts from where the "
                 "water actually was in 2020", fontsize=10.5)
    rate = (path[2030] - path[2020]) / 10, (path[2080] - path[2020]) / 60
    ax.text(2047, end * 0.42, f"2026 DFC pace: {rate[0]:.1f} ft/yr in its first decade,\n"
            f"{rate[1]:.2f} ft/yr averaged over sixty years", fontsize=8.5, color=INK2)
    return fig


def _pick_wells(s: Study, counties, min_winters: int = 24) -> list[str]:
    """For each county, the well with a reading in 2000 and 2026 and the most winters whose
    straight-line slope is closest to the county median (a typical, long record)."""
    pw = s.d.panel.merge(s.d.wells[["site_id", "county"]], on="site_id")
    out = []
    for c in counties:
        q = pw[pw["county"] == c]
        g = q.groupby("site_id")
        ok = g["winter"].agg(lambda v: v.min() <= 2000 and v.max() >= 2026 and
                             v.nunique() >= min_winters)
        ids = ok[ok].index
        if len(ids) == 0:
            continue
        sl = q[q["site_id"].isin(ids)].groupby("site_id").apply(
            lambda r: np.polyfit(r["winter"], r["z"], 1)[0], include_groups=False)
        out.append(str((sl - sl.median()).abs().idxmin()))
    return out


def hydrographs(s: Study, counties=("Castro", "Lubbock", "Terry", "Gaines")):
    ids = _pick_wells(s, counties)
    pw = s.d.panel
    w = s.d.wells.set_index("site_id")
    fig, ax = plt.subplots(figsize=(8.6, 4.6))
    cols = [BLUE, ORANGE, AQUA, YELLOW]
    ends = []
    for i, c in zip(ids, cols, strict=False):
        r = pw[pw["site_id"] == i].sort_values("winter")
        y = r["z"] - r["z"].iloc[0]
        ax.plot(r["winter"], y, color=c, lw=1.8, marker="o", ms=3.5,
                label=f"{w.loc[i, 'county']} County (well {i})")
        ends.append((r["winter"].iloc[-1], y.iloc[-1], w.loc[i, "county"]))
    for x, y, c in ends:
        ax.annotate(f"{c}: {y:+.0f} ft", (x, y), xytext=(6, 0), textcoords="offset points",
                    fontsize=8.5, color=INK, va="center")
    ax.axhline(0, color=MUTED, lw=0.9)
    ax.set_xlim(1999, 2030.5)
    ax.set_xlabel("Winter")
    ax.set_ylabel("Water level relative to winter 2000 (ft)")
    ax.legend(loc="lower left", fontsize=8.5)
    ax.set_title("A typical long-record well in four counties: a steady fall, with "
                 "year-to-year wiggles", fontsize=10.5)
    return fig


def raw_vs_area(s: Study):
    """One-winter change: plain mean over measured wells vs the model's area average."""
    ch = trend.changes(s.d, int(s.cfg["trend"]["max_gap"]))
    years = trend.inc_years(s.d)
    one = ch.k == 1
    raw = pd.Series(ch.dz[one]).groupby(years[ch.t1[one]]).mean()
    area = [s.area_change(int(t) - 1, int(t)) for t in raw.index]
    m = np.array([a.mean() for a in area])
    lo, hi = np.array([np.quantile(a, [0.05, 0.95]) for a in area]).T
    fig, ax = plt.subplots(figsize=(8.6, 4.4))
    x = raw.index.to_numpy()
    ax.axhline(0, color=MUTED, lw=0.9)
    ax.vlines(x, lo, hi, color=BLUE, lw=5, alpha=0.3)
    ax.plot(x, m, "o", color=BLUE, ms=6, label="Area average from the model (90% interval)")
    ax.plot(x, raw.to_numpy(), "D", color=ORANGE, ms=5, mfc="white", mew=1.6,
            label="Plain mean over the wells measured")
    j = int(np.argmin(raw.to_numpy() - m))
    ax.annotate(f"{x[j]}: wells {raw.iloc[j]:.2f} ft,\narea {m[j]:.2f} ft", (x[j], raw.iloc[j]),
                xytext=(14, -6), textcoords="offset points", fontsize=8.5, color=INK2,
                arrowprops={"arrowstyle": "-", "color": MUTED, "lw": 0.8})
    ax.set_xlabel("Winter (change from the previous winter)")
    ax.set_ylabel("Change in water level (ft)")
    ax.legend(loc="lower left", fontsize=8.5)
    ax.set_title("Wells cluster where pumping is heaviest, so a plain average exaggerates "
                 "both bad and good years", fontsize=10.5)
    return fig


def _lag1(v: np.ndarray) -> float:
    return float(np.corrcoef(v[:-1], v[1:])[0, 1])


def levels_vs_changes(s: Study):
    """Why the first model failed: residuals from a straight line persist; changes don't."""
    pw = s.d.panel
    full = pw.groupby("site_id")["winter"].agg(lambda v: v.nunique() == len(s.d.winters))
    rows = []
    for i in full[full].index:
        r = pw[pw["site_id"] == i].sort_values("winter")
        res = r["z"].to_numpy() - np.polyval(np.polyfit(r["winter"], r["z"], 1), r["winter"])
        rows.append((i, _lag1(res)))
    lag = pd.DataFrame(rows, columns=["site_id", "lag1"])
    med = float(lag["lag1"].median())
    i = lag.iloc[(lag["lag1"] - med).abs().argsort().iloc[0]]["site_id"]
    r = pw[pw["site_id"] == i].sort_values("winter")
    t, z = r["winter"].to_numpy(), r["z"].to_numpy()
    line = np.polyval(np.polyfit(t, z, 1), t)
    res, dz = z - line, np.diff(z)

    fig, (a1, a2) = plt.subplots(2, 1, figsize=(8.6, 6.4), sharex=True,
                                 gridspec_kw={"height_ratios": [1.3, 1]})
    a1.plot(t, line, color=MUTED, lw=1.5, ls="--", label="Straight-line trend")
    a1.plot(t, z, color=BLUE, lw=1.8, marker="o", ms=4, label="Water level")
    a1.fill_between(t, line, z, where=res > 0, color=AQUA, alpha=0.25, lw=0,
                    interpolate=True, label="Above the line")
    a1.fill_between(t, line, z, where=res < 0, color=ORANGE, alpha=0.25, lw=0,
                    interpolate=True, label="Below the line")
    a1.set_ylabel("Water elevation (ft)")
    a1.legend(loc="upper right", fontsize=8.5, ncol=2)
    a1.set_title(f"Well {i} ({s.d.wells.set_index('site_id').loc[i, 'county']} County): "
                 "it stays above or below its trend line for years", fontsize=10.5)
    a2.axhline(0, color=MUTED, lw=0.9)
    a2.plot(t, res, color=INK2, lw=1.6, marker="o", ms=3.5,
            label=f"Distance from the line (lag-1 correlation {_lag1(res):.2f})")
    a2.plot(t[1:], dz - dz.mean(), color=BLUE, lw=1.6, marker="s", ms=3.5,
            label=f"Change from last winter, minus its average ({_lag1(dz):.2f})")
    a2.set_ylabel("ft")
    a2.set_xlabel("Winter")
    a2.legend(loc="lower left", fontsize=8.5)
    a2.text(0.99, 0.95, f"Median lag-1 correlation of distance from the line over "
            f"{len(lag):,} complete wells: {med:.2f}", transform=a2.transAxes, ha="right",
            va="top", fontsize=8, color=INK2)
    fig.tight_layout()
    return fig


def budget(s: Study | None = None, path: Path | None = None):
    path = path or config.paths(config.load(CONFIG)).results / "v5_replay.json"
    t = pd.DataFrame(json.loads(Path(path).read_text())["table"])
    fig, ax = plt.subplots(figsize=(7.4, 4.6))
    ax.axhspan(0, 1.5, color="#eceae4", lw=0)
    ax.text(88, 1.42, "within 1.5x of the full network's uncertainty", fontsize=8.5,
            color=INK2, va="top")
    for k, (lab, col) in STRATEGY.items():
        d = t[t.strategy == k].sort_values("budget")
        ax.plot(d.budget, d.sd_ratio, marker="o", ms=6, lw=2, color=col, label=lab)
    ax.set_xscale("log")
    ax.minorticks_off()
    ax.set_xticks([100, 200, 400, 800], ["100", "200", "400", "800"])
    ax.set_xlim(85, 950)
    ax.set_ylim(0, 4.8)
    ax.set_xlabel("Wells measured per winter (the network measures about 1,770)")
    ax.set_ylabel("Uncertainty vs. full network (ratio of SDs)")
    ax.legend(title="How the wells are picked", title_fontsize=9, fontsize=8.5,
              loc="upper right", alignment="left")
    ax.set_title("How many wells does the GMA 2 answer need?", fontsize=10.5)
    return fig


FIGURES = {"gma2_context_map": context_map, "gma2_dfc_schedules": dfc_schedules,
           "gma2_hydrographs": hydrographs, "gma2_raw_vs_area": raw_vs_area,
           "gma2_levels_vs_changes": levels_vs_changes, "gma2_v5_budget": budget}


def build_all(out_dir: Path | None = None) -> list[Path]:
    style()
    s = Study()
    out_dir = out_dir or s.p.figures / "explain"
    done = []
    for name, fn in FIGURES.items():
        f = out_dir / f"{name}.png"
        save(fn(s), f)
        done.append(f)
    return done


if __name__ == "__main__":
    for f in build_all():
        print(f)
