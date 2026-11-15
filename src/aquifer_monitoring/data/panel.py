"""Well-by-winter water-level panel for a groundwater management area (TWDB data).

One value per well per winter, for wells assigned to the configured aquifers inside one
groundwater management area (GMA). Winters run from December to March and are labelled by
the January year (December 2020 to March 2021 is winter 2021, which represents end-2020
conditions).

Quality control, in order (each step is counted in the QA report):

1. ``Aquifer`` field in ``dataset.aquifers`` (exact match).
2. ``GMA`` (from the well file) equal to ``dataset.gma``.
3. Status in ``dataset.statuses``, with a water elevation and a date.
4. Measured in a winter month, within ``dataset.years``.
5. Exact duplicate readings removed.
6. One value per well and winter: the median of that winter's readings. Well-winters whose
   readings span more than ``dataset.max_within_winter_range_ft`` are dropped (sensor wells
   that record pumping drawdown).
7. Wells whose reported land-surface elevation differs from 3DEP by more than
   ``dataset.max_lse_dem_diff_ft`` are dropped (location check), as are wells without
   coordinates.
8. Temporal spikes: a winter whose value differs from the median of the same well's
   neighbouring winters (up to ``temporal_outlier.window`` on each side) by more than
   ``temporal_outlier.k`` robust SDs (estimated over all wells) and at least
   ``temporal_outlier.min_ft`` is flagged and removed.
9. Wells with fewer than ``dataset.min_winters`` winters are dropped (a well offset needs
   repeat measurements to say anything about change).

Owner and driller names are dropped on read (``twdb.read_wells``) and never written.
"""

from __future__ import annotations

from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd

from aquifer_monitoring.config import Paths
from aquifer_monitoring.data import gis, twdb


def build(cfg: dict, p: Paths) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    ds, to = cfg["dataset"], cfg["dataset"]["temporal_outlier"]
    qa: dict = {"steps": []}

    def step(label, df, well_col="StateWellNumber"):
        qa["steps"].append((label, len(df), df[well_col].nunique()))

    twdb.download(p.raw)
    parts = [twdb.read_water_levels(p.raw / "WaterLevelsDownloads.csv", aquifer_filter=f)[0]
             for f in ds["aquifer_filters"]]
    wl = pd.concat(parts, ignore_index=True).drop_duplicates()
    wl = wl[wl["Aquifer"].isin(ds["aquifers"])]
    step(f"Aquifer is {', '.join(ds['aquifers'])}", wl)

    wells, _ = twdb.read_wells(p.raw / "WellDataDownloads.csv")
    wells = wells.set_index("StateWellNumber")
    wl = wl.assign(GMA=wl["StateWellNumber"].map(wells["GMA"].astype(str).str.strip()))
    wl = wl[wl["GMA"] == str(ds["gma"])]
    step(f"In GMA {ds['gma']} (well file)", wl)
    qa["status_all"] = wl["STATUS"].value_counts().to_dict()

    wl = wl[wl["STATUS"].isin(ds["statuses"]) & wl["WaterElevation"].notna()
            & wl["MeasurementDate"].notna()]
    step("Publishable, with a water elevation and a date", wl)

    d = wl["MeasurementDate"]
    wl = wl.assign(winter=d.dt.year + (d.dt.month == 12))
    wl = wl[d.dt.month.isin(ds["winter_months"])
            & wl["winter"].between(ds["years"][0], ds["years"][1])]
    step(f"Winter (months {ds['winter_months']}), {ds['years'][0]} to {ds['years'][1]}", wl)

    dup = ["StateWellNumber", "MeasurementDate", "MeasurementTime", "WaterLevel"]
    qa["exact_duplicates"] = int(wl.duplicated(subset=dup).sum())
    wl = wl.drop_duplicates(subset=dup)
    step("Exact duplicates removed", wl)

    lse = wells["LandSurfaceElevation"]
    resid = (wl["StateWellNumber"].map(lse) - wl["WaterLevel"]) - wl["WaterElevation"]
    qa["elev_identity_checked"] = int(resid.notna().sum())
    qa["elev_identity_abs_gt_1ft"] = int((resid.abs() > 1).sum())

    g = wl.groupby(["StateWellNumber", "winter"])
    pw = g.agg(z=("WaterElevation", "median"), dtw_ft=("WaterLevel", "median"),
               n_readings=("WaterElevation", "size"),
               range_ft=("WaterElevation", lambda s: s.max() - s.min()),
               date=("MeasurementDate", "median"),
               method=("MethodOfMeasurement", "first"),
               agency=("MeasuringAgency", "first"),
               obs_type=("WaterLevelObs", "first")).reset_index()
    step("One value per well and winter", pw)
    noisy = pw["range_ft"] > ds["max_within_winter_range_ft"]
    qa["dropped_noisy_well_winters"] = int(noisy.sum())
    pw = pw[~noisy]
    step(f"Within-winter range <= {ds['max_within_winter_range_ft']} ft", pw)

    # Well attributes and location check.
    ids = pw["StateWellNumber"].unique()
    w = wells.loc[ids, ["County", "GCD", "Latitude", "Longitude", "WellDepth",
                        "LandSurfaceElevation", "Aquifer", "WellType", "WellUse"]].copy()
    w = w[w["Latitude"].between(25, 37) & w["Longitude"].between(-107, -93)]
    pts = gpd.GeoSeries(gpd.points_from_xy(w["Longitude"], w["Latitude"]), crs=4269
                        ).to_crs(cfg["crs"])
    w["x"], w["y"] = pts.x.to_numpy(), pts.y.to_numpy()
    w["dem_ft"] = gis.sample_raster(dem_path(cfg, p, w), w["x"].to_numpy(),
                                    w["y"].to_numpy()) * gis.M_TO_FT
    diff = w["LandSurfaceElevation"] - w["dem_ft"]
    qa["lse_minus_dem_ft"] = diff.describe().round(1).to_dict()
    bad = ~(diff.abs() <= ds["max_lse_dem_diff_ft"])
    qa["dropped_location"] = int(bad.sum()) + int(len(ids) - len(w))
    w = w[~bad]
    pw = pw[pw["StateWellNumber"].isin(w.index)]
    step(f"Coordinates present and |LSE - 3DEP| <= {ds['max_lse_dem_diff_ft']} ft", pw)

    # Temporal spikes.
    pw = pw.sort_values(["StateWellNumber", "winter"]).reset_index(drop=True)
    pw["spike_resid_ft"] = spike_residuals(pw, to["window"])
    r = pw["spike_resid_ft"].dropna()
    sd = 1.4826 * np.median(np.abs(r - np.median(r)))
    thr = max(to["k"] * sd, to["min_ft"])
    spike = pw["spike_resid_ft"].abs() > thr
    qa["spike_robust_sd_ft"], qa["spike_threshold_ft"] = round(float(sd), 2), round(thr, 2)
    flagged = pw[spike]
    pw = pw[~spike]
    step(f"Temporal spikes removed (|resid| > {thr:.1f} ft)", pw)

    nw = pw.groupby("StateWellNumber")["winter"].transform("nunique")
    pw = pw[nw >= ds["min_winters"]]
    step(f"Wells with >= {ds['min_winters']} winters", pw)

    w = w.loc[pw["StateWellNumber"].unique()].rename_axis("site_id").reset_index()
    w = w.rename(columns={"County": "county", "GCD": "gcd", "Latitude": "lat",
                          "Longitude": "lon", "WellDepth": "well_depth_ft",
                          "LandSurfaceElevation": "lse_ft", "Aquifer": "aquifer",
                          "WellType": "well_type", "WellUse": "well_use"})
    pw = pw.rename(columns={"StateWellNumber": "site_id"})

    p.processed.mkdir(parents=True, exist_ok=True)
    p.results.mkdir(parents=True, exist_ok=True)
    pw.to_csv(p.processed / "panel.csv", index=False)
    w.to_csv(p.processed / "wells.csv", index=False)
    flagged.rename(columns={"StateWellNumber": "site_id"}).to_csv(
        p.processed / "flagged_spikes.csv", index=False)
    write_report(qa, pw, w, cfg, p.results / "panel_qa.md")
    return pw, w, qa


def dem_path(cfg: dict, p: Paths, w: pd.DataFrame) -> Path:
    """3DEP raster over the wells (downloaded once to ``data/cache``)."""
    b = (w["x"].min() - 10_000, w["y"].min() - 10_000, w["x"].max() + 10_000,
         w["y"].max() + 10_000)
    return gis.fetch_dem(b, int(cfg["crs"].split(":")[1]), 500,
                         p.cache / f"{cfg['name']}_dem.tif")


def spike_residuals(pw: pd.DataFrame, window: int) -> np.ndarray:
    """Value minus the median of the same well's neighbouring winters (excluding itself);
    NaN when a well has no neighbours within the window."""
    out = np.full(len(pw), np.nan)
    for _, idx in pw.groupby("StateWellNumber").indices.items():
        z = pw["z"].to_numpy()[idx]
        t = pw["winter"].to_numpy()[idx]
        for j in range(len(idx)):
            nb = (np.abs(t - t[j]) <= window) & (np.arange(len(idx)) != j)
            if nb.sum() >= 2:
                out[idx[j]] = z[j] - np.median(z[nb])
    return out


def paired_changes(pw: pd.DataFrame) -> pd.DataFrame:
    """Per winter: mean change from the previous winter over wells measured in both
    (unweighted; the simple statistic districts publish)."""
    piv = pw.pivot_table(index="site_id", columns="winter", values="z")
    rows = []
    for t in piv.columns[1:]:
        both = piv[[t - 1, t]].dropna() if t - 1 in piv.columns else pd.DataFrame()
        if len(both):
            ch = both[t] - both[t - 1]
            rows.append({"winter": int(t), "wells": len(both), "mean_change_ft": ch.mean(),
                         "median_change_ft": ch.median()})
    return pd.DataFrame(rows)


def write_report(qa: dict, pw: pd.DataFrame, w: pd.DataFrame, cfg: dict, path: Path) -> None:
    L = [f"# Panel QA: {cfg['title']}", "", "| Step | Rows | Wells |", "|---|---:|---:|"]
    L += [f"| {s} | {n:,} | {k:,} |" for s, n, k in qa["steps"]]
    nwin = pw.groupby("site_id")["winter"].nunique()
    L += ["", f"- Exact duplicates removed: {qa['exact_duplicates']:,}",
          f"- Elevation identity (LSE - depth to water = water elevation) off by > 1 ft: "
          f"{qa['elev_identity_abs_gt_1ft']:,} of {qa['elev_identity_checked']:,} readings",
          f"- Well-winters dropped for within-winter range: {qa['dropped_noisy_well_winters']:,}",
          f"- Wells dropped by the location check or missing coordinates: "
          f"{qa['dropped_location']:,}",
          f"- Temporal spikes: robust SD of residuals {qa['spike_robust_sd_ft']} ft, threshold "
          f"{qa['spike_threshold_ft']} ft",
          f"- Wells by number of winters: >= 10: {(nwin >= 10).sum():,}; >= 15: "
          f"{(nwin >= 15).sum():,}; >= 20: {(nwin >= 20).sum():,}; all: {len(nwin):,}",
          "", "## Wells measured each winter", "", "| Winter | Wells |", "|---|---:|"]
    L += [f"| {t} | {n:,} |" for t, n in pw.groupby("winter")["site_id"].nunique().items()]
    L += ["", "## Wells by county", "", "| County | Wells |", "|---|---:|"]
    L += [f"| {c} | {n:,} |" for c, n in w["county"].value_counts().items()]
    ch = paired_changes(pw)
    L += ["", "## Mean change from the previous winter (wells measured in both, unweighted)",
          "", "| Winter | Wells | Mean (ft) | Median (ft) |", "|---|---:|---:|---:|"]
    L += [f"| {r.winter} | {r.wells:,} | {r.mean_change_ft:+.2f} | {r.median_change_ft:+.2f} |"
          for r in ch.itertuples()]
    path.write_text("\n".join(L) + "\n", encoding="utf-8")
