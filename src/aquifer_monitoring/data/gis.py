"""Public GIS inputs: aquifer outline (TWDB) and elevation (USGS 3DEP).

All network calls cache to disk so that `make` reruns are offline after the first run.
"""

from __future__ import annotations

import io
import zipfile
from pathlib import Path

import geopandas as gpd
import numpy as np
import rasterio
import requests
from shapely.ops import unary_union

TWDB_GIS = "https://www.twdb.texas.gov/mapping/gisdata/doc/"
DEM_SERVICE = "https://elevation.nationalmap.gov/arcgis/rest/services/3DEPElevation/ImageServer"

M_TO_FT = 3.280839895


def fetch_zip(url: str, dest_dir: Path) -> Path:
    """Download and unzip ``url`` into ``dest_dir`` (skipped if already present)."""
    if dest_dir.exists() and any(dest_dir.rglob("*.shp")):
        return dest_dir
    r = requests.get(url, timeout=300)
    r.raise_for_status()
    dest_dir.mkdir(parents=True, exist_ok=True)
    zipfile.ZipFile(io.BytesIO(r.content)).extractall(dest_dir)
    return dest_dir


def aquifer_domain(raw_dir: Path, aq_name: str, crs: str) -> gpd.GeoDataFrame:
    """Outline of one TWDB major aquifer, plus its outcrop part, in ``crs``.

    ``major_aquifers.zip`` codes polygons in the ``AQUIFER`` field. The field meanings are
    not documented in the shipped metadata (checked 2026-11); the metadata keywords are
    "outcrop subcrop". From the geometry: 0 = small interior gaps, 1 = the updip band
    (outcrop), 2 = the downdip extent (subcrop). Aquifers with no subcrop (e.g. Ogallala)
    only use codes 0 and 1.

    Returns one row with columns ``name`` and ``outcrop`` (a shapely geometry) and the
    full extent as the active geometry.
    """
    d = fetch_zip(TWDB_GIS + "major_aquifers.zip", raw_dir / "major_aquifers")
    shp = next(d.rglob("*.shp"))
    a = gpd.read_file(shp)
    a = a[a["AQ_NAME"].str.upper() == aq_name.upper()].to_crs(crs)
    if a.empty:
        raise ValueError(f"No aquifer named {aq_name!r} in {shp}")
    holes = a.loc[a["AQUIFER"] == 0]
    hole_geom = unary_union(holes.geometry) if len(holes) else None
    full = unary_union(a.loc[a["AQUIFER"] > 0].geometry).buffer(0)
    outcrop = unary_union(a.loc[a["AQUIFER"] == 1].geometry).buffer(0)
    if hole_geom is not None:
        full, outcrop = full.difference(hole_geom), outcrop.difference(hole_geom)
    return gpd.GeoDataFrame({"name": [aq_name], "outcrop": [outcrop]}, geometry=[full],
                            crs=crs)


def fetch_dem(bounds: tuple[float, float, float, float], crs_epsg: int, res_m: float,
              dest: Path) -> Path:
    """Export a 3DEP elevation GeoTIFF (meters) over ``bounds`` via ``exportImage``.

    The service limits requests to 8000 x 8000 px (``maxImageWidth``/``maxImageHeight`` in
    its JSON description, checked 2026-11).
    """
    if dest.exists():
        return dest
    xmin, ymin, xmax, ymax = bounds
    w = int(np.ceil((xmax - xmin) / res_m))
    h = int(np.ceil((ymax - ymin) / res_m))
    if max(w, h) > 8000:
        raise ValueError(f"DEM request {w}x{h} exceeds 8000 px; increase res_m")
    params = {
        "bbox": f"{xmin},{ymin},{xmin + w * res_m},{ymin + h * res_m}",
        "bboxSR": crs_epsg, "imageSR": crs_epsg, "size": f"{w},{h}",
        "format": "tiff", "pixelType": "F32", "interpolation": "RSP_BilinearInterpolation",
        "f": "image",
    }
    r = requests.get(DEM_SERVICE + "/exportImage", params=params, timeout=600)
    r.raise_for_status()
    if r.content[:4] not in (b"II*\x00", b"MM\x00*"):
        raise RuntimeError(f"DEM service did not return a TIFF: {r.content[:300]!r}")
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_bytes(r.content)
    return dest


def sample_raster(path: Path, x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Sample a single-band raster at points (same CRS). Nodata -> NaN."""
    with rasterio.open(path) as src:
        vals = np.array([v[0] for v in src.sample(zip(x, y, strict=False))], dtype=float)
        if src.nodata is not None:
            vals[vals == src.nodata] = np.nan
    vals[vals < -1e4] = np.nan
    return vals


COUNTIES_URL = "https://www2.census.gov/geo/tiger/GENZ2023/shp/cb_2023_us_county_500k.zip"


def counties_zip(raw_dir: Path) -> Path:
    """US Census 2023 cartographic county boundaries (1:500k), downloaded once."""
    dest = raw_dir / "census" / "cb_2023_us_county_500k.zip"
    if not dest.exists():
        dest.parent.mkdir(parents=True, exist_ok=True)
        r = requests.get(COUNTIES_URL, timeout=300)
        r.raise_for_status()
        dest.write_bytes(r.content)
    return dest
