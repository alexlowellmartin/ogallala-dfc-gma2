"""Texas Water Development Board (TWDB) Groundwater Database loaders.

Source page: https://www.twdb.texas.gov/groundwater/data/data-well-reports.asp

Two bulk files are used:

* ``WaterLevelsDownloads.csv`` -- one row per water-level measurement. This file is
  written WITHOUT quoting, yet ``GWAquiferCode``, ``Remarks`` and ``Comments`` can contain
  commas and stray double quotes (inch marks). A standard CSV reader mis-splits these rows,
  so :func:`parse_water_level_line` anchors on the ``STATUS`` field, whose values come
  from a closed code set.
* ``WellDataDownloads.csv`` -- one row per well, properly quoted. Read with pandas.
"""

from __future__ import annotations

import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
import requests

BASE_URL = "https://www.twdb.texas.gov/groundwater/data/"
FILES = ("WaterLevelsDownloads.csv", "WellDataDownloads.csv")

# Allowed values documented in WaterLevelsDownload_DataDictionary.xlsx, plus
# "Non-Publishable", which is what the file actually contains (the dictionary says
# "Not Publishable"; checked 2026-11).
STATUS_CODES = {"Publishable", "Questionable", "Not Publishable", "Non-Publishable",
                "No Measurement"}

# Header order as found in the file (checked 2026-11). Index positions:
#   0 StateWellNumber 1 WaterLevelObs 2 County 3 GCD 4 Latitude 5 Longitude 6 WellDepth
#   7 Aquifer 8 GWAquiferCode(*) 9 STATUS 10 Month 11 Day 12 Year 13 MeasurementDate
#   14 MeasurementTime 15 WaterLevel 16 WaterElevation 17 MeasurementNumber
#   18 MeasuringAgency 19 MethodOfMeasurement 20.. Remarks/Comments/Copy of Remarks(*)
# (*) may contain unquoted commas.
N_HEAD = 8
N_AFTER_STATUS = 10

WL_COLUMNS = [
    "StateWellNumber", "WaterLevelObs", "County", "GCD", "Latitude", "Longitude",
    "WellDepth", "Aquifer", "GWAquiferCode", "STATUS", "MeasurementMonth",
    "MeasurementDay", "MeasurementYear", "MeasurementDate", "MeasurementTime",
    "WaterLevel", "WaterElevation", "MeasurementNumber", "MeasuringAgency",
    "MethodOfMeasurement", "RemarksAndComments",
]

# Never carried into processed outputs (personal names in a public repo).
PRIVATE_WELL_COLUMNS = ("OwnerName", "Driller", "OwnerWellNumber")


def download(raw_dir: Path, force: bool = False, timeout: int = 1800) -> dict[str, str]:
    """Fetch the bulk files into ``raw_dir``; return ``{filename: sha256}``.

    TWDB regenerates these files monthly, so hashes are recorded, not enforced.
    """
    raw_dir.mkdir(parents=True, exist_ok=True)
    hashes = {}
    for name in FILES:
        dest = raw_dir / name
        if force or not dest.exists():
            with requests.get(BASE_URL + name, stream=True, timeout=timeout) as r:
                r.raise_for_status()
                tmp = dest.with_suffix(".part")
                with open(tmp, "wb") as f:
                    f.writelines(r.iter_content(1 << 20))
                tmp.replace(dest)
        hashes[name] = sha256(dest)
    return hashes


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_water_level_line(line: str) -> list[str] | None:
    """Split one unquoted water-level row into the 21 columns of ``WL_COLUMNS``.

    Returns ``None`` if no STATUS anchor is found (row is reported as malformed).
    """
    parts = line.rstrip("\r\n").split(",")
    # STATUS sits at index >= 9; search from there for the first status code that is
    # followed by an integer-or-blank month field.
    for i in range(N_HEAD + 1, len(parts) - N_AFTER_STATUS + 1):
        if parts[i] in STATUS_CODES and (parts[i + 1] == "" or parts[i + 1].isdigit()):
            head = parts[:N_HEAD]
            aquifer_code = ",".join(parts[N_HEAD:i]).strip()
            mid = parts[i : i + 1 + N_AFTER_STATUS]
            tail = ",".join(parts[i + 1 + N_AFTER_STATUS :]).strip()
            return head + [aquifer_code] + mid + [tail]
    return None


def read_water_levels(
    path: Path, aquifer_filter: str | None = None
) -> tuple[pd.DataFrame, int]:
    """Read the water-level file. Returns (frame, n_malformed_rows).

    ``aquifer_filter``: optional substring matched against the ``Aquifer`` field
    (case-insensitive) before full parsing, to save memory.
    """
    rows, bad = [], 0
    filt = aquifer_filter.lower() if aquifer_filter else None
    with open(path, encoding="utf-8", errors="replace") as f:
        header = next(f).rstrip("\r\n").split(",")
        if header[:N_HEAD] != WL_COLUMNS[:N_HEAD]:
            raise ValueError(f"Unexpected header in {path}: {header[:N_HEAD]}")
        for line in f:
            if filt and filt not in line.lower():
                continue
            rec = parse_water_level_line(line)
            if rec is None:
                bad += 1
                continue
            if filt and filt not in rec[7].lower():
                continue
            rows.append(rec)
    df = pd.DataFrame(rows, columns=WL_COLUMNS)
    return _coerce_water_levels(df), bad


def _coerce_water_levels(df: pd.DataFrame) -> pd.DataFrame:
    num = ["Latitude", "Longitude", "WellDepth", "WaterLevel", "WaterElevation",
           "MeasurementMonth", "MeasurementDay", "MeasurementYear", "MeasurementNumber"]
    for c in num:
        df[c] = pd.to_numeric(df[c].replace("", np.nan), errors="coerce")
    df["MeasurementDate"] = pd.to_datetime(df["MeasurementDate"], errors="coerce")
    for c in df.columns.difference(num + ["MeasurementDate"]):
        df[c] = df[c].str.strip()
    return df


def read_wells(path: Path, tail_cols: tuple[str, ...] = ()) -> tuple[pd.DataFrame, int]:
    """Read the well file, dropping personal-name columns. Returns (frame, n_irregular).

    The file is quoted, but some free-text fields contain unescaped double quotes
    (e.g. ``"Owner's "old field" well..."``), which shifts the fields that follow. Fields
    before ``Remarks`` are unaffected, so rows are truncated at ``Remarks`` and the numeric
    fields are validated. ``tail_cols`` names fields after ``Remarks`` to keep as well; they
    are filled only for rows with the expected field count and left empty otherwise.
    """
    import csv

    with open(path, newline="", encoding="utf-8", errors="replace") as f:
        reader = csv.reader(f)
        header = next(reader)
        keep = header.index("Remarks")
        tail = [header.index(c) for c in tail_cols]
        rows, irregular = [], 0
        for row in reader:
            regular = len(row) == len(header)
            irregular += not regular
            rows.append(row[:keep] + [row[i] if regular else "" for i in tail])
    df = pd.DataFrame(rows, columns=header[:keep] + list(tail_cols))
    df = df.drop(columns=[c for c in PRIVATE_WELL_COLUMNS if c in df.columns])
    for c in ["Latitude", "Longitude", "WellDepth", "LandSurfaceElevation"]:
        df[c] = pd.to_numeric(df[c].replace("", np.nan), errors="coerce")
    return df, irregular
