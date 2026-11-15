"""Run configuration (YAML) and standard output paths."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[2]


@dataclass
class Paths:
    raw: Path
    cache: Path
    processed: Path
    results: Path
    figures: Path
    models: Path
    web: Path


def load(path: str | Path) -> dict:
    with open(path, encoding="utf-8") as f:
        cfg = yaml.safe_load(f)
    cfg["_path"] = str(path)
    return cfg


def paths(cfg: dict) -> Paths:
    name = cfg["name"]
    p = Paths(
        raw=ROOT / "data" / "raw",
        cache=ROOT / "data" / "cache",
        processed=ROOT / "data" / "processed" / name,
        results=ROOT / "results" / name,
        figures=ROOT / "results" / name / "figures",
        models=ROOT / "models" / name,
        web=ROOT / "docs" / "data" / name,
    )
    for d in vars(p).values():
        d.mkdir(parents=True, exist_ok=True)
    return p
