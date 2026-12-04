"""Paths for generated analysis tables."""
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

def output_dir(name):
    path = Path(os.environ.get("MAKISE_RESULTS", ROOT / "results")).resolve() / name
    path.mkdir(parents=True, exist_ok=True)
    return path
