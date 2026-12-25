"""Where things live. Big or downloaded files go to a scratch folder (env GLYCAN_SCRATCH), never into the repo."""
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
RESULTS = ROOT / "results"
SCRATCH = Path(os.environ.get("GLYCAN_SCRATCH", ROOT / "scratch"))
RAW = SCRATCH / "raw"
for _p in (RAW, RESULTS / "figures"):
    _p.mkdir(parents=True, exist_ok=True)
