"""ALREADY APPLIED to the shipped library (2026-12-25; the library has 45 rows, none GlyGen-derived), so this is a no-op unless you rebuild the 76-row library with fetch_data.py.
Drop library rows whose licence is not verified (GlyGen/GlyTouCan-derived), keeping their accessions so the fetch script can rebuild them.
python scripts/strip_unverified.py"""
import sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
import pandas as pd
f = ROOT / "data" / "glycan_library.csv"
d = pd.read_csv(f)
mask = d.licence.str.contains("to be confirmed")
(ROOT / "data" / "glygen_accessions.txt").write_text("\n".join(d[mask].source_id) + "\n")
d[~mask].to_csv(f, index=False)
print(f"removed {int(mask.sum())} rows; kept {int((~mask).sum())}; accessions saved")
