"""Cookbook 1: what is in the curated public glycan library, and what are its limits?
python cookbook/01_inspect_the_library.py"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import pandas as pd
from glycanpipe.paths import DATA
d = pd.read_csv(DATA / "glycan_library.csv")
print(f"{len(d)} unique glycans (deduplicated by InChIKey)")
print(d.groupby("tier").agg(n=("lib_id", "size"), heavy_median=("heavy", "median"), rot_median=("n_rot", "median")).to_string())
print("\nanionic (net charge < 0):", (d.charge < 0).sum(), "of", len(d), "- but SMILES from sources are neutral acids; the prep stage ionises them at pH 7.4")
print("\nlargest 3:\n", d.nlargest(3, "heavy")[["lib_id", "heavy", "n_rot"]].to_string(index=False))
print("\nLimits: only", (d.heavy <= 60).sum(), "glycans fit the toy docker's size window (<= 60 heavy atoms). Registry glycans without a SMILES were dropped:")
print(pd.read_csv(DATA / "sources_checked.tsv", sep="\t").query("place == 'GlyGen API'")[["query", "result"]].to_string(index=False))
