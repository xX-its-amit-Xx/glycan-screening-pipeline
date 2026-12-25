"""Cookbook 7: generate the input files for the stages this repo documents but does not run here (GROMACS, PLUMED, gmx_MMPBSA, Psi4, xtb, Slurm).
python cookbook/07_write_the_job_files.py [outdir]"""
import sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from glycanpipe import jobs
out = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "jobs"
print("wrote", jobs.write_all(out), "to", out)
print((out / "plumed_bpmd.dat").read_text())
