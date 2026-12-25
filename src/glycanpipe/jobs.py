"""Writes ready-to-run input files for the stages this repo documents but does not run on a laptop-class CPU box:
GROMACS .mdp files, PLUMED binding-pose-metadynamics input, gmx_MMPBSA input, Psi4 and xtb inputs, a generic Slurm script.
The values are the recommended defaults in docs/SETTINGS.md. Nothing here has been executed by this repo (see HELD-BACK/STATE)."""
from pathlib import Path

MDP_COMMON = """integrator = md
dt = {dt}
nsteps = {nsteps}
nstxout-compressed = 5000
nstenergy = 5000
cutoff-scheme = Verlet
coulombtype = PME
rcoulomb = 1.0
rvdw = 1.0
constraints = h-bonds
constraint-algorithm = lincs
tcoupl = V-rescale
tc-grps = Protein_Glycan Water_and_ions
tau-t = 1.0 1.0
ref-t = {T} {T}
"""
NPT = "pcoupl = C-rescale\npcoupltype = isotropic\ntau-p = 2.0\nref-p = 1.0\ncompressibility = 4.5e-5\n"

PLUMED_BPMD = """# Binding-pose metadynamics (open-source version): bias the ligand heavy-atom RMSD to the starting pose.
# Set POCKET (C-alpha atoms within ~8 A of the ligand) and LIG (ligand heavy atoms) from your index file.
# Hill height/width/stride/biasfactor: docs/SETTINGS.md section S5. Run >= {replicas} replicas with different seeds.
WHOLEMOLECULES ENTITY0=LIG
FIT_TO_TEMPLATE STRIDE=1 REFERENCE=pose_ref.pdb TYPE=OPTIMAL
rmsd: RMSD REFERENCE=pose_ref.pdb TYPE=OPTIMAL
METAD ARG=rmsd PACE={pace} HEIGHT={height} SIGMA={sigma} BIASFACTOR={bf} TEMP=300 FILE=HILLS LABEL=metad
UPPER_WALLS ARG=rmsd AT=1.0 KAPPA=2000.0 LABEL=wall   # nm; keeps the ligand from leaving the box
PRINT ARG=rmsd,metad.bias STRIDE=500 FILE=COLVAR
"""
MMPBSA = """&general
  sys_name="glycan-pose", startframe=1, endframe=500, interval=2, verbose=2,
/
&gb
  igb=8, saltcon=0.150, intdiel=1.0,
/
&decomp
  idecomp=2, dec_verbose=3,
/
"""
PSI4 = """memory 8 GB
molecule cluster {{
  0 {charge}
  # paste the cluster geometry here (Angstrom); cut residues within 4 A of the glycan, cap with hydrogens
}}
set basis def2-tzvp
set scf_type df
set freeze_core true
energy('wb97x-d3bj', bsse_type='cp')   # counterpoise-corrected interaction energy; split into fragments with -- lines
# energy('sapt0')                        # decomposition: electrostatics / exchange / induction / dispersion
"""
SLURM = """#!/bin/bash
#SBATCH --job-name={name}
#SBATCH --partition=<your-gpu-partition>
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --time={time}
#SBATCH --array=0-{last}%{cap}
# Respect your cluster's fair-use policy: cap array concurrency, request only what you need, cancel what you do not.
module load gromacs   # or: conda activate openmm
gmx mdrun -deffnm md_${{SLURM_ARRAY_TASK_ID}} -ntomp $SLURM_CPUS_PER_TASK -nb gpu -pme gpu -bonded gpu
"""


def write_all(outdir, replicas=10):
    out = Path(outdir); out.mkdir(parents=True, exist_ok=True)
    files = {
        "em.mdp": "integrator = steep\nnsteps = 5000\nemtol = 500\ncutoff-scheme = Verlet\ncoulombtype = PME\nrcoulomb = 1.0\nrvdw = 1.0\n",
        "nvt.mdp": MDP_COMMON.format(dt=0.002, nsteps=50000, T=300) + "gen-vel = yes\ngen-temp = 300\ndefine = -DPOSRES\n",
        "npt.mdp": MDP_COMMON.format(dt=0.002, nsteps=500000, T=300) + NPT + "define = -DPOSRES\n",
        "md.mdp": MDP_COMMON.format(dt=0.002, nsteps=50000000, T=300) + NPT,   # 100 ns at 2 fs
        "plumed_bpmd.dat": PLUMED_BPMD.format(replicas=replicas, pace=500, height=0.12, sigma=0.03, bf=8),
        "mmpbsa.in": MMPBSA,
        "psi4_cluster.in": PSI4.format(charge=0),
        "xtb_geometry.sh": "xtb cluster.xyz --gfn 2 --alpb water --opt tight --chrg 0\n",
        "slurm_md_array.sh": SLURM.format(name="glycan-md", time="24:00:00", last=replicas - 1, cap=3),
    }
    for k, v in files.items():
        (out / k).write_text(v, encoding="utf8", newline="\n")
    return sorted(files)
