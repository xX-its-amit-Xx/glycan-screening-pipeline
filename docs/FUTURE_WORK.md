# Future work: the exact recipes for the stages not run here

Generate the input files with `python cookbook/07_write_the_job_files.py` (writes `jobs/`). Nothing below has been executed by this repo.

## A. Glycan-ready system building (needed for B-E)
1. Install AmberTools (tleap, antechamber) or CHARMM-GUI's glycan modeller; choose GLYCAM06j-1 + ff14SB + TIP3P, or CHARMM36m + CHARMM carbohydrate. Keep one family.
2. For each surviving pose: `tleap` builds the solvated system (1.0-1.2 nm padding, 0.15 M NaCl). Keep the ring conformation of the docked pose.
3. Convert to GROMACS (`acpype`/`parmed`) or run directly in OpenMM.

## B. MM-GBSA on snapshots
`gmx mdrun` 5 x 5 ns per pose -> `gmx_MMPBSA -i mmpbsa.in` (GBn2, salt 0.15 M, internal dielectric 1; try 2-4 for sulfated sites; per-residue decomposition). Rank only. Cost: minutes per pose after the MD.

## C. Binding-pose metadynamics (open version)
`plumed_bpmd.dat` biases the ligand RMSD (hill 0.12 kJ/mol, width 0.03 nm, pace 500 steps = 1 ps, bias factor 8; calibrate!). 10 replicas x 10 ns per pose, different seeds. Compare each pose with a known-true and a known-false pose in the same system; there is no universal cutoff.

## D. Production MD
`em.mdp` -> `nvt.mdp` -> `npt.mdp` -> `md.mdp` (100 ns each). 3+ replicas per pose. Analyse ligand RMSD, contact persistence, hydrogen-bond lifetimes, ring puckers (Cremer-Pople) and (phi, psi) maps.

## E. Free energy
Relative (OpenFE or pmx): 12-24 lambda windows, 5 ns each, replica exchange on the perturbed region; MBAR; report bootstrap error and cycle closure. Absolute: Boresch restraints, 20-40 windows.

## F. Quantum
`xtb_geometry.sh` (GFN2-xTB, ALPB water) on 50-150-atom clusters from 20-50 MD frames, then `psi4_cluster.in` (wB97X-D3BJ/def2-TZVP with counterpoise; SAPT0 for decomposition).

## G. Cluster use
`slurm_md_array.sh` is a template. Use your site's public GPU partition, cap array concurrency, request only what you need, and cancel jobs you no longer need. Respect fair-use rules.

## H. Scientific next steps
- Rerun docking with real Vina/smina/gnina and Vina-Carb; compare with this toy engine on the same box.
- Add glycan-array-derived binders and pathogen glycans to the library once licences are checked.
- Model the missing 147-161 loop and its N-glycan (cofolding), then dock again.
- Dock the same library to dengue, West Nile and yellow-fever E for a pan-flavivirus signature.
- Replace the toy rescoring with real MM-GBSA on glycan-parameterised complexes.
- Experiments: SPR/BLI with the short list and negative controls (docs/PIPELINE.md, S12).
