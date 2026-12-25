# Methods (what the code does, with the settings actually used)

**Library.** `scripts/fetch_data.py`: 22 PDB chemical components (RCSB data API), 28 PubChem names (23 resolved), GlyGen human N-/O-linked searches (3-6 and 7-11 residues; scan up to 150 ranked records per query, keep those with an isomeric SMILES), deduplicated by InChIKey. Size/charge columns by RDKit.

**Structures.** 5JHM chain A (Zika E) and 1OKE chain A (dengue E + BOG). PDBFixer: remove heterogens and waters, rebuild missing atoms, add hydrogens at pH 7.4; missing loops are not modelled.

**Site transfer.** BLOSUM62 global alignment (gap open -10, extend -0.5), C-alpha superposition over aligned pairs after dropping pairs > 4 A, mapping the crystal BOG centroid into Zika E. A second site is the centroid of the densest group of Lys NZ / Arg CZ atoms within 14 A of each other.

**Ligand prep.** Carboxylic and sulfate acids deprotonated (pH > 4); ETKDG v3 conformers (60; 150 for the control) with 0.5 A pruning, MMFF relaxation.

**Toy docking.** Vina functional form (gauss1, gauss2, repulsion, hydrophobic, hydrogen bond; cutoff 8 A; weights -0.0356, -0.00516, 0.840, -0.0351, -0.587; division by 1 + 0.0585 x rotatable bonds) on pre-computed affinity maps (22 A cube, 0.5 A spacing, trilinear interpolation); rigid conformers; 64 random starts (160 for the control) of L-BFGS-B over 6 rigid-body degrees of freedom; poses clustered at 2 A; best pose per glycan reported. **The six weights were first typed from memory, then checked against Table 1 of the Vina paper (read in full, 2026-12-25): all match. The implementation is nevertheless not validated against the program and differs from it (rotor count from RDKit, simplified atom typing, rigid conformers, random-restart L-BFGS search, no intramolecular term).** `dock.py` always runs this toy docker and never calls a real engine; every output carries the engine label.

**Toy rescoring.** Coulomb with distance-dependent dielectric (4r) + 12-6 Lennard-Jones between Amber ff14SB protein atoms (parameters from OpenMM) and glycan heavy atoms (Gasteiger charges with hydrogens folded in; generic LJ); no solvation.

**MM-GBSA (interface): code written, run NOT completed.** OpenMM, amber14 protein + GBn2 implicit solvent (no salt screening), CPU, 2 threads: E(complex) - E(A) - E(B) on the same snapshots (minimised structure (150 iterations) + 1 frame from a 1 ps Langevin run, 2 fs, 300 K). No entropy.

**Controls.** Positive control (BOG into 1OKE, RMSD with symmetry; crystal-pose atoms are mapped to the ligand's atom order before scoring; run also with the box displaced 4 A, because a box centred on the crystal ligand gives the location away; n = 1). Mirror-image control: every chiral glycan of at most 36 heavy atoms, 3 docking seeds for each of natural and mirror structure, bootstrap 95% CI of the mean difference over glycans, paired Wilcoxon test, and a natural-versus-natural reference difference (seed 0 minus mean of seeds 101, 102). Seed repeatability: 20 glycans, 5 seeds, mean pairwise Spearman with a bootstrap CI over glycans. Size bias: Spearman of score vs heavy atoms with a 2000-resample bootstrap CI (resampling glycans). Competitor swap: best small glycan's pose added to the receptor, grids rebuilt, library re-docked.

**Statistics.** Spearman rank correlations with bootstrap percentile intervals over glycans. The two sites are docked with the same 44 glycans, so their correlations are not independent, and no p-value is corrected for multiple testing. The main screen uses one docking seed; its seed noise is quantified in `results/seed_repeat.json`, so score differences below that noise are not rankings.
