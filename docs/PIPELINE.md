# The pipeline, stage by stage

Each stage: input, output, how it is typically done, the best current method, what is new in the field, what is next, and **what this repo actually ran**.


## S0. Curate a glycan library
- **What this repo ran:** yes (real public data)
- **Input:** Names or accession numbers of glycans (GlyTouCan, PDB chemical components, PubChem)
- **Output:** One table: structure (SMILES with stereochemistry), name, source, licence, size, charge, rotatable bonds; duplicates removed by InChIKey
- **Typically done:** Hand-draw or download a few dozen sugars; protonation and anomer handled by a vendor tool
- **Best current practice (builder's survey from memory; the methods named were mostly NOT READ, see LITERATURE):** Pull structures from registries through documented APIs (GlyTouCan accessions via GlyGen, PDB chemical-component dictionary, PubChem), deduplicate by InChIKey, tier by provenance, and record licence per row. Glycan-specific: keep the reducing-end anomer explicit and keep every structure's source ID so it can be traced back
- **New since the classic recipe:** Registries hold many defined glycan structures (no count was verified in this build); the GlyGen scan here found that many had no SMILES, so a curator must say what was dropped (scripts/fetch_data.py logs 'scanned N, M had a SMILES')
- **Future use:** Add glycan-array-derived binders (Consortium for Functional Glycomics data) once their terms are checked; add non-human glycans (pathogen surface glycans)


## S1. Define the target and the site
- **What this repo ran:** yes (structure from PDB, site by homology transfer + charge cluster)
- **Input:** A protein structure (experimental or predicted) and a question: where might a glycan bind?
- **Output:** A receptor model and a search box (centre + size) per candidate site
- **Typically done:** Take the crystal structure with a bound ligand, centre the box on it
- **Best current practice (builder's survey from memory; the methods named were mostly NOT READ, see LITERATURE):** Use every line of evidence: a bound ligand in a homologue (here dengue E with a glucoside, 1OKE, transferred by sequence alignment + C-alpha superposition), a charge cluster (Lys/Arg for sulfated glycans), conservation, and, when no ligand is known, cofolding (AlphaFold 3, Boltz) to propose sites. Check what the entry is missing (5JHM lacks residues 147-161, the loop that carries the single N-glycan)
- **New since the classic recipe:** Cofolding models can place a glycan without any template; treat their output as a hypothesis generator
- **Future use:** Ensemble of receptor conformations from MD or cryo-EM heterogeneity; low-pH (fusion-state) structure


## S2. Prepare protein and glycans
- **What this repo ran:** yes (PDBFixer + RDKit)
- **Input:** Raw PDB file; glycan SMILES
- **Output:** Protein with hydrogens at a stated pH, atom types; glycans with protonation state and an ensemble of 3D conformers
- **Typically done:** A vendor wizard (Maestro Protein Preparation Wizard + LigPrep/Epik)
- **Best current practice (builder's survey from memory; the methods named were mostly NOT READ, see LITERATURE):** Open equivalents: PDBFixer or PROPKA+Reduce for the protein, RDKit ETKDG conformers (experimental-torsion distance geometry) with MMFF relaxation for glycans. Glycan-specific: sample ring pucker (4C1/1C4/boat; iduronate and sialic acid are not locked), keep glycosidic torsions near their preferred (phi, psi) wells, ionise carboxylates and sulfates
- **New since the classic recipe:** ML protonation predictors (pKa) are replacing rule tables; not run here
- **Future use:** Constant-pH MD for the sites where protonation changes the answer


## S3. Dock
- **What this repo ran:** TOY engine only: a re-implementation of the Vina functional form; no real docking program is installed here (checked: vina, smina, gnina, qvina2 absent)
- **Input:** Prepared receptor + box; ligand conformers
- **Output:** Ranked poses with scores (kcal/mol-like units)
- **Typically done:** AutoDock Vina / smina / Glide, exhaustiveness 8, top 9 poses
- **Best current practice (builder's survey from memory; the methods named were mostly NOT READ, see LITERATURE):** Classical engines for speed (Vina 1.2, smina, gnina with CNN rescoring), glycan-aware scoring (Vina-Carb adds a glycosidic-torsion term), several seeds, receptor ensembles. Report success as 'a pose within 2 A of the crystal pose in the top N', and always include a positive control (here: re-dock the crystal glucoside)
- **New since the classic recipe:** Generative docking (DiffDock) and cofolding (AlphaFold 3, Boltz-2, Chai-1) produce poses without a box; for glycans they must be checked against torsion preferences. Builder's recollection: Chai-1 is not in LITERATURE and AlphaFold 3's glycan handling and Boltz affinity (small molecules only) were not checked here
- **Future use:** Consensus of classical + generative poses; flexible side chains; large glycans by fragment growing


## S4. Rescore (MM-GBSA)
- **What this repo ran:** PARTLY: a clearly-labelled toy MM rescoring is run on the docked glycans. The real OpenMM MM-GBSA code (protein-protein interface of 5JHM A+B) is written but its run did NOT finish within 30 minutes on 2 CPU threads, so there is no MM-GBSA number; the glycan version is documented only (no glycan force field here)
- **Input:** Poses (complex coordinates) + force field for every component
- **Output:** An estimated binding energy per pose: E(complex) - E(receptor) - E(ligand) with implicit water
- **Typically done:** Prime MM-GBSA on a handful of poses, one minimised structure each
- **Best current practice (builder's survey from memory; the methods named were mostly NOT READ, see LITERATURE):** Open: gmx_MMPBSA (GROMACS) or MMPBSA.py (Amber) over snapshots from a short MD of each pose (not one minimised structure); per-residue decomposition; internal dielectric raised for charged sites; ranking only, never absolute values
- **New since the classic recipe:** Machine-learned scoring and ML-potential rescoring of the ligand strain term (proposal; unverified)
- **Future use:** Rescoring with ML potentials for the ligand, MM for the rest (hybrid ML/MM)


## S5. Binding-pose metadynamics (stability test of the pose)
- **What this repo ran:** NO (needs MD engine + PLUMED, not installed). A pure-numpy teaching model of the method is run; PLUMED input files are generated
- **Input:** Top poses; solvated complex
- **Output:** Per pose: how far the ligand drifts from its starting pose under a gentle, growing bias, and how many starting contacts survive
- **Typically done:** Vendor BPMD (Desmond + metadynamics) on ten short runs per pose
- **Best current practice (builder's survey from memory; the methods named were mostly NOT READ, see LITERATURE):** PLUMED with GROMACS or OpenMM: collective variable = ligand heavy-atom RMSD to the starting pose after aligning on pocket C-alpha atoms; small hills; several replicas; read the score as 'stable or not', calibrated on known true and false poses
- **New since the classic recipe:** Replica-exchange with solute tempering (REST2) or Gaussian-accelerated MD as alternatives for glycans, whose slow degrees of freedom are ring and glycosidic torsions
- **Future use:** Use glycosidic torsions as extra collective variables; bias exchange across glycans


## S6. Molecular dynamics on the surviving pose
- **What this repo ran:** NOT COMPLETED: a 1 ps implicit-solvent protein-only run was attempted on CPU and did not finish in 30 minutes; production MD = future work with the exact cluster job recipe
- **Input:** Solvated complex; force fields
- **Output:** Trajectory: positions over time; analyses (RMSD, contacts, hydrogen bonds, ring puckers)
- **Typically done:** 100-300 ns, one or three replicas, GROMACS or Desmond
- **Best current practice (builder's survey from memory; the methods named were mostly NOT READ, see LITERATURE):** GROMACS/OpenMM with ff14SB or CHARMM36m protein + GLYCAM06 or CHARMM carbohydrate force field; 3+ independent replicas (a glycan's slowest motions are ring flips and glycosidic rotations), 0.15 M salt, 2-4 fs step with constraints
- **New since the classic recipe:** ML potentials for the ligand or the contact region (OpenMM 8 supports them)
- **Future use:** Constant-pH, polarisable force fields (Drude, AMOEBA) for sulfate-rich sites


## S7. Free-energy methods (relative and absolute)
- **What this repo ran:** NO for proteins. The estimators (Zwanzig, Bennett acceptance ratio) are implemented and tested on an analytically solvable system
- **Input:** Equilibrated complexes of two glycans (relative) or of one glycan (absolute)
- **Output:** Delta-delta-G (difference between two glycans) or Delta-G of binding with an uncertainty
- **Typically done:** FEP+ on a congeneric series
- **Best current practice (builder's survey from memory; the methods named were mostly NOT READ, see LITERATURE):** Relative free energy (open: OpenFE, pmx; engines GROMACS/OpenMM) where two glycans differ by one residue or one sulfate; absolute binding free energy with Boresch restraints for unrelated glycans. Always report cycle closure and an overlap check
- **New since the classic recipe:** Transformations that change stereocentres (epimers, anomers) are the hard glycan case
- **Future use:** Automated, cloud-run RBFE for glycan libraries


## S8. Quantum chemistry on the key contact
- **What this repo ran:** NO (Psi4 and xtb not installed). Input files are generated; settings documented
- **Input:** A cluster of 50-150 atoms cut from MD snapshots around one interaction (for example a CH-pi contact between a sugar face and a tyrosine)
- **Output:** Interaction energy decomposed into electrostatics, exchange, induction and dispersion
- **Typically done:** DFT (B3LYP-D3) single points
- **Best current practice (builder's survey from memory; the methods named were mostly NOT READ, see LITERATURE):** Geometry with GFN2-xTB or r2SCAN-3c; energies with a range-separated hybrid with dispersion (wB97X-D3BJ) in a triple-zeta basis with counterpoise correction, optionally SAPT to attribute the energy; DLPNO-CCSD(T) for the benchmark of a few clusters
- **New since the classic recipe:** ML potentials trained on DFT (MACE-OFF, AIMNet2; neither is in LITERATURE) are proposed as a cheaper route; the cost claim is unverified
- **Future use:** QM/MM on the binding site


## S9. Cofactor and competitor swaps
- **What this repo ran:** YES (docking-level): the best docked glycan is added to the receptor as a competitor and the library is re-docked
- **Input:** The best complex; a second binder or ion
- **Output:** How the pose and the ranking change; which interactions are shared between binders
- **Typically done:** Add a calcium ion or a co-ligand by hand and re-run docking
- **Best current practice (builder's survey from memory; the methods named were mostly NOT READ, see LITERATURE):** Systematic swaps: remove/add the metal, add a second glycan or a glycosaminoglycan fragment, re-run S3-S6 on each and compare contact maps
- **New since the classic recipe:** Cofolding with several ligands at once
- **Future use:** Competition modelled as thermodynamic linkage (binding polynomials)


## S10. Which interactions matter, and why
- **What this repo ran:** YES (contact attribution on docked poses); per-residue energy decomposition and in-silico mutation scan = documented
- **Input:** Poses or trajectories
- **Output:** A ranked list of residues and atom pairs, each with a mechanism (hydrogen bond, CH-pi, salt bridge, water bridge)
- **Typically done:** Eyeball the pose in a viewer
- **Best current practice (builder's survey from memory; the methods named were mostly NOT READ, see LITERATURE):** Per-residue MM-GBSA decomposition, contact persistence over MD, in-silico alanine scan (mutate, re-score; then validate by experiment), QM decomposition for the top contacts
- **New since the classic recipe:** Attribution with ML models (gradient-based) is emerging; treat as a hypothesis generator
- **Future use:** Closing the loop with experimental mutant data


## S11. Controls, uncertainty and validation
- **What this repo ran:** YES: positive control (re-dock the crystal glucoside), seed repeatability, size-bias check, mirror-image glycans as negative controls
- **Input:** All of the above
- **Output:** Error bars, success rates, and a statement of what the numbers cannot tell you
- **Typically done:** Report the best-scoring pose
- **Best current practice (builder's survey from memory; the methods named were mostly NOT READ, see LITERATURE):** Multiple seeds, bootstrap intervals, decoys, enantiomer controls, size-normalised ranks, and a pre-registered pass/fail rule
- **New since the classic recipe:** Calibration against glycan-array binding data
- **Future use:** Prospective experimental testing


## S12. Hand-off to experiments and to design
- **What this repo ran:** documented
- **Input:** Ranked glycans and residues
- **Output:** An assay plan (SPR/BLI binding, ITC, glycan array, STD-NMR) and design hypotheses for a synthetic binder
- **Typically done:** Order the top five
- **Best current practice (builder's survey from memory; the methods named were mostly NOT READ, see LITERATURE):** Pick a diverse short list, include negative controls, and say in advance what result would falsify the model
- **New since the classic recipe:** Protein design models can propose binder scaffolds around a bound glycan
- **Future use:** Engineer synthetic recognition proteins; test in cells
