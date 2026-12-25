# glycan-screening-pipeline

**An open, end-to-end reference for screening sugars (glycans) against a protein: what to run, in what order, with which settings, and how far to trust each answer.**

> Built from public data only. A public reimplementation of a *kind* of workflow. Not affiliated with or endorsed by any employer or research group; no proprietary data or code is included. Published work is cited for its methods; nothing unpublished is described.

## Why this exists (the purpose, in plain words)
Our bodies make proteins that read the sugar chains on the surface of germs, and use them as a barcode to flag invaders: part of the first line of defence. If we understand exactly *how* an existing protein of this kind works, we can later engineer synthetic versions of it: to strengthen that first line of defence, or to give to people with weak immune systems so they are less exposed to disease, in the spirit of a preventative.

This repository is the "understand how it works" half, written as a teaching pipeline anyone can follow. To keep it general we do **not** use a sugar-reading immune protein as the demo. We use the outer coat protein of the **Zika virus** (envelope protein E, a public structure), to show that the pipeline is about the method, not one target.


> **Note on the library shipped here (45 glycans, not 76).** 31 glycans taken from GlyGen could not have their licence verified, so their structures, names, docking poses and per-glycan scores are **not** in this repository (not in the library, the result tables, the figures or the dashboard); only their accession numbers are (`data/glygen_accessions.txt`), and `scripts/fetch_data.py` can re-create them on your machine. **Every number published here was computed on the 45 shipped glycans only**: 44 of them were docked (the 45th has more than 60 heavy atoms, the size limit of the toy docker).

## Words used on this page
- **Glycan**: a sugar or chain of sugars. **Lectin**: a protein that reads sugar patterns; our immune system uses them as a barcode reader for germs. **Lys/Arg patch**: a surface area rich in the positively charged amino acids lysine and arginine, which attracts negatively charged (sulfated) sugars.
- **Docking**: trying many positions of a sugar in a pocket and scoring each. **Pose**: one such position. **RMSD** (root-mean-square deviation): the average distance in angstroms (1 A = 0.1 nm) between two copies of the same molecule; under 2 A from the crystal pose counts as a correct pose.
- **Hinge pocket**: a small pocket at the hinge between two domains of the dengue virus E protein where a crystal structure shows a sugar-like molecule bound; we transfer it to Zika E. **Competitor swap**: pre-place one glycan in the pocket and re-dock the others to see how the ranking changes.
- **MM-GBSA** (molecular mechanics with a generalised-Born solvent estimate): re-scores a pose with a physics-style energy. **BPMD** (binding-pose metadynamics): pushes the ligand away with a growing bias; stable poses resist. **MD**: molecular dynamics, a movie of atoms obeying Newton's laws. **FEP** (free-energy perturbation) and **DFT** (density functional theory): costlier and more exact energy methods. **PLUMED**: the add-on program that applies the metadynamics bias.
- **SMILES**: a one-line text spelling of a molecule. **InChIKey**: a fixed-length fingerprint of a molecule used to detect duplicates. **Spearman correlation**: how well two rankings agree (+1 same order, 0 unrelated, -1 reversed). **Slurm**: the job scheduler of a computing cluster. **Metadynamics**: see BPMD. **Bootstrap CI**: a 95% range obtained by re-sampling the glycans many times.

## What you will see in 30 seconds
`python cookbook/02_positive_control_redock.py` prints the re-docking control (one ligand into a protein it was crystallised in): the top-ranked toy pose, its distance from the crystal pose, and the two crystal-pose scores. `python cookbook/01_inspect_the_library.py` lists the 45 glycans, their sources and licences. Numbers are in [docs/FINDINGS.md](docs/FINDINGS.md).

## The 60-second version
1. **Curate a library** of public glycans (45 shipped: PDB chemical components and PubChem; a further 31 from GlyGen/GlyTouCan are withheld), deduplicated, with provenance and licence per row.
2. **Prepare** protein and sugars (hydrogens, charge at pH 7.4, 3D shapes).
3. **Dock**: try thousands of placements of each sugar in a pocket and score them.
4. **Re-score** the best poses with a second, physics-based method (MM-GBSA).
5. **Test pose stability** with binding-pose metadynamics.
6. **Molecular dynamics** on the survivors; then **free-energy** and **quantum** checks on the key contact; **swap in a competitor or ion** to see what changes; ask **which interactions matter and why**.
7. **Hand off to an experiment**, with negative controls.

**The main deliverable is the settings table, but read it as an annotated starting list, not verified guidance: 58 of its 60 rows are unverified (the other 2 are abstract-only), and no row was read in full text from its paper except the Vina weights** ([docs/SETTINGS.md](docs/SETTINGS.md), [settings/recommended_settings.csv](settings/recommended_settings.csv)): for every stage, the recommended open-source default, the commercial equivalent (named only), when to change it, why (the mechanism), and how far to trust the row.

## What was actually run, and what was not (read this first)
| Stage | Status here |
|---|---|
| Library curation | **Run**, real public data |
| Protein/ligand prep | **Run** (PDBFixer, RDKit) |
| Docking | **TOY engine only.** No Vina, smina or gnina is installed here and installing was not allowed. We re-implemented the *functional form* of the Vina score; its six weights were typed from memory and then checked against Table 1 of the Vina paper (all match), but the program itself differs (simplified atom types, rigid conformers, random-restart search; see the `scoring.py` docstring). **`dock.py` always runs this toy docker; it never calls Vina, smina or gnina even if installed** (it only lists installed ones as `installed_but_not_called`). Every result file and figure carries the engine label |
| Positive control | **Run** as a sanity check on ONE ligand and ONE protein (re-docking a crystal glucoside into dengue E). Not a validation |
| MM-GBSA | OpenMM interface code written but **its run did not finish** (30 min, 2 CPU threads): no MM-GBSA number. A clearly labelled **toy** charge-aware rescoring is run for glycans (no glycan force field is available here) |
| Binding-pose metadynamics | **Not run** (needs PLUMED + an MD engine). A 1-D teaching model is run; PLUMED input is generated |
| MD | **Not completed** (a 1 ps implicit-solvent attempt did not finish in 30 min on 2 CPU threads). Production recipe is in [docs/FUTURE_WORK.md](docs/FUTURE_WORK.md) |
| Free energy (FEP), DFT | **Not run.** The estimator (BAR) is implemented and tested on a system with a known answer; Psi4/xtb inputs are generated |
| Competitor swap, controls | **Run** at toy-docking level (competitor swap, mirror-image negative control, seed repeatability, size bias), each with its sample size and a confidence interval where one was computed |

## Headline findings (numbers in `results/`, all from this build)
See [docs/FINDINGS.md](docs/FINDINGS.md). In one line (all with the TOY engine, 44 docked glycans): the toy engine places a crystal glucoside 1.72 A from the crystal pose when the search box is centred on it and 2.59 A when the box is displaced 4 A (one ligand: a sanity check, not a validation); a Vina-style score has no charge term and is confounded by ligand size in a site-dependent way (Spearman with size +0.70 at one site, +0.21 with a CI including 0 at the other); the mirror-image control is **inconclusive** (mean difference -0.06, 95% CI -0.23 to +0.09, 37 glycans; its natural-vs-natural reference is not variance-matched, so it shows no detectable difference at this noise level and nothing about whether the score perceives handedness); seed-to-seed noise (mean score range 0.85) is larger than the gaps between the top-ranked glycans, so named top picks are not distinguishable from their neighbours; the charged groups hold 1 to 9 glycans each (29 of 44 are neutral), so anything by charge is single-digit n; and we did **not** show that any sugar binds Zika E (the experimental literature itself disagrees). No molecular-dynamics, MM-GBSA, free-energy or quantum number was produced.

## Run it
```
pip install -r requirements.txt          # numpy scipy pandas matplotlib rdkit biopython openmm pdbfixer requests pytest
make all                                  # data -> docs -> tests -> screen -> rescore -> controls -> md -> analyze -> dashboard
python cookbook/01_inspect_the_library.py # and 02..07
```
Set `GLYCAN_SCRATCH` to a big-disk folder to keep downloads and grids out of the repo. CPU only; at most 4 worker processes. Total about 30-40 min on a 32-core desktop.

## Cookbook (real worked examples)
1. `cookbook/01_inspect_the_library.py`: what is in the library, and its limits.
2. `cookbook/02_positive_control_redock.py`: make the engine re-find a known pose before trusting it.
3. `cookbook/03_dock_your_own_glycan.py`: dock any SMILES with settings you choose.
4. `cookbook/04_charge_blind_vs_charge_aware.py`: why rescoring is a separate stage.
5. `cookbook/05_metadynamics_in_one_dimension.py`: feel hill height and bias factor.
6. `cookbook/06_free_energy_estimators.py`: why BAR and not the simple formula.
7. `cookbook/07_write_the_job_files.py`: GROMACS, PLUMED, gmx_MMPBSA, Psi4, xtb and Slurm inputs with the recommended defaults.

## Layout
`src/glycanpipe/` code; `scripts/` pipeline steps (skip-if-done); `tests/` 17 tests; `docs/` PIPELINE, SETTINGS, LITERATURE, METHODS, FINDINGS, FUTURE_WORK; `data/` curated library + provenance; `results/` tables and figures; `dashboard/` browsable site (`python dashboard/build.py` -> `index.html`, crawler prints `unresolved=0 unreachable=0 dead_end=0`); `DATA.md`, `HELD-BACK.md`.

## Citations and licence
Sources and how each was read: [docs/LITERATURE.md](docs/LITERATURE.md) (**exactly one paper, the Vina scoring-function paper, was read in full text; most other entries are abstract-read or pointers**). Code: MIT. Data: per source, see [DATA.md](DATA.md).
