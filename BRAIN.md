# BRAIN: glycan-screening-pipeline (durable why and how)

## What this is, in three lines
A public, open-source reference pipeline for screening glycans against a protein: library curation -> prep -> docking -> rescoring (MM-GBSA) -> pose stability (binding-pose metadynamics) -> MD -> free energy / quantum checks -> competitor swaps -> "which interactions matter". Target: Zika virus envelope protein E (5JHM), a deliberate NON-lectin example.
Purpose: understand how existing sugar-reading immune proteins work so synthetic versions can later be engineered to strengthen first-line defence or protect immunocompromised people.
Main deliverable: recommended SETTINGS per stage with open and commercial equivalents, each traced to a source with a read tag.

## Map
```mermaid
flowchart LR
  A[public registries: PDB CCD, PubChem, GlyGen] --> B[library CSV, 45 shipped glycans (31 GlyGen rows withheld, licence unverified)]
  C[5JHM Zika E] --> D[sites: hinge-pocket by homology, Lys/Arg cluster]
  E[1OKE dengue E + BOG] --> D
  E --> P[positive control re-dock]
  B --> F[toy dock, Vina-form]
  D --> F
  F --> G[toy charge-aware rescoring]
  F --> H[controls: mirror, seed, size, competitor]
  C --> M[OpenMM: interface MM-GBSA + short MD]
  F & G & H & M --> R[results/ -> dashboard]
  S[knowledge_*.py registries] --> T[docs/SETTINGS.md, PIPELINE.md, LITERATURE.md]
```

## Decisions (dated; what was rejected and why)
- 2026-12-24 Target = Zika E (5JHM), not a lectin: the request was for a non-lectin protein such as Zika. Rejected: dengue E as the target (kept as the positive control, since it has a crystal glucoside).
- 2026-12-24 No docking program installed and installs are forbidden: wrote a toy engine in the Vina functional form and `dock.engine_report()` always says toy (dock.py never calls a real engine, revised 2026-12-25). Rejected: pretending toy numbers are Vina numbers; skipping the stage.
- 2026-12-24 5JHM lacks residues 147-161 (the glycan loop), so an "N154 glycan site" was dropped. Replaced by the Lys/Arg charge cluster, motivated by Dai 2016's basic patch (abstract read) and by SPR heparin binding (Kim 2017).
- 2026-12-24 No glycan force field available (OpenMM ships only a few CHARMM sugar residues; no tleap): an OpenMM MM-GBSA on the protein-protein A-B interface was coded but its run did not finish (30 min, 2 threads); glycans get a labelled toy rescoring.
- 2026-12-24 The brief's remark that a certain 'window' is usually set to its maximum is not reproduced: the word means different things; settings explain each separately. No lab-specific value is stated.
- 2026-12-24 Cited the Li & Minkara 2025 and 2026 papers (abstracts read) as the published precedent for the docking + MM-GBSA + BPMD idea; no person is named as speaking for a lab.

## Believed, and on what evidence
- Toy engine re-finds the crystal BOG pose at 1.72 A with the box centred on the ligand, 2.59 A with the box displaced 4 A (results/redock_bog_1oke.json), one ligand, one protein: weak evidence of engine quality. The first version scored the crystal pose with atom types in the wrong order (fixed 2026-12-25).
- Vina-style scores are charge-blind and size-biased: structural fact (no Coulomb term) + measured Spearman in results/size_bias.json.
- Zika E-heparin binding: unresolved in the literature (kim2017 vs tan2017, both abstract-read).

- 2026-12-25 Independent critique fixed: atom-order bug in the crystal-pose score; dock.py honest (always toy); GlyGen-derived rows removed from every result and rerun on the 45 shipped glycans; Vina weights verified against the paper (FULL read, all six match); mirror control redone with CIs; settings table gained a `verified` column.

## Open questions
Does any glycan bind the transferred hinge pocket in Zika (it may be partly closed: 51 vs 21 neighbouring heavy atoms)? How much does the real Vina change the ranks? Which pH matters?

## Vocabulary
See the dashboard glossary (61 terms). Key: BPMD, MM-GBSA, positive control, charge-blind, size bias.

## Pointers
STATE.md (operational, gitignored), docs/*, results/summary.json, scratch/ (grids, prepared PDBs).
