# Data

Everything is public and fetched by `python scripts/fetch_data.py` through documented public APIs (generic client name, on-disk cache, 0.4 s between calls, every call logged to `scratch/raw/calls.log`). No sign-in, no credential. Large or downloaded files go to `$GLYCAN_SCRATCH` (default `scratch/`, git-ignored).

| What | Where | Licence / terms | Read method | Fetched? |
|---|---|---|---|---|
| Zika virus envelope protein E, 2.0 A crystal structure (target) | RCSB PDB entry **5JHM** (`files.rcsb.org`) | wwPDB archive data, CC0 1.0 (wwPDB policy, stated from memory, page not re-read here) | FULL (structure file parsed) | yes, sha256 in `data/MANIFEST.tsv` |
| Dengue 2 envelope protein E + n-octyl-beta-D-glucoside (positive control) | RCSB PDB entry **1OKE** | as above | FULL (structure file parsed) | yes |
| 22 glycan chemical components (monosaccharides, sulfated/uronic sugars, sialic acids, BOG) | RCSB chemical-component API `data.rcsb.org/rest/v1/core/chemcomp/<id>` | CC0 1.0 (as above) | FULL (JSON record) | yes |
| 23 named oligosaccharides (human-milk, Lewis/blood-group, heparin and chondroitin disaccharides, N-acetyllactosamine, ...) | PubChem PUG REST by name | NCBI/PubChem data-use policy: **redistribution terms not verified** (policy page not read here; the library CSV says the same) | FULL (JSON record); name matching unaudited | yes (5 requested names did not resolve; listed in `data/sources_checked.tsv`) |
| 31 human N-/O-linked glycans with a defined SMILES | GlyGen API (`api.glygen.org`), GlyTouCan accessions | **Licence not verified in this build** (the GlyGen terms page timed out). **NOT shipped**: their structures, names, docking poses and per-glycan scores are removed from every table, figure and the dashboard in this repository; only the accession list is kept (`data/glygen_accessions.txt`) so the fetch script can rebuild them locally (see HELD-BACK.md) | FULL (JSON record) | yes |
| Checksums | `data/MANIFEST.tsv` | n/a | n/a | committed |

`data/glycan_library.csv` is the curated result as SHIPPED: 45 unique glycans (22 PDB chemical components + 23 PubChem names; deduplicated by InChIKey; 76 before the 31 GlyGen rows were withdrawn) with `lib_id`, `name`, `smiles`, `source`, `source_id`, `tier`, `licence`, and computed size/charge columns. `data/sources_checked.tsv` records every place probed, including the ones that returned nothing.

## Where else glycan data live (searched; most NOT ingested)
| Place | Result of this search |
|---|---|
| Zenodo API | 11 records for "glycan array" and 0 for "glycan library" on the day; titles listed, none ingested (licences vary per record). **Not found by** these two phrase queries: a ready-made curated glycan docking library |
| Hugging Face datasets | 1 dataset for "glycan"; not ingested |
| GitHub repository search | 4 repositories for "glycan docking"; not ingested; code licences not read |
| Consortium for Functional Glycomics (glycan-array data) | robots file reachable; the one resource URL we guessed returned 404. **Array binding data NOT fetched**; they carry the consortium's own terms. Not found by one URL probe, not a statement that the data do not exist |
| GlyTouCan registry, queried directly | not queried; accessions are read via GlyGen |
| PDB glycan ligands beyond the 22 components | many more oligosaccharide components exist; only these 22 were requested |

## What the library cannot do
Most registry glycans have no stereo-defined SMILES (the fetch script logs "scanned N, M had a SMILES" per query), so the library is biased toward well-characterised, small and human glycans. No pathogen glycans and no glycan-array-derived binders are included (see FUTURE_WORK).
