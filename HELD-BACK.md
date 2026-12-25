# Scope and limits

This repo uses only public data and public methods; every number comes from the sources in `DATA.md`.

## Not shipped
* **GlyGen / GlyTouCan-derived glycans (31 rows).** Their licence could not be verified in this build, so their structures, names, docked poses and per-glycan scores are not in the library, the result tables, the figures or the dashboard (checked by `tests/test_glycanpipe.py::test_every_published_result_row_is_a_shipped_glycan`). Only the accession list is kept (`data/glygen_accessions.txt`) so `scripts/fetch_data.py` can rebuild them locally.
* **Commercial software outputs, code or licence keys.** Commercial tools (Glide, Prime MM-GBSA, binding-pose metadynamics, Desmond, FEP+, Jaguar, LigPrep/Epik, Protein Preparation Wizard) are named only as counterparts of the open stages. Internal default values that could not be sourced from a public text are marked `NOT READ` or omitted rather than guessed.
* **AlphaFold 3 weights or outputs** (their terms restrict redistribution); only the published method is cited.

## Limits you should know
1. **PubChem rows.** The data-use policy page for the 23 PubChem rows was not read in this build; treat them as unverified for redistribution until you have read it.
2. **Binding claims.** Nothing here shows that a glycan binds Zika E. The `hinge_pocket` site is transferred by homology from dengue; the `kr_patch` site is a data-driven charge cluster. Both are hypotheses. The literature on Zika E and heparin disagrees (see `docs/LITERATURE.md`: kim2017 vs tan2017).
3. **Published papers are cited for their methods and findings only;** nothing here implies endorsement by their authors.
