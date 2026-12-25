"""Render docs/SETTINGS.md, docs/PIPELINE.md, docs/LITERATURE.md and settings/recommended_settings.csv from the registries in src/glycanpipe/knowledge_*.py.
python scripts/render_docs.py"""
import sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import pandas as pd
from glycanpipe.knowledge_lit import LIT
from glycanpipe.knowledge_settings import S
from glycanpipe.knowledge_stages import STAGES

df = pd.DataFrame(S)
(ROOT / "settings").mkdir(exist_ok=True)
df.to_csv(ROOT / "settings" / "recommended_settings.csv", index=False)

md = ["# Recommended settings, stage by stage\n",
      "An annotated starting list, not verified guidance (58 of 60 rows are unverified; see the basis column). Each row: the **open-source default this repo recommends**, the **commercial equivalent** (named only; no commercial output, code or key is shipped), **when to change it**, **why** (the mechanism), and the **basis** with a pointer into docs/LITERATURE.md.\n",
      "**How far to trust a row (the `basis` column):** `PUBLISHED-ABSTRACT` = a statement in an abstract read in this build. `METHOD-CONVENTION` = widely taught practice; the primary source was NOT read here. `SOFTWARE-DOC` = what a program's documentation says, from memory, not re-read. `OURS-STARTING-POINT` = a number with NO source a reader could check (the builder's starting value; calibrate it). An empty `src` cell means no source is cited. The `verified` column is `abstract only` for 2 rows and `no` for the other 58. The `commercial` column is the builder's recollection of public documentation, unverified. `OURS` = our starting value; calibrate on your own controls. **Nothing in this table was read in full text from a paper**; see LITERATURE.md for each source's read tag.\n",
      "**On the word 'window'.** The field uses it for at least three different things: the radius of receptor residues allowed to relax around a pose in MM-GBSA, the width of the range a collective variable is sampled over, and a time slice of a trajectory. A per-vendor maximum for any of these is a software limit, not a recommendation. Here each is named explicitly (rows 'Flexible region', 'Hill width', 'Snapshots').\n"]
for sid in [s["id"] for s in STAGES]:
    sub = df[df.stage.str.match(rf"^{sid}b?$")]
    if sub.empty:
        continue
    name = next(s["name"] for s in STAGES if s["id"] == sid)
    md.append(f"\n## {sid}. {name}\n")
    for r in sub.itertuples():
        md.append(f"### {r.parameter}\n- **Open default:** {r.open_default}\n- **Commercial equivalent:** {r.commercial}\n- **Change it when:** {r.when_to_change}\n- **Why:** {r.why}\n- **Basis:** {r.basis}" + (f" ({r.src})" if r.src else " (no source cited)") + f"; **verified:** {r.verified}\n")
(ROOT / "docs" / "SETTINGS.md").write_text("\n".join(md), encoding="utf8", newline="\n")

p = ["# The pipeline, stage by stage\n", "Each stage: input, output, how it is typically done, the best current method, what is new in the field, what is next, and **what this repo actually ran**.\n"]
for s in STAGES:
    p.append(f"\n## {s['id']}. {s['name']}\n- **What this repo ran:** {s['ran']}\n- **Input:** {s['inp']}\n- **Output:** {s['out']}\n- **Typically done:** {s['typical']}\n- **Best current practice (builder's survey from memory; the methods named were mostly NOT READ, see LITERATURE):** {s['best']}\n- **New since the classic recipe:** {s['new']}\n- **Future use:** {s['future']}\n")
(ROOT / "docs" / "PIPELINE.md").write_text("\n".join(p), encoding="utf8", newline="\n")

l = ["# Literature and read methods\n",
     "Read tags: **ABSTRACT** = PubMed record and abstract read in this build (not the full paper). **EXISTS** = PubMed returned this PMID for the title query; nothing else read; DOIs on these rows were typed from memory and not resolved. **NOT READ** = cited from the builder's memory; bibliographic details unchecked in this build: treat as a pointer to look up, not as evidence. **FULL** = full text read: exactly one paper (trott2010, the scoring-function paper) was read in full, plus PDB structure files. **No other paper here was read in full text.** A resolving identifier is not a verified citation.\n",
     "Published work of research groups is cited for its methods and data. No person is presented as representing any group, and no unpublished work is described.\n",
     "| key | citation | PMID | DOI | read | used for |", "|---|---|---|---|---|---|"]
for k, v in LIT.items():
    l.append(f"| {k} | {v['cite']} | {v['pmid'] or '-'} | {v['doi'] or '-'} | **{v['read']}** | {v['use']} |")
(ROOT / "docs" / "LITERATURE.md").write_text("\n".join(l), encoding="utf8", newline="\n")
print(len(S), "settings;", len(STAGES), "stages;", len(LIT), "sources")
