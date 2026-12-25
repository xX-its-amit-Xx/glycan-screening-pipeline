"""Build dashboard/index.html (self-contained; works from file:// and Cloudflare Pages). All numbers come from results/ at build time.
Runs the crawler check: every [[term]] resolves, no card is a dead end, every card is reachable, every [source] resolves. Exit 1 if not 0.
python dashboard/build.py"""
import json, re, shutil, sys, datetime
from pathlib import Path
import pandas as pd
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "src")); sys.path.insert(0, str(HERE))
from terms import T, SHORT
from content import HYP, ASSUME, VIEWS
from glycanpipe.knowledge_lit import LIT
from glycanpipe.knowledge_settings import S as SETTINGS
from glycanpipe.knowledge_stages import STAGES
R = ROOT / "results"
(HERE / "figures").mkdir(exist_ok=True)
for f in (R / "figures").glob("*.png"):
    shutil.copy(f, HERE / "figures" / f.name)
UPDATED = datetime.date.today().isoformat()


def jl(name):
    f = R / name
    return json.load(open(f)) if f.exists() else {}


def rc(name):
    f = R / name
    return pd.read_csv(f) if f.exists() else None


lib = pd.read_csv(ROOT / "data" / "glycan_library.csv")
srcs = pd.read_csv(ROOT / "data" / "sources_checked.tsv", sep="\t")
redock, sites, md, seedr, bias = jl("redock_bog_1oke.json"), jl("sites.json"), jl("md_zika_dimer.json"), jl("seed_repeat.json"), jl("size_bias.json")
resc, mirror, cof, metad = rc("rescoring.csv"), rc("mirror_control.csv"), rc("cofactor_swap.csv"), rc("metad_scan.csv")
msum = jl("mirror_summary.json")
scr = {s: rc(f"screen_{s}.csv") for s in ("hinge_pocket", "kr_patch")}
n_dock = int((scr["hinge_pocket"].status == "ok").sum()) if scr["hinge_pocket"] is not None else 0


def fmt(x, n=2):
    try:
        return f"{float(x):.{n}f}"
    except Exception:
        return str(x)


# ------------------------------------------------------------------ links
def link(text):
    def sub(m):
        k, lab = m.group(1), m.group(2)
        return f'<a class="t" href="#t-{k}" data-t="{k}">{lab or T[k][0]}</a>' if k in T else f"??{k}??"
    text = re.sub(r"\[\[(\w+)(?:\|([^\]]+))?\]\]", sub, text)
    return re.sub(r"\[([a-z]+\d{4}[a-z]?)(?:, [a-z]+\d{4}[a-z]?)*(?:[^\]\[]*)\]",
                  lambda m: "".join(f'<a class="ref" href="#ref-{k}">[{k}]</a>' if k in LIT else f"??{k}??" for k in re.findall(r"[a-z]+\d{4}[a-z]?", m.group(0))), text)


# ------------------------------------------------------------------ display pass: lower-case label words, link every short form
# Label words that were written in capitals as badges or emphasis (not abbreviations): shown in lower case.
LABEL_WORDS = ("OURS METHOD CONVENTION STARTING POINT NOT YES ABSTRACT READ LITERATURE PUBLISHED PARTLY COMPLETED SOFTWARE UNVERIFIED MEASURED HERE WORSE "
               "INCONCLUSIVE EXISTS NON AND DOC").split()
_LABEL_RE = re.compile(r"(?<![A-Za-z0-9_./-])(" + "|".join(LABEL_WORDS) + r")(?![A-Za-z0-9_]|\.md)")
_RES_RE = re.compile(r"\b(ARG|LYS|HIS|ASP|GLU)(\d+)\b")
_ACR_RE = re.compile(r"(?<![A-Za-z0-9])(" + "|".join(re.escape(k) for k in sorted(SHORT, key=len, reverse=True)) + r")(?![A-Za-z0-9])")
_SKIP_TAGS = {"a", "script", "style", "summary", "button", "select", "title", "h1", "h2", "h3", "h4", "textarea", "label"}


def soften(t):
    t = _RES_RE.sub(lambda m: m.group(1).title() + m.group(2), t)
    return _LABEL_RE.sub(lambda m: m.group(1).lower(), t)


def autolink(html):
    """Walk the HTML; in text outside links, headings, summaries and scripts, lower-case label words and wrap every known short form in a term link."""
    out, depth = [], {}
    for seg in re.split(r"(<[^>]+>)", html):
        if seg.startswith("<"):
            m = re.match(r"<(/?)([a-zA-Z0-9]+)", seg)
            if m and m.group(2).lower() in _SKIP_TAGS and not seg.endswith("/>"):
                depth[m.group(2).lower()] = depth.get(m.group(2).lower(), 0) + (-1 if m.group(1) else 1)
            out.append(seg)
        elif any(v > 0 for v in depth.values()):
            out.append(seg)
        else:
            seg = soften(seg)
            out.append(_ACR_RE.sub(lambda m: f'<a class="t" href="#t-{SHORT[m.group(1)]}" data-t="{SHORT[m.group(1)]}">{m.group(1)}</a>', seg))
    return "".join(out)


# ------------------------------------------------------------------ computed text
top_h = scr["hinge_pocket"].sort_values("score").head(8) if scr["hinge_pocket"] is not None else None
redock_txt = (f"TOY engine. Re-docking the crystal glucoside into dengue E (n = 1 ligand, 1 protein): top-ranked pose {fmt(redock.get('top1_rmsd'))} A from the crystal pose "
              f"(success line 2 A); best of {len(redock.get('poses', []))} poses {fmt(redock.get('best_rmsd'))} A. The search box was centred on the crystal ligand, which gives the location away; "
              f"with the box displaced by 4 A the top pose is {fmt(redock.get('displaced_box_4A', {}).get('top1_rmsd'))} A (fails the 2 A line if above 2). "
              f"The crystal pose itself, with its atoms correctly matched to the ligand's atom types, scores {fmt(redock.get('crystal_pose_score'))} in our function against {fmt(redock['poses'][0]['score'])} for the best docked pose; "
              f"letting the function relax the crystal pose rigidly moves it {fmt(redock.get('crystal_relaxed_shift_A'))} A and scores {fmt(redock.get('crystal_pose_relaxed_score'))}. "
              f"So the toy function does not put its minimum exactly on the crystal pose. A sanity check, not a validation.") if redock else "not run"


def puzzle():
    if resc is None:
        return "<p>(results pending)</p>"
    g = resc[resc.site == "kr_patch"] if "kr_patch" in set(resc.site) else resc
    an = g[g.net_charge < 0].sort_values("rank_mm")
    rows = "".join(f"<tr><td>{r.name[:42]}</td><td>{r.net_charge}</td><td>{int(r.rank_dock)}</td><td>{int(r.rank_mm)}</td></tr>" for r in an.head(8).itertuples())
    n = len(g)
    return (f"<p>At the Lys/Arg patch, {len(an)} of the {n} docked glycans carry a net negative charge. Rank 1 = best of {n}. The two scorers disagree like this for the anionic glycans (best charge-aware first):</p>"
            f"<table><tr><th>glycan</th><th>net charge</th><th>rank, charge-blind docking</th><th>rank, charge-aware toy MM</th></tr>{rows}</table>"
            f"<p>Mean rank shift by net charge (positive = climbs under charge-aware scoring), with n glycans in each charge group: {', '.join(f'charge {k}: shift {m:+.1f} (n={c})' for k, m, c in ((k, g[g.net_charge == k].rank_shift.mean(), int((g.net_charge == k).sum())) for k in sorted(g.net_charge.unique())))}. <b>Every charged group has single-digit n (and 29 of {n} are neutral), so read these as anecdotes, not trends.</b></p>"
            f"<p><b>Our own guess was partly wrong.</b> Top 3 by charge-blind docking: {', '.join(g.nsmallest(3, 'score').name.str[:30])}. Top 3 by charge-aware: {', '.join(g.nsmallest(3, 'toy_mm_kJmol').name.str[:30])}. The names at the top come from one docking seed and sit within seed noise (about 0.85 score units), so they are not distinguishable from their neighbours. A plausible reason the charge-blind score still likes sulfates: their oxygens count as hydrogen-bond acceptors beside Lys/Arg donors. The rankings correlate only weakly overall (rank correlation {bias.get('kr_patch', {}).get('spearman_dock_vs_toymm', float('nan')):.2f}; {bias.get('kr_patch', {}).get('partial_spearman_dock_vs_toymm_given_heavy_atoms', float('nan')):.2f} after controlling for size).</p>"
            "<p><b>Caution:</b> the toy rescoring has no water, so it over-rewards charge; the truth lies between the two and only an experiment can say where.</p>")


def top_table(site):
    d = scr.get(site)
    if d is None:
        return ""
    d = d[d.status == "ok"].sort_values("score").head(10)
    noise = seedr["mean_range_across_seeds"] if seedr else 0.85
    best = d.score.iloc[0]
    rows = "".join(f"<tr><td>{i+1}</td><td>{r['name'][:60]}</td><td>{r.score:.2f}</td><td>{int(r.heavy)}</td><td>{'not distinguishable' if r.score - best < noise else 'lower tier'}</td></tr>" for i, (_, r) in enumerate(d.iterrows()))
    return (f"<table><tr><th>#</th><th>glycan</th><th>score</th><th>heavy atoms</th><th>vs #1</th></tr>{rows}</table>"
            f"<p class='mut'>One seed; the mean score range across seeds is {noise:.2f}, so rows marked 'not distinguishable' are within seed noise of #1. Read this as a tier, not a ranking.</p>")


def det(summary, body, fig=""):
    return f'{fig}<details class="card"><summary>{summary}</summary>{body}</details>'


def controls_html():
    out = []
    if msum:
        out.append(det(f"Mirror-image control: mean {msum['mean_delta']:+.2f}, CI {msum['ci95_mean_delta'][0]:+.2f} to {msum['ci95_mean_delta'][1]:+.2f} (n = {msum['n_glycans']}): inconclusive",
                       f"<p><b>Mirror-image control</b> (TOY engine; {msum['n_glycans']} chiral glycans of at most 36 heavy atoms, 3 docking seeds each): mean (mirror minus natural) score = {msum['mean_delta']:+.2f}, 95% bootstrap CI {msum['ci95_mean_delta'][0]:+.2f} to {msum['ci95_mean_delta'][1]:+.2f}; {msum['n_mirror_better']} of {msum['n_glycans']} mirrors scored better (negative = better); Wilcoxon p = {msum['wilcoxon_p']}. Natural-vs-natural reference with no chirality change: mean {msum['null_mean_delta_natural_vs_natural']:+.2f}, CI {msum['null_ci95'][0]:+.2f} to {msum['null_ci95'][1]:+.2f}. <b>{msum['verdict']}.</b> The reference is <b>not variance-matched</b> (seed 0 against the mean of two other seeds; the mirror comparison is three seeds against three) and its mean of {msum['null_mean_delta_natural_vs_natural']:+.2f} may be an offset, so the honest reading is: no detectable difference at this noise level. Equal means do not show the score is blind to handedness; they are also what noise gives. See [[mirror_control]].</p>", FIG("G_mirror_control.png", f"Mirror-image control: score difference for each of {msum['n_glycans']} glycans against the natural-vs-natural reference (TOY engine; source results/mirror_control.csv)")))
    if seedr:
        out.append(det(f"Seed repeatability: Spearman {seedr['mean_pairwise_spearman']:.2f}, mean score range {seedr['mean_range_across_seeds']:.2f} (n = {seedr['n']} glycans, {len(seedr['seeds'])} seeds)",
                       f"<p><b>Seed repeatability</b> (TOY engine; n={seedr['n']} glycans, {len(seedr['seeds'])} seeds): mean pairwise Spearman {seedr['mean_pairwise_spearman']:.2f} (95% CI {seedr['ci95_mean_pairwise_spearman'][0]:.2f} to {seedr['ci95_mean_pairwise_spearman'][1]:.2f}); mean per-glycan score range across seeds {seedr['mean_range_across_seeds']:.2f}; {seedr['n_positive_scores']} of {seedr['n_scores']} best-pose scores were positive. A single-seed top score within about that range of the next is not a ranking. See [[exhaustiveness]].</p>", FIG("F_seed_spread.png", f"Every glycan's {len(seedr['seeds'])} seed scores: the grey bar is its spread across seeds (TOY engine; source results/seed_repeat.json)")))
    if bias:
        for s, b in bias.items():
            out.append(det(f"{s.replace('_', ' ').capitalize()}: size vs score {b['spearman_dockscore_vs_heavy_atoms']:+.2f}, docking vs charge-aware {b['spearman_dock_vs_toymm']:.2f} (n = {b['n']})",
                           f"<p><b>{s.replace('_', ' ')}.</b> n={b['n']}; Spearman(docking score, charge-aware score) = {b['spearman_dock_vs_toymm']:.2f}; Spearman(score, heavy atoms) = {b['spearman_dockscore_vs_heavy_atoms']:.2f} (95% bootstrap CI {b['ci95_dockscore_vs_heavy'][0]:.2f} to {b['ci95_dockscore_vs_heavy'][1]:.2f}; docking vs charge-aware CI {b['ci95_dock_vs_toymm'][0]:.2f} to {b['ci95_dock_vs_toymm'][1]:.2f}; TOY engine; the two sites share the same glycans, no p-values reported) (lower score = better, so a positive value means bigger glycans score worse: [[size_bias]]). Controlling for size, the two scorers still agree: partial Spearman {b['partial_spearman_dock_vs_toymm_given_heavy_atoms']:.2f} (CI {b['ci95_partial_spearman'][0]:.2f} to {b['ci95_partial_spearman'][1]:.2f}). Glycans per net-charge group: {b['n_by_net_charge']} (single-digit n except the neutral group).</p>"))
    if cof is not None:
        from scipy.stats import spearmanr
        out.append(det(f"Competitor swap: rank correlation {spearmanr(cof.rank_before, cof.rank_after)[0]:.2f} (n = {len(cof)})", f"<p><b>Competitor swap</b> (competitor: {cof.competitor.iloc[0]}; n={len(cof)}): rank correlation empty vs pre-bound site = {spearmanr(cof.rank_before, cof.rank_after)[0]:.2f}. Biggest risers: {', '.join(cof.sort_values('rank_change', ascending=False).head(3).name.str[:28])}. See [[cofactor_swap]].</p>"))
    if md:
        out.append(det("Real OpenMM run (smoke scale): illustrative only", f"<p><b>Real OpenMM run (smoke scale).</b> {md['n_atoms']} atoms; {md['md_ps']} ps of implicit-solvent MD took {md['md_wall_s']} s on CPU; interface MM-GBSA dG = {md['dG_bind_mean_kJmol']:.0f} kJ/mol (SD {fmt(md.get('dG_bind_sd_kJmol'), 0)}, {len(md['mmgbsa_snapshots'])} frames). Entropy omitted; interface may be a crystal contact; few ps: <b>illustrative only</b>. See [[mmgbsa]], [[md]].</p>"))
    return link("".join(out))


stage_html = "".join(
    f'<details class="card"><summary><b>{s["id"]}. {s["name"]}</b> <span class="badge">{"ran" if s["ran"].startswith("yes") else ("partly" if s["ran"].startswith(("PARTLY", "TOY")) else "documented")}</span></summary>'
    f'<p><b>What this repo ran:</b> {s["ran"]}</p><p><b>Input:</b> {s["inp"]}</p><p><b>Output:</b> {s["out"]}</p><p><b>Typical:</b> {s["typical"]}</p><p><b>Best current practice:</b> {s["best"]}</p><p><b>New:</b> {s["new"]}</p><p><b>Future use:</b> {s["future"]}</p></details>'
    for s in STAGES)
stage_html = link(stage_html)
stage_box = f'<details class="card" id="stage-box"><summary><b>All {len(STAGES)} stages</b>: what each takes in, gives out, how it is usually done, and what we ran</summary>{stage_html}</details>'
glossary_html = "".join(f'<section class="card" id="t-{k}"><h3>{t}</h3><p>{link(b)}</p></section>' for k, (t, b) in sorted(T.items()))
glossary_html = autolink(glossary_html)
hyp_html = "".join(
    f'<details class="card"><summary>{i+1}. {t}</summary><p><b>Synthesis trail.</b> {link(s)}</p><p><b>Test.</b> {link(tst)}</p><p><b>Why not tried.</b> {link(why)}</p></details>' for i, (t, s, tst, why) in enumerate(HYP))
def _fold_view(v):
    parts = [x for x in re.split(r"(?<=</p>)", v) if x.strip()]
    rest = "".join(parts[1:])
    if len(re.sub(r"<[^>]+>", "", rest).split()) <= 60:
        return v
    return parts[0] + "<details><summary>More for this reader</summary>" + rest + "</details>"


views_html = "".join(f'<div class="view" id="v-{k}" hidden>{link(_fold_view(v))}</div>' for k, v in VIEWS.items())
assume_html = link("<table><tr><th>Assumption</th><th>Ours</th><th>Alternatives and what changes</th><th>Why ours</th></tr>" + "".join(f"<tr><td>{a}</td><td>{b}</td><td>{c}</td><td>{d}</td></tr>" for a, b, c, d in ASSUME) + "</table>")
ref_html = "".join(f'<section class="card" id="ref-{k}"><b>{k}</b> &middot; <span class="badge">{v["read"].lower()}</span><br>{v["cite"]}{(" &middot; PMID " + v["pmid"]) if v["pmid"] else ""}{(" &middot; DOI " + v["doi"]) if v["doi"] else ""}<br><span class="mut">{v["use"]}</span></section>' for k, v in LIT.items())
def _data_tab(df):
    return "<table><tr><th>Where</th><th>What we asked</th><th>Result</th><th>Status</th></tr>" + "".join(f"<tr><td>{r.place}</td><td>{r.query}</td><td>{r.result}</td><td>{r.status}</td></tr>" for r in df.itertuples()) + "</table>"


_got = srcs.status == "fetched"
DATA_TABLE = link(f"<h3>Fetched ({int(_got.sum())})</h3>" + _data_tab(srcs[_got]) + f"<h3>Searched, not ingested, not fetched or indirect ({int((~_got).sum())})</h3>" + _data_tab(srcs[~_got]) + "<p class='mut'>Licences per source: DATA.md. [[licence]] decides what may be redistributed. 'Not found' means not found by that query only.</p>")
PUZ = link(
    "<p><b>Observation.</b> We dock a library of sugars into a patch rich in lysine and arginine (positively charged amino acids) on the Zika envelope protein. The docking score has no term for electric charge. Several library sugars carry sulfate or carboxylate groups (negative charge).</p>")
_CAPS = re.compile(r"[A-Z]{2,}(?:-[A-Z]+)*")


def _setrow(r):
    d = {k: link(str(v)) if k in ("why", "when_to_change") else str(v) for k, v in r.items()}
    d["badge"] = _CAPS.sub(lambda m: m.group(0).lower().replace("-", " "), re.split(r"[;(]", d["basis"])[0].strip())
    d["basis"] = _CAPS.sub(lambda m: m.group(0).lower().replace("-", " ") if m.group(0) in ("OURS", "METHOD-CONVENTION", "OURS-STARTING-POINT", "PUBLISHED-ABSTRACT", "SOFTWARE-DOC") else m.group(0), d["basis"])
    for k in ("open_default", "commercial", "when_to_change", "why"):
        d[k] = autolink(d[k])
    return d


SET_JSON = json.dumps([_setrow(r) for r in SETTINGS])
FIG = lambda f, cap: f'<figure><img src="figures/{f}" alt="{cap}"><figcaption class="mut">{cap}</figcaption></figure>' if (HERE / "figures" / f).exists() else ""
metad_json = metad.to_dict("records") if metad is not None else []
n_anion = int((lib.charge < 0).sum())
HEAD = [(str(len(lib)), "unique public glycans shipped (PDB components + PubChem names, deduplicated by InChIKey; 31 further GlyGen-derived glycans withheld: licence unverified)"),
        (fmt(redock.get("top1_rmsd")) + " A" if redock else "-", "positive control: re-docked crystal glucoside, top pose vs crystal (<=2 A is a hit)"),
        (str(n_dock), f"of the {len(lib)} shipped glycans docked at each of 2 sites with a TOY Vina-form engine (the rest exceed 60 heavy atoms; no real engine was run)"),
        ("0", "glycan force fields installed here, so glycan MM-GBSA and MD are documented, not run")]
cards = "".join(f'<div class="card"><div class="big">{a}</div>{b}</div>' for a, b in HEAD)

CSS = """:root{--bg:#0f1419;--fg:#e6e9ee;--mut:#98a2b3;--ac:#5ec8a0;--warn:#f2b84b;--card:#171e27;--line:#263040}
*{box-sizing:border-box}body{margin:0;background:var(--bg);color:var(--fg);font:16px/1.55 system-ui,Segoe UI,sans-serif}
header{padding:28px 18px 8px;max-width:1000px;margin:auto}h1{font-size:1.7rem;margin:.2em 0}h2{font-size:1.25rem;margin:1.6em 0 .4em}
main{max-width:1000px;margin:auto;padding:0 18px 80px}.mut{color:var(--mut);font-size:.9rem}
nav{position:sticky;top:0;background:#0f1419ee;padding:8px 18px;border-bottom:1px solid var(--line);z-index:5;overflow-x:auto;white-space:nowrap}nav a{color:var(--mut);margin-right:14px;text-decoration:none;font-size:.9rem}
.card{background:var(--card);border:1px solid var(--line);border-radius:10px;padding:12px 14px;margin:10px 0}
details.card summary{cursor:pointer;font-weight:600}a.t{color:var(--ac);border-bottom:1px dotted var(--ac);text-decoration:none;cursor:pointer;padding:3px 1px}a.ref{color:#7aa2f7;text-decoration:none;font-size:.85em}
.tabs button{background:var(--card);color:var(--fg);border:1px solid var(--line);padding:7px 14px;border-radius:20px;margin:2px 6px 2px 0;cursor:pointer}.tabs button.on{background:var(--ac);color:#04251a}
table{width:100%;border-collapse:collapse;font-size:.85rem}.tw{overflow-x:auto;-webkit-overflow-scrolling:touch;margin:6px 0}.tw table{min-width:520px}td,th{border-bottom:1px solid var(--line);padding:5px 6px;text-align:left;vertical-align:top}
.big{font-size:2rem;font-weight:700;color:var(--ac)}.row{display:grid;grid-template-columns:repeat(auto-fit,minmax(210px,1fr));gap:10px}
img{max-width:100%;border-radius:8px;background:#fff}.warn{border-color:var(--warn)}.ai{border-left:3px solid #8b7cf6;padding-left:10px}
.badge{font-size:.72rem;border:1px solid var(--line);border-radius:10px;padding:1px 8px;color:var(--mut);margin-left:6px}
#pop{position:fixed;left:0;right:0;bottom:0;max-height:55vh;overflow:auto;background:#1c2634;border-top:2px solid var(--ac);padding:14px 18px;display:none;z-index:9}
#pop .x{float:right;background:var(--card);color:var(--fg);border:1px solid var(--line);border-radius:8px;min-height:44px;min-width:44px;padding:8px 14px;font:inherit;cursor:pointer}#pop .x:focus-visible,a.t:focus-visible,summary:focus-visible,.tabs button:focus-visible{outline:2px solid var(--warn);outline-offset:2px}input,select{background:#0f1419;color:var(--fg);border:1px solid var(--line);border-radius:6px;padding:6px;font:inherit}input[type=range]{width:100%}
figure{margin:8px 0}.lede{list-style:none;padding:0;margin:10px 0;max-width:68ch}.lede li{padding:5px 0 5px 12px;border-left:3px solid var(--ac);margin:6px 0;color:var(--mut)}.lede b{color:var(--fg)}
[id]{scroll-margin-top:52px}.hero{margin:12px 0}.hero .card{margin:0}details details{margin-left:0}details>summary{list-style-position:outside}button.more{background:var(--card);color:var(--fg);border:1px solid var(--ac);border-radius:20px;padding:10px 18px;min-height:44px;cursor:pointer;font:inherit;margin:8px 0}h3{font-size:1.05rem;margin:.9em 0 .3em}figure{background:#fff;border-radius:8px;padding:6px}figcaption{color:#4a5568!important}figure a.t{color:#0b6b4b;border-bottom-color:#0b6b4b}p{max-width:68ch}nav::after{content:"";position:sticky;right:0;display:inline-block;width:28px;height:1em;background:linear-gradient(90deg,transparent,#0f1419)}
@media(max-width:600px){h1{font-size:1.35rem}nav a{display:inline-block;padding:10px 6px;margin-right:6px}.tabs button{min-height:44px;padding:10px 16px}details.card summary{padding:8px 0;min-height:44px}.row{grid-template-columns:1fr}header,main{padding-left:12px;padding-right:12px}.row.hero{grid-template-columns:1fr 1fr;gap:8px}.hero .card{padding:9px 10px;font-size:.82rem;line-height:1.35}.hero .big{font-size:1.7rem}}"""
JS = r"""const TERMS=__TERMS__,SET=__SET__,METAD=__METAD__;const $=s=>document.querySelector(s);
function openTo(id){const t=document.getElementById(id);if(!t)return;let d=t.closest('details')||(t.tagName==='DETAILS'?t:null);if(t.tagName==='DETAILS')t.open=true;while(d){d.open=true;d=d.parentElement.closest('details')}t.scrollIntoView({block:'start'})}
document.addEventListener('click',e=>{const a=e.target.closest('a.ref,nav a');if(a&&a.getAttribute('href')&&a.getAttribute('href')[0]==='#'&&a.getAttribute('href').length>1){const id=a.getAttribute('href').slice(1);if(document.getElementById(id)){e.preventDefault();openTo(id);history.replaceState(null,'','#'+id)}}});
window.addEventListener('hashchange',()=>openTo(location.hash.slice(1)));if(location.hash.length>1)setTimeout(()=>openTo(location.hash.slice(1)),50);
function show(v){document.querySelectorAll('.view').forEach(e=>e.hidden=e.id!=='v-'+v);document.querySelectorAll('.tabs button[data-v]').forEach(b=>b.classList.toggle('on',b.dataset.v===v));}
document.querySelectorAll('.tabs button[data-v]').forEach(b=>b.onclick=()=>show(b.dataset.v));show('generalist');
document.addEventListener('click',e=>{const a=e.target.closest('a.t');if(a){e.preventDefault();const k=a.dataset.t;const p=$('#pop');p.innerHTML='<button type=button class=x aria-label="Close definition" onclick="this.parentNode.style.display=\'none\'">Close</button><h3>'+TERMS[k][0]+'</h3><p>'+TERMS[k][1]+'</p>';p.style.display='block';}});
function renderSet(){const st=$('#sst').value,q=$('#sq').value.toLowerCase();const rows=SET.filter(r=>(st==='all'||r.stage.startsWith(st))&&JSON.stringify(r).toLowerCase().includes(q));
const lim=(st==='all'&&!q&&!showAll)?8:rows.length;$('#sout').innerHTML='<p class=mut>Showing '+Math.min(lim,rows.length)+' of '+SET.length+' settings</p>'+rows.slice(0,lim).map(r=>'<details class=card><summary>'+r.stage+' &middot; '+r.parameter+' <span class=badge>'+r.badge+'</span></summary><p><b>Open default:</b> '+r.open_default+'</p><p><b>Commercial equivalent:</b> '+r.commercial+'</p><p><b>Change it when:</b> '+r.when_to_change+'</p><p><b>Why:</b> '+r.why+'</p><p class=mut>Basis: '+r.basis+(r.src?' ('+r.src+')':'')+'</p></details>').join('')+(lim<rows.length?'<button type=button id=sall class=more>Show all '+SET.length+' settings</button>':'');const sb=$('#sall');if(sb)sb.onclick=()=>{showAll=true;renderSet()};}
let showAll=false;const stages=[...new Set(SET.map(r=>r.stage.replace(/b$/,'')))];$('#sst').innerHTML='<option value=all>all stages</option>'+stages.map(s=>'<option>'+s+'</option>').join('');$('#sst').onchange=renderSet;$('#sq').oninput=renderSet;renderSet();
function mscan(){const h=+$('#mh').value,b=$('#mb').value;$('#mhv').textContent=h;const r=METAD.find(x=>x.hill_height_kT===h&&String(x.bias_factor)===b);$('#mres').textContent=r?(Math.round(r.fraction_escaped*100)+'% of '+r.replicas+' replicas escaped the docked-pose well'):'(not run for this combination; choose another)';}
if($('#mh')){$('#mh').oninput=mscan;$('#mb').onchange=mscan;mscan();}
"""
heights = sorted({r["hill_height_kT"] for r in metad_json}) if metad_json else [0.0]
bfs = sorted({str(r["bias_factor"]) for r in metad_json}) if metad_json else ["none"]
metad_ui = (f'<div class="card"><p>Hill height (in units of the thermal energy kT): <input id="mh" type="range" min="{min(heights)}" max="{max(heights)}" step="0.01" list="hl" value="{heights[0]}"> <b id="mhv"></b></p>'
            f'<datalist id="hl">{"".join(f"<option value={h}>" for h in heights)}</datalist>'
            f'<p>Bias factor: <select id="mb">{"".join(f"<option>{b}</option>" for b in bfs)}</select></p><p id="mres" class="big" style="font-size:1.1rem"></p>'
            f'<p class="mut">6 replicas per cell of a one-dimensional double-well, 40,000 steps; source: results/metad_scan.csv (cookbook 5). The slider snaps to measured combinations only.</p></div>') if metad_json else ""

page = f"""<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>glycan-screening-pipeline: an open protein-glycan screening reference</title><style>{CSS}</style></head><body>
<nav><a href="#top">Overview</a><a href="#guess">Guess first</a><a href="#stages">Stages</a><a href="#settings">Settings</a><a href="#explore">Explore</a><a href="#results">Results</a><a href="#ledger">Assumptions</a><a href="#data">Where the data is</a><a href="#ai">AI hypotheses</a><a href="#terms">Terms</a><a href="#refs">References</a></nav>
<header id="top"><div class="mut">Built from public data only. Not affiliated with or endorsed by any employer; no proprietary data or code is included. Last updated {UPDATED}.</div>
<h1>Protein-glycan screening: an open reference pipeline, with settings for every stage</h1>
<div class="row hero">{cards}</div>
<ul class="lede"><li><b>Why.</b> To understand how immune proteins that read sugar chains work, so synthetic versions can later be engineered to strengthen first-line defence or protect people with weak immune systems.</li>
<li><b>Big question.</b> Which sugars does a protein pocket pick, by what contacts, and how sure can computers be?</li>
<li><b>Hidden curriculum.</b> A docking score is not a binding energy, and the most important sugars (sulfated, sialylated) carry charge that the first scorer cannot see.</li>
<li><b>Where the data is.</b> <a class="ref" href="#data">The table below</a>.</li></ul>
<div class="tabs"><button data-v="generalist">Generalist</button><button data-v="scientist">Scientist</button><button data-v="engineer">Engineer</button></div></header>
<main>
<div class="card">{views_html}</div>
<h2 id="guess">Guess first</h2><div class="card warn">{PUZ}<p><b>Your guess:</b> a score with no charge term: will it still put the sulfated sugars first at a basic patch? Where would you expect the two scorers to disagree most?</p>
<details><summary>Reveal what we measured</summary>{link(puzzle())}<p>Compare the ranks above, and the figures below.</p>{FIG("B_rank_shift.png", "Rank by charge-blind docking vs rank by charge-aware toy MM (each dot is a glycan; colour = net charge; one seed, TOY engine; charged groups hold 1 to 9 glycans)")}{FIG("J_charge_groups.png", "Mean rank shift by net charge at the Lys/Arg patch, with n per group (TOY engine; source results/rescoring.csv)")}</details></div>
<div class="card warn">{link("<p><b>Second puzzle: does Zika E bind heparin at all?</b> Published studies disagree. Guess which side your intuition takes, then open.</p><details><summary>Reveal</summary><p>One study measured tight binding to heparin [kim2017]; another found no direct interaction and no role for cell-surface heparan sulfate [tan2017]; a third saw heparin promote replication [kim2019]. Same protein, opposite conclusions: assay format, heparin source, cell type and E construct differ. Computation cannot arbitrate: see [[heparin_debate]] and [[experiment_handoff]].</p></details>")}</div>

<h2 id="stages">The pipeline, stage by stage</h2><p class="mut">Each stage opens: input, output, how it is typically done, the best current practice, what is new, and what we actually ran (badges: ran / partly / documented). {link("Words you will meet: [[anomer]], [[snapshot|snapshots]], [[diffdock]], [[alanine_scan|alanine scans]], [[replica|replicates]].")}</p>{stage_box}

<h2 id="settings">Recommended settings (the main deliverable)</h2><div class="card"><p>Filter by stage or search (for example "window", "dielectric", "exhaustiveness"). Every row: open default, commercial equivalent, when to change, why, and how far to trust it (<code>basis</code>).</p>
<select id="sst"></select> <input id="sq" placeholder="search settings"> <div id="sout"></div></div>

<h2 id="explore">Explore: how metadynamics settings change what you see</h2><p class="mut">{link("[[metad|Metadynamics]] pushes a system out of the wells it sits in by dropping [[hill|hills]]; the [[welltempered|well-tempered]] version shrinks them so the bias converges.")}</p>{metad_ui}{FIG("L_metad_scan.png", "Fraction of replicas that escaped the docked-pose well, for each hill height and bias factor (toy one-dimensional double-well; source results/metad_scan.csv)")}{FIG("D_metadynamics_toy.png", "Left: an unbiased run stays in the docked-pose well; well-tempered metadynamics crosses repeatedly and approximately recovers the landscape between the wells (right; the estimate is poor at the edges where no hills were placed).")}

<h2 id="results">Results</h2>
<div class="card"><p><b>Positive control.</b> {link(redock_txt)}</p>{FIG("A_redock.png", "Re-docking n-octyl-glucoside into dengue E (1OKE)")}{FIG("K_redock_score_vs_rmsd.png", "Score against distance from the crystal pose for the best poses (TOY engine, n = 1 ligand; source results/redock_bog_1oke.json)")}</div>
<div class="card"><p><b>Sites on Zika E.</b> {link("Alignment dengue to Zika: identity " + fmt(100*sites.get("alignment", {}).get("identity", 0), 0) + "%, C-alpha RMSD " + fmt(sites.get("alignment", {}).get("ca_rmsd")) + " A over " + str(sites.get("alignment", {}).get("pairs_in_fit", "-")) + " residues. Transferred hinge-pocket centre has " + str(sites.get("zika_heavy_atoms_within_6A", "-")) + " protein heavy atoms within 6 A (the dengue pocket has 21), so the Zika site may be partly closed. Charge-cluster site residues: " + ", ".join(sites.get("kr_patch", {}).get("residues", [])) + ". See [[site_choice]].")}</p></div>
{FIG("H_top10_noise.png", "The ten best hinge-pocket scores sit inside one seed-noise band (TOY engine; source results/screen_hinge_pocket.csv and seed_repeat.json)")}{FIG("I_score_distribution.png", "How docking scores spread across the glycans at the two sites (TOY engine; source results/screen_*.csv)")}
<details class="card"><summary>Top 10 by docking score: hinge pocket</summary>{top_table("hinge_pocket")}<p class="mut">TOY engine, rigid conformers, seed 0, 64 restarts. Lower = better. A hypothesis list, not binding data.</p></details>
<details class="card"><summary>Top 10 by docking score: charge-cluster (Lys/Arg) site</summary>{top_table("kr_patch")}</details>
<div class="card">{controls_html()}</div>
{FIG("M_correlations.png", "Rank correlations with 95% bootstrap intervals (TOY engine; source results/size_bias.json)")}{FIG("C_size_bias.png", "Docking score against ligand size (lower score = better)")}{FIG("E_cofactor_swap.png", "Competitor swap: rank in the empty site vs with a glycan pre-bound (one seed; individual moves are within seed noise)")}

<h2>Analyses nobody asked for</h2>
<details class="card"><summary>Does the sulfated subset behave differently from the rest?</summary><p>See the mean rank shift by net charge in the Guess-first card: charge is the one property along which the two scorers should disagree, and our toy MM is deliberately solvent-free, so the size of the disagreement is an upper bound.</p></details>
<details class="card"><summary>What would a real engine change?</summary>{link("Nothing here uses real Vina, smina or gnina (not installed; installing was not allowed). The first thing to do with the repo on a normal machine is rerun scripts/run_redock.py with a real engine on PATH: dock.engine_report() switches automatically and every result states which engine ran. See [[vina_carb]].")}</details>
<details class="card" id="ledger"><summary>Assumption ledger: what each number depends on</summary><p class="mut">{link("An [[assumption|assumption ledger]] lists each choice, the alternatives and what the number does under each.")}</p>{assume_html}</details>

<h2 id="data">Where the data is (and where we looked)</h2><div class="card">{DATA_TABLE}</div>
<h2 id="ai">AI-generated hypotheses (not facts; nothing here is cited as established)</h2><p class="mut">Everything above is computed or cited. This section is model-generated: each card shows which real pieces it joins, a test, and why it has probably not been tried.</p><div class="ai">{hyp_html}</div>
<h2 id="terms">Terms (every term above opens one of these)</h2><details class="card" id="terms-box"><summary><b>All {len(T)} terms</b>, A to Z</summary><!--GLOSS-->{glossary_html}<!--/GLOSS--></details>
<h2 id="refs">References and how each was read</h2><p class="mut">Tags: abstract = abstract read; exists = PubMed returned the PMID; not read = cited from memory. Exactly one paper (trott2010) was read in full text; the rest are as tagged. A resolving identifier is not a verified citation.</p><details class="card" id="refs-box"><summary><b>All {len(LIT)} references</b> and how each was read</summary>{ref_html}</details>
</main><div id="pop"></div><script>{JS.replace('__TERMS__', json.dumps({k: [t, link(b)] for k, (t, b) in T.items()})).replace('__SET__', SET_JSON).replace('__METAD__', json.dumps(metad_json))}</script></body></html>"""
page = link(page) if "[[" in page else page


def _balanced(t):
    return all(t.count(f"<{x}") == t.count(f"</{x}>") for x in ("a", "b", "i", "span", "em", "code"))


def _split_para(m):
    """Break a long <p> into short blocks at sentence ends (phone readability); never inside an open tag."""
    attrs, inner = m.group(1) or "", m.group(2)
    if len(re.sub(r"<[^>]+>", "", inner)) <= 420:
        return m.group(0)
    sents, cur = [], ""
    for piece in re.split(r"(?<=[a-z0-9\)\]>][.;]) (?=[A-Z<])", inner):
        cur += (" " if cur else "") + piece
        if _balanced(cur):
            sents.append(cur); cur = ""
    if cur:
        sents.append(cur)
    blocks, cur = [], ""
    for sn in sents:
        if cur and len(re.sub(r"<[^>]+>", "", cur + sn)) > 330:
            blocks.append(cur); cur = sn
        else:
            cur = (cur + " " + sn) if cur else sn
    if cur:
        blocks.append(cur)
    return "".join(f"<p{attrs}>{b}</p>" for b in blocks)


_head, _sep, _tail = page.partition("<script>")
_head = autolink(_head)
_head = re.sub(r"<p( [^>]*)?>(.*?)</p>", _split_para, _head, flags=re.S)
_head = re.sub(r"(<table>.*?</table>)", r"<div class='tw' tabindex='0' role='region' aria-label='table, scrolls sideways'>\1</div>", _head, flags=re.S)
_tail = re.sub(r"(<table>.*?</table>)", r"<div class='tw'>\1</div>", _tail, flags=re.S)
page = _head + _sep + _tail
(HERE / "index.html").write_text(page, encoding="utf-8")

# ------------------------------------------------------------------ crawler
refs, bad = {k: set() for k in T}, []
for k, (_, body) in T.items():
    for m in re.finditer(r"\[\[(\w+)(?:\|[^\]]+)?\]\]", body):
        (refs[k].add(m.group(1)) if m.group(1) in T else bad.append((k, m.group(1))))
unres_ref = sorted(set(re.findall(r"\?\?(\w+)\?\?", page)))
prose = re.sub(r"<!--GLOSS-->.*?<!--/GLOSS-->", "", page, flags=re.S)
reach = set(re.findall(r'href="#t-(\w+)"', prose)) | set(re.findall(r'href=\\"#t-(\w+)\\"', SET_JSON)); fr = list(reach)
while fr:
    k = fr.pop()
    for r in refs[k]:
        if r not in reach:
            reach.add(r); fr.append(r)
unreach = [k for k in T if k not in reach]
dead = [k for k in T if not refs[k]]
unres = len(bad) + len(unres_ref) + page.count("[[")
print(f"terms={len(T)} unresolved={unres} unreachable={len(unreach)} dead_end={len(dead)} {unreach} {dead} {bad} {unres_ref}")
sys.exit(0 if not unres and not unreach and not dead else 1)
