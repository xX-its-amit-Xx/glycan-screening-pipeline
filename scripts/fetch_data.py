"""Fetch public structures and curate the public glycan library. Skip-if-done (responses are cached).
  python scripts/fetch_data.py
Writes: data/glycan_library.csv, data/sources_checked.tsv, data/MANIFEST.tsv; PDB files to $GLYCAN_SCRATCH/raw."""
import sys, json, hashlib, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors
from glycanpipe import net
from glycanpipe.paths import DATA, RAW

PDB = {"5JHM": "Zika virus envelope protein E, 2.0 A crystal (target)",
       "1OKE": "Dengue 2 envelope protein E with n-octyl-beta-D-glucoside in the hinge pocket (positive control)"}
# PDB chemical-component glycans: monosaccharides and small oligosaccharides seen as ligands in PDB entries
CCD = ["GLC", "BGC", "GAL", "GLA", "MAN", "BMA", "NAG", "NDG", "NGA", "A2G", "FUC", "FUL", "SIA", "SLB", "XYP", "RAM",
       "BDP", "IDR", "IDS", "SGN", "KDN", "BOG"]
# Named glycans fetched from PubChem (host glycans relevant to flavivirus attachment: sialylated, fucosylated,
# blood-group, human-milk, glycosaminoglycan fragments)
PUBCHEM = ["lactose", "3'-sialyllactose", "6'-sialyllactose", "2'-fucosyllactose", "3-fucosyllactose",
           "lacto-N-tetraose", "lacto-N-neotetraose", "Lewis X trisaccharide", "Lewis a trisaccharide",
           "sialyl Lewis X", "blood group H antigen type 2", "blood group A trisaccharide",
           "blood group B trisaccharide", "heparin disaccharide", "chondroitin sulfate disaccharide",
           "hyaluronic acid disaccharide", "Man3GlcNAc2", "globotriose", "GM3 ganglioside oligosaccharide",
           "N-acetyllactosamine", "sucrose", "trehalose", "heparin disaccharide I-S", "heparin disaccharide III-S",
           "chondroitin disaccharide delta-di-4S", "dermatan sulfate disaccharide", "lacto-N-fucopentaose I", "sialyl Lewis a"]
sources = []


def log_source(place, query, result, status):
    sources.append((place, query, result, status))


def fetch_pdb():
    for pid, why in PDB.items():
        f = RAW / f"{pid.lower()}.pdb"
        if not f.exists():
            f.write_bytes(net.get(f"https://files.rcsb.org/download/{pid}.pdb", binary=True))
        log_source("RCSB PDB file server", pid, f"{f.stat().st_size} bytes; {why}", "fetched")


def ccd_rows():
    rows = []
    for c in CCD:
        try:
            d = json.loads(net.get(f"https://data.rcsb.org/rest/v1/core/chemcomp/{c}"))
            smi = d["rcsb_chem_comp_descriptor"].get("SMILES_stereo") or d["rcsb_chem_comp_descriptor"]["SMILES"]
            rows.append(dict(lib_id=f"CCD:{c}", name=d["chem_comp"]["name"], smiles=smi, source="RCSB PDB chemical component dictionary",
                             source_id=c, tier="pdb_ligand", licence="CC0 1.0 (wwPDB archive data)"))
        except Exception as e:
            log_source("RCSB chemcomp API", c, f"error {type(e).__name__}", "not fetched")
    log_source("RCSB chemcomp API", f"{len(CCD)} component ids", f"{len(rows)} returned a SMILES", "fetched")
    return rows


def pubchem_rows():
    rows, miss = [], []
    for n in PUBCHEM:
        q = n.replace("'", "%27").replace(" ", "%20")
        try:
            d = json.loads(net.get(f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{q}/property/SMILES,MolecularWeight,Title/JSON"))
            p = d["PropertyTable"]["Properties"][0]
            rows.append(dict(lib_id=f"PUBCHEM:{p['CID']}", name=p.get("Title", n), smiles=p["SMILES"], source="PubChem (PUG REST by name)",
                             source_id=str(p["CID"]), tier="pubchem_named", licence="NCBI public-domain record; see PubChem data-use policy"))
        except Exception:
            miss.append(n)
    log_source("PubChem PUG REST", f"{len(PUBCHEM)} names", f"{len(rows)} resolved; unresolved by name search: {miss}", "fetched")
    return rows


def glygen_rows():
    """GlyGen search (human glycans, N-linked or O-linked) -> GlyTouCan accession -> detail record with isomeric SMILES.
    Many registry entries are incompletely defined and carry no SMILES; we scan candidates until `take` have one."""
    rows = []
    for tag, gtype, lo, hi, take in (("small_N", "N-linked", 3, 6, 12), ("large_N", "N-linked", 7, 11, 10), ("small_O", "O-linked", 3, 6, 10)):
        body = {"mass": {"min": 500, "max": 4000}, "number_monosaccharides": {"min": lo, "max": hi},
                "glycan_type": gtype, "organism": {"organism_list": [{"id": 9606}], "operation": "or"}}
        lid = json.loads(net.post_json("https://api.glygen.org/glycan/search/", body))["list_id"]
        lst = json.loads(net.post_json("https://api.glygen.org/glycan/list/", {"id": lid, "offset": 1, "limit": 150, "sort": "hit_score", "order": "desc"}))
        got = scanned = 0
        for r in lst["results"]:
            if got >= take:
                break
            ac = r["glytoucan_ac"]
            scanned += 1
            try:
                d = json.loads(net.get(f"https://api.glygen.org/glycan/detail/{ac}/"))
            except Exception:
                continue
            smi = d.get("smiles_isomeric")
            if not smi:
                continue
            got += 1
            rows.append(dict(lib_id=f"GLYTOUCAN:{ac}", name=(d.get("iupac_condensed") or d.get("iupac") or ac)[:120], smiles=smi,
                             source="GlyGen API (GlyTouCan accession)", source_id=ac, tier=f"glygen_{tag}",
                             licence="GlyGen/GlyTouCan data: terms to be confirmed on the sites (see HELD-BACK.md)"))
        log_source("GlyGen API", f"human {gtype} glycans, {lo}-{hi} residues, top-scored first", f"scanned {scanned} records, {got} had a SMILES", "fetched")
    return rows


def probe_places():
    probes = [("Zenodo API", "https://zenodo.org/api/records?q=%22glycan%20array%22&size=1"),
              ("Zenodo API (library)", "https://zenodo.org/api/records?q=%22glycan%20library%22&size=1"),
              ("Hugging Face dataset search", "https://huggingface.co/api/datasets?search=glycan&limit=5"),
              ("GitHub search", "https://api.github.com/search/repositories?q=glycan+docking&per_page=3")]
    for place, url in probes:
        try:
            t = net.get(url)
            d = json.loads(t)
            n = d.get("hits", {}).get("total") if isinstance(d, dict) and "hits" in d else (d.get("total_count") if isinstance(d, dict) else len(d))
            log_source(place, url.split("?")[1][:60], f"{n} records returned; listed, not ingested", "searched, not ingested")
        except Exception as e:
            log_source(place, url, f"error {type(e).__name__}", "not found by this query / unreachable")
    log_source("Consortium for Functional Glycomics (glycan array data)", "robots.txt reachable; guessed resource URL returned 404",
               "array data NOT fetched: not found by this one URL probe, and array data carry the consortium's own terms", "not fetched")
    log_source("GlyTouCan registry (direct)", "not queried directly; accessions are read through GlyGen's API", "n/a", "indirect")


def main():
    fetch_pdb()
    rows = ccd_rows() + pubchem_rows() + glygen_rows()
    probe_places()
    keep, seen = [], {}
    for r in rows:
        m = Chem.MolFromSmiles(r["smiles"])
        if m is None:
            continue
        ik = Chem.MolToInchiKey(m)
        if ik in seen:
            continue
        seen[ik] = 1
        r.update(inchikey=ik, mw=round(Descriptors.MolWt(m), 2), heavy=m.GetNumHeavyAtoms(), n_rot=rdMolDescriptors.CalcNumRotatableBonds(m),
                 hbd=rdMolDescriptors.CalcNumHBD(m), hba=rdMolDescriptors.CalcNumHBA(m),
                 charge=Chem.GetFormalCharge(m), n_stereo=len(Chem.FindMolChiralCenters(m, includeUnassigned=True)))
        keep.append(r)
    df = pd.DataFrame(keep)
    df.to_csv(DATA / "glycan_library.csv", index=False)
    pd.DataFrame(sources, columns=["place", "query", "result", "status"]).to_csv(DATA / "sources_checked.tsv", sep="\t", index=False)
    man = [(p.name, p.stat().st_size, hashlib.sha256(p.read_bytes()).hexdigest()) for p in sorted(RAW.glob("*.pdb"))]
    pd.DataFrame(man, columns=["file", "bytes", "sha256"]).to_csv(DATA / "MANIFEST.tsv", sep="\t", index=False)
    print(f"library: {len(df)} unique glycans of {len(rows)} fetched; by tier: {df.tier.value_counts().to_dict()}")


if __name__ == "__main__":
    main()
