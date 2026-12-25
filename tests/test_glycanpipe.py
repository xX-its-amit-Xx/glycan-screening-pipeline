import sys, json
from pathlib import Path
import numpy as np
import pandas as pd
import pytest
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from glycanpipe import scoring, prep, fep_toy, metad_toy, toy_mm, jobs, dock
from glycanpipe.knowledge_lit import LIT
from glycanpipe.knowledge_settings import S
from glycanpipe.knowledge_stages import STAGES


def test_vina_terms_shape():
    d = np.array([-1.0, 0.0, 0.5, 3.0])
    none = np.zeros(4, bool)
    e = scoring.pair_terms(d, none, none)
    assert e[0] > e[1]            # overlap is penalised (repulsion) relative to contact
    assert e[1] < 0 and e[2] < 0 and e[3] < 0   # attractive at contact and at mid range
    hb = scoring.pair_terms(np.array([-0.8, 0.5]), none[:2], np.ones(2, bool))
    base = scoring.pair_terms(np.array([-0.8, 0.5]), none[:2], none[:2])
    assert hb[0] < base[0] and hb[1] == pytest.approx(base[1])   # hydrogen bond helps only when surfaces touch


def test_sialic_acid_is_ionised_at_ph74():
    m = prep.protonate_ligand("CC(=O)N[C@@H]1[C@H](C[C@@](O[C@H]1[C@@H]([C@@H](CO)O)O)(C(=O)O)O)O")
    assert sum(a.GetFormalCharge() for a in m.GetAtoms()) == -1
    m2 = prep.protonate_ligand("CC(=O)N[C@@H]1[C@H](C[C@@](O[C@H]1[C@@H]([C@@H](CO)O)O)(C(=O)O)O)O", pH=2.0)
    assert sum(a.GetFormalCharge() for a in m2.GetAtoms()) == 0


def test_sulfate_is_ionised():
    m = prep.protonate_ligand("OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1OS(=O)(=O)O")
    assert sum(a.GetFormalCharge() for a in m.GetAtoms()) == -1


def test_conformers_exist_for_a_glycan():
    m = prep.protonate_ligand("OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O")
    m, cids = prep.make_conformers(m, n=10)
    assert len(cids) >= 3


def test_bar_recovers_known_free_energy():
    r = fep_toy.estimate(1.0, 4.0, n=4000, seed=3)
    assert abs(r["bar"] - r["exact"]) < 0.08
    assert abs(r["zwanzig"] - r["exact"]) < 0.15


def test_zwanzig_is_biased_for_large_perturbation_while_bar_is_not():
    errs_z, errs_b = [], []
    for s in range(5):
        r = fep_toy.estimate(1.0, 40.0, n=500, seed=s)
        errs_z.append(abs(r["zwanzig"] - r["exact"])); errs_b.append(abs(r["bar"] - r["exact"]))
    assert np.mean(errs_b) < np.mean(errs_z)


def test_metadynamics_toy_crosses_barrier_and_wt_hills_shrink():
    tr0, _, _ = metad_toy.run(height=0.0, n_steps=20000)
    assert metad_toy.crossings(tr0) == 0                       # unbiased run is stuck behind an ~8 kT barrier
    tr, hc, hh = metad_toy.run(height=0.3, bias_factor=8.0, n_steps=30000, seed=1)
    assert metad_toy.crossings(tr) >= 1
    assert hh[-1] < hh[0]                                      # well-tempered: hills shrink


def test_opposite_charges_attract_in_toy_mm():
    prot = (np.array([[0.0, 0.0, 0.0]]), np.array([1.0]), np.array([3.0]), np.array([0.0]))
    e_neg = toy_mm.interaction_energy(prot, np.array([[4.0, 0, 0]]), np.array([-1.0]), np.array([3.0]), np.array([0.0]))
    e_pos = toy_mm.interaction_energy(prot, np.array([[4.0, 0, 0]]), np.array([1.0]), np.array([3.0]), np.array([0.0]))
    assert e_neg < 0 < e_pos


def test_engine_report_is_always_toy():
    # dock.py never calls a real engine, so the label must never claim one, whatever is installed
    r = dock.engine_report()
    assert r["is_real_engine"] is False
    assert "toy" in r["engine_used"] and "NOT AutoDock Vina" in r["engine_used"]
    assert "installed_but_not_called" in r


def test_library_is_unique_and_has_provenance():
    f = ROOT / "data" / "glycan_library.csv"
    if not f.exists():
        pytest.skip("run scripts/fetch_data.py first")
    d = pd.read_csv(f)
    assert d.inchikey.is_unique and d.smiles.notna().all()
    assert d.source.notna().all() and d.licence.notna().all() and d.source_id.notna().all()
    assert len(d) >= 40  # 45 shipped (31 unverified-licence rows stripped)


def test_settings_cite_known_sources_and_cover_every_stage():
    import re
    for r in S:
        for k in [x for x in re.split(r"[;, ]+", r["src"]) if x]:
            assert k in LIT, (r["parameter"], k)
        assert r["basis"].split(" ")[0].split(";")[0] in {"PUBLISHED-ABSTRACT", "METHOD-CONVENTION", "SOFTWARE-DOC", "OURS", "OURS-STARTING-POINT"}, r["basis"]
    stages_in_settings = {re.match(r"S\d+", r["stage"]).group(0) for r in S}
    missing = {s["id"] for s in STAGES} - stages_in_settings
    assert missing == set(), missing
    assert all(v["read"] in {"ABSTRACT", "EXISTS", "NOT READ"} or v["read"].startswith("FULL") for v in LIT.values())


def test_no_entry_is_claimed_full_text_except_pdb_files_and_trott():
    assert all(not (v["read"].startswith("FULL") and not (k.startswith("pdb") or k == "trott2010")) for k, v in LIT.items())


def test_job_files_written(tmp_path):
    names = jobs.write_all(tmp_path)
    assert "plumed_bpmd.dat" in names and (tmp_path / "md.mdp").read_text().count("dt = 0.002") == 1


def test_positive_control_result_if_present():
    f = ROOT / "results" / "redock_bog_1oke.json"
    if not f.exists():
        pytest.skip("run scripts/run_redock.py")
    d = json.load(open(f))
    assert d["best_rmsd"] < 4.0 and len(d["poses"]) >= 3
    assert d["engine"]["is_real_engine"] is False and "toy" in d["engine"]["engine_used"]
    assert "crystal_pose_relaxed_score" in d and "displaced_box_4A" in d      # atom-order-corrected control


def test_coordinates_follow_the_ligand_atom_order_not_the_file_order():
    # regression test for the atom-order bug: a molecule with shuffled atom order must give coordinates in the reference order
    import numpy as np
    from rdkit import Chem
    from rdkit.Chem import AllChem
    ref = Chem.AddHs(Chem.MolFromSmiles("OCC1OC(O)C(O)C(O)C1O"))
    AllChem.EmbedMolecule(ref, randomSeed=1)
    ref = Chem.RemoveHs(ref)
    perm = list(np.random.default_rng(0).permutation(ref.GetNumAtoms()))
    shuf = Chem.RenumberAtoms(ref, [int(i) for i in perm])
    got, order = prep.coords_in_ligand_order(ref, shuf)
    assert np.allclose(got, ref.GetConformer().GetPositions(), atol=1e-6)
    assert not np.array_equal(shuf.GetConformer().GetPositions(), ref.GetConformer().GetPositions())


def test_mirror_script_inverts_every_tetrahedral_tag():
    import importlib.util
    spec = importlib.util.spec_from_file_location("run_mirror", ROOT / "scripts" / "run_mirror.py")
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    from rdkit import Chem
    smi = "C([C@@H]1[C@H]([C@@H]([C@H]([C@H](O1)O)O)O)O)O"
    a, b = Chem.MolFromSmiles(smi), Chem.MolFromSmiles(m.mirror_smiles(smi))
    assert Chem.MolToSmiles(a) != Chem.MolToSmiles(b)
    assert Chem.MolToInchiKey(a).split("-")[0] == Chem.MolToInchiKey(b).split("-")[0]       # same connectivity, opposite handedness


def test_every_published_result_row_is_a_shipped_glycan():
    # licence rule: no GlyGen-derived glycan (withdrawn from the library) may appear in any results table
    import pandas as pd
    lib = set(pd.read_csv(ROOT / "data" / "glycan_library.csv").lib_id)
    for name in ("screen_hinge_pocket", "screen_kr_patch", "screen_hinge_pocket_cofactor", "rescoring", "mirror_control", "cofactor_swap"):
        f = ROOT / "results" / f"{name}.csv"
        if f.exists():
            assert set(pd.read_csv(f).lib_id) <= lib, name
            assert "engine" in pd.read_csv(f).columns, name
    assert not any(l.startswith("GLYTOUCAN") for l in lib)


def test_withdrawn_phrases_absent_everywhere():
    """The mirror control is inconclusive; the withdrawn over-readings must not reappear in any shipped text."""
    banned = ["does not reliably tell", "is not seeing chirality", "what a score blind to handedness would give"]
    for rel in ("README.md", "docs/FINDINGS.md", "docs/SETTINGS.md", "dashboard/index.html", "dashboard/content.py", "dashboard/terms.py", "settings/recommended_settings.csv"):
        txt = (ROOT / rel).read_text(encoding="utf8")
        for b in banned[:3]:
            if rel == "docs/FINDINGS.md" and b == "does not reliably tell":
                continue                         # FINDINGS quotes the withdrawn phrase once, labelled as withdrawn
            assert b not in txt, (rel, b)

