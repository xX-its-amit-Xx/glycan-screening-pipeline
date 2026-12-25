"""Static narrative content for the dashboard (numbers are inserted by build.py from results/)."""
HYP = [
 ("A bivalent heparin-mimetic of defined length that bridges the two monomers of the E dimer",
  "Joins: the SPR report that Zika E prefers 8-18-saccharide heparin chains [kim2017] + the report of a basic patch beside the fusion loop of the juxtaposed monomer [dai2016] + our [[site_choice|charge-cluster site]]. If one monomer's patch and its neighbour's patch are ~30-50 A apart, a chain of fixed length could grip both, which would explain the length preference.",
  "Measure the distance between the two patches in the dimer model; dock and run MD with 4-, 8- and 12-mer sulfated chains; then test synthetic fixed-length oligomers by SPR.", "Needs a trusted dimer model of the virion-surface arrangement and a glycan force field (time and tooling); the experimental papers disagree on whether heparin binds at all [[heparin_debate]]."),
 ("A pH switch: the sulfated-glycan site tightens in the acidic compartment where flaviviruses fuse",
  "Joins: histidine pKa near 6 + [[protonation]] + flavivirus fusion at low pH. If His residues near the patch become positive at pH 5.5, the site gains charge exactly where entry happens.",
  "Constant-pH MD (or docking at pH 5.5 vs 7.4 protonation states) of 5JHM; SPR at both pH values.", "Constant-pH MD is specialised and slow; most docking studies fix one pH."),
 ("Self-masking: the missing glycan loop of E may fold back onto the hinge pocket",
  "Joins: residues 147-161 (which carry the single N-glycan) are absent from 5JHM + the hinge pocket's hydrophobic floor + cofolding models. A glycan attached at the loop could cover the pocket in the intact virion.",
  "Model the loop and its N-glycan by cofolding; run MD; measure pocket occupancy by the glycan's own residues.", "Disordered loops are skipped by default; N-glycan modelling needs glycan-aware tools."),
 ("Mirror-image glycans (L-sugars) as protease- and glycosidase-proof decoys",
  "Joins: our [[mirror_control]] (an open question; our control was inconclusive) + the fact that natural enzymes are chirality-specific. If a mirror sugar still binds, it could be a long-lived decoy.",
  "Dock mirror glycans at both sites (done as a control here); then synthesise one pair and compare binding and stability.", "Mirror sugars are expensive; nobody builds them without a prior hint they bind."),
 ("Thermodynamic linkage between the two sites",
  "Joins: the [[cofactor_swap|competitor swap]] result + enzymology's linkage theory. A glycan at the basic patch may raise or lower affinity at the hinge pocket through the dimer interface (allostery).",
  "Run the swap in both directions; confirm with MD contact changes; test with double-ligand SPR.", "Each direction doubles the work and few people expect a sugar to act allosterically on a viral glycoprotein."),
 ("A sulfation-code scan: enumerate all sulfation patterns of a heparin tetrasaccharide",
  "Joins: the library's 4 sulfated entries + relative free-energy calculations [[abfe_rbfe]]. A tetrasaccharide has dozens of patterns; a ladder of one-sulfate edits is exactly what RBFE does well.",
  "Enumerate with RDKit, dock, re-score, then RBFE on the 10 best edges.", "Needs a glycan force field and many GPU-days; the experimental ground truth is disputed."),
 ("Pan-flavivirus glycan signature for first-line defence proteins",
  "Joins: the dengue and Zika hinge pockets are homologous (alignment in results/sites.json) + the aim of engineering synthetic immune proteins. Dock one library against E from dengue, West Nile, yellow fever; keep glycans that score across all.",
  "Repeat site transfer with the other E structures; rank by consensus; test by SPR against each E.", "Cross-virus comparisons are rarely run on one fixed glycan library with one fixed protocol."),
 ("Fix the toy rescoring with an ML ligand-strain term",
  "Joins: the over-reward of charge in our solvent-free toy score [[charge_blind]] + [[ml_potential|machine-learned potentials]] that are accurate for organic molecules. Penalise a pose by the ligand's strain energy and add a learned desolvation correction.",
  "Compute ML-potential strain for every docked pose; check whether the rank of sulfated glycans moves toward the experimental order.", "ML potentials for sulfates and glycans are young; benchmarks on sugar-protein complexes are thin."),
 ("Active learning for the screening queue",
  "Joins: the cost ladder docking << MM-GBSA << metadynamics << FEP + an acquisition rule (expected improvement). Spend the next expensive calculation on the glycan whose rank is most uncertain across seeds.",
  "Use the seed spread (results/seed_repeat.json) as the uncertainty; simulate on our own screen to see whether it beats ranking by score alone.", "Needs honest uncertainties at every tier; most pipelines run a fixed funnel instead."),
 ("Use the engine's disagreement as the signal",
  "Joins: the rank shifts between charge-blind and charge-aware scoring. Glycans that move most are exactly those where the physics term matters; test those first by experiment, because they discriminate the two scoring philosophies.",
  "Pick the 5 biggest risers and 5 biggest fallers for SPR with negative controls.", "Method comparisons usually report overall correlation, not which molecules to test."),
]
ASSUME = [
 ("Protonation", "pH 7.4, acids ionised", "pH 5.5 (endosome) would add positive histidines and change the charge-aware ranks", "Extracellular first contact happens near neutral pH"),
 ("Site", "Dengue pocket transferred by alignment; Lys/Arg cluster", "Blind whole-surface docking; cofolding", "Cheap, interpretable, but both are hypotheses"),
 ("Receptor", "One chain (A), rigid, hydrogens by PDBFixer", "A+B dimer, MD snapshot ensemble, other PDB entries", "A dimer or a moving receptor could open or close the site"),
 ("Scoring", "Vina-style functional form re-implemented, weights typed from memory, then checked against the paper's Table 1 (all six match)", "Real Vina / smina / gnina; Vina-Carb", "A typo in a weight changes ranks. Not validated against the program"),
 ("Ligand flexibility", "Rigid conformers (60) of each glycan", "Flexible-ligand search", "Glycosidic torsions are only sampled through the ensemble"),
 ("Search", "64 random restarts, 1 seed for the main screen", "More restarts, more seeds", "Seed noise is measured in results/seed_repeat.json"),
 ("Size window", "<= 60 heavy atoms", "All shipped glycans (one of the 45 exceeds 60 heavy atoms), fragment growing", "Large N-glycans are excluded, so no conclusion covers them"),
 ("Charges for rescoring", "Gasteiger, hydrogens folded into heavy atoms, Amber ff14SB for the protein", "RESP/AM1-BCC charges, GLYCAM charges", "Gasteiger charges for sulfates are crude"),
 ("Solvent in rescoring", "None; dielectric 4r", "Generalised Born or Poisson-Boltzmann", "Over-rewards charge; real MM-GBSA adds the penalty"),
 ("Implicit-solvent MD", "Not completed (1 ps attempt timed out)", "Explicit water, 100+ ns, glycan force field", "No MD result is claimed"),
 ("Ranking by best pose", "Best pose per glycan", "Boltzmann average over poses", "A glycan with many near-equal poses is under-credited"),
]
VIEWS = {
 "generalist": """<h2>How do our bodies' sugar-reading proteins work, and can we copy them?</h2>
<p>Every cell and every virus is covered in sugar chains ([[glycan|glycans]]). Some of our immune proteins ([[lectin|lectins]]) read those chains like barcodes and flag invaders. If we understand exactly how they grip sugar, we may later build synthetic versions: a first line of defence that could be boosted, or given to people whose immune systems are weak, as a preventative.</p>
<p>This project shows the <b>method</b>, step by step, on a different protein: the outer coat protein of the Zika virus ([[zika_e]]). We built a small public library of sugars, asked a computer to place each in a pocket on the protein ([[docking]]), then re-scored them with a second, charge-aware method, and tested the whole thing against a case where the right answer is known ([[positive_control]]). What we learned, honestly: the first scorer has no term for electric charge ([[charge_blind]]); we expected it to mis-rank the charged sugars, but at the basic patch it still put a sulfated sugar first, and the two scorers disagreed mainly on the rest of the list. A mirror-image control was <b>inconclusive</b>: no detectable difference at this noise level, which neither shows nor rules out that the score sees handedness. And we did <b>not</b> show that any sugar binds Zika: the experimental literature itself disagrees ([[heparin_debate]]).</p>""",
 "scientist": """<h2>An open, end-to-end protein-glycan screening reference with a settings table for every stage</h2>
<p>Target: Zika E (5JHM, 2.0 A; residues 147-161 unmodelled), sites by homology transfer from dengue E-BOG (1OKE) and a Lys/Arg cluster ([[site_choice]]). Library: 45 deduplicated glycans from PDB components and PubChem (31 further GlyGen/GlyTouCan-derived glycans are withheld because their licence is unverified). Docking: a Vina-form toy engine ([[vina_score]]; no Vina/smina/gnina installed), validated by [[positive_control]] re-docking and the [[mirror_control]]. Rescoring: toy charge-aware MM ([[charge_blind]]); an OpenMM [[mmgbsa|MM-GBSA]] interface calculation is coded but did not finish here. [[bpmd]], [[md]] at production scale, [[lambda_fep]] and [[dft]] are documented with recommended settings, commercial equivalents and sources (read tags: <b>no paper was read in full</b>).</p>
<p>Limits: glycan force fields absent here; ranks are hypotheses; the experimental record on Zika E-heparin conflicts ([[heparin_debate]]).</p>""",
 "engineer": """<h2>A tested, seeded Python package: one command, every number</h2>
<p><code>pip install -r requirements.txt &amp;&amp; make all</code> (CPU only, &le;4 workers; set <code>GLYCAN_SCRATCH</code>). Modules: <code>prep</code> (PDBFixer + RDKit ETKDG), <code>scoring</code> (grid maps, [[grid_map]]), <code>dock</code> (always runs the bundled TOY docker; it lists any real engine found on PATH as installed_but_not_called and never calls it; every output carries the engine label), <code>toy_mm</code>, <code>mmgbsa</code> (OpenMM), <code>metad_toy</code>, <code>fep_toy</code> (BAR unit-tested on a solvable system), <code>jobs</code> (writes GROMACS/PLUMED/gmx_MMPBSA/Psi4/xtb/Slurm inputs). 14 tests; skip-if-done scripts; data fetched via documented APIs with a caching client.</p>
<p>Gotcha: a Vina-form score has no electrostatics ([[charge_blind]]) and is confounded by ligand size ([[size_bias]]); the registry returns SMILES for only a fraction of glycans.</p>""",
}
