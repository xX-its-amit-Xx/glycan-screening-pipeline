"""Recommended settings, per stage. Columns: stage, parameter, open default (what this repo recommends and uses), commercial equivalent
(documented by name only; no commercial output, code or key is shipped), when to change, why (mechanism), basis, sources.
BASIS says how much to trust the row:
  PUBLISHED-ABSTRACT: a statement in an abstract read in this build
  METHOD-CONVENTION: widely taught practice; the primary source was NOT read in this build (src lists the pointer)
  SOFTWARE-DOC: what the program's own documentation says, from the builder's memory, NOT re-read here
  OURS: a starting value chosen by reasoning; calibrate it on your own controls
Nothing in this table was read in FULL from a paper. The `commercial` column is the builder's recollection of public documentation and is unverified. The `verified` column is `no` unless a source row says otherwise. Where a number is quoted from a program's default, check the current manual."""
S = []
def row(stage, param, open_default, commercial, change, why, basis, src=""):
    S.append(dict(stage=stage, parameter=param, open_default=open_default, commercial=commercial, when_to_change=change, why=why, basis=basis, src=src))

# ------------------------------------------------------------------ S0/S1 library and target
row("S0", "Protonation pH", "7.4; carboxylates (sialic, uronic acids) and sulfates anionic", "LigPrep / Epik, pH 7 +/- 2 (typical)",
    "Use 5.5-6.0 to model the endosome, where flavivirus E changes shape", "Sialic acid pKa is about 2.6 and sulfate esters are below 1, so both carry -1 at any pH above ~4; that charge is what a positive patch recognises",
    "METHOD-CONVENTION", "")
row("S0", "Anomer and stereochemistry", "Keep source stereo; enumerate alpha and beta at an unspecified reducing end", "LigPrep stereoisomer generation",
    "Always if the reducing end is free (it mutarotates in water)", "A pocket usually selects one anomer; the wrong one puts the 1-OH where the protein has a hydrogen-bond donor", "METHOD-CONVENTION")
row("S0", "Size window for classical docking", "<= 6 monosaccharides, <= ~15 rotatable bonds (our library cut: <= 60 heavy atoms)", "Glide SP/XP; flexible-ligand limits in the manual",
    "Larger glycans: grow from docked fragments, or use cofolding then refine with MD", "Each rotatable bond multiplies the search space; glycosidic torsions are coupled and have few allowed wells", "OURS; see nivedha2016 for glycosidic-torsion docking", "nivedha2016")
row("S0", "De-duplication key", "InChIKey; keep a tier column for provenance", "-", "When anomer-agnostic matching is wanted, compare the first 14 characters (connectivity block)", "Different sources write the same sugar with different atom order; InChIKey is canonical", "OURS")
row("S1", "Structure choice", "Highest resolution; check for gaps near the site; prefer an entry with a ligand in the site", "Maestro structure selection",
    "If the site residues are missing (5JHM lacks 147-161), use another entry or a cofolding model for that loop", "Docking into a missing loop is docking into empty space", "OURS", "pdb5jhm")
row("S1", "Site definition", "Homology transfer of a crystal ligand (sequence alignment, then C-alpha superposition, 4 A outlier trimming); plus a basic-residue cluster for sulfated glycans", "Glide receptor grid from a ligand or SiteMap",
    "Use a blind box over the whole surface only when nothing else is known, and then raise exhaustiveness", "Pocket geometry is conserved more than sequence; electrostatics steers anionic glycans", "OURS", "dai2016; pdb1oke")
row("S1", "Search box size", "22 A cube, 0.5 A grid", "Glide inner box ~10 A + outer box ~20 A (typical)", "Grow to cover the whole patch for a trisaccharide (an extended trisaccharide spans ~15-20 A); shrink for a monosaccharide", "A box much larger than the ligand span wastes samples; one smaller than the ligand clips it", "OURS")

# ------------------------------------------------------------------ S2 preparation
row("S2", "Hydrogens", "PDBFixer, pH 7.4", "Protein Preparation Wizard (PROPKA, pH 7.4 default)", "Re-assign histidines and Asp/Glu by hydrogen-bond network when a site sits on one; use 5.5-6 for endosomal state", "Heavy-atom crystal structures carry no hydrogens; hydrogen-bond direction depends on them", "METHOD-CONVENTION", "sastry2013")
row("S2", "Crystallographic waters", "Delete all; re-add by hand only waters that bridge protein and a bound ligand in a holo structure", "Prep Wizard: delete beyond 5 A of ligands (typical)", "Keep bridging waters when the ligand is a sugar: water-mediated hydrogen bonds are common in carbohydrate recognition", "A water that touches the ligand and two protein atoms behaves like part of the protein", "METHOD-CONVENTION")
row("S2", "Missing atoms and loops", "Rebuild side-chain atoms; do not model missing loops", "Prime loop and side-chain refinement", "If a missing loop borders the site, model it by cofolding and re-check the pose", "An invented loop can create or erase the pocket", "OURS")
row("S2", "Restrained minimisation", "Heavy atoms restrained (k ~ 1000 kJ/mol/nm^2), stop when heavy-atom RMSD to input reaches ~0.3 A", "Prep Wizard: converge to 0.3 A RMSD (typical)", "Looser for low-resolution structures", "Relieves clashes from hydrogen placement without moving the experiment's atoms", "METHOD-CONVENTION", "sastry2013")
row("S2", "Ligand conformers", "ETKDG v3, 60-150 conformers, MMFF relaxation, 0.5 A pruning", "LigPrep + ConfGen", "More for larger glycans (150+); check that both ring puckers of uronic acids appear", "Rigid-conformer docking is only as good as the ensemble", "OURS")
row("S2", "Protein force field choice (for later stages)", "ff14SB (Amber) or CHARMM36m; keep the glycan force field from the same family", "OPLS4 (all-in-one)", "Never mix families without a reason", "Force fields are tuned as a set: charges, torsions and water model co-adapt", "METHOD-CONVENTION", "maier2015; kirschner2008; guvench2011; lu2021")

# ------------------------------------------------------------------ S3 docking
row("S3", "Exhaustiveness", "32 (Vina default is 8)", "Glide SP -> XP", "64+ for ligands with > 10 rotatable bonds or boxes > 25 A; 8 only for a quick look", "More independent searches = a better chance of finding the global minimum of a rugged score", "SOFTWARE-DOC", "eberhardt2021")
row("S3", "Number of poses / energy range", "20 poses, energy range 4 kcal/mol", "Glide: poses per ligand", "Fewer when ranking thousands; more when you will cluster", "Glycans have many near-degenerate poses; keep enough to see them", "SOFTWARE-DOC", "eberhardt2021")
row("S3", "Seeds", ">= 3 independent seeds; report the spread", "-", "Never fewer", "A single seed cannot show search noise; our toy engine's repeatability is measured in results/seed_repeat.json", "OURS")
row("S3", "Scoring function", "Vina (default) as baseline; add Vina-Carb for oligosaccharides; gnina CNN rescoring as second opinion", "Glide SP/XP GlideScore", "Use Vina-Carb whenever the ligand has >= 2 residues", "Abstract: adding a glycosidic-torsion term raised acceptable top-5 poses from 55% to 74% in 101 complexes", "PUBLISHED-ABSTRACT", "nivedha2016")
row("S3", "Charge handling", "Vina has NO electrostatic term: do not rank sulfated or sialylated glycans on docking score alone", "GlideScore includes electrostatics", "Always add a charge-aware rescoring stage (S4) for anionic glycans", "A score blind to charge cannot see that a Lys/Arg patch attracts a sulfate; our toy demonstration in results/rescoring.csv shows the rank change", "OURS (and measured here)")
row("S3", "Receptor flexibility", "Rigid receptor, then ensemble from MD snapshots", "Induced Fit Docking (refines residues near the ligand; radius is a user setting)", "Use IFD-style flexibility when side chains clash with every pose or when apo/holo differ", "Sugar pockets often close on the ligand (induced fit)", "SOFTWARE-DOC; METHOD-CONVENTION", "li2025")
row("S3", "Pose success criterion", "Heavy-atom RMSD <= 2 A to a crystal pose, top-1 and top-5 both reported", "-", "Use a stricter 1.5 A (or per-ring RMSD) for glycans whose reducing end matters", "A glycan can have 2 A RMSD overall while a ring is flipped", "METHOD-CONVENTION")
row("S3", "Positive control", "Re-dock a crystal ligand in the same protein family first (here: BOG into dengue E, 1OKE)", "Same", "Before every new target", "If the engine cannot recover a known pose, its ranking of unknowns means nothing", "OURS (measured: results/redock_bog_1oke.json)", "pdb1oke")

# ------------------------------------------------------------------ S4 cofolding / generative
row("S3b", "Cofolding pose generation (new stage)", "AlphaFold 3 / Boltz-1,2 / Chai-1: >= 5 seeds x 5 samples; keep ranking by model confidence, then verify torsions", "-", "Use when no site is known or the glycan is large", "These models learn from deposited complexes; a novel glycan or site is outside the training data", "OURS", "abramson2024; wohlwend2024; passaro2025")
row("S3b", "Generative docking", "DiffDock: 10-40 samples then confidence ranking; always minimise the result", "-", "Do not trust ranking on novel pockets without a positive control", "Diffusion samplers produce plausible poses but can break covalent geometry, so clean them with force-field minimisation", "OURS", "corso2023")

# ------------------------------------------------------------------ S4 MM-GBSA
row("S4", "Generalised Born model", "GBn2 (OpenMM igb 8 equivalent) or OBC2; salt 0.15 M", "Prime MM-GBSA: VSGB 2.0 solvation with OPLS force field (typical)", "Test GBn2 vs OBC2 on your controls; use PB for a final check on charged sites", "GB approximates the water reaction field; charged, buried groups are where it errs most", "METHOD-CONVENTION", "genheden2015; valdes2021")
row("S4", "Internal (solute) dielectric", "1 as default; 2-4 for highly charged or metal-containing sites", "Prime exposes a dielectric option", "Tune on controls: raise it when the score is dominated by a few charge-charge terms", "A low solute dielectric exaggerates salt bridges; real proteins polarise and relax", "METHOD-CONVENTION", "genheden2015")
row("S4", "Snapshots", "100-500 frames from the last 5-10 ns of >= 3 replicas of each pose", "Prime default is one minimised structure per pose", "Single minimised structure only for a first-pass filter of hundreds of poses", "Averaging over a trajectory tames the noise of any one structure", "METHOD-CONVENTION", "genheden2015")
row("S4", "Trajectory protocol", "One trajectory (complex only) with receptor and ligand cut out", "-", "Separate trajectories when the ligand changes shape a lot on binding", "Single-trajectory cancels most bonded-energy noise; separate ones capture strain but are noisier", "METHOD-CONVENTION", "genheden2015")
row("S4", "Entropy", "Omit for ranking; if included, interaction entropy (not normal modes) with error bars", "Prime omits it", "Include only when comparing glycans of very different flexibility, and say so", "Sugar binding often costs rotational entropy; omitting it ranks flexible glycans too well", "METHOD-CONVENTION", "genheden2015")
row("S4", "Flexible region (the 'window')", "Receptor residues within 5-8 A of the pose relax; the rest are frozen (in snapshot MM-GBSA, everything moves)", "Prime MM-GBSA: residues within a user-set radius are flexible", "Enlarge until the ranking stops changing. The word 'window' is used for several things in this field (a radius of flexible residues, a width of a sampled range, a time slice); we always state which", "A larger region lets the protein adapt (better) but adds noise from distant motion (worse)", "OURS")
row("S4", "Per-residue decomposition", "Always run on the top poses", "Prime per-residue breakdown", "-", "Turns one number into a list of residues; the input to S10", "METHOD-CONVENTION", "valdes2021")

# ------------------------------------------------------------------ S5 BPMD
row("S5", "Collective variable", "Ligand heavy-atom RMSD to the starting pose after fitting on pocket C-alpha atoms", "BPMD in Desmond/Schrodinger: ligand RMSD bias", "Add glycosidic torsions (phi, psi) for oligosaccharides", "One number that says 'has the ligand left the docked pose?' is cheap to bias and easy to read", "METHOD-CONVENTION", "clark2016; fusani2020")
row("S5", "Hill height", "~0.05 x kT per hill to start (~0.12 kJ/mol at 300 K); calibrate", "BPMD built-in setting (not reproduced here)", "Raise if the ligand never leaves in 10 replicas of a known-false pose; lower if even true poses leave", "Hills fill the well slowly enough for the system to relax between deposits; too tall = forced escape", "OURS (metadynamics rule of thumb: height well below kT)", "laio2002; barducci2008")
row("S5", "Hill width", "About 1/3 to 1/2 of the CV's standard deviation in a short unbiased run (RMSD: ~0.2-0.5 A)", "built-in", "Narrower for fine pose discrimination", "A hill much wider than the CV fluctuation smears out the pose it should resolve", "METHOD-CONVENTION", "laio2002; barducci2008")
row("S5", "Deposition stride", "1-2 ps", "built-in", "Longer if the CV relaxes slowly (large glycans)", "Hills must be dropped slower than the CV equilibrates", "METHOD-CONVENTION", "plumed2019")
row("S5", "Well-tempered bias factor", "5-10 for a stability test (our toy shows it matters: results/metad_scan.csv)", "-", "Higher for free-energy surfaces; lower for pass/fail tests", "The bias factor sets how far above the barrier the bias is allowed to push", "METHOD-CONVENTION", "barducci2008")
row("S5", "Duration and replicas", ">= 10 replicas x 10 ns per pose is the usual scale; start with 5 x 5 ns and extend where scores are close", "BPMD default is ten short runs per pose (details NOT READ)", "More replicas when poses are tied; they cost linearly", "Escape time is random; only the distribution across replicas is meaningful", "SOFTWARE-DOC", "clark2016")
row("S5", "Readout and decision", "Two numbers per pose: mean CV (how far it drifts) and contact persistence; compare to known true and false poses", "BPMD composite score (weights per the paper; NOT reproduced here)", "Recalibrate per target: there is no universal cutoff", "Scores are only meaningful relative to controls run in the same system", "OURS", "clark2016; li2025")

# ------------------------------------------------------------------ S6 MD
row("S6", "Protein/glycan force field", "ff14SB (or ff19SB with OPC) + GLYCAM06j-1; or CHARMM36m + CHARMM carbohydrate", "OPLS4 (Desmond)", "Match what your control complexes were validated with", "Glycan hydroxyl rotamers and ring puckers depend on the force field's torsion terms", "METHOD-CONVENTION", "kirschner2008; guvench2011; maier2015")
row("S6", "Water and ions", "TIP3P with GLYCAM/ff14SB; OPC with ff19SB; 0.15 M NaCl; >= 1.0 nm padding", "SPC/TIP3P in Desmond (typical)", "Use the water model the force field was fitted with", "Water competes with sugar hydroxyls for protein hydrogen bonds; wrong water = wrong competition", "METHOD-CONVENTION")
row("S6", "Electrostatics and cutoff", "PME, real-space cutoff 1.0 nm (CHARMM: 1.2 nm with force switching 1.0-1.2)", "PME default", "Follow the force field's recommendation", "Truncated electrostatics distort charged-glycan binding", "METHOD-CONVENTION")
row("S6", "Time step", "2 fs with H-bond constraints; 4 fs with hydrogen-mass repartitioning", "Desmond RESPA multiple time step", "Back to 2 fs if instabilities appear around sulfates", "The fastest motion is the O-H stretch; constraining it lets the step double", "METHOD-CONVENTION")
row("S6", "Thermostat / barostat", "Langevin 300 K (310 K physiological), 1 ps^-1 friction; Monte Carlo barostat 1 bar", "Nose-Hoover / MTK", "-", "Any of them samples the right ensemble if used correctly; Langevin is simple and robust", "METHOD-CONVENTION", "eastman2023")
row("S6", "Equilibration", "Minimise, 100 ps NVT with heavy-atom restraints, 1 ns NPT releasing restraints in steps", "Desmond default relaxation protocol", "Longer for membranes or large systems", "Lets water and ions settle around the solute before restraints come off", "METHOD-CONVENTION")
row("S6", "Production length and replicas", ">= 3 replicas x 100-500 ns per surviving pose", "Desmond, 100-500 ns typical", "Long enough that glycosidic torsions visit their wells repeatedly; check by block averaging", "A published example uses three independent replicas per model for stability testing", "PUBLISHED-ABSTRACT", "li2026")
row("S6", "Analyses", "Ligand RMSD, contact persistence, hydrogen-bond lifetimes, ring-pucker (Cremer-Pople) and (phi, psi) maps", "Simulation Interaction Diagram", "-", "Glycans are judged by their conformational states, not a single RMSD", "OURS")

# ------------------------------------------------------------------ S7 free energy
row("S7", "Relative FE: lambda windows", "12-16 windows for a one-sulfate change; 20+ for a residue swap; soft-core for appearing atoms", "FEP+ default window count by perturbation size", "Add windows where overlap between neighbours is poor (< ~0.03)", "Neighbouring windows must share configurations or the estimate is noise", "METHOD-CONVENTION", "wang2015; shirts2008")
row("S7", "Sampling per window", "5 ns, with Hamiltonian replica exchange / REST2 on the changing region", "FEP+ ~5 ns per window (abstract does not state it; NOT READ)", "Longer for glycans (slow torsions)", "Slow torsions are the commonest cause of unconverged glycan FEP", "SOFTWARE-DOC", "wang2015")
row("S7", "Estimator", "MBAR (or BAR); report bootstrap error and cycle closure", "FEP+ uses its own analysis (BAR/MBAR family)", "-", "Bennett's acceptance ratio is the minimum-variance estimator for two states; it is tested in this repo on a solvable system", "METHOD-CONVENTION", "bennett1976; shirts2008")
row("S7", "Absolute FE", "Decouple ligand in complex and in water with Boresch restraints; 20-40 windows each", "ABFE modules", "Use when glycans are structurally unrelated", "A restraint defines the bound state so that the 'decoupled' ligand does not wander", "METHOD-CONVENTION")
row("S7", "Acceptance rule", "Trust only |error| < 1 kcal/mol from bootstrap AND closed thermodynamic cycles", "FEP+ reliability reported per edge", "-", "The retrospective study on 200 ligands is the commercial benchmark; glycan benchmarks are far thinner", "PUBLISHED-ABSTRACT", "wang2015")

# ------------------------------------------------------------------ S8 QM
row("S8", "Cluster model", "All residues with an atom within 4 A of the glycan; cap with hydrogens; 50-150 atoms", "Jaguar / Gaussian", "Include bridging waters", "Hydrogen bonds and CH-pi are local; far atoms add cost, not accuracy", "OURS")
row("S8", "Geometry", "GFN2-xTB or r2SCAN-3c with solvent model ALPB", "Jaguar optimisation", "Freeze backbone atoms to keep the MD shape", "Semi-empirical geometry is fast and good enough for single-point energies", "METHOD-CONVENTION", "bannwarth2019")
row("S8", "Energy method", "wB97X-D3BJ / def2-TZVP with counterpoise; SAPT0 for decomposition", "Jaguar M06-2X / B3LYP-D3", "Add DLPNO-CCSD(T) on 5-10 clusters to benchmark the functional", "Sugar-aromatic CH-pi contacts are dispersion-dominated; functionals without dispersion miss them", "METHOD-CONVENTION", "hudson2015; smith2020")
row("S8", "Snapshots", "20-50 evenly spaced MD frames, report mean and standard error", "-", "More if the interaction energy fluctuates > 2 kcal/mol", "One frame is one random draw from a fluctuating contact", "OURS")

# ------------------------------------------------------------------ S9 cofactors
row("S9", "Competitor swap", "Add the best docked glycan to the receptor; re-dock the library; compare ranks (Spearman) and contact sets", "-", "Use a glycosaminoglycan fragment as competitor for sulfated sites", "A second binder either blocks the site (rank collapse) or reveals cooperative sub-sites", "OURS (measured: results/cofactor_swap.csv)")
row("S9", "Ions and cofactors", "Divalent ion present/absent as a controlled pair", "-", "Always for lectin-like sites (C-type lectins need Ca2+); not applicable to Zika E", "A Ca2+ ion can coordinate two sugar hydroxyls; removing it should abolish binding if it matters", "METHOD-CONVENTION")

# ------------------------------------------------------------------ S10 attribution, S11 controls
row("S10", "In-silico alanine scan", "Mutate each pocket residue to Ala, re-minimise, re-score; rank by change", "Residue scanning (Schrodinger)", "Follow with experimental mutants for the top 3", "Removing a side chain tests what it contributed, within the model's blind spots", "METHOD-CONVENTION")
row("S11", "Negative controls", "Mirror-image (enantiomer) glycans and scrambled-linkage glycans; they should score worse", "-", "Always", "If a score cannot separate a sugar from its mirror image, rankings of stereoisomers are unreliable (our own run of this control was inconclusive: equal means can also be noise)", "OURS")
row("S11", "Size bias", "Report rank correlation of score vs heavy-atom count and a size-normalised rank (score / heavy atoms)", "-", "Always for empirical scores", "Empirical scores add up per-atom contacts, so bigger ligands score better for free", "OURS (measured: results/size_bias.json)")
row("S12", "Experimental hand-off", "Short list of 8-12 glycans: top by consensus, a size-matched mid-rank group, and the negative controls; SPR or BLI first", "-", "Add glycan-array screening for broad specificity", "A short list that includes the model's predicted failures is what lets an experiment judge the model", "OURS")


# ------------------------------------------------------------------ post-processing (2026-12-25, after the independent critique)
# 1. numeric values with no source a reader could check are relabelled as our own starting points
_UNSOURCED = [("S2", "Restrained minimisation"), ("S2", "Ligand conformers"), ("S3", "Exhaustiveness"), ("S3", "Number of poses"), ("S5", "Hill height"),
              ("S5", "Duration and replicas"), ("S6", "Equilibration"), ("S7", "Relative FE: lambda windows"), ("S7", "Sampling per window"),
              ("S7", "Acceptance rule"), ("S8", "Cluster model"), ("S6", "Protein/glycan force field")]
for r in S:
    if any(r["stage"] == st and r["parameter"].startswith(pa) for st, pa in _UNSOURCED):
        r["basis"] = "OURS-STARTING-POINT (numbers not sourced; calibrate)"
    r["verified"] = "abstract only" if r["basis"].startswith("PUBLISHED-ABSTRACT") else "no"
    if r["commercial"] and r["commercial"] != "-":
        r["commercial"] += " [recollection, unverified]"
for r in S:
    if r["parameter"] == "Protein/glycan force field":
        r["open_default"] = "ff14SB + GLYCAM06j-1 (GLYCAM was developed with TIP3P water); or CHARMM36m + CHARMM carbohydrate. Using ff19SB or OPC with GLYCAM06 is UNVERIFIED here: test before combining"
    if r["parameter"] == "Water and ions":
        r["open_default"] = "TIP3P with GLYCAM/ff14SB; (OPC with ff19SB is a protein-only pairing and was not checked with GLYCAM); 0.15 M NaCl; >= 1.0 nm padding"
    if r["parameter"] == "Duration and replicas":
        r["commercial"] = "BPMD ten short runs per pose: builder's recollection, source NOT READ [unverified]"
    if r["parameter"] == "Size bias":
        r["why"] = ("Empirical scores sum per-atom contacts, so size can confound a ranking. MEASURED HERE (toy engine, results/size_bias.json): at the hinge pocket "
                    "bigger glycans score WORSE (Spearman +0.70, 95% CI 0.44 to 0.86, between score and heavy atoms; lower score = better); at the Lys/Arg site it is +0.21 and its "
                    "95% CI includes 0. The direction depends on the site, so always report it per site")
    if r["parameter"] == "Number of poses / energy range":
        r["when_to_change"] += ". Recollection: Vina 1.2 defaults are 9 modes and 3 kcal/mol; check the manual"
