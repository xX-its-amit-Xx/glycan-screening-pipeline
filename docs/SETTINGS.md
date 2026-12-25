# Recommended settings, stage by stage

An annotated starting list, not verified guidance (58 of 60 rows are unverified; see the basis column). Each row: the **open-source default this repo recommends**, the **commercial equivalent** (named only; no commercial output, code or key is shipped), **when to change it**, **why** (the mechanism), and the **basis** with a pointer into docs/LITERATURE.md.

**How far to trust a row (the `basis` column):** `PUBLISHED-ABSTRACT` = a statement in an abstract read in this build. `METHOD-CONVENTION` = widely taught practice; the primary source was NOT read here. `SOFTWARE-DOC` = what a program's documentation says, from memory, not re-read. `OURS-STARTING-POINT` = a number with NO source a reader could check (the builder's starting value; calibrate it). An empty `src` cell means no source is cited. The `verified` column is `abstract only` for 2 rows and `no` for the other 58. The `commercial` column is the builder's recollection of public documentation, unverified. `OURS` = our starting value; calibrate on your own controls. **Nothing in this table was read in full text from a paper**; see LITERATURE.md for each source's read tag.

**On the word 'window'.** The field uses it for at least three different things: the radius of receptor residues allowed to relax around a pose in MM-GBSA, the width of the range a collective variable is sampled over, and a time slice of a trajectory. A per-vendor maximum for any of these is a software limit, not a recommendation. Here each is named explicitly (rows 'Flexible region', 'Hill width', 'Snapshots').


## S0. Curate a glycan library

### Protonation pH
- **Open default:** 7.4; carboxylates (sialic, uronic acids) and sulfates anionic
- **Commercial equivalent:** LigPrep / Epik, pH 7 +/- 2 (typical) [recollection, unverified]
- **Change it when:** Use 5.5-6.0 to model the endosome, where flavivirus E changes shape
- **Why:** Sialic acid pKa is about 2.6 and sulfate esters are below 1, so both carry -1 at any pH above ~4; that charge is what a positive patch recognises
- **Basis:** METHOD-CONVENTION (no source cited); **verified:** no

### Anomer and stereochemistry
- **Open default:** Keep source stereo; enumerate alpha and beta at an unspecified reducing end
- **Commercial equivalent:** LigPrep stereoisomer generation [recollection, unverified]
- **Change it when:** Always if the reducing end is free (it mutarotates in water)
- **Why:** A pocket usually selects one anomer; the wrong one puts the 1-OH where the protein has a hydrogen-bond donor
- **Basis:** METHOD-CONVENTION (no source cited); **verified:** no

### Size window for classical docking
- **Open default:** <= 6 monosaccharides, <= ~15 rotatable bonds (our library cut: <= 60 heavy atoms)
- **Commercial equivalent:** Glide SP/XP; flexible-ligand limits in the manual [recollection, unverified]
- **Change it when:** Larger glycans: grow from docked fragments, or use cofolding then refine with MD
- **Why:** Each rotatable bond multiplies the search space; glycosidic torsions are coupled and have few allowed wells
- **Basis:** OURS; see nivedha2016 for glycosidic-torsion docking (nivedha2016); **verified:** no

### De-duplication key
- **Open default:** InChIKey; keep a tier column for provenance
- **Commercial equivalent:** -
- **Change it when:** When anomer-agnostic matching is wanted, compare the first 14 characters (connectivity block)
- **Why:** Different sources write the same sugar with different atom order; InChIKey is canonical
- **Basis:** OURS (no source cited); **verified:** no


## S1. Define the target and the site

### Structure choice
- **Open default:** Highest resolution; check for gaps near the site; prefer an entry with a ligand in the site
- **Commercial equivalent:** Maestro structure selection [recollection, unverified]
- **Change it when:** If the site residues are missing (5JHM lacks 147-161), use another entry or a cofolding model for that loop
- **Why:** Docking into a missing loop is docking into empty space
- **Basis:** OURS (pdb5jhm); **verified:** no

### Site definition
- **Open default:** Homology transfer of a crystal ligand (sequence alignment, then C-alpha superposition, 4 A outlier trimming); plus a basic-residue cluster for sulfated glycans
- **Commercial equivalent:** Glide receptor grid from a ligand or SiteMap [recollection, unverified]
- **Change it when:** Use a blind box over the whole surface only when nothing else is known, and then raise exhaustiveness
- **Why:** Pocket geometry is conserved more than sequence; electrostatics steers anionic glycans
- **Basis:** OURS (dai2016; pdb1oke); **verified:** no

### Search box size
- **Open default:** 22 A cube, 0.5 A grid
- **Commercial equivalent:** Glide inner box ~10 A + outer box ~20 A (typical) [recollection, unverified]
- **Change it when:** Grow to cover the whole patch for a trisaccharide (an extended trisaccharide spans ~15-20 A); shrink for a monosaccharide
- **Why:** A box much larger than the ligand span wastes samples; one smaller than the ligand clips it
- **Basis:** OURS (no source cited); **verified:** no


## S2. Prepare protein and glycans

### Hydrogens
- **Open default:** PDBFixer, pH 7.4
- **Commercial equivalent:** Protein Preparation Wizard (PROPKA, pH 7.4 default) [recollection, unverified]
- **Change it when:** Re-assign histidines and Asp/Glu by hydrogen-bond network when a site sits on one; use 5.5-6 for endosomal state
- **Why:** Heavy-atom crystal structures carry no hydrogens; hydrogen-bond direction depends on them
- **Basis:** METHOD-CONVENTION (sastry2013); **verified:** no

### Crystallographic waters
- **Open default:** Delete all; re-add by hand only waters that bridge protein and a bound ligand in a holo structure
- **Commercial equivalent:** Prep Wizard: delete beyond 5 A of ligands (typical) [recollection, unverified]
- **Change it when:** Keep bridging waters when the ligand is a sugar: water-mediated hydrogen bonds are common in carbohydrate recognition
- **Why:** A water that touches the ligand and two protein atoms behaves like part of the protein
- **Basis:** METHOD-CONVENTION (no source cited); **verified:** no

### Missing atoms and loops
- **Open default:** Rebuild side-chain atoms; do not model missing loops
- **Commercial equivalent:** Prime loop and side-chain refinement [recollection, unverified]
- **Change it when:** If a missing loop borders the site, model it by cofolding and re-check the pose
- **Why:** An invented loop can create or erase the pocket
- **Basis:** OURS (no source cited); **verified:** no

### Restrained minimisation
- **Open default:** Heavy atoms restrained (k ~ 1000 kJ/mol/nm^2), stop when heavy-atom RMSD to input reaches ~0.3 A
- **Commercial equivalent:** Prep Wizard: converge to 0.3 A RMSD (typical) [recollection, unverified]
- **Change it when:** Looser for low-resolution structures
- **Why:** Relieves clashes from hydrogen placement without moving the experiment's atoms
- **Basis:** OURS-STARTING-POINT (numbers not sourced; calibrate) (sastry2013); **verified:** no

### Ligand conformers
- **Open default:** ETKDG v3, 60-150 conformers, MMFF relaxation, 0.5 A pruning
- **Commercial equivalent:** LigPrep + ConfGen [recollection, unverified]
- **Change it when:** More for larger glycans (150+); check that both ring puckers of uronic acids appear
- **Why:** Rigid-conformer docking is only as good as the ensemble
- **Basis:** OURS-STARTING-POINT (numbers not sourced; calibrate) (no source cited); **verified:** no

### Protein force field choice (for later stages)
- **Open default:** ff14SB (Amber) or CHARMM36m; keep the glycan force field from the same family
- **Commercial equivalent:** OPLS4 (all-in-one) [recollection, unverified]
- **Change it when:** Never mix families without a reason
- **Why:** Force fields are tuned as a set: charges, torsions and water model co-adapt
- **Basis:** METHOD-CONVENTION (maier2015; kirschner2008; guvench2011; lu2021); **verified:** no


## S3. Dock

### Exhaustiveness
- **Open default:** 32 (Vina default is 8)
- **Commercial equivalent:** Glide SP -> XP [recollection, unverified]
- **Change it when:** 64+ for ligands with > 10 rotatable bonds or boxes > 25 A; 8 only for a quick look
- **Why:** More independent searches = a better chance of finding the global minimum of a rugged score
- **Basis:** OURS-STARTING-POINT (numbers not sourced; calibrate) (eberhardt2021); **verified:** no

### Number of poses / energy range
- **Open default:** 20 poses, energy range 4 kcal/mol
- **Commercial equivalent:** Glide: poses per ligand [recollection, unverified]
- **Change it when:** Fewer when ranking thousands; more when you will cluster. Recollection: Vina 1.2 defaults are 9 modes and 3 kcal/mol; check the manual
- **Why:** Glycans have many near-degenerate poses; keep enough to see them
- **Basis:** OURS-STARTING-POINT (numbers not sourced; calibrate) (eberhardt2021); **verified:** no

### Seeds
- **Open default:** >= 3 independent seeds; report the spread
- **Commercial equivalent:** -
- **Change it when:** Never fewer
- **Why:** A single seed cannot show search noise; our toy engine's repeatability is measured in results/seed_repeat.json
- **Basis:** OURS (no source cited); **verified:** no

### Scoring function
- **Open default:** Vina (default) as baseline; add Vina-Carb for oligosaccharides; gnina CNN rescoring as second opinion
- **Commercial equivalent:** Glide SP/XP GlideScore [recollection, unverified]
- **Change it when:** Use Vina-Carb whenever the ligand has >= 2 residues
- **Why:** Abstract: adding a glycosidic-torsion term raised acceptable top-5 poses from 55% to 74% in 101 complexes
- **Basis:** PUBLISHED-ABSTRACT (nivedha2016); **verified:** abstract only

### Charge handling
- **Open default:** Vina has NO electrostatic term: do not rank sulfated or sialylated glycans on docking score alone
- **Commercial equivalent:** GlideScore includes electrostatics [recollection, unverified]
- **Change it when:** Always add a charge-aware rescoring stage (S4) for anionic glycans
- **Why:** A score blind to charge cannot see that a Lys/Arg patch attracts a sulfate; our toy demonstration in results/rescoring.csv shows the rank change
- **Basis:** OURS (and measured here) (no source cited); **verified:** no

### Receptor flexibility
- **Open default:** Rigid receptor, then ensemble from MD snapshots
- **Commercial equivalent:** Induced Fit Docking (refines residues near the ligand; radius is a user setting) [recollection, unverified]
- **Change it when:** Use IFD-style flexibility when side chains clash with every pose or when apo/holo differ
- **Why:** Sugar pockets often close on the ligand (induced fit)
- **Basis:** SOFTWARE-DOC; METHOD-CONVENTION (li2025); **verified:** no

### Pose success criterion
- **Open default:** Heavy-atom RMSD <= 2 A to a crystal pose, top-1 and top-5 both reported
- **Commercial equivalent:** -
- **Change it when:** Use a stricter 1.5 A (or per-ring RMSD) for glycans whose reducing end matters
- **Why:** A glycan can have 2 A RMSD overall while a ring is flipped
- **Basis:** METHOD-CONVENTION (no source cited); **verified:** no

### Positive control
- **Open default:** Re-dock a crystal ligand in the same protein family first (here: BOG into dengue E, 1OKE)
- **Commercial equivalent:** Same [recollection, unverified]
- **Change it when:** Before every new target
- **Why:** If the engine cannot recover a known pose, its ranking of unknowns means nothing
- **Basis:** OURS (measured: results/redock_bog_1oke.json) (pdb1oke); **verified:** no

### Cofolding pose generation (new stage)
- **Open default:** AlphaFold 3 / Boltz-1,2 / Chai-1: >= 5 seeds x 5 samples; keep ranking by model confidence, then verify torsions
- **Commercial equivalent:** -
- **Change it when:** Use when no site is known or the glycan is large
- **Why:** These models learn from deposited complexes; a novel glycan or site is outside the training data
- **Basis:** OURS (abramson2024; wohlwend2024; passaro2025); **verified:** no

### Generative docking
- **Open default:** DiffDock: 10-40 samples then confidence ranking; always minimise the result
- **Commercial equivalent:** -
- **Change it when:** Do not trust ranking on novel pockets without a positive control
- **Why:** Diffusion samplers produce plausible poses but can break covalent geometry, so clean them with force-field minimisation
- **Basis:** OURS (corso2023); **verified:** no


## S4. Rescore (MM-GBSA)

### Generalised Born model
- **Open default:** GBn2 (OpenMM igb 8 equivalent) or OBC2; salt 0.15 M
- **Commercial equivalent:** Prime MM-GBSA: VSGB 2.0 solvation with OPLS force field (typical) [recollection, unverified]
- **Change it when:** Test GBn2 vs OBC2 on your controls; use PB for a final check on charged sites
- **Why:** GB approximates the water reaction field; charged, buried groups are where it errs most
- **Basis:** METHOD-CONVENTION (genheden2015; valdes2021); **verified:** no

### Internal (solute) dielectric
- **Open default:** 1 as default; 2-4 for highly charged or metal-containing sites
- **Commercial equivalent:** Prime exposes a dielectric option [recollection, unverified]
- **Change it when:** Tune on controls: raise it when the score is dominated by a few charge-charge terms
- **Why:** A low solute dielectric exaggerates salt bridges; real proteins polarise and relax
- **Basis:** METHOD-CONVENTION (genheden2015); **verified:** no

### Snapshots
- **Open default:** 100-500 frames from the last 5-10 ns of >= 3 replicas of each pose
- **Commercial equivalent:** Prime default is one minimised structure per pose [recollection, unverified]
- **Change it when:** Single minimised structure only for a first-pass filter of hundreds of poses
- **Why:** Averaging over a trajectory tames the noise of any one structure
- **Basis:** METHOD-CONVENTION (genheden2015); **verified:** no

### Trajectory protocol
- **Open default:** One trajectory (complex only) with receptor and ligand cut out
- **Commercial equivalent:** -
- **Change it when:** Separate trajectories when the ligand changes shape a lot on binding
- **Why:** Single-trajectory cancels most bonded-energy noise; separate ones capture strain but are noisier
- **Basis:** METHOD-CONVENTION (genheden2015); **verified:** no

### Entropy
- **Open default:** Omit for ranking; if included, interaction entropy (not normal modes) with error bars
- **Commercial equivalent:** Prime omits it [recollection, unverified]
- **Change it when:** Include only when comparing glycans of very different flexibility, and say so
- **Why:** Sugar binding often costs rotational entropy; omitting it ranks flexible glycans too well
- **Basis:** METHOD-CONVENTION (genheden2015); **verified:** no

### Flexible region (the 'window')
- **Open default:** Receptor residues within 5-8 A of the pose relax; the rest are frozen (in snapshot MM-GBSA, everything moves)
- **Commercial equivalent:** Prime MM-GBSA: residues within a user-set radius are flexible [recollection, unverified]
- **Change it when:** Enlarge until the ranking stops changing. The word 'window' is used for several things in this field (a radius of flexible residues, a width of a sampled range, a time slice); we always state which
- **Why:** A larger region lets the protein adapt (better) but adds noise from distant motion (worse)
- **Basis:** OURS (no source cited); **verified:** no

### Per-residue decomposition
- **Open default:** Always run on the top poses
- **Commercial equivalent:** Prime per-residue breakdown [recollection, unverified]
- **Change it when:** -
- **Why:** Turns one number into a list of residues; the input to S10
- **Basis:** METHOD-CONVENTION (valdes2021); **verified:** no


## S5. Binding-pose metadynamics (stability test of the pose)

### Collective variable
- **Open default:** Ligand heavy-atom RMSD to the starting pose after fitting on pocket C-alpha atoms
- **Commercial equivalent:** BPMD in Desmond/Schrodinger: ligand RMSD bias [recollection, unverified]
- **Change it when:** Add glycosidic torsions (phi, psi) for oligosaccharides
- **Why:** One number that says 'has the ligand left the docked pose?' is cheap to bias and easy to read
- **Basis:** METHOD-CONVENTION (clark2016; fusani2020); **verified:** no

### Hill height
- **Open default:** ~0.05 x kT per hill to start (~0.12 kJ/mol at 300 K); calibrate
- **Commercial equivalent:** BPMD built-in setting (not reproduced here) [recollection, unverified]
- **Change it when:** Raise if the ligand never leaves in 10 replicas of a known-false pose; lower if even true poses leave
- **Why:** Hills fill the well slowly enough for the system to relax between deposits; too tall = forced escape
- **Basis:** OURS-STARTING-POINT (numbers not sourced; calibrate) (laio2002; barducci2008); **verified:** no

### Hill width
- **Open default:** About 1/3 to 1/2 of the CV's standard deviation in a short unbiased run (RMSD: ~0.2-0.5 A)
- **Commercial equivalent:** built-in [recollection, unverified]
- **Change it when:** Narrower for fine pose discrimination
- **Why:** A hill much wider than the CV fluctuation smears out the pose it should resolve
- **Basis:** METHOD-CONVENTION (laio2002; barducci2008); **verified:** no

### Deposition stride
- **Open default:** 1-2 ps
- **Commercial equivalent:** built-in [recollection, unverified]
- **Change it when:** Longer if the CV relaxes slowly (large glycans)
- **Why:** Hills must be dropped slower than the CV equilibrates
- **Basis:** METHOD-CONVENTION (plumed2019); **verified:** no

### Well-tempered bias factor
- **Open default:** 5-10 for a stability test (our toy shows it matters: results/metad_scan.csv)
- **Commercial equivalent:** -
- **Change it when:** Higher for free-energy surfaces; lower for pass/fail tests
- **Why:** The bias factor sets how far above the barrier the bias is allowed to push
- **Basis:** METHOD-CONVENTION (barducci2008); **verified:** no

### Duration and replicas
- **Open default:** >= 10 replicas x 10 ns per pose is the usual scale; start with 5 x 5 ns and extend where scores are close
- **Commercial equivalent:** BPMD ten short runs per pose: builder's recollection, source NOT READ [unverified]
- **Change it when:** More replicas when poses are tied; they cost linearly
- **Why:** Escape time is random; only the distribution across replicas is meaningful
- **Basis:** OURS-STARTING-POINT (numbers not sourced; calibrate) (clark2016); **verified:** no

### Readout and decision
- **Open default:** Two numbers per pose: mean CV (how far it drifts) and contact persistence; compare to known true and false poses
- **Commercial equivalent:** BPMD composite score (weights per the paper; NOT reproduced here) [recollection, unverified]
- **Change it when:** Recalibrate per target: there is no universal cutoff
- **Why:** Scores are only meaningful relative to controls run in the same system
- **Basis:** OURS (clark2016; li2025); **verified:** no


## S6. Molecular dynamics on the surviving pose

### Protein/glycan force field
- **Open default:** ff14SB + GLYCAM06j-1 (GLYCAM was developed with TIP3P water); or CHARMM36m + CHARMM carbohydrate. Using ff19SB or OPC with GLYCAM06 is UNVERIFIED here: test before combining
- **Commercial equivalent:** OPLS4 (Desmond) [recollection, unverified]
- **Change it when:** Match what your control complexes were validated with
- **Why:** Glycan hydroxyl rotamers and ring puckers depend on the force field's torsion terms
- **Basis:** OURS-STARTING-POINT (numbers not sourced; calibrate) (kirschner2008; guvench2011; maier2015); **verified:** no

### Water and ions
- **Open default:** TIP3P with GLYCAM/ff14SB; (OPC with ff19SB is a protein-only pairing and was not checked with GLYCAM); 0.15 M NaCl; >= 1.0 nm padding
- **Commercial equivalent:** SPC/TIP3P in Desmond (typical) [recollection, unverified]
- **Change it when:** Use the water model the force field was fitted with
- **Why:** Water competes with sugar hydroxyls for protein hydrogen bonds; wrong water = wrong competition
- **Basis:** METHOD-CONVENTION (no source cited); **verified:** no

### Electrostatics and cutoff
- **Open default:** PME, real-space cutoff 1.0 nm (CHARMM: 1.2 nm with force switching 1.0-1.2)
- **Commercial equivalent:** PME default [recollection, unverified]
- **Change it when:** Follow the force field's recommendation
- **Why:** Truncated electrostatics distort charged-glycan binding
- **Basis:** METHOD-CONVENTION (no source cited); **verified:** no

### Time step
- **Open default:** 2 fs with H-bond constraints; 4 fs with hydrogen-mass repartitioning
- **Commercial equivalent:** Desmond RESPA multiple time step [recollection, unverified]
- **Change it when:** Back to 2 fs if instabilities appear around sulfates
- **Why:** The fastest motion is the O-H stretch; constraining it lets the step double
- **Basis:** METHOD-CONVENTION (no source cited); **verified:** no

### Thermostat / barostat
- **Open default:** Langevin 300 K (310 K physiological), 1 ps^-1 friction; Monte Carlo barostat 1 bar
- **Commercial equivalent:** Nose-Hoover / MTK [recollection, unverified]
- **Change it when:** -
- **Why:** Any of them samples the right ensemble if used correctly; Langevin is simple and robust
- **Basis:** METHOD-CONVENTION (eastman2023); **verified:** no

### Equilibration
- **Open default:** Minimise, 100 ps NVT with heavy-atom restraints, 1 ns NPT releasing restraints in steps
- **Commercial equivalent:** Desmond default relaxation protocol [recollection, unverified]
- **Change it when:** Longer for membranes or large systems
- **Why:** Lets water and ions settle around the solute before restraints come off
- **Basis:** OURS-STARTING-POINT (numbers not sourced; calibrate) (no source cited); **verified:** no

### Production length and replicas
- **Open default:** >= 3 replicas x 100-500 ns per surviving pose
- **Commercial equivalent:** Desmond, 100-500 ns typical [recollection, unverified]
- **Change it when:** Long enough that glycosidic torsions visit their wells repeatedly; check by block averaging
- **Why:** A published example uses three independent replicas per model for stability testing
- **Basis:** PUBLISHED-ABSTRACT (li2026); **verified:** abstract only

### Analyses
- **Open default:** Ligand RMSD, contact persistence, hydrogen-bond lifetimes, ring-pucker (Cremer-Pople) and (phi, psi) maps
- **Commercial equivalent:** Simulation Interaction Diagram [recollection, unverified]
- **Change it when:** -
- **Why:** Glycans are judged by their conformational states, not a single RMSD
- **Basis:** OURS (no source cited); **verified:** no


## S7. Free-energy methods (relative and absolute)

### Relative FE: lambda windows
- **Open default:** 12-16 windows for a one-sulfate change; 20+ for a residue swap; soft-core for appearing atoms
- **Commercial equivalent:** FEP+ default window count by perturbation size [recollection, unverified]
- **Change it when:** Add windows where overlap between neighbours is poor (< ~0.03)
- **Why:** Neighbouring windows must share configurations or the estimate is noise
- **Basis:** OURS-STARTING-POINT (numbers not sourced; calibrate) (wang2015; shirts2008); **verified:** no

### Sampling per window
- **Open default:** 5 ns, with Hamiltonian replica exchange / REST2 on the changing region
- **Commercial equivalent:** FEP+ ~5 ns per window (abstract does not state it; NOT READ) [recollection, unverified]
- **Change it when:** Longer for glycans (slow torsions)
- **Why:** Slow torsions are the commonest cause of unconverged glycan FEP
- **Basis:** OURS-STARTING-POINT (numbers not sourced; calibrate) (wang2015); **verified:** no

### Estimator
- **Open default:** MBAR (or BAR); report bootstrap error and cycle closure
- **Commercial equivalent:** FEP+ uses its own analysis (BAR/MBAR family) [recollection, unverified]
- **Change it when:** -
- **Why:** Bennett's acceptance ratio is the minimum-variance estimator for two states; it is tested in this repo on a solvable system
- **Basis:** METHOD-CONVENTION (bennett1976; shirts2008); **verified:** no

### Absolute FE
- **Open default:** Decouple ligand in complex and in water with Boresch restraints; 20-40 windows each
- **Commercial equivalent:** ABFE modules [recollection, unverified]
- **Change it when:** Use when glycans are structurally unrelated
- **Why:** A restraint defines the bound state so that the 'decoupled' ligand does not wander
- **Basis:** METHOD-CONVENTION (no source cited); **verified:** no

### Acceptance rule
- **Open default:** Trust only |error| < 1 kcal/mol from bootstrap AND closed thermodynamic cycles
- **Commercial equivalent:** FEP+ reliability reported per edge [recollection, unverified]
- **Change it when:** -
- **Why:** The retrospective study on 200 ligands is the commercial benchmark; glycan benchmarks are far thinner
- **Basis:** OURS-STARTING-POINT (numbers not sourced; calibrate) (wang2015); **verified:** no


## S8. Quantum chemistry on the key contact

### Cluster model
- **Open default:** All residues with an atom within 4 A of the glycan; cap with hydrogens; 50-150 atoms
- **Commercial equivalent:** Jaguar / Gaussian [recollection, unverified]
- **Change it when:** Include bridging waters
- **Why:** Hydrogen bonds and CH-pi are local; far atoms add cost, not accuracy
- **Basis:** OURS-STARTING-POINT (numbers not sourced; calibrate) (no source cited); **verified:** no

### Geometry
- **Open default:** GFN2-xTB or r2SCAN-3c with solvent model ALPB
- **Commercial equivalent:** Jaguar optimisation [recollection, unverified]
- **Change it when:** Freeze backbone atoms to keep the MD shape
- **Why:** Semi-empirical geometry is fast and good enough for single-point energies
- **Basis:** METHOD-CONVENTION (bannwarth2019); **verified:** no

### Energy method
- **Open default:** wB97X-D3BJ / def2-TZVP with counterpoise; SAPT0 for decomposition
- **Commercial equivalent:** Jaguar M06-2X / B3LYP-D3 [recollection, unverified]
- **Change it when:** Add DLPNO-CCSD(T) on 5-10 clusters to benchmark the functional
- **Why:** Sugar-aromatic CH-pi contacts are dispersion-dominated; functionals without dispersion miss them
- **Basis:** METHOD-CONVENTION (hudson2015; smith2020); **verified:** no

### Snapshots
- **Open default:** 20-50 evenly spaced MD frames, report mean and standard error
- **Commercial equivalent:** -
- **Change it when:** More if the interaction energy fluctuates > 2 kcal/mol
- **Why:** One frame is one random draw from a fluctuating contact
- **Basis:** OURS (no source cited); **verified:** no


## S9. Cofactor and competitor swaps

### Competitor swap
- **Open default:** Add the best docked glycan to the receptor; re-dock the library; compare ranks (Spearman) and contact sets
- **Commercial equivalent:** -
- **Change it when:** Use a glycosaminoglycan fragment as competitor for sulfated sites
- **Why:** A second binder either blocks the site (rank collapse) or reveals cooperative sub-sites
- **Basis:** OURS (measured: results/cofactor_swap.csv) (no source cited); **verified:** no

### Ions and cofactors
- **Open default:** Divalent ion present/absent as a controlled pair
- **Commercial equivalent:** -
- **Change it when:** Always for lectin-like sites (C-type lectins need Ca2+); not applicable to Zika E
- **Why:** A Ca2+ ion can coordinate two sugar hydroxyls; removing it should abolish binding if it matters
- **Basis:** METHOD-CONVENTION (no source cited); **verified:** no


## S10. Which interactions matter, and why

### In-silico alanine scan
- **Open default:** Mutate each pocket residue to Ala, re-minimise, re-score; rank by change
- **Commercial equivalent:** Residue scanning (Schrodinger) [recollection, unverified]
- **Change it when:** Follow with experimental mutants for the top 3
- **Why:** Removing a side chain tests what it contributed, within the model's blind spots
- **Basis:** METHOD-CONVENTION (no source cited); **verified:** no


## S11. Controls, uncertainty and validation

### Negative controls
- **Open default:** Mirror-image (enantiomer) glycans and scrambled-linkage glycans; they should score worse
- **Commercial equivalent:** -
- **Change it when:** Always
- **Why:** If a score cannot separate a sugar from its mirror image, rankings of stereoisomers are unreliable (our own run of this control was inconclusive: equal means can also be noise)
- **Basis:** OURS (no source cited); **verified:** no

### Size bias
- **Open default:** Report rank correlation of score vs heavy-atom count and a size-normalised rank (score / heavy atoms)
- **Commercial equivalent:** -
- **Change it when:** Always for empirical scores
- **Why:** Empirical scores sum per-atom contacts, so size can confound a ranking. MEASURED HERE (toy engine, results/size_bias.json): at the hinge pocket bigger glycans score WORSE (Spearman +0.70, 95% CI 0.44 to 0.86, between score and heavy atoms; lower score = better); at the Lys/Arg site it is +0.21 and its 95% CI includes 0. The direction depends on the site, so always report it per site
- **Basis:** OURS (measured: results/size_bias.json) (no source cited); **verified:** no


## S12. Hand-off to experiments and to design

### Experimental hand-off
- **Open default:** Short list of 8-12 glycans: top by consensus, a size-matched mid-rank group, and the negative controls; SPR or BLI first
- **Commercial equivalent:** -
- **Change it when:** Add glycan-array screening for broad specificity
- **Why:** A short list that includes the model's predicted failures is what lets an experiment judge the model
- **Basis:** OURS (no source cited); **verified:** no
