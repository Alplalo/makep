## The ligand card {#ana2-ligand}

The ligand card answers the first question about a ligand in a run: **is it still bound, and where?** It follows the
pose of each ligand against the structure it started from, the time it spends in its site, how often it leaves, which
of its starting contacts with the protein it keeps, and which part of it moves most. It does not say with what the
ligand interacts (H bonds, salt bridges, stacking): that is [](#ana2-interactions). The two are read together, and
neither repeats the other.

### The physics and the method {#ana2-ligand-theory}

**The question.** Does the ligand stay in the site and in the pose where it started, and which of its first contacts
with the protein does it keep? It does not say with what it interacts (H bonds, salt bridges, stacking:
[](#ana2-interactions)), how strongly it binds (MM-GBSA, [](#ana-mmgbsa)), or which other poses it visits and for how
long (clustering, [](#ana-cluster)).

**The idea.** Picture a boat moored at a quay, and measure it from the quay, not from the coastline: each frame is
first turned and moved so that the pocket sits where it started, and a domain that swings far away does not move the
boat. Three gauges then go from strict to loose. The pose RMSD asks whether every part of the boat is where it was.
The native contacts ask which of its first mooring lines are still tied, with some slack before a line counts as
untied. The site asks only whether the boat is still in its berth. A boat that swings on its lines raises the RMSD
and keeps its lines and its berth, and one that leaves fails all three.

**The physics.** With frame $t$ already superposed on the alpha carbons of the pocket of the start (Kabsch 1976), the
pose RMSD is

$$
\mathrm{RMSD}_{\mathrm{pose}}(t) = \min_{\pi} \sqrt{\frac{1}{M} \sum_{j=1}^{M} \left| \mathbf{r}_{\pi(j)}(t) -
\mathbf{r}_j^{0} \right|^2}
$$

- $M$: the number of heavy atoms of the ligand, with index $j$
- $\mathbf{r}_j(t)$, $\mathbf{r}_j^{0}$: the position of atom $j$ in frame $t$, after the fit on the pocket, and in
  the starting structure
- $\pi$: the exchange of atoms equivalent by symmetry that makes the sum smallest, as in the ligand RMSD
  ([](#ana-rmsd-theory))

It splits exactly into a move of the centre and a turn or change of shape around it:

$$
\mathrm{RMSD}_{\mathrm{pose}}^2 = D^2 + \frac{1}{M} \sum_{j=1}^{M} \left| \left( \mathbf{r}_{\pi(j)} -
\bar{\mathbf{r}} \right) - \left( \mathbf{r}_j^{0} - \bar{\mathbf{r}}^{0} \right) \right|^2 , \quad
D = \left| \bar{\mathbf{r}} - \bar{\mathbf{r}}^{0} \right|
$$

- $\bar{\mathbf{r}}$, $\bar{\mathbf{r}}^{0}$: the centre of the heavy atoms (a plain mean) in frame $t$ and in the start
- $D$: how far the centre moved, the displacement in `<ligand>_time.dat`

A rigid ligand that slides without turning has $\mathrm{RMSD}_{\mathrm{pose}} = D$, and one that turns on its centre has
$D = 0$. The site counts residues: the ligand is in it while at least a quarter of the residues it touched at the
start (a heavy atom within 4.5 Å) still touch it. The native contacts count pairs of atoms, grouped by residue:

$$
Q(t) = \frac{1}{N_{\mathrm{c}}} \sum_{r=1}^{N_{\mathrm{c}}} \theta_r(t) , \quad
\theta_r(t) = \begin{cases} 1 & \text{if } d_{ij}(t) < d_{\mathrm{c}} + \delta \text{ for some } (i, j) \in C_r \\
0 & \text{otherwise} \end{cases}
$$

- $C_r$: the native pairs of residue $r$, each a heavy atom $i$ of $r$ and a heavy atom $j$ of the ligand closer than
  $d_{\mathrm{c}}$ in the start, and $d_{ij}(t)$ their distance in frame $t$
- $N_{\mathrm{c}}$: the number of protein residues with at least one native pair
- $d_{\mathrm{c}}$: the cutoff, 4.0 Å by default, and $\delta = 1$ Å, the slack before a pair counts as broken
- $\theta_r(t)$: whether residue $r$ keeps its contact in frame $t$, and its mean over the frames the occupancy of that
  contact

The mean of $Q$ over the analysed frames is the mean occupancy of the native contacts. The fraction of native contacts
comes from protein folding, where a version by pairs of atoms with a smooth switch is a good coordinate of the
reaction (Best et al. 2013). Nothing shows that it is one for the unbinding of a ligand.

An exit is not a dissociation. The residence time of an experiment (surface plasmon resonance, for instance),
$\tau = 1 / k_{\mathrm{off}}$, counts complete departures into the solution (Copeland et al. 2006), from seconds to
hours for a drug. If the ligand never leaves in a total time $t_{\mathrm{site}}$, all that follows for a first-order
dissociation is the rule of three of an event never seen ([](#errors-and-plateaus)), at 95 % confidence:

$$
k_{\mathrm{off}} < \frac{3}{t_{\mathrm{site}}} , \quad \tau > \frac{t_{\mathrm{site}}}{3}
$$

- $t_{\mathrm{site}}$: the time spent in the site, summed over the replicas, each started bound
- $k_{\mathrm{off}}$: the dissociation rate constant, and $\tau$ the residence time

Three replicas of 20 ns in the site only say $\tau > 20$ ns, almost eight orders of magnitude short of a residence
time of seconds. Only complete departures give an estimate, their number $m$ over $t_{\mathrm{site}}$, with a relative
error of $1 / \sqrt{m}$ (makep does not print it).

**In makep.** The steps and the files are in [](#ana2-ligand-method), the options in [](#ana2-ligand-run).

- **The starting structure of the build as the reference**, the crystal or the model with its hydrogens. The question
  is whether the pose of the experiment holds.
- **The fit on the alpha carbons of the pocket**: a hinge elsewhere does not move the pose, and the side chains, which
  move with the ligand, do not drag the fit.
- **No fit on the ligand, heavy atoms only, symmetric atoms matched**, as in the ligand RMSD ([](#ana-rmsd-theory)):
  a turn in the pocket is a movement, the flip of a phenyl ring is not.
- **A loose site, by residues**, so that a ligand that turns or shifts inside its pocket stays in it. An exit needs two
  frames out in a row, as one can be a ligand at the edge. Both are rules of thumb, as are the words of the Overview
  ([](#ana2-ligand-outputs)).
- **Native contacts made at 4.0 Å and broken at 5.0 Å.** With one cutoff, a pair that breathes around 4 Å counts as
  lost half of the time while the pose does not change. By residue, as `nativecontacts` of cpptraj (Roe and Cheatham
  2013).
- **The atom that moves most, only over the frames in the site** (at least 10): out of the site every atom moves with
  the whole ligand, and the question is which part of it moves.

**Assumptions and limits.**

- A pose that stays has passed a test, not a proof. A run of tens or hundreds of ns crosses barriers of about
  5 kcal/mol, as for the measures ([](#ana-measures-theory)), and the exit of a drug that stays for seconds has a
  barrier of about 15 kcal/mol or more: a wrong pose in a closed pocket can stay as long. Leaving in some replicas is
  evidence against a docked pose, staying in all of them only weak evidence for it.
- Neither the exits nor the time in the site is a $k_{\mathrm{off}}$: out of the site, the ligand may sit at the mouth
  of the pocket and come back. Their count depends on the time between analysed frames: shorter excursions are
  missed, and a ligand that hovers at the edge counts several.
- The 2 Å of the pose is a convention of docking, the same for every ligand. For a fragment of ten heavy atoms it is
  another pose, while a long ligand can pass it with a loose tail and its core in place: $D$ and the atom that moves
  most tell them apart.
- $Q$ counts residues, not atoms or energies. A residue held by one pair of atoms weighs as much as one held by ten,
  and with few native contacts $Q$ moves in steps of $1 / N_{\mathrm{c}}$.
- By default it takes up to 2000 frames spread over the whole run, the start included. For a number to report, give
  it the equilibrated part with `--range` ([](#ana-equilibrated)).

**Cost.** One pass of cpptraj per ligand over the chunks of the production, which hold the water: it grows with the
analysed frames and with all the atoms of the system. For 4DST (2000 frames of a 20 ns run, 53 888 atoms with the
water), the job takes 1 min 45 s to 2 min 26 s per replica.

**References.**

- Kabsch W. A solution for the best rotation to relate two sets of vectors. Acta Crystallogr. A 1976, 32, 922-923.
- Roe D. R., Cheatham T. E. PTRAJ and CPPTRAJ: software for processing and analysis of molecular dynamics trajectory
  data. J. Chem. Theory Comput. 2013, 9, 3084-3095.
- Best R. B., Hummer G., Eaton W. A. Native contacts determine protein folding mechanisms in atomistic simulations.
  Proc. Natl. Acad. Sci. USA 2013, 110, 17874-17879.
- Copeland R. A., Pompliano D. L., Meek T. D. Drug-target residence time and its implications for lead optimization.
  Nat. Rev. Drug Discov. 2006, 5, 730-739.

### How the card is made {#ana2-ligand-method}

The card reads the chunks of the production, because the poses carry the waters near the ligand. Its reference is the
**starting structure of the build**, `01_build/<name>.rst7`: the crystal or the model with its hydrogens, before
minimization (the minimized structure if that file is missing, and in a derived project the start of the replica).
For each ligand, one pass of cpptraj:

- keeps every molecule in the periodic image that follows the one of the start, so a ligand that leaves its site does
  not jump to another image and its RMSD is the real one,
- superposes each frame on the CA atoms of the **pocket**, the protein residues within `--pocket` Å (10) of the ligand
  in the start (all the CA atoms of the protein if the pocket has fewer than six). Lipids are never part of the
  pocket: they exchange during the run,
- computes the RMSD of the heavy atoms of the ligand without refitting it, with the atoms that are equivalent by
  symmetry matched (the flip of a phenyl ring costs nothing),
- keeps the pocket, the ligand and its `--waters` closest waters (50) for the rest.

From there:

- **Pose**: the pose RMSD per frame, its median and interquartile range, the % of frames below 2 Å, and how far the
  centre of the ligand has moved.
- **In the site**: the ligand still touches (a heavy atom within 4.5 Å) at least a quarter of the residues it touched
  in the start. An **exit** is every time it is out for 2 frames in a row or more.
- **Native contacts**: the protein residues with a heavy atom within `--cutoff` Å (4.0) of a heavy atom of the ligand
  in the start. A residue keeps its contact in a frame if one of its atom pairs of the start is still within the
  cutoff plus 1 Å, so a pair that breathes around 4 Å is not lost. **Q** is the fraction of the native contacts kept
  in each frame, a mean with its block error, and a contact is **kept** if it is present in 50 % of the frames or more.
  It is the definition of `nativecontacts` in cpptraj (by residue, against the start), with a looser distance to break
  a contact than to make it.
- **The atom that moves most**: the root mean square displacement of each heavy atom from the start, over the frames
  in the site (at least 10). It says which part moves: an exposed group, a ring that turns.

A ligand with no protein residue within `--pocket` Å in the start is not in a site and gets no card: the log says so
and the job goes on with the others.

### Running it {#ana2-ligand-run}

```bash
makep submit-ligand -q cpu                         # every ligand, in every replica (from the project folder)
makep submit-ligand -q cpu --ligand 9LI            # only this one
makep submit-ligand -q cpu --range 50% -c 4        # the last half, four ligands at a time
```

A ligand is named by its residue name or, with several copies, by its tag (`NAD#2`). The job is not submitted (also
not in a pipeline) if the topology has no ligand. It reads at most 2000 frames spread over the range (`--max-frames`,
or `--stride N`). Each ligand is one pass of cpptraj, so `-c` runs several ligands at a time. With `--ligand`, the
cards of the other ligands stay if they were made on the same range of the same run with the same options. The
options are in [](#ref-ligand), and they can go in makep.conf:

```ini
[ligand]
max_frames = 4000
cutoff = 4.5
```

### Outputs, report and compare {#ana2-ligand-outputs}

In `ligand_results/` (`<ligand>` is the name with `_` for any other sign than a letter or a digit: `NAD_2`):

| File | What it holds |
| --- | --- |
| `summary.json` | every number of every card, with the criteria it was made with |
| `<ligand>_time.dat` | per frame: time (ns), pose RMSD, in the site (0/1), fraction of the starting contacts,
  displacement, Q |
| `<ligand>_contacts.dat` | each native contact with its occupancy and its block error |
| `<ligand>_poses.pdb` | the start, the frame with the median RMSD and the last frame, with the pocket and the waters
  within 3.5 Å of a N or O of the ligand |

`plots_ligand/` has the pose RMSD in time with Q below it (`ligand_<ligand>_pose`) and the occupancy of each native
contact, the most lost first (`ligand_<ligand>_contacts`), in PNG and PDF.

The **Ligand cards** section of `makep report` has a table with a row per ligand (pose RMSD, % below 2 Å, time in the
site, exits, Q, native contacts kept and, if those analyses were run, the ΔG of MM-GBSA, how buried it is from the SASA
and the affinity measured in ChEMBL), and then a card per ligand with a verdict in words, the pose RMSD in time and the
table of its native contacts. The Overview of the report gives each ligand one word:

| Word | When |
| --- | --- |
| bound | in its site in 95 % of the frames or more, no exits, and the pose below 2 Å in 80 % of the frames or more |
| still moving | the median pose of the last quarter is more than 0.5 Å above that of the quarter before |
| moves | in its site, but not all of the conditions of "bound" |
| leaves | in its site in less than 50 % of the frames |

`makep compare` puts the ligands that the replicas, states or projects have in common side by side: the pose, the time
in the site, the exits, Q and the ΔG, with the mean of each group and a row Δ against the reference group with its
95 % interval, and the occupancy of every native contact in every replica ("-" where that residue is not a native
contact of the replica, which is not counted as lost). Two compounds in the same site are paired with
`makep compare ../kras_9li ../kras_bi2852 --ligand 9LI=F0K`.

### Reading the card {#ana2-ligand-reading}

- Look at the time in the site and the exits before the RMSD. A ligand can have a high pose RMSD and stay in its site
  (it turned in the pocket), or a low median RMSD and leave twice for a short time.
- The pose is measured in the frame of the pocket. A pocket that changes shape moves the reference with it.
- Native contacts are contacts by distance. A residue can lose the atom pairs of its native contact and still touch
  the ligand with other atoms, and a residue next to the ligand counts even if it makes no interaction of any type.
- A `*` after an error in compare, or "(no plateau)" in the report, marks a lower bound ([](#errors-and-plateaus)).
- A ΔG of MM-GBSA and a measured affinity are not the same quantity: compare their order between ligands, not their
  values.

## Interactions of each ligand {#ana2-interactions}

`makep submit-interactions` says **with what each ligand interacts, frame by frame**: H bonds, salt bridges,
hydrophobic contacts, π stacking, cation-π, halogen bonds, metals and water bridges, each with its occupancy and
error, its lifetime, how it evolves along the run and whether it was in the starting structure. The partner is
everything that is not water or a free ion of the solvent: the protein, the other ligands, the metals and the lipids.

### The physics and the method {#ana2-interactions-theory}

**The question.** Which groups of the ligand hold on to which residues, waters, metals or lipids, by what kind of
interaction, how often and for how long? It does not say whether the ligand stays in its site or keeps its pose (the
ligand card, [](#ana2-ligand)), nor what each residue adds to the binding energy (MM-GBSA, [](#ana-mmgbsa)).

**The idea.** Watch the ligand as a climber resting on a wall, and each interaction as a hold. In every frame a
checklist, with a ruler and a protractor, ticks the holds that the climber grips. The occupancy is the share of frames
in which a hold is gripped, the stretches how many separate times it is taken, and the lifetime how long each grip
lasts. A climber changes hands on a hold many times without falling: an H bond can break every few picoseconds while
the ligand stays for hours. And the checklist never weighs a grip: it says that two groups sit where an interaction
would be, not what it is worth.

**The physics.** Two atoms of different molecules feel two terms in a fixed-charge force field of Amber (a metal adds
$-C_4 / r_{ij}^{4}$ in the 12-6-4 model and springs in the bonded one, as the metal sites explain:
[](#ana2-metals-theory)):

$$
E_{ij} = \frac{332 \, q_i q_j}{r_{ij}} + \frac{A_{ij}}{r_{ij}^{12}} - \frac{B_{ij}}{r_{ij}^{6}}
$$

- $q_i$, $q_j$: the fixed partial charges of atoms $i$ and $j$ (in e), $r_{ij}$ their distance (in Å), and $E_{ij}$
  in kcal/mol
- $A_{ij}$, $B_{ij}$: the coefficients of the Lennard-Jones repulsion and dispersion of the pair

Each type is a pattern of these terms in water, with its own scale:

- **H bond**: mostly the electrostatics of a positive H with a lone pair (Arunan et al. 2011). In water it replaces
  H bonds with the water: removing one by mutation costs about 0.5 to 1.5 kcal/mol of binding between neutral groups
  and about 3.5 to 4.5 with a charged partner (Fersht et al. 1985).
- **Salt bridge**: the Coulomb attraction of two charges, 83 kcal/mol at 4 Å in vacuum. In water each charge gives up
  part of its solvation to meet the other, and little is left: about 1 kcal/mol at 4 Å with the dielectric constant
  of water, 80, and in proteins from nothing for an exposed pair to a few kcal/mol for a buried one.
- **Hydrophobic contact**: dispersion and, above all, the hydrophobic effect, about 0.8 kcal/mol for each
  $\mathrm{CH_2}$ taken out of water (Tanford 1980). It belongs to the buried surface, as the SASA explains
  ([](#ana-sasa-theory)), not to a pair of atoms.
- **π stacking**: dispersion plus the quadrupoles of the rings, which favour offset and T-shaped stacks over the
  face-to-face one (Hunter and Sanders 1990), about 2.7 kcal/mol for two benzenes in the gas phase (Sinnokrot et al.
  2002), more for larger rings.
- **Cation-π**: a cation on the negative face of a ring, with the polarization of the ring (Ma and Dougherty 1997),
  about 19 kcal/mol for $\mathrm{K^+}$ and benzene in the gas phase and 1 to 3 in water.
- **Halogen bond**: a positive σ hole at the tip of a Cl, Br or I attracts a lone pair along the C-X axis (Auffinger
  et al. 2004), from about 1 kcal/mol for Cl to a few for I.
- **Metal** and **water bridge**: a coordinate bond, and two H bonds through a water that pays in entropy for being
  held.

Fixed charges neither polarize nor have a σ hole, so some types come out too strong or too weak
([](#ana2-interactions-reading)). Each criterion gives each frame a yes or a no, $h(t)$. From the $n$ analysed
frames:

$$
p = \frac{1}{n} \sum_{t=1}^{n} h(t) , \quad
\bar{\tau} = \frac{\Delta t}{m} \sum_{k=1}^{m} \ell_k , \quad
\delta p \approx p (1 - p) \sqrt{\frac{2}{m}}
$$

- $p$: the occupancy, given in %
- $m$: the stretches, the separate times it forms, and $\ell_k$ the length of stretch $k$ in frames, after filling
  gaps of one frame
- $\Delta t$: the time between analysed frames, and $\bar{\tau}$ the mean life that the card shows
- $\delta p$: the error of $p$ for an interaction that switches at random, and slowly compared with $\Delta t$,
  between formed and broken (makep gives the block error, which needs no model: [](#errors-and-plateaus))

The error falls with the stretches, not with the frames: at 50 %, three stretches leave ±20 points and fifty ±5. With
many stretches, $p$ is a population and $-R T \ln [p / (1 - p)]$ the free energy of meeting the criterion against not
meeting it, with the ligand in place and in this force field, as for the measures ([](#ana-measures-theory)):
−2.7 kcal/mol at 99 % and −4.1 at 99.9 %, so near 100 % occupancies no longer tell interactions apart. It is not what
the interaction adds to binding: when it is not formed, water or another group takes its place.

**In makep.** The criteria and their values are in [](#ana2-interactions-criteria), how the frames are read in
[](#ana2-interactions-method).

- **Geometry, not energy.** The energy of one contact cannot be told apart from that of its neighbours and the water,
  and a geometry can be compared with a crystal structure.
- **Thresholds from the literature, checked against measured distributions** and placed in their gaps where there is
  one: the count changes little if a threshold moves. The hydrophobic contact is cut at 4.5 Å, not at the 4.0 Å of
  PLIP (Salentin et al. 2015), where a contact flickers more than twice as often.
- **One row per interaction, not per pair of atoms.** The two O of a carboxylate swap in picoseconds, and by pairs one
  interaction would be two rows at a fraction each.

**Assumptions and limits.**

- An occupancy is not a strength. A buried H bond at 100 % can add less to binding than a hydrophobic contact at 60 %:
  the rows are ordered by how often, not by how much.
- The lifetime belongs to the frames. With 2000 frames of a run saved every 5 ps, 20 ns are read every 10 ps and
  200 ns every 100 ps, while an exposed H bond lives picoseconds. So $\bar{\tau}$ grows with $\Delta t$, and a stretch
  cut by either end of the range is shorter than its real life. Compare lifetimes at the same $\Delta t$. They are
  neither the residence time of the ligand (the ligand card, [](#ana2-ligand-theory)) nor the longer lifetime from a
  correlation function that papers on H bonds report.
- By default it takes up to 2000 frames spread over the whole run, the start included. For a number to report, give
  it the equilibrated part with `--range` ([](#ana-equilibrated)).

**Cost.** The job reads each analysed frame of the chunks whole, with its water, so its time grows with the frames,
the ligands and the size of the system. For 4DST (2000 frames of a 20 ns run, 53 888 atoms with the water): 40 to 68 s
and 2.7 GB.

**References.**

- Arunan E. et al. Definition of the hydrogen bond (IUPAC Recommendations 2011). Pure Appl. Chem. 2011, 83, 1637-1641.
- Fersht A. R. et al. Hydrogen bonding and biological specificity analysed by protein engineering. Nature 1985, 314,
  235-238.
- Tanford C. The hydrophobic effect: formation of micelles and biological membranes, 2nd edition. Wiley 1980.
- Hunter C. A., Sanders J. K. M. The nature of π-π interactions. J. Am. Chem. Soc. 1990, 112, 5525-5534.
- Sinnokrot M. O., Valeev E. F., Sherrill C. D. Estimates of the ab initio limit for π-π interactions: the benzene
  dimer. J. Am. Chem. Soc. 2002, 124, 10887-10893.
- Ma J. C., Dougherty D. A. The cation-π interaction. Chem. Rev. 1997, 97, 1303-1324.
- Auffinger P., Hays F. A., Westhof E., Ho P. S. Halogen bonds in biological molecules. Proc. Natl. Acad. Sci. USA
  2004, 101, 16789-16794.
- Salentin S., Schreiber S., Haupt V. J., Adasme M. F., Schroeder M. PLIP: fully automated protein-ligand interaction
  profiler. Nucleic Acids Res. 2015, 43, W443-W447.

### The criteria {#ana2-interactions-criteria}

Every type is decided from geometry, with the chemistry (donors, acceptors, charged groups, apolar carbons, aromatic
rings) read from the bonds of the topology, never from atom names. Each threshold has a key in makep.conf and an
option of the job (`hbond_da_max` is `--hbond-da-max`). The defaults of makep:

| Type | Criterion (default) | Keys |
| --- | --- | --- |
| H-bond | D...A at most 3.5 Å, D-H...A at least 120°, and at a lone acceptor (carbonyl, hydroxyl, ether, N) H...A-X at
  least 90° with each heavy neighbour X | `hbond_da_max`, `hbond_dha_min`, `hbond_hax_min` |
| Salt bridge | the closest charged atoms of a cation and an anion within 4.0 Å | `salt_d_max` |
| Salt bridge (water-mediated) | a water bridge between two groups of opposite charge that are not in contact | those of
  the water bridge |
| Water bridge | one water (or two) between the ligand and its partner, each link an H bond with the criterion above |
  `water_order_max` (2) |
| Hydrophobic | apolar carbons (bound only to C or H) of the two residues within 4.5 Å | `hyd_d_max` |
| π-stacking | ring centres within 5.5 Å, planes within 30°, lateral offset at most 3.0 Å | `pi_d_max`,
  `pi_par_ang_max`, `pi_par_offset_max` |
| π-stacking (T-shaped) | ring centres within 6.0 Å, planes at 50° or more, offset at most 2.0 Å | `pi_t_d_max`,
  `pi_t_ang_min`, `pi_t_offset_max` |
| Cation-π | the centre of charge within 6.0 Å of the ring centre and within 45° of its normal | `catpi_d_max`,
  `catpi_theta_max` |
| Halogen bond (geometric) | X...A up to the sum of the Bondi radii plus 0.2 Å, and C-X...A at least 140° |
  `xb_d_extra`, `xb_cxa_min` |
| Metal | a N, O or S within 2.8 Å of the metal (3.0 Å for Ca, 3.1 Å for Sr, 3.2 Å for Ba, as metals) | `metal_d_max`,
  `metal_d_max_ca`, `metal_d_max_sr`, `metal_d_max_ba` |

Rules that matter when you read the numbers:

- **Equivalent atoms count as one.** The two O of a carboxylate or the NH1 and NH2 of an Arg give one row, while what
  is not equivalent is never merged (the OD1 and ND2 of an Asn, the two N of a His). A carboxylate, phosphate or
  sulfate accepts as one group: of each donor, its oxygen with the shortest H...A counts, without the angle at the
  acceptor. The atom of each frame is kept in the events.
- **A salt bridge and its H bond are one row.** The row says in which % of its frames there is also an H bond between
  the two groups, and that H bond is not listed again.
- **"strong"** is the % of frames that also pass the criterion of `hbond` in cpptraj (3.0 Å and 135°). For hydrophobic
  contacts of the start, the card says whether they pass the 4.0 Å of PLIP.
- **Water bridges** follow each water by its identity, so the card says which waters make a bridge. Bridges through
  two waters are stored, and start hidden on the card.
- **The lipids of a membrane are one partner, "lipids"**: they exchange, and each lipid in its own row would give many
  rows at a few %. The row says how many different lipids make it.
- **Repulsions** (two groups of the same charge within `salt_d_max` in 10 % of the frames or more) and residues whose
  perceived formal charge differs from the sum of their partial charges by `charge_check_tol` (0.35 e) are warnings.
- **Not computed**: anion-π, C-H...O, contacts of S, amide-π and n→π*.

### How it works {#ana2-interactions-method}

The job reads the chunks directly, without cpptraj, so every water keeps its identity. In each frame, every molecule
is moved whole to the periodic image closest to the ligand, with the cell of that frame. The frames are split between
the CPUs of the job (4 by default), and it reads at most 2000 frames of the range (`--max-frames`, `--stride`).

The **starting structure** of the build goes first, but it is not a frame and does not count in any occupancy: it says
which interactions were already there. Its hydrogens were placed by tleap, so for donors that rotate (OH, SH, NH3+)
and waters the start counts by distance only, and the interaction is "possible" rather than "yes".

For each interaction the job gives its **occupancy** (% of frames) with its block error and whether it reaches a
plateau, its occupancy **by quarters** of the run (a mean can hide a drift, a jump or a late arrival), its **lifetime**
(the stretches of consecutive frames with it, after closing gaps of `life_tol_frames` frames, 1), its atoms and mean
distance, and what is particular to its type. Per residue of the partner it also gives the % of frames with at least
one H bond with the strict criterion (3.0 Å and 135°, also inside a salt bridge): the number that compare uses for H
bonds.

### Running it and changing a threshold {#ana2-interactions-run}

```bash
makep submit-interactions -q cpu                        # every ligand, every replica
makep submit-interactions -q cpu --ligand GCP           # redo one ligand
makep pipeline -q cpu --jobs "ligand interactions"      # with the card of each ligand
```

It is not submitted if the topology has no ligand. With `--ligand`, the results of the other ligands stay if they are
of the same range of the same run, with the same method and thresholds.

**To change a threshold for a project**, put it in `[interactions]` of its makep.conf (`makep conf` writes the template
with the 30 thresholds commented, each with its default, unit and meaning):

```ini
[interactions]
hbond_da_max = 3.3
hyd_d_max = 4.0
```

For one analysis only, give it on the command line: `makep submit-interactions -q cpu --hbond-da-max 3.3`. A value
outside its sensible range (35 for 3.5, a negative angle) is an error that says the range, the unit and the default,
and nothing is submitted. So are values that do not fit together, such as `hbond_da_max` above `salt_d_max` (an H bond
between two charged groups is counted in their salt bridge, so it would appear nowhere).

The thresholds an analysis used are kept in its metadata ([](#outdated)). `makep status` shows an analysis made with
other thresholds than those of makep.conf now as outdated ("with other interaction thresholds: hbond_da_max 3.5 A (now
3.3 A)"), and `makep pipeline --outdated` redoes it with those of makep.conf. A threshold given on the command line
belongs to that analysis: status does not compare it and `--outdated` keeps it (submit again without it to follow
makep.conf). `methods.txt` names the thresholds that are not the defaults, and `makep compare` warns when replicas
used different ones: their occupancies are not comparable. All of them are in [](#ref-interactions).

### Outputs, the card and compare {#ana2-interactions-outputs}

In `interactions_results/`, for each ligand:

| File | What it holds |
| --- | --- |
| `summary.json` | every interaction with its occupancy, error, quarters, lifetime, atoms and start, the repulsions and
  the criteria |
| `<ligand>_interactions.csv` | every interaction, without any threshold |
| `<ligand>_events.npz` | every event frame by frame with what was measured, also candidates beyond the criteria |
| `<ligand>_interactions.pml` | PyMOL, with the representative frame inside: a dotted line per interaction of 30 % or
  more present in it, coloured by type |
| `<ligand>_representative.pdb`, `<ligand>_snapshots.pdb` | the representative frame, and one MODEL per threshold of the
  card that gives another frame |

`plots_interactions/` has the fingerprint in time (`interactions_<ligand>_fingerprint`) and the 2D diagram
(`interactions_<ligand>_2d`), in PNG and PDF, for figures.

The **Interactions** section of `makep report` has one card per ligand:

- A sentence: how many interactions are present in 30 % of the frames or more, and, of those of the start, how many are
  kept (50 % or more), which are lost and how many are new.
- A **threshold slider** (30 % by default, 0 to 95 % in steps of 5) and a button per type, acting on all the views.
- A **3D viewer** that shows, for each step of the slider, a real frame in which the interactions visible at that
  threshold are present together (it says which frame). An interaction that is visible but not in that frame is not
  drawn, and its row says "not in this snapshot".
- A **2D diagram**: the ligand with a dotted line from the atom of each interaction to the label of its residue, with
  its %. The 2D coordinates are those of the PDBe, which the portal downloads to `00_source/depiction/<ID>.cif`. A
  ligand that PDBe does not have is drawn as the projection of its atoms, and the diagram says so.
- The **fingerprint**: a row per interaction with its details (atoms, "strong", the waters, how long it lasts), its
  occupancy with the block error (`*` without plateau), ◆ if it was in the start and ◇ if it was possible there, and a
  strip of when it is present.
- The warnings at the top, the criteria in use and what the force field does not describe at the end, and a table of
  the H bonds with the strict criterion per residue (from 10 %).

`makep compare` matches interactions by type, residue (its PDB number) and atoms. Without groups it gives the occupancy
± error of each replica. With states or projects it gives the Δ of each group against the reference (`--ref`, or the
one called WT or proposal, or the first) and lists those that change 30 points or more (`--min-change`) and more than
their 95 % interval: a Welch interval over the replicas when both groups have two or more, and with one replica each,
the interval of their block errors, which only measures the noise inside each run (the note says which). The section
**Ligand H bonds** compares the strict H bonds per residue the same way, with a His that is HIE in one state and HID
in another as one row.

### Reading the results {#ana2-interactions-reading}

The criteria are geometric on a fixed-charge force field:

- **Salt bridges** are overstabilized (Debiec et al. 2014): the occupancy of one exposed to water is an upper bound.
- **Cation-π** is underestimated (no polarization of the ring): a high occupancy is credible, a lost one may be the
  model.
- **Halogen bonds** have no σ hole with a point charge on the halogen: what is counted is geometry.
- **Water bridges**: their lifetimes depend on the water model and on how often the frames are saved. TIP3P
  diffuses faster than real water, so with `water = tip3p` bridging waters stay less. OPC, the default, diffuses
  close to real water.
- **An occupancy needs its error and its strip**: a 41 % that flickers every frame is not a 41 % that holds for half
  the run. An interaction lost or gained in the first quarter is often the end of the equilibration: analyse the
  equilibrated part (`--range`, [](#errors-and-plateaus)).

## Metal sites {#ana2-metals}

`makep submit-metals` follows the coordination of every metal site along the run: whether each metal keeps the same
donors, at which distances compared with the typical ones, and what enters or leaves its first shell. A metal is an
atom of Mg, Ca, Sr, Ba, Ti, V, Cr, Mn, Fe, Co, Ni, Cu, Zn, Mo, Cd, W or Hg in the topology (not the alkali ions, nor
Al, Ga, Pd, Pt, Ag or Au): a Mg2+ or Zn2+ ion, each Fe of an iron-sulfur cluster, the Fe of a heme. A site is the
residue that holds the metal, in the **bonded model** if the topology binds it to other residues (MCPB.py) and the
**nonbonded model** otherwise. The job is not submitted if there is no metal.

### The physics and the method {#ana2-metals-theory}

**The question.** Does each metal keep the donors it has in the structure, at their typical distances in proteins,
and does anything enter or leave its first shell during the run? It does not say how long one water stays on the
metal ([](#ana2-hydration)), how a ligand bound to the metal meets the rest of its pocket ([](#ana2-interactions)),
nor whether the model, the charge and the spin of the site are right, which the build chooses ([](#system-metals)).

**The idea.** A metal sits at the centre of the few atoms that touch it, its first shell: the N of a His, the O of a
carboxylate or of a water, the S of a Cys. Each is held at about 2.0 to 2.4 Å, nearly the same in every protein,
while the next atoms (the second O of a carboxylate, a water bound to the shell) stand at 3 Å or more. Draw a
sphere in that gap around the metal and, in each frame, count who is inside, measure how far each one is, and note
who leaves and who comes in.

What can happen depends on the model. A bonded model ties the metal to its donors with springs: they stretch but never
break, so the question is whether a spring creeps or the core of a cluster folds. A nonbonded model makes the metal a
charged ball that draws in whatever is negative and close: donors come and go, but the ball knows only charge and
size, so it can pull a charged donor too close or take one donor too many.

**The physics.** A Mg2+ usually has six O in an octahedron and a Ca2+ six to eight, most often seven. A Zn2+ has
four donors in a tetrahedron (five in some catalytic sites), like each Fe of a [4Fe-4S] cluster, and the Fe of a heme
the four N of its ring and one or two more above and below. For a metal $M$ and each N, O or S atom $j$ around it,

$$
d_j(t) = \left| \mathbf{r}_j(t) - \mathbf{r}_M(t) \right| , \quad
\mathrm{CN}(t) = \sum_{j} \mathbf{1}\left[ d_j(t) \le d_{\mathrm{c}} \right]
$$

- $\mathbf{r}_M(t)$, $\mathbf{r}_j(t)$: the positions of the metal and of atom $j$ in frame $t$
- $\mathbf{1}[\cdot]$: 1 when the condition holds, 0 otherwise
- $d_{\mathrm{c}}$: the cutoff of the first shell, 2.8 Å (3.0 Å for Ca, 3.1 for Sr and 3.2 for Ba)
- $j$ in the sum: every N, O and S of the residues within 8 Å of the metals at the start, those of its own residue
  (the S of a cluster, the N of a heme) and of the closest waters included

For each donor of the start, over the $n$ analysed frames,

$$
p_j = \frac{1}{n} \sum_{t=1}^{n} \mathbf{1}\left[ d_j(t) \le d_{\mathrm{c}} \right] , \quad
p_j^{\mathrm{typ}} = \frac{1}{n} \sum_{t=1}^{n} \mathbf{1}\left[ \left| d_j(t) - d_{\mathrm{typ}} \right| \le \delta
\right]
$$

- $p_j$: "Bound". A donor of the start is lost when $p_j < 0.5$, and any other N, O or S (not a water) of a residue
  within 8 Å at the start is gained when its $p_j \ge 0.1$
- $d_{\mathrm{typ}}$: the typical distance of that metal and donor element in proteins (Harding 2006), with its own
  value for the S of a Met on a Cu, $\delta$ = 0.3 Å, and $p_j^{\mathrm{typ}}$ "In range". It exists for the usual
  donors of Mg, Mn, Fe, Co, Ni, Cu, Zn and Mo and for the O of a Ca, and the other metals have no "In range"

EXAFS measures, on a sample, the mean distance from the metal to each shell of neighbours (all the N and O together,
the S apart) to about 0.02 Å, and their number to about one, averaged over every atom of that metal.

In a bonded model (MCPB.py, Li and Merz 2016) each bond of the metal is a spring:

$$
E = k \left( d - r_0 \right)^2 , \quad \langle d \rangle - r_0 \approx \frac{R T}{k \, r_0} , \quad
D_j = \max_{q} \bar{d}_j^{(q)} - \min_{q} \bar{d}_j^{(q)}
$$

- $k$, $r_0$: the force constant and the equilibrium length of the bond in the topology
- $\langle d \rangle - r_0$: where a spring alone sits, 0.003 Å above $r_0$ for $k$ = 80 kcal/(mol Å²) and $r_0$ =
  2.3 Å, while each frame swings by $\sqrt{R T / 2 k}$ = 0.06 Å around it. A larger offset is the rest of the site
  pulling on it
- $\bar{d}_j^{(q)}$: the mean of bond $j$ in quarter $q$ of the analysed frames, and $D_j$ its drift

In a nonbonded model the metal is a charged Lennard-Jones sphere (with OPC water, the default, the ions of Li et al.
2020):

$$
U_j(d) = \frac{332 \, q_M q_j}{d} + \frac{A_{Mj}}{d^{12}} - \frac{B_{Mj}}{d^{6}} - \frac{C_{4}}{d^{4}}
$$

- $q_M$, $q_j$: the formal charge of the ion (+2 for a Mg2+) and the charge of atom $j$ (in e), $d$ their distance
  (in Å), and $U_j$ in kcal/mol
- $A_{Mj}$, $B_{Mj}$: the coefficients of the Lennard-Jones repulsion and dispersion of the pair, and $C_4$ the
  attraction of the ion for the dipole it induces in atom $j$, zero in the 12-6 model

With one radius, a 12-6 divalent ion cannot give both its hydration free energy and its distance to the water: each
set of parameters picks one or splits the error, and the $C_4$ term is there to give both (Li and Merz 2014).
Nothing in $U_j$ points in a direction or counts donors: the shell is whatever packs best around a charged sphere.

**In makep.** One pass of cpptraj (Roe and Cheatham 2013) over the chunks ([](#ana2-metals-method)).

- **One cutoff in the gap, 2.8 Å**, that of MCPB.py and the default of the interactions analysis
  ([](#ana2-interactions-criteria)): in crystal structures the gap lies between 2.6 and 3.0 Å for a Mg2+ or a
  transition metal.
- **One typical distance per metal and donor element.** The ± 0.3 Å window is wide to cover what the table ignores:
  the kind of donor, the coordination number and the oxidation state.
- **Gained from 10 % and lost below 50 %**, rules of thumb: fewer frames inside are noise of the cutoff, and a donor
  out more than half the time no longer belongs to the site.
- **A bonded site is judged by its drift, not by its offset**: a drift is the site changing, a constant offset is
  not.
- **A nonbonded donor is judged against the typical distance and the start**, because a bidentate carboxylate is
  already far from the typical distance in the crystal.
- **The core of a cluster, pair by pair**: its metals are 1-3 pairs in MCPB.py, kept apart only by the bonds and
  angles of the site.

**Assumptions and limits.**

- A bonded donor cannot leave: its "Bound" of 100 % and its distance near $r_0$ are built into the model, and $r_0$
  is the distance of the structure or of its QM model, right or wrong.
- A nonbonded ion errs the other way: it tends to take one donor too many, a Zn2+ above all, and to sit too close to
  charged ones (Li and Merz 2017). The Mg2+ of 4DST sits about 0.2 Å closer than typical to two phosphate O of the
  GCP (0.1 Å with the 12-6-4 term), still "In range": read the notes ([](#ana2-metals-reading)).
- The model fixes the chemistry: the oxidation state, the spin, the bonds and the protonation of what binds the
  metal (a water on a Zn2+ never becomes a hydroxide).
- Some metals exchange slowly. In water, a Mg2+ swaps a water of its shell in about a microsecond, a
  Zn2+ or a Mn2+ in about tens of nanoseconds and a Ca2+ in a nanosecond or less (Helm and Merbach 2005). A change in
  the shell of a Mg2+ within tens of nanoseconds is more often a site incomplete at the start or the model.
- The cutoff is sharp. A donor near 2.8 Å flickers in and out of the count without any chemistry: look at its
  distance in the figure.
- No angles and no error bars. A coordination number of 4 can be a tetrahedron or a square (CheckMyMetal tells them
  apart on a structure, Zheng et al. 2017), and the fractions are those of one run: `makep compare` says whether the
  replicas agree.
- By default it takes up to 5000 frames spread over the whole run, the start included. For a number to report, give
  it the equilibrated part with `--range` ([](#ana-equilibrated)).

**Cost.** Reading the chunks with all their atoms dominates, so the time grows with the analysed frames and the size
of the box. For the 4DST of the tests (38 328 atoms with the water, two Mg2+), 4000 frames take about 25 s on one
CPU, and 2000 frames 10 s.

**References.**

- Harding M. M. Small revisions to predicted distances around metal sites in proteins. Acta Crystallogr. D 2006, 62,
  678-682.
- Li P., Merz K. M. MCPB.py: a Python based metal center parameter builder. J. Chem. Inf. Model. 2016, 56, 599-604.
- Li Z., Song L. F., Li P., Merz K. M. Systematic parametrization of divalent metal ions for the OPC3, OPC, TIP3P-FB,
  and TIP4P-FB water models. J. Chem. Theory Comput. 2020, 16, 4429-4442.
- Li P., Merz K. M. Taking into account the ion-induced dipole interaction in the nonbonded model of ions. J. Chem.
  Theory Comput. 2014, 10, 289-297.
- Li P., Merz K. M. Metal ion modeling using classical mechanics. Chem. Rev. 2017, 117, 1564-1686.
- Helm L., Merbach A. E. Inorganic and bioinorganic solvent exchange mechanisms. Chem. Rev. 2005, 105, 1923-1960.
- Zheng H., Cooper D. R., Porebski P. J., Shabalin I. G., Handing K. B., Minor W. CheckMyMetal: a macromolecular
  metal-binding validation tool. Acta Crystallogr. D 2017, 73, 223-233.
- Roe D. R., Cheatham T. E. PTRAJ and CPPTRAJ: software for processing and analysis of molecular dynamics
  trajectory data. J. Chem. Theory Comput. 2013, 9, 3084-3095.

### How it works {#ana2-metals-method}

The job reads the chunks, because the waters are half the first shell of a Mg2+ and the full trajectory has none. It
compares the **start** of the build (before minimization), the **minimized** structure and the **dynamics**.

- **Donors**: the N, O and S of other residues within 2.8 Å of the metal in the start (3.0 Å for Ca, 3.1 for Sr, 3.2
  for Ba), those the topology bonds to the metal, and the N, O and S of ligands up to 4.0 Å ("near").
- For each donor: its distance in the three structures (mean, deviation, minimum and maximum in the dynamics), the
  **typical distance** for that metal and donor in proteins, the % of frames within 0.3 Å of it, and the % of frames
  it stays bound (within the cutoff).
- The **coordination number** per frame, with the atoms of the same residue (the S of a cluster) and the waters. Each
  frame keeps the `--waters` closest waters per site (10) and counts those within the cutoff. **Gained** donors come
  in 10 % of the frames or more without being there at the start, and **lost** ones are bound less than half the time.
- The **core** of a cluster by pairs of elements (Fe-S, Fe-Fe). It is deformed in a frame where a metal-metal distance
  moves more than 0.5 Å from the start or falls below 2.2 Å.
- For a **bonded site**, each bond of the metal with its r0 and the mean of the dynamics minus r0 (a note from 0.03 Å
  on average). What decides whether the site is sound is whether a bond **drifts**: a warning if the means of two
  quarters of the run differ by 0.05 Å or more. With fewer than 10 frames per quarter the run is too short to tell.
- For a **nonbonded site**, a note on the donors that stay more than 0.15 Å from both the typical distance and the
  start. If one is charged (a partial charge of -0.75 e or less: a carboxylate, a phosphate), it proposes the 12-6-4
  model of Li and Merz (`[metals] A:203 = nonbonded 1264` in system.conf and a new build), otherwise a bonded model.

### Running it {#ana2-metals-run}

```bash
makep submit-metals -q cpu                     # in every replica
makep submit-metals -q cpu --max-frames 0      # every frame of the chunks
```

By default it reads at most 5000 frames of the range. The options are in [](#ref-metals), and `waters` can go in
`[metals]` of makep.conf.

### Outputs, report and compare {#ana2-metals-outputs}

`metals_results/` has `summary.json`, `distances.dat` (time and one column per donor) and `coordination.dat` (time,
coordination number and waters of each metal). `plots_metals/site_<site>` has a figure per site with the distances of
each donor in time, the band of the typical distance, and the coordination number.

The **Metal sites** section of the report has, for each site, its model, the table of donors (with r0 and the mean
minus r0 for a bonded site, marked if it drifts), the coordination (start, minimized, dynamics, waters, gained, lost),
the core of a cluster and the notes. Under each site, folded, it draws the distance of each metal to its donors
against time (the typical distance in a grey band) and the coordination number, from `distances.dat` and
`coordination.dat`. A nonbonded Mg2+ that starts with fewer than 6 donors gets a warning: something
that bound it is not in the build, often its crystal waters (`metal_waters = yes` in system.conf keeps them), and what
comes in first takes their place. `makep compare` gives, for each
site the replicas share, one column per replica and the mean of each group.

### Reading the results {#ana2-metals-reading}

- A nonbonded ion comes out too close to charged donors, and the ± 0.3 Å of the typical range does not catch it: read
  the notes (the physics above, [](#ana2-metals-theory)).
- A bonded site holds its donors by construction: read whether a bond drifts or the core opens, not the offset from
  r0. In a cluster, the 1-4 pairs inside the site can pull the bonds below r0, and the note says when
  `mcpb_14 = exclude` in system.conf would remove them ([](#system)).
- The waters are counted, not followed: two waters in the shell may be different waters each frame. How long the same
  water stays is [](#ana2-hydration).

## Pockets {#ana2-pockets}

`makep submit-pockets` finds the **pockets** of the protein along the run: where they are, how often each point is part
of a pocket, how large each one is in every frame, when it opens, which residues line it and what fills it. It can also
follow a site you choose. It reads the full trajectory (aligned, without water). Without `-q`, the site profile can
send it to a queue of its own ([](#queues-and-qos)).

### The physics and the method {#ana2-pockets-theory}

**The question.** Where does the protein have a hollow that could hold a water or a ligand, how often and how large
is it along the run, and what lines it and fills it? It does not say whether a ligand binds there: for a ligand in its
site, the ligand card says whether it stays ([](#ana2-ligand)) and MM-GBSA estimates its binding energy
([](#ana-mmgbsa)). The water around the whole protein is in [](#ana2-hydration).

**The idea.** Roll two balls over the protein: a marble the size of a water molecule and a ping-pong ball about twice
as wide. A pocket is where the marble gets in and the ping-pong ball, coming from outside, does not: a groove, a cleft,
a buried cavity. mdpocket asks the same with other tools: it fills the gaps between the atoms with empty spheres that
touch four of them, the alpha spheres, and keeps those of middle size. Count, for each point of a fixed grid, the
frames in which it is in a pocket, and the map is a long-exposure photograph: a pocket that is always there comes out
bright, one that opens now and then faint. The border, and so the volume, comes from the sizes of the balls and of the
atoms: there is no true volume, only that of one definition.

**The physics.** The makep engine measures, on a grid of step $h$, the distance from each point $\mathbf{x}$ to the
van der Waals surface, and from it the free space that a probe of radius $r_{\mathrm{p}}$ sweeps:

$$
D(\mathbf{x}) = \min_{i} \left( \left| \mathbf{x} - \mathbf{r}_i \right| - R_i \right) , \quad
F_{\mathrm{p}} = \bigcup_{\mathbf{c} \, : \, D(\mathbf{c}) \ge r_{\mathrm{p}}}
B \left( \mathbf{c}, D(\mathbf{c}) \right)
$$

- $\mathbf{r}_i$, $R_i$: the position and the van der Waals radius of atom $i$, without the probe, hydrogens included
- $B(\mathbf{c}, D(\mathbf{c}))$: the largest empty ball centred on the grid point $\mathbf{c}$
- $F_{\mathrm{p}}$: the points inside an empty ball at least as large as the probe, bounded by the molecular
  (Connolly) surface of the probe, the one of the SASA ([](#ana-sasa-theory)), and $F_{\mathrm{L}}$ the same for the
  large probe $r_{\mathrm{L}}$

The pocket of frame $t$ and the frequency of each point over the $n$ analysed frames:

$$
P_t = \left\{ \mathbf{x} \in F_{\mathrm{p}} : d(\mathbf{x}, S) > \delta \right\} , \quad
f(\mathbf{x}) = \frac{1}{n} \sum_{t=1}^{n} \mathbf{1} \left[ \mathbf{x} \in P_t \right]
$$

- $S$: the solvent, the part of $F_{\mathrm{L}}$ connected to the edge of the grid
- $\delta$: the trim, so that a film of shallow grooves does not join every pocket into one
- $\mathbf{1}[\cdot]$: 1 when the condition holds, 0 otherwise

A pocket is a connected region of points with $f$ at `--frequency` or more, of 30 Å³ at least (10 points with
mdpocket), and its Region in the tables is its number of points times $h^3$. The map is the same with mdpocket, where
$P_t$ is the points next to the centres of the alpha spheres of its pockets (Le Guilloux et al. 2009, Schmidtke et
al. 2011). The makep engine measures each followed region in every frame:

$$
V(t) = h^3 \left| F_{\mathrm{p}}(t) \cap \Omega \right| , \quad E(t) = h^3 \left| P_t \cap \Omega \right| , \quad
o(t) = \begin{cases} 1 & E(t) \ge V_{\mathrm{open}} \\ 0 & E(t) < V_{\mathrm{close}} \\ o(t - 1) & \text{otherwise}
\end{cases}
$$

- $|\cdot|$: the number of grid points
- $\Omega$: the region with the points of $f \ge$ 10 % connected to it (a site keeps its own points)
- $V(t)$: the volume per frame, the free space of the probe in the region, enclosed or not
- $E(t)$: the part of it that is a pocket in that frame
- $o(t)$: open or closed, with hysteresis between $V_{\mathrm{open}}$, 30 Å³ (the volume of one molecule in liquid
  water), and $V_{\mathrm{close}}$, 10 Å³, so that noise around one threshold is no opening. Open (%) is its mean

The definition weighs more than the grid: a wall moved by $\Delta R$ changes the volume by about
$S_{\mathrm{w}} \Delta R$, with $S_{\mathrm{w}}$ its area, some 30 Å³ in a pocket of 300 Å³ for 0.1 Å. No experiment
measures this volume.

The water that the makep engine counts in a pocket shows its hydrophobicity in the force field: an enclosed apolar
pocket holds less water than a polar one, water that cannot complete its H bonds and that a ligand gains by
displacing (Young et al. 2007). A buried pocket exchanges its water slowly: its count can still be that of the start.

**In makep.** The options and the tables are in [](#ana2-pockets-engines) and [](#ana2-pockets-map).

- **Two probes and a trim, the method of KVFinder (Guerra et al. 2021), here of 1.4 Å, 3 Å and 1 Å by default**
  (KVFinder takes 4 Å and 2.4 Å by default). They draw a smooth border with a mouth and a depth. A threshold on how
  buried each point is would draw a jagged one that flickers between frames: buriedness is only a descriptor.
- **The volume per frame in the widened region $\Omega$.** It holds what the pocket gains in some frames, so the
  volume per frame can exceed the Region.
- **The radii of Bondi (1964) by element, 1.10 Å for hydrogen (Rowland and Taylor 1996)**, whatever the force field,
  whose polar hydrogens can have no radius.
- **One global grid, 0.5 Å by default, for every replica of the makep engine.** Their maps fall on the same
  points, and `makep compare` gives how alike two of them with the same step and fitted to the same reference
  are, with the weighted Tanimoto
  $\sum \min(f_a, f_b) / \sum \max(f_a, f_b)$.
- **Polarity atom by atom, by the area that faces the pocket, with N, O, P and their hydrogens polar.** A scale by
  residue gives a backbone O the hydrophobicity of a side chain: the Kyte and Doolittle (1982) value is only to
  compare with the literature.

**Assumptions and limits.**

- An open pocket is not a binding site, and makep gives no druggability score. Those of other programs, such as the
  Dscore of SiteMap (Halgren 2009) or the drug score of fpocket (Schmidtke and Barril 2010), are fitted on their own
  pockets and cannot take the volumes of makep.
- A ligand that binds only the open form pays $-R T \ln p$ for a pocket open a fraction $p$ of the time, 1.8 kcal/mol
  for 5 % and 4.1 for 0.1 % at 300 K, if the run opens and closes it many times, as for the measures
  ([](#ana-measures-theory)).
- Compare volumes within one engine and one set of values, never with a crystal structure or another program.
- Open is a definition: 30 Å³ of pocket in the region with the makep engine, any alpha sphere with mdpocket. A
  pocket whose walls part until the large probe gets in closes while its volume per frame stays.
- The map is made on the full trajectory, fitted on the CA of the whole protein: a pocket of a domain that moves
  against the rest smears and can fall below `--frequency` (fit on that domain with `--super-ref` and `--super-mask`,
  [](#ana-super-ref)).
- Water, ions and, by default, lipids are not wall: a pocket is the room that water fills in the run.
- A pocket missing from one half of the run (Both halves) or from a replica has not converged.
- By default it takes up to 1000 frames spread over the whole run, the start included. For a number to report, give
  it the equilibrated part with `--range` ([](#ana-equilibrated)).

**Cost.** mdpocket without following, the default, takes 23 to 32 s and 0.4 to 0.8 GB for 1000 frames of 4DST, and
following a region is its slow step ([](#ana2-pockets-engines)). The makep engine takes about 2 s per frame and CPU
for the grid with 3000 atoms (half the step is 8 times as many points). Its whole job, water included, takes under
half an hour for 1000 frames of 4DST on 8 CPUs.

**References.**

- Le Guilloux V., Schmidtke P., Tufféry P. Fpocket: an open source platform for ligand pocket detection. BMC
  Bioinformatics 2009, 10, 168.
- Schmidtke P., Bidon-Chanal A., Luque F. J., Barril X. MDpocket: open-source cavity detection and characterization
  on molecular dynamics trajectories. Bioinformatics 2011, 27, 3276-3285.
- Guerra J. V. S., Ribeiro-Filho H. V., Jara G. E., Bortot L. O., Pereira J. G. C., Lopes-de-Oliveira P. S.
  pyKVFinder: an efficient and integrable Python package for biomolecular cavity detection and characterization in
  data science. BMC Bioinformatics 2021, 22, 607.
- Bondi A. van der Waals volumes and radii. J. Phys. Chem. 1964, 68, 441-451.
- Rowland R. S., Taylor R. Intermolecular nonbonded contact distances in organic crystal structures: comparison with
  distances expected from van der Waals radii. J. Phys. Chem. 1996, 100, 7384-7391.
- Kyte J., Doolittle R. F. A simple method for displaying the hydropathic character of a protein. J. Mol. Biol. 1982,
  157, 105-132.
- Halgren T. A. Identifying and characterizing binding sites and assessing druggability. J. Chem. Inf. Model. 2009,
  49, 377-389.
- Schmidtke P., Barril X. Understanding and predicting druggability. A high-throughput method for detection of drug
  binding sites. J. Med. Chem. 2010, 53, 5858-5867.
- Young T., Abel R., Kim B., Berne B. J., Friesner R. A. Motifs for molecular recognition exploiting hydrophobic
  enclosure in protein-ligand binding. Proc. Natl. Acad. Sci. USA 2007, 104, 808-813.

### Two engines {#ana2-pockets-engines}

- **`--engine mdpocket`** (the default): mdpocket of fpocket 4 (Schmidtke et al. 2011), the usual tool for pockets
  along a trajectory, with pockets made of alpha spheres and a Monte Carlo volume per frame. Following a pocket frame
  by frame is its slow step (about 5 s per frame and pocket with 13 600 atoms), so by default it follows none: it
  gives the map, its pockets and the sites of `--site`. `--pockets N` follows the N largest and the pocket of each
  ligand.
- **`--engine makep`**: the grid engine of makep. On a 0.5 Å grid, a pocket is the space that a probe of 1.4 Å reaches
  and a probe of 3 Å coming from outside does not, more than 1 Å from that outside (the method of KVFinder), with the
  radii of Bondi. The volume of a pocket in a frame is the space the small probe reaches in its region, widened to the
  points connected to it that are a pocket in 10 % of the frames or more ([](#ana2-pockets-theory)). It follows every
  pocket (any `--pockets` but 0) and measures much more of each, at about 2 s per frame with 3000 atoms.

Use mdpocket to compare with published work, and the makep engine for volumes on a fine grid with no Monte Carlo
noise, every pocket followed, their shape, chemistry and water, and how they open, merge and move together. Do not
compare volumes between engines: compare warns if the replicas used different ones.

> **Note.** With the makep engine, a site wider than the large probe (a mouth and an interior where a 3 Å sphere fits)
> is solvent, not a pocket, so a large open site may not come out. Follow it with `--site`, or use mdpocket.

### The map and the followed pockets {#ana2-pockets-map}

Both engines give a **frequency map**: for each point of the grid, the % of frames in which it is in a pocket. A
**pocket** is a connected region of the points at `--frequency` % or more (50), from the largest. For each followed
pocket or site, the job gives its volume per frame, the % of frames it is open, how many times it opens and the
longest opening (40 % open can be one opening or many), the residues that line it in 30 % of the frames it is open, and
**what is there**: the % of its points within 2 Å (fills) and 4 Å (touches) of each ligand and of the lipids. It names
the pocket of each ligand, and the empty site of a ligand of the crystal that was not built. The map of each half of
the run says whether each pocket is in both ("Both halves").

With the makep engine, every followed region also has:

- **open with hysteresis**: it opens when 30 Å³ of its region are a pocket and closes below 10 Å³, so noise around a
  threshold is not an opening,
- its **shape and chemistry**: the polar and apolar area facing it, the Kyte-Doolittle hydropathy and the charge of
  its residues, depth, mouths, enclosure, buriedness, and the H bond donors and acceptors of its wall (and those with
  no partner),
- its **water and ions**, from the chunks fitted to the full trajectory: the waters in it, their density relative to
  the water near the protein, and the frames in which it is dry,
- **merges and splits**, and the **pairs of regions whose volumes move together**: a Pearson r with a 95 % interval
  from the effective number of frames (Bretherton et al. 1999), so autocorrelation does not give false correlations.

Its values (`--grid-step`, `--probe`, `--large-probe`, `--trim`, `--min-frame-volume`, `--min-pocket-volume`,
`--expanded-frequency`, `--open-volume`, `--close-volume`) are in [](#ref-pockets). The report and methods.txt say
which ones are not the defaults.

### Following a site {#ana2-pockets-sites}

A known site may not be among the largest pockets, or may be part of one. `--site` follows it by residues and
ligands, separated by commas, with an optional name before `=`:

```bash
makep submit-pockets --site quinone=A:120,A:318-320
makep submit-pockets --site swII=A:5-7,A:39,A:54 --site FAD
```

A residue is `A:120` (chain and number of the PDB, from `numbering.txt`) or `45`, `45-50` (topology numbers), and a
ligand is its name or tag. The site is the points that are a pocket in at least 2 % of the frames and lie within 6 Å
of at least half of its residues and ligands in 10 % of the frames or more. It is followed like a pocket, and the report
says which pockets it falls into and what fills it.

`--site-points` follows the zone marked by the points of a PDB (every ATOM and HETATM, such as a pocket chosen from an
earlier mdpocket run):

```bash
makep submit-pockets --site-points mypocket=pocket1.pdb --site-from frame0.pdb
```

Points are coordinates, valid in the frame of the full trajectory. If they were chosen on another structure, give it
with `--site-from`: it is superposed on the full trajectory by their common CA atoms (at least 10) and the points
move with it. If half of the points are not near the protein, they are in another frame: the job stops and asks for
`--site-from`. In makep.conf:
`site =`, `site_points =` and `site_from =` in `[pockets]`, several sites separated by spaces.

### Ligands and lipids {#ana2-pockets-ligands-lipids}

`--ligands keep` (the default) leaves the ligands in the structure: the pockets are the space they leave empty. With
`--ligands remove` their sites become pockets too, and "What is there" says how much the ligand fills ("9LI fills
40 %"). With a membrane, `--lipids content` (the default) removes the lipids, so grooves against the membrane come out
as pockets and "What is there" says how much the lipids fill them. `--lipids wall` keeps them as part of the
structure: a groove against the membrane, or a gap between lipids, is not a pocket.

### Running it {#ana2-pockets-run}

```bash
makep submit-pockets                                     # mdpocket: the map, its pockets and the sites
makep submit-pockets --pockets 5                         # and follow the 5 largest and those of the ligands
makep submit-pockets --engine makep --ligands remove     # every pocket followed, the ligand sites included
```

It reads at most 1000 frames of the range (above that the stride goes up). The options are in [](#ref-pockets), and
all of them can go in `[pockets]` of makep.conf (`engine = makep`).

### Outputs, report and compare {#ana2-pockets-outputs}

`pockets_results/` has `summary.json`, `pockets.pdb` and `sites.pdb` (the points, with the pocket number as residue
number and the % of frames as B), `pocket_<n>.dat` and `site_<name>.dat` (each followed region frame by frame),
`residues.dat`, the curves of volume by level (`curves_level.csv`, `curves_volume.csv`) and `pockets.pml` for PyMOL.
With mdpocket, `mdpocket/` holds what one run of mdpocket on all the frames leaves, with a `README.txt`. With the makep
engine, `freq_grid.dx`, `water_density.dx` and `pairs.csv`. `plots_pockets/` has the volumes in time, the residues of
each pocket and the curves.

The **Pockets** section of the report starts with a summary of the sites (or pockets): volume, time open and what is
there. Then a **3D map**: the frequency map as a surface at the level of a slider, with the protein, the ligands and
the labels of the followed regions, and their volume per level and in time. Then the tables and, with the makep
engine, the shape and chemistry, the water, the openings and merges, and the regions that move together.

`makep compare` pairs pockets between replicas by their residues (Jaccard 0.3 or more) and sites by their name, with
each replica and the mean of each group. A replica without the pocket does not count as zero. With the makep engine it
adds the descriptors and the similarity of the frequency maps of each pair of replicas (their convergence), for
replicas aligned on the same reference.

### Reading the results {#ana2-pockets-reading}

- A pocket at `--frequency 50` is a place that is a pocket half of the time. The slider of the 3D map shows how the
  regions grow and merge at lower levels without running the job again. "Open (%)" in the tables is a property of the
  region, not of the slider.
- mdpocket volumes are Monte Carlo estimates and change slightly between runs. Compare volumes only within one
  engine and one set of values.

## Protonation along the run {#ana2-protonation}

`makep system review` chooses the protonation state of each titratable residue with PROPKA on the starting structure
([](#system)). `makep submit-protonation` asks whether those choices **still hold once the system has relaxed**: it
runs PROPKA on frames of the production, as the review runs it, and compares each pKa with the state that was built.
It changes nothing in the project.

### The physics and the method {#ana2-protonation-theory}

**The question.** Do the protonation states that the review chose on the structure it was given still agree with PROPKA
once the protein has moved, and which residues sit so close to the pH that either state is possible? It does not say how
the run would go with the other state, nor whether the results depend on the choice: build both as states of the project
([](#system-states)) and `makep compare` says whether they differ ([](#res-compare-groups)).

**The idea.** Each titratable group holds its proton with a grip that depends on its surroundings. In water each kind of
group has its own grip, its model pKa, the pH at which it is protonated half of the time. Inside a protein the grip
changes. A carboxylate buried away from the water has nothing to steady its charge and keeps its proton longer, while
one next to a lysine, or receiving H bonds, lets it go more easily. PROPKA estimates the change from the atoms around
the group, like a quick appraisal from a photograph. The review appraised one photograph, the structure it was given.
This analysis appraises many along the run and asks whether they agree with the state that was built. What no photograph
shows is how the protein would have moved with the other state, because the run never had it.

**The physics.** At a given pH, the fraction of time that a group carries its titratable proton follows the
Henderson-Hasselbalch equation:

$$
f_{\mathrm{H}} = \frac{1}{1 + 10^{\,\mathrm{pH} - \mathrm{p}K_a}} , \quad
\Delta G_{\mathrm{H}} = 2.303 \, R T \left( \mathrm{pH} - \mathrm{p}K_a \right)
$$

- $f_{\mathrm{H}}$: the fraction with the proton, the neutral form of Asp, Glu, Cys and Tyr and the charged form of
  His, Lys and Arg
- $\Delta G_{\mathrm{H}}$: the free energy of the protonated state against the other at that pH, with
  $2.303 \, R T$ = 1.37 kcal/mol at 300 K

One unit between the pKa and the pH leaves 9 % of the time in the other state, two units 1 %. And a shift of one pKa
unit is 1.4 kcal/mol, about what one H bond between neutral groups is worth in water, as the physics of the interactions
gives it ([](#ana2-interactions-theory)): a small change of the surroundings moves a pKa a lot. Measured pKa values come
from titrations, mostly by NMR, which follows each group as the pH changes.

PROPKA (Olsson et al. 2011) estimates the pKa of each group in the protein as its model pKa plus empirical shifts:

$$
\mathrm{p}K_a = \mathrm{p}K_{\mathrm{model}} + \Delta_{\mathrm{desolv}} + \Delta_{\mathrm{HB}} + \Delta_{\mathrm{coul}}
$$

- $\mathrm{p}K_{\mathrm{model}}$: the model pKa, that of the group alone in water, from model compounds. PROPKA takes
  3.80 for Asp, 4.50 for Glu, 6.50 for His, 9.00 for Cys, 10.00 for Tyr, 10.50 for Lys and 12.50 for Arg
- $\Delta_{\mathrm{desolv}}$: from how many protein atoms surround the group. Burial disfavours the charge, so it
  raises the pKa of an acid and lowers that of a base
- $\Delta_{\mathrm{HB}}$: from the H bonds of side chains and backbone to the group, which favour the state they
  stabilize
- $\Delta_{\mathrm{coul}}$: from the charged groups nearby, which favour the opposite charge: a salt bridge lowers
  the pKa of its acid and raises that of its base

Each term is a simple function of distances and counts, fitted to measured pKa values. PROPKA is fast and
empirical, with errors of about 0.7 to 1 pKa unit against measured values (Olsson et al. 2011). Those are averages
over groups that are mostly exposed and shift little. For a buried group with a large shift, the kind this analysis
often points at, expect a larger error. With the ligands it also counts their groups (Søndergaard et al. 2011).

**In makep.** What PROPKA sees and how the verdict is reached are in [](#ana2-protonation-method).

- **PROPKA as the review runs it.** To test a choice made on one structure, only the structure changes: the same
  program, pH, margin and rule for the residues in the pocket of a ligand, and no water, counterions or membrane, which
  the review did not see either. A difference between the review and the starting structure comes from what the build
  changed in it, and one between the starting structure and the frames from how the protein and its ligands moved.
- **Many frames and their median.** PROPKA reacts to each side chain that turns and each H bond that forms or breaks, so
  one frame is one guess. The median and the quartiles are steadier, and the % of frames for the built state says how
  often the surroundings agree with it.
- **A margin of 1 pKa unit by default, the one of the review.** A median within one unit of the pH is within the error
  of PROPKA: doubtful. Beyond it, one state is favoured by a factor of 10 or more.

**Assumptions and limits.**

- A run never visits the protonation it was not built with. PROPKA reads only the heavy atoms, so the built state
  enters through how the protein relaxed around its charges, and that relaxation tends to favour it. A residue that
  holds in its own run might also hold in a run with the other state, while one that contradicts the state it was
  built in is the stronger signal. Only a run with each state, or constant pH dynamics (Mongan et al. 2004, Swails et
  al. 2014), which makep does not do, can tell.
- The % of frames for the built state is not the fraction protonated. A pKa that crosses the pH in part of the frames
  says that the protein visits conformations that favour each state. With the other state built, those conformations
  would be visited more or less often, by an amount that a run with one state cannot give. Such a residue couples its
  protonation to a motion of the protein: it is the case for building both states, as the review proposes for its
  doubtful residues near the focus ([](#system-protonation)).
- The median is a summary of the guesses of PROPKA on frames of one state, not a measured or thermodynamic pKa, and it
  carries no error: in one replica, a verdict can come from one long stretch of a rare conformation. With errors of
  about a unit, a verdict is a reason to look at a residue, and a stronger one when the replicas agree.
- PROPKA does not see the membrane or explicit water molecules: a residue that faces them reads as if they were not
  there. A metal ion counts only as a point charge, and only in the pKa with the ligands, used in the pocket of a
  ligand: PROPKA knows nothing of coordination, so a residue bound to a metal is given but not judged.
- By default it takes 50 frames spread over the whole run, the start included. For a number to report, give it the
  equilibrated part with `--range` ([](#ana-equilibrated)).

**Cost.** PROPKA dominates: about 1.2 s per frame for the 180 residues of 4DST and 4.5 s for 1065, outside the cluster:
about a minute for the 50 frames and the starting structure of 4DST. The time grows in proportion to the frames, and
less than in proportion to the residues.

**References.**

- Olsson M. H. M. et al. PROPKA3: consistent treatment of internal and surface residues in empirical pKa predictions.
  J. Chem. Theory Comput. 2011, 7, 525-537.
- Søndergaard C. R., Olsson M. H. M., Rostkowski M., Jensen J. H. Improved treatment of ligands and coupling effects
  in empirical calculation and rationalization of pKa values. J. Chem. Theory Comput. 2011, 7, 2284-2295.
- Mongan J., Case D. A., McCammon J. A. Constant pH molecular dynamics in generalized Born implicit solvent. J.
  Comput. Chem. 2004, 25, 2038-2048.
- Swails J. M., York D. M., Roitberg A. E. Constant pH replica exchange molecular dynamics in explicit solvent using
  discrete protonation states: implementation, testing, and validation. J. Chem. Theory Comput. 2014, 10, 1341-1352.

### How it works {#ana2-protonation-method}

- **What PROPKA sees**: what the build took from the structure (protein, ligands and ions), without the water of the
  box, the counterions or the membrane. The job reads the chunks, which have the ligands and ions.
- **The frames**: 50 by default, spread over the range (`--max-frames`, or `--stride N`), plus the starting structure.
- **PROPKA as in the review**: PDB2PQR with PROPKA without the ligands, and PROPKA with them, at the pH of the review
  (`--ph`). The residues in the pocket of a ligand use the pKa computed with the ligands. A frame where PROPKA cannot
  run is left out, and the log and the report say why.
- **The verdict**, from the median pKa over the frames: **holds** if it favours the built state by the margin or more,
  **doubtful** if it is within the margin of the pH, **contradicts** if it favours the other state by the margin or
  more. The margin is the `pka_margin` of the review (1.0 without one, `--pka-margin`). The job also gives the % of
  frames whose pKa gives the built state.

All the titratable residues are computed. The **followed** ones go first: those within 5 Å of a built ligand in the
start, those the review flagged as doubtful, and those set by hand in `[protonation]` of system.conf. Residues bound
to a metal (PROPKA does not see it) and CYX are given but not judged. Tyr and Arg are judged with a note ("Amber has
no other state"). Copies of the same protein are not averaged: each residue keeps its own pKa.

### Running it {#ana2-protonation-run}

```bash
makep submit-protonation -q cpu                       # 50 frames of the whole run
makep submit-protonation -q cpu --range 50%           # of the second half
makep submit-protonation -q cpu --max-frames 200      # more frames (it warns if they need more time)
```

The options are in [](#ref-protonation). `max_frames`, `ph` and `pka_margin` can go in `[protonation]` of makep.conf.

### Outputs, report and compare {#ana2-protonation-outputs}

`protonation_results/` has `summary.json` (every residue with its pKa per frame, with and without the ligands, and its
verdict), `residues.csv` (one row per residue) and `pka_frames.csv` (one row per frame). `plots_protonation/` has the
pKa of each followed residue in time (`pka_followed.png`, then `pka_followed_2.png`... 12 residues each), with the pH,
the doubtful band and the pKa of the start.

The **Protonation along the dynamics** section of the report gives the counts ("8 residues followed (5 hold, 3
doubtful, 0 contradict the state that was built)"), the residues that contradict their state with what to do, the
table of the followed ones (built state, why followed, pKa of the review and of the start, median with quartiles and
range, % of frames for the built state, verdict) and, folded, the others. Below the table, folded, it draws the
pKa of each followed residue against time with the pH (dashed) and the doubtful band (grey). `makep status` adds
the counts. `makep
compare` has a row per residue followed in some replica or not holding in some, with each replica or state.

### Reading the results {#ana2-protonation-reading}

A verdict is a reason to look at a residue, not a measured pKa: what PROPKA can and cannot tell, and why a state that
holds in its own run says less than one that contradicts it, is in the physics of this analysis
([](#ana2-protonation-theory)). A residue that contradicts its state in every replica deserves a second look: to
simulate the other state, change its line in `[protonation]` of system.conf (or add a state) and build again
([](#system)).

## Hydration {#ana2-hydration}

`makep submit-hydration` describes **the water of the protein**: its density in and around it, the **hydration
sites** where water sits reproducibly, how long the same water stays in each, the channels and cavities with water
inside the protein, and the hops of the water between sites. It reads the chunks of the production, fitting each
frame to the full trajectory, so the water lands on the same 0.5 Å grid as [](#ana2-pockets). Without `-q`, the site
profile can send it to a queue of its own, one that reads the chunks faster ([](#queues-and-qos)).

### The physics and the method {#ana2-hydration-theory}

**The question.** Where does the water sit on and in the protein, which places keep their water and which only see
it pass, and how does it get in? It does not say what a ligand gains by displacing a water, nor which waters bridge
a ligand and the protein ([](#ana2-interactions)).

**The idea.** Photograph a café terrace from one corner every few seconds for an afternoon and stack the
photographs. Where people sit often the stack is dark: those spots are the chairs, the hydration sites, and how dark
each one is, its occupancy. The stack cannot tell a chair where one person reads all afternoon from one where a new
passer-by sits every minute: both are always taken. Following the faces tells them apart, and how long the same
face stays is the residence time. A site that keeps its water is the reader, often in a corner with few neighbours,
like a water buried in the protein. A site the water only passes through is the chair by the door, full in every
photograph with a new face each time. Indoors, a room with people is a cavity with water and a corridor a channel.

**The physics.** The water oxygens are counted on a grid in the frame of the protein, against the bulk water of the
same run:

$$
g(\mathbf{x}) = \frac{N(\mathbf{x})}{n \, h^3 \, \rho_{\mathrm{ref}}}
$$

- $N(\mathbf{x})$: the water oxygens in the cell of side $h$ = 0.5 Å around the grid point $\mathbf{x}$, summed over
  the $n$ analysed frames, every periodic image near the protein included
- $\rho_{\mathrm{ref}}$: the same count per frame and Å³ in the water 10 to 13 Å from the protein and at least 10 Å
  from ligands and lipids, the bulk of that run, water model and box, or 0.0334 Å⁻³, pure water, if that shell holds
  fewer than 1000 oxygens over the analysed frames

A site is a local maximum of the occupancy of a small sphere:

$$
O(\mathbf{c}) = \frac{1}{n} \sum_{t=1}^{n} N_t(\mathbf{c}) \ge O_{\min} , \quad
O_{\min} = 2 \, \rho_{\mathrm{w}} \, \frac{4}{3} \pi r_{\mathrm{s}}^3 = 0.28
$$

- $N_t(\mathbf{c})$: the water oxygens within $r_{\mathrm{s}}$ = 1 Å of the point $\mathbf{c}$ in frame $t$, 0 or 1
  (two waters do not fit)
- $O(\mathbf{c})$: the occupancy, the fraction of the frames with a water there
- $\rho_{\mathrm{w}}$: 0.0334 Å⁻³, pure water and not the bulk of the run, where such a sphere holds a water 14 % of
  the time

A site is the counterpart of a crystal water, a peak of the electron density, with its spread as a B factor,
$B = 8 \pi^2 \mathrm{RMSF}^2 / 3$. Many crystal waters come back as sites, some weak or none: a crystal at about
100 K orders more water than a solution at 300 K.

The residence follows each water over the pairs of consecutive analysed frames:

$$
p = \frac{\sum_{t} \mathbf{1} \left[ w_t \ne \varnothing , \, w_{t+1} = w_t \right]}{\sum_{t} \mathbf{1} \left[ w_t
\ne \varnothing \right]} , \quad S(k \, \Delta t) = p^{k} = e^{-k \Delta t / \tau} , \quad
\tau = -\frac{\Delta t}{\ln p}
$$

- $w_t$: the water of the site in frame $t$, the nearest to its centre among those within 2 Å of it and nearer to it
  than to any other site, $\varnothing$ if none
- $\Delta t$: the time between analysed frames, 5 ps with every frame of the default production
- $S(k \, \Delta t)$: the survival function, the probability that the water of the site is still the same $k$ frames
  later (Impey et al. 1983), taken as one exponential with the residence time $\tau$, as Henchman and McCammon
  (2002) fit each site

Counting stays in frames, as the lifetime $\bar{\tau}$ of the interactions does ([](#ana2-interactions-theory)),
would give $\Delta t / (1 - p)$, never below one frame, so the two times do not compare. $\tau$ resolves from about
$\Delta t / 3$ ($p$ = 0.05) to the time the site is occupied. NMR relaxation sees most surface water moving only
about twice as slowly as bulk water, and buried waters staying nanoseconds to microseconds or more (Halle 2004). A
residence follows how buried a site is, its neighbouring waters (Henchman and McCammon 2002), more than its density.
With $m$ exits seen and $\tau$ much longer than $\Delta t$,

$$
\tau \approx \frac{n_{\mathrm{occ}} \, \Delta t}{m} , \quad \frac{\delta \tau}{\tau} \approx \frac{1}{\sqrt{m}}
$$

- $n_{\mathrm{occ}}$: the analysed frames with the site occupied, and $m$ the pairs in which its water leaves or
  changes, taken as independent

so a residence of 1 ns needs some 10 ns occupied for ±30 %.

The interior is the free space of the pockets analysis ([](#ana2-pockets-theory)) plus the water that the 1.4 Å probe
misses: a water bonded to the protein sits 2.7 to 2.8 Å from its partners, closer than the 1.4 + 1.52 Å the probe
needs next to an oxygen. The neck of a cavity is the density $g$ at the narrowest point of its way in: a neck of 0.1
is a passage seldom wet or seldom open.

**In makep.** The steps are in [](#ana2-hydration-method), the options in [](#ana2-hydration-run).

- **Spheres of 1 Å at twice the density of pure water (Young et al. 2007), 2 Å apart.** Two waters do not fit closer
  than about 2.5 Å: closer maxima are one water in two positions.
- **The water of a site within 2 Å, and no tolerance in time.** The zone, twice the radius of the sphere, keeps in a
  water that rattles at its border. A tolerance, the 2 ps of Impey et al. (1983), changes every residence with its
  value (Laage and Hynes 2008): here a water out for one frame is an exit.
- **Cavities by the water they hold, $\rho_{\mathrm{ref}} h^3 \sum g$, not by their volume.** An ordered water fills
  only 5 to 10 Å³ at $g \ge$ 1, less than the 30 Å³ of a molecule.

**Assumptions and limits.**

- A dense site is neither a water to displace nor one to keep. If its waters come and go many times, $-R T \ln g$ is
  the free energy of bringing a water oxygen there from the bulk (−0.41 kcal/mol for $g$ = 2), as for the measures
  ([](#ana-measures-theory)), not what a ligand gains by replacing it. The water's part of that gain is what WaterMap
  (Young et al. 2007) and GIST (Nguyen et al. 2012) estimate from the energy and the entropy of the water (Lazaridis
  1998), and makep does not. Nor is a long residence an affinity.
- An exit and return shorter than $\Delta t$ is not seen, so a short $\tau$ grows with $\Delta t$ (and `--stride`).
  Compare residences at the same $\Delta t$.
- OPC, the default, diffuses close to real water and TIP3P more than twice as fast (Izadi et al. 2014): with
  `water = tip3p` expect short residences to come out shorter, roughly in proportion, and long ones to depend more on
  the protein. The Langevin thermostat (collision frequency 1 ps⁻¹) also slows the water somewhat (Basconi and
  Shirts 2013). Compare times within one water model and one protocol.
- A buried water that never exchanges, or a cavity that never fills, keeps what the starting structure had, with or
  without its crystal waters (`crystal_waters`, [](#system-review-checks)): it is not an equilibrium value.
- A site near 0.28 can come and go between replicas and between water models.
- The occupancy and $B$ belong to the 1 Å sphere: a water always present but spread wider reads partly occupied, and
  $B$ cannot exceed about 17 Å². Compare $B$ with a crystal only for tight waters.
- Sites are fixed in the frame of the protein, fitted on all its CA: a water held by a moving loop smears its site
  and shows a short $\tau$.
- By default it takes every frame of the whole run, the start included. For a number to report, give it the
  equilibrated part with `--range` ([](#ana-equilibrated)).

**Cost.** One pass over the analysed frames: the time grows with them and with the waters near the protein, plus up
to 100 frames of the pocket engine. For 4DST (4000 frames of a 20 ns run, 53 888 atoms with the water): 5 to 6 min
and 5.5 to 5.9 GB.

**References.**

- Young T., Abel R., Kim B., Berne B. J., Friesner R. A. Motifs for molecular recognition exploiting hydrophobic
  enclosure in protein-ligand binding. Proc. Natl. Acad. Sci. USA 2007, 104, 808-813.
- Impey R. W., Madden P. A., McDonald I. R. Hydration and mobility of ions in solution. J. Phys. Chem. 1983, 87,
  5071-5083.
- Laage D., Hynes J. T. On the residence time for water in a solute hydration shell: application to aqueous halide
  solutions. J. Phys. Chem. B 2008, 112, 7697-7701.
- Halle B. Protein hydration dynamics in solution: a critical survey. Phil. Trans. R. Soc. B 2004, 359, 1207-1223.
- Henchman R. H., McCammon J. A. Structural and dynamic properties of water around acetylcholinesterase. Protein
  Sci. 2002, 11, 2080-2090.
- Lazaridis T. Inhomogeneous fluid approach to solvation thermodynamics. 1. Theory. J. Phys. Chem. B 1998, 102,
  3531-3541.
- Nguyen C. N., Young T. K., Gilson M. K. Grid inhomogeneous solvation theory: hydration structure and thermodynamics
  of the miniature receptor cucurbit[7]uril. J. Chem. Phys. 2012, 137, 044101.
- Izadi S., Anandakrishnan R., Onufriev A. V. Building water models: a different approach. J. Phys. Chem. Lett. 2014,
  5, 3863-3871.
- Basconi J. E., Shirts M. R. Effects of temperature control algorithms on transport properties and kinetics in
  molecular dynamics simulations. J. Chem. Theory Comput. 2013, 9, 2887-2899.

### How it works {#ana2-hydration-method}

- **The region**: the points within 8 Å of a heavy atom of the protein. Each water is counted in every periodic image
  that falls near the protein. A frame of a chunk that does not match the full trajectory (RMSD above 0.5 Å) goes
  without water, and the log says so.
- **The density** g, relative to the water of the same run 10 to 13 Å from the protein and more than 10 Å from the
  ligands and lipids (pure water, 0.0334 per Å³, if that shell holds too little).
- **The sites** (Young et al. 2007): spheres of 1 Å with a water in at least 28 % of the frames (twice pure water), at
  least 2 Å apart. For each: its centre, its **occupancy**, the spread of its waters as an RMSF and a B factor, the
  neighbouring waters within 3.5 Å (few: buried), and the protein and ligand atoms within 3.5 Å in 30 % of the frames.
- **The residence** (Impey et al. 1983): τ = -Δt / ln p, from the pairs of consecutive frames that keep the water of
  a site ([](#ana2-hydration-theory)). Without exits τ is a lower bound (">"), and with p below 0.05 it is below
  Δt/3 ("<").
- **The classes**: **transient** (τ below 100 ps, or Δt if longer), **intermediate** (up to 1 ns), **stable** (1 ns
  or more) and **structural** (no exit in 1 ns or more of occupied time, or at most 3 different waters in 10 ns or
  more of occupied time, or τ of 10 ns or more with at most 3 different waters).
- **The interior**: what the pocket engine sees as a pocket in at least half of up to 100 frames (the protein, ligands
  and lipids as the wall), plus buried water where the 1.4 Å probe does not fit. Its connected regions are the
  **cavities and channels**, with water if they hold 0.5 waters or more on average and **dry** otherwise. A cavity is
  **open** if its water stays connected to the water outside, and its **neck** is the highest density at which it
  does: a low neck is a narrow or seldom wet passage, and no neck an isolated cavity.
- **The network**: the same water in site A in one frame and in site B (or the bulk) in the next is a **hop**. Only
  the sites with a resolved residence are nodes: a hop to or from any other site counts as one to or from the bulk.
  The **visits** of a channel are the stretches of the same water inside it, with the sites where it enters and leaves.

### Running it {#ana2-hydration-run}

```bash
makep submit-hydration -q cpu                # every frame of the chunks
makep submit-hydration -q cpu --range 100ns- # from 100 ns to the end
makep submit-hydration -q cpu --stride 2     # one frame out of 2 (Δt doubles)
```

It reads **every frame** by default, because the residence needs the real time between frames. With `--stride N`, Δt
is N times longer and short residences come out longer (a water that leaves and returns between two frames is not
seen). The job uses the `.json` that `makep submit-fulltraj` writes with the full trajectory to find the chunk of each
frame. With a full trajectory made by hand, it rebuilds that map and checks it, or says to run fulltraj. The options
are in [](#ref-hydration).

### Outputs and report {#ana2-hydration-outputs}

In `hydration_results/`:

| File | What it holds |
| --- | --- |
| `water_density.dx` | the density g on the 0.5 Å grid |
| `water_sites.pdb` | an O per site in chain W: the occupancy in its column, log10 of τ in ps as B (2 = 100 ps, 3 = 1
  ns), the class as residue name (STR, STB, INT, TRN, or HOH if not resolved) |
| `water_channels.dx` | the cavities with water, if there are any |
| `water_network.json` | the hops between sites, with their number and rate per ns |
| `hydration.pml` | PyMOL: the protein, the density, the sites by class, the cavities, and three scenes |
| `summary.json` | all of it, with the reference density, the parameters and the warnings |

The **Water** section of the report has a line on the residence with its classes and warnings, a **3D viewer** (the
density as a mesh at the level of a slider, the sites coloured by class and sized by occupancy, the cavities in purple,
the hops as lines, four views and a button that writes a PyMOL script of what you see), and the tables of the sites,
of the cavities and channels (volume, waters, open or not, neck, sites, visits, residues) and of the hops. With a
membrane it says which stretch of the bilayer stays dry. `makep compare` does not compare the water yet.

### Reading the results {#ana2-hydration-reading}

- **Occupancy is not residence.** A site that is always full can change its water every few ps: read τ and the class.
- **τ depends on Δt and on the water model.** Compare residences only at the same time between frames and with the
  same water model and protocol ([](#ana2-hydration-theory)). With Δt above 100 ps the transient threshold becomes
  Δt, and with less than 10 ns analysed long residences are bounds.
- **Sites are fixed in the frame of the protein.** An ion that moves takes its waters with it, so its sites show a
  short τ and many waters even if the ion keeps them.
