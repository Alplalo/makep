# Analyses {#analyses}

Every analysis in makep is a job in the queue. It reads the production of one replica and leaves its results, its
figures and a metadata file in the folder of that production, where `makep status`, `makep report` and `makep
compare` find them. This chapter first explains what all the analyses share, and then, one section per analysis,
what question it answers, how it works, how to run it, what it writes and how to read it. The ligand card, the
interactions, the metal sites, the pockets, the protonation along the run and the water of the protein
follow in the second part of the chapter. The options named here are the ones that matter most: every option
of every analysis, with its default, is in [](#analysis-reference).

## Which analysis answers my question {#ana-which}

Start from the question, not from the list of jobs. Each row names the job that answers it (`makep submit-<job>`,
or its name in `makep pipeline --jobs`) and the section that explains it. Almost all of them read the full trajectory
([](#ana-fulltraj)), which a pipeline makes first.

| Your question | Analysis | Section |
| --- | --- | --- |
| Is the protein stable? How far does it move from its starting structure? | `rmsd` | [](#ana-rmsd) |
| Which residues are flexible, and does that agree with the B-factors or the pLDDT? | `rmsd` (the RMSF) |
  [](#ana-rmsf-peaks) |
| From which time is the run equilibrated, and which range do I give to the other analyses? | `rmsd` |
  [](#ana-equilibrated) |
| How much can I trust a mean, and what does "(no plateau)" mean? | every analysis | [](#errors-and-plateaus) |
| Does the protein keep its helices and strands, and does it stay compact? | `secstruct` | [](#ana-secstruct) |
| Which few structures represent the run, and which poses does a ligand take? | `cluster` | [](#ana-cluster) |
| Which collective motions dominate (a hinge, a loop that swings)? | `amb2gro` and `pca` | [](#ana-pca-method) |
| Do two states, or the replicas of one, visit the same conformations with the same weights? | `makep landscape` |
  [](#res-landscape) |
| Does a distance, an angle or a dihedral that I care about hold, and for how much of the run? | `measures` |
  [](#ana-measures) |
| How do two of those coordinates combine, and which basins does the run visit on them? | `measures` with `fel` |
  [](#ana-fel) |
| How exposed to the solvent is the protein, and how buried is each ligand? | `sasa` | [](#ana-sasa) |
| Which salt bridges and H bonds hold the protein, and which ones change between states? | `bridges` |
  [](#ana-bridges) |
| Is the ligand still bound, in its site and in its pose? | `ligand` | [](#ana2-ligand) |
| With what does the ligand interact, and how often? | `interactions` | [](#ana2-interactions) |
| How strongly does a ligand bind compared with another ligand, state or mutant, and which residues contribute? |
  `mmgbsa` | [](#ana-mmgbsa) |
| Does each metal keep its donors and its distances? | `metals` | [](#ana2-metals) |
| Where are the pockets, how large are they, and when do they open? | `pockets` | [](#ana2-pockets) |
| Where does the water sit in the protein, and how long does it stay? | `hydration` | [](#ana2-hydration) |
| Do the protonation states that I built still hold along the run? | `protonation` | [](#ana2-protonation) |
| Is the bilayer stable, and how does the protein deform it? | `membrane` | [](#ana-membrane) |
| Is a difference between two states larger than the difference between replicas? | `makep compare` |
  [](#res-compare-groups) |
| I need a frame or a restart as a PDB file, to look at it or to start from it | `rst2pdb` | [](#ana-rst2pdb) |
| I need the trajectory for GROMACS or another program | `amb2gro` | [](#ana-amb2gro) |

## Running analyses {#ana-running}

### Where analyses run {#ana-where}

An analysis runs in the production folder of a replica, `rN/prod`, which holds the chunks of the production. You can
submit it from:

- `rN/prod` (or `rN`): the analysis of that replica.
- The folder of the project, or of a state: the same analysis in every replica, each one a job of its own.
  `--replicas r1 r3` takes only those replicas, and `--state N1H` only the replicas of that state.
- Any folder with a topology and trajectory chunks that makep did not make (a run of CHARMM-GUI, an old run): the
  analysis of that folder.

```bash
cd kras/r2/prod
makep submit-rmsd -q cpu                       # replica 2
cd ../..
makep submit-rmsd -q cpu                       # every replica of the project
makep submit-rmsd -q cpu --replicas r1 r3      # only r1 and r3
```

From the folder of the project, a replica without a trajectory yet is skipped with a line that says so, and an
analysis already queued or running in a replica is not submitted again there. A replica whose production is still
running is analysed with the chunks it has now by `makep submit-<job>`, while `makep pipeline` waits for the last job
of its production. [](#from-any-folder) explains how makep finds the replicas of a project.

### One analysis or a pipeline {#ana-submit}

`makep submit-<job>` submits one analysis. `makep pipeline` submits several, each one waiting for what it reads:

```bash
makep submit-sasa -q cpu --stride 5
makep pipeline -q cpu                                      # fulltraj, rmsd and sasa
makep pipeline -q cpu --jobs "fulltraj rmsd sasa secstruct bridges"
makep pipeline -q cpu --jobs "rmsd mmgbsa" --dry-run       # only show what it would submit
```

Most analyses read the full trajectory ([](#ana-fulltraj)), so in a pipeline they wait for `fulltraj` with a SLURM
dependency (`afterok`): they start when it finishes well, and SLURM cancels them if it fails. You do not need to name
`fulltraj`: if the full trajectory is missing or lacks chunks, the pipeline puts it in front by itself, and if a
`fulltraj` is already queued from that folder, the analyses wait for that one. In the same way `pca` waits for
`amb2gro`, which the pipeline adds when its GROMACS trajectory is missing or out of date. The analyses that read the
chunks themselves (`membrane` here, and `ligand`, `interactions`, `metals` and `protonation` in the second part) wait
for nothing. Each job of a pipeline takes its options from makep.conf or its defaults ([](#ana-conf)), and `--after
JOBID` makes the whole pipeline wait for another job, such as a production that is still running.

`makep submit-<job>` alone does the same for its analysis. If the full trajectory is missing or lacks chunks, it
submits `fulltraj` first and the analysis waits for it (and `amb2gro` before `pca`), and if a `fulltraj` is already
queued from that folder, the analysis waits for that one. The analysis keeps the options you give it, and `fulltraj`
takes those of makep.conf. `makep prod
--analysis rmsd sasa` submits a pipeline by itself when the production finishes ([](#dynamics)). The same
analyses are in the interactive menu (`makep`, options 1 to 4, and 6 for the pipeline).

What each analysis of this part reads, and the part of the run it takes when you give no option:

| Job | Reads | Part of the run | Frames |
| --- | --- | --- | --- |
| `rmsd` | full trajectory | all | every frame |
| `sasa` | full trajectory | the last 20 % | one in 10 |
| `cluster` | full trajectory | the last 50 % | every frame, at most 10 000 |
| `amb2gro`, `pca` | full trajectory, as `.xtc` | all | every frame |
| `rst2pdb` | restarts, or chunks with `--frames` | the ones you name | the ones you name |
| `measures` | full trajectory | all | every frame |
| `secstruct` | full trajectory | all | one in 10 |
| `membrane` | chunks | all | one in 10 |
| `bridges` | full trajectory | all | at most 5000 |
| `mmgbsa` | full trajectory | the last 50 % | 200, spread evenly |

The CPUs, time limit and memory of each job are in [](#analysis-reference), and `--cpus`, `--time` and `--mem`
change them ([](#common-options)).

### The full trajectory {#ana-fulltraj}

The production of a replica is a series of chunks, one per block of `makep prod`: `4dst_md1.x`, `4dst_md2.x`...
(NetCDF files, in the order of their number). `makep submit-fulltraj` joins them into one trajectory for the
analyses. With cpptraj, it:

1. reads the chunks in order, each one with its complete frames (a chunk cut short by a job that died counts its
   whole frames if it is the last one, and stops the job if it is in the middle),
2. puts every molecule back into the box (`autoimage`),
3. removes the residues of the strip mask, by default the water and the ions ([](#ana-strip)),
4. fits every frame on the CA atoms of the protein to the reference of the system, and
5. writes the full trajectory, `4dst_mdfull.nc`.

The reference is the first restart of the folder that matches, in this order: `min2`, then the last step of the
equilibration (`eq6`, `eq5`... or the `step6.x_equilibration` of CHARMM-GUI). rmsd and rst2pdb use the same one, and
`makep status` and the report say which it is. With `--super-ref` the frames are fitted to an external structure
instead ([](#ana-super-ref)). fulltraj leaves these files next to the chunks, named after the topology (here
`4dst.parm7`):

| File | What it is |
| --- | --- |
| `4dst_mdfull.nc` | the full trajectory: no water or ions, every frame fitted |
| `FTraj.4dst.parm7` | its topology: the original one without the residues of the strip mask |
| `4dst_mdfull.json` | the chunks it joined, their frames and fingerprints, the reference, the strip mask |
| `4dst_mdfull.frames` | its number of frames |

fulltraj is incremental: when the production grows, it keeps the frames of the chunks that have not changed and only
processes the new ones, as long as the reference, the strip mask and `--super-ref` are the same. `--full` rebuilds it
from scratch. A chunk missing in the numbering (`md57` of `md1` to `md200`) is reported by fulltraj, `makep status`
and the report: everything after the gap appears earlier on the time axis than it happened. More in
[](#trajectories).

> **Note.** The full trajectory has no water, and its box turns with the fit of each frame. The analyses that need
> the water, the ions of the solvent or the real orientation of the box (`membrane`, and in the second part
> `ligand`, `interactions`, `metals`, `protonation` and `hydration`) read the chunks of the production themselves.

### Which frames: --range, --stride and --max-frames {#ana-frames}

Every analysis takes `--range`, the part of the run that it analyses (the conversions, fulltraj, rst2pdb and
amb2gro, do not):

| `--range` | Frames |
| --- | --- |
| `all` | the whole run |
| `50%` | the last 50 % |
| `500ns-` | from 500 ns to the end |
| `-200ns` | the first 200 ns |
| `500-1100ns` | from 500 to 1100 ns |
| `20000-40000` | frames 20000 to 40000, counted from 1 |

Times are those of the production: makep reads the time of each frame from the chunks (or `dt` times `ntwx` from the
production input), and frame i is at time i·dt. For the jobs that read the chunks, the range is over the frames of
all of them. The default range of each analysis is in the table of [](#ana-submit): `sasa`, `cluster` and `mmgbsa`
take the last part of the run (sasa and mmgbsa with `--percent`, which `--range` overrides), the others the whole run.
`rmsd`, `cluster` and `pca` also take `--start` and `--stop` (frame numbers), which `--range` overrides.

`--stride N` takes one frame out of N. `--max-frames` puts a ceiling on the frames: `cluster` raises its stride when
the range has more than 10 000 frames (its matrix of pairs grows with the square of the frames), and `bridges`
chooses the smallest stride that keeps 5000 frames when you give no `--stride`. `--max-frames 0` removes the limit.

Once rmsd has run, `makep status` and the report propose a range that starts where the run is equilibrated
(`range = 34.1ns-`). It is only a proposal: no analysis changes its range by itself ([](#ana-equilibrated)).

### What is removed: the strip mask and the membrane {#ana-strip}

The full trajectory is the system without the residues of the strip mask, by default `WAT,Na+,Cl-,K+,SOD,CLA`: the
water and the usual ions of Amber and CHARMM. `--strip-mask` changes it (residue names separated by commas, without
`:`), and `--strip-mask ""` keeps everything. `--remove-membrane` also removes the lipids, which makes the full
trajectory of a membrane system much smaller and its analyses faster. Three jobs take these options: `fulltraj`,
`rmsd` and `rst2pdb`. The other analyses of the full trajectory use the topology that fulltraj wrote. Metal ions that
are not in the strip mask (a Zn2+, a Mg2+) stay in the full trajectory with the protein.

> **Note.** `rmsd` makes its own topology with its strip mask, and it has to have the same atoms as the full
> trajectory. If fulltraj ran with `--remove-membrane` or another `--strip-mask`, rmsd needs the same options, or it
> stops with an error that says so. The simplest is to set them once in the general part of makep.conf
> (`remove_membrane = yes`, `strip_mask = ...`), which applies to the three jobs.

### Fitting to an external structure: --super-ref {#ana-super-ref}

`fulltraj`, `rmsd`, `cluster` and `rst2pdb` can fit on an external structure instead of the reference of the system:
a crystal structure, the minimized structure of another state or project, a frame of another run.

```bash
makep submit-rmsd -q cpu --super-ref ../crystal.pdb
makep submit-fulltraj -q cpu --super-ref ../wt/min2.rst --super-top ../wt/wt.top
makep submit-rst2pdb -q cpu --super-ref ../crystal.pdb --super-mask ":2-170@CA" --super-ref-mask ":1-169@CA"
```

A PDB is enough by itself, and a restart (`.rst`, `.rst7`, `.crd`) needs its topology with `--super-top`.
`--super-mask` gives the atoms of the system that are superposed (by default the CA of the protein) and
`--super-ref-mask` those of the reference (by default the same mask). The two masks have to select the same number
of atoms in the same order: with a crystal structure that lacks residues or numbers them differently, give both, as
in the last example. A path is relative to the folder where you type the command, or in makep.conf (`super_ref =
../crystal.pdb`) to the folder of that makep.conf.

### Where the results go {#ana-results}

Each analysis writes in the production folder:

| Job | Results | Figures | Metadata |
| --- | --- | --- | --- |
| `fulltraj` | `<top>_mdfull.nc`, `FTraj.<top>` | | `<top>_mdfull.json` |
| `rst2pdb` | `pdb/` | | none |
| `amb2gro` | `amber2gromacs/` | | `amber2gromacs/makep_meta.json` |
| `rmsd` | `rmsd_prot.dat`, `rmsf_prot.dat`, `rmsd_ligand_*.dat` | `plots_rmsdf/` | `rmsd_meta.json` |
| `sasa` | `sasa_results/` | `plots_sasa/` | `sasa_results/makep_meta.json` |
| `cluster` | `clustering_results/` | | `clustering_results/makep_meta.json` |
| `pca` | `pca_results/` | `pca_results/` | `pca_results/makep_meta.json` |
| `measures` | `measures_results/` | `plots_measures/` | `measures_results/makep_meta.json` |
| `secstruct` | `secstruct_results/` | `plots_secstruct/` | `secstruct_results/makep_meta.json` |
| `membrane` | `membrane_results/` | `plots_membrane/` | `membrane_results/makep_meta.json` |
| `bridges` | `bridges_results/` | `plots_bridges/` | `bridges_results/makep_meta.json` |
| `mmgbsa` | `mmgbsa_results/<ligand>/` | | `mmgbsa_results/<ligand>/makep_meta.json` |

The `.dat` files are plain text with a header line, one row per frame or per residue. The figures are PNG (300 dpi)
and PDF, ready for a paper. Each job also leaves its log, `<job>_<jobid>.out` and `.err` (`rmsd.out` points to the
last one), and its script, `envia_<job>.sh`.

Running an analysis again replaces its files once the new job has ended well. If it fails, the results of before stay,
and what it left goes to `<results>.failed_<jobid>` (`sasa_results.failed_1234`, or `rmsd.failed_1234` for rmsd):
`makep status` names that folder next to the error ([](#jobs-and-the-queue)).

The metadata file says what the analysis was made on: the trajectory, the frames analysed and their range in ns, the
options it was submitted with, the job and the date, the fingerprint of the makep code ([](#fingerprint)), the
version of its method and the cpptraj that ran it. `makep status` reads it to say what is outdated, the report puts
it in one line over each section, and the methods draft that `makep report` writes in the folder of the project
(methods.txt) takes one sentence per analysis from it, with its citations ([](#references)).

### Outdated analyses and --outdated {#ana-outdated}

An analysis is outdated when it no longer describes the run as it is: the full trajectory has new chunks or was
rebuilt after it, the analysis was made with an earlier version of its method, or its input changed (measures.txt,
say). `makep status` lists the outdated analyses with the reason, and the report marks the line over their section.

```bash
makep pipeline -q cpu --outdated --dry-run      # what would be submitted, and why
makep pipeline -q cpu --outdated
```

`--outdated` brings the full trajectory up to date if it lacks chunks and resubmits every outdated analysis with the
same parameters as last time (those of its metadata), after fulltraj when it is needed. From the folder of the
project it does so in every replica. The analyses that read the chunks are up to date when they cover the frames the
chunks have now. More in [](#outdated).

### makep.conf: the options of the analyses {#ana-conf}

An option of `makep submit-<job>` that you would repeat can go in makep.conf. The general part (before any section)
applies to every job that has that option, and a section `[<job>]` only to that job, over the general part. The
command line wins over both. The makep.conf of the project applies to every replica, and one in `r2/prod` changes
only what it says, there ([](#makep-conf-files)).

```text
# makep.conf of the project: every replica
queue = cpu
remove_membrane = yes        # fulltraj, rmsd and rst2pdb
range = 100ns-               # every analysis with --range

[sasa]
stride = 5

[cluster]
target = protein
mem = 32

[mmgbsa]
frames = 300
igb = 8

[pipeline]
jobs = fulltraj rmsd sasa secstruct
```

A key is the name of the option without `--` and with `_` instead of `-` (`--max-frames 0` is `max_frames = 0`, and
`--no-decomp` of mmgbsa is `decomp = no`). A general `range` also applies to `sasa`, `cluster` and `mmgbsa`, whose
own default is a percentage, and `queue`, `qos`, `time` and `mem` in a section are for that job only.
The options for one time (`--full`, `--frames`, `--rst`, `--multimodel`, `--init`) stay on the command line. makep
warns about a key that a section does not use, and `makep conf` shows what applies to each job. The template with
every key is in [](#makep-conf).

## RMSD and RMSF {#ana-rmsd}

How far the protein moves from its starting structure (RMSD), where it moves (RMSF of each residue), how each ligand
moves in the frame of the protein, and from when the production is equilibrated.

### The physics and the method {#ana-rmsd-theory}

**The question.** How much does the protein change during the run, and where does it move? How much does each ligand
move with respect to the protein as a whole? It does not say what the new structure looks like or whether two frames
resemble each other (clustering, [](#ana-cluster), and PCA, [](#ana-pca-method)), whether a ligand keeps its pose in
its own pocket (the ligand card, [](#ana2-ligand)), or whether two replicas or states differ (`makep compare`,
[](#res-compare)).

**The idea.** Picture the reference structure as a set of pins, one per backbone atom. Each frame is turned and moved
as a rigid body until its backbone sits as close as possible on the pins. The RMSD is how far, on average, the atoms
then are from their pins: the distance of the whole protein from the reference, one number per frame. The RMSF
follows one atom at a time through the analysed frames: how much it jiggles around its own average position. RMSD
says how much the whole changed, RMSF where the motion is. A ligand is measured with the protein already on its pins,
without moving the ligand again: its RMSD says how far it moved inside the protein, and a phenyl ring that flips onto
itself is not a movement.

**The physics.** After the least-squares superposition of each frame on the reference (Kabsch 1976),

$$
\mathrm{RMSD}(t) = \min_{\mathbf{R}, \mathbf{d}} \sqrt{\frac{1}{N} \sum_{i=1}^{N} \left| \mathbf{R} \, \mathbf{r}_i(t) +
\mathbf{d} - \mathbf{r}_i^{\mathrm{ref}} \right|^2}
$$

- $N$: the number of fitted atoms, all with the same weight
- $\mathbf{r}_i(t)$, $\mathbf{r}_i^{\mathrm{ref}}$: the position of atom $i$ in frame $t$ and in the reference
- $\mathbf{R}$, $\mathbf{d}$: the rotation and the translation that make the sum smallest, found exactly

The fluctuation of each atom around its mean position in the fitted frames, and that of a residue:

$$
\mathrm{RMSF}_i = \sqrt{\frac{1}{n} \sum_{t=1}^{n} \left| \mathbf{r}_i(t) - \langle \mathbf{r}_i \rangle \right|^2},
\quad \mathrm{RMSF}_r = \frac{1}{N_r} \sum_{i \in r} \mathrm{RMSF}_i
$$

- $n$: the number of analysed frames
- $\langle \mathbf{r}_i \rangle$: the mean position of atom $i$ over them
- $N_r$: the number of backbone atoms of residue $r$ (N, CA, C and O): a plain mean, not weighted by mass

For an atom that vibrates harmonically and isotropically, the B-factor of a crystal is
$B_i = \frac{8\pi^2}{3} \mathrm{RMSF}_i^2$ (Willis and Pryor 1975): 20 Å² is an RMSF of 0.87 Å, and 80 Å² one of
1.74 Å. The pLDDT of a predicted model (0 to 100) is the confidence of the prediction in each residue (Jumper et al.
2021). The report compares the RMSF with either by the Spearman correlation, the ordinary correlation of the ranks:
it asks whether the two profiles rise and fall together along the chain, not whether the values match.

A ligand is measured in the frame of the fitted protein, without a fit of its own:

$$
\mathrm{RMSD}_L(t) = \min_{\pi} \sqrt{\frac{1}{M} \sum_{j=1}^{M} \left| \mathbf{r}_{\pi(j)}(t) -
\mathbf{r}_j^{\mathrm{ref}} \right|^2}
$$

- $M$: the number of heavy atoms of the ligand, with index $j$
- $\pi$: the best exchange of atoms that are equivalent in the graph of bonds (the two O of a carboxylate, the two
  ortho and the two meta C of a phenyl), found exactly, whether or not the site lets them exchange

**In makep.** One pass of cpptraj (Roe and Cheatham 2013) over the full trajectory. The files and the options are in
[](#ana-rmsd-practice).

- **The backbone, N, CA, C and O, the caps included.** It defines the fold, while the side chains at the surface
  would add the noise of their rotamer jumps.
- **No weighting by mass.** Masses would count an O more than a C, and with hydrogen mass repartitioning those of N
  and CA are not the real ones.
- **The minimized structure as the reference** (the min2 or, without it, the last step of the equilibration): the
  same for every range and, the min2, for every replica, so their curves overlay.
- **The heavy atoms of each ligand, matched by symmetry**, as in the ligand card: the H of a methyl or a hydroxyl
  spin freely.
- **Each copy of a homo-oligomer also fitted on itself.** A protein RMSD that grows much more than that of every
  chain means that the chains move against each other.
- **B-factors only from an X-ray structure.** An NMR model has none and a cryo-EM model has them on another scale.
  A predicted model gives the pLDDT of each CA instead.
- **Peaks by a rule of thumb.** Local maxima of the RMSF above a threshold that adapts to its spread, never below
  0.5 Å ([](#ana-rmsf-peaks)). They show where to look first and are not a statistical test.

**Assumptions and limits.**

- A flat RMSD is not convergence, and no value of it means "stable": it grows with the size of the protein and with
  its flexible parts. A flat RMSD says that the protein stays at a constant distance from the reference, not in one
  structure: many structures share an RMSD, the more the larger it is, and a protein can wander among them at 3 Å
  for the whole run. Look for convergence in the errors of what you measure ([](#errors-and-plateaus)) and in the
  agreement of the replicas.
- The RMSF assumes one mean structure. If the protein switches between two states, the RMSF of the residues that
  switch measures the gap between the states more than a flexibility.
- The RMSF depends on the fit. When two domains move against each other, the fit on the whole backbone follows the
  larger one, and every residue of the other gets a high RMSF without being flexible. The flexibility inside that
  domain needs a fit on it alone (`--super-ref` with `--super-mask`, [](#ana-super-ref)).
- The RMSF grows with the length of the range: compare equal ranges, as `makep compare` warns. By default it takes
  every frame of the whole run, the start included. For a number to report, give it the equilibrated part with
  `--range` ([](#ana-equilibrated)).
- B-factors also hold static disorder, lattice contacts, the motion of the whole molecule and the restraints of the
  refinement, and a pLDDT is a confidence, not a fluctuation: hence ranks. The correlation has no error bar, and
  neighbouring residues rise and fall together, so with a few dozen residues a ρ of 0.3 to 0.5 can come by chance.
- A peptide is protein for makep: it enters the fit and the RMSF and has no RMSD of its own.

**Cost.** One cpptraj pass, linear in the analysed frames and in the atoms. For 4DST (4000 frames of a 20 ns run):
11 to 17 s and less than 200 MB. Making the full trajectory first ([](#ana-fulltraj)) takes 17 to 76 s and about
3 GB.

**References.**

- Kabsch W. A solution for the best rotation to relate two sets of vectors. Acta Crystallogr. A 1976, 32, 922-923.
- Roe D. R., Cheatham T. E. PTRAJ and CPPTRAJ: software for processing and analysis of molecular dynamics
  trajectory data. J. Chem. Theory Comput. 2013, 9, 3084-3095.
- Willis B. T. M., Pryor A. W. Thermal vibrations in crystallography. Cambridge University Press 1975.
- Jumper J. et al. Highly accurate protein structure prediction with AlphaFold. Nature 2021, 596, 583-589.

### In practice {#ana-rmsd-practice}

**How it works.** One pass of cpptraj (Roe and Cheatham 2013) over the full trajectory:

- The protein is fitted on its backbone (N, CA, C and O of every protein residue, the caps ACE, NME and NHE
  included) to the reference, and the RMSD of those atoms goes to `rmsd_prot.dat`. The reference is the minimized
  structure (`min2`) or, without it, the last
  step of the equilibration, cut to the atoms of the full trajectory: the same structure for the whole range and,
  the min2, for every replica of the project. If there is none, the RMSD is against the first frame of the range,
  and the log says so.
- The RMSF of each residue is the fluctuation of its backbone atoms around their mean position in the fitted frames
  (`atomicfluct`), averaged over its N, CA, C and O without weighting by mass (`rmsf_prot.dat`). The caps (ACE, NME,
  NHE) are in `rmsf_prot.dat` but left out of its figure and its peaks.
- Each ligand (every residue that is not protein, solvent, ion or lipid) gets the RMSD of its heavy atoms in the
  frame of the protein, without fitting the ligand itself, and with the atoms that are equivalent by symmetry matched
  (`symmrmsd`): a phenyl ring that flips is not a movement. One file per ligand, named by its residue and its number
  in the topology: `rmsd_ligand_9LI181.dat`.
- In a homo-oligomer (copies of the same chain), the RMSD of each chain fitted on itself: `rmsd_chain_A.dat`,
  `rmsd_chain_B.dat`, with the chain letters of the PDB.

**Running it.**

```bash
makep submit-rmsd -q cpu
makep submit-rmsd -q cpu --range 50% --stride 10
makep submit-rmsd -q cpu --super-ref ../crystal.pdb       # the RMSD against the crystal
```

By default it takes every frame of the whole run. It needs the same `--strip-mask` and `--remove-membrane` as
fulltraj ([](#ana-strip)). With `--super-ref`, every frame is fitted on the `--super-mask` atoms (the CA, by
default) to the external structure, the RMSD of the protein is that of those atoms, and the RMSF comes from those
fitted frames: a mask on one domain gives the flexibility inside it. The chains and the ligands are then measured
against the first frame of the range. All the options: [](#ref-rmsd).

**Outputs.** In the production folder: `rmsd_prot.dat`, `rmsf_prot.dat`, `rmsd_ligand_<RES><n>.dat`,
`rmsd_chain_<X>.dat`, `rmsd_info.json` (the frames and the time per frame, for compare), `rmsd_meta.json` and
`RMSDMask.<top>`, the topology it used. The figures, in `plots_rmsdf/`: `rmsd_prot` (with a dashed line where the
equilibrated part starts), `rmsf_prot` (with its peaks numbered) and `rmsd_<RES><n>` for each ligand.

**In the report and in compare.** The report shows the RMSF of each residue (on the residue numbers of the PDB) and
the RMSD over time as interactive plots, the RMSD of each ligand, and the mean, deviation and maximum RMSD of the
analysed range, of its second half and of its equilibrated part. For a system built from an X-ray structure it gives
the Spearman correlation between the RMSF and the B-factors of the crystal, and for a predicted model, with its pLDDT
(negative when the motion is where the prediction is less confident). The Overview calls the RMSD "steady" when it is
equilibrated in the first half of the run and its two halves differ by less than 0.3 Å, and "drifting" otherwise.
`makep compare` overlays the RMSD and the RMSF of the replicas, gives the mean RMSD, maximum, mean RMSF and start of
the equilibrated part of each one and, with states, the ΔRMSF of each residue with its 95 % interval. It warns when
the replicas were not measured against the same reference.

**Reading it.** The RMSD of the whole protein is dominated by its most flexible parts: a loose terminus or a long
loop gives a large RMSD to a protein whose core does not move. Look at the RMSF to see where the motion is before you
read the RMSD as a change of structure. A RMSD that still grows at the end says the protein has not settled, and the
other replicas say whether that is one run or the system. The RMSD of a ligand here is measured with the protein
fitted on its whole backbone, so a ligand can seem to move because the domain around it moves. The ligand card of the
second part fits on the pocket and says whether the ligand is still in its site ([](#ana2-ligand)).

### The equilibrated part of the run {#ana-equilibrated}

The rmsd job also estimates from when the production is equilibrated, with the method of Chodera (J. Chem. Theory
Comput. 2016, 12, 1799). It looks at three series: the protein RMSD, and the potential energy and the density (in
NPT) from the Amber outputs of the chunks. For each, it takes the start t0 that leaves the largest number of
independent samples after it, (n − t0 + 1) / g, with n the values of the series and g its statistical inefficiency
from t0. The
proposal starts at the latest of the three, rounded up to 0.1 ns. `makep status` and the RMSD section of the report
put it like this:

```text
Equilibrated part (Chodera 2016, estimated by rmsd, the RMSD on frames 1-20000 and the potential energy and the
density on the whole production): the protein RMSD from 34.05 ns (210 independent samples), the potential energy
from 3.2 ns (1480 independent samples), the density from 1.1 ns (2100 independent samples)
For the analyses of the equilibrated part: range = 34.1ns- in makep.conf, or --range 34.1ns- in makep
submit-<job> (a proposal, nothing changes by itself)
```

You decide whether to use it: no analysis changes its range by itself. If the series that settles last does so after
the middle of the run, no range is proposed: the protein is still changing, and its last flat stretch alone would
leave out most of the run, so a longer run or more replicas may be needed. An rmsd made on a range looks at the RMSD
of that range, and at the energy and the density of the whole production. `makep compare` gives the start of each
replica ("Equilibrated from"): if they do not agree, the protein
has not converged in that time. More in [](#errors-and-plateaus).

### RMSF peaks {#ana-rmsf-peaks}

The figure `plots_rmsdf/rmsf_prot.png` numbers the peaks of the RMSF and lists their residues on the right, with the
chain and number of the PDB (`LYS A:45`), and the log gives their values. A peak is a residue above its two
neighbours and above a threshold: the mean RMSF plus k times its standard deviation, computed without the caps and
without the first and last 15 % of the residues of each stretch joined by peptide bonds (the termini always move, and
a gap splits a chain in two stretches), with k = 1.5, 1.85 or 2.15 when the standard deviation over the mean is up to
0.2, up to 0.5 or above, and never below 0.5 Å, so a rigid protein has no peaks at all. The neighbours are those of
the whole list of residues, so the first residue of a chain is compared with the last of the chain before. Dashed
lines separate the stretches, with "gap" where a chain is split. Up to 40 peaks go in the figure, the rest in the
log. The peaks show where to look first: they are not a statistical test.

## Solvent accessible surface {#ana-sasa}

How much of the protein and of each ligand is exposed to the solvent, how much of each ligand is buried in the
complex, and how large its interface with the rest of the system is.

### The physics and the method {#ana-sasa-theory}

**The question.** How much of the protein and of each ligand can the water touch, and how does that change along the
run and between states? It does not say how exposed each residue is, nor how much of the surface is polar (the
pockets analysis gives that for a pocket, [](#ana2-pockets)). Which residues a ligand touches is in
[](#ana2-interactions), and where the water really sits, in [](#ana2-hydration).

**The idea.** Roll a ball the size of a water molecule (1.4 Å of radius) over the molecule, touching it wherever it
can. The SASA is the area of the surface that the centre of the ball traces (Lee and Richards 1971). An equivalent
picture is easier to compute: inflate every heavy atom by 1.4 Å and keep, of each inflated sphere, only the part that
lies inside no other sphere. An atom in the core of the protein keeps nothing, an atom at the tip of a lysine a large
part of its sphere. A ligand in its pocket has part of its spheres covered by the protein: that part is buried. The
interface is the area that the two partners hide from each other, halved so that the contact counts once. The surface
that PyMOL draws is another one, the smaller molecular surface that the ball touches.

**The physics.** With $R_i = r_i + r_p$, the radius of atom $i$ plus that of the probe, the exact surface is

$$
A = \sum_{i} 4 \pi R_i^2 f_i
$$

- $f_i$: the fraction of the sphere of atom $i$ that lies inside no other sphere

Shrake and Rupley (1973) estimate each $f_i$ with points on the sphere. LCPO (Weiser, Shenkin and Still 1999)
replaces it with a formula fitted to exact surfaces, built only from the overlaps between pairs of spheres:

$$
A_i = P_1 S_i + P_2 \sum_{j \in N_i} A_{ij} + P_3 \sum_{j \in N_i} \sum_{k \in N_{ij}} A_{jk}
+ P_4 \sum_{j \in N_i} A_{ij} \sum_{k \in N_{ij}} A_{jk}
$$

$$
A_{ij} = 2 \pi R_i \left( R_i - \frac{d_{ij}}{2} - \frac{R_i^2 - R_j^2}{2 d_{ij}} \right)
$$

- $S_i = 4 \pi R_i^2$: the free sphere of atom $i$, and $d_{ij}$ the distance between atoms $i$ and $j$
- $N_i$: the atoms whose sphere overlaps that of $i$, and $N_{ij}$ those of them that also overlap $j$
- $A_{ij}$: the area of the sphere of $i$ that lies inside that of $j$
- $P_1$ to $P_4$: parameters fitted for each kind of atom

The second term removes what each neighbour covers, and the last two correct, empirically, where the neighbours
overlap each other. The neighbours come from the environment, the molecule alone or the whole complex. For a ligand $L$
and its receptor $R$,

$$
\text{buried} = 100 \left( 1 - \frac{A_{L}^{\mathrm{cx}}}{A_{L}} \right) , \quad
\text{interface} = \frac{A_{R} + A_{L} - A_{RL}}{2}
$$

- $A_L$, $A_R$ and $A_{RL}$: the surfaces of the ligand alone, the receptor alone and the complex
- $A_{L}^{\mathrm{cx}}$: the part of the ligand still exposed in the complex

The SASA is the usual estimate of the nonpolar part of the solvation free energy, $\Delta G_{\mathrm{np}} \approx
\gamma A + b$, an empirical relation whose $\gamma$ and $b$ belong to each solvation model. The ΔG of MM-GBSA uses this
surface with $\gamma = 0.0072$ kcal/(mol Å²) and $b = 0$, the defaults of MMPBSA.py (Miller et al. 2012,
[](#ana-mmgbsa-theory)): 100 Å² of surface hidden are worth 0.7 kcal/mol there. Footprinting and hydrogen-deuterium
exchange look at single residues, and the second depends more on H bonds than on exposure: this analysis gives totals.

**In makep.** The files and the options are in [](#ana-sasa-practice).

- **LCPO with the parameters and the results of cpptraj `surf` (Roe and Cheatham 2013).** It needs only the
  distances between neighbouring atoms, so it is fast on every frame, and it is the surface of MM-GBSA.
- **A probe of 1.4 Å, the radii of LCPO (1.70 Å for a carbon) and no hydrogens.** They come with $P_1$ to $P_4$ in
  one table, that of sander and cpptraj, where a hydrogen has no radius.
- **$P_1$ to $P_4$ by element, Amber type and number of bonded heavy atoms.** Bonded neighbours always cover the same
  part of an atom: a carbon with four heavy neighbours gets no surface at all.
- **The atoms that LCPO does not know take the parameters of a carbon**, as in cpptraj: Cl, Br, Ca and the metals of
  MCPB.py. `sasa_results/sasa.out` lists them.
- **No water and no lipids.** With a membrane, what the lipids cover counts as exposed.

**Assumptions and limits.**

- LCPO is an approximate formula, and here it reads low. Against an exact surface with the same radii, on a few
  structures, it gives 14 % less for the protein of 4DST, 18 % for that of 1CA2 and 22 % for the 9LI of 4DST alone,
  whose chlorines take carbon parameters, and 3 % more for a small exposed fragment. The offset moves by less than
  1 % between the frames compared: trust the changes along a run and between replicas and states of the same
  molecules, not the absolute value nor a comparison with other programs, radii or molecules.
- The % buried carries this error twice, 22 % low for the 9LI alone and 5 % low in the complex, so it reads 48 %
  where the exact surface gives 58 %, and the offset changes while a ligand goes in or out. Compare the % buried of
  one ligand along its run or between replicas, not between ligands of different chemistry.
- A nonbonded zinc (Amber type `Zn2+`) has no sphere, so a ligand bound to it reads more exposed than it is, and a
  nonbonded iron (`Fe2+`, `Fe3+`) takes the parameters of a fluorine. `sasa.out` lists neither.
- Only geometry: a crevice or a closed cavity wide enough for the probe counts as accessible, even if no water
  reaches it.
- By default it takes one frame in 10 of the last 20 % of the run, which is not always the equilibrated part. For a
  number to report, give it the equilibrated part with `--range` ([](#ana-equilibrated)).

**Cost.** The water does not enter, and the time grows about linearly with the other atoms and with the frames: the
80 frames of 4DST by default take 9 to 17 s, and a surface of 44 000 atoms half a second per frame and 160 MB per
thread.

**References.**

- Lee B., Richards F. M. The interpretation of protein structures: estimation of static accessibility. J. Mol. Biol.
  1971, 55, 379-400.
- Shrake A., Rupley J. A. Environment and exposure to solvent of protein atoms. Lysozyme and insulin. J. Mol. Biol.
  1973, 79, 351-371.
- Weiser J., Shenkin P. S., Still W. C. Approximate atomic surfaces from linear combinations of pairwise overlaps
  (LCPO). J. Comput. Chem. 1999, 20, 217-230.
- Roe D. R., Cheatham T. E. PTRAJ and CPPTRAJ: software for processing and analysis of molecular dynamics trajectory
  data. J. Chem. Theory Comput. 2013, 9, 3084-3095.
- Miller B. R., McGee T. D., Swails J. M., Homeyer N., Gohlke H., Roitberg A. E. MMPBSA.py: an efficient program for
  end-state free energy calculations. J. Chem. Theory Comput. 2012, 8, 3314-3321.

### In practice {#ana-sasa-practice}

**How it works.** The solvent accessible surface area with the LCPO method (Weiser, Shenkin and Still 1999): the
surface traced by the centre of a 1.4 Å probe rolling on the atoms, as cpptraj `surf` computes it. makep does the
same sums in parallel on the CPUs of the job, with the same results (and uses cpptraj if it cannot). On the same
frames it computes:

- the protein alone,
- the complex: the protein, every ligand and the metal ions of the full trajectory,
- for each ligand L, with the receptor R being the rest of the complex (as in MM-GBSA): L alone, L in the complex,
  and R alone.

The buried part of each ligand and its interface are defined in [](#ana-sasa-theory).

**Running it.**

```bash
makep submit-sasa -q cpu
makep submit-sasa -q cpu --range 34.1ns- --stride 5
```

By default it takes one frame out of 10 (`--stride 10`) of the last 20 % of the run (`--percent 20`), on 4 CPUs.
`--range` overrides `--percent`. All the options: [](#ref-sasa).

**Outputs.** In `sasa_results/`: `sasa_prot.dat` (time, protein alone, complex), `sasa_<LIG><n>.dat` (time, ligand
alone, in the complex, interface and buried %), `sasa.dat` (every column of the calculation) and `summary.json`
(means, deviations and block errors). In `plots_sasa/`: `sasa_prot`, `sasa_<LIG><n>`, `sasa_interfaz_<LIG><n>` and
`sasa_buried`, the buried part of every ligand in one panel.

**In the report and in compare.** The report has a table with each ligand alone and in the complex, its buried part
and its interface (mean ± standard deviation between frames), the SASA of the protein and of the complex, and their
curves over time. `makep compare` gives the SASA of the protein in each replica and, for the ligands that all of them
have, the buried part and the interface, with the mean ± deviation of the replicas of each state and, with states,
the difference to the reference state with its 95 % interval. It warns if the replicas were analysed on other ranges.

**Reading it.** LCPO is an approximation: in the systems measured it reads 14 to 18 % below an exact surface with
the same radii for a whole protein, and 22 % below for a ligand with chlorines ([](#ana-sasa-theory)). Compare it
only with values of the same method. The SASA of the protein grows with its size, so what tells is how it changes
over the run (a loop that unfolds, a domain that opens) and between states. A buried part that drops along the run
means the ligand is leaving or its pocket is opening. With a membrane, the lipids are not in the calculation, so what
they cover counts as exposed (the log and `summary.json` say so). The default range, the last 20 %, is not always the
equilibrated part: check it against the proposal of rmsd.

## Clustering {#ana-cluster}

Which conformations the protein visits and for how long, and which poses each ligand takes in its site, each with a
representative structure.

### The physics and the method {#ana-cluster-theory}

**The question.** Which distinct structures does the protein visit, and which poses does each ligand take in its site?
What share of the analysed frames falls in each, and which frame stands for it? It does not say which collective motion
leads from one structure to another (the PCA, [](#ana-pca-method)), nor whether a ligand is still in its site (the
ligand card, [](#ana2-ligand)), nor whether two replicas or states visit the same structures as often
(`makep landscape`, [](#res-landscape)).

**The idea.** Lay all the snapshots of the run on a table and sort them into piles of look-alikes. To compare two
snapshots, superpose them as well as possible and measure how far apart their atoms still are: that number, the RMSD of
the pair, is all the algorithm looks at. The default algorithm starts with every snapshot in its own pile and joins the
two most similar piles, again and again, until six are left. It always ends with six, whether the run holds one shape or
twenty. Each pile has a representative, the snapshot closest on the whole to the rest of its pile, and a size, the share
of the analysed frames that look like it. For a ligand the snapshots are compared as they sit in the protein, so a pile
is a pose in the site and not only a shape of the ligand.

**The physics.** The distance between frames $t$ and $u$ is the RMSD of the clustered atoms after the best superposition
of the pair, without weighting by mass:

$$
d_{tu} = \min_{\mathbf{U}} \sqrt{\frac{1}{N} \sum_{i=1}^{N} \left| \mathbf{r}_i(t) - \mathbf{U} \, \mathbf{r}_i(u)
\right|^2}
$$

- $\mathbf{r}_i(t)$: the position of atom $i$ in frame $t$, from the centre of the $N$ clustered atoms of that frame
- $\mathbf{U}$: a rotation, and the minimum over it the superposition of the pair (Kabsch 1976), as in the RMSD of
  [](#ana-rmsd-theory)

For a ligand there is no rotation and no centring, since the frames are already fitted on the protein. The hierarchical
algorithm starts with one cluster per frame and joins, again and again, the two clusters $A$ and $B$ with the smallest
mean distance between their frames (average linkage, Sokal and Michener 1958), until the requested number is left:

$$
D(A, B) = \frac{1}{|A| \, |B|} \sum_{t \in A} \sum_{u \in B} d_{tu}
$$

- $|A|$, $|B|$: the numbers of frames in $A$ and $B$

The representative of a cluster $c$ is its medoid, the frame with the smallest sum of distances to the other frames
of $c$, $\operatorname{arg\,min}_{t \in c} \sum_{u \in c} d_{tu}$, and its population is the share $p_c = n_c / n$ of
the $n$ analysed frames. Only if the run samples the equilibrium distribution ([](#ana-measures-theory)) do two
populations give a free energy difference, $\Delta G = -RT \ln (p_c / p_{c'})$.

**In makep.** The choices, each with its reason (how to run it and what it writes: [](#ana-cluster-practice)):

- **cpptraj (Roe and Cheatham 2013), one run per entity**, so that the memory of the protein and that of each ligand do
  not add up. makep computes the distances in parallel, with the same result as cpptraj.
- **The backbone of the protein (N, CA, C and O)**, so that a cluster is a conformation of the chain and not a
  combination of side-chain rotamers.
- **The heavy atoms of each ligand, in the frame of the protein**, so that its place in the site counts: fitted on
  itself, a ligand that slides or leaves the pocket would stay in one cluster.
- **The algorithm and its parameters, fixed by makep.** The hierarchical algorithm (the default) and k-means
  (Lloyd 1982) make 6 clusters, a convention and not a property of the system. DBSCAN (Ester et al. 1996) and density
  peaks (Rodriguez and Laio 2014) look instead for regions where many frames lie within 2.0 Å of each other.
  `makep submit-cluster` chooses the algorithm, not its parameters.
- **The last 50 % of the run, at most 10 000 frames**, because the first frames make clusters that are only the
  relaxation from the starting structure, and the matrix of distances grows with the square of the frames.
- **The medoid as the representative**: a frame of the run, and not an average structure, which can be unphysical. The
  summary shows it in the column `Centroid`, the name cpptraj gives it, and the report as the representative.

**Assumptions and limits.**

- A population is a share of the analysed frames, and an equilibrium population only when the run goes back and forth
  between the clusters many times: a run that jumps once from one basin to another gives two clusters whose sizes only
  say when the jump happened. Populations with an uncertainty need replicas and `makep landscape` ([](#res-landscape)).
- Six clusters are always filled, so one wide basin can be cut in two: two clusters whose representatives are no farther
  apart than the mean distance between the frames of each (AvgDist, in the summary) are probably one basin.
- DBSCAN and density peaks use fixed cutoffs in Å, whatever the size of the protein. DBSCAN joins every frame that a
  chain of neighbours closer than 2.0 Å connects: a protein that stays near one structure comes out as one cluster, and
  two states joined by intermediate frames merge. Density peaks, with these cuts, can make almost every frame a cluster
  of its own (cpptraj warns that the algorithm is still under development). Check the number of clusters first, and
  prefer the hierarchical algorithm or k-means for a protein.
- By default it takes the last 50 % of the run, whether or not it is equilibrated. For a number to report, give it the
  equilibrated part with `--range` ([](#ana-equilibrated)).
- The distance of a ligand does not match the atoms that are equivalent by symmetry, as its RMSD in [](#ana-rmsd) does:
  a phenyl ring that flips moves the frame by about 1 Å in a ligand of 20 heavy atoms.

**Cost.** The matrix holds $n(n - 1)/2$ distances in single precision: 8 MB with 2000 frames and 200 MB with 10 000. On
4DST (718 backbone atoms), 2000 frames take 10 to 12 s and about 490 MB, and 10 000 frames about 40 s.

**References.**

- Roe D. R., Cheatham T. E. PTRAJ and CPPTRAJ: software for processing and analysis of molecular dynamics trajectory
  data. J. Chem. Theory Comput. 2013, 9, 3084-3095.
- Kabsch W. A solution for the best rotation to relate two sets of vectors. Acta Crystallogr. A 1976, 32, 922-923.
- Sokal R. R., Michener C. D. A statistical method for evaluating systematic relationships. Univ. Kansas Sci. Bull.
  1958, 38, 1409-1438.
- Lloyd S. P. Least squares quantization in PCM. IEEE Trans. Inf. Theory 1982, 28, 129-137.
- Ester M., Kriegel H.-P., Sander J., Xu X. A density-based algorithm for discovering clusters in large spatial
  databases with noise. Proc. 2nd Int. Conf. Knowledge Discovery and Data Mining 1996, 226-231.
- Rodriguez A., Laio A. Clustering by fast search and find of density peaks. Science 2014, 344, 1492-1496.

### In practice {#ana-cluster-practice}

**How it works.** cpptraj `cluster` on the RMSD between frames, one calculation per entity, in parallel:

- The protein: every frame is fitted on the backbone of the protein to the first frame of the range (or on the
  `--super-mask` atoms to `--super-ref`), and the frames are clustered by the RMSD of the backbone atoms (N, CA, C
  and O) between each pair.
  `--protein-mask` takes other atoms, as an Amber mask: the core without the termini (`:10-170@CA,C,N,O`) or the
  residues of a pocket.
- Each ligand: by its pose in the site. With the frames fitted on the protein, the RMSD of the heavy atoms of the
  ligand without fitting it again. Two frames with the same conformation in two places of the pocket go to different
  clusters, and a ligand that slides or leaves does not look like one cluster.

`--method` chooses the algorithm: `hieragglo` (the default: hierarchical agglomerative, average linkage, 6
clusters), `kmeans` (6 clusters, from random points with a fixed seed, so the same clusters every time), `dbscan`
(density based: at least 5 points within 2.0 Å, and the frames in no cluster are noise) or `dpeaks` (density peaks).
The matrix of the RMSD between every pair of frames grows with the square of the frames, so the default range is the
last 50 % with at most 10 000 frames (`--max-frames`): above that, the stride goes up. `--target protein` or `--target
ligands` clusters only one of them.

**Running it.**

```bash
makep submit-cluster -q cpu
makep submit-cluster -q cpu --method kmeans --target protein
makep submit-cluster -q cpu --target protein --protein-mask ":10-170@CA,C,N,O" --range all
```

All the options: [](#ref-cluster).

**Outputs.** In `clustering_results/protein_clustering/`: `protein_cluster_cluster_summary.dat` (each cluster with
its frames, its fraction, the mean distance between its frames, AvgDist, and its representative frame, the medoid, in
the column `Centroid`), `protein_cluster_cluster_info.dat`, `protein_cluster_clusters.dat` (the cluster of each
frame) and the representative of each cluster as a PDB, `rep_protein_cluster.c0.pdb`, `rep_protein_cluster.c1.pdb`...
(cluster 0 is the largest). In `clustering_results/no_protein_clustering/<LIG><n>/`, the same for each ligand, whose
representatives are the ligand alone in the frame of the protein: load them with a structure of the run to see the
poses.

**In the report.** One table per entity: each cluster with its frames, its percentage and its representative (the
medoid) as a frame of the run and its time (and, with dbscan, the noise). If the last job failed for one of them, a line
names it and its table is not shown. `makep compare` has no clustering section: common clusters of several replicas or
states are what `makep landscape` makes (`makep landscape -h`).

**Reading it.** The number of clusters (6 with hieragglo and kmeans) is fixed in advance, not chosen from the data:
a small cluster can be a transition between two states, and two clusters can be the same state. Look at their sizes
and at their representatives, superposed in PyMOL, before calling a cluster a state. With the backbone of the whole
protein, a loose terminus can split the clusters: `--protein-mask` on the part you care about gives clusters of that
part. The clusters of each replica are its own, and cluster 0 of one replica is not that of another.

## PCA and the GROMACS trajectory {#ana-pca}

### amb2gro: the trajectory for GROMACS {#ana-amb2gro}

`makep submit-amb2gro` converts the full trajectory to the GROMACS format with cpptraj:
`amber2gromacs/4dst_mdfull.xtc`, with a copy of its topology (`FTraj.4dst.parm7`) next to it. The coordinates are in
nm and the times those of the Amber run, in ps. It is what `pca` reads, and what GROMACS tools and other programs
that read `.xtc` files need. It has no options of its own ([](#ref-amb2gro)).

### The physics and the method {#ana-pca-theory}

**The question.** Which concerted motions of the backbone carry most of the fluctuation of the run, how much does each
one carry, and where does every frame lie along the first two? It does not give separate structures with their
populations (the clustering, [](#ana-cluster)), nor which residues move most (the RMSF, [](#ana-rmsd)), nor whether two
replicas or states move the same way: two separate PCAs have different axes, and common axes are what `makep landscape`
makes ([](#res-landscape)).

**The idea.** When a hinge closes, hundreds of atoms move together. PCA looks for those patterns of atoms that move
together and ranks them by how much motion each one carries. Picture each frame as one point in a space with one axis
per coordinate of the backbone, so that the run is a cloud of points. PCA finds the axes of that cloud, as one finds the
length, the width and the height of a rugby ball. The first component is the direction along which the cloud is longest:
one concerted motion of the whole backbone (a hinge that closes, a loop that swings). The second is the longest
direction at right angles to the first, and so on. Often a few components carry most of the motion, and the rest is each
atom jiggling on its own. Where a frame sits along a component is its projection, and the map of the first two
projections is the picture of the run that the report shows.

**The physics.** With every frame superposed on the reference, the covariance matrix of the coordinates is

$$
C_{kl} = \left\langle \left( x_k - \langle x_k \rangle \right) \left( x_l - \langle x_l \rangle \right) \right\rangle
$$

- $x_k$: one of the $3N$ coordinates ($x$, $y$ and $z$) of the $N$ backbone atoms, in nm
- $\langle \cdot \rangle$: the average over the analysed frames, all with the same weight and without masses

Its eigenvectors, $\mathbf{C} \mathbf{v}_m = \lambda_m \mathbf{v}_m$ with $\lambda_1 \ge \lambda_2 \ge \ldots$, are the
principal components. Each $\mathbf{v}_m$ is a direction of collective motion (a displacement of every atom, of
length 1), and $\lambda_m$ the mean square fluctuation along it, in nm² (1 nm² = 100 Å²). Their sum, the trace of
$\mathbf{C}$, is $\sum_i \mathrm{RMSF}_i^2$ of these atoms with this fit: the fluctuation that the RMSF
([](#ana-rmsd-theory)) gives atom by atom, shared out among collective motions (the rmsd job uses other atoms and
another reference). Component $m$ carries the share $\lambda_m / \sum_{m'} \lambda_{m'}$ of the variance, and frame
$t$ lies along it at

$$
p_m(t) = \mathbf{v}_m \cdot \left( \mathbf{x}(t) - \langle \mathbf{x} \rangle \right)
$$

- $\mathbf{x}(t)$: the $3N$ coordinates of frame $t$

If the motion were harmonic, the eigenvalue would be $\lambda_m = RT / \kappa_m$, with $\kappa_m$ the force constant
along the component (per mole): the largest eigenvalues are the softest directions, and the few components that carry
most of the motion are the essential subspace of Amadei et al. (1993).

**In makep.** GROMACS (Abraham et al. 2015) does it, with `gmx covar` and `gmx anaeig` on the .xtc of amb2gro. The
choices, each with its reason (how to run it and what it writes: [](#ana-pca-method)):

- **The group Backbone of GROMACS: N, CA and C, without the O that rmsd and cluster include**, so that the components
  are motions of the chain and not the fast, uncorrelated turns of the side chains.
- **The fit to the first frame of the run, on the same atoms and without masses**, even when `--range` starts later. It
  takes out the rotation and the translation of the whole protein, which are not changes of its shape.
- **The covariance around the average of the analysed frames, with all its eigenvalues**, so that the % of the variance
  in the report is a share of the whole fluctuation.
- **50 structures along each of the first `--modes` components**, from the average structure moved to the smallest and
  to the largest projection the run reaches, so that the motion can be seen.

**Assumptions and limits.**

- In a run that has not converged, the first components are its drift, a projection that goes once from one end to the
  other like half a wave of a cosine (Hess 2000). The PC1/PC2 map is then an arc whose two ends look like two basins:
  the start and the end of the run, not two states. A cosine content near 1 (Hess 2002) says that a component is drift,
  and a low one does not prove the opposite (a run that jumps once between two wells, or stays in one, also gives it).
  makep does not compute it: `gmx analyze -cc` does, on the projection over time that `gmx anaeig -proj` writes from the
  files in `pca_results/`.
- By default it takes every frame of the whole run, the start included. For a number to report, give it the equilibrated
  part with `--range` ([](#ana-equilibrated)): the relaxation of the start often becomes PC1.
- The first components of one run are the motions it happened to make, ranked by amplitude and not by importance, and
  PC1 of one replica is often a mix of PC1 to PC3 of another. Components that differ between replicas, or between the
  two halves of a run, say that the sampling has not converged.
- The fit leaks into the components: a loose terminus, fitted with the core, often becomes the first one (its PDB in
  `modes/` shows it).
- The components are straight lines: a curved motion (a loop that rotates, a dihedral that jumps) spreads over several
  of them, and two components with almost the same eigenvalue can mix.
- The free energy surface of PC1 and PC2 has the limits of every such surface ([](#ana-measures-theory)), and the sign
  of a component is arbitrary.

**Cost.** The matrix has $(3N)^2$ elements, with three backbone atoms per residue: 1000 residues give 9000 × 9000, 81
million numbers. Its memory grows with the square of the size of the protein, its diagonalisation with the cube, and the
reading of the trajectory with the number of frames.

**References.**

- Amadei A., Linssen A. B. M., Berendsen H. J. C. Essential dynamics of proteins. Proteins 1993, 17, 412-425.
- Abraham M. J. et al. GROMACS: high performance molecular simulations through multi-level parallelism from laptops to
  supercomputers. SoftwareX 2015, 1-2, 19-25.
- Hess B. Similarities between principal components of protein dynamics and random diffusion. Phys. Rev. E 2000, 62,
  8438-8448.
- Hess B. Convergence of sampling in protein simulations. Phys. Rev. E 2002, 65, 031910.

### Principal component analysis {#ana-pca-method}

Which collective motions dominate the run, how much of the fluctuation each one carries, and which basins the run
visits along the first two.

**How it works.** With GROMACS, on the backbone of the protein (its group Backbone: N, CA and C). `gmx covar` fits
every frame on the backbone to the first frame and diagonalises the covariance matrix of those atoms. `gmx anaeig`
writes, for each of the first `--modes` components (2 by default), a PDB with 50 structures along it, from one
extreme to the other, and projects every frame on the first two components. From that projection the job draws the
free energy surface $-R T \ln P(\mathrm{PC1}, \mathrm{PC2})$ at the temperature of the run, as measures does
([](#ana-fel)).

**Running it.**

```bash
makep pipeline -q cpu --jobs "amb2gro pca"       # with fulltraj first if it is needed
makep submit-pca -q cpu --modes 3
```

By default it takes every frame of the whole run, on 8 CPUs. `--range`, `--start`, `--stop` and `--stride` work, but
GROMACS chooses the frames by their time: if it reads other frames than those of the range, the job stops with an
error, and `--range all` or `--stride 1` is the way out. All the options: [](#ref-pca).

**Outputs.** In `pca_results/`: `pca_eigenval.xvg` (the eigenvalues, in nm²), `pca_eigenvec.trr`, `pca_ref.pdb`
(the reference structure), `modes/mode01_extreme.pdb`, `modes/mode02_extreme.pdb`... (50 models each: play them as a
movie in PyMOL or VMD to see the motion), `pca_proj_pc1_pc2.xvg` (the projection of every frame) and the surface,
`fel_pc1_pc2.png`, `.pdf`, `.dat` and `.json` (its minimum), with the logs of each gmx command.

**In the report.** The eigenvalue, the % of the variance and the cumulative % of the first 10 modes, and the free
energy surface with its minimum and its temperature. A PCA without motion (all eigenvalues zero: one frame, or the same
structure in all) ends with an error, and the results of before stay. `makep compare` has no PCA section.

**Reading it.** One component with a large share of the variance is one dominant motion, and its PDB shows which.
In a short run the first components are often a slow drift that never comes back, not a motion around a state. The
axes of a PCA are those of its replica, so the surfaces of two replicas cannot be overlaid: for common axes of
several replicas or states, use `makep landscape`.

## PDB structures: rst2pdb {#ana-rst2pdb}

Structures to look at and to work with: the restarts of the folder (the minimization, the equilibration, the end of
each production block) or chosen frames of the run, as PDB files fitted as the full trajectory is.

**How it works.** For each structure, cpptraj puts the molecules back into the box (`autoimage`), removes the strip
mask (the water and the ions, by default) and fits it on the CA of the protein to the reference of the system (that
of fulltraj), or to `--super-ref`. The reference itself is written without a fit.

**Running it.**

```bash
makep submit-rst2pdb -q cpu                                      # every restart of the folder
makep submit-rst2pdb -q cpu --rst md10 eq6                       # only these restarts
makep submit-rst2pdb -q cpu --frames 150ns,30000,last            # frames of the run
makep submit-rst2pdb -q cpu --frames first,100ns,200ns --multimodel
makep submit-rst2pdb -q cpu --frames 150ns --strip-mask ""       # with its water and ions
```

Without options, every restart of the folder becomes `pdb/<restart>.pdb` (`4dst_md10.rst` gives
`pdb/4dst_md10.pdb`). It also runs in `02_min` or in `rN/eq`, for the structures of the minimization and the
equilibration. `--rst` (or `--restarts`) takes only some restarts, by file name or by step (`md10`, `eq6`: `md1` is
not `4dst_md10.rst`). They are fitted to the same reference as when all of them are done, and the other PDB in `pdb/`
stay as they were.

`--frames` takes frames of the run instead, separated by commas: frame numbers (counted from 1, as in `--range`),
times (`150ns` is the closest frame) and `first` or `last`. They come from the chunks, with their water until the
strip mask removes it, so `--strip-mask ""` gives a frame with all its waters and ions. Each frame is a PDB named by
its frame and time, `pdb/4dst_f15000_150ns.pdb`, and with `--multimodel` they all go in one PDB with a MODEL per frame
(`pdb/4dst_frames_f1-f10000-f20000.pdb`). A REMARK at the top of each PDB says which chunk and frame it comes from.

`--membrane-view`, with a membrane, fits nothing: the protein goes to the centre of the plane of the box and each
structure is moved up or down so that the bilayer is flat at mid-height. A series of these shows how the protein
turns, tilts or anchors in the membrane, which a fit on the protein hides by tilting the bilayer instead. It does not
go with `--super-ref` or `--remove-membrane`, and `membrane_view = yes` in `[rst2pdb]` of makep.conf makes it the
default.

The atom and residue numbers of the PDB are those of the topology (those of the Amber masks `:45` and `@1234`, and
the `id` in PyMOL) as long as the strip mask only removes residues at the end of the topology, as the water and the
ions are: you can write a mask, or choose a QM region, from what you see in PyMOL. Above 99 999 atoms or 9 999
residues cpptraj writes hybrid-36 numbers (A0000 is 100 000), and the log says so. The job takes 1 CPU by default
(with `-c N` it converts N restarts at a time) and leaves no metadata. All the options: [](#ref-rst2pdb).

## Distances, angles and dihedrals {#ana-measures}

The geometry you choose to follow: the distance from a ligand atom to a catalytic residue, the angle of attack of a
reaction, a dihedral of a side chain, the distance between two domains, and with a threshold, the % of the time it
holds.

### The physics and the method {#ana-measures-theory}

**The question.** Does a geometry that you know matters hold, and for what part of the run? And with two of them,
which combinations does the run visit? It does not say which geometry matters: for a change you did not anticipate,
start from the RMSF ([](#ana-rmsd)), the PCA ([](#ana-pca-method)) or `makep landscape` ([](#res-landscape)).

**The idea.** A ruler and a protractor applied to every frame, placed at the centre of each group of atoms. A
threshold turns each frame into a yes or a no, and its % is the share of the run in which the geometry holds. The
free energy surface is a map of where the run has been: put a dot on the plane of the two measures for every frame
and count the dots in each square. Crowded squares are the basins, where the system spends its time, and each tenfold
drop in the count is about 1.4 kcal/mol uphill at 300 K. Empty squares are not high mountains: the run never went
there, as the footprints of a walker show the paths walked every day, not what lies behind a hill never climbed. And
the counts are free energies only if the walker has gone back and forth between the basins many times.

**The physics.** Each mask stands for the geometric centre of its atoms, and a dihedral is the angle between the
plane of the first three centres and that of the last three (−180° to 180°, 180° trans, with the sign of IUPAC-IUB
1970). A dihedral is periodic, so its mean is the circular one:

$$
\bar{\phi} = \mathop{\mathrm{atan2}} \left( \left\langle \sin \phi \right\rangle , \left\langle \cos \phi \right\rangle
\right)
$$

- $\phi$: the dihedral in each analysed frame, and $\langle \cdot \rangle$ the mean over those frames

With it, −179° and 179° average to 180°. The free energy surface turns the counts in a grid of bins of two
measures $x$ and $y$ into free energies:

$$
G(x_a, y_b) = -R T \ln \frac{n_{ab}}{n} - G_0 = R T \ln \frac{n_{\mathrm{max}}}{n_{ab}} , \quad
\delta G \approx \frac{R T}{\sqrt{n_{ab}}}
$$

- $n_{ab}$: the analysed frames in the bin $(a, b)$, out of $n$
- $n_{\mathrm{max}}$: those of the most visited bin, which $G_0$ puts at 0
- $R T$: 0.596 kcal/mol at 300 K
- $\delta G$: the error of a bin if its frames were independent (a count fluctuates by its square root)

A threshold works the same way: if the run crosses it many times, the fraction $p$ of the frames that meet it gives
$\Delta G = -R T \ln \frac{p}{1 - p}$ between the two sides, −1.3 kcal/mol for 90 % (makep does not print it). A bin
with 4 frames has a $\delta G$ of 0.3 kcal/mol, and with correlated frames what counts is the number of separate
visits: read the depth of the basins, with hundreds of frames, not the height of the rims. An NMR observable
averages a function of the measure: an NOE follows $\langle d^{-6} \rangle$ and a $J$ coupling the Karplus function of
the dihedral (Karplus 1959), both to compute from `measures.dat`.

**In makep.** The files and the options are in [](#ana-measures-run), and the surfaces in [](#ana-fel).

- **Geometric centres, and the periodic image only between molecules**, as `distance ... geom` in cpptraj (Roe and
  Cheatham 2013). The two oxygens of a carboxylate stand for the point between them, and the full trajectory keeps
  each molecule whole.
- **RT from the temperature of the run**: the `temp0` of the production input, or 300 K with a warning. $G$ scales
  with $T$.
- **About 4 frames per bin.** Each axis has about $\sqrt{n}/2$ bins (between 10 and 60: 31 with 4000 frames), from
  the smallest to the largest value: from 400 to 14 400 frames, about 4 frames per bin over the grid and many more in
  the basins. One far frame widens every bin.
- **A dihedral centred on its circular mean**, so the cut of the circle falls opposite the mean. The histogram is not
  periodic: a basin across the cut shows as two halves at the two edges, as happens to a group that rotates freely.
- **The same surface in the PCA**, for PC1 and PC2 ([](#ana-pca-method)): all of this holds for it.

**Assumptions and limits.**

- A share of frames is an equilibrium population, and −RT ln of it a free energy, only if the frames sample the
  equilibrium distribution: the run goes back and forth between the basins, states or clusters many times. An
  unbiased dynamics of tens or hundreds of ns crosses barriers of a few kcal/mol, not much higher ones. A basin
  reached once has no meaningful depth, a barrier crossed once no meaningful height and a state never left no
  meaningful population, however smooth the map looks. The test is finding the same basins, with similar depths, in
  every replica. Higher barriers need enhanced sampling, such as umbrella sampling (Torrie and Valleau 1977) or
  metadynamics (Laio and Parrinello 2002), which makep does not do.
- A surface is a projection: two states can share a bin, and a barrier on the map is not the one the system crosses.
- The histogram counts each coordinate as it is: a distance has more room at larger values (as $4 \pi d^2$) and an
  angle is rare near 0 and 180° (as $\sin \theta$), by geometry alone. makep does not remove these factors: compare
  surfaces, which share them, rather than read one alone.
- A threshold is a sharp cut, robust when it falls in a gap of the distribution and fragile when the measure lives
  near it: look at the curve first. A % of 0 or 100 says that the run never crossed it, not that it cannot.
- By default it takes every frame of the whole run, the start included. For a number to report, give it the
  equilibrated part with `--range` ([](#ana-equilibrated)). For a mean marked "(no plateau)", look at its curve
  ([](#errors-and-plateaus-theory)).

**Cost.** One pass of cpptraj over the analysed frames, mostly reading the full trajectory: it grows with its frames
and atoms, and each measure or surface adds little.

**References.**

- Roe D. R., Cheatham T. E. PTRAJ and CPPTRAJ: software for processing and analysis of molecular dynamics trajectory
  data. J. Chem. Theory Comput. 2013, 9, 3084-3095.
- IUPAC-IUB Commission on Biochemical Nomenclature. Abbreviations and symbols for the description of the
  conformation of polypeptide chains. Biochemistry 1970, 9, 3471-3479.
- Karplus M. Contact electron-spin coupling of nuclear magnetic moments. J. Chem. Phys. 1959, 30, 11-15.
- Torrie G. M., Valleau J. P. Nonphysical sampling distributions in Monte Carlo free-energy estimation: umbrella
  sampling. J. Comput. Phys. 1977, 23, 187-199.
- Laio A., Parrinello M. Escaping free-energy minima. Proc. Natl. Acad. Sci. USA 2002, 99, 12562-12566.

### measures.txt {#ana-measures-file}

The measures are lines of `measures.txt`, in the production folder or in the folder of the project (where it serves
every replica that has none of its own):

```text
# name       masks (2: distance, 3: angle, 4: dihedral)       threshold
d_hydride    :NDP#1@C4N  :MOL#1@C7                             < 3.5
salt_54_16   A:54@OD1,OD2  A:16@NZ                             < 4.0
ang_attack   :NDP#1@C4N  :MOL#1@C7  :MOL#1@O2
chi1_tyr32   A:32@N  A:32@CA  A:32@CB  A:32@CG                |x| > 120
domains      :1-120@CA  :121-240@CA
fel d_hydride ang_attack
```

- The name: letters, digits and `_`, starting with a letter. It is what the report and compare show.
- Two masks are a distance (Å), three an angle and four a dihedral (degrees). A mask is any cpptraj mask: `A:54@OD1`
  is chain A, residue 54 of the PDB (it needs the numbering.txt of `makep system build`), `:54@OD1` is residue 54 of
  the topology, and `:NDP#1` is the first copy of the residue NDP (`:MOL#2`, the second), as in MM-GBSA.
- A mask with several atoms stands for their geometric centre (not weighted by mass): `A:54@OD1,OD2` is the centre
  of the two oxygens of the carboxylate, and `:MOL#1` the centre of the whole ligand.
- The threshold is optional: `< 3.5`, `<= 3.5`, `> 120` or `>= 120`, and `|x| > 120` on the absolute value, for a
  trans dihedral. It gives the % of the time it holds.
- `fel x y` asks for the free energy surface of two measures ([](#ana-fel)), and lines that start with `#` are
  comments.

`makep submit-measures --init` writes a measures.txt with commented examples taken from your system (its ligands,
the residues that hold the first ligand, a chi1), without submitting anything and without overwriting one that
exists. On submission, makep checks that every residue, copy and atom exists in the topology of the full trajectory,
and warns when `:MOL` without `#n` takes several copies or a mask has atoms of several molecules.

### Running it and its outputs {#ana-measures-run}

```bash
makep submit-measures --init                     # measures.txt with examples (no queue needed)
makep submit-measures -q cpu
makep submit-measures -q cpu --range 50% --stride 10
makep submit-measures -q cpu --measure "d1 :NDP#1@C4N :MOL#1@C7 < 3.5"
makep submit-measures -q cpu --fel d_hydride ang_attack
```

`--measure` adds a measure on the command line (it can be repeated) and `--file` reads another file. By default it
takes every frame of the whole run. All the options: [](#ref-measures).

One pass of cpptraj over the full trajectory measures each distance between the geometric centres of its masks.
Between two different molecules it takes the closest periodic image, and inside one molecule it does not (fulltraj
keeps each molecule whole). For the angles and dihedrals, cpptraj gives the centres of the masks and makep computes
the angle with each vector between consecutive centres in its closest image. Each measure is also taken in the
starting structure of the build and in the minimized structure.

The results go to `measures_results/`: `measures.dat` (the time in ns and one column per measure) and
`summary.json`, with the mean, the standard deviation, the error of the mean by blocks, the minimum, the maximum, the
% of the threshold and the values at the start. A dihedral has a circular mean (−179° and 179° are 2° apart), and its
deviation and range are taken around it. The figures go to `plots_measures/`: one per measure, `<name>.png` and
`.pdf`, with its threshold and the dihedrals centred on their mean, and the surfaces `fel_<x>_<y>.png`, `.pdf` and
`.dat`.

**In the report and in compare.** The report has a table with each measure, its atoms, its value at the start and
after the minimization, its mean ± deviation, the error of the mean (marked "(no plateau)" when the block analysis
reaches none), its range and the % of the threshold, then the curves over time and the free energy surfaces.
`makep compare` gives each measure of each replica, the mean of each state and the difference to the reference state
with its 95 % interval, and marks a measure defined with other atoms or another threshold in some replica. When
measures.txt changes, `makep status` gives the analysis as outdated, and `makep pipeline --outdated` makes it again
with the file as it is now.

**Reading it.** A distance between centres is not a distance between atoms: the centre of a carboxylate is about
1.1 Å from each oxygen. For the contacts of a ligand, the interactions of the second part of this chapter are usually
the better tool. Between two molecules, fulltraj turns each frame for its fit but the box of the full trajectory does
not turn, so next to the edge of the box the periodic image can be wrong: the log and `summary.json` say in how many
frames the image and the direct value differ.

### Free energy surfaces {#ana-fel}

With a line `fel x y` in measures.txt, or `--fel x y`, the job also draws the free energy surface of two measures,
$G = -R T \ln P(x, y)$, from the 2D histogram of the frames (10 to 60 bins per axis, more with more frames). It is in
kcal/mol with its minimum at 0, at the temperature of the run (the `temp0` of its input, or 300 K with a warning),
with contours every 1 kcal/mol, the minimum marked, and blank the bins that were never visited. It is an estimate:
with a short run or correlated frames, the barriers and the rarely visited minima carry a large error, and above 4 to
5 kcal/mol there are hardly any frames. Below 1000 frames the job warns that the surface is noisy, and below 10 it
draws none. Use every frame (the default stride) and a long range, and compare the surfaces of the replicas before
reading a barrier. When a surface is a free energy, and what it cannot show: [](#ana-measures-theory).

## Secondary structure and radius of gyration {#ana-secstruct}

Does the protein keep its secondary structure (a helix that unwinds, a strand that forms), in which residues, and
does it stay as compact as it started?

### The physics and the method {#ana-secstruct-theory}

**The question.** Does each part of the protein keep its local fold (a helix, a strand), and does the whole stay as
compact as it started? It does not say how far the protein moved or where (the RMSD and RMSF, [](#ana-rmsd)), nor
which side chains change their contacts ([](#ana-bridges)).

**The idea.** DSSP recognises secondary structure from the hydrogen bonds of the backbone, not from the φ and ψ
angles. It scores every pair of a C=O and an N-H as a small electrostatic attraction, and the pairs that pass a cutoff
are H bonds. A C=O bonded to the N-H four residues ahead, twice in a row, starts an α helix. Two stretches side by
side, tied by H bonds between them, are β strands. Each residue gets one letter per frame, the letters make four
classes (helix, strand, turn and coil), and makep counts how often each residue is in each class. The radius of
gyration is the typical distance of the atoms from the centre of the protein: a ball of wool wound tight has a small
one, the same wool loose a larger one.

**The physics.** DSSP (Kabsch and Sander 1983) gives the C=O of residue $i$ and the N-H of residue $j$ the energy of
two pairs of point charges:

$$
E_{ij} = q_1 q_2 f \left( \frac{1}{r_{\mathrm{ON}}} + \frac{1}{r_{\mathrm{CH}}} - \frac{1}{r_{\mathrm{OH}}} -
\frac{1}{r_{\mathrm{CN}}} \right)
$$

- $q_1$: 0.42 e, positive on the C and negative on the O
- $q_2$: 0.20 e, positive on the H and negative on the N
- $f$: $332 \, \mathrm{kcal} \, \AA \, \mathrm{mol}^{-1} \, \mathrm{e}^{-2}$, which gives $E_{ij}$ in kcal/mol with
  the distances in Å
- $r_{\mathrm{ON}}$: the distance from the O of residue $i$ to the N of residue $j$, and so on for the other three
  pairs

A pair with $E_{ij} < -0.5$ kcal/mol is an H bond: a criterion more than an energy, generous enough to accept bent H
bonds. With $\mathrm{Hbond}(i, j)$ for the C=O of $i$ bonded to the N-H of $j$:

- An $n$-turn at $i$ is $\mathrm{Hbond}(i, i+n)$, with $n = 3$, 4 or 5. Two consecutive $n$-turns, at $i-1$ and $i$,
  make residues $i$ to $i+n-1$ a helix: α (H) for $n = 4$, 3-10 (G) for $n = 3$ and π (I) for $n = 5$. The residues
  that an $n$-turn encloses, when they are in no helix, are a turn (T).
- Two residues form a bridge when the H bonds around them have the pattern of a parallel or an antiparallel sheet.
  Consecutive bridges make a ladder, a strand (E), and a bridge alone is B.
- A bend (S) is only geometric: the chain changes direction by more than 70° at the residue, measured on the CA
  atoms two residues before and two after.

Circular dichroism estimates the helix and strand content in solution from the fit of a spectrum, within several
points and with its own definition of a helix: compare trends, not values. The secondary chemical shifts of NMR give
the propensity of each residue, the closest experiment to its fractions.

The radius of gyration of the heavy atoms in frame $t$:

$$
R_g(t) = \sqrt{\frac{1}{N} \sum_{i=1}^{N} \left| \mathbf{r}_i(t) - \bar{\mathbf{r}}(t) \right|^2}, \quad
\bar{\mathbf{r}}(t) = \frac{1}{N} \sum_{i=1}^{N} \mathbf{r}_i(t)
$$

- $N$: the number of heavy atoms of the protein or the chain
- $\mathbf{r}_i(t)$: the position of heavy atom $i$ in frame $t$
- $\bar{\mathbf{r}}(t)$: their geometric centre, every atom with the same weight (the textbook definition weighs
  each by its mass: with only C, N, O and S, the two differ little)

It needs no fit. SAXS measures it at the smallest angles (Guinier and Fournet 1955), weighing each atom by its
electrons in excess over the solvent and including the hydration shell, so its value is usually somewhat larger
than that of the heavy atoms: compare changes, not absolute values.

**In makep.** One pass of cpptraj (Roe and Cheatham 2013) over the full trajectory, with `secstruct` (its own
implementation of DSSP) and `radgyr`. The files, the options and the searches for changes are in
[](#ana-secstruct-practice).

- **Every protein residue except the caps.** ACE, NME and NHE are not amino acids and carry only part of a backbone.
- **Four classes: helix (H, G, I), strand (E, B), turn (T, S) and coil.** The end of a helix passes between α, 3-10
  and π from frame to frame: in one class, it stays helix.
- **$R_g$ of the heavy atoms without masses, for the protein and each chain.** With hydrogen mass repartitioning the
  masses of the topology are not the real ones, and the $R_g$ of each chain says which one expands.
- **One frame out of 10 by default**, 50 ps apart with the default output of one frame every 5 ps: the fractions are
  means and do not need every frame.
- **Changes at 0.5, with 20 frames or more.** A fraction that moves by 0.5, between the two halves of the range or
  from the starting structure, means that half of the frames moved into or out of the class. The starting structure
  catches a change during the equilibration, which the halves miss, and 20 frames keep a few flickers from passing.
- **The error of the mean by blocks** on each % and $R_g$ of the report ([](#errors-and-plateaus)), because
  consecutive frames are correlated.

**Assumptions and limits.**

- A run with no change says that the structure lasts the run, not that it is stable. The end of a helix frays within
  ns, while a helix that unfolds or a strand that leaves its sheet usually takes far longer.
- A change between the two halves is one event seen once: it does not say whether the element would refold in a
  longer run.
- How much helix and strand a run keeps depends on the force field and its water model: a loss in every replica is
  a property of the model until an experiment confirms it.
- A helix that bends or a strand that twists without losing its H bonds keeps its letter: DSSP does not see it.
  Follow such a change with a dihedral or a distance ([](#ana-measures)) or with the RMSF ([](#ana-rmsd)).
- DSSP applies a sharp cutoff to a crude score: a residue near it flickers between classes with no real change, and
  other programs disagree at the ends of the elements.
- $R_g$ follows the atoms far from the centre (they enter squared): a loose terminus raises it, while two domains
  that rotate without separating can leave it unchanged.
- By default it takes one frame out of 10 of the whole run, the start included. For a number to report, give it the
  equilibrated part with `--range` ([](#ana-equilibrated)).

**Cost.** One cpptraj pass over the full trajectory, linear in the analysed frames. For 4DST (one frame out of 10 of
a 20 ns run, 400 frames): 10 to 17 s.

**References.**

- Kabsch W., Sander C. Dictionary of protein secondary structure: pattern recognition of hydrogen-bonded and
  geometrical features. Biopolymers 1983, 22, 2577-2637.
- Roe D. R., Cheatham T. E. PTRAJ and CPPTRAJ: software for processing and analysis of molecular dynamics
  trajectory data. J. Chem. Theory Comput. 2013, 9, 3084-3095.
- Guinier A., Fournet G. Small-angle scattering of X-rays. Wiley 1955.

### In practice {#ana-secstruct-practice}

**How it works.** One pass of cpptraj over the full trajectory: `secstruct` (DSSP, Kabsch and Sander 1983) of every
protein residue except the caps, and the radius of gyration of the heavy atoms of the protein and of each chain,
without weighting by mass. The classes are helix (α, 3-10 and π: H, G and I), strand (extended and bridge: E and
B), turn (turn and bend: T and S) and coil (the rest). The chains are those of the PDB when the system was built with
`makep system build` (its numbering.txt), so a gap closed with caps does not split a chain and the stretches carry
the numbers of the PDB (`A:58-64`). Otherwise each stretch joined by peptide bonds is a chain. The job looks for
changes in two ways:

- Between the two halves of the range: the residues whose fraction of helix or strand changes by 0.5 or more (50
  points) from the first half to the second, joined in stretches of the same chain. It needs at least 20 frames.
- From the start: the DSSP of the starting structure of the build (or, without it, of the minimized structure)
  against the fraction over the whole range, with the same 0.5 and the same 20 frames at least. This catches what
  happened in the equilibration or at the start of the production, which the two halves do not see. With a predicted
  model, each stretch carries its mean pLDDT, and the log says how many of the residues that lose helix or strand
  have a pLDDT below 70.

**Running it.**

```bash
makep submit-secstruct -q cpu
makep submit-secstruct -q cpu --range 34.1ns- --stride 1
```

By default it takes one frame out of 10 of the whole run. All the options: [](#ref-secstruct).

**Outputs.** In `secstruct_results/`: `residues.dat` (the fraction of each class and of each DSSP letter for each
residue, with its PDB number), `time.dat` (the % of each class in each frame, for the protein and each chain),
`dssp.txt` (the DSSP string of each frame), `rg.dat` and `summary.json`. In `plots_secstruct/`: `ss_map` (residue
against time, up to 1500 frames drawn), `ss_residues` (the classes of each residue), `ss_time` and `rg`.

**In the report and in compare.** The report has a table for the protein and each chain with its % of helix, strand
and turn and its radius of gyration (each ± its error of the mean) with their drift between halves, then the
stretches that change and the curves over time. The Overview calls it "as at the start" when the helix is within 5
points of the starting structure and the radius of gyration changes less than 2 % between halves, and "changed"
otherwise. `makep compare` puts these numbers of each replica side by side, with the mean of each state and the
difference between states.

**Reading it.** DSSP on frames of a dynamics flickers: the end of a helix becomes 3-10 or turn for a frame and comes
back. Read fractions over many frames, and stretches rather than single residues. A stretch that loses its helix in
every replica is a result, while in one replica it can be a single event. A change from the start in a region with a
low pLDDT was already doubtful in the predicted model. A radius of gyration that moves by a few tenths of an Å is
noise, while a steady growth is an expansion: a region that unfolds or a domain that opens.

## Membrane {#ana-membrane}

Is the bilayer stable, with the thickness, area per lipid and order of the tails it should have, and how does the
protein deform it around itself?

### The physics and the method {#ana-membrane-theory}

**The question.** Does the bilayer of the run have the thickness, area per lipid and order of the tails of a real fluid
membrane of its lipids, and does the protein thin, thicken or bend it around itself? It does not say how the protein
tilts or anchors in the bilayer (the frames of rst2pdb with `--membrane-view` show it, [](#ana-rst2pdb)), nor which
lipids a ligand holds on to ([](#ana2-interactions)).

**The idea.** Picture each leaflet as a shag carpet, its backing the heads that face the water and its pile the
tails, and the bilayer as two carpets laid pile to pile. The thickness is the distance between the backings, the area
per lipid the room of each tuft, and the order how upright each bit of a strand stands on average: nearly upright at
the backing, floppy towards the tip. The pile is a fixed amount of wool, so the three move together: with more room
the strands kink and splay into a thinner, less ordered layer, and crowded they stand up straight into a thicker one,
until they stiffen into a gel.

Next to a protein the lipids must cover its hydrophobic belt, the apolar band of its surface inside the bilayer: they
stretch where the belt is thicker than the bilayer core and squeeze where it is thinner, and a few lipids away the
bilayer is itself again. The radial profile looks for that bump or dimple.

**The physics.** The head of a lipid is the mean position of its P atoms, and its leaflet the sign of the height of
the head above the midplane. The thickness in frame $t$:

$$
D_{\mathrm{PP}}(t) = \frac{1}{N_{\mathrm{up}}} \sum_{l \in \mathrm{up}} z_l(t)
- \frac{1}{N_{\mathrm{low}}} \sum_{l \in \mathrm{low}} z_l(t)
$$

- $z_l(t)$: the height along z of the head of lipid $l$ above the midplane, the mean height of the heavy atoms of all
  the lipids, with the periodic box
- $N_{\mathrm{up}}$, $N_{\mathrm{low}}$: the lipids with P of the upper and the lower leaflet in that frame

$D_{\mathrm{PP}}$ approaches $D_{\mathrm{HH}}$, the distance between the two peaks of the electron density that X-ray
scattering reads, and is about 10 Å larger than the hydrophobic thickness of the bilayer, $2 D_{\mathrm{C}}$, that
of the chains alone (Nagle and Tristram-Nagle 2000). The mismatch compares $2 D_{\mathrm{C}}$ with the hydrophobic
thickness of the protein, the one OPM gives and the review shows.

$$
A_{\mathrm{box}} = \frac{L_x L_y}{N_{\mathrm{leaf}}} , \quad
A_l = \operatorname{area} \left\{ \mathbf{x} : \left| \mathbf{x} - \mathbf{s}_l \right|
\le \min_{m} \left| \mathbf{x} - \mathbf{s}_m \right| \right\}
$$

- $L_x$, $L_y$: the sides of the box in the plane of the membrane, and $N_{\mathrm{leaf}}$ the lipids of the leaflet,
  sterols included
- $\mathbf{s}_l$: the head of lipid $l$ projected on the plane, and $\mathbf{s}_m$ every seed of its leaflet: the heads
  of its lipids and the CA of the protein between the midplane and 5 Å past the mean height of its P
- $A_l$: the Voronoi cell of lipid $l$, the part of the plane closer to its head than to any other seed, with the
  periodic box, counted on a grid of about 1 Å (coarser in a box wider than about 200 Å)

The two chains of a lipid fill a nearly fixed volume $V_{\mathrm{C}}$, so its area $A$ and $D_{\mathrm{C}}$ follow
$A \, D_{\mathrm{C}} \approx V_{\mathrm{C}}$. Scattering experiments derive the area this way, through a model: about
64 Å² for POPC at 30 °C, within 1 to 2 Å² (Kučerka et al. 2011).

$$
S_{\mathrm{CD}}(k) = \frac{1}{n \, M_k} \sum_{t=1}^{n} \sum_{b=1}^{M_k} \frac{3 \cos^2 \theta_b(t) - 1}{2}
$$

- $k$: one carbon of one tail of one lipid species, the carbonyl carbon being 1 (it has no H, so the profile starts at
  2)
- $M_k$: the C-H bonds of that carbon in all the lipids of the species, two per lipid for a $\mathrm{CH_2}$
- $\theta_b(t)$: the angle between C-H bond $b$ and the z axis of the box, the normal of the bilayer

A bond that points every way equally often gives 0, and a chain stretched along the normal, its C-H bonds at right
angles to it, $-0.5$: the order reads as $-S_{\mathrm{CD}}$, from 0 to 0.5. Deuterium NMR of a lipid deuterated at
carbon $k$ measures its size, not its sign (Seelig 1977). In an unoriented sample the two peaks of the spectrum are
split by:

$$
\Delta \nu_{\mathrm{Q}} = \frac{3}{4} \, \frac{e^2 q Q}{h} \, \left| S_{\mathrm{CD}} \right|
$$

- $\Delta \nu_{\mathrm{Q}}$: the quadrupolar splitting
- $e^2 q Q / h$: the quadrupolar coupling constant of an aliphatic C-D bond, about 170 kHz

A fluid bilayer gives about 0.2 over the first carbons and less towards the methyl end (Seelig 1977). The radial
profile, in rings around the axis of the protein:

$$
D_j(t) = \bar{z}_{j,\mathrm{up}}(t) - \bar{z}_{j,\mathrm{low}}(t) , \quad
N_j \approx \frac{\pi \left( r_{j+1}^2 - r_j^2 \right)}{A}
$$

- $\bar{z}_{j,\mathrm{up}}(t)$: the mean height of the P heads of the upper leaflet at a distance in the plane from the
  axis between $r_j$ and $r_{j+1} = r_j + w$, with $w$ the width of the rings, and the same for the lower one
- $N_j$: the heads of one leaflet in ring $j$ when it is all membrane: about 6 from 10 to 15 Å and 11 from 20 to 25 Å
  at 65 Å²

With a mismatch $D_j$ next to the protein differs from the outer rings (Mouritsen and Bloom 1984), and heads of both
leaflets that rise or sink together are a bend.

**In makep.** The files and the options are in [](#ana-membrane-practice).

- **The z axis of the box as the normal**, where the build puts it: nothing is fitted.
- **The P atoms as heads**, where the peaks of $D_{\mathrm{HH}}$ lie. A sterol, which has none, counts by its O for the
  leaflet and the area only.
- **Two areas.** The box one shares the whole box among the lipids, the protein included, so it fits only a pure
  bilayer. The Voronoi one gives the protein its share through its CA in each leaflet, a rough outline of its surface,
  and each species of a mixture its own area.
- **$S_{\mathrm{CD}}$ from the explicit hydrogens** of the all-atom lipids, each tail of each species apart, since
  they order differently.
- **The error of the mean by blocks** on the thickness, the areas and each ring ([](#errors-and-plateaus)). The order of
  each carbon has none: compare replicas.

**Assumptions and limits.**

- The area settles slowly, and the equilibrated part ([](#ana-equilibrated)) does not see it: it comes from the protein
  RMSD, the energy and the density, and the semi-isotropic box can keep its volume while it trades area for height.
  After an equilibration of about 7 ns ([](#dyn-eq-steps)), read the curve of the area: the validation of Lipid21
  equilibrates each pure bilayer for 100 ns (Dickson et al. 2022).
- A number belongs to the force field, the water and the protocol as much as to the lipid. Lipid21 was validated with
  TIP3P water, not OPC, the default, and with the Berendsen barostat that makep uses: a Monte Carlo barostat gives
  areas about 4 Å² lower (Dickson et al. 2022). Compare with an experiment on the same lipid at the temperature of the
  run, 300 K by default: DPPC, whose chains melt at about 41 °C (Koynova and Caffrey 1998), is a gel at 300 K, and a
  short run that starts fluid may stay fluid.
- A ring next to the protein holds a handful of heads, mostly the same ones over the run: a lipid diffuses at most
  about 1 Å² per ns (Filippov et al. 2003), some 9 Å in 20 ns, the width of one lipid. Its block error only says how
  those few lipids fluctuate: whether a thinning is the protein's, only the replicas say.
- The rings are centred on the CA of the whole protein, in the plane: a large soluble domain to one side moves them off
  the part in the bilayer, and around an elongated or tilted protein a ring mixes lipids that touch it with lipids
  farther away.
- The order is measured against the z axis of the box, not the local normal: the undulations of a large patch lower
  $-S_{\mathrm{CD}}$.
- A leaflet is the sign of a height against one flat midplane: a strongly bent bilayer, or a lipid pulled towards the
  centre by a protein, changes leaflet without a flip-flop.
- By default it takes one frame out of 10 of the chunks over the whole run, the start included. For a number to report,
  give it the equilibrated part with `--range` ([](#ana-equilibrated)).

**Cost.** cpptraj reads each analysed frame of the chunks whole, water included: the time grows with the frames and the
size of the system, and the Voronoi of each frame with the area of the box.

**References.**

- Nagle J. F., Tristram-Nagle S. Structure of lipid bilayers. Biochim. Biophys. Acta 2000, 1469, 159-195.
- Kučerka N., Nieh M.-P., Katsaras J. Fluid phase lipid areas and bilayer thicknesses of commonly used
  phosphatidylcholines as a function of temperature. Biochim. Biophys. Acta 2011, 1808, 2761-2771.
- Seelig J. Deuterium magnetic resonance: theory and application to lipid membranes. Q. Rev. Biophys. 1977, 10, 353-418.
- Mouritsen O. G., Bloom M. Mattress model of lipid-protein interactions in membranes. Biophys. J. 1984, 46, 141-153.
- Dickson C. J., Walker R. C., Gould I. R. Lipid21: complex lipid membrane simulations with AMBER. J. Chem. Theory
  Comput. 2022, 18, 1726-1736.
- Koynova R., Caffrey M. Phases and phase transitions of the phosphatidylcholines. Biochim. Biophys. Acta 1998, 1376,
  91-145.
- Filippov A., Orädd G., Lindblom G. The effect of cholesterol on the lateral diffusion of phospholipids in oriented
  bilayers. Biophys. J. 2003, 84, 3079-3086.

### In practice {#ana-membrane-practice}

**How it works.** The job reads the chunks of the production, not the full trajectory, because fulltraj fits the
protein and so tilts the membrane. It does not wait for fulltraj, and the strip mask and `--remove-membrane` of the
full trajectory do not affect it. cpptraj takes the lipids and the CA of the protein from the chunks, and numpy does
the rest:

- A lipid is a molecule made of membrane residues bonded to each other: in Lipid21 a tail, a head and a tail (PA, PC
  and OL make a POPC). The system needs at least 20 residues with known lipid names. The head of a lipid is the mean
  of its P atoms (its O in a sterol), and each lipid goes to a leaflet in every frame by the height of its head
  against the centre of the bilayer.
- Thickness: the mean height of the P heads of the upper leaflet minus that of the lower one (P-P distance).
- Area per lipid: that of the box (Lx·Ly over the lipids of the leaflet, which overestimates it with a protein) and
  the Voronoi area of each lipid in its leaflet (on a grid of about 1 Å in xy, with the periodic box, and the CA of
  the protein in that leaflet taking their share), for each lipid species.
- Order parameter: S_CD of each C-H bond against z, for each carbon of each tail of each species
  ([](#ana-membrane-theory)). The figures and the report show −S_CD.
- Radial profile around the protein: in each frame, the axis of the protein (the centre of its CA in xy) and rings
  of `--ring-width` Å (5 by default) around it, up to half the shorter side of the box. In each ring, the mean height
  of the P of each leaflet against the midplane of the bilayer and the P-P thickness. The ring "next to the protein"
  is the first one with P in both leaflets in at least half of the frames (the inner ones can be empty under the
  protein), and the "outer ring" the last one.

**Running it.**

```bash
makep submit-membrane -q cpu
makep submit-membrane -q cpu --range 50% --ring-width 10
```

By default it takes one frame out of 10 of the chunks, over the whole run. makep does not submit it if the topology
has no lipids. All the options: [](#ref-membrane).

**Outputs.** In `membrane_results/`: `thickness.dat`, `apl.dat` (the area of the box and the Voronoi area of each
species over time), `order.dat`, `radial.dat` and `summary.json`. In `plots_membrane/`: `membrane_thickness`,
`membrane_apl`, `membrane_order` and `membrane_radial`.

**In the report and in compare.** The report has a table with the lipids of each leaflet, the thickness, the areas
per lipid, the lipids that ended in the other leaflet, the side of the protein (the % of its CA above the midplane)
and the thickness next to the protein and in the outer ring, each ± its error of the mean, then the order of each
carbon and the curves. `makep compare` puts the thickness, the areas per lipid, the mean order of each tail and the
thickness around the protein of each replica side by side.

**Reading it.** Look at the curves of the area per lipid and of the order before you trust a mean, and with a protein
use the Voronoi area, not that of the box. In a small box the outer ring is close to the next image of the protein,
so it is not a free bilayer. Lipids that change leaflet in a few hundred ns are rare: if the report shows some, look
at where they are. What each number means and how far to trust it: [](#ana-membrane-theory).

## Salt bridges and H bonds of the protein {#ana-bridges}

Which salt bridges and hydrogen bonds hold the protein, how often each one is formed and, with `makep compare`, which
ones are gained and lost from one state to another (a mutant, a protonation state, with and without a ligand). You
do not have to say which ones to follow: all of them are counted.

### The physics and the method {#ana-bridges-theory}

**The question.** Which charged side chains of the protein pair up, which residues hold each other by H bonds, how
often, and which of these contacts are gained or lost from one state to another? It does not say what a contact adds
to the stability of the fold, which no analysis of makep computes, nor what a ligand holds on to, which the
interactions of each ligand give ([](#ana2-interactions)).

**The idea.** Take a census instead of following a few people. In every frame, list every pair of residues that hold
each other, by a salt bridge (a positive and a negative side chain in contact) or by an H bond, without saying in
advance which to watch. The share of the analysed frames in which a pair is on the list is its occupancy. Two states
read the same way can be compared pair by pair, and a change shows up also far from the mutation or the ligand that
caused it.

What a pair is worth depends on where it is. At the surface, two charges holding hands stand in a crowd of water
molecules that hold each of them almost as well: they let go and take hands again all the time, and the protein
hardly notices. In the core there is no crowd. Each charge paid to leave the water, and the pair is either a firm
hold that pays the cost back or a cost that the fold carries.

**The physics.** For two residues $a$ and $b$ in frame $t$ (for a salt bridge, $a$ the acid and $b$ the base), a
salt bridge and an H bond are

$$
s_{ab}(t) = \mathbf{1} \left[ \min_{i \in Q_a , \, j \in Q_b} r_{ij}(t) \le d_{\mathrm{sb}} \right]
$$

$$
h_{ab}(t) = \mathbf{1} \left[ \exists \, (D, A) : r_{DA}(t) \le 3.0 \ \text{Å} \ \text{and} \
\theta_{D\mathrm{H}A}(t) \ge 135^{\circ} \right]
$$

- $Q_a$, $Q_b$: the atoms that carry the charge of $a$ and of $b$ ([](#ana-bridges-practice))
- $r_{ij}(t)$: the distance between atoms $i$ and $j$, and $d_{\mathrm{sb}}$ the cutoff, 4.0 Å (`--cutoff`)
- $(D, A)$: a donor $D$ of one residue, with its hydrogen H, and an acceptor $A$ of the other, an O or an N with a
  lone pair
- $r_{DA}$: the donor-acceptor distance, and $\theta_{D\mathrm{H}A}$ the angle at the hydrogen
- $\mathbf{1}[\cdot]$: 1 when the condition holds, 0 otherwise

The occupancy $p$ of a pair is the mean of $s_{ab}$ or $h_{ab}$ over the $n$ analysed frames, in %, with its block
error, as in the physics of the interactions ([](#ana2-interactions-theory)). The salt bridge is the ion pair in
contact of Barlow and Thornton (1983): at 4 Å or less no water fits between the two groups. `makep compare` counts a
pair as gained or lost against the reference when

$$
\Delta = \bar{p}_G - \bar{p}_{\mathrm{ref}} , \quad |\Delta| \ge 30 \quad \text{and} \quad |\Delta| > h
$$

- $\bar{p}_G$, $\bar{p}_{\mathrm{ref}}$: the occupancy averaged over the replicas of the group $G$ and of the
  reference, in points of %, and 30 the default of `--min-change`
- $h$: the half width of the 95 % interval of $\Delta$. With two or more replicas in both groups, from Welch's $t$
  over the replicas, as the errors of the means explain for any difference ([](#errors-and-plateaus-theory)). With
  one replica in each, from the block errors of the two runs, $1.96 \sqrt{\delta p_G^2 + \delta p_{\mathrm{ref}}^2}$.
  With one replica in only one group, $t_{R-1} \sqrt{s^2 / R + \delta p^2}$, from the $R$ replicas of the other
  group, their spread $s$, and the block error $\delta p$ of the single run

What a salt bridge is worth is a balance, measured against the same pair with its charges switched off (Hendsch and
Tidor 1994):

$$
\Delta G_{\mathrm{sb}} = \Delta G_{\mathrm{desolv}} + \Delta G_{\mathrm{pair}} + \Delta G_{\mathrm{prot}}
$$

- $\Delta G_{\mathrm{desolv}}$: the solvation that the two charges lose by meeting, always a cost, small at the
  surface and large in the core
- $\Delta G_{\mathrm{pair}}$: their attraction, weakened by the water around them
- $\Delta G_{\mathrm{prot}}$: what they gain or lose with the other charges and dipoles of the protein

In the core the sum is a small difference of large terms. Computed with continuum electrostatics, 17 of the 21 salt
bridges that Hendsch and Tidor studied cost more than a pair of apolar side chains of the same shape, by about 3.5
kcal/mol on average. Against the unfolded protein instead, the Asp70-His31 pair of T4 lysozyme stabilizes the folded one
by about 3 to 5 kcal/mol, from the pKa of both residues measured by NMR in the two (Anderson et al. 1990). What a salt
bridge is worth depends on what it is compared with. No routine experiment measures an occupancy: a crystal structure
shows the pair in one conformation, and mutations or pKa values give its energy.

**In makep.** How the charged groups are found, the files and the options are in [](#ana-bridges-practice).

- **Every pair of residues, with no list to give.** A list chosen in advance would miss the bridges made or broken
  far from the change.
- **One row per pair of residues**, for the reason given in the physics of the interactions
  ([](#ana2-interactions-theory)).
- **The charges of the topology.** The groups come from its bonds, so the protonation that was built decides which
  residues are charged.
- **H bonds with the default criterion of cpptraj (Roe and Cheatham 2013), 3.0 Å and 135°.** It keeps the short,
  nearly linear H bonds.
- **Two occupancies for an H bond: all, and with a side chain.** The H bonds between backbones are the secondary
  structure ([](#ana-secstruct)), so the report and compare count a pair only in the frames where a side chain takes
  part.
- **The protein with itself, neighbours in the sequence and other chains included.** Only a residue with itself is
  left out: a Glu and a Lys four apart on a helix make a real salt bridge.

**Assumptions and limits.**

- A bridge gained or lost is a change of contact, not of stability. Force fields with fixed charges tend to make
  salt bridges too strong (Debiec et al. 2014, for the force fields and water models they tested), so the occupancy
  of an exposed one is more likely too high than too low and its loss may cost almost nothing, while the same change
  in a buried pair can weigh much more, in either direction.
- With one replica per state, the interval comes from the block errors of each run, which cannot see how another
  run would go: a bridge lost may be one that another replica keeps. Many pairs are compared, so a few cross 30
  points by chance, as the errors of the means explain ([](#errors-and-plateaus-theory)).
  A change that matters shows in every replica.
- A residue built in another protonation changes its bridges by definition: an Asp built as ASH has no salt bridges,
  while its H bonds with the same partner stay in the list of H bonds. Read the two lists together.
- Only ion pairs in contact count: a pair at 4 to 6 Å, or through a water, still attracts but is no salt bridge
  here.
- The H bond criterion is strict: a stable H bond that stretches past 3.0 Å at times reads below 100 %. Compare its
  occupancies between replicas and states, and with the strict H bonds per residue of a ligand
  ([](#ana2-interactions-outputs)), not with the H bonds of the interactions card, counted at 3.5 Å and 120°.
- By default it takes up to 5000 frames spread over the whole run, the start included. For a number to report, give
  it the equilibrated part with `--range` ([](#ana-equilibrated)).

**Cost.** For 4DST, cpptraj finds the H bonds of 5000 frames in a few seconds outside the cluster, and the salt
bridges take less. The time grows with the frames and the size of the protein.

**References.**

- Barlow D. J., Thornton J. M. Ion-pairs in proteins. J. Mol. Biol. 1983, 168, 867-885.
- Hendsch Z. S., Tidor B. Do salt bridges stabilize proteins? A continuum electrostatic analysis. Protein Sci. 1994,
  3, 211-226.
- Anderson D. E., Becktel W. J., Dahlquist F. W. pH-induced denaturation of proteins: a single salt bridge
  contributes 3-5 kcal/mol to the free energy of folding of T4 lysozyme. Biochemistry 1990, 29, 2403-2408.
- Roe D. R., Cheatham T. E. PTRAJ and CPPTRAJ: software for processing and analysis of molecular dynamics trajectory
  data. J. Chem. Theory Comput. 2013, 9, 3084-3095.
- Debiec K. T., Gronenborn A. M., Chong L. T. Evaluating the strength of salt bridges: a comparison of current
  biomolecular force fields. J. Phys. Chem. B 2014, 118, 6561-6569.

### In practice {#ana-bridges-practice}

**How it works.** One pass over the full trajectory:

- Salt bridges. The charged groups of the protein come from the bonds of the topology, not from residue names:
  carboxylate (Asp, Glu, the C terminus), phosphate (a phosphorylated residue), sulfate, thiolate (CYM) and
  phenolate (TYM) are acids, and ammonium (Lys, the N terminus), guanidinium (Arg) and imidazolium (HIP) are bases. A
  protonated acid (ASH, GLH) or a neutral Lys (LYN) has no charge. Two residues form a salt bridge in a frame when a
  charged atom of the acid is within `--cutoff` (4.0 Å, Barlow and Thornton 1983) of one of the base.
- H bonds. cpptraj `hbond` of the protein with itself, with the criterion of cpptraj (donor-acceptor distance up to
  3.0 Å and donor-H-acceptor angle of at least 135°), and only the N with a lone pair as acceptors (not the N of the
  backbone, Lys or Arg). They are grouped by pair of residues: a pair is H bonded in a frame if any of its atoms are.
  Each pair has a class (bb-bb, backbone with backbone, which is the secondary structure, bb-sc or sc-sc) and two
  occupancies: that of all its H bonds and that of the frames with a side-chain atom in the bond.

The occupancy is the % of frames, with its error by blocks.

**Running it.**

```bash
makep submit-bridges -q cpu
makep submit-bridges -q cpu --range 34.1ns- --cutoff 3.5
```

By default it takes the whole run with at most 5000 frames (the smallest stride that keeps them, unless you give
`--stride`), and the report shows the salt bridges above 10 % (`--min-occupancy`). All the options:
[](#ref-bridges).

**Outputs.** In `bridges_results/`: `saltbridges.dat` (every salt bridge, with its acid, base and occupancy),
`hbonds.dat` (every H bonded pair, with its class and its two occupancies) and `summary.json` (the pairs above 1 %,
with the numbers of the PDB and their errors). In `plots_bridges/`: `saltbridges`, the salt bridges above
`--min-occupancy` (up to 25).

**In the report and in compare.** The report lists the salt bridges above `--min-occupancy` (up to 25) and, folded,
the H bonds with a side chain above 50 % of the frames, with their atoms. `makep compare` is where this analysis pays
off: with states, it lists the bridges gained and lost in each state against the reference state (the pairs matched
by their PDB numbers), with their intervals, and without states the main ones of each replica (above 50 % in some
replica). Salt bridges are only compared between replicas analysed with the same `--cutoff`.

**Reading it.** A pair that goes from 80 % to 20 % between two single replicas is not a result until the other
replicas agree: what a bridge gained or lost says, and what it does not, is in the physics of this analysis
([](#ana-bridges-theory)). A salt bridge whose groups also make an H bond is in both lists, so it can be gained or
lost twice in compare. The backbone-backbone H bonds are in `hbonds.dat`, but the report and compare leave them out:
they are the secondary structure ([](#ana-secstruct)).

## MM-GBSA binding energies {#ana-mmgbsa}

An estimate of the binding free energy of each ligand, of the terms that drive it, and of the residues that
contribute most, to compare ligands, states or mutants of the same system.

### The physics and the method {#ana-mmgbsa-theory}

**The question.** Does a ligand bind more or less strongly than another one in the same site, or in another state or
mutant of the protein, and which terms and residues make the difference? Whether the ligand keeps its pose is in the
ligand card ([](#ana2-ligand)), and which contacts it makes, in [](#ana2-interactions).

**The idea.** Take one snapshot of the complex and pull the ligand straight out, without letting any atom move. The
contacts break, and water flows back onto the two bare surfaces: here a continuous medium that screens charges, plus a
small cost for each Å² it wets. The binding energy is what pulling apart costs, with the opposite sign, averaged over a
few hundred snapshots. Polar contacts gain little in the end: a salt bridge is worth much in vacuum, but its two
charges had water around them before binding, and losing that water takes back most of the gain. Left out are freedom
and relaxation: a free ligand tumbles and flexes, and the partners relax once apart. So the number is much more
negative than the real binding, by amounts that are alike for alike ligands in one site: it ranks, it does not
measure.

**The physics.** Along a thermodynamic cycle, binding in water is binding in vacuum plus the solvation of the complex
minus that of the two partners (Kollman et al. 2000). MMPBSA.py (Miller et al. 2012) estimates each part from the
frames of the complex:

$$
\Delta G_{\mathrm{bind}} \approx \frac{1}{n} \sum_{t=1}^{n} \left[ G_{\mathrm{cx}}(t) - G_{\mathrm{rec}}(t) -
G_{\mathrm{lig}}(t) \right] , \quad G = E_{\mathrm{MM}} + G_{\mathrm{pol}} + G_{\mathrm{np}}
$$

- $n$: the analysed frames
- $G_{\mathrm{cx}}(t)$, $G_{\mathrm{rec}}(t)$, $G_{\mathrm{lig}}(t)$: the complex, the receptor and the ligand, all
  three cut from frame $t$
- $E_{\mathrm{MM}}$: the energy of the force field in vacuum, without cutoff
- $G_{\mathrm{pol}}$, $G_{\mathrm{np}}$: the polar and nonpolar solvation free energies of the implicit solvent

The entropy of the water is inside $G_{\mathrm{pol}}$ and $G_{\mathrm{np}}$, but not the $-T \Delta S$ of the
motion that the ligand and the protein lose on binding, which opposes binding. As the three share the coordinates, the
bonded terms cancel, leaving the interaction between the ligand and the receptor, VDWAALS and EEL in the report:

$$
\Delta E_{\mathrm{vdW}} = \sum_{i \in \mathrm{lig}} \sum_{j \in \mathrm{rec}} \left( \frac{A_{ij}}{r_{ij}^{12}} -
\frac{B_{ij}}{r_{ij}^{6}} \right) , \quad
\Delta E_{\mathrm{ele}} = \sum_{i \in \mathrm{lig}} \sum_{j \in \mathrm{rec}} \frac{332 \, q_i q_j}{r_{ij}}
$$

- $r_{ij}$: the distance between atom $i$ of the ligand and atom $j$ of the receptor
- $A_{ij}$, $B_{ij}$, $q_i$: the Lennard-Jones coefficients and the charges of the force field, with $q$ in e, $r$ in
  Å and the energies in kcal/mol

The polar part comes from the generalized Born model (Still et al. 1990):

$$
G_{\mathrm{pol}} = -\frac{332}{2} \sum_{i} \sum_{j} \left( \frac{1}{\epsilon_{\mathrm{in}}} -
\frac{e^{-0.73 \kappa f_{ij}}}{\epsilon_{\mathrm{w}}} \right) \frac{q_i q_j}{f_{ij}}
$$

$$
f_{ij} = \sqrt{r_{ij}^2 + \alpha_i \alpha_j \exp\left( -\frac{r_{ij}^2}{4 \alpha_i \alpha_j} \right)}
$$

- $i$, $j$: every pair of atoms of the molecule, $i = j$ included
- $\alpha_i$: the effective Born radius of atom $i$, which each GB model gets in its own way: HCT (igb 1, Hawkins et
  al. 1995), OBC (igb 2 and 5, Onufriev et al. 2004) and GBn2 (igb 8, Nguyen et al. 2013)
- $\epsilon_{\mathrm{in}}$ = 1 and $\epsilon_{\mathrm{w}}$ = 80: the dielectric constants of the solute and of water
  (78.3 without the decomposition, a negligible change)
- $\kappa$: the Debye-Hückel screening of the salt, with $1/\kappa \approx 8$ Å at 0.15 M (the default, about the
  salt of a cell), which Amber scales by 0.73 (Srinivasan et al. 1999), so that the charges are screened over about
  11 Å

For $i = j$ the term is the Born energy of an ion of radius $\alpha_i$, larger the deeper atom $i$ sits. Binding buries
the interface, and EGB, the change of solvation that this brings, usually has the sign opposite to EEL and cancels
much of it. The nonpolar part, ESURF, comes from the surface:

$$
\Delta G_{\mathrm{np}} = \gamma \left( A_{\mathrm{cx}} - A_{\mathrm{rec}} - A_{\mathrm{lig}} \right)
$$

- $A$: the solvent accessible surface by LCPO, with a probe of 1.4 Å, as in the SASA ([](#ana-sasa-theory))
- $\gamma$ = 0.0072 kcal/(mol Å²): the surface tension of MMPBSA.py, with no constant term

$\Delta G_{\mathrm{np}}$ is $-2\gamma$ times the interface of the SASA analysis: −1.4 kcal/mol for 100 Å² of interface,
or 200 Å² of surface hidden in all. The ΔG is VDWAALS + EEL + EGB + ESURF. A measured Kd or Ki, not an IC50, gives
$\Delta G^{\circ} = R T \ln K_d$ ($K_d$ in M), 1.36 kcal/mol per factor of 10 at 298 K, as in the ChEMBL column.

The decomposition per residue gives each residue half of each of its pair terms, and its own Born terms and surface. A
charged residue far from a charged ligand shows a large EEL and an EGB that almost cancels it. Its sum over every
residue, the ligand included, is the ΔG but for the nonpolar term, which Amber computes there in another way.

**In makep.** The files and the options are in [](#ana-mmgbsa-practice).

- **One trajectory**, with far less noise than a run of each partner.
- **The receptor is everything else**, cofactors and metal ions included: they are part of the site.
- **OBC2 (igb 5) by default**, widely used for MM-GBSA, each model with the radii it was fitted with.
- **$\epsilon_{\mathrm{in}}$ = 1 and the LCPO surface of MMPBSA.py**: the dielectric for which the charges of the
  force field are made, and the surface of [](#ana-sasa).
- **No entropy of the solute**: normal modes cost far more than the energies and are often noisier than the
  differences between similar ligands (Genheden and Ryde 2015).
- **200 frames spread evenly over the range**, less correlated than consecutive ones.
- **The decomposition per residue (idecomp 1)**, to show where the binding comes from.

**Assumptions and limits.**

- It ranks, and how well depends on the system: the correlation with measured affinities goes from none to good from
  one protein to another, and the differences come out several times larger than the measured ones (Hou et al. 2011,
  Genheden and Ryde 2015). Its errors cancel best between ligands of one charge and binding mode in one site, or
  between states and mutants of one complex, with the same model and salt. Even there, a difference of 1 or 2
  kcal/mol decides nothing, whatever its error of the mean. Check the order against the ChEMBL column of the report
  and, for a series, the Spearman ρ of `makep compare`, itself poorly known with fewer than about eight ligands.
- The electrostatics is a small difference of two large numbers, sensitive to the charges, the radii, the model and
  $\epsilon_{\mathrm{in}}$ (Hou et al. 2011). On four frames of a short test run of 4DST, the four models give 9LI
  from −15.5 to −18.8 kcal/mol, all of the spread in EGB.
- A ligand bound to a metal ion is the hardest case: EEL and EGB of hundreds of kcal/mol that should cancel, with Born
  radii not fitted for ions and no polarization. Compare it only with ligands bound in the same way to the same metal.
- A water that bridges the ligand and the protein becomes continuum, and so do the lipids of a membrane
  ([](#ana-mmgbsa-practice)). The protonation is that of the dynamics ([](#ana2-protonation)).
- The block error of the ΔG is the noise of this run: the spread between replicas with the same model and salt is the
  honest error ([](#errors-and-plateaus)).
- The value of a residue is not the ΔΔG of mutating it, which also changes the structure.
- By default it takes 200 frames spread over the last 50 % of the run, which is not always the equilibrated part. For
  a number to report, give it the equilibrated part with `--range` ([](#ana-equilibrated)).

**Cost.** Three energies per frame, with GB over every pair of atoms: linear in the frames and about quadratic in the
atoms without the water. For 4DST (2904 atoms without the water), about 1 s per frame on one CPU and 11 s with the
decomposition.

**References.**

- Kollman P. A. et al. Calculating structures and free energies of complex molecules: combining molecular mechanics
  and continuum models. Acc. Chem. Res. 2000, 33, 889-897.
- Miller B. R., McGee T. D., Swails J. M., Homeyer N., Gohlke H., Roitberg A. E. MMPBSA.py: an efficient program for
  end-state free energy calculations. J. Chem. Theory Comput. 2012, 8, 3314-3321.
- Still W. C., Tempczyk A., Hawley R. C., Hendrickson T. Semianalytical treatment of solvation for molecular mechanics
  and dynamics. J. Am. Chem. Soc. 1990, 112, 6127-6129.
- Srinivasan J., Trevathan M. W., Beroza P., Case D. A. Application of a pairwise generalized Born model to proteins
  and nucleic acids: inclusion of salt effects. Theor. Chem. Acc. 1999, 101, 426-434.
- Hawkins G. D., Cramer C. J., Truhlar D. G. Pairwise solute descreening of solute charges from a dielectric medium.
  Chem. Phys. Lett. 1995, 246, 122-129.
- Onufriev A., Bashford D., Case D. A. Exploring protein native states and large-scale conformational changes with a
  modified generalized Born model. Proteins 2004, 55, 383-394.
- Nguyen H., Roe D. R., Simmerling C. Improved generalized Born solvent model parameters for protein simulations. J.
  Chem. Theory Comput. 2013, 9, 2020-2034.
- Genheden S., Ryde U. The MM/PBSA and MM/GBSA methods to estimate ligand-binding affinities. Expert Opin. Drug
  Discov. 2015, 10, 449-461.
- Hou T., Wang J., Li Y., Wang W. Assessing the performance of the MM/PBSA and MM/GBSA methods. 1. The accuracy of
  binding free energy calculations based on molecular dynamics simulations. J. Chem. Inf. Model. 2011, 51, 69-82.

### In practice {#ana-mmgbsa-practice}

**How it works.** MMPBSA.py of AmberTools (Miller et al. 2012), with one trajectory: the complex, the receptor and
the ligand come from the same frames of the full trajectory. A ligand is every residue that is not protein, solvent,
ion or lipid, and its receptor is all the rest: the protein, the other ligands and cofactors, and the metal ions. For
each ligand:

1. `ante-MMPBSA.py` writes the topologies of the complex, the receptor and the ligand without solvent, ions and
   lipids, with the radii of the GB model (mbondi2 for igb 5 and 2, mbondi3 for igb 8, mbondi for igb 1).
2. MMPBSA.py computes the energies with the generalized Born model on `--frames` frames (200) spread evenly over the
   range (by default the last 50 %, `--percent 50`), with 0.15 M of salt and the decomposition per residue. There is
   no entropy term for the solute.
3. The error of the mean ΔG comes from block averaging of the ΔG of each frame, with the difference between the two
   halves to show a drift ([](#errors-and-plateaus)).

When the system has more than one ligand, makep submits one job per ligand, which run in parallel. `--ligand`
chooses: `--ligand FAD`, `--ligand "FAD,NAD"`, or `NAD#2` for the second copy of NAD. Each job runs MMPBSA.py.MPI on
its CPUs (8 by default), or MMPBSA.py in serial if MPI does not start. `--igb` chooses the GB model: 5 (OBC2, the
default), 8 (GBn2), 2 (OBC1) or 1 (HCT). `--saltcon` is the salt in M, and `--no-decomp` skips the decomposition,
which is faster.

**Running it.**

```bash
makep submit-mmgbsa -q cpu
makep submit-mmgbsa -q cpu --frames 500 --range 34.1ns-
makep submit-mmgbsa -q cpu --ligand 9LI --igb 8
```

All the options: [](#ref-mmgbsa).

**Outputs.** One folder per ligand, named by its residue and its number in the topology, such as
`mmgbsa_results/9LI181/`: `FINAL_RESULTS_MMPBSA.dat` (the table of MMPBSA.py), `FINAL_DECOMP_MMPBSA.dat`,
`frames.csv` (the ΔG of each frame), `mmgbsa.in`, `mmgbsa.log`, the three topologies, `summary.json` and
`makep_meta.json`. Running one ligand again replaces only its folder.

**In the report and in compare.** The report has a table with the ΔG of each ligand (± the standard deviation
between frames), its error of the mean, the number of independent frames, its terms (VDWAALS, EEL, EGB, ESURF) and the
affinity measured in ChEMBL, if the review found one. For each ligand it plots the ΔG of each frame with its
cumulative mean and the residues that contribute most, and warns when the error reaches no plateau or the two halves
disagree. `makep compare` gives the ΔG of each replica, the mean of each state with its standard error and 95 %
interval, the key residues across replicas and the order of the ligands against ChEMBL. It only averages replicas
computed with the same GB model and salt, and warns when they used another range or number of frames.

**Reading it.**

- Compare ligands in one site, or states and mutants of one system, with the same GB model and salt, not the value
  itself ([](#ana-mmgbsa-theory)).
- The ± of the terms is how much they fluctuate between frames, not how well the mean is known: that is the error of
  the mean. If it reaches no plateau, or the two halves disagree, the ΔG is still drifting and its error is a lower
  bound: more dynamics is needed, not more frames of the same run.
- EEL and EGB largely cancel each other: their sum is the net electrostatic contribution.
- The decomposition shows where the ligand interacts. Summed over every residue, the ligand included, it gives
  back the ΔG except for the nonpolar term, which Amber computes in another way there ([](#ana-mmgbsa-theory)).

> **Note.** With a membrane, the lipids are removed with the solvent, so the implicit solvent is water also where the
> ligand faces the lipid tails (the report and compare say so). With the 12-6-4 model of the metals, MM-GBSA uses the
> 12-6 model (the log says so). If MMPBSA.py finds that the topologies of the complex, receptor and ligand do not add
> up ("INCONSISTENCIES EXIST WITHIN INTERNAL POTENTIAL TERMS": a ligand bonded to the receptor, or a molecule that is
> not contiguous in the topology), the ΔG of that ligand is not saved and the job ends with an error. `makep status` and
> the log say why, and the output of MMPBSA.py is in `mmgbsa_results.failed_<jobid>/<ligand>/`. A result of before for
> that ligand stays, and it is the one that the report shows. `makep system verify` tells which molecule is not
> contiguous.
