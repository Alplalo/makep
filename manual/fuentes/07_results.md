# Status, reports and comparisons {#results}

Four commands tell you where a project stands and what its results say. `makep status` prints, in the terminal,
what has run, what is running, what failed and what to do next. `makep report` writes one HTML file with everything
that is known of a replica or of a project. `makep compare` puts replicas, states or projects side by side, and
`makep landscape` builds one conformational landscape for all of them. A fifth, `makep cancel`, stops the jobs of a
folder.

```bash
$ makep status                 # where this simulation or project stands, and the next command
$ makep report                 # report_<name>.html: one file, to open in a browser or send by email
$ makep compare                # comparison_<...>.html: the replicas of this project side by side
$ makep landscape -q cpu       # one PCA and one clustering for all the replicas and states
$ makep cancel                 # the jobs of this folder and below (--yes cancels them)
```

None of them needs Amber: they run on the login node and read the files that the jobs leave, so you can run them as
often as you like.

## makep status {#res-status}

`makep status` works from any folder of a project ([](#from-any-folder)). In the folder of the project, in
`01_build/` or in `02_min/`, it describes the whole project. In a replica (`rN` or `rN/prod`) it describes that
simulation. In `rN/eq` it shows only the equilibration. In a folder that only has a PDB, it says how to start a
project from it.

### In a project {#res-status-project}

For each state of the project (or the system, without states): the build, the minimization and one line per
replica, as `makep replicas` shows them ([](#dyn-replicas-status)).

```text
PROJECT
  Build:        built (01_build/4dst.parm7)
  Minimization: done (02_min/4dst_min2.rst)
  r1:           eq done · prod 200/200 blocks
  r2:           eq done · prod 200/200 blocks
  r3:           eq done · prod 154/200 blocks · stopped (cd r3/prod && makep status)

Each replica: cd rN/prod && makep status
From here, in every replica: makep pipeline -q <queue> --jobs rmsd sasa (or --outdated), makep submit-<job>, ...
Compare the replicas: makep compare   ·   all in one HTML: makep report
One conformational landscape for all the replicas and states: makep landscape -q <queue>
```

The build line says whether something changed in system.conf since the build, whether the protonation on the built
model disagrees with the states that were built, and whether a ligand has a stereocentre in the other
configuration than in its CCD. The minimization line says whether its structure check failed and whether it stopped
before converging ([](#dyn-min-check)). Above everything, a `Source:` line repeats what the review found about the
PDB entry that changes how the results are read (an engineered mutation that is simulated, a biological assembly that
is not the one built). A `Cut:` line appears if a replica of a system with a membrane runs with the cutoff of water.

If the last build failed, the build line says so and the next one gives the reason:

```text
PROJECT
  Build:        not built: the last build ended FAILED (job 812390)
                01_build/system_build_812390.out: <the error line of that file>
```

When the build never started because the parameters of a ligand failed, it names that job and its output instead. With
states, each one says its own.

### In a simulation {#res-status-simulation}

In `rN/prod` (or in any folder with a simulation), status prints four blocks.

```text
SYSTEM
  Top:          4dst.parm7   (stripped: FTraj.4dst.parm7)
  Reference:    4dst_min2.rst   (201 rst in total)
  Chunks:       200 (4dst_md1.x ... 4dst_md200.x), 200000 frames, 1000 ns
  Full traj:    4dst_mdfull.nc (200000 frames, 1000 ns, all chunks)

PRODUCTION
  Blocks:       200/200 done (1000/1000 ns)
  Chain:        7 COMPLETED   (jobs 812400..812406)

ANALYSES
  fulltraj           results     1000 ns                last job 813001: COMPLETED (01:12:30)
  rmsd               results     0–1000 ns              last job 813002: COMPLETED (00:21:44)
  sasa               results     earlier full trajectory: 0–600 ns last job 790112: COMPLETED (02:10:05)
  cluster            -
```

- **SYSTEM**: the topology, the reference structure the analyses fit to (the minimized structure of the replica),
  the chunks of the production with their frames and time, and the full trajectory ([](#trajectories)). A full
  trajectory that does not cover all the chunks, or whose chunks changed since it was made, says so in yellow.
- **EQUILIBRATION**, while there is no production block, or when the check of the equilibration found something
  ([](#dyn-eq-check)): the job, the step it is in and its percentage, or the error.
- **PRODUCTION**: the blocks done, the block that is running with its speed and the estimated end, and the chain of
  jobs ([](#dyn-prod-status)). When the chain has stopped, the error line of the job and the command that continues
  it.
- **ANALYSES**: one line per analysis: whether there are results, on what part of the run they were made, and the
  state of its last job. A failed job adds its error line or, after a timeout or running out of memory, a hint: more
  `--time` (fewer frames or more CPUs if it already had the limit of the partition), more `--mem` (twice what it had).
  If the job left something, the next line names the folder: `its partial results: ligand_results.failed_813002`. The
  results of before are still in their place, so an analysis can have results and a failed last job.

Below the analyses, the equilibrated part of the production that the rmsd job estimated (Chodera 2016), with the
range it proposes for the analyses ([](#errors-and-plateaus)):

```text
  Equilibrated part (Chodera 2016, estimated by rmsd, the RMSD on frames 1-200000 and the potential energy and
  the density on the whole production): the protein RMSD from 34.05 ns (412 independent samples), ...
  For the analyses of the equilibrated part: range = 34.1ns- in makep.conf, or --range 34.1ns- in
  makep submit-<job> (a proposal, nothing changes by itself)
```

It is only a proposal: no analysis changes its range by itself. If the last series settles only after half of the
run, status says so and proposes nothing: the run keeps changing, and a longer run or more replicas may be needed.

### The Next: line {#res-next}

In a project, status ends with `Next:` and the command that comes next for each state, or what to fix first:

```text
Next: makep replicas -n 3 -q <queue> (they wait for the minimization if it is still running)
```

It follows the workflow: review, build, minimization, replicas. A build that failed comes first, with the output to read
(`look at 01_build/system_build_812390.out (why it failed) and fix it, then makep system build -q <queue>`). With
states, if one of them has no build, the minimization and the replicas are proposed for the others, with their
`--state`. A build that no longer matches system.conf comes before anything else (`makep system build --overwrite`), a
minimization whose check failed says whether to minimize further, to pack the membrane again or to look at the build,
and a failed minimization says how to submit it again. When all that comes next is already in the queue (the build and
the minimization, before the replicas can be submitted), it says so: `Next: nothing to do until the build and the
minimization in the queue finish, then makep status again`.
Once the replicas exist, status lists the commands that work on all of them instead (the analyses, `prod --more`,
compare, report, landscape). In a simulation, the same advice comes inside its block: the production says how to
continue a stopped chain, and the analyses how to redo what is outdated.

### Outdated analyses {#res-outdated}

An analysis is outdated when it no longer describes the run as it is now ([](#outdated)). Status marks it in yellow
in the analyses block, with the reason:

- "earlier full trajectory": the production went on and `fulltraj` made a new full trajectory after the analysis,
- "partial full trajectory": the analysis was made on a full trajectory that lacks some chunks,
- "its time axis is wrong": it used another time per frame than the run has,
- "with an earlier method": makep changed how that analysis computes something,
- other measures than those of `measures.txt`, other interaction thresholds than those of makep.conf, and so on.

With several reasons, status gives the first one, and also what changed in the method if that is one of them.

Then one line collects them:

```text
  Outdated: sasa -> makep pipeline -q <queue> --outdated (same parameters, --dry-run to see what it would submit)
```

`makep pipeline -q cpu --outdated` submits the full trajectory again if it is needed and then every outdated
analysis with the parameters it was made with. From the folder of the project it does it in every replica. An
analysis that is already being redone shows "being redone", and status lists the jobs of the folder that are in the
queue.

## makep report {#res-report}

`makep report` writes one HTML file. Everything is inside it, the figures, the data of the interactive plots and the
3D viewer: it opens without a network connection, on any computer, and can be sent by email.

- In a replica (`rN` or `rN/prod`): `report_<name>.html` in `rN/prod`, where `<name>` is the name of the system
  followed by the folders that tell the replica apart: `report_4dst_kras_r1.html` for r1 of a project in the folder
  `kras`, `report_4dst_N1H_r1.html` for r1 of the state N1H. From `rN/eq`, the report of the equilibration, with
  `_eq` at the end of its name.
- In the folder of the project (or `01_build/`, `02_min/`, or the folder of a state): `report_<project>.html` in the
  folder of the project. It also writes the report of every replica again, and carries them inside: this one file is
  enough to take the whole project to another computer.
- `name = WT_R1` in `[report]` of makep.conf gives the name (`report_WT_R1.html`).

Each section of the report is a chapter, and one chapter is shown at a time. The index on the left (a selector on a
phone) chooses it, the back button of the browser goes to the chapter before, and printing prints all of them in
order.

### The report of a replica {#res-report-replica}

It opens on the Overview. The other chapters are grouped, and only those with results appear:

| Group | Chapters |
| --- | --- |
| Structure and motion | RMSD / RMSF, Secondary structure, Clustering, PCA |
| Ligand and binding | Ligand cards, Interactions, MM-GBSA, SASA, Pockets |
| Residues and sites | Water, Distances, angles and dihedrals, Protein bridges, Metal sites, Protonation,
  Membrane |
| Run record | Simulation setup, Dynamics, System, Jobs |

Each analysis chapter puts the result first (the RMSF per residue, the table of ΔG, the pockets) and then how to
read it. Its first line says what it was made on: the full trajectory, the range and frames, the job, the date and
the version of cpptraj. An outdated analysis adds ⚠ with the reason ([](#res-outdated)). The chapters of each
analysis are described in [](#analyses). The run record holds the rest: Dynamics plots the temperature, pressure,
density and energies of the equilibration and the production from the Amber outputs, System lists the files (as the
SYSTEM block of status), and Jobs the last job of each analysis with its state.

The line plots are interactive: the mouse over a curve gives its values, and a click on a name of the legend leaves
that series alone (another click brings back the rest). The figures of the jobs are thumbnails: a click opens them
full size.

### The Overview {#res-overview}

The Overview says, in sentences, what the other chapters say, with their own files and criteria:

- **Since when the run is equilibrated**, series by series (Chodera 2016, from the rmsd job). If the last series
  settles only after half of the run, "What changed and when" gives the mean before and after that time of the
  protein RMSD, the helix content, the radius of gyration and the pose of each ligand.
- **Each ligand** (three at most): its time in the site and its exits, the median of its pose in each quarter of the
  run, the atom that moves most, its native contacts and, from its interaction card, its most frequent interactions
  and those of the starting structure that are lost.

Below, one card per analysis with its main number, what it is, one line and a small plot of the series (with a
dashed line at the time of the change, if there is one). A click on a card opens its chapter. Some cards carry a
state: a coloured left border and a word, with the reason when the mouse is over the card.

| Card | Green | Amber | Red |
| --- | --- | --- | --- |
| RMSD | "steady": settles in the first half (Chodera), and the means of the two halves differ by less than 0.3 Å |
  "drifting" | |
| Ligand | "bound": in its site in at least 95 % of the frames, no exits, pose within 2 Å in at least 80 % | "moves", or
  "still moving" if the median pose of the last quarter is more than 0.5 Å above that of the third | "leaves": in its
  site in less than 50 % of the frames |
| Interactions | "anchored": one interaction present in at least 90 % of each quarter | "one is lost": an interaction in
  at least 50 % of the first quarter and less than 10 % of the last | |
| Secondary structure | "as at the start": helix within 5 points of the starting structure, radius of gyration of the
  two halves within 2 % | "changed" | |

An interaction card with nothing anchored and nothing lost has no colour, and neither have the cards of MM-GBSA, the
pockets, the water and the membrane: there is no reference to judge them against yet.

"Before you use these numbers" collects the warnings of the whole report: how many values carry a "(no plateau)"
mark and in which chapters ([](#res-errors)), that averages over the whole run mix the part before and after a
change, and which chapters have warnings. Below it, the Amber residue names that appear in the report (HIE, ASH,
CYX...) with what they are. "Copy summary" copies the sentences and one line per card as plain text, for an email or a
slide (the state of a card goes in square brackets).

### Errors and plateau marks {#res-errors}

Most means in the report come with the error of the mean from block averaging: the frames are grouped in longer and
longer blocks until the error of the block means stops growing (a plateau). That error accounts for the correlation
between frames, which makes it larger than the standard deviation divided by the square root of the number of frames
([](#errors-and-plateaus)).

- `38.83 ± 0.05 Å`: the mean and its error.
- `38.83 ± 0.05 Å (no plateau)`: the blocks that fit in the run never reached the plateau. The ± is a lower bound:
  the series is correlated over longer times than the run can show. A longer run, or more replicas, would tell.
- `38.5 % (1 frame)`: a single value, with no error.
- A series that does not change at all (a ligand that never leaves, an H bond at 100 %) has no ± (or ± 0) and no
  mark: there is no fluctuation to estimate an error from, which does not make it certain.

In `makep compare`, the same lower bound is marked with `*` after the value and a note under the table.

### 3D viewers and PyMOL {#res-3d}

The interaction card of each ligand, the pockets and the water have a 3D viewer (3Dmol.js,
inside the HTML). Each viewer has buttons to go back to the view it opened with, to save what you see as a PNG and to
see it full screen. The interaction card and the water chapter have a "PyMOL script" button that downloads a script
with what the viewer shows, the structure included: `pymol <file>.pml` opens it with no other file. The pockets
name their own `.pml` in their results folder (`pockets_results/pockets.pml`). Without WebGL in the browser, each viewer says so and names the file to open in PyMOL instead.

### Simulation setup and Copy methods {#res-setup}

The Simulation setup chapter says what was simulated and how. From the build: the force field, the water model, the
box and its buffer (or the membrane, its lipids and its box), the atoms, the waters, the salt, the net charge, the
ligands and whether the topology has hydrogen mass repartitioning. From the `mdin` of the production: the ensemble
and temperature, the time step and SHAKE, the thermostat, the barostat, PME and the cutoff, how often a frame is
saved, the length of a block and the program. Below, the methods draft of the project, with a "Copy methods" button.

### methods.txt {#res-methods}

makep writes the methods section of your paper as a draft, in plain ASCII text, with its citations
([](#references)):

- `makep system build` writes `01_build/methods.txt` (`01_build/<state>/methods.txt` for each state): the
  preparation of the system.
- `makep report` in the folder of the project writes `methods.txt` there (`methods_<state>.txt` for each state): the
  preparation, then the protocol of the minimization, the equilibration and the production, read from their input
  files, and the analyses, with the version of cpptraj they ran with.

It says what was done, not why: read it and adapt it. If you edit `methods.txt`, makep does not overwrite it: the
next draft goes to `methods_new.txt`, and makep says so. Delete your `methods.txt` (or replace it with the new one) to
let makep update it again.

### The report of a project {#res-report-project}

The report of the project is a front page for all its replicas:

- **Replicas**: one row per replica with its state (as `makep replicas` shows it), the time simulated and the
  analyses done, with ⚠ on those that are outdated. The name of each replica opens its own report in a new tab. That
  report is written again with this one and is inside this file, so it opens on any computer, without the folders of
  the replicas. Keep the tab of the project open while you read the others. A browser from before 2023 looks for the
  file in the folder of the replica instead.
- **Preparation and minimization**: what the review found about the PDB entry, a table with each state (force field,
  water, box, atoms, waters, salt pairs, charge, HMR, ligands, what changed from the PDB, when it was built and
  whether it is minimized) and the methods draft with "Copy methods".
- **The comparison of the replicas** of each state, chapter by chapter, as `makep compare` makes it
  ([](#res-compare)).

## makep compare {#res-compare}

`makep compare` writes one HTML file that puts replicas side by side: their curves on one plot, their numbers in one
table, and a mean row with how much they differ.

```bash
$ makep compare                             # in a project: its replicas (one HTML per state)
$ makep compare r1/prod r3/prod             # only these replicas
$ makep compare N1H O2H                     # two states: all their replicas
$ makep compare ../kras_wt ../kras_g12d     # two projects
$ makep compare --group WT=../kras_a,../kras_b --group G12D=../kras_c   # groups by hand
```

The folders can be replicas (`rN/prod`, or any folder with results), or states and projects, which stand for all
their replicas. A replica is a folder with the results of at least one analysis that compare shows (the rmsd job, or
sasa, metals, and so on). Without folders, compare takes the replicas of the project (or of the state you are in)
and writes the HTML in the folder of the project, one file per state: replicas of different states are not replicas
of each other. All the options are in [](#ref-compare).

### Replicas of one system {#res-compare-replicas}

With the replicas of one system, every curve is one replica and each table has one row per replica and a mean row,
"Mean across replicas (± SD, n = 3)": the mean of the replica means and their standard deviation (in MM-GBSA, the
standard error, and the label says so). The summary table opens the comparison:

| Column | What it is |
| --- | --- |
| Frames | the frames of its RMSD |
| Mean RMSD, RMSD 2nd half, Max RMSD | the protein RMSD over the whole run, over its second half (± SD) and its maximum
  |
| Mean RMSF | the mean RMSF of the residues in the RMSF curve (without the caps the build adds) |
| Equilibrated from | where the rmsd job found the run equilibrated ("start", "98 ns", or "none (from 170 ns)" when it
  settles only past half) |

If the replicas are equilibrated at very different times, the protein has not converged in that time. Then come the
chapters of each analysis that the replicas have: protein RMSD, RMSF per residue, secondary structure, the common
conformational landscape ([](#res-landscape)), ligand RMSD, MM-GBSA, ligand cards, interactions, ligand H bonds,
SASA, pockets, measures, protein bridges, metal sites, protonation and membrane. Notes above the
tables warn when the comparison is not fair: the RMSD measured against different references, analyses made on
different ranges, a different numbering, chains or ligands that are not in all the replicas.

### States and projects {#res-compare-groups}

With several states or projects, each one is a group. The colour of a curve is its group, and its replicas are told
apart by the dash of the line. The tables get one mean row or column per group ("Mean WT (± SD, n = 3)", ± SEM
with its 95 % interval in the MM-GBSA table). Those of the ligand card, SASA, secondary structure, measures and
membrane also get one row per group against the reference, and the strict H bonds of each residue with the ligand
one column:

- "Δ G12D − WT": the difference of the means of the replicas, ± the half width of its 95 % confidence interval
  (Welch). It is in bold when the interval does not include 0.

The reference is `--ref`, or else the group called WT, or else `proposal`, or else the first one. It is also the
reference of the ΔRMSF and of the salt bridges and H bonds gained and lost. A bridge, an H bond or an interaction
counts as changed when its occupancy changes by at least 30 points and by more than its 95 % interval
(`--min-change` changes the 30). The file is `comparison_<groups>.html` (`comparison_WT_G12D.html`), or
`comparison_<state>_r1_r2_r3.html` for the replicas of one state.

When the groups are states of one project that differ only in the protonation of some residues (the states that the
review writes for doubtful residues, such as `proposal` and `A25_ASH`), compare adds "Does it depend on the
protonation?" right after the summary. For each state it compares the poses and the occupancies of each ligand, its
ΔG of MM-GBSA and the bridges of the residue that changes, and says one of three things: the results depend on it,
what was measured does not depend on it, or it cannot be told with these replicas (more replicas are needed).

```bash
$ makep compare proposal A25_ASH --ref proposal
```

### Groups by hand and where the HTML goes {#res-compare-group}

`--group NAME=FOLDER,FOLDER` makes a group from the replicas of several folders, for example the replicas of two
projects of the same system made at different times. Repeat it for each group, and give the folders only there. A
folder in two groups is an error. `--out FOLDER` writes the HTML in that folder instead of this one.

```bash
$ makep compare --group WT=../kras_a,../kras_b --group G12D=../kras_g12d --ref WT --out ~/sims/comparisons
```

`--ligand A=B` compares a series of compounds that bind to the same site in different projects: their MM-GBSA, H
bonds, SASA and ligand cards go in the same columns (`makep compare ../kras_9li ../kras_bi2852 --ligand 9LI=F0K`).

## makep landscape {#res-landscape}

The `pca` and `cluster` analyses work replica by replica: each one has its own axes and its own clusters, and two of
them cannot be compared. `makep landscape` makes **one PCA and one clustering for all the replicas and states
together**, and says which conformations the system visits, how much in each replica and each state, whether two
states populate a conformation differently or the difference is within what the replicas vary, and whether the
replicas of a state sample the same.

### The physics and the method {#res-landscape-theory}

**The question.** Do two states (a mutant and the wild type, the protein with and without its ligand) populate the
conformations of the protein differently, by more than the replicas of one state differ among themselves? Do the
replicas of a state sample the same? It needs replicas: three or more per state make the answer useful. It sees the CA
atoms only: what the side chains or a ligand do, and why a population changes, are for the analyses of each replica
([](#analyses)).

**The idea.** Draw every frame of every replica of every state on one map with the same axes, so that one place on the
map is one structure whatever run it comes from. Divide the map into regions, the clusters, and count the share of its
time each replica spends in each region. Then compare the states as a clinical trial compares two treatments, with the
replicas as the patients: how much the replicas of one state differ says how much the shares change by chance (the
start, the luck of each run), and a difference between states counts only when it is larger than that. The thousands of
frames of one replica are one patient followed for a long time, not thousands of patients
([](#errors-and-plateaus-theory)).

**The physics.** With $R$ replicas in all (those of every state), frame $t$ of replica $r$, which has $n_r$ frames,
weighs

$$
w_t = \frac{1}{R \, n_r}
$$

so that every replica weighs the same and a long one does not set the map. With all the frames superposed (Kabsch 1976)
on their weighted average, the PCA ([](#ana-pca-theory)) uses these weights:

$$
\mathbf{C} = \sum_{t} w_t \left( \mathbf{x}_t - \bar{\mathbf{x}} \right) \left( \mathbf{x}_t - \bar{\mathbf{x}}
\right)^{\mathrm{T}}, \quad \bar{\mathbf{x}} = \sum_{t} w_t \mathbf{x}_t
$$

- $\mathbf{x}_t$: the $3N$ coordinates of the $N$ CA atoms in frame $t$, in Å

Its eigenvectors are the common axes (Amadei et al. 1993), and the projections $\mathbf{p}_t$ of frame $t$ on the first
$M$ of them place it on the map. There k-means (Lloyd 1982) puts $K$ centres $\mathbf{c}_k$ that make

$$
\sum_{t} w_t \min_{k} \left\lVert \mathbf{p}_t - \mathbf{c}_k \right\rVert^2
$$

as small as it can, and each frame belongs to its nearest centre. Then:

- **The silhouette** (Rousseeuw 1987) is the weighted mean of $(b_t - a_t) / \max(a_t, b_t)$, with $a_t$ the mean
  distance of frame $t$ to its own cluster and $b_t$ that to the nearest other one: near 1 for clusters well apart, near
  0 for one continuous cloud cut in pieces.
- **The population** of cluster $k$ in replica $r$, $\pi_{rk}$, is the share of its frames there. A state A with $R_A$
  replicas gets their mean with a 95 % interval, $\bar{\pi}_k \pm t_{0.975, R_A - 1} \, s_k / \sqrt{R_A}$, with $s_k$
  the standard deviation of $\pi_{rk}$ over those replicas, and a difference between two states the half-width $h$ of
  Welch's $t$ (Welch 1947, [](#errors-and-plateaus-theory)).
- **The overlap** of two replicas, $\sum_k \min(p_k, q_k)$ over their populations, is 1 when they are the same and 0
  when they share nothing. Over a smoothed 25 × 25 grid of the PC1-PC2 plane it compares their densities.

**In makep.** One job for all the replicas (NumPy and SciPy, Virtanen et al. 2020), since the map needs every frame at
once. The steps and their numbers: [](#res-landscape-practice). What each choice is for:

- **The CA atoms common to all the folders**: one atom per residue keeps the matrix small, and the same atoms everywhere
  make one map possible.
- **The fit to the weighted average**, so that no replica is the reference of the others.
- **The flexible ends out**, because a loose terminus would take the first components and split the clusters by its
  positions.
- **The equilibrated part of each replica** (Chodera 2016), because the relaxation from the starting structure would
  make a cluster of its own, and **a cap on its frames**, because more frames of one run add correlated, not
  independent, information.
- **Only the components with a fair share of the variance**, because the later ones are mostly noise and blur the
  clusters.
- **k-means with a fixed seed** (and k-means++ starts, Arthur and Vassilvitskii 2007), so that the result is the same
  every time, and **the number of clusters with the best silhouette**, so that the data choose it.
- **The thresholds** are makep's choices. The silhouette of 0.5 is about what one cloud cut by k-means reaches (Kaufman
  and Rousseeuw 1990 call a structure below it weak at best), and the density overlap of 0.5 is below what two samples
  of 100 independent frames from one distribution give. Fragile means that five other seeds, or one component less or
  one or two more, change the partition (an adjusted Rand index below 0.7, Hubert and Arabie 1985) or a population by
  more than 10 points: one cluster more or less does not count. The rest are conventions.

**Assumptions and limits.**

- The independent units are the replicas: with 2 the 95 % interval is about 9 times their standard deviation, with 3
  about 2.5 times. "Within the noise" with few replicas only says that these replicas cannot tell.
- The populations are those of replicas of this length from these starts, and equilibrium populations only when each
  replica goes back and forth between the clusters many times ([](#ana-measures-theory)): replicas that all stay in
  their starting basin agree and still miss what none of them visited.
- Below a silhouette of 0.5 the clusters can be pieces of one continuum, with populations that depend on where k-means
  puts the borders. Above it they are apart, which is not the same as being states: replicas that each drift their own
  way also reach 0.5 or a little more. Clusters are states when the replicas go in and out of them and agree on their
  populations.
- The clusters come from the frames they then count: a replica that goes somewhere else gets a cluster of its own and
  moves the mean of its state (makep says when only one replica of a state visits a cluster).
- The populations add up to 100 %, so two differences of opposite sign are one finding. No interval is corrected for the
  number of clusters or kept within 0 and 100 %, and a cluster at 0 % in every replica of a state has an interval of
  zero width, which is not certainty.
- A state with more replicas weighs more in the map.

**Cost.** On a test system of 1000 residues, 3 states of 3 replicas of 5000 frames, on 4 threads: 55 s and 0.54 GB with
the 15 000 frames that go in by default, 108 s and 0.89 GB with all 45 000.

**References.**

- Amadei A., Linssen A. B. M., Berendsen H. J. C. Essential dynamics of proteins. Proteins 1993, 17, 412-425.
- Kabsch W. A solution for the best rotation to relate two sets of vectors. Acta Crystallogr. A 1976, 32, 922-923.
- Lloyd S. P. Least squares quantization in PCM. IEEE Trans. Inf. Theory 1982, 28, 129-137.
- Arthur D., Vassilvitskii S. k-means++: the advantages of careful seeding. Proc. 18th ACM-SIAM Symp. Discrete
  Algorithms 2007, 1027-1035.
- Rousseeuw P. J. Silhouettes: a graphical aid to the interpretation and validation of cluster analysis. J. Comput.
  Appl. Math. 1987, 20, 53-65.
- Kaufman L., Rousseeuw P. J. Finding groups in data: an introduction to cluster analysis. Wiley, New York 1990.
- Hubert L., Arabie P. Comparing partitions. J. Classif. 1985, 2, 193-218.
- Welch B. L. The generalization of Student's problem when several different population variances are involved.
  Biometrika 1947, 34, 28-35.
- Chodera J. D. A simple method for automated equilibration detection in molecular simulations. J. Chem. Theory Comput.
  2016, 12, 1799-1805.
- Virtanen P. et al. SciPy 1.0: fundamental algorithms for scientific computing in Python. Nat. Methods 2020, 17,
  261-272.

### In practice {#res-landscape-practice}

```bash
$ makep landscape                                 # without a queue: what would go in, and what is done
$ makep landscape -q cpu                          # the replicas of this project, by state
$ makep landscape WT L99A -q cpu --ref WT         # those states
$ makep landscape ../kras_wt ../kras_g12d -q cpu
$ makep compare WT L99A                           # the same folders: its chapter in the HTML
```

It is one job with all the replicas, not an analysis of each replica: it is not in the pipeline nor in `--outdated`.
The folders are as in `makep compare`. Each replica needs its full trajectory (`makep submit-fulltraj`) and the
equilibrated part that `makep submit-rmsd` estimates. Without a queue (`-q`, or `queue =` in the `[landscape]`
section of makep.conf, never the general one), it only shows what would go in and checks it. The options are in
[](#ref-landscape).

How it works:

1. The atoms: the CA of the protein residues common to all the folders, matched by their chain and number in the PDB
   (between projects with other numbering, by UniProt).
2. The part of each replica: its equilibrated part, or its second half if it does not settle in the first half (with
   a warning), or `--range`. At most 2000 frames per replica (`--frames`).
3. All the frames fitted to their average structure. The flexible ends of each chain are left out (`--tails keep`
   keeps them).
4. The PCA, with a weight per frame so that **every replica weighs the same**, whatever its length.
5. k-means on the first components (those with at least 5 % of the variance, 2 to 10), with the number of clusters
   of best silhouette between 2 and 8.
6. The population of each cluster in each replica, and in each state the mean of its replicas with a 95 % interval
   between replicas: the independent samples are the replicas, not the frames. With two replicas the interval is
   wide, and that is what two replicas can tell.
7. For each state against the reference: "above the noise" (the difference is larger than its interval and than 10
   points, `--delta`), "within the noise", or "no estimate" (a state with one replica).
8. Whether the replicas of a state sample the same (the overlap of their populations and of their densities on PC1
   and PC2), and which replica visits a cluster the others do not.
9. The robustness: the clustering is repeated with five other seeds and with one component less or one or two more.
   If the clusters or the populations change, they are called fragile. One cluster more or less is also tried, and
   only reported.

The results stay in the folder you run it from: `landscape_results/` (`summary.json`, `populations.csv`,
`projections.csv`, `cluster_N.pdb` with the representative of each cluster, `average_ca.pdb` and `landscape.pml`, which
opens the representatives in PyMOL already superposed) and `plots_landscape/` (`density`, `populations` and
`pc_time`, as PNG and PDF). A new run replaces the two folders together, and only if it ended well: otherwise those of
before stay. `--name X` keeps several landscapes in one folder (`landscape_X_results/`). `makep status` in that folder
prints one line per landscape with what changes between the states and whether the replicas sample the same, and marks
it outdated if a full trajectory changed since. `makep compare` with the same folders adds the "Conformational
landscape" chapter, and methods.txt its paragraph.

## makep cancel {#res-cancel}

```bash
$ makep cancel                        # list the jobs of this folder and of the folders below it
$ makep cancel --yes                  # cancel them
$ makep cancel 812401 812402 --yes    # cancel only these (they have to be in the list)
```

`makep cancel` lists the jobs, queued or running, that were submitted from this folder or from a folder below it: from
the folder of the project, all of the project, from `r1` only those of `r1`. It also lists the jobs that SLURM will
cancel with them: every job of makep that waits for another one (afterok) is cancelled when that one is, also a job
of another folder, and also through a chain of jobs (an analysis that waits for fulltraj, which waits for the
production). Nothing is cancelled without `--yes`.

An account can be shared by a whole group, so makep cancel never touches the jobs of other folders. Without JOBID, it
cancels only when all the jobs listed belong to one project and you are in its folder or below. In a folder with the
projects of several people (`~/sims`), or in the home folder or above, it asks for the JOBIDs. A replica on another
disk through a link is cancelled from the replica itself, since SLURM records its real path. After cancelling, `makep
status` shows where each simulation stands, and `makep prod` or `makep replicas --redo` continue from there
([](#dyn-continue), [](#dyn-redo)).
