# Minimization, replicas and production {#dynamics}

Three commands take a built system to its production runs. `makep min` minimizes it and checks the minimized
structure, `makep replicas` makes independent replicas, each with its own equilibration and its chained production,
and `makep prod` runs, continues and extends the production of each replica.

```bash
$ makep min -q cpu                     # 02_min/: three steps of minimization and a check of the structure
$ makep replicas -n 3 -q gpu           # r1, r2, r3: equilibration in rN/eq, production in rN/prod
$ makep prod --more 100 -q gpu         # from the project folder: 100 more blocks in every replica
```

The three work from any folder of the project ([](#from-any-folder)). `makep min` waits in the queue for a build that
is still running, and `makep replicas` waits for a minimization that is still running, so you can submit them one
after the other. The one thing that cannot be in the queue is the build when you run `makep replicas`: the replicas
copy the topology when they are created, so run `makep replicas` once the build has finished (`makep status` says
when).

All the options of each command are in [](#ref-min), [](#ref-replicas) and [](#ref-prod). A queue and a QOS given in
makep.conf apply here too ([](#makep-conf-files)).

## Minimization: makep min {#dyn-min}

`makep min` minimizes the topology and coordinates of the build (`01_build/<name>.parm7` and `.rst7`) in `02_min/`
(`02_min/<state>/` for each state of a project with states, or only the ones of `--state`). It runs `sander.MPI` with 16
MPI processes (`-c` to change it), or `sander` on one CPU with `min_engine = sander` in the queue ([](#install-engine)),
and a time limit of 12 hours. If the build is still in the queue, the minimization waits for it (afterok) and copies the
topology when it starts.

### The three steps {#dyn-min-steps}

The first two steps move only part of the system (Amber's belly dynamics, `ibelly=1`): every atom outside the mask
stays fixed. The last one moves everything.

| Step | Input | What moves | Cycles (steepest descent first) | Stops at RMS gradient |
| --- | --- | --- | --- | --- |
| 1 | `min0.in` | protein hydrogens, the side chains rebuilt by tleap and those of `min_free` | 10000 (2000) | 0.001 |
| 2 | `min1.in` | water, the ions among it and, with a membrane, the lipids | 10000 (2000) | 0.01 |
| 3 | `min2.in` | the whole system | 5000 (4000) | 0.01 |

All three run at constant volume with a cut of 10 Å. The cycles of the last step are `--cycles` (5000 by default),
and four fifths of them are steepest descent. With a membrane, steps 2 and 3 also restrain the dihedrals of the
lipids (each cis double bond and each chiral centre, at 250 kcal/mol/rad² and at their values in the build, as the
minimization of CHARMM-GUI): an overlap left by the packing could otherwise flip a double bond to trans or invert a
glycerol carbon, and the dynamics does not undo that.

Side chains that clash with a ligand placed by hand or by superposition can be released already in the first step
with `min_free` in `[general]` of `01_build/system.conf` (`min_free = A:20, A:23`). makep min reads it from the
system.conf of now, so changing it needs no new build. A `min_free` that does not make sense (a residue that is not
there, a ligand) stops makep min before it submits anything. The header of `min0.in` says what moves in that step,
and methods.txt copies it.

`02_min/` keeps the inputs, `sub_min.sh`, the log of the job (`min.out`, `min.err`), the output of each step
(`min0.o`, `min1.o`, `min2.o`) and the restarts (`<name>_min0.rst` to `<name>_min2.rst`). The replicas start from
`<name>_min2.rst`. If something changed in system.conf since the build, makep min says so and minimizes the build as
it is.

### The check of the minimized structure {#dyn-min-check}

When the last step ends, the job compares the minimized structure with the one of the build and writes
`02_min/min_check.json`. It looks for what a minimization does not fix and a dynamics does not undo:

- a ring of 5 or 6 heavy atoms (Phe, Tyr, Trp, His, Pro, a sterol, the inositol of a PI, a ligand) pierced by a bond
  between two heavy atoms, also across the periodic boundary,
- a chiral centre (four neighbours, at most one hydrogen) whose configuration is inverted: an L amino acid turned D,
  the glycerol of a lipid,
- a C=C double bond or an amide that flips between cis and trans,
- in a metal cluster (the irons of an Fe4S4), a metal-metal distance that changes by more than 0.5 Å or falls below
  2.2 Å.

If it finds any of these, the job ends with an error, the replicas waiting for it are cancelled by SLURM, and
`makep replicas` does not start until you decide. The end of `min.out` and `makep status` list the problems and say
what to do:

- With a membrane, when every problem involves a lipid (a tail through the ring of a Phe is a packing problem):
  pack it again and minimize again.
- Otherwise, look at those residues in the build (a clash in the starting structure, or wrong parameters of a
  ligand), fix them, build again and minimize again.

```bash
$ makep system build -q cpu --overwrite --repack      # a membrane: another packing
$ makep min -q cpu --overwrite
```

To start the replicas anyway, `makep replicas ... --ignore-min-check`. Before the minimization, makep min also stops
when the protonation on the built model gives another charge state to a residue, or when a ligand has a stereocentre
in the other configuration than in its CCD. Those two are decisions about the system ([](#system)):
`--ignore-protonation-check` and `--ignore-stereo-check` keep the system as built.

### A minimization that has not converged {#dyn-min-gmax}

The check also reads how each step ended: its cycles, its RMS gradient, its largest gradient component (GMAX) with
the atom it is on, and whether it converged, stopped at its number of cycles or stopped because the line search
failed. If the last step stopped at its cycles with a median GMAX over 10 kcal/mol/Å in its last 10 reports, the
system has not finished minimizing. makep min, makep replicas and makep status say so in a note. Without structure
problems the replicas still start from it. With a structure problem, the advice is to minimize further first
([](#dyn-min-continue)): the problem may come from a minimization that has not finished, and only if it is still
there with a low GMAX is it the packing or the build.

### Going on, or starting again {#dyn-min-continue}

```bash
$ makep min -q cpu --continue                   # 5000 more cycles of the last step, from <name>_min2.rst
$ makep min -q cpu --continue --cycles 20000
$ makep min -q cpu --overwrite                  # minimize again from the build
```

`--continue` runs only the last step (the whole system) from the minimized structure that is there, with the same
restraints and the same check against the build. `--overwrite` starts again from the build. In both, the previous
minimization moves to `02_min/previous_min_<date>/`, so a job that fails does not leave the old `<name>_min2.rst`
for the replicas. If a `--continue` fails, another `--continue` goes on from the minimization kept in
`previous_min_<date>/`. `min2.in` records the cycles already done, and methods.txt adds them up.

Neither runs if replicas were already started from that minimization: `replicas.json` names that structure and its
sha256, and makep replicas does not add or redo replicas from another one. `--with-replicas` does it anyway.

## Replicas: makep replicas {#dyn-replicas}

`makep replicas -n 3` creates `r1`, `r2` and `r3` next to `01_build/` (in a project with states, `<state>/r1`,
`<state>/r2`... for every state, or only those of `--state`). Each replica is two folders:

- `rN/eq`: a copy of the topology and of the minimized structure, the inputs of the equilibration (`eq_heat.in`,
  `eq_step2.in`... `eq_press.in`), `sub_eq.sh`, its log `eq.out` and, at the end, `eq_check.json`.
- `rN/prod`: the same topology and minimized structure (the reference of the analyses), the production `mdin`,
  `sub_prod.sh` and the blocks. The analyses of the replica run here.

The equilibration is one GPU job. The production is a chain of jobs that waits for it (afterok) and starts from
`rN/eq/<name>_eq_press.rst`. Without `-n`, makep replicas only shows how each replica is doing
([](#dyn-replicas-status)). Run from inside a replica, from `01_build/` or from `02_min/`, makep replicas works in
the folder of the replicas.

In a project, every replica starts from `02_min/<name>_min2.rst`. If the minimization is still in the queue, the
equilibrations wait for it and copy it when they start. Before creating anything, makep replicas reads the check of
the minimization ([](#dyn-min-check)) and the two checks of the build, and stops if one of them found something.
`--dry-run` shows where they would start from and what would be submitted.

### Seeds, temperature and barostat {#dyn-seeds}

Every replica starts from the same minimized structure. What makes them independent is the seed of the Langevin
thermostat (`ig`): makep replicas draws two random seeds for each one, different from those of the other replicas,
and writes them in its inputs (the first seed in the first step, plus one in the second step, plus two in the third
and so on, and the second seed in `eq_press`). They are never `ig=-1`: the seeds of every replica are written down,
in its inputs and in `replicas.json`. The production blocks use `ig=-1` (a seed from the clock), and each block
records the seed it used in `prod_blocks.txt`.

- **Temperature**: 300 K, for the equilibration and the production. `--temperature 310`, or `temperature = 310` in
  makep.conf.
- **Barostat** of the NPT steps of the equilibration in water: Berendsen (`barostat=1`, 2 ps) by default, or
  `--barostat montecarlo` (`barostat=2`, the exact NPT ensemble). A system with a membrane always uses a
  semi-isotropic Berendsen barostat (x and y together, z apart, no surface tension).
- **Cutoff**: 8 Å in water and 10 Å with a membrane, in the equilibration and the production. New replicas take the
  cutoff of the replicas already there, so the replicas of one project stay comparable.

### The equilibration step by step {#dyn-eq-steps}

The equilibration heats the system with the solute held at the minimized positions, releases it in steps and ends
with 5 ns of free NPT (`eq_press`). The positional restraints (in kcal/mol/Å²) are to the minimized structure, on
two groups: the protein backbone (N, CA, C, O) and the rest of the heavy atoms of the protein and of the ligands,
with the metal ions of the crystal and the waters bound to them (the oxygen of each water within 3.0 Å of a
restrained metal). Ions of the solution and the rest of the water are free in every step.

In water (7 ns in total):

| Step | Ensemble | dt | Length | Backbone | Rest of the solute |
| --- | --- | --- | --- | --- | --- |
| `eq_heat` | NVT, 0 to T in the first 500 ps | 2 fs | 1 ns | 10 | 5 |
| `eq_step2` | NPT | 2 fs | 500 ps | 2.5 | 1 |
| `eq_step3` | NPT | 2 fs | 500 ps | 0.5 | 0.1 |
| `eq_press` | NPT | 2 fs | 5 ns | free | free |

With a membrane, the six steps of CHARMM-GUI Membrane Builder, with a third group (the head of each lipid: its P
atoms, or the O of a sterol) and restraints on the lipid dihedrals (in kcal/mol/rad²):

| Step | Ensemble | dt | Length | Backbone | Rest of the solute | Lipid heads | Lipid dihedrals |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `eq_heat` | NVT, 0 to T in the first 100 ps | 1 fs | 125 ps | 10 | 5 | 2.5 | 250 |
| `eq_step2` | NVT | 1 fs | 125 ps | 5 | 2.5 | 2.5 | 100 |
| `eq_step3` | NPT, semi-isotropic | 1 fs | 125 ps | 2.5 | 1 | 1 | 50 |
| `eq_step4` | NPT, semi-isotropic | 2 fs | 500 ps | 1 | 0.5 | 0.5 | 50 |
| `eq_step5` | NPT, semi-isotropic | 2 fs | 500 ps | 0.5 | 0.1 | 0.1 | 25 |
| `eq_step6` | NPT, semi-isotropic | 2 fs | 500 ps | 0.1 | 0 | 0 | 0 |
| `eq_press` | NPT, semi-isotropic | 2 fs | 5 ns | free | free | free | free |

Every step uses the Langevin thermostat (collision frequency 1 ps⁻¹), SHAKE on the bonds to hydrogen
(`tol=0.00001`) and NetCDF restarts. The comment at the top of each `.in` says its ensemble, its length and its
restraints, and methods.txt is written from it. The restraint groups are atom numbers of one topology: each `.in`
carries a fingerprint of it, and the job stops before running anything if the inputs were written for another
topology (inputs copied from a similar system).

Two ways to change the protocol:

- **Your own inputs**: `eq_heat.in` and `eq_press.in` (and, if you want them, all the intermediate ones: `eq_step2.in`
  and `eq_step3.in`, or up to `eq_step6.in` with a membrane) in the folder of the replicas (the project folder, or the
  folder of the state) are used instead of the ones of makep, in every new replica. makep only sets their seed and the
  NetCDF restart.
- **`--restraints`**: your own restraints (Amber `DISANG` format) during the whole equilibration. The file is
  `restraints_k10.list` in the folder of the replicas, it is read in every step, and `eq_press` also keeps the CA
  atoms at 10 kcal/mol/Å². The production has no restraints.

The replicas of a derived project ([](#ref-derive)) have no minimization of their own: each one starts from its frame
of the parent, minimizes around the new ligand and relaxes with restraints before the production.

### How each step is run {#dyn-eq-run}

`sub_eq.sh` runs the steps one after the other with `pmemd.cuda` on one GPU, or with the `md_engine` of the queue
([](#install-engine)). Its time limit is what its steps take for the number of atoms at the speed of the queue
([](#install-speeds)), times three, and at least 2 hours (on the CPUs without measured blocks, the time limit of the
queue). A step counts as done only if pmemd ended with exit code 0, wrote
"Final Performance Info" at the end of its output, and no temperature or energy is NaN or `****`. Otherwise the job ends
with an error, the restart of that step is renamed `.rst.incomplete`, and the production waiting for it is cancelled.
Each finished step is copied to `rN/eq` at once: running `sbatch sub_eq.sh` again in `rN/eq` goes on from the last
finished step (a time limit, a node that failed), and then, in `rN/prod`,
`makep prod -q gpu --rst ../eq/<name>_eq_press.rst --after <jobid>` chains the production to it. `makep status`
gives both commands. `makep replicas --redo` starts the replica again instead ([](#dyn-redo)).

On the GPU, pmemd.cuda stops an NPT step when the box has changed too much since the start of the step ("Periodic box
dimensions have changed too much"), which happens in the first NPT steps while the density is still far from
equilibrium. `sub_eq.sh` then goes on from the last restart of that step, as the Amber manual says, up to 20 times.
The parts are kept as `<name>_<step>_partN.o`, `.x` and `.rst`, and the last one has the usual names. `makep status`,
the check and the report read the parts as one step. A box that becomes too small for the GPU code ("Small box
detected") cannot go on: build the system with a larger `buffer` and redo the replica.

### The check of the equilibration {#dyn-eq-check}

At the end, `sub_eq.sh` checks the equilibration and writes `rN/eq/eq_check.json`. These stop the production:

- the restraint groups that pmemd reports in its output are not those written in the inputs,
- in the last 2 ns of `eq_press`, the mean density of the second half differs by more than 0.5 % from that of the
  first half (the production in water is NVT at the box of `eq_press`, so the density has to be settled),
- the mean temperature of those 2 ns is more than 3 K from the one asked for,
- the structure after `eq_press` has a pierced ring, an inverted chiral centre, a cis/trans flip or a deformed
  cluster core with respect to the minimized structure ([](#dyn-min-check)).

These are only reported, as notes:

- a ligand or a metal ion that left its site: it touches less than 25 % of the residues that were within 4.5 Å of
  it in the minimized structure, the same rule as the ligand card ([](#ana2-ligand-method)),
- a ligand or a metal ion that changed its pose in its site: an RMSD of its heavy atoms over 2 Å from the minimized
  structure, after superposing the CA atoms of its pocket (the protein residues within 10 Å),
- a CA RMSD of the protein over 3 Å from the minimized structure,
- with a membrane, a density drift over 0.5 %, or an area of the box in xy that still drifts more than 1 %: the
  production is NPT and goes on equilibrating it,
- the steps that went on from their last restart.

With a problem, the job ends with an error and the chain of the production is cancelled. Look at `eq.out` and
`eq_check.json`. To make `eq_press` longer, copy the `.in` files of `rN/eq` to the folder of the replicas, raise
`nstlim` in `eq_press.in` and redo the replica ([](#dyn-redo)). To start the production from it anyway, in `rN/prod`:

```bash
$ makep prod -q gpu --ignore-eq-check
```

### Following the replicas {#dyn-replicas-status}

`makep replicas` without `-n` shows where the replicas start from and one line for each:

```text
Replicas of 02_min/4dst_min2.rst (sha256 3fa1c0de92b4...) with 02_min/4dst.parm7
  (minimization of the project (02_min))
  r1   eq done · prod 37/200 blocks · 1 job in the queue (1 running)  (ig 482113/90577)
  r2   eq done · prod 35/200 blocks · 1 job in the queue (1 running)  (ig 731204/18842)
  r3   eq done · prod 12/200 blocks · stopped (cd r3/prod && makep status)  (ig 55310/670029)
```

The equilibration is "eq done", or the state of its job while it waits or runs (with the step and its percentage:
`eq RUNNING (job 812300, 0:41:10 on gpu01) · restraints (step 2/4) 63% (1 min ago)`). "eq done but its check
found problems", "eq done but MG A:203 left its site" and "eq done (9LI A:201 changed its pose)" point to
`eq_check.json`. A replica with no job in the queue
and blocks still to do is "stopped": `makep status` in its `prod` folder says why and what to run.

### More replicas: -n {#dyn-more-replicas}

`-n` is the total number of replicas. `makep replicas -n 5 -q gpu` with r1 to r3 done creates r4 and r5 and does
not touch the others. The new ones are made like the ones already there: the same number of blocks, `--per-job` if
it was given, `--analysis`, temperature, `--restraints` and barostat, and makep says which it took. Anything you
give in the command wins.

### Starting a replica again: --redo {#dyn-redo}

```bash
$ makep replicas --redo r2 -q gpu
```

`--redo` repeats the equilibration, with new seeds, and the production of replicas that failed before their first
production block. Cancel their jobs first (`makep cancel`). If the queue does not answer, makep moves nothing and says
so: try again in a moment. The previous attempt moves to `rN/failed_<date>/` (all of `rN/eq` and `rN/prod`) and the
new one is created with the options of the previous one, unless you give others. A
production `mdin` and a makep.conf that you had changed by hand in the replica are kept for the new attempt. The `.in`
files of `rN/eq` changed by hand are not: makep says which ones, they stay in `failed_<date>/`, and the new attempt
uses the inputs of makep (for your own equilibration in every replica, see [](#dyn-eq-steps)). A replica with
production blocks is not redone, except one of a system with a membrane that runs with a cutoff below 10 Å, which
`makep status` points out.

### replicas.json {#dyn-replicas-json}

`replicas.json`, next to the `rN` folders, records how the replicas were made:

- `origen`: the starting structure and the topology, with their sha256. Every replica added or redone later starts
  from that same structure, and makep replicas refuses if it has changed (a new minimization) or if you ask for
  another one with `--from`.
- `replicas`: for each one, its seeds (`ig_heat`, `ig_press`), the job of its equilibration and the first and last
  job of its production, the blocks, the temperature, the barostat, `--restraints`, the analyses to run at the end,
  which equilibration it got (standard, membrane, your own), the sha256 of its equilibration inputs (so that `--redo`
  can tell which ones you changed) and, after a `--redo`, the previous attempts.

Do not edit it, except to fix a path if you moved the starting structure (the sha256 is checked all the same). A
`replicas.json` whose replicas are all gone is set aside as `replicas_before_<date>.json` the next time you create
replicas.

## Production: makep prod {#dyn-prod}

`makep prod` runs the production of a folder in blocks, one GPU per job, in a chain of jobs. makep replicas calls it
for each replica, so you use it yourself to continue a chain, to extend it or to change how many blocks go in each
job. In a replica it works in `rN/prod`. From the folder of the project (or of a state) it runs in every replica, or
in those of `--replicas r1 r3` and `--state`.

### The blocks and the mdin {#dyn-mdin}

Each block is one run of `pmemd.cuda` (or the `md_engine` of the queue) with the `mdin` of the folder, from the restart
of the block before. The first block starts from the end of the equilibration (`*eq_press.rst` in the folder, in `../eq`
or up to three folders above, or `--rst`). The blocks are `<name>_md1.x`, `<name>_md1.rst`, `<name>_md1.o`, then `md2`
and so on: the chunks that `makep submit-fulltraj` joins into the full trajectory ([](#trajectories)).

If there is no `mdin`, makep prod writes the standard one:

| | In water | With a membrane |
| --- | --- | --- |
| Block | 5 ns (2,500,000 steps of 2 fs) | the same |
| Ensemble | NVT, at the volume of `eq_press` | NPT, semi-isotropic Berendsen |
| Thermostat | Langevin, 1 ps⁻¹, 300 K (`--temperature`) | the same |
| Cutoff | 8 Å, PME | 10 Å, PME |
| Constraints | SHAKE on bonds to H, `tol=0.00001` | the same |
| Saved | a frame and a restart every 5 ps (1000 frames per block), NetCDF | the same |
| Seed | `ig=-1`, a new one in every block | the same |

The default run is 200 blocks, 1 µs. With a topology with hydrogen mass repartitioning, the standard `mdin` uses
4 fs with the same 5 ns per block and 5 ps per frame.

An `mdin` that is already in the folder is used as it is, with some checks: its `temp0` must be the temperature you
ask for (if any), a `dt` over 2.5 fs needs a topology with HMR, positional restraints (`ntr=1`) are not accepted
(`sub_prod.sh` does not pass a reference), the files of its `DISANG` must be there, and a SHAKE tolerance above
0.00005 gets a warning. `--no-submit` only writes `mdin` and `sub_prod.sh`, to look at them first.

Before submitting, makep prod prints what it will do:

```text
mdin: created with the standard protocol (5 ns NVT per block, 300 K, cut 8 Å)
System 4dst: 0 blocks done out of 200 = 1000 ns, starting from ../eq/4dst_eq_press.rst
200 blocks in 7 jobs of 33 (gpu, --time=2-00:00:00)
  a block takes ~36 min (estimated from its 52000 atoms until some blocks are measured): about 19.9 h per job
Disk: about 125.3 GB more in this folder (2048 GB free here)
```

The disk estimate is 12 bytes per atom and frame plus a restart per block. If it is close to the free space, makep
prod warns: fewer blocks or a larger `ntwx` in the `mdin`.

### A chain of jobs on one GPU {#dyn-chain}

The production is the same `sub_prod.sh` submitted several times, each job waiting for the one before (afterok).
Each job asks for one GPU, 2 CPUs, 10 GB of memory and the time limit of the queue. It copies the
topology, the `mdin` and the last restart to the scratch folder of the node, finds the last finished block in the
folder and runs the next ones. While the GPU runs a block, the second CPU copies the one before to the folder (the
trajectory and output first, the restart last). A block is finished when its restart is in the folder, and only then
it gets its line in `prod_blocks.txt`.

How many blocks go in one job: by default, the ones that fit in about 20 hours (never more than 5/6 of the time limit
of the queue). makep prod takes the time of a block from the slowest block measured in this queue, in this replica or
in the other replicas with the same topology and `mdin`. With none measured yet, it estimates it from the number of
atoms at the speed of the queue: the one measured on its nodes by other simulations of the same kind (in water, or
with a membrane), or `gpu_speed` of the profile ([](#install-speeds)), on the slow side, so that a job is short rather
than unfinished. `--per-job N` sets it by hand (makep warns if N blocks do not fit in the time limit). Inside a job,
if there is no time left for another block and its copy, the job ends cleanly and the next one of the chain goes on.

In squeue the jobs of a replica are called `g_4dst_r1_eq` and `g_4dst_r1_prod` (the first letter of the account,
the system, the state in a project with states, and the replica), and the IDs of the chain are in `prod_jobs.txt`.
Each job writes `prod_<jobid>.out` (`prod.out` points to the last one). makep prod does not submit a second chain in
a folder that has one in the queue: cancel it first to resubmit with other options.

Only one job at a time writes blocks in a folder. While it runs, `prod.running/` has its number. A second job that finds
it stops with an error that names the first one, and touches no file. makep takes the folder over by itself if that job
is no longer in the queue, so you never have to delete it.

### Continuing and extending {#dyn-continue}

`makep prod` always continues from the last finished block in the folder: after a failure, after a cancelled chain,
or to make the run longer, nothing is run twice.

```bash
$ makep prod -q gpu                    # continue up to the total of the chain (200, or what it was)
$ makep prod -q gpu --more 100         # 100 blocks more than there are now
$ makep prod -q gpu --blocks 300       # up to 300 blocks in total
$ makep prod -q gpu --per-job 10       # the same total, 10 blocks per job
```

Without `--blocks` or `--more`, the total is that of the previous chain (a replica made with `--blocks 50` stays at
50). From the project folder, `makep prod --more 100 -q gpu` extends every replica.

makep prod never overwrites a trajectory:

- it does not submit if the folder has trajectories that are not of its series, or if the restart of the last block
  is missing (`makep status` says which files to remove),
- `sub_prod.sh` refuses to run a block whose `.x` or `.rst` is already in the folder,
- the topology must be the one the last block used: makep checks it against the fingerprint that Amber writes in the
  output of the block ([](#fingerprint)) and against the sha256 of the last line of `prod_blocks.txt`,
- an `mdin` that changes the protocol of the blocks already done (`dt`, `cut`, `temp0`, thermostat, barostat,
  restraints, `ntwx`, `nstlim`...) is refused, since one trajectory would mix two protocols. `--changed-mdin` goes on
  anyway. A change that does not touch the protocol (`ntpr`) only gets a warning.

A run made by another script with numbered chunks (`block_001.nc`, `block_002.nc`...) continues with the same names,
with the `mdin` and topology taken from the output of its last block.

### The checks of each block {#dyn-block-checks}

- A block that ends with an error, or without its restart, stops the job with an error. The rest of the chain is
  cancelled by SLURM, and `makep prod` continues from the last good block.
- A block whose output has a temperature or an energy in NaN or `****` blew up. pmemd.cuda can end with exit code 0
  in that case and write a restart, so `sub_prod.sh` reads every output: a broken block is not copied to the folder,
  and the chain stops at the last good one.
- A text restart with coordinates that do not fit in its format (`****`) is not used as a start (makep writes NetCDF
  restarts, which have no such limit).
- The first block does not start from an equilibration that did not finish or whose check found problems
  ([](#dyn-eq-check)).

`prod_blocks.txt` has one line per block: date, block, job, node, topology, the sha256 of the topology, of the
`mdin` and of the restart it started from, its seed, the version of pmemd and the GPU. With it, any block can be
traced back to what it was run with.

### Analyses when the chain ends: --analysis {#dyn-analysis}

```bash
$ makep replicas -n 3 -q gpu --analysis rmsd sasa ligand
$ makep prod -q gpu --more 100 --analysis rmsd sasa
```

With `--analysis` (or `analysis =` in `[prod]` of makep.conf), the pipeline with those jobs is submitted at the end of
the chain, waiting for its last job ([](#ref-pipeline)). fulltraj is added when one of them needs the full
trajectory. If the chain ends with blocks still to do, its last job ends with an error, so that no analysis runs on a
half trajectory: the pipeline is cancelled, and running `makep prod` again continues. `--analysis -` submits none,
also when makep.conf has some.

### Following the production {#dyn-prod-status}

`makep status` in `rN/prod` (or in `rN`) shows the blocks done, the block that is running with its percentage, the
speed in ns/day and the estimated end, and the state of the chain:

```text
PRODUCTION
  Blocks:       37/200 done (185/1000 ns)
  Running:      block 38 · 64% · 247.3 ns/day · job 812401 on gpu02 (mdinfo from 1 min ago)
  Estimated:    block 38 ~16:42 · all 200 ~25/04 11:05 (not counting queue waits)
  Chain:        1 COMPLETED, 1 RUNNING, 5 PENDING   (jobs 812400..812406)
```

The job copies `mdinfo` to the folder every 2 minutes and writes `prod.info` (block, job, node) for this. When the
chain has stopped with blocks missing, status says why (the error line of the job) and the command that continues it.

### The GPU nodes {#dyn-gpus}

The equilibration and the production use one GPU each, in the queue you give ([](#queues-and-qos)): a node of
that queue in the site profile, never one of those whose GPUs fail (`gpu_exclude`). Without GPUs, the site profile
can run them on CPUs ([](#install-engine)). The GPUs of two queues can run at different speeds (an RTX
4090 is faster than an RTX 3080): the blocks per job are measured per queue, so a chain moved to
another queue starts with the speed of that queue (`makep site speeds`) and adapts once it has measured blocks. With
QOS levels in the site profile, the default one is its `default_qos` (for example `low`: the jobs can use any free
GPU of the partition, with a lower priority than `--qos normal`, which uses the quota of the group).
