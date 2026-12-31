# Troubleshooting {#troubleshooting}

When something goes wrong, `makep status` is the first thing to run: it names the job that failed, its state in the
queue (FAILED, TIMEOUT, OUT_OF_MEMORY, CANCELLED) and its log, and its `Next:` line proposes what to do. The log of a
job is `<job>_<jobid>.out` in the folder where it ran (`02_min/min.out` for the minimization and `rN/eq/eq.out`
for the equilibration, with their `.err`), and its last ERROR line says why it stopped.

## makep itself {#ts-makep}

**`makep: command not found`.** The line `source .../prog_bash/makep.bash` is not in your `~/.bashrc`, or you have not
opened a new terminal since you added it ([](#starting-makep)). makep only works on the machine named by `host` in the
site profile, and elsewhere it says so.

**"makep cannot be installed in a path with spaces".** Move the folder of makep to a path without spaces and change the
`source` line of `~/.bashrc`. Your projects can be in folders with spaces.

**Something is missing on the cluster.** `makep doctor` says what makep needs here and what is missing, with a
`[FAIL]` line for each thing to fix: the site profile, this machine (Python, bash, make, the commands of SLURM), the
queues of the profile against SLURM (partitions, nodes, CPUs, GPUs, time limits and QOS names), a queue without the line
that loads Amber, and the software of the jobs that it can see from the login node (conda, the environment of makep
system, fpocket, ORCA, xTB). A `[warn]` line is something to look at: the lines of the profile still marked `FILL IN`, a
queue without `module python`, or a log that you cannot write, with the name of its owner and the `chmod` that solves
it. It changes nothing. When there is nothing to fix it says the next step: `makep doctor -q <queue>`, which also sends
a short job to that queue that checks the nodes: whether they start the jobs with HOME and USER, the folder where each
job works, the module lines of the queue with Amber (cpptraj and the programs of its dynamics) and the Python of the
analyses, and the environment of makep system. Its report is `makep_doctor_<jobid>.out`. With `--gpu` that job asks
for a GPU and checks it. makep doctor, makep site and makep help work on any machine, also where the profile names
another host or where there is no profile yet.

**makep on another cluster.** `makep site` says which site profile makep uses (the file, how it was chosen and its
queues). `makep site init <name>` writes a new one for this cluster from what SLURM says: one queue per partition of
`sinfo`, with its nodes, the CPUs of its biggest node, its GPUs and its time limit, the modules of Amber and CUDA that
`module avail` finds here, the memory per CPU of `scontrol show config`, and the conda of your account with its
environment `makep` (or `mol`). What it cannot know goes commented and marked `FILL IN`. It never overwrites a profile.
The first profile of a copy becomes its default one (`sites/default`). Otherwise put `export MAKEP_SITE=<name>` in
`~/.bashrc`, before the line that loads makep.bash. Then run `makep doctor`. Once some productions have run, `makep site
speeds` says how fast their blocks went on each node and GPU, and the `gpu_speed` of each queue ([](#install-speeds)).

**The Tab key does not offer a new option.** The completion reloads itself when the programs change, but a terminal
opened before a new version may keep the old one: open a new terminal, or `source ~/.bashrc`.

**"Nothing submitted" and a reason.** makep checks what a job needs before it submits it (the topology, the
trajectory, a ligand in the topology for the ligand analyses, lipids for membrane), and submits nothing if it is
missing, instead of letting the job fail on the node. The message says what is missing and, if you are in the wrong
folder, where to run the command.

**"Another makep is submitting in this folder".** makep submits one thing at a time in each folder, so that nothing
runs twice. The message says who it is, on which machine and since when. Wait for it to end, look at `makep status`, and
run your command again if it is still needed. If that makep died (a closed terminal), the folder is free 10 minutes
after it started, or at once if you delete `.makep.lock` in that folder.

**"unknown key" in makep.conf.** A key is misspelled, or it is not an option of any command. `makep conf` shows what
applies and from which file. A key in the section of a job that does not use it gets a warning and is ignored.

## Jobs that fail {#ts-jobs}

**TIMEOUT.** The job needed more time than its limit. Repeat the same command with more: `--time 24h` (or `time = 24h`
in the section of that job in makep.conf). It can never go over the time limit of the queue: for
a longer analysis, use `--range` or a larger `--stride`.

**OUT_OF_MEMORY.** Repeat it with more memory, for example twice what it had: `--mem 32`. `makep status` proposes the
value. The jobs of the equilibration and the production have their own memory request, which you do not need to
change.

**A job is pending for a long time.** With the QOS `low` (the default) a job waits while the partition is busy. With
`--qos normal` it uses the quota of the group, with more priority. `makep queues` shows what the group is running.

**A job waits for another one that failed.** A job that depends on another one (`afterok`) is cancelled when that one
fails. Fix the first one and submit both again (`makep pipeline` submits fulltraj and the analyses together).

**There is a folder `ligand_results.failed_1234`.** Job 1234 failed, and this is what it left. The good results of
before, if there were any, are still in `ligand_results/`. Read the log of that job, fix the cause and submit the
analysis again: the next job removes the folder. A folder `.makep_new_<jobid>` with no job running is a copy that was
cut when a node went down: delete it.

**"could not write" or "this job left no metadata".** The job could not write its files, almost always because the quota
or the scratch folder of the node is full. The results of before were not touched. Free some space and submit it again.

## The system {#ts-system}

**The review asks things in CHECK IN.** That is its job: every `!` is a decision that makep cannot take for you. Read
each item, change system.conf where you disagree, and build ([](#system)).

**The build says that system.conf changed after the build.** The topology no longer is what system.conf asks for.
`makep status` says so, and its `Next:` is `makep system build --overwrite`, followed by the minimization again.

**The build stopped on the protonation check.** The protonation of the built model differs from the one in
system.conf. `makep system` says what differs. `makep system build --apply-protonation-check` writes the states of
the built model in system.conf.

**The build failed.** `makep status` gives its output, `01_build/system_build_<jobid>.out`, and the error line. If a job
it waited for failed first (the parameters of a ligand), it names that one: fix it and run `makep system build` again,
which submits what is missing.

**"interpenetrate" in the build.** Two residues are in the same place: two copies, two ligands of one site, or a
crystal water inside a ligand. Leave one out with `remove` in system.conf and build again.

**"is not a residue name that makep accepts".** Residue names have 1 to 5 letters, digits, `+`, `-` or `_`. The message
gives the file and the line. Rename that residue in your file and run the review again.

## Minimization and equilibration {#ts-dynamics}

**The minimization found a ring pierced by a bond, or a chiral centre that flipped.** The check after the minimization
looks for aromatic and aliphatic rings with a bond through them, chiral centres whose handedness changed, and double
bonds or amides that went from cis to trans. If it finds one, the replicas do not start. `02_min/min_check.json` and
`makep status` say which atoms. With a membrane, when every problem involves a lipid (a lipid tail through the ring of
a Phe), the cause is the packing: `makep system build --overwrite --repack` packs the lipids again, and then
`makep min`. If the protein or a ligand is involved, look at the build: a ligand placed badly, a missing atom, a wrong
residue name.

**The minimization stopped with a high GMAX.** It ran out of steps before converging. `makep min --continue` runs more
cycles from the minimized structure.

**The equilibration check failed.** Each replica checks its equilibration before the production starts: that every
step restrained the atoms it should, that the density and the temperature of the last pressure step have reached a
plateau, and that the structure kept its rings, chiral centres and cis/trans bonds. It also notes the RMSD of the CA
and warns if a ligand or a metal ion left its site (it touches less than 25 % of the residues it touched after the
minimization) or changed its pose in it. `rN/eq/eq_check.json` and `makep status` say what failed.
`makep replicas --redo rN` starts that replica again from the inputs of makep.

## Production {#ts-production}

**The production stopped before the end.** Run `makep prod` in the replica (or in the project folder for every
replica): it continues from the last finished block. To extend a production that has finished, `--blocks 300`, or
`--more N` for N blocks more.

**A block exploded (NaN or `****` in the energies or the temperature).** The GPU can write a restart even when the
dynamics went wrong. makep checks the output of every block: a block like that is not kept, the job ends with an
error and the chain stops at the last good block. Look at what happened near that time (an ion, a ligand, the
membrane) before continuing. `makep prod` continues from the last good block with a new random seed (each block
takes its seed from the clock), so a repeated block does not follow the same path.

**makep prod submits nothing.** It never overwrites a trajectory. If there are chunks with names it does not expect,
or the restart of the last block is missing, it says so and submits nothing. Move the odd files away, or make the
restart available, and try again.

**"job N is running a production in this folder (prod.running)".** Two production jobs of the same replica were running
at the same time. The second one stopped before it touched any file. Let the first one go on, and use `makep prod` when
its chain ends if there are blocks left. If the error says that squeue did not answer, run `makep prod` again.

## Analyses and reports {#ts-analyses}

**An analysis is outdated.** The production has grown, makep.conf changed, or the method of the analysis changed in a
newer version of makep ([](#outdated)). `makep pipeline --outdated` redoes what is outdated, each analysis with the
same options as before.

**A number says "(no plateau)" or has a `*`.** Its error by blocks did not stabilise, and the error is a lower bound.
Look at the curve: a drift asks for a later `--range` or a longer run, jumps between states for a much longer run or
more replicas, and a flat series of a few tens of values is only too short to check
([](#errors-and-plateaus-theory)).

**The report misses an analysis.** Each chapter of the report is built on its own: if one fails, the report is still
written, and that chapter says what went wrong. Send that message when you ask for help.

## Asking for help {#ts-help}

Send the person who maintains makep:

- the command you ran and the folder (`pwd`),
- `01_build/review.txt` and `01_build/system.conf` if it is about the system,
- the `.out` of the job that failed and the lines of that folder in the log of makep (`makep site` says where that
  log is),
- the output of `makep status`.
