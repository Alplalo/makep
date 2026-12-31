# Installing makep on a cluster {#install}

makep runs on the login node of a SLURM cluster and sends every step to the queue as a job. One copy serves a whole
group: everybody runs the same programs, and what changes from one cluster to another (the queues, the modules of the
nodes, the conda of the jobs) is in one file, the site profile. If makep is already installed for your group, you do not
need this appendix. makep also runs on one computer without SLURM ([](#install-local)), and on CPUs without a GPU
([](#install-engine)).

## What a cluster needs {#install-needs}

| Where | What |
| --- | --- |
| The login node | bash 4.2 or newer, GNU make, and the commands of SLURM: `sbatch`, `squeue` and `scancel`, and also
  `sinfo`, `sacct` and `sacctmgr` (the free CPUs and GPUs and the QOS limits of the menu, how the finished jobs ended,
  `makep site init` and `makep doctor`) |
| The nodes | Amber as a module of the site: `pmemd.cuda` on a GPU (the equilibration and the production), `pmemd`,
  `sander.MPI` with `mpirun` (the minimization), `cpptraj` and `MMPBSA.py` (the analyses), `tleap`, `antechamber` and
  `parmchk2` (the system). Without GPUs, or without the MPI version of Amber, other programs of Amber
  ([](#install-engine)). `rsync` |
| conda | Miniforge or any other conda. `install.sh` makes the environment with it, and installs Miniforge if there is
  none |
| Optional | GROMACS (pca and amb2gro), Gaussian 16 (RESP charges of the ligands and QM models of the metal sites,
  otherwise AM1-BCC charges), ORCA (QM models of the metal sites), xTB 6.7.1 with xtb-python (the relaxation of the
  metal sites), and `packmol-memgen` and `MCPB.py` of Amber (membranes and metals) |

## The steps {#install-steps}

`<makep>` stands for the folder of makep and `mycluster` for the name you give to the site.

**1. Copy makep** to a folder that every member of the group can read (a clone of its repository, or a copy). The path
of that folder cannot have spaces.

**2. Install it**, on the login node:

```bash
$ bash <makep>/install.sh
```

It says what it does in each step, and it does not change what is already there, so it can be run again:

- it looks for a conda (the one of the terminal, of your home or of a module of the cluster), or offers to install
  Miniforge in `<makep>/conda`
- it makes one conda environment in `<makep>/env` with the Python of makep and of its analyses, pdb2pqr, PROPKA and
  fpocket, and with AmberTools if there is no Amber. It takes a few minutes and about 3 GB. The commands of makep also
  run with this Python, so the one of the cluster can be older
- it writes the site profile, the same as `makep site init`: one queue per partition of `sinfo`, with its nodes, the
  CPUs of its biggest node, its GPUs and its time limit, the Amber and CUDA modules that `module avail` finds, and the
  memory per CPU of `scontrol show config`. The profile takes the name of the cluster, or the one you give (`bash
  <makep>/install.sh mycluster`)
- it asks before it adds the line that loads makep to your `~/.bashrc`
- it runs `makep doctor`, which says what is still missing

`--dry-run` says all of it and does nothing. Once makep is loaded, `makep install` is the same command, and
`makep install -h` has its options.

These are not in the environment, because of their licences or because each cluster has its own: `pmemd` and
`pmemd.cuda` of Amber (the dynamics on GPUs), Gaussian and ORCA. If the login node reaches the internet through a proxy,
conda needs it in `~/.condarc` (`proxy_servers`), and makep in the `https_proxy` variable of the terminal (`makep system
review` downloads from the PDB and UniProt).

**3. Load makep** in the terminals of the other people of the group. Each one adds this line to `~/.bashrc` and opens a
new terminal:

```bash
source <makep>/prog_bash/makep.bash
```

**4. The site profile** is `<makep>/sites/mycluster.conf`. The first profile of a copy of makep becomes its default one:
its name goes to `<makep>/sites/default`, which makep reads when `MAKEP_SITE` is not set. `makep site init` writes
another one (`./mycluster.conf` if that folder cannot be written, or where `--output` says) and never overwrites a
profile. By hand, without `install.sh`, the environment is `conda env create -f <makep>/environment.yml`, and `makep
site init mycluster` finds it.

**5. Fill in the profile**: open it and fill in the lines marked `FILL IN`, what makep could not find, such as a module
or the Python of the analyses, and delete the mark: `makep doctor` lists the lines that still have it. Check the rest,
and add what only you know: the group and the account, the folder where the jobs work, the nodes whose GPUs fail.
makep writes the QOS of a queue when SLURM refuses a job without one. The login node may not see the modules of the
nodes. Then the profile has the AmberTools of makep, without `pmemd`, and the job of `makep doctor -q <queue>` (step 7)
lists the ones with Amber: write one in `module amber`. [](#install-profile) has every key.

**6. Choose the profile**: with the first profile of the copy there is nothing to do (`sites/default` names it).
To use another one, or a profile of your own on a copy shared with others, set `MAKEP_SITE` in `~/.bashrc`, before
the line that loads makep, and open a new terminal:

```bash
export MAKEP_SITE=mycluster
source <makep>/prog_bash/makep.bash
```

**7. Check it**:

```bash
$ makep doctor                 # the profile, this machine, SLURM and the software
$ makep doctor -q cpu          # and a short job on a node of that queue
$ makep doctor -q gpu --gpu    # the same, with a GPU
```

Each `[FAIL]` line is something to fix, such as a queue without `module amber`. A `[warn]` line is something to look at.
When there is nothing to fix, the first command says that the second one is the next step. The job of `-q` leaves its
report in `makep_doctor_<jobid>.out` of the folder where you ran it. If it says that a node starts the jobs without HOME
or USER, the jobs of makep still run there (makep sets them), but tell the administrators of the cluster.

**8. Start**: take a protein through [](#getting-started).

`makep site` shows the profile in use, how it was chosen, its queues and where the log of makep goes. `makep doctor`,
`makep site` and `makep help` work on any machine. The other commands only run on the machine named by `host` in
the profile.

## On one computer, without SLURM {#install-local}

On a workstation, makep runs its jobs on the computer itself: `scheduler = local` in `[site]`. The steps are the same
as on a cluster, with two changes. In step 2, without `sinfo` (or with `--local`), `install.sh` writes a profile with
one queue, this computer: its CPUs, the GPUs that `nvidia-smi -L` lists and the Amber of the terminal. Without one, it
takes the AmberTools of the environment. AmberTools has no `pmemd`, and its `sander` uses one CPU, so it is enough to
prepare a system and to analyse a trajectory, but not for a long simulation. Without a GPU it also writes the program
of Amber that runs the dynamics on the CPUs ([](#install-engine)). In step 7, `makep doctor` checks the CPUs and the
GPUs of the profile and the programs of the dynamics against this computer instead of SLURM.

Each job goes to a queue of this computer, which starts it when the jobs it waits for have ended and it fits in the
CPUs and GPUs of the queue. A job with a GPU gets one of `gpus` alone (in `CUDA_VISIBLE_DEVICES`). A job that does not
fit yet keeps for itself only what it lacks, so a production that waits for the GPU does not hold back the analyses
that need only CPUs. The commands are those of a cluster:

- `-q` can be left out: every command uses the only queue of the profile
- the CPUs of a job are at most `cpus_per_node`: `makep min` takes 16 by default, or all of the queue if it has fewer
- `makep queues` lists the jobs of the queue, `makep cancel` stops them (a running job with all its processes, and the
  jobs that wait for it), and `makep status` says how the last job of each step ended. The next job starts when the
  processes of a cancelled one are gone, at most about 30 seconds later
- `--time` and `--mem` do not apply: a job runs until it ends

The queue is in `~/.makep/local/<computer>/`: one file per job, with its script, and the log of the program that starts
them. That program starts with the first job and ends when the queue is empty, so nothing is left running. After a
reboot, the jobs that were running end as FAILED (run their step again), and the ones that waited start with the next
`makep queues`, `makep status` or job sent.

## The site profile {#install-profile}

The profile is a text file of sections in square brackets and `key = value` lines. Lists are separated by spaces. The
keys that take several lines (lines of bash, options of `#SBATCH`) take one per line, below the key and indented. Lines
that start with `#` are comments. A section or a key that makep does not know is an error, so a typo does not go
unnoticed. `MAKEP_SITE` names a profile of `<makep>/sites/` (without `.conf`) or gives the path of a file. Without it,
makep uses the one named by `sites/default` (one line, written by `makep site init`). `sites/example.conf` is a
profile for a SLURM cluster with every key and what it does (the optional ones in comments).

### [site]

| Key | What it says |
| --- | --- |
| `name` | The name of the site |
| `scheduler` | Who runs the jobs: `slurm` (the default) or `local`, this computer without a scheduler ([](#install-local)) |
| `host` | The machine where makep runs (the login node): one name, several, or a pattern (`login*`). Without it, any |
| `group` | The start of the user names of the group: `makep queues` shows their jobs. Without it, your own jobs |
| `groups` | The groups that share the nodes (`makep queues <group>`). Without it, `group` |
| `account` | The SLURM account the jobs are charged to (`#SBATCH --account`). `makep queues` without a group shows the jobs of the account (`squeue -A`), and `makep doctor` checks that your user has it. Without it, the default account of each user. Not with `scheduler = local` |
| `default_qos` | The QOS level when none is given: one of the levels of the queues (`qos <level>`). Without it, the last one |
| `scratch` | The folder of the node where each job works. makep makes a folder of the job inside it, copies the results to the folder of the simulation at the end and deletes it. Without it, the `TMPDIR` of the node (or `/tmp`) |
| `scratch_per_job` | `yes` if `scratch` is already a folder of that job alone, which the scheduler deletes |
| `log` | The log of makep (who submitted what, and in which folder): a file (a relative path is in the folder of
  makep) or `off`. Without it, `~/.makep/makep.log` of each account. makep creates a shared log, and
  `makep_speeds.tsv` next to it, with the group of their folder and so that the group can write them. If one that was
  already there cannot be written, `makep doctor` says whose it is: that person runs `chmod g+w` on it |
| `mem_per_cpu_gb` | The GB per CPU that SLURM gives a job without `--mem` (`DefMemPerCPU`): makep never asks for less.
  Each job asks for the memory it needs, or for this if it is more. A queue can have its own (below) |
| `gpu_min_mem_gb` | The GB of `--mem` of a job with a GPU, at least (`pmemd.cuda` needs about 10) |

### [users] and [user names]

`allowed` in `[users]` lists the accounts that can run makep (without it, everyone). `[user names]` gives the name of
each account in the log (without it, the account).

### [queue name]

One section per queue, in the order of the menu (the first is queue 1). The name after `queue` is the one given with
`-q`.

| Key | What it says |
| --- | --- |
| `partition` | The partition of SLURM. In the local mode, not needed |
| `description` | What the queue is, for the menu |
| `auto_priority` | The order in which `auto` of the menu tries the queues: the lowest number first |
| `nodes` | The nodes of the partition: the free CPUs and GPUs of the menu are counted on them |
| `qos <level>` | The name in SLURM of a QOS level (`qos low`, `qos normal`), with `qos <level> cpus`, `qos <level> gpus` (what it gives to the group) and `qos <level> description`. The levels can have any names: they are what `--qos` and `qos =` of makep.conf take, and auto of the menu tries them in their order (the first one whose quota has room for the job, else the last). A queue without them asks for no QOS (SLURM gives the one of the account) |
| `module <program>` | The line that loads a program in the nodes: `module amber` (the same version for every step of a
  project), `module cuda`, `module gromacs`, and `module python`, the Python of the analyses (for example the line that
  activates the environment of `environment.yml`). `module amber` is needed: write it empty (`module amber =`) if Amber
  is already in the PATH of the nodes. Without `module python`, the analyses use the `python3` of the nodes, which needs
  numpy, scipy and matplotlib |
| `env <name>` | A conda environment of this queue, used instead of the one of `[software]` (an analysis with a GPU and the CUDA of these nodes) |
| `sbatch_extra` | More `#SBATCH` options for every job of the queue (the account to charge, a constraint), one per line |
| `gpu_exclude` | The nodes whose GPUs fail: the jobs with a GPU do not go there |
| `mem_per_cpu_gb`, `gpu_min_mem_gb` | The same keys of `[site]`, only for this queue. If its jobs run out of memory,
  raise them: some clusters give less than the programs use, or limit the virtual memory of a job (`makep doctor -q`
  says it), and a program with a GPU reserves more than it uses |
| `cpus_as` | `tasks` if SLURM refuses `--ntasks=1 --cpus-per-task=2` with a GPU and takes the same CPUs as tasks.
  `makep site init` and `makep doctor` find it with `sbatch --test-only`, which sends nothing |
| `gpu_request` | How a job asks for its GPU (`--gpus=1`, `--gres=gpu:a100:1`). Without it, `--gres=gpu:1` |
| `orca` | The lines of bash that prepare ORCA in the nodes of this queue |
| `time_limit` | The longest `--time` that SLURM accepts in this queue: `2-00:00:00`, `12:00:00` or `48h`. The QOS can
  allow less than the partition (`makep doctor` says it). Not `infinite`: for a partition without a limit, the
  longest time you want to ask for. Without it, one day |
| `cpus_per_node` | The CPUs of each node, of the biggest one if they differ (every job asks for one node). With SLURM it is required (`sinfo -p <partition> -o %c` gives it). In the local mode, the CPUs that the jobs use at the same time (without it, all of this computer) |
| `gpus` | Only in the local mode: the GPUs that the jobs use, by their number in `nvidia-smi -L`, one job each. Without it, none |
| `md_engine` | The program of Amber of the equilibration and the production in this queue: `pmemd.cuda` (on one GPU, the default), `pmemd.MPI` or `sander.MPI` (on the CPUs, with mpirun), `pmemd` or `sander` (on one CPU) ([](#install-engine)) |
| `md_cpus` | The MPI processes of `md_engine` `pmemd.MPI` or `sander.MPI`. Without it, 16, or `cpus_per_node` if it is less |
| `min_engine` | The program of the minimization: `sander.MPI` (with the CPUs of `makep min -c`, the default) or `sander` (on one CPU, an Amber without MPI) |
| `gpu_speed` | How fast the GPUs of this queue run the dynamics compared with the estimate of makep (1: about 78 ns/day for 100,000 atoms in a membrane or with a cutoff of 10 Å, 104 ns/day in water with 8 Å, at 2 fs). makep uses it for the time of a block and of the equilibration until 5 blocks are measured on the nodes of the queue ([](#install-speeds)). Without it, 1 |
| `default <job>` | The jobs that go to this queue when neither `-q` nor makep.conf gives one, with the reason, which makep says when it uses it (`default hydration = it reads the trajectories faster here`) |

### The engine of the dynamics {#install-engine}

makep runs the equilibration and the production with `pmemd.cuda` on one GPU, and the minimization with
`sander.MPI`. A queue without GPUs, or an Amber built without MPI, changes them with `md_engine` and `min_engine`:

```ini
[queue cpu]
partition = cpu
cpus_per_node = 64
md_engine = pmemd.MPI
md_cpus = 32
```

- `pmemd.MPI` is the fastest on CPUs, but it comes with the Amber of the license, not with AmberTools. `sander.MPI`
  and `sander` come with AmberTools. On CPUs a nanosecond takes much longer than on a GPU: plan short productions
  or many CPUs
- on the CPUs the equilibration asks for the time limit of the queue, and the production does not estimate the time
  of a block until one has run in the folder or 5 have run on the nodes of the queue with the same engine and
  processes ([](#install-speeds))
- with `sander` makep runs each input from a copy without the `&end` line before the restraint groups, which pmemd
  needs and sander does not read. The inputs in the folder are the same for every engine
- `makep doctor` checks the programs of the queue (and `mpirun` with an MPI engine), and `makep site init` explains
  `md_engine` in a partition without GPUs

### The measured speed of the nodes {#install-speeds}

Each finished block of `makep prod` leaves in `prod_blocks.txt` its node, its GPU and the engine of its queue, and in
its output how long it took, its atoms, its steps and its cutoff. `makep prod` and `makep status` write each block once
in `makep_speeds.tsv`, next to the log of makep (`MAKEP_SPEEDS=<file>` puts it elsewhere, `MAKEP_SPEEDS=off` turns it
off, and without a log there is none). If another makep is writing the file, the next `makep status` adds the block. A
block repeated on another node or with another engine counts apart. A block measured in the folder, or in a replica with
the same topology and `mdin`, always comes first.

The speed of a queue is the 10th percentile of its blocks (the slow nodes decide, so that a chain does not end with
blocks left), of those on its nodes with its engine, without the nodes of `gpu_exclude`. A queue has two speeds, because
a membrane runs slower for its atoms than a protein in water: one for water with the cutoff of 8 Å, and one for a
membrane or a cutoff of 10 Å. Each needs 5 blocks of its kind:

- With fewer than 5 of its kind and 5 or more of the other, makep uses those of the other on the safe side: the speed in
  water times 0.8 for a membrane (measured on an RTX 4090 and an RTX 3080: 0.83 and 0.87), and the speed of the
  membranes as it is for water. `makep prod` says that the blocks are of the other kind.
- With fewer than 5 of both, makep uses `gpu_speed` of the queue on the GPU, and nothing on the CPUs.
- The blocks of a membrane that ran with a cutoff of 8 Å or less are not used: makep runs membranes with 10 Å.

`makep site speeds` shows them by queue, node and GPU:

```
$ makep site speeds
The measured speed of the dynamics: 57 blocks of makep prod from 2026-12-14 to 2027-01-20, in
  /opt/makep/makep_speeds.tsv
...
Queue gpu (pmemd.cuda): 42 blocks
  node         GPU                          blocks   median slowest 10%
  gpu01        NVIDIA_GeForce_RTX_3080          15    x1.12       x1.05
  ...
  water with cut 8, 30 blocks: makep prod and the equilibration use x1.20 (the 10th percentile)
  a membrane or cut 10, 12 blocks: makep prod and the equilibration use x1.04 (the 10th percentile)
  To keep it without this file: gpu_speed = 1.04 in [queue gpu] of the profile (safe for both kinds)
```

### [software], [gaussian], [orca] and [xtb]

Gaussian, ORCA and xTB are optional. A section of them has all its keys. Without it, makep works without that program,
and what needs it is an error that says so before anything is submitted: a ligand with `resp` without `[gaussian]`, a
metal site with `qm = gaussian`, `orca` or `mixed` without the section of its program, or with `relax` without `[xtb]`.
The review proposes `bcc` for the ligands, which needs none of them.

| Section and key | What it says |
| --- | --- |
| `[software]` `miniforge` | The conda (Miniforge) of the jobs that activate an environment |
| `[software]` `env <name>` | A conda environment of the jobs: `env mol` is the one of `makep system` (pdb2pqr and PROPKA) |
| `[software]` `resp_module` | The line that loads the `resp` of the RESP fits, if it is not the one of `module amber` |
| `[software]` `fpocket_env` | The conda environment with fpocket 4 (`mdpocket`) of `makep submit-pockets` |
| `[gaussian]` `init`, `cpus`, `mem_gb`, `time` | The lines of bash that prepare Gaussian, and the CPUs, memory and time of its jobs (the RESP charges and the QM models of the metal sites) |
| `[orca]` `dir`, `cpus`, `mem_gb_per_cpu`, `time` | The folder of ORCA, and the processes, memory per process and time of its jobs (the QM models with `qm = orca` or `mixed`). Each queue that runs it also needs its `orca` lines |
| `[xtb]` `python`, `cpus`, `mem_gb`, `time` | The Python with xtb-python, and the CPUs, memory and time of its jobs (the relaxation of a metal site with `relax`) |

## Where makep writes {#install-writes}

makep writes in the folders of the simulations (each step in its own), in the folder where each job works on its node
(`scratch`), and in the log (`log` of `[site]`), with the measured speed of the blocks next to it ([](#install-speeds)).
`makep site init` also writes the new profile (and `sites/default`), and the local mode its queue in `~/.makep/local/`.
Nothing else is written, so the copy of makep can be read-only for the group.
