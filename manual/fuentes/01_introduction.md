# Introduction {#introduction}

makep is a set of commands for running molecular dynamics with Amber on a SLURM cluster and for analysing them. It
was written for one cluster and runs on another one with a site profile ([](#install)). It takes a protein from a PDB entry (or a file) to a built and minimized system, to several
equilibrated replicas in production, to the analyses of each replica and the comparison between replicas, states and
projects. Every step is a job in the queue, and every step leaves a plain text file that says what it did.

makep does not hide Amber. It writes the same `tleap`, `sander`, `pmemd` and `cpptraj` inputs you would write by hand,
leaves them in the folder of each step, and tells you what it decided and why. What it adds is the bookkeeping: which
job waits for which, which files belong to which step, what is still running, what is out of date, and the checks that
catch a broken structure before it costs a week of GPU time.

## Who it is for {#who-it-is-for}

A group installs one copy of makep that everyone runs, so a fix
reaches everybody at once and the results of two people are comparable. The analyses and the
reports are written for people who run simulations of proteins, with or without ligands, metals and membranes, and
who need to know whether a result can be trusted (with its error, and whether the run has reached a plateau).

## How to use this manual {#how-to-use-this-manual}

- [](#getting-started) takes a protein from the PDB to three replicas in production. Read it first.
- [](#concepts) explains the pieces that every command shares: projects, states, replicas, makep.conf, queues, the
  metadata of each analysis and what "outdated" means.
- The chapters after it follow the life of a project: the system, the dynamics, the analyses, and the reports and
  comparisons.
- The appendices are the reference: every command with all its options, every analysis, the queues, the makep.conf
  template and the citations. They are generated from the code of makep, so they always say what the programs you are
  running do. The last one says how to install makep on another cluster ([](#install)).

In the examples, `$` is the prompt of the login node, `cpu` and `gpu` are the queues of `sites/example.conf` (`gpu`
for the equilibration and the production, which need a GPU), and `4dst` stands for the name of your system. Give the
queues of your site profile instead (`makep site` lists them). Options in square
brackets are optional.

> **Note.** Everything makep prints is in English and every file it writes is plain ASCII text, so it can be read on
> any terminal and pasted anywhere. The numbers in a report always come with their error, or with a mark that says why
> there is none.

## Starting makep {#starting-makep}

makep runs on the login node of the cluster. Once it is installed for the group ([](#install)), add one line to your
`~/.bashrc` and open a new terminal:

```bash
source <makep>/prog_bash/makep.bash
```

`<makep>` is the folder of makep.

This defines the `makep` command and its completion with the Tab key: `makep sub<Tab>` completes the command,
`makep submit-rmsd --<Tab>` lists its options, and options that take a file complete file names. Then:

```bash
$ makep help              # every command, in one screen
$ makep <command> -h      # the options of one command (makep prod -h, makep submit-ligand -h)
$ makep updates           # what changed in each version
$ makep                   # the interactive menu (the same as makep core)
```

makep is run from the folder of a simulation (or of a project), and what it does depends on that folder: the
commands find the topology, the restarts and the trajectories there. Nothing is read from or written to other folders,
except the ones you name.

## The workflow in one page {#the-workflow-in-one-page}

```text
makep system review 4dst.pdb -q cpu       01_build/review.txt and system.conf: what will be simulated (you edit it)
makep system build -q cpu                 01_build/: topology and coordinates (tleap), ligand and metal parameters
makep min -q cpu                          02_min/: minimization, and checks of the structure
makep replicas -n 3 -q gpu                r1, r2, r3: equilibration (rN/eq) and chained production (rN/prod)
makep pipeline --jobs "rmsd sasa ligand"  the analyses of every replica (they wait for the full trajectory)
makep status                              where everything stands, and what to run next
makep report                              one HTML with the build, the replicas and their analyses
makep compare                             the replicas side by side (and states, and projects)
```

`makep min` can be given as soon as the build is submitted, and `makep replicas` as soon as the minimization is: each
one waits for that job in the queue (the replicas need the build finished, because they copy its topology). Every
command can also be repeated: it continues from where the previous one stopped, or says that there is nothing to do.

## The folder of a project {#the-folder-of-a-project}

A project is a folder. Everything about one system lives in it, and every command of the workflow works from any
folder inside it:

```text
kras/                       the project: run everything from here (or from any folder below)
  4dst.pdb                  your PDB (never modified)
  00_source/                what the review downloaded or read: the PDB, UniProt, the ligands of the CCD
  makep.conf                (optional) your default options, for every replica
  measures.txt              (optional) the distances, angles and dihedrals of makep submit-measures
  01_build/                 review.txt, system.conf, the topology (4dst.parm7) and coordinates (4dst.rst7)
  02_min/                   the minimization (4dst_min2.rst)
  r1/eq  r1/prod            replica 1: its equilibration and its production (and its analyses, in prod)
  r2/eq  r2/prod  ...
  replicas.json             how each replica was made (seed, temperature, barostat, production)
  report_kras.html          makep report
```

With several states of the same system (protonation states, a mutant, two ligands), each state has its folder
(`01_build/N1H/`, `N1H/r1/prod`...) and the commands work on all of them or on the one you are in. Analyses always run
in the production folder of a replica, `rN/prod`.

## Getting help {#getting-help}

- `makep help` and `makep <command> -h`: the options as they are now. The appendices of this manual have the same
  text.
- `makep status`: where a simulation or a project stands, and the next command to run.
- `TUTORIAL.md` (its path is in `makep help`): the same as [](#getting-started), in one page.
- The log of each job (`<job>_<jobid>.out` in its folder, `min.out` for the minimization and `eq.out` for the
  equilibration): what it did, and the error if it failed.
- Problems that come up often, and what to do: [](#troubleshooting).
