# Getting started {#getting-started}

This chapter takes one system from the PDB to three replicas in production, its analyses and its report. The example is
4DST: KRAS with the G12D mutation, a small molecule (9LI), a GTP analogue (GCP) and two Mg2+. The same steps work for
any protein. Every command runs on the login node, from the folder of the project.

## Review: what will be simulated {#gs-review}

Make a folder for the project and ask makep to review the structure:

```bash
mkdir kras && cd kras
makep system review 4DST -q cpu          # a PDB code, or a file: 4dst.pdb, 4dst.cif
```

The review is a job in the queue. It downloads what it needs (the entry, its UniProt record, the chemical components
of its ligands, the orientation in the membrane from OPM if it is a membrane protein) to `00_source/`, and writes two
files in `01_build/`:

- `review.txt`: what it found, in plain words. The first page is a summary. The CHECK IN section lists, numbered, what
  you have to look at, and each item names the line of system.conf it is about.
- `system.conf`: its proposal of what to build, with every decision on one line and a comment that says why.

The items of CHECK IN start with a mark:

| Mark | Meaning |
| --- | --- |
| `!` | a warning: decide it (keep what makep proposes, or change the line) |
| `?` | a doubtful protonation state: the pKa of that residue is within 1 unit of the pH |
| `+` | an optional addition: a missing copy of a chain, a ligand from a homologous structure |

`grep '^[!?+]' 01_build/review.txt` lists them. In 4DST, residue A:1 is an expression tag (`remove = A:1`), the Mg2+
distances are unusual, and G12D is an engineered mutation (for the wild type, uncomment `# A:12 = GLY`). Change
system.conf wherever you disagree. If you change what is built (chains, removed residues, ligands, mutations), run
`makep system review --again`: it computes the protonation, the flips and the states again on what is built now,
with the same pH, and updates the lines and comments that makep wrote about what is built. What you wrote stays
([](#system-again)).

## Build, minimize and start the replicas {#gs-build}

```bash
makep system build -q cpu                # 01_build/4dst.parm7 and 4dst.rst7
makep min -q cpu                         # 02_min/ (it waits for the build)
makep replicas -n 3 -q gpu               # r1, r2, r3: equilibration (rN/eq) and production (rN/prod)
```

`makep min` can be given right after the build, and `makep replicas` right after the minimization: each job waits
in the queue for the one before. The replicas copy the topology of the build, so `makep replicas` needs the build
finished (it says so if it is still in the queue). The build makes
the parameters of the ligands first (9LI and GCP get AM1-BCC charges), runs tleap, and checks the topology against
system.conf. The minimization checks the structure (aromatic rings pierced by a bond, chiral centres that flipped)
and, if something is wrong, it stops and the replicas do not start. Each replica equilibrates with its own random
seed, checks its equilibration, and then starts its production on a GPU.

## Follow it {#gs-follow}

```bash
makep status                             # from any folder of the project
```

`makep status` says, for the build, the minimization and each replica, what is done, what is running, what failed and
why, and ends with a `Next:` line: the command to run next, or, while the build and the minimization wait in the
queue, that there is nothing to do until they finish. In the folder of one replica it also shows the chunks of
its production, how many nanoseconds there are and what each analysis covers. `makep queues` lists the jobs of the
group in the queue, and `makep cancel` lists the jobs submitted from the folder you are in and from the folders
below it (`makep cancel --yes` cancels them).

The production runs in blocks of 5 ns, chained so that each job uses about 20 hours of a GPU, until the 200 blocks of
the mdin (1 microsecond) are done. If a job stops, `makep prod` in the replica continues from the last finished block.

## Analyses, report and comparison {#gs-analyses}

When there is production to analyse (the analyses can run while it goes on, and you can repeat them later):

```bash
makep pipeline -q cpu --jobs "rmsd ligand interactions sasa"      # in every replica
makep report                             # one HTML for the project, and one per replica
makep compare                            # the replicas against each other
```

`makep pipeline` first joins the chunks of each production into one trajectory without water (`fulltraj`), and then
submits each analysis to wait for it. `makep report` writes `report_kras.html` in the project folder: the build, each
replica and each analysis, with an Overview chapter at the start. `makep compare` puts the replicas side by side.

Options you always want go in `makep.conf`: `makep conf` writes a commented template in the project folder, and every
command of every replica reads it ([](#makep-conf-files)).

## When something fails {#gs-fails}

1. Run `makep status` first: it names the job that failed and its error line. The results that were there before
   are still there: what a failed analysis leaves goes to a folder of its own ([](#jobs-and-the-queue)).
2. Every job leaves `<job>_<jobid>.out` and `.err` in its folder, except the minimization (`02_min/min.out`) and the
   equilibration (`rN/eq/eq.out`), which keep one log each. The last ERROR line of it says why it stopped.
3. If it is still not clear, send the person who maintains makep the command you ran and the folder (`pwd`), the
   `01_build/review.txt` and `01_build/system.conf` if it is about the system, and the `.out` of the job that failed
   with the lines of that folder in the log of makep (`makep site` says where that log is).

> **Note.** Do not edit by hand the files makep writes in `rN/eq` or `rN/prod` without saying so in your notes:
> `makep replicas --redo` starts a replica again from makep's own inputs, and it tells you which files you had
> changed.

[](#troubleshooting) has the problems that come up most often.
