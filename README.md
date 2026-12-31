# makep

makep runs molecular dynamics of proteins with Amber on a SLURM cluster, or on one computer without SLURM, and analyses them. It takes a protein from a PDB entry or a file to a built and minimized system, to several equilibrated replicas in production, to the analyses of each replica and the comparison between replicas, states and projects. Every step is a job in the queue, and every step leaves a plain text file that says what it did and why.

makep does not hide Amber. It writes the same `tleap`, `sander`, `pmemd` and `cpptraj` inputs you would write by hand and leaves them in the folder of each step. What it adds is the bookkeeping (which job waits for which, what is still running, what is out of date) and the checks that catch a broken structure before it costs a week of GPU time.

## What it does

- **The system** (`makep system review` and `build`): chains, gaps, missing atoms, ligands, metals, disulfides and membranes from the PDB, with UniProt and OPM, and a proposal in `system.conf` with every decision written down. The protonation with PROPKA and pdb2pqr (with the ligands), the parameters of the ligands (AM1-BCC or RESP) and of the metal sites (MCPB.py), and tleap and packmol-memgen.
- **The dynamics**: the minimization, the equilibration of each replica with its own seeds, and the production in chained blocks that continue where they stopped, with checks of the structure between steps.
- **The analyses**: RMSD and RMSF, SASA, clustering, PCA and free energy landscapes, MM-GBSA, pockets, distances and angles, membranes, secondary structure, the ligand (pose, residence, native contacts), interactions, salt bridges and H bonds, metal sites, protonation states and hydration. Each number comes with its error, or a mark that says why there is none.
- **Status, reports and comparisons**: `makep status` says what is running, what failed and what to do next, `makep report` writes an HTML report of a replica or a project, and `makep compare` puts replicas and states side by side.

makep proposes and explains, and you decide: what it chose is always written down, and you can change it.

## Install

makep runs on the login node of a cluster, or on a Linux computer, with bash 4 and GNU make. One command installs the rest.

```bash
git clone https://github.com/Alplalo/makep.git
bash makep/install.sh        # --dry-run says what it would do. Then open a new terminal
makep doctor                 # what is there and what is still missing
```

`install.sh` makes one conda environment in the folder of makep, with the Python of the analyses, pdb2pqr, PROPKA and fpocket, and with AmberTools if there is no Amber. Then it writes the site profile and asks before it touches your `~/.bashrc`. The GPU dynamics need `pmemd.cuda`, which has its own licence and is not in conda, so it comes from the Amber of your cluster.

What changes from one cluster to another (the queues, their QOS, the modules of the nodes, the conda of the jobs) is in one file, the site profile (`sites/<name>.conf`). `install.sh` writes it from what SLURM says and marks what it could not find with `FILL IN`. `sites/example.conf` has every key with what it does, and the appendix "Installing makep on a cluster" of the manual has every step.

## Use it

```bash
mkdir kras && cd kras
makep system review 4DST -q cpu      # 01_build/review.txt and system.conf: read them, edit system.conf
makep system build -q cpu            # the topology
makep min -q cpu                     # the minimization (it waits for the build)
makep replicas -n 3 -q gpu           # r1, r2, r3: equilibration and production
makep status                         # how it is going, from any folder of the project
makep pipeline -q cpu --jobs "rmsd ligand interactions sasa"
makep report && makep compare
```

`cpu` and `gpu` are the queues of `sites/example.conf`. Use the ones of your profile (`makep site` lists them). `makep` alone opens a menu that asks for everything, `makep help` lists every command, and `makep submit-help JOB=ligand` the options of a job.

## Documentation

- [TUTORIAL.md](TUTORIAL.md): from the PDB to three replicas in one page.
- The user manual, in [HTML](manual/makep_manual.html) and [PDF](manual/makep_manual.pdf): every command, every analysis with the physics behind it, the site profile and the installation.

The program, its reports and the manual are in English. The comments in the code are in Spanish.

## Limits

I check makep against real structures and real runs, but it will still get things wrong. Read what it writes, above all `review.txt` before you build. If something looks odd, please open an issue.

Until now it has run on two clusters, and on the second one only with a small protein, so a new one will probably find something that I did not think of. Tell me and I will look at it.

## About

I'm Albert Plazas. I made makep for my own work and I hope it is useful for yours too. AI tools helped me keep the code easy to maintain, and any mistakes are mine.

If makep is useful to you, use it, change it and share it. The licence is the [AGPL 3](LICENSE), which means that if you pass on your own version, you share its code too. [NOTICE](NOTICE.md) says what comes from other programs and under which licence. If you use makep in your work, [CITATION.cff](CITATION.cff) says how to cite it, and `methods.txt`, which makep writes for each project, says which methods and programs to cite with it.
