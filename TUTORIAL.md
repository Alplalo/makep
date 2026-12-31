# makep in one page: 4DST from the PDB to three replicas

4DST is KRAS (G12D) with a small molecule (9LI), a GTP analogue (GCP) and two Mg2+. The same steps work for any
protein. Everything runs from the folder of the project, on the login node of the cluster, with makep in your
`~/.bashrc` (`source <makep>/prog_bash/makep.bash`, where `<makep>` is the folder of makep). `-q gpu` and `-q cpu` are
the queues of `sites/example.conf`: give the ones of your site profile (`makep site` lists them), or put
`queue = <name>` in a `makep.conf` in the folder of the project and leave out `-q`.

## 1. Review: what will be simulated

```bash
mkdir kras && cd kras
makep system review 4DST -q cpu          # the PDB code (or a file: 4dst.pdb, 4dst.cif)
```

The job downloads what it needs (UniProt, the CCD of the ligands, OPM) to `00_source/` and writes
`01_build/review.txt` (what it found) and `01_build/system.conf` (its proposal). Read the front page of review.txt
and the numbered items of CHECK IN. Each item says which line of system.conf it is about:

- `!` a warning: decide it. In 4DST, A:1 is an expression tag (`remove = A:1`), the Mg2+ distances are unusual, and
  G12D is an engineered mutation (for the wild type, uncomment `# A:12 = GLY`).
- `?` a doubtful protonation state (a pKa within 1 of the pH). The ones near the ligands go first.
- `+` an optional addition (a missing copy, a ligand from a homologous structure).

`grep '^[!?+]' 01_build/review.txt` lists them. Change system.conf where you disagree. If you change what is built
(chains, mutations, ligands), `makep system review --again` recomputes the protonation on it.

## 2. Build, minimize, replicas

```bash
makep system build -q cpu                # 01_build/4dst.parm7 and .rst7 (9LI and GCP get AM1-BCC parameters)
makep min -q cpu                         # 02_min/ (it waits for the build)
makep replicas -n 3 -q gpu               # r1, r2, r3: equilibration (rN/eq) and production (rN/prod)
```

`makep min` can be given right after the build, and `makep replicas` right after the minimization: each waits for
the job before (the replicas need the build finished: they copy its topology). The build checks the topology
against system.conf (`makep system verify` does it again), the minimization checks the structure (rings pierced,
chiral centres inverted) and stops the replicas if something is wrong, and so does the equilibration.

## 3. Follow it

```bash
makep status                             # from any folder of the project: build, minimization, each replica
```

It says what is running, what failed and what to do next. `makep cancel` cancels the jobs of the folder you are in.

## 4. Analyses, report and comparison

```bash
makep pipeline -q cpu --jobs "rmsd ligand interactions sasa"      # in every replica, after its production
makep report                             # report_kras.html for the project, and one in each rN/prod
makep compare                            # the replicas against each other (comparison_*.html)
```

`makep help` lists every command and `makep submit-help JOB=ligand` the options of a job. Options you always want go
in `makep.conf` (`makep conf` writes a commented template).

## 5. When something fails, and how to ask for help

1. `makep status` first: it names the job that failed and its log.
2. Each job leaves `<job>_<jobid>.out` in its folder (`<job>.out` is the latest one). The last ERROR line says why.
3. If it is not clear, send the person who looks after makep in your group:
   - the command you ran and the folder (`pwd`),
   - `01_build/review.txt` and `01_build/system.conf` if it is about the system,
   - the `.out` of the job that failed and the lines of the log of makep about it (`makep site` says where it is).

Do not edit the files makep writes in `rN/eq` or `rN/prod` by hand without saying so: `makep replicas --redo`
starts a replica again from makep's inputs (it tells you which ones you had changed).
