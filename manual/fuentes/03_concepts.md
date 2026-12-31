# Concepts {#concepts}

This chapter explains the pieces that every command shares. The commands in the next chapters assume them.

## Projects, states and replicas {#projects-states-replicas}

A **project** is the folder of one system. `makep system review` makes it a project: it creates `01_build/` with the
`system.conf` that describes what is built. The name of the system (`name` in system.conf, proposed from the PDB) is
the prefix of its files (`4dst.parm7`, `4dst_min2.rst`) and of its jobs in the queue (`g_4dst_r1_prod`).

A **state** is a variant of the same system built and simulated side by side: two protonation states of a histidine,
a mutant, the apo form and the holo form. The review proposes states when it finds a decision that matters and that it
cannot take for you (a doubtful protonation near a ligand). Each state has its folder, `01_build/N1H/`,
`02_min/N1H/`, `N1H/r1/prod`, and `makep compare` compares the states with each other as well as the replicas of each
state.

A **replica** is one independent run of a state: the same minimized structure, its own random seed for the initial
velocities, its own equilibration (`rN/eq`) and its own production (`rN/prod`). Three replicas are the minimum to say
whether a result is a property of the system or of one trajectory. `replicas.json`, next to the replica folders, keeps
how each one was made (seed, temperature, barostat, the protocol, its production).

## Commands from any folder of a project {#from-any-folder}

`makep system`, `makep min` and `makep replicas` work on the whole project from any folder inside it. The other
commands do what makes sense where you are:

| Command | In the project folder | In `rN` | In `rN/prod` |
| --- | --- | --- | --- |
| `makep status` | the build, the minimization and every replica | that replica | that production and its analyses |
| `makep report` | the project (its HTML goes in the project folder) | that replica | that replica |
| `makep compare` | the replicas of the project | the replicas of the project | the replicas of the project |
| `makep pipeline`, `makep submit-<job>` | every replica | its production | that production |
| `makep prod` | every replica | its production | that production |

`makep compare` always writes its HTML in the project folder. In the folder of a state (`N1H/`), the commands stay
in that state. Where a command has nothing to do (`makep prod`
in `02_min/`), it says where to run it. `--replicas r1 r3` and `--state N1H` choose some replicas or states from the
project folder.

## Jobs and the queue {#jobs-and-the-queue}

Everything that computes is a SLURM job. makep writes its script in the folder where it runs (`envia_<job>.sh` for an
analysis, `sub_min.sh`, `sub_eq.sh`, `sub_prod.sh` and `sub_system.sh` for the rest) and submits it with `sbatch`. The
script loads the modules it needs (Amber 26, Python), copies the input to the scratch of the node, runs the program
there and copies the results back. Its log is `<job>_<jobid>.out` in the same folder (`min.out` and `eq.out` for the
minimization and the equilibration): read it when a job fails.

**When an analysis fails**, the results that were in the folder stay as they were. What the failed job left goes to a
folder with its number, `<results>.failed_<jobid>` (`ligand_results.failed_1234`), and `makep status` names it. The
next job of that analysis removes the folders of earlier failures. When only one ligand (or one PDB) fails in `ligand`,
`mmgbsa`, `cluster` or `rst2pdb`, the results of the others are saved and the job still ends as FAILED. A job that
cannot write its metadata (a full quota) also counts as failed. The exception is `fulltraj`, which copies what it has
also when it fails.

> **Note.** While a job copies its results there is a folder `.makep_new_<jobid>/`. If the node goes down in the middle
> of the copy it stays there, and you can delete it.

A job that needs another one waits for it with a SLURM dependency (`afterok`): `makep min` waits for the build, an
analysis waits for the full trajectory, the production waits for the equilibration. If the first job fails, the ones
that wait for it are cancelled instead of running on nothing. `--after JOBID` adds a dependency of your own (on a
production that is still running, for example).

`makep system build`, `makep min`, `makep replicas` and `makep prod` submit one at a time in each folder. If another
makep is submitting there (another terminal, or someone else in the group), yours submits nothing and says who it is,
on which machine and since when. Wait for it to end and run the command again. If that makep died, the folder is free
again 10 minutes later.

Every job has a time limit and a memory request. The defaults of each analysis are in [](#analysis-reference). They
are generous: most jobs use much less. When a job ends with TIMEOUT or OUT_OF_MEMORY, `makep status` says so and
proposes the same command with more (`--time 24h`, `--mem 32`). The time limit can never be more than the one of the
queue (one day in many clusters).

`makep queues` shows the jobs of the group in the queue. `makep cancel` lists the jobs of the folder you are in and
of the folders below it, and cancels them with `--yes`. It never touches the jobs of other folders.

## Queues and QOS {#queues-and-qos}

The queues are those of the site profile ([](#install-profile)). Those of `sites/example.conf`, the profile of the
examples of this manual:

@queues

`-q` chooses the queue of a command (`-q gpu`, `-q cpu`, or `-q 1`, `-q 2`). It can also go in makep.conf
(`queue = cpu`), for every command or in the section of one. Without either, makep says that the queue is missing.
The site profile can give a few analyses a queue of their own (`default <job> =` in its queue, for a queue that reads
the trajectories faster): makep says so when it uses it.

The **QOS** decides whose resources a job uses (a queue without QOS in the site profile asks for none). Its levels,
and their names, are those of the site profile (`makep submit-<job> -h` lists them). In the cluster where makep was
written, for example, `low` (the default) uses the free resources of the whole partition with less priority: jobs start soon when the
cluster is quiet and can wait when it is busy. `normal` uses the quota of the group, with more priority but a lower
limit. Give `--qos normal` (or `qos = normal`) when a job is urgent and the group quota has room.

> **Note.** The nodes whose GPUs fail (`gpu_exclude` in the site profile) never get a job that uses a GPU
> (equilibration, production). You do not have to do anything about it.

## makep.conf: your default options {#makep-conf-files}

Every option of every command can be given on the command line. The ones you always want can go in a `makep.conf`
instead, so the commands of a project use the same values without retyping them. `makep conf` writes a commented
template ([](#makep-conf)) in the project folder, or, if there is one already, shows what applies in the folder you
are in and from which file.

```ini
queue = cpu                    # every command that submits
qos = low

[rmsd]
range = 50%                    # only this job

[ligand]
max_frames = 4000
cutoff = 4.5

[prod]
temperature = 310
```

The keys before any section apply to every job that has that option. A section (`[rmsd]`, `[ligand]`, `[prod]`,
`[min]`...) applies only to that command, and wins over the general keys. A key is the name of the option without the
`--` and with `_` for `-` (`--max-frames` is `max_frames`). The
template lists every key with its section.
makep warns about a key it does not know, and about a key in the section of a job that does not use it.

makep.conf files cascade: one in the project folder applies to every replica, and one in a folder below it (a state,
`r2/prod`) changes only what it says, there. The closest one wins. A relative path in a makep.conf (`super_ref =
../crystal.pdb`) is relative to the folder of that makep.conf.

The order is always: **the command line, then the closest makep.conf, then the default**.

## Chunks, the full trajectory and the range {#trajectories}

The production writes one trajectory per block: the **chunks** (`4dst_md1.nc`, `4dst_md2.nc`...), with water and ions.
Most analyses do not read the chunks but the **full trajectory**, one file per replica (`4dst_mdfull.nc`) that
`makep submit-fulltraj` makes: the chunks in order, without water and ions (the strip mask, `--strip-mask`), with the
protein centred and fitted. It is much smaller and faster to read. `makep pipeline` makes it first and the analyses
wait for it. When the production grows, fulltraj adds only the new chunks.

A few analyses need the water, the ions or the lipids, and read the chunks directly: ligand, interactions, metals,
protonation and membrane do not wait for the full trajectory. hydration reads the chunks too, fitted to the full
trajectory, so it waits for it. They take every N-th frame (`--stride`), or as many frames as `--max-frames` allows,
spread over the run.

`--range` chooses the part of the run an analysis looks at:

| Range | Meaning |
| --- | --- |
| `all` | the whole run (the default of most analyses) |
| `50%` | the last half |
| `500-1100ns`, `500ns-` | from 500 to 1100 ns, from 500 ns to the end |
| `20000-40000` | frames 20000 to 40000 of the full trajectory |

The time of a frame comes from the outputs of Amber (the time step and how often a frame is written), so ns are
right also when the chunks were written with different settings.

## Metadata and outdated analyses {#outdated}

Every analysis leaves, next to its results, a small JSON with what it did: the trajectory and the frames it read,
the range, the stride, its options, the version of its method and the date. makep uses it in three ways:

- `makep status` says what each analysis covers ("rmsd: 0-480 ns") and whether it is **outdated**: the production has
  grown since, the options in makep.conf are no longer the ones it used, the method of the analysis has changed in a
  newer version of makep (status says what changed), or the time per frame is not the one of the run.
- `makep pipeline --outdated` redoes the analyses that are outdated, each one with the same options as the last time
  (the range, the stride, the ligand...), and rebuilds the full trajectory first if chunks are missing from it.
- `makep report` and `makep compare` say with which options and on which part of the run each number was computed.

Nothing is redone without you asking. An outdated analysis keeps its results until you run it again.

## Errors, plateaus and the equilibrated part {#errors-and-plateaus}

The frames of a trajectory are correlated: the standard deviation divided by the square root of the number of frames
underestimates the error of a mean. makep gives the means of most analyses with the **error of the mean by blocks**
(Flyvbjerg and Petersen 1989): the frames are grouped in blocks of growing size, and the error of the block means
grows until the blocks are longer than the correlation time and then stays flat, the **plateau**. That plateau is the
error. The protein RMSD and the SASA of the report give instead the deviation of the frames: how much the value
fluctuates, not how well its mean is known.

When the error does not reach a plateau, makep gives the largest block error as a lower bound and marks it ("(no
plateau)" or `*`, [](#res-errors)). The series may be too short for its correlation, too short to check, or drifting:
look at its curve. A value that does not fluctuate at all (a ligand that never leaves, an H bond at 100 %) has no
fluctuation to estimate an error from: it comes with no ± (or ± 0) and no mark, which does not make it certain.

The start of a production is still relaxing from the equilibration. `makep submit-rmsd` estimates from when the run is
**equilibrated** (the method of Chodera 2016: the start that leaves the most independent samples), from the RMSD of
the protein, the potential energy and, in NPT, the density. `makep status` and the report propose it as a range
(`range = 34.1ns-`) for the other analyses. It is only a proposal: no analysis changes its range unless you give it.
If the run only settles after half of it, makep says so and proposes nothing.

### The physics and the method {#errors-and-plateaus-theory}

**The question.** How well do you know a mean from a run, from which frame should you start counting, and is a
difference between two systems larger than the noise? It does not say whether the run visited every state that
matters: no error bar shows a state that no replica reached. `makep landscape` says whether the replicas explore the
same conformations ([](#res-landscape)).

**The idea.** Read a thermometer every second for a minute and you have sixty numbers but not sixty pieces of
information: the room cannot change that fast. Frames are the same. A 20 ns run saved every 5 ps has 4000 frames, but
of a loop that takes a nanosecond to move it holds only about ten independent looks. The error of a mean has to count
the looks, not the frames.

Block averaging counts them without a model of the motion. Cut the run into blocks, average each one and treat the
block averages as independent. Short blocks resemble their neighbours, so the error comes out too small. As the
blocks get longer it grows, until they no longer remember each other and it stops growing: that plateau is the error.

The start of a run still remembers the structure it came from, and the cut goes where the rest keeps the most
independent looks. And one run is one history. Its frames are like repeated readings of one sample, the replicas like
separate preparations from one stock: only the replicas say whether another run would give the same number.

**The physics.** For a quantity $a$ (a distance, a volume, an occupancy of 0 or 1) with mean $\bar{a}$ and standard
deviation $\sigma$ over the $n$ analysed frames,

$$
\sigma_{\bar{a}} = \sqrt{\frac{g \, \sigma^2}{n}} , \quad n_{\mathrm{eff}} = \frac{n}{g} , \quad
g = 1 + 2 \sum_{k \ge 1} \left( 1 - \frac{k}{n} \right) C(k)
$$

- $\sigma_{\bar{a}}$: the error of the mean, how much $\bar{a}$ changes from one run of the same length to another
- $C(k)$: the autocorrelation between frames $k$ apart, 1 at $k = 0$ and 0 once they have forgotten each other (the
  sum stops there)
- $g$: the statistical inefficiency, the frames per independent sample: 1 for independent frames (the textbook
  $\sigma / \sqrt{n}$), about $2\tau$ for a correlation that decays exponentially over $\tau$ frames
- $n_{\mathrm{eff}}$: the independent samples, also $(\sigma / \sigma_{\bar{a}})^2$

Block averaging (Flyvbjerg and Petersen 1989) gets $\sigma_{\bar{a}}$ without computing $C(k)$, from $M$ blocks of
$B$ frames:

$$
\sigma_B = \sqrt{\frac{1}{M (M - 1)} \sum_{j=1}^{M} \left( \bar{a}_j^{(B)} - \bar{a} \right)^2}
$$

- $\bar{a}_j^{(B)}$: the mean of block $j$
- $\sigma_B$: the error of the mean if the blocks were independent, and $\sigma_1$ the naive one (blocks of one frame)

$\sigma_B$ grows with $B$ and levels off at $\sigma_{\bar{a}}$, where $(\sigma_B / \sigma_1)^2 \approx g$. The plateau
is the first $B$ with $B^3 > 2 n (\sigma_B / \sigma_1)^4$ (Lee et al. 2011), about 6 times $g$ with 100 independent
samples. It balances the bias of short blocks against the noise of few blocks: it does not test that the curve is
flat.

The equilibrated part (Chodera 2016) starts where the most independent samples are left after it:

$$
t_{\mathrm{eq}} = \operatorname*{arg\,max}_{t_0} \frac{n - t_0 + 1}{g(t_0)}
$$

- $t_0$: a candidate start among the $n$ values of the series, and $g(t_0)$ the statistical inefficiency of the rest

Keeping the relaxation in makes the series look slow ($g$ grows), and cutting more leaves fewer values. The method
assumes one relaxation followed by a stationary series, and returns a start for any series, also for one that never
settles.

Each replica gives one number, its mean, and $R$ replicas their mean $\bar{x}$ and standard deviation $s$ (with
$R - 1$). The difference between a group $G$ and the reference gets the half width $h$ of its 95 % interval from
Welch's $t$ (Welch 1947), which does not assume that both scatter the same:

$$
h = t_{0.975,\nu} \, \sqrt{\frac{s_G^2}{R_G} + \frac{s_{\mathrm{ref}}^2}{R_{\mathrm{ref}}}}
$$

- $s_G$, $R_G$, $s_{\mathrm{ref}}$, $R_{\mathrm{ref}}$: $s$ and $R$ of the group and of the reference
- $t_{0.975,\nu}$: the quantile of Student's $t$ for the degrees of freedom $\nu$ of Welch, from the smaller of
  $R_G - 1$ and $R_{\mathrm{ref}} - 1$ to their sum: 4.30 for $\nu = 2$, 2.78 for $\nu = 4$, 1.96 for many

**In makep.**

- **Blocks of 1, 2, 4, 8... frames, down to 8 to 15 blocks, and never below $\sigma_1$.** With fewer blocks
  $\sigma_B$ is too noisy (its own error is about $1 / \sqrt{2(M - 1)}$, 20 to 27 % here: read an error to one
  significant figure), and a positive correlation only raises the error. With no plateau, the error is the largest
  $\sigma_B$, marked as a lower bound ([](#res-errors)).
- **On the means you report**: measures, secondary structure, membrane, pockets, the occupancies of interactions and
  bridges, the native contacts of a ligand and the ΔG of MM-GBSA. The protein RMSD and the SASA of the report give
  the deviation of the frames instead, how much the value fluctuates (`makep compare` gives the SASA with its block
  error).
- **The equilibrated part from three global series**: the protein RMSD (the structure), the potential energy (the
  whole system) and the density (the box, only in NPT, not in the default NVT production). The RMSD is read over the
  range of the rmsd analysis, the energy and the density over the whole production. A side chain or a ligand can
  still be relaxing after the start: its own error mark is the check.
- **The latest start, rounded up to 0.1 ns, and none past the middle of its series.** On a protein that passes
  through several states the method returns the last flat stretch, which would leave most of the run out
  ([](#ana-equilibrated)).
- **One value per replica in `makep compare`**, because the replicas are independent and the frames of one run are
  not. Mean rows give $\bar{x} \pm s$ ($\pm s / \sqrt{R}$ in MM-GBSA, as the label says) and Δ rows the difference
  $\pm h$, in bold when larger than $h$ ([](#res-compare-groups)). There is no $h$ without two replicas in each group.

**Assumptions and limits.**

- **A small error is not a converged number.** It measures the noise around the states the run visited. A run
  trapped in one basin gives a tight error, and replicas that start from the same minimized structure can share the
  trap (Grossfield et al. 2018 review how to check the sampling).
- **A plateau is necessary, not sufficient.** In tests with 10 to 50 independent samples, the few series that reach
  one by chance give a quarter to four fifths of the true error. Trust it when $(\sigma / \sigma_{\bar{a}})^2$ is
  some 100 or more.
- **With "(no plateau)", look at the curve.** A drift means the run has not settled: a later `--range` or a longer
  run. Jumps between levels need a much longer run or more replicas. A flat series of fewer than 64 values is only
  short (the criterion often fails there even for independent values). A stationary series that is too short gives
  some 60 to 90 % of the true error (with 10 to 25 independent samples).
- **A value that never changes** (an H bond at 100 %) has no fluctuation to estimate an error from: no ± (or ± 0) and
  no mark. An event never seen can still have a probability of up to $3 / n_{\mathrm{eff}}$ (95 % confidence).
- **The correlation time is that of the slowest motion that changes the quantity**: a rotamer (picoseconds to
  nanoseconds), a loop (nanoseconds to microseconds), a domain (microseconds and more). A distance across a hinge
  needs far more run than the SASA of an exposed residue.
- **Three replicas say little.** The 95 % interval of their mean is $\pm 2.5 \, s$. Two groups need a difference of
  about $2.3 \, s$ to come out in bold with three replicas each, $1.5 \, s$ with five, $0.9 \, s$ with ten.
- **Every Δ has its own 95 % interval**, with no correction for how many are read: of 20 quantities that do not
  change, one comes out in bold by chance. The RMSF grows with the time analysed: compare it over the same range.

**Cost.** What costs is the sampling: halving an error takes four times the independent samples, four times the run
or the replicas. The computation is negligible: the block error of 200 000 values takes under a second, and the
equilibrated part of 100 000 values about 2 s.

**References.**

- Flyvbjerg H., Petersen H. G. Error estimates on averages of correlated data. J. Chem. Phys. 1989, 91, 461-466.
- Lee R. M., Conduit G. J., Nemec N., Lopez Rios P., Drummond N. D. Strategies for improving the efficiency of quantum
  Monte Carlo calculations. Phys. Rev. E 2011, 83, 066706.
- Chodera J. D. A simple method for automated equilibration detection in molecular simulations. J. Chem. Theory
  Comput. 2016, 12, 1799-1805.
- Welch B. L. The generalization of Student's problem when several different population variances are involved.
  Biometrika 1947, 34, 28-35.
- Grossfield A., Patrone P. N., Roe D. R., Schultz A. J., Siderius D. W., Zuckerman D. M. Best practices for
  quantification of uncertainty and sampling quality in molecular simulations. Living J. Comput. Mol. Sci. 2018, 1,
  5067.

## The code fingerprint {#fingerprint}

There is no version control on the cluster: the programs are copied by hand to the shared folder of the group. To
know which copy of makep produced a result, every review, build and analysis writes in its metadata a **fingerprint**
of the code that ran: the first 12 characters of a hash of all the programs of makep. Two results with the same
fingerprint were made by the same code. `methods.txt` and `makep system export` include it too.
