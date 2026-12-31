# Building the system {#system}

Everything that goes into the topology and the starting coordinates of a project is decided in one file,
`01_build/system.conf`. makep writes a first version of it from the structure (the **review**), you read what the
review found and change what you disagree with, and the **build** turns the file into an Amber topology with tleap.
The two steps are separate on purpose: several proposals are choices that only you can make (which chains, which
ligands, which protonation state of a residue in the active site), and the review cannot know what you want to study.

```bash
$ mkdir kras && cd kras
$ makep system review 4DST -q cpu        # 01_build/review.txt and the proposal in 01_build/system.conf
$ less 01_build/review.txt               # what it found, and what you have to decide
$ vi 01_build/system.conf                # your decisions
$ makep system build -q cpu              # ligand parameters, then tleap: 01_build/4dst.parm7 and 4dst.rst7
$ makep system verify                    # the topology against what system.conf asked for
```

## The commands {#system-commands}

| Command | What it does | Where it runs |
| --- | --- | --- |
| `makep system review <pdb>` | checks the structure, writes review.txt and its proposal | a job (1 h, 2 CPUs) |
| `makep system params` | the parameters makep makes for ligands and metal sites | one or more jobs per ligand or site |
| `makep system build` | the topology and coordinates of each state | a job (4 h, 1 day with a membrane) |
| `makep system verify` | each built topology against what system.conf asks for | here, no queue |
| `makep system diff` | your changes to the proposal, and what changed since the build | here, no queue |
| `makep system export` | a .tar.gz with what is needed to reproduce the project | here, no queue |
| `makep system derive` | a child project from an equilibrated one, with another ligand | here, no queue |
| `makep system` | where the system stands, and the next command | here |

The review, params and build need a queue, from `-q` or from `queue =` in makep.conf ([](#makep-conf-files)).
`--here` runs them on the machine you are on, without SLURM: the review can run on the portal, but params and build
need Amber, which the portal does not have. Every command works from any folder of the project
([](#from-any-folder)). Each job leaves its log in `01_build/` (`system_review_<jobid>.out`,
`system_build_<jobid>.out`, `system_params_<ligand>_<jobid>.out`), and `system_review.out`, `system_build.out` and
`system_params_<ligand>.out` point to the latest of each.
All the options are in [](#ref-system).

`makep system` with no action is the place to start when you come back to a project: what the review found, each
state built or not (in yellow if something changed since its build), the jobs in the queue, the error of the last log,
and `Next:`.

## Reviewing a structure {#system-review}

```bash
$ makep system review 4dst.pdb -q cpu        # a file of the folder (PDB or mmCIF)
$ makep system review 4DST -q cpu            # a code: downloaded from the RCSB
$ makep system review -q cpu                 # the only .pdb or .cif of the folder
```

Run the first review in a new folder: it becomes the project. Your file is never modified: makep copies it to
`00_source/` and works in `01_build/`.

### What it reads and downloads {#system-review-sources}

The job on the node has no network, so the portal downloads first, to `00_source/`:

| File in `00_source/` | From | What for |
| --- | --- | --- |
| the structure | RCSB | when you give a code |
| `uniprot/<accession>.json` | UniProt | the real protein: its ends, sites, cofactors, oligomer, membrane topology |
| `ccd/<ID>.cif` | Chemical Component Dictionary | each ligand: atoms, bonds, charge, ideal geometry, stereocentres |
| `opm.json`, `opm_<code>.pdb`, `rcsb_<code>.json` | OPM, PDBTM | whether it is a membrane protein, and how it sits |
| `homologs.json`, `homologs/` | RCSB | metals, clusters and cofactors of homologous structures |
| `identity.json` | UniParc, RCSB, UniProt | the UniProt of each chain of a file without header |
| `pdb_coverage.json` | PDBe, RCSB | other structures of the protein with more of it resolved |
| `chembl/<ID>.json` | ChEMBL | measured affinities of each ligand on this protein |

It also writes `sequence.fasta` (each protein with the model under it) and `source.json`. Without network the review
goes on with the header of the file and says what it could not get. Nothing is downloaded twice, and a later review
with network fills in what is missing. `--uniprot A=P15207` names the UniProt of a chain whose sequence fits several
entries, and `--papers` also collects papers on the system from Europe PMC in `00_source/papers/`.

The review adapts to the kind of structure:

- **Experimental structures**: the header gives the assembly, the construct, the engineered mutations, the pH of the
  crystallization, the disulfides and the residues that were not observed. For an NMR ensemble the review proposes
  the representative conformer (or the one closest to the average) as `model = N`.
- **Predicted models** (AlphaFold, SWISS-MODEL, MODELLER, ColabFold): the B-factor is read as the confidence (pLDDT),
  disordered ends are offered for removal, and what the model lacks (the other copies of an oligomer, the metal of a
  structural site) is flagged with the command that adds it ([](#system-transplant)).
- **A file without header** (a frame of a simulation, a model made by hand): each chain is identified by its sequence.
- **A system that was already built** (tleap waters and counterions, MCPB.py residue names): the review writes
  `<name>_start.pdb` without water, ions and hydrogens, with standard residue names, and reviews that.

The residue names of the file have 1 to 5 characters: letters, digits, `+`, `-` and `_` (HIE, Na+, A1ABC). With any
other name makep says the file, the line and the name, and downloads and submits nothing: rename that residue. Atom
names are free. If the header gives as UniProt accession something that is not one, makep says so and identifies that
chain by its sequence.

### What it checks {#system-review-checks}

- **Chains and copies.** The biological assembly decides `chains`. When the assembly or UniProt needs copies that the
  file lacks (a dimer deposited as one chain, a predicted monomer of a tetramer), it is a warning: the missing copies
  decide what is simulated as much as the extra ones.
- **Ends, gaps and tags.** Unobserved residues, gaps, missing heavy atoms (tleap rebuilds them). Each chain end is
  compared with UniProt: an expression tag goes to `remove`, an end that is not an end of the protein gets a neutral
  cap in `caps`, and a real end stays charged. When the chain could only be matched to UniProt by similarity (a file
  without header, a designed protein), its extra end residues may be part of the protein: they are kept, and
  system.conf has a commented `# remove = ...` line that leaves them out. To use it, uncomment it in place of the
  `remove` line above it and add the caps that its comment gives.
- **Mutations.** An engineered mutation is simulated as it is in the structure, with a commented line in [mutations]
  that reverts it (`# A:12 = GLY`).
- **Modified amino acids.** SEP, TPO and PTR are built as they are. Others become their parent amino acid through
  [mutations], and MSE becomes MET (`mse_to_met`).
- **Two residues in one position.** If the sample has two amino acids in a position (microheterogeneity), the one with
  the highest occupancy is built, and a note names both.
- **Ligands.** Each HETATM is a ligand, a crystallization additive (proposed out), an ion or a water. HETATM in
  review.txt gives, for each ligand, its name, formula and charge in the CCD, its SMILES, the residues it touches, its
  parameters, the charge it will have and why, missing atoms, alternate positions and the affinities measured in
  ChEMBL. Incomplete copies go to `remove`.
- **Two ligands in the same place.** Two copies, or two different ligands or ions, modelled in one site (half or more
  of the heavy atoms of the smaller one within 1 Å of the same element of the other) cannot both be built. The one
  with the lower occupancy goes to `remove` (with the same occupancy, the one with fewer heavy atoms). If they are two
  different ligands, the item says how to build the other one: its key out of `remove`, the first one in, and
  `yes` for it in [ligands].
- **DNA and RNA.** makep system builds proteins with their ligands, not nucleic acids. The review says so when the
  file has them, and does not propose their nucleotides in `remove`.
- **UniProt sites.** Each binding site is occupied (by its ligand or an analogue) or empty. An empty cofactor or metal
  site is a warning in a predicted model and a note in an experimental structure.
- **Metals** ([](#system-metals)), **disulfides** (SG-SG up to 2.5 Å, or 3 Å when the header, UniProt or other copies
  declare it: a line in [bonds], the Cys become CYX) and **membrane** ([](#system-membrane)).
- **Crystal waters.** Buried waters (at most 5 % of their surface open) are kept with `crystal_waters = buried`: the
  solvent takes long to fill those cavities. Waters that bind a metal are kept with `metal_waters = yes`. Waters
  bridging a ligand and the protein that are not kept are listed in GOOD TO KNOW.

### Protonation {#system-protonation}

The review protonates the protein at a pH (`--ph`, 7 by default, or `--ph sample` for the pH of the crystallization
or of the NMR sample) with pdb2pqr, which uses PROPKA for the pKa and the hydrogen bond network for the tautomers. At
the same time it runs PROPKA with the ligands. A residue takes the state of its pKa without ligands, except in the
pocket of a ligand that is built (within 5 Å), where the pKa with ligands decides.

- A residue is **doubtful** (`?`) when its pKa is closer to the pH than `--pka-margin` (1 by default: the other state
  is at least 9 %), or when the pKa with ligands is on the other side of the pH.
- **Copies of the same protein** take the state of their average pKa, so that the noise of PROPKA does not build an
  asymmetric oligomer. Copies whose residues touch (the catalytic dyad of a dimer) are a pair and are not averaged.
- **Residues that bind a metal** take the state the metal implies (CYM, HID or HIE by the N that binds, LYN).
- **His tautomers and flips.** X-ray cannot tell the C from the N of a His ring, or the O from the N of an amide.
  The review scores each possibility by its hydrogen bonds with the protein, ligands, crystal waters and ions, and
  writes a line in [flips] when a turned side chain is clearly better.

[protonation] lists the His, the non-standard states, the doubtful ones, those that change with the ligands and the
catalytic residues of UniProt. A residue that is not there takes its standard state (charged Asp, Glu, Lys, Arg, and
HIE). Each line says why:

```ini
[protonation]
A:27 = HIE          # pKa 6.2 | doubtful: pKa within 1 of the pH | tautomer: HE2 to OE1 GLN A:25
A:54 = ASP          # pKa 5.1 | with ligands 5.2 | pocket of 9LI A:201
```

**The focus** is what you study. By default it is the ligands and metals, or the UniProt sites of the model when there
are none. The sugars of a glycosylation, Na+ and K+ are not in it, nor, in a membrane protein, the lipids and
detergents of the crystal: the Focus row of review.txt names them. To study one of them, or anything else, give it
with `--focus CLR` or `--focus 9LI,A:12,A:20-30`. What is within 10 Å of the focus goes first in review.txt.

**States of the fork.** A doubtful protonation near the focus cannot be decided by the review: the only way to know
whether it matters is to simulate both. So each one (up to 3, then the catalytic residues near the focus) is written
at the end of system.conf as a commented state with the other protonation:

```ini
# [state proposal]
# [state A95_HIP]
# [state A95_HIP: protonation]
# A:95 = HIP                      # proposed: HID, pKa 6.4
```

Remove the `#` to build them, or give `--fork` to the review to have them active. Each state is then simulated in its
own folder, and `makep compare` says whether the results depend on it ([](#results)).

### Reading review.txt {#system-review-txt}

The front page of review.txt has:

- **STRUCTURE**: the entry, method, resolution and assembly, the chains with their UniProt, the ligands, what is
  missing, the focus, waters and additives.
- **PROTEIN IN THE MODEL**: each protein as a bar along its UniProt sequence (`#` resolved, `-` in the construct but
  not resolved, `.` not in the construct), with what was cut off, added (a tag) or mutated.
- **CHECK IN system.conf**: one numbered item per decision, in the order of system.conf, with the section it is about
  and `see X`, the section of review.txt with the evidence. After `--again`, an item gives the value that system.conf
  has now and, if it is another one, what the review proposes.
- **NOT IN THE MODEL**: optional additions (an empty site, a cofactor of homologous structures) and the command that
  adds them.
- **GOOD TO KNOW**: notes that need no line in system.conf.

The details follow: STARTING STRUCTURE (for a `_start` or `_transplant` file), SOURCE, HOMOLOGS, MEMBRANE, CHAINS,
HETATM, METALS, DISULFIDES and PROTONATION. CHAINS says what the build does at each chain end and gap: which get an ACE
or NME cap, whether the caps that the PDB brings are used, and which caps could not be written and why. The left margin
marks what needs you:

| Mark | Meaning |
| --- | --- |
| `!` | a warning: read it and decide. Doing nothing builds the proposal |
| `?` | a doubtful protonation state |
| `+` | an optional addition |

```bash
$ grep '^[!?+]' 01_build/review.txt
```

Part of the CHECK IN of 4DST (KRAS G12D with an inhibitor, a GTP analogue and two Mg2+):

```text
!  1  [general]      remove = A:1: expression tag at the chain end (not part of the protein): A:1 SER         see SOURCE
   5  [parameters]   9LI = bcc: charge +1 at pH ~7 (+1 amine (N16, pKa ~9.4)). GCP = bcc: charge -4 at pH     see HETATM
                       ~7 (-4 phosphate (O2G O3G O2B O2A)). makep makes them from the CCD (makep system params, or build
                       first)
?  6  [protonation]  5 doubtful of 6: A:3 GLU 2.8, A:27 HIE 6.2, A:54 ASP 5.1 (5.2 with ligands),        see PROTONATION
                       A:95 HID 6.4, A:94 HID 6.1 (state, pKa). ...
!  9  [mutations]    G12D is an engineered mutation (A:12 is ASP, UniProt P01116-2 has GLY): the run is of    see SOURCE
                       the mutant. For the wild type, uncomment "# A:12 = GLY"
```

Go through the items in order: for each one, either the proposal is what you want, or you change the line it names. A
few `!` items say "Without a line for X in [...] the build does not go on": decisions the review cannot take for you
(a covalent group it cannot build, a metal bound by a backbone N). The build refuses until that line is there, and
when you build the proposal untouched it repeats its `!` items.

> **Note.** The proposal goes to system.conf only when there is none or it is still the untouched proposal of a
> previous review. If you edited system.conf, a new review writes `system_proposal.conf` instead: compare them
> (`diff system.conf system_proposal.conf`) and copy what you want.

### Changing what is built: --again {#system-again}

[protonation], [flips] and the states of the fork are computed on what the proposal builds. If you change what is
built (`pdb`, `model`, `chains`, `remove`, `crystal_ions`, [ligands] or [mutations]), they may no longer hold: a His
protonated next to a ligand you removed. `makep system` says so, and the build does not submit. Then:

```bash
$ makep system review --again -q cpu
```

`--again` computes those three parts again on what system.conf builds now, with the pH, method and focus of the review,
and takes everything from system.conf (no PDB, no [general] options). It also updates what makep wrote about what is
built:

- in [parameters], the line of a ligand that is no longer built is commented, the line of one that is built again
  becomes active, and the charge in the comment is computed again,
- the comments that makep wrote after `chains`, `remove`, `caps`, `crystal_waters` and `metal_waters`, and in [bonds],
  [ligands] and [mutations], say what is built now.

It changes no other value. Lines you set by hand in [protonation] and [flips] are kept (marked "set by you"), and so
are your own comments. A comment of makep that you changed is yours: it stays, and review.txt says that it may not
describe what is built now. In a project whose review.json has no record of the comments of makep, none is rewritten.

The previous file is saved as `system.conf.before_again`. review.txt starts with WHAT YOUR CHANGES CHANGED, and the rest
of it describes what system.conf builds now. To build without recomputing, `makep system build --as-is`: system.json and
methods.txt record it.

## system.conf {#system-conf}

system.conf is an ini file with one section per kind of decision. Residues are `chain:number` as in the PDB file (with
the insertion code, `L:14L`), and `A:20-30` is a range.

| Section | What its lines say | Example |
| --- | --- | --- |
| `[general]` | how the system is built | `water = opc` |
| `[ligands]` | which HETATM codes go in | `9LI = yes` |
| `[parameters]` | where the parameters of each ligand come from | `9LI = bcc` |
| `[protonation]` | the Amber state of a residue | `A:95 = HIP` |
| `[flips]` | a His ring or an amide turned 180° | `A:61 = yes` |
| `[bonds]` | extra tleap bonds (disulfides, covalent ligands) | `A:23@SG = A:87@SG` |
| `[metals]` | the model of each metal ion or cluster | `A:203 = nonbonded` |
| `[mutations]` | a residue changed to another amino acid | `A:12 = GLY` |
| `[state X]`, `[state X: <section>]` | a variant built in its own folder | `[state WT: mutations]` |
| `[derive]` | only in a child project ([](#system-derive)) | `clash_heavy = 2.2` |

The system.conf of 4DST after a few decisions:

```ini
[general]
pdb = 4dst.pdb
name = 4dst
force_field = ff19SB
water = opc
box = octahedron
buffer = 12.0
salt = 0.15
chains = all
remove = A:1                      # expression tag
caps = A:C
crystal_waters = buried
hmr = no

[ligands]
9LI = yes
GCP = yes
GOL = no                          # crystallization additive

[parameters]
9LI = bcc
GCP = bcc

[protonation]
A:95 = HIP                        # my decision: charged in the pocket

[metals]
A:203 = nonbonded 1264
A:208 = nonbonded 1264

[mutations]
A:12 = GLY                        # the wild type (then: makep system review --again)
```

> **Note.** A comment needs a space before the `#`. Without it the `#` and what follows are part of the value.

The [general] keys you change most are `name` (the prefix of the files and of the jobs), `force_field` and `water`
(ff19SB with OPC by default, ff14SB goes with TIP3P), `box` and `buffer` (the Å of water around the solute), `salt`
and `cation` (the ions neutralize and leave `salt` M away from the solute, SLTCAP), `chains`, `remove` and `caps`,
`crystal_waters` (`no`, `all`, `buried` or a distance in Å around the ligands and metals), `hmr` (for a production at
4 fs, `no` by default) and `membrane`. Each one is also an option of `makep system review` and `makep system build`
(`--water tip3p`): given to the review it goes into the proposal, given to the build it is written into system.conf
before building, so the file always says what was built. Their values and defaults are in [](#ref-system).

A few keys only exist in the file: `min_free` (side chains that also move in the first step of `makep min`, for those
that clash with a modified ligand), `ligand_order`, `resp_opt` and the keys of the metal sites. The review writes all
but `min_free` when they apply, with their meaning in the comment. The pH, the protonation method and the focus are
not in [general]: they only tell the review what to propose. Change them with a new review.

### States {#system-states}

A **state** is a variant built next to the others ([](#projects-states-replicas)): two protonations of a residue,
the wild type and a mutant, the holo and the apo form. `[state X]` declares it and can change [general] keys, and
`[state X: <section>]` changes lines of one section for that state. What a state does not say comes from the base:

```ini
[state WT]
[state WT: mutations]
A:12 = GLY

[state G12D]

[state apo]
[state apo: ligands]
9LI = no
```

Each state is built in its own folder (`01_build/WT/`) and has its own minimization and replicas. A `[state X: ...]`
section needs its `[state X]`, even an empty one, and with states in system.conf only the states are built. The
parameters makep makes for a ligand are the same in every state: if two states need different ones (two protonations
of a cofactor), give each its files in `[state X: parameters]`.

## Building {#system-build}

```bash
$ makep system build --dry-run           # what it would do: no queue, nothing written or submitted
$ makep system build -q cpu
```

Before submitting, the portal checks system.conf against the structure: states that do not fit a residue, ligands
without parameters, [bonds] between atoms that do not exist or are not built, decisions the review left open, a
membrane without an accepted orientation. If something is wrong nothing is submitted, and the message names the line.
Then it submits, each one waiting for the one before: the missing ligand parameters ([](#system-parameters)), the
missing metal sites ([](#system-metals)), and the build of each state. `makep min` can be given right after: it waits
for the build ([](#dynamics)).

In each state the build writes `system_clean.pdb` (the solute as tleap reads it: Amber names for the protonation
states, the mutations with the side chain atoms the two residues share, the caps, a TER at each chain end and gap,
residues numbered 1 to N), checks the protonation on that model ([](#system-protonation-check)), runs tleap
(solvation, then the ions by SLTCAP: crystal waters keep their place), applies HMR if asked, and verifies the topology
as `makep system verify` does. It writes system.json only if everything matches: a build without system.json is a
failed build, and `makep min` does not start from it. `makep status` then gives the output of that build
(`01_build/system_build_<jobid>.out`) and its error line. If the parameters of a ligand failed first, it names that job.

> **Note.** A build never leaves half a system: the previous one is moved to `previous_build/` and comes back if the
> new one fails (if SLURM stops the job for time or memory, it stays in `previous_build/`). An existing `.parm7` is
> not rebuilt without `--overwrite`, because the minimizations and replicas made from it would no longer match.

When system.conf or the parameters change after a build, `makep system` says what ("salt: 0.15 -> 0.1"). Adding a
state builds only the new one. `--state X` builds only X, and `--overwrite --state X` rebuilds it.

### What the build writes {#system-build-files}

In `01_build/`, or `01_build/<state>/`:

| File | What it is |
| --- | --- |
| `<name>.parm7`, `<name>.rst7` | the topology and the starting coordinates (`<name>_nohmr.parm7` too, with HMR) |
| `system_clean.pdb` | the solute as given to tleap |
| `numbering.txt` | each residue of the topology and its chain and number in your PDB |
| `leap.in`, `<name>_tleap.pdb` | the tleap input, and the whole system as tleap saved it |
| `system.json` | what was built, the sha256 of every input and output, versions, your decisions, the checks |
| `methods.txt` | a draft of the methods section |
| `protonation_check.txt` | the protonation recomputed on the built model |

> **Note.** `tleap -f leap.in` by hand overwrites the topology and places the ions elsewhere (at random). Rebuild with
> `makep system build --overwrite` instead.

### The protonation check {#system-protonation-check}

The review decides the protonation before your changes, without the mutations of a state and without the flips. So
the build runs pdb2pqr and PROPKA again on exactly what it builds, with the pH and method of the review, and compares.
It changes nothing: it writes `protonation_check.txt`, and `makep system`, `makep system diff` and methods.txt report
it. It stops a state before tleap (and before packmol, which can take a day) when:

- a residue that is not doubtful, mutated or set by you gets another charge on the built model,
- a His of [mutations] has no line in [protonation] (nobody decided its tautomer),
- a state inherits a state you set by hand in the base, and the model gives another charge near what the state
  changes (a His set to HIP next to the ATP, in the apo state).

The other states are built. Read `protonation_check.txt`, then:

```bash
$ makep system build -q cpu --apply-protonation-check      # write the states of the model in system.conf, build
$ makep system build -q cpu --keep-protonation             # keep the states as they are, as your decision
```

A ligand whose stereocentres do not match the molecule of its CCD code (its enantiomer, or another stereoisomer) is
reported in HETATM and in the log of the build, and `makep min` and `makep replicas` stop on it: fix the structure or
the code, or accept it with `--ignore-stereo-check` ([](#ref-min)).

### methods.txt {#system-methods}

Each build writes a draft of the methods: the structure and what was changed, the protonation (pH, method, the states
set by hand), the force field and water, the ligand parameters, the metal sites, the box, the ions, the membrane and
HMR, with numbered references ([](#references)). It describes what is in the topology, not what system.conf asked
for. `makep report` adds the protocol and the analyses in the methods of the project ([](#results)).

## Ligands {#system-ligands}

[ligands] has one line per HETATM code: `yes` builds every copy, `no` none. One copy is left out with `remove`
(`remove = B:325`), and the ions of the structure with `crystal_ions = no`. What `remove` leaves out wins: a ligand with
`yes` and all its copies in `remove` is not built (the build warns, and does not ask for its parameters or its bonds),
and the [metals] line of a metal in `remove` is not used. The CCD codes of unknown molecules (UNL, UNX) cannot be
parameterized: give the molecule its real name in the PDB.

### Parameters {#system-parameters}

```ini
[parameters]
9LI = bcc                         # charge +1 at pH ~7: +1 amine (N16, pKa ~9.4)
GCP = resp
FAD = parameters/FAD.lib parameters/FAD.frcmod
```

| Value | Meaning |
| --- | --- |
| files | your mol2, lib, off or prep and its frcmod, separated by spaces, relative to `01_build/` or absolute |
| `bcc` | AM1-BCC charges, made by makep with antechamber (minutes, 1 CPU) |
| `resp` | RESP charges, made by makep with Gaussian (HF/6-31G* ESP: hours, the CPUs of `[gaussian]` in the profile) |
| `mcpb` | a Fe-S cluster: its parameters come from its metal site |
| `missing` | nothing found: a ligand with `missing` is not built |

The review finds your files when they are called `<RES>.mol2` (or .lib, .off, .prep) with a `<RES>*.frcmod`, or are
in a folder `<RES>/`, in `01_build/`, the project folder, `parameters/` or a folder given with `--library`. Otherwise
it proposes `bcc`, or `missing` when makep cannot make them (a cofactor with a metal, a covalent ligand). The line of a
ligand proposed `no` is commented (`# GOL = missing  # only if [ligands] GOL = yes`): if you set it to `yes`, remove the
`#` or run `makep system review --again`, which does it.

makep starts from the CCD entry of the ligand, adds the hydrogens of its protonation at the pH of the review and
places them on the pose of the first copy. Each acidic or basic group is decided by its estimated pKa, and the comment
gives the charge and the groups. The AM1 calculation is a single point on that pose, and RESP optimizes only the
hydrogens (`resp_opt`): the charges are those of the bound conformation, not of a molecule folded in the gas phase. A
ligand that has all its hydrogens in the structure (a frame of a simulation) is made from them.

> **Note.** Check the charge in the comment. If that protonation is not the one you want, give your own files or, for
> a ligand with all its hydrogens, `X = bcc charge=-1`. The review also notes when published parameters exist (ATP,
> NAD, FAD, heme) and when the ligand is a non-hydrolysable analogue.

`makep system build` makes the missing parameters first, and `makep system params` makes them alone (`--ligand 9LI`,
`--overwrite` to remake them, `-c` for the CPUs of Gaussian). Each goes to `parameters/<RES>/` in the project folder:
`<RES>.mol2` and `<RES>.frcmod`, `<RES>_h.pdb` (the ligand with its hydrogens), `params.json` (method, charge, notes)
and `work/`. The log lists the terms parmchk2 took by analogy with a high penalty, by the atoms they fall on: look at
them for a ligand whose conformations matter. Parameters are made again only when their recipe changes.

### Poses and your own files {#system-poses}

- **A pose with other atom names** (from docking): its heavy atoms are matched with those of the CCD by their bonds
  and take the CCD names.
- **Your files with other atom names than the PDB**: the build matches the ligand with the file by their bonds and
  gives it the names of the file. It says so before submitting, and stops if the molecules differ or the match is
  ambiguous. verify then checks each name is on its atom.
- **A code that is another molecule in the CCD** (MOL, LIG): when less than half of its atoms have names of the CCD
  entry, that entry is not used. Give your own parameters, or the right code.

### Covalent ligands {#system-covalent}

A ligand bonded to the protein needs the parameters of its bound form, which makep does not make. Bound to the SG of a
Cys, the review proposes the bond in [bonds] (`A:25@SG = A:283@C44`) and `missing` in [parameters]: you give the
parameters of the ligand and the Cys as one molecule (capped with ACE and NME, the charges of the Cys fixed, a frcmod
with the terms across the bond), and the build names any term that is missing. Bound to anything else (a Ser, a Lys,
a glycan, a chromophore inside the chain), makep cannot build it. If it is not what you study it is proposed `no`. If
it is (the retinal of rhodopsin, the chromophore of GFP, an acyl-enzyme), its line is commented (`# RET = no`), a `!`
item says how such groups are usually parameterized, and the build waits for your decision.

## Metals {#system-metals}

The review lists each metal and cluster with what coordinates it (N, O and S within 2.8 Å), compares the distances
with the typical ones, and proposes a model in [metals]:

| Metal | Proposal |
| --- | --- |
| a Fe-S cluster (SF4, FES, F3S) | `mcpb`, the only model makep builds for a cluster |
| a transition metal bound by two or more residues (Zn, Fe, Cu, Mn, Co, Ni) | `mcpb` |
| Mg2+, Ca2+, a transition metal bound by fewer residues or without a 6-31G* basis (Pt, Pd, Cd, Hg) | `nonbonded` |
| Na+, K+, or a metal inside a cofactor (a heme) | no line |

The line of a site is its model with options:

```text
A:203 = nonbonded                 the ion with the Lennard-Jones parameters of Amber
A:203 = nonbonded 1264            with the 12-6-4 term of Li and Merz
A:262 = mcpb                      a bonded model made with MCPB.py
A:500 = mcpb charge=1             the reduced [4Fe-4S]+ (the default of SF4 is 2+)
A:262 = mcpb relax                GFN2-xTB relaxes the residues that bind it first
```

- **`nonbonded`**: the 12-6 ion of Amber. No QM, and the ion can exchange its ligands. A divalent ion bound to
  charged donors (a phosphate, a carboxylate) sits closer to them than it should.
- **`nonbonded 1264`**: adds the polarization by charged donors that the 12-6 ion lacks. It applies to every ion of
  that residue name (all their lines must say it), needs a water model with a 12-6-4 set (not SPC/Eb), and cannot go
  with an MCPB.py site in the same system.
- **`mcpb`**: the force constants of the bonds and angles of the metal come from the Hessian of a small QM model
  (Seminario), and the charges of the site from the electrostatic potential of a large one (RESP). The metal stays
  bound to the same donors during the run, with the equilibrium distances of the structure. The residues that bind
  it keep their standard names (CYM, HID, HIE), so the analyses see the same protein.

What you have to decide for each `mcpb` site:

- **The charge** (`charge=`): the oxidation state, fixed during the run. The default is that of the PDB code (FE is
  Fe3+, FE2 is Fe2+, SF4 is the resting [4Fe-4S]2+), which deposited structures do not always get right.
- **The multiplicity** (`multiplicity=`): high spin by default for 3d metals and clusters, low spin for 4d and 5d
  metals, Co(III), Ni(III) and a square-planar Ni2+. The real state of a Fe-S cluster is antiferromagnetic, which is
  not done here, and a lower multiplicity is refused on a site with several open-shell metals.
- **`relax`**: the review proposes it when the metal-donor distances are unusual. Without it, the bonded model keeps
  the distances of the structure, right or wrong.

> **Note.** Read METALS in review.txt for each site. When every donor is farther than typical, it may be another ion
> (a Na+, a water) or one of partial occupancy. An ion that binds no residue may come from the crystallization: a note
> says so and gives the `remove` that leaves it out. A metal bound by the N of the backbone gets no proposal, and the
> build waits for its line. An empty metal site (a predicted model without its Zn) is built empty unless you add the
> metal ([](#system-transplant)).

Metals that share a donor are one site (`A500`, or `A500_A501`), made by four jobs in `parameters/metal_A500/`: `prep`
(MCPB.py setup, and xTB with `relax`), `small` (optimization and frequencies), `large` (the electrostatic potential) and
`finish` (constants, charges and frcmod). `small` and `large` run Gaussian (the CPUs and the time of its section in the
site profile, `-c` changes the CPUs), and if they run out of time the same command goes on where they stopped. Gaussian,
ORCA and xTB come from the site profile ([](#install-profile)). The finish warns about a spin contamination, imaginary
frequencies, force constants at 0 and equilibrium distances far from the typical ones. The [general] keys of the sites
(`qm` to use ORCA, `mcpb_opt`, `mcpb_angles`, `mcpb_14`) have tested defaults, and their comments say what they do.

Crystal waters that coordinate a metal are kept (`metal_waters = yes`): a Mg2+ exchanges its inner-sphere waters in
microseconds, and without them a carboxylate takes their place in the minimization. After the build, `makep min` and
the equilibration check the core of each cluster, and the `metals` analysis follows each site along the run
([](#analyses)).

## Membranes {#system-membrane}

MEMBRANE in review.txt gives the evidence (UniProt, PDBTM, OPM, and, if UniProt places the protein in a membrane, the
reviewed proteins of its family) and its conclusion on top. An intermembrane space or the basement membrane of UniProt
is not a membrane here. For a protein whose place is the membrane the review writes `membrane = no` with a warning: it
never builds a bilayer on its own, because the lipids are your choice. One that is also found in water, such as a
cytoplasmic protein with a lipid anchor that is not in the model, is built in water without a warning, and MEMBRANE says
why.

**The orientation** comes from OPM: this structure if OPM has it, otherwise another structure of the protein or of its
family, superposed on the model. Each candidate is checked against the residues that are built and against UniProt
(the transmembrane segments in the core, each domain on its side), and ends up accepted (the bilayer can be built),
doubtful (not built, and MEMBRANE says why) or rejected. `01_build/membrane_position.pdb` shows the model oriented as
in OPM with the two planes of the membrane as DUM atoms: open it to see where the bilayer would go. In MEMBRANE,
`OPM sides` says on which side OPM puts the N-terminus, to check yourself when UniProt does not say.

**Building it**: write the lipids in `membrane`:

```ini
membrane = POPC
membrane = POPC:CHL1 3:1
membrane = POPE:POPOCL:POPI 33:36:31
```

The lipids are those of packmol-memgen, from Lipid21 (PC, PE, PG, PS and PA heads, sphingomyelins, CHL1) and
Lipid_ext (cardiolipins such as POPOCL, PI and its phosphates, other sterols). `packmol-memgen --available_lipids_all`
lists them, and MEMBRANE says which force field each of yours belongs to. With anionic lipids and `cation = Na+` the
build warns: K+, the cation of the cytoplasm, binds less to those heads.

The build places the protein as OPM says, packs the bilayer with packmol-memgen and solvates. The box is rectangular:
`box` is not used, `buffer` is the distance from the protein to the edge in the plane of the bilayer, and the water
over the lipids is at least 17.5 Å thick. Packing can take hours, so the build asks for a day, and a build that fails
after packmol reuses the packing. The equilibration and production then use semi-isotropic pressure coupling
([](#dynamics)). If the check of the minimization finds a ring pierced by a lipid tail, pack again with another seed:

```bash
$ makep system build -q cpu --overwrite --repack
```

## Homologs and transplants {#system-transplant}

The review searches the PDB for structures with at least 25 % identity to each chain, and places their metals,
inorganic clusters and cofactors on the model by superposing the backbone of each site (substrates and inhibitors are
your choice and are not considered). A placement counts if the site fits within 2 Å RMSD, the residues that bind a
metal are the same amino acids, and it does not clash with the backbone. What at least half of the structures of a
group have and the model lacks is a `+` item of NOT IN THE MODEL with the command to add it, and HOMOLOGS lists each
site with its structures, their identity and the RMSD of the site.

`--transplant` copies ligands from a structure that has them, superposed on their site, and the review works on the
result:

```bash
$ makep system review model.pdb --transplant SF4=8FSI SAM=8FSI -q cpu       # every copy in 8FSI
$ makep system review model.pdb --transplant SAM=8FSI:A -q cpu              # those bound to chain A of 8FSI
$ makep system review model.pdb --transplant SF4=8A6T:B:706 -q cpu          # one copy
$ makep system review model.pdb --transplant ZN=../with_zinc.pdb -q cpu     # from a file
$ makep system review model.pdb --transplant oligomer=3Q05 -q cpu           # the missing copies of a homo-oligomer
```

`oligomer=3Q05` builds the copies the model lacks from the biological assembly of that structure (`oligomer=3Q05:2`,
its assembly 2), with their ligands and crystal waters. The result is `<model>_transplant.pdb`, with heavy atoms only
and a REMARK that says what was done. Side chains that bind the metal in the template or clash take the rotamer of
the template, and Cys are turned towards their metal. Its warnings (clashes, a site unlike the template, donors that
cannot reach their metal, which means the site is not formed in the model) go to the front page of review.txt. The
file is not made again while the requests are the same, so you can retouch it by hand.

The review of the `_transplant.pdb` proposes [metals], the protonation of the residues that bind and [parameters], as
for any structure. When several additions are suggested, the front page of review.txt joins them in one command.
methods.txt says what was transplanted and from where.

## Checking, comparing and exporting {#system-verify}

### makep system verify {#system-verify-cmd}

```bash
$ makep system verify [--state WT]
```

verify compares each topology with what was asked for (system.conf, the structure and numbering.txt), not with what
the build wrote down. It is the check the build runs before writing system.json, and takes seconds on the portal: the
charges, the name and state of each residue, the mutations, every bond of [bonds] and of the metal sites, bonds
stretched in the starting coordinates, the ligands that go in and those that do not, the water model, the force field,
the box and its density, HMR, the ions, the crystal waters and the atom names of ligands given with your files. It
reports OK, notes and errors for each state, and whether system.conf changed since the build.

Two residues in the same place in the starting coordinates (two copies, two ligands, a crystal water inside a ligand)
are an error: leave one out with `remove` and build again. Two atoms closer than 1 Å in any other case are a note, since
the minimization pushes them apart. Look at them if one belongs to a tail, a loop or a side chain that was added.

### makep system diff {#system-diff}

`makep system diff` gives, for each state, what was **decided by hand** (what system.conf changes from the proposal
of the review: `[protonation] A:95: HID -> HIP`, `(none)` for a line the review did not write, `(removed)` for one you
deleted), what **changed since the build**, and the result of the protonation check. It is the list to keep in your
notes, or to send when someone looks at the system with you.

### makep system export {#system-export}

```bash
$ makep system export                    # <project>_export_<date>.tar.gz in the project folder
$ makep system export -o kras.tar.gz
```

export packs, from any folder of the project, what is needed to reproduce and check it: the structure and what the
review downloaded, system.conf, review.txt and the logs, the ligand and metal parameters, the topologies, the inputs
of the minimization, equilibration and production with their seeds, makep.conf, replicas.json and methods.txt.
Trajectories, outputs and analyses are left out. `MANIFEST.txt` lists each file with its sha256, the versions, the
seeds and the restraint files, and warns about anything it could not include.

## A child project: makep system derive {#system-derive}

To simulate a series of ligands in the same pocket, equilibrating each complex from scratch costs the same days every
time, and longer with a membrane. `makep system derive` makes a **child** project from an equilibrated **parent**:
each replica of the child starts from a frame of the same replica of the parent with the old ligand replaced by the
new one, so the water and the lipids do not have to settle again. The parent is not touched, and the child is a
project like any other.

```bash
$ makep system derive --from ../finasteride --export-frame          # the frame of r1, to dock on
$ mkdir dutasteride && cd dutasteride
$ makep system derive --from ../finasteride --replace-ligand NDX DUA --pose dua_pose.pdb
$ makep system build -q cpu               # the parameters of DUA, then the topology of the child
$ makep system verify                     # the environment unchanged, the box, the atoms, the charge
$ makep replicas -n 3 -q gpu              # each replica: localized minimization, relaxation, production
```

1. **The frame.** Each replica starts from the last finished production block of the same replica of the parent
   (`--frame 200`: the block that ends closest to 200 ns, `--replicas r1,r2`: some replicas). `--export-frame` writes
   the frame of the docking replica (the first, or `--docking-replica`) as `<name>_r1_frame.pdb`, with the protein,
   ligands, ions and lipids (`--waters 5` adds the waters within 5 Å of the old ligand).
2. **The pose.** Dock the new ligand in that frame without moving the protein, and give it with `--pose`, in the same
   coordinates. It can have its own atom names and hydrogens. makep does not place the ligand for you.
3. **The proposal.** derive writes `01_build/system.conf` (that of the parent, with the new ligand in [ligands] and
   [parameters], `bcc` unless `--parameters` says otherwise, and a [derive] section), and copies the topology and the
   restart of each replica of the parent to `00_source/parent/`.
4. **The build.** It keeps the topology of the parent and changes only the ligand, carried to each replica by
   superposing the old ligand there. Waters that clash with the new ligand are removed (the same number in every
   replica), and ions are added or removed far from the solute to keep the charge at 0. An ion or a lipid that
   clashes is an error that names it. Nothing is reimaged.
5. **The replicas.** `makep min` has nothing to do in a child. Each replica starts with a minimization where only the
   new ligand and its surroundings move, then four steps of NPT relaxation with decreasing restraints, then the
   production, with the temperature and protocol of the parent ([](#dynamics)).

> **Note.** derive checks that the old ligand is still in its site in the frame of every replica (its RMSD from the
> start of the parent with the pocket superposed, and the contacts it keeps). If it has left, the child would start
> from an unbound ligand, and derive stops: choose another frame or other replicas, or go on with `--allow-unbound`.

The numbers of the derivation (clash distances, the bulk, the pocket, the minimization and the relaxation) are
proposals written to [derive] in system.conf: change them there before the build or before the replicas. Their
meaning and defaults are in [](#ref-derive). A parent with states, one built from an mmCIF, or one whose old ligand is
covalent or part of a metal site cannot be derived from. `makep compare` with the parent says that each pair rN of
child and parent is a paired comparison, not two independent samples.
