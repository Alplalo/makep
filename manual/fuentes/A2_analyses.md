# Analysis reference {#analysis-reference}

Every analysis is a job: `makep submit-<job>` submits it in the folder of a production (or in every replica, from the
folder of the project), and `makep pipeline --jobs "..."` submits several, each one waiting for what it needs. Its
time limit and memory are the ones below unless you give `--time` and `--mem` (or `time` and `mem` in its section of
makep.conf).

@analyses

## Options of every analysis {#common-options}

These options are the same in every `makep submit-<job>` (and `--cpus`, `--time` and `--mem`, with the
default of each job, are in its table).

@common_options

## makep submit-fulltraj {#ref-fulltraj}

@options submit-fulltraj

## makep submit-rst2pdb {#ref-rst2pdb}

@options submit-rst2pdb

## makep submit-rmsd {#ref-rmsd}

@options submit-rmsd

## makep submit-sasa {#ref-sasa}

@options submit-sasa

## makep submit-cluster {#ref-cluster}

@options submit-cluster

## makep submit-pca {#ref-pca}

@options submit-pca

## makep submit-amb2gro {#ref-amb2gro}

@options submit-amb2gro

## makep submit-pockets {#ref-pockets}

@options submit-pockets

## makep submit-mmgbsa {#ref-mmgbsa}

@options submit-mmgbsa

## makep submit-measures {#ref-measures}

@options submit-measures

## makep submit-membrane {#ref-membrane}

@options submit-membrane

## makep submit-secstruct {#ref-secstruct}

@options submit-secstruct

## makep submit-ligand {#ref-ligand}

@options submit-ligand

## makep submit-bridges {#ref-bridges}

@options submit-bridges

## makep submit-metals {#ref-metals}

@options submit-metals

## makep submit-interactions {#ref-interactions}

@options submit-interactions

## makep submit-protonation {#ref-protonation}

@options submit-protonation

## makep submit-hydration {#ref-hydration}

@options submit-hydration
