# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later
# Raíz del proyecto: carpeta donde está este Makefile (funciona con make -f /ruta/Makefile)
PROG_ROOT := $(patsubst %/,%,$(dir $(realpath $(firstword $(MAKEFILE_LIST)))))

# El Python de makep, como _makep_python (prog_bash/perfil.sh): MAKEP_PYTHON, el de makep install (env/) o el del PATH
PYTHON := $(or $(MAKEP_PYTHON),$(wildcard $(PROG_ROOT)/env/bin/python3),python3)

# Comando por defecto
.DEFAULT_GOAL := core

# Todos los comandos son .PHONY: si no, en una carpeta con un fichero o carpeta del mismo nombre (rN/ tiene prod/)
# make lo daba por hecho ("make: 'prod' is up to date") y no hacía nada
COMANDOS := core queues conf report compare landscape status updates pipeline system min replicas prod \
	cancel submit-help help doctor install site
.PHONY: $(COMANDOS)

# Las colas de los ejemplos de makep help: la primera y la segunda del perfil de sitio (con una sola, esa en los dos).
# Se leen una vez y solo si se usan (la ayuda): antes estaban escritos a mano
COLAS_PERFIL = bash -c 'source "$(PROG_ROOT)/prog_bash/perfil.sh" && _makep_colas_perfil'
COLA_1 = $(eval COLA_1 := $(shell $(COLAS_PERFIL) | sed -n 1p))$(COLA_1)
COLA_2 = $(eval COLA_2 := $(or $(shell $(COLAS_PERFIL) | sed -n 2p),$(COLA_1)))$(COLA_2)
# El QOS de los ejemplos: un nivel del perfil que no es el de por defecto (en el clúster de origen, normal). Nada sin
# dos niveles
QOS_PERFIL = bash -c 'source "$(PROG_ROOT)/prog_bash/perfil.sh" && _makep_qos_ejemplo'
QOS_EJEMPLO = $(eval QOS_EJEMPLO := $(shell $(QOS_PERFIL)))$(QOS_EJEMPLO)
# La cola de hydration sin -q y su porqué ("default hydration" de una [queue] del perfil). Antes, el clúster de origen
# escrito aquí
HIDRATACION_PERFIL = bash -c 'source "$(PROG_ROOT)/prog_bash/perfil.sh" && _makep_cola_propia hydration'
HIDRATACION_COLA = $(eval HIDRATACION_COLA := $(shell $(HIDRATACION_PERFIL)))$(HIDRATACION_COLA)

# Lo que va detrás del comando (makep compare r1/prod r2/prod, makep queues lab) también son objetivos de make: con
# una regla vacía y .PHONY no dice nada (con la regla comodín de abajo, una carpeta que existe salía como
# "make: 'r1/prod' is up to date")
DETRAS := $(filter-out $(COMANDOS),$(wordlist 2,$(words $(MAKECMDGOALS)),$(MAKECMDGOALS)))
ifneq ($(DETRAS),)
.PHONY: $(DETRAS)
$(DETRAS): ; @:
endif

core:
	@$(PYTHON) $(PROG_ROOT)/core_37/core.py

# Jobs del grupo en las colas (antes "makep colas": makep.bash traduce los nombres antiguos)
queues:
	@bash $(PROG_ROOT)/prog_bash/colas.sh $(word 2,$(MAKECMDGOALS))

# makep.conf de la carpeta: crea una plantilla o muestra lo que se aplica
conf:
	@$(PYTHON) $(PROG_ROOT)/core_37/modulos/sim_config.py

# Informe HTML (un solo fichero) con el estado y los resultados de esta carpeta
report:
	@$(PYTHON) $(PROG_ROOT)/core_37/report.py

# Compara réplicas: makep compare R1/dyn R2/dyn ... (sin carpetas: busca las que tengan resultados de algún análisis)
compare:
	@$(PYTHON) $(PROG_ROOT)/core_37/compare.py $(DETRAS) $(ARGS)

# El mapa conformacional común de varias réplicas, estados o proyectos (un job con todas): makep landscape [carpetas]
# -q cpu. Sin carpetas, las réplicas del proyecto. Sin cola, qué entraría y lo que dice el que ya está hecho
landscape:
	@$(PYTHON) $(PROG_ROOT)/core_37/landscape.py $(DETRAS) $(SUBMIT_OPTS)

status:
	@$(PYTHON) $(PROG_ROOT)/core_37/status.py

# Los jobs de esta carpeta y de las de debajo: los lista, y con --yes los cancela (makep cancel 123 124 --yes)
cancel:
	@$(PYTHON) $(PROG_ROOT)/core_37/cancelar.py $(DETRAS) $(ARGS)

updates:
	@cat $(PROG_ROOT)/core_37/updates.txt

# Qué hay y qué falta para usar makep aquí (el perfil, esta máquina, las colas frente a SLURM, el software); con -q,
# además un job que mira los nodos de esa cola. makep.bash lo llama sin make y en cualquier máquina
doctor:
	@$(PYTHON) $(PROG_ROOT)/core_37/doctor.py $(if $(QUEUE),--queue $(QUEUE)) $(if $(QOS),--qos $(QOS)) $(ARGS)

# El entorno de conda de makep (env/), el perfil de sitio y ~/.bashrc, y makep doctor. makep.bash lo llama sin make y
# en cualquier máquina
install:
	@bash $(PROG_ROOT)/install.sh $(DETRAS) $(ARGS)

# El perfil de sitio que se usa, o uno nuevo para este cluster desde sinfo: makep site init <nombre>, o la velocidad
# medida de la dinámica en cada nodo y GPU: makep site speeds. makep.bash lo llama sin make y en cualquier máquina
site:
	@$(PYTHON) $(PROG_ROOT)/core_37/perfil_sitio.py $(DETRAS) $(ARGS)

# Submit jobs via CLI (no interactivo: nunca pregunta nada)
# Variables: QUEUE (obligatoria salvo que esté en makep.conf o el job tenga la suya: "cola" de JOBS_CONFIG),
# QOS=<nivel de qos del perfil> (default_qos), CPUS=N, AFTER=JOBID, ARGS="opciones extra del job"
# La función makep (prog_bash/makep.bash) traduce "-q cpu --stride 10" a estas variables
SUBMIT = @$(PYTHON) $(PROG_ROOT)/core_37/submit_job.py
SUBMIT_OPTS = $(if $(QUEUE),--queue $(QUEUE)) $(if $(QOS),--qos $(QOS)) $(if $(CPUS),--cpus $(CPUS)) $(if $(AFTER),--after $(AFTER)) $(ARGS)

# makep submit-<job>: cualquier job de JOBS_CONFIG (core_37/modulos/config.py), con "-" en vez de "_"
# (submit-un-job -> un_job). Un job nuevo no hace falta añadirlo aquí
submit-%:
	$(SUBMIT) $(subst -,_,$*) $(SUBMIT_OPTS)

# Varios jobs encadenados: los análisis esperan a fulltraj (pca a amb2gro)
# makep pipeline QUEUE=cpu [JOBS="fulltraj rmsd sasa ligand"] [QOS=low] [AFTER=JOBID]
pipeline:
	$(SUBMIT) pipeline $(if $(QUEUE),--queue $(QUEUE)) $(if $(QOS),--qos $(QOS)) $(if $(JOBS),--jobs $(JOBS)) $(if $(AFTER),--after $(AFTER)) $(ARGS)

# Montar el sistema desde un PDB: makep system review 9mqy.pdb -q cpu / makep system build -q cpu
# (antes "makep sistema revisar/montar": siguen valiendo)
system:
	@$(PYTHON) $(PROG_ROOT)/core_37/sistema.py $(if $(QUEUE),--queue $(QUEUE)) $(if $(QOS),--qos $(QOS)) $(if $(CPUS),--cpus $(CPUS)) $(ARGS)

# Minimización del sistema de 01_build en 02_min (espera al build si sigue en cola): makep min -q cpu
min:
	@$(PYTHON) $(PROG_ROOT)/core_37/minimizacion.py $(SUBMIT_OPTS)

# Réplicas del sistema (r1, r2...): misma minimización, eq con otra semilla + producción. makep replicas -n 3 -q gpu
replicas:
	@$(PYTHON) $(PROG_ROOT)/core_37/replicas.py $(if $(QUEUE),--queue $(QUEUE)) $(if $(QOS),--qos $(QOS)) $(ARGS)

# Producción en bloques encadenados (1 GPU): makep prod -q gpu [--blocks 200] [--per-job N]
prod:
	@$(PYTHON) $(PROG_ROOT)/core_37/prod.py $(if $(QUEUE),--queue $(QUEUE)) $(if $(QOS),--qos $(QOS)) $(if $(AFTER),--after $(AFTER)) $(ARGS)

# Opciones de un job: makep submit-help JOB=rmsd
submit-help:
	@$(PYTHON) $(PROG_ROOT)/core_37/submit_job.py $(if $(JOB),$(JOB) -h,-h)

%:
	@:

help:
	@echo ""
	@echo "            ___  ____ _____ ___ ___  _   _ ____  "
	@echo "           / _ \\|  _ \\_   _|_ _/ _ \\| \\ | / ___| "
	@echo "          | | | | |_) || |  | | | | |  \\| \\___ \\ "
	@echo "          | |_| |  __/ | |  | | |_| | |\\  |___) |"
	@echo "           \\___/|_|    |_| |___\\___/|_| \\_|____/ "
	@echo "==================================================================="
	@echo "New to makep? A one-page tutorial, from a PDB to three replicas:"
	@echo "  $(PROG_ROOT)/TUTORIAL.md"
	@echo "The user manual (every command, option and analysis, in detail):"
	@echo "  $(PROG_ROOT)/manual/makep_manual.pdf (and .html)"
	@echo "-------------------------------------------------------------------"
	@echo "makep core         - Runs the main program (interactive)"
	@echo "                     It can also be run as \"makep\""
	@echo "-------------------------------------------------------------------"
	@echo "makep queues [g]   - Jobs of the group in the queues (g: how the"
	@echo "                     user names begin, lab -> lab*). Without it,"
	@echo "                     the account of the site profile (squeue -A),"
	@echo "                     or its group, or your own jobs"
	@echo "-------------------------------------------------------------------"
	@echo "makep prod -q $(COLA_1) - Production: 200 blocks of the mdin (5 ns),"
	@echo "                     the ones that fit in about 20 h per job, chained"
	@echo "                     jobs (--per-job N). It continues from the last"
	@echo "                     finished block (relaunch or extend: --blocks 300)."
	@echo "                     --analysis rmsd sasa: and the pipeline at the end."
	@echo "                     makep prod -h"
	@echo "-------------------------------------------------------------------"
	@echo "A PROJECT (from the folder with the PDB, which is not touched):"
	@echo "makep system review 9mqy.pdb -q $(COLA_1) - In 01_build/: reviews the PDB"
	@echo "                     (gaps, ligands, metals, disulfides, protonation"
	@echo "                     with pdb2pqr/PROPKA) and writes system.conf with"
	@echo "                     the proposal. You edit it and then:"
	@echo "                     makep system build -q $(COLA_1) -> tleap (per state)."
	@echo "                     Ligands with [parameters] X = bcc / resp: build"
	@echo "                     makes them first (makep system params: AM1-BCC,"
	@echo "                     or RESP with Gaussian). Metals with mcpb: MCPB.py"
	@echo "                     with Gaussian (-c N: its CPUs, default 16). If it"
	@echo "                     runs out of time, the same command goes on."
	@echo "                     build also writes methods.txt (methods draft)."
	@echo "                     makep system verify: the topology against what"
	@echo "                     system.conf asks for (here, without a queue)."
	@echo "                     makep system diff: what was decided by hand"
	@echo "                     and what changed since the build. makep system"
	@echo "                     export: a .tar.gz to reproduce it (MANIFEST.txt)"
	@echo "                     makep system: where it stands. makep system -h"
	@echo "makep system derive --from ../parent --replace-ligand OLD NEW --pose"
	@echo "                     x.pdb - A child project from an equilibrated one,"
	@echo "                     with another ligand: each replica starts from the"
	@echo "                     last frame of the same replica of the parent (no"
	@echo "                     new solvation). --export-frame: that frame as a"
	@echo "                     PDB, to dock on. Then makep system build, verify"
	@echo "                     and makep replicas (no makep min). It stops if"
	@echo "                     the old ligand has left its site in a frame"
	@echo "                     (--allow-unbound to go on). derive -h"
	@echo "makep min -q $(COLA_1) - Minimization in 02_min/ (waits for the build)."
	@echo "                     --continue: more cycles from the minimized"
	@echo "                     structure, if it stopped with a high GMAX"
	@echo "                     (--with-replicas if there are replicas made"
	@echo "                     from that minimization)"
	@echo "makep replicas -n 3 -q $(COLA_1) - Replicas r1..r3, each one with eq/"
	@echo "                     and prod/ (waits for the minimization): eq with"
	@echo "                     another seed + chained production. Without -n:"
	@echo "                     how each one is going. makep replicas -h"
	@echo "These work from any folder of the project. From the project folder,"
	@echo "makep pipeline / submit-<job> / prod --more N run in every replica."
	@echo "A makep.conf there applies to every replica. makep status: what next"
	@echo "-------------------------------------------------------------------"
	@echo "makep status       - Status of the simulation of this folder: chunks,"
	@echo "                     production progress, full trajectory and last"
	@echo "                     job of each analysis. In the project folder:"
	@echo "                     build, minimization and replicas"
	@echo "-------------------------------------------------------------------"
	@echo "makep cancel       - Lists the jobs of this folder and of the folders"
	@echo "                     below it (queued or running). --yes cancels"
	@echo "                     them (makep cancel 123 124 --yes: only those)."
	@echo "                     Never the jobs of other folders of the group"
	@echo "-------------------------------------------------------------------"
	@echo "makep report       - HTML report (a single file) with the status and"
	@echo "                     the plots/results of this simulation. In the"
	@echo "                     project folder: build, replicas (each one with"
	@echo "                     its report) and the comparison of each state"
	@echo "-------------------------------------------------------------------"
	@echo "makep compare R1/dyn R2/dyn ... - Compares replicas in an HTML (RMSD,"
	@echo "                     RMSF and ligands overlaid + summary table)."
	@echo "                     No folders: the ones below (one HTML per state)"
	@echo "                     --group WT=../a,../b: a group of replicas of"
	@echo "                     several projects. --out FOLDER: the HTML there"
	@echo "-------------------------------------------------------------------"
	@echo "makep landscape [folders] -q $(COLA_1) - Common conformational landscape"
	@echo "                     of several replicas, states or projects (one job"
	@echo "                     with all of them): one PCA of the CA atoms they"
	@echo "                     share, common clusters, the population of each"
	@echo "                     cluster in each replica and state, whether two"
	@echo "                     states populate it differently (above or within"
	@echo "                     the noise of the replicas) and whether the"
	@echo "                     replicas of a state sample the same. On the"
	@echo "                     equilibrated part of each replica (makep"
	@echo "                     submit-rmsd), or --range. No folders: the replicas"
	@echo "                     of this project. Without -q: what would go in."
	@echo "                     makep compare with the same folders shows it."
	@echo "                     makep landscape -h"
	@echo "-------------------------------------------------------------------"
	@echo "makep conf         - Creates makep.conf (default values of this"
	@echo "                     simulation) or shows what applies"
	@echo "-------------------------------------------------------------------"
	@echo "makep updates      - Shows the release notes"
	@echo "-------------------------------------------------------------------"
	@echo "makep install      - Installs what makep needs: its conda environment"
	@echo "                     (in the folder of makep), the site profile and"
	@echo "                     the line of ~/.bashrc, and runs makep doctor."
	@echo "                     The first time: bash <makep>/install.sh"
	@echo "-------------------------------------------------------------------"
	@echo "makep doctor       - What makep needs on this cluster and what is"
	@echo "                     missing: the site profile, this machine, the"
	@echo "                     queues against SLURM and the software of the"
	@echo "                     jobs. -q <queue>: also a short job that checks"
	@echo "                     the nodes of that queue (modules, Amber,"
	@echo "                     Python, scratch). makep doctor -h"
	@echo "-------------------------------------------------------------------"
	@echo "makep site         - The site profile in use (the queues, modules"
	@echo "                     and software of this cluster). makep site init"
	@echo "                     <name>: a new one for this cluster, from sinfo"
	@echo "                     (then MAKEP_SITE=<name> and makep doctor)."
	@echo "                     makep site speeds: how fast makep prod ran"
	@echo "                     on each node and GPU (what makep uses for"
	@echo "                     the time of a block, and gpu_speed)"
	@echo "-------------------------------------------------------------------"
	@echo "makep help         - Shows this help"
	@echo "-------------------------------------------------------------------"
	@echo "makep function + Tab completion: in ~/.bashrc, instead of the old"
	@echo "makep function:"
	@echo "  source $(PROG_ROOT)/prog_bash/makep.bash"
	@echo "==================================================================="
	@echo ""
	@echo "SUBMITTING JOBS (CLI, non-interactive: it never asks anything):"
	@bash -c 'source "$(PROG_ROOT)/prog_bash/perfil.sh" && _makep_ayuda_colas'
	@echo "  jobs: $$(grep -vE '^\s*#' $(PROG_ROOT)/core_37/modulos/config.py | grep -oE '"script": "[a-z0-9_]+"' \
		| sed -E 's/.*"([a-z0-9_]+)"$$/\1/' | tr '\n' ' ' | fold -s -w 92 | sed -e 's/ *$$//' -e '2,$$s/^/        /')"
	@echo ""
	@echo "  makep submit-rmsd -q $(COLA_1)"
	@echo "  makep submit-rmsd -q $(COLA_1) --remove-membrane --stride 10"
	@echo "  makep submit-fulltraj -q $(COLA_2) -c 32$(if $(QOS_EJEMPLO), --qos $(QOS_EJEMPLO))"
	@echo "  makep submit-cluster -q $(COLA_2) --method kmeans --target protein"
	@echo "  makep submit-pockets --pockets 3   # mdpocket also follows the 3 largest pockets (and that of each"
	@echo "                     ligand) frame by frame. By default none, only the map: following is the slow step"
	@echo "  makep submit-pockets --engine makep   # pockets with the grid engine of makep (default: mdpocket):"
	@echo "                     exact volumes and every pocket followed frame by frame (without -q, its queue"
	@echo "                     of the site profile: default pockets)"
	@echo "  makep submit-pockets --engine makep --lipids wall --probe 1.2   # the lipids as part of the"
	@echo "                     structure, and a value of the engine ([pockets] of makep.conf has them all)"
	@echo "  makep submit-pockets --site-points mine=pocket.pdb --site-from frame0.pdb   # follow a pocket given"
	@echo "                     by its points (as chosen from mdpocket), with the structure on which they were"
	@echo "                     chosen: it is superposed on the full trajectory by the common CA"
	@echo "  makep submit-hydration                      # the water of the protein: its density, the sites"
	@echo "                     where it sits, how long the same water stays in each, the channels with water"
	@echo "                     of the interior and the hops between sites (water_sites.pdb, water_channels.dx"
	@echo "                     and hydration.pml in hydration_results/). Without -q, the queue of the site"
	@echo "                     profile with default hydration$(if $(HIDRATACION_COLA),:)"
	$(if $(HIDRATACION_COLA),@echo "                     $(HIDRATACION_COLA)")
	@echo "  makep submit-mmgbsa -q $(COLA_1) --frames 300   # binding energy of each ligand"
	@echo "  makep submit-measures --init                 # creates measures.txt with examples of this system"
	@echo "  makep submit-measures -q $(COLA_1) --range 50%  # distances/angles/dihedrals of measures.txt"
	@echo "  makep submit-measures -q $(COLA_1) --measure \"d1 :NDP#1@C4N :MOL#1@C7 < 3.5\""
	@echo "  makep submit-measures -q $(COLA_1) --fel d1 ang1   # + free energy surface of d1 against ang1"
	@echo "  makep submit-ligand -q $(COLA_1) --range 50%       # is each ligand still bound, and where: pose, time"
	@echo "                     in the site, fraction of native contacts (Q)"
	@echo "  makep submit-membrane -q $(COLA_1) --range 50%     # thickness, area per lipid, order of the tails,"
	@echo "                                                  # and the radial profile around the protein"
	@echo "  makep submit-secstruct -q $(COLA_1)                # secondary structure (DSSP) and radius of gyration"
	@echo "  makep submit-interactions -q $(COLA_1)             # with what each ligand interacts, frame by frame"
	@echo "  makep submit-interactions -q $(COLA_1) --hbond-da-max 3.3   # with another threshold (or in makep.conf:"
	@echo "                     [interactions] hbond_da_max = 3.3. makep conf lists them all with their defaults)"
	@echo "  makep submit-protonation -q $(COLA_1)              # do the protonation states of the review still hold:"
	@echo "                     PROPKA on 50 frames of the production against the states that were built"
	@echo ""
	@echo "  What is not given comes from makep.conf (makep conf) or takes the default"
	@echo "  value (membrane not removed, default mask, all frames...)"
	@echo "  Options of each job: makep submit-rmsd --<Tab>  or  makep submit-help JOB=rmsd"
	@echo "  Wait for another job:  --after <jobid> (if that one fails, this is cancelled)"
	@echo "  Old format (still works): makep submit-rmsd QUEUE=$(COLA_1) ARGS=\"--stride 10\""
	@echo ""
	@echo "PIPELINE (chained jobs, each one with its default options):"
	@echo "  makep pipeline -q $(COLA_1)                   # fulltraj -> rmsd + sasa"
	@echo "  makep pipeline -q $(COLA_1) --jobs fulltraj rmsd sasa ligand cluster"
	@echo "  makep pipeline -q $(COLA_2) --jobs fulltraj amb2gro pca   # pca waits for amb2gro"
	@echo "  makep pipeline -q $(COLA_1) --after <jobid>   # start when the MD finishes"
	@echo "  makep pipeline -q $(COLA_1) --outdated        # redo what does not cover the current run (--dry-run: show)"
	@echo "  If fulltraj fails, the analyses that depend on it are cancelled by themselves."
	@echo ""
	@echo "  From the project folder (or a state folder, or one with r1, r2...): the same in every replica"
	@echo "  (rN/prod). A replica whose production is still running waits for it."
	@echo "  makep pipeline -q $(COLA_1) --jobs rmsd sasa interactions   # in all the replicas"
	@echo "  makep pipeline -q $(COLA_1) --outdated --state N1H   # only the replicas of N1H"
	@echo "  makep submit-mmgbsa -q $(COLA_1) --replicas r1 r3    # only r1 and r3"
	@echo "  measures.txt there: used by every replica that has no measures.txt of its own"
	@echo "  Also from the menu: makep -> 6. pipeline"
	@echo ""
	@bash -c 'source "$(PROG_ROOT)/prog_bash/perfil.sh" && _makep_ayuda_colas | sed -n 2p'
	@echo "==================================================================="
	@echo ""
	@echo "~by Albert Plazas~"
	@echo ""
