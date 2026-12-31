#!/usr/bin/env python3
# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
CLI para enviar jobs de forma no interactiva.
Reutiliza la lógica del core pero permite automatización vía argumentos.

Nunca pregunta nada: lo que no se pase por argumento toma el valor por defecto.

Uso:
    python submit_job.py ligand --queue cpu --cutoff 4.5
    python submit_job.py fulltraj --queue cpu --remove-membrane      (la cola: nombre corto, partición o número)
    python submit_job.py rmsd --queue gpu --stride 10
    python submit_job.py <job> -h      (opciones de cada job)

Las opciones y jobs con el nombre de antes (--tramo, --porcentaje, medidas...) siguen valiendo (modulos/cli.py).
"""

import sys
import os
import glob
import argparse

# Añadir directorio actual al path para imports
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from modulos.config import (
    AMINO_ACIDS, POSIBLES_NOMBRES,
    USUARIOS_PERMITIDOS, JOBS_CONFIG, QUEUES, nombre_qos, falta_cola, cpus_defecto, COLA_UNICA,
    CLUSTERING_CONFIG, MIN_PROCESSORS, MAX_JOB_CPUS, colas_validas, nombre_corto, resolver_cola, ID_POR_SCRIPT,
    segundos_tiempo, QOS_DEFECTO, QOS_ELEGIBLES, ayuda_qos, PIPELINE_JOBS, PIPELINE_DEPENDE_DE, ESPERA_A,
    comprobar_jobs, mem_job, leer_mem,
    ALIAS_JOBS, lee_trayectoria, MEMBRANE_RESIDUES, con_gpu, GPU_BASE_MEM_GB, cola_propia, cola_ejemplo,
)
from modulos.cli import alias, valor_con_alias, FormatoRaw, Formato, Lista
from modulos.env_utils import who_ejec
from modulos.input_manager import InputManager
from modulos.jobs import JobManager, DEFAULT_STRIP_MASK, error_mascaras
from modulos.validar_envio import NadaQueHacer, validar_envio
from modulos.validator import FileValidator
from modulos import amber_md
FICHERO_MEDIDAS = "measures.txt"  # = medidas_comun.FICHERO_MEDIDAS (prog_jobs no está en el path aquí)
FICHERO_MEDIDAS_ANTIGUO = "medidas.txt"


def no_enviar_rst2pdb(args):
    """1 (con el motivo) si rst2pdb no tendría con qué: --multimodel sin --frames, --frames sin trozos de la
    producción en la carpeta (los frames salen de ellos), o unos frames que el job no encontraría (fuera de la
    dinámica, un tiempo sin el de cada frame, un trozo cortado o que no es NetCDF: la misma regla que el job, antes
    de la cola), --rst con --frames o con un restart que no está en la carpeta (utils.elegir_restarts, la regla del
    job). Con --after no se miran los frames ni los restarts: serán los de cuando corra. None si se puede enviar"""
    if args.job != "rst2pdb":
        return None
    if getattr(args, "multimodel", None) and not getattr(args, "pdb_frames", None):
        print("Nothing submitted: --multimodel goes with --frames (all those frames in one PDB)")
        return 1
    pedidos = getattr(args, "restarts", None)
    if pedidos and getattr(args, "pdb_frames", None):
        print("Nothing submitted: --rst picks restarts of the folder and --frames frames of the run: one or the other")
        return 1
    if pedidos and not getattr(args, "after", None):
        restarts = sorted(ficheros(EXT_RESTART), key=orden_trozos)
        _, sueltos = elegir_restarts(pedidos, restarts)
        if sueltos:
            print(f"Nothing submitted: --rst: no restart of this folder is {', '.join(sueltos)} (the restarts: "
                  f"{', '.join(restarts) or 'none'})")
            return 1
    if getattr(args, "membrane_view", None):  # (la misma regla que el job: rst2pdb.py)
        if getattr(args, "super_ref", None):
            print("Nothing submitted: --membrane-view fits nothing, so it does not go with --super-ref")
            return 1
        if getattr(args, "remove_membrane", None):
            print("Nothing submitted: --membrane-view puts the bilayer at mid-height, so it needs it (without "
                  "--remove-membrane)")
            return 1
        tops = [t for t in ficheros(EXT_TOP) if not es_top_stripeado(os.path.basename(t))]
        if tops and not con_membrana(residuos_top(tops[0]), MEMBRANE_RESIDUES):
            print(f"Nothing submitted: --membrane-view: there is no membrane in {tops[0]}")
            return 1
    if not getattr(args, "pdb_frames", None):
        return None
    # los trozos del job (AnalisisAP.busca_x): sin los vacíos, en el orden de fulltraj
    trozos = sorted((t for t in filtrar_chunks(ficheros(EXT_TRAYECTORIA))
                     if os.path.getsize(t) and netcdf_num_frames(t) != 0), key=orden_trozos)
    if not trozos:
        print("Nothing submitted: --frames takes the frames from the chunks of the production, and there are none "
              "here. Run it in rN/prod")
        return 1
    if getattr(args, "after", None):
        return None
    try:
        n_trozo, _ = frames_de_trozos(trozos)
        resolver_frames(args.pdb_frames, sum(n_trozo), ns_por_frame(trozos)[0], reloj_trozos(trozos, n_trozo))
    except ValueError as e:
        print(f"Nothing submitted: --frames: {e}")
        return 1
    return None
from modulos.sim_config import (cargar as cargar_conf, valores_job, job_params_desde, CONF_FILE, validar_tramo,
                                comprobar_claves, CLAVES, tipo_argparse, AYUDA_TRAMO)
from utils import (ficheros, filtrar_chunks,  # noqa: E402
                   EXT_TRAYECTORIA, netcdf_num_frames, orden_trozos, frames_de_trozos, resolver_frames, ns_por_frame,
                   reloj_trozos, EXT_TOP, es_top_stripeado, con_membrana, residuos_top, EXT_RESTART,
                   elegir_restarts)
from umbrales import ayuda_umbral  # noqa: E402  (los umbrales de las interacciones: una opción cada uno)
# las opciones propias de los jobs con "params" (su tabla) y los tipos de argparse de las opciones de antes
import opciones_jobs  # noqa: E402
from opciones_jobs import positive_int  # noqa: E402
from modulos.config import INTERACCIONES_UMBRALES, CRITERIOS_JOBS  # noqa: E402
from modulos.ui_helpers import UI
from modulos.logger import Logger


class CLIJobSubmitter:
    def __init__(self):
        """Initialize environment and modules"""
        self.nombre_usuario, self.dir_trabajo = who_ejec(POSIBLES_NOMBRES, USUARIOS_PERMITIDOS)
        
        self.inicial_nombre = self.nombre_usuario[0]
        
        # Initialize modules (UI in non-interactive mode)
        self.ui = UI(self.nombre_usuario)
        self.logger = Logger(self.nombre_usuario, self.dir_trabajo)
        self.input_manager = InputManager(
            self.ui,
            AMINO_ACIDS,
            self.inicial_nombre,
            self.dir_trabajo,
            self.logger,
        )
        self.job_manager = JobManager(
            self.ui,
            self.nombre_usuario,
            self.inicial_nombre,
            self.input_manager,
            self.logger,
        )
    
    def get_job_id(self, job_name):
        """El número del menú de un job por su script (config.ID_POR_SCRIPT), o None"""
        return ID_POR_SCRIPT.get(job_name)
    
    def get_queue_id(self, queue_input, queue_type="cpu"):
        """Convert queue name or number to internal ID according to queue type."""
        return resolver_cola(queue_input)
    
    def submit_job(self, job_name, queue_input, job_params=None):
        """Submit a job to the specified queue (sin ninguna pregunta)"""
        if job_params is None:
            job_params = {}
        
        # Get job ID
        job_id = self.get_job_id(job_name)
        if job_id is None:
            print(f"Error: Unknown job '{job_name}'")
            print(f"Available jobs: {', '.join([c['script'] for c in JOBS_CONFIG.values()])}")
            return False

        job_config = JOBS_CONFIG[job_id]
        queue_catalog = QUEUES
        gpu, error_gpu = con_gpu(job_config, job_params.get("GPU"))
        if error_gpu:
            print(f"Error: {error_gpu}")
            return False

        # Get queue ID
        queue_id = self.get_queue_id(queue_input, queue_type="gpu" if gpu else "cpu")
        if queue_id is None:
            print(f"Error: Unknown queue '{queue_input}'")
            print(f"Available queues: {colas_validas()}")
            return False

        propia, porque = cola_propia(job_name)
        if propia and queue_id != resolver_cola(propia):
            print(f"Note: {job_name} is faster in {propia} ({porque})")

        # Resolve QOS name from priority choice
        qos_priority = job_params.pop("QOS_PRIORITY", QOS_DEFECTO)
        queue_config = queue_catalog[queue_id]
        qos_name = nombre_qos(queue_config, qos_priority)
        job_params["QOS_NAME"] = qos_name

        n_cpus = job_params.get("N_CPUS") or cpus_defecto(job_config["n_cpus"], queue_config)
        print(f"Submitting job '{job_name}' to queue '{queue_config['name']}' "
              "(" + (f"qos: {qos_name}, " if qos_name else "") + f"cpus: {n_cpus}, " + ("1 GPU, " if gpu else "")
              + f"mem: {mem_job(job_config, n_cpus, job_params.get('MEM_GB'), gpu, queue_config)}G)...")
        return self.job_manager.envia_job(job_id, queue_id, extra_params=job_params)


def config_de(job):
    """La entrada de JOBS_CONFIG de un job por su script (None si no está)"""
    return next((c for c in JOBS_CONFIG.values() if c.get("script") == job), None)


def cola_del_job(job, cli, conf):
    """La cola de un job: la de -q (cli); si no, la de "queue =" en su sección de makep.conf; si no, la suya del perfil
    (config.cola_propia: por ejemplo, hydration y pockets a otra); si no, la general de makep.conf; si no, la única
    del perfil (COLA_UNICA) -> (cola o None, de dónde: "cli", "seccion", "job", "general", "unica" o None)"""
    if cli:
        return cli, "cli"
    conf = conf or {}
    if (conf.get(job) or {}).get("queue"):
        return conf[job]["queue"], "seccion"
    propia = cola_propia(job)[0]
    if propia:
        return propia, "job"
    general = (conf.get("DEFAULT") or {}).get("queue")
    if general:
        return general, "general"
    return (COLA_UNICA, "unica") if COLA_UNICA else (None, None)  # la única cola del perfil (el modo local)


def cola_explicita(argv):
    """¿Se dio la cola en la línea de órdenes (-q de makep, --queue de submit_job.py)?"""
    return any(a in ("-q", "--queue") or a.startswith("--queue=") for a in argv)


def cpus_type(value):
    n = int(value)
    if not MIN_PROCESSORS <= n <= MAX_JOB_CPUS:
        raise argparse.ArgumentTypeError(f"CPUs must be between {MIN_PROCESSORS} and {MAX_JOB_CPUS} "
                                         "(and not more than the CPUs per node of the queue)")
    return n


def create_parser(conf=None):
    """Create argument parser with subcommands for each job type"""
    parser = argparse.ArgumentParser(
        description="Submit jobs without the interactive menu (it never asks anything. "
                    "What is not given takes its default value)",
        formatter_class=FormatoRaw,
        epilog=("""
Examples:
  %(prog)s rmsd --queue <Q1>
  %(prog)s rmsd --queue <Q1> --remove-membrane --stride 10
  %(prog)s fulltraj --queue <Q2> --cpus 32 --strip-mask "WAT,Na+,Cl-"
  %(prog)s rst2pdb --queue <Q1> --super-ref ../crystal.pdb
  %(prog)s fulltraj --queue <Q1> --super-ref ../wt/min2.rst --super-top ../wt/wt.top
  %(prog)s rmsd --queue <Q1> --super-ref ../crystal.pdb      (RMSD from the crystal)
  %(prog)s ligand --queue <Q1> --cutoff 4.5
  %(prog)s cluster --queue <Q2> --method kmeans --target protein --stride 5
  %(prog)s sasa --queue <Q1> --qos normal
  %(prog)s mmgbsa --queue <Q1> --frames 300 --ligand LIG

Help of one job: %(prog)s <job> -h

Queues:
""" + "\n".join([f"  {nombre_corto(config)} (or {qid}): {config['name']}"
                  + (f" - {config['description']}" if config.get("description") else "")
                 for qid, config in QUEUES.items()])
        ).replace("<Q1>", cola_ejemplo(1)).replace("<Q2>", cola_ejemplo(2)),  # las colas del perfil
    )
    
    subparsers = parser.add_subparsers(dest="job", help="Job type to submit", required=True)

    def tiempo_type(valor):
        try:
            segundos_tiempo(valor)
        except ValueError as e:
            raise argparse.ArgumentTypeError(str(e))
        return valor

    def mem_type(valor):
        try:
            return leer_mem(valor)
        except ValueError as e:
            raise argparse.ArgumentTypeError(str(e))

    def add_common(subparser, cpus_default, tiempo_default=None, mem_ayuda=None):
        subparser.add_argument(
            "--queue", "-q",
            default=None,
            help="Queue: " + colas_validas()
        )
        subparser.add_argument(
            "--qos",
            choices=QOS_ELEGIBLES,
            default=QOS_DEFECTO,
            help=ayuda_qos()
        )
        subparser.add_argument(
            "--cpus", "-c", type=cpus_type, default=None,
            help=f"CPUs to request (default: {cpus_default})"
        )
        subparser.add_argument(
            "--time", "-t", type=tiempo_type, default=None, metavar="TIME",
            help=f"Time limit of the job: 8h, 90m, 2h30m, 6:00:00, 1-00:00:00... (default: {tiempo_default or 'the job one'}. "
                 "Never more than the queue limit, 1 day)"
        )
        if mem_ayuda:
            subparser.add_argument(
                "--mem", type=mem_type, default=None, metavar="GB",
                help=f"Memory of the job in GB: 32, 32G, 500M... (default: {mem_ayuda}). Raise it if it ends in OUT_OF_MEMORY"
            )
        subparser.add_argument(
            "--after", default=None, metavar="JOBID",
            help="Wait until job JOBID finishes OK before starting (if it fails, this one is cancelled)"
        )
        add_replicas(subparser)

    def add_gpu(subparser, modo):
        # Dos opciones en vez de argparse.BooleanOptionalAction (Python >= 3.9; el portal usa 3.7). Sin ellas, lo del
        # job (config.con_gpu)
        g = subparser.add_mutually_exclusive_group()
        g.add_argument("--gpu", dest="gpu", action="store_true", default=None,
                       help="Run it on a GPU (" + ("default" if modo == "siempre" else "default: on CPUs")
                       + f". Memory: at least {GPU_BASE_MEM_GB} GB)")
        g.add_argument("--cpu", dest="gpu", action="store_false",
                       help="Run it on CPUs, with its CPU version (the reference of the GPU one)")

    def add_replicas(subparser):
        subparser.add_argument(
            "--replicas", nargs="+", default=None, metavar="rN",
            help="From the project folder (or a folder with r1, r2...), where it runs in every replica: only these "
                 "ones, e.g. r1 r3 (default: all)")
        subparser.add_argument(
            "--state", nargs="+", default=None,
            help="From the project folder: only the replicas of these states of system.conf (default: all)")

    def add_strip(subparser):
        # Dos opciones en vez de argparse.BooleanOptionalAction (Python >= 3.9; el portal usa 3.7)
        subparser.add_argument("--remove-membrane", dest="remove_membrane", action="store_true", default=False,
                               help="Also remove the membrane residues (default: no)")
        subparser.add_argument("--no-remove-membrane", dest="remove_membrane", action="store_false",
                               help="Do not remove the membrane (overrides remove_membrane = yes of makep.conf)")
        subparser.add_argument("--strip-mask", default=DEFAULT_STRIP_MASK, type=tipo_argparse("strip_mask"),
                               help=f"Strip mask without ':' (default: {DEFAULT_STRIP_MASK}. \"\" = no mask)")

    def add_super_ref(subparser):
        g = subparser.add_argument_group("align to an external reference (super_ref)")
        g.add_argument("--super-ref", default=None,
                       help="PDB (or rst/rst7/crd with --super-top) to align to. Path relative to the folder or absolute")
        g.add_argument("--super-top", default=None,
                       help="Topology of the reference (only if it is not a PDB)")
        g.add_argument("--super-mask", default=None, type=tipo_argparse("super_mask"),
                       help="Atoms of the system to superimpose (default: protein CA)")
        g.add_argument("--super-ref-mask", default=None, type=tipo_argparse("super_ref_mask"),
                       help="Atoms of the reference to superimpose (default: same as --super-mask)")

    def tramo_cli(valor):
        try:
            return validar_tramo(valor)
        except ValueError as e:
            raise argparse.ArgumentTypeError(str(e))

    def add_tramo(subparser, defecto):
        subparser.add_argument("--range", *alias("--tramo"), type=tramo_cli, default=None,
                               help=f"{AYUDA_TRAMO} (default: {defecto})")

    def add_frames(subparser):
        subparser.add_argument("--start", type=positive_int, default=1, help="First frame (default: 1)")
        subparser.add_argument("--stop", type=positive_int, default=None, help="Last frame (default: the last one)")
        subparser.add_argument("--stride", type=positive_int, default=1, help="Analyse every N frames (default: 1)")

    # Un subcomando por job de JOBS_CONFIG, con las opciones comunes que dice su entrada (strip, frames, tramo,
    # super_ref); aquí abajo, solo las propias de cada job
    parsers = {}
    for c in JOBS_CONFIG.values():
        # argparse expande la ayuda con %: el "28 % of the frames" de hydration es "% o", un octal. Python 3.14 lo
        # mira al crear el subcomando (el de miniforge en el portal: makep entero no arrancaba), los de antes al
        # imprimir la ayuda
        sp = subparsers.add_parser(c["script"], help=c.get("ayuda", c["script"]).replace("%", "%%"),
                                   formatter_class=Formato)
        mem_ayuda = f"{mem_job(c)} GB"
        if c.get("mem_por_cpu"):  # crece con --cpus
            mem_ayuda += f" with {c['n_cpus']} CPUs: {c.get('mem', 4)} + {c['mem_por_cpu']} per CPU"
        add_common(sp, c["n_cpus"], c.get("time"), mem_ayuda)
        if c.get("gpu"):
            add_gpu(sp, c["gpu"])
        if c.get("strip_key"):
            add_strip(sp)
        if c.get("frames_key"):
            add_frames(sp)
        if c.get("tramo"):
            add_tramo(sp, c["tramo"].replace("%", "%%"))
        if c.get("super_ref"):
            add_super_ref(sp)
        parsers[c["script"]] = sp

    sasa_parser = parsers["sasa"]
    sasa_parser.add_argument("--percent", *alias("--porcentaje"), type=float, default=20.0,
                             help="Last percentage of the trajectory to analyse (default: 20)")
    sasa_parser.add_argument("--stride", type=positive_int, default=10,
                             help="Analyse one frame out of N (default: 10)")

    cluster_parser = parsers["cluster"]
    cluster_parser.add_argument("--method", choices=["hieragglo", "dbscan", "kmeans", "dpeaks"],
                                default=CLUSTERING_CONFIG.get("method", "hieragglo"),
                                help="Algorithm (default: %(default)s)")
    cluster_parser.add_argument("--target", choices=["all", "protein", "ligands"], default="all",
                                help="What to cluster (default: all)")
    mm_parser = parsers["mmgbsa"]
    mm_parser.add_argument("--percent", *alias("--porcentaje"), type=float, default=50.0,
                           help="Last percentage of the trajectory to use (default: 50)")
    mm_parser.add_argument("--frames", type=positive_int, default=200,
                           help="Number of frames to compute, spread over that part (default: 200)")
    mm_parser.add_argument("--igb", type=int, choices=[1, 2, 5, 8], default=5,
                           help="GB model: 5 = OBC with mbondi2 radii (default), 8 = GBn2 with mbondi3")
    mm_parser.add_argument("--saltcon", type=float, default=0.15, help="Salt in M (default: 0.15)")
    mm_parser.add_argument("--ligand", *alias("--ligando"), default=None,
                           help="Only these ligands: names or tags separated by commas, e.g. FAD,NAD#2 (default: all)")
    mm_parser.add_argument("--no-decomp", dest="decomp", action="store_false", default=True,
                           help="No per-residue decomposition (faster)")

    med_parser = parsers["measures"]
    med_parser.add_argument("--file", *alias("--fichero"), default=None,
                            help="File with the measures, one per line: name and 2, 3 or 4 masks (distance, "
                                 "angle, dihedral) and, optionally, a threshold '< 3.5' ('|x| > 120' on the "
                                 "absolute value, for a dihedral) (default: measures.txt)")
    med_parser.add_argument("--measure", *alias("--medida"), action="append", default=None,
                            help='A single measure, it can be repeated: "d1 :NDP#1@C4N :MOL#1@C7 < 3.5" '
                                 "(NAME#n = n-th copy of that residue, as in mmgbsa)")
    med_parser.add_argument("--stride", type=positive_int, default=None, help="One frame out of N (default: 1)")
    med_parser.add_argument("--fel", nargs=2, action="append", default=None, metavar=("X", "Y"),
                            help="Free energy surface (-kT ln P) of two measures, it can be repeated: "
                                 "--fel d_hydride ang_attack (or a line 'fel d_hydride ang_attack' in measures.txt)")
    med_parser.add_argument("--init", action="store_true",
                            help="Create measures.txt (or --file) with the syntax and commented examples of this "
                                 "system (its ligands and atoms), without submitting anything. It does not overwrite "
                                 "an existing one")

    # Las opciones propias de los jobs con "params": de su tabla (prog_jobs/opciones_jobs.py), detrás de las comunes.
    # Y en los jobs con los criterios de las interacciones, un umbral por opción (--hbond-da-max 3.3), los mismos que
    # las claves de makep.conf (sim_config.CLAVES les pone su conversor, con su intervalo)
    for c in JOBS_CONFIG.values():
        if c.get("params"):
            opciones_jobs.anadir(parsers[c["script"]], c["script"], alias=alias, lista=Lista)
        if c.get("criterios"):
            grupo = parsers[c["script"]].add_argument_group(
                "thresholds of the interactions (default: the criteria of makep. Also in makep.conf, e.g. "
                "hbond_da_max = 3.3)")
            for clave in INTERACCIONES_UMBRALES:
                grupo.add_argument("--" + clave.replace("_", "-"), type=float, default=None, metavar="X",
                                   help=ayuda_umbral(clave).replace("%", "%%"))

    pipe = subparsers.add_parser(
        "pipeline", formatter_class=Formato,
        help="Submit several chained jobs: the analyses wait for fulltraj (and pca for amb2gro)"
    )
    pipe.add_argument("--queue", "-q", default=COLA_UNICA, help="Queue for all the jobs")
    pipe.add_argument("--qos", choices=QOS_ELEGIBLES, default=QOS_DEFECTO, help=ayuda_qos())
    pipe.add_argument("--jobs", nargs="+", default=["fulltraj", "rmsd", "sasa"],
                      choices=PIPELINE_JOBS, type=valor_con_alias(ALIAS_JOBS),
                      help="Jobs to submit (default: fulltraj rmsd sasa). Each one with its default options")
    pipe.add_argument("--after", default=None, metavar="JOBID",
                      help="Also make the whole pipeline wait for this job (e.g. a running MD)")
    pipe.add_argument("--outdated", *alias("--desactualizados"), action="store_true",
                      help="Instead of --jobs: rebuild the full trajectory if chunks are missing, and the analyses "
                           "that do not cover the current run, each one with the same parameters as last time "
                           "(the interaction thresholds: those of makep.conf as it is now, and the ones given "
                           "on the command line then)")
    pipe.add_argument("--dry-run", action="store_true", help="Only show what would be submitted, without submitting")
    add_replicas(pipe)

    # La CLI valida como makep.conf: una opción numérica con su clave en CLAVES toma el conversor de esa clave
    for sp in subparsers.choices.values():
        for accion in sp._actions:
            if accion.dest in CLAVES and accion.type in (int, float):
                accion.type = tipo_argparse(accion.dest)
                if accion.choices:  # sus valores, como los deja el conversor (que lo que da esté en ellos)
                    accion.choices = [accion.type(str(c)) for c in accion.choices]

    # makep.conf de la carpeta: sus valores pasan a ser los "default" de cada job
    # (lo que se indique en el comando sigue teniendo prioridad)
    if conf:
        for nombre, sp in subparsers.choices.items():
            destinos = {a.dest: a for a in sp._actions}
            aplicables = {k: v for k, v in valores_job(conf, nombre).items() if k in destinos}
            if aplicables:
                sp.set_defaults(**aplicables)

    return parser


# Orden de envío del pipeline y de qué job depende cada uno (si está en la lista)
def _resumen_params(params):
    """'SASA_PORCENTAJE=20 SASA_STRIDE=10 N_CPUS=8' (lo que se reutiliza del envío anterior)"""
    partes = []
    for k, v in params.items():
        if isinstance(v, dict):
            v = ",".join(f"{a}={b}" for a, b in v.items() if b is not None)
        partes.append(f"{k}={v}")
    return " ".join(partes)


def _depende_de(job, previo):
    """¿El job lee lo que deja previo (directamente o a través de otro: pca -> amb2gro -> fulltraj)?"""
    vistos = set()
    while job and job not in vistos:
        vistos.add(job)
        job = PIPELINE_DEPENDE_DE.get(job)
        if job == previo:
            return True
    return False


def _usa_fulltraj(job):
    """¿El job trabaja sobre la trayectoria completa (directamente o a través de amb2gro)?"""
    return _depende_de(job, "fulltraj")


def con_fulltraj(args, jobs, conf=None):
    """Los jobs del pipeline con fulltraj delante si alguno la usa y la completa no cubre la dinámica (no existe,
    le faltan trozos o el pipeline espera a una cadena de producción con --after). Si fulltraj ya está en cola desde
    esta carpeta, los análisis esperan a ese job. Sin esto, 'makep pipeline --jobs rmsd' en una réplica nueva
    enviaba un rmsd que fallaba ("No full trajectory file found")"""
    # los que la leen con las opciones de makep.conf
    usan = [j for j in jobs if _usa_fulltraj(j) and lee_trayectoria(j, valores_job(conf or {}, j))]
    if not usan or "fulltraj" in jobs:
        return jobs
    import status  # aquí: lee la carpeta
    import vigencia
    en_cola = status.jobs_en_cola(estricto=True)
    if "fulltraj" in en_cola:
        # también con --after (desde la raíz, la cadena de producción): antes solo esperaban a la producción y en
        # SLURM corrían a la vez que fulltraj, sobre una *mdfull.nc vieja o que aún no existe
        args.en_cola = dict(getattr(args, "en_cola", None) or {}, fulltraj=en_cola["fulltraj"][-1])
        print(f"{', '.join(usan)} will wait for fulltraj {args.en_cola['fulltraj']} (already queued from this folder)")
        return jobs
    if args.after:
        motivo = f"it waits for job {args.after}, and the full trajectory has to include what that job writes"
    else:
        d = vigencia.datos_sistema()
        completa = d["completas"][0] if d["completas"] else None
        if not d["chunks"]:
            return jobs
        motivo = ("there is no full trajectory (*mdfull.nc)" if completa is None
                  else completa["aviso"] if completa["parcial"] else None)
    if not motivo:
        return jobs
    print(f"fulltraj added before {', '.join(usan)}: {motivo}")
    return ["fulltraj"] + jobs


def previos_del_job(args, conf=None):
    """makep submit-<job> de un análisis que lee la trayectoria completa: [(job, params o None)] con lo que tiene que
    esperar delante, o None si se envía solo, como siempre. Las reglas del pipeline: fulltraj delante si la completa
    no cubre la dinámica (con_fulltraj) y amb2gro delante de pca si su .xtc no vale (con_amb2gro), o el análisis
    espera a los que ya están en cola desde esta carpeta. Sin esto, en una réplica sin la completa se enviaba solo y
    acababa en la cola con "No full trajectory file found". El análisis va con sus opciones (build_job_params) y lo
    de delante con las de makep.conf"""
    if not (_usa_fulltraj(args.job) and lee_trayectoria(args.job, vars(args))):
        return None
    jobs = con_amb2gro(args, con_fulltraj(args, [args.job], conf))
    if jobs == [args.job] and not getattr(args, "en_cola", None) and not getattr(args, "esperar_tambien", None):
        return None
    params = build_job_params(args, conf)
    return [(j, params if j == args.job else None) for j in jobs]


def con_amb2gro(args, jobs):
    """pca lee el .xtc de amb2gro: amb2gro delante si no está en el pipeline y el .xtc no existe, no cubre la
    completa de ahora o la completa se rehace en este pipeline (antes solo lo hacía --outdated, y un pipeline con
    pca acababa en "No amber2gromacs folder found" con otros jobs ya enviados). Si amb2gro está en cola desde esta
    carpeta, pca espera a ese job"""
    if "pca" not in jobs or "amb2gro" in jobs:
        return jobs
    import status  # aquí: lee la carpeta
    import vigencia
    en_cola = status.jobs_en_cola(estricto=True)
    # con la completa rehecha en este pipeline, o por un fulltraj que ya está en cola (con_fulltraj), el amb2gro en
    # cola convierte la de antes: pca no puede esperar a él (antes esperaba a ese y a la cadena de producción, y leía
    # el .xtc de la completa vieja)
    nueva = "fulltraj" in jobs or "fulltraj" in en_cola
    if "amb2gro" in en_cola and not nueva:
        args.en_cola = dict(getattr(args, "en_cola", None) or {}, amb2gro=en_cola["amb2gro"][-1])
        print(f"pca will wait for amb2gro {args.en_cola['amb2gro']} (already queued from this folder)")
        return jobs
    if nueva:
        motivo = "the full trajectory is being made again"
        if "amb2gro" in en_cola:  # el nuevo, también detrás del de la cola (los dos escriben amber2gromacs/)
            viejo = en_cola["amb2gro"][-1]
            motivo += f" (amb2gro {viejo} in the queue converts the one of before: the new one also waits for it)"
            args.esperar_tambien = dict(getattr(args, "esperar_tambien", None) or {}, amb2gro=[viejo])
    elif not glob.glob("amber2gromacs/*.xtc"):
        motivo = "there is no amber2gromacs/*.xtc"
    else:
        d = vigencia.datos_sistema()
        completa = d["completas"][0] if d["completas"] else None
        texto, aviso = vigencia.sobre_que("amb2gro", status.RESULTADOS["amb2gro"], completa)
        if not aviso:
            return jobs
        motivo = f"amber2gromacs/ is {texto}"
    print(f"amb2gro added before pca: {motivo}")
    return [j for j in PIPELINE_JOBS if j in jobs or j == "amb2gro"]


def sin_previos_de_nadie(args, pasos):
    """Los pasos sin el fulltraj y el amb2gro que puso makep (con_fulltraj, con_amb2gro: no están en --jobs) si ya
    no queda ningún job que los use, porque los que los pedían se saltan (sin ligandos: NadaQueHacer). Antes
    'makep pipeline --jobs "ligand interactions"' en un complejo proteína-proteína sin *mdfull.nc enviaba solo un
    fulltraj que nadie pidió. Los que pidió el usuario y los de --outdated (desactualizados por sí mismos) siguen"""
    if getattr(args, "outdated", False):
        return pasos
    pedidos = set(getattr(args, "jobs", None) or [])
    for previo in ("amb2gro", "fulltraj"):  # en este orden: sin pca, amb2gro sobra, y sin amb2gro puede sobrar fulltraj
        if previo not in pedidos and not any(_depende_de(j, previo) for j, _ in pasos):
            quitados = [j for j, _ in pasos if j == previo]
            pasos = [(j, p) for j, p in pasos if j != previo]
            if quitados:
                print(f"{previo} not submitted: it was only for the skipped jobs")
    return pasos


def como_relanza(p):
    """Con qué rehace --outdated un paso del plan (status.plan_desactualizados): sus parámetros de la última vez o,
    sin metadatos, los de makep.conf. En un job con los criterios de las interacciones (CRITERIOS_JOBS), los umbrales
    no son los de la última vez: los del makep.conf de ahora y los que se dieron a mano entonces
    (vigencia.params_relanzar), y se dice (antes decía "as last time" y lo rehacía con otros)"""
    if p["params"] is None:
        # sin metadatos, los de makep.conf (parametros() no lee makep.conf con {}, y antes decía que sí)
        return f"no metadata: {CONF_FILE} / default values"
    # {}: sus valores por defecto (los de la última vez; con --ligand, sin él: params_relanzar)
    params = {k: v for k, v in p["params"].items() if k != "UMBRALES_CLI"}
    if p["job"] not in CRITERIOS_JOBS:
        return _resumen_params(params) or "the default values (as last time)"
    a_mano = p["params"].get("UMBRALES_CLI") or []
    umbrales_de = (f"{', '.join(a_mano)} from its command line, the rest from {CONF_FILE} as it is now" if a_mano
                   else f"those of {CONF_FILE} as it is now")
    return f"{_resumen_params(params) or 'the default values'} (thresholds: {umbrales_de})"


def plan_pipeline(args):
    """[(job, params o None)]: con --outdated, lo que dice status.plan_desactualizados(). args.conf: el makep.conf de
    la carpeta (run_pipeline), para saber qué jobs leen la trayectoria"""
    if not args.outdated:
        jobs = con_fulltraj(args, [j for j in PIPELINE_JOBS if j in args.jobs], getattr(args, "conf", None))
        return [(j, None) for j in con_amb2gro(args, jobs)]
    import status  # aquí: lee la carpeta (frames de los trozos, metadatos de los análisis)
    en_cola = status.jobs_en_cola(estricto=True)
    if en_cola:
        print("Already queued or running from this folder (not submitted again): "
              + ", ".join(f"{j} {','.join(ids)}" for j, ids in en_cola.items()))
        if "fulltraj" in en_cola:
            print("fulltraj has not finished yet. When it does, check again what is outdated")
    plan = status.plan_desactualizados(en_cola)
    if not plan:
        if not en_cola:
            print("Nothing is outdated: the full trajectory has every chunk and the analyses were made on it "
                  "(makep status)")
        else:
            print("Nothing else to submit")
        return []
    print("Outdated (resubmitted with the same parameters as last time"
          + (". The interaction thresholds, as each one says" if any(p["job"] in CRITERIOS_JOBS for p in plan) else "")
          + "):")
    for p in plan:
        print(f"  {p['job']:<18} {p['motivo']}\n  {'':<18} {como_relanza(p)}")
    print()
    return [(p["job"], p["params"]) for p in plan]


def dependencia(esperar, cualquiera=()):
    """--dependency de sbatch: afterok de los jobs de los que se lee (si fallan, este no tiene nada que leer) y afterany
    de los de cualquiera (el amb2gro viejo en cola, con_amb2gro: escriben los dos en amber2gromacs/ y solo hace falta
    que acabe; antes afterok, y si fallaba el nuevo se cancelaba). '' sin ninguno"""
    ok = [x for x in esperar if x not in cualquiera]
    return ",".join(([f"afterok:{':'.join(ok)}"] if ok else [])
                    + ([f"afterany:{':'.join(cualquiera)}"] if cualquiera else []))


def run_pipeline(submitter, args, conf=None, pasos=None):
    """Envía los jobs en orden, cada uno con --dependency=afterok sobre el que necesita. pasos: [(job, params o
    None)] ya hechos (makep submit-<job> con lo que espera delante, previos_del_job); sin ellos, plan_pipeline"""
    parser = create_parser(conf)
    try:
        args.conf = conf
        if pasos is None:
            pasos = plan_pipeline(args)
    except RuntimeError as e:  # squeue no responde: no se sabe qué está ya en cola
        print(str(e))
        return False

    def qos_de(job):
        if getattr(args, "qos_explicita", True) or not conf:
            return args.qos
        return valores_job(conf, job).get("qos") or args.qos

    def parametros(job, params, esperar=(), cualquiera=()):
        """Los parámetros con que se envía cada paso: los de makep.conf / defaults, o los de su envío anterior.
        cualquiera: de los de esperar, a los que espera con afterany (ESPERA_A)"""
        qos = qos_de(job)
        if params is None:  # (sin cola: --dry-run sin -q)
            return build_job_params(parser.parse_args([job] + (["--queue", args.queue] if args.queue else [])
                                                      + (["--qos", qos] if qos else [])
                                                      + (["--after", ":".join(esperar)] if esperar else [])), conf)
        job_params = dict(params, QOS_PRIORITY=qos)
        dep = dependencia(esperar, list((getattr(args, "esperar_tambien", None) or {}).get(job, [])) + list(cualquiera))
        if dep:
            job_params["DEPENDENCY"] = dep
        return job_params

    # lo que no tendría nada que hacer o se rechazaría al enviarlo (ligand sin ligandos, measures.txt que falta,
    # MM-GBSA con todos los ligandos enlazados, un --site que no se resuelve): antes de enviar nada, no a medias
    # Lo que el sistema no tiene (sin ligandos, MM-GBSA de un covalente: NadaQueHacer) se salta y se dice, y los demás
    # se envían (antes no se enviaba ninguno). Lo que es un error (measures.txt, --site) para todo, como antes
    # Y una máscara de los metadatos con un salto de línea (error_mascaras: envia_job la rechazaría a medias)
    motivos = []
    for job, params in pasos:
        suyos = parametros(job, params)
        motivos.append((job, params, error_mascaras(suyos) or validar_envio(job, suyos)))
    errores = [f"{job}: {e}" for job, _, e in motivos if e and not isinstance(e, NadaQueHacer)]
    if errores:
        print("Nothing submitted:\n  " + "\n  ".join(errores) + "\nTake them out of --jobs")
        return False
    saltados = [f"{job}: {e}" for job, _, e in motivos if e]
    if saltados:
        print("Skipped (nothing for them in this system):\n  " + "\n  ".join(saltados))
        pasos = sin_previos_de_nadie(args, [(job, params) for job, params, e in motivos if not e])
        if not pasos:
            # no enviar nada porque no hay nada que hacer no es un error (como el de --outdated): código 0, y en
            # makep pipeline desde la raíz esa réplica no sale como ERROR
            print("Nothing else to submit")
            return True
    if getattr(args, "dry_run", False):  # (makep submit-<job> no tiene --dry-run)
        if not args.outdated:
            print("It would submit: " + " ".join(j for j, _ in pasos))
        print("(--dry-run: nothing has been submitted)")
        return True
    enviados = {}  # job -> id de SLURM
    en_cola = getattr(args, "en_cola", None) or {}  # fulltraj / amb2gro ya en cola desde esta carpeta

    def previo_de(job):
        """El job al que espera en el pipeline, o None"""
        return PIPELINE_DEPENDE_DE.get(job) if lee_trayectoria(job, valores_job(conf or {}, job)) else None

    for job, params in pasos:
        previo = previo_de(job)
        if previo == "amb2gro" and "amb2gro" not in enviados and "amb2gro" not in en_cola:
            previo = "fulltraj"  # pca sin amb2gro en la lista (su .xtc ya vale): al menos esperar a fulltraj
        esperar = []
        if previo in enviados:
            esperar.append(enviados[previo])
        elif previo in en_cola:  # y lo que se pidió con --after (la cadena de producción), si hay
            esperar += [en_cola[previo]] + ([args.after] if args.after else [])
        elif args.after:
            esperar.append(args.after)
        esperar += (getattr(args, "esperar_tambien", None) or {}).get(job, [])  # el amb2gro viejo en cola (con_amb2gro)
        # y a los de ESPERA_A que van en este pipeline, con afterany
        tras = [enviados[otro] for otro in ESPERA_A.get(job, ()) if otro in enviados]
        esperar += tras

        # los mismos parámetros que el envío anterior (sus metadatos) si los hay, con la cola y QOS de ahora
        job_params = parametros(job, params, esperar, tras)
        # sin -q, cada job la suya (cola_del_job: su sección de makep.conf, la de JOBS_CONFIG o la general)
        cola = args.queue if getattr(args, "cola_explicita", True) else (cola_del_job(job, None, conf)[0]
                                                                         or args.queue)
        job_id = submitter.submit_job(job, cola, job_params)
        if not job_id:
            print(f"\nError submitting '{job}'. Jobs already submitted: "
                  + (", ".join(f"{j}={i}" for j, i in enviados.items()) or "none"))
            return False
        enviados[job] = f"{enviados[job]}:{job_id}" if job in enviados else job_id  # MM-GBSA: un envío por ligando

    if not enviados:
        return True
    print("\nPipeline submitted:" if getattr(args, "job", "pipeline") == "pipeline" else "\nSubmitted:")
    for job, job_id in enviados.items():
        previo = previo_de(job)
        espera = f"  (waits for {previo} {enviados[previo]})" if previo in enviados else ""
        print(f"  {job:<18} {job_id}{espera}")
    return True


def umbrales_a_mano(args, conf=None):
    """Los umbrales de las interacciones que se dieron en la línea de órdenes: los de args que no son los que ya dice
    makep.conf (sus valores son los "default" del parser: lo que coincide con ellos no se dio a mano, o da igual)"""
    if getattr(args, "job", None) not in CRITERIOS_JOBS:
        return []
    de_conf = valores_job(conf or {}, args.job)
    return [k for k in INTERACCIONES_UMBRALES if getattr(args, k, None) is not None
            and de_conf.get(k) != getattr(args, k)]


def build_job_params(args, conf=None):
    """Traduce los argumentos de la CLI a los parámetros que usa JobManager.envia_job. conf: el makep.conf de la
    carpeta (cargar_conf), para apuntar qué umbrales de las interacciones se dieron a mano ("UMBRALES_CLI": status
    no los compara con makep.conf y --outdated los conserva)"""
    job_params = {"QOS_PRIORITY": args.qos}
    a_mano = umbrales_a_mano(args, conf)
    if a_mano:
        job_params["UMBRALES_CLI"] = a_mano
    if args.cpus is not None:
        job_params["N_CPUS"] = args.cpus
    if args.after:
        job_params["DEPENDENCY"] = f"afterok:{args.after}"
    # Misma traducción que usa el menú con makep.conf
    job_params.update(job_params_desde(args.job, vars(args)))
    return job_params


def crear_medidas(ruta):
    """makep submit-measures --init: measures.txt de ejemplo para este sistema (no pisa uno que exista)"""
    from modulos.validar_envio import plantilla_medidas
    existente = ruta if os.path.exists(ruta) else (FICHERO_MEDIDAS_ANTIGUO if ruta == FICHERO_MEDIDAS
                                                   and os.path.exists(FICHERO_MEDIDAS_ANTIGUO) else None)
    if existente:
        print(f"{existente} already exists and is not touched (delete it, or use --file other.txt to write a new one)")
        return 1
    from modulos import proyecto
    # En la carpeta del proyecto (sin top): con el de la primera réplica. Ese measures.txt vale para todas
    sitios = ["."] + [p for _, reps in proyecto.replicas_desde(".") for _, p in reps if os.path.isdir(p)]
    texto, error = None, None
    for sitio in sitios:
        previa = os.getcwd()
        try:
            os.chdir(sitio)
            texto = plantilla_medidas()
            break
        except (ValueError, OSError) as e:
            error = error or e
        finally:
            os.chdir(previa)
    if texto is None:
        print(f"Could not read the topology of this folder: {error}")
        return 1
    with open(ruta, "w") as f:
        f.write(texto)
    print(f"Created {ruta} with commented examples of this system. Remove the # of the ones you want, edit them "
          "and run:")
    print(f"  makep submit-measures -q {cola_ejemplo()}")
    if len(sitios) > 1:
        print("(from here it is used by every replica that has no measures.txt of its own)")
    return 0


def por_replica(argv, args):
    """
    makep submit-*/pipeline según dónde se lance dentro de un proyecto (o de una carpeta con r1, r2...):
    - carpeta del proyecto o de un estado: lo mismo en la producción de cada réplica (rN/prod). El pipeline de una
      réplica cuya cadena de producción sigue en cola espera a su último job (como makep prod --analysis)
    - rN (con eq/ y prod/): en rN/prod
    - 01_build, 02_min, rN/eq: aquí si está lo que piden los jobs (rst2pdb: el top y sus restarts); si no, aviso de
      dónde va y de lo que falta
    None si aquí no toca (se envía en esta carpeta, como siempre)
    """
    from modulos import proyecto  # pone prog_jobs en el path
    from utils import ficheros, EXT_TRAYECTORIA
    if os.environ.get("MAKEP_REPLICA"):
        return None
    pipeline = args.job == "pipeline"
    comando = "pipeline" if pipeline else "submit-" + args.job.replace("_", "-")
    d = proyecto.lugar(".")
    if d["tipo"] in ("build", "min", "eq"):
        falta = FileValidator.falta_para(FileValidator.requiere_de((args.jobs or []) if pipeline else [args.job])
                                         or ["top", "nc"])
        if not falta:  # lo que necesita está aquí (rst2pdb en 02_min o en rN/eq): aquí, como en otra carpeta
            if args.replicas or args.state:
                print("--replicas and --state are for the project folder (or the one with r1, r2...): "
                      "here the job is submitted in this folder")
                return 1
            return None
        print(f"{proyecto.aqui_no(d, comando)}. Not here: {falta[0].lower()}{falta[1:]}")
        return 1
    if d["tipo"] == "replica":
        return proyecto.en_su_produccion(os.path.abspath(__file__), argv, d, comando)
    if d["tipo"] not in ("raiz", "estado") or ficheros(EXT_TRAYECTORIA):
        if args.replicas or args.state:
            print("--replicas and --state are for the project folder (or the one with r1, r2...): "
                  "here the job is submitted in this folder")
            return 1
        return None

    import status  # aquí: lee la carpeta
    grupos = proyecto.replicas_desde(".")
    if not args.queue and not getattr(args, "dry_run", False):
        sin = [os.path.relpath(p) for _, reps in grupos for _, p in reps if os.path.isdir(p)
               and not cola_del_job(args.job, None, cargar_conf(os.path.join(p, CONF_FILE)))[0]]
        if sin:
            print(falta_cola(comando, sin))
            return 1
    try:  # la cadena de prod de cada réplica y lo que ya está en cola: sin squeue no se sabe (nada se envía)
        vivos = {j[0] for j in proyecto.jobs_squeue(estricto=True)}
    except RuntimeError as e:
        print(str(e))
        return 1

    def preparar(c_prod):
        ids = []
        if os.path.exists(os.path.join(c_prod, amber_md.JOBS_FILE)):
            with open(os.path.join(c_prod, amber_md.JOBS_FILE)) as f:
                ids = [l for l in f.read().split() if l.isdigit()]
        cadena = ids[-1] if ids and ids[-1] in vivos else None
        if not ficheros(EXT_TRAYECTORIA, c_prod) and not (cadena and pipeline):
            return "No trajectory yet" + (" (its production is in the queue: makep pipeline waits for it)"
                                          if cadena else ""), []
        pedidos = set(args.jobs) if pipeline else {args.job}
        try:
            repetidos = {} if getattr(args, "outdated", False) else \
                {j: i for j, i in status.jobs_en_cola(c_prod, estricto=True).items() if j in pedidos}
        except RuntimeError as e:  # squeue no responde: un error, no una réplica saltada
            return proyecto.Fallo(str(e)), []
        en_cola = ", ".join(f"{j} {','.join(i)}" for j, i in repetidos.items())
        quedan = [j for j in (args.jobs if pipeline else [args.job]) if j not in repetidos]
        if repetidos and not quedan:  # --outdated ya mira la cola
            return ("Already in the queue: " + en_cola
                    + " (so it is not done twice: cancel it or submit from its folder)"), []
        extra = []
        if repetidos:
            # cada job por su cuenta: antes un rmsd en cola en r1 hacía saltar r1 entera, y su sasa no se enviaba.
            # Los que esperan a uno de la cola, a ese (submit_job lo mira en la réplica)
            print(f"Already in the queue: {en_cola} (not submitted again). The pipeline submits {' '.join(quedan)}")
            extra = ["--jobs"] + quedan
        espera = [args.after] if args.after else []
        if cadena and pipeline:
            espera.append(cadena)
            print(f"Its production is still running: the pipeline waits for its last job ({cadena}). To analyse "
                  f"what there is now: cd {os.path.relpath(c_prod)} && makep pipeline ...")
        elif cadena:
            print("Its production is still running: this job uses the trajectory there is now")
        return None, extra + (["--after", ":".join(espera)] if espera else [])

    return proyecto.en_cada_replica(os.path.abspath(__file__),
                                    rutas_absolutas(proyecto.quitar_opcion(argv, ("--after",))), args,
                                    comando, preparar)


# Las opciones que llevan ficheros, y cuántos: las de antes y las de la tabla de los jobs
OPCIONES_FICHERO = dict({"--super-ref": 1, "--super-top": 1, "--file": 1, "--fichero": 1},
                        **opciones_jobs.flags_fichero())


def rutas_absolutas(argv):
    """Los ficheros de las opciones que los llevan, con su ruta absoluta si existen desde aquí: el comando se repite en
    cada rN/prod, y '--super-ref 00_source/x.pdb' dado en la raíz se buscaba en cada réplica (does not exist)"""
    res, quedan, puntos = [], 0, False
    for a in argv:
        if puntos and not a.startswith("-"):  # los de --site-points: [NOMBRE=]FICHERO, tantos como haya
            nombre, igual, ruta = a.rpartition("=")
            if os.path.exists(ruta):
                a = nombre + igual + os.path.abspath(ruta)
            res.append(a)
            continue
        puntos = a == "--site-points"
        if quedan and os.path.exists(a):
            a = os.path.abspath(a)
        elif "=" in a and a.split("=", 1)[0] in OPCIONES_FICHERO and os.path.exists(a.split("=", 1)[1]):
            a = f"{a.split('=', 1)[0]}={os.path.abspath(a.split('=', 1)[1])}"
        quedan = OPCIONES_FICHERO[a] if a in OPCIONES_FICHERO else max(0, quedan - 1)
        res.append(a)
    return res


def main(argv=None):
    """Main entry point"""
    errores = comprobar_jobs() + comprobar_claves()
    if errores:  # JOBS_CONFIG mal editado: mejor avisar aquí que con un error raro más adelante
        print("Errors in JOBS_CONFIG (core_37/modulos/config.py) or in the site profile:\n  " + "\n  ".join(errores))
        return 1
    argv = list(sys.argv[1:] if argv is None else argv)
    if argv and argv[0] in ALIAS_JOBS:  # makep submit-medidas -> measures
        argv[0] = ALIAS_JOBS[argv[0]]
    conf = cargar_conf()  # makep.conf de la carpeta de la simulación (si existe)
    parser = create_parser(conf)
    args = parser.parse_args(argv)
    if args.job == "measures" and args.init:
        return crear_medidas(args.file or FICHERO_MEDIDAS)
    rc = por_replica(argv, args)  # en la carpeta del proyecto: en cada réplica
    if rc is not None:
        return rc
    args.cola_explicita = cola_explicita(argv)
    if args.job != "pipeline":
        args.queue, origen = cola_del_job(args.job, args.queue if args.cola_explicita else None, conf)
        if origen == "job":
            print(f"(queue {args.queue}: the one of {args.job} by default, "
                  f"{cola_propia(args.job)[1]}. -q, or 'queue =' in [{args.job}] of {CONF_FILE}, "
                  "to send it to another one)")
    if not args.queue and not (args.job == "pipeline" and args.dry_run):
        print(falta_cola("pipeline" if args.job == "pipeline" else "submit-" + args.job.replace("_", "-")))
        return 1
    rc = no_enviar_rst2pdb(args)
    if rc is not None:
        return rc
    if conf:
        usados = {k: v for k, v in valores_job(conf, args.job).items() if getattr(args, k, None) == v}
        if usados:
            print(f"(from {CONF_FILE}: " + ", ".join(f"{k}={v}" for k, v in usados.items()) + ")")
    
    # Initialize submitter
    try:
        submitter = CLIJobSubmitter()
    except Exception as e:
        print(f"Error initializing environment: {e}")
        return 1

    if args.job == "pipeline":
        # --qos dado aquí manda en todos; si no, cada job la de su sección de makep.conf (antes la del pipeline en
        # todos: [mmgbsa] qos = normal no hacía nada en un pipeline)
        args.qos_explicita = any(a == "--qos" or a.startswith("--qos=") for a in argv)
        return 0 if run_pipeline(submitter, args, conf) else 1

    # un análisis que lee la trayectoria completa: con lo que tiene que esperar delante, como en el pipeline
    try:
        pasos = previos_del_job(args, conf)
    except RuntimeError as e:  # squeue no responde: no se sabe si fulltraj ya está en cola
        print(str(e))
        return 1
    if pasos:
        return 0 if run_pipeline(submitter, args, conf, pasos=pasos) else 1

    # Submit the job
    success = submitter.submit_job(args.job, args.queue, build_job_params(args, conf))
    
    return 0 if success else 1


if __name__ == "__main__":
    sys.exit(main())
