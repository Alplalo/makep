# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

import errno
import math
import os
import re
import stat
import sys
import time
from pathlib import Path

try:
    from modulos import sitio as _sitio
except ImportError:
    # los jobs cargan este fichero por su ruta (analisis.py, topologia.py, cluster.py), sin core_37 en sys.path:
    # sitio.py, de esta misma carpeta
    import importlib.util as _ilu
    _spec_sitio = _ilu.spec_from_file_location("makep_sitio",
                                               os.path.join(os.path.dirname(os.path.abspath(__file__)), "sitio.py"))
    _sitio = _ilu.module_from_spec(_spec_sitio)
    _spec_sitio.loader.exec_module(_sitio)

# Raíz del proyecto (programas/), calculada desde este fichero:
# core_37/modulos/config.py -> parents[2]
PROG_ROOT = Path(__file__).resolve().parents[2]

# La lista con la que se hicieron los análisis hasta 11/2026: un residuo de la cadena con un nombre que no estaba
# (los de AMINO_ACIDS_NUEVOS u otro cualquiera) salía como ligando y partía su cadena. status compara con ella
# (vigencia.cadena_sin_apuntar): no se le añade nada
AMINO_ACIDS_ANTES = [
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
    "ACE", "CYX", "HID", "HIE", "HIP", "LYN", "MSE", "NME", "PTR", "TH5",
    "TYS", "TYZ", "UNK", "GLH", "ASH", "LYH", "ARN", "HSE",
    "CYM", "TYM",  # Cys y Tyr desprotonadas (las que coordinan un metal: sitios de MCPB.py)
    "HSD", "HSP", "NHE",  # His de CHARMM (un top de chamber/CHARMM-GUI) y el cap NH2 (utils.CAPS)
    # aminoácidos modificados que monta Amber (utils.MODIFICADOS_AMBER: fosforilados, hidroxiprolina, acetil-lisina)
    "SEP", "TPO", "S1P", "T1P", "Y1P", "HYP", "ALY",
]
# Los que faltaban, para donde no hay enlaces que mirar (una máscara por nombres, un top sin leer; con el top, un
# residuo de la cadena es proteína por sus enlaces: utils.residuos_de_cadena)
AMINO_ACIDS_NUEVOS = [
    "S2P", "T2P", "Y2P",  # fosfoserina, fosfotreonina y fosfotirosina dianiónicas de otras bases de parámetros (en
                          # Amber, SEP, TPO y PTR de phosaa)
    "H1D", "H2D", "H1E", "H2E",  # fosfohistidinas de phosaa (en ND1 o NE2, carga 0 o -1)
    "AS4", "AS2", "GL4", "GL2",  # Asp y Glu de pH constante (constph.lib, phmd.lib)
    "NLN", "OLS", "OLT", "OLP",  # Asn, Ser, Thr e hidroxiprolina con un glicano unido (GLYCAM)
    "AZF", "CNX", "CYF",  # modAA: azidofenilalanina, la Cys con el marcador de espín y cianofenilalanina
]
AMINO_ACIDS = AMINO_ACIDS_ANTES + AMINO_ACIDS_NUEVOS

# Residuos a evitar en análisis
RES_TO_AVOID = ["WAT", "Cl-", "Na+", "MG", "K+", "SOD", "CLA"]

# Residuos de membrana/lípidos comunes
MEMBRANE_RESIDUES = [
    "POPC", "POPE", "POPS", "POPG", "DOPC", "DOPE", "DPPC", "DPPE",
    "DMPC", "DLPC", "DSPC", "CHOL", "CHL1", "DCLE",
    "PIMA", "PIMD", "PIM", "PID", "PA", "PC", "PE", "PG", "PI", "PS",
    "LPP", "OL", "LA", "MY", "ST", "AR", "DHA", "CER",
    # Lipid21 (packmol-memgen / makep system build con membrane): las cabezas y colas que faltaban
    "CHL", "LAL", "PGR", "PGS", "PH-", "SA", "SPM",
    # Lipid_ext (la extensión de packmol-memgen): cardiolipina (CLI, con 4 colas), PI con un fosfato, lisolípidos y
    # esteroles. Sin estas, MM-GBSA tomaba cada cardiolipina por un ligando y la minimización no soltaba sus cabezas
    "CLI", "PI3", "PI4", "PI5", "PC1", "PC2", "PE1", "PE2", "PG1", "PG2", "ERG", "CAM", "SIT", "STI"
]

# Máscara por defecto para eliminar agua e iones en cpptraj (única para todos los jobs)
STRIP_MASK = "WAT,Na+,Cl-,K+,SOD,CLA"

# Referencia del propio sistema: se usa el primer restart que coincida, en este orden
# (min/eq: protocolo propio; step6.x_equilibration: CHARMM-GUI). Sin extensión: vale
# cualquiera de utils.EXT_RESTART (.rst, .rst7, .ncrst, .r); "min2" no coincide con "min20"
PRIORIDADES_REF = ["min2", "eq6", "eq_6", "eq5", "eq_5", "eq4", "eq_4", "eq3", "eq_3", "eq2", "eq_2",
                   "eq1", "eq_1",
                   "step6.6_equilibration", "step6.5_equilibration", "step6.4_equilibration",
                   "step6.3_equilibration", "step6.2_equilibration", "step6.1_equilibration",
                   "_099_", "eq_press"]

# Configuración básica de clustering
CLUSTERING_CONFIG = {
    "num_clusters": 6,
    "method": "hieragglo",
    "default_stride": 1
}

# Lo del sitio donde corre makep, de su perfil (el de MAKEP_SITE, o el que dice sites/default: sitio.ruta_perfil),
# leído por modulos/sitio.py. Las colas, el grupo, el QOS por defecto, la memoria que da SLURM, los usuarios y el
# software de los jobs (conda, Gaussian, ORCA, xTB, fpocket), con los nombres de siempre (abajo): nada más de makep lee
# el perfil. Un perfil que no está o está mal para makep con lo que le pasa, sin traza (en el portal y en los jobs)
try:
    _SITIO = _sitio.cargar()
except _sitio.ErrorPerfil as _e:
    sys.exit(f"Error: {_e}")
PERFIL_SITIO = _SITIO["PERFIL"]
NOMBRE_SITIO = _SITIO["NOMBRE_SITIO"]
# los grupos que comparten los nodos (validate_queue.py)
GRUPOS = _SITIO["GRUPOS"]

# Quién usa makep (env_utils.who_ejec, logger.apuntar_envio): las cuentas que pueden y el nombre de cada una en el
# registro
POSIBLES_NOMBRES = _SITIO["POSIBLES_NOMBRES"]
USUARIOS_PERMITIDOS = _SITIO["USUARIOS_PERMITIDOS"]

UPDATES_PATH = str(PROG_ROOT / "core_37" / "updates.txt")

JOBS_PATH = str(PROG_ROOT / "prog_jobs")

# El conda (Miniforge) de los jobs que activan un entorno ([software] miniforge del perfil)
MINIFORGE_HOME = _SITIO["MINIFORGE_HOME"]
# Los entornos de conda de los jobs ("entorno" de JOBS_CONFIG): su nombre -> su carpeta ([software] env <nombre>). El
# que cambia con la cola (el de los análisis con GPU, con el CUDA de sus nodos) va en "entornos" de esa cola en QUEUES
# (env <nombre> de su [queue]), y ese gana. mol: pdb2pqr y PROPKA (el review, la protonación, system)
ENTORNOS = _SITIO["ENTORNOS"]
MOL_ENV_PATH = ENTORNOS.get("mol", "")
# Los que makep conoce: que falte uno en el perfil no es un JOBS_CONFIG mal escrito (comprobar_jobs)
ENTORNOS_DE_MAKEP = ("mol",)

# Gaussian para las cargas RESP de los ligandos (makep system params, [parameters] RES = resp) y los modelos QM de
# MCPB.py ([gaussian] del perfil; en el clúster de origen, lo mismo en las dos colas: init_gaussian.sh de la
# parametrización
# del FADH2). "init": líneas de bash del job; cpus/mem_gb/time: los del job de Gaussian (la optimización de los H y
# el ESP HF/6-31G*). Los de BCC: 1 CPU, PARAMS_BCC
GAUSSIAN = _SITIO["GAUSSIAN"]
PARAMS_BCC = {"cpus": 1, "mem_gb": 4, "time": "12:00:00"}
# El resp de los ajustes RESP (ligandos con resp y el finish de MCPB.py), [software] resp_module del perfil: en el
# clúster de origen el de amber/26 acaba con Segmentation fault, también con la pila sin límite, y el de amber/24 no,
# con el mismo
# ESP
MODULO_RESP = _SITIO["MODULO_RESP"]
# ORCA para los modelos QM de los sitios metálicos ([general] qm = orca en system.conf, prog_jobs/puente_orca.py),
# [orca] del perfil: su carpeta (se llama por su ruta completa: lanza su propio MPI con %pal, un proceso por tarea
# de SLURM, --ntasks), procesos, GB por proceso y tiempo. El entorno de cada cola, en "orca" de QUEUES (en el clúster de
# origen,
# probado: una con un script propio, la otra con el módulo openmpi/4.1.4 y PMIX_MCA_gds=hash: el
# OpenMPI propio de ORCA está compilado en otro nodo y no arranca en estos)
ORCA = _SITIO["ORCA"]
# makep submit-pockets: mdpocket (fpocket 4) de este entorno ([software] fpocket_env). mdpocket copia cada argumento a
# 8 bytes (sizeof de un puntero): prog_jobs/pockets.py lo llama con argumentos de 7 letras o menos y con la
# trayectoria en DCD (con NetCDF se cae al leer el primer frame; probado con fpocket 4.0.3, 4.1.1, 4.2.2 y 4.2.3 de
# conda-forge)
FPOCKET_ENV = _SITIO["FPOCKET_ENV"]
# [metals] X = mcpb relax: GFN2-xTB con el entorno de los fits de GFN2-xTB (xTB 6.7.1, xtb-python), no uno del
# entorno mol: así es siempre la misma versión validada ([xtb] del perfil: su python y los recursos del prep del sitio)
XTB = _SITIO["XTB"]

# Logging configuration: el registro de lo que hace cada usuario (envíos, inputs). Dónde: log de [site] del perfil
# (una ruta relativa, en la carpeta del programa: makep_program.log en el clúster de origen, el del grupo), o
# ~/.makep/makep.log
# sin la clave (el de cada cuenta: la instalación puede no ser suya); log = off no lo escribe. Con MAKEP_LOG en el
# entorno, en otro sitio (una prueba que no puede escribir en la copia del grupo: su carpeta), y con MAKEP_LOG=off
# (o 0, none, no, vacío) no se escribe (ruta_log)
LOG_APAGADO = ("", "0", "off", "none", "no")
LOG_DEFECTO = os.path.expanduser(os.path.join("~", ".makep", "makep.log"))  # su carpeta la crea logger.py


def ruta_log_perfil(valor):
    """La ruta del registro según log de [site]: LOG_DEFECTO sin la clave, None con off, y la ruta con ~ y $VAR
    expandidos (relativa: en la carpeta del programa)"""
    if valor is None:
        return LOG_DEFECTO
    if valor.strip().lower() in LOG_APAGADO:
        return None
    ruta = os.path.expanduser(os.path.expandvars(valor.strip()))
    return os.path.join(str(PROG_ROOT), ruta)  # con la / del final, si la lleva (Path la quita: crear_compartido)


LOG_PATH = ruta_log_perfil(_SITIO["LOG"])


def fijar_rutas(entorno):
    """MAKEP_LOG y MAKEP_SPEEDS del entorno, si son una ruta relativa, desde la carpeta de ahora. Al importar config.py
    es la de la orden: así vale la misma para lo que makep corre en otra (makep prod en cada réplica, un job)"""
    for variable in ("MAKEP_LOG", "MAKEP_SPEEDS"):
        valor = entorno.get(variable, "").strip()
        if valor.lower() not in LOG_APAGADO and not os.path.isabs(os.path.expanduser(valor)):
            entorno[variable] = os.path.join(os.getcwd(), valor)


fijar_rutas(os.environ)


def ruta_log(entorno=None):
    """La ruta del registro de makep: la de MAKEP_LOG si está en el entorno (None si la apaga), o LOG_PATH"""
    valor = (os.environ if entorno is None else entorno).get("MAKEP_LOG")
    if valor is None:
        return LOG_PATH
    if valor.strip().lower() in LOG_APAGADO:
        return None
    return os.path.expanduser(valor.strip())


def _crear_con_permisos(ruta, del_grupo, cabecera):
    """Crea ruta (FileExistsError si ya está) con su cabecera en una sola escritura. del_grupo: con el grupo de su
    carpeta y, diga lo que diga el umask, con permiso de lectura y escritura para él. O_APPEND: la cabecera no pisa la
    línea que otra orden haya puesto antes"""
    fd = os.open(ruta, os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_APPEND, 0o666)
    try:
        if del_grupo:
            try:
                grupo = os.stat(os.path.dirname(ruta)).st_gid
                if os.fstat(fd).st_gid != grupo:
                    os.fchown(fd, -1, grupo)
            except OSError:  # la cuenta no está en ese grupo: se queda con el suyo
                pass
            try:
                os.fchmod(fd, stat.S_IMODE(os.fstat(fd).st_mode) | 0o060)
            except OSError:  # un disco sin permisos de Unix: como lo creó
                pass
        if cabecera:
            os.write(fd, cabecera.encode())
    finally:
        os.close(fd)


def crear_compartido(ruta, cabecera=""):
    """Crea el registro o el fichero de velocidades (rendimiento.py) si no está, con su cabecera. Fuera de ~/.makep es
    del grupo (en un sitio con una cuenta por persona lo escriben todas). Uno que ya está no se toca.

    Se prepara con otro nombre y os.link le da el suyo, que falla si otra orden lo creó antes: así nadie lo ve a medio
    hacer, y la primera línea de otra cuenta no se pierde entre crearlo y darle los permisos. En un disco sin enlaces
    se crea en su sitio (_espera_permisos)"""
    if os.path.exists(ruta):  # sin esto, en una carpeta sin permiso un NFS puede contestar EACCES y no que ya está
        return
    if os.path.basename(ruta) in ("", "."):  # una carpeta que no está: realpath le quita la / y saldría un fichero
        raise NotADirectoryError(errno.ENOTDIR, os.strerror(errno.ENOTDIR), ruta)
    final = os.path.realpath(ruta)  # de un enlace a un fichero que aún no está, su destino
    de_la_cuenta = os.path.realpath(os.path.dirname(LOG_DEFECTO)) + os.sep
    carpetas = [os.path.realpath(os.path.dirname(x)) + os.sep for x in (ruta, final)]
    del_grupo = not any(c.startswith(de_la_cuenta) for c in carpetas)
    provisional = f"{final}.{os.urandom(8).hex()}"
    try:
        _crear_con_permisos(provisional, del_grupo, cabecera)
        try:
            os.link(provisional, final)
        except FileExistsError:  # otra orden, mientras tanto
            pass
        except OSError:  # un disco sin enlaces
            try:
                _crear_con_permisos(final, del_grupo, cabecera)
            except FileExistsError:
                pass
    except OSError as e:  # una carpeta que no está o sin permiso: se dice con el nombre que conoce el usuario
        if e.filename == provisional:
            e.filename = ruta
        raise
    finally:
        try:
            os.unlink(provisional)
        except OSError:  # no se llegó a crear
            pass


RECIEN_CREADO = 10  # s desde que se escribió: un fichero que otra cuenta puede estar creando todavía
ESPERA_PERMISOS = 0.4  # s que se esperan sus permisos, una vez por fichero (son dos: menos de 1 s por orden)
_esperados = set()  # los ficheros que ya ha esperado este proceso


def _espera_permisos(ruta):
    """Tras un PermissionError, si hay que abrir ruta otra vez: en un disco sin enlaces otra cuenta puede acabar de
    crearlo sin haberle dado aún los permisos. Entonces está vacío (la cabecera va detrás: _crear_con_permisos), y se
    esperan. Con algo escrito ya los tiene. Uno que nadie ha escrito en los últimos RECIEN_CREADO s no se espera. Es
    la fecha de modificación: la de creación no la da el os.stat de Linux. Uno viejo que alguien acaba de tocar cuenta
    como nuevo: se abre otra vez y, si está vacío, tras una espera de menos de 1 s que no sirve. No se pierde nada"""
    visto = os.stat(ruta)
    if abs(time.time() - visto.st_mtime) > RECIEN_CREADO:
        return False
    if not visto.st_size and ruta not in _esperados:
        _esperados.add(ruta)
        time.sleep(ESPERA_PERMISOS)
    return True


def abrir_compartido(ruta, modo, cabecera="", **texto):
    """open(ruta, modo) del registro o del fichero de velocidades. Si no está (la primera vez, o si alguien lo quitó
    con makep abierto), lo crea crear_compartido y nunca este open, que lo dejaría con el umask y sin cabecera"""
    def sin_crear(camino, flags):
        return os.open(camino, flags & ~os.O_CREAT)

    def abrir():
        try:
            return open(ruta, modo, opener=sin_crear, **texto)
        except PermissionError:
            if not _espera_permisos(ruta):
                raise
            return open(ruta, modo, opener=sin_crear, **texto)
    try:
        return abrir()
    except FileNotFoundError:
        crear_compartido(ruta, cabecera)
        return abrir()


# Input validation settings
MAX_PROCESSOR_ATTEMPTS = 3
MIN_PROCESSORS = 1

# Versión de Amber: se fija en "modules" de cada cola (amber/26). Sin versión,
# "module load amber" carga amber/2022_multigpu_g19 por defecto.

# SLURM memory (GPU jobs), gpu_min_mem_gb del perfil. En el clúster de origen, 10: no bajarlo (en gpu2 el límite de
# memoria
# virtual del job es 1,1 x --mem, y pmemd.cuda de amber/26 (CUDA 12.8) no arranca con 4 GB ("SetSim copy to cSim
# failed out of memory"); con 10 sí, ronda 9g)
GPU_BASE_MEM_GB = _SITIO["GPU_BASE_MEM_GB"]
# CPUs de cada job de la producción (sub_prod.sh): pmemd.cuda tiene una ocupada todo el rato, y la otra es para la
# copia de cada bloque al NFS, que va en segundo plano mientras la GPU hace el siguiente
CPUS_PROD = 2

# Jobs: ÚNICO sitio donde se describe cada uno (menú, CLI, pipeline, status, report, validación, Makefile y
# autocompletado lo sacan de aquí). La clave es el número del menú. Campos:
#   script        prog_jobs/<script>.py y nombre en la CLI (makep submit-<script con - en vez de _>)
#   alias         nombres antiguos del job (siguen valiendo en makep submit-*, --jobs y las secciones de makep.conf)
#   requiere      ficheros que tiene que haber para enviarlo (FileValidator: top, nc, rst, xtc)
#   necesita      "ligandos" / "lipidos": lo que tiene que haber en el top (validar_envio.motivo_no_enviar; sin ello
#                 no se envía, tampoco en un pipeline, en vez de fallar en el nodo)
#   resultados    globs de lo que deja en la carpeta (status: "resultados" / "-")
#   meta          globs de sus metadatos (utils.guardar_meta) o None. Con ellos, un job que acaba sin haberlos dejado en
#                 su scratch ha fallado, y no se copia (jobs.lineas_resultados)
#   copiar        lo que se copia del scratch a la carpeta al acabar (jobs.lineas_resultados: solo con todo entero, y lo
#                 de un job que falla, a <nombre>.failed_<id>), como va en el guion: carpetas del scratch, con
#                 "$SCRATCH_DIR" entre comillas (puede tener espacios). Una que acaba en / (la de rmsd) no va como
#                 carpeta: va lo que tiene dentro, suelto (la única de su job). Con copia_directa, también comodines,
#                 fuera de las comillas
#   copia_directa True si se copia derecho a la carpeta, también cuando falla: fulltraj (su *mdfull.nc puede ser de
#                 decenas de GB, no cabe dos veces, y sus ficheros llevan su propia protección, fulltraj.PARCIAL)
#   por_ligando   True si va un job por ligando, varios a la vez en la misma carpeta de resultados, con una subcarpeta
#                 cada uno: uno que acaba no quita lo que dejó el fallo de otro ligando
#   depende_de    job que tiene que acabar antes en el pipeline (afterok); sin él no se relanza con --desactualizados
#   espera_a      jobs a los que espera si van en el mismo pipeline (afterany: si fallan, este sigue sin ellos).
#   ayuda         descripción en makep help / submit_job.py -h
#   menu          texto en el submenú de análisis (los "4.x", en orden; sin él, el nombre del script)
#   trozos        True si lee los trozos de la dinámica y no la *mdfull.nc (membrane: fulltraj gira la membrana)
#   tramo         acepta --tramo (utils.resolver_tramo); el texto es lo que hace sin él (para la ayuda)
#   mem           memoria por defecto en GB (#SBATCH --mem; --mem / "mem =" de makep.conf la cambian): ver mem_job
#   mem_por_cpu   GB más por cada CPU pedida (jobs que abren un proceso por CPU: fulltraj, mmgbsa)
#   strip_key / frames_key / super_ref   grupos de parámetros que acepta (sim_config.job_params_desde)
#   params        (jobs nuevos) sus opciones propias se guardan juntas en job_params[params] y se pasan tal cual al
#                 script (min_occupancy 5 -> --min-occupancy 5). Las opciones, en su tabla de prog_jobs/opciones_jobs.py
#                 ("opciones" sale de ahí: sus dest, abajo)
#   seleccion_parcial   la opción propia con la que el job hace solo una parte de lo suyo (ligand --ligand 9LI):
#                 --outdated la quita y lo rehace todo (vigencia.params_relanzar: con ella guardada, se rehacía solo
#                 esa parte y lo demás, de otro tramo o de otro método, se descartaba sin avisar)
#   sin_trayectoria   la opción propia con la que el job no lee la trayectoria : con ella no pide
#                 "nc" ni espera a fulltraj (lee_trayectoria, requiere_job)
#   top_opcion    la opción propia con la que se le da el top: con ella no pide el de la carpeta
#   gpu           sin él, el job va en CPUs. "opcional": en CPUs, y con --gpu en una GPU (su versión de CPU es la
#                 referencia); "siempre": siempre con una GPU (con_gpu). Con GPU, la memoria nunca es menos de
#                 GPU_BASE_MEM_GB, y los nodos de gpu_exclude de la cola no se usan
#   entorno       el entorno de conda que activa ("mol": pdb2pqr y PROPKA): su carpeta, de "entornos" de la
#                 cola o de ENTORNOS (entorno_job)
#   time, name_suffix, n_cpus, modules   lo del script SBATCH
# El orden es el del menú y el del pipeline (cada job después del que depende).
JOBS_CONFIG = {
    "1": {
        "script": "fulltraj",
        "ayuda": "Builds the full trajectory from the chunks (if there is one already, only adds the new chunks)",
        "requiere": ["top", "nc"],
        "resultados": ["*mdfull.nc"],
        "meta": None,
        "copiar": ['"$SCRATCH_DIR"/*mdfull.nc', '"$SCRATCH_DIR"/*mdfull.frames', '"$SCRATCH_DIR"/*mdfull.json'],
        "copia_directa": True,
        "strip_key": "FULLTRAJ_OPTIONS",
        "super_ref": True,
        "params": "FULLTRAJ",
        "time": "8:00:00",
        "mem": 4,
        "mem_por_cpu": 2,
        "name_suffix": "_f",
        "n_cpus": 16,
        "modules": ["cuda", "amber", "python"]
    },
    "2": {
        "script": "rst2pdb",
        "ayuda": "Converts the .rst files (or frames of the run, --frames) to PDB",
        "requiere": ["top", "rst"],
        "resultados": ["pdb"],
        "meta": None,
        "copiar": ['"$SCRATCH_DIR"/pdb'],
        "strip_key": "RST2PDB_OPTIONS",
        "super_ref": True,
        # frames de la dinámica (--frames de la CLI; pdb_frames: "frames" de makep.conf es el número de MM-GBSA)
        "params": "RST2PDB",
        # membrane_view: con membrana, sin ajustar nada (la proteína en el centro del plano y la bicapa plana)
        # restarts: --rst, solo esos restarts de la carpeta (los demás PDB de pdb/ se quedan)
        "time": "2:00:00",
        "mem": 4,
        "name_suffix": "_r2p",
        "n_cpus": 1,
        "modules": ["cuda", "amber", "python"]
    },
    "3": {
        "script": "amb2gro",
        "ayuda": "Converts the AMBER trajectory to GROMACS (.xtc)",
        "requiere": ["top", "nc"],
        "resultados": ["amber2gromacs"],
        "meta": ["amber2gromacs/makep_meta.json"],
        "copiar": ['"$SCRATCH_DIR"/amber2gromacs'],
        "depende_de": "fulltraj",
        "time": "6:00:00",
        "mem": 4,
        "name_suffix": "_a2g",
        "n_cpus": 1,
        "modules": ["cuda", "amber", "python"]
    },
    # Analysis jobs
    "4.1": {
        "script": "rmsd",
        "menu": "rmsd/rmsf",
        "ayuda": "RMSD and RMSF",
        "etiqueta": "RMSD/RMSF",
        "requiere": ["top", "nc"],
        "resultados": ["plots_rmsdf", "rmsd_prot.dat"],
        "meta": ["rmsd_meta.json"],
        "copiar": ['"$SCRATCH_DIR"/rmsd/'],
        "depende_de": "fulltraj",
        "tramo": "all",
        "strip_key": "RMSD_STRIP_OPTIONS",
        "frames_key": "RMSD_FRAMES",
        "super_ref": True,
        "time": "6:00:00",
        "mem": 8,
        "name_suffix": "_r",
        "n_cpus": 1,
        "modules": ["cuda", "amber", "python"]
    },
    "4.2": {
        "script": "sasa",
        "menu": "sasa",
        "ayuda": "Solvent accessible surface area",
        "requiere": ["top", "nc"],
        "resultados": ["sasa_results", "plots_sasa"],
        "meta": ["sasa_results/makep_meta.json"],
        "copiar": ['"$SCRATCH_DIR"/plots_sasa', '"$SCRATCH_DIR"/sasa_results'],
        "depende_de": "fulltraj",
        "tramo": "--percent",
        "time": "12:00:00",
        "mem": 8,
        "name_suffix": "_s",
        "n_cpus": 4,                  # el LCPO en hilos: 3,6 veces más rápido que con 1
        "modules": ["cuda", "amber", "python"]
    },
    "4.3": {
        "script": "cluster",
        "menu": "clustering",
        "ayuda": "Clustering of conformations",
        "requiere": ["top", "nc"],
        "resultados": ["clustering_results"],
        "meta": ["clustering_results/makep_meta.json"],
        "copiar": ['"$SCRATCH_DIR"/clustering_results'],
        "depende_de": "fulltraj",
        "tramo": "50%, with a larger stride above 10 000 frames",
        "frames_key": "CLUSTERING_FRAMES",
        "params": "CLUSTER",          # --max-frames (antes no se podía dar: siempre 10 000) y --protein-mask
        "super_ref": True,
        "time": "12:00:00",
        "mem": 16,
        "name_suffix": "_cl",
        "n_cpus": 4,
        "modules": ["cuda", "amber", "python"]
    },
    "4.4": {
        "script": "pca",
        "menu": "pca",
        "ayuda": "PCA with GROMACS",
        "requiere": ["top", "xtc"],
        "resultados": ["pca_results"],
        "meta": ["pca_results/makep_meta.json"],
        "copiar": ['"$SCRATCH_DIR"/pca_results'],
        "depende_de": "amb2gro",
        "tramo": "all",
        "frames_key": "PCA_FRAMES",
        "params": "PCA",              # --modes (antes solo a mano en pca.py)
        "time": "12:00:00",
        "mem": 16,
        "name_suffix": "_pca",
        "n_cpus": 8,
        "modules": ["cuda", "amber", "gromacs", "python"]
    },
    "4.5": {
        "script": "pockets",
        "menu": "pockets (mdpocket or the makep engine: cavities along the trajectory)",
        "ayuda": "Pockets along the trajectory with mdpocket (fpocket) or the grid engine of makep (--engine makep): "
                 "where they are, in how many frames, their volume in each frame and the residues that line them. "
                 "Without water and ions, and without lipids unless --lipids wall",
        "requiere": ["top", "nc"],
        "resultados": ["pockets_results", "plots_pockets"],
        "meta": ["pockets_results/makep_meta.json"],
        "copiar": ['"$SCRATCH_DIR"/pockets_results', '"$SCRATCH_DIR"/plots_pockets'],
        "depende_de": "fulltraj",
        "tramo": "all, with a larger stride above 1000 frames",
        "params": "POCKETS",
        "time": "12:00:00",
        "mem": 8,
        "name_suffix": "_pk",
        "n_cpus": 8,
        # sin -q ni "queue =" en [pockets] de makep.conf, la que diga el perfil ("default pockets" de una [queue]:
        # cola_propia)
        "modules": ["cuda", "amber", "python"]
    },
    "4.6": {
        "script": "mmgbsa",
        "menu": "mm-gbsa (binding energy of each ligand)",
        "ayuda": "MM-GBSA: binding energy of each ligand (MMPBSA.py)",
        "requiere": ["top", "nc"],
        "necesita": "ligandos",
        "resultados": ["mmgbsa_results/*/summary.json", "mmgbsa_results/resumen.json"],
        "meta": ["mmgbsa_results/*/makep_meta.json"],
        "copiar": ['"$SCRATCH_DIR"/mmgbsa_results'],
        "por_ligando": True,
        "depende_de": "fulltraj",
        "tramo": "--percent",
        "time": "12:00:00",
        "mem": 4,
        "mem_por_cpu": 2,
        "name_suffix": "_mm",
        "n_cpus": 8,
        # python antes que amber: MMPBSA.py tiene que usar el Python de AmberTools (MMPBSA_mods)
        "modules": ["python", "amber"]
    },
    "4.7": {
        "script": "measures",
        "alias": ["medidas"],
        "menu": "distances / angles / dihedrals (measures.txt)",
        "ayuda": "Distances, angles and dihedrals (measures.txt and/or --measure)",
        "requiere": ["top", "nc"],
        # Los de antes (medidas_results/, plots_medidas/) los encuentra utils.glob_preferente si no hay de estos
        "resultados": ["measures_results", "plots_measures"],
        "meta": ["measures_results/makep_meta.json"],
        "copiar": ['"$SCRATCH_DIR"/measures_results', '"$SCRATCH_DIR"/plots_measures'],
        "depende_de": "fulltraj",
        "tramo": "all",
        "time": "4:00:00",
        "mem": 4,
        "name_suffix": "_med",
        "n_cpus": 1,
        "modules": ["cuda", "amber", "python"]
    },
    "4.8": {
        "script": "membrane",
        "menu": "membrane (thickness, area per lipid, order of the tails)",
        "ayuda": "Membrane: thickness, area per lipid (box and Voronoi) and order parameters of the tails",
        "requiere": ["top", "nc"],
        "necesita": "lipidos",
        "resultados": ["membrane_results", "plots_membrane"],
        "meta": ["membrane_results/makep_meta.json"],
        "copiar": ['"$SCRATCH_DIR"/membrane_results', '"$SCRATCH_DIR"/plots_membrane'],
        # Lee los trozos, no la *mdfull.nc: fulltraj alinea la proteína con rms y gira la membrana
        "trozos": True,
        "tramo": "all",
        "params": "MEMBRANE",
        # ring_width: el ancho de los anillos del perfil radial alrededor de la proteína
        "time": "8:00:00",
        "mem": 8,
        "name_suffix": "_mem",
        "n_cpus": 1,
        "modules": ["cuda", "amber", "python"]
    },
    "4.9": {
        "script": "secstruct",
        "menu": "secondary structure (DSSP) and radius of gyration",
        "ayuda": "Secondary structure of each residue (DSSP, cpptraj secstruct) and radius of gyration of the "
                 "protein and of each chain",
        "requiere": ["top", "nc"],
        "resultados": ["secstruct_results", "plots_secstruct"],
        "meta": ["secstruct_results/makep_meta.json"],
        "copiar": ['"$SCRATCH_DIR"/secstruct_results', '"$SCRATCH_DIR"/plots_secstruct'],
        "depende_de": "fulltraj",
        "tramo": "all",
        "params": "SECSTRUCT",
        "time": "6:00:00",
        "mem": 8,
        "name_suffix": "_ss",
        "n_cpus": 1,
        "modules": ["cuda", "amber", "python"]
    },
    "4.10": {
        "script": "ligand",
        "menu": "ligand card (pose, residence in the site, native contacts)",
        "ayuda": "Ligand card, is it still bound and where: pose RMSD to the starting structure without refitting, "
                 "time in the site and exits, fraction of native contacts (Q) and the atom that moves most (reads "
                 "the chunks). With what it interacts: makep submit-interactions",
        "requiere": ["top", "nc"],
        "necesita": "ligandos",
        "resultados": ["ligand_results", "plots_ligand"],
        "meta": ["ligand_results/makep_meta.json"],
        "copiar": ['"$SCRATCH_DIR"/ligand_results', '"$SCRATCH_DIR"/plots_ligand'],
        # Lee los trozos: la partida del build tiene los átomos del top entero, y las poses llevan sus aguas
        "trozos": True,
        "tramo": "all",
        "params": "LIGAND",
        "seleccion_parcial": "ligand",
        "time": "8:00:00",
        "mem": 8,
        "name_suffix": "_lig",
        "n_cpus": 1,
        "modules": ["cuda", "amber", "python"]
    },
    "4.11": {
        "script": "bridges",
        "menu": "salt bridges and H bonds of the protein",
        "ayuda": "Salt bridges and H bonds of the protein (all of them, by residue pair): makep compare says which are "
                 "gained and lost from one state to another",
        "requiere": ["top", "nc"],
        "resultados": ["bridges_results", "plots_bridges"],
        "meta": ["bridges_results/makep_meta.json"],
        "copiar": ['"$SCRATCH_DIR"/bridges_results', '"$SCRATCH_DIR"/plots_bridges'],
        "depende_de": "fulltraj",
        "tramo": "all",
        "params": "BRIDGES",
        "time": "6:00:00",
        "mem": 8,
        "name_suffix": "_br",
        "n_cpus": 1,
        "modules": ["cuda", "amber", "python"]
    },
    "4.12": {
        "script": "metals",
        "menu": "metal sites (donors, distances, coordination number)",
        "ayuda": "Metal sites: the donors of each metal, their distances (start, minimized, dynamics, typical) and the "
                 "coordination number with the waters (reads the chunks: fulltraj has no water)",
        "requiere": ["top", "nc"],
        "necesita": "metales",
        "resultados": ["metals_results", "plots_metals"],
        "meta": ["metals_results/makep_meta.json"],
        "copiar": ['"$SCRATCH_DIR"/metals_results', '"$SCRATCH_DIR"/plots_metals'],
        # Lee los trozos: fulltraj quita el agua, y las aguas de un Mg2+ son la mitad de su esfera
        "trozos": True,
        "tramo": "all",
        "params": "METALS",
        "time": "6:00:00",
        "mem": 8,
        "name_suffix": "_met",
        "n_cpus": 1,
        "modules": ["cuda", "amber", "python"]
    },
    "4.13": {
        "script": "interactions",
        "menu": "interactions of each ligand (occupancy, lifetime, in the start, bridging waters)",
        "ayuda": "Interactions of each ligand, with what it interacts, frame by frame: H bonds, salt bridges, "
                 "hydrophobic, pi, metal and water bridges, with their occupancy and block error, their lifetime "
                 "and whether they were in the starting structure (reads the chunks: fulltraj has no water). The "
                 "thresholds can be changed in makep.conf ([interactions] hbond_da_max = 3.3)",
        "requiere": ["top", "nc"],
        "necesita": "ligandos",
        "resultados": ["interactions_results", "plots_interactions"],
        "meta": ["interactions_results/makep_meta.json"],
        "copiar": ['"$SCRATCH_DIR"/interactions_results', '"$SCRATCH_DIR"/plots_interactions'],
        # Lee los trozos (las aguas puente, con su identidad) sin cpptraj: los frames, repartidos entre sus CPUs
        "trozos": True,
        "tramo": "all",
        "params": "INTERACTIONS",
        "seleccion_parcial": "ligand",
        # sus opciones y, detrás, un umbral por clave de makep.conf (INTERACCIONES_UMBRALES, de umbrales.py)
        "criterios": True,
        # medido en el cluster (4DST con agua OPC, 2 x 200 ns, los 2.000 frames por defecto y 2 ligandos): unos 2,5
        # min y casi 8 GB de MaxRSS (la lectura de los trozos por memmap, sobre todo). 2 h deja margen para todos los
        # frames (--max-frames 0, unos 50 min ahí) y 12 GB, para no ir al límite
        "time": "2:00:00",
        "mem": 12,
        "name_suffix": "_int",
        "n_cpus": 4,
        "modules": ["cuda", "amber", "python"]
    },
    "4.14": {
        "script": "protonation",
        "menu": "protonation along the dynamics (PROPKA on frames, against the states that were built)",
        "ayuda": "Protonation along the dynamics, do the protonation states of the review still hold: PROPKA as the "
                 "review runs it (with and without the ligands) on frames spread over the production, the pKa of "
                 "each titratable residue against the state that was built, and a verdict (holds, doubtful, "
                 "contradicts). First the residues in the pocket of a ligand, the doubtful ones of the review and "
                 "those set by hand (reads the chunks: it needs the ligands)",
        "requiere": ["top", "nc"],
        "resultados": ["protonation_results", "plots_protonation"],
        "meta": ["protonation_results/makep_meta.json"],
        "copiar": ['"$SCRATCH_DIR"/protonation_results', '"$SCRATCH_DIR"/plots_protonation'],
        # Lee los trozos: necesita los ligandos y los iones de la estructura, y la *mdfull.nc puede no tenerlos
        "trozos": True,
        "tramo": "all",
        "params": "PROTONATION",
        # pdb2pqr y PROPKA: el entorno mol del review (ENTORNOS), con el cpptraj del módulo de Amber. Cada frame
        # son dos procesos a la vez (pdb2pqr con PROPKA sin ligandos y PROPKA con ellos): 4 CPUs, dos frames a la vez.
        # En el SLURM falso, 4DST (180 residuos): 1,2 s por frame. Sin medir en el cluster
        "entorno": "mol",
        "time": "2:00:00",
        "mem": 8,
        "name_suffix": "_pka",
        "n_cpus": 4,
        "modules": ["cuda", "amber", "python"]
    },
    "4.15": {
        "script": "hydration",
        "menu": "hydration (the water of the protein: its density, the sites where it sits, how long it stays and "
                "its channels)",
        "ayuda": "The water of the protein: its density in and around the protein (relative to the water of the "
                 "same run far from it) and the hydration sites (a 1 Å sphere with a water in at least 28 % of the "
                 "frames), with their occupancy, spread, neighbouring waters and the atoms around them, and how "
                 "long the same water stays in each (its residence time and its class, from transient to "
                 "structural), the channels and cavities with water of the interior (the pockets of the engine of "
                 "pockets) with the visits of the waters, and the hops of the water between sites. From the chunks "
                 "of the production, every frame by default (--stride N: one out of N, the residence needs frames "
                 "close in time), fitted to the full trajectory: the same grid as the pockets",
        "requiere": ["top", "nc"],
        "resultados": ["hydration_results"],
        "meta": ["hydration_results/makep_meta.json"],
        "copiar": ['"$SCRATCH_DIR"/hydration_results'],
        "depende_de": "fulltraj",
        "tramo": "all",
        "params": "HYDRATION",
        # una pasada por los trozos de la producción (el agua, en procesos por partes de los frames) y lo demás
        # sobre la rejilla de la región
        "time": "12:00:00",
        "mem": 8,
        "name_suffix": "_hy",
        # sin -q ni "queue =" en [hydration] de makep.conf, la que diga el perfil ("default hydration" de una [queue]:
        # cola_propia)
        "n_cpus": 8,
        "modules": ["cuda", "amber", "python"]
    }
}

# Las opciones propias de los jobs con "params" ("opciones": su --ring-width, su ring_width de makep.conf): las de su
# tabla en prog_jobs/opciones_jobs.py. Los umbrales de las interacciones (prog_jobs/umbrales.py, sin numpy): cada uno
# es una opción de los jobs con "criterios" (--hbond-da-max) y una clave de makep.conf (hbond_da_max)
if JOBS_PATH not in sys.path:
    sys.path.insert(0, JOBS_PATH)
import umbrales as _umbrales  # noqa: E402
import opciones_jobs as _opciones_jobs  # noqa: E402
INTERACCIONES_UMBRALES = tuple(_umbrales.CLAVES_CONF)
for _c in JOBS_CONFIG.values():
    # las opciones propias de los jobs con "params": las de su tabla (prog_jobs/opciones_jobs.py), en su orden
    if _c.get("params"):
        _c["opciones"] = _opciones_jobs.dests(_c["script"])
    if _c.get("criterios"):
        _c["opciones"] = list(_c["opciones"]) + list(INTERACCIONES_UMBRALES)

# Derivados de JOBS_CONFIG (no editar: se añaden jobs arriba)
JOBS_POR_SCRIPT = {c["script"]: c for c in JOBS_CONFIG.values()}
# Nombres antiguos de los jobs (makep submit-medidas, --jobs medidas, [medidas] en makep.conf): siguen valiendo
ALIAS_JOBS = {a: c["script"] for c in JOBS_CONFIG.values() for a in c.get("alias", [])}
ID_POR_SCRIPT = {c["script"]: k for k, c in JOBS_CONFIG.items()}
PIPELINE_JOBS = list(JOBS_POR_SCRIPT)                       # orden del menú = orden del pipeline
PIPELINE_DEPENDE_DE = {s: c["depende_de"] for s, c in JOBS_POR_SCRIPT.items() if c.get("depende_de")}
ESPERA_A = {s: list(c["espera_a"]) for s, c in JOBS_POR_SCRIPT.items() if c.get("espera_a")}
TRAMO_JOBS = tuple(s for s, c in JOBS_POR_SCRIPT.items() if c.get("tramo"))
SUPER_REF_JOBS = tuple(s for s, c in JOBS_POR_SCRIPT.items() if c.get("super_ref"))
STRIP_KEY = {s: c["strip_key"] for s, c in JOBS_POR_SCRIPT.items() if c.get("strip_key")}
FRAMES_KEY = {s: c["frames_key"] for s, c in JOBS_POR_SCRIPT.items() if c.get("frames_key")}
RESULTADOS = {s: c["resultados"] for s, c in JOBS_POR_SCRIPT.items()}
META_JOBS = {s: c["meta"] for s, c in JOBS_POR_SCRIPT.items() if c.get("meta")}
# Los que trabajan sobre la *mdfull.nc (o sobre algo hecho con ella): se rehacen si cambia
RELANZABLES = [s for s, c in JOBS_POR_SCRIPT.items() if s == "fulltraj" or c.get("depende_de")]
# Los que leen los trozos (no la *mdfull.nc): están al día si cubren los frames que hay ahora
TROZOS_JOBS = tuple(s for s, c in JOBS_POR_SCRIPT.items() if c.get("trozos"))
# Los jobs que usan los criterios de las interacciones: {job: su grupo de MAKEP_PARAMS}
CRITERIOS_JOBS = {s: c["params"] for s, c in JOBS_POR_SCRIPT.items() if c.get("criterios")}
# La opción de un job que hace solo una parte de lo suyo: {job: (su grupo de MAKEP_PARAMS, la opción)}
SELECCION_PARCIAL = {s: (c["params"], c["seleccion_parcial"]) for s, c in JOBS_POR_SCRIPT.items()
                     if c.get("seleccion_parcial")}


def carpetas_copiar(job_config):
    """Los nombres de las carpetas de "copiar" de un job ("$SCRATCH_DIR"/ligand_results: ligand_results), que son
    también los de las <nombre>.failed_<id> donde deja lo suyo si falla (también la que va suelta, "$SCRATCH_DIR"/rmsd/:
    rmsd). Ninguna con "copia_directa" """
    if job_config.get("copia_directa"):
        return []
    return [entrada.split("/", 1)[1].rstrip("/") for entrada in job_config["copiar"]]


def lee_trayectoria(script, opciones=None):
    """¿Lee ese job la trayectoria con esas opciones propias (las de su "opciones": de makep.conf o de la línea de
    órdenes)? No, si lleva la de su "sin_trayectoria"."""
    clave = (JOBS_POR_SCRIPT.get(script) or {}).get("sin_trayectoria")
    return not (clave and (opciones or {}).get(clave))


def requiere_job(script, opciones=None):
    """Lo que pide un job en la carpeta ("requiere") con esas opciones propias: sin la trayectoria si no la lee
    (lee_trayectoria) y sin el top si se le da con la opción de su "top_opcion"."""
    c = JOBS_POR_SCRIPT.get(script) or {}
    requiere = list(c.get("requiere", ["top"]))
    if not lee_trayectoria(script, opciones):
        requiere = [r for r in requiere if r != "nc"]
    if c.get("top_opcion") and (opciones or {}).get(c["top_opcion"]):
        requiere = [r for r in requiere if r != "top"]
    return requiere


def comprobar_jobs():
    """Errores de JOBS_CONFIG (campos que faltan, dependencias que no existen o van después). Lista vacía = bien"""
    errores = []
    obligatorios = ("script", "requiere", "resultados", "copiar", "name_suffix", "n_cpus", "time", "mem")
    vistos = []
    for k, c in JOBS_CONFIG.items():
        for campo in obligatorios:
            if campo not in c:
                errores.append(f"JOBS_CONFIG[{k!r}] has no '{campo}'")
        dep = c.get("depende_de")
        if dep and dep not in vistos:
            errores.append(f"{c.get('script')}: depende_de {dep!r} does not exist or comes later")
        # los de espera_a, antes en el pipeline (se envían en el orden de JOBS_CONFIG)
        for otro in c.get("espera_a") or ():
            if otro not in vistos:
                errores.append(f"{c.get('script')}: espera_a {otro!r} does not exist or comes later")
        if "cola" in c or "cola_porque" in c:  # la cola propia de un job va en el perfil (default <job>)
            errores.append(f"{c.get('script')}: its queue goes in the site profile (default {c.get('script')} = "
                           "<why> in its [queue]), not in JOBS_CONFIG")
        # los nombres de antes de B7 (un job con "queue_type": "gpu" iba siempre con GPU y 10 GB, y "conda_env"
        # activaba siempre el entorno mol): que no se cuelen sin hacer nada
        for viejo, nuevo in (("queue_type", "gpu"), ("conda_env", "entorno")):
            if viejo in c:
                errores.append(f"{c.get('script')}: '{viejo}' is now '{nuevo}'")
        if c.get("gpu") not in (None,) + MODOS_GPU:
            errores.append(f"{c.get('script')}: gpu {c['gpu']!r} is not one of {', '.join(MODOS_GPU)}")
        # un entorno que no está en ninguna cola ni en ENTORNOS (mal escrito). Uno de makep que falta en el perfil lo
        # dicen makep doctor y el envío de ese job: aquí paraba los demás y hasta su ayuda (un perfil sin conda)
        if c.get("entorno") and c["entorno"] not in ENTORNOS_DE_MAKEP and not any(
                entorno_job(c, cola)[1] for cola in QUEUES.values()):
            errores.append(f"{c.get('script')}: entorno {c['entorno']!r} is not in ENTORNOS nor in the entornos "
                           "of a queue")
        vistos.append(c.get("script"))
    sufijos = [c.get("name_suffix") for c in JOBS_CONFIG.values()]
    if len(set(sufijos)) != len(sufijos):
        errores.append("repeated name_suffix (status could not tell which job is which in squeue)")
    # las colas propias del perfil ("default <job>" de una [queue]): de un job de makep, y de una sola cola
    jobs, propias = {c.get("script") for c in JOBS_CONFIG.values()}, {}
    for q in QUEUES.values():
        for job in q.get("default_jobs", {}):
            if job not in jobs:
                errores.append(f"the site profile {PERFIL_SITIO}: default {job} of [queue {nombre_corto(q)}]: makep "
                               f"has no job {job}")
            elif job in propias:
                errores.append(f"the site profile {PERFIL_SITIO}: default {job} in [queue {propias[job]}] and in "
                               f"[queue {nombre_corto(q)}]")
            propias.setdefault(job, nombre_corto(q))
    return errores


# --time de cada job: lo de "time" en JOBS_CONFIG (con margen: lo normal es mucho menos), --time / "time =" en
# makep.conf para cambiarlo, y nunca más que el "time_limit" de la cola (1 día). Sin --time SLURM les da el máximo
# de la partición y el planificador no puede meterlos en los huecos (backfill): esperan más en cola.
TIEMPO_INPUTS = {"min": "12:00:00", "eq": None}  # None = el límite de la cola
# --time de la equilibración: lo que tardan sus pasos por los átomos y los pasos de MD de sus .in
# (protocolo.tiempo_eq, con la regla de la producción) por este margen (las continuaciones de un NPT que para, un
# nodo más lento), y nunca menos de MIN_EQ_H horas. Antes el límite de la cola (24 h) para unos 35 min de trabajo
MARGEN_EQ = 3
MIN_EQ_H = 2

# Una dinámica que explotó: la temperatura o una energía en NaN, o que no cabe en su campo (****), en los registros de
# una salida de Amber. pmemd.cuda puede acabar con 0 y escribir el restart igualmente (en la GPU no mira vlimit): antes
# sub_prod.sh daba el bloque por bueno y el siguiente partía de él, y en la equilibración comprobar_eq descartaba esos
# registros y lo daba todo por bueno. La usan sub_prod.sh y sub_eq.sh
ENERGIA_ROTA_SH = ("energia_rota() {  # $1 = Amber output: NaN or overflowed (****) temperature or energies\n"
                   "    grep -qE '(TEMP\\(K\\)|Etot|EKtot|EPtot) *= *([-+]?[Nn]a[Nn]|[*]{3,})' \"$1\"\n"
                   "}\n")
# Producción (makep prod, sin --per-job): cada job hace los bloques que caben en unas tantas horas (prod.por_job_auto)
HORAS_JOB_PROD = 20


# '8h', '90m', '45' (min), '6:00:00', '1-00:00:00' -> segundos, o ValueError. En sitio.py, que valida con la misma regla
# el time_limit de las colas del perfil
segundos_tiempo = _sitio.segundos_tiempo


def formato_tiempo(seg):
    """segundos -> '8:00:00' / '1-00:00:00' (formato de --time de SLURM)"""
    d, resto = divmod(int(seg), 86400)
    h, resto = divmod(resto, 3600)
    m, s = divmod(resto, 60)
    return f"{d}-{h:02d}:{m:02d}:{s:02d}" if d else f"{h}:{m:02d}:{s:02d}"


def tiempo_job(queue_config, pedido=None, defecto=None):
    """--time a pedir: el pedido o el de defecto, sin pasar del límite de la cola. (tiempo, aviso o None)"""
    limite = segundos_tiempo(queue_config.get("time_limit", "1-00:00:00"))
    valor = pedido or defecto
    if not valor:
        return formato_tiempo(limite), None
    seg = segundos_tiempo(valor)
    if seg > limite:
        return formato_tiempo(limite), (f"--time {valor} is above the limit of {queue_config['name']} "
                                        f"({formato_tiempo(limite)}): asking for the limit")
    return formato_tiempo(seg), None


# --mem de cada job (GB): sin él SLURM da ~2 GB por CPU (visto en gpu2: 2 CPUs -> 3.9G), poco para los jobs de
# 1 CPU con sistemas grandes, que acababan en OUT_OF_MEMORY. "mem" (+ "mem_por_cpu" × CPUs) de JOBS_CONFIG, con
# margen; --mem / "mem =" en makep.conf lo cambian (se guarda en MAKEP_PARAMS: --desactualizados repite el mismo).
# Nunca menos de lo que daba SLURM sin --mem (MEM_POR_CPU_SLURM × CPUs, mem_per_cpu_gb del perfil), para no quitar
# memoria a nadie.
MEM_POR_CPU_SLURM = _SITIO["MEM_POR_CPU_SLURM"]


def mem_por_cpu(cola=None):
    """GB por CPU que makep pide como poco en esa cola: su mem_per_cpu_gb o el de [site]"""
    return (cola or {}).get("mem_por_cpu", MEM_POR_CPU_SLURM)


def mem_gpu(cola=None):
    """GB que pide como poco un job con GPU en esa cola: su gpu_min_mem_gb o el de [site]"""
    return math.ceil((cola or {}).get("gpu_min_mem", GPU_BASE_MEM_GB))


def mem_job(job_config, n_cpus=None, pedida=None, gpu=False, cola=None):
    """GB de --mem: la pedida o la del job (mem + mem_por_cpu × CPUs, mínimo lo de SLURM por CPU). Con GPU, nunca menos
    de GPU_BASE_MEM_GB (antes un job con GPU pedía siempre GPU_BASE_MEM_GB, sin mirar su mem ni --mem: uno que carga
    frames se quedaba corto). cola: la suya, que puede tener otros mínimos. Lo que
    necesita el job se pide siempre: SLURM, sin --mem, puede dar menos de lo que gasta"""
    if pedida:
        mem = int(pedida)
    else:
        n = n_cpus or job_config.get("n_cpus", 1)
        defecto = job_config.get("mem", 4) + job_config.get("mem_por_cpu", 0) * n
        mem = int(max(defecto, mem_por_cpu(cola) * n))
    return max(mem_gpu(cola), mem) if gpu else mem


MODOS_GPU = ("opcional", "siempre")


def con_gpu(job_config, pedido=None):
    """Si el job va con una GPU -> (True o False, None), o (None, el error para el usuario). pedido: True (--gpu),
    False (--cpu) o None (lo suyo: "gpu" de JOBS_CONFIG; sin él, en CPUs; "opcional", en CPUs salvo con --gpu;
    "siempre", con una GPU)"""
    modo = job_config.get("gpu")
    if pedido is None:
        return modo == "siempre", None
    if pedido and not modo:
        return None, f"{job_config['script']} has no GPU version (it runs on CPUs)"
    if not pedido and modo == "siempre":
        return None, f"{job_config['script']} only runs on a GPU"
    return bool(pedido), None


def entorno_job(job_config, queue_config):
    """El entorno de conda del job en esa cola -> (nombre, carpeta), (nombre, None) si esa cola no lo tiene (ni
    ENTORNOS), o None si el job no activa ninguno ("entorno" de JOBS_CONFIG)"""
    nombre = job_config.get("entorno")
    if not nombre:
        return None
    return nombre, (queue_config.get("entornos") or {}).get(nombre) or ENTORNOS.get(nombre)


def leer_mem(texto):
    """'16', '16G', '16GB', '500M' (redondea arriba) -> GB enteros (> 0); ValueError si no"""
    m = re.fullmatch(r"\s*(\d+(?:\.\d+)?)\s*([gGmMtT]?)[bB]?\s*", str(texto))
    if not m:
        raise ValueError(f"invalid memory: {texto} (in GB: 16, 16G, 500M...)")
    valor = float(m.group(1)) * {"": 1, "g": 1, "m": 1 / 1024, "t": 1024}[m.group(2).lower()]
    gb = int(-(-valor // 1))
    if gb <= 0:
        raise ValueError(f"invalid memory: {texto}")
    return gb


# Los niveles de QOS del perfil (las claves "qos <nivel>" de sus colas, en su orden: en el clúster de origen, normal y
# low) y el
# de cuando no se dice (default_qos; sin él, el último; sin niveles, None: el job no pide QOS). QOS_ELEGIBLES son los
# choices de --qos: sin niveles, cualquiera (no se usa: nombre_qos da None)
NIVELES_QOS = _SITIO["NIVELES_QOS"]
QOS_DEFECTO = _SITIO["QOS_DEFECTO"]
QOS_ELEGIBLES = NIVELES_QOS or None


def ayuda_qos(de_donde=""):
    """La ayuda de --qos: 'QOS: normal (high priority) or low (low priority). Default: <de_donde>low', cada nivel con
    la descripción que le da el perfil (la de la primera cola que la tiene). de_donde: lo que manda antes que
    QOS_DEFECTO ("'qos =' in makep.conf, or "). Antes, normal y low escritos a mano en siete comandos"""
    if not NIVELES_QOS:
        return "no QOS in the site profile: the jobs ask for none (SLURM gives the one of the account)"
    textos = []
    for nivel in NIVELES_QOS:
        desc = next((q["qos"][nivel]["description"] for q in QUEUES.values()
                     if q.get("qos", {}).get(nivel, {}).get("description")), "")
        textos.append(f"{nivel} ({desc})" if desc else nivel)
    niveles = ", ".join(textos[:-1]) + " or " + textos[-1] if len(textos) > 1 else textos[0]
    return f"QOS: {niveles}. Default: {de_donde}{QOS_DEFECTO}"

# El grupo de SLURM del perfil (makep queues lo usa por defecto)
GROUP = _SITIO["GROUP"]
# La cuenta de SLURM a la que se cargan los jobs (sbatch --account en cabecera_sbatch; makep queues, squeue -A): ""
# sin ella en el perfil (la de la cuenta por defecto del usuario, como en el clúster de origen)
ACCOUNT = _SITIO["ACCOUNT"]

# Dónde trabaja cada job: lineas_scratch
SCRATCH = _SITIO["SCRATCH"]
SCRATCH_POR_JOB = _SITIO["SCRATCH_POR_JOB"]
# el del clúster de origen: la carpeta de cada job es su $TMPDIR, sin nada más en los guiones
SCRATCH_ES_TMPDIR = SCRATCH_POR_JOB and SCRATCH in ("${TMPDIR}", "$TMPDIR")

# Las colas, de las secciones [queue <nombre>] del perfil en su orden (la clave es su número en el menú, "1", "2"...).
# Cada una: name (la partición), short (el nombre de su sección, el de -q: nombre_corto), description, auto_priority
# (el orden en que "auto" del menú prueba las colas: la menor primero),
# group_nodes (los nodos de la partición, para los recursos libres del menú), qos ({nivel: name en SLURM,
# max_cpu y max_gpu del grupo, description}), modules ({cuda, amber, gromacs, python: la línea que lo carga en los
# nodos}), sbatch_extra (opciones #SBATCH para todos sus jobs), gpu_exclude (nodos cuyas GPUs fallan: los jobs con
# GPU no van ahí ni cuentan como libres), entornos (los de conda de esta cola, que ganan a ENTORNOS), orca (líneas de
# bash del entorno de ORCA), time_limit (el --time más largo de la partición) y max_cpus (CPUs de cada nodo: los jobs
# piden --nodes=1). Para añadir una cola: su sección en el perfil
QUEUES = _SITIO["QUEUES"]

# Quién corre los jobs: "slurm" o "local" (la cola de este ordenador, modulos/cola_local.py: planificador.py elige)
PLANIFICADOR = _SITIO["PLANIFICADOR"]


def recursos_locales():
    """Lo que la cola local da a makep: {"cpus", "gpus" (los números de CUDA_VISIBLE_DEVICES), "particion"}, los de
    la única cola del perfil"""
    q = next(iter(QUEUES.values()))
    return {"cpus": q.get("max_cpus", 1), "gpus": list(q.get("gpus", [])), "particion": q["name"]}


def nombre_qos(queue_config, qos=QOS_DEFECTO):
    """El nombre en SLURM del QOS (un nivel de NIVELES_QOS) de una cola, el de su "qos" en el perfil. None si el
    perfil no lo da: el job no pide QOS y SLURM le pone el de la cuenta (antes, el de la partición con el grupo, la
    costumbre del clúster de origen: gpu1_lab_ana). Estaba escrito a mano en nueve sitios"""
    return ((queue_config.get("qos") or {}).get(qos) or {}).get("name")


def modulo_amber(queue_config):
    """La línea que carga Amber en los nodos de una cola (su "module amber" del perfil), o nada si no la da: Amber ya
    está en el PATH del job. Antes, sin ella, module load amber/26 (la del clúster de origen) en cualquier sitio"""
    return queue_config.get("modules", {}).get("amber", "")


def purgar_modulos(queue_config):
    """module purge al principio de un job si alguna línea de su cola (sus "module <programa>") usa module (o ml), o
    nada: sin ellas, el job usa lo que ya tiene su entorno (un ordenador sin module, Amber con su amber.sh, conda
    activate), que module purge quitaría"""
    lineas = queue_config.get("modules", {}).values()
    return "module purge" if any(re.search(r"(^|[\s;&|(])(module|ml)\s", v) for v in lineas) else ""


# Los procesos de mpirun de la dinámica en CPUs sin md_cpus en el perfil (los de makep min sin --cpus)
CPUS_MD_MPI = 16


def orden_amber(programa, procesos):
    """La orden que corre un programa de Amber: 'mpirun -np N sander.MPI' con los .MPI, el programa solo si no"""
    return f"mpirun -np {procesos} {programa}" if programa.endswith(".MPI") else programa


def motor_md(queue_config):
    """El programa de la equilibración y la producción en una cola -> {"programa", "gpu", "procesos", "orden"}: el de
    md_engine del perfil, por defecto pmemd.cuda en una GPU (sitio.MOTORES_MD). procesos: con pmemd.MPI y sander.MPI,
    los de md_cpus (sin él, CPUS_MD_MPI o las CPUs de un nodo si tiene menos), 1 con los demás. orden: la que lo corre
    (orden_amber)"""
    programa = queue_config.get("md_engine", "pmemd.cuda")
    procesos = 1
    if programa.endswith(".MPI"):
        procesos = queue_config.get("md_cpus") or cpus_defecto(CPUS_MD_MPI, queue_config)
    return {"programa": programa, "gpu": programa == "pmemd.cuda", "procesos": procesos,
            "orden": orden_amber(programa, procesos)}


def motor_min(queue_config):
    """El programa de la minimización en una cola: min_engine del perfil, por defecto sander.MPI (sander, en una
    CPU: un Amber sin MPI)"""
    return queue_config.get("min_engine", "sander.MPI")


def mem_md(motor, cola=None):
    """GB de --mem de la equilibración o la producción con ese motor (motor_md): con la GPU, GPU_BASE_MEM_GB; en
    CPUs, lo de la minimización (8, o lo que da SLURM por CPU si es más)"""
    return mem_gpu(cola) if motor["gpu"] else max(8, int(mem_por_cpu(cola) * motor["procesos"]))


# La entrada de grupos de las restricciones posicionales (título, peso, ATOM..., END) va en los .in de makep tras una
# línea &end, que es como la lee pmemd (los .mdin de CHARMM-GUI) y como la busca comprobar_eq.grupos_entrada. sander
# la lee justo detrás de las redirecciones (DISANG=...): con la &end la toma por el título y no arranca. Con un motor
# sander, sub_eq.sh y sub_prod.sh le dan una copia sin ella (oculta: rsync * no la lleva a la carpeta). Una &end que
# cierra un namelist (&cntrl ... &end, el formato de antes) se queda
PARA_SANDER_SH = (
    "para_sander() {  # $1 = Amber input, $2 = its copy for sander: without the &end line before the restraint groups\n"
    "    awk '{ l = tolower($0); sub(/[ \\t]+$/, \"\", l) }\n"
    "         l ~ /^[ \\t]*&end$/ { if (!abierto) next; abierto = 0; print; next }\n"
    "         l ~ /^[ \\t]*&[a-z]/ { abierto = 1 }\n"
    "         abierto && l ~ /\\/$/ { abierto = 0 }\n"
    "         { print }' \"$1\" > \"$2\"\n"
    "}\n")


def limite_cola(queue_config):
    """El --time más largo de la partición de una cola ('1-00:00:00' si no lo dice), en el formato de SLURM: va tal cual
    al #SBATCH --time de la producción. Si el time_limit del perfil ya está en él (H:MM:SS o D-HH:MM:SS), como está. Si
    no (48h, 1d, que segundos_tiempo entiende y sbatch no), pasado a él"""
    limite = queue_config.get("time_limit", "1-00:00:00")
    if re.fullmatch(r"(\d+-)?\d+:\d\d:\d\d", limite):
        return limite
    return formato_tiempo(segundos_tiempo(limite))


def nombre_corto(queue_config):
    """El nombre de la cola en -q: el de su sección del perfil ([queue gpu1] -> gpu1). Una cola sin él (escrita a
    mano en una prueba), lo de antes del primer _ de la partición (gpu1_lab.q -> gpu1)"""
    return queue_config.get("short") or queue_config["name"].split("_")[0]


def cola_ejemplo(n=1):
    """El nombre corto de la cola n del perfil (la primera si no tiene tantas): la de los ejemplos de los mensajes y
    las ayudas. Antes, dos escritas a mano, que con otro perfil no existen"""
    colas = [nombre_corto(q) for q in QUEUES.values()]
    return colas[n - 1] if len(colas) >= n else colas[0]


def cola_propia(job):
    """(la cola, su porqué) de un job sin -q ni "queue =" en makep.conf: la de "default <job> = <porqué>" de una [queue]
    del perfil (por ejemplo, pockets y hydration a gpu1: leen los trozos de la producción, y en gpu2 el NFS los da
    unas 6 veces más despacio); (None, None) si ninguna la nombra"""
    for q in QUEUES.values():
        if job in q.get("default_jobs", {}):
            return nombre_corto(q), q["default_jobs"][job]
    return None, None


def resolver_cola(valor):
    """-q / makep.conf -> id de QUEUES: acepta "gpu1", "1" o "gpu1_lab.q" (sin distinguir mayúsculas)"""
    if valor is None:
        return None
    valor = str(valor).strip()
    if valor in QUEUES:
        return valor
    for queue_id, cfg in QUEUES.items():
        if valor.lower() in (cfg["name"].lower(), nombre_corto(cfg).lower()):
            return queue_id
    return None


def colas_validas():
    """Texto para la ayuda y los errores: "gpu1 (o 1), gpu2 (o 2)" """
    return ", ".join(f"{nombre_corto(c)} (or {k})" for k, c in QUEUES.items())


def falta_cola(comando, carpetas=None):
    """El aviso de la cola que falta, el mismo en todos los comandos: cómo darla con -q o con 'queue =' en makep.conf,
    o en qué carpetas falta (las réplicas sin 'queue =' en el suyo). Antes cada comando tenía su redacción ("Missing
    queue", "The queue is missing", con o sin makep.conf)"""
    ejemplo = nombre_corto(next(iter(QUEUES.values())))
    texto = f"Missing queue: makep {comando} -q {ejemplo}   ({colas_validas()})\n"
    if carpetas:
        return texto + f"  (no 'queue =' in the makep.conf of {', '.join(carpetas)})"
    return texto + f"  or 'queue = {ejemplo}' in makep.conf (makep conf)"


def cola_pedida(valor, comando, cpus=None):
    """La cola de -q o de makep.conf -> (su entrada de QUEUES, None) o (None, el error para el usuario): falta
    (falta_cola), no existe o, con cpus, sus nodos tienen menos (el job va en un solo nodo: en gpu1, de 32, se
    podían pedir 64 y no entraba nunca). Lo mismo en min, system, landscape, prod y replicas"""
    if not valor:
        return None, falta_cola(comando)
    cola = QUEUES.get(resolver_cola(valor))
    if cola is None:
        return None, f"Unknown queue: {valor} (valid: {colas_validas()})"
    if cpus is not None and cpus > cola.get("max_cpus", MAX_JOB_CPUS):
        return None, f"--cpus: the nodes of {nombre_corto(cola)} have {cola['max_cpus']} CPUs"
    return cola, None


def cpus_defecto(cpus, cola=None):
    """Las CPUs por defecto de un job (las de JOBS_CONFIG, min, landscape, Gaussian, ORCA, xTB) en una cola: como
    mucho las de un nodo suyo (cpus_per_node; sin cola, las del nodo más grande). Un ordenador de 4 CPUs en el modo
    local o un cluster de nodos pequeños envía sin --cpus. Lo que se pide con --cpus no pasa por aquí: si no cabe,
    es un error (cola_pedida)"""
    return max(1, min(cpus, (cola or {}).get("max_cpus", MAX_JOB_CPUS)))


def sbatch_extra_lines(queue_config, gpu=False):
    """
    Líneas '#SBATCH ...' con las opciones extra de una cola (clave "sbatch_extra");
    para jobs con GPU, además --exclude de los nodos de "gpu_exclude"
    """
    lineas = [f"#SBATCH {opcion}" for opcion in queue_config.get("sbatch_extra", [])]
    if gpu and queue_config.get("gpu_exclude"):
        lineas.append(f"#SBATCH --exclude={','.join(queue_config['gpu_exclude'])}")
    return lineas


# HOME y USER en el job, detrás de las #SBATCH y antes de todo lo que los usa (los valores del perfil con $HOME, los
# export de lineas_entorno, /etc/profile). Con --export=NONE SLURM rehace en el nodo el entorno de la cuenta, y un nodo
# donde no lo consigue (se ha visto en un nodo) da los dos vacíos: $HOME/envs/mol era /envs/mol. Solo si están vacíos o
# sin
# poner: un valor se queda, aunque no sea el de getent (el modo local y las pruebas corren con otro HOME). Sin respuesta
# de getent o de id, se quedan como estaban. No escriben nada, y el código de salida de los if es 0
LINEAS_CUENTA = [
    "", "# HOME and USER from the account, only if this node starts the job without them",
    'if [ -z "${HOME:-}" ]; then',
    '    makep_home=$(getent passwd "$(id -u 2>/dev/null)" 2>/dev/null | cut -d: -f6)',
    '    if [ -n "$makep_home" ]; then export HOME="$makep_home"; fi',
    "fi",
    'if [ -z "${USER:-}" ]; then',
    '    if makep_user=$(id -un 2>/dev/null); then export USER="$makep_user"; fi',
    "fi"]


# El entorno de conda que hace makep install, dentro de esta copia de makep
ENTORNO_INSTALADO = PROG_ROOT / "env"


def lineas_python():
    """Con el entorno de makep install, los jobs no leen los paquetes de ~/.local (pip install --user): Python los pone
    delante de los del entorno, y un numpy 1 de la cuenta rompía el SciPy de makep. Sin él, nada: el Python del perfil
    puede contar con ellos"""
    return ["export PYTHONNOUSERSITE=1"] if (ENTORNO_INSTALADO / "bin" / "python3").exists() else []


def cabecera_sbatch(nombre, salida, error, queue_config, qos_name, tiempo, tareas=1, cpus_por_tarea=1, mem_gb=None,
                    gpu=False, dependencia=None):
    """El principio de los guiones que envía makep (análisis, min, eq, prod, system): las líneas #SBATCH, en el mismo
    orden en todos, y las extra de la cola (sbatch_extra_lines; con GPU, sin los nodos de gpu_exclude), y detrás HOME y
    USER si el nodo no los da (LINEAS_CUENTA) y las variables de makep (lineas_entorno). Sin mem_gb no se pide memoria
    (SLURM da ~2 GB por CPU). dependencia: 'afterok:123:124' (si falla, el job se cancela solo)"""
    # cpus_as = tasks: un cluster que reparte los nodos por tareas rechaza --ntasks=1 --cpus-per-task=2 con una GPU, y
    # acepta las mismas CPUs como dos tareas. El job sigue siendo un proceso: lee sus CPUs de SLURM_CPUS_PER_TASK
    en_tareas = queue_config.get("cpus_as") == "tasks" and tareas == 1 and cpus_por_tarea > 1
    suyas = [f"export SLURM_CPUS_PER_TASK={cpus_por_tarea}"] if en_tareas else []
    if en_tareas:
        tareas, cpus_por_tarea = cpus_por_tarea, 1
    lineas = ["#!/bin/bash", "", f"#SBATCH --job-name={nombre}", f"#SBATCH --output={salida}",
              f"#SBATCH --error={error}", f"#SBATCH --ntasks={tareas}", f"#SBATCH --cpus-per-task={cpus_por_tarea}",
              "#SBATCH --nodes=1"]
    if gpu:
        # cómo se pide una GPU en esta cola (gpu_request del perfil: --gres=gpu:a100:1, --gpus=1...)
        lineas.append(f"#SBATCH {queue_config.get('gpu_request') or '--gres=gpu:1'}")
    if mem_gb:
        lineas.append(f"#SBATCH --mem={mem_gb}G")
    lineas.append(f"#SBATCH --partition={queue_config['name']}")
    if ACCOUNT:  # la cuenta del perfil (sin ella, la por defecto del usuario: los guiones del clúster de origen no cambian)
        lineas.append(f"#SBATCH --account={ACCOUNT}")
    if qos_name:  # sin QOS en el perfil, el de la cuenta (nombre_qos)
        lineas.append(f"#SBATCH --qos={qos_name}")
    lineas.append(f"#SBATCH --time={tiempo}")
    if dependencia:
        lineas += [f"#SBATCH --dependency={dependencia}", "#SBATCH --kill-on-invalid-dep=yes"]
    lineas.append("#SBATCH --export=NONE")
    lineas += sbatch_extra_lines(queue_config, gpu=gpu)
    return "\n".join(lineas + LINEAS_CUENTA + lineas_entorno() + suyas + lineas_python()) + "\n"


def lineas_scratch():
    """Las líneas de bash que dejan en SCRATCH_DIR la carpeta donde trabaja el job (sin el salto final), que es también
    su TMPDIR (AnalisisAP, Gaussian, el review). Con scratch_per_job en el perfil (el clúster de origen: SLURM da a cada
    job su
    $TMPDIR y la borra al acabar), esa. Si no, una carpeta nueva dentro de scratch (por defecto, el TMPDIR del nodo,
    que comparten los jobs) que se borra al salir (trap_salida: un guion con su propio trap lo pone con ella)"""
    if SCRATCH_POR_JOB:
        return f"SCRATCH_DIR={SCRATCH}" + ("" if SCRATCH_ES_TMPDIR else '\nexport TMPDIR="$SCRATCH_DIR"')
    return (f'mkdir -p "{SCRATCH}" && SCRATCH_DIR=$(mktemp -d "{SCRATCH}/makep_${{SLURM_JOB_ID}}_XXXXXX") || '
            f'{{ echo "ERROR: cannot make the scratch folder of the job in {SCRATCH} (scratch in the site profile)"; '
            'exit 1; }\nexport TMPDIR="$SCRATCH_DIR"\n' + trap_salida(""))


# Para el monitor de los guiones (`( while sleep 120; ... ) &`, MONITOR=$!) al salir: kill $MONITOR solo paraba la
# subshell y su sleep 120 seguía vivo hasta dos minutos (en el cluster lo limpia SLURM; en el modo local el job no
# suelta sus CPUs ni su GPU hasta que se van sus procesos). El orden importa. Primero -STOP: parada, la subshell no
# puede hacer otro hijo. Con pkill lo primero, un guion que acababa nada más arrancar el monitor no encontraba hijo, la
# subshell hacía su sleep y kill solo la paraba a ella (183 de 3000 guiones; así, ninguno de 12000). Después el sleep,
# y la subshell al final (muerta ella antes, el sleep cambia de padre y pkill -P no lo ve), con -KILL: un proceso parado
# no atiende a SIGTERM
PARAR_MONITOR = "kill -STOP $MONITOR 2>/dev/null; pkill -P $MONITOR 2>/dev/null; kill -KILL $MONITOR 2>/dev/null"
# Las dos líneas de detrás del monitor: su pid, y fuera de la tabla de trabajos de bash (disown). Con él en la tabla, si
# el trap sigue después del kill -KILL con una orden externa (soltar_carpeta, rm) o espera a la copia, bash lo recoge y
# escribe en el .err "line 44: 233082 Killed ( while sleep 120...": una producción que acaba bien parecía muerta. No con
# un wait del monitor en el trap (se quedaría ahí si el servidor de disco no contesta) ni con los errores del trap a
# /dev/null (uno de verdad se tiene que ver)
APUNTAR_MONITOR = "MONITOR=$!\ndisown $MONITOR 2>/dev/null"


def trap_salida(ordenes):
    """La línea trap '<ordenes>' EXIT de un guion, que además borra la carpeta del job si la hizo makep
    (lineas_scratch): un trap nuevo reemplaza al de antes"""
    if not SCRATCH_POR_JOB:
        ordenes = (ordenes + "; " if ordenes else "") + 'rm -rf "$SCRATCH_DIR"'
    return f"trap '{ordenes}' EXIT"


# Las variables de makep que cambian lo que hace un job (las documentadas para comparar con cpptraj o usar otro
# programa). Con --export=NONE el job no ve el entorno del envío: si están puestas al enviar, el guion las exporta
# (antes MAKEP_CLUSTER_CPPTRAJ=1 makep submit-cluster no llegaba al job, ronda 11 del cluster). También las dos con
# que una prueba no escribe en la copia del grupo: MAKEP_LOG (el registro) y PYTHONDONTWRITEBYTECODE (los __pycache__
# de los scripts que corre el job; la ronda de makep system derive del cluster las tuvo que pasar con SBATCH_EXPORT).
# Y MAKEP_SITE: el job carga config.py con el mismo perfil de sitio que el portal
ENTORNO_JOBS = ("MAKEP_MOTOR", "MAKEP_CLUSTER_CPPTRAJ", "MAKEP_SASA_CPPTRAJ", "MAKEP_CPPTRAJ", "MAKEP_MDPOCKET",
                "MAKEP_PROPKA_RAPIDO", "MAKEP_LOG", "PYTHONDONTWRITEBYTECODE", "MAKEP_SITE")


def lineas_entorno(entorno=None):
    """Las líneas `export X=valor` de las ENTORNO_JOBS que están puestas en el entorno (os.environ), detrás de las
    #SBATCH (sbatch deja de leerlas en la primera orden)"""
    import shlex
    entorno = os.environ if entorno is None else entorno
    puestas = [(v, entorno[v]) for v in ENTORNO_JOBS if entorno.get(v)]
    if not puestas:
        return []
    return ["", "# makep settings of the environment where the job was submitted (--export=NONE does not pass them)"] \
        + [f"export {v}={shlex.quote(x)}" for v, x in puestas]


def gpu_excluded_nodes(partition_name):
    """Nodos de gpu_exclude de la cola con ese nombre de partición (con o sin '.q')"""
    base = partition_name[:-2] if partition_name.endswith(".q") else partition_name
    for queue_config in QUEUES.values():
        nombre = queue_config.get("name", "")
        if nombre in (partition_name, base, base + ".q"):
            return set(queue_config.get("gpu_exclude", []))
    return set()


# Máximo de CPUs para un job de análisis: el nodo más grande de todas las colas.
# Al elegir cola se comprueba además el max_cpus de esa cola.
MAX_JOB_CPUS = max(q["max_cpus"] for q in QUEUES.values())

# Las colas que el menú propone sin otra: la minimización, en la de más CPUs por nodo (la primera si empatan), y la
# dinámica, en la primera cuyo md_engine va en GPU (o la primera). En el clúster de origen, los "2" y "1" que
# estaban escritos a mano. Después de MAX_JOB_CPUS: motor_md lo usa con un md_engine de MPI sin md_cpus
INPUT_DEFAULT_CPU_QUEUE_ID = max(QUEUES, key=lambda i: QUEUES[i].get("max_cpus", 0))
INPUT_DEFAULT_GPU_QUEUE_ID = next((i for i, q in QUEUES.items() if motor_md(q)["gpu"]), next(iter(QUEUES)))

# Con una sola cola en el perfil (el modo local siempre), la de -q por defecto: min, system, replicas, prod,
# submit-<job> y pipeline no la piden. landscape no: sin cola solo dice lo que entraría
COLA_UNICA = nombre_corto(next(iter(QUEUES.values()))) if len(QUEUES) == 1 else None
