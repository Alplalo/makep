# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later
"""El perfil de sitio: dónde corre makep. El host del portal, las colas del planificador (partición, QOS, nodos,
CPUs, límite de tiempo, los módulos de cada programa en sus nodos) y el software de los jobs (conda, Gaussian, ORCA,
xTB, fpocket). Va en un fichero INI de sites/ (configparser, biblioteca estándar: Python 3.7 en el portal), fuera
del código: el mismo makep en otro cluster cambia solo su perfil.

config.py lo lee al importarse y da lo de siempre con los nombres de siempre (QUEUES, GROUP, QOS_DEFECTO,
GAUSSIAN...): nada más de makep en Python lee el perfil (makep.bash y colas.sh leen host, group y groups con
prog_bash/perfil.sh, con la misma regla para elegirlo). El formato, en la cabecera de sites/example.conf: listas separadas
por espacios y las líneas de bash (o de #SBATCH) una por línea, sangradas, debajo de su clave.

El perfil que se usa: MAKEP_SITE, el nombre de uno de sites/ (sin .conf) o la ruta absoluta de uno; sin ella, el que
dice sites/default (lo escribe makep site init si no está). config.ENTORNO_JOBS la pasa a los jobs
(--export=NONE no la pasa), que cargan config.py: lo mismo en los nodos."""

import configparser
import contextlib
import fnmatch
import os
import re
import shutil
import tempfile
import time
from pathlib import Path

RAIZ = Path(__file__).resolve().parents[2]
CARPETA = RAIZ / "sites"
# el perfil de esta copia de makep sin MAKEP_SITE: una línea con su nombre (o su ruta absoluta), con comentarios #.
# Antes, uno escrito aquí: un makep descargado en otro sitio usaba el del clúster de origen
FICHERO_DEFECTO = "default"


def perfil_defecto(carpeta=None):
    """Lo que dice sites/default (la primera línea que no es un comentario, sin espacios), o "" si no está o no dice
    nada"""
    try:
        with open((carpeta or CARPETA) / FICHERO_DEFECTO, encoding="utf-8") as f:
            return next((l.strip() for l in f if l.strip() and not l.lstrip().startswith("#")), "")
    except OSError:
        return ""


def ruta_perfil(valor=None, carpeta=None):
    """El fichero del perfil que se usa: valor (por defecto, MAKEP_SITE) es un nombre de sites/ o una ruta absoluta;
    vacío, lo que dice sites/default. ErrorPerfil si no existe, es una ruta relativa (un job corre en otra carpeta) o
    no hay ni MAKEP_SITE ni sites/default (makep site init lo escribe). carpeta: la de los perfiles (las pruebas)"""
    carpeta = carpeta or CARPETA
    valor = (os.environ.get("MAKEP_SITE", "") if valor is None else valor).strip()
    origen = f"MAKEP_SITE={valor}"
    if not valor:
        valor = perfil_defecto(carpeta)
        origen = f"{carpeta / FICHERO_DEFECTO}: {valor}"
        if not valor:
            hay = sorted(f.stem for f in carpeta.glob("*.conf")) if carpeta.is_dir() else []
            raise ErrorPerfil(f"no site profile: MAKEP_SITE is not set and there is no {carpeta / FICHERO_DEFECTO}. "
                              f"makep site init <name> makes the one of this cluster, and MAKEP_SITE=<name> chooses "
                              f"one of {carpeta}: {', '.join(hay) or 'none'}")
    if "/" in valor:
        ruta = Path(os.path.expanduser(valor))
        if not ruta.is_absolute():
            raise ErrorPerfil(f"{origen}: give the name of a site profile of {carpeta} or the absolute path of one "
                              f"(the jobs run in another folder)")
        if not ruta.is_file():
            raise ErrorPerfil(f"{origen}: there is no such file")
        return ruta
    nombre = valor[:-len(".conf")] if valor.endswith(".conf") else valor
    ruta = carpeta / f"{nombre}.conf"
    if not ruta.is_file():
        hay = sorted(f.stem for f in carpeta.glob("*.conf")) if carpeta.is_dir() else []
        raise ErrorPerfil(f"there is no site profile {ruta} ({origen}). The ones in {carpeta}: "
                          f"{', '.join(hay) or 'none'}")
    return ruta


class ErrorPerfil(Exception):
    """Un perfil de sitio que no se puede leer o al que le falta algo (el mensaje, para el usuario)"""


def leer(ruta):
    """El ConfigParser del perfil (claves con sus mayúsculas, sin interpolación: los valores llevan $HOME y ${...})"""
    cp = configparser.ConfigParser(interpolation=None, delimiters=("=",), comment_prefixes=("#",),
                                   inline_comment_prefixes=None)
    cp.optionxform = str
    try:
        with open(ruta, encoding="utf-8") as f:
            cp.read_file(f)
    except OSError as e:
        raise ErrorPerfil(f"cannot read the site profile {ruta}: {e.strerror}")
    except configparser.Error as e:
        raise ErrorPerfil(f"the site profile {ruta} is not valid: {e}")
    _comprobar_claves(cp, ruta)
    return cp


# las claves de cada sección: las fijas y las de dos palabras que empiezan por una de estas ("qos normal", "module
# amber", "env mol"; las de un QOS, también de tres: "qos normal cpus"). None: cualquiera (los nombres de los usuarios)
_CLAVES = {
    "site": ({"name", "host", "group", "groups", "account", "default_qos", "mem_per_cpu_gb", "gpu_min_mem_gb",
              "scratch", "scratch_per_job", "log", "scheduler"}, ()),
    "users": ({"allowed"}, ()),
    "user names": None,
    "queue": ({"partition", "description", "auto_priority", "nodes", "sbatch_extra", "gpu_exclude", "gpu_request",
               "orca", "time_limit", "cpus_per_node", "gpus", "md_engine", "md_cpus", "min_engine", "gpu_speed",
               "mem_per_cpu_gb", "gpu_min_mem_gb", "cpus_as"},
              ("qos", "module", "env", "default")),
    "software": ({"miniforge", "resp_module", "fpocket_env"}, ("env",)),
    "gaussian": ({"init", "cpus", "mem_gb", "time"}, ()),
    "orca": ({"dir", "cpus", "mem_gb_per_cpu", "time"}, ()),
    "xtb": ({"python", "cpus", "mem_gb", "time"}, ()),
}


def _comprobar_claves(cp, ruta):
    """Una sección o una clave que makep no conoce es un error (una errata se ignoraría sin decir nada: una línea
    de #SBATCH sin sangrar, cpus_per_nod...)"""
    for nombre in cp.sections():
        tipo = "queue" if nombre.split()[:1] == ["queue"] and len(nombre.split()) == 2 else nombre
        if tipo not in _CLAVES:
            raise ErrorPerfil(f"{ruta}: makep does not know the section [{nombre}]")
        if _CLAVES[tipo] is None:
            continue
        fijas, prefijos = _CLAVES[tipo]
        for clave in cp[nombre]:
            partes = clave.split()
            if clave in fijas or (partes[0] in prefijos and len(partes) == 2) or (
                    partes[0] == "qos" and len(partes) == 3 and partes[2] in ("cpus", "gpus", "description")):
                continue
            raise ErrorPerfil(f"{ruta}: makep does not know the key \"{clave}\" of [{nombre}] (a line of a value "
                              f"that takes several has to be indented)")


def _lista(texto):
    """'a b  c' -> ['a', 'b', 'c']"""
    return (texto or "").split()


def _lineas(texto):
    """Las líneas de un valor de varias (las de bash, las opciones de #SBATCH), sin las vacías"""
    return [x.strip() for x in (texto or "").splitlines() if x.strip()]


def _entero(seccion, clave, ruta):
    try:
        return int(seccion[clave])
    except ValueError:
        raise ErrorPerfil(f"{ruta}: [{seccion.name}] {clave} has to be a whole number ({seccion[clave]})")


def _gb(seccion, clave, ruta):
    """Una memoria en GB, con decimales si hace falta (1900 MB por CPU son 1.85): entera si lo es"""
    try:
        valor = float(seccion[clave])
    except ValueError:
        valor = 0
    if not 0 < valor < float("inf"):
        raise ErrorPerfil(f"{ruta}: [{seccion.name}] {clave} has to be a number of GB ({seccion[clave]})")
    return int(valor) if valor == int(valor) else valor


@contextlib.contextmanager
def carpeta_temporal():
    """Una carpeta temporal que se borra al salir. tempfile.TemporaryDirectory da un error si no puede, y en un disco de
    red (el /scratch de un portal) una carpeta recién vaciada puede no estarlo aún: se intenta otra vez, y si no, se
    queda"""
    d = tempfile.mkdtemp(prefix="makep_")
    try:
        yield d
    finally:
        for _ in range(5):
            shutil.rmtree(d, ignore_errors=True)
            if not os.path.isdir(d):
                break
            time.sleep(0.1)


def en_host(host, maquina):
    """Si makep corre en esa máquina según host de [site]: uno o varios nombres, o patrones (login*); vacío, en todas.
    prog_bash/perfil.sh tiene la misma regla (_makep_en_host)"""
    return not host.split() or any(fnmatch.fnmatchcase(maquina, h) for h in host.split())


def _si_no(seccion, clave, ruta):
    """Una clave de sí o no (yes/no, true/false, 1/0): False si no está"""
    try:
        return seccion.getboolean(clave, fallback=False)
    except ValueError:
        raise ErrorPerfil(f"{ruta}: [{seccion.name}] {clave} has to be yes or no ({seccion[clave]})")


# Las GPUs de un GRES de sinfo (%G, GresUsed): "gpu:6", "gpu:rtx_3080:4(IDX:0-3)", "gpu:a100_3g.20gb:1"
GPU_GRES = re.compile(r"gpu(?::[A-Za-z0-9_.\-]+)*:(\d+)")


def gpus_gres(texto):
    """Las GPUs de un GRES de sinfo (%G o GresUsed): la suma de sus gpu[:tipo]:N. Aquí y no en queue_status, que
    importa config: makep site init lee sinfo cuando aún no hay ningún perfil, y sin él config para makep"""
    return sum(int(m.group(1)) for m in GPU_GRES.finditer(texto or ""))


def segundos_tiempo(texto):
    """'8h', '90m', '1d', '2h30m', '45' (min, como SLURM), '6:00:00', '1-00:00:00' -> segundos; ValueError si no. La
    regla de --time en todo makep (config.segundos_tiempo es esta) y la de time_limit del perfil"""
    t = str(texto).strip().lower()
    m = re.fullmatch(r"(?:(\d+)d)?\s*(?:(\d+)h)?\s*(?:(\d+)m(?:in)?)?", t)
    if t and m and any(m.groups()):
        d, h, mi = (int(x) if x else 0 for x in m.groups())
        seg = d * 86400 + h * 3600 + mi * 60
    else:
        m = re.fullmatch(r"(?:(\d+)-)?(\d+)(?::(\d+))?(?::(\d+))?", t)
        if not m:
            raise ValueError(f"invalid time: {texto} (e.g. 8h, 90m, 1d, 6:00:00, 1-00:00:00)")
        dias, a, b, c = m.groups()
        if dias is not None:  # D-H, D-H:M, D-H:M:S
            seg = int(dias) * 86400 + int(a) * 3600 + int(b or 0) * 60 + int(c or 0)
        elif c is not None:   # H:M:S
            seg = int(a) * 3600 + int(b) * 60 + int(c)
        elif b is not None:   # M:S
            seg = int(a) * 60 + int(b)
        else:                 # M
            seg = int(a) * 60
    if seg <= 0:
        raise ValueError(f"invalid time: {texto} (it has to be > 0)")
    return seg


def _tiempo(seccion, clave, ruta):
    """El valor de una clave de tiempo, tal como está, si segundos_tiempo lo entiende (infinite, el %l de sinfo de una
    partición sin límite, no es un --time que se pueda pedir)"""
    try:
        segundos_tiempo(seccion[clave])
    except ValueError:
        raise ErrorPerfil(f"{ruta}: [{seccion.name}] {clave} = {seccion[clave]}: it has to be a time above 0, such as "
                          "1-00:00:00 or 12:00:00. A partition without a limit takes the longest --time you want to "
                          "ask for")
    return seccion[clave]


# Los programas de Amber de la dinámica de una cola: md_engine, la equilibración y la producción (pmemd.cuda en una
# GPU, lo de siempre; los demás en CPUs: con .MPI, md_cpus procesos de mpirun), y min_engine, la minimización (con
# sander, como siempre: sander.MPI, o sander en una CPU con un Amber sin MPI)
MOTORES_MD = ("pmemd.cuda", "pmemd.MPI", "sander.MPI", "pmemd", "sander")
MOTORES_MIN = ("sander.MPI", "sander")


def _uno_de(seccion, clave, valores, ruta):
    """El valor de una clave que tiene que ser uno de valores (sin espacios de más)"""
    valor = " ".join(seccion[clave].split())
    if valor not in valores:
        raise ErrorPerfil(f"{ruta}: [{seccion.name}] {clave} has to be one of {', '.join(valores)} ({seccion[clave]})")
    return valor


def _motores(seccion, ruta, cola):
    """md_engine, md_cpus, min_engine y gpu_speed de una cola, en cola (las que no da el perfil no están:
    config.motor_md, rendimiento.factor_cola)"""
    if "md_engine" in seccion:
        cola["md_engine"] = _uno_de(seccion, "md_engine", MOTORES_MD, ruta)
    if "md_cpus" in seccion:
        if not cola.get("md_engine", "").endswith(".MPI"):
            raise ErrorPerfil(f"{ruta}: [{seccion.name}] md_cpus is the number of MPI processes of md_engine "
                              "pmemd.MPI or sander.MPI (without one of them, leave it out)")
        cola["md_cpus"] = _entero(seccion, "md_cpus", ruta)
        tope = cola.get("max_cpus")
        if cola["md_cpus"] < 1 or (tope and cola["md_cpus"] > tope):
            raise ErrorPerfil(f"{ruta}: [{seccion.name}] md_cpus = {cola['md_cpus']} has to be 1 or more"
                              + (f" and no more than the {tope} CPUs of a node (cpus_per_node)" if tope else ""))
    if "min_engine" in seccion:
        cola["min_engine"] = _uno_de(seccion, "min_engine", MOTORES_MIN, ruta)
    # cuánto más deprisa que la regla de makep (protocolo.ritmo_base) van sus GPUs: la estimación de un bloque y de la
    # equilibración mientras no hay bastantes bloques medidos en sus nodos (rendimiento.factor_cola)
    if "gpu_speed" in seccion:
        if cola.get("md_engine", "pmemd.cuda") != "pmemd.cuda":
            raise ErrorPerfil(f"{ruta}: [{seccion.name}] gpu_speed is for md_engine pmemd.cuda (the GPU): how fast "
                              "its GPUs run the dynamics compared with the estimate of makep (makep site speeds)")
        try:
            rapidez = float(seccion["gpu_speed"])
        except ValueError:
            rapidez = None
        if rapidez is None or not 0 < rapidez < float("inf"):
            raise ErrorPerfil(f"{ruta}: [{seccion.name}] gpu_speed has to be a number above 0 "
                              f"({seccion['gpu_speed']})")
        cola["gpu_speed"] = rapidez


def _cola(seccion, ruta, local=False):
    """Una sección [queue <nombre>] -> la entrada de config.QUEUES, con sus claves en el orden de siempre (las que el
    perfil no da no están: cada uso tiene su valor por defecto, como antes). local (scheduler = local): la cola es
    este ordenador, sin partición (la de su nombre), con las CPUs de cpus_per_node (sin él, todas las del ordenador)
    y las GPUs de gpus (los números que verá CUDA_VISIBLE_DEVICES)"""
    corto = seccion.name.split()[1]
    if "partition" not in seccion and not local:
        raise ErrorPerfil(f"{ruta}: [{seccion.name}] has no partition")
    if "gpus" in seccion and not local:
        raise ErrorPerfil(f"{ruta}: [{seccion.name}] gpus is for the local mode (scheduler = local in [site]). With "
                          "SLURM, makep counts the GPUs of the nodes with sinfo")
    # las CPUs de un nodo: un job de makep va en uno (--nodes=1), y de ellas salen sus CPUs por defecto y lo que se
    # puede pedir. Antes, sin la clave, 32 (las de un nodo de gpu1) en cualquier sitio
    if "cpus_per_node" not in seccion and not local:
        particion = seccion["partition"]
        raise ErrorPerfil(f"{ruta}: [{seccion.name}] has no cpus_per_node: the CPUs of the biggest node of "
                          f"{particion} (sinfo -p {particion} -o %c shows them, and makep site init writes it). A job "
                          "of makep runs on one node")
    # short: el nombre de la sección, el que se escribe en -q (config.nombre_corto)
    cola = {"name": seccion.get("partition", corto), "short": corto}
    if "description" in seccion:
        cola["description"] = seccion["description"]
    if "auto_priority" in seccion:
        cola["auto_priority"] = _entero(seccion, "auto_priority", ruta)
    if "nodes" in seccion:
        cola["group_nodes"] = _lista(seccion["nodes"])
    qos = {}
    for clave in seccion:
        partes = clave.split()
        if partes[0] != "qos" or len(partes) not in (2, 3):
            continue
        nivel = qos.setdefault(partes[1], {})
        if len(partes) == 2:
            nivel["name"] = seccion[clave]
        elif partes[2] in ("cpus", "gpus"):
            nivel["max_cpu" if partes[2] == "cpus" else "max_gpu"] = _entero(seccion, clave, ruta)
        elif partes[2] == "description":
            nivel["description"] = seccion[clave]
    if qos:
        cola["qos"] = {k: {c: v[c] for c in ("name", "max_cpu", "max_gpu", "description") if c in v}
                       for k, v in qos.items()}
    modulos = {c.split(None, 1)[1]: seccion[c] for c in seccion if c.split()[0] == "module" and len(c.split()) == 2}
    if modulos:
        cola["modules"] = modulos
    if "sbatch_extra" in seccion:
        cola["sbatch_extra"] = _lineas(seccion["sbatch_extra"])
    if "gpu_exclude" in seccion:
        cola["gpu_exclude"] = _lista(seccion["gpu_exclude"])
    if "gpu_request" in seccion:
        cola["gpu_request"] = seccion["gpu_request"]
    # la memoria de esta cola, por encima de la de [site]: en un cluster cambia de una partición a otra
    if "mem_per_cpu_gb" in seccion:
        cola["mem_por_cpu"] = _gb(seccion, "mem_per_cpu_gb", ruta)
    if "gpu_min_mem_gb" in seccion:
        cola["gpu_min_mem"] = _gb(seccion, "gpu_min_mem_gb", ruta)
    if "cpus_as" in seccion:  # cómo pide sus CPUs un job de una tarea (config.cabecera_sbatch)
        cola["cpus_as"] = _uno_de(seccion, "cpus_as", ("cpus", "tasks"), ruta)
    # los entornos de conda propios de esta cola (los de un análisis con GPU, con el CUDA de sus nodos): ganan a los de
    # [software]. Siempre está, aunque sea vacío
    cola["entornos"] = {c.split(None, 1)[1]: seccion[c] for c in seccion
                        if c.split()[0] == "env" and len(c.split()) == 2}
    if "orca" in seccion:
        cola["orca"] = _lineas(seccion["orca"])
    if "time_limit" in seccion:
        cola["time_limit"] = _tiempo(seccion, "time_limit", ruta)
    if "cpus_per_node" in seccion:
        cola["max_cpus"] = _entero(seccion, "cpus_per_node", ruta)
    elif local:
        cola["max_cpus"] = os.cpu_count() or 1
    if local:
        cola["gpus"] = _lista(seccion.get("gpus"))
    _motores(seccion, ruta, cola)
    # los jobs que van a esta cola sin -q ni "queue =" en makep.conf, con su porqué ("default <job> = <porqué>":
    # config.cola_propia)
    defecto = {c.split(None, 1)[1]: " ".join(seccion[c].split()) for c in seccion
               if c.split()[0] == "default" and len(c.split()) == 2}
    if defecto:
        cola["default_jobs"] = defecto
    return cola


def _recursos(cp, nombre, ruta, enteros, textos, lineas=()):
    """Una sección de un programa ([gaussian], [orca], [xtb]) -> su dict de config, con las claves que da el perfil
    (enteros y textos: {clave del perfil: clave de config}; lineas: las claves de varias líneas). Sin la sección,
    {}: makep va sin ese programa. Con ella, todas sus claves (antes, una que faltaba era un KeyError al usarla)"""
    if not cp.has_section(nombre):
        return {}
    s = cp[nombre]
    todas = list(lineas) + list(textos) + list(enteros)
    faltan = [c for c in todas if c not in s]
    if faltan:
        raise ErrorPerfil(f"{ruta}: [{nombre}] has no {', '.join(faltan)}. It needs {', '.join(todas)}, or leave out "
                          f"the whole section")
    datos = {}
    for clave in s:
        if clave in lineas:
            datos[clave] = _lineas(s[clave])
        elif clave in enteros:
            datos[enteros[clave]] = _entero(s, clave, ruta)
        elif clave in textos:
            datos[textos[clave]] = s[clave]
    return datos


def cargar(ruta=None):
    """El perfil (por defecto, el de ruta_perfil) -> {nombre de config: valor} (QUEUES, GROUP, QOS_DEFECTO...).
    ErrorPerfil si no existe, no se lee o le falta la sección [site] o alguna cola"""
    ruta = ruta_perfil() if ruta is None else ruta
    cp = leer(ruta)
    if not cp.has_section("site"):
        raise ErrorPerfil(f"{ruta}: there is no [site] section")
    sitio = cp["site"]
    colas = [cp[s] for s in cp.sections() if s.split()[0] == "queue" and len(s.split()) == 2]
    if not colas:
        raise ErrorPerfil(f"{ruta}: there is no queue ([queue <name>] sections)")
    # quién corre los jobs: SLURM o la cola local de este ordenador (cola_local.py, planificador.py)
    planificador = " ".join(sitio.get("scheduler", "slurm").split()).lower()
    if planificador not in ("slurm", "local"):
        raise ErrorPerfil(f"{ruta}: [site] scheduler has to be slurm or local ({sitio['scheduler']})")
    if planificador == "local" and len(colas) != 1:
        raise ErrorPerfil(f"{ruta}: with scheduler = local the profile has one queue, this computer (it has "
                          f"{len(colas)}: {', '.join(c.name for c in colas)})")
    # la cuenta de SLURM a la que se cargan los jobs (sbatch --account): una palabra, y nada en el modo local
    cuenta = " ".join(sitio.get("account", "").split())
    if cuenta and (len(cuenta.split()) > 1 or planificador == "local"):
        raise ErrorPerfil(f"{ruta}: [site] account = {cuenta}: " + (
            "the local mode runs on this computer, with no account (it is for SLURM)" if planificador == "local"
            else "one SLURM account (sacctmgr show assoc user=$USER lists yours)"))
    software = cp["software"] if cp.has_section("software") else {}
    entornos = {c.split(None, 1)[1]: software[c] for c in software if c.split()[0] == "env" and len(c.split()) == 2}
    usuarios = cp["users"] if cp.has_section("users") else {}
    queues = {str(i): _cola(s, ruta, planificador == "local") for i, s in enumerate(colas, 1)}
    # los niveles de QOS (las claves "qos <nivel>" de las colas, en su orden): los de --qos, "qos =" de makep.conf, el
    # menú y auto, que prueba cada uno por ese orden. Antes normal y low, los del clúster de origen, escritos en el
    # código
    niveles = list(dict.fromkeys(n for q in queues.values() for n in q.get("qos", {})))
    qos_defecto = sitio.get("default_qos")
    if qos_defecto is not None and qos_defecto not in niveles:
        raise ErrorPerfil(f"{ruta}: [site] default_qos = {qos_defecto}: no queue has qos {qos_defecto} "
                          + (f"(the levels of the queues: {', '.join(niveles)})" if niveles
                             else "(no queue has a qos <level> = <name of the QOS in SLURM>)"))
    return {
        "PERFIL": str(ruta),
        "NOMBRE_SITIO": sitio.get("name", ""),
        "HOST": sitio.get("host", ""),
        "GROUP": sitio.get("group", ""),
        "GRUPOS": _lista(sitio.get("groups")) or _lista(sitio.get("group")),
        "ACCOUNT": cuenta,
        # sin default_qos, el último nivel (el de reserva de auto: no gasta el cupo del grupo sin decirlo, como low en
        # el clúster de origen); sin ninguno, None (el job no pide QOS: config.nombre_qos)
        "QOS_DEFECTO": qos_defecto or (niveles[-1] if niveles else None),
        "NIVELES_QOS": niveles,
        "MEM_POR_CPU_SLURM": _gb(sitio, "mem_per_cpu_gb", ruta) if "mem_per_cpu_gb" in sitio else 2,
        "GPU_BASE_MEM_GB": _gb(sitio, "gpu_min_mem_gb", ruta) if "gpu_min_mem_gb" in sitio else 10,
        # dónde trabaja cada job (config.lineas_scratch): sin scratch, una carpeta suya en el TMPDIR del nodo
        "SCRATCH": sitio.get("scratch") or "${TMPDIR:-/tmp}",
        "SCRATCH_POR_JOB": _si_no(sitio, "scratch_per_job", ruta),
        # el registro de makep (config.LOG_PATH): None sin la clave
        "LOG": sitio.get("log"),
        "USUARIOS_PERMITIDOS": _lista(usuarios.get("allowed")),
        "POSIBLES_NOMBRES": dict(cp["user names"]) if cp.has_section("user names") else {},
        "PLANIFICADOR": planificador,
        "QUEUES": queues,
        "MINIFORGE_HOME": software.get("miniforge", ""),
        "ENTORNOS": entornos,
        "MODULO_RESP": software.get("resp_module", ""),
        "FPOCKET_ENV": software.get("fpocket_env", ""),
        "GAUSSIAN": _recursos(cp, "gaussian", ruta, {"cpus": "cpus", "mem_gb": "mem_gb"}, {"time": "time"},
                              ("init",)),
        "ORCA": _recursos(cp, "orca", ruta, {"cpus": "cpus", "mem_gb_per_cpu": "mem_gb_por_cpu"},
                          {"dir": "dir", "time": "time"}),
        "XTB": _recursos(cp, "xtb", ruta, {"cpus": "cpus", "mem_gb": "mem_gb"}, {"python": "python", "time": "time"}),
    }
