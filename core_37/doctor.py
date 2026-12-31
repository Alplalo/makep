#!/usr/bin/env python3
# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later
"""makep doctor: qué hay y qué falta para usar makep en este sitio (G4 de la publicación).

En la máquina donde corre makep (el nodo de entrada): el perfil de sitio (si se lee, lo que queda por rellenar y los
módulos de cada cola), el host, la cuenta ([users]), Python, bash y make, las órdenes de SLURM, el registro y el
scratch; las colas del perfil frente a sinfo (partición, nodos, CPUs, GPUs y --time) y sus QOS frente a sacctmgr; y el
software de los jobs que se ve desde aquí (conda, los entornos, el de makep system con pdb2pqr y PROPKA, fpocket,
ORCA, xTB). Con -q, además un job corto en esa cola (makep_doctor.sh, su salida en makep_doctor_<id>.out) que mira lo
de los nodos, que desde aquí no se ve: si dan HOME y USER a los jobs, el scratch, rsync, los módulos de la cola con
Amber y el Python de los análisis, el entorno mol con el Amber de la cola, y Gaussian, resp, ORCA y xTB si el
perfil los da (--gpu: con una GPU, y nvidia-smi).

No cambia nada: mira y dice qué falta y cómo arreglarlo. [FAIL]: makep no puede funcionar como dice el perfil (algo
que el perfil da y no está, o lo que necesita cualquier orden); [warn]: lo que solo necesitan algunas órdenes, o lo
que no se puede comprobar desde aquí. Sale con 1 si hay algún [FAIL].

makep.bash lo llama sin make (como el menú) y en cualquier máquina (sin la comprobación del host): es lo que dice que
falta make o que el perfil es de otro host. Python 3.7 (el portal) y la biblioteca estándar."""

import sys

if sys.version_info < (3, 7):
    sys.exit("makep needs Python 3.7 or newer, and python3 here is " + sys.version.split()[0])

import argparse  # noqa: E402
import math  # noqa: E402
import os  # noqa: E402
import pwd  # noqa: E402
import re  # noqa: E402
import shlex  # noqa: E402
import shutil  # noqa: E402
import socket  # noqa: E402
import subprocess  # noqa: E402
from pathlib import Path  # noqa: E402

RAIZ = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(RAIZ / "core_37"))
sys.path.insert(0, str(RAIZ / "prog_jobs"))

from modulos import prueba_envio, sitio  # noqa: E402

OK, AVISO, FALLA = "ok", "warn", "FAIL"
MARCAS = {OK: "[ok]   ", AVISO: "[warn] ", FALLA: "[FAIL] "}
GUION = "makep_doctor.sh"
# los módulos de Python de cada parte: los análisis (el python3 de los módulos de la cola) y makep system (el
# entorno mol: tests/cierre_imports.py review)
PY_ANALISIS = ("numpy", "scipy", "matplotlib")
PY_MOL = ("numpy", "scipy", "pdb2pqr", "propka")
# las órdenes de SLURM: sin las primeras no se envía ni se sigue nada
SLURM_IMPRESCINDIBLES = ("sbatch", "squeue", "scancel")
SLURM_OTRAS = {"sinfo": "makep uses it for the free CPUs and GPUs of the menu and to check the queues here",
               "sacct": "makep status uses it for how the finished jobs ended",
               "sacctmgr": "makep uses it for the QOS limits of the menu and to check the QOS here"}
NUEVO_PERFIL = ("make its profile with makep site init <name> (or from sites/example.conf) and set MAKEP_SITE=<name> "
                "in ~/.bashrc, before the line that loads makep.bash")


def ruta(valor):
    """Un valor del perfil con $HOME, ~ o ${VAR} -> la ruta de aquí ("" si no hay valor)"""
    return os.path.expandvars(os.path.expanduser(valor.strip())) if valor and valor.strip() else ""


def segundos_slurm(texto):
    """Un tiempo de SLURM (1-00:00:00, 2-12, 30:00, 90, infinite) -> segundos (math.inf si no tiene límite); None
    si no se entiende"""
    t = (texto or "").strip()
    if t.lower() in ("infinite", "unlimited"):
        return math.inf
    dias = 0
    if "-" in t:
        d, _, t = t.partition("-")
        partes = t.split(":")
        partes += ["0"] * (3 - len(partes))  # días-horas[:minutos[:segundos]]
        try:
            dias = int(d)
        except ValueError:
            return None
    else:
        partes = t.split(":")
        partes = {1: ["0", t, "0"], 2: ["0"] + partes}.get(len(partes), partes)  # minutos[:segundos]
    try:
        h, m, s = (int(x) for x in partes)
    except ValueError:
        return None
    return ((dias * 24 + h) * 60 + m) * 60 + s


def leer_sinfo(texto):
    """La salida de sinfo -h -N -o %N|%P|%c|%G|%l -> {partición: {nodo: (CPUs, GPUs, límite de tiempo)}} (sin el *
    de la partición por defecto)"""
    particiones = {}
    for linea in texto.splitlines():
        c = linea.strip().split("|")
        if len(c) < 5 or not c[0]:
            continue
        try:
            cpus = int(c[2])
        except ValueError:
            cpus = 0
        particiones.setdefault(c[1].rstrip("*"), {})[c[0]] = (cpus, sitio.gpus_gres(c[3]), c[4])
    return particiones


def comprobar_cola(cola, particiones, qos_slurm, qos_defecto):
    """[(nivel, texto)] de una cola del perfil frente a SLURM: su partición, sus nodos, CPUs, GPUs y --time
    (particiones, de leer_sinfo) y los nombres de sus QOS (qos_slurm: los de sacctmgr, None si no contestó)"""
    from modulos.config import nombre_corto
    q = f"[queue {nombre_corto(cola)}]"
    res = []
    nodos = particiones.get(cola["name"])
    if not nodos:
        hay = ", ".join(sorted(particiones)) or "none"
        return [(FALLA, f"{q} partition = {cola['name']}: SLURM has no such partition (sinfo has {hay})")]
    propios = cola.get("group_nodes") or []
    fuera = [n for n in propios if n not in nodos]
    if fuera:
        res.append((AVISO, f"{q} nodes: {', '.join(fuera)} not in the partition {cola['name']} (the menu counts "
                           "the free CPUs and GPUs on these nodes)"))
    excluidos = [n for n in cola.get("gpu_exclude") or [] if n not in nodos]
    if excluidos:
        res.append((AVISO, f"{q} gpu_exclude: {', '.join(excluidos)} not in the partition {cola['name']}"))
    usados = [nodos[n] for n in propios if n in nodos] or list(nodos.values())
    cpus = max(u[0] for u in usados)
    gpus = max(u[1] for u in usados)
    limites = [segundos_slurm(u[2]) for u in usados]
    limite = max(limites) if None not in limites else None
    texto_limite = next((u[2] for u, s in zip(usados, limites) if s == limite), usados[0][2])
    res.append((OK, f"{q} partition {cola['name']}: {len(usados)} node{'s' * (len(usados) != 1)} with up to "
                    f"{cpus} CPUs and {gpus or 'no'} GPUs, --time up to {texto_limite}"))
    perfil_cpus = cola["max_cpus"]
    if perfil_cpus > cpus:
        res.append((FALLA, f"{q} cpus_per_node = {perfil_cpus}, and its nodes have {cpus}: a job that asks for "
                           f"more never starts (cpus_per_node = {cpus})"))
    elif perfil_cpus < cpus:
        res.append((AVISO, f"{q} cpus_per_node = {perfil_cpus}, and its nodes have up to {cpus}"))
    perfil_t = cola.get("time_limit")
    if perfil_t is None:
        # infinite (o n/a) no es un --time que se pueda pedir: sitio.cargar no lo acepta
        propuesta = (f"add time_limit = {texto_limite}" if limite not in (None, math.inf) else
                     "the partition has no limit: add time_limit = 1-00:00:00, or the longest --time you want to ask "
                     "for")
        res.append((AVISO, f"{q} has no time_limit: makep asks for up to 1-00:00:00 ({propuesta})"))
    elif segundos_slurm(perfil_t) is None:
        res.append((FALLA, f"{q} time_limit = {perfil_t} is not a time of SLURM (1-00:00:00, 12:00:00)"))
    elif limite is not None and segundos_slurm(perfil_t) > limite:
        res.append((FALLA, f"{q} time_limit = {perfil_t} is longer than the limit of the partition "
                           f"({texto_limite}): SLURM does not start a job that asks for more"))
    niveles = cola.get("qos") or {}
    for nivel, datos in niveles.items():
        nombre = datos.get("name")
        if qos_slurm is not None and nombre and nombre not in qos_slurm:
            res.append((FALLA, f"{q} qos {nivel} = {nombre}: SLURM has no such QOS (sacctmgr show qos)"))
    if niveles and qos_defecto not in niveles:
        res.append((AVISO, f"{q} has no qos {qos_defecto} (default_qos of [site]): its jobs ask for no QOS unless "
                           "--qos says another one"))
    return res


# un rechazo que depende de cómo está el cluster ahora, y no de lo que pide el job
PASAJERO = re.compile(r"down|drain|reserv|unable to contact|try again|temporar", re.I)


def comprobar_envios(colas, con_gpu, qos_defecto, probar=prueba_envio.probar, qos=None):
    """[(nivel, texto)] de lo que contesta SLURM a los jobs de makep en cada cola, sin enviarlos (sbatch --test-only):
    uno con la GPU en las que tienen (con_gpu, los nombres de sus particiones) y uno sin ella, y el que vale, con el
    time_limit de la cola. Con el rechazo, qué cambiar en el perfil. qos: los de la cuenta (qos_cuenta)"""
    from modulos.config import cabecera_sbatch, mem_gpu, motor_md, nombre_corto, nombre_qos
    res = []
    for cola in colas.values():
        q, aceptados, vale = f"[queue {nombre_corto(cola)}]", [], None
        for gpu in ([True] if cola["name"] in con_gpu and motor_md(cola)["gpu"] else []) + [False]:
            que = "a job with a GPU" if gpu else "a job on CPUs"

            def pide(c, gpu=gpu, tiempo="0:20:00"):
                return probar(cabecera_sbatch("makep_test", "/dev/null", "/dev/null", c, nombre_qos(c, qos_defecto),
                                              tiempo, cpus_por_tarea=2, mem_gb=mem_gpu(c) if gpu else 8, gpu=gpu)
                              + "true\n")
            bien, motivo = pide(cola)
            if bien is None:
                return res + [(AVISO, f"sbatch --test-only did not work ({motivo}): it is not known if SLURM accepts "
                                      "the jobs of makep")]
            if bien:
                aceptados.append(que)
                vale = vale or pide
            elif prueba_envio.sin_acceso(motivo):
                res.append((FALLA, f"{q} your account cannot send jobs to {cola['name']} ({motivo}): another account "
                                   "in [site], or delete this queue from the profile"))
                break
            elif prueba_envio.SIN_QOS.search(motivo):
                suyos = (qos or {}).get(cola["name"]) or (qos or {}).get("") or []
                res.append((FALLA, f"{q} SLURM wants another QOS in {cola['name']} ({motivo}): qos normal = <its name> "
                                   "in this queue" + (f". Your account has there {', '.join(suyos)}" if suyos else "")))
                break
            elif cola.get("cpus_as") != "tasks" and pide(dict(cola, cpus_as="tasks"))[0]:
                res.append((FALLA, f"{q} SLURM refuses {que} ({motivo}) and accepts it with its CPUs as tasks: add "
                                   "cpus_as = tasks to this queue"))
            else:
                # sin GPU, en una cola de GPUs que solo las da con ellas: los análisis van a otra
                nivel = AVISO if PASAJERO.search(motivo) or (not gpu and aceptados) else FALLA
                res.append((nivel, f"{q} SLURM refuses {que} ({motivo})"))
        if aceptados:
            res.append((OK, f"{q} SLURM accepts {' and '.join(aceptados)} of makep (sbatch --test-only: nothing is "
                            "sent)"))
            limite = cola.get("time_limit", "1-00:00:00")
            tiempo = prueba_envio.tiempo_aceptado(limite, lambda t, c=cola, vale=vale: vale(c, tiempo=t)[0])
            if tiempo != limite:
                res.append((FALLA, f"{q} time_limit = {limite}, and SLURM refuses a job that long although the "
                                   "partition may allow it (a limit of the QOS): makep prod asks for it. "
                                   + (f"It accepts time_limit = {tiempo}" if tiempo else "Set a shorter time_limit")))
    return res


def comprobar_colas(colas, sinfo_texto, qos_slurm, qos_defecto):
    """[(nivel, texto)] de todas las colas (sinfo_texto None: sinfo no contestó) y si alguna tiene GPUs"""
    if sinfo_texto is None:
        return [(AVISO, "sinfo did not answer: the queues of the profile are not checked against SLURM")]
    particiones = leer_sinfo(sinfo_texto)
    res = []
    for cola in colas.values():
        res += comprobar_cola(cola, particiones, qos_slurm, qos_defecto)
    from modulos.config import motor_md
    con_gpu = [c for c in colas.values() if any(g for _, g, _ in (particiones.get(c["name"]) or {}).values())]
    if particiones and not con_gpu and any(motor_md(c)["gpu"] for c in colas.values()):
        res.append((AVISO, "No queue of the profile has GPUs in sinfo: the equilibration and the production run "
                           "pmemd.cuda on a GPU. On CPUs: md_engine = pmemd.MPI or sander.MPI in the [queue]"))
    return res


def pasa_el_path(opciones):
    """Si esas opciones de sbatch (sbatch_extra) llevan un PATH al job: el --export con ALL como elemento suyo o con la
    variable PATH (no en el valor de otra: SLURM_EXPORT_ENV=ALL solo pone esa variable), o --get-user-env. De varios
    --export vale el último, como en sbatch"""
    if any(re.search(r"(?:^|\s)--get-user-env", x) for x in opciones):
        return True
    valores = [v for x in opciones for v in re.findall(r"(?:^|\s)--export[= ]\s*(\S+)", x)]
    elementos = valores[-1].strip("\"'").split(",") if valores else []
    return any(e == "ALL" or e.split("=")[0] == "PATH" for e in elementos)


def otra_via_amber(cola):
    """De dónde sacan Amber los jobs de una cola sin una línea en su module amber, si el perfil lo dice, o None. min, eq
    y prod corren source /etc/profile, module purge si hace falta y la línea de module amber, sin el entorno del
    terminal (--export=NONE): Amber llega con module amber vacío (ya está en el PATH de los nodos) o con un --export de
    sbatch_extra, que va detrás del de makep. Ni module cuda y module python (solo los análisis) ni env mol de
    [software] (solo makep system) se lo dan"""
    if "amber" in (cola.get("modules") or {}):
        return "the PATH of the nodes (module amber is empty)"
    if pasa_el_path(cola.get("sbatch_extra") or []):
        return "the environment that sbatch_extra passes"
    return None


def comprobar_modulos(colas):
    """[(nivel, texto)] de las líneas module de las colas de SLURM: sin module amber ni otra vía (otra_via_amber), un
    [FAIL]; sin module python, un aviso. Las que tienen las dos no dicen nada: si cargan lo que dicen, con -q"""
    from modulos.config import nombre_corto
    res = []
    for cola in colas.values():
        mods, corto = cola.get("modules") or {}, nombre_corto(cola)
        via = otra_via_amber(cola)
        if not mods.get("amber") and via:
            res.append((AVISO, f"[queue {corto}] has no line in module amber: its jobs take Amber from {via}, and "
                               f"makep doctor -q {corto} checks that it is there"))
        elif not mods.get("amber"):
            res.append((FALLA, f"[queue {corto}] has no module amber: its jobs do not find Amber (tleap: command not "
                               'found). Write "module amber = <the line that loads it on the nodes>", or "module '
                               'amber =" with nothing after it if Amber is already in the PATH of the nodes'))
        if "python" not in mods:
            res.append((AVISO, f"[queue {corto}] has no module python: the analyses run with the python3 of the PATH "
                               f"of the nodes, which needs {', '.join(PY_ANALISIS)}"))
    return res


def comprobar_pendientes(perfil):
    """[(AVISO, texto)] con las líneas del fichero del perfil que siguen marcadas FILL IN (makep site init), desde su
    primera sección: la cabecera las explica y no es una"""
    with open(perfil, encoding="utf-8") as f:
        lineas = f.read().splitlines()
    primera = next((i for i, l in enumerate(lineas) if l.startswith("[")), 0)
    marcadas = [str(i) for i, l in enumerate(lineas, 1) if i > primera and "FILL IN" in l]
    if not marcadas:
        return []
    s = "s" * (len(marcadas) != 1)
    return [(AVISO, f"{len(marcadas)} line{s} still marked FILL IN in the profile (line{s} {', '.join(marcadas)}): "
                    "what makep site init could not find. Write it there and delete the mark")]


def comprobar_cuenta(cuenta, cuentas_slurm):
    """[(nivel, texto)] de account de [site] frente a las cuentas de SLURM del usuario (cuentas_slurm: las de
    sacctmgr show assoc, None si no contestó). Sin account, solo dice cuáles tiene si son varias"""
    if not cuenta:
        if cuentas_slurm and len(cuentas_slurm) > 1:
            return [(OK, f"no account in [site]: the jobs go to the default one of your user (you have "
                         f"{', '.join(sorted(cuentas_slurm))}: account = <one> chooses)")]
        return []
    if cuentas_slurm is None:
        return [(AVISO, f"[site] account = {cuenta}: sacctmgr did not answer, it is not checked")]
    if cuenta not in cuentas_slurm:
        return [(FALLA, f"[site] account = {cuenta}: your user has no such account in SLURM (sacctmgr show assoc "
                        f"has {', '.join(sorted(cuentas_slurm)) or 'none'}): sbatch refuses its jobs")]
    return [(OK, f"account {cuenta}: the jobs are charged to it (sbatch --account) and makep queues shows its jobs")]


def cuentas_usuario():
    """Las cuentas de SLURM del usuario (sacctmgr show assoc), o None si sacctmgr no contesta"""
    usuario = os.environ.get("USER", "")
    if not usuario:
        return None
    rc, texto = _salida(["sacctmgr", "-n", "-P", "show", "assoc", f"user={usuario}", "format=account"])
    return {x.strip() for x in texto.split() if x.strip()} if rc == 0 else None


def qos_cuenta():
    """{partición: [los QOS que tiene ahí la cuenta]} de sacctmgr show assoc ("": los que valen en todas), o {}"""
    usuario, res = os.environ.get("USER", ""), {}
    rc, texto = _salida(["sacctmgr", "-n", "-P", "show", "assoc", f"user={usuario}", "format=partition,qos"]) \
        if usuario else (1, "")
    for linea in texto.splitlines() if rc == 0 else []:
        particion, _, nombres = linea.strip().partition("|")
        suyos = res.setdefault(particion, [])
        suyos += [q for q in nombres.strip("|").split(",") if q and q not in suyos]
    return res


def qos_slurm():
    """{QOS: {"prioridad", "cpus", "gpus"}} de sacctmgr show qos: su prioridad y lo que da a todo el grupo (GrpTRES)"""
    rc, texto = _salida(["sacctmgr", "-n", "-P", "show", "qos", "format=name,priority,grptres"])
    res = {}
    for linea in texto.splitlines() if rc == 0 else []:
        c = linea.strip().split("|") + ["", ""]
        cupo = {k: re.search(rf"(?:^|,){t}=(\d+)", c[2]) for k, t in (("cpus", "cpu"), ("gpus", "gres/gpu"))}
        res[c[0]] = {k: int(m.group(1)) for k, m in cupo.items() if m}
        res[c[0]]["prioridad"] = int(c[1]) if c[1].isdigit() else 0
    return res


def programas_dinamica(cola):
    """[(programa, nivel, para qué)] de Amber que necesitan min, eq y prod en una cola: mpirun si alguno es .MPI, el
    min_engine y el md_engine (config.motor_min, motor_md) y pmemd para la minimización localizada de un proyecto
    derivado (sin él, sander: un aviso)"""
    from modulos.config import motor_md, motor_min
    md, minimo = motor_md(cola)["programa"], motor_min(cola)
    mpi = [p for p in dict.fromkeys((minimo, md)) if p.endswith(".MPI")]
    res = [("mpirun", FALLA, f"{' and '.join(mpi)} run{'s' if len(mpi) == 1 else ''} with mpirun")] if mpi else []
    res.append((minimo, FALLA, "the minimization (min_engine of the queue), module amber"))
    if md != minimo:
        res.append((md, FALLA, "the equilibration and the production "
                    + ("run on a GPU" if md == "pmemd.cuda" else "(md_engine of the queue)") + ", module amber"))
    if "pmemd" not in (minimo, md):
        res.append(("pmemd", AVISO, "the localized minimization of makep system derive (without it, sander), "
                                    "module amber"))
    return res


def _salida(orden, timeout=20):
    """(código de salida, stdout + stderr) de una orden; (None, motivo) si no se puede ejecutar"""
    try:
        r = subprocess.run(orden, capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        return None, f"it did not answer in {timeout} s"
    except OSError as e:
        return None, e.strerror or str(e)
    return r.returncode, (r.stdout + r.stderr).strip()


def comprobar_ruta(rutas=None):
    """[(FALLA, texto)] si la carpeta de makep tiene un espacio: make parte la ruta de su Makefile (MAKEFILE_LIST) y
    ningún comando encuentra el código. rutas: por defecto, la de aquí como se ha dado y la de verdad (un enlace)"""
    rutas = rutas or (os.path.dirname(os.path.dirname(os.path.abspath(__file__))), str(RAIZ))
    mala = next((r for r in rutas if any(c.isspace() for c in r)), None)
    if mala is None:
        return []
    return [(FALLA, f"makep cannot be installed in a path with spaces, and it is in {mala}: move it to a folder "
                    "without them and load its makep.bash from there (~/.bashrc)")]


def comprobar_maquina(cargado):
    """[(nivel, texto)] de esta máquina: el host del perfil, la cuenta, Python, bash, make y las órdenes de SLURM"""
    res = []
    aqui = socket.gethostname()
    host = cargado["HOST"]
    if not sitio.en_host(host, aqui):
        res.append((FALLA, f"[site] host = {host}, and this machine is {aqui}: makep only runs on {host}. If this "
                           f"is another cluster, {NUEVO_PERFIL}"))
    else:
        cual = "" if host == aqui else f" ({host})" if host else " (the profile has no host: any machine)"
        res.append((OK, f"host {aqui}{cual}"))
    usuario = os.environ.get("USER", "")
    if cargado["USUARIOS_PERMITIDOS"] and usuario not in cargado["USUARIOS_PERMITIDOS"]:
        res.append((FALLA, f"[users] allowed of the profile does not have your account ({usuario or 'no USER'})"))
    res.append((OK, f"Python {sys.version.split()[0]} ({sys.executable})"))
    rc, texto = _salida(["bash", "-c", 'echo "${BASH_VERSINFO[0]} ${BASH_VERSINFO[1]}"'])
    try:
        version = tuple(int(x) for x in texto.split()[:2]) if rc == 0 else None
    except ValueError:
        version = None
    if version is None:
        res.append((FALLA, "bash did not run: makep is a function of bash (prog_bash/makep.bash)"))
    elif version < (4, 2):
        res.append((FALLA, f"bash {version[0]}.{version[1]}: makep.bash needs bash 4.2 or newer"))
    else:
        res.append((OK, f"bash {version[0]}.{version[1]}"))
    if shutil.which("make"):
        res.append((OK, f"make ({shutil.which('make')})"))
    else:
        res.append((FALLA, "make is not in the PATH: makep runs its commands with make (install GNU make)"))
    if cargado["PLANIFICADOR"] == "local":
        res.append((OK, "scheduler = local: the jobs run on this computer, without SLURM"))
        return res
    faltan = [o for o in SLURM_IMPRESCINDIBLES if not shutil.which(o)]
    if faltan:
        res.append((FALLA, f"{', '.join(faltan)} not in the PATH: makep sends and follows its jobs with SLURM "
                           "(run makep on the login node of the cluster)"))
    else:
        res.append((OK, "SLURM: " + ", ".join(SLURM_IMPRESCINDIBLES)))
    for orden, para in SLURM_OTRAS.items():
        if not shutil.which(orden):
            res.append((AVISO, f"{orden} is not in the PATH ({para})"))
    return res


def _de_quien(destino):
    """El final del aviso de un fichero que está y no se puede escribir: de quién es y qué puede hacer esa persona.
    '' si no está (lo que falla es su carpeta)"""
    try:
        uid = os.stat(destino).st_uid
    except OSError:
        return ""
    try:
        nombre = pwd.getpwuid(uid).pw_name
    except KeyError:  # una cuenta que ya no está en el sistema
        nombre = uid
    return f". The file belongs to {nombre}, who can let the group write it: chmod g+w {shlex.quote(destino)}"


def comprobar_registro():
    """[(nivel, texto)] del registro de makep (config.ruta_log): si se puede escribir"""
    from modulos.config import LOG_DEFECTO, ruta_log
    destino = ruta_log()
    if destino is None:
        return [(OK, "the log of makep is off (" + ("MAKEP_LOG" if "MAKEP_LOG" in os.environ
                                                    else "log = off in the site profile") + ")")]
    carpeta = os.path.dirname(destino) or "."
    if destino == LOG_DEFECTO and not os.path.isdir(carpeta):  # ~/.makep: makep la crea la primera vez
        carpeta = os.path.dirname(carpeta)
    if os.access(destino, os.W_OK) if os.path.exists(destino) else os.access(carpeta, os.W_OK):
        return [(OK, f"the log of makep: {destino}")]
    return [(AVISO, f"the log of makep ({destino}) cannot be written: makep goes on without it (log of [site] "
                    "in the site profile: another file or off)" + _de_quien(destino))]


def comprobar_velocidades():
    """[(nivel, texto)] del fichero de velocidades de makep prod (rendimiento.ruta): si se puede escribir y cuántos
    bloques tiene"""
    from modulos import rendimiento
    destino = rendimiento.ruta()
    if destino is None:
        return [(OK, "no measured speeds (the log of makep or MAKEP_SPEEDS is off): makep prod estimates a block "
                     "from its atoms and the gpu_speed of the queue")]
    carpeta = os.path.dirname(destino) or "."
    while not os.path.exists(carpeta) and os.path.dirname(carpeta) != carpeta:  # recoger la crea
        carpeta = os.path.dirname(carpeta)
    if os.access(destino, os.W_OK) if os.path.exists(destino) else (os.path.isdir(carpeta)
                                                                     and os.access(carpeta, os.W_OK)):
        return [(OK, f"the measured speeds of makep prod: {destino} ({len(rendimiento.leer())} blocks, makep site "
                     "speeds)")]
    return [(AVISO, f"the measured speeds of makep prod ({destino}) cannot be written: makep prod estimates a block "
                    "from its atoms and gpu_speed (MAKEP_SPEEDS=<file> puts them elsewhere)" + _de_quien(destino))]


def comprobar_scratch():
    """[(nivel, texto)] del scratch de los jobs: lo que dice el perfil (se comprueba en un nodo, con -q)"""
    from modulos.config import SCRATCH, SCRATCH_ES_TMPDIR, SCRATCH_POR_JOB
    if SCRATCH_ES_TMPDIR:
        texto = "each job works in the TMPDIR that SLURM gives it"
    elif SCRATCH_POR_JOB:
        texto = f"each job works in {SCRATCH} (a folder of its own that SLURM gives it)"
    else:
        texto = f"each job makes its folder in {SCRATCH} and deletes it at the end"
    return [(OK, f"scratch: {texto} (makep doctor -q <queue> checks it on a node)")]


def _python_importa(python, modulos):
    """(nivel, texto) de un python de un entorno: si importa esos módulos aquí ([warn] si no se puede ejecutar
    aquí: lo mira el job de -q)"""
    codigo = ("import importlib.util, sys\nfaltan = [m for m in sys.argv[1:] if importlib.util.find_spec(m) is None]\n"
              "print(sys.version.split()[0], ' '.join(faltan))")
    rc, texto = _salida([python, "-c", codigo] + list(modulos), timeout=120)
    if rc != 0:
        return AVISO, f"{python} does not run here ({(texto or 'exit ' + str(rc)).splitlines()[-1]}): makep doctor " \
                      "-q <queue> runs it on a node"
    version, _, faltan = texto.splitlines()[-1].partition(" ")
    if faltan.strip():
        return FALLA, f"{python} (Python {version}) has no {', '.join(faltan.split())}"
    return OK, f"{python} (Python {version}): {', '.join(modulos)}"


def comprobar_software():
    """[(nivel, texto)] del software de los jobs que da el perfil, visto desde aquí (en el clúster de origen, el home es el
mismo
    en los nodos): conda, los entornos (mol, con lo de makep system), fpocket, ORCA y xTB"""
    from modulos.config import ENTORNOS, FPOCKET_ENV, GAUSSIAN, MINIFORGE_HOME, ORCA, QUEUES, XTB, nombre_corto
    res = []
    entornos = [(f"[software] env {n}", n, v) for n, v in ENTORNOS.items()]
    entornos += [(f"[queue {nombre_corto(c)}] env {n}", n, v) for c in QUEUES.values()
                 for n, v in (c.get("entornos") or {}).items()]
    conda = os.path.join(ruta(MINIFORGE_HOME), "etc", "profile.d", "conda.sh")
    if not MINIFORGE_HOME:
        res.append((FALLA if entornos else AVISO, "[software] miniforge is not set: the jobs that activate a conda "
                                                  "environment (makep system, pockets, protonation) cannot"))
    elif not os.path.isfile(conda):
        res.append((FALLA, f"[software] miniforge = {MINIFORGE_HOME}: there is no {conda}"))
    else:
        res.append((OK, f"conda: {conda}"))
    if "mol" not in ENTORNOS:
        res.append((AVISO, "[software] env mol is not set: makep system (review and build) and protonation need it "
                           f"(Python with {', '.join(PY_MOL)})"))
    for donde, nombre, valor in entornos:
        python = os.path.join(ruta(valor), "bin", "python")
        if not os.path.isfile(python):
            res.append((FALLA, f"{donde} = {valor}: there is no {python}"))
        elif nombre == "mol":
            res.append(_python_importa(python, PY_MOL))
        else:
            res.append((OK, f"{donde}: {python}"))
    if not FPOCKET_ENV:
        res.append((AVISO, "[software] fpocket_env is not set: makep submit-pockets needs it (mdpocket of fpocket "
                           "4), or --engine makep"))
    elif not os.path.isfile(os.path.join(ruta(FPOCKET_ENV), "bin", "mdpocket")):
        res.append((FALLA, f"[software] fpocket_env = {FPOCKET_ENV}: there is no "
                           f"{os.path.join(ruta(FPOCKET_ENV), 'bin', 'mdpocket')}"))
    else:
        res.append((OK, f"fpocket: {os.path.join(ruta(FPOCKET_ENV), 'bin', 'mdpocket')}"))
    if ORCA.get("dir"):
        orca = os.path.join(ruta(ORCA["dir"]), "orca")
        res.append((OK, f"ORCA: {orca}") if os.path.isfile(orca) else
                   (FALLA, f"[orca] dir = {ORCA['dir']}: there is no {orca}"))
    if XTB.get("python"):
        xtb = ruta(XTB["python"])
        res.append(_python_importa(xtb, ("xtb",)) if os.path.isfile(xtb) else
                   (FALLA, f"[xtb] python = {XTB['python']}: there is no {xtb}"))
    if not GAUSSIAN.get("init"):
        res.append((AVISO, "no [gaussian]: the ligands take AM1-BCC charges (RESP and the QM models of mcpb need "
                           "Gaussian, or [orca] with qm = orca)"))
    return res


def guion_nodo(cola, qos_name, gpu=False):
    """El texto de makep_doctor.sh: un job corto en esa cola que mira lo que desde el portal no se ve (si el nodo da
    HOME y USER, el scratch, rsync, los módulos de la cola con Amber y el Python de los análisis, el entorno mol con su
    Amber, y Gaussian, resp, ORCA y xTB si el perfil los da). Cada parte en una subshell con sus módulos, como el job
    que la usa. HOME y USER, los del entorno con que empezó el proceso (/proc/$$/environ): la cabecera ya los ha puesto
    (config.LINEAS_CUENTA)"""
    from modulos.config import (GAUSSIAN, MINIFORGE_HOME, MODULO_RESP, MOL_ENV_PATH, ORCA, XTB, FPOCKET_ENV,
                                cabecera_sbatch, lineas_scratch, mem_gpu, modulo_amber, motor_md, nombre_corto)
    mem_gb = mem_gpu(cola) if gpu else 4
    q = f"[queue {nombre_corto(cola)}]"
    mods = cola.get("modules") or {}
    lineas = [cabecera_sbatch("makep_doctor", "makep_doctor_%j.out", "makep_doctor_%j.out", cola, qos_name,
                              "00:20:00", mem_gb=mem_gb, gpu=gpu).rstrip("\n"), "",
              "# makep doctor -q: what the jobs of makep find on a node of this queue (written by core_37/doctor.py)",
              "fallos=0",
              'ok() { echo "  [ok]   $*"; }',
              'aviso() { echo "  [warn] $*"; }',
              'falla() { echo "  [FAIL] $*"; fallos=$((fallos + 1)); }',
              'hay() { command -v "$1" >/dev/null 2>&1; }',
              'orden() {  # $1 = program, $2 = FAIL or warn, $3 = what needs it',
              '    if hay "$1"; then ok "$1: $(command -v "$1")"',
              '    elif [ "$2" = FAIL ]; then falla "$1 is not there ($3)"',
              '    else aviso "$1 is not there ($3)"; fi',
              '}',
              'importa() {  # $1 = python, $2... = modules',
              '    local py="$1"; shift',
              '    local faltan',
              '    faltan=$("$py" -c "import importlib.util, sys; '
              "print(' '.join(m for m in sys.argv[1:] if importlib.util.find_spec(m) is None))\" \"$@\" 2>&1) || "
              '{ falla "$py does not run: $faltan"; return; }',
              '    if [ -n "$faltan" ]; then falla "$py has no $faltan"; else ok "$py ($("$py" -V 2>&1)): $*"; fi',
              '}',
              'dado() {  # $1 = variable: did the node start this job with it? (the header has already set it if not)',
              '    local x',
              "    while IFS= read -r -d '' x; do [[ $x == \"$1\"=?* ]] && return 0; done < /proc/$$/environ",
              '    return 1',
              '}',
              'echo "makep doctor on the node $(hostname), job $SLURM_JOB_ID of the partition $SLURM_JOB_PARTITION"',
              'sin=""; for v in HOME USER; do dado $v || sin="${sin:+$sin or }$v"; done',
              'if [ -z "$HOME" ]; then falla "this node starts the jobs without HOME, and makep cannot set it (getent '
              'passwd $(id -u) gives no home): the paths with \\$HOME of the site profile do not work here. The '
              'administrators of the cluster should know it"',
              'elif [ -n "$sin" ]; then aviso "this node starts the jobs without $sin: makep sets them from the '
              'account (HOME $HOME, USER ${USER:-not found}). The administrators of the cluster should know it"',
              'else ok "the node starts the jobs with HOME ($HOME) and USER ($USER)"; fi',
              "source /etc/profile", "",
              'echo; echo "What SLURM gave to the job"',
              f'ok "${{SLURM_CPUS_ON_NODE:-?}} CPUs, and {mem_gb} GB of memory (--mem)"',
              "virtual=$(ulimit -v)",
              'if [ "$virtual" != unlimited ]; then aviso "this node limits the virtual memory of the job to '
              f'$((virtual / 1048576)) GB, and it asked for {mem_gb}. The programs with a GPU reserve more than they '
              'use, and one can stop although the memory is not full: then raise gpu_min_mem_gb (or mem_per_cpu_gb, or '
              '--mem of the job) in this queue of the site profile"; fi', "",
              'echo; echo "The folder where each job works (scratch of [site])"',
              lineas_scratch()]
    lineas += ['if touch "$SCRATCH_DIR/makep_doctor" 2>/dev/null; then',
               '    ok "the job works in $SCRATCH_DIR ($(df -h "$SCRATCH_DIR" 2>/dev/null | awk \'NR == 2 '
               '{print $4 " free"}\'))"; rm -f "$SCRATCH_DIR/makep_doctor"',
               'else falla "cannot write in $SCRATCH_DIR (scratch of [site] in the site profile)"; fi',
               'orden rsync FAIL "the jobs copy their results back with rsync"', "",
               f'echo; echo "The analyses: the module lines cuda, amber and python of {q}"',
               "(", "    fallos=0", "    module purge >/dev/null 2>&1"]
    lineas += [f"    {mods[m]}" for m in ("cuda", "amber", "python") if mods.get(m)]
    lineas += ['    orden cpptraj FAIL "module amber"',
               '    orden MMPBSA.py warn "makep submit-mmgbsa, module amber"',
               '    if hay python3; then importa python3 ' + " ".join(PY_ANALISIS) + "; "
               'else falla "python3 is not there (module python)"; fi',
               "    exit $fallos", ") || fallos=$((fallos + $?))", "",
               f'echo; echo "The dynamics (min, eq and prod): the module lines cuda and amber of {q}"',
               "(", "    fallos=0", "    module purge >/dev/null 2>&1"]
    lineas += [f"    {mods[m]}" for m in ("cuda", "amber") if mods.get(m)]
    lineas += [f'    orden {p} {"FAIL" if n == FALLA else "warn"} "{para}"' for p, n, para in programas_dinamica(cola)]
    # los módulos de Amber del nodo: desde el portal pueden no verse
    lineas += [f"    if ! hay {motor_md(cola)['programa']}; then",
               "        m=$(module -t avail 2>&1 | grep -iE '(^|/)amber' | tr '\\n' ' ')",
               '        if [ -n "$m" ]; then aviso "the modules of this node with Amber: $m(module amber = module load '
               f'<one>, in {q} of the site profile)"; fi; fi']
    if gpu:
        lineas += ['    if hay nvidia-smi && nvidia-smi -L >/dev/null 2>&1; then',
                   '        ok "GPU: $(nvidia-smi -L | head -n 1)"',
                   '    else falla "no GPU seen by nvidia-smi in this job (gpu_request of the queue)"; fi']
    lineas += ["    exit $fallos", ") || fallos=$((fallos + $?))", ""]
    lineas += [f'echo; echo "makep system: the module amber of {q} and the conda environment mol ([software])"']
    if MOL_ENV_PATH and MINIFORGE_HOME:
        lineas += ["(", "    fallos=0", "    module purge >/dev/null 2>&1", f"    {modulo_amber(cola)}",
                   f'    export MINIFORGE_HOME="{MINIFORGE_HOME}"', f'    export MOL_ENV="{MOL_ENV_PATH}"',
                   '    if source "$MINIFORGE_HOME/etc/profile.d/conda.sh" && conda activate "$MOL_ENV"; then',
                   '        importa "$MOL_ENV/bin/python" ' + " ".join(PY_MOL),
                   '        for p in tleap antechamber parmchk2 cpptraj; do orden $p FAIL "makep system build"; done',
                   '        orden packmol-memgen warn "membranes (makep system build)"',
                   '        orden MCPB.py warn "metal sites with [metals] mcpb"',
                   '    else falla "conda activate $MOL_ENV did not work ([software] miniforge and env mol)"; fi',
                   "    exit $fallos", ") || fallos=$((fallos + $?))"]
    else:
        lineas.append('aviso "no [software] miniforge or env mol in the site profile: makep system cannot run"')
    lineas += ["", 'echo; echo "Other software of the site profile"']
    if FPOCKET_ENV:
        lineas.append(f'if [ -x "{FPOCKET_ENV}/bin/mdpocket" ]; then ok "mdpocket: {FPOCKET_ENV}/bin/mdpocket"; '
                      f'else falla "there is no {FPOCKET_ENV}/bin/mdpocket ([software] fpocket_env)"; fi')
    if GAUSSIAN.get("init"):
        lineas += ["(", "    fallos=0"] + [f"    {x}" for x in GAUSSIAN["init"]]
        lineas += ['    orden g16 FAIL "the init lines of [gaussian]"', "    exit $fallos",
                   ") || fallos=$((fallos + $?))"]
    if MODULO_RESP:
        lineas += ["(", "    fallos=0", "    module purge >/dev/null 2>&1", f"    {MODULO_RESP}",
                   '    orden resp FAIL "resp_module of [software]: the RESP charges"', "    exit $fallos",
                   ") || fallos=$((fallos + $?))"]
    if ORCA.get("dir"):
        lineas.append(f'if [ -x "{ORCA["dir"]}/orca" ]; then ok "ORCA: {ORCA["dir"]}/orca"; '
                      f'else falla "there is no {ORCA["dir"]}/orca ([orca] dir)"; fi')
    if XTB.get("python"):
        lineas.append(f'importa "{XTB["python"]}" xtb')
    lineas += ["", "echo",
               'if [ $fallos -eq 0 ]; then echo "makep doctor: everything makep needs is on the nodes of this queue"',
               'else echo "makep doctor: [FAIL] lines to fix on the nodes of this queue: $fallos"; fi',
               "[ $fallos -eq 0 ]", ""]
    return "\n".join(lineas)


def imprimir(titulo, comprobaciones):
    print(f"\n{titulo}")
    for nivel, texto in comprobaciones:
        print(f"  {MARCAS[nivel]}{texto}")


def gpus_nvidia():
    """Los números de las GPUs de este ordenador según nvidia-smi -L ("GPU 0: ..."), o None si no contesta"""
    rc, texto = _salida(["nvidia-smi", "-L"])
    if rc != 0:
        return None
    return [linea.split(":")[0].split()[1] for linea in texto.splitlines() if linea.startswith("GPU ")]


def donde_con_amber(cola):
    """La función programa -> su ruta, o None, como la ve un job de la cola local: con el PATH de esta terminal detrás
    de la línea de module amber del perfil"""
    linea = cola.get("modules", {}).get("amber")
    if not linea:
        return shutil.which
    _, texto = _salida(["bash", "-c", f'{linea}\necho; echo "MAKEP_PATH=$PATH"'], timeout=60)
    path = next((x.split("=", 1)[1] for x in reversed((texto or "").splitlines()) if x.startswith("MAKEP_PATH=")), None)
    return lambda programa: shutil.which(programa, path=path)


def comprobar_local(cola, cpus_aqui=None, gpus_aqui=False, que_hay=None):
    """[(nivel, texto)] de la cola del modo local frente a este ordenador: sus CPUs (cpus_per_node, no más de las
    que hay), sus GPUs (gpus, las que da nvidia-smi -L; sin ellas, la dinámica en CPUs si md_engine lo dice) y los
    programas de la dinámica (programas_dinamica: los jobs corren aquí, con este entorno). gpus_aqui: la lista de
    gpus_nvidia (False: mirarla). que_hay: dónde está una orden (donde_con_amber)"""
    from modulos.config import motor_md
    res = []
    cpus_aqui = cpus_aqui or os.cpu_count() or 1
    cpus = cola.get("max_cpus", cpus_aqui)
    if cpus > cpus_aqui:
        res.append((FALLA, f"cpus_per_node = {cpus} and this computer has {cpus_aqui} CPUs: a job that asks for "
                           "more than it has waits for ever"))
    else:
        res.append((OK, f"{cpus} of the {cpus_aqui} CPUs of this computer for the jobs of makep (cpus_per_node)"))
    gpus = cola.get("gpus", [])
    hay = gpus_nvidia() if gpus_aqui is False else gpus_aqui
    if not gpus and motor_md(cola)["gpu"]:
        res.append((AVISO, "no gpus in the queue: the equilibration and the production run pmemd.cuda on a GPU and "
                           "cannot run here. On the CPUs: md_engine = pmemd.MPI or sander.MPI in the [queue]"))
    elif not gpus:
        res.append((OK, f"the equilibration and the production run {motor_md(cola)['orden']} on the CPUs "
                        "(md_engine)"))
    elif hay is None:
        res.append((FALLA, f"gpus = {' '.join(gpus)} and nvidia-smi does not answer: no GPU is seen here"))
    elif any(g not in hay for g in gpus):
        res.append((FALLA, f"gpus = {' '.join(gpus)} and nvidia-smi -L has {' '.join(hay) or 'none'}: give the "
                           "numbers of GPUs that are there"))
    else:
        res.append((OK, f"GPU {', '.join(gpus)} for the jobs of makep (one job each), of the {len(hay)} of nvidia-smi"))
    que_hay = que_hay or donde_con_amber(cola)
    for programa, nivel, para in programas_dinamica(cola):
        donde = que_hay(programa)
        res.append((OK, f"{programa}: {donde}") if donde else (nivel, f"{programa} is not in the PATH ({para})"))
    return res


def main(argv=None):
    ap = argparse.ArgumentParser(prog="makep doctor", description=(
        "What makep needs on this cluster and what is missing: the site profile, this machine, the queues against "
        "SLURM and the software of the jobs. It changes nothing. With -q, also a short job in that queue that checks "
        "the nodes (modules, Amber, Python, scratch): its report in makep_doctor_<job id>.out. It ends with 1 if "
        "something has to be fixed (the [FAIL] lines)"))
    ap.add_argument("-q", "--queue", help="also send the job that checks the nodes of this queue")
    ap.add_argument("--qos", help="the QOS of that job (default: default_qos of the site profile)")
    ap.add_argument("--gpu", action="store_true", help="that job asks for a GPU and checks it with nvidia-smi")
    args = ap.parse_args(argv)
    if args.gpu and not args.queue:
        ap.error("--gpu goes with -q <queue>")
    print(f"makep doctor: the code in {RAIZ}")
    try:
        perfil = sitio.ruta_perfil()
        cargado = sitio.cargar(perfil)
    except sitio.ErrorPerfil as e:
        imprimir("The site profile", [(FALLA, str(e))])
        ruta = comprobar_ruta()  # no depende del perfil: en la misma vuelta
        if ruta:
            imprimir("makep", ruta)
        print("\nmakep doctor: fix the site profile first (sites/example.conf has every key with what it does)")
        return 1
    elegido = os.environ.get("MAKEP_SITE", "").strip()
    fallos = []

    def parte(titulo, comprobaciones):
        imprimir(titulo, comprobaciones)
        fallos.extend(c for c in comprobaciones if c[0] == FALLA)

    como = f"MAKEP_SITE={elegido}" if elegido else "MAKEP_SITE is not set: the one of sites/default"
    from modulos.config import QOS_DEFECTO, QUEUES, cola_ejemplo, comprobar_jobs
    en_local = cargado["PLANIFICADOR"] == "local"
    # lo del perfil que solo se ve con los jobs de makep (default <job> de una cola), lo que queda por rellenar y, con
    # SLURM, los módulos (en el modo local los jobs tienen el PATH del terminal: comprobar_local)
    parte("The site profile", [(OK, f"{perfil}: {cargado['NOMBRE_SITIO'] or 'no name'} ({como})")]
          + [(FALLA, e.split(": ", 1)[1]) for e in comprobar_jobs() if e.startswith("the site profile ")]
          + comprobar_pendientes(perfil) + ([] if en_local else comprobar_modulos(QUEUES)))
    parte("This machine (where makep runs)", comprobar_maquina(cargado))
    import utils
    parte("makep", comprobar_ruta() + [(OK, f"the fingerprint of the code: {utils.huella_makep(str(RAIZ))}")]
          + comprobar_registro() + comprobar_velocidades()
          + comprobar_scratch())
    if en_local:
        parte("The queue of this computer (scheduler = local)", comprobar_local(next(iter(QUEUES.values()))))
    else:
        rc, sinfo = _salida(["sinfo", "-h", "-N", "-o", "%N|%P|%c|%G|%l"])
        rc_q, qos = _salida(["sacctmgr", "-n", "-P", "show", "qos", "format=name"])
        qos_slurm = set(qos.split()) if rc_q == 0 else None
        colas = comprobar_colas(QUEUES, sinfo if rc == 0 else None, qos_slurm, QOS_DEFECTO)
        if qos_slurm is None and any(c.get("qos") for c in QUEUES.values()):
            colas.append((AVISO, "sacctmgr did not answer: the QOS names of the profile are not checked"))
        colas += comprobar_cuenta(cargado["ACCOUNT"], cuentas_usuario())
        if rc == 0:
            con_gpu = {p for p, nodos in leer_sinfo(sinfo).items() if any(g for _, g, _ in nodos.values())}
            colas += comprobar_envios({k: c for k, c in QUEUES.items() if c["name"] in leer_sinfo(sinfo)}, con_gpu,
                                      QOS_DEFECTO, qos=qos_cuenta())
        parte("The queues of the site profile against SLURM", colas)
    parte("The software of the jobs (as seen from here)", comprobar_software())
    if args.queue:
        fallos += enviar_job(args)
    print()
    if fallos:
        print(f"makep doctor: [FAIL] lines to fix: {len(fallos)}")
    else:
        # los nodos solo los ve el job de -q: con SLURM falta ese paso (en el modo local ya se ha mirado todo)
        print("makep doctor: nothing to fix here" + (
            "" if args.queue or en_local else f". The next step, still to do: makep doctor -q {cola_ejemplo()} (a "
                                              "short job that checks the nodes of that queue)"))
    return 1 if fallos else 0


def enviar_job(args):
    """Escribe makep_doctor.sh y lo envía a la cola de -q -> [(FALLA, texto)] si no se puede"""
    from modulos.config import QOS_DEFECTO, cola_pedida, nombre_qos
    from modulos.proyecto import sbatch
    cola, error = cola_pedida(args.queue, "doctor")
    if error:
        imprimir("The job that checks the nodes", [(FALLA, error)])
        return [(FALLA, error)]
    qos = args.qos or QOS_DEFECTO
    if (cola.get("qos") or {}) and qos not in cola["qos"]:
        error = f"--qos {qos}: the queue has {', '.join(cola['qos'])}"
        imprimir("The job that checks the nodes", [(FALLA, error)])
        return [(FALLA, error)]
    with open(GUION, "w") as f:
        f.write(guion_nodo(cola, nombre_qos(cola, qos), args.gpu))
    os.chmod(GUION, 0o755)
    job, error = sbatch(GUION, apuntar=False)
    if error:
        texto = f"sbatch {GUION} did not work: {error}"
        imprimir("The job that checks the nodes", [(FALLA, texto)])
        return [(FALLA, texto)]
    texto = f"job {job} in {cola['name']}: its report in makep_doctor_{job}.out when it ends (cat it)"
    imprimir("The job that checks the nodes", [(OK, texto)])
    return []


if __name__ == "__main__":
    sys.exit(main())
