#!/usr/bin/env python3
# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later
"""makep site: el perfil de sitio que se usa (sin acción) y uno nuevo para este cluster (init), G4 de la publicación.

makep site: cuál es (MAKEP_SITE o el de por defecto), de qué fichero, su host y sus colas, y los que hay en sites/.

makep site init <nombre>: escribe sites/<nombre>.conf (o --output) desde lo que dice SLURM: una cola por partición de
sinfo (sus nodos, las CPUs del nodo mayor, el límite de tiempo, gpu_request si sus nodos tienen GPUs, la de por
defecto primero en auto_priority), mem_per_cpu_gb del DefMemPerCPU de scontrol, host esta máquina, y lo que encuentra
aquí: la línea de cada módulo (module -t avail amber y cuda, el marcado por defecto o la última versión) y conda con
sus entornos (makep, el de environment.yml, o mol; fpocket). Lo que no puede saber (QOS, grupo, usuarios, la línea de
python de los nodos, Gaussian) va comentado con "FILL IN". Nunca pisa un perfil: con uno de ese nombre, se para.
Después: MAKEP_SITE=<nombre> en ~/.bashrc y makep doctor (y makep doctor -q <cola>).

makep site speeds: la velocidad medida de la dinámica por cola, nodo y GPU (modulos/rendimiento.py), lo que usan
makep prod y la equilibración y el gpu_speed que se puede escribir en el perfil.

makep site init <nombre> --local: el perfil del modo local (scheduler = local): los jobs en este ordenador, sin
SLURM. Una cola, este ordenador, con sus CPUs (os.cpu_count) y sus GPUs (nvidia-smi -L), la línea de Amber (el
amber.sh de AMBERHOME, o nada si ya está en el PATH) y conda con sus entornos, como arriba.

Como makep doctor, makep.bash lo llama sin make y en cualquier máquina: es lo primero en un cluster nuevo. init corre
sin ningún perfil: nada de lo que usa importa modulos.config, que sin perfil para makep. Python 3.7 y la biblioteca
estándar."""

import sys

if sys.version_info < (3, 7):
    sys.exit("makep needs Python 3.7 or newer, and python3 here is " + sys.version.split()[0])

import argparse  # noqa: E402
import math  # noqa: E402
import os  # noqa: E402
import re  # noqa: E402
import shutil  # noqa: E402
import socket  # noqa: E402
import subprocess  # noqa: E402
from pathlib import Path  # noqa: E402

RAIZ = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(RAIZ / "core_37"))

from modulos import prueba_envio, sitio  # noqa: E402

ORDEN_SINFO = ["sinfo", "-h", "-N", "-o", "%N|%P|%c|%G|%l"]
# el entorno de conda de environment.yml (AmberTools, numpy, scipy, matplotlib, pdb2pqr, PROPKA), o el mol del clúster
# de origen
ENTORNOS_MOL = ("makep", "mol")
CONDAS = ("miniforge3", "mambaforge", "miniconda3", "anaconda3")
# el entorno que hace makep install (install.sh), en esta copia de makep, y el fichero que dice con qué conda
INSTALADO = RAIZ / "env"
CONDA_INSTALADO = "makep_conda"
ANCHO = 100  # las líneas de la lista de nodos
# gpu_speed de una cola con GPUs, comentado: hasta que hay bloques medidos (modulos/rendimiento.py)
GPU_SPEED = ["# how fast its GPUs run the dynamics compared with the estimate of makep, for the time of a block",
             "# until 5 blocks are measured on its nodes (then makep site speeds tells it). Without it, 1",
             "# gpu_speed = 1"]


def _salida(orden, timeout=30):
    """(código de salida, stdout) de una orden; (None, "") si no se puede ejecutar o no contesta"""
    try:
        r = subprocess.run(orden, capture_output=True, text=True, timeout=timeout)
    except (OSError, subprocess.TimeoutExpired):
        return None, ""
    return r.returncode, r.stdout


def particiones_sinfo(texto):
    """La salida de sinfo -h -N -o %N|%P|%c|%G|%l -> [{"name", "default", "nodes", "cpus", "gpus", "limit"}] en el
    orden de sinfo (la de por defecto, con su * en sinfo, primero)"""
    partes = {}
    for linea in texto.splitlines():
        c = linea.strip().split("|")
        if len(c) < 5 or not c[0] or not c[1]:
            continue
        nombre = c[1].rstrip("*")
        p = partes.setdefault(nombre, {"name": nombre, "default": False, "nodes": [], "cpus": 0, "gpus": 0,
                                       "limit": c[4]})
        p["default"] = p["default"] or c[1].endswith("*")
        if c[0] not in p["nodes"]:
            p["nodes"].append(c[0])
        try:
            p["cpus"] = max(p["cpus"], int(c[2]))
        except ValueError:
            pass
        p["gpus"] = max(p["gpus"], sitio.gpus_gres(c[3]))
    return sorted(partes.values(), key=lambda p: not p["default"])


def nombre_cola(particion, usados):
    """El nombre de la sección [queue <nombre>] (el de -q) de una partición: sin .q y con solo letras, cifras, _ y -
    (gpu1_lab.q -> gpu1_lab), distinto de los de usados"""
    base = re.sub(r"[^A-Za-z0-9_-]", "_", re.sub(r"\.q$", "", particion)) or "queue"
    nombre, n = base, 2
    while nombre in usados:
        nombre, n = f"{base}{n}", n + 1
    return nombre


def elegir_modulo(texto, programa):
    """La salida de module -t avail <programa> -> (la versión a cargar, todas): la marcada por defecto ((default) o
    (D)) o la última; (None, []) si no hay"""
    versiones, defecto = [], None
    for linea in texto.splitlines():
        x = linea.strip()
        limpio = re.sub(r"\s*\((default|D)\)$", "", x)
        if not re.fullmatch(re.escape(programa) + r"/[^\s/]\S*", limpio) or limpio.endswith("/"):
            continue
        versiones.append(limpio)
        if limpio != x:
            defecto = limpio

    def clave(v):
        return [(0, int(t), "") if t.isdigit() else (1, 0, t) for t in re.split(r"(\d+)", v)]
    versiones = sorted(set(versiones), key=clave)
    return (defecto or (versiones[-1] if versiones else None)), versiones


def modulos_aqui(programas):
    """{programa: (versión, todas)} de module -t avail en esta máquina (Lmod y Environment Modules escriben en
    stderr)"""
    res = {}
    for programa in programas:
        rc, texto = _salida(["bash", "-lc", f"module -t avail {programa} 2>&1"])
        res[programa] = elegir_modulo(texto or "", programa) if rc is not None else (None, [])
    return res


def _con_home(ruta):
    """/home/ana/miniforge3 -> $HOME/miniforge3 (el perfil vale para cualquier cuenta del grupo). El entorno de makep
    install y su conda, con su ruta entera: son los mismos para todas las cuentas"""
    casa = os.path.expanduser("~")
    if ruta in (str(INSTALADO), conda_instalado()):
        return ruta
    return "$HOME" + ruta[len(casa):] if casa not in ("", "/") and (ruta == casa or ruta.startswith(casa + "/")) \
        else ruta


def conda_instalado():
    """La carpeta del conda con el que makep install hizo su entorno, o None"""
    try:
        return (INSTALADO / CONDA_INSTALADO).read_text().strip() or None
    except OSError:
        return None


def _entornos_de(conda):
    """Las carpetas de los entornos que se ven: los de envs/ de ese conda y los que apunta conda en
    ~/.conda/environments.txt (con envs_dirs en .condarc, un cluster los guarda en otro disco)"""
    envs = os.path.join(conda, "envs")
    res = [os.path.join(envs, e) for e in sorted(os.listdir(envs))] if os.path.isdir(envs) else []
    try:
        with open(os.path.expanduser("~/.conda/environments.txt")) as f:
            res += [x.strip() for x in f if x.strip() and x.strip() not in res]
    except OSError:
        pass
    return res


def conda_aqui():
    """(carpeta de conda, {nombre del entorno en el perfil: su carpeta}) de esta cuenta. Primero, el entorno de makep
    install, que lo tiene todo. Si no, el conda de CONDA_EXE o el primero de CONDAS en el home con
    etc/profile.d/conda.sh, y de sus entornos (_entornos_de) el mol (makep de environment.yml, o mol) y fpocket"""
    base = conda_instalado()
    if base and (INSTALADO / "bin" / "python").is_file():
        entornos = {"mol": str(INSTALADO)}
        if (INSTALADO / "bin" / "mdpocket").is_file():
            entornos["fpocket_env"] = str(INSTALADO)
        if (INSTALADO / "bin" / "sander").is_file():
            entornos["ambertools"] = str(INSTALADO)
        return base, entornos
    candidatas = []
    if os.environ.get("CONDA_EXE"):
        candidatas.append(str(Path(os.environ["CONDA_EXE"]).resolve().parents[1]))
    candidatas += [os.path.join(os.path.expanduser("~"), c) for c in CONDAS]
    conda = next((c for c in candidatas if os.path.isfile(os.path.join(c, "etc", "profile.d", "conda.sh"))), None)
    if not conda:
        return None, {}
    entornos = {}
    todos = _entornos_de(conda)
    mol = next((e for nombre in ENTORNOS_MOL for e in todos
                if os.path.basename(e) == nombre and os.path.isfile(os.path.join(e, "bin", "python"))), None)
    if mol:
        entornos["mol"] = mol
    # el de makep lo trae (environment.yml); si no, uno que se llame fpocket
    fpocket = next((e for e in [mol or ""] + [e for e in todos if "fpocket" in os.path.basename(e)]
                    if os.path.isfile(os.path.join(e, "bin", "mdpocket"))), None)
    if fpocket:
        entornos["fpocket_env"] = fpocket
    return conda, entornos


def _activar(conda, entorno):
    """La línea que activa un entorno de conda en un job"""
    return f'source "{_con_home(conda)}/etc/profile.d/conda.sh" && conda activate "{_con_home(entorno)}"'


def mem_por_cpu(texto):
    """GB por CPU que da SLURM a un job sin --mem: el DefMemPerCPU (MB) de scontrol show config, redondeado arriba
    (makep nunca pide menos); None si no lo da (DefMemPerNode, UNLIMITED)"""
    m = re.search(r"^\s*DefMemPerCPU\s*=\s*(\d+)", texto or "", re.M)
    return max(1, math.ceil(int(m.group(1)) / 1024)) if m else None


def mem_particiones(texto):
    """{partición: GB por CPU} de scontrol show partition, de las que dicen el suyo (DefMemPerCPU, en MB), redondeado
    abajo: por encima de MaxMemPerCPU, que suele ser el mismo, SLURM cobra más CPUs"""
    res = {}
    for bloque in re.split(r"(?m)^(?=PartitionName=)", texto or ""):
        nombre = re.match(r"PartitionName=(\S+)", bloque)
        mem = re.search(r"\bDefMemPerCPU=(\d+)", bloque)
        if nombre and mem and int(mem.group(1)) >= 11:
            res[nombre.group(1)] = math.floor(int(mem.group(1)) / 10.24) / 100
    return res


def host_entrada(nombre):
    """login2 -> login*: un cluster con varios nodos de entrada reparte a la gente entre ellos, y con uno solo escrito
    makep no iba en los demás"""
    corto, punto, dominio = nombre.partition(".")
    patron = re.sub(r"\d+$", "*", corto)
    return nombre if patron == "*" else patron + punto + dominio


def _limite(p):
    """El --time más largo de una partición de sinfo, o None si no tiene"""
    return p["limit"] if p["limit"].lower() not in ("infinite", "unlimited", "n/a", "") else None


def niveles_qos(nombres, datos):
    """({nivel: QOS}, [los demás]) de los QOS que valen en una partición: normal, el de más prioridad, y low, el que lo
    lleva en el nombre o tiene menos. datos: los de doctor.qos_slurm"""
    def prioridad(n):
        return datos.get(n, {}).get("prioridad", 0)

    def bajo(n):
        return "low" in n.lower()
    orden = sorted(nombres, key=lambda n: (bajo(n), -prioridad(n)))
    niveles = {"normal": orden[0]}
    otro = next((n for n in orden[1:] if bajo(n)), orden[-1])
    if bajo(otro) and otro != orden[0] or prioridad(otro) < prioridad(orden[0]):
        niveles["low"] = otro
    return niveles, [n for n in orden if n not in niveles.values()]


def _forma(p, gpu, qos=None):
    """(los argumentos de guion_minimo con los que SLURM acepta un job pequeño en esa partición, o None si no lo
    acepta o no se sabe, lo que contestó prueba_envio.probar)"""
    forma = {"qos": qos} if qos else {}
    dicho = prueba_envio.probar(prueba_envio.guion_minimo(p["name"], gpu, **forma))
    if dicho[0] is False and not prueba_envio.sin_acceso(dicho[1]) and not prueba_envio.SIN_QOS.search(dicho[1]):
        tareas = dict(forma, cpus=1, tareas=2)
        if prueba_envio.probar(prueba_envio.guion_minimo(p["name"], gpu, **tareas))[0]:
            return tareas, (True, "")
    return (forma if dicho[0] else None), dicho


def probar_particiones(particiones, todas=False, qos=None):
    """(las que valen, [(nombre, motivo)] de las que esta cuenta no puede usar), según sbatch --test-only
    (prueba_envio: no envía nada). Apunta en cada una lo que hay que escribir en su cola: cpus_as si solo acepta las
    CPUs como tareas, qos (los de la cuenta que valen) si no acepta un job sin QOS, rechazo si no acepta un job pequeño
    de ninguna forma, y limite_qos si no acepta el tiempo de la partición sino uno menor. todas: sin quitar ninguna
    (--partitions). qos: {partición: [los QOS de la cuenta]} (doctor.qos_cuenta). Sin sbatch, las de sinfo tal cual"""
    valen, fuera = [], []
    for p in particiones:
        gpu = "--gres=gpu:1" if p["gpus"] else None
        forma, (bien, motivo) = _forma(p, gpu)
        if bien is None:
            return particiones, []
        if bien is False and prueba_envio.sin_acceso(motivo) and not todas:
            fuera.append((p["name"], motivo))
            continue
        if bien is False and prueba_envio.SIN_QOS.search(motivo):
            con = {q: _forma(p, gpu, q)[0] for q in (qos or {}).get(p["name"]) or (qos or {}).get("") or []}
            p["qos"] = [q for q in con if con[q]]
            forma = con[p["qos"][0]] if p["qos"] else None
        if forma is None:
            p["rechazo"] = motivo
        else:
            if "tareas" in forma:
                p["cpus_as"] = "tasks"
            limite = _limite(p) or "1-00:00:00"
            tiempo = prueba_envio.tiempo_aceptado(limite, lambda t, p=p, gpu=gpu, forma=forma: prueba_envio.probar(
                prueba_envio.guion_minimo(p["name"], gpu, tiempo=t, **forma))[0])
            if tiempo and tiempo != limite:
                p["limite_qos"] = tiempo
        valen.append(p)
    return (valen, fuera) if valen else (particiones, [])


def _lista_nodos(nodos, sangria="    "):
    """'nodes = a b c', partida en líneas sangradas si es larga"""
    lineas, actual = [], "nodes ="
    for n in nodos:
        if len(actual) + 1 + len(n) > ANCHO:
            lineas.append(actual)
            actual = sangria[:-1]
        actual += " " + n
    return "\n".join(lineas + [actual])


def _lineas_qos(niveles, otros, datos):
    """Las claves qos de una cola que no acepta jobs sin QOS: sus niveles, con el cupo que SLURM le da al grupo"""
    l = ["# QOS: SLURM refuses a job without one here. These are the ones of your account (sacctmgr show assoc),",
         "# with the CPUs and GPUs that each one gives to the group. normal and low are what --qos takes, and auto of",
         "# the menu tries them in this order"]
    for nivel, nombre in niveles.items():
        l.append(f"qos {nivel} = {nombre}")
        l += [f"qos {nivel} {k} = {datos[nombre][k]}" for k in ("cpus", "gpus") if datos.get(nombre, {}).get(k)]
    return l + ([f"# you also have: {' '.join(otros)}"] if otros else [])


def _nodos(n):
    return f"{n} node" + ("" if n == 1 else "s")


def texto_perfil(nombre, particiones, host=None, grupo=None, scratch=None, mem_cpu=None, modulos=None, conda=None,
                 entornos=None, elegir=None, cuentas=None, datos_qos=None):
    """El texto del perfil nuevo: [site], una [queue] por partición y [software]; lo que no se sabe, comentado con
    FILL IN. elegir: lo que va en MAKEP_SITE (su nombre en sites/ o su ruta). cuentas: las de SLURM del usuario
    (sacctmgr), para la línea comentada de account. datos_qos: los de doctor.qos_slurm"""
    modulos = modulos or {}
    entornos = entornos or {}
    py_conda = entornos.get("mol")
    l = [f"# makep site profile of {nombre}, written by makep site init from what SLURM says. Check it and fill in the",
         "# lines marked FILL IN. Every key with what it does: sites/example.conf. makep uses this profile when",
         f"# sites/default names it, or with MAKEP_SITE={elegir or nombre}. Then run makep doctor.",
         "", "[site]", f"name = {nombre}",
         "# the machine where makep runs (the login node), one or several, or a pattern. Without it, any"]
    l.append(f"host = {host}" if host else "# host = login*")
    l += ["# makep queues shows the jobs of the users whose name starts with group. Without it, your own jobs",
          f"group = {grupo}" if grupo else "# group = mylab",
          "# the SLURM account the jobs are charged to (sbatch --account), and the jobs of makep queues without a",
          "# group (squeue -A). Without it, the default account of each user"]
    if cuentas and len(cuentas) > 1:
        l.append(f"# your accounts in SLURM (sacctmgr show assoc): {', '.join(cuentas)}")
    l += [f"# account = {cuentas[0] if cuentas else 'mylab'}",
          "# where each job works: makep makes a folder of the job inside it and deletes it at the end. Without",
          "# it, the TMPDIR of the node (or /tmp). If SLURM gives each job a folder of its own, scratch_per_job = yes"]
    l.append(f"scratch = {scratch}" if scratch else "# scratch = /scratch/$USER")
    l.append("# GB per CPU that SLURM gives a job without --mem (DefMemPerCPU): makep never asks for less")
    if not mem_cpu and not all(p.get("mem_cpu") for p in particiones):
        l.append("# FILL IN: scontrol show config has no DefMemPerCPU (2 is the usual one)")
    l += ["# the log of makep (who submitted what, in which folder): a file (relative: in the folder of makep) or off.",
          "# Without it, ~/.makep/makep.log of each account", "# log = makep_program.log",
          f"mem_per_cpu_gb = {mem_cpu or 2}",
          "# GB of --mem of a job with a GPU, at least (pmemd.cuda needs about 10)", "gpu_min_mem_gb = 10", "",
          "# Who can use makep (user names). Without it, everyone", "# [users]", "# allowed = alice bob", ""]
    niveles = {p["name"]: niveles_qos(p["qos"], datos_qos or {}) for p in particiones if p.get("qos")}
    if niveles:
        l[l.index("[site]") + 1:l.index("[site]") + 1] = [
            "# the QOS level of a command without --qos (the levels are in each queue)",
            f"default_qos = {'low' if all('low' in n for n, _ in niveles.values()) else 'normal'}"]
    usados = set()
    for i, p in enumerate(particiones, 1):
        q = nombre_cola(p["name"], usados)
        usados.add(q)
        gpus = f", {p['gpus']} GPUs" if p["gpus"] else ", no GPUs"
        l += [f"# {_nodos(len(p['nodes']))} of up to {p['cpus']} CPUs{gpus} (sinfo)" + (
              ". The default partition" if p["default"] else ""),
              f"[queue {q}]", f"partition = {p['name']}", f"description = partition {p['name']}",
              "# the order in which auto of the menu tries the queues: the lowest number first",
              f"auto_priority = {i}", _lista_nodos(p["nodes"])]
        l += _lineas_qos(*niveles[p["name"]], datos_qos or {}) if p["name"] in niveles else [
              "# QOS: without qos keys the jobs ask for none and SLURM gives the one of the account. With levels",
              "# (any names: what --qos takes. auto of the menu tries them in this order, the first one whose quota",
              "# has room for the job, else the last):",
              "#   qos normal = <its name in SLURM>", "#   qos normal cpus = <CPUs it gives to the group>",
              "#   qos normal gpus = <GPUs it gives to the group>", "#   qos low = ..."]
        l += ["# the line that loads each program on the nodes (amber: the same version for every step of a project)"]
        for programa in ("cuda", "amber"):
            if programa == "cuda" and not p["gpus"]:
                continue
            version, todas = modulos.get(programa) or (None, [])
            if version:
                if len(todas) > 1:
                    l.append(f"# module avail {programa}: {' '.join(todas)}")
                l.append(f"module {programa} = module load {version}")
            elif programa == "amber" and entornos.get("ambertools"):
                l += ["# module avail found no amber here: AmberTools, from the environment of makep. It has no",
                      "# pmemd: the dynamics need the Amber of the cluster (module amber = module load",
                      "# amber/<version>: makep doctor -q lists the ones that the nodes of a queue have), or",
                      "# md_engine = sander on the CPUs, which is slow",
                      f"module amber = {_activar(conda, entornos['ambertools'])}"]
            else:
                l += [f"# FILL IN: module avail found no {programa} here" + (
                          " (makep doctor -q lists the ones of the nodes)" if programa == "amber" else ""),
                      f"# module {programa} = module load {programa}/<version>"]
        if py_conda:
            l.append(f"module python = {_activar(conda, py_conda)}")
        else:
            l += ["# FILL IN: the line that gives the analyses a python3 with numpy, scipy and matplotlib (the conda",
                  "# environment of makep install)",
                  "# module python = source \"$HOME/miniforge3/etc/profile.d/conda.sh\" && conda activate makep"]
        if p["gpus"]:
            l += ["# how a job asks for its GPU", "gpu_request = --gres=gpu:1",
                  "# nodes whose GPUs fail: the jobs with a GPU do not go there", "gpu_exclude ="] + GPU_SPEED
        else:
            l += ["# no GPUs: the analyses run here. The equilibration and the production too, on the CPUs, with",
                  "# md_engine = pmemd.MPI or sander.MPI (and md_cpus = <MPI processes>, 16 without it)"]
        if p.get("rechazo"):
            l += [f"# FILL IN: sbatch --test-only refuses a small job in this partition: {p['rechazo']}"]
        if p.get("cpus_as"):
            l += ["# SLURM refuses --ntasks=1 --cpus-per-task=2 here and takes the same CPUs as tasks",
                  f"cpus_as = {p['cpus_as']}"]
        if p.get("mem_cpu"):
            l += ["# the GB per CPU of this partition (its DefMemPerCPU). makep asks for this or for what each job",
                  "# needs, the bigger one. If the jobs of this queue run out of memory, raise it",
                  f"mem_per_cpu_gb = {p['mem_cpu']:g}"]
        l += ["# more #SBATCH options for every job of this queue (the account to charge, a constraint...), one",
              "# per line", "sbatch_extra ="]
        limite = p.get("limite_qos") or _limite(p)
        porque = "" if limite else ": it has none, so the longest makep asks for (FILL IN)"
        if p.get("limite_qos"):
            porque = f": it says {p['limit']}, but SLURM refuses more than this (a limit of the QOS)"
        l += ["# the longest --time of the partition" + porque,
              f"time_limit = {limite or '1-00:00:00'}", "# CPUs of each node (every job asks for one node)",
              f"cpus_per_node = {p['cpus']}", ""]
    l += ["[software]", "# conda (Miniforge) of the jobs that activate an environment"]
    l += [f"miniforge = {_con_home(conda)}"] if conda else ["# FILL IN: no conda found in this account",
                                                            "# miniforge = $HOME/miniforge3"]
    l.append("# the environment of makep system: pdb2pqr and PROPKA (environment.yml has them)")
    l += [f"env mol = {_con_home(entornos['mol'])}"] if entornos.get("mol") else [
        "# FILL IN: no environment makep or mol found (makep install makes it)",
        "# env mol = $HOME/miniforge3/envs/makep"]
    l.append("# the conda environment with fpocket 4 (mdpocket) of makep submit-pockets")
    l.append(f"fpocket_env = {_con_home(entornos['fpocket_env'])}" if entornos.get("fpocket_env") else
             "# fpocket_env = $HOME/miniforge3/envs/fpocket")
    l += ["", "# Gaussian for the RESP charges of the ligands and the QM models of the metal sites. Optional:",
          "# without it, the ligands take AM1-BCC charges (bcc), and resp or qm = gaussian is an error. The bash",
          "# lines that prepare it, and the CPUs, memory and time of its jobs (all four keys)",
          "# [gaussian]", "# init =", "#     export g16root=/opt/gaussian",
          '#     source "$g16root/g16/bsd/g16.profile"',
          "# cpus = 16", "# mem_gb = 32", "# time = 1-00:00:00", ""]
    return "\n".join(l)


def amber_aqui(conda=None, entornos=None):
    """(la línea de "module amber" de un perfil local, o None, y lo que se ve aquí): el amber.sh de AMBERHOME, nada si
    Amber ya está en el PATH de esta terminal (lo heredan los jobs), o el AmberTools del entorno de makep install"""
    casa = os.environ.get("AMBERHOME", "")
    if casa and os.path.isfile(os.path.join(casa, "amber.sh")):
        return f'source "{_con_home(casa)}/amber.sh"', f"AMBERHOME={casa}"
    for programa in ("pmemd.cuda", "pmemd", "sander"):
        ruta = shutil.which(programa)
        if ruta:
            return None, f"{programa} in the PATH ({os.path.dirname(ruta)})"
    if (entornos or {}).get("ambertools"):
        return _activar(conda, entornos["ambertools"]), "AmberTools, in the environment of makep"
    return None, None


# Los programas de la dinámica que makep site init --local busca aquí (motores_propuestos)
PROGRAMAS_DINAMICA = ("pmemd.cuda", "pmemd.MPI", "sander.MPI", "pmemd", "sander", "mpirun")


def programas_aqui():
    """Los de PROGRAMAS_DINAMICA que hay aquí: en el PATH, en $AMBERHOME/bin o en el entorno de makep install"""
    casas = [os.environ.get("AMBERHOME", ""), str(INSTALADO)]
    return {p for p in PROGRAMAS_DINAMICA
            if shutil.which(p) or any(c and os.access(os.path.join(c, "bin", p), os.X_OK) for c in casas)}


def motores_propuestos(gpus, programas):
    """(md_engine, min_engine) del perfil local, None el de por defecto (pmemd.cuda, sander.MPI). Sin GPUs, la
    dinámica en las CPUs con el primero que hay de pmemd.MPI y sander.MPI (con mpirun), pmemd y sander (sander, si no
    se ve ninguno: está en AmberTools). La minimización, con sander si no hay sander.MPI con mpirun"""
    programas = set(programas or ())
    mpi = "mpirun" in programas
    md = None
    if not gpus:
        md = next((p for p in ("pmemd.MPI", "sander.MPI", "pmemd", "sander")
                   if p in programas and (mpi or not p.endswith(".MPI"))), "sander")
    return md, None if "sander.MPI" in programas and mpi else "sander"


def texto_local(nombre, cpus, gpus, host=None, amber=(None, None), conda=None, entornos=None, elegir=None,
                programas=None):
    """El texto del perfil del modo local: [site] con scheduler = local, [queue local] (este ordenador: sus CPUs, sus
    GPUs y los programas de la dinámica, motores_propuestos con programas, los que hay aquí) y [software]; lo que no
    se sabe, comentado con FILL IN"""
    entornos = entornos or {}
    linea_amber, visto = amber
    l = [f"# makep site profile of {nombre}, written by makep site init --local: makep and its jobs on this computer,",
         "# without SLURM. Check it and fill in the lines marked FILL IN. Every key with what it does:",
         "# sites/example.conf. makep uses this profile when sites/default names it, or with this line in ~/.bashrc",
         "# (before the line that loads makep.bash):", f"#     export MAKEP_SITE={elegir or nombre}",
         "# Then run makep doctor.", "", "[site]",
         f"name = {nombre}",
         "# the jobs run on this computer: each one when the jobs it waits for have ended and it fits in the CPUs and",
         "# GPUs of the queue (makep queues shows them, makep cancel stops them)", "scheduler = local",
         "# the machine where makep runs. Without it, any"]
    l.append(f"host = {host}" if host else "# host = mycomputer")
    l += ["# where each job works: makep makes a folder of the job inside it and deletes it at the end. Without it,",
          "# the TMPDIR of the terminal (or /tmp)", "# scratch = /tmp",
          "# the log of makep (who submitted what, in which folder): a file (relative: in the folder of makep) or off.",
          "# Without it, ~/.makep/makep.log", "# log = makep_program.log", "", "[queue local]",
          "description = this computer",
          f"# the CPUs that the jobs of makep use at the same time (this computer has {os.cpu_count() or 1})",
          f"cpus_per_node = {cpus}",
          "# the GPUs of the jobs of makep, one job each: their numbers in nvidia-smi -L (CUDA_VISIBLE_DEVICES)"]
    l += [f"gpus = {' '.join(gpus)}"] if gpus else [
        "# none: nvidia-smi found no GPU here (the equilibration and the production run on the CPUs, below)",
        "# gpus = 0"]
    md, minimo = motores_propuestos(gpus, programas)
    l += ["# the program of the equilibration and the production: pmemd.cuda on a GPU (the default), or on the",
          "# CPUs pmemd.MPI or sander.MPI (md_cpus processes of mpirun), pmemd or sander (one CPU)"]
    l.append(f"md_engine = {md}" if md else "# md_engine = pmemd.cuda")
    if gpus and md in (None, "pmemd.cuda"):
        l += GPU_SPEED
    if md and md.endswith(".MPI"):
        l += [f"# the MPI processes of md_engine (without it, {min(16, cpus)})", f"# md_cpus = {min(16, cpus)}"]
    l += ["# the program of the minimization: sander.MPI with mpirun (the default) or sander (one CPU)",
          f"min_engine = {minimo}" if minimo else "# min_engine = sander.MPI"]
    l.append("# the line that loads Amber in a job. Without it, the job takes it from the PATH of the terminal")
    if linea_amber:
        l.append(f"module amber = {linea_amber}")
    elif visto:
        l.append(f"# (found here: {visto})")
    else:
        l += ["# FILL IN: no Amber found here (AMBERHOME, or pmemd.cuda, pmemd or sander in the PATH)",
              '# module amber = source "/opt/amber24/amber.sh"']
    if entornos.get("mol"):
        l.append(f"module python = {_activar(conda, entornos['mol'])}")
    else:
        l += ["# FILL IN: the line that gives the analyses a python3 with numpy, scipy and matplotlib (the conda",
              "# environment of makep install)",
              "# module python = source \"$HOME/miniforge3/etc/profile.d/conda.sh\" && conda activate makep"]
    l += ["", "[software]", "# conda (Miniforge) of the jobs that activate an environment"]
    l += [f"miniforge = {_con_home(conda)}"] if conda else ["# FILL IN: no conda found in this account",
                                                            "# miniforge = $HOME/miniforge3"]
    l.append("# the environment of makep system: pdb2pqr and PROPKA (environment.yml has them)")
    l += [f"env mol = {_con_home(entornos['mol'])}"] if entornos.get("mol") else [
        "# FILL IN: no environment makep or mol found (makep install makes it)",
        "# env mol = $HOME/miniforge3/envs/makep"]
    l.append("# the conda environment with fpocket 4 (mdpocket) of makep submit-pockets")
    l.append(f"fpocket_env = {_con_home(entornos['fpocket_env'])}" if entornos.get("fpocket_env") else
             "# fpocket_env = $HOME/miniforge3/envs/fpocket")
    return "\n".join(l) + "\n"


def comprobar_texto(texto):
    """None si el texto es un perfil que makep lee (sitio.cargar), o el error"""
    with sitio.carpeta_temporal() as d:
        prueba = os.path.join(d, "nuevo.conf")
        with open(prueba, "w") as f:
            f.write(texto)
        try:
            sitio.cargar(prueba)
        except sitio.ErrorPerfil as e:
            return str(e).replace(prueba, "the profile")
    return None


def destino(nombre, salida=None):
    """El fichero del perfil nuevo: --output, o sites/<nombre>.conf de la instalación (./<nombre>.conf si sites/ no
    se puede escribir)"""
    if salida:
        return Path(os.path.abspath(os.path.expanduser(salida)))
    if os.access(sitio.CARPETA, os.W_OK):
        return sitio.CARPETA / f"{nombre}.conf"
    return Path(os.path.abspath(f"{nombre}.conf"))


# lo que escribe makep site init en sites/default si no está, con el nombre del perfil nuevo detrás
CABECERA_DEFECTO = ("# The site profile of this copy of makep when MAKEP_SITE is not set: the name of one of this "
                    "folder (without .conf)\n# or the absolute path of one. makep site init <name> writes this file "
                    "when it is not here. MAKEP_SITE=<name> (in\n# ~/.bashrc, before the line that loads makep.bash) "
                    "chooses another for one user.\n")


def poner_defecto(elegir):
    """Escribe sites/default con elegir (el nombre del perfil nuevo o su ruta) si no está y se puede: el perfil de esta
    copia de makep sin MAKEP_SITE. True si lo escribió ("x": nunca pisa el que hay)"""
    ruta = sitio.CARPETA / sitio.FICHERO_DEFECTO
    try:
        with open(ruta, "x") as f:
            f.write(CABECERA_DEFECTO + elegir + "\n")
    except OSError:
        return False
    return True


def siguiente(elegir, doctor):
    """Las líneas del final de makep site init: el perfil nuevo ya es el de por defecto (sites/default) o, si no, cómo
    elegirlo con MAKEP_SITE; y luego makep doctor"""
    if poner_defecto(elegir):
        return (f"It is the profile of this copy of makep now ({sitio.CARPETA / sitio.FICHERO_DEFECTO} says {elegir}): "
                f"{doctor}")
    return (f"{sitio.CARPETA / sitio.FICHERO_DEFECTO} chooses another profile. To use this one, in ~/.bashrc, before "
            f"the line that loads makep.bash:\n    export MAKEP_SITE={elegir}\nand in a new terminal: {doctor}")


def init(args):
    nombre = args.name
    if not nombre or not re.fullmatch(r"[A-Za-z0-9_-]+", nombre):
        print("makep site init <name>: a name of letters, digits, _ and - (the name of the cluster: makep site init "
              "mycluster)")
        return 1
    ruta = destino(nombre, args.output)
    if ruta.exists():
        print(f"{ruta} already exists: makep site init never overwrites a profile (another name, or --output)")
        return 1
    if args.local:
        return init_local(args, nombre, ruta)
    rc, texto = _salida(ORDEN_SINFO)
    particiones = particiones_sinfo(texto) if rc == 0 else []
    if args.partitions:
        pedidas = args.partitions.replace(",", " ").split()
        faltan = [p for p in pedidas if p not in {x["name"] for x in particiones}]
        if faltan and rc == 0:
            print(f"--partitions: SLURM has no {', '.join(faltan)} (sinfo has "
                  f"{', '.join(x['name'] for x in particiones) or 'none'})")
            return 1
        particiones = [x for x in particiones if x["name"] in pedidas]
    if not particiones:
        print("sinfo did not answer or has no partitions: makep site init reads the queues from SLURM. Start from "
              "sites/example.conf instead (makep runs on the login node of a SLURM cluster)")
        return 1
    from doctor import cuentas_usuario, qos_cuenta, qos_slurm
    particiones, fuera = probar_particiones(particiones, todas=bool(args.partitions), qos=qos_cuenta())
    _, config_slurm = _salida(["scontrol", "show", "config"])
    memorias = mem_particiones(_salida(["scontrol", "show", "partition"])[1])
    for p in particiones:
        p["mem_cpu"] = memorias.get(p["name"])
    conda, entornos = conda_aqui()
    modulos = modulos_aqui(["amber", "cuda"] if any(p["gpus"] for p in particiones) else ["amber"])
    elegir = nombre if ruta == sitio.CARPETA / f"{nombre}.conf" else str(ruta)
    texto = texto_perfil(nombre, particiones, grupo=args.group,
                         datos_qos=qos_slurm() if any(p.get("qos") for p in particiones) else None,
                         host=None if args.no_host else host_entrada(socket.gethostname()),
                         scratch=args.scratch, mem_cpu=mem_por_cpu(config_slurm), modulos=modulos, conda=conda,
                         entornos=entornos, elegir=elegir, cuentas=sorted(cuentas_usuario() or []))
    error = comprobar_texto(texto)
    if error:  # un nombre de nodo o de partición que configparser no acepta
        print(f"the profile that makep site init made is not valid ({error}): start from sites/example.conf")
        return 1
    ruta.parent.mkdir(parents=True, exist_ok=True)
    with open(ruta, "w") as f:
        f.write(texto)
    print(f"makep site init: {ruta}, with {len(particiones)} queues from sinfo:")
    for p in particiones:
        print(f"  {p['name']}: {_nodos(len(p['nodes']))} of up to {p['cpus']} CPUs and {p['gpus'] or 'no'} GPUs, "
              f"--time up to {p['limit']}")
    if fuera:
        print("Left out, because your account cannot use them (sbatch --test-only): " + ", ".join(n for n, _ in fuera)
              + ". --partitions writes the ones you say")
    pendientes = texto.split("[site]", 1)[1].count("FILL IN")
    if pendientes:
        print(f"Fill in the lines marked FILL IN ({pendientes}), and check the rest.")
    print(siguiente(elegir, "makep doctor, then makep doctor -q <queue> (--gpu in a queue with GPUs)"))
    return 0


def init_local(args, nombre, ruta):
    """makep site init <nombre> --local: el perfil de este ordenador, sin SLURM"""
    from doctor import gpus_nvidia
    gpus = gpus_nvidia() or []
    conda, entornos = conda_aqui()
    elegir = nombre if ruta == sitio.CARPETA / f"{nombre}.conf" else str(ruta)
    cpus = os.cpu_count() or 1
    programas = programas_aqui()
    texto = texto_local(nombre, cpus, gpus, host=None if args.no_host else socket.gethostname(),
                        amber=amber_aqui(conda, entornos),
                        conda=conda, entornos=entornos, elegir=elegir, programas=programas)
    error = comprobar_texto(texto)
    if error:
        print(f"the profile that makep site init made is not valid ({error}): start from sites/example.conf")
        return 1
    ruta.parent.mkdir(parents=True, exist_ok=True)
    with open(ruta, "w") as f:
        f.write(texto)
    print(f"makep site init --local: {ruta}, the jobs on this computer with its {cpus} CPUs and "
          + (f"GPU {', '.join(gpus)}" if gpus else "no GPU (nvidia-smi found none): the equilibration and the "
             f"production with md_engine = {motores_propuestos(gpus, programas)[0]} on the CPUs"))
    pendientes = texto.split("[site]", 1)[1].count("FILL IN")
    if pendientes:
        print(f"Fill in the lines marked FILL IN ({pendientes}), and check the rest.")
    print(siguiente(elegir, "makep doctor, then makep doctor -q local (--gpu with a GPU)"))
    return 0


def mostrar():
    """makep site: el perfil que se usa, de qué fichero y cómo se eligió, su host y sus colas, y los de sites/"""
    elegido = os.environ.get("MAKEP_SITE", "").strip()
    hay = sorted(f.stem for f in sitio.CARPETA.glob("*.conf")) if sitio.CARPETA.is_dir() else []
    try:
        ruta = sitio.ruta_perfil()
        d = sitio.cargar(ruta)
    except sitio.ErrorPerfil as e:
        print(f"The site profile: {e}")
        return 1
    print(f"The site profile: {ruta} ({d['NOMBRE_SITIO'] or 'no name'})")
    print(f"  chosen with MAKEP_SITE={elegido}" if elegido else
          f"  the default of {sitio.CARPETA / sitio.FICHERO_DEFECTO} (MAKEP_SITE is not set)")
    print(f"  host: {d['HOST'] or 'any machine'}, this machine: {socket.gethostname()}")
    from modulos.config import ruta_log
    print(f"  the log of makep: {ruta_log() or 'off'}")
    if d["ACCOUNT"]:
        print(f"  the SLURM account of the jobs: {d['ACCOUNT']}")
    if d["PLANIFICADOR"] == "local":
        q = next(iter(d["QUEUES"].values()))
        print(f"  scheduler = local: the jobs run on this computer (-q {q['short']}), {q['max_cpus']} CPUs at a time "
              f"and " + (f"GPU {', '.join(q['gpus'])}" if q["gpus"] else "no GPU"))
    for q in d["QUEUES"].values() if d["PLANIFICADOR"] != "local" else ():
        print(f"  -q {q['short']}: partition {q['name']}, {q.get('max_cpus', '?')} CPUs per node, --time up to "
              f"{q.get('time_limit', '1-00:00:00')}")
    print(f"The profiles in {sitio.CARPETA}: {', '.join(hay) or 'none'}")
    print("A new one for this cluster: makep site init <name>. What is missing: makep doctor")
    return 0


def velocidades(entorno=None):
    """makep site speeds: la velocidad medida de la dinámica por cola, nodo y GPU (modulos/rendimiento.py), con lo que
    usa makep prod y el gpu_speed que se puede escribir en el perfil para no depender del fichero"""
    try:
        from modulos import config, rendimiento
    except sitio.ErrorPerfil as e:
        print(f"The site profile: {e}")
        return 1
    camino = rendimiento.ruta(entorno)
    if not camino:
        print("makep keeps no speeds here: the log of makep is off (log = off in [site]) or MAKEP_SPEEDS=off")
        return 0
    filas = rendimiento.leer(entorno)
    if not filas:
        print(f"No block of makep prod measured yet ({camino}). makep prod and makep status write each finished "
              "block there")
        return 0
    fechas = sorted(f["fecha"] for f in filas)
    print(f"The measured speed of the dynamics: {len(filas)} blocks of makep prod from {fechas[0]} to {fechas[-1]}, "
          f"in\n  {camino}")
    print("x1 is the estimate of makep without a measured block: about 78 ns/day for 100,000 atoms in a membrane "
          "or with cut 10,\nand 104 ns/day in water with cut 8 (2 fs). x2 runs twice as fast")
    vistos = set()
    for q in config.QUEUES.values():
        motor = config.motor_md(q)
        suyos = rendimiento.de_la_cola(filas, q)
        vistos.update(id(f) for f in suyos)
        # el factor de cada tipo de sistema (rendimiento.de_agua) y cuántos bloques suyos hay (None: de ninguno)
        factores = {agua: rendimiento.factor_cola(q, agua, filas) for agua in rendimiento.TIPOS}
        cuantos = {agua: sum(rendimiento.de_agua(f) is agua for f in suyos) for agua in (*rendimiento.TIPOS, None)}
        print(f"\nQueue {q['short']} ({motor['programa']}"
              + ("" if motor["gpu"] else f" on {motor['procesos']} CPUs") + f"): {len(suyos)} blocks")
        _tabla_velocidades(suyos)
        if cuantos[None]:
            print(f"  {cuantos[None]} blocks of a membrane with cut 8 or less are not used: makep runs membranes "
                  "with cut 10")
        if max(cuantos[agua] for agua in rendimiento.TIPOS) >= rendimiento.MIN_BLOQUES:
            for agua, tipo in rendimiento.TIPOS.items():
                factor, origen = factores[agua]
                if cuantos[agua] >= rendimiento.MIN_BLOQUES:
                    print(f"  {tipo}, {cuantos[agua]} blocks: makep prod and the equilibration use x{factor:.2f} "
                          f"(the {rendimiento.PERCENTIL}th percentile)")
                elif cuantos[agua]:
                    print(f"  {tipo}, {cuantos[agua]} blocks (fewer than {rendimiento.MIN_BLOQUES}): makep prod and "
                          f"the equilibration use x{factor:.2f}\n    ({origen})")
            if motor["gpu"]:  # uno para los dos tipos: el del que va más despacio
                print(f"  To keep it without this file: gpu_speed = {min(x for x, _ in factores.values()):.2f} in "
                      f"[queue {q['short']}] of the profile (safe for both kinds)")
        elif motor["gpu"]:
            factor, origen = factores[True]  # sin bastantes de ninguno, el mismo para los dos
            print(f"  fewer than {rendimiento.MIN_BLOQUES} of each kind of system: makep uses x{factor:g} "
                  f"({origen or 'without gpu_speed in the site profile'})")
        else:
            print(f"  fewer than {rendimiento.MIN_BLOQUES} of each kind of system: makep prod does not know how long "
                  "a block takes until one is done in the folder")
    otros = [f for f in filas if id(f) not in vistos]
    if otros:
        print(f"\nBlocks of no queue of this profile (other nodes or programs, or a node of gpu_exclude): {len(otros)}")
        _tabla_velocidades(otros, programa=True)
    return 0


def _tabla_velocidades(filas, programa=False):
    """Una línea por nodo, GPU (y programa): bloques, mediana y percentil del factor"""
    from modulos import rendimiento
    grupos = {}
    for f in filas:
        grupos.setdefault((f["nodo"], f["gpu"] or "-", f["programa"] if programa else ""), []).append(f["rel"])
    if not grupos:
        return
    columna = (lambda texto: f" {texto:<11}") if programa else (lambda texto: "")
    print(f"  {'node':<12} {'GPU':<28}{columna('program')} {'blocks':>6} {'median':>8} {'slowest 10%':>11}")
    for (nodo, gpu, prog), rels in sorted(grupos.items()):
        print(f"  {nodo:<12} {gpu:<28}{columna(prog)} {len(rels):>6} {'x%.2f' % rendimiento.mediana(rels):>8} "
              f"{'x%.2f' % rendimiento.percentil(rels, rendimiento.PERCENTIL):>11}")


def create_parser():
    ap = argparse.ArgumentParser(prog="makep site", description=(
        "The site profile: which one makep uses (without an action), or init: a new one for this cluster from what "
        "SLURM says (one queue per partition, with its nodes, CPUs, GPUs and time limit), the modules and the conda "
        "of this account. It never overwrites a profile, and it makes it the default one of makep (sites/default) if "
        "there is none. Then makep doctor. "
        "speeds: how fast the blocks of makep prod ran on each node and GPU, what makep prod and the equilibration "
        "use for their time, and the gpu_speed to write in the profile"))
    ap.add_argument("action", nargs="?", choices=["init", "speeds"], metavar="init|speeds",
                    help="init: write a new profile. speeds: the measured speed of the dynamics on each node and GPU")
    ap.add_argument("name", nargs="?", metavar="NAME", help="the name of the new profile (sites/NAME.conf)")
    ap.add_argument("--output", metavar="FILE", help="write it there (default: sites/NAME.conf of makep, or "
                                                     "./NAME.conf if that folder cannot be written)")
    ap.add_argument("--partitions", metavar="P", help="only these partitions (default: all of sinfo)")
    ap.add_argument("--no-host", action="store_true", help="no host: makep runs on any machine with this profile")
    ap.add_argument("--group", help="the start of the user names of the group (makep queues)")
    ap.add_argument("--scratch", metavar="FOLDER", help="where each job works (default: the TMPDIR of the node)")
    ap.add_argument("--local", action="store_true", help="a profile for this computer without SLURM: makep runs "
                                                         "the jobs here, as they fit in its CPUs and GPUs")
    return ap


def main(argv=None):
    ap = create_parser()
    args = ap.parse_args(argv)
    # las opciones de init: sin acción (el perfil que se usa) o con speeds, ninguna
    if args.action != "init" and (args.name or args.output or args.partitions or args.no_host or args.group
                                  or args.scratch or args.local):
        ap.error("these options go with makep site init <name>")
    if args.action is None:
        return mostrar()
    return velocidades() if args.action == "speeds" else init(args)


if __name__ == "__main__":
    sys.exit(main())
