# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Cómo envía makep system sus jobs (review, build, params) y lo que comparten sus acciones: el sub_system.sh
(escribir_sub, enviar, lanzar, sin_programas), el registro de los jobs con el system.conf con que se enviaron
(system_jobs.json: registrar_job, en_cola_otro_conf, builds_en_cola, reviews_en_cola), el meta del build
(meta_build) y los system.conf de cada estado con lo dado en la línea de órdenes (confs_efectivas, opciones_dadas).
Estaba en core_37/sistema.py.
"""

import configparser
import datetime
import os
import re
import shlex
import shutil
import subprocess
import sys
import tempfile

from modulos.config import (JOBS_PATH, MINIFORGE_HOME, MOL_ENV_PATH, QOS_DEFECTO, QUEUES, cabecera_sbatch, cola_pedida,
                            cpus_defecto, modulo_amber, purgar_modulos, nombre_corto, nombre_qos, resolver_cola,
                            tiempo_job, SCRATCH_ES_TMPDIR, lineas_scratch)
from modulos.proyecto import BUILD
from modulos import proyecto

if JOBS_PATH not in sys.path:
    sys.path.insert(0, JOBS_PATH)
import sistema_utils as su  # noqa: E402
from utils import escribir_json, leer_json, leer_review, leer_sistema  # noqa: E402


SUB = "sub_system.sh"

TIEMPOS = {"review": "1:00:00", "build": "4:00:00", "params": "12:00:00"}

# El review corre a la vez PROPKA con los ligandos y pdb2pqr (con su PROPKA): una CPU cada uno
CPUS = {"review": 2}



def nombre_carpeta():
    """El nombre de los jobs de makep system en squeue: el de la carpeta del proyecto (la de arriba de 01_build)"""
    real = os.path.realpath(".")
    return re.sub(r"[^A-Za-z0-9_.-]", "_", os.path.basename(os.path.dirname(real) if os.path.basename(real) == BUILD
                                                            else real))



def escribir_sub(accion, argumentos, queue_config, qos_name, etiqueta=None, cpus=1, mem_gb=8, tiempo=None,
                 extra=(), dependencia=None, mpi=False, con_amber=True):
    """sub_system.sh de una acción (etiqueta: el nombre en squeue y en el log, p.ej. params_9LI; extra: líneas de
    bash tras activar el entorno, p.ej. las de Gaussian; dependencia: ids de SLURM a los que espera con afterok).
    mpi: una tarea por CPU (ORCA lanza un proceso MPI por tarea). con_amber=False: sin el módulo de Amber (trae su
    propio OpenMPI, que no se puede mezclar con el de ORCA)"""
    etiqueta = etiqueta or accion
    amber = modulo_amber(queue_config) if con_amber else \
        "# (no Amber module: this job uses ORCA and its MPI)"
    usuario = os.environ.get("USER", "x")[:1]
    carpeta = nombre_carpeta()
    with open(SUB, "w") as f:
        f.write(cabecera_sbatch(f"{usuario}_system_{etiqueta}_{carpeta}", f"system_{etiqueta}_%j.out",
                                f"system_{etiqueta}_%j.out", queue_config, qos_name,
                                tiempo_job(queue_config, defecto=tiempo or TIEMPOS[accion])[0],
                                tareas=cpus if mpi else 1, cpus_por_tarea=1 if mpi else cpus, mem_gb=mem_gb,
                                dependencia=f"afterok:{':'.join(dependencia)}" if dependencia else None))
        f.write(f"""
# makep system {accion}: mol environment (pdb2pqr, propka) + {"amber (tleap, antechamber)" if con_amber else "ORCA"}
source /etc/profile
{purgar_modulos(queue_config)}
{amber}
export MINIFORGE_HOME="{MINIFORGE_HOME}"
export MOL_ENV="{MOL_ENV_PATH}"
source "$MINIFORGE_HOME/etc/profile.d/conda.sh"
conda activate "$MOL_ENV"
""")
        if not SCRATCH_ES_TMPDIR:  # el review y los params trabajan en $TMPDIR (en el clúster de origen, el del job)
            f.write(lineas_scratch() + "\n")
        for linea in extra:
            f.write(f"{linea}\n")
        f.write(f"""cd "$SLURM_SUBMIT_DIR" || exit 1
ln -sf "system_{etiqueta}_${{SLURM_JOB_ID}}.out" system_{etiqueta}.out
"$MOL_ENV/bin/python" {JOBS_PATH}/sistema_job.py {accion} {" ".join(shlex.quote(a) for a in argumentos)}
""")
    os.chmod(SUB, 0o755)



# Los jobs de build y params enviados desde esta carpeta: {id: {"etiqueta", "conf" (su.huella_conf al enviarlo),
# "estados" (None: todos), "espera" (los ids de los jobs a los que espera), "fecha"}}. Con él, makep system sabe si uno
# en cola se envió con otro system.conf (al empezar se parará: sistema_job.conf_cambiada) y si ya hay un build de esos
# estados, y makep status, cómo acabó el último build (status.builds_fallidos)
REGISTRO_JOBS = "system_jobs.json"

MAX_REGISTRO = 200



def leer_registro(carpeta="."):
    d = leer_json(os.path.join(carpeta, REGISTRO_JOBS), tipo=dict)
    if d is None:
        return {}
    return d if isinstance(d, dict) else {}



def registrar_job(job, etiqueta, huella, estados, espera=()):
    d = leer_registro()
    d[str(job)] = {"etiqueta": etiqueta, "conf": huella, "estados": estados, "espera": [str(x) for x in espera],
                   "fecha": datetime.datetime.now().isoformat(timespec="seconds")}
    try:
        escribir_json(REGISTRO_JOBS, dict(list(d.items())[-MAX_REGISTRO:]), indent=1)
    except OSError:
        pass  # sin él, makep system no sabe con qué system.conf se envió: como antes



def ultimo_build(registro, estado=None):
    """El id del último build enviado de ese estado (o de todos) en el registro, o None"""
    return next((i for i, x in reversed(list(registro.items())) if x.get("etiqueta") == "build"
                 and (x.get("estados") is None or estado in x["estados"])), None)



def build_del_estado(registro, jobs, estado=None):
    """El primero de esos jobs de build en la cola (proyecto.jobs_build) que monta ese estado, o None. El de todos los
    estados, o uno que no está en el registro (no se sabe), es de cualquiera, y sin estados cualquiera vale"""
    def suyos(j):
        return (registro.get(j[0]) or {}).get("estados")
    return next((j for j in jobs if estado is None or suyos(j) is None or estado in suyos(j)), None)



def _espera(registro, job):
    """Los ids a los que esperaba un job, los apuntados al enviarlo. De uno sin "espera" (un system_jobs.json escrito
    por un makep que no la apuntaba) no se sabe, y no se deduce de los demás: ninguno"""
    return (registro.get(job) or {}).get("espera") or []



def esperados(registro, job, vistos=None):
    """Los ids de los jobs a los que esperaba uno y los que esperaban esos (la cadena de un sitio metálico: prep, small
    y large, finish), cada uno detrás de los suyos: el primero que acabó mal es el que canceló a los demás"""
    vistos = {job} if vistos is None else vistos
    res = []
    for i in _espera(registro, job):
        if i not in vistos:
            vistos.add(i)
            res += esperados(registro, i, vistos) + [i]
    return res



def estados_argumentos(argumentos):
    """Los estados de un --state de los argumentos de un job (None si no lleva: todos)"""
    if "--state" not in argumentos:
        return None
    resto = argumentos[argumentos.index("--state") + 1:]
    return resto[:next((i for i, x in enumerate(resto) if x.startswith("--")), len(resto))]



def huella_ahora(puestos=None):
    """su.huella_conf de system.conf (None si no hay o no se puede leer: lo dirá quien lo lea). puestos: la de
    system.conf con esas opciones de [general] ya escritas (build --dry-run: el build las escribe antes de mirar la
    cola), en una copia aparte"""
    try:
        if not os.path.exists(su.ruta_conf()):
            return None
        if not puestos:
            return su.huella_conf()
        with tempfile.TemporaryDirectory() as d:
            copia = os.path.join(d, su.FICHERO_CONF)
            shutil.copy(su.ruta_conf(), copia)
            su.cambiar_general(copia, puestos)
            return su.huella_conf(copia)
    except (OSError, configparser.Error):
        return None



def en_cola_otro_conf(filas=None, puestos=None):
    """[(id, etiqueta)] de los jobs de build y params de esta carpeta en squeue (filas: las de proyecto.squeue, con el
    id primero y la carpeta al final) que se enviaron con otro system.conf: al empezar se pararán. puestos: las
    opciones dadas que el build escribirá en system.conf antes (huella_ahora)"""
    reg, ahora = leer_registro(), huella_ahora(puestos)
    if not reg or not ahora:
        return []
    aqui = os.path.realpath(".")
    return [(f[0], reg[f[0]].get("etiqueta")) for f in (proyecto.squeue("%i|%j|%Z") if filas is None else filas)
            if f[-1] == aqui and f[0] in reg and reg[f[0]].get("conf") not in (None, ahora)]



def texto_otro_conf(viejos):
    varios = len(viejos) > 1
    return (f"{'These jobs' if varios else 'This job'} of this folder in the queue {'were' if varios else 'was'} "
            f"submitted with another {su.FICHERO_CONF} and will stop when {'they start' if varios else 'it starts'} "
            "(what makep checked is not what is there now): " + ", ".join(f"{e} (job {i})" for i, e in viejos)
            + f". Cancel {'them' if varios else 'it'} (scancel {' '.join(i for i, _ in viejos)}) and run this again")



def builds_en_cola(estados, estricto=True):
    """[(id, estados)] de los jobs de makep system build de esta carpeta en squeue que montan alguno de esos estados
    (None: todos; de un job sin registro no se sabe y cuenta). RuntimeError (proyecto.SIN_SQUEUE) si squeue no
    contesta y estricto"""
    reg, aqui, res = leer_registro(), os.path.realpath("."), []
    for i, nombre, carpeta in proyecto.squeue("%i|%j|%Z", estricto=estricto):
        if carpeta != aqui or not re.search(r"_(system_build|sistema_montar)_", nombre):
            continue
        otros = (reg.get(i) or {}).get("estados")
        if estados is None or otros is None or set(estados) & set(otros):
            res.append((i, otros))
    return res



def build_en_cola_impide(quien, estricto=True):
    """True (y lo dice) si hay un build de esta carpeta en la cola: lee system.conf al empezar, y quien lo reescribe.
    Si squeue no contesta, True con estricto (no se sabe)"""
    try:
        en_cola = builds_en_cola(None, estricto=estricto)
    except RuntimeError as e:
        print(e)
        return True
    if en_cola:
        print(f"Nothing submitted: a build of this folder is in the queue (job {', '.join(i for i, _ in en_cola)}) "
              f"and {quien} rewrites {su.FICHERO_CONF}. Wait for it, or cancel it (scancel "
              f"{' '.join(i for i, _ in en_cola)}) and run this again")
    return bool(en_cola)



def reviews_en_cola():
    """Los ids de los jobs de makep system review de esta carpeta en squeue (si no contesta, ninguno: lo dice)"""
    aqui = os.path.realpath(".")
    return [i for i, nombre, carpeta in proyecto.squeue("%i|%j|%Z")
            if carpeta == aqui and re.search(r"_(system_review|sistema_revisar)_", nombre)]



def enviar(accion, argumentos, args, **opciones):
    """Escribe sub_system.sh y lo envía: -> id del job (None si no se pudo, con el motivo ya dicho). Los de build y
    params llevan la huella de system.conf (--conf-hash: si al empezar ha cambiado, no hacen nada) y se apuntan en
    system_jobs.json"""
    queue_config, error = cola_pedida(args.queue, f"system {accion}")
    if error:
        print(error + ("\n  or --here to run it on this machine" if not args.queue else ""))
        return None
    qos_name = nombre_qos(queue_config, args.qos or QOS_DEFECTO)
    # (y el review --again, que reescribe partes de system.conf: si lo cambian antes de que empiece, no hace nada)
    again = accion == "review" and "--again" in argumentos
    huella = huella_ahora() if accion in ("build", "params") or again else None
    if huella:
        argumentos = list(argumentos) + ["--conf-hash", huella]
    # las de Gaussian, ORCA y xTB del perfil, como mucho las de un nodo de la cola (--cpus ya se ha comprobado)
    opciones["cpus"] = cpus_defecto(opciones.get("cpus") or CPUS.get(accion, 1), queue_config)
    escribir_sub(accion, argumentos, queue_config, qos_name, **opciones)
    job, error = proyecto.sbatch(SUB)
    if job is None:
        print(f"sbatch error: {error}")
        return None
    if accion in ("build", "params") or again:
        registrar_job(job, opciones.get("etiqueta") or ("review --again" if again else accion), huella,
                      estados_argumentos(argumentos), opciones.get("dependencia") or ())
    return job



def sin_programas(accion):
    """--here: True (y lo dice) si en esta máquina faltan los programas de Amber de esa acción (en el portal no hay)"""
    faltan = su.faltan_programas(accion)
    if faltan:
        print(f"{', '.join(faltan)} {'is' if len(faltan) == 1 else 'are'} not on this machine (the portal has no Amber "
              f"module), so --here cannot do the {accion}. Submit it as a job: makep system {accion} -q "
              f"{nombre_corto(next(iter(QUEUES.values())))}")
    return bool(faltan)



def lanzar(accion, argumentos, args, dependencia=None, tiempo=None):
    if args.here:
        if sin_programas(accion):
            return 1
        python = os.path.join(os.path.expandvars(MOL_ENV_PATH), "bin", "python")
        python = python if os.path.exists(python) else sys.executable
        rc = subprocess.run([python, os.path.join(JOBS_PATH, "sistema_job.py"), accion] + argumentos).returncode
        cola = nombre_corto(next(iter(QUEUES.values())))
        propuesta = su.FICHERO_CONF
        propuesta = (leer_review() or {}).get("conf") or propuesta  # o el revision.json de antes
        siguiente = {"review": f"read the top of review.txt (WHAT YOUR CHANGES CHANGED), check [protonation], "
                               f"[flips] and the states of the fork in {su.FICHERO_CONF}, then makep system build -q "
                               f"{cola}" if "--again" in argumentos else
                               f"read review.txt, check {su.FICHERO_CONF} (above all [protonation]), then makep "
                               f"system build -q {cola}" if propuesta == su.FICHERO_CONF else
                               f"read review.txt, compare {su.FICHERO_PROPUESTA} with {su.FICHERO_CONF} (diff "
                               f"{su.FICHERO_CONF} {su.FICHERO_PROPUESTA}) and copy what you want to {su.FICHERO_CONF} "
                               f"(makep system build builds {su.FICHERO_CONF}), then makep system build -q {cola}",
                     "params": f"makep system build -q {cola}", "build": f"makep min -q {cola}"}
        if rc == 0 and accion in siguiente:
            print(f"\nNext: {siguiente[accion]}")
        return rc
    job = enviar(accion, argumentos, args, dependencia=dependencia, tiempo=tiempo)
    if not job:
        return 1
    print(f"Submitted: makep system {accion} (job {job}, {QUEUES[resolver_cola(args.queue)]['name']}"
          + (f", after {', '.join(dependencia)}" if dependencia else "") + "). Progress: makep system"
          + (f". When it finishes, read the top of review.txt and check {su.FICHERO_CONF} ([protonation], [flips] "
             "and the states of the fork)" if accion == "review" and "--again" in argumentos else
             f". When it finishes, read review.txt and check {su.destino_propuesta()}" if accion == "review" else ""))
    return 0



def meta_build(destino):
    """El system.json del build de un estado (destino = su carpeta) o None"""
    return leer_sistema(destino)



def opciones_dadas(args):
    """{clave: valor} de las opciones de [general] que se han dado con flags"""
    return {k: getattr(args, k) for k in su.GENERALES if getattr(args, k, None) is not None}



def confs_efectivas(con_pdb=False, cambios=None):
    """[(estado o None, configuración efectiva, errores)] de system.conf (con_pdb: también contra el PDB, que hay
    que leer: residuos de [protonation] y [bonds] que no existen o no son de ese tipo...). cambios: opciones de
    [general] dadas con flags (aún sin escribir en el fichero)"""
    p = su.leer_conf()
    malas = su.errores_secciones(p)  # [state X: mutations] sin [state X]...: en todos (no se monta ninguno)
    if not p.has_section("general"):
        p.add_section("general")
    for k, v in (cambios or {}).items():
        p.set("general", k, str(v))
    res, pdbs = [], {}
    for e in su.estados(p) or [None]:
        c = su.conf_estado(p, e)
        errores = malas + su.comprobar_conf(c)
        pdb = c["general"].get("pdb")
        if con_pdb and not errores and pdb:
            if (pdb, c["general"].get("model")) not in pdbs:
                pdbs[pdb, c["general"].get("model")] = su.residuos_conf(c["general"])
            errores = su.comprobar_contra_pdb(c, pdbs[pdb, c["general"].get("model")], e)
            if not errores:  # un mol2 o un lib de [parameters] con otros nombres que el ligando: lo que hará el build
                RENOMBRES[e], errores = su.renombres_parametros(c, pdbs[pdb, c["general"].get("model")])
        res.append((e, c, errores))
    return res



# Los ligandos que el build montará con los nombres de su fichero de [parameters] (su.renombres_parametros), por
# estado: los deja confs_efectivas(con_pdb=True) para decirlos
RENOMBRES = {}
