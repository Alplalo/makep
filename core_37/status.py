#!/usr/bin/env python3
# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Resumen del estado de la simulación del directorio actual (makep status):
- Sistema: tops, referencia, trozos de trayectoria (frames) y trayectoria completa
- Análisis: resultados presentes, sobre qué parte de la dinámica están hechos y estado del último job
  de cada tipo (sacct). Si se alarga la producción, la *mdfull.nc y los análisis hechos con ella se
  quedan cortos: se avisa (comparando frames con los trozos y fechas con la *mdfull.nc)

Se ejecuta en el portal: no usa Amber (en el portal no hay cpptraj ni ncdump).
"""

import argparse
import glob
import os
import re
import shutil
import time
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from modulos.config import (JOBS_PATH, PRIORIDADES_REF, JOBS_CONFIG, RESULTADOS, META_JOBS,  # noqa: E402
                            ALIAS_JOBS, TROZOS_JOBS, CRITERIOS_JOBS, JOBS_POR_SCRIPT, carpetas_copiar)

sys.path.insert(0, JOBS_PATH)
from modulos import proyecto, flujo, amber_md  # noqa: E402
from modulos.planificador import estados_sacct, memoria_pedida  # noqa: E402,F401 (report y sistema_params)
from utils import (valor_namelist, ficheros, leer_review,  # noqa: E402
                   es_top_stripeado, restart_desbordado, glob_preferente,
                   reloj_uniforme, texto_reloj,
                   texto_ns, propuesta_equilibracion, ns_propuesto, NOMBRE_SERIE_EQ,
                   texto_huecos, EXT_TOP, EXT_RESTART, EXT_TRAYECTORIA)
import vigencia  # noqa: E402
from vigencia import datos_sistema, sobre_que, orden_relanzar, metadatos, cantidad, _rango, _SIN_JOB  # noqa: E402

# Qué deja cada job en la carpeta de la simulación (según los rsync de jobs.py)
# Qué deja cada job (RESULTADOS) y dónde están sus metadatos (META: utils.guardar_meta): de JOBS_CONFIG
META = META_JOBS

AMARILLO = "\033[33m"

COLOR = {"COMPLETED": "\033[32m", "FAILED": "\033[31m", "CANCELLED": "\033[33m",
         "TIMEOUT": "\033[31m", "OUT_OF_MEMORY": "\033[31m", "RUNNING": "\033[36m",
         "PENDING": "\033[36m"}
RESET = "\033[0m"


def color(estado):
    for clave, c in COLOR.items():
        if estado.startswith(clave):
            return f"{c}{estado}{RESET}"
    return estado


def resumen_sistema(d=None):
    """Imprime el bloque SISTEMA y devuelve la trayectoria completa (o None) para resumen_analisis. d: lo de
    datos_sistema(), si ya se ha leído"""
    d = d or datos_sistema()
    print("SYSTEM")
    print(f"  Top:          {', '.join(d['originales']) or 'NONE'}"
          + (f"   (stripped: {', '.join(d['stripeados'])})" if d["stripeados"] else ""))
    print(f"  Reference:    {d['ref'] or 'NONE'}" + (f"   ({len(d['rsts'])} rst in total)" if d["rsts"] else ""))
    if d["ref_produccion"]:
        print(f"                {AMARILLO}no min/eq rst ({', '.join(PRIORIDADES_REF[:3])}..., eq_press): "
              f"fulltraj and rmsd use the first one{RESET}")

    if d["chunks"]:
        print(f"  Chunks:       {len(d['chunks'])} ({_rango(d['chunks'])}), {d['total']} frames"
              + (f", {cantidad(d['total'], d['ns_frame'], reloj=d['reloj'])}" if d["ns_frame"] else ""))
        if d["reloj"] and not reloj_uniforme(d["reloj"]):
            print(f"                {AMARILLO}not all at the same interval ({texto_reloj(d['llenos'], d['reloj'])}): "
                  f"the times here are those of the chunks, and the time axis of the analyses uses "
                  f"{texto_ns(d['ns_frame'] * 1000)} ps per frame{RESET}")
        for c in d["vacios"]:
            print(f"                {AMARILLO}{c} has no frames (still running?){RESET}")
        if d.get("huecos"):
            print(f"                {AMARILLO}{texto_huecos(d['huecos'], d.get('ns_trozo'))}{RESET}")
    else:
        print("  Chunks:       NONE")

    if os.path.exists("makep.conf"):
        print("  makep.conf:   yes (see what applies with: makep conf)")
    for c in d["completas"]:
        texto = f"  Full traj:    {c['fichero']} ({c['frames']} frames"
        if c["parcial"]:
            print(texto + ")")
            print(f"                {AMARILLO}{c['aviso']} -> makep submit-fulltraj and resubmit the analyses{RESET}")
        else:
            print(texto + (f", {c['alcance']}" if d["ns_frame"] else "") + (", all chunks)" if d["chunks"] else ")"))
    if not d["completas"]:
        print("  Full traj:    no *mdfull.nc (submit fulltraj)")
    print()
    return d["completas"][0] if d["completas"] else None


def simulacro():
    """¿makep pipeline --dry-run? (o una abreviatura que argparse acepta). plan_desactualizados no recibe las opciones
    del pipeline: se miran en la línea de órdenes, para no quitar nada en un simulacro"""
    return any(len(a) > 2 and "--dry-run".startswith(a) for a in sys.argv[1:])


def quitar_restos_sin_job(plan, simular=False):
    """Quita de la carpeta los resultados (RESULTADOS de cada job) de los análisis de plan con "quitar" (restos_sin_job)
    y lo dice. simular: solo lo dice. Devuelve las rutas"""
    rutas = []
    for p in plan:
        if not p.get("quitar"):
            continue
        suyas = [r for patron in RESULTADOS[p["job"]] for r in glob_preferente(patron)]
        if not simular:
            for ruta in suyas:
                if os.path.isdir(ruta) and not os.path.islink(ruta):
                    shutil.rmtree(ruta, ignore_errors=True)
                else:
                    try:
                        os.remove(ruta)
                    except OSError:
                        pass
            _SIN_JOB.pop((os.getcwd(), p["job"]), None)
        print(f"{'It would remove' if simular else 'Removed'} the results of {p['job']} ({', '.join(suyas)}): "
              f"made with {', '.join(p['quitar'])} as a ligand, which is a residue of the protein, and this system "
              "has nothing else for this analysis")
        rutas += suyas
    return rutas


CYAN = "\033[36m"


def jobs_en_cola(carpeta=".", estricto=False):
    """{job: [ids]} de los jobs de análisis en cola o corriendo lanzados desde esa carpeta (squeue: WorkDir y
    nombre <inicial><sufijo>_<carpeta>[_LIG] de jobs.py). Para no volver a lanzar lo que ya se está rehaciendo:
    con estricto, RuntimeError si squeue no responde (proyecto.squeue)"""
    aqui = os.path.realpath(carpeta)
    sufijos = sorted(((c["name_suffix"], c["script"]) for c in JOBS_CONFIG.values() if c.get("name_suffix")),
                     key=lambda x: -len(x[0]))
    # el sufijo y la carpeta (proyecto.etiqueta_analisis, como jobs.py): solo el sufijo, la producción de un sistema
    # que se llamara como uno (g_f_r1_prod con name = f) contaba como fulltraj en cola
    etiqueta = proyecto.etiqueta_analisis(carpeta)
    activos = {}
    for partes in _squeue("%i|%j|%T|%Z", estricto):
        if not partes[2].startswith(("RUNNING", "PENDING", "CONFIGURING")) or partes[3] != aqui:
            continue
        resto = partes[1][1:]  # sin la inicial del usuario
        for sufijo, script in sufijos:
            base = f"{sufijo}_{etiqueta}"
            if resto == base or resto.startswith(base + "_"):  # _<ligando> de MM-GBSA
                activos.setdefault(script, []).append(partes[0])
                break
    return activos


def desactualizados(en_cola=None, d=None):
    """vigencia.desactualizados con los jobs en cola de ahora (jobs_en_cola) si no se dan"""
    return vigencia.desactualizados(jobs_en_cola() if en_cola is None else en_cola, d)


def plan_desactualizados(en_cola=None):
    """Lo que makep pipeline --outdated rehace: desactualizados() sin los análisis que el sistema ya no puede correr
    y cuyos resultados son de un residuo de la cadena tomado por ligando ("quitar", restos_sin_job). Esos se quitan
    aquí (quitar_restos_sin_job; con --dry-run solo se dice): en el plan, el pipeline los saltaba ("has no
    ligands") y se quedaban en la carpeta, desactualizados para siempre"""
    plan = desactualizados(en_cola)
    quitar_restos_sin_job(plan, simulacro())
    return [p for p in plan if not p.get("quitar")]


def nombres_log(job):
    """Nombres con los que un job deja sus logs: el suyo y los de antes (medidas_<ID>.out del job measures)"""
    return [job] + [a for a, j in ALIAS_JOBS.items() if j == job]


def logs_job(job, job_id, exts=(".out", ".err")):
    """Logs de ese job: <job>_<ID>.out/.err (o con el nombre de antes)"""
    return [f"{n}_{job_id}{ext}" for ext in exts for n in nombres_log(job)]


def ultimo_job(job):
    """ID del último job de este tipo lanzado en la carpeta (por sus logs <job>_<ID>.out)"""
    ids = []
    for nombre in nombres_log(job):
        for f in glob.glob(f"{nombre}_*.out"):
            m = re.fullmatch(rf"{re.escape(nombre)}_(\d+)\.out", f)
            if m:
                ids.append(int(m.group(1)))
    return max(ids) if ids else None


RE_ERROR = re.compile(r"\bERROR\b|\bError\b|Traceback")
LARGO_ERROR = 110  # los caracteres de una línea de un log que se enseñan


def linea_error(job, job_id):
    """Primera línea con ERROR/Error del log del job (lo que suele explicar el fallo)"""
    for f in logs_job(job, job_id):
        try:
            with open(f, errors="replace") as log:
                for linea in log:
                    if RE_ERROR.search(linea):
                        return f"{f}: {linea.strip()[:LARGO_ERROR]}"
        except OSError:
            pass
    return None


# Los colores (ESC [ ... m) y los demás caracteres de control de una línea de un log
RE_CONTROL = re.compile(r"\x1b\[[0-?]*[ -/]*[@-~]|[\x00-\x1f\x7f-\x9f]")


def linea_fallo(ruta):
    """La línea de un log que explica un fallo, sin caracteres de control y cortada como linea_error: la que ella daría
    o, si ninguna lo dice (los mensajes de bash van en el idioma del nodo), la última que no está vacía. '' si todas lo
    están, None si el fichero no se lee"""
    ultima = ""
    try:
        with open(ruta, errors="replace") as log:
            for linea in log:
                limpia = RE_CONTROL.sub("", linea.replace("\t", " ")).strip()
                if RE_ERROR.search(linea):
                    return limpia[:LARGO_ERROR]
                ultima = limpia or ultima
    except OSError:
        return None
    return ultima[:LARGO_ERROR]


RE_SIN_MEMORIA = re.compile(r"oom[-_ ]kill|Out Of Memory|OUT_OF_MEMORY|MemoryError|std::bad_alloc|Cannot allocate memory",
                            re.IGNORECASE)


def sin_memoria(job, job_id, estado):
    """True si el job acabó por memoria: estado OUT_OF_MEMORY o el log lo dice (a veces sale como FAILED)"""
    if estado.startswith("OUT_OF_MEMORY"):
        return True
    for f in logs_job(job, job_id, (".err", ".out")):
        try:
            with open(f, errors="replace") as log:
                if any(RE_SIN_MEMORIA.search(linea) for linea in log):
                    return True
        except OSError:
            pass
    return False


def pista_memoria(job, job_id):
    """'se ha quedado sin memoria (pidió 8 GB): relanza con más, p.ej. makep submit-x -q <cola> --mem 16'"""
    pedida = memoria_pedida(job_id)
    mas = max(8, int(-(-2 * pedida // 1))) if pedida else 32
    return ("ran out of memory" + (f" (asked for {pedida:.0f} GB)" if pedida else "")
            + f": resubmit with more, e.g. makep submit-{job.replace('_', '-')} -q <queue> --mem {mas}")


DESBORDADAS = "overflowed coordinates"  # error_amber lo escribe y estado_produccion lo busca


def error_amber(error):
    """Si el error de prod dice "ver <salida>": el ERROR de pmemd de esa salida (y la línea que le sigue) y, si la
    estructura de partida está desbordada (****), por qué. Lista de líneas"""
    m = re.search(r"(?:see|ver) (\S+)", error or "")  # "ver": logs de antes
    if not m:
        return []
    lineas = []
    try:
        with open(m.group(1), errors="replace") as f:
            texto = f.read().splitlines()
    except OSError:
        return []
    for k, linea in enumerate(texto):
        if "ERROR" in linea:
            lineas.append(f"{m.group(1)}: {linea.strip(' |')[:100]}")
            if k + 1 < len(texto) and texto[k + 1].strip():
                lineas.append("  " + texto[k + 1].strip()[:100])
            break
    if lineas and "could not understand line" in lineas[0]:
        partida = (amber_md.leer_sub() or {}).get("inicial")
        if partida and restart_desbordado(partida):
            lineas.append(f"{partida} has {DESBORDADAS} (****): text restart (ntxo=1) with some "
                          "coordinate of -1000 Å or less. Repeat the equilibration with ntxo=2")
            if re.fullmatch(r"r\d+", os.path.basename(os.getcwd())):
                lineas.append("  (in a replica: makep replicas --redo "
                              f"{os.path.basename(os.getcwd())} -q <queue>, from the folder above)")
    return lineas


def carpetas_fallo(job, job_id):
    """Las carpetas donde ese job, que falló, dejó lo suyo sin tocar los resultados buenos (ligand_results.failed_1234:
    jobs.lineas_resultados), las que hay"""
    return [c for c in (f"{n}.failed_{job_id}" for n in carpetas_copiar(JOBS_POR_SCRIPT[job])) if os.path.isdir(c)]


def resumen_analisis(completa=None, en_cola=None):
    print("ANALYSES")
    en_cola = en_cola or {}
    ultimos = {job: ultimo_job(job) for job in RESULTADOS}
    estados = estados_sacct([i for i in ultimos.values() if i])
    for job, patrones in RESULTADOS.items():
        hay = any(glob_preferente(p) for p in patrones)
        job_id = ultimos[job]
        texto = f"  {job:<18} {'results' if hay else '-':<11}"
        if completa is not None or job in TROZOS_JOBS:
            sobre, aviso = sobre_que(job, patrones, completa) if hay else ("", False)
            tono = AMARILLO if aviso else ""
            if aviso and job in en_cola:  # ya se está rehaciendo
                sobre, tono = "being redone", CYAN
            texto += f" {tono}{sobre}{RESET if tono else ''}{' ' * max(0, 22 - len(sobre))}"
        if job_id:
            estado, duracion = estados.get(job_id, ("?", ""))
            texto += f" last job {job_id}: {color(estado)}" + (f" ({duracion})" if duracion else "")
            print(texto)
            if not estado.startswith(("COMPLETED", "RUNNING", "PENDING", "?")):
                error = linea_error(job, job_id)
                if sin_memoria(job, job_id, estado):
                    error = pista_memoria(job, job_id)
                elif estado.startswith("TIMEOUT"):
                    error = pista_tiempo(job, duracion)
                if error:
                    print(f"  {'':<30} \033[31m{error}{RESET}")
                restos = carpetas_fallo(job, job_id)
                if restos:
                    print(f"  {'':<30} its partial results: {', '.join(restos)}")
        else:
            print(texto)


def equilibracion_rmsd():
    """La parte equilibrada de la producción que estimó el job rmsd (utils.equilibracion_series, en sus metadatos), y
    sus metadatos: (equilibracion, meta), o (None, meta) con un rmsd de antes"""
    metas = metadatos("rmsd")
    meta = metas[0] if metas else {}
    return (meta.get("opciones") or {}).get("equilibracion"), meta


def lineas_equilibracion():
    """Lo que status y el report dicen de la parte equilibrada de la producción (Chodera 2016) y la propuesta de
    tramo para los análisis, que es solo eso: no cambia el de ningún análisis (decide el usuario). [] sin ella"""
    eq, meta = equilibracion_rmsd()
    if not eq or not eq.get("series"):
        return []
    partes = []
    for nombre, d in eq["series"].items():
        cuando = f"{texto_ns(round(d['ns'], 2))} ns" if d.get("ns") is not None else f"frame {d['frame']}"
        partes.append(f"{NOMBRE_SERIE_EQ.get(nombre, nombre)} from {cuando} ({round(d['neff'])} independent "
                      "samples)")
    tramo_rmsd = f"frames {meta.get('inicio')}-{meta.get('fin')}" if meta.get("inicio") else "its frames"
    # el RMSD, en el tramo del rmsd; la energía y la densidad, de toda la producción (de sus .out)
    otras = [NOMBRE_SERIE_EQ.get(n, n) for n in eq["series"] if n != "rmsd"]
    sobre = (f", the RMSD on {tramo_rmsd} and {' and '.join(otras)} on the whole production" if otras
             else f" on {tramo_rmsd}")
    lineas = [f"Equilibrated part (Chodera 2016, estimated by rmsd{sobre}): " + ", ".join(partes)]
    primero = min(d["frames"][0] for d in eq["series"].values())
    if eq["frame"] <= primero:
        lineas.append("Equilibrated from the start of the production: the analyses can use all of it")
        return lineas
    if not propuesta_equilibracion(eq):  # pasada la mitad: no hay una parte estable que proponer
        d = eq["series"][eq["de"]]
        cuando = f"{texto_ns(round(d['ns'], 2))} ns" if d.get("ns") is not None else f"frame {d['frame']}"
        nombre = NOMBRE_SERIE_EQ.get(eq["de"], eq["de"])
        nombre = nombre[:1].upper() + nombre[1:]  # no capitalize(): pasaría RMSD a minúsculas
        lineas.append(f"{nombre} does not settle in the first half of "
                      f"the run (only from {cuando}, {round(d['neff'])} independent samples): no range is proposed. It "
                      "keeps changing, so a longer run or more replicas may be needed")
        return lineas
    # al 0,1 ns de arriba (o el frame): lo que se escribe en makep.conf
    desde = (texto_ns(ns_propuesto(eq["ns"])) + "ns-") if eq.get("ns") is not None else f"{eq['frame']}-"
    lineas.append(f"For the analyses of the equilibrated part: range = {desde} in makep.conf, or --range {desde} in "
                  "makep submit-<job> (a proposal, nothing changes by itself)")
    return lineas


def pista_tiempo(job, duracion):
    """Qué hacer tras un TIMEOUT: más --time o, si ya tenía el límite de la partición (1 día), menos trabajo (antes
    siempre --time 1d, también al job que ya lo tenía)"""
    from modulos.config import QUEUES, segundos_tiempo, limite_cola
    try:
        usado = segundos_tiempo(duracion)
        limite = max(segundos_tiempo(limite_cola(c)) for c in QUEUES.values())
    except (ValueError, TypeError):
        usado, limite = 0, 1
    if usado >= 0.98 * limite:
        return (f"ran out of time ({duracion}), the limit of the partition: it cannot have more. Use fewer frames "
                "(--range, --stride) or more CPUs (-c)")
    return (f"ran out of time ({duracion}): resubmit with more, e.g. makep submit-{job.replace('_', '-')} -q <queue> "
            "--time 1d")


def pista_desactualizados(en_cola=None, d=None):
    en_cola = jobs_en_cola() if en_cola is None else en_cola
    if en_cola:
        print(f"\n  {CYAN}Queued or running from this folder: "
              + ", ".join(f"{j} ({len(ids)})" if len(ids) > 1 else j for j, ids in en_cola.items()) + RESET)
    plan = desactualizados(en_cola, d)  # sin tocar nada: quitar los restos es de makep pipeline --outdated
    if plan:
        jobs = sorted({p["job"] for p in plan}, key=lambda j: (orden_relanzar(j), j))
        print(f"\n  {AMARILLO}Outdated: {' '.join(jobs)} -> makep pipeline -q <queue> --outdated "
              f"(same parameters, --dry-run to see what it would submit){RESET}")
        if any(j in CRITERIOS_JOBS for j in jobs):
            print(f"  {AMARILLO}({', '.join(j for j in jobs if j in CRITERIOS_JOBS)}: with the interaction "
                  f"thresholds of makep.conf as it is now){RESET}")


def leer_mdinfo(ruta="mdinfo"):
    """(nstep, ns/día) del mdinfo de pmemd; ns/día de la media de todos los pasos si está"""
    try:
        with open(ruta, errors="replace") as f:
            texto = f.read()
    except OSError:
        return None, None
    nstep = re.findall(r"NSTEP\s*=\s*(\d+)", texto)
    todos = texto.split("Average timings for all steps")
    velocidad = re.findall(r"ns/day\s*=\s*([\d.]+)", todos[-1] if len(todos) > 1 else texto)
    return (int(nstep[-1]) if nstep else None), (float(velocidad[0]) if velocidad else None)


def _edad(ruta):
    """Los segundos desde que se escribió un fichero, nunca menos de 0: su fecha la pone el servidor de disco, y su
    reloj puede ir por delante del de esta máquina (se han visto 15 min)"""
    return max(0, time.time() - os.path.getmtime(ruta))


def _hace(segundos):
    if segundos < 3600:
        return f"{int(segundos // 60)} min"
    if segundos < 86400:
        return f"{segundos / 3600:.1f} h"
    return f"{segundos / 86400:.1f} days"


def jobs_cola_aqui():
    """[(id, nombre, estado, motivo, tiempo, nodo)] de squeue de los jobs de esta carpeta"""
    aqui = os.path.realpath(os.getcwd())
    return [p[:6] for p in _squeue("%i|%j|%T|%r|%M|%N|%Z") if p[6] == aqui]


def progreso_eq():
    """(paso, %) de la equilibración en curso por los .inf que sub_eq.sh copia cada 2 min, o None. Con los pasos de
    restricciones (eq_heat, eq_step2 ...: los de CHARMM-GUI con membrana, tres en agua) antes del NPT: 'step 3/7'. Un
    paso que pmemd.cuda paró y sigue desde su restart (<paso>_partN.in, seguir_paso.py): lo hecho antes más lo del .inf
    del trozo de ahora"""
    from modulos.protocolo import pasos_carpeta  # noqa: E402
    from seguir_paso import ultima_continuacion  # noqa: E402
    pasos = pasos_carpeta()
    nombres = {"eq_press": "NPT", "eq_heat": "heating"}
    for k in range(len(pasos) - 1, -1, -1):
        paso = pasos[k]
        if not os.path.exists(f"{paso}.inf"):
            continue
        nstep, _ = leer_mdinfo(f"{paso}.inf")
        try:
            with open(f"{paso}.in") as f:
                nstlim = valor_namelist(f.read(), "nstlim", entero=True)
        except OSError:
            nstlim = None
        if nstep is not None and nstlim:
            texto = nombres.get(paso, "restraints") + (f" (step {k + 1}/{len(pasos)})" if len(pasos) > 2 else "")
            seguido = ultima_continuacion(paso)
            if seguido and os.path.getmtime(f"{paso}_part{seguido[0]}.in") <= os.path.getmtime(f"{paso}.inf"):
                nstep += seguido[2]
                texto += f" part {seguido[0]} (the box changed too much: it goes on from its last restart)"
            return texto, min(100, 100 * nstep / nstlim), _edad(f"{paso}.inf")
    return None


def estado_equilibracion(cola=None):
    """La de esta carpeta (_estado_equilibracion) o, en la producción de una réplica (rN/prod), la de rN/eq"""
    from modulos.protocolo import SUB_EQ  # noqa: E402
    eq = os.path.join("..", "eq")
    if (not os.path.exists(SUB_EQ) and os.path.basename(os.path.realpath(".")) == "prod"
            and os.path.exists(os.path.join(eq, SUB_EQ))):
        previa = os.getcwd()
        try:
            os.chdir(eq)
            return _estado_equilibracion()
        finally:
            os.chdir(previa)
    return _estado_equilibracion(cola)


def _estado_equilibracion(cola=None):
    """
    Estado de la equilibración de esta carpeta (sub_eq.sh: menú 5.2 o makep replicas), o None si no hay:
    {"hecha": bool, "estado", "job", "texto"}. El job: el de squeue (nombre *_eq de esta carpeta), el de eq.info (lo
    escribe sub_eq.sh al arrancar) o el de replicas.json de la carpeta de arriba (eq_job de esta réplica)
    """
    from modulos.protocolo import SUB_EQ  # noqa: E402
    if not os.path.exists(SUB_EQ):
        return None
    hecha = flujo.restart_eq(".")
    cola = jobs_cola_aqui() if cola is None else cola
    en_cola = [j for j in cola if j[1].endswith("_eq")]
    if hecha:
        linea = restart_desbordado(hecha)
        import comprobar_eq  # noqa: E402  (eq_check.json: la comprobación del final de sub_eq.sh)
        chequeo = comprobar_eq.leer(".")
        mal = chequeo is not None and not chequeo.get("ok", True)
        fuera = (chequeo or {}).get("fuera") or []  # ligandos o iones que se fueron de su sitio (solo aviso)
        pose = (chequeo or {}).get("pose") or []  # en su sitio con otra pose (antes era una salida)
        return {"hecha": True, "estado": "COMPLETED", "job": None, "chequeo": chequeo,
                "texto": f"done ({hecha})" + (f" \033[31mbut overflowed at line {linea} (****): redo it with "
                                                   f"ntxo=2{RESET}" if linea else "")
                + (f" \033[31mbut its check found problems ({'. '.join(chequeo['problemas'][:2])}: "
                   f"{comprobar_eq.FICHERO}){RESET}" if mal else "")
                + (f" \033[33mbut {', '.join(fuera[:3])}{' and more' if len(fuera) > 3 else ''} left "
                   f"{'its' if len(fuera) == 1 else 'their'} site ({comprobar_eq.FICHERO}){RESET}" if fuera else "")
                + (f" \033[33m({', '.join(pose[:3])}{' and more' if len(pose) > 3 else ''} changed "
                   f"{'its' if len(pose) == 1 else 'their'} pose: {comprobar_eq.FICHERO}){RESET}" if pose else "")}
    if en_cola:
        job, _, estado, motivo, tiempo, nodo = en_cola[0]
        texto = f"{color(estado)} (job {job}"
        if estado == "RUNNING":
            texto += f", {tiempo} on {nodo})"
            prog = progreso_eq()
            if prog:
                texto += f" · {prog[0]} {prog[1]:.0f}% ({_hace(prog[2])} ago)"
        else:
            texto += f": {motivo})" if motivo and motivo != "None" else ")"
        return {"hecha": False, "estado": estado, "job": job, "texto": texto}
    job = None
    try:
        with open("eq.info") as f:
            job = dict(p.split("=", 1) for p in f.read().split() if "=" in p).get("job")
    except OSError:
        pass
    if not job:
        replica, paso = proyecto.replica_de()
        # replicas.json de la carpeta de las réplicas: la de arriba (rN) o dos más arriba (rN/eq)
        job = proyecto.registro_replicas(os.path.join(*([".."] * (2 if paso else 1)))).get("replicas", {}).get(
            replica or os.path.basename(os.getcwd()), {}).get("eq_job")
    if not job or not str(job).isdigit():
        return {"hecha": False, "estado": "?", "job": None, "texto": "not done (no *eq_press.rst and no queued job)"}
    estado, duracion = estados_sacct([int(job)]).get(int(job), ("?", ""))
    texto = f"{color(estado)} (job {job}" + (f", {duracion})" if duracion else ")")
    if not estado.startswith(("COMPLETED", "RUNNING", "PENDING", "?")):
        for f in ("eq.out", "eq.err"):
            try:
                with open(f, errors="replace") as fh:
                    error = next((l.strip() for l in fh if re.search(r"\bERROR\b|Error", l)), None)
            except OSError:
                error = None
            if error:
                texto += f"\n                \033[31m{f}: {error[:110]}{RESET}"
                break
    return {"hecha": False, "estado": estado, "job": job, "texto": texto}


def prod_bloques_hechos():
    """Bloques de producción hechos en la carpeta (con la serie de sub_prod.sh si lo hay)"""
    leido = amber_md.leer_sub()
    if leido:
        serie = leido["serie"]
    else:
        tops = [t for t in ficheros(EXT_TOP) if not es_top_stripeado(t)]
        serie = amber_md.serie_estandar(os.path.splitext(tops[0])[0]) if tops else None
    return len(amber_md.bloques_hechos(serie)) if serie else 0


def resumen_equilibracion(eq):
    """Sección EQUILIBRACION mientras no hay bloques de producción"""
    if eq is None:
        return
    print("EQUILIBRATION")
    print(f"  State:        {eq['texto']}")
    print()


def corte_membrana(carpetas, top):
    """El cut (Å) de las entradas de makep de esas carpetas (el eq_press.in de la eq, el mdin de la producción) si es
    menor que el de la membrana y el sistema (top) tiene membrana, o None: makep replicas les daba el del agua (8 Å)
    a las réplicas nuevas de un sistema con membrana, del 06/11 al 21/11/2026 (protocolo.corte_bajo_membrana)"""
    from modulos.protocolo import corte_entradas, corte_bajo_membrana, tiene_membrana
    corte = corte_entradas(carpetas)
    if corte is None or not corte_bajo_membrana(corte, True) or not top or not tiene_membrana(top):
        return None
    return corte


def texto_corte_membrana(corte, quien, derivado=False):
    """El aviso de status de corte_membrana. quien: "this replica runs", "r1 and r2 run"... derivado: un proyecto de
    makep system derive, que toma el cut de su padre (rehacer sus réplicas no lo cambia: hay que rehacer el padre)"""
    from modulos.protocolo import CORTE_MEMBRANA
    texto = (f"{quien} with a cut of {corte:g} A, and the system has a membrane (makep uses {CORTE_MEMBRANA:g} A with "
             "one, the cut of Lipid21). makep replicas gave the cut of water to the replicas of a membrane made from "
             "06/11/2026 to 21/11/2026 by mistake. ")
    if derivado:
        return texto + ("This project took it from its parent: redo the replicas of the parent (makep replicas --redo "
                        "rN -q <queue> there) and derive it again")
    return texto + ("To redo a replica (its blocks are kept with the previous attempt): makep replicas --redo rN -q "
                    "<queue> (from the folder of the replicas)")


def resumen_produccion(eq=None):
    """Progreso de makep prod: bloques hechos, bloque en curso (mdinfo), fin estimado y cadena de jobs"""

    leido = amber_md.leer_sub()
    if not leido or not leido["name"] or leido["total"] is None:
        return
    nombre, total, serie = leido["name"], leido["total"], leido["serie"]
    from modulos import rendimiento  # aquí: solo con una producción
    rendimiento.recoger(["."])  # los bloques acabados, al fichero de velocidades del sitio (makep site speeds)
    hechos = [b for b in amber_md.bloques_hechos(serie) if b <= total]
    n_hechos = len(hechos)
    ns = amber_md.ns_por_bloque()
    nstlim = None
    try:
        with open("mdin") as f:
            nstlim = valor_namelist(f.read(), "nstlim", entero=True)
    except OSError:
        pass

    print("PRODUCTION")
    ns_txt = f" ({n_hechos * ns:g}/{total * ns:g} ns)" if ns else ""
    huecos = sorted(set(range(1, max(hechos) + 1)) - set(hechos)) if hechos else []
    print(f"  Blocks:       {n_hechos}/{total} done{ns_txt}"
          + (f"   \033[33mmissing: {', '.join(map(str, huecos[:10]))} (deleted?){RESET}" if huecos else ""))

    ids = []
    if os.path.exists(amber_md.JOBS_FILE):
        with open(amber_md.JOBS_FILE) as f:
            ids = [int(l) for l in f.read().split() if l.isdigit()]
    estados = estados_sacct(ids)

    info = {}
    if os.path.exists("prod.info"):
        with open("prod.info") as f:
            info = dict(p.split("=", 1) for p in f.read().split() if "=" in p)
    job_actual = int(info["job"]) if info.get("job", "").isdigit() else None
    corriendo = job_actual is not None and estados.get(job_actual, ("",))[0].startswith("RUNNING")

    if corriendo and "bloque" in info:
        nstep, velocidad = leer_mdinfo()
        edad = _edad("mdinfo") if os.path.exists("mdinfo") else None
        texto = f"  Running:      block {info['bloque']}"
        if nstep is not None and nstlim and edad is not None and edad < 1800:
            texto += f" · {100 * nstep / nstlim:.0f}%"
        if velocidad:
            texto += f" · {velocidad:.1f} ns/day"
        texto += f" · job {job_actual} on {info.get('nodo', '?')}"
        if edad is not None:
            texto += f" (mdinfo from {_hace(edad)} ago)"
        print(texto)
        if velocidad and ns and nstlim and nstep is not None:
            resto_bloque = (nstlim - nstep) / nstlim * ns / velocidad * 86400
            resto_total = resto_bloque + (total - n_hechos - 1) * ns / velocidad * 86400
            fin_bloque = time.strftime("%H:%M", time.localtime(time.time() + resto_bloque))
            fin_total = time.strftime("%d/%m %H:%M", time.localtime(time.time() + resto_total))
            print(f"  Estimated:    block {info['bloque']} ~{fin_bloque} · "
                  f"all {total} ~{fin_total} (not counting queue waits)")

    if ids:
        cuenta = {}
        for i in ids:
            estado = estados.get(i, ("?",))[0]
            cuenta[estado] = cuenta.get(estado, 0) + 1
        espera = ""
        if eq and not eq["hecha"] and set(cuenta) == {"PENDING"}:
            espera = "   waiting for the equilibration to finish" + (f" (job {eq['job']})" if eq["job"] else "")
        print("  Chain:        " + ", ".join(f"{n} {color(e)}" for e, n in cuenta.items())
              + (f"   (jobs {ids[0]}..{ids[-1]}){espera}" if ids[0] != ids[-1] else f"   (job {ids[0]}){espera}"))
        fallidos = [i for i in ids if estados.get(i, ("",))[0].startswith(("FAILED", "TIMEOUT", "OUT_OF_MEMORY", "NODE_FAIL"))]
        desbordada = False
        for i in fallidos[:1]:
            error = linea_error("prod", i)
            if error:
                print(f"                \033[31m{error}{RESET}")
            for linea in error_amber(error):
                print(f"                \033[31m{linea}{RESET}")
                desbordada = desbordada or DESBORDADAS in linea
        activos = [i for i in ids if estados.get(i, ("",))[0].startswith(("RUNNING", "PENDING"))]
        # sin estado de sacct (no contesta, o no tiene el job): lo que diga squeue. Antes se daban por acabados y se
        # decía que makep prod siguiera con la cadena aún corriendo
        desconocidos = [i for i in ids if i not in estados]
        if desconocidos:
            en_cola = {str(j[0]) for j in _squeue()}
            activos += [i for i in desconocidos if str(i) in en_cola]
        sin_eq = bool(eq and not eq["hecha"] and not n_hechos)
        chequeo_eq = (eq or {}).get("chequeo") or {}
        restart_ultimo = amber_md.restart_de(serie, max(hechos)) if hechos else True
        if activos or (desconocidos and not estados):
            pass  # la cadena sigue (o no se sabe: sacct no contestó)
        elif not activos and sin_eq:  # la producción no tiene de dónde partir: hay que repetir la equilibración
            replica, paso = proyecto.replica_de()
            # sub_eq.sh sigue desde el último paso acabado (los copia al acabar cada uno)
            print("  \033[33mNo jobs left and the equilibration has not finished: sbatch sub_eq.sh in "
                  + ("../eq" if replica and paso else "its folder")
                  + f" goes on from its last finished step (then here: makep prod -q <queue> --rst "
                  f"{'../eq/' if replica and paso else ''}{nombre}_eq_press.rst --after <its job>)"
                  + (f", or makep replicas --redo {replica} -q <queue> (from the folder with the replicas, "
                     f"{'../..' if paso else '..'}) starts the replica again" if replica else "")
                  + RESET)
        elif not n_hechos and chequeo_eq and not chequeo_eq.get("ok", True):
            # makep prod no parte de una equilibración que no pasó su comprobación (antes: "makep prod continues")
            print(f"  \033[33mNo jobs left: the equilibration check found problems (eq_check.json), and makep prod "
                  f"does not start from it. Fix them, or makep prod -q <queue> --ignore-eq-check to go on{RESET}")
        elif not restart_ultimo and n_hechos < total:  # el .x copiado y su restart no (cuota, un kill):
            # makep prod se niega a seguir
            ultimo = max(hechos)
            print(f"  \033[33mNo jobs left and block {ultimo} has no restart (its copy failed?): delete "
                  f"{amber_md.nombre_bloque(serie, ultimo, '')}.* and makep prod -q <queue> runs it "
                  f"again{RESET}")
        elif n_hechos < total and not desbordada:  # con la partida rota, relanzar fallaría igual
            print(f"  \033[33mNo jobs left and blocks are missing: makep prod -q <queue> "
                  f"continues from block {max(hechos, default=0) + 1}{RESET}")
    print()


def _montado_fuente(c, cadena, numero, icode=""):
    """True si el build con la configuración c monta ese residuo: su cadena está en chains y remove no lo quita"""
    import sistema_utils as su  # noqa: E402
    g = c["general"]
    if g.get("chains", "all") != "all" and cadena not in {x.strip() for x in g["chains"].split(",")}:
        return False
    try:
        rangos = su.leer_remove(g.get("remove"))
    except ValueError:
        rangos = []
    return not su.quitado({"cadena": cadena, "resi": numero, "icode": icode}, rangos)


def _es_ensamblaje(c, fte, aviso):
    """True si las cadenas que monta c (chains) son las del ensamblaje del review (fuente "ensamblaje") o las de otra
    copia suya (otro ensamblaje del fichero sin ninguna de sus cadenas): el aviso de 'chains = A proposed' ya no
    aplica. Con chains = all no lo son: ese aviso sale cuando el fichero tiene más cadenas que el ensamblaje"""
    g = c["general"]
    if g.get("chains", "all") == "all":
        return False
    e = fte.get("ensamblaje") or {}
    suyas = set(e.get("cadenas") or [])
    copias = [set(x.get("cadenas") or []) for x in e.get("otros") or []]
    proteina = set(suyas).union(*copias)  # las cadenas de proteína: las de los ensamblajes y las que nombra el aviso
    m = re.search(r"and the file has ([^(:]+)", aviso)
    proteina.update(x.strip() for x in (m.group(1).split(",") if m else []))
    montadas = {x.strip() for x in g["chains"].split(",")} & proteina
    return bool(suyas) and (montadas == suyas or any(x and montadas == x and not x & suyas for x in copias))


def avisos_fuente(r, ancho=100):
    """Lo de la fuente que hay que tener presente al leer los resultados, y que solo dice review.txt: las mutaciones
    de ingeniería que siguen en lo que se monta y el ensamblaje biológico cuando lo que se monta no lo es (los avisos
    del review). Se mira lo que monta el build: cada estado de system.conf (con estados solo se montan ellos) con su
    chains, su remove y sus [mutations] (los de la base y los de [state X: mutations]). Una mutación sale si su
    residuo se monta sin una línea activa que lo cambie: en todos los estados, 'the run is of the mutant'. En
    algunos, en cuáles. En ninguno, nada. [] sin review.json"""
    import sistema_utils as su  # noqa: E402
    b = os.path.join(r, proyecto.BUILD)
    rev = leer_review(b)  # o el revision.json de antes
    if rev is None:
        return []
    fte = rev.get("fuente") or {}
    try:
        p = su.leer_conf(su.ruta_conf(b))
        confs = [(e, su.conf_estado(p, e)) for e in su.estados(p) or [None]]
    except (OSError, ValueError, KeyError, su.configparser.Error, su.ConfMal):
        return []

    def donde(en):
        """'' si es en todo lo que se monta, 'in state X' si solo en algunos estados"""
        if len(en) == len(confs):
            return ""
        return f"in state{'s' if len(en) > 1 else ''} {', '.join(en)}"

    res = []
    for aviso in fte.get("avisos") or []:
        m = re.match(r"engineered mutation (\S+): (([^\s:]+):(-?\d+)(\S*)) ", aviso)
        if m:
            en = [e for e, c in confs if _montado_fuente(c, m.group(3), int(m.group(4)), m.group(5))
                  and m.group(2).upper() not in {k.upper() for k in c["mutations"]}]
            if en:
                res.append(f"engineered mutation {m.group(1)} ({m.group(2)}): "
                           + (f"{donde(en)}, " if donde(en) else "") + "the run is of the mutant")
        elif aviso.startswith("biological assembly"):
            # "chains = A proposed" (assembly_subset) solo si lo que se monta no es el ensamblaje. El de las copias
            # de simetría que no están en el fichero (assembly_symmetry) sigue: chains no las pone
            en = [e for e, c in confs if not (": chains = " in aviso and _es_ensamblaje(c, fte, aviso))]
            if en:
                aviso = (f"{donde(en)[3:]}: " if donde(en) else "") + aviso
                res.append(aviso if len(aviso) <= ancho else aviso[:ancho - 3] + "...")
    return res


# Los estados de sacct de un job que no hizo lo suyo (los demás: COMPLETED, o aún espera o corre)
ACABO_MAL = ("FAILED", "CANCELLED", "TIMEOUT", "OUT_OF_MEMORY", "NODE_FAIL", "BOOT_FAIL", "DEADLINE", "PREEMPTED")


def _top_build(r, estado):
    """El .parm7 del build de un estado del proyecto, esté o no"""
    return os.path.join(proyecto.carpeta_build(r, estado), f"{proyecto.nombre(r, estado)}.parm7")


def builds_fallidos(r, estados):
    """{estado: (texto de su línea Build, su salida o None)} de los estados sin topología cuyo último build (el del
    registro de 01_build/, system_jobs.json) acabó mal según sacct, con una línea de su salida (linea_fallo). Si se
    canceló porque falló un job de los parámetros que esperaba, ese job y su salida (si el registro no dice a cuáles
    esperaba, que se miren las salidas de los parámetros). No están los que pararon antes de tleap por la protonación
    (tienen su mensaje), ni de los que sacct no dice nada. La salida, None si no hay nada que leer en ella. Una sola
    llamada a sacct para todos, y ninguna si no hay por quién preguntar"""
    import sistema_utils as su  # noqa: E402
    from modulos import sistema_envio  # aquí: solo con un proyecto
    build = os.path.join(r, proyecto.BUILD)
    registro = sistema_envio.leer_registro(build)
    ultimos = {}
    for e in estados if registro else []:
        job = sistema_envio.ultimo_build(registro, e)
        if job and not os.path.isfile(_top_build(r, e)) and not su.parada_protonacion_actual(build, e):
            ultimos[e] = (job, sistema_envio.esperados(registro, job))
    ids = sorted({int(i) for job, antes in ultimos.values() for i in antes + [job] if i.isdigit()})
    mal = {str(i): x[0] for i, x in estados_sacct(ids).items() if x[0].startswith(ACABO_MAL)}
    res = {}
    for e, (job, antes) in ultimos.items():
        if job not in mal:
            continue
        culpable = next((i for i in antes if i in mal), job) if mal[job].startswith("CANCELLED") else job
        etiqueta = (registro.get(culpable) or {}).get("etiqueta") or "a job"
        quien = "the last build" if culpable == job else f"{etiqueta}, which the last build waited for,"
        salida = os.path.join(proyecto.BUILD, f"system_{etiqueta}_{culpable}.out")
        linea = linea_fallo(os.path.join(r, salida))
        texto = (f"not built: {quien} ended {color(mal[culpable])} (job {culpable})\n{'':<16}"
                 + (f"\033[31m{salida}: {linea}{RESET}" if linea else
                    f"{salida} is empty" if linea is not None else f"there is no {salida}"))
        # no llegó a empezar, y su registro no dice a qué jobs esperaba: dónde mirar, sin nombrar a ninguno. Si hay
        # alguna salida (glob da también un enlace roto)
        if (linea is None and mal[job].startswith("CANCELLED") and "espera" not in registro[job]
                and any(map(os.path.isfile, glob.glob(os.path.join(glob.escape(build), "system_params_*.out"))))):
            texto += (f"\n{'':<16}a job that it waited for may have failed: look at the outputs of the parameters "
                      f"({proyecto.BUILD}/system_params_*.out)")
        res[e] = (texto, salida if linea else None)
    return res


def resumen_proyecto(r):
    """makep status en la carpeta del proyecto (01_build/, 02_min/, r1...): cómo va cada paso de cada estado y cuál
    es el siguiente"""
    import replicas  # aquí: replicas importa status, y con replicas.py como script arriba se cargaría otra copia
    from modulos.protocolo import SUB_MIN  # noqa: E402
    print("PROJECT")
    jobs = _squeue()
    if not proyecto.conf(r):
        # el review en cola o corriendo (antes decía que se lanzara el review aunque ya estuviera en cola)
        j = proyecto.jobs_de(os.path.join(r, proyecto.BUILD), r"_(system_review|sistema_revisar)_", jobs)
        if j:
            print(f"  Review:       {color(j[0][2])} (job {j[0][0]})\n\nNext: when it finishes, read "
                  f"{proyecto.BUILD}/review.txt and check {proyecto.BUILD}/system.conf\n")
        else:
            print("  Build:        not reviewed yet\n\nNext: makep system review <pdb or code> -q <queue>\n")
        return
    for k, aviso in enumerate(avisos_fuente(r)):  # review.txt queda atrás: lo que cambia cómo se leen los resultados
        print(f"  {'Source:' if k == 0 else '':<14}\033[33m{aviso}\033[0m")
    j_builds = proyecto.jobs_build(r, jobs)
    cola = None
    siguiente = []  # lo primero que falta (y no está en cola) de cada estado
    en_cola = ["the build"] if j_builds else []  # lo del proyecto que espera en la cola
    hay_replicas = False
    todos = proyecto.estados(r) or [None]
    # el build en la cola de cada estado sin montar: el de otro (--state) no lo monta, y su último build pudo fallar.
    # Con la topología hecha, cualquiera del proyecto
    from modulos import sistema_envio  # aquí: solo con un proyecto
    registro = sistema_envio.leer_registro(os.path.join(r, proyecto.BUILD)) if j_builds else {}
    suyos = {e: next(iter(j_builds), None) if os.path.isfile(_top_build(r, e))
             else sistema_envio.build_del_estado(registro, j_builds, e) for e in todos}
    fallidos = builds_fallidos(r, [e for e in todos if not suyos[e]])
    # los estados que no pueden seguir (sin topología y sin un build suyo en la cola): con alguno, makep min y makep
    # replicas se proponen solo para los que pueden, con su --state (sin él irían también a los parados: con el build
    # de otro en la cola, su minimización lo esperaría y no encontraría su topología)
    parados = [e for e in todos if e and not suyos[e] and not os.path.isfile(_top_build(r, e))]
    comunes = {}  # {(lo de antes de --state, lo de detrás): los estados que comparten ese paso}

    def proponer(orden, detras=""):
        """Un paso de siguiente para este estado: uno solo para todos los que lo comparten"""
        comunes.setdefault((orden, detras), []).append(estado)
        siguiente.append((orden, detras))

    def texto_paso(paso):
        if isinstance(paso, str):
            return paso
        return paso[0] + (f" --state {' '.join(comunes[paso])}" if parados else "") + paso[1]
    for estado in todos:
        if estado:
            print(f"  {estado}")
        desfasado = []
        nombre = proyecto.nombre(r, estado)
        top = _top_build(r, estado)
        j_build = suyos[estado]
        fallo, salida = fallidos.get(estado, ("not built", None))
        if os.path.isfile(top):
            texto = f"built ({os.path.relpath(top, r)})"
            import sistema_utils as su  # noqa: E402
            bdir = proyecto.carpeta_build(r, estado)
            pendientes = su.protonacion_pendiente(bdir)
            # otra configuración u otros parámetros desde el build (ronda 5 del cluster: el finish del sitio falló,
            # el build y la min se cancelaron, y status decía "fix the minimization" sobre la topología de antes)
            desfasado = [] if j_build else su.build_desfasado(bdir, os.path.join(r, proyecto.BUILD), estado)
            if desfasado:
                texto += f" \033[33mbut {' and '.join(desfasado)} changed since the build\033[0m"
                siguiente.append(f"makep system build -q <queue> --overwrite{' --state ' + estado if estado else ''} "
                                 f"(in {proyecto.BUILD}/: makep system says what changed and what is missing)")
            elif pendientes:  # la protonación sobre el modelo del build: makep min y replicas paran hasta decidirlo
                texto += (" \033[33mbut on the built model the pKa gives another charge state to "
                          + ", ".join(f"{x['clave']} ({x['montado']} -> {x['modelo']})" for x in pendientes)
                          + "\033[0m")
                siguiente.append(flujo.siguiente("protonation", fichero=os.path.relpath(
                    os.path.join(bdir, su.FICHERO_PROTONACION), r)))
            est = [] if desfasado else su.estereo_pendiente(bdir)
            if est:  # un ligando con la otra configuración que en su CCD: makep min y replicas paran hasta decidirlo
                texto += (" \033[33mbut " + ", ".join(f"{x['resn']} {x['clave']} has {su.texto_estereo(x)}"
                                                    for x in est) + "\033[0m")
                siguiente.append(flujo.siguiente("stereo"))
        elif j_build:
            texto = f"{color(j_build[2])} (job {j_build[0]})"
        else:
            texto = fallo
        # el último build paró antes de tleap por la protonación sobre el modelo (con este system.conf)
        import sistema_utils as su  # noqa: E402
        parada = [] if j_build else su.parada_protonacion_actual(os.path.join(r, proyecto.BUILD), estado)
        if parada:
            texto += ("  \033[33m(the last build stopped before tleap: on the built model "
                      + ", ".join(f"{x['clave']} {x['montado']} -> {x['modelo']}" for x in parada[:3])
                      + (" ..." if len(parada) > 3 else "") + ")\033[0m")
            siguiente.append(f"makep system build -q <queue> --apply-protonation-check or --keep-protonation"
                             f"{' --state ' + estado if estado else ''} (in {proyecto.BUILD}/: makep system says why)")
        elif not j_build and not os.path.isfile(top):
            siguiente.append((f"look at {salida} (why it failed) and fix it" if salida else
                              "check 01_build/system.conf (and review.txt)") + ", then makep system build -q <queue>"
                             # con el de otro estado en la cola, uno de todos no se enviaría
                             + (f" --state {estado}" if j_builds else ""))
        print(f"  Build:        {texto}")
        # un proyecto derivado (makep system derive): de dónde sale, y sin minimización propia (cada réplica minimiza
        # alrededor del ligando nuevo al empezar su equilibración)
        import derivacion  # noqa: E402
        derivado = None if estado else derivacion.leer_derivado(proyecto.carpeta_build(r))
        if derivado:
            print(f"  Derived from: {os.path.relpath(derivado['padre']['ruta'], r)} "
                  f"({derivacion.texto_cambios(derivado)}), "
                  + ", ".join(f"{rep} from its {rep}" + (f" at {v['ns']:.1f} ns" if v.get("ns") is not None else "")
                              for rep, v in (derivado.get("replicas") or {}).items()))
        mdir = proyecto.carpeta_min(r, estado)
        hecha = flujo.restart_min2(mdir, nombre)
        j_min = proyecto.job_min(r, estado, jobs)
        chequeo = None
        # antes que hecha: una minimización que se rehace (makep min --overwrite) salía "done" con la de antes
        tipo = "derived" if derivado else "normal"
        if not flujo.tiene(tipo, "min"):
            texto = "in each replica (around the new ligand, at the start of its equilibration)"
        elif j_min:
            texto = f"{color(j_min[2])} (job {j_min[0]})" + (" waiting for the build" if j_build else "")
            en_cola.append("the minimization")
        elif hecha:
            texto = f"done ({os.path.relpath(hecha, r)})"
            import comprobar_min  # noqa: E402
            chequeo = comprobar_min.leer(mdir)
            if chequeo and not chequeo.get("ok"):
                n = {k: len(chequeo.get(k) or []) for k in ("anillos", "quirales", "isomeros", "nucleos")}
                texto += (" \033[31mbut the structure check failed\033[0m (" + ", ".join(
                    f"{n[k]} {t}" for k, t in (("anillos", "pierced rings"), ("quirales", "inverted chiral centres"),
                                               ("isomeros", "cis/trans flips"),
                                               ("nucleos", "deformed cluster cores")) if n[k])
                    + f": {os.path.relpath(os.path.join(mdir, comprobar_min.FICHERO), r)})")
                if n["nucleos"]:
                    siguiente.append("a cluster core deformed: look at the force constants of its site "
                                     "(parameters/metal_*/site.json, mcpb_angles = floor in system.conf), makep system "
                                     "params and build again, then makep min")
                if n["anillos"] or n["quirales"] or n["isomeros"]:
                    siguiente.append(("the minimization stopped at its cycles with a high GMAX: "
                                      f"{comprobar_min.SEGUIR} first" if chequeo.get("sin_converger") else
                                      "with a membrane, makep system build -q <queue> --overwrite --repack and makep "
                                      "min again" if chequeo.get("membrana", True)
                                      and chequeo.get("empaquetado", chequeo.get("solo_lipidos", True)) else
                                      "look at those residues in the build, fix them and build and minimize again")
                                     + " (or makep replicas ... --ignore-min-check to go on anyway)")
            elif chequeo and chequeo.get("sin_converger"):
                # sin problemas de estructura, pero paró por pasos con el GMAX alto: dicho, con cómo seguir
                # (con réplicas ya hechas desde ella no se propone seguir: las siguientes saldrían de otra estructura)
                texto += comprobar_min.texto_status(chequeo, bool(proyecto.replicas_estado(r, estado)))
        elif os.path.exists(os.path.join(mdir, SUB_MIN)):
            if not os.path.exists(os.path.join(mdir, "min.out")):  # no llegó a empezar: su build (o lo que el
                # build esperaba) falló y SLURM la canceló
                texto = "\033[31mcancelled before it started\033[0m (what it waited for failed?)"
            else:
                texto = (f"\033[31mfailed or cancelled\033[0m (see "
                         f"{os.path.relpath(os.path.join(mdir, 'min.out'), r)} and the min*.o)")
            if not desfasado and estado not in parados:  # con el build por hacer o rehacer, primero el build
                # un makep min --continue que falló: se sigue otra vez desde la minimización de antes (apartada)
                seguir = " --continue (it goes on from the previous minimization)" if proyecto.min2_apartada(
                    mdir, nombre, EXT_RESTART) and "makep min --continue" in proyecto.texto(
                        os.path.join(mdir, "min2.in")) else ""
                proponer("fix the minimization and makep min -q <queue>", f"{seguir} (the replicas that waited for it: "
                         "makep replicas --redo rN -q <queue>)")
        else:
            texto = "not done"
            if (os.path.isfile(top) or j_build) and not desfasado:
                proponer(flujo.ordenes(tipo, hasta="min"))
        print(f"  Minimization: {texto}")
        carpeta = proyecto.carpeta_replicas(r, estado)
        reps = proyecto.replicas_en(carpeta)
        if not reps and not flujo.tiene(tipo, "min"):
            print("  Replicas:     none yet")
            if os.path.isfile(top) and not desfasado and not j_build:
                siguiente.append(flujo.ordenes(tipo, n=len(derivado.get("replicas") or []) or 1))
        elif not reps:
            print("  Replicas:     none yet")
            if (hecha or j_min) and os.path.isfile(top) and not desfasado and not (chequeo and not chequeo.get("ok")):
                proponer(flujo.ordenes(tipo, desde="replicas"), " (they wait for the minimization if it is still "
                         "running)")
        else:
            hay_replicas = True
            cola = replicas.jobs_en_cola() if cola is None else cola
            bajos = {}
            for rep in reps:
                ruta = os.path.relpath(os.path.join(carpeta, rep))
                print(f"  {ruta + ':':<14}{replicas.estado_replica(ruta, cola)}")
                corte = corte_membrana(proyecto.partes_replica(ruta), top) if os.path.isfile(top) else None
                if corte:
                    bajos.setdefault(corte, []).append(rep)
            for corte, cuales in bajos.items():
                quien = (f"{', '.join(cuales[:-1])} and {cuales[-1]} run" if len(cuales) > 1 else f"{cuales[0]} runs")
                print(f"  \033[33m{'Cut:':<14}{texto_corte_membrana(corte, quien, bool(derivado))}\033[0m")
    if not siguiente and en_cola and not hay_replicas:
        # con todo lo que toca ya en la cola, el Next es esperar (acababa sin Next, y el manual dice que acaba con
        # él)
        quien = list(dict.fromkeys(en_cola))
        siguiente.append(f"nothing to do until {' and '.join(quien)} in the queue "
                         f"{'finish' if len(quien) > 1 else 'finishes'}, then makep status again")
    if siguiente:
        print("\nNext: " + "\n      ".join(dict.fromkeys(texto_paso(x) for x in siguiente)))
    if hay_replicas:
        print("\nEach replica: cd rN/prod && makep status")
        print("From here, in every replica: makep pipeline -q <queue> --jobs rmsd sasa (or --outdated), "
              "makep submit-<job>, makep prod --more N")
        print("Compare the replicas: makep compare   ·   all in one HTML: makep report")
        print("One conformational landscape for all the replicas and states: makep landscape -q <queue>")
    import informe_landscape
    for linea in informe_landscape.lineas_status("."):
        print(f"\n{linea}" if not linea.startswith("  ") else linea)
    print()


def resumen_carpeta_vacia():
    """Una carpeta sin simulación: si hay un PDB/mmCIF, cómo empezar el proyecto. True si lo ha dicho"""
    estructuras = sorted(glob.glob("*.pdb") + glob.glob("*.cif"))
    if ficheros(EXT_TOP) or ficheros(EXT_TRAYECTORIA) or not estructuras:
        return False
    print(f"No simulation here, only {', '.join(estructuras)}. To start a project from it:")
    print(f"  makep system review {estructuras[0]} -q <queue>   (everything goes in 01_build/, 02_min/, r1/...)\n")
    return True


# Mientras corre makep status (main), una sola foto de squeue con todos los campos, de la que salen las demás
# consultas (_squeue): antes tres squeue por réplica. Fuera de main, y siempre con
# estricto (lo que impide enviar dos veces), la de ese momento. None: sin foto; []: aún sin pedir; [filas]: la foto
_CAMPOS_FOTO = "%i|%j|%T|%r|%M|%N|%Z"
_FOTO = None


def _squeue(campos="%i|%j|%T|%Z", estricto=False):
    """proyecto.squeue con esos campos, de la foto de makep status si la hay (_FOTO)"""
    todos, pedidos = _CAMPOS_FOTO.split("|"), campos.split("|")
    if estricto or _FOTO is None or not set(pedidos) <= set(todos):
        return proyecto.squeue(campos, estricto)
    if not _FOTO:
        _FOTO.append(proyecto.squeue(_CAMPOS_FOTO))
    pos = [todos.index(c) for c in pedidos]
    return [tuple(f[k] for k in pos) for f in _FOTO[0]]


def main():
    global _FOTO
    _FOTO = []
    try:
        return _main()
    finally:
        _FOTO = None


def _main():
    d = proyecto.lugar(".")
    if d["tipo"] == "replica":  # rN con eq/ y prod/: lo de su producción (que enseña también la equilibración)
        os.chdir(proyecto.partes_replica(d["replica"])[1])
    if d["tipo"] in ("raiz", "build", "min") or (d["tipo"] == "estado" and d["raiz"]):
        os.chdir(d["raiz"])  # el proyecto entero, con rutas desde su carpeta
        print(f"\n{os.getcwd()}\n")
        resumen_proyecto(d["raiz"])
        return 0
    print(f"\n{os.getcwd()}\n")
    if d["tipo"] == "estado":  # carpeta con r1, r2... fuera de un proyecto
        import replicas
        replicas.mostrar_estado(replicas.leer_registro())
        import informe_landscape
        for linea in informe_landscape.lineas_status("."):
            print(linea)
        print()
        return 0
    if d["tipo"] is None and resumen_carpeta_vacia():
        return 0
    if d["tipo"] == "eq":  # la equilibración de una réplica: su estado y dónde mirar la producción
        eq = estado_equilibracion()
        if eq:
            resumen_equilibracion(eq)
        print(f"Production of {os.path.basename(d['replica'])}: cd ../prod && makep status\n")
        return 0
    inventario = datos_sistema()  # una vez: el bloque SISTEMA y lo desactualizado
    completa = resumen_sistema(inventario)
    eq = estado_equilibracion()
    chequeo = (eq or {}).get("chequeo") or {}
    # también con bloques si su comprobación encontró algo o un ligando se fue de su sitio (el aviso que no para la
    # producción: antes desaparecía en cuanto había un bloque)
    if eq and (not eq["hecha"] or not prod_bloques_hechos() or not chequeo.get("ok", True) or chequeo.get("fuera")
               or chequeo.get("pose")):
        resumen_equilibracion(eq)
    resumen_produccion(eq)
    corte = corte_membrana([".", os.path.join("..", "eq")],
                           next((t for t in ficheros(EXT_TOP) if not es_top_stripeado(t)), None))
    if corte:
        import derivacion
        derivado = d.get("raiz") and derivacion.leer_derivado(proyecto.carpeta_build(d["raiz"]))
        print(f"  \033[33m{'Cut:':<14}{texto_corte_membrana(corte, 'this replica runs', bool(derivado))}\033[0m\n")
    en_cola = jobs_en_cola()
    resumen_analisis(completa, en_cola)
    for linea in lineas_equilibracion():
        print(f"  {linea}")
    import importlib
    import informes  # lo que dice cada análisis con lineas_status, por el registro (en su orden)
    for x in informes.INFORMES:
        if x.status:
            for linea in importlib.import_module(x.modulo).lineas_status():
                print(f"  {linea}")
    import informe_landscape  # un mapa conformacional hecho desde esta carpeta (makep landscape con carpetas)
    for linea in informe_landscape.lineas_status("."):
        print(f"  {linea}")
    pista_desactualizados(en_cola, inventario)
    print()
    return 0


if __name__ == "__main__":
    # Aquí y no en main(): quien la llame desde otro programa no le pasa sus argumentos
    argparse.ArgumentParser(prog="makep status", description="Status of the simulation of this folder, or of the "
                            "project: what is done, what is running and what comes next.").parse_args()
    sys.exit(main())
