# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
makep system params en el portal: qué parámetros faltan (los ligandos sin frcmod/lib, los metales con MCPB.py o
la QM: plan_parametros, plan_metales), sus jobs (enviar_parametros, enviar_metales, con Gaussian, ORCA o xTB), lo
que dice makep system de ellos (lineas_parametros, lineas_metales, motivo_fallo) y si cambiaron desde el build
(parametros_cambiados). Estaba en core_37/sistema.py.
"""

import json
import os
import re
import subprocess
import sys

from modulos.config import (GAUSSIAN, JOBS_PATH, MODULO_RESP, MOL_ENV_PATH, ORCA, PARAMS_BCC, PERFIL_SITIO, QUEUES, XTB,
                            resolver_cola)
from modulos import proyecto
from modulos.sistema_envio import (confs_efectivas, en_cola_otro_conf, enviar, meta_build, nombre_carpeta,
                                   texto_otro_conf)

if JOBS_PATH not in sys.path:
    sys.path.insert(0, JOBS_PATH)
import sistema_utils as su  # noqa: E402
import metales  # noqa: E402
from utils import ruta_compat, leer_json  # noqa: E402


def plan_parametros(confs, solo=None, rehacer=False):
    """
    Los ligandos con [parameters] RES = bcc / resp de esas configuraciones: ([(resn, metodo, estado, plan)] por hacer,
    [(resn, metodo, plan)] hechos, [errores]). Uno por ligando aunque esté en varios estados (los mismos ficheros)
    """
    import ligandos  # aquí: solo para los ligandos que hace makep
    pendientes, hechos, errores, vistos, pdbs = [], [], [], {}, {}
    for e, c, _ in confs:
        g = c["general"]
        errores += [x for x in su.errores_resn(c) if x not in errores]  # makep system params no pasa por comprobar_conf
        for resn, incluir in c["ligands"].items():
            metodo = su.metodo_parametros(c["parameters"].get(resn))
            if incluir != "yes" or not metodo or (solo and resn not in solo) or not su.resn_valido(resn):
                continue
            clave_pdb = (g.get("pdb"), g.get("model"))
            if clave_pdb not in pdbs:
                pdbs[clave_pdb] = su.residuos_conf(g)
            carpeta = os.path.dirname(su.ficheros_auto(resn)[0])
            copias = su.copias_ligando(c, pdbs[clave_pdb], resn)
            pl = ligandos.plan(resn, metodo, su.ruta_ccd(resn), copias,
                               {"gaff": g.get("gaff"), "resp_opt": g.get("resp_opt")}, carpeta,
                               metal=su.unidos_a_metal(pdbs[clave_pdb], c=c),
                               carga=su.carga_parametros(c["parameters"].get(resn)),
                               covalente=su.covalentes_de(pdbs[clave_pdb], copias), ph=su.ph_review() or ligandos.PH)
            if pl["error"]:
                if pl["error"] not in errores:
                    errores.append(pl["error"])
                continue
            receta = receta_ligando(metodo, pl, g)
            if resn in vistos:
                # Un ligando tiene una carpeta de parámetros para todos los estados (parameters/RES/): con otra receta
                # en otro estado no se puede montar (antes se planeaba solo la del primero y el build del otro paraba)
                otro, receta_otro = vistos[resn]
                distintas = [f"{k} {receta_otro[k]} / {receta[k]}" if k not in ("atoms", "source") else k
                             for k in receta if receta[k] != receta_otro[k]
                             and not (k == "resp_opt" and receta["method"] != receta_otro["method"])]
                if distintas:
                    errores.append(f"{resn}: {'state ' + e if e else 'one state'} asks for other parameters than "
                                   f"{'state ' + otro if otro else 'the common sections'} ({', '.join(distintas)}), "
                                   f"and a ligand has one folder of parameters for every state ("
                                   f"{os.path.relpath(carpeta)}/). Give it the same in all of them, or build those "
                                   "states as two projects")
                continue
            vistos[resn] = (e, receta)
            if pl["hecho"] and not rehacer:
                hechos.append((resn, metodo, pl))
                continue
            falta = sin_programas(resn, f"{resn} = {metodo}", ["Gaussian"] if metodo == "resp" else [])
            if falta:
                errores.append(f"{falta}. Give it bcc in [parameters] of {su.FICHERO_CONF}, or add [gaussian] to the "
                               "profile")
                continue
            pendientes.append((resn, metodo, e, pl))
    return pendientes, hechos, errores



def sin_programas(quien, por_que, programas):
    """Lo que pide un programa opcional del perfil de sitio que no está: Gaussian ([gaussian]: resp, qm = gaussian o
    mixed), ORCA ([orca]: qm = orca o mixed) o xTB ([xtb]: relax). Sin su sección makep system funciona, y solo lo
    que los pide da este error (antes, sin [gaussian] makep system se caía entero, KeyError) -> el texto o None"""
    dados = {"Gaussian": ("gaussian", GAUSSIAN), "ORCA": ("orca", ORCA), "xTB": ("xtb", XTB)}
    faltan = [x for x in programas if not dados[x][1]]
    if not faltan:
        return None
    return (f"{quien}: {por_que} needs {' and '.join(faltan)}, and the site profile ({PERFIL_SITIO}) has no "
            + " nor ".join(f"[{dados[x][0]}]" for x in faltan))



def receta_ligando(metodo, pl, g):
    """Lo que hace distintos los parámetros de un ligando (lo que mira ligandos.plan para darlos por hechos), con los
    nombres que se enseñan"""
    return {"method": metodo, "charge": f"{pl['carga']:+d}" if pl.get("carga") is not None else None,
            "atoms": tuple(pl.get("atomos") or ()), "source": pl.get("fuente"), "gaff": g.get("gaff"),
            "resp_opt": g.get("resp_opt") if metodo == "resp" else None}



def motivo_fallo(log, primero=False):
    """Por qué acabó mal un job de makep system, en una línea, o None: la última línea ERROR de su log (la primera con
    primero=True); si no hay, lo que dice slurmstepd (sin tiempo, sin memoria), el final de una traza de Python
    ('ValueError: ...') o el estado de sacct del job (su número va en el nombre del log, system_<acción>_<job>.out, al
    que apunta system_<acción>.out). Antes solo se leían las líneas ERROR: un job que se caía con una traza, por
    tiempo o por memoria salía como si no hubiera pasado nada"""
    try:
        with open(log, errors="replace") as f:
            texto = f.read()
    except OSError:
        return None
    lineas = texto.splitlines()
    errores = [ln.strip() for ln in lineas if ln.startswith("ERROR")]
    if errores:
        return errores[0] if primero else errores[-1]
    for ln in reversed(lineas):
        if "slurmstepd" in ln:
            if "TIME LIMIT" in ln.upper():
                return "the job ran out of time (TIMEOUT): send it again with more --time"
            if "oom" in ln.lower() or "memory" in ln.lower():
                return "the job ran out of memory (OUT_OF_MEMORY): send it again with more --mem"
            return ln.strip()
    if "Traceback (most recent call last)" in texto:
        traza = texto.rsplit("Traceback (most recent call last)", 1)[1].splitlines()
        ultima = next((ln.strip() for ln in reversed(traza) if ln.strip() and not ln.startswith((" ", "\t"))), None)
        if ultima:
            return f"Python error: {ultima[:200]}"
    m = re.search(r"_(\d+)\.out$", os.path.realpath(log))
    if m:
        import status  # noqa: E402  (aquí: status importa mucho y solo hace falta con un job que falló)
        estado = status.estados_sacct([int(m.group(1))]).get(int(m.group(1)), ("", ""))[0]
        if estado and not estado.startswith(("COMPLETED", "RUNNING", "PENDING")):
            return f"job {m.group(1)}: {estado} (sacct)"
    return None



def jobs_parametros_en_cola(estricto=False):
    """{resn: id} de los jobs de makep system params de esta carpeta que están en squeue. Con estricto (al enviar),
    RuntimeError (proyecto.SIN_SQUEUE) si squeue no contesta: antes "nada en cola" y se volvían a enviar los que ya
    estaban (un Gaussian de un día dos veces)"""
    aqui, res = os.path.realpath("."), {}
    prefijo, sufijo = f"{os.environ.get('USER', 'x')[:1]}_system_params_", f"_{nombre_carpeta()}"
    for i, nombre, carpeta in proyecto.squeue("%i|%j|%Z", estricto=estricto):
        if nombre.startswith(prefijo) and nombre.endswith(sufijo) and carpeta == aqui:
            res[nombre[len(prefijo):-len(sufijo)]] = i
    return res



def recursos_qm(args):
    """Lo que piden los jobs de Gaussian (RESP y los modelos de MCPB.py): config.GAUSSIAN con las CPUs de --cpus y
    2 GB por CPU (nunca menos que el mem_gb de config.GAUSSIAN)"""
    cpus = getattr(args, "cpus", None) or GAUSSIAN["cpus"]
    return dict(GAUSSIAN, cpus=cpus, mem_gb=max(GAUSSIAN["mem_gb"], 2 * cpus))



def recursos_orca(args):
    """Lo que piden los jobs de ORCA (los modelos QM con qm = orca): config.ORCA con los procesos de --cpus"""
    cpus = getattr(args, "cpus", None) or ORCA["cpus"]
    return dict(ORCA, cpus=cpus, mem_gb=max(8, ORCA["mem_gb_por_cpu"] * cpus))



def lineas_orca(args):
    """Las líneas del job para ORCA en la cola de -q (su entorno de QUEUES y MAKEP_ORCA) o None si la cola no lo tiene"""
    cola = QUEUES.get(resolver_cola(args.queue)) if getattr(args, "queue", None) else None
    if not cola or not cola.get("orca"):
        return None
    return list(cola["orca"]) + [f'export MAKEP_ORCA="{ORCA["dir"]}/orca"']



# Los jobs que ajustan cargas RESP (ligandos con resp, finish de MCPB.py) usan el resp de config.MODULO_RESP
LINEA_RESP = f'export MAKEP_RESP_MODULE="{MODULO_RESP}"'



def enviar_parametros(pendientes, args, rehacer=False):
    """Un job por ligando (BCC: 1 CPU. RESP: Gaussian con config.GAUSSIAN y --cpus). -> ({resn: id}, ok)"""
    try:
        en_cola = jobs_parametros_en_cola(estricto=not args.here)
    except RuntimeError as e:
        print(e)
        return {}, False
    ids = {}
    for resn, metodo, estado, pl in pendientes:
        motivo = pl["por_que"] or "remade (--overwrite)"
        if resn in en_cola:
            ids[resn] = en_cola[resn]
            print(f"  {resn}: {metodo} already queued (job {en_cola[resn]})")
            continue
        argumentos = ["--ligand", resn] + (["--state", estado] if estado else []) + (["--overwrite"] if rehacer else [])
        if args.here:
            python = os.path.join(os.path.expandvars(MOL_ENV_PATH), "bin", "python")
            python = python if os.path.exists(python) else sys.executable
            if subprocess.run([python, os.path.join(JOBS_PATH, "sistema_job.py"), "params"] + argumentos,
                              env=dict(os.environ, MAKEP_RESP_MODULE=MODULO_RESP)).returncode:
                return ids, False
            continue
        rec = recursos_qm(args) if metodo == "resp" else PARAMS_BCC
        job = enviar("params", argumentos, args, etiqueta=f"params_{resn}", cpus=rec["cpus"], mem_gb=rec["mem_gb"],
                     tiempo=rec["time"], extra=GAUSSIAN["init"] + [LINEA_RESP] if metodo == "resp" else ())
        if not job:
            return ids, False
        ids[resn] = job
        print(f"  {resn}: {metodo}, charge {pl['carga']:+d} ({motivo}): job {job}"
              + (f" ({rec['cpus']} CPUs, Gaussian)" if metodo == "resp" else ""))
    return ids, True



# Jobs de un sitio de MCPB.py: prep y finish son cortos (tleap, MCPB.py), small y large son Gaussian (config.GAUSSIAN)
METAL_CORTO = {"cpus": 1, "mem_gb": 4, "time": "2:00:00"}



def plan_metales(rehacer=False, solo=None, rehaciendo=(), estados=None):
    """
    Los sitios de [metals] X = mcpb de todos los estados (o de esos): ([(plan, estado)] por hacer, [plan] hechos,
    [errores]). Uno por carpeta de parameters/ (dos estados con el mismo sitio comparten sus parámetros). solo: esos
    sitios (A500). rehaciendo: ligandos que se van a rehacer (sus sitios también)
    """
    p = su.leer_conf()
    pendientes, hechos, errores, vistos, pdbs = [], [], [], set(), {}
    for e in (su.estados(p) or [None]) if estados is None else estados:
        c = su.conf_estado(p, e)
        pdb = c["general"].get("pdb")
        if not c.get("metals") or not pdb or not os.path.isfile(pdb):
            continue
        if (pdb, c["general"].get("model")) not in pdbs:
            pdbs[pdb, c["general"].get("model")] = su.residuos_conf(c["general"])
        for pl in metales.planes(p, e, os.getcwd(), pdbs[pdb, c["general"].get("model")], rehaciendo):
            if pl["error"]:
                if pl["error"] not in errores:
                    errores.append(pl["error"])
                continue
            if pl["carpeta"] in vistos or (solo and pl["grupo"]["nombre"] not in solo):
                continue
            vistos.add(pl["carpeta"])
            if pl["hecho"] and not rehacer:
                hechos.append(pl)
                continue
            texto, qm = metales.texto_sitio(pl["grupo"]), pl["receta"].get("qm")
            qm_pide = [x for x, usa in (("Gaussian", ("gaussian", "mixed")), ("ORCA", ("orca", "mixed"))) if qm in usa]
            faltan = [x for x in (sin_programas(texto, f"qm = {qm}", qm_pide),
                                  sin_programas(texto, "relax", ["xTB"] if pl["grupo"].get("relax") else [])) if x]
            for x in faltan:
                x += f". Add it to the profile, or change qm or relax in {su.FICHERO_CONF}"
                if x not in errores:
                    errores.append(x)
            if not faltan:
                pendientes.append((pl, e))
    return pendientes, hechos, errores



def etiqueta_metal(pl):
    """'metal_A500' (o 'metal_A500_red', la carpeta de un estado): el nombre de sus jobs en squeue"""
    return os.path.basename(pl["carpeta"])



NOMBRE_PASO = {"prep": "prep", "small": "the small model", "large": "the large model", "finish": "finish"}



def pasos_texto(pasos):
    """['prep', 'small', 'large'] -> 'prep, the small model and the large model'"""
    x = [NOMBRE_PASO[p] for p in metales.PASOS if p in pasos]
    return x[0] if len(x) == 1 else ", ".join(x[:-1]) + " and " + x[-1]



def enviar_metales(pendientes, args, dependencia=None, rehacer=False):
    """
    La cadena de cada sitio: prep (tleap y MCPB.py -s 1) -> small y large (Gaussian, a la vez) -> finish (MCPB.py
    -s 2 y 3). Con --here, uno tras otro aquí (Gaussian tiene que estar en esta máquina). Si un intento anterior dejó
    pasos hechos en work/ (un TIMEOUT de Gaussian), solo los que faltan (sin --overwrite): el job de Gaussian no repite
    lo que acabó y sigue una optimización a medias desde la última geometría de su .log
    -> ({etiqueta: id del último job}, ok). Si hay pasos del sitio en cola y otros no (se canceló el modelo pequeño
    con el grande corriendo: finish se cancela con él), envía los que faltan esperando a los que siguen en cola
    """
    try:
        en_cola = jobs_parametros_en_cola(estricto=not args.here)
    except RuntimeError as e:
        print(e)
        return {}, False
    ids = {}
    for pl, estado in pendientes:
        etiqueta = etiqueta_metal(pl)
        texto = metales.texto_sitio(pl["grupo"])
        ya = {paso: en_cola[f"{etiqueta}_{paso}"] for paso in metales.PASOS if f"{etiqueta}_{paso}" in en_cola}
        if "finish" in ya:  # la cadena entera está en cola (finish espera a los demás)
            ids[etiqueta] = ya["finish"]
            print(f"  {texto}: already queued (job {', '.join(sorted(ya.values(), key=int))})")
            continue
        hechos = set() if rehacer else pl.get("en_trabajo", set())
        medias = [] if rehacer else metales.a_medias(pl)
        base = ["--metal", pl["grupo"]["nombre"]] + (["--state", estado] if estado else []) \
            + (["--overwrite"] if rehacer else [])
        relax = pl["grupo"].get("relax")
        if args.here:
            python = os.path.join(os.path.expandvars(MOL_ENV_PATH), "bin", "python")
            python = python if os.path.exists(python) else sys.executable
            entorno = dict(os.environ, MAKEP_XTB_PYTHON=os.path.expandvars(XTB.get("python", "")),
                           MAKEP_RESP_MODULE=MODULO_RESP)
            if ORCA and os.path.isfile(os.path.expandvars(f'{ORCA["dir"]}/orca')):
                entorno["MAKEP_ORCA"] = os.path.expandvars(f'{ORCA["dir"]}/orca')
            for paso in metales.PASOS:
                if paso in hechos:
                    continue
                if subprocess.run([python, os.path.join(JOBS_PATH, "sistema_job.py"), "params"] + base
                                  + ["--step", paso], env=entorno).returncode:
                    return ids, False
            continue
        prep = ya.get("prep")
        if "prep" not in hechos and not prep:
            rec_prep = XTB if relax else METAL_CORTO  # con relax, GFN2-xTB en el prep
            prep = enviar("params", base + ["--step", "prep"], args, etiqueta=f"params_{etiqueta}_prep",
                          cpus=rec_prep["cpus"], mem_gb=rec_prep["mem_gb"], tiempo=rec_prep["time"],
                          extra=[f'export MAKEP_XTB_PYTHON="{XTB["python"]}"'] if relax else (),
                          dependencia=dependencia)
            if not prep:
                return ids, False
        programa = pl["receta"].get("qm")
        orca = programa in ("orca", "mixed")
        if orca:  # puente_orca.py: ORCA con su MPI (una tarea por proceso) y el entorno de la cola
            rec, extra, opciones = recursos_orca(args), lineas_orca(args), {"mpi": True, "con_amber": False}
            if extra is None:
                print(f"  {texto}: qm = {programa}, but the queue {args.queue} has no ORCA set up (\"orca\" in its "
                      f"section of the site profile, {PERFIL_SITIO})")
                return ids, False
        else:
            rec, extra, opciones = recursos_qm(args), GAUSSIAN["init"], {}
        qm = []
        for paso in ("small", "large"):
            if paso in hechos:
                continue
            if paso in ya:  # sigue en cola: finish lo espera
                qm.append((paso, ya[paso]))
                continue
            # qm = mixed: el modelo pequeño optimiza con ORCA y hace las frecuencias con Gaussian en el mismo job (las
            # CPUs de sus tareas: recursos_job), con el entorno de los dos
            job = enviar("params", base + ["--step", paso], args, etiqueta=f"params_{etiqueta}_{paso}",
                         cpus=rec["cpus"], mem_gb=rec["mem_gb"], tiempo=rec["time"],
                         extra=list(extra) + (GAUSSIAN["init"] if programa == "mixed" and paso == "small" else []),
                         dependencia=[prep] if prep else dependencia, **opciones)
            if not job:
                return ids, False
            qm.append((paso, job))
        fin = enviar("params", base + ["--step", "finish"], args, etiqueta=f"params_{etiqueta}_finish",
                     cpus=METAL_CORTO["cpus"], mem_gb=METAL_CORTO["mem_gb"], tiempo=METAL_CORTO["time"],
                     extra=[LINEA_RESP],
                     dependencia=[j for _, j in qm] or ([prep] if prep else dependencia))
        if not fin:
            return ids, False
        ids[etiqueta] = fin
        nuevos_qm = [(p, j) for p, j in qm if p not in ya]
        partes = ([f"{prep} (prep" + (", GFN2-xTB relaxation of the residues that bind it" if relax else "") + ")"]
                  if prep and "prep" not in ya else []) \
            + ([f"{' and '.join(j for _, j in nuevos_qm)} ({metales.texto_qm(pl['receta'].get('qm'))}, "
                f"{rec['cpus']} {'MPI processes' if orca else 'CPUs'}: {pasos_texto([p for p, _ in nuevos_qm])})"]
               if nuevos_qm else []) + [f"{fin} (finish)"]
        print(f"  {texto}: MCPB.py ({pl['por_que'] or 'remade (--overwrite)'}): job {', '.join(partes)}"
              + (f", after {pasos_texto(list(ya))} already in the queue (job {', '.join(ya.values())})" if ya else ""))
        if hechos:
            print(f"    goes on from {os.path.relpath(pl['carpeta'])}/work/: {pasos_texto(hechos)} already done"
                  + "".join(f", {e} goes on from step {n} (from its last geometry"
                            + (f", with more steps than the {agot} it used up" if agot else "") + ")"
                            for e, n, agot in medias)
                  + " (--overwrite: all again)")
    return ids, True



def texto_ceros(pl):
    """', MCPB.py set 2 force constant(s) to 0 (...)' de un sitio hecho, en amarillo ('' si ninguna), y cuántos
    ángulos llevan la constante empírica de MCPB.py (metales.angulos_empiricos)"""
    sitio = leer_json(os.path.join(pl["carpeta"], metales.FICHERO_SITIO), tipo=dict)
    if sitio is None:
        return ""
    ceros, empiricos = sitio.get("constantes_cero"), sitio.get("angulos_empiricos") or []
    return ((f", {len(empiricos)} angle(s) with the empirical force constant of MCPB.py" if empiricos else "")
            + (f". \033[33m{metales.texto_ceros(ceros)}\033[0m (see its job log)" if ceros else ""))



def texto_relax(pl):
    """', relaxed with GFN2-xTB: FE1-SG B:830 1.82 -> 2.32 Å, ...' de un sitio hecho con relax ('' si no)"""
    try:
        with open(os.path.join(pl["carpeta"], metales.FICHERO_SITIO)) as f:
            relax = json.load(f).get("relax")
    except (OSError, ValueError):
        return ""
    if not relax:
        return ""
    raras = [d for d in relax.get("distancias", []) if abs(d["antes"] - d["despues"]) >= 0.05]
    return (", relaxed with GFN2-xTB" + (": " + ", ".join(
        f"{d['metal'].split()[0]}-{d['dador'].split()[0]} {d['dador'].split()[-1]} {d['antes']:.2f} -> "
        f"{d['despues']:.2f} Å" for d in raras) if raras else "")
        + ("" if relax.get("convergido") else " (not converged)"))



def lineas_metales():
    """makep system: los sitios de [metals] X = mcpb, hechos, en cola o por hacer (con el error de su último log)"""
    try:
        pendientes, hechos, errores = plan_metales()
    except (OSError, ValueError):
        return []
    if not (pendientes or hechos or errores):
        return []
    en_cola = jobs_parametros_en_cola()
    falta = []  # [(sitio, error de su último log o None)] de los que no están hechos ni en cola: para el Next
    print("\n  metal sites with MCPB.py (makep system params):")
    for pl in hechos:
        print(f"    {metales.texto_sitio(pl['grupo'])}: made ({os.path.relpath(pl['carpeta'])}/)"
              + texto_relax(pl) + texto_ceros(pl))
    for pl, _ in pendientes:
        etiqueta = etiqueta_metal(pl)
        ya = [(paso, en_cola[f"{etiqueta}_{paso}"]) for paso in metales.PASOS if f"{etiqueta}_{paso}" in en_cola]
        estado = (", ".join(f"{paso} {v}" for paso, v in ya) + " in the queue") if ya else \
            f"\033[33m{pl['por_que']}\033[0m"
        hechos = pl.get("en_trabajo", set())
        medias = "".join(f", {e} stopped at step {n}" + (f" (it used up its {agot} steps)" if agot else "")
                         for e, n, agot in metales.a_medias(pl))
        faltan = [p for p in metales.PASOS if p not in hechos and p not in dict(ya)]
        if hechos and not ya:
            estado += f" ({pasos_texto(hechos)} done in work/{medias}: makep system params goes on from there)"
        elif ya and faltan and "finish" not in dict(ya):  # p.ej. el pequeño cancelado con el grande corriendo
            estado += (f". \033[33m{pasos_texto(faltan)} not in the queue\033[0m{medias}: makep system params "
                       "sends them again (after the ones in the queue)")
        print(f"    {metales.texto_sitio(pl['grupo'])}: {estado}")
        if not ya:
            error = None
            for paso in reversed(metales.PASOS):
                log = f"system_params_{etiqueta}_{paso}.out"
                if os.path.exists(log):
                    error = motivo_fallo(log)
                    if error:
                        print(f"      \033[31m{error}\033[0m ({log})")
                    break
            falta.append((pl["grupo"]["nombre"], error))
    for e in errores:
        print(f"    \033[31m{e}\033[0m")
        falta.append((None, e))
    return falta



def linea_plan(resn, metodo, pl):
    """'9LI  bcc  charge +1 (+1 amine)' para makep system y params"""
    return (f"{resn:<4} {metodo:<4} charge {pl['carga']:+d}"
            + (f" ({', '.join(pl['motivos'])})" if pl["motivos"] else " (from its own H in the structure)"
               if pl.get("fuente") == "estructura" else " (as in the CCD)"))



def lineas_parametros(confs):
    """makep system: los ligandos que hace makep (bcc / resp), hechos, en cola o por hacer"""
    try:
        pendientes, hechos, errores = plan_parametros([x for x in confs if not x[2]])
    except (OSError, ValueError):
        return []
    if not (pendientes or hechos or errores):
        return []
    en_cola = jobs_parametros_en_cola()
    falta = []  # [(ligando, error de su último log o None)] de los que no están hechos ni en cola: para el Next
    print("\n  ligand parameters (makep system params):")
    for resn, metodo, pl in hechos:
        print(f"    {linea_plan(resn, metodo, pl)}: made")
    for resn, metodo, _, pl in pendientes:
        estado = f"job {en_cola[resn]} in the queue" if resn in en_cola else f"\033[33m{pl['por_que']}\033[0m"
        print(f"    {linea_plan(resn, metodo, pl)}: {estado}")
        if resn in en_cola:
            continue
        log = ruta_compat(f"system_params_{resn}.out")
        error = motivo_fallo(log) if os.path.exists(log) else None
        if error:
            print(f"      \033[31m{error}\033[0m (system_params_{resn}.out)")
        falta.append((resn, error))
    for e in errores:
        print(f"    \033[31m{e}\033[0m")
        falta.append((None, e))
    return falta



def renombres_dados(confs, solo=None):
    """makep system params: dice los ligandos con ficheros dados en [parameters] (solo: de esos, None todos) que el
    build montará con los nombres del fichero (su.renombres_parametros) y los que no podrá emparejar. Solo lo dice:
    los parámetros de los demás ligandos se hacen igual (el error para makep system build). -> lo que ha dicho"""
    dicho, pdbs, dichos = [], {}, set()
    for e, c, _ in confs:
        g = c["general"]
        try:
            clave = (g.get("pdb"), g.get("model"))
            if clave not in pdbs:
                pdbs[clave] = su.residuos_conf(g)
            renombres, malos = su.renombres_parametros(c, pdbs[clave], solo=solo)
        except (OSError, ValueError, KeyError, SystemExit):
            continue
        for x in renombres:
            if (x["clave"], x["fichero"]) not in dichos:
                dichos.add((x["clave"], x["fichero"]))
                dicho.append(f"  {x['resn']}: files given. The build renames {su.texto_renombre(x)}")
        dicho += [f"  WARNING: {m} (makep system build will stop on it)" for m in malos
                  if f"  WARNING: {m} (makep system build will stop on it)" not in dicho]
    for linea in dicho:
        print(linea)
    return dicho



def parametros(args):
    """makep system params: los parámetros de los ligandos con [parameters] RES = bcc / resp que falten"""
    conf = su.ruta_conf()
    if not os.path.exists(conf):
        print(f"There is no {su.FICHERO_CONF} here. First: makep system review <pdb> -q <queue>")
        return 1
    try:
        confs = confs_efectivas()
    except Exception as e:  # noqa: BLE001  (configparser)
        print(f"ERROR: {e} (nothing submitted)" if isinstance(e, su.ConfMal) else f"Cannot read {conf}: {e}")
        return 1
    pendientes, hechos, errores = plan_parametros(confs, solo=args.ligand, rehacer=args.overwrite) \
        if not args.metal else ([], [], [])
    # los ligandos con sus ficheros en [parameters] y otros nombres de átomo: lo que el build renombrará, o por qué no
    if not args.metal:
        renombres_dados(confs, solo=args.ligand)
    pend_m, hechos_m, err_m = plan_metales(rehacer=args.overwrite, solo=args.metal,
                                           rehaciendo={x[0] for x in pendientes}) if not args.ligand else ([], [], [])
    for resn, metodo, pl in hechos:
        print(f"  {linea_plan(resn, metodo, pl)}: made ({os.path.relpath(os.path.dirname(su.ficheros_auto(resn)[0]))}/)")
    for pl in hechos_m:
        print(f"  {metales.texto_sitio(pl['grupo'])}: made ({os.path.relpath(pl['carpeta'])}/){texto_ceros(pl)}")
    for e in errores + err_m:
        print(f"  ERROR: {e}")
    if errores or err_m:
        return 1
    if not pendientes and not pend_m:
        if not hechos and not hechos_m:
            print(f"No ligand with [parameters] RES = bcc or resp, nor metal site with mcpb in [metals], in {conf}")
        return 0
    viejos = en_cola_otro_conf()
    if viejos:
        print(f"{texto_otro_conf(viejos)}. Nothing submitted.")
        return 1
    for resn, metodo, _, pl in pendientes:
        print(f"  {linea_plan(resn, metodo, pl)}")
        for n in pl["notas"]:
            print(f"       note: {n}")
    ids, ok = enviar_parametros(pendientes, args, rehacer=args.overwrite) if pendientes else ({}, True)
    if ok and pend_m:  # los sitios, tras los ligandos (MCPB.py necesita sus mol2)
        _, ok = enviar_metales(pend_m, args, dependencia=list(ids.values()) or None, rehacer=args.overwrite)
    if ok and not args.here:
        if any(meta_build(e or ".") for e, _, _ in confs):  # ya montado: con los de antes
            print("Then: makep system build -q <queue> --overwrite (the system was built with the old parameters. "
                  "Now or later: it waits for these jobs)")
        else:
            print("Then: makep system build -q <queue> (or now: it waits for these jobs)")
    return 0 if ok else 1



def parametros_cambiados(meta):
    """Los parámetros que han cambiado o ya no están desde el build de este system.json (su.parametros_cambiados): las
    rutas de system.json son relativas a la carpeta del build (esta)"""
    return su.parametros_cambiados(meta, ".")
