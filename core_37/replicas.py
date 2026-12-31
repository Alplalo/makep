#!/usr/bin/env python3
# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
makep replicas: réplicas independientes de un sistema, desde su minimización.

    cd proyecto                                 # la carpeta con 01_build/ y 02_min/ (makep system, makep min)
    makep replicas -n 3 -q gpu                  # r1..r3, cada una con eq/ y prod/ (con estados: N1H/r1/eq...)

    cd 04_production/N1H                        # o un sistema hecho de otra forma (sin 01_build/)
    makep replicas                              # de dónde salen y cómo va cada una
    makep replicas -n 3 -q gpu                  # crea las que falten de r1..r3: eq (otra semilla) + producción
    makep replicas -n 3 -q gpu --blocks 100 --analysis rmsd sasa interactions
    makep replicas -n 3 -q gpu --dry-run        # qué haría, sin crear ni enviar nada

Cada réplica es una carpeta rN/ con su calentamiento + NPT en rN/eq (eq_heat.in ... eq_press.in, los del menú 5, o
los de esta carpeta si los hay) con una semilla (ig) distinta y apuntada, y la producción de makep prod en rN/prod
encadenada (afterok) a la equilibración; con --analysis, el pipeline al final de la cadena. Las réplicas de antes
(eq y producción juntas en rN/) se siguen entendiendo.

Partida en un proyecto: la minimización de 02_min (si aún corre, las equilibraciones esperan a ese job).

Partida: la ÚLTIMA minimización del sistema y su top. La primera vez se buscan siguiendo las salidas de Amber
hacia atrás (cada salida dice con qué estructura empezó, INPCRD, y la huella del top que usó) desde la dinámica
que ya haya aquí o en rN/: bloque 1 -> eq_press -> eq_heat -> min2. Sin dinámica, la minimización cercana cuyo top
coincide. Lo encontrado (con su sha256) queda en replicas.json y las réplicas siguientes salen siempre de ahí.
"""

import argparse
import datetime
import functools
import glob
import os
import random
import re
import shlex
import shutil
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import prod  # noqa: E402
from modulos import amber_md  # noqa: E402
from modulos.config import (nombre_qos, QOS_DEFECTO, QOS_ELEGIBLES, ayuda_qos, PIPELINE_JOBS,  # noqa: E402
                            colas_validas, cola_pedida, cola_ejemplo, COLA_UNICA)
from modulos.protocolo import (escribir_in_eq, escribir_sub_eq, tiene_membrana, SUB_EQ, TEMPERATURA,
                               escribir_in_pasos, escribir_min_derivado,  # noqa: E402
                               corte_entradas, corte_de, corte_bajo_membrana,  # noqa: E402
                               pasos_carpeta, pasos_eq, partida_eq, BAROSTATOS)
from modulos.sim_config import cargar as cargar_conf, valores_replicas, CONF_FILE  # noqa: E402
from modulos.cli import alias, Formato  # noqa: E402
from modulos import proyecto, flujo  # noqa: E402
from modulos.proyecto import EQ, PROD  # noqa: E402

sys.path.insert(0, prod.JOBS_PATH)
from utils import (ficheros, restart_num_atoms, top_con_hmr, RE_PARTE, valor_namelist,  # noqa: E402
                   escribir_json, FORMATOS,
                   EXT_SALIDA_AMBER)
from sistema_utils import build_terminado  # noqa: E402
from seguir_paso import bloque_cntrl, poner as poner_namelist  # noqa: E402
from restricciones import PROTOCOLOS  # noqa: E402
import derivacion  # noqa: E402

FICHERO = proyecto.REGISTRO_REPLICAS
RE_REPLICA = re.compile(r"r(\d+)")
EXT_SALIDA = EXT_SALIDA_AMBER
# Salidas de los bloques de producción: no hace falta leerlas fuera de la carpeta de la dinámica de referencia
RE_BLOQUE = re.compile(r"(?:_md\d+|block_?\d+|step7[._]\d+|prod_\d+)\.", re.IGNORECASE)


def es_min(nombre):
    return "min" in os.path.basename(nombre or "").lower()


# ---------------------------------------------------------------------------------------------- salidas de Amber
class Salida:
    """Una salida de Amber: con qué estructura empezó (INPCRD), qué restart dejó (RESTRT) y la huella del top"""

    def __init__(self, ruta, asig):
        self.ruta = ruta
        self.carpeta = os.path.dirname(ruta) or "."
        self.inpcrd = os.path.basename(asig.get("INPCRD", ""))
        self.restrt = os.path.basename(asig.get("RESTRT", ""))
        self.parm = os.path.basename(asig.get("PARM", ""))
        self._huella = False
        # Un trozo que pmemd.cuda paró (la caja cambió demasiado): sub_eq.sh le cambió el nombre a lo que dejó
        # (x_eq_press.rst -> x_eq_press_part1.rst) y el trozo siguiente empezó de ahí
        m = RE_PARTE.match(os.path.splitext(os.path.basename(ruta))[0])
        if m and self.restrt:
            base, ext = os.path.splitext(self.restrt)
            self.restrt = f"{base}_part{m.group(2)}{ext}"

    @property
    def huella(self):
        if self._huella is False:
            self._huella = amber_md.huella_salida(self.ruta)
        return self._huella


def salidas(carpeta, bloques=False):
    """Salidas de Amber de una carpeta (sin las de los bloques de producción, salvo bloques=True)"""
    res = []
    try:
        nombres = sorted(os.listdir(carpeta))
    except OSError:
        return res
    for nombre in nombres:
        if not nombre.endswith(EXT_SALIDA) or (not bloques and RE_BLOQUE.search(nombre)):
            continue
        ruta = os.path.normpath(os.path.join(carpeta, nombre))
        if not os.path.isfile(ruta):
            continue
        asig = amber_md.asignaciones(ruta)
        if asig.get("INPCRD") and asig.get("RESTRT"):
            res.append(Salida(ruta, asig))
    return res


class Indice:
    """Salidas de las carpetas cercanas (amber_md.carpetas_cercanas), leídas una vez"""

    def __init__(self):
        self.carpetas = amber_md.carpetas_cercanas()
        self._por_carpeta = {}

    def de(self, carpeta, bloques=False):
        clave = (os.path.normpath(carpeta), bloques)
        if clave not in self._por_carpeta:
            self._por_carpeta[clave] = salidas(carpeta, bloques)
        return self._por_carpeta[clave]

    def todas(self):
        for c in self.carpetas:
            yield from self.de(c)


def cabezas(lista):
    """Salidas que no siguen a otra de la misma carpeta (empiezan de algo que no hizo ninguna de aquí)"""
    hechos = {s.restrt for s in lista}
    return [s for s in lista if s.inpcrd not in hechos]


def hacia_atras(indice, inicio):
    """
    Sigue la cadena desde la salida `inicio` por su INPCRD hasta una minimización: [salidas], nombre de la
    estructura de partida. En cada paso, la salida que dejó ese restart con la misma huella de top (la de esta
    carpeta primero; otro sistema con el mismo nombre de fichero tiene otra huella)
    """
    cadena = [inicio]
    h = inicio.huella
    nombre, huella_fichero = partida_real(inicio)
    while not es_min(nombre) and len(cadena) < 50:
        previas = [s for s in indice.de(cadena[-1].carpeta) if s.restrt == nombre]
        previas += [s for s in indice.todas() if s.restrt == nombre and s not in previas]
        previas = [s for s in previas if amber_md.coincide_huella(s.huella, h)]
        if huella_fichero:  # con su sha256 (prod_bloques.txt): la carpeta donde está ese mismo fichero
            exactas = [s for s in previas if os.path.isfile(os.path.join(s.carpeta, nombre))
                       and sha(os.path.join(s.carpeta, nombre)) == huella_fichero]
            previas = exactas or previas
        if not previas:
            break
        cadena.append(previas[0])
        nombre, huella_fichero = partida_real(previas[0])
    return cadena, nombre


def partida_real(salida):
    """(nombre, sha256 o None) de la estructura de la que empezó la salida (INPCRD). El bloque 1 de makep prod
    dice "partida.rst" (sub_prod.sh la copia con ese nombre al scratch): el nombre de verdad y su sha256 están en
    prod_bloques.txt (partida= del bloque 1) o, sin él, en INICIAL= de sub_prod.sh"""
    if salida.inpcrd != "partida.rst":
        return salida.inpcrd, None
    try:
        with open(amber_md.registro_de(salida.carpeta)) as f:
            for linea in f:
                campos = dict(c.split("=", 1) for c in linea.split() if "=" in c)
                if campos.get("bloque") == "1" and campos.get("partida"):
                    return campos["partida"], campos.get("sha256_partida")
    except OSError:
        pass
    inicial = (amber_md.leer_sub(salida.carpeta) or {}).get("inicial")
    if inicial:
        return os.path.basename(inicial), None
    return salida.inpcrd, None


# ---------------------------------------------------------------------------------------------- origen
class SinOrigen(Exception):
    pass


def sha(ruta):
    return prod.sha256(ruta)


def ficheros_llamados(indice, nombre, natom):
    """Rutas de los ficheros con ese nombre en las carpetas cercanas y ese nº de átomos"""
    rutas = []
    for c in indice.carpetas:
        ruta = os.path.normpath(os.path.join(c, nombre))
        if os.path.isfile(ruta) and restart_num_atoms(ruta) == natom:
            rutas.append(ruta)
    return rutas


def elegir_rst(indice, nombre, h, carpeta_uso=None):
    """
    La estructura `nombre` con la huella h: (ruta, nota). Si está en `carpeta_uso` (donde corrió el paso que
    empezó de ella: sub_eq.sh trae de vuelta la que usó), es esa por su sha256. Si no, las copias idénticas
    valen igual; si hay distintas, la que dejó una salida de Amber con esa huella; si aún hay varias, error.
    De las copias idénticas se apunta la que hizo la minimización (su carpeta original), si está
    """
    natom = h["punteros"]["NATOM"]
    rutas = ficheros_llamados(indice, nombre, natom)
    if not rutas:
        raise SinOrigen(f"cannot find {nombre} (with {natom} atoms) here, in the {amber_md.NIVELES_ARRIBA} folders "
                        f"above or in their subfolders")
    grupos = {}
    for r in rutas:
        grupos.setdefault(sha(r), []).append(r)

    def hecha_aqui(r):
        return any(s.restrt == nombre and amber_md.coincide_huella(s.huella, h)
                   for s in indice.de(os.path.dirname(r) or "."))

    usada = os.path.normpath(os.path.join(carpeta_uso, nombre)) if carpeta_uso else None
    if usada in rutas:
        elegidos, como = grupos[sha(usada)], f"the same one (sha256) as the one in {carpeta_uso}"
    elif len(grupos) == 1:
        elegidos, como = rutas, ""
    else:
        buenos = [v for v in grupos.values() if any(hecha_aqui(r) for r in v)]
        como = "the only one written by an Amber output with this top"
        if len(buenos) > 1:  # desempate: la que está en una carpeta con el nombre del sistema (02_min/N1H)
            propias = [v for v in buenos if preferir_sistema(v) is not v]
            if len(propias) == 1:
                buenos = propias
                como = f"the one in a folder {os.path.basename(os.path.realpath('.'))}, check that it is the right one"
        if len(buenos) != 1:
            raise SinOrigen(f"there are several different {nombre} with {natom} atoms and I do not know which one "
                            "it is: " + ", ".join(v[0] for v in grupos.values()) + ". Give it with --from")
        elegidos = buenos[0]
    ruta = next((r for r in elegidos if hecha_aqui(r)), elegidos[0])
    otros = [v[0] for v in grupos.values() if ruta not in v]
    notas = [como] if como else []
    if otros:
        notas.append(f"there are other, different {nombre} that are not used: {', '.join(otros[:3])}")
    return ruta, f"({'. '.join(notas)})" if notas else ""


def elegir_top(h, preferido=None, forzado=None):
    """Top que coincide con la huella h (amber_md.tops_candidatos): (ruta, nota)"""
    candidatos = [forzado] if forzado else amber_md.tops_candidatos(preferido)
    huellas = {t: amber_md.huella_top(t) for t in candidatos}
    buenos = [t for t in candidatos if amber_md.coincide_huella(huellas[t], h)]
    # el original (01_system/N1H) antes que la copia que tiene cada réplica
    buenos.sort(key=lambda t: any(RE_REPLICA.fullmatch(c) for c in os.path.normpath(t).split(os.sep)))
    if not buenos:
        detalle = ", ".join(f"{t}: {amber_md.por_que_no(huellas[t], h)}" for t in candidatos[:6])
        raise SinOrigen(f"no top matches the one the minimization used ({h['punteros']['NATOM']} atoms"
                        + (f", date {h['fecha']}" if h["fecha"] else "") + ")" + (f": {detalle}" if detalle else ""))
    distintos = {sha(t) for t in buenos}
    nota = ""
    if len(distintos) > 1:
        nota = (f"({len(distintos)} different tops match"
                + ("" if h["fecha"] else ", without a date in the top e.g. HMR masses cannot be told apart")
                + f": using the closest one. The others: {', '.join(t for t in buenos[1:4])})")
    return buenos[0], nota


def preferir_sistema(rutas):
    """De varias rutas, las que llevan el nombre de esta carpeta (N1H) en alguna carpeta: 02_min/N1H frente a O2H"""
    sistema = os.path.basename(os.path.realpath("."))
    propias = [r for r in rutas if sistema in os.path.realpath(r).split(os.sep)[:-1]]
    return propias or rutas


def origen_por_cadena(indice, inicios):
    """Desde la dinámica que ya hay (aquí o en rN/): la minimización de la que salió. None si no hay dinámica"""
    cadenas = []
    for carpeta in inicios:
        for cabeza in cabezas(indice.de(carpeta, bloques=True)):
            if es_min(cabeza.restrt) or not cabeza.huella:
                continue  # una minimización no es la dinámica de referencia
            cadena, nombre = hacia_atras(indice, cabeza)
            cadenas.append((cadena, nombre))
    if not cadenas:
        return None
    # La que llega a una minimización; si hay varias dinámicas, todas tienen que salir de la misma
    resultados = []
    for cadena, nombre in cadenas:
        h = cadena[-1].huella
        if not es_min(nombre):
            continue
        ruta, nota = elegir_rst(indice, nombre, h, cadena[-1].carpeta)
        resultados.append((ruta, h, cadena, nota))
    if not resultados:
        cadena, nombre = cadenas[0]
        pasos = " -> ".join(os.path.basename(s.ruta) for s in cadena)
        raise SinOrigen(f"the run here ({pasos}) started from {nombre}, which is not a minimization or I cannot "
                        "find the output that wrote it. Give the minimization with --from")
    shas = {sha(r[0]) for r in resultados}
    if len(shas) > 1:
        raise SinOrigen("the runs here come from different minimizations: "
                        + ", ".join(f"{r[2][0].carpeta} <- {r[0]}" for r in resultados) + ". Give it with --from")
    ruta, h, cadena, nota = resultados[0]
    nombre = os.path.basename(ruta)
    pasos = " <- ".join(os.path.relpath(s.ruta) for s in cadena)
    return ruta, h, cadena[-1].parm, f"the one the existing run came from: {pasos} <- {nombre} {nota}".strip()


def origen_por_busqueda(indice):
    """Sin dinámica: las últimas minimizaciones de las carpetas cercanas (la salida que no sigue otra minimización)"""
    finales = []
    for carpeta in indice.carpetas:
        mins = [s for s in indice.de(carpeta) if es_min(s.restrt)]
        siguen = {s.inpcrd for s in mins}
        for s in mins:
            ruta = os.path.normpath(os.path.join(carpeta, s.restrt))
            if s.restrt not in siguen and os.path.isfile(ruta) and s.huella:
                finales.append((ruta, s))
    if not finales:
        raise SinOrigen("cannot find any minimization (Amber output with its restart) here, in the "
                        f"{amber_md.NIVELES_ARRIBA} folders above or in their subfolders. Give it with --from")
    if len({sha(r) for r, _ in finales}) > 1:
        finales = [f for f in finales if f[0] in preferir_sistema([r for r, _ in finales])]
    if len({sha(r) for r, _ in finales}) > 1:
        raise SinOrigen("there are several minimizations and I do not know which one belongs to this system: "
                        + ", ".join(r for r, _ in finales[:6]) + ". Give it with --from")
    ruta, s = finales[0]
    return ruta, s.huella, s.parm, f"last minimization ({os.path.basename(s.ruta)}) found nearby"


def origen_desde(rst):
    """--desde: la huella de la salida que lo hizo (en su carpeta), si la hay"""
    if not os.path.isfile(rst):
        raise SinOrigen(f"{rst} does not exist")
    carpeta = os.path.dirname(rst) or "."
    hechas = [s for s in salidas(carpeta) if s.restrt == os.path.basename(rst) and s.huella]
    h = hechas[0].huella if hechas else None
    return (os.path.normpath(rst), h, hechas[0].parm if hechas else None,
            "given with --from" + (f" (written by {os.path.basename(hechas[0].ruta)})" if hechas else ""))


def buscar_origen(desde=None, top=None):
    """{"rst", "top", "como", "nota_top"}: estructura de partida (última minimización) y su top"""
    indice = Indice()
    inicios = ["."] + [c for r in carpetas_replica() for c in dict.fromkeys(proyecto.partes_replica(r) + (r,))]
    if desde:
        rst, h, parm, como = origen_desde(desde)
        try:  # las réplicas que ya hay tienen que salir de lo mismo
            previa = origen_por_cadena(indice, inicios)
        except SinOrigen:
            previa = None
        if previa and sha(previa[0]) != sha(rst):
            raise SinOrigen(f"the run already here came from {previa[0]} and --from {desde} is another file: "
                            "all replicas must start from the same structure")
    else:
        encontrado = origen_por_cadena(indice, inicios)
        rst, h, parm, como = encontrado or origen_por_busqueda(indice)
    natom = restart_num_atoms(rst)
    if h:
        top_ruta, nota = elegir_top(h, parm, top)
    elif top:
        top_ruta, nota = top, ""
    else:
        candidatos = [t for t in amber_md.tops_candidatos() if amber_md.huella_top(t)
                      and amber_md.huella_top(t)["punteros"]["NATOM"] == natom]
        candidatos = preferir_sistema(candidatos)
        if len({sha(t) for t in candidatos}) != 1:
            raise SinOrigen(f"{rst} does not have the Amber output that wrote it next to it and "
                            + ("there are several tops" if candidatos else "there is no top")
                            + f" with {natom} atoms nearby: give it with --top")
        top_ruta, nota = candidatos[0], "(only the number of atoms checked: the minimization output is missing)"
    natom_top = amber_md.huella_top(top_ruta)["punteros"]["NATOM"] if amber_md.huella_top(top_ruta) else None
    if natom != natom_top:
        raise SinOrigen(f"{rst} has {natom} atoms and {top_ruta} has {natom_top}")
    return {"rst": rst, "top": top_ruta, "como": como, "nota_top": nota}


def top_pedido(top, origen):
    """--top en vez del top del proyecto: tiene que tener los átomos de la partida (o, con la minimización en cola, los
    del top que traerá). Antes se copiaba sin mirarlo y sander paraba en el nodo: "NATOM mismatch". top"""
    if not os.path.isfile(top):
        raise SinOrigen(f"--top {top} does not exist")
    rst = None if origen.get("pendiente") else origen["rst"]
    natom = restart_num_atoms(rst) if rst \
        else (amber_md.huella_top(origen["top"]) or {}).get("punteros", {}).get("NATOM")
    natom_top = (amber_md.huella_top(top) or {}).get("punteros", {}).get("NATOM")
    if natom != natom_top:
        raise SinOrigen(f"{rst or origen['top']} has {natom} atoms and --top {top} has {natom_top}")
    return top


def origen_proyecto(r, estado):
    """Partida en un proyecto (makep system + makep min): <name>_min2 de 02_min y su top. Si la minimización aún
    está en cola, la partida es la que dejará ese job ("pendiente": su id). Rutas relativas a esta carpeta.
    Con el build en cola no hay partida: el top se copia a rN/ al enviar, y el de 01_build/ sería el de antes (antes,
    con un build --overwrite en cola, las réplicas salían con la topología vieja y la minimización nueva)"""
    nombre = proyecto.nombre(r, estado)
    mdir, bdir = proyecto.carpeta_min(r, estado), proyecto.carpeta_build(r, estado)
    try:
        jobs = proyecto.jobs_squeue(estricto=True)
    except RuntimeError as e:
        raise SinOrigen(str(e))
    build = proyecto.job_build(r, jobs)
    if build:
        raise SinOrigen(f"the build is in the queue (job {build[0]}, {build[2]}) and the replicas start from the top "
                        "it will leave. Run makep replicas when it finishes (makep min can already wait for it)")
    top_m, top_b = os.path.join(mdir, f"{nombre}.parm7"), os.path.join(bdir, f"{nombre}.parm7")
    # una minimización en cola (también si se rehace) trae al empezar el top del build, no el de 02_min de la de antes
    job = proyecto.job_min(r, estado, jobs)
    top = next((t for t in ([top_b] if job else [top_m, top_b]) if os.path.isfile(t)), None)
    if top is None:
        raise SinOrigen(f"{os.path.relpath(top_b)} does not exist yet: the build has "
                        "not finished. Run makep replicas when it finishes (makep min can already wait for it)")
    motivo = build_terminado(bdir, top_b) if os.path.isfile(top_b) else None
    if motivo:
        raise SinOrigen(f"{os.path.relpath(top_b)} {motivo}")
    # Un build de antes con hmr = yes dejaba el top con HMR aparte (<name>_hmr.parm7) y no se usaba
    if top_con_hmr(top):
        nota = "(hydrogen mass repartitioning: production at 4 fs)"
    elif os.path.isfile(os.path.join(bdir, f"{nombre}_hmr.parm7")):
        nota = (f"(without HMR, 2 fs: the {nombre}_hmr.parm7 of this build is from an older makep and is not used. "
                "makep system build --overwrite makes the top with HMR, then makep min)")
    else:
        nota = ""
    rst = None if job else flujo.restart_min2(mdir, nombre)
    if rst and top == top_m and os.path.isfile(top_b) and sha(top_m) != sha(top_b):
        raise SinOrigen(f"{os.path.relpath(rst)} is from another build ({os.path.relpath(top_b)} has changed since): "
                        "makep min -q <queue> --overwrite first")
    if rst:
        natom, natom_top = restart_num_atoms(rst), (amber_md.huella_top(top) or {}).get("punteros", {}).get("NATOM")
        if natom != natom_top:
            raise SinOrigen(f"{os.path.relpath(rst)} has {natom} atoms and {os.path.relpath(top)} has {natom_top}")
        return {"rst": os.path.relpath(rst), "top": os.path.relpath(top), "nota_top": nota, "pendiente": None,
                "como": f"minimization of the project ({proyecto.MIN})"}
    if job:
        return {"rst": os.path.relpath(os.path.join(mdir, f"{nombre}_min2.rst")), "top": os.path.relpath(top),
                "nota_top": nota, "pendiente": job[0],
                "como": f"minimization still in the queue (job {job[0]}, {job[2]}): the equilibrations wait for it"}
    raise SinOrigen(f"there is no minimization in {os.path.relpath(mdir)}/ and none in the queue. "
                    "First: makep min -q <queue>")


def origen_derivado(r):
    """Partida en un proyecto derivado (makep system derive): cada réplica, de sus propias coordenadas (el frame de la
    misma réplica del padre con el ligando nuevo, 01_build/<name>_start_rN.rst) y todas con la topología del build.
    No hay makep min: cada réplica minimiza alrededor del ligando nuevo al empezar su equilibración. "derivado":
    {réplica: ruta}, y "rst" la de la primera (la que se apunta en replicas.json con su sha256)"""
    nombre = proyecto.nombre(r)
    bdir = proyecto.carpeta_build(r)
    top = os.path.join(bdir, f"{nombre}.parm7")
    try:
        build = proyecto.job_build(r, proyecto.jobs_squeue(estricto=True))
    except RuntimeError as e:
        raise SinOrigen(str(e))
    if build:  # (un proyecto derivado: el build hace también las coordenadas de partida)
        raise SinOrigen(f"the derived build is in the queue (job {build[0]}, {build[2]}): run makep replicas when it "
                        "finishes")
    if not os.path.isfile(top):
        raise SinOrigen(f"{os.path.relpath(top)} does not exist yet. First: makep system build -q <queue>")
    motivo = build_terminado(bdir, top)
    if motivo:
        raise SinOrigen(f"{os.path.relpath(top)} {motivo}")
    cambios = derivacion.build_de_otro_derive(bdir)
    if cambios:
        raise SinOrigen("the build of this derived project is of a makep system derive of before "
                        f"({', '.join(cambios)} changed since, in derive.json): makep system build -q <queue> "
                        "--overwrite")
    partidas = derivacion.partidas(bdir)
    faltan = [os.path.relpath(f) for f in partidas.values() if not os.path.isfile(f)]
    if not partidas or faltan:
        raise SinOrigen("the starting coordinates of the replicas are not in the build of this derived project ("
                        + (", ".join(faltan) or "system.json does not name them")
                        + "): makep system build -q <queue> --overwrite")
    d = derivacion.derivado_montado(bdir) or {}  # lo que montó el build (residuo_hijo), no solo lo pedido
    orden = sorted(partidas, key=lambda x: int(x[1:]))
    return {"rst": os.path.relpath(partidas[orden[0]]), "top": os.path.relpath(top), "nota_top": "",
            "pendiente": None, "derivado": {rep: os.path.relpath(partidas[rep]) for rep in orden},
            "datos_derivado": d,
            "como": f"derived from {os.path.basename((d.get('padre') or {}).get('ruta', '?'))}, each replica from the "
                    "frame of the same replica of the parent"}


# ---------------------------------------------------------------------------------------------- replicas.json
def leer_registro():
    return proyecto.registro_replicas()  # el de esta carpeta (FICHERO)


def guardar_registro(datos):
    """Escribe replicas.json. Siempre con el cerrojo de esta carpeta, y con lo leído ya con él puesto: si no, se pierde
    lo que otro makep haya apuntado"""
    proyecto.comprobar_cerrojos()  # si otro makep tomó el de este, replicas.json ya puede tener las réplicas del otro
    datos["formato"] = FORMATOS[FICHERO]  # (proyecto.registro_replicas lo lee con utils.migrar)
    escribir_json(FICHERO, datos, salto_final=True, indent=1, ensure_ascii=False)


def completar_origen(registro, estricto=False, escribir=False):
    """Origen apuntado mientras la minimización aún corría (sin sha256): si ya existe, se apunta su sha256. True si
    ya está completo. Si squeue no contesta no se apunta nada (no se sabe si la min2 que hay es la de antes): con
    estricto, RuntimeError (proyecto.SIN_SQUEUE). Se apunta en registro y, con escribir, en replicas.json: solo quien
    tiene el cerrojo de la carpeta"""
    o = registro.get("origen") or {}
    if o.get("sha256_rst") or not o.get("rst"):
        return True
    if not os.path.isfile(o["rst"]):
        return False
    # con la minimización (o la que se rehízo con makep min) aún en cola, el min2 que haya es el de antes: antes se
    # apuntaba ese y las réplicas nuevas (-n) salían de él sin esperar a la nueva. Sin squeue, lo mismo: antes se
    # tomaba por "nada en cola" y se apuntaba la de antes
    try:
        if job_partida(o, estricto=True):
            return False
    except RuntimeError:
        if estricto:
            raise
        return False
    o["sha256_rst"] = sha(o["rst"])
    o["como"] = f"minimization of the project ({proyecto.MIN}), finished after the first replicas were submitted"
    if escribir:
        guardar_registro(registro)
    return True


def job_partida(o, estricto=False):
    """(id, nombre, estado, carpeta) del job que dejará la minimización de partida, aún sin escribir: el apuntado
    en replicas.json o, si falló y se volvió a lanzar (makep min), el de minimización de su carpeta. None si no hay.
    Con estricto, RuntimeError si squeue no contesta"""
    jobs = proyecto.jobs_squeue(estricto)
    carpeta = os.path.realpath(os.path.dirname(o["rst"]) or ".")
    return next((j for j in jobs if j[0] == str(o.get("pendiente"))), None) \
        or next((j for j in jobs if j[3] == carpeta and j[1].endswith("_min")), None)


def sin_minimizacion(o):
    """Texto: la minimización de partida no está ni hecha ni en cola (qué mirar y qué hacer)"""
    salida = os.path.join(os.path.dirname(o["rst"]), "min.out")
    return (f"{o['rst']} does not exist and its minimization is not in the queue (job {o.get('pendiente')} failed or "
            f"was cancelled, see {salida}). Fix it and run makep min -q <queue> again (from the project folder), "
            "then makep replicas --redo <replicas> -q <queue> here")


def origen_registrado(registro, escribir=True):
    """El origen de replicas.json, comprobando que los ficheros siguen ahí y sin cambios (sha256). Si se apuntó
    mientras la minimización aún corría (sin sha256), ahora se apunta el suyo (o se sigue esperando a ese job, o al
    de la minimización que se volvió a lanzar). Sin escribir (--dry-run, que va sin cerrojo), replicas.json no cambia"""
    o = registro["origen"]
    try:
        completo = completar_origen(registro, estricto=True, escribir=escribir)
    except RuntimeError as e:
        raise SinOrigen(str(e))
    if not completo:
        try:
            job = job_partida(o, estricto=True)
        except RuntimeError as e:
            raise SinOrigen(str(e))
        if not job:
            raise SinOrigen(sin_minimizacion(o))
        # el top se copia a rN/ al enviar: tiene que estar, y ser el que se apuntó (antes una traza al copiar)
        if not os.path.isfile(o["top"]) or sha(o["top"]) != o.get("sha256_top"):
            raise SinOrigen(f"{FICHERO} says the replicas start from {o['top']}, which "
                            + ("no longer exists" if not os.path.isfile(o["top"]) else "has changed since")
                            + f" (the minimization {o['rst']} is still in the queue). If the replicas it was written "
                            f"for are gone, move {FICHERO} away and run makep replicas again")
        if job[0] != str(o.get("pendiente")):
            o["pendiente"] = job[0]
            if escribir:
                guardar_registro(registro)
        return {"rst": o["rst"], "top": o["top"], "nota_top": "", "pendiente": job[0],
                "como": f"from {FICHERO}, minimization still in the queue (job {job[0]}, {job[2]})"}
    for clave in ("rst", "top"):
        ruta = o[clave]
        if not os.path.isfile(ruta):
            raise SinOrigen(f"{FICHERO} says the replicas start from {ruta}, which no longer exists. If you moved it, "
                            f"fix the path in {FICHERO} (the sha256 is checked all the same)")
        if sha(ruta) != o[f"sha256_{clave}"]:
            raise SinOrigen(f"{ruta} has changed since the replicas were made (its sha256 differs from the one in "
                            f"{FICHERO}): the new ones would not start from the same structure")
    return {"rst": o["rst"], "top": o["top"], "como": f"from {FICHERO}", "nota_top": "", "pendiente": None}


# ---------------------------------------------------------------------------------------------- réplicas
def carpetas_replica():
    """Las rN de aquí (proyecto.replicas_en: una sin ningún fichero no cuenta)"""
    return proyecto.replicas_en(".")


def jobs_en_cola(estricto=False):
    """{carpeta real: [(id, nombre, estado, motivo, tiempo, nodo)]} de los jobs del usuario (lo de
    status.jobs_cola_aqui, así estado_replica no pide squeue otra vez por cada equilibración pendiente). Con estricto,
    RuntimeError si squeue no contesta (proyecto.squeue)"""
    jobs = {}
    for i, nombre, estado, motivo, tiempo, nodo, carpeta in proyecto.squeue("%i|%j|%T|%r|%M|%N|%Z", estricto):
        jobs.setdefault(carpeta, []).append((i, nombre, estado, motivo, tiempo, nodo))
    return jobs


def estado_replica(carpeta, cola):
    """Texto: equilibración, bloques hechos / total y jobs en cola (rN/eq + rN/prod, o todo en rN como antes)"""
    c_eq, c_prod = proyecto.partes_replica(carpeta)
    eq = flujo.restart_eq(c_eq)
    textos = ["eq done" if eq else ("eq pending" if os.path.exists(os.path.join(c_eq, SUB_EQ)) else "no eq")]
    if eq:  # su comprobación (eq_check.json): antes "eq done" aunque fallara o un ligando se fuera de su sitio
        import comprobar_eq
        chequeo = comprobar_eq.leer(c_eq) or {}
        fuera = chequeo.get("fuera") or []
        if not chequeo.get("ok", True):
            textos[0] += " \033[31mbut its check found problems (eq_check.json)\033[0m"
        if fuera:
            textos[0] += (f" \033[33mbut {', '.join(fuera[:3])}{' and more' if len(fuera) > 3 else ''} left "
                          f"{'its' if len(fuera) == 1 else 'their'} site\033[0m")
        pose = chequeo.get("pose") or []  # en su sitio con otra pose (antes era una salida)
        if pose:
            textos[0] += (f" \033[33m({', '.join(pose[:3])}{' and more' if len(pose) > 3 else ''} changed "
                          f"{'its' if len(pose) == 1 else 'their'} pose)\033[0m")
    sub = os.path.join(c_prod, amber_md.SUB_PROD)
    previa = os.getcwd()
    total, hechos = None, 0
    try:
        if not eq and os.path.exists(os.path.join(c_eq, SUB_EQ)):  # pendiente: cómo va, como en makep status
            os.chdir(c_eq)
            import status
            estado = status.estado_equilibracion(cola.get(os.path.realpath(c_eq), []))
            if estado:
                textos = ["eq " + estado["texto"].split("\n")[0]]
            os.chdir(previa)
        if os.path.isdir(c_prod):
            os.chdir(c_prod)
            leido = amber_md.leer_sub()
            if leido:
                serie, total = leido["serie"], leido["total"]
            else:
                tops = [t for t in ficheros(prod.EXT_TOP) if not prod.es_top_stripeado(t)]  # no FTraj.x.top
                serie = amber_md.serie_estandar(os.path.splitext(tops[0])[0]) if tops else None
            hechos = len(amber_md.bloques_hechos(serie)) if serie else 0
    finally:
        os.chdir(previa)
    textos.append(f"prod {hechos}/{total if total else '?'} blocks" if os.path.exists(sub) or hechos else "no prod")
    if total and not hechos and not os.path.exists(os.path.join(c_prod, amber_md.JOBS_FILE)):  # SLURM no la quiso
        textos[-1] += " (\033[31mnot submitted\033[0m)"
    if hechos and textos[0] == "no eq":  # la equilibración se hizo en otra carpeta
        textos.pop(0)
    jobs = cola.get(os.path.realpath(c_eq), []) + (cola.get(os.path.realpath(c_prod), []) if c_prod != c_eq else [])
    if jobs:
        corriendo = sum(1 for j in jobs if j[2] == "RUNNING")
        textos.append(f"{len(jobs)} job{'s' if len(jobs) > 1 else ''} in the queue" + (f" ({corriendo} running)" if corriendo else ""))
    elif total and hechos < total and os.path.exists(os.path.join(c_prod, amber_md.JOBS_FILE)):
        textos.append("\033[31mstopped\033[0m (cd " + os.path.normpath(c_prod) + " && makep status"
                      + (", no blocks: makep replicas --redo " + os.path.basename(carpeta) if not hechos else "") + ")")
    return " · ".join(textos)


def apuntar_origen(registro):
    """completar_origen para lo que solo enseña cómo van (makep replicas sin -n, makep status), que no tiene el
    cerrojo. En registro, solo en memoria. En replicas.json, con el cerrojo y sobre lo que hay entonces (otro makep
    puede haber apuntado una réplica tras leer registro). Si no se puede tener, no se apunta ni se dice: lo hará el
    siguiente"""
    antes = (registro.get("origen") or {}).get("sha256_rst")
    completar_origen(registro)
    if (registro.get("origen") or {}).get("sha256_rst") == antes:
        return
    try:
        with proyecto.cerrojo("."):
            completar_origen(leer_registro(), escribir=True)
    except (proyecto.SinCerrojo, OSError):
        pass


def mostrar_estado(registro, seco=False):
    """Cómo va cada réplica de esta carpeta. Con seco (--dry-run) no se escribe nada"""
    reps = carpetas_replica()
    if seco:
        completar_origen(registro)
    else:
        apuntar_origen(registro)
    if registro.get("origen"):
        o = registro["origen"]
        sha_rst = o.get("sha256_rst")
        print(f"Replicas of {o['rst']} " + (f"(sha256 {sha_rst[:12]}...) " if sha_rst else "(not written yet) ")
              + f"with {o['top']}")
        if sha_rst:
            print(f"  ({o.get('como', '')})")
        else:  # cómo va la minimización ahora (no cuando se crearon las réplicas)
            job = job_partida(o)
            print(f"  (minimization in the queue: job {job[0]}, {job[2]}. The equilibrations wait for it)" if job
                  else f"  \033[31m{sin_minimizacion(o)}\033[0m")
    if not reps:
        print(f"No replicas (folders r1, r2...) here. To create them: makep replicas -n 3 -q {cola_ejemplo()}")
        return
    cola = jobs_en_cola()
    datos = registro.get("replicas", {})
    for r in reps:
        semillas = datos.get(r, {})
        extra = f"  (ig {semillas['ig_heat']}/{semillas['ig_press']})" if "ig_heat" in semillas else \
            ("" if r in datos else "  (not created by makep replicas)")
        print(f"  {r:<4} {estado_replica(r, cola)}{extra}")
    nuevas = any(os.path.isdir(os.path.join(r, PROD)) for r in reps)
    print(f"Compare: makep compare   ·   each one: cd rN{'/' + PROD if nuevas else ''} && makep status")


def semilla(usadas):
    while True:
        s = random.SystemRandom().randint(1, 999999)
        if s not in usadas:
            usadas.add(s)
            return s


def poner_ig(texto, ig):
    """El mismo input con ig=<semilla> (si no lleva ig, Amber usa siempre la misma: 71277) y ntxo=2 (restart NetCDF:
    en texto, ntxo=1 y el defecto de Amber, una coordenada de -1000 Å o menos no cabe y el restart no se puede leer).
    Dentro de &cntrl y sin distinguir mayúsculas, como lo lee Amber (seguir_paso.poner): antes un IG=4123 propio se
    quedaba detrás del ig nuevo, Amber usa el último y todas las réplicas salían con la misma semilla"""
    try:
        a, b = bloque_cntrl(texto)
    except ValueError:
        return texto  # sin &cntrl no es una entrada de Amber (pmemd lo dirá)
    cuerpo = texto[a:b]
    for clave, valor in (("ig", ig), ("ntxo", 2)):
        cuerpo = poner_namelist(cuerpo, clave, valor)
    return texto[:a] + cuerpo + texto[b:]


def eq_propia():
    """Los .in de la equilibración de la carpeta del sistema (si están eq_heat.in y eq_press.in, se usan en vez de los
    del menú 5): [(paso, texto)] con los pasos de restricciones que haya (pasos_carpeta), o None"""
    if os.path.isfile("eq_heat.in") and os.path.isfile("eq_press.in"):
        textos = []
        for paso in pasos_carpeta():
            with open(f"{paso}.in") as fh:
                textos.append((paso, fh.read()))
        return textos
    return None


# DISANG de un .list propio (--restraints), no el <paso>.rest de los diedros de los lípidos que escribe el job
_RE_DISANG_LIST = re.compile(r"^\s*DISANG\s*=\s*(?!eq_\w+\.rest\s*$)\S", re.MULTILINE)
_RE_DISANG_FICHERO = re.compile(r"^\s*DISANG\s*=\s*(\S+)", re.MULTILINE)


def copiar(f, carpeta, nombre, ruta=False):
    """Copia f a la carpeta (si no está). False si ya hay uno distinto con ese nombre (no se pisa) o si f no existe.
    ruta: en su misma ruta relativa dentro de la carpeta (el DISANG restraints/x.list de unas entradas propias)"""
    destino = os.path.join(carpeta, f if ruta else os.path.basename(f))
    if ruta:
        os.makedirs(os.path.dirname(destino) or carpeta, exist_ok=True)
    if not os.path.isfile(f):
        print(f"{nombre}: {f} does not exist: nothing is submitted")
        return False
    if not os.path.exists(destino):
        shutil.copy2(f, destino)
    elif sha(destino) != sha(f):
        print(f"{nombre}: its {os.path.relpath(destino)} is not the one in {f} (different sha256): nothing is touched")
        return False
    return True


def corte_heredado(corte, membrana):
    """El cut de una réplica nueva: el de las que ya hay (corte, o None), salvo uno por debajo del de la membrana en
    un sistema con membrana (el del agua que les dio un fallo de makep replicas: heredado, un --redo seguía a 8 Å)"""
    return corte_de(membrana) if corte is None or corte_bajo_membrana(corte, membrana) else corte


def corte_otras(carpeta, nombre=None):
    """El cut de las réplicas que ya hay en la carpeta (sus eq y prod), sin la que se crea, o None"""
    otras = sorted(d for d in (os.listdir(carpeta) if os.path.isdir(carpeta) else [])
                   if proyecto.RE_REPLICA.fullmatch(d) and d != nombre and os.path.isdir(os.path.join(carpeta, d)))
    return corte_entradas([c for d in otras for c in proyecto.partes_replica(os.path.join(carpeta, d))])


def crear_replica(nombre, origen, args, queue_config, qos_name, ig_heat, ig_press, propia):
    """rN/eq (inputs y sbatch de la equilibración) y rN/prod (makep prod encadenado). Si la minimización aún corre
    (origen["pendiente"]), sub_eq.sh trae la estructura al arrancar y espera a ese job. {datos para replicas.json}
    o None. Si falla antes de enviar la equilibración, la rN que se creó aquí se quita (antes quedaba vacía)"""
    nueva = not flujo.es_replica(nombre)
    hecho = {}
    try:
        return _crear_replica(nombre, origen, args, queue_config, qos_name, ig_heat, ig_press, propia, hecho)
    finally:
        # (si otro makep tomó el cerrojo de este, esa rN puede ser ya la suya)
        if nueva and "eq_id" not in hecho and os.path.isdir(nombre) and not proyecto.cerrojo_perdido():
            shutil.rmtree(nombre)


def _crear_replica(nombre, origen, args, queue_config, qos_name, ig_heat, ig_press, propia, hecho):
    top, rst = origen["top"], origen["rst"]
    pendiente = origen.get("pendiente")
    prefijo = os.path.splitext(os.path.basename(top))[0]
    # una réplica de un proyecto derivado: sus coordenadas de partida (no la minimización del proyecto, que no hay), y
    # la minimizada que dejará su sub_eq.sh con el nombre de siempre
    derivado = (origen.get("derivado") or {}).get(nombre)
    if origen.get("derivado") and not derivado:
        print(f"{nombre}: this derived project has no starting coordinates for it (it has: "
              f"{', '.join(origen['derivado'])})")
        return None
    if derivado:
        if args.restraints:
            print("--restraints is not for a derived project (its relaxation has its own restraints, [derive] of "
                  "system.conf)")
            return None
        propia = None
        partida_derivada, rst = derivado, f"{prefijo}_min2.rst"
    listas = glob.glob("*.list")
    disang = args.restraints or any(_RE_DISANG_LIST.search(t) for _, t in (propia or []))
    # el fichero que dice cada DISANG (las entradas de makep: restraints_k10.list): antes bastaba con que hubiera
    # algún .list, y con otro nombre pmemd fallaba en el nodo
    pedidos = (["restraints_k10.list"] if args.restraints and not propia else []) + sorted(
        {m.group(1) for _, t in (propia or []) for m in _RE_DISANG_FICHERO.finditer(t)
         if not re.fullmatch(r"eq_\w+\.rest", m.group(1))})
    faltan = [f for f in pedidos if not os.path.isfile(f)]
    # Uno en otra carpeta (DISANG=restraints/x.list) o con otro nombre va a rN/eq en su misma ruta, y sub_eq.sh lo
    # lleva al scratch, como sub_prod.sh (antes no se enviaba). Uno de fuera de la
    # carpeta (..) no: en rN/eq la ruta sería otra. Uno absoluto se lee de donde está
    fuera = [f for f in pedidos if not os.path.isabs(f) and ".." in f.replace("\\", "/").split("/")]
    if disang and fuera:
        print(f"The equilibration inputs read {', '.join(fuera)} (DISANG), outside this folder: put them in this "
              "folder (or in a folder inside it), or write their absolute path")
        return None
    con_ruta = [f for f in pedidos if not os.path.isabs(f) and f not in listas]
    if disang and (faltan or not (listas or pedidos)):
        print("The equilibration inputs use restraints (DISANG) and "
              + (f"{', '.join(faltan)} {'is' if len(faltan) == 1 else 'are'} not in this folder" if faltan
                 else "there is no .list file in this folder"))
        return None
    c_eq, c_prod = os.path.join(nombre, EQ), os.path.join(nombre, PROD)
    # ¿con membrana?, aquí: top es relativo a esta carpeta, y desde rN/eq (chdir de abajo) no se encontraba y era
    # siempre "sin membrana" (la relajación de un hijo con ntp=1 y el cut de la eq de una réplica nueva a 8 Å, también
    # el de su producción, que lo toma de la eq: la tercera ronda de derive en el cluster)
    con_membrana = tiene_membrana(top)
    # con .in propios, los .rest de los lípidos solo si son los pasos de membrana
    membrana = con_membrana and (not propia or [p for p, _ in propia] == pasos_eq(True))
    # el protocolo de su equilibración (restricciones.PROTOCOLOS)
    protocolo = "derived" if derivado else "own" if propia else "membrane" if membrana else "water"
    os.makedirs(c_eq, exist_ok=True)
    os.makedirs(c_prod, exist_ok=True)
    # makep.conf no se copia: el de esta carpeta (y el del proyecto) ya vale en rN/eq y rN/prod (sim_config.cadena_conf)
    for f in [top] + ([partida_derivada] if derivado else [] if pendiente else [rst]) + (listas if disang else []):
        if not copiar(f, c_eq, nombre):
            return None
    for f in con_ruta if disang else []:
        if not copiar(f, c_eq, nombre, ruta=True):
            return None
    # En prod también la minimización (como en las réplicas de antes): es la referencia de fulltraj, rmsd... (la de
    # una réplica derivada la copia su sub_eq.sh cuando la hace)
    for f in [top] + ([] if pendiente or derivado else [rst]):
        if not copiar(f, c_prod, nombre):
            return None
    previa = os.getcwd()
    # la estructura de partida (la minimización, o la del build si aún se minimiza): las aguas de los metales sujetos
    partida = partida_eq(top, partida_derivada if derivado else rst)
    partida = os.path.abspath(partida) if partida else None
    datos_d = origen.get("datos_derivado") or {}
    try:
        os.chdir(c_eq)
        if derivado:
            # la minimización localizada y la relajación con restricciones ([derive] de system.conf), con el cut y el
            # mdin de la producción del padre
            op = datos_d.get("opciones") or derivacion.opciones()
            mdin_padre = (datos_d.get("padre") or {}).get("mdin")
            corte = (valor_namelist(mdin_padre, "cut") if mdin_padre else None) or corte_de(con_membrana)
            n_libres, res_libres = escribir_min_derivado(
                os.path.basename(top), os.path.basename(partida_derivada),
                datos_d["residuo_hijo"], op, corte)
            pasos = escribir_in_pasos(os.path.basename(top), False, ig_heat, args.temperature, con_membrana,
                                      partida, corte, derivado=derivacion.pasos_relajacion(op), ig_press=ig_press,
                                      barostato=getattr(args, "barostat", "berendsen"))
            print(f"{nombre}: localized minimization of {n_libres} atoms ({res_libres} residues within "
                  f"{op['min_free_distance']:g} A of the new ligand), then {sum(op['relax_ps']):g} ps of relaxation "
                  f"in {len(pasos)} steps")
        elif propia:  # semillas como escribir_in_pasos: ig_heat + k en el k-ésimo paso, ig_press en eq_press
            for k, (paso, texto) in enumerate(propia):
                with open(f"{paso}.in", "w") as fh:
                    fh.write(poner_ig(texto, ig_press if paso == "eq_press" else ig_heat + k))
            pasos = [p for p, _ in propia]
        else:
            pasos = escribir_in_eq(restraints=args.restraints, ig_heat=ig_heat, ig_press=ig_press, membrana=membrana,
                                   top=os.path.basename(top), temperatura=args.temperature, coords=partida,
                                   corte=corte_heredado(corte_otras(previa, nombre), con_membrana),
                                   barostato=getattr(args, "barostat", "berendsen"))
        usuario = os.environ.get("USER", "x")[:1]
        traer = []
        if pendiente:
            ruta = os.path.relpath(os.path.join(previa, rst))
            traer = [(ruta, os.path.basename(rst)), (ruta, os.path.join("..", PROD, os.path.basename(rst)))]
        escribir_sub_eq(prefijo, os.path.basename(top), os.path.basename(rst), queue_config, qos_name,
                        f"{usuario}_{prefijo}_{proyecto.etiqueta_replica('.') or nombre}_eq", restraints=disang, traer=traer, membrana=membrana,
                        pasos=pasos, derivado=os.path.basename(partida_derivada) if derivado else None,
                        protocolo=protocolo)
        eq_id, error = proyecto.sbatch(SUB_EQ, pendiente)
        if eq_id is None:
            print(f"{nombre}: sbatch error for the equilibration: {error}")
            return None
        hecho["eq_id"] = eq_id
        print(f"{nombre}: equilibration submitted in {c_eq}/ (job {eq_id}, ig {ig_heat} and {ig_press}"
              + (f", waits for the minimization {pendiente}" if pendiente else "") + ")")
        os.chdir(os.path.join(previa, c_prod))
        if derivado and mdin_padre and not os.path.exists("mdin") and abs(
                (amber_md.temperatura_mdin(mdin_padre) or args.temperature) - args.temperature) < 0.01:
            with open("mdin", "w") as fh:  # la producción, con la entrada de la del padre
                fh.write(mdin_padre)
        argv = ["--queue", str(args.queue), *(["--qos", args.qos] if args.qos else []), "--blocks", str(args.blocks),
                *(["--per-job", str(args.per_job)] if args.per_job else []),
                "--rst", os.path.join("..", EQ, f"{prefijo}_eq_press.rst"),
                "--after", eq_id, "--temperature", f"{args.temperature:g}", "--analysis", *(args.analysis or ["-"])]
        rc = prod.main(argv)
        ids = []
        if os.path.exists(amber_md.JOBS_FILE):
            with open(amber_md.JOBS_FILE) as f:
                ids = f.read().split()
    finally:
        os.chdir(previa)
    if rc and not ids:  # ni un job: la equilibración acabaría y nada la seguiría
        orden = f"cd {shlex.quote(os.path.normpath(c_prod))} && makep prod {' '.join(map(shlex.quote, argv))}"
        print(f"\033[31m{nombre}: its production is NOT in the queue\033[0m (what stopped it is above). Its "
              f"equilibration is (job {eq_id}), so do not repeat the replica. When it is fixed: {orden}")
    print()
    # por_job_pedido: el --per-job dado (None: los que caben en el tiempo, prod.por_job_auto). El "por_job" de antes
    # (10 aunque no se diera) ya no se hereda: es reparto de la cola, no protocolo
    # prod_jobs: el primero y el último de la cadena (uno solo si cabe en un job: antes salía dos veces, BPTI)
    return {"ig_heat": ig_heat, "ig_press": ig_press, "eq_job": eq_id, "prod_jobs": ids[:1] + ids[1:][-1:],
            "bloques": args.blocks, "por_job_pedido": args.per_job, "temperatura": args.temperature,
            "restricciones": bool(args.restraints), "barostato": getattr(args, "barostat", "berendsen"),
            "analisis": [j for j in (args.analysis or []) if j != "-"],
            "partida": {"rst": partida_derivada, "sha256": sha(partida_derivada)} if derivado else None,
            "protocolo": protocolo,
            "eq": PROTOCOLOS[protocolo]["texto"].format(", ".join(p + ".in" for p, _ in propia or [])),
            "carpetas": [EQ, PROD],
            # las entradas de la eq como las escribió makep: --redo dice cuáles se cambiaron a mano (van con el intento a
            # failed_<fecha>/ y el nuevo usa las de makep)
            "entradas_eq": entradas_eq(nombre),
            "fecha": datetime.datetime.now().isoformat(timespec="seconds"), "ok": rc == 0}


def entradas_eq(nombre):
    """{fichero .in de rN/eq: sha256} (desde la carpeta del proyecto)"""
    c_eq = proyecto.partes_replica(nombre)[0]
    try:
        return {f: sha(os.path.join(c_eq, f)) for f in sorted(os.listdir(c_eq)) if f.endswith(".in")}
    except OSError:
        return {}


def eq_cambiadas(nombre, anterior):
    """Los .in de rN/eq que ya no son los que escribió makep al crear la réplica (registro: entradas_eq)"""
    c_eq = proyecto.partes_replica(nombre)[0]
    return [f for f, h in sorted((anterior.get("entradas_eq") or {}).items())
            if os.path.isfile(os.path.join(c_eq, f)) and sha(os.path.join(c_eq, f)) != h]


# Lo que se queda en la carpeta al rehacer una réplica de antes (todo en rN/; lo demás va a failed_<fecha>/, antes
# fallo_<fecha>/): el top, la partida, makep.conf, las restricciones y el mdin de producción (por si se ha cambiado)
def apartar_intento(nombre, origen):
    """Mueve a <nombre>/failed_<fecha>/ lo que dejó el intento anterior (eq, producción fallida, logs): rN/eq y rN/prod
    enteras, o (réplicas de antes) los ficheros de rN. Ruta"""
    quedan = {os.path.basename(origen["top"]), os.path.basename(origen["rst"]), CONF_FILE, "mdin", FICHERO}
    destino = os.path.join(nombre, "failed_" + datetime.datetime.now().strftime("%Y%m%d_%H%M%S"))
    os.makedirs(destino)
    for f in sorted(os.listdir(nombre)):
        ruta = os.path.join(nombre, f)
        if f in (EQ, PROD) and os.path.isdir(ruta):
            shutil.move(ruta, os.path.join(destino, f))
            proyecto.soltar_cerrojo(os.path.join(destino, f))  # el de rehacer_todas, que se ha ido con la carpeta
            continue
        if f in quedan or f.endswith(".list") or f.startswith(("failed_", "fallo_")) or os.path.isdir(ruta):
            continue
        shutil.move(ruta, os.path.join(destino, f))
    return destino


def entradas_propias(carpeta):
    """Lo que el usuario ha puesto en rN/eq o rN/prod y makep no vuelve a escribir al rehacerla: makep.conf, y en
    rN/prod el mdin si no es el de makep (es_mdin_estandar) con los ficheros de su DISANG (estén donde estén:
    restraints.list, ../restraints/x.list o una ruta absoluta, como los acepta makep prod). Rutas desde la carpeta"""
    res = []
    mdin = os.path.join(carpeta, "mdin")
    if os.path.basename(carpeta) == PROD and os.path.isfile(mdin):
        with open(mdin) as f:
            texto = f.read()
        # con el cut de la eq de la réplica: un mdin de makep al que solo se le cambió el cut es propio
        corte_eq = corte_entradas([os.path.join(os.path.dirname(carpeta), EQ)])
        if not prod.es_mdin_estandar(texto, (corte_eq,) if corte_eq else prod.CORTES):
            res.append("mdin")
            res += [d for d in re.findall(r"^\s*DISANG\s*=\s*([^\s,]+)", texto, re.M)
                    if os.path.isfile(os.path.join(carpeta, d))]
    if os.path.isfile(os.path.join(carpeta, CONF_FILE)):
        res.append(CONF_FILE)
    return res


def devolver_propias(nombre, apartado, propios):
    """Tras apartar_intento: lo de entradas_propias ({carpeta: [(ruta desde la carpeta, ruta real de antes)]}) que se
    fue a apartado/ vuelve a su sitio; lo que estaba fuera de lo apartado (un DISANG absoluto, ../restraints/ de rN)
    sigue donde estaba. Antes se copiaba de apartado/<carpeta>/<ruta>: con una ruta absoluta era el mismo fichero
    (SameFileError) y con ../ uno que no estaba, a medias: rN/eq y rN/prod ya apartadas.
    -> {carpeta: [rutas devueltas]}"""
    base = os.path.realpath(nombre)
    devueltas = {}
    for c, fs in propios.items():
        for f, real in fs:
            if os.path.isfile(real):
                continue
            rel = os.path.relpath(real, base)
            origen = os.path.join(apartado, rel)
            if rel.startswith(os.pardir) or not os.path.isfile(origen):
                print(f"{nombre}: {f} (read by {os.path.join(c, f)}) is no longer at {real}")
                continue
            os.makedirs(os.path.dirname(real), exist_ok=True)
            shutil.copy2(origen, real)
            devueltas.setdefault(c, []).append(f)
    return devueltas


def texto_corte_otras(corte, membrana, derivado=False):
    """Lo que dice makep replicas del cut de las réplicas que ya hay (corte_otras), o None. Un hijo de derive toma el
    de su padre, también en las nuevas: decía "The new ones use 10 Å. Redo the others", y --redo no lo cambia"""
    if corte_bajo_membrana(corte, membrana) and derivado:
        return (f"The existing replicas run with a cut of {corte:g} Å, and this system has a membrane: this project "
                "took it from its parent (makep replicas gave the cut of water to the replicas of a membrane made "
                "from 06/11/2026 to 21/11/2026 by mistake), and the new ones take it too. Redo the replicas of the "
                "parent (makep replicas --redo rN -q <queue> there) and derive this project again")
    if corte_bajo_membrana(corte, membrana):
        return (f"The existing replicas run with a cut of {corte:g} Å, and this system has a membrane: makep replicas "
                "gave them the cut of water by mistake (replicas made from 06/11/2026 to 21/11/2026). The new ones use "
                f"{corte_de(True):g} Å. Redo the others to compare them: makep replicas --redo rN -q <queue>")
    if corte and corte != corte_de(membrana):
        return (f"Cut of {corte:g} Å, as the existing replicas (makep uses {corte_de(membrana):g} Å for a new "
                "project): they stay comparable")
    return None


def como_las_que_hay(args, registro):
    """Las réplicas nuevas, como las que ya hay (que sigan siendo réplicas comparables): sus bloques, análisis, el
    --per-job si se dio a mano, la temperatura, las restricciones y el barostato, salvo lo que se dé en el comando.
    Cambia args y dice lo que heredó. El barostato, como en --redo: antes, tras -n 2 --barostat montecarlo, un -n 4
    daba r3 y r4 con Berendsen sin decirlo"""
    previas = [v for v in registro.get("replicas", {}).values() if v.get("bloques")]
    if previas:
        ultima = previas[-1]
        iguales = []
        if not args.blocks_given and ultima["bloques"] != args.blocks:
            args.blocks = ultima["bloques"]
            iguales.append(f"{args.blocks} blocks")
        if not args.per_job_given and ultima.get("por_job_pedido") and ultima["por_job_pedido"] != args.per_job:
            args.per_job = ultima["por_job_pedido"]
            iguales.append(f"{args.per_job} per job")
        if args.analysis is None and ultima.get("analisis"):
            args.analysis = ultima["analisis"]
            iguales.append("analysis " + " ".join(args.analysis))
        if not args.temperature_given and ultima.get("temperatura") and ultima["temperatura"] != args.temperature:
            args.temperature = ultima["temperatura"]
            iguales.append(f"{args.temperature:g} K")
        if not args.restraints and ultima.get("restricciones"):
            args.restraints = True
            iguales.append("--restraints")
        if not getattr(args, "barostat_given", False) and ultima.get("barostato") \
                and ultima["barostato"] != getattr(args, "barostat", "berendsen"):
            args.barostat = ultima["barostato"]
            iguales.append(f"the {args.barostat} barostat")
        if iguales:
            print(f"As the existing replicas: {', '.join(iguales)} (give --blocks/--per-job/--analysis/--temperature/"
                  "--barostat to change it)")


def rehacer_todas(nombres, *datos):
    """--redo: rehacer cada réplica con el cerrojo de la carpeta de su producción (un makep prod que está enviando allí
    no se aparta a medias, y la cola se mira con él puesto). Al apartar rN/prod se suelta (apartar_intento), y el makep
    prod de la nueva pone el suyo. Si squeue no contesta no se aparta nada: podría ser la carpeta de una producción que
    está corriendo"""
    def con_la_cola(nombre):
        try:
            cola = jobs_en_cola(estricto=True)
        except RuntimeError as e:
            print(f"{nombre}: {e}")
            return 1
        return rehacer([nombre], *datos, cola=cola)

    rc = 0
    for nombre in nombres:
        hacer = functools.partial(con_la_cola, nombre)
        carpetas = [proyecto.partes_replica(nombre)[1], nombre] if RE_REPLICA.fullmatch(nombre) else []
        donde = next((c for c in carpetas if os.path.isdir(c)), None)
        rc |= proyecto.con_cerrojo(donde, hacer) if donde else hacer()  # (sin carpeta: rehacer dice que no está)
    return rc


def rehacer(nombres, origen, args, queue_config, qos_name, registro, cola=None):
    """--redo rN: repite la equilibración (semillas nuevas, restart NetCDF) y la producción de una réplica sin
    bloques hechos, o con bloques hechos con el cut del agua en un sistema con membrana (el fallo de makep replicas
    del 06/11 al 21/11/2026, corte_bajo_membrana: status manda aquí); lo del intento anterior queda en
    rN/failed_<fecha>/. cola: jobs_en_cola (la da rehacer_todas)"""
    cola = jobs_en_cola() if cola is None else cola
    propia = eq_propia()
    usadas = {v.get(k) for v in registro["replicas"].values() for k in ("ig_heat", "ig_press")}
    fallos = 0
    for nombre in nombres:
        if not RE_REPLICA.fullmatch(nombre) or not os.path.isdir(nombre):
            print(f"{nombre}: there is no replica with that name here ({', '.join(carpetas_replica()) or 'none'})")
            fallos += 1
            continue
        c_eq, c_prod = proyecto.partes_replica(nombre)
        en_cola = sorted({j[0] for c in {c_eq, c_prod} for j in cola.get(os.path.realpath(c), [])})
        if en_cola:
            print(f"{nombre}: it has jobs in the queue ({', '.join(en_cola)}): cancel them first (scancel)")
            fallos += 1
            continue
        tops = [f for f in ficheros(prod.EXT_TOP, c_prod) if not prod.es_top_stripeado(f)] \
            if os.path.isdir(c_prod) else []
        serie = amber_md.serie_estandar(os.path.splitext(os.path.basename(tops[0]))[0]) if tops else None
        previa = os.getcwd()
        os.chdir(c_prod if os.path.isdir(c_prod) else nombre)
        try:
            hechos = amber_md.bloques_hechos(serie) if serie else []
        finally:
            os.chdir(previa)
        corte = corte_entradas([c_eq, c_prod])
        if hechos and (origen.get("derivado") or not corte_bajo_membrana(corte, tiene_membrana(origen["top"]))):
            print(f"{nombre}: it already has {len(hechos)} production blocks: not redone (its equilibration is fine)")
            fallos += 1
            continue
        if hechos:  # el cut del agua en un sistema con membrana (el fallo de makep replicas): se rehace, y lo hecho
            # queda en failed_<fecha>/ como siempre (status lo dice y manda aquí)
            print(f"{nombre}: its {len(hechos)} production blocks ran with a cut of {corte:g} Å, and the system has a "
                  f"membrane (makep replicas gave it the cut of water by mistake): redone at {corte_de(True):g} Å. "
                  "Its blocks and analyses are kept with the previous attempt")
        anterior = registro["replicas"].get(nombre) or {}
        args_r = argparse.Namespace(**vars(args))  # sin --analysis/--blocks/--per-job: los de la vez anterior
        if args.analysis is None and anterior.get("analisis"):
            args_r.analysis = anterior["analisis"]
        if not args.blocks_given and anterior.get("bloques"):
            args_r.blocks = anterior["bloques"]
        if not args.per_job_given and anterior.get("por_job_pedido"):
            args_r.per_job = anterior["por_job_pedido"]
        if not args.temperature_given and anterior.get("temperatura"):
            args_r.temperature = anterior["temperatura"]
        if not getattr(args, "barostat_given", False) and anterior.get("barostato"):
            args_r.barostat = anterior["barostato"]  # el de la vez anterior, como la temperatura
        if not args.restraints and anterior.get("restricciones"):
            args_r.restraints = True  # --restraints de la vez anterior (antes se perdía sin repetirlo)
        # lo propio de rN/prod (un mdin cambiado a mano, su DISANG, makep.conf) y el makep.conf de rN/eq: antes iban
        # con el intento a failed_<fecha>/ y la producción nueva salía con el protocolo estándar
        propios = {c: [(f, os.path.realpath(os.path.join(c, f))) for f in entradas_propias(c)]
                   for c in dict.fromkeys((c_eq, c_prod)) if c != nombre and os.path.isdir(c)}
        if any(f == "mdin" for f, _ in propios.get(c_prod, [])):
            with open(os.path.join(c_prod, "mdin")) as f:
                texto_mdin = f.read()
            t_mdin = amber_md.temperatura_mdin(texto_mdin)
            corte_mdin = corte_entradas([c_prod])
            if not origen.get("derivado") and corte_bajo_membrana(corte_mdin, tiene_membrana(origen["top"])):
                # lo propio vuelve tal cual: con el cut del agua, la producción nueva seguiría a 8 Å (y status y
                # --redo se contradecían: uno mandaba rehacer y el otro decía que la eq estaba bien)
                print(f"{nombre}: the mdin of {c_prod} (changed by hand, kept for the new attempt) runs with a cut of "
                      f"{corte_mdin:g} Å, and the system has a membrane: change cut to {corte_de(True):g} in that mdin "
                      "(or remove it for the standard one). Nothing is moved")
                fallos += 1
                continue
            if t_mdin is not None and abs(t_mdin - args_r.temperature) > 0.01:
                print(f"{nombre}: the mdin of {c_prod} (changed by hand, kept for the new attempt) runs at "
                      f"{t_mdin:g} K and the replica would go at {args_r.temperature:g} K: give --temperature "
                      f"{t_mdin:g}, or change temp0 in that mdin (or remove it for the standard one). Nothing is moved")
                fallos += 1
                continue
        cambiadas = eq_cambiadas(nombre, anterior)
        proyecto.comprobar_cerrojos()  # (la producción que hay puede ser ya la de otro makep)
        apartado = apartar_intento(nombre, origen)
        print(f"{nombre}: the previous attempt is kept in {apartado}/")
        if cambiadas:
            print(f"{nombre}: {', '.join(cambiadas)} of {c_eq} had been changed by hand. The new attempt uses the ones "
                  f"makep writes, and yours are in {os.path.join(apartado, EQ) if c_eq != nombre else apartado}/. "
                  "For your own "
                  "equilibration in every replica: eq_heat.in and eq_press.in in the folder of the system")
        for c, fs in devolver_propias(nombre, apartado, propios).items():
            print(f"{nombre}: kept for the new attempt in {c}/: {', '.join(fs)}")
        datos = crear_replica(nombre, origen, args_r, queue_config, qos_name, semilla(usadas), semilla(usadas), propia)
        if datos is None:
            fallos += 1
            continue
        if anterior:
            datos["intentos"] = anterior.pop("intentos", []) + [dict(anterior, apartado=apartado)]
        registro["replicas"][nombre] = datos
        guardar_registro(registro)
        fallos += 0 if datos["ok"] else 1
    return 1 if fallos else 0


def origen_para_registro(origen):
    """Lo que se apunta en replicas.json. Con la minimización aún en cola, sin el sha256 de la partida (se apunta en
    cuanto exista, la próxima vez que se use makep replicas aquí)"""
    pendiente = origen.get("pendiente")
    return {"rst": origen["rst"], "sha256_rst": None if pendiente else sha(origen["rst"]), "top": origen["top"],
            "sha256_top": sha(origen["top"]), "como": origen["como"], "pendiente": pendiente,
            "fecha": datetime.datetime.now().isoformat(timespec="seconds")}


def comprobar_minimizacion(origen, args):
    """La comprobación de makep min (comprobar_min.py: min_check.json junto a la minimización): si encontró algo, no
    se empieza (salvo --ignore-min-check). Con la minimización aún en cola, su job acaba con error y las réplicas que
    esperan a ella se cancelan solas. True si se sigue"""
    import comprobar_min
    res = comprobar_min.leer(os.path.dirname(os.path.abspath(origen["rst"])))
    if res and res.get("ok") and not origen.get("pendiente"):
        # sin problemas de estructura, pero la minimización paró por pasos con el GMAX alto: se empieza, dicho
        nota = comprobar_min.nota_sin_converger(res)
        if nota:
            print(nota + ". The replicas start from it as it is")
    if not res or res.get("ok") or origen.get("pendiente"):
        return True
    for linea in comprobar_min.lineas_informe(res):
        print(linea)
    if args.ignore_min_check:
        print("(--ignore-min-check: going on anyway)")
        return True
    return False


def comprobar_build(en_proyecto, args):
    """Las compuertas del build (flujo.comprobar_build: la protonación sobre el modelo y los estereoisómeros de los
    ligandos; con el build en cola cuando se envió makep min, nadie las había mirado): no se empieza salvo
    --ignore-protonation-check o --ignore-stereo-check (lo apuntan para este build). True si se sigue"""
    if not en_proyecto:
        return True
    r, estado = en_proyecto
    orden = ("makep replicas " + (f"--redo {' '.join(args.redo)}" if args.redo else f"-n {args.n}") + " -q <queue>"
             + (f" --state {estado}" if estado else ""))
    return flujo.comprobar_build(proyecto.carpeta_build(r, estado), estado, orden, args, "makep replicas")


def create_parser(conf=None):
    parser = argparse.ArgumentParser(
        prog="makep replicas", formatter_class=Formato,
        description="Independent replicas of the system (r1, r2...): each one starts from the same minimization "
                    "with its own equilibration in rN/eq (another seed) and its chained production in rN/prod. "
                    "In a project (the folder with 01_build/ and 02_min/), run it there: with states, "
                    "<state>/r1... for each one. Without -n: how each one is doing.",
    )
    parser.add_argument("-n", "--number", *alias("--numero"), type=int, default=None, metavar="N", dest="n",
                        help="Total number of replicas (the missing ones of r1..rN are created, "
                             "existing ones are left alone)")
    parser.add_argument("--queue", "-q", default=COLA_UNICA,
                        help="Queue: " + colas_validas() + " (default: 'queue =' in makep.conf). The dynamics run "
                             "its md_engine of the site profile (pmemd.cuda on a GPU by default)")
    parser.add_argument("--qos", choices=QOS_ELEGIBLES, default=QOS_DEFECTO,
                        help=ayuda_qos("'qos =' in makep.conf, or "))
    parser.add_argument("--blocks", *alias("--bloques"), type=int, default=prod.BLOQUES_DEFAULT,
                        help=f"Production blocks of each replica (default {prod.BLOQUES_DEFAULT})")
    parser.add_argument("--per-job", *alias("--por-job"), type=int, default=None, metavar="N",
                        help=f"Blocks per job (default: the ones that fit in about {prod.HORAS_JOB_PROD} h, as "
                             "makep prod)")
    parser.add_argument("--analysis", *alias("--analisis"), nargs="+", default=None, metavar="JOB",
                        help=f"Pipeline when the production of each replica ends ({' '.join(PIPELINE_JOBS)}). "
                             "fulltraj is added if one of them uses the full trajectory")
    parser.add_argument("--from", *alias("--desde"), dest="desde", default=None, metavar="RST",
                        help="Starting structure (the last minimization). By default: in a project, the one of 02_min. "
                             "Elsewhere, the last minimization before the run there is (following the outputs of "
                             "Amber back) or the one of a folder nearby with the same topology. Then always the one "
                             "in replicas.json")
    parser.add_argument("--top", default=None, metavar="FILE",
                        help="Topology (default: the one that matches the output of the minimization)")
    parser.add_argument("--redo", *alias("--rehacer"), nargs="+", default=None, metavar="rN",
                        help="Repeat the equilibration (with new seeds) and the production of these replicas, if "
                             "they failed before the first block. The previous attempt is kept in rN/failed_<date>/")
    parser.add_argument("--state", nargs="+", default=None,
                        help="In a project with states (system.conf): only these (default: all)")
    parser.add_argument("--restraints", action="store_true",
                        help="Equilibration with distance restraints, as in menu 5: the DISANG file "
                             "restraints_k10.list of this folder (it is copied to each rN/eq)")
    parser.add_argument("--temperature", type=float, default=TEMPERATURA, metavar="K",
                        help=f"Temperature of the equilibration and the production (default {TEMPERATURA:g} K, or "
                             "temperature = in makep.conf)")
    parser.add_argument("--barostat", choices=BAROSTATOS, default="berendsen",
                        help="Barostat of the NPT steps of the equilibration in water: berendsen (default) or "
                             "montecarlo (the exact NPT ensemble). A membrane keeps its semi-isotropic Berendsen")
    flujo.anadir_opciones(parser, "replicas")  # --ignore-protonation-check, --ignore-stereo-check, --ignore-min-check
    parser.add_argument("--dry-run", action="store_true", dest="dry_run",
                        help="Only show where they would start from and what would be submitted, "
                             "without creating or submitting anything")
    if conf:
        destinos = {a.dest for a in parser._actions}
        valores = valores_replicas(conf)
        parser.set_defaults(**{k: v for k, v in valores.items() if k in destinos})
    return parser


def leer_args(argv, estado=None):
    """Las opciones con el makep.conf de la carpeta actual (sim_config: de la raíz del proyecto hasta aquí). En un
    proyecto con estados, cada estado con el suyo: antes se leía una vez en la raíz y N1H/makep.conf no contaba
    (temperature = 315 en HOT/ salía a 300 K al lanzarlo desde la raíz). estado: el --state de antes"""
    args = create_parser(cargar_conf()).parse_args(argv)
    args.blocks_given = any(a.split("=")[0] in ("--blocks", "--bloques") for a in argv)
    args.per_job_given = any(a.split("=")[0] in ("--per-job", "--por-job") for a in argv)
    args.temperature_given = any(a.split("=")[0] == "--temperature" for a in argv)
    args.barostat_given = any(a.split("=")[0] == "--barostat" for a in argv)
    if estado is not None:
        args.state = estado
    return args


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    args = leer_args(argv)

    # Desde una réplica, 01_build o 02_min: en la carpeta de las réplicas (la del proyecto o la de su estado)
    d = proyecto.lugar(".")
    if d["replica"] or d["tipo"] in ("build", "min"):
        base = proyecto.carpeta_de_replicas(d)
        if d["estado"] and not os.path.isdir(base) and not d["replica"]:  # el estado aún no tiene réplicas
            base, args.state = d["raiz"], args.state or [d["estado"]]
        print(f"(makep replicas in {os.path.relpath(base)}/)")
        os.chdir(base)
        args = leer_args(argv, args.state)
    r = proyecto.raiz()
    if r is None:
        if args.state:
            print("--state is for a project (a folder with 01_build/)")
            return 1
        return replicas_aqui(args, None)
    todos = proyecto.estados(r)
    aqui = os.path.realpath(".")
    if aqui != r:  # dentro del proyecto: la carpeta de un estado (N1H/) o nada
        estado = proyecto.estado_de(aqui, r)
        if estado and aqui == os.path.realpath(proyecto.carpeta_replicas(r, estado)):
            return replicas_aqui(args, (r, estado))
        print(f"Run makep replicas from the project folder ({os.path.relpath(r)})"
              + (f" or from a state folder ({', '.join(todos)})" if todos else ""))
        return 1
    if not todos:
        if args.state:
            print("This project has no states in system.conf: --state is not needed")
            return 1
        return replicas_aqui(args, (r, None))
    elegidos = args.state or todos
    malos = [e for e in elegidos if e not in todos]
    if malos:
        print(f"There is no [state {' '.join(malos)}] in system.conf (there are: {', '.join(todos)})")
        return 1
    rc = 0
    for estado in elegidos:  # un estado: sus réplicas en <estado>/r1, <estado>/r2...
        carpeta = proyecto.carpeta_replicas(r, estado)
        print(f"===== {estado} =====")
        if not os.path.isdir(carpeta):
            if args.n is None and not args.redo:
                print("No replicas yet\n")
                continue
            if not args.dry_run:
                try:  # exist_ok: otro makep replicas la puede hacer a la vez (el cerrojo va dentro de ella)
                    os.makedirs(carpeta, exist_ok=True)
                except OSError as e:
                    print(f"Cannot make the folder {os.path.relpath(carpeta)}: {e.strerror or e}. Nothing was "
                          "submitted for this state\n")
                    rc = 1
                    continue
        previa = os.getcwd()
        try:
            if os.path.isdir(carpeta):
                os.chdir(carpeta)
            # las opciones con el makep.conf del estado (y sin lo que cambió replicas_aqui en el estado de antes)
            rc |= replicas_aqui(leer_args(argv, args.state), (r, estado))
        finally:
            os.chdir(previa)
        print()
    return rc


def replicas_aqui(args, en_proyecto):
    """makep replicas en esta carpeta (la de r1, r2...). en_proyecto: (raíz, estado) o None. Si va a enviar, con el
    cerrojo de esta carpeta (con estados, uno por estado): dos makep replicas a la vez no crean la misma rN ni se pisan
    replicas.json. El de cada rN/prod lo pone el makep prod de esa réplica (proyecto.cerrojo). Sin -n ni --redo solo
    enseña cómo van, y el cerrojo lo pone apuntar_origen si hay algo que apuntar"""
    if args.dry_run or args.n is None and not args.redo:
        return ver_o_crear(args, en_proyecto)
    return proyecto.con_cerrojo(".", lambda: ver_o_crear(args, en_proyecto))


def ver_o_crear(args, en_proyecto):
    """Lo de replicas_aqui: cómo van, qué haría (--dry-run), crear las que faltan o rehacer (--redo)"""
    registro = leer_registro()
    if args.n is None and not args.redo:
        mostrar_estado(registro, seco=args.dry_run)
        return 0
    if args.redo and args.n is not None:
        print("--redo goes alone (without -n): first redo the failed ones, then create the missing ones")
        return 1

    propios = amber_md.trozos()
    if propios:
        print(f"This folder has a run ({len(propios)} chunks: {propios[0]}...). Replicas go in "
              "subfolders r1, r2... (rN/eq and rN/prod): to make this one r1, move it when it is not running:")
        print("  mkdir -p r1/prod && find . -maxdepth 1 -mindepth 1 ! -name r1 -exec mv {} r1/prod/ \\;")
        print("and run makep replicas here again (r1 is used to find its minimization).")
        return 1
    if (args.n or 1) < 1 or args.blocks < 1 or args.per_job is not None and args.per_job < 1:
        print("-n, --blocks and --per-job must be >= 1")
        return 1
    if args.analysis and args.analysis != ["-"]:
        try:
            args.analysis = prod.jobs_analisis(args.analysis)
        except ValueError as e:
            print(e)
            return 1
    queue_config = None
    if args.queue or not args.dry_run:
        pedido = f"--redo {' '.join(args.redo)}" if args.redo else f"-n {args.n}"
        queue_config, error = cola_pedida(args.queue, f"replicas {pedido}")
        if error:
            print(error)
            return 1

    # Un replicas.json sin ninguna de sus réplicas (borradas para empezar de nuevo, o copiado con el proyecto sin
    # ellas): su partida (la minimización de antes, con su sha256) y sus opciones no son de nada que esté aquí
    if registro and not args.redo and not carpetas_replica():
        antes = ", ".join(registro.get("replicas") or []) or "none"
        apartado = "replicas_before_" + datetime.datetime.now().strftime("%Y%m%d_%H%M%S") + ".json"
        print(f"{FICHERO} is from replicas that are not here any more ({antes}): "
              + ("it would be kept as " if args.dry_run else "kept as ") + f"{apartado}, and the new ones start "
              "from the minimization there is now")
        if not args.dry_run:
            os.replace(FICHERO, apartado)
        registro = {}
    derivado_aqui = bool(en_proyecto) and not en_proyecto[1] and flujo.tipo(
        proyecto.carpeta_build(en_proyecto[0])) == "derived"
    if derivado_aqui and (args.desde or args.top):
        print("--from and --top are not for a derived project: its replicas start from the frames of its parent")
        return 1
    try:
        if registro.get("origen"):
            if args.desde or args.top:
                o = registro["origen"]
                for pedido, clave in ((args.desde, "rst"), (args.top, "top")):
                    if pedido and (not os.path.isfile(pedido) or sha(pedido) != o[f"sha256_{clave}"]):
                        raise SinOrigen(f"the replicas here start from {o[clave]} ({FICHERO}) and you asked for "
                                        f"{pedido}: they all must start from the same structure (for another "
                                        "starting structure, use another folder)")
            origen = origen_registrado(registro, escribir=not args.dry_run)
            if derivado_aqui:  # (las coordenadas de partida de cada réplica, las del build de ahora)
                origen = dict(origen_derivado(en_proyecto[0]), como=origen["como"])
        elif derivado_aqui:
            origen = origen_derivado(en_proyecto[0])
        elif en_proyecto and not args.desde:
            origen = origen_proyecto(*en_proyecto)
            if args.top:
                origen["top"] = top_pedido(args.top, origen)
        else:
            origen = buscar_origen(args.desde, args.top)
    except SinOrigen as e:
        print(f"Cannot tell where to start the replicas from: {e}")
        return 1

    existentes = carpetas_replica()
    print(f"Start:   {origen['rst']}  ({origen['como']})")
    print(f"Top:     {origen['top']}" + (f"  {origen['nota_top']}" if origen["nota_top"] else ""))
    if not comprobar_minimizacion(origen, args) or not comprobar_build(en_proyecto, args):
        return 1
    if args.redo:
        if args.dry_run:
            print(f"To redo: {', '.join(args.redo)} (eq with new seeds + production). The previous attempt goes to "
                  "rN/failed_<date>/\n(--dry-run: nothing is moved or submitted)")
            return 0
        qos_name = nombre_qos(queue_config, args.qos)
        if not registro.get("origen"):
            registro["origen"] = origen_para_registro(origen)
        registro.setdefault("replicas", {})
        print()
        return rehacer_todas(args.redo, origen, args, queue_config, qos_name, registro)
    nuevas = [f"r{i}" for i in range(1, args.n + 1) if f"r{i}" not in existentes]
    if origen.get("derivado"):  # las réplicas de un derivado son las del padre que se derivaron
        suyas = list(origen["derivado"])
        if args.n > len(suyas):
            print(f"This project was derived with {len(suyas)} replica{'s' if len(suyas) > 1 else ''} of its parent "
                  f"({', '.join(suyas)}): -n {len(suyas)} at most. For more, derive again with --replicas (each one "
                  "starts from the same replica of the parent)")
            return 1
        nuevas = [x for x in suyas[:args.n] if x not in existentes]
        # la temperatura y los bloques de la producción del padre, salvo que se den
        del_padre = (origen.get("datos_derivado") or {}).get("padre") or {}
        if not args.temperature_given and not registro.get("replicas") and del_padre.get("temperatura") \
                and "temperature" not in valores_replicas(cargar_conf()):
            args.temperature = float(del_padre["temperatura"])
        if not args.blocks_given and not registro.get("replicas") and del_padre.get("bloques"):
            args.blocks = int(del_padre["bloques"])
    if existentes:
        print(f"Already there: {', '.join(existentes)}")
    if not nuevas:
        print(f"The {args.n} replicas already exist: nothing to create (makep replicas to see how they are doing)")
        return 0
    como_las_que_hay(args, registro)
    # el cut de las que ya hay (crear_replica lo toma igual): las de antes del corte a 8 Å en agua siguen a 10
    corte = corte_otras(".")
    aviso_corte = texto_corte_otras(corte, tiene_membrana(origen["top"]), origen.get("derivado"))
    if aviso_corte:
        print(aviso_corte)
    propia = None if origen.get("derivado") else eq_propia()
    print(f"To create: {', '.join(nuevas)}. Equilibration "
          + ("of a derived project (localized minimization around the new ligand and a restrained relaxation with "
             "new velocities, [derive] of system.conf, then the production with the settings of the parent)"
             if origen.get("derivado") else
             f"with {', '.join(p + '.in' for p, _ in propia)} from this folder" if propia else
             "for a membrane (6 steps releasing restraints, as CHARMM-GUI, + 5 ns NPT)" if tiene_membrana(origen["top"])
             else "standard (1 ns heating with the solute restrained, 1 ns NPT releasing it, then 5 ns NPT)")
          + f" at {args.temperature:g} K with a different seed each, and {args.blocks} production blocks"
          + (f", then {' '.join(args.analysis)}" if args.analysis and args.analysis != ["-"] else ""))
    if args.dry_run:
        print("(--dry-run: nothing is created or submitted)")
        return 0

    qos_name = nombre_qos(queue_config, args.qos)
    if not registro.get("origen"):
        registro["origen"] = origen_para_registro(origen)
    registro.setdefault("replicas", {})
    usadas = {v.get(k) for v in registro["replicas"].values() for k in ("ig_heat", "ig_press")}
    print()
    fallos, sin_prod = 0, []
    for nombre in nuevas:
        datos = crear_replica(nombre, origen, args, queue_config, qos_name, semilla(usadas), semilla(usadas), propia)
        if datos is None:
            fallos += 1
            if not os.path.isdir(nombre):
                break
            continue
        registro["replicas"][nombre] = datos
        guardar_registro(registro)  # tras cada una: si algo falla a medias, lo enviado queda apuntado
        fallos += 0 if datos["ok"] else 1
        sin_prod += [nombre] if not datos["ok"] and not datos["prod_jobs"] else []
    guardar_registro(registro)
    print(f"Recorded in {FICHERO}. Progress: makep replicas"
          + (f". \033[31mWithout production: {', '.join(sin_prod)}\033[0m (how to submit it is above)" if sin_prod
             else ""))
    return 1 if fallos else 0


if __name__ == "__main__":
    sys.exit(main())
