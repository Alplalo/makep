# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
El mapa conformacional común (makep landscape): lo que no necesita numpy, porque lo usan el job (landscape_job.py,
con paisaje.py) y el portal antes de enviar (Python 3.7, biblioteca estándar). La trayectoria completa y el top de
cada carpeta, los CA de sus residuos de proteína con su clave, los residuos comunes a todas y la parte de cada
réplica que se analiza (su parte equilibrada).
"""

import json
import os
import re

from utils import (trayectorias_completas, tops_recortados, netcdf_num_atoms, top_num_atoms, ficheros,
                   es_top_stripeado, EXT_TOP, netcdf_num_frames, numeracion_proyecto, clave_pdb, leer_meta,
                   propuesta_equilibracion, resolver_tramo, validar_tramo, fecha_completa, texto_ns, NOMBRE_SERIE_EQ)
import ca_pdb

PREFIJO = "landscape"
RE_NOMBRE = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]{0,39}")
RESUMEN = "summary.json"


def carpeta_resultados(nombre=None):
    """landscape_results, o landscape_<nombre>_results con --name (varios mapas en la misma carpeta)"""
    return f"{PREFIJO}_{nombre}_results" if nombre else f"{PREFIJO}_results"


def carpeta_plots(nombre=None):
    return f"plots_{PREFIJO}_{nombre}" if nombre else f"plots_{PREFIJO}"


def nombre_de(carpeta):
    """El --name de una carpeta de resultados (None si es la de por defecto)"""
    m = re.fullmatch(PREFIJO + r"_(.+)_results", os.path.basename(os.path.normpath(carpeta)))
    return m.group(1) if m else None


def resultados_en(carpeta="."):
    """Las carpetas de resultados de makep landscape que hay en una carpeta (con su summary.json), ordenadas"""
    try:
        nombres = sorted(os.listdir(carpeta))
    except OSError:
        return []
    return [os.path.join(carpeta, n) for n in nombres
            if (n == carpeta_resultados() or nombre_de(n)) and os.path.isfile(os.path.join(carpeta, n, RESUMEN))]


def cargar(carpeta):
    """El summary.json de una carpeta de resultados, o None"""
    try:
        with open(os.path.join(carpeta, RESUMEN)) as f:
            datos = json.load(f)
    except (OSError, ValueError):
        return None
    return datos if isinstance(datos, dict) and datos.get("clusters") else None


def mapas_con(carpetas, niveles=4):
    """Los mapas hechos con exactamente esas carpetas (las rutas de sus resultados) y los que las incluyen entre
    otras: (mismos, mayores). Se buscan donde makep landscape los deja: la carpeta actual y las de por encima de
    cada carpeta (hasta `niveles`: la del estado, la del proyecto, la que tiene varios proyectos)"""
    reales = {os.path.realpath(c) for c in carpetas}
    sitios = [os.path.realpath(".")]
    for c in carpetas:
        actual = os.path.realpath(c)
        for _ in range(niveles):
            actual = os.path.dirname(actual)
            sitios.append(actual)
    mismos, mayores = [], []
    for sitio in dict.fromkeys(sitios):
        for ruta in resultados_en(sitio):
            datos = cargar(ruta)
            if not datos:
                continue
            suyas = {os.path.realpath(r["carpeta"]) for r in datos["replicas"]}
            if suyas == reales:
                mismos.append(ruta)
            elif reales < suyas:
                mayores.append(ruta)
    return mismos, mayores


# ---------------------------------------------------------------------------------------------------------------
# La trayectoria, el top y los CA de una carpeta

def uniprot_cadenas(carpeta):
    """{cadena del PDB: (acceso de UniProt, desfase)} del proyecto de esa carpeta (00_source/source.json del review,
    hasta 5 carpetas por encima): desfase = número de UniProt - número del PDB. Solo las cadenas con un acceso y un
    desfase único. {} sin proyecto o sin review"""
    actual = os.path.realpath(carpeta)
    for _ in range(6):
        ruta = os.path.join(actual, "00_source", "source.json")
        if os.path.isfile(ruta):
            try:
                with open(ruta) as f:
                    cadenas = (json.load(f).get("analisis") or {}).get("cadenas") or {}
            except (OSError, ValueError, AttributeError):
                return {}
            res = {}
            for letra, c in cadenas.items():
                accesos = [r.get("acceso") for r in c.get("referencias") or []
                           if r.get("base") == "UNP" and r.get("acceso")]
                if len(accesos) == 1 and isinstance(c.get("desfase"), int) and not c.get("otra_numeracion"):
                    res[letra] = (accesos[0], c["desfase"])
            return res
        actual = os.path.dirname(actual)
    return {}


def datos_carpeta(carpeta, proteina_de):
    """Lo que hace falta de una carpeta con una dinámica: {"carpeta" (ruta real), "trayectoria", "frames", "top",
    "ca": [{"clave" (del PDB, 'A:37', o None), "res" (el del top), "nombre", "atomo" (índice desde 0)}], "numeracion"
    (True si todos los CA tienen su clave del PDB), "uniprot" (uniprot_cadenas), "fecha_completa"}.
    ValueError con el motivo y qué hacer si falta la trayectoria completa, su top o los CA.
    proteina_de(nombres de residuo, top) -> los residuos de proteína (como ca_pdb.nodos_top)"""
    real = os.path.realpath(carpeta)
    if not os.path.isdir(real):
        raise ValueError("it is not a folder")
    completas = trayectorias_completas(real)
    if not completas:
        raise ValueError("there is no full trajectory (*mdfull.nc). Make it with makep submit-fulltraj -q <queue> "
                         "in that folder (or makep pipeline -q <queue> --jobs fulltraj from the project folder)")
    trayectoria = os.path.join(real, completas[0])
    frames = netcdf_num_frames(trayectoria)
    if not frames:
        raise ValueError(f"{completas[0]} has no frames (or it is not a NetCDF trajectory)")
    top = top_de_trayectoria(real, trayectoria)
    if not top:
        raise ValueError(f"no topology with the atoms of {completas[0]} (the one that makep submit-fulltraj leaves, "
                         "FTraj.<top>)")
    d = ca_pdb.nodos_top(top, proteina_de)
    numeracion = numeracion_proyecto(real)
    ca = [{"clave": clave_pdb(r, d["residuos"][r - 1], numeracion), "res": r, "nombre": d["residuos"][r - 1],
           "atomo": i} for r, i in d["nodos"]]
    if not ca:
        raise ValueError(f"{os.path.basename(top)} has no protein residue with a CA atom")
    return {"carpeta": real, "trayectoria": trayectoria, "frames": frames, "top": top, "ca": ca,
            "numeracion": all(x["clave"] for x in ca), "uniprot": uniprot_cadenas(real),
            "fecha_completa": fecha_completa(trayectoria)}


def top_de_trayectoria(carpeta, trayectoria):
    """El top de la trayectoria completa de una carpeta, con su ruta: el primero de los recortados (FTraj., NoWat.,
    RMSDMask.) o el original con sus mismos átomos, la regla de utils.top_trayectoria_completa (allí, con los
    nombres de la carpeta actual). Sin poder leer los átomos de la trayectoria, el primero de los recortados. None
    si ninguno"""
    por_nombre = {os.path.basename(t): t for t in ficheros(EXT_TOP, carpeta)}
    recortados = [por_nombre[t] for t in tops_recortados(list(por_nombre))]
    originales = [t for n, t in por_nombre.items() if not es_top_stripeado(n)]
    n = netcdf_num_atoms(trayectoria)
    if n is None:
        return recortados[0] if recortados else None
    return next((t for t in recortados + originales[:1] if top_num_atoms(t) == n), None)


# ---------------------------------------------------------------------------------------------------------------
# Los residuos comunes

def claves_emparejar(datos):
    """Con qué se emparejan los residuos de varias carpetas (datos_carpeta) y la clave de cada CA en cada una:
    - "uniprot": son de varios proyectos y en todos cada cadena de la proteína tiene su acceso de UniProt y su
      desfase (source.json del review): (acceso, copia, número de UniProt). Dos proyectos con otra numeración del
      PDB o con otras letras de cadena se emparejan bien (la Arg752 de uno con la Arg753 del otro);
    - "pdb": todos tienen el numbering.txt de su build: la cadena y el número del PDB ('A:37');
    - "top": alguna no lo tiene (no es de un proyecto de makep): el número del residuo en la topología.
    Un residuo mutado tiene la misma clave en los dos estados: cuenta.
    -> (modo, [[clave de cada CA] de cada carpeta])"""
    if not all(d["numeracion"] for d in datos):
        return "top", [[("", x["res"]) for x in d["ca"]] for d in datos]
    proyectos = {json.dumps(d["uniprot"], sort_keys=True) + "|" + _raiz_source(d["carpeta"]) for d in datos}
    if len(proyectos) > 1:
        todas = []
        for d in datos:
            copias, claves = {}, []
            for x in d["ca"]:
                cadena, numero = x["clave"].split(":", 1)
                if cadena not in d["uniprot"] or not numero.lstrip("-").isdigit():
                    claves = None
                    break
                acceso, desfase = d["uniprot"][cadena]
                orden = copias.setdefault(acceso, [])
                if cadena not in orden:
                    orden.append(cadena)
                claves.append((acceso, orden.index(cadena) + 1, int(numero) + desfase))
            if claves is None:
                break
            todas.append(claves)
        else:
            return "uniprot", todas
    return "pdb", [[x["clave"] for x in d["ca"]] for d in datos]


def _raiz_source(carpeta):
    actual = os.path.realpath(carpeta)
    for _ in range(6):
        if os.path.isfile(os.path.join(actual, "00_source", "source.json")):
            return actual
        actual = os.path.dirname(actual)
    return ""


def texto_clave(modo, clave):
    """La clave de un residuo común como texto: 'A:37', 'P01116:37' (la segunda copia, 'P01116#2:37') o '37'"""
    if modo == "uniprot":
        return f"{clave[0]}{'#' + str(clave[1]) if clave[1] > 1 else ''}:{clave[2]}"
    return clave if modo == "pdb" else str(clave[1])


def comunes(datos):
    """Los CA comunes a todas las carpetas, en el orden de la primera: {"modo", "claves": [clave], "indices":
    [[posición en d["ca"] de cada clave] de cada carpeta], "mutados": [(texto de la clave, {nombres})] (la misma
    clave con otro aminoácido en alguna: una mutación), "fuera": [n de cada carpeta que no son comunes]}"""
    modo, claves = claves_emparejar(datos)
    posicion = [{} for _ in datos]
    for k, lista in enumerate(claves):
        for i, c in enumerate(lista):
            posicion[k].setdefault(c, i)   # una clave repetida (no debería): la primera
    en_todas = [c for c in claves[0] if all(c in p for p in posicion[1:])]
    en_todas = list(dict.fromkeys(en_todas))
    indices = [[p[c] for c in en_todas] for p in posicion]
    mutados = []
    for j, c in enumerate(en_todas):
        nombres = {ca_pdb.nombre_base(d["ca"][indices[k][j]]["nombre"]) for k, d in enumerate(datos)}
        if len(nombres) > 1:
            mutados.append((texto_clave(modo, c), sorted(nombres)))
    return {"modo": modo, "claves": en_todas, "indices": indices, "mutados": mutados,
            "fuera": [len(d["ca"]) - len(en_todas) for d in datos]}


def cadenas_comunes(modo, claves):
    """Las posiciones (en claves) de los CA de cada cadena, en orden: para las colas. Con "top", una sola"""
    grupos = {}
    for i, c in enumerate(claves):
        cadena = c.split(":", 1)[0] if modo == "pdb" else (c[:2] if modo == "uniprot" else "")
        grupos.setdefault(cadena, []).append(i)
    return list(grupos.values())


# ---------------------------------------------------------------------------------------------------------------
# La parte de cada réplica que se analiza

def equilibracion_rmsd(carpeta):
    """La parte equilibrada que estimó el job rmsd en esa carpeta (rmsd_meta.json, utils.equilibracion_series), o
    None si no la hay (sin rmsd, o uno de antes)"""
    eq = ((leer_meta(os.path.join(carpeta, "rmsd_meta.json")) or {}).get("opciones") or {}).get("equilibracion")
    return eq if eq and eq.get("series") else None


def tramo_replica(carpeta, frames, ns_por_frame, pedido=None):
    """Los frames de una réplica que entran: {"inicio", "fin" (desde 1, los dos dentro), "origen", "texto"} y, si no se
    equilibra en la primera mitad, "serie" (la que tarda: eq["de"], una clave de utils.NOMBRE_SERIE_EQ).
    - pedido (--range): ese tramo en todas ("origen": "range"). ValueError si no vale;
    - sin él, la parte equilibrada del job rmsd (Chodera 2016), desde el frame que propone
      utils.propuesta_equilibracion ("rmsd");
    - si el rmsd dice que no se equilibra en la primera mitad (no hay propuesta), la segunda mitad, y se dice
      ("half"): la réplica no se deja fuera, porque que no haya convergido es parte de la respuesta;
    - sin la estimación del rmsd, ValueError con qué hacer (no se analiza sin saber qué parte está equilibrada)"""
    if pedido:
        inicio, fin = resolver_tramo(validar_tramo(pedido), frames, ns_por_frame)
        return {"inicio": inicio, "fin": fin, "origen": "range", "texto": f"--range {pedido}"}
    eq = equilibracion_rmsd(carpeta)
    if not eq:
        raise ValueError("no estimate of the equilibrated part (makep submit-rmsd -q <queue> makes it, or makep "
                         "pipeline -q <queue> --jobs rmsd from the project folder). Or give the part by hand: "
                         "--range 50% (the second half), --range 20ns-, --range all")
    # una estimación de una completa con otros frames (un rmsd hecho a 100 ns con la dinámica ya en 500): se usa,
    # dicho (entraba sin aviso)
    hechos = (leer_meta(os.path.join(carpeta, "rmsd_meta.json")) or {}).get("frames_trayectoria")
    vieja = (f", estimated on the {hechos} frames of its full trajectory then and there are {frames} now: makep "
             "submit-rmsd again" if hechos and hechos != frames else "")
    p = propuesta_equilibracion(eq)
    if p and p["frame"] <= frames:
        cuando = f"{texto_ns(round(eq['ns'], 1))} ns" if eq.get("ns") is not None else f"frame {eq['frame']}"
        return {"inicio": max(1, int(p["frame"])), "fin": frames, "origen": "rmsd",
                "texto": f"equilibrated from {cuando} (makep submit-rmsd{vieja})"}
    serie = eq.get("de")
    # la serie, no solo el job: con la proteína quieta desde el principio, la que tarda es la energía o la densidad
    cual = f", where {NOMBRE_SERIE_EQ.get(serie, serie)} does not settle" if serie else ""
    return {"inicio": frames // 2 + 1, "fin": frames, "origen": "half", "serie": serie,
            "texto": f"not equilibrated in the first half of the run{cual} (makep submit-rmsd{vieja}): its second "
                     "half is used"}


def paso_frames(inicio, fin, maximo):
    """Uno de cada cuántos frames para que no entren más de maximo (0 o None: todos)"""
    n = fin - inicio + 1
    return 1 if not maximo or n <= maximo else -(-n // maximo)


# ---------------------------------------------------------------------------------------------------------------
# El intervalo de una población: el de la t de Student no sabe que va de 0 a 100 % (66,7 ± 143,4 con tres réplicas a
# 100, 0 y 100 %). El número se da como sale, con su marca, y en la figura ese extremo es una flecha

NOTA_RANGO = ("Out of range: the interval passes the bounds of a population (0 and 100 %) or of a difference (-100 and "
              "100 points), which Student's t does not know")


def fuera_de_rango(valor, ic, minimo=0.0):
    """(por abajo, por arriba): si valor - ic pasa de minimo y si valor + ic pasa de 1 (en fracciones; minimo -1 en una
    diferencia). Acabar justo en el límite no es pasarlo. (False, False) sin intervalo"""
    if ic is None:
        return False, False
    return valor - ic < minimo - 1e-9, valor + ic > 1 + 1e-9


def marca_rango(valor, ic, minimo=0.0, forma=" ({})"):
    """' (out of range)' detrás de un intervalo que pasa de sus límites (fuera_de_rango), '' si cabe"""
    return forma.format("out of range") if any(fuera_de_rango(valor, ic, minimo)) else ""
