# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later
"""sitios_metal_comun.py: lo de los sitios metálicos en la dinámica que comparten el job (metals.py) y su
informe en el portal (sitios_metal.py): los enlaces de un sitio de MCPB.py frente a su r0 (sesgo y deriva por
bloques), los dadores de un sitio no enlazado que se apartan de lo típico, los otros iones y el 12-6-4 del build.

Python 3.7 y la biblioteca estándar: lo importa el portal. Estaba en utils.py (lo de un solo job va a su <job>_comun.py,
no a utils)
"""
import os

from utils import _seccion_top, carpeta_build, deriva, leer_review, leer_sistema, review_build


# Los enlaces de un sitio de MCPB.py frente a su r0 (el valor de equilibrio del campo de fuerzas, el de la estructura
# con mcpb_opt = hydrogens): un muelle armónico solo en 3D queda de media un poco por encima de r0 (2 kT / (2k r0),
# unos 0,003 Å con k = 80 kcal/mol/A2), así que una media por debajo es una fuerza que el muelle no tiene. En el
# [4Fe-4S] de 3CB8 con los 1-4 de dentro del sitio, Fe-S -0,07, Fe-N -0,16 y Fe-O -0,27 Å (sin ellos, +0,005,
# -0,05 y +0,03); en el [2Fe-2S] de 1CZP, -0,040 y sin ellos -0,018 (rondas 6 y 7 del cluster). Una nota a partir de
# SESGO_R0 de media
SESGO_R0 = 0.03

# Un enlace de un sitio de MCPB.py se da por bueno si no deriva (decidido tras la ronda 9 del cluster): un
# desplazamiento fijo frente a r0 es cómo queda el modelo con el resto del sitio tirando (los dos enlaces del Fe único
# con la SAM de 3CB8, -0,05/-0,07 y +0,04/+0,08 Å, los mismos en los cuatro bloques de 50 ns de 200 ns y ya en los 5 ns
# de la ronda 7). Lo que no se acepta es que el núcleo se deforme o que un enlace cambie a lo largo de la dinámica: las
# medias de BLOQUES_DERIVA trozos seguidos separadas DERIVA_ENLACE o más. En los sitios estables de la ronda 9 la
# mayor separación fue de 0,027 Å (FE3-S2, un bloque), y entre réplicas, hasta 0,03
BLOQUES_DERIVA = 4

DERIVA_ENLACE = 0.05

MIN_POR_BLOQUE = 10  # frames de cada trozo: con menos, no se mira


def medias_bloques(valores, n=BLOQUES_DERIVA):
    """Las medias de n trozos seguidos de una serie (los frames de la dinámica), redondeadas a 0,0001 Å, o None si no
    llega a MIN_POR_BLOQUE frames por trozo"""
    total = len(valores)
    if total < n * MIN_POR_BLOQUE:
        return None
    cortes = [k * total // n for k in range(n + 1)]
    return [round(float(sum(valores[cortes[k]:cortes[k + 1]])) / (cortes[k + 1] - cortes[k]), 4) + 0.0
            for k in range(n)]


def enlaces_que_derivan(sitio):
    """Los enlaces de un sitio de metals_results/summary.json (sus filas "bond" y los del núcleo) cuyas medias por
    trozos se separan DERIVA_ENLACE o más: [(nombre, bloques, r0)]"""
    res = []
    for x in sitio.get("distancias") or []:
        if x.get("tipo") == "bond" and (deriva(x.get("bloques")) or 0) >= DERIVA_ENLACE:
            res.append((f"{x['metal']}-{x['dador']}", x["bloques"], x.get("r0")))
    for n in sitio.get("nucleo") or []:
        for y in n.get("enlaces") or []:
            if (deriva(y.get("bloques")) or 0) >= DERIVA_ENLACE:
                res.append((y["atomos"], y["bloques"], y.get("r0")))
    return res


def texto_deriva(sitio):
    """La nota de un sitio con enlaces que derivan a lo largo de la dinámica ("" si ninguno)"""
    malos = enlaces_que_derivan(sitio)
    if not malos:
        return ""
    n = len(malos)
    return (f"in {sitio['sitio']}, {n} bond{'s' if n != 1 else ''} of the metals change{'s' if n == 1 else ''} along "
            f"the run (the mean of each quarter, Å): " + ", ".join(
                f"{nombre} " + " → ".join(f"{b:.2f}" for b in bloques) + (f" (r0 {r0:.2f})" if r0 else "")
                for nombre, bloques, r0 in malos[:4]) + (" ..." if len(malos) > 4 else "")
            + f". A constant offset from r0 is how the model sits, but this one moves by {DERIVA_ENLACE:g} Å or "
            "more: check that the site holds (a ligand leaving, the cluster opening), and run longer to see where it "
            "goes")


def parametros_enlaces(archivo_top):
    """{(a, b): (r0 en Å, k en kcal/mol/Å²)} de cada enlace del top (a < b, índices desde 0): BONDS_INC_HYDROGEN y
    BONDS_WITHOUT_HYDROGEN, con el tipo de cada uno en BOND_EQUIL_VALUE y BOND_FORCE_CONSTANT"""
    r0 = [float(x) for x in _seccion_top(archivo_top, "BOND_EQUIL_VALUE", 16)]
    k = [float(x) for x in _seccion_top(archivo_top, "BOND_FORCE_CONSTANT", 16)]
    res = {}
    for flag in ("BONDS_INC_HYDROGEN", "BONDS_WITHOUT_HYDROGEN"):
        v = [int(x) for x in _seccion_top(archivo_top, flag, 8)]
        for a, b, t in zip(v[0::3], v[1::3], v[2::3]):
            if 0 < t <= min(len(r0), len(k)):
                par = (min(a, b) // 3, max(a, b) // 3)
                res[par] = (r0[t - 1], k[t - 1])
    return res


def sesgo_enlaces(sesgos):
    """Resumen de (media en la dinámica - r0) de los enlaces de un sitio: {"media", "min", "max", "n"} (Å) o None"""
    sesgos = [s for s in sesgos if s is not None]
    if not sesgos:
        return None
    return {"media": round(sum(sesgos) / len(sesgos), 4) + 0.0, "min": round(min(sesgos), 4) + 0.0,
            "max": round(max(sesgos), 4) + 0.0, "n": len(sesgos)}


def texto_sesgo(sitio, sesgo, metales, catorce=None):
    """La nota de un sitio cuyos enlaces quedan de media a SESGO_R0 o más de su r0 ("" si no). metales = cuántos
    tiene el sitio y catorce, lo que hizo el build con sus 1-4 ({"modo", "pares"} de system.json, None en uno de antes
    de mcpb_14): con más de un metal y los 1-4 dentro, la causa probable y cómo quitarlos"""
    if not sesgo or abs(sesgo["media"]) < SESGO_R0:
        return ""
    corto = sesgo["media"] < 0
    n = sesgo["n"]
    texto = (f"the {n} bond{'s' if n != 1 else ''} of the metals of {sitio} {'are' if n != 1 else 'is'} on average "
             f"{abs(sesgo['media']):.3f} Å {'shorter' if corto else 'longer'} than {'their' if n != 1 else 'its'} r0 "
             f"(the equilibrium value of the force field" + (f", {sesgo['min']:+.3f} to {sesgo['max']:+.3f} Å"
                                                             if n != 1 else "")
             + f"): something else {'pulls' if corto else 'pushes'} on "
             + f"{'them' if n != 1 else 'it'}, which a harmonic bond alone does not do")
    modo = (catorce or {}).get("modo")
    if corto and metales > 1 and modo != "exclude" and (catorce or {}).get("pares", 1):
        texto += (". With more than one metal, the 1-4 interactions inside the site (each metal with the atoms "
                  "bonded to the other metals) pull them in" + (", and the build kept them" if modo == "keep" else
                                                                ", if the build kept them")
                  + ": mcpb_14 = exclude in [general] of system.conf leaves them out (makep system build --overwrite)")
    return texto


# Un metal no enlazado (12-6) no tiene r0: lo que se mira es la media de cada dador frente a la típica (DISTANCIA_METAL)
# y frente a la partida. TOLERANCIA_METAL (0,3 Å) no lo ve: el Mg A:203 de 4DST con el O2B y el O1G del GCP queda a
# 1,89 y 1,85 Å (2,07 la típica, 2,17 y 2,19 en el cristal) y sale "in range" (ronda 9 del cluster). Una nota a más de
# DESVIO_NONBONDED de las dos (frente a la partida también: un carboxilato bidentado está lejos de la típica ya en el
# cristal). Un dador cargado (carga parcial <= CARGA_DADOR_CARGADO: un carboxilato -0,80, un fosfato, un tiolato; una
# Ser -0,65, una His -0,57, un O de la cadena principal -0,57) es lo que el 12-6 no polariza (el 12-6-4 de Li y Merz)
DESVIO_NONBONDED = 0.15

CARGA_DADOR_CARGADO = -0.75


def desvios_nonbonded(sitio):
    """Los dadores de un sitio no enlazado (una entrada de "sitios" de metals_results/summary.json) cuya media en la
    dinámica se aparta más de DESVIO_NONBONDED de la típica y de la partida (si la hay): [filas de "distancias"]"""
    if sitio.get("modelo") != "nonbonded":
        return []
    filas = []
    for x in sitio.get("distancias") or []:
        media = (x.get("dinamica") or {}).get("media")
        if x.get("tipo") != "coordination" or media is None or not x.get("tipica"):
            continue
        if abs(media - x["tipica"]) > DESVIO_NONBONDED and (
                x.get("partida") is None or abs(media - x["partida"]) > DESVIO_NONBONDED):
            filas.append(x)
    return filas


def metales_otro_ion(carpeta="."):
    """Las claves del PDB de los metales que el review del build da como probablemente otro ion (review.json
    metales[].otro_ion: todas sus distancias largas, el MG A:208 de 4DST), o set()"""
    ruta = review_build(carpeta)
    if not ruta:
        return set()
    try:
        return {m["clave"] for m in (leer_review(os.path.dirname(ruta)) or {}).get("metales") or []
                if m.get("otro_ion")}
    except (KeyError, TypeError, AttributeError):
        return set()


def texto_desvio_nonbonded(sitio):
    """La nota de un sitio no enlazado con dadores lejos de su distancia típica y de la partida ("" si no): cuáles y,
    si alguno está cargado, el 12-6-4 ([metals] X = nonbonded 1264; si ya lo tiene, sitio "lj1264", el enlazado); si
    no, el modelo enlazado. Si el review lo dio como otro ion (sitio
    "otro_ion"), eso: un modelo enlazado fijaría las distancias de la asignación dudosa (auditoría del 05/11/2026)"""
    filas = desvios_nonbonded(sitio)
    if not filas:
        return ""
    n = len(filas)
    texto = (f"in the nonbonded model of {sitio['sitio']}, {n} donor{'s' if n != 1 else ''} "
             f"{'stay' if n != 1 else 'stays'} on average more than {DESVIO_NONBONDED:g} Å from the typical distance "
             "and from the start: " + ", ".join(
                 f"{x['metal']}-{x['dador']} {x['dinamica']['media']:.2f} Å (typical {x['tipica']:.2f}"
                 + (f", start {x['partida']:.2f}" if x.get("partida") is not None else "") + ")" for x in filas[:4])
             + (" ..." if n > 4 else ""))
    cargados = [x for x in filas if x.get("carga") is not None and x["carga"] <= CARGA_DADOR_CARGADO]
    if sitio.get("otro_ion"):
        texto += (". The review flagged this ion as maybe another one (all its distances in the structure longer "
                  "than typical: a Na+, a K+ or a water taken for it, or partial occupancy): the deviation can come "
                  "from that. Check what the ion is before a bonded model (mcpb takes the distances of the structure "
                  "and would keep them)")
    elif cargados and sitio.get("lj1264"):
        texto += (f". {'They are' if len(cargados) != 1 else 'It is'} a charged donor (a carboxylate, a phosphate, "
                  "a thiolate), and the ion already has the 12-6-4 term of Li and Merz (nonbonded 1264): if the "
                  "distances matter, a bonded model (mcpb in [metals] of system.conf) keeps them")
    elif cargados:
        texto += (f". {'They are' if len(cargados) != 1 else 'It is'} a charged donor (a carboxylate, a phosphate, "
                  "a thiolate), whose polarization the 12-6 model of the ion does not have: the 12-6-4 model of Li "
                  f"and Merz adds it ([metals] {sitio['sitio'].split()[-1]} = nonbonded 1264 in system.conf, and "
                  "makep system build again)")
    else:
        texto += (". A nonbonded model gives the distances of a site only roughly: if they matter, a bonded model "
                  "(mcpb in [metals] of system.conf) keeps them")
    return texto


def catorce_build(carpeta="."):
    """{"<nombre del residuo> <clave del PDB>": {"modo", "pares"}} de los sitios de MCPB.py del build del proyecto
    (system.json metales[].catorce: qué hizo con los 1-4 de dentro de cada sitio), {} sin build o de antes"""
    build = carpeta_build(carpeta)
    if not build:
        return {}
    sitios = (leer_sistema(build) or {}).get("metales") or []
    return {m: s["catorce"] for s in sitios if isinstance(s, dict) and s.get("catorce")
            for m in s.get("metales") or []}
