# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Ligandos para makep system params (Python 3.7 y solo biblioteca estándar: lo usan el job de review, el de params y
el build). A partir del componente del PDB (CCD: 00_source/ccd/<ID>.cif, con sus H, coordenadas ideales y enlaces):

- molecula(ruta_ccd): átomos (nombre, elemento, carga formal, coordenadas ideales) y enlaces (orden, aromático)
- protonar(mol): el estado a pH ~7 por reglas de grupos (ácidos carboxílicos, fosfatos/fosfonatos, sulfonatos ->
  desprotonados; aminas alifáticas, amidinas y guanidinas -> protonadas) -> receta {"quitar": [H], "poner": [(H,
  átomo)], "carga", "motivos", "notas"}. Lo que no se toca (imidazol, fenoles, tioles...) va en notas
- recortar(mol, presentes): sin los átomos que salen al enlazarse y no están en el PDB (antes de lo demás)
- con_h(mol, receta, pesados): los átomos pesados del cristal (por nombre) + los H del CCD colocados encima (cada H
  con el marco local de su átomo y dos vecinos) + los H que pone la receta. Los mismos nombres en cada copia
- mol2(mol, receta, atomos, resn): texto mol2 con los órdenes de enlace del CCD, para antechamber
- plan(...): lo que haría makep system params con un ligando y si ya está hecho (portal y job: lo mismo)
"""

import hashlib
import json
import math
import os

from utils import CON_631GS, sha256_fichero as sha256
from grafo_mol import RADIO, enlazados_por_distancia, isomorfismos, volumen as _volumen  # el mismo cuerpo

ACIDOS_P = ("P", "S", "AS")      # X-O-H con X = estos: se desprotona (fosfatos, fosfonatos, sulfonatos, sulfatos)
DISTANCIA_H = {"N": 1.01, "O": 0.96, "S": 1.34, "C": 1.09}
# Cofactores con parámetros publicados (base de datos de Bryce, AMBER parameter database): mejor esos que calcularlos
PUBLICADOS = {"ATP", "ADP", "AMP", "GTP", "GDP", "NAD", "NAI", "NAP", "NDP", "FAD", "FDA",
              "FMN", "HEM", "HEC", "SAM", "SAH", "COA", "ACO", "PLP", "TPP", "UDP", "UTP", "CTP", "CDP"}
# El error de plan cuando falta el CCD de unos parámetros ya hechos (una copia del proyecto sin 00_source/):
# makep system lo reconoce para no mandar rehacer el build
SIN_CCD = "is not here (00_source/ccd/"
# Los análogos no hidrolizables (el GCP de 4DST): los parámetros de polifosfatos publicados (Meagher 2003) son los del
# nucleótido, no los del análogo. Antes salían en PUBLICADOS ("published parameters exist")
ANALOGOS = {"GCP": "GTP", "GNP": "GTP", "GSP": "GTP", "ANP": "ATP", "ACP": "ATP", "AGS": "ATP"}


# ------------------------------------------------------------------------------------------------ CCD
def molecula(ruta):
    """{"id", "atomos": {nombre: {"elemento", "carga", "xyz", "saliente", "aromatico"}}, "orden": [nombres],
    "enlaces": [(a, b, orden 1/2/3, aromático)], "vecinos": {nombre: [nombres]}} del CIF del CCD. None si no vale"""
    import fuente  # aquí: fuente va después de ligandos (tests/capas.py, HACIA_ATRAS)
    d = fuente.leer_cif(ruta, ["_chem_comp", "_chem_comp_atom", "_chem_comp_bond"])
    cc = (d.get("_chem_comp") or [{}])[0]
    if not cc.get("id") or not d.get("_chem_comp_atom"):
        return None
    atomos, orden = {}, []
    for a in d["_chem_comp_atom"]:
        xyz = None
        for sufijo, prefijo in (("_ideal", "pdbx_model_Cartn_"), ("", "model_Cartn_")):
            try:
                xyz = [float(a[f"{prefijo}{e}{sufijo}"]) for e in "xyz"]
                break
            except (KeyError, TypeError, ValueError):
                continue
        try:
            carga = int(a.get("charge") or 0)
        except ValueError:
            carga = 0
        nombre = a["atom_id"]
        atomos[nombre] = {"elemento": (a.get("type_symbol") or nombre[:1]).upper(), "carga": carga, "xyz": xyz,
                          "saliente": a.get("pdbx_leaving_atom_flag") == "Y",
                          "aromatico": a.get("pdbx_aromatic_flag") == "Y",
                          "quiral": (a.get("pdbx_stereo_config") or "").upper() in ("R", "S")}
        orden.append(nombre)
    enlaces, vecinos = [], {n: [] for n in orden}
    for b in d.get("_chem_comp_bond") or []:
        x, y = b.get("atom_id_1"), b.get("atom_id_2")
        if x not in atomos or y not in atomos:
            continue
        o = {"SING": 1, "DOUB": 2, "TRIP": 3}.get((b.get("value_order") or "SING").upper()[:4], 1)
        enlaces.append((x, y, o, b.get("pdbx_aromatic_flag") == "Y"))
        vecinos[x].append(y)
        vecinos[y].append(x)
    return {"id": cc["id"].upper(), "atomos": atomos, "orden": orden, "enlaces": enlaces, "vecinos": vecinos}


def _es_h(mol, n):
    return mol["atomos"][n]["elemento"] in ("H", "D")


def pesados(mol):
    """Átomos pesados del CCD sin los que salen al enlazarse (los que tiene que tener el ligando del PDB)"""
    return [n for n in mol["orden"] if not _es_h(mol, n) and not mol["atomos"][n]["saliente"]]


def recortar(mol, presentes):
    """La molécula sin los átomos que salen al enlazarse y no están en el PDB (NAG O1 unido a la Asn, el OXT de un
    aminoácido...) ni los H que solo estaban unidos a ellos. Los que salen pero están, se quedan (ligando libre)"""
    presentes = set(presentes)
    fuera = {n for n in mol["orden"] if mol["atomos"][n]["saliente"] and not _es_h(mol, n) and n not in presentes}
    fuera |= {n for n in mol["orden"] if _es_h(mol, n) and mol["vecinos"][n]
              and all(v in fuera for v in mol["vecinos"][n])}
    orden = [n for n in mol["orden"] if n not in fuera]
    return {"id": mol["id"], "atomos": {n: dict(mol["atomos"][n], saliente=False) for n in orden}, "orden": orden,
            "enlaces": [e for e in mol["enlaces"] if e[0] not in fuera and e[1] not in fuera],
            "vecinos": {n: [v for v in mol["vecinos"][n] if v not in fuera] for n in orden}}


# ------------------------------------------------------------------------------- los nombres de otro programa
# Una pose de docking con el código del CCD (DHT) y los nombres de otro programa: Open Babel los repite (C, C, O, H),
# RDKit los numera por elemento (C1..C19, O1, O2). Antes la primera salía "another molecule" (menos de la mitad de los
# nombres del CCD) y la segunda "lacks O3 O17" (los C coincidían de nombre, no de sitio). Ahora los pesados se
# emparejan con los del CCD por sus enlaces (por distancia en la pose, los del CCD en el CCD, con el mismo elemento:
# un isomorfismo con todos los de la pose dentro del CCD) y el ligando toma los nombres del CCD (sus H, los del CCD del
# pesado al que están unidos). De paso, la configuración de cada centro quiral (R/S del CCD, pdbx_stereo_config) frente
# a las coordenadas ideales del CCD: un docking puede dar otro estereoisómero con el código de este, y nada lo decía
VOLUMEN_PLANO = 0.2   # volumen normalizado de los 3 vecinos pesados: por debajo, casi plano (no se decide)


def quirales_invertidos(base, pos):
    """Los centros quirales del CCD (C con R/S en pdbx_stereo_config) que la pose tiene con la otra configuración:
    el signo del volumen de tres de sus vecinos pesados (los mismos, por nombre) en la pose y en las coordenadas ideales
    del CCD. pos = {nombre del CCD: [x, y, z]} de la pose. Los casi planos (en cualquiera de las dos), sin decidir"""
    return _quirales(base, pos)[0]


def _quirales(base, pos):
    """quirales_invertidos y cuántos centros se decidieron (los de la pose, sin los casi planos): (invertidos, n)"""
    res, n_decididos = [], 0
    for n in base["orden"]:
        a = base["atomos"][n]
        if not a.get("quiral") or a["elemento"] != "C" or n not in pos or not a.get("xyz"):
            continue
        vs = sorted(v for v in base["vecinos"][n] if not _es_h(base, v) and v in pos and base["atomos"][v].get("xyz"))
        if len(vs) < 3:
            continue
        vs = vs[:3]
        en_ccd = _volumen(a["xyz"], *(base["atomos"][v]["xyz"] for v in vs))
        en_pose = _volumen(pos[n], *(pos[v] for v in vs))
        if abs(en_ccd) >= VOLUMEN_PLANO and abs(en_pose) >= VOLUMEN_PLANO:
            n_decididos += 1
            if en_ccd * en_pose < 0:
                res.append(n)
    return res, n_decididos


def texto_estereo(x):
    """'7 of its 7 stereocentres (C5 C8 ...) in the other configuration than DHT of the CCD (its enantiomer)' (x: un
    residuo de nombres_ccd, o una entrada de "estereo" de system.json)"""
    n = len(x["invertidos"])
    q = x.get("quirales") or n
    que = "its enantiomer" if n == q and n == (x.get("quirales_ccd") or q) else "another stereoisomer"
    return (f"{n} of its {q} stereocentre{'s' if q > 1 else ''} ({' '.join(x['invertidos'])}) in the other "
            f"configuration than {x['resn']} of the CCD ({que})")


def nombres_como_ccd(r, base):
    """Si los pesados del residuo r tienen los nombres del CCD (únicos, con su elemento y sus enlaces): None. Si no,
    por qué no: 'repeated names' / 'names of another program'"""
    nombres = [a["nombre"] for a in r["atomos"]]
    if len(set(nombres)) != len(nombres):
        return "repeated atom names"
    pes = [a for a in r["atomos"] if (a.get("elemento") or "").upper() not in ("H", "D")]
    if any(a["nombre"] not in base["atomos"] or base["atomos"][a["nombre"]]["elemento"] !=
           (a.get("elemento") or a["nombre"][:1]).upper() for a in pes):
        return "atom names of another program"
    el, vec = enlazados_por_distancia(pes)
    for i, a in enumerate(pes):
        unidos = {pes[j]["nombre"] for j in vec[i]}
        del_ccd = {v for v in base["vecinos"][a["nombre"]] if not _es_h(base, v)} & {b["nombre"] for b in pes}
        if unidos != del_ccd:
            return "atom names of another program (their bonds are not those of the CCD)"
    return None


def emparejar_ccd(r, base):
    """Los pesados del residuo r (una pose de docking, otro programa) emparejados con los del CCD por sus enlaces:
    ({índice en r["atomos"]: nombre del CCD}, centros invertidos) del emparejamiento con menos centros invertidos, o
    None si no es esa molécula"""
    pes = [i for i, a in enumerate(r["atomos"]) if (a.get("elemento") or "").upper() not in ("H", "D")]
    el_p, vec_p = enlazados_por_distancia([r["atomos"][i] for i in pes])
    el_c = {n: base["atomos"][n]["elemento"] for n in base["orden"] if not _es_h(base, n)}
    vec_c = {n: {v for v in base["vecinos"][n] if v in el_c} for n in el_c}
    mejor = None
    for m in isomorfismos(el_p, vec_p, el_c, vec_c):
        pos = {c: [r["atomos"][pes[i]][k] for k in "xyz"] for i, c in m.items()}
        inv = quirales_invertidos(base, pos)
        if mejor is None or len(inv) < len(mejor[1]):
            mejor = ({pes[i]: c for i, c in m.items()}, inv)
        if not inv:
            break
    return mejor


# Los H de una pose con sus propios H (con ellos se hacen sus parámetros, desde_estructura): el ligando va en el orden
# de los átomos del CCD y cada H toma el nombre del H del CCD que ocupa su sitio alrededor de su pesado (el diedro
# respecto a dos pesados del CCD), no el primero libre en el orden del fichero. Antes la misma DHT escrita por Open
# Babel, por RDKit o desordenada daba tres topologías distintas (el orden de los átomos y qué H de un CH2 o un CH3 se
# llamaba cómo): ahora la misma, que no depende del orden del fichero
def _angulo_h(x, a, ref, h):
    """El ángulo (grados) de h alrededor del eje a -> x, medido desde ref (el diedro ref-a-x-h)"""
    eje = _norma(_resta(x, a))
    if eje is None:
        return 0.0
    v, w = _resta(ref, a), _resta(h, x)
    v = [v[i] - _punto(v, eje) * eje[i] for i in range(3)]
    w = [w[i] - _punto(w, eje) * eje[i] for i in range(3)]
    return math.degrees(math.atan2(_punto(_cruz(eje, v), w), _punto(v, w)))


def _ejes_h(base, n, pos):
    """(a, ref) del CCD para medir el ángulo de los H de n: su primer vecino pesado y el segundo o, si solo tiene uno,
    el primer vecino pesado de ese (en el orden del CCD), los dos en pos. None si no hay"""
    orden = {x: i for i, x in enumerate(base["orden"])}
    vec = sorted((v for v in base["vecinos"][n] if not _es_h(base, v) and v in pos), key=orden.get)
    if len(vec) >= 2:
        return vec[0], vec[1]
    if vec:
        otros = sorted((w for w in base["vecinos"][vec[0]] if w != n and not _es_h(base, w) and w in pos),
                       key=orden.get)
        if otros:
            return vec[0], otros[0]
    return None


def _nombres_h(base, n, pos, hs):
    """Los nombres del CCD de los H de la pose unidos a n (hs = [(clave, [x, y, z])]): {clave: nombre}, por el ángulo
    de cada uno alrededor de n, emparejado con el de los H del CCD en sus coordenadas ideales (la asignación con menos
    diferencia). Los que sobran, sin nombre"""
    import itertools
    del_ccd = [v for v in base["vecinos"][n] if _es_h(base, v)]
    ejes = _ejes_h(base, n, pos)
    ideal = base["atomos"][n].get("xyz")
    if (not ejes or not ideal or any(not base["atomos"][v].get("xyz") for v in del_ccd + list(ejes))):
        hs = sorted(hs, key=lambda x: [round(c, 3) for c in x[1]])  # sin ejes: por sus coordenadas
        return {k: nombre for (k, _), nombre in zip(hs, del_ccd)}
    a, ref = ejes
    ang_p = {k: _angulo_h(pos[n], pos[a], pos[ref], xyz) for k, xyz in hs}
    ang_c = {v: _angulo_h(ideal, base["atomos"][a]["xyz"], base["atomos"][ref]["xyz"], base["atomos"][v]["xyz"])
             for v in del_ccd}
    claves = sorted(ang_p, key=lambda k: (round(ang_p[k], 3), [round(c, 3) for c in dict(hs)[k]]))

    def dif(x, y):
        d = abs(x - y) % 360
        return min(d, 360 - d)
    mejor, coste = {}, None
    m = min(len(claves), len(del_ccd))
    for ks in itertools.permutations(claves, m):
        for ns in itertools.permutations(del_ccd, m):
            c = sum(dif(ang_p[k], ang_c[v]) for k, v in zip(ks, ns))
            if coste is None or c < coste - 1e-6:
                mejor, coste = dict(zip(ks, ns)), c
    return mejor


def renombrar_como_ccd(r, base, mapa):
    """Pone a los átomos del residuo r los nombres del CCD (mapa: índice del pesado -> nombre). Cada H, el del CCD
    unido a su pesado (el más cercano) en su sitio alrededor de él (_nombres_h); si tiene más que el CCD, uno nuevo que
    no esté (HX1, HX2... en el orden de sus coordenadas)"""
    pes = list(mapa)
    nuevos = dict(mapa)
    pos = {c: [r["atomos"][i][k] for k in "xyz"] for i, c in mapa.items()}
    por_pesado = {}
    for i, a in enumerate(r["atomos"]):
        if i in mapa or not pes:
            continue
        cerca = min(pes, key=lambda j: sum((a[k] - r["atomos"][j][k]) ** 2 for k in "xyz"))
        por_pesado.setdefault(mapa[cerca], []).append((i, [a[k] for k in "xyz"]))
    usados = set(mapa.values())
    sin_nombre = []
    for c in base["orden"]:
        hs = por_pesado.get(c)
        if not hs:
            continue
        dados = _nombres_h(base, c, pos, hs)
        for i, xyz in hs:
            if i in dados:
                nuevos[i] = dados[i]
                usados.add(dados[i])
            else:
                sin_nombre.append((i, xyz))
    for i, _ in sorted(sin_nombre, key=lambda x: [round(c, 3) for c in x[1]]):
        k = 1
        while f"HX{k}" in usados or f"HX{k}" in base["atomos"]:
            k += 1
        nuevos[i] = f"HX{k}"
        usados.add(nuevos[i])
    for i, a in enumerate(r["atomos"]):
        if i in nuevos:
            a["nombre"] = nuevos[i]


def _h_como_ccd(r, base):
    """¿Los H del residuo r (con los pesados ya con sus nombres del CCD) tienen los del CCD, cada uno en su pesado?"""
    pes = [a for a in r["atomos"] if (a.get("elemento") or "").upper() not in ("H", "D")]
    hs = [a for a in r["atomos"] if (a.get("elemento") or "").upper() in ("H", "D")]
    if len({a["nombre"] for a in hs}) != len(hs):
        return False
    for h in hs:
        if h["nombre"] not in base["atomos"] or not _es_h(base, h["nombre"]):
            return False
        cerca = min(pes, key=lambda b: sum((h[k] - b[k]) ** 2 for k in "xyz"))["nombre"] if pes else None
        if cerca not in base["vecinos"][h["nombre"]]:
            return False
    return True


def orden_ccd(r, base):
    """Los átomos del residuo r en el orden del CCD (los que no tiene, detrás por su nombre)"""
    orden = {n: i for i, n in enumerate(base["orden"])}
    r["atomos"].sort(key=lambda a: (0, orden[a["nombre"]], "") if a["nombre"] in orden else (1, 0, a["nombre"]))


# Otra molécula con los mismos átomos pesados y enlaces que la del CCD: la testosterona con el código de la DHT (el
# mismo esqueleto, con un doble enlace C4=C5) emparejaba, tomaba los nombres de la DHT y nada lo decía (sus parámetros
# con sus propios H eran los de la testosterona, y sin H, los H de la DHT sobre la testosterona). Se ve en los H de cada
# C, si la pose trae H en alguno (el número de H de un C no depende del pH), y en la geometría: un enlace C-C sencillo
# en el CCD que mide como uno doble (o al revés) con uno de sus C con tres vecinos pesados plano donde el CCD lo tiene
# tetraédrico (o al revés). Un enlace solo, sin ese C, no basta (un ligando mal refinado de un cristal)
CC_DOBLE = 1.40      # Å: un C-C sencillo del CCD (de CC_SENCILLO o más en sus coordenadas ideales) que mide menos
CC_SENCILLO = 1.47   # Å: un C=C del CCD que no es aromático (de CC_DOBLE o menos) que mide más
PLANO = 0.25         # volumen normalizado de tres vecinos pesados: por debajo, plano (sp2: 0; sp3: 0,77)
PIRAMIDAL = 0.5      # por encima, tetraédrico


def _distancia(u, v):
    return math.sqrt(sum((u[k] - v[k]) ** 2 for k in range(3)))


def _h_por_pesado(r, pos):
    """Cuántos H de r hay en cada pesado (el más cercano, a menos de 1,5 Å) de pos = {nombre: xyz}"""
    cuantos = {}
    for a in r["atomos"]:
        if (a.get("elemento") or "").upper() not in ("H", "D") or not pos:
            continue
        xyz = [a[k] for k in "xyz"]
        n = min(pos, key=lambda m: sum((xyz[k] - pos[m][k]) ** 2 for k in range(3)))
        if sum((xyz[k] - pos[n][k]) ** 2 for k in range(3)) < 1.5 ** 2:
            cuantos[n] = cuantos.get(n, 0) + 1
    return cuantos


def otra_molecula(r, base):
    """Las pruebas (textos) de que el residuo r, con los pesados y los nombres de base, es otra molécula: los H de sus
    C (si trae H en alguno) y los enlaces C-C con otro orden que en el CCD (con un C plano o tetraédrico al revés que
    en el CCD). [] si no hay"""
    pos = {a["nombre"]: [a["x"], a["y"], a["z"]] for a in r["atomos"]
           if (a.get("elemento") or "").upper() not in ("H", "D") and a["nombre"] in base["atomos"]}
    pruebas = []
    cs = [n for n in base["orden"] if n in pos and base["atomos"][n]["elemento"] == "C"]
    cuantos = _h_por_pesado(r, pos)
    if any(cuantos.get(n) for n in cs):
        distintos = [(n, cuantos.get(n, 0), sum(1 for v in base["vecinos"][n] if _es_h(base, v))) for n in cs]
        distintos = [x for x in distintos if x[1] != x[2]]
        if distintos:
            pruebas.append("the H on " + ", ".join(f"{n} ({p} instead of {c})" for n, p, c in distintos[:6])
                           + (" ..." if len(distintos) > 6 else ""))

    def volumenes(n):
        vs = [v for v in base["vecinos"][n] if not _es_h(base, v)]
        if len(vs) != 3 or any(v not in pos or not base["atomos"][v].get("xyz") for v in vs) \
                or not base["atomos"][n].get("xyz"):
            return None
        return (abs(_volumen(pos[n], *(pos[v] for v in vs))),
                abs(_volumen(base["atomos"][n]["xyz"], *(base["atomos"][v]["xyz"] for v in vs))))

    def forma(n):
        v = volumenes(n)
        if v is None:
            return None
        if v[1] >= PIRAMIDAL and v[0] < PLANO:
            return f"{n} planar (tetrahedral in the CCD)"
        if v[1] < PLANO and v[0] >= PIRAMIDAL:
            return f"{n} tetrahedral (planar in the CCD)"
        return None
    for x, y, o, arom in base["enlaces"]:
        if arom or x not in pos or y not in pos or base["atomos"][x]["elemento"] != "C" \
                or base["atomos"][y]["elemento"] != "C" or not base["atomos"][x].get("xyz") \
                or not base["atomos"][y].get("xyz"):
            continue
        ideal = _distancia(base["atomos"][x]["xyz"], base["atomos"][y]["xyz"])
        d = _distancia(pos[x], pos[y])
        if o == 1 and ideal >= CC_SENCILLO and d <= CC_DOBLE:
            tipo = "single"
        elif o == 2 and ideal <= CC_DOBLE and d >= CC_SENCILLO:
            tipo = "double"
        else:
            continue
        formas = [f for f in (forma(x), forma(y)) if f]
        if formas:
            pruebas.append(f"{x}-{y} {d:.2f} Å (a {tipo} bond of {ideal:.2f} Å in the CCD) with {' and '.join(formas)}")
    return pruebas


def nombres_ccd(lista, ruta_de):
    """Los ligandos de lista con su CCD (ruta_de(resn) -> el CIF o None): los que traen los nombres de otro programa
    toman los del CCD si sus enlaces son los de esa molécula (r["renombrado"] = por qué), y a todos se les miran los
    centros quirales (r["invertidos"]: los que tienen la otra configuración que en el CCD; r["quirales"]: cuántos se
    pudieron mirar) y si son otra molécula con los mismos pesados (r["otra_molecula"]: las pruebas, otra_molecula).
    Con sus propios H, en el orden del CCD y con los nombres de los H del CCD (renombrar_como_ccd, orden_ccd)"""
    cache = {}
    for r in lista:
        if r.get("tipo") != "ligando":
            continue
        if r["resn"] not in cache:
            ruta = ruta_de(r["resn"])
            cache[r["resn"]] = molecula(ruta) if ruta else None
        base = cache[r["resn"]]
        if base is None:
            continue
        por_que = nombres_como_ccd(r, base)
        if por_que:
            emparejado = emparejar_ccd(r, base)
            if emparejado is None:
                continue  # otra molécula con ese código: lo dice el review (another molecule / ajenos)
            renombrar_como_ccd(r, base, emparejado[0])
            r["renombrado"] = por_que
        con_h = any((a.get("elemento") or "").upper() in ("H", "D") for a in r["atomos"])
        if con_h and not por_que and not _h_como_ccd(r, base):  # los pesados con sus nombres, los H con otros
            renombrar_como_ccd(r, base, {i: a["nombre"] for i, a in enumerate(r["atomos"])
                                         if (a.get("elemento") or "").upper() not in ("H", "D")})
        if con_h:
            orden_ccd(r, base)
        pos = {a["nombre"]: [a["x"], a["y"], a["z"]] for a in r["atomos"]
               if (a.get("elemento") or "").upper() not in ("H", "D")}
        inv, decididos = _quirales(base, pos)
        if inv:
            r["invertidos"] = inv
        if decididos:
            r["quirales"] = decididos
            r["quirales_ccd"] = sum(1 for a in base["atomos"].values() if a.get("quiral") and a["elemento"] == "C")
        otra = otra_molecula(r, base)
        if otra:
            r["otra_molecula"] = otra
    return lista


# ------------------------------------------------------------------------------------------------ con sus H
# Valencia de cada elemento según cuántos vecinos tiene (los enlaces, por distancia: grafo_mol.RADIO)
VALENCIA = {"C": {1: 4, 2: 4, 3: 4, 4: 4}, "N": {1: 3, 2: 3, 3: 3, 4: 4}, "O": {1: 2, 2: 2, 3: 3},
            "S": {1: 2, 2: 2, 3: 4, 4: 6}, "P": {4: 5}, "F": {1: 1}, "CL": {1: 1}, "BR": {1: 1}, "I": {1: 1},
            "B": {3: 3, 4: 4}, "SE": {1: 2, 2: 2}}
MAX_PASOS = 500000   # de la búsqueda de dobles enlaces (Kekulé): una molécula normal necesita muchos menos
MARGEN_GEOMETRIA = 0.05  # Å² (suma de los cuadrados): lo mínimo que tiene que casar mejor otra carga total
RUIDO_DISTANCIAS = 0.03  # Å: la desviación de las distancias de enlace si la molécula no tiene enlaces sencillos


def desde_estructura(r):
    """
    La molécula de un ligando que trae todos sus H (un frame de una dinámica, un sistema montado): enlaces por
    distancia, y dobles enlaces y cargas formales por valencias, como una molecula() del CCD (sus coordenadas como
    las ideales, sin átomos que salen). Un N con 4 vecinos es +1; un O, S o N al que le falta un enlace y no tiene con
    quién hacer el doble, -1 (fosfato, carboxilato, el N1 de FADH-); un N con 3 vecinos puede hacer un doble con carga
    +1 (piridinio del NAD+, guanidinio, nitro); un P con 4 sin su doble, +1 (fosfonio), y un S con 3, +1 (sulfonio).
    De las formas posibles, la de menos átomos cargados y, a igualdad, menos positivos. Los H solos no siempre deciden
    la carga: FADH- (reducido, N1-) y el oxidado protonado en N5 (N5+) tienen los mismos H: "otras" dice las otras
    cargas igual de buenas. ValueError si no cuadra (le faltan H, un C sin su doble) -> (mol, carga, motivos, otras)
    """
    atomos = [a for a in r["atomos"]]
    nombres = [a["nombre"] for a in atomos]
    if len(set(nombres)) != len(nombres):
        raise ValueError("atoms with the same name")
    el = {a["nombre"]: (a.get("elemento") or a["nombre"][:1]).upper() for a in atomos}
    el = {n: ("H" if e == "D" else e) for n, e in el.items()}
    if "H" not in el.values():
        raise ValueError("no hydrogens")
    otros = sorted({e for e in el.values() if e not in RADIO})
    if otros:
        raise ValueError(f"elements makep does not handle here: {' '.join(otros)}")
    xyz = {a["nombre"]: [a["x"], a["y"], a["z"]] for a in atomos}

    def d(x, y):
        return math.sqrt(sum((xyz[x][i] - xyz[y][i]) ** 2 for i in range(3)))

    pesados_ = [n for n in nombres if el[n] != "H"]
    vecinos = {n: [] for n in nombres}
    for i, x in enumerate(pesados_):
        for y in pesados_[i + 1:]:
            if d(x, y) < RADIO[el[x]] + RADIO[el[y]] + 0.4:
                vecinos[x].append(y)
                vecinos[y].append(x)
    for h in (n for n in nombres if el[n] == "H"):
        cerca = min(pesados_, key=lambda x: d(h, x))
        if d(h, cerca) > RADIO["H"] + RADIO[el[cerca]] + 0.4:  # S-H 1,34, P-H 1,42 Å (antes 1,3: "HG is bound to nothing")
            raise ValueError(f"{h} is bound to nothing")
        vecinos[h].append(cerca)
        vecinos[cerca].append(h)
    # lo que le falta a cada pesado para su valencia (dobles enlaces); los N con 3 vecinos pueden hacer uno más (+1)
    falta, fija, opcional = {}, {n: 0 for n in nombres}, set()
    for n in pesados_:
        k = len(vecinos[n])
        v = VALENCIA[el[n]].get(k)
        if v is None:
            raise ValueError(f"{n} ({el[n]}) has {k} neighbours")
        if el[n] in ("N", "O") and k == (4 if el[n] == "N" else 3):
            fija[n] = 1  # amonio, oxonio
        falta[n] = v - k
        if el[n] == "N" and k == 3:
            opcional.add(n)
        if el[n] == "N" and k == 2 and any(el[v] == "N" and len(vecinos[v]) == 1 for v in vecinos[n]):
            opcional.add(n)  # el N central de una azida (N=N+=N-) o de un diazo (C=N+=N-)
    pesado = {n: [v for v in vecinos[n] if el[v] != "H"] for n in pesados_}
    # Cada sistema conjugado (los átomos que pueden hacer un doble, unidos entre sí) se resuelve aparte: la
    # isoaloxazina, la adenina y cada fosfato del FAD no dependen unos de otros
    activos = [n for n in pesados_ if falta[n] > 0 or n in opcional]
    componentes, visto = [], set()
    for n in activos:
        if n in visto:
            continue
        comp, pila = [], [n]
        visto.add(n)
        while pila:
            x = pila.pop()
            comp.append(x)
            for v in pesado[x]:
                if v not in visto and (falta[v] > 0 or v in opcional):
                    visto.add(v)
                    pila.append(v)
        componentes.append(comp)
    # el ruido de las distancias: los enlaces sencillos de seguro (entre C con 4 vecinos y C, N u O sin dobles)
    sencillos = [(d(x, y) - RADIO[el[x]] - RADIO[el[y]]) ** 2 for x in pesados_ for y in pesado[x]
                 if x < y and el[x] == "C" and len(vecinos[x]) == 4 and el[y] in ("C", "N", "O")
                 and len(vecinos[y]) == {"C": 4, "N": 4, "O": 2}[el[y]]]
    ruido = max(0.01, math.sqrt(sum(sencillos) / len(sencillos))) if len(sencillos) >= 3 else RUIDO_DISTANCIAS
    extra, carga, totales = {}, dict(fija), [sum(fija.values())]
    for comp in componentes:
        sol = _resolver(comp, el, falta, opcional, pesado, vecinos, d, ruido)
        if sol is None:
            raise ValueError("the bond orders could not be worked out")
        if sol["sin_c"]:
            raise ValueError("a C without its double bond (missing H, or a radical)")
        extra.update(sol["extra"])
        for n, v in sol["cargas"].items():
            carga[n] += v
        totales = sorted({t + x for t in totales for x in sol["totales"]})
    enlaces = []
    for x in nombres:
        for y in vecinos[x]:
            if x < y:
                enlaces.append((x, y, 1 + extra.get((x, y), 0), False))
    mol = {"id": r["resn"], "fuente": "estructura",
           "atomos": {n: {"elemento": el[n], "carga": carga[n], "xyz": xyz[n], "saliente": False, "aromatico": False}
                      for n in nombres},
           "orden": nombres, "enlaces": enlaces, "vecinos": vecinos}
    q = sum(carga.values())
    por = {}
    for n in pesados_:
        if carga[n]:
            por.setdefault((carga[n], el[n]), []).append(n)
    motivos = [f"{c:+d} {e} ({' '.join(ns)})" for (c, e), ns in sorted(por.items(), key=lambda x: (-x[0][0], x[0][1]))]
    return mol, q, motivos, [t for t in totales if t != q]


def _resolver(comp, el, falta, opcional, pesado, vecinos, d=None, ruido=RUIDO_DISTANCIAS):
    """Los dobles enlaces de un sistema conjugado: los C tienen que tener los suyos; un O, N o S sin el suyo queda
    cargado (-1, o +1 un sulfonio y un P con 4 vecinos, el fosfonio), un N con 3 vecinos que hace uno, +1. La forma
    con menos cargas y, a igualdad, menos positivos -> {"sin_c", "extra": {(a, b): orden extra}, "cargas": {átomo:
    carga}, "totales": las cargas totales igual de buenas}, o None si son demasiadas. Cada anillo de 6 con sus tres
    dobles dentro (aromático) cuenta como -2 cargas: un quinoide no gana a la forma aromática por tener menos cargas.
    sin_c = 1 si no hay ninguna con todos los C con su doble (le faltan H, o un radical): un C sin su doble no se
    prueba (antes se seguía buscando con él y el nilotinib no acababa).
    Cargas = la suma de |carga| de los átomos sin los pares +1/-1 de átomos unidos (el N+-O- de un nitro o un
    N-óxido, el N+=N- de una azida): antes contaban los átomos cargados, y un nitro con sus dos O- (dos átomos)
    empataba con N+ y O- (dos) y ganaba por tener menos positivos: -2 de más.
    Con d (distancia entre dos átomos), la de otra carga total con hasta 2 cargas más si sus órdenes de enlace casan
    mucho mejor con las distancias (Pauling: d(n) = d(1) - 0,71 log10 n): más que 3 veces lo que movería su ruido
    (ruido = la desviación de los enlaces sencillos de la molécula) y que `MARGEN_GEOMETRIA`. Las dos amidinas del
    DAPI con sus H (+2) salían como un quinoide neutro (0, menos cargas), y lo dicen las distancias. Solo entre la
    mejor forma de cada carga: con todas, el ruido de un frame (0,04 Å) siempre hacía ganar a alguna"""
    dentro = set(comp)
    resto = {n: falta[n] for n in comp}
    extra, usados, cerrados = {}, set(), set()
    pasos, mejor, por_total = [0], {}, {}
    enlaces_comp = [(a, b) for a in comp for b in pesado[a] if b in dentro and a < b]
    seis = _anillos6(comp, el, pesado)

    def sextetos():
        # anillos de 6 (C y N) con sus 3 dobles dentro: cada uno vale 2 cargas (sin esto, el
        # zwitterión del PLP con sus H salía -4 en vez de -2, el paraquat 0, el diminazeno 0, con quinoides)
        return sum(1 for r in seis if sum(1 for i, a in enumerate(r) for b in r[i + 1:]
                                          if extra.get(tuple(sorted((a, b))), 0)) == 3)

    def unidades(q):
        total = sum(abs(v) for v in q.values())
        emparejados = set()
        for n in comp:
            if q[n] != 1 or n in emparejados:
                continue
            otro = next((v for v in pesado[n] if v in q and q[v] == -1 and v not in emparejados), None)
            if otro:
                emparejados.update((n, otro))
                total -= 2
        return total

    def geometria():
        if d is None:
            return 0.0
        res = 0.0
        for a, b in enlaces_comp:
            ideal = RADIO[el[a]] + RADIO[el[b]] - 0.71 * math.log10(1 + extra.get((a, b), 0))
            res += (d(a, b) - ideal) ** 2
        return res

    def cota():
        """Lo mínimo que tendrá de cargas lo que sale de aquí: cada O o N sin su doble queda cargado, salvo que tenga
        al lado un N que haga o pueda hacer un doble de más (un par +1/-1), y cada N+ que no tiene al lado nada que
        pueda quedar -1"""
        sin_par = sum(1 for x in cerrados if el[x] in ("O", "N") and resto[x] > 0
                      and not any(v in opcional for v in pesado[x]))
        return sin_par + sum(1 for x in usados if not any(v in dentro and el[v] != "C" and resto[v] > 0
                                                          for v in pesado[x]))

    def podar():
        # con más de 2 cargas sobre la mejor no hace falta seguir (por_total guarda las de hasta 2 más); cada anillo
        # aromático que aún puede salir resta 2
        return mejor and cota() - 2 * len(seis) > mejor["clave"] + 2

    def hoja():
        q = {n: 0 for n in comp}
        for n in usados:
            q[n] += 1
        for n in comp:
            if resto[n] > 0:
                # sin su doble, un S con 3 vecinos es un sulfonio y un P con 4 un fosfonio (+1): el P(CH3)4+ y el 3JE
                # del CCD con sus H salían -1 (P-) y el build ponía un Na+
                q[n] += 1 if (el[n], len(vecinos[n])) in (("S", 3), ("P", 4)) else -resto[n]
        clave = unidades(q) - 2 * sextetos()
        positivos = sum(1 for v in q.values() if v > 0)
        if not mejor or clave < mejor["clave"]:
            mejor.clear()
            mejor.update(clave=clave, totales=set(), sol=None)
        if clave == mejor["clave"]:
            mejor["totales"].add(sum(q.values()))
            if mejor["sol"] is None or positivos < mejor["sol"][0]:
                mejor["sol"] = (positivos, dict(extra), q)
        t, g = sum(q.values()), geometria()  # la mejor de cada carga total: menos cargas, la que mejor casa
        if t not in por_total or (clave, g) < por_total[t][:2]:
            por_total[t] = (clave, g, dict(extra), q)

    def buscar():
        pasos[0] += 1
        if pasos[0] > MAX_PASOS:
            raise OverflowError
        pendientes = [n for n in comp if resto[n] > 0 and n not in cerrados]
        if not pendientes:
            hoja()
            return
        n = min(pendientes, key=lambda x: (el[x] != "C", len(pesado[x])))  # primero los C
        for v in pesado[n]:
            if v not in dentro or v in cerrados:
                continue
            nuevo = resto[v] == 0
            if nuevo and (v not in opcional or v in usados):
                continue
            clave = tuple(sorted((n, v)))
            resto[n] -= 1
            if nuevo:
                usados.add(v)  # un N con 3 vecinos que hace un doble: +1
            else:
                resto[v] -= 1
            extra[clave] = extra.get(clave, 0) + 1
            if not (nuevo and podar()):
                buscar()
            extra[clave] -= 1
            if not extra[clave]:
                del extra[clave]
            resto[n] += 1
            if nuevo:
                usados.discard(v)
            else:
                resto[v] += 1
        if el[n] == "C":
            return  # un C sin su doble no vale
        cerrados.add(n)  # o se queda sin su doble (un O-, un N-...)
        if not podar():
            buscar()
        cerrados.discard(n)

    try:
        buscar()
    except OverflowError:
        return None
    if not mejor:
        return {"sin_c": 1, "extra": {}, "cargas": {}, "totales": []}
    _, extra_m, q = mejor["sol"]
    totales = set(mejor["totales"])
    t0 = sum(q.values())
    if d is not None:
        u0, g0, e0, _ = por_total[t0]
        otras = []
        for t, (u, g, e, _) in por_total.items():
            cambian = sum(1 for k in set(e0) | set(e) if e0.get(k, 0) != e.get(k, 0))
            # lo que mueve el ruido de las distancias la diferencia de dos formas que cambian n enlaces de orden:
            # 2 x 0,214 Å x ruido x raíz de n; se pide 3 veces eso
            umbral = max(MARGEN_GEOMETRIA, 3 * 2 * 0.214 * ruido * math.sqrt(max(1, cambian)))
            if t != t0 and u <= u0 + 2 and g < g0 - umbral:
                otras.append((g, t))
        if otras:
            t = min(otras)[1]
            _, _, extra_m, q = por_total[t]
            totales.add(t)
    return {"sin_c": 0, "extra": extra_m, "cargas": q, "totales": sorted(totales)}


def _anillos6(comp, el, pesado):
    """Los anillos de 6 C y N del sistema conjugado (los que pueden ser aromáticos), cada uno en su orden"""
    dentro = set(comp)
    res, vistos = [], set()
    for a in comp:
        if el[a] not in ("C", "N"):
            continue
        pila = [(a, [a])]
        while pila:
            x, camino = pila.pop()
            for v in pesado[x]:
                if v == a and len(camino) == 6:
                    k = frozenset(camino)
                    if k not in vistos:
                        vistos.add(k)
                        res.append(camino)
                elif v in dentro and el[v] in ("C", "N") and v not in camino and len(camino) < 6:
                    pila.append((v, camino + [v]))
    return res


def huella_estructura(mol):
    """sha256 de lo que define la molécula de desde_estructura (nombres, elementos, enlaces y cargas): si cambia,
    hay que rehacer sus parámetros"""
    texto = json.dumps([[n, mol["atomos"][n]["elemento"], mol["atomos"][n]["carga"]] for n in mol["orden"]]
                       + [list(e[:3]) for e in sorted(mol["enlaces"])])
    return hashlib.sha256(texto.encode()).hexdigest()


def formula(r, con_h=False):
    """Fórmula de un residuo, en el orden de Hill: 'C27 N9 O15 P2' (sin H, salvo con_h)"""
    cuenta = {}
    for a in r["atomos"]:
        e = (a.get("elemento") or a["nombre"][:1]).upper()
        e = "H" if e == "D" else e
        if e == "H" and not con_h:
            continue
        cuenta[e] = cuenta.get(e, 0) + 1
    claves = [e for e in ("C", "H") if e in cuenta] + sorted(e for e in cuenta if e not in ("C", "H"))
    return " ".join(f"{e[0]}{e[1:].lower()}{cuenta[e] if cuenta[e] > 1 else ''}" for e in claves)


# ------------------------------------------------------------------------------------------------ pH ~7
# Las reglas (antes: ácidos carboxílicos y de P/S, aminas, amidinas de cadena):
# cada grupo con su pKa estimado. Con pKa <= 7 un ácido pierde su H y con >= 7 una base gana uno, y a menos de BORDE
# del pH, una nota (el otro estado es >= 9 %). Comprobadas en 234 componentes del CCD con los pKa medidos (en 227 la
# misma carga, antes 180; los otros, aminoglucósidos, ácidos de C-H... con su nota)
PH = 7.0
BORDE = 1.0
# sigma de Hammett para los fenoles (sigma- para los aceptores en para; las de orto, de los 2-X-fenoles): pKa = 9,92 -
# 2,23 suma(sigma) (Perrin, Dempsey y Serjeant 1981). (orto, meta, para)
SIGMA = {
    "NO2": (1.21, 0.71, 1.27), "CN": (1.37, 0.56, 1.00), "CHO": (0.70, 0.35, 1.03), "COR": (0.60, 0.38, 0.84),
    "COOR": (0.0, 0.37, 0.64), "COOH": (0.0, 0.37, 0.64), "COO-": (0.0, 0.10, 0.0), "CONR": (0.3, 0.28, 0.36),
    "SO2": (1.0, 0.60, 1.05), "CF3": (0.6, 0.43, 0.65), "F": (0.55, 0.34, 0.06), "CL": (0.70, 0.37, 0.23),
    "BR": (0.73, 0.39, 0.23), "I": (0.80, 0.35, 0.18), "OH": (0.21, 0.12, -0.37), "OR": (-0.03, 0.12, -0.27),
    "NR": (-0.3, -0.16, -0.66), "ALK": (-0.17, -0.07, -0.17), "AR": (-0.04, 0.06, 0.0), "N+": (1.0, 0.88, 0.82),
    # los halógenos en orto con los 2,6-dihalofenoles (2,6-dicloro 6,8, tiroxina 6,7,
    # 3,5-diyodotirosina 6,4), el O-arilo (tiroxina), el O- de un fenol ya desprotonado (catecol 9,4 / 12,8, resorcinol
    # 11,3, hidroquinona 11,4) y un C=C con un aceptor (entacapona 4,5, el DFHBI 5,5; con un carboxilato, débil)
    "OAR": (0.0, 0.25, -0.03), "O-": (-1.29, -0.62, -0.66), "VACC": (0.5, 0.2, 0.8), "VCOO": (0.1, 0.1, 0.2),
}
NOMBRE_SUSTITUYENTE = {"VACC": "vinyl-acceptor", "VCOO": "vinyl-carboxylate", "OAR": "OAr", "ALK": "alkyl",
                       "AR": "aryl"}
BLANDOS = {"MG", "CA", "SR", "BA"}  # un fenol o un catecol en uno de estos no tiene por qué ser el anión: por su pKa
# Aminas: pKa de partida (primaria, secundaria, terciaria) y lo que baja cada grupo en un C alfa (Morgenthaler et al.
# 2007, ChemMedChem 2:1100); en gamma, 0,4 de eso. Con varios grupos, cada siguiente x0,7 (tris, bis-tris)
BASE_AMINA = {1: 10.6, 2: 11.0, 3: 9.8}
DELTA_ALFA = {"CF3": -5.0, "CHF2": -3.3, "CH2F": -1.7, "CN": -5.3, "CONR": -2.7, "COOR": -3.0, "COR": -3.0,
              "COO-": -1.0, "CH2O": -1.1, "CH2S": -0.9, "CH2SO3": -1.5, "CH2N": -0.9, "AR": -1.3, "HETAR": -2.0,
              "VINYL": -1.1, "ALKYNE": -2.4, "CH2NO": -2.0, "SO2": -4.0, "CH2CONR": -1.0, "CH2COOR": -1.2,
              "CH2AR": -0.5}
# Lo que baja una amina otra ya protonada a n enlaces (etilendiamina 9,9/6,9, propanodiamina 10,5/8,5, putrescina
# 10,8/9,4, cadaverina 10,9/10,0)
REPULSION = {3: -3.0, 4: -2.0, 5: -1.4, 6: -0.9}


class _Grafo:
    """La molécula del CCD con lo que necesitan las reglas: vecinos pesados, órdenes, anillos (hasta 7), aromáticos
    (por la marca del CCD o por Kekulé), carbonilos, sulfonilos y distancias en enlaces"""

    def __init__(self, mol):
        self.at = mol["atomos"]
        self.vec = mol["vecinos"]
        self.orden = {}
        for x, y, o, _ in mol["enlaces"]:
            self.orden[(x, y)] = self.orden[(y, x)] = o
        self.pesados = [n for n in mol["orden"] if not self.h(n)]
        self.anillos = self._anillos(7)

    def h(self, n):
        return self.at[n]["elemento"] in ("H", "D")

    def el(self, n):
        return self.at[n]["elemento"]

    def hs(self, n):
        return [v for v in self.vec[n] if self.h(v)]

    def p(self, n):
        return [v for v in self.vec[n] if not self.h(v)]

    def o(self, a, b):
        return self.orden.get((a, b), 0)

    def dobles(self, n):
        return [v for v in self.p(n) if self.o(n, v) >= 2]

    def _anillos(self, maximo):
        """Los anillos mínimos (sin otro más pequeño dentro), cada uno en el orden en que se recorre"""
        res, vistos = [], set()

        def dfs(inicio, actual, camino):
            for v in self.p(actual):
                if v == inicio and len(camino) >= 3:
                    clave = frozenset(camino)
                    if clave not in vistos:
                        vistos.add(clave)
                        res.append(list(camino))
                elif v not in camino and len(camino) < maximo and v > inicio:
                    dfs(inicio, v, camino + [v])
        for n in self.pesados:
            dfs(n, n, [n])
        res.sort(key=len)
        minimos = []
        for r in res:
            if not any(set(q) < set(r) for q in minimos):
                minimos.append(r)
        return minimos

    def anillos_de(self, n):
        return [r for r in self.anillos if n in r]

    def aromatico_anillo(self, r):
        """Por la marca del CCD (todos sus átomos) o por Kekulé: de 6 con 3 dobles dentro, de 5 con 2 y un heteroátomo
        con su par libre"""
        if all(self.at[x]["aromatico"] for x in r):
            return True
        dentro = sum(1 for i, x in enumerate(r) for y in r[i + 1:] if self.o(x, y) == 2)
        if len(r) == 6 and dentro == 3:
            return True
        return len(r) == 5 and dentro == 2 and any(self.el(x) in ("N", "O", "S") and not self.dobles(x) for x in r)

    def aromatico(self, n):
        return self.at[n]["aromatico"] or any(self.aromatico_anillo(r) for r in self.anillos_de(n))

    def heteroaromatico(self, n):
        return any(self.el(x) != "C" for r in self.anillos_de(n) if self.aromatico_anillo(r) for x in r)

    def benceno(self, n):
        """El anillo aromático de 6 C de n, o None"""
        return next((r for r in self.anillos_de(n) if len(r) == 6 and all(self.el(x) == "C" for x in r)
                     and self.aromatico_anillo(r)), None)

    def carbonilo(self, c):
        """C(=O) o C(=S): 'COOH', 'COO-', 'COOR', 'CONR', 'CHO', 'COR' o None"""
        if self.el(c) != "C":
            return None
        oxo = [v for v in self.p(c) if self.el(v) in ("O", "S") and self.o(c, v) == 2]
        if not oxo:
            return None
        otros = [v for v in self.p(c) if v not in oxo]
        ox = next((v for v in otros if self.el(v) == "O"), None)
        if ox:
            if self.at[ox]["carga"] < 0:
                return "COO-"
            return "COOH" if self.hs(ox) else "COOR"
        if any(self.el(v) == "N" for v in otros):
            return "CONR"
        return "COR" if otros else "CHO"

    def sulfonilo(self, s):
        return self.el(s) == "S" and sum(1 for v in self.p(s) if self.el(v) == "O"
                                         and (self.o(s, v) == 2 or self.at[v]["carga"] < 0)) >= 2

    def distancia(self, a, b, maximo=8):
        """Enlaces del camino más corto de a a b (hasta maximo), o None"""
        frente, vistos = {a}, {a}
        for k in range(1, maximo + 1):
            frente = {v for n in frente for v in self.p(n)} - vistos
            if b in frente:
                return k
            vistos |= frente
        return None


def _grupos_alfa(g, c, n):
    """Los grupos del C alfa c de la amina n (cada vecino de c salvo n) que bajan su pKa (claves de DELTA_ALFA)"""
    tipos = []
    for v in g.p(c):
        if v == n or g.el(v) == "F":
            continue
        e = g.el(v)
        if e == "C":
            nf = sum(1 for w in g.p(v) if g.el(w) == "F")
            if nf:
                tipos.append({1: "CH2F", 2: "CHF2"}.get(nf, "CF3"))
            elif any(g.o(v, w) == 3 and g.el(w) == "N" for w in g.p(v)):
                tipos.append("CN")
            elif g.carbonilo(v):
                # un COOH es un carboxilato a pH 7 (glicina 9,6, no la del éster, 7,7)
                k = g.carbonilo(v)
                tipos.append({"CHO": "COR", "COOH": "COO-"}.get(k, k))
            elif g.aromatico(v):
                tipos.append("HETAR" if g.heteroaromatico(v) else "AR")
            elif any(g.o(v, w) == 2 for w in g.p(v)):
                tipos.append("VINYL")
            elif any(g.o(v, w) == 3 for w in g.p(v)):
                tipos.append("ALKYNE")
            else:  # C sp3: lo que lleva (los grupos en beta)
                for w in g.p(v):
                    if w == c:
                        continue
                    ew = g.el(w)
                    if ew == "O":
                        tipos.append("CH2O")
                    elif ew == "S":
                        tipos.append("CH2SO3" if g.sulfonilo(w) else "CH2S")
                    elif ew == "N":
                        if any(g.el(x) == "O" for x in g.p(w)) or g.at[w]["carga"] > 0 and not g.hs(w):
                            tipos.append("CH2NO")
                        elif not any(g.carbonilo(x) for x in g.p(w) if x != v) and not g.aromatico(w):
                            tipos.append("CH2N")
                        else:
                            tipos.append("CH2NO")  # N de amida o sulfonamida
                    elif ew == "C":
                        k = g.carbonilo(w)
                        if k == "CONR":
                            tipos.append("CH2CONR")
                        elif k in ("COOR", "COOH", "COR", "CHO"):
                            tipos.append("CH2COOR")
                        elif g.aromatico(w):
                            tipos.append("CH2AR")
        elif e == "O":
            tipos.append("CH2O")  # N-C-O
        elif e == "S":
            tipos.append("SO2" if g.sulfonilo(v) else "CH2S")
        elif e == "N":
            tipos.append("CH2N")
    nf = sum(1 for v in g.p(c) if g.el(v) == "F")
    if nf:
        tipos.append({1: "CH2F", 2: "CHF2"}.get(nf, "CF3"))
    return tipos


def _es_amina(g, n, sobran=0):
    """N de amina sp3: sus vecinos son C saturados no aromáticos o H (no amida, anilina, sulfonamida, hidrazina...).
    sobran = H de más (un amonio del CCD: se mira como la amina que sería sin uno)"""
    if g.el(n) != "N" or g.at[n]["aromatico"] or g.dobles(n):
        return False
    p = g.p(n)
    if len(p) + len(g.hs(n)) != 3 + sobran or not p:
        return False
    return all(g.el(v) == "C" and not g.aromatico(v) and not g.dobles(v) for v in p)


def _pka_amina(g, n):
    p = g.p(n)
    base = BASE_AMINA[min(3, len(p))]
    if any(len(r) == 3 for r in g.anillos_de(n)):
        base -= 3.0  # aziridina 8,0
    deltas = []
    for c in p:
        tipos = _grupos_alfa(g, c, n)
        # un arilo en el C de una alfa-aminoamida pesa menos (la fenilglicinamida de la ampicilina, 7,3: salía 7,0)
        deltas += [-1.0 if t == "AR" and "CONR" in tipos else DELTA_ALFA[t] for t in tipos]
        for v in g.p(c):  # en gamma: los grupos de los C beta
            if v == n or g.el(v) != "C" or g.aromatico(v) or g.dobles(v):
                continue
            tipos = _grupos_alfa(g, v, c)
            deltas += [0.4 * DELTA_ALFA[t] * 0.5 for t in tipos if t in ("CH2O", "CH2N", "CH2S", "CH2SO3", "CONR",
                                                                         "COOR", "COR", "CN", "CF3", "SO2", "CH2NO")]
            deltas += [0.4 * DELTA_ALFA[t] for t in tipos if t in ("CONR", "COOR", "COR", "CN", "CF3", "CHF2", "AR",
                                                                   "HETAR")]
    deltas.sort()
    return base + sum(x * (0.7 ** i) for i, x in enumerate(deltas))


def _sistemas_amidina(g):
    """[(C, [N...])]: cada C no aromático con >= 2 N y un C=N a uno de ellos (o un N+ del CCD), sin C=O"""
    res = []
    for c in g.pesados:
        if g.el(c) != "C" or g.aromatico(c) or g.at[c]["carga"] != 0:
            continue
        ns = [v for v in g.p(c) if g.el(v) == "N"]
        if len(ns) < 2:
            continue
        if not any(g.o(c, v) == 2 for v in ns) and not any(g.at[v]["carga"] > 0 for v in ns):
            continue
        if any(g.el(v) in ("O", "S") and g.o(c, v) == 2 for v in g.p(c)):
            continue
        res.append((c, ns))
    return res


def _pka_amidina(g, c, ns):
    """(pKa, qué es) de una amidina o guanidina por lo que llevan sus N (pKa del ácido conjugado: Caine, Dardonville y
    Popelier 2018, ACS Omega 3:3835)"""
    guanidina = len(ns) >= 3
    pka, que = (13.6, "guanidine") if guanidina else (12.0, "amidine")
    for n in ns:
        for v in g.p(n):
            if v == c:
                continue
            e = g.el(v)
            if e == "N" and any(g.el(w) == "O" for w in g.p(v)):
                return -1.0, "nitroguanidine or nitroimine"
            if e == "C" and any(g.o(v, w) == 3 for w in g.p(v)):
                return -0.4, "cyanoguanidine or cyanoamidine"
            if e == "S" and g.sulfonilo(v):
                return 0.0, "sulfonyl amidine or guanidine"
            if e == "O":
                if not guanidina:
                    return 4.8, "amidoxime (pKa 4.8-5.8, Mehio 2015)"
                pka, que = min(pka, 7.96 if g.hs(v) else 7.46), "N-hydroxyguanidine"
            if e == "C" and g.carbonilo(v):
                if any(c in r and v in r for r in g.anillos):  # el C=O en el anillo de la amidina (creatinina 4,8,
                    return 4.0, "cyclic acylguanidine" if guanidina else "cyclic acylamidine"  # las guaninas)
                if not guanidina:
                    return 4.0, "N-acylamidine"
                resto = [w for w in g.p(v) if w != n and g.el(w) == "C"]
                # acetilguanidina 8,23, benzoilguanidina 6,98, amilorida 8,7
                pka, que = min(pka, 7.5 if resto and g.aromatico(resto[0]) else 8.2), "acylguanidine"
            if e == "C" and g.aromatico(v):
                if g.heteroaromatico(v):
                    pka, que = min(pka, 6.8), f"N-heteroaryl {que}"  # famotidina 6,78
                elif pka > (10.8 if guanidina else 9.5):
                    pka, que = (10.8 if guanidina else 9.5), f"N-aryl {que}"
            if e == "N" and any(g.o(v, w) == 2 for w in g.p(v)):
                pka, que = min(pka, 8.1), "amidinohydrazone"  # guanabenz 8,1
    return pka, que


def _tipo_sustituyente(g, a, x, sin_h=()):
    """El tipo (clave de SIGMA) del sustituyente x del átomo a de un anillo (sin_h: los O que ya perdieron su H)"""
    e = g.el(x)
    if e == "N":
        if sum(1 for w in g.p(x) if g.el(w) == "O") >= 2:
            return "NO2"
        if g.at[x]["carga"] > 0:
            return "N+"
        if any(g.carbonilo(w) or g.sulfonilo(w) for w in g.p(x) if w != a):
            return "AR"  # acilamino: ~0
        return "NR"
    if e == "C":
        if any(g.o(x, w) == 3 for w in g.p(x)):
            return "CN"
        k = g.carbonilo(x)
        if k:
            return k
        if sum(1 for w in g.p(x) if g.el(w) == "F") >= 2:
            return "CF3"
        if g.aromatico(x):
            return "AR"
        for y in g.p(x):  # C=C con un aceptor (C=O, C#N) al otro lado
            if y != a and g.el(y) == "C" and g.o(x, y) == 2 and not g.aromatico(y):
                k = [g.carbonilo(w) for w in g.p(y) if w != x]
                if any(t in ("COO-", "COOH") for t in k):
                    return "VCOO"
                if any(k) or any(g.o(y, w) == 3 for w in g.p(y)) or any(
                        g.el(w) == "C" and any(g.o(w, z) == 3 for z in g.p(w)) for w in g.p(y) if w != x):
                    return "VACC"
        return "ALK"
    if e == "S":
        return "SO2" if g.sulfonilo(x) else "ALK"
    if e == "O":
        if x in sin_h:
            return "O-"
        if g.hs(x):
            return "OH"
        return "OAR" if any(g.aromatico(w) for w in g.p(x) if w != a) else "OR"
    if e in ("F", "CL", "BR", "I"):
        return e
    return None


def _pka_fenol(g, c, anillo, sin_h=()):
    """pKa del fenol del C c del anillo (en el orden en que se recorre) por sus sustituyentes -> (pKa, [qué])"""
    i = anillo.index(c)
    sigma, que = 0.0, []
    for k, a in enumerate(anillo):
        if a == c:
            continue
        pos = min((k - i) % 6, (i - k) % 6) - 1  # 0 orto, 1 meta, 2 para
        for x in g.p(a):
            t = None if x in anillo else _tipo_sustituyente(g, a, x, sin_h)
            if t in SIGMA:
                sigma += SIGMA[t][pos]
                if abs(SIGMA[t][pos]) >= 0.3:
                    que.append(f"{'omp'[pos]}-{NOMBRE_SUSTITUYENTE.get(t, t)}")
    return 9.92 - 2.23 * sigma, que


def _sin_hidrogenos(mol, hs):
    """Copia de la molécula sin esos H (y su pesado con una carga menos)"""
    hs = set(hs)
    atomos = {n: dict(a) for n, a in mol["atomos"].items() if n not in hs}
    for h in hs:
        for v in mol["vecinos"][h]:
            atomos[v]["carga"] -= 1
    return dict(mol, atomos=atomos, orden=[n for n in mol["orden"] if n not in hs],
                enlaces=[b for b in mol["enlaces"] if b[0] not in hs and b[1] not in hs],
                vecinos={n: [v for v in vs if v not in hs] for n, vs in mol["vecinos"].items() if n not in hs})


# Lo más que admite cada elemento (la suma de los órdenes de sus enlaces, con los H) neutro, y cómo cambia con la carga
VALENCIA_MAX = {"C": 4, "N": 3, "O": 2, "S": 6, "P": 5, "B": 3, "SE": 6, "F": 1, "CL": 1, "BR": 1, "I": 1}


def valencias_de_mas(mol):
    """[nota] de los pesados del CCD con más enlaces de los que les tocan con su carga (los órdenes y los H, sin los
    enlaces a un metal): un H de más en el CCD, que irían a los parámetros (FO9, la famotidina, trae dos). N, O, P y S:
    base + carga; C: base - |carga|; B: base - carga"""
    g = _Grafo(mol)
    res = []
    for n in g.pesados:
        el, q = g.el(n), g.at[n]["carga"]
        if el not in VALENCIA_MAX or el in METALES_DENTRO:
            continue
        maximo = VALENCIA_MAX[el] + (q if el in ("N", "O", "P", "S", "SE") else -abs(q) if el == "C" else
                                     -q if el == "B" else 0)
        suma = sum(g.o(n, v) for v in g.p(n) if g.el(v) not in METALES_DENTRO) + len(g.hs(n))
        if suma > maximo:
            res.append(f"{n} ({el}{f'{q:+d}' if q else ''}) has {suma} bonds counting its {len(g.hs(n))} H in the CCD, "
                       f"and at most {maximo} with that charge: the CCD may have an H too many, which the parameters "
                       "would carry. Check the H of the CCD of this ligand")
    return res


def protonar(mol, metal=(), _sin_cation=False, neutros=(), ph=PH):
    """Estado a pH ph (el del review; PH 7 por defecto) por grupos funcionales, con su pKa estimado, a partir del
    del CCD (que suele estar neutro, con
    todos sus H) -> {"quitar": [H], "poner": [átomos a los que se pone un H], "carga", "metal", "carga_ccd",
    "motivos", "notas"}. metal = los átomos unidos a un metal ({nombre: elemento del metal}, o sus nombres): una amina
    no se protona (el N de la SAM al Fe único de un radical SAM: SAM neutra), un tiol, una sulfonamida, un hidroxamato
    o un enol pierden su H (el captopril y la acetazolamida unidos al Zn2+, la tetraciclina al Mg2+), un fenol también
    salvo en Mg2+ o Ca2+ (BLANDOS: por su pKa), y el H de un N aromático unido pasa al otro N del anillo. "opcionales"
    (solo si hay): los O de un hidroxamato unido al metal, que se propone anión y podría ser neutro (en las HDAC);
    neutros: los que se quedan con su H (X = bcc charge=<n> en [parameters])"""
    g = _Grafo(mol)
    at = g.at
    quitar, poner, motivos, notas = [], [], [], []
    opcionales = []  # los hidroxamatos unidos al metal: anión o neutro, lo decide el usuario
    de_mas = [] if _sin_cation else valencias_de_mas(mol)
    metal = dict(metal) if isinstance(metal, dict) else {n: None for n in metal}  # {átomo: elemento del metal}
    # Un N de un anillo aromático que el CCD trae +1 con su H (imidazolio, piridinio, adeninio): se decide como si
    # viniera sin él, con las reglas de las bases heteroaromáticas de abajo. Antes, otras más sencillas para el +1:
    # el 2-aminoimidazol salía +1 dibujado neutro (pKa 8,5) y 0 dibujado +1 (6,95, el imidazol), y una adenina N1-H+
    # o una dianilinopirimidina protonada se quedaban +1
    cationes = {} if _sin_cation else {
        n: g.hs(n)[0] for n in g.pesados if g.el(n) == "N" and at[n]["carga"] == 1 and g.hs(n) and g.aromatico(n)
        and n not in metal and not any(at[v]["carga"] < 0 for v in g.p(n))}
    if cationes:
        r = protonar(_sin_hidrogenos(mol, cationes.values()), metal, _sin_cation=True, neutros=neutros, ph=ph)
        quitar = r["quitar"] + [h for n, h in cationes.items() if n not in r["poner"]]
        poner = [n for n in r["poner"] if n not in cationes]
        motivos = [m + (" (the CCD draws it +1)" if any(f"({n}," in m for n in cationes) else "")
                   for m in r["motivos"]]
        motivos += [f"the +1 of the CCD on {n} removed (decided as the ring without it)" for n in cationes
                    if n not in r["poner"]]
        carga_ccd = sum(at[n]["carga"] for n in mol["orden"])
        return dict(r, quitar=quitar, poner=poner, carga=carga_ccd - len(quitar) + len(poner), carga_ccd=carga_ccd,
                    motivos=motivos, notas=de_mas + r["notas"])

    def borde(texto, pka):
        if abs(pka - ph) < BORDE:
            notas.append(f"{texto}: pKa ~{pka:.1f}, borderline at pH {ph:g} (the other state is >= 9 %)")

    def desprotona(n, texto, pka):
        h = [x for x in g.hs(n) if x not in quitar]
        if not h:
            return
        quitar.append(h[0])
        motivos.append(f"-1 {texto} ({n}, pKa ~{pka:g})")
        if n not in metal:  # unido al metal es el anión, esté donde esté su pKa
            borde(f"{texto} {n}", pka)

    # Ácidos de siempre: O-H unido a P/S/As (fosfatos, fosfonatos, sulfonatos) o a un C con un =O (carboxílico)
    acidos = {}
    for n in mol["orden"]:
        if g.el(n) != "O" or at[n]["carga"] != 0 or len(g.hs(n)) != 1 or len(g.p(n)) != 1:
            continue
        x = g.p(n)[0]
        if g.el(x) in ACIDOS_P:
            acidos.setdefault({"P": "phosphate", "S": "sulfonate", "AS": "arsenate"}[g.el(x)], []).append(n)
        elif g.el(x) == "C" and any(g.el(o) == "O" and g.o(x, o) == 2 for o in g.p(x)):
            # el ácido carbónico (un C con solo O) pierde un H (pKa 6,35) y el bicarbonato ya no (10,3): el BCT del
            # CCD (-1) salía -2, el carbonato
            if all(g.el(o) == "O" for o in g.p(x)) and any(
                    at[o]["carga"] < 0 or o in acidos.get("carboxylate", []) for o in g.p(x) if o != n):
                continue
            acidos.setdefault("carboxylate", []).append(n)
    # Dos fosforilos terminales unidos por un átomo (pirofosfato P-O-P, bisfosfonato P-C-P, imidodifosfato): su 4º
    # pKa es 9-11 (pirofosfato 9,4, alendronato ~11), así que uno se queda con su H: 3- el par. Cuentan los O- que ya
    # tiene el CCD (el POP viene -2 con dos OH, y salía -4)
    fosfato = acidos.get("phosphate", [])

    def acidos_p(x):
        return [o for o in g.p(x) if o in fosfato or (g.el(o) == "O" and at[o]["carga"] < 0 and len(g.p(o)) == 1)]
    en_par = set()
    for x in g.pesados:
        if g.el(x) != "P" or x in en_par or len(acidos_p(x)) != 2:
            continue
        for puente in g.p(x):
            if g.el(puente) not in ("C", "O", "N") or puente in acidos_p(x):
                continue
            y = next((y for y in g.p(puente) if y != x and g.el(y) == "P" and y not in en_par
                      and len(acidos_p(y)) == 2), None)
            if y is None:
                continue
            en_par.update((x, y))
            con_h = [o for o in acidos_p(y) + acidos_p(x) if o in fosfato]
            if con_h:  # los cuatro O quedarían -1
                fosfato.remove(con_h[0])
                notas.append(f"{x}-{puente}-{y}: two terminal phosphoryl groups on one atom (a pyrophosphate or a "
                             f"bisphosphonate), whose 4th pKa is 9-11: {con_h[0]} keeps its H (3- for the pair)")
            elif not any(m in metal for m in acidos_p(x) + acidos_p(y)):
                # el CCD los trae los cuatro O- (el alendronato, AHD): se le devuelve el H a uno (antes -3, es -2)
                poner.append(acidos_p(y)[0])
                motivos.append(f"+1 H on {acidos_p(y)[0]} (two terminal phosphoryl groups on one atom: the 4th pKa "
                               "is 9-11, 3- for the pair)")
            break
    for grupo, oxs in acidos.items():
        for o in oxs:
            quitar.append(g.hs(o)[0])
        if oxs:
            motivos.append(f"-{len(oxs)} {grupo} ({' '.join(oxs)})")
    for x in g.pesados:  # fosfato terminal (AMP, el gamma del ATP, el de PLP): 2º pKa ~6,5
        if g.el(x) == "P" and x not in en_par and len([o for o in g.p(x) if o in fosfato]) == 2:
            puentes = [v for v in g.p(x) if v not in fosfato and len(g.p(v)) == 2]
            if len(puentes) == 1 and g.el(puentes[0]) == "O":
                notas.append(f"terminal phosphate on {x}: its 2nd pKa is ~6.5, taken as 2-")
            elif len(puentes) == 1 and g.el(puentes[0]) in ("C", "N") and any(
                    g.el(w) == "P" for w in g.p(puentes[0]) if w != x):
                notas.append(f"terminal P {x} bridged by {g.el(puentes[0])} (a beta,gamma-methylene or imido analog): its "
                             "2nd pKa is 7.7-8.4 (Yount 1971), so 3- in water at pH 7. Taken as 2- (4- for the analog), "
                             "as when it binds Mg2+ like ATP or GTP")

    hechos = set()
    # 3-hidroxipiridina con un C en el 4 (PLP, PMP y sus aldiminas): a pH 7, el zwitterión (N1-H+, O3-; Metzler)
    zwitter = set()
    for r in g.anillos:
        if len(r) != 6 or not g.aromatico_anillo(r) or sum(1 for x in r if g.el(x) == "N") != 1:
            continue
        n1 = next(x for x in r if g.el(x) == "N")
        if at[n1]["carga"] or g.hs(n1) or len(g.p(n1)) != 2:
            continue
        for c3 in (x for x in r if g.distancia(n1, x) == 2 and g.el(x) == "C"):
            o3 = next((v for v in g.p(c3) if g.el(v) == "O" and len(g.p(v)) == 1 and g.hs(v)
                       and not any(hh in quitar for hh in g.hs(v))), None)
            c4 = next((x for x in g.p(c3) if x in r and g.distancia(n1, x) == 3), None)
            if not o3 or not c4 or not any(g.el(v) == "C" and v not in r and (
                    g.carbonilo(v) or any(g.el(w) == "N" for w in g.p(v))) for v in g.p(c4)):
                continue
            quitar.append(g.hs(o3)[0])
            poner.append(n1)
            zwitter.add(n1)
            hechos.add(o3)
            motivos.append(f"PLP-like zwitterion (H on {n1}, {o3}-)")
            break

    # Ácidos que antes no se miraban
    fenoles = []
    for n in g.pesados:
        e, h, p = g.el(n), g.hs(n), g.p(n)
        if not h or at[n]["carga"] != 0 or n in hechos:
            continue
        if e == "N":
            tetrazol = [r for r in g.anillos_de(n) if len(r) == 5 and sum(1 for x in r if g.el(x) == "N") >= 4]
            if tetrazol:
                desprotona(n, "tetrazole", 4.9)
                hechos.update(tetrazol[0])
                continue
            sulf = [v for v in p if g.sulfonilo(v)]
            acil = [v for v in p if g.carbonilo(v)]
            if len(p) == 2 and sulf and (acil or len(sulf) == 2):
                desprotona(n, "N-acylsulfonamide (or a sulfonylurea or saccharin)", 4.0)
                continue
            if len(p) == 2 and sulf:
                ar = [v for v in p if v not in sulf and g.aromatico(v)]
                if ar:
                    rs = [r for r in g.anillos_de(ar[0]) if g.aromatico_anillo(r)]
                    het = max((sum(1 for x in r if g.el(x) in ("N", "O", "S")) for r in rs), default=0)
                    t = min((len(r) for r in rs), default=0)
                    sustituido = any(g.el(w) == "C" and not g.aromatico(w) for r in rs for x in r for w in g.p(x)
                                     if w not in r and x != ar[0] and g.el(x) == "C")
                    # azol ácido: dos N en el anillo (tiadiazol, triazol) o un N unido a un O (isoxazol: sulfametoxazol
                    # 5,7). El tiazol y el oxazol no (sulfatiazol 7,1, sulfamoxol 7,4: antes salían -1)
                    azol = any(len(r) == 5 and (sum(1 for x in r if g.el(x) == "N") >= 2 or any(
                        g.el(x) == "N" and any(g.el(v) == "O" and v in r for v in g.p(x)) for x in r)) for r in rs)
                    if het >= 2 and t == 5 and azol:
                        desprotona(n, "N-azolyl sulfonamide", 5.7)  # sulfametoxazol
                    elif het >= 2 and t == 6 and not sustituido:
                        desprotona(n, "N-diazinyl sulfonamide", 6.4)  # sulfadiazina
                    elif het >= 1:
                        notas.append(f"N-heteroaryl sulfonamide {n} (sulfapyridine 8.4, sulfathiazole 7.1, "
                                     "sulfamethazine 7.4): kept neutral, check it")
                    continue
            if len(p) == 1 and len(h) == 2 and sulf:
                c = [v for v in g.p(sulf[0]) if g.el(v) == "C"]
                azol = c and g.aromatico(c[0]) and any(
                    len(r) == 5 and sum(1 for x in r if g.el(x) in ("N", "O", "S")) >= 2
                    for r in g.anillos_de(c[0]) if g.aromatico_anillo(r))
                if n in metal:
                    desprotona(n, "sulfonamide bound to the metal", 7.2 if azol else 10.0)
                elif azol:
                    notas.append(f"heteroaryl sulfonamide {n} (acetazolamide 7.2): kept neutral (bound to a Zn2+ it is "
                                 "the anion)")
                continue
            # 2,4-tiazolidindiona o rodanina (glitazonas 6,1-6,8)
            if len(p) == 2 and all(g.carbonilo(v) for v in p) and any(
                    g.el(w) == "S" and w in r for r in g.anillos_de(n) if len(r) == 5 for v in p for w in g.p(v)):
                desprotona(n, "thiazolidinedione", 6.4)
                continue
            # ácido úrico: el N3-H entre el C2=O y el C4 de la fusión con el imidazolona (5,4)
            seis = [r for r in g.anillos_de(n) if len(r) == 6]
            if len(p) == 2 and seis and any(g.carbonilo(v) == "CONR" for v in p):
                c4 = [v for v in p if not g.carbonilo(v) and any(
                    len(r) == 5 and any(g.carbonilo(x) == "CONR" for x in r) for r in g.anillos_de(v))]
                if c4 and any(len(set(r) & set(seis[0])) == 2 for r in g.anillos_de(c4[0]) if len(r) == 5):
                    desprotona(n, "uric acid N3", 5.4)
                    continue
        if e == "O" and len(p) == 1:
            c = p[0]
            if g.el(c) == "C" and not g.carbonilo(c):
                anillo = g.benceno(c)
                if anillo:
                    fenoles.append((n, c, anillo))  # abajo, de uno en uno (los catecoles)
                    continue
                # ácido vinílogo cíclico: HO-C1=C2-C3(=O) con C1 y C3 en un anillo (4-hidroxicumarina, ácido
                # tetrónico, ascórbico, el enol de una 1,3-ciclohexanodiona: 4-5,5). De cadena, 8-11, salvo con otro
                # aceptor en el C2 (un C#N o un segundo C=O: la teriflunomida, 3,1). Unido a un metal, el anión (un
                # beta-dicetonato: la tetraciclina en el Mg2+)
                for c2 in g.p(c):
                    if g.o(c, c2) != 2 or g.el(c2) != "C":
                        continue
                    c3 = next((x for x in g.p(c2) if x != c and g.carbonilo(x)), None)
                    if c3:
                        otro = any(x not in (c, c3) and (g.carbonilo(x) or any(g.o(x, w) == 3 for w in g.p(x)))
                                   for x in g.p(c2))
                        if any(c in r and c3 in r for r in g.anillos):
                            desprotona(n, "cyclic vinylogous acid (the enol of a 1,3-dicarbonyl)", 4.5)
                        elif otro:
                            desprotona(n, "enol of a 2-cyano or 2-acyl 1,3-dicarbonyl", 3.1)
                        elif n in metal:
                            desprotona(n, "enol of a 1,3-dicarbonyl bound to the metal", 9.0)
                        else:
                            notas.append(f"acyclic enol {n} of a 1,3-dicarbonyl (pKa 8-11): kept neutral")
                        break
            if g.el(c) == "N" and any(g.carbonilo(w) for w in g.p(c)):  # ácido hidroxámico
                if n in metal and n in neutros:
                    opcionales.append(n)
                    motivos.append(f"hydroxamic acid bound to the metal kept neutral ({n}, charge= in [parameters])")
                elif n in metal:
                    opcionales.append(n)
                    desprotona(n, "hydroxamic acid bound to the metal", 9.0)
                    notas.append(f"hydroxamate {n} bound to the metal taken as the anion (usual in MMPs and urease. In "
                                 "HDACs the neutral form is also proposed, Wu 2011: charge= one more in [parameters] "
                                 "builds it)")
                else:
                    notas.append(f"hydroxamic acid {n} (pKa 8.8-9.4): kept neutral (bound to a metal it is usually "
                                 "the anion)")
        if e == "S" and len(p) == 1:
            if n in metal:
                desprotona(n, "thiol bound to the metal", 8.5)
            elif g.aromatico(p[0]):
                notas.append(f"aryl thiol {n} (thiophenol 6.6, heteroaryl thiols are usually thiones): kept neutral, "
                             "check it")

    # Ácidos de C-H: un CH2/CH de un anillo entre dos C=O del anillo (el barbitúrico 4,0, una 1,3-diona, el dicumarol
    # dibujado como dicetona): su enolato sería lo mayoritario, y la receta no quita H de un C
    for c in g.pesados:
        if g.el(c) == "C" and g.hs(c) and not g.dobles(c) and sum(
                1 for v in g.p(c) if g.carbonilo(v) and any(c in r and v in r for r in g.anillos)) >= 2:
            notas.append(f"C-H acid {c} between two C=O of a ring (barbituric acid 4.0, 1,3-diones ~5): its enolate "
                         "can be the majority at pH 7, and makep does not take an H from a C. Check it")

    # Fenoles, de uno en uno y el más ácido primero: el O- de uno ya desprotonado sube el pKa de los otros del anillo
    # (catecol 9,4 / 12,8: antes el 3,5-dinitrocatecol salía -2). Unido a un metal, el anión (salvo en Mg2+ o Ca2+)
    sin_h = set()
    while fenoles:
        calc = sorted((_pka_fenol(g, c, anillo, sin_h), n, c, anillo) for n, c, anillo in fenoles)
        (pka, que), n, c, anillo = calc[0]
        fenoles = [x for x in fenoles if x[0] != n]
        texto = "phenol" + (f" with {' '.join(que)}" if que else "")
        if n in metal and metal[n] not in BLANDOS:
            desprotona(n, "phenol bound to the metal", round(pka, 1))
            sin_h.add(n)
        elif pka <= ph:
            desprotona(n, texto, round(pka, 1))
            sin_h.add(n)
        elif n in metal:
            notas.append(f"phenol {n} bound to a {metal[n][0] + metal[n][1:].lower()}2+ kept neutral by its pKa "
                         f"(~{pka:.1f}): bound to Fe3+, Cu2+ or Zn2+ it would be the phenolate")
        else:
            borde(f"{texto} {n} kept neutral", pka)

    # Bases: los N con +1 y H del CCD se vuelven a decidir (amonio; los aromáticos, arriba)
    for n in g.pesados:
        if g.el(n) != "N" or at[n]["carga"] != 1 or not g.hs(n) or any(at[v]["carga"] < 0 for v in g.p(n)):
            continue
        if n in metal:  # su par es del metal: sin el H del CCD (antes el NH3+ del GTT se quedaba)
            quitar.append(g.hs(n)[0])
            motivos.append(f"the +1 of the CCD on {n} removed: bound to a metal")
            continue
        pka = None
        # los N aromáticos +1 del CCD ya se han decidido arriba (cationes), como si vinieran sin el H
        if _es_amina(g, n, sobran=1):
            pka = _pka_amina(g, n)  # un amonio del CCD (el MES)
        if pka is None:
            continue
        if pka < ph:
            quitar.append(g.hs(n)[0])
            motivos.append(f"the +1 of the CCD on {n} removed (pKa ~{pka:.1f})")
        borde(f"base {n}", pka)

    # Aminas (al final: lo que baja cada una las ya protonadas)
    aminas = []
    for n in g.pesados:
        if at[n]["carga"] == 0 and _es_amina(g, n):
            if n in metal:
                motivos.append(f"amine {n} bound to a metal: neutral")
                continue
            aminas.append((n, _pka_amina(g, n)))
    # Amidinas y guanidinas: un +1 por sistema conjugado (una biguanida, uno)
    sistemas = dict(_sistemas_amidina(g))
    usados = set()
    for c in sistemas:
        if c in usados:
            continue
        grupo, pila = {c}, [c]
        while pila:  # biguanida: C-N-C, los dos C de amidina
            x = pila.pop()
            for c2, ns2 in sistemas.items():
                if c2 not in grupo and any(v in ns2 for v in sistemas[x]):
                    grupo.add(c2)
                    pila.append(c2)
        usados |= grupo
        pka, que = max(_pka_amidina(g, x, sistemas[x]) for x in grupo)
        if len(grupo) > 1:
            pka, que = min(pka, 11.5), "biguanide"  # un +1: 11,5-12,4, el 2º 2,8
        ns = [v for x in grupo for v in sistemas[x]]
        if any(at[v]["carga"] > 0 for v in ns):  # ya protonada en el CCD (Arg): fuera si no es básica
            if pka < ph:
                n = next(v for v in ns if at[v]["carga"] > 0 and g.hs(v))
                quitar.append(g.hs(n)[0])
                motivos.append(f"the +1 of the CCD on {n} removed ({que}, pKa ~{pka:g})")
            continue
        n = next(v for x in grupo for v in sistemas[x] if g.o(x, v) == 2)
        if pka >= ph:
            poner.append(n)
            motivos.append(f"+1 {que} ({n}, pKa ~{pka:g})")
            borde(f"{que} {n}", pka)
        elif abs(pka - ph) < BORDE:
            borde(f"{que} {n} kept neutral", pka)
        elif not que.startswith("cyclic"):  # una guanina sin la marca aromática del CCD: nada que decir
            notas.append(f"{que} {n} (pKa ~{pka:g}): kept neutral")
    # Bases heteroaromáticas: anillo N en para de un amino (4-aminopiridina, tacrina, cloroquina), 2,4-
    # diaminopirimidina (trimetoprim), 2-aminoimidazol; notas de los imidazoles y las 2-aminopiridinas
    for r in g.anillos:
        if not g.aromatico_anillo(r):
            continue
        ns = [x for x in r if g.el(x) == "N" and not g.hs(x) and len(g.p(x)) == 2 and at[x]["carga"] == 0
              and x not in poner and x not in metal]
        if not ns or any(g.el(x) == "N" and at[x]["carga"] > 0 for x in r):  # N-óxido o N+ en el anillo
            continue
        amino = [(x, w) for x in r for w in g.p(x) if w not in r and g.el(w) == "N" and not g.aromatico(w)
                 and not g.dobles(w) and not any(g.carbonilo(v) or g.sulfonilo(v) for v in g.p(w))
                 and not any(g.el(v) in ("O", "N") for v in g.p(w) if v != x)]
        n_anillo = [x for x in r if g.el(x) == "N"]
        if len(r) == 6:
            # un C=O, C#N, nitro o sulfonilo en el anillo le quita basicidad (el éster del 2N9)
            atraen = any(_tipo_sustituyente(g, x, w) in ("CHO", "COR", "COOR", "COOH", "CONR", "CN", "NO2", "SO2")
                         for x in r for w in g.p(x) if w not in r)
            for n in ns:
                para = [w for x, w in amino if g.distancia(n, x) == 3]
                orto = [w for x, w in amino if g.distancia(n, x) == 1]
                if len(n_anillo) == 1 and para:
                    arilo = any(g.aromatico(v) for w in para for v in g.p(w) if v not in r)
                    if arilo or atraen:  # amodiaquina 7,1 (4-anilino), el 2N9 con su éster
                        que = "an N-aryl amino" if arilo else "an acceptor on the ring"
                        notas.append(f"4-aminopyridine-like ring N {n} with {que} (pKa ~7): kept neutral, check it")
                    else:
                        poner.append(n)
                        motivos.append(f"+1 4-aminopyridine-like ring N ({n}, pKa ~9)")
                    break
                if len(n_anillo) == 2 and orto and para and not any(g.distancia(n, x) == 1 for x in n_anillo):
                    fusion = any(len(set(r2) & set(r)) == 2 and any(g.el(y) == "N" for y in r2 if y not in r)
                                 for r2 in g.anillos if r2 is not r)
                    # un amino con un arilo (2,4-dianilinopirimidinas: el ceritinib y el brigatinib, pKa 4-5; la
                    # aminotiazol del dasatinib) no da la basicidad del trimetoprim: antes +1 aquí y otro +1 en la amina
                    arilo = [w for w in orto + para if any(g.aromatico(v) for v in g.p(w) if v not in r)]
                    if arilo:
                        notas.append(f"2,4-diaminopyrimidine-like N {n} with an N-aryl amino (pKa ~4-5): kept neutral")
                    elif fusion:
                        notas.append(f"2,4-diaminopteridine-like N {n} (methotrexate N1 5.7): kept neutral (bound to "
                                     "DHFR it is protonated, Cocco 1983)")
                    else:
                        poner.append(n)
                        motivos.append(f"+1 2,4-diaminopyrimidine N1 ({n}, pKa ~7.1)")
                        borde(f"2,4-diaminopyrimidine {n}", 7.1)
                    break
                if len(n_anillo) == 1 and orto:
                    borde(f"2-aminopyridine-like N {n} kept neutral", 6.86)
        elif len(r) == 5 and len(n_anillo) == 2 and g.distancia(*n_anillo) == 2 \
                and not any(g.el(x) in ("O", "S") for x in r):
            n = ns[0]
            c2 = next((x for x in r if g.el(x) == "C" and all(v in g.p(x) for v in n_anillo)), None)
            fusionado = any(len(set(r2) & set(r)) == 2 for r2 in g.anillos if r2 is not r)
            if any(x == c2 for x, w in amino):
                pka = 7.5 if fusionado else 8.5
                poner.append(n)
                motivos.append(f"+1 2-aminoimidazole-like ({n}, pKa ~{pka:g})")
                borde(f"2-aminoimidazole {n}", pka)
            elif not fusionado and not any(g.carbonilo(w) for x in r for w in g.p(x)):
                notas.append(f"imidazole N {n} (pKa 6-7.5): kept neutral, check it")
    # los cationes que ya hay (no el N1-H+ de un zwitterión, que tiene su O- al lado, ni un O al que se devuelve su H)
    cargadas = [x for x in poner if x not in zwitter and g.el(x) == "N"]
    for n, pka in sorted(aminas, key=lambda t: -t[1]):
        efectivo = pka + sum(REPULSION.get(g.distancia(n, m, 6), 0.0) for m in cargadas)
        if efectivo >= ph:
            poner.append(n)
            cargadas.append(n)
            motivos.append(f"+1 amine ({n}, pKa ~{efectivo:.1f})")
            borde(f"amine {n}", efectivo)
        elif abs(efectivo - ph) < BORDE:
            borde(f"amine {n} kept neutral", efectivo)
        else:
            notas.append(f"amine {n} (pKa ~{efectivo:.1f}): kept neutral")
    # N aromático unido al metal con su H en el CCD: el H pasa al otro N del anillo (el tautómero)
    def con_h(x):
        return [hh for hh in g.hs(x) if hh not in quitar] or x in poner
    for n in sorted(metal):
        if n not in at or g.el(n) != "N" or not g.aromatico(n) or not con_h(n) or n in poner:
            continue
        otro = next((x for r in g.anillos_de(n) if g.aromatico_anillo(r) for x in r if x != n and g.el(x) == "N"
                     and not con_h(x) and len(g.p(x)) == 2 and x not in metal), None)
        quitar.append(g.hs(n)[0])
        if otro:
            vuelve = [hh for hh in g.hs(otro) if hh in quitar]
            if vuelve:  # el del CCD (un imidazolio) se queda en el otro N
                quitar.remove(vuelve[0])
            else:
                poner.append(otro)
            motivos.append(f"H of {n} (bound to the metal) on {otro}")
        else:
            motivos.append(f"-1 {n} bound to the metal")
    carga_ccd = sum(at[n]["carga"] for n in mol["orden"])
    res = {"quitar": quitar, "poner": poner, "carga": carga_ccd - len(quitar) + len(poner), "metal": sorted(metal),
           "carga_ccd": carga_ccd, "motivos": motivos, "notas": de_mas + notas}
    if opcionales:
        res["opcionales"] = opcionales
    return res


def nombres_h_nuevos(mol, receta):
    """{átomo: nombre del H que se le pone} sin repetir nombres del CCD (H<átomo>, H<átomo>1...)"""
    usados = set(mol["orden"])
    res = {}
    for n in receta["poner"]:
        base = ("H" + n)[:4]
        nombre, k = base, 1
        while nombre in usados:
            nombre = (("H" + n)[:3] + str(k))[:4]
            k += 1
        usados.add(nombre)
        res[n] = nombre
    return res


# ------------------------------------------------------------------------------------------------ geometría
def _resta(u, v):
    return [u[0] - v[0], u[1] - v[1], u[2] - v[2]]


def _norma(u):
    n = math.sqrt(u[0] ** 2 + u[1] ** 2 + u[2] ** 2)
    return [u[0] / n, u[1] / n, u[2] / n] if n > 1e-8 else None


def _cruz(u, v):
    return [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]


def _punto(u, v):
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]


def _marco(a, b, c):
    """Base ortonormal en a: e1 hacia b, e2 en el plano abc, e3 = e1 x e2 (None si están alineados)"""
    e1 = _norma(_resta(b, a))
    if e1 is None:
        return None
    w = _resta(c, a)
    e2 = _norma([w[i] - _punto(w, e1) * e1[i] for i in range(3)])
    if e2 is None:
        return None
    return e1, e2, _cruz(e1, e2)


def _referencias(mol, n, hay):
    """Dos átomos pesados para el marco local de n: sus vecinos o, si solo tiene uno, ese y un vecino suyo"""
    p = [v for v in mol["vecinos"][n] if not _es_h(mol, v) and v in hay]
    if len(p) >= 2:
        return p[0], p[1]
    if len(p) == 1:
        otros = [w for w in mol["vecinos"][p[0]] if w != n and not _es_h(mol, w) and w in hay]
        if otros:
            return p[0], otros[0]
    return None


H_H_MIN = 1.5  # Å: dos H de átomos distintos más cerca chocan (un guanidinio o una biguanida con los H nuevos de la receta)


def h_que_chocan(atomos, minimo=H_H_MIN):
    """[(h1, h2, d)] de los H de con_h (atomos: [(nombre, elemento, xyz)]) a menos de minimo uno de otro y de pesados
    distintos (el más cercano de cada uno): los H que pone la receta en un sp2 pueden quedar encima de otro. Solo el
    aviso: girar el NH cambiaría los parámetros"""
    pesados = [(n, p) for n, el, p in atomos if el not in ("H", "D") and p is not None]
    hs = [(n, p) for n, el, p in atomos if el in ("H", "D") and p is not None]

    def d(a, b):
        return math.sqrt(sum((a[i] - b[i]) ** 2 for i in range(3)))
    padre = {n: min(pesados, key=lambda x: d(x[1], p))[0] for n, p in hs} if pesados else {}
    return [(a, b, round(d(pa, pb), 2)) for i, (a, pa) in enumerate(hs) for b, pb in hs[i + 1:]
            if d(pa, pb) < minimo and padre.get(a) != padre.get(b)]


def con_h(mol, receta, cristal, entorno=(), metales=()):
    """[(nombre, elemento, [x, y, z])] del ligando con H: los pesados del cristal (cristal = {nombre: xyz}) en el
    orden del CCD y los H del CCD (salvo los que quita la receta) puestos con el marco local de su átomo, más los H
    que pone la receta. entorno = posiciones de los átomos de alrededor (proteína, metales...): los H que giran se
    apartan también de ellos. Los de una amina unida a un metal (receta["metal"]) van en tetraédrico con el metal más
    cercano de metales (posiciones) de cuarto vecino; sin metales, con el átomo más cercano del entorno (así era antes:
    tras el relax de un sitio un O de la Gly79 quedó más cerca que el Fe y un H de la SAM salió a 1,35 Å del Fe).
    ValueError si al cristal le faltan pesados del CCD"""
    faltan = [n for n in pesados(mol) if n not in cristal]
    if faltan:
        raise ValueError(f"{mol['id']} lacks {len(faltan)} heavy atoms of the CCD ({' '.join(faltan[:8])})")
    at = mol["atomos"]
    quitar = set(receta["quitar"])
    pos = {n: list(cristal[n]) for n in pesados(mol)}
    for n in pesados(mol):
        hs = [h for h in mol["vecinos"][n] if _es_h(mol, h) and h not in quitar]
        if not hs:
            continue
        if _por_vecinos(mol, n, hs, pos):
            continue
        ref = _referencias(mol, n, pos)
        ideal = [at[x]["xyz"] for x in ([n] + list(ref or []))]
        if ref is None or any(x is None for x in ideal):  # sin marco (p.ej. NH4+): traslación de la ideal
            for h in hs:
                pos[h] = [cristal[n][i] + at[h]["xyz"][i] - at[n]["xyz"][i] for i in range(3)] if at[h]["xyz"] \
                    else None
            continue
        mi = _marco(*ideal)
        mc = _marco(pos[n], pos[ref[0]], pos[ref[1]])
        if mi is None or mc is None:
            continue
        for h in hs:
            d = _resta(at[h]["xyz"], at[n]["xyz"])
            c = [_punto(d, e) for e in mi]
            pos[h] = [pos[n][i] + c[0] * mc[0][i] + c[1] * mc[1][i] + c[2] * mc[2][i] for i in range(3)]
    nuevos = nombres_h_nuevos(mol, receta)
    for n, h in nuevos.items():  # el H nuevo, enfrente de la suma de sus enlaces (sp3 -> tetraédrico, sp2 -> plano)
        suma = [0.0, 0.0, 0.0]
        vecinos_n = [v for v in mol["vecinos"][n] if v in pos and pos[v] is not None]
        for v in vecinos_n:
            u = _norma(_resta(pos[v], pos[n]))
            suma = [suma[i] + u[i] for i in range(3)]
        u = _norma([-s for s in suma]) or [1.0, 0.0, 0.0]
        dist = DISTANCIA_H.get(at[n]["elemento"], 1.0)
        if at[n]["elemento"] in ("O", "S") and len(vecinos_n) == 1:
            # un OH o SH nuevo (el P-OH que se devuelve a un bisfosfonato del CCD): al ángulo de enlace, no en
            # línea con su vecino (enfrente quedaba a 180°); su giro lo decide _girar_rotores
            b = pos[vecinos_n[0]]
            e1 = _norma(_resta(b, pos[n]))
            ref = next((pos[w] for w in mol["vecinos"][vecinos_n[0]] if w != n and pos.get(w) is not None), None)
            marco = _marco(pos[n], b, ref) if ref else None
            e2 = marco[1] if marco else _norma(_cruz(e1, [1.0, 0.0, 0.0])) or _norma(_cruz(e1, [0.0, 1.0, 0.0]))
            ang = math.radians(108.5 if at[n]["elemento"] == "O" else 96.0)
            u = [math.cos(ang) * e1[i] + math.sin(ang) * e2[i] for i in range(3)]
        pos[h] = [pos[n][i] + dist * u[i] for i in range(3)]
    # Un N que queda con 4 vecinos (amonio): sus H de nuevo en tetraédrico con sus pesados. Si el CCD tiene el NH2 de
    # la amina neutra casi plano (el N terminal de ARG, HIS o TPQ en sus ideales), el H nuevo enfrente de la suma
    # quedaba a 88-92° de los otros dos
    for n in nuevos:
        if at[n]["elemento"] != "N":
            continue
        hs = [h for h in mol["vecinos"][n] if _es_h(mol, h) and h not in quitar and pos.get(h) is not None]
        hs += [nuevos[n]]
        p = [v for v in mol["vecinos"][n] if not _es_h(mol, v) and pos.get(v) is not None]
        if len(hs) + len(p) != 4 or len(p) not in (1, 2):
            continue
        d_nh = DISTANCIA_H["N"]
        if len(p) == 1:
            a = _norma(_resta(pos[n], pos[p[0]]))  # del pesado al N
            ref = next((pos[w] for w in mol["vecinos"][p[0]] if w != n and not _es_h(mol, w)
                        and pos.get(w) is not None), None)
            e1 = _norma(_cruz(a, _resta(ref, pos[p[0]]))) if ref else None
            e1 = e1 or _norma(_cruz(a, [1.0, 0.0, 0.0])) or _norma(_cruz(a, [0.0, 1.0, 0.0]))
            e2 = _cruz(a, e1)
            c, s_ = math.cos(math.radians(70.53)), math.sin(math.radians(70.53))
            for k, h in enumerate(hs):  # alternados; _girar_rotores los gira después
                fi = math.radians(120.0 * k)
                pos[h] = [pos[n][i] + d_nh * (c * a[i] + s_ * (math.cos(fi) * e1[i] + math.sin(fi) * e2[i]))
                          for i in range(3)]
        else:
            u = [_norma(_resta(pos[v], pos[n])) for v in p]
            b = _norma([-(u[0][i] + u[1][i]) for i in range(3)]) if None not in u else None
            nrm = _norma(_cruz(u[0], u[1])) if b else None
            if nrm is None:
                continue
            ang = math.radians(54.75)
            for h, signo in zip(hs, (1, -1)):
                pos[h] = [pos[n][i] + d_nh * (b[i] * math.cos(ang) + signo * nrm[i] * math.sin(ang)) for i in range(3)]
    _girar_rotores(mol, pos, quitar, nuevos, entorno)
    for n in receta.get("metal", ()):  # unido a un metal: el metal es su otro vecino
        hs = [h for h in mol["vecinos"][n] if _es_h(mol, h) and h not in quitar and pos.get(h) is not None]
        hs += [nuevos[n]] if n in nuevos else []
        p = [v for v in mol["vecinos"][n] if not _es_h(mol, v) and pos.get(v) is not None]
        cerca = min(metales or entorno, key=lambda e: sum((e[i] - pos[n][i]) ** 2 for i in range(3)), default=None)
        if not hs or not p or cerca is None or sum((cerca[i] - pos[n][i]) ** 2 for i in range(3)) > 7.84:
            continue
        if len(hs) == 1:
            # el H que se queda (una sulfonamida NH- o un fenol en un Zn2+ o un Mg2+): enfrente de sus vecinos y del
            # metal (antes, en 3HS4, el de la acetazolamida quedaba a 2,18 Å del Zn)
            suma = [0.0, 0.0, 0.0]
            for x in [pos[v] for v in p] + [cerca]:
                w = _norma(_resta(x, pos[n]))
                suma = [suma[i] + (w[i] if w else 0.0) for i in range(3)]
            u = _norma([-x for x in suma])
            if u:
                pos[hs[0]] = [pos[n][i] + DISTANCIA_H.get(at[n]["elemento"], 1.0) * u[i] for i in range(3)]
            continue
        if len(hs) != 2 or len(p) != 1:  # amina: NH2 tetraédrico con el metal de cuarto vecino
            continue
        u = [_norma(_resta(pos[p[0]], pos[n])), _norma(_resta(cerca, pos[n]))]
        b = _norma([-(u[0][i] + u[1][i]) for i in range(3)]) if None not in u else None
        nrm = _norma(_cruz(u[0], u[1])) if b else None
        if nrm is None:
            continue
        a = math.radians(54.75)
        for h, signo in zip(hs, (1, -1)):
            pos[h] = [pos[n][i] + DISTANCIA_H["N"] * (b[i] * math.cos(a) + signo * nrm[i] * math.sin(a))
                      for i in range(3)]
    res = []
    for n in mol["orden"]:
        if n in pos and pos[n] is not None and n not in quitar:
            res.append((n, at[n]["elemento"], pos[n]))
        if n in nuevos:
            res.append((nuevos[n], "H", pos[nuevos[n]]))
    return res


def _plano_ideal(mol, n):
    """¿Es plano el átomo n en la estructura ideal (3 vecinos, suma de ángulos ~360°)?"""
    v = [mol["atomos"][x]["xyz"] for x in mol["vecinos"][n]]
    c = mol["atomos"][n]["xyz"]
    if len(v) != 3 or c is None or any(x is None for x in v):
        return False
    u = [_norma(_resta(x, c)) for x in v]
    if any(x is None for x in u):
        return False
    suma = sum(math.degrees(math.acos(max(-1.0, min(1.0, _punto(u[i], u[j]))))) for i, j in ((0, 1), (0, 2), (1, 2)))
    return suma > 350.0


def _por_vecinos(mol, n, hs, pos):
    """H de n puestos con la geometría de sus vecinos pesados del cristal (sin copiar la orientación de la ideal):
    CH de un estereocentro o de un aromático (enfrente de la suma de los enlaces) y CH2 tetraédrico (en el plano
    bisector, a ±54,75°). Así no importa si dos sustituyentes iguales están nombrados al revés que en la ideal (en
    NFT de 1VSN, los dos metilos del isobutilo: el H del CH quedaba encima de uno). False si no es uno de estos"""
    at = mol["atomos"]
    p = [v for v in mol["vecinos"][n] if not _es_h(mol, v) and v in pos and pos[v] is not None]
    if len(p) < 2 or any(at[h]["xyz"] is None for h in hs) or at[n]["xyz"] is None:
        return False
    u = [_norma(_resta(pos[v], pos[n])) for v in p]
    if any(x is None for x in u):
        return False
    dist = {h: math.sqrt(sum((at[h]["xyz"][i] - at[n]["xyz"][i]) ** 2 for i in range(3))) for h in hs}
    if len(hs) == 1 and (len(p) == 3 or (len(p) == 2 and _plano_ideal(mol, n))):
        d = _norma([-sum(x[i] for x in u) for i in range(3)])
        if d is None:
            return False
        pos[hs[0]] = [pos[n][i] + dist[hs[0]] * d[i] for i in range(3)]
        return True
    if len(hs) == 2 and len(p) == 2:
        b = _norma([-(u[0][i] + u[1][i]) for i in range(3)])
        nrm = _norma(_cruz(u[0], u[1]))
        if b is None or nrm is None:
            return False
        # cuál de los dos H va a cada lado: el mismo que en la ideal (respecto a sus dos vecinos con ese orden)
        ui = [_norma(_resta(at[v]["xyz"], at[n]["xyz"])) for v in p]
        if any(x is None or at[v]["xyz"] is None for x, v in zip(ui, p)):
            return False
        lado = _punto(_resta(at[hs[0]]["xyz"], at[n]["xyz"]), _cruz(ui[0], ui[1]))
        a = math.radians(54.75)
        for h, signo in zip(hs, (1, -1) if lado >= 0 else (-1, 1)):
            pos[h] = [pos[n][i] + dist[h] * (b[i] * math.cos(a) + signo * nrm[i] * math.sin(a)) for i in range(3)]
        return True
    return False


def _rotar(p, origen, eje, ang):
    """p girado ang radianes alrededor del eje (unitario) que pasa por origen (Rodrigues)"""
    v = _resta(p, origen)
    c, s_ = math.cos(ang), math.sin(ang)
    kxv = _cruz(eje, v)
    kv = _punto(eje, v)
    return [origen[i] + v[i] * c + kxv[i] * s_ + eje[i] * kv * (1 - c) for i in range(3)]


def _girar_rotores(mol, pos, quitar, nuevos, entorno=()):
    """Los H de los grupos terminales que giran (CH3, NH3+, OH, SH: un solo vecino pesado) se ponen con el giro
    alrededor de ese enlace que más los aleja del resto de átomos (la torsión de la estructura ideal del CCD puede
    quedar eclipsada en la conformación del cristal: en NFT de 1VSN, un metilo quedaba a 1,25 Å de otro H)"""
    hs_de = {}
    for n in pos:
        if mol["atomos"].get(n, {}).get("elemento") in ("H", "D") and n not in quitar:
            hs_de.setdefault(mol["vecinos"][n][0], []).append(n)
    for n, h in nuevos.items():
        hs_de.setdefault(n, []).append(h)
    for n, hs in hs_de.items():
        p = [v for v in mol["vecinos"][n] if not _es_h(mol, v) and v in pos]
        if len(p) != 1 or any(pos.get(h) is None for h in hs):
            continue
        el = mol["atomos"][n]["elemento"]
        if not ((el in ("C", "N") and len(hs) == 3) or (el in ("O", "S") and len(hs) == 1)):
            continue  # NH2 de amida o guanidina, =CH2: planos, se quedan como en la ideal
        b = p[0]
        eje = _norma(_resta(pos[n], pos[b]))
        if eje is None:
            continue
        otros = [pos[x] for x in pos if x not in hs and x not in (n, b) and pos[x] is not None]
        otros += [e for e in entorno if sum((e[i] - pos[n][i]) ** 2 for i in range(3)) < 36.0]
        if not otros:
            continue
        mejor = None
        for k in range(36):  # cada 10°
            prueba = [_rotar(pos[h], pos[n], eje, math.radians(10 * k)) for h in hs]
            d = min(math.sqrt(sum((q[i] - o[i]) ** 2 for i in range(3))) for q in prueba for o in otros)
            if mejor is None or d > mejor[0] + 1e-6:
                mejor = (d, prueba)
        for h, q in zip(hs, mejor[1]):
            pos[h] = q


# ------------------------------------------------------------------------------------------------ mol2
def mol2(mol, receta, atomos, resn):
    """Texto mol2 (Tripos) del ligando con H (atomos = con_h), con los órdenes de enlace del CCD y la carga de cada
    átomo a 0 (antechamber pone las suyas): el que se le da a antechamber"""
    indice = {n: i + 1 for i, (n, _, _) in enumerate(atomos)}
    nuevos = {h: n for n, h in nombres_h_nuevos(mol, receta).items()}
    enlaces = [(x, y, o) for x, y, o, _ in mol["enlaces"] if x in indice and y in indice]
    enlaces += [(n, h, 1) for h, n in nuevos.items() if h in indice and n in indice]
    lin = ["@<TRIPOS>MOLECULE", resn, f"{len(atomos)} {len(enlaces)} 1 0 0", "SMALL", "USER_CHARGES", "",
           "@<TRIPOS>ATOM"]
    for i, (n, el, xyz) in enumerate(atomos, start=1):
        tipo = el[0] + el[1:].lower()
        lin.append(f"{i:>7} {n:<4} {xyz[0]:>10.4f}{xyz[1]:>10.4f}{xyz[2]:>10.4f} {tipo:<5} 1 {resn:<4} 0.0000")
    lin.append("@<TRIPOS>BOND")
    for i, (x, y, o) in enumerate(enlaces, start=1):
        lin.append(f"{i:>6}{indice[x]:>6}{indice[y]:>6} {o}")
    lin += ["@<TRIPOS>SUBSTRUCTURE", f"     1 {resn:<4}        1 RESIDUE           0 ****  0 ROOT", ""]
    return "\n".join(lin)


# ------------------------------------------------------------------------------------------------ plan
def nombres_con_h(mol, receta):
    """Los nombres del ligando con H, en el orden de con_h y del mol2"""
    quitar, nuevos = set(receta["quitar"]), nombres_h_nuevos(mol, receta)
    res = []
    for n in mol["orden"]:
        if n not in quitar:
            res.append(n)
        if n in nuevos:
            res.append(nuevos[n])
    return res


# AM1-BCC sobre la pose de la estructura (los pesados del cristal y los H que pone con_h), con un cálculo puntual de
# sqm (maxcyc=0). Sin él, antechamber deja que sqm optimice toda la molécula en fase gas: los ligandos cargados y
# flexibles se pliegan (NAD+ a 2,6 Å de RMSD del cristal) y en el GCP de 4DST (-4) el H8 de la guanina acababa en un
# O del fosfato alfa: las cargas eran las de otra especie. Es también la geometría de RESP (resp_opt = hydrogens)
GEOMETRIA_BCC = "pose"
GEOMETRIA_ANTES = "AM1 geometry (optimized in the gas phase, before 22/10/2026: the charges can be of a folded form)"
EK_BCC = "qm_theory='AM1', grms_tol=0.0005, scfconv=1.d-10, ndiis_attempts=700, maxcyc=0"


# Metales dentro de un componente del CCD (un complejo, un hemo): makep no los parametriza con GAFF
METALES_DENTRO = {"LI", "NA", "K", "MG", "CA", "AL", "V", "CR", "MN", "FE", "CO", "NI", "CU", "ZN", "GA", "MO", "RU",
                  "RH", "PD", "AG", "CD", "SN", "W", "OS", "IR", "PT", "AU", "HG", "PB", "GD", "TB", "EU", "LA"}


def sin_base_resp(resn, metodo, elementos):
    """El error de pedir resp para un ligando con un elemento sin 6-31G*, o None"""
    fuera = sorted({e.upper() for e in elementos if e} - CON_631GS)  # 6-31G* llega al Kr (antes una lista sin el Cd)
    if metodo != "resp" or not fuera:
        return None
    return (f"{resn} has {' '.join(e[0] + e[1:].lower() for e in fuera)}, which HF/6-31G* (the RESP of makep) has no "
            f"basis set for: {resn} = bcc (AM1-BCC), or give its parameters in [parameters]")


def nota_resp(metodo, elementos):
    """La nota de un ligando con Br en RESP: no se ha comprobado si g16 tiene un radio de Merz-Kollman por defecto para
    el Br (Pop=(MK,ReadRadii) con Br 1.85 sería lo seguro, sin probar en el cluster).
    [] si no"""
    if metodo != "resp" or "BR" not in {e.upper() for e in elementos}:
        return []
    return ["Br: makep has not checked whether Gaussian has a default Merz-Kollman radius for Br (the RESP fit). If the "
            "RESP job stops on it, or to be safe, bcc (AM1-BCC)"]


def _plan_estructura(resn, metodo, copias, opciones, carpeta, propia, carga, res):
    """plan() de un ligando que se hace con sus propios H (desde_estructura)"""
    mol, q, motivos, otras = propia
    res["error"] = sin_base_resp(resn, metodo, (a["elemento"] for a in mol["atomos"].values()))
    if res["error"]:
        return res
    nombres = set(mol["orden"])
    distintas = [r["clave"] for r in copias[1:] if {a["nombre"] for a in r["atomos"]} != nombres]
    if distintas:
        res["error"] = (f"{resn}: the copies have different atoms (with their H): {copias[0]['clave']} / "
                        + ", ".join(distintas))
        return res
    enlaces = {frozenset(e[:2]) for e in mol["enlaces"]}
    for r in copias[1:]:
        try:
            mol_r, q_r = desde_estructura(r)[:2]
        except ValueError as e:
            mol_r, q_r = None, str(e)
        if q_r != q:
            res["error"] = f"{resn}: {copias[0]['clave']} has charge {q:+d} by its H and {r['clave']} {q_r}"
            return res
        # los mismos enlaces (cada H en el mismo átomo): con otro tautómero o el H en otro sitio, los parámetros y
        # los H de la primera se ponían a todas
        otros = {frozenset(e[:2]) for e in mol_r["enlaces"]}
        if otros != enlaces:
            def lista(es):
                return ", ".join("-".join(sorted(e)) for e in sorted(es, key=sorted))
            res["error"] = (f"{resn}: {copias[0]['clave']} and {r['clave']} have their atoms bonded otherwise (another "
                            f"tautomer, or the H on another atom: {lista(enlaces - otros)} in {copias[0]['clave']}, "
                            f"{lista(otros - enlaces)} in {r['clave']}). The same parameters cannot be used for both: "
                            f"give one of them another residue name, or leave it out (remove = {r['clave']})")
            return res
    notas = []
    if carga is not None and carga != q:
        notas.append(f"charge {carga:+d} from [parameters] ({q:+d} by its H and bonds: {', '.join(motivos)})")
        q, motivos = carga, [f"charge={carga:+d} in [parameters]"]
    elif otras:
        notas.append("with the same H it could also be " + " or ".join(f"{x:+d}" for x in otras)
                     + " (other bonds: a flavin, a quinone, a nicotinamide can be oxidized or reduced with the same "
                     f"H): if so, {resn} = {metodo} charge=<n> in [parameters]")
    receta = {"quitar": [], "poner": [], "carga": q, "motivos": motivos, "notas": notas}
    notas = notas + nota_resp(metodo, (a["elemento"] for a in mol["atomos"].values()))
    res.update({"carga": q, "motivos": motivos, "notas": notas, "receta": receta, "atomos": list(mol["orden"]),
                "copia": copias[0]["clave"], "mol": mol, "fuente": "estructura", "otras": otras})
    mol2_f, frcmod_f, json_f = (os.path.join(carpeta, f"{resn}.mol2"), os.path.join(carpeta, f"{resn}.frcmod"),
                                os.path.join(carpeta, "params.json"))
    if not all(os.path.isfile(f) for f in (mol2_f, frcmod_f, json_f)):
        res["por_que"] = "not made yet"
        return res
    try:
        with open(json_f) as f:
            hecho = json.load(f)
    except (OSError, ValueError):
        res["por_que"] = "params.json cannot be read"
        return res
    claves = {"metodo": metodo, "carga": q, "estructura_sha256": huella_estructura(mol), "gaff": opciones.get("gaff"),
              "atomos": res["atomos"]}
    if metodo == "resp":
        claves["resp_opt"] = opciones.get("resp_opt")
    else:
        claves["geometria"] = GEOMETRIA_BCC
    distintas = [k for k, v in claves.items() if hecho.get(k) != v]
    if distintas:
        res["por_que"] = "made with another " + ", ".join(
            {"metodo": "method", "carga": "charge", "estructura_sha256": "structure (atoms, bonds)", "gaff": "gaff",
             "atomos": "atoms", "resp_opt": "resp_opt", "geometria": GEOMETRIA_ANTES}[k]
            + (f" ({hecho.get(k)})" if k in ("metodo", "carga", "gaff", "resp_opt") else "") for k in distintas)
        return res
    res["hecho"] = True
    return res


def plan(resn, metodo, ruta_ccd, copias, opciones, carpeta, metal=None, carga=None, covalente=None, ph=PH):
    """
    Lo que haría makep system params con un ligando (copias = sus residuos del PDB que entran en el sistema;
    opciones = {"gaff", "resp_opt"}; carpeta = parameters/<RES>/; metal = {clave: nombres de sus átomos unidos a un
    metal}, sistema_utils.unidos_a_metal; carga = la de [parameters] X = bcc charge=N) y si ya está hecho:
    {"error": texto o None, "carga", "motivos", "notas", "receta", "atomos" (nombres con H), "copia" (la que se
    usa), "hecho": bool, "por_que": por qué hay que hacerlo, "fuente": "ccd" / "estructura"}. Todas las copias
    tienen que tener los mismos átomos pesados (si a una le faltan, se dice cuál: remove = A:400 la deja fuera).
    Un ligando con todos sus H (un frame de una dinámica, un sistema montado) se hace con ellos (desde_estructura): su
    estado es el que dicen sus H, no el del CCD a pH 7 (el FADH- reducido de un frame seguiría siendo FADH-).
    covalente: sus enlaces con otros residuos (textos de sistema_utils.texto_enlace): los parámetros de la molécula
    libre no son los de la unida (el nitrilo de 1VSN unido a la Cys25 es un tioimidato), así que no se hacen
    """
    res = {"error": None, "hecho": False, "por_que": "", "carga": None, "motivos": [], "notas": [], "incompletas": [],
           "fuente": "ccd", "otras": []}
    if not copias:
        res["error"] = f"{resn} is not in the PDB (or all its copies are left out)"
        return res
    if covalente:
        res["covalente"] = True
        res["error"] = (f"it is covalently bound to {', '.join(covalente)}: the parameters of the free molecule are not "
                        "those of its bonded form, and makep cannot make those. Give them in [parameters], with the "
                        "bond in [bonds]")
        return res
    # otra molécula con los pesados de esta (la testosterona con el código de la DHT, otra_molecula): ni del CCD (los H
    # de la DHT sobre la testosterona) ni con sus H (los de la testosterona con el nombre de la DHT)
    otras_mol = [r for r in copias if r.get("otra_molecula")]
    if otras_mol:
        res["otra"] = True
        res["error"] = (f"{otras_mol[0]['clave']} has the heavy atoms of {resn} of the CCD but is another molecule ("
                        + ", ".join(otras_mol[0]["otra_molecula"]) + f"): give it its own code (that of the CCD, if it "
                        "has one) or its parameters in [parameters]")
        return res
    sin_estructura = None
    if any(a["elemento"] in ("H", "D") for a in copias[0]["atomos"]):
        try:
            return _plan_estructura(resn, metodo, copias, opciones, carpeta, desde_estructura(copias[0]), carga, res)
        except ValueError as e:
            sin_estructura = str(e)
    if not ruta_ccd or not os.path.isfile(ruta_ccd):
        if os.path.isfile(os.path.join(carpeta, "params.json")):
            # Una copia del proyecto sin su 00_source/ (ronda 9 del cluster: 01_build/, parameters/ y 02_min/ de 3CB8
            # sin 00_source/): los parámetros están hechos, pero sin el CCD no se puede ver si siguen valiendo. Antes
            # decía que makep no podía hacerlos y el Next mandaba rehacer el build
            res["error"] = (f"the CCD file of {resn} {SIN_CCD}{resn}.cif): parameters/{resn}/ was made from it, and "
                            "without it makep cannot check that those parameters still hold. A copy of a project needs "
                            "its 00_source/ (copy it too, or makep system review downloads it again)")
            res["sin_ccd"] = True
            return res
        res["error"] = (f"there is no CCD file of {resn} (00_source/ccd/{resn}.cif, downloaded by makep system review "
                        "with network): makep cannot build it. Give its mol2/lib + frcmod in [parameters]")
        return res
    base = molecula(ruta_ccd)
    if base is None:
        res["error"] = f"cannot read {ruta_ccd}"
        return res
    necesarios = pesados(base)
    res["error"] = sin_base_resp(resn, metodo, (base["atomos"][n]["elemento"] for n in necesarios))
    if res["error"]:
        return res
    con_metal = sorted({base["atomos"][n]["elemento"] for n in necesarios} & METALES_DENTRO)
    if con_metal:  # un complejo (el Ni-ciclam MM6 salía -4 con tipos de GAFF): ni GAFF ni AM1-BCC describen el metal
        res["error"] = (f"{resn} has {' '.join(e[0] + e[1:].lower() for e in con_metal)} inside: GAFF and AM1-BCC do "
                        "not describe a metal. Give its parameters in [parameters] (or build its metal site with "
                        "MCPB.py and those of the rest)")
        return res
    # otra molécula con el mismo nombre (MOL, LIG, UNL...) o la misma con los nombres de otro programa: el CCD no vale
    hay0 = {a["nombre"] for a in copias[0]["atomos"] if a["elemento"] not in ("H", "D")}
    if hay0 and len(hay0 & set(necesarios)) < 0.5 * len(hay0):
        res["otra"] = True
        res["error"] = (f"its atoms are not those of {resn} in the CCD (another molecule with that name, or other "
                        "atom names), and makep makes a ligand from the CCD with its names, or from the structure if "
                        "it has all its H" + (f" (not this one: {sin_estructura})" if sin_estructura else "")
                        + ". Give its parameters in [parameters]")
        return res
    incompletas, conjuntos = [], {}
    for r in copias:
        hay = {a["nombre"] for a in r["atomos"] if a["elemento"] not in ("H", "D")}
        faltan = [n for n in necesarios if n not in hay]
        if faltan:
            incompletas.append(f"{r['clave']} ({len(faltan)} missing: {' '.join(faltan[:6])}{' ...' if len(faltan) > 6 else ''})")
        else:
            conjuntos.setdefault(frozenset(n for n in hay if n in base["atomos"]), []).append(r)
    if incompletas:
        res["incompletas"] = [x.split()[0] for x in incompletas]
        res["error"] = (f"{resn}: copies without all the heavy atoms of the CCD: {', '.join(incompletas)}. Leave them "
                        f"out (remove = {', '.join(x.split()[0] for x in incompletas)}) or complete them first")
        return res
    # pesados que el CCD no tiene (un F de más con el código de la molécula de partida, un análogo): los parámetros y
    # el build salían del CCD y ese átomo desaparecía sin aviso. Detrás de las copias incompletas: un átomo
    # con otro nombre también deja uno del CCD sin estar, y eso ya se dice (con su remove)
    del_ccd = {n for n in base["orden"] if not _es_h(base, n)}
    ajenos = {r["clave"]: [a["nombre"] for a in r["atomos"] if a["elemento"] not in ("H", "D")
                           and a["nombre"] not in del_ccd] for r in copias}
    ajenos = {k: v for k, v in ajenos.items() if v}
    if ajenos:
        res["error"] = (f"{resn}: heavy atoms that {resn} of the CCD does not have: "
                        + ", ".join(f"{k} {' '.join(v[:6])}{' ...' if len(v) > 6 else ''}" for k, v in ajenos.items())
                        + f". It is another molecule (an analogue?) with the code of {resn}: give it its own code (the "
                        "one of the CCD, if it has one) or its parameters in [parameters]")
        return res
    if len(conjuntos) > 1:
        res["error"] = (f"{resn}: the copies have different atoms (leaving atoms such as OXT in some of them): "
                        + " / ".join(",".join(r["clave"] for r in v) for v in conjuntos.values()))
        return res
    copia = copias[0]
    hay = {a["nombre"] for a in copia["atomos"]}
    mol = recortar(base, hay)
    covalente = [n for n in base["orden"] if base["atomos"][n]["saliente"] and not _es_h(base, n) and n not in hay]
    if covalente:
        res["error"] = (f"{resn} is bound to something (its leaving atoms {' '.join(covalente)} are not in the PDB): "
                        "makep cannot build covalent ligands or glycans (GLYCAM). Give its parameters in [parameters]")
        return res
    # Átomos unidos a un metal: una amina no se protona, un tiol, un fenol, una sulfonamida o un hidroxamato pierden su H
    # (antes solo se miraban los N). Todas las copias con la misma receta (si no, cada una tendría su carga): en 1R30
    # una SAM se une al Fe por el N y un O del carboxilato y la otra solo por el N, y eso no cambia nada
    def unidos_de(r):  # (átomo, elemento del metal) de los N, O y S de esa copia unidos a un metal
        de = (metal or {}).get(r["clave"], ())
        de = de if isinstance(de, dict) else {n: None for n in de}
        return tuple(sorted((n, m) for n, m in de.items()
                            if base["atomos"].get(n, {}).get("elemento") in ("N", "O", "S")))
    unidos = {r["clave"]: unidos_de(r) for r in copias}
    recetas = {v: protonar(mol, metal=dict(v), ph=ph) for v in set(unidos.values())}
    if len({(tuple(sorted(x["quitar"])), tuple(sorted(x["poner"]))) for x in recetas.values()}) > 1:
        res["error"] = (f"{resn}: its copies bind a metal through different atoms ("
                        + ", ".join(f"{k} {' '.join(n for n, _ in v) or 'none'}" for k, v in unidos.items())
                        + "), so their protonation would differ. Leave some out (remove) or give its parameters")
        return res
    receta = recetas[unidos[copias[0]["clave"]]]
    # charge= con el CCD: solo para elegir la forma neutra de un hidroxamato unido al metal (el review la ofrece) o
    # la que se propone. Si no, la carga es la de su estado a pH ~7
    if carga is not None:
        neutros = receta.get("opcionales") or []
        if neutros and carga == receta["carga"] + len(neutros):
            receta = protonar(mol, metal=dict(unidos[copias[0]["clave"]]), neutros=neutros, ph=ph)
        elif not (neutros and carga == receta["carga"]):
            res["error"] = (f"charge= in [parameters] is only for a ligand with all its H in the structure ({resn}: "
                            f"{sin_estructura or 'no H'}) or the neutral form of a hydroxamate bound to a metal: from "
                            "the CCD the charge is that of its state at pH ~7")
            return res
    res.update({"carga": receta["carga"], "motivos": receta["motivos"], "receta": receta,
                "notas": receta["notas"] + nota_resp(metodo, (base["atomos"][n]["elemento"] for n in necesarios)),
                "atomos": nombres_con_h(mol, receta), "copia": copia["clave"], "mol": mol, "ph": float(ph)})
    mol2_f, frcmod_f, json_f = (os.path.join(carpeta, f"{resn}.mol2"), os.path.join(carpeta, f"{resn}.frcmod"),
                                os.path.join(carpeta, "params.json"))
    if not all(os.path.isfile(f) for f in (mol2_f, frcmod_f, json_f)):
        res["por_que"] = "not made yet"
        return res
    try:
        with open(json_f) as f:
            hecho = json.load(f)
    except (OSError, ValueError):
        res["por_que"] = "params.json cannot be read"
        return res
    claves = {"metodo": metodo, "carga": receta["carga"], "ccd_sha256": sha256(ruta_ccd), "gaff": opciones.get("gaff"),
              "atomos": res["atomos"], "ph": float(ph)}
    if metodo == "resp":
        claves["resp_opt"] = opciones.get("resp_opt")
    else:
        claves["geometria"] = GEOMETRIA_BCC
    # (el pH de la receta: un params.json de antes, sin él, se hizo a PH)
    distintas = [k for k, v in claves.items() if hecho.get(k, float(PH) if k == "ph" else None) != v]
    if distintas:
        res["por_que"] = "made with another " + ", ".join(
            {"metodo": "method", "carga": "charge", "ccd_sha256": "CCD file", "gaff": "gaff", "atomos": "atoms",
             "resp_opt": "resp_opt", "geometria": GEOMETRIA_ANTES, "ph": "pH"}[k]
            + (f" ({hecho.get(k, PH)})" if k in ("metodo", "carga", "gaff", "resp_opt", "ph") else "")
            for k in distintas)
        return res
    res["hecho"] = True
    return res
