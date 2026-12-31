# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
El grafo de una molécula (Python 3.7 y solo biblioteca estándar: lo usan el portal, el review, params y el build):
los enlaces entre átomos pesados por distancia y los emparejamientos de los átomos de una molécula con los de otra
por sus enlaces (isomorfismo de subgrafo inducido, con el mismo elemento). Lo usan ligandos.emparejar_ccd (los
nombres de una pose de docking frente al CCD) y dibujo2d (el dibujo de PDBe sobre un ligando con otros nombres)

emparejar(a, b) da el emparejamiento de los átomos pesados de a con los de b, elegido entre las simetrías por la
quiralidad y por el RMSD tras superponer, o dice por qué no lo hay (SinEmparejar): no es la misma molécula, o dos
emparejamientos que no son equivalentes no se distinguen. Su primer uso: los nombres de un mol2 o un lib de
[parameters] que no son los del PDB (sistema_utils.renombres_parametros)
"""

import math

from utils import superponer

# Radios covalentes (Å) para los enlaces por distancia
RADIO = {"H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66, "S": 1.05, "P": 1.07, "F": 0.57, "CL": 1.02, "BR": 1.20,
         "I": 1.39, "B": 0.84, "SE": 1.20}
MAX_EMPAREJADOS = 200  # emparejamientos que se prueban (simetrías: un fosfato, un terc-butilo) buscando el sin inversiones
# emparejar: los emparejamientos que mira (todas las simetrías: con más, no puede decir que el mejor lo sea), lo que
# tiene que mejorar el RMSD para elegir entre dos que no son equivalentes, y el volumen por debajo del cual un centro
# es casi plano (no dice nada de la quiralidad)
MAX_SIMETRIAS = 2000
RMSD_IGUAL = 0.05  # Å
VOLUMEN_PLANO = 0.2


def enlazados_por_distancia(atomos):
    """Los vecinos pesados de cada pesado de una pose (índices), por distancia: radios covalentes + 0,4 Å"""
    el = [("H" if (a.get("elemento") or "").upper() == "D" else (a.get("elemento") or a["nombre"][:1]).upper())
          for a in atomos]
    vec = [set() for _ in atomos]
    for i, a in enumerate(atomos):
        for j in range(i + 1, len(atomos)):
            b = atomos[j]
            r = RADIO.get(el[i], 1.5) + RADIO.get(el[j], 1.5) + 0.4
            if (a["x"] - b["x"]) ** 2 + (a["y"] - b["y"]) ** 2 + (a["z"] - b["z"]) ** 2 < r * r:
                vec[i].add(j)
                vec[j].add(i)
    return el, vec


def isomorfismos(el_p, vec_p, el_c, vec_c, limite=MAX_EMPAREJADOS, grupo=None):
    """Los emparejamientos de los átomos de la pose (índices 0..n-1) con los del CCD (nombres): mismo elemento, y dos
    átomos de la pose unidos si y solo si lo están sus parejas del CCD (el CCD puede tener de más: los que salen, o los
    que le faltan a una copia incompleta). Como mucho limite. grupo = {átomo del CCD: grupo} de los que son
    intercambiables (los O terminales de un fosfato con el mismo tipo y la misma carga): de cada grupo se prueba
    uno solo en cada sitio (emparejar los reparte después por su posición)"""
    n = len(el_p)
    if n == 0 or n > len(el_c):
        return
    # orden: en anchura desde el átomo más raro y con más vecinos, para que cada uno tenga ya un vecino emparejado
    cuenta = {}
    for e in el_p:
        cuenta[e] = cuenta.get(e, 0) + 1
    orden, visto = [], set()
    for inicio in sorted(range(n), key=lambda i: (cuenta[el_p[i]], -len(vec_p[i]))):
        if inicio in visto:
            continue
        cola = [inicio]
        visto.add(inicio)
        while cola:
            i = cola.pop(0)
            orden.append(i)
            for j in sorted(vec_p[i], key=lambda j: (cuenta[el_p[j]], -len(vec_p[j]))):
                if j not in visto:
                    visto.add(j)
                    cola.append(j)
    nombres_c = list(el_c)
    mapa, usados, hechos = {}, set(), [0]

    def candidatos(i):
        previos = [mapa[j] for j in vec_p[i] if j in mapa]
        base = set(vec_c[previos[0]]) if previos else set(nombres_c)
        probados = set()
        for c in sorted(base, key=lambda c: (len(vec_c[c]) != len(vec_p[i]), c)):
            if c in usados or el_c[c] != el_p[i] or len(vec_c[c]) < len(vec_p[i]):
                continue
            if grupo and grupo.get(c) is not None:
                if grupo[c] in probados:
                    continue
                probados.add(grupo[c])
            # inducido: unido a los ya emparejados igual que en la pose
            if all((j in vec_p[i]) == (mapa[j] in vec_c[c]) for j in mapa):
                yield c

    def buscar(k):
        if hechos[0] >= limite:
            return
        if k == n:
            hechos[0] += 1
            yield dict(mapa)
            return
        i = orden[k]
        for c in candidatos(i):
            mapa[i] = c
            usados.add(c)
            yield from buscar(k + 1)
            del mapa[i]
            usados.discard(c)
            if hechos[0] >= limite:
                return

    yield from buscar(0)


class SinEmparejar(ValueError):
    """emparejar no da un emparejamiento. motivo: "distinta" (no hay isomorfismo), "ambiguo" (dos que no son
    equivalentes no se distinguen) o "demasiadas" (más simetrías de las que mira). El texto, en inglés (va al
    usuario)"""

    def __init__(self, motivo, texto):
        ValueError.__init__(self, texto)
        self.motivo = motivo


def _es_h(a):
    return (a.get("elemento") or a["nombre"][:1]).upper() in ("H", "D")


def volumen(c, a, b, d):
    """Volumen normalizado (-1..1) de los vectores c->a, c->b, c->d: su signo es la mano de un centro"""
    u = [[p[i] - c[i] for i in range(3)] for p in (a, b, d)]
    det = (u[0][0] * (u[1][1] * u[2][2] - u[1][2] * u[2][1]) - u[0][1] * (u[1][0] * u[2][2] - u[1][2] * u[2][0])
           + u[0][2] * (u[1][0] * u[2][1] - u[1][1] * u[2][0]))
    norma = 1.0
    for v in u:
        norma *= math.sqrt(sum(x * x for x in v))
    return det / norma if norma else 0.0


def _vecinos(atomos, pesados, enlaces):
    """Los vecinos pesados de cada pesado (posiciones en pesados): de enlaces ([(i, j)], índices de atomos) o, sin
    ellos, por distancia"""
    if enlaces is None:
        return enlazados_por_distancia([atomos[i] for i in pesados])[1]
    pos = {i: k for k, i in enumerate(pesados)}
    vec = [set() for _ in pesados]
    for i, j in enlaces:
        if i in pos and j in pos and i != j:
            vec[pos[i]].add(pos[j])
            vec[pos[j]].add(pos[i])
    return vec


def emparejar(a, b, enlaces_a=None, enlaces_b=None, clase_b=None, limite=MAX_SIMETRIAS, filtro=None):
    """
    El emparejamiento de los átomos pesados de a con los de b (dos listas de átomos: {"nombre", "elemento", "x", "y",
    "z"}; los H no cuentan): el mismo elemento, y dos átomos de a unidos si y solo si lo están sus parejas de b (a
    puede ser un trozo de b: un subgrafo). Los enlaces, los que se dan ([(i, j)], índices de cada lista: los de un
    mol2) o por distancia. De los emparejamientos posibles (las simetrías: los O de un fosfato, un fenilo), el de
    menos centros con la otra mano (el signo del volumen de tres vecinos pesados, en a y en b, sin los casi planos)
    y, a igualdad, el de menor RMSD tras superponer a sobre b.
    -> {"mapa": {índice en a: índice en b}, "invertidos": [índices de a], "rmsd": Å, "simetrias": cuántos había}
    SinEmparejar si no hay ninguno (no es la misma molécula), si hay más de limite, o si otro que no es equivalente
    al mejor no se distingue de él (los mismos invertidos y un RMSD a menos de RMSD_IGUAL): no se adivina. Dos son
    equivalentes si dan a cada átomo de a una pareja de la misma clase (clase_b: una por átomo de b, p. ej. su tipo
    y su carga: los tres O de un fosfato con el mismo tipo y la misma carga dan la misma topología se elija el que
    se elija). Sin clase_b, cada átomo de b es de su clase. Los átomos terminales de b de la misma clase unidos al
    mismo átomo (esos O) no se cuentan como simetrías: se prueba uno y se reparten por su posición tras superponer
    (los seis fosfatos de un fitato serían 46 656 formas). filtro(mapa) -> bool: los emparejamientos que valen (los
    que dejan cada H de la estructura en un átomo con H en el fichero); si ninguno vale, SinEmparejar "filtro"
    """
    pes_a = [i for i, x in enumerate(a) if not _es_h(x)]
    pes_b = [i for i, x in enumerate(b) if not _es_h(x)]
    if not pes_a:
        raise SinEmparejar("distinta", "no heavy atoms to match")
    el_a = [(a[i].get("elemento") or a[i]["nombre"][:1]).upper() for i in pes_a]
    el_b = {k: (b[i].get("elemento") or b[i]["nombre"][:1]).upper() for k, i in enumerate(pes_b)}
    vec_a = _vecinos(a, pes_a, enlaces_a)
    vec_b = dict(enumerate(_vecinos(b, pes_b, enlaces_b)))
    clase = clase_b if clase_b is not None else list(range(len(b)))
    # los terminales intercambiables de b: la misma clase y el mismo elemento, unidos al mismo átomo
    hojas = {}
    for k in vec_b if clase_b is not None else ():
        if len(vec_b[k]) == 1:
            hojas.setdefault((next(iter(vec_b[k])), el_b[k], clase[pes_b[k]]), []).append(k)
    grupos = [g for g in hojas.values() if len(g) > 1]
    grupo = {k: n for n, g in enumerate(grupos) for k in g}
    todos = list(isomorfismos(el_a, vec_a, el_b, vec_b, limite + 1, grupo))
    if not todos:
        raise SinEmparejar("distinta", "their heavy atoms and bonds are not the same (another molecule, or bonds "
                                       "that the distances in the structure do not show)")
    if len(todos) > limite:
        raise SinEmparejar("demasiadas", f"more than {limite} ways of matching their atoms (too symmetric to tell)")
    xa = [[a[i]["x"], a[i]["y"], a[i]["z"]] for i in pes_a]
    xb = [[b[i]["x"], b[i]["y"], b[i]["z"]] for i in pes_b]
    todos = [_repartir(m, grupos, xa, xb) for m in todos]
    if filtro is not None:
        todos = [m for m in todos if filtro({pes_a[k]: pes_b[m[k]] for k in range(len(pes_a))})]
        if not todos:
            raise SinEmparejar("filtro", "no way of matching their atoms is valid")
    centros = [(k, sorted(vec_a[k])[:3]) for k in range(len(pes_a)) if len(vec_a[k]) >= 3]
    en_a = {k: volumen(xa[k], *(xa[v] for v in vs)) for k, vs in centros}

    def puntuar(m):
        inv = []
        for k, vs in centros:
            en_b = volumen(xb[m[k]], *(xb[m[v]] for v in vs))
            if abs(en_a[k]) >= VOLUMEN_PLANO and abs(en_b) >= VOLUMEN_PLANO and en_a[k] * en_b < 0:
                inv.append(pes_a[k])
        return inv, _rmsd(xa, [xb[m[k]] for k in range(len(xa))])
    puntuados = sorted(((puntuar(m), m) for m in todos), key=lambda x: (len(x[0][0]), x[0][1]))
    (inv, rmsd), mejor = puntuados[0]
    de_mejor = [clase[pes_b[mejor[k]]] for k in range(len(pes_a))]
    for (inv2, rmsd2), m in puntuados[1:]:
        if len(inv2) != len(inv) or rmsd2 - rmsd >= RMSD_IGUAL:
            break
        if [clase[pes_b[m[k]]] for k in range(len(pes_a))] != de_mejor:
            distintos = [k for k in range(len(pes_a)) if clase[pes_b[m[k]]] != de_mejor[k]]
            raise SinEmparejar("ambiguo", "two ways of matching their atoms cannot be told apart (RMSD "
                               f"{rmsd:.2f} and {rmsd2:.2f} A) and they are not equivalent: "
                               + ", ".join(f"{a[pes_a[k]]['nombre']} would be {b[pes_b[mejor[k]]]['nombre']} or "
                                           f"{b[pes_b[m[k]]]['nombre']}" for k in distintos[:4])
                               + (" ..." if len(distintos) > 4 else ""))
    return {"mapa": {pes_a[k]: pes_b[mejor[k]] for k in range(len(pes_a))}, "invertidos": inv,
            "rmsd": round(rmsd, 3), "simetrias": len(todos)}


def _repartir(m, grupos, xa, xb):
    """El emparejamiento m con los átomos de a que caen en cada grupo de terminales intercambiables de b repartidos
    entre ellos por su posición: con a superpuesto sobre b por los átomos que no son de ningún grupo (el reparto de
    partida, cualquiera, giraría la molécula hacia él), el reparto de menor suma de distancias al cuadrado. Con
    menos de 3 de esos, grupo a grupo, el reparto de menor RMSD de todos los átomos"""
    if not grupos or len(xa) < 3:
        return m
    import itertools
    m = dict(m)
    de_grupo = {c for g in grupos for c in g}
    fijos = [k for k in sorted(m) if m[k] not in de_grupo]
    r = t = None
    if len(fijos) >= 3:
        r, t, _ = superponer([xa[k] for k in fijos], [xb[m[k]] for k in fijos])
    for g in grupos:
        ks = [k for k in sorted(m) if m[k] in g]
        if not ks or len(g) > 6:
            continue
        if r is not None:
            movidos = [[sum(r[i][j] * xa[k][j] for j in range(3)) + t[i] for i in range(3)] for k in ks]

            def coste(p):
                return sum(sum((movidos[n][i] - xb[c][i]) ** 2 for i in range(3)) for n, c in enumerate(p))
        else:
            def coste(p, ks=ks):
                prueba = dict(m)
                prueba.update(zip(ks, p))
                return _rmsd(xa, [xb[prueba[k]] for k in range(len(xa))])
        for k, c in zip(ks, min(itertools.permutations(g, len(ks)), key=coste)):
            m[k] = c
    return m


def _rmsd(moviles, fijos):
    """El RMSD de moviles sobre fijos tras superponerlos (utils.superponer, sin numpy). Con menos de 3 puntos, 0"""
    if len(moviles) < 3:
        return 0.0
    return superponer(moviles, fijos)[2]
