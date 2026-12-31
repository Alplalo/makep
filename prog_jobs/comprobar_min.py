# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Comprobación de la estructura minimizada (makep min, en el nodo tras min2): lo que la minimización no arregla y la
dinámica no deshace. Sobre todo tras empaquetar una membrana con solapes (packmol sin empaquetado perfecto):

- Anillos atravesados: un enlace entre dos átomos pesados que pasa por dentro de un anillo de 5 o 6 (Phe, Tyr, Trp,
  His, Pro, el inositol de un PI, un esterol, un ligando)
- Centros quirales invertidos: un átomo con 4 vecinos y como mucho un H cuyo volumen con signo (de tres de sus vecinos
  pesados) cambia de signo entre la estructura de partida (la del build) y la minimizada: un L-aminoácido que pasa a
  D, el glicerol de un lípido
- Dobles enlaces C=C y enlaces amida que pasan de cis a trans o al revés (el diedro de los átomos pesados a cada lado)
- El núcleo de un cluster (los metales de un mismo residuo: los Fe de un SF4): un par de metales que se acerca a menos
  de NUCLEO_MINIMO o cuya distancia cambia más de NUCLEO_CAMBIO (utils: en 3CB8, ronda 4 del cluster)

Y cómo acabó cada paso de la minimización (las salidas de sander, min0.o, min1.o y min2.o): los pasos, el RMS y el
GMAX del gradiente con su átomo, y si paró por convergencia o por el número de pasos. Una minimización que para por
pasos con un GMAX alto no ha acabado: un cis/trans en ella no dice que el empaquetado esté mal (7BW1, 13/11/2026: se
aconsejaba --repack, otro packmol de 24 min, con GMAX de cientos en el átomo que se giró)

    python comprobar_min.py --top x.parm7 --initial x.rst7 --final x_min2.rst [--mdout min0.o min1.o min2.o]
                            [--out min_check.json]

Escribe min_check.json ({"ok", "anillos", "quirales", "isomeros", "nucleos", "minimizacion", "sin_converger"}) y acaba
con PROBLEMAS (3) si encuentra algo en la estructura.
"""

import argparse
import re
import json
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from restricciones import leer_coordenadas, diedro  # noqa: E402
from topologia import Top, lipidos_de  # noqa: E402
from utils import Z_METALES, NUCLEO_CAMBIO, NUCLEO_MINIMO, leer_json, vectores_celda, imagen_minima  # noqa: E402

FICHERO = "min_check.json"
CELDA = 6.0        # Å, rejilla de los enlaces
VOLUMEN_MIN = 0.3  # Å³: por debajo, el centro de partida ya es casi plano (no se compara)
MAX_LISTA = 30     # lo que se escribe de cada tipo en el log
PROBLEMAS = 3      # código de salida si encuentra algo (1: Python no ha podido; sub_min.sh los distingue)
# Decisión del usuario: una minimización que acaba por su número de pasos con el GMAX (el mayor
# componente del gradiente) por encima de esto no ha acabado. Con un problema de estructura se aconseja seguir
# minimizando (makep min --continue) y no rehacer el empaquetado
GMAX_SIN_CONVERGER = 10.0  # kcal/mol/Å
# El umbral se aplica a la mediana de los GMAX de los últimos informes del paso (cada ntpr ciclos), no al del último:
# en el gradiente conjugado el GMAX de un ciclo oscila al azar alrededor de 10 (decisión del usuario)
INFORMES_GMAX = 10
SEGUIR = "makep min -q <queue> --continue"
SEGUIR_MENU = "minimize again with the minimized structure as the starting coordinates"
_RE_FINAL = re.compile(r"FINAL RESULTS\s+NSTEP\s+ENERGY\s+RMS\s+GMAX\s+NAME\s+NUMBER\s+(\d+)\s+(\S+)\s+(\S+)\s+(\S+)\s+"
                       r"(\S+)\s+(\d+)")
_RE_INFORME = re.compile(r"^ *NSTEP\s+ENERGY\s+RMS\s+GMAX\s+NAME\s+NUMBER *\n\s*(\d+)\s+\S+\s+\S+\s+(\S+)", re.M)


def leer_mdout(ruta):
    """Cómo acabó una minimización de sander o pmemd, de su salida (FINAL RESULTS): {"pasos", "energia", "rms", "gmax"
    (kcal/mol/Å), "nombre" y "atomo" (su número, desde 1) del átomo del GMAX, "por_pasos": paró por su número de pasos
    (maxcyc) y no por convergencia (drms), "linmin": paró porque la búsqueda en línea falló, "gmax_mediana": la
    mediana de los GMAX de sus últimos "informes" informes (INFORMES_GMAX, o los que haya)}. None si no se lee o la
    minimización no acabó"""
    try:
        with open(ruta, errors="replace") as f:
            texto = f.read()
    except OSError:
        return None
    m = _RE_FINAL.search(texto)
    if not m:
        return None
    try:
        d = {"pasos": int(m.group(1)), "energia": float(m.group(2)), "rms": float(m.group(3)),
             "gmax": float(m.group(4)), "nombre": m.group(5), "atomo": int(m.group(6)),
             "por_pasos": "Maximum number of minimization cycles reached" in texto,
             "linmin": "REPEATED LINMIN FAILURE" in texto}
    except ValueError:  # ****** en una columna
        return None
    # los GMAX de cada informe, por su ciclo (el último sale dos veces: en su sitio y en FINAL RESULTS)
    informes = {}
    for paso, gmax in _RE_INFORME.findall(texto):
        try:
            informes[int(paso)] = float(gmax)
        except ValueError:
            continue
    ultimos = [informes[k] for k in sorted(informes)][-INFORMES_GMAX:] or [d["gmax"]]
    d["gmax_mediana"], d["informes"] = round(mediana(ultimos), 4), len(ultimos)
    return d


def mediana(valores):
    """La mediana (sin statistics ni numpy: lo mismo en el portal)"""
    v = sorted(valores)
    return v[len(v) // 2] if len(v) % 2 else (v[len(v) // 2 - 1] + v[len(v) // 2]) / 2.0


def gmax_de(d):
    """El GMAX que se compara con el umbral: la mediana de los últimos informes del paso (el del último, en un
    min_check.json de antes, que no la lleva)"""
    return d.get("gmax_mediana", d["gmax"])


def texto_mediana(d):
    """'median 14.2 in its last 10 reports, ' (nada si no hay más que un informe: el GMAX es el del último)"""
    return f"median {gmax_de(d):.3g} in its last {d['informes']} reports, " if d.get("informes", 1) > 1 else ""


def minimizacion(top, mdouts, problemas=()):
    """Los pasos de la minimización (leer_mdout de cada salida que se lea) con el átomo del GMAX por su nombre ('OL
    634@C110', etiqueta) y, si es uno de los átomos de un problema de la estructura (problemas: sus índices desde 0,
    los del cis/trans, el centro invertido, el anillo y su enlace) o está unido a uno, "en_problema" True"""
    cerca = set(problemas)
    for i in list(cerca):
        cerca.update(top.vecinos[i])
    res = []
    for ruta in mdouts:
        d = leer_mdout(ruta)
        if not d:
            continue
        d["paso"] = os.path.splitext(os.path.basename(ruta))[0]
        if 1 <= d["atomo"] <= len(top.nombres):
            d["etiqueta"] = etiqueta(top, d["atomo"] - 1)
            d["en_problema"] = d["atomo"] - 1 in cerca
        res.append(d)
    return res


def sin_converger(pasos):
    """El último paso de la minimización (el de todo el sistema) si paró por su número de pasos con la mediana de los
    GMAX de sus últimos informes (gmax_de) por encima de GMAX_SIN_CONVERGER, o None"""
    ultimo = pasos[-1] if pasos else None
    return ultimo if ultimo and ultimo.get("por_pasos") and gmax_de(ultimo) > GMAX_SIN_CONVERGER \
        else None


def texto_paso(d):
    """'min2 stopped at its 5000 cycles (not converged): RMS 1.2, GMAX 310 kcal/mol/A at OL 634@C110'"""
    como = (f"stopped at its {d['pasos']} cycles (not converged)" if d.get("por_pasos") else
            f"stopped after {d['pasos']} cycles (the line search failed)" if d.get("linmin") else
            f"converged in {d['pasos']} cycles")
    return (f"{d['paso']} {como}: RMS {d['rms']:.3g}, GMAX {d['gmax']:.3g} kcal/mol/A at "
            f"{d.get('etiqueta') or d['nombre'] + ' ' + str(d['atomo'])}")


def caja_de(ruta):
    """Los tres vectores de la celda del restart (utils.vectores_celda), o None sin caja. Antes solo una caja
    ortorrómbica: en un octaedro truncado, la caja por defecto del build, min_check miraba sin imágenes y un anillo
    atravesado a través del borde de la caja no se veía"""
    with open(ruta, "rb") as f:
        cdf = f.read(3) == b"CDF"
    if cdf:
        from utils import netcdf_variables
        v = netcdf_variables(ruta)
        if "cell_lengths" not in v:
            return None
        lados = [float(x) for x in v["cell_lengths"].reshape(-1)[:3]]
        angulos = [float(x) for x in v["cell_angles"].reshape(-1)[:3]] if "cell_angles" in v else [90.0] * 3
    else:
        with open(ruta, errors="replace") as f:
            lineas = f.read().splitlines()
        try:
            n = int(lineas[1].split()[0])
        except (IndexError, ValueError):
            return None
        filas = (3 * n + 5) // 6
        if len(lineas) <= 2 + filas:
            return None
        ultima = lineas[-1]
        valores = [float(ultima[k:k + 12]) for k in range(0, len(ultima), 12) if ultima[k:k + 12].strip()]
        if len(valores) < 6:
            return None
        lados, angulos = valores[:3], valores[3:6]
    return vectores_celda(list(lados) + list(angulos)) if min(lados) > 0 else None


def anillos(top):
    """Anillos de 5 o 6 átomos pesados, cada uno en orden (el camino más corto entre los dos átomos de un enlace sin
    usarlo, por anchura)"""
    pesado = [z > 1 for z in top.z]
    vistos, res = set(), []
    for a, b in top.enlaces:
        if not (pesado[a] and pesado[b]) or sum(pesado[v] for v in top.vecinos[a]) < 2 \
                or sum(pesado[v] for v in top.vecinos[b]) < 2:
            continue
        previo = {a: None}
        frente = [a]
        for _ in range(5):
            nuevo = []
            for u in frente:
                for v in top.vecinos[u]:
                    if pesado[v] and v not in previo and not (u == a and v == b):
                        previo[v] = u
                        nuevo.append(v)
            frente = nuevo
            if b in previo:
                break
        if b not in previo:
            continue
        camino, x = [], b
        while x is not None:
            camino.append(x)
            x = previo[x]
        if len(camino) in (5, 6) and frozenset(camino) not in vistos:
            vistos.add(frozenset(camino))
            res.append(camino)
    return res


def _resta(p, q):
    return [p[0] - q[0], p[1] - q[1], p[2] - q[2]]


def _imagen(d, celda):
    """d en su imagen más corta en la celda (utils.imagen_minima: también un octaedro), o d sin celda"""
    return list(imagen_minima(d, celda)) if celda else d


def _dentro(punto2d, poligono):
    """¿El punto está dentro del polígono (2D, en orden)? (rayo)"""
    x, y = punto2d
    dentro = False
    n = len(poligono)
    for i in range(n):
        x1, y1 = poligono[i]
        x2, y2 = poligono[(i + 1) % n]
        if (y1 > y) != (y2 > y) and x < (x2 - x1) * (y - y1) / ((y2 - y1) or 1e-12) + x1:
            dentro = not dentro
    return dentro


def _cruz(p, q):
    return [p[1] * q[2] - p[2] * q[1], p[2] * q[0] - p[0] * q[2], p[0] * q[1] - p[1] * q[0]]


def rejilla_periodica(celda):
    """(rec, n): los vectores recíprocos de la celda (r · rec[k] es la coordenada fraccionaria k de r) y cuántas
    casillas de la rejilla caben en cada dirección, cada una con al menos CELDA entre sus dos caras: un punto a <=
    CELDA de otro, en su imagen más cercana, cae en su casilla o en una vecina, también en un octaedro truncado"""
    a, b, c = celda
    caras = (_cruz(b, c), _cruz(c, a), _cruz(a, b))
    vol = sum(a[k] * caras[0][k] for k in range(3))
    rec = [[x / vol for x in v] for v in caras]
    return rec, [max(1, int(abs(vol) / math.sqrt(sum(x * x for x in v)) // CELDA)) for v in caras]


def anillos_atravesados(top, xyz, caja):
    """[(anillo, (a, b))]: enlaces entre pesados que pasan por dentro de un anillo (con la caja, los tres vectores de
    su celda: por la imagen más cercana)"""
    rings = anillos(top)
    if not rings:
        return []
    pesado = [z > 1 for z in top.z]
    # con caja, una rejilla en coordenadas fraccionarias que la llena justa (índices 0..n-1, vecinas por la imagen
    # periódica). Antes con los lados de una caja ortorrómbica, que con los vectores de un octaedro no vale
    rec, n_celdas = rejilla_periodica(caja) if caja else (None, None)

    def celda_de(p):
        if caja:
            return [int((sum(p[e] * rec[k][e] for e in range(3)) % 1.0) * n_celdas[k]) % n_celdas[k]
                    for k in range(3)]
        return [int(math.floor(p[k] / CELDA)) for k in range(3)]

    rejilla = {}
    for a, b in top.enlaces:
        if pesado[a] and pesado[b]:
            m = [(xyz[a][k] + xyz[b][k]) / 2 for k in range(3)]
            rejilla.setdefault(tuple(celda_de(m)), []).append((a, b))
    res = []
    for anillo in rings:
        pts = [xyz[i] for i in anillo]
        c = [sum(p[k] for p in pts) / len(pts) for k in range(3)]
        # normal de Newell y una base del plano
        nx = ny = nz = 0.0
        for i, p in enumerate(pts):
            q = pts[(i + 1) % len(pts)]
            nx += (p[1] - q[1]) * (p[2] + q[2])
            ny += (p[2] - q[2]) * (p[0] + q[0])
            nz += (p[0] - q[0]) * (p[1] + q[1])
        largo = math.sqrt(nx * nx + ny * ny + nz * nz) or 1.0
        n = [nx / largo, ny / largo, nz / largo]
        u = _resta(pts[0], c)
        lu = math.sqrt(sum(x * x for x in u)) or 1.0
        u = [x / lu for x in u]
        v = [n[1] * u[2] - n[2] * u[1], n[2] * u[0] - n[0] * u[2], n[0] * u[1] - n[1] * u[0]]
        poligono = [(sum(_resta(p, c)[k] * u[k] for k in range(3)), sum(_resta(p, c)[k] * v[k] for k in range(3)))
                    for p in pts]
        cerca = set(anillo) | {w for i in anillo for w in top.vecinos[i]}
        celda = celda_de(c)
        claves = []  # con menos de tres casillas en una dirección, la de -1 y la de +1 son la misma: una vez
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    clave = [celda[0] + dx, celda[1] + dy, celda[2] + dz]
                    if n_celdas:
                        clave = tuple(clave[k] % n_celdas[k] for k in range(3))
                    if tuple(clave) not in claves:
                        claves.append(tuple(clave))
        for clave in claves:
            for a, b in rejilla.get(clave, []):
                if a in cerca or b in cerca:
                    continue
                pa = _imagen(_resta(xyz[a], c), caja)        # respecto al centro del anillo
                pb = [pa[k] + _imagen(_resta(xyz[b], xyz[a]), caja)[k] for k in range(3)]
                da = sum(pa[k] * n[k] for k in range(3))
                db = sum(pb[k] * n[k] for k in range(3))
                if da * db >= 0 or abs(da) < 0.05 or abs(db) < 0.05:
                    continue
                t = da / (da - db)
                x = [pa[k] + t * (pb[k] - pa[k]) for k in range(3)]
                if _dentro((sum(x[k] * u[k] for k in range(3)), sum(x[k] * v[k] for k in range(3))),
                           poligono):
                    res.append((anillo, (a, b)))
    return res


def _volumen(c, a, b, d):
    p, q, r = _resta(a, c), _resta(b, c), _resta(d, c)
    return p[0] * (q[1] * r[2] - q[2] * r[1]) - p[1] * (q[0] * r[2] - q[2] * r[0]) + p[2] * (q[0] * r[1] - q[1] * r[0])


def quirales_invertidos(top, ini, fin):
    """[átomo]: centros (4 vecinos, como mucho un H) cuyo volumen con signo cambia de signo"""
    res = []
    for c, vec in enumerate(top.vecinos):
        pesados = sorted(v for v in vec if top.z[v] > 1)
        if len(vec) != 4 or len(pesados) < 3:
            continue
        a, b, d = pesados[:3]
        v0 = _volumen(ini[c], ini[a], ini[b], ini[d])
        v1 = _volumen(fin[c], fin[a], fin[b], fin[d])
        if abs(v0) > VOLUMEN_MIN and v0 * v1 < 0:
            res.append(c)
    return res


# Un C=C de verdad mide 1,33-1,35 Å (aromático 1,38-1,40); entre dos C sp2 con un enlace sencillo (un biarilo, el
# vinilo del hemo, una amidina en un arilo, un polieno) 1,44-1,49: girar ese no es un cambio cis/trans. Antes se
# miraban todos, y un anillo que gira (bifenilo: la misma molécula) paraba la producción
DOBLE_MAXIMO = 1.40


def enlaces_dobles(top, ini=None):
    """[(a, b, c, d, tipo)]: C=C (dos C con 3 vecinos, sin O, a menos de DOBLE_MAXIMO en la estructura de partida
    ini) y amidas (C con 3 vecinos y un O de un solo vecino, N con 3 vecinos): el diedro de los átomos pesados a cada
    lado"""
    res = []
    for b, c in top.enlaces:
        if top.z[b] == 7 and top.z[c] == 6:
            b, c = c, b
        if top.z[b] != 6 or len(top.vecinos[b]) != 3 or len(top.vecinos[c]) != 3:
            continue
        o_b = [v for v in top.vecinos[b] if top.z[v] == 8]
        if top.z[c] == 6 and not o_b and not any(top.z[v] == 8 for v in top.vecinos[c]):
            if ini is not None and math.sqrt(sum((x - y) ** 2 for x, y in zip(ini[b], ini[c]))) > DOBLE_MAXIMO:
                continue
            tipo = "C=C"
        elif top.z[c] == 7 and len(o_b) == 1 and len(top.vecinos[o_b[0]]) == 1:
            tipo = "amide"
        else:
            continue
        a = sorted(v for v in top.vecinos[b] if v != c and top.z[v] > 1 and v not in o_b)
        d = sorted(v for v in top.vecinos[c] if v != b and top.z[v] > 1)
        if a and d:
            res.append((a[0], b, c, d[0], tipo))
    return res


def isomeros_cambiados(top, ini, fin):
    """[(a, b, c, d, tipo, antes, después)]: los que pasan de cis (|diedro| < 60) a trans (> 120) o al revés"""
    res = []
    for a, b, c, d, tipo in enlaces_dobles(top, ini):
        x0 = diedro(ini[a], ini[b], ini[c], ini[d])
        x1 = diedro(fin[a], fin[b], fin[c], fin[d])
        if (abs(x0) < 60 and abs(x1) > 120) or (abs(x0) > 120 and abs(x1) < 60):
            res.append((a, b, c, d, tipo, round(x0), round(x1)))
    return res


def nucleos_deformados(top, ini, fin):
    """[(i, j, distancia antes, después)] de los pares de metales de un mismo residuo que se acercan a menos de
    NUCLEO_MINIMO o cuya distancia cambia más de NUCLEO_CAMBIO (sin imagen periódica: un residuo no se parte)"""
    res = []
    for r in range(len(top.residuos)):
        metales = [i for i in top.atomos(r) if top.z[i] in Z_METALES]
        for k, i in enumerate(metales):
            for j in metales[k + 1:]:
                d0 = math.sqrt(sum((p - q) ** 2 for p, q in zip(ini[i], ini[j])))
                d1 = math.sqrt(sum((p - q) ** 2 for p, q in zip(fin[i], fin[j])))
                if d1 < NUCLEO_MINIMO or abs(d1 - d0) > NUCLEO_CAMBIO:
                    res.append((i, j, d0, d1))
    return res


def etiqueta(top, i):
    """'PHE 45@CZ' (número de residuo del top, el de cpptraj y VMD)"""
    r = top.residuo_de[i]
    return f"{top.residuos[r]} {r + 1}@{top.nombres[i]}"


def comprobar(top_ruta, inicial, final, mdouts=(), en_proyecto=True):
    top = Top(top_ruta)
    ini, fin = leer_coordenadas(inicial), leer_coordenadas(final)
    if len(ini) != len(top.nombres) or len(fin) != len(top.nombres):
        raise ValueError(f"atoms: {top_ruta} {len(top.nombres)}, {inicial} {len(ini)}, {final} {len(fin)}")
    atravesados = anillos_atravesados(top, fin, caja_de(final))
    quirales = quirales_invertidos(top, ini, fin)
    isomeros = isomeros_cambiados(top, ini, fin)
    nucleos = nucleos_deformados(top, ini, fin)
    res = {
        "ok": not (atravesados or quirales or isomeros or nucleos),
        "anillos": [{"anillo": f"{top.residuos[top.residuo_de[an[0]]]} {top.residuo_de[an[0]] + 1}",
                     "atomos_anillo": [a + 1 for a in an], "enlace": [etiqueta(top, a), etiqueta(top, b)],
                     "atomos_enlace": [a + 1, b + 1]} for an, (a, b) in atravesados],
        "quirales": [{"atomo": etiqueta(top, c), "indice": c + 1} for c in quirales],
        "isomeros": [{"tipo": t, "atomos": [etiqueta(top, x) for x in (a, b, c, d)], "antes": x0, "despues": x1}
                     for a, b, c, d, t, x0, x1 in isomeros],
        "nucleos": [{"atomos": [etiqueta(top, i), etiqueta(top, j)], "indices": [i + 1, j + 1], "antes": round(d0, 3),
                     "despues": round(d1, 3)} for i, j, d0, d1 in nucleos],
        "inicial": os.path.basename(inicial), "final": os.path.basename(final),
        "membrana": bool(lipidos_de(top)),
    }
    # cómo acabó cada paso (sus salidas): el GMAX y su átomo, y si es de uno de los problemas o está a su lado
    en_problema = [x for an, (a, b) in atravesados for x in list(an) + [a, b]] + list(quirales) \
        + [x for a, b, c, d, _, _, _ in isomeros for x in (a, b, c, d)]
    res["minimizacion"] = minimizacion(top, mdouts, en_problema)
    res["sin_converger"] = bool(sin_converger(res["minimizacion"]))
    problemas = [list(an) + [a, b] for an, (a, b) in atravesados] + [[c] + list(top.vecinos[c]) for c in quirales] \
        + [[a, b, c, d] for a, b, c, d, _, _, _ in isomeros]
    res["empaquetado"] = del_empaquetado(problemas, [top.residuos[r] for r in top.residuo_de],
                                         lipidos_de(top))
    # makep min en un proyecto: se puede seguir con makep min --continue (el menú 5.1 no lo tiene)
    res["en_proyecto"] = bool(en_proyecto)
    return res


def del_empaquetado(problemas, residuo, lipidos):
    """¿Son todos problemas del empaquetado, los que arregla otro (--repack)? Cada uno (los átomos que lo forman)
    con algún átomo de un lípido: una cola metida por el anillo de una Phe, lo típico de packmol, mezcla proteína y
    lípido. Antes se pedía que todos los átomos fueran de lípidos, y ese caso mandaba a rehacer el build, que
    reutiliza el mismo empaquetado. residuo = el nombre del residuo de cada átomo"""
    return bool(problemas) and all(any(residuo[x] in lipidos for x in atomos) for atomos in problemas)


def como_seguir(res):
    """Cómo se sigue minimizando: makep min --continue en un proyecto (o un min_check.json de antes), y fuera de uno
    (el menú 5.1, que no lo tiene) minimizar otra vez desde la estructura minimizada"""
    return SEGUIR if res.get("en_proyecto", True) else SEGUIR_MENU


def nota_sin_converger(res):
    """Lo que se dice de una minimización que paró por pasos con el GMAX alto (makep min al acabar, makep replicas
    antes de empezar y makep status), o None"""
    d = sin_converger(res.get("minimizacion") or [])
    if not d:
        return None
    que = (f"A median GMAX of {gmax_de(d):.3g} kcal/mol/A in its last {d['informes']} reports (over "
           f"{GMAX_SIN_CONVERGER:g})" if d.get("informes", 1) > 1 else
           f"A GMAX over {GMAX_SIN_CONVERGER:g} kcal/mol/A after the last cycle")
    return (f"note: {texto_paso(d)}. {que}: the system is not minimized yet. To minimize further from there: "
            f"{como_seguir(res)}")


def texto_status(res, con_replicas=False):
    """Lo que makep status añade a la línea de una minimización sin problemas que paró por pasos con el GMAX alto:
    ', not converged: stopped at its 5000 cycles with GMAX 14 kcal/mol/A at OL 634@C110, median 15.5 in its last 10
    reports (makep min -q <queue> --continue minimizes further)'. Con réplicas hechas desde ella no propone seguir"""
    ultimo = (res.get("minimizacion") or [{}])[-1]
    return (f", not converged: stopped at its {ultimo.get('pasos')} cycles with GMAX "
            f"{ultimo.get('gmax', 0):.3g} kcal/mol/A at {ultimo.get('etiqueta') or '?'}"
            + (f", median {ultimo['gmax_mediana']:.3g} in its last {ultimo['informes']} reports"
               if ultimo.get("informes", 1) > 1 else "")
            + ("" if con_replicas else f" ({SEGUIR} minimizes further)"))


def lineas_informe(res):
    """El resumen para el log (y para makep replicas / status)"""
    pasos = ["Minimization: " + texto_paso(d) for d in res.get("minimizacion") or []]
    if res["ok"]:
        nota = nota_sin_converger(res)
        return pasos + ["Structure check: no ring pierced by a bond, no chiral centre inverted, no cis/trans flip"
                        + (", no cluster core deformed" if "nucleos" in res else "")] + ([nota] if nota else [])
    lin = pasos + ["ERROR: the minimized structure has problems that MD will not fix (min_check.json):"]
    if res["anillos"]:
        lin.append(f"  {len(res['anillos'])} ring(s) pierced by a bond:")
        lin += [f"    ring of {x['anillo']} pierced by {x['enlace'][0]} - {x['enlace'][1]}"
                for x in res["anillos"][:MAX_LISTA]]
    if res["quirales"]:
        lin.append(f"  {len(res['quirales'])} chiral centre(s) inverted with respect to the build: "
                   + ", ".join(x["atomo"] for x in res["quirales"][:MAX_LISTA]))
    if res["isomeros"]:
        lin.append(f"  {len(res['isomeros'])} cis/trans flip(s):")
        lin += [f"    {x['tipo']} {' '.join(x['atomos'])}: {x['antes']} -> {x['despues']} degrees"
                for x in res["isomeros"][:MAX_LISTA]]
    if res.get("nucleos"):
        lin.append(f"  {len(res['nucleos'])} metal-metal distance(s) of a cluster core changed by more than "
                   f"{NUCLEO_CAMBIO:g} Å or below {NUCLEO_MINIMO:g} Å: " + ", ".join(
                       f"{x['atomos'][0]}-{x['atomos'][1].split('@')[1]} {x['antes']:.2f} -> {x['despues']:.2f} Å"
                       for x in res["nucleos"][:MAX_LISTA]))
        lin.append("  The metals of a cluster do not see each other (they are 1-3 pairs): only the bonds and angles of "
                   "the site hold the core. Look at the force constants of the site (parameters/metal_*/site.json: "
                   "constantes_cero, angulos_empiricos, and mcpb_angles = floor in system.conf)")
    falta = sin_converger(res.get("minimizacion") or [])
    # un problema del empaquetado: con membrana y cada problema con algún átomo de un lípido (un min_check.json de
    # antes no lo dice: con membrana, sí)
    del_empaquetado = res.get("membrana", True) and res.get("empaquetado", res.get("solo_lipidos", True))
    if (res["anillos"] or res["quirales"] or res["isomeros"]) and falta:
        # la minimización paró por pasos con el GMAX alto: no ha acabado, y el problema puede ser de eso y no del
        # empaquetado (ni de la estructura de partida). Seguir minimizando antes de rehacer nada
        lin.append(f"  But {falta['paso']} stopped at its {falta['pasos']} cycles with a GMAX of {falta['gmax']:.3g} "
                   f"kcal/mol/A ({texto_mediana(falta)}over {GMAX_SIN_CONVERGER:g}) at "
                   f"{falta.get('etiqueta') or falta['nombre']}"
                   + (", an atom of one of those problems or bonded to one" if falta.get("en_problema") else "")
                   + ": the system is not minimized yet, so this need not be "
                   + ("the packing" if del_empaquetado else "the starting structure")
                   + f". Minimize further first: {como_seguir(res)}"
                   + (". Only if the problem is still there with a low GMAX, another packing (makep system build -q "
                      "<queue> --overwrite --repack)." if del_empaquetado else
                      ". Only if the problem is still there with a low GMAX, look at those residues in the build."))
    elif (res["anillos"] or res["quirales"] or res["isomeros"]) and del_empaquetado:
        lin.append("  With a membrane, rebuild it with another packing (makep system build -q <queue> --overwrite "
                   "--repack) and minimize again.")
    elif res["anillos"] or res["quirales"] or res["isomeros"]:
        # sin membrana (antes salía el consejo del empaquetado también): lo de la estructura de partida
        lin.append("  Look at those residues in the build (01_build/): a clash in the starting structure or wrong "
                   "parameters of a ligand. Fix it, rebuild (makep system build -q <queue> --overwrite) and minimize "
                   "again.")
    lin.append("  To go on anyway: makep replicas ... --ignore-min-check")
    return lin


def leer(carpeta="."):
    """min_check.json de una carpeta (o None)"""
    return leer_json(os.path.join(carpeta, FICHERO))


def main(argv=None):
    p = argparse.ArgumentParser(description="Check of the minimized structure: pierced rings, inverted chiral "
                                            "centres, cis/trans flips, cluster cores")
    p.add_argument("--top", required=True)
    p.add_argument("--initial", required=True, help="Structure before the minimization (the build)")
    p.add_argument("--final", required=True, help="Minimized structure")
    p.add_argument("--mdout", nargs="*", default=[], help="Outputs of the minimization steps, in their order (min0.o "
                   "min1.o min2.o): how each one ended (RMS, GMAX and its atom, converged or stopped at its cycles)")
    p.add_argument("--project", action="store_true",
                   help="The minimization is the one of makep min in a project: the advice to minimize further is "
                        "makep min --continue")
    p.add_argument("--out", default=FICHERO)
    args = p.parse_args(argv)
    res = comprobar(args.top, args.initial, args.final, [x for x in args.mdout if os.path.isfile(x)], args.project)
    with open(args.out, "w") as f:
        json.dump(res, f, indent=1)
    print("\n".join(lineas_informe(res)))
    return 0 if res["ok"] else PROBLEMAS


if __name__ == "__main__":
    sys.exit(main())
