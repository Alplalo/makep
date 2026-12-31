# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
La membrana a lo largo de la dinámica: grosor, área por lípido y orden de las colas (makep submit-membrane).

Lee los trozos de la producción, no la trayectoria completa: fulltraj alinea la proteína con rms y gira la membrana
(su normal deja de ser z). cpptraj saca de cada grupo de trozos solo los átomos de los lípidos y los CA de la
proteína (un NetCDF en el scratch que se borra al leerlo) y lo demás va con numpy (utils.netcdf_variables: sin scipy).

- Lípido = una molécula hecha de residuos de MEMBRANE_RESIDUES (en Lipid21 tres: cola, cabeza y cola, POPC = PA +
  PC + OL; un lípido de GAFF suele ser uno). Su cabeza: la media de sus P, o su O si no tiene P (colesterol).
- Hojas: en cada frame, por la z de la cabeza respecto al centro de la bicapa (media circular con la caja: vale aunque
  la bicapa cruce el borde en z).
- Grosor: z media de las cabezas con P de la hoja de arriba menos la de las de abajo (distancia P-P).
- Área por lípido: la de la caja (Lx·Ly / lípidos de la hoja: con proteína la sobrestima) y la de Voronoi de cada
  lípido en su hoja (rejilla de ~1 Å en xy con la caja periódica: cada punto, del lípido o del CA más cercano; los CA
  de la proteína que están en esa hoja se llevan su parte), por especie.
- Orden: S_CD = <(3 cos²θ - 1)/2> de los C-H de cada carbono respecto a z (lo que mide la RMN de deuterio), por
  carbono de cada cola (residuo de cola en Lipid21) o de cada lípido de un residuo. En las figuras, -S_CD.
- Perfil radial alrededor de la proteína: en cada frame, el eje de la proteína (el centro de sus CA en xy, con la
  proteína entera) y, en anillos de --ring-width Å a su alrededor (en xy, con la caja periódica, hasta la mitad del
  lado menor de la caja), la z media de las cabezas con P de cada hoja respecto al plano medio de la bicapa y el
  grosor P-P del anillo: si la membrana se adelgaza, se engrosa o se dobla junto a la proteína.

Resultados en membrane_results/ (thickness.dat, apl.dat, order.dat, radial.dat, summary.json y metadatos) y plots en
plots_membrane/.
"""

import argparse
import json
import math
import os
import re
import sys

import estilo
import numpy as np
from matplotlib.markers import CARETDOWNBASE, CARETUPBASE

try:  # el árbol de los vecinos del Voronoi; sin scipy, todas las parejas como antes
    from scipy.spatial import cKDTree
except ImportError:
    cKDTree = None

from analisis import AnalisisAP
from utils import (run_cpptraj, netcdf_variables, indices_to_cpptraj_mask, guardar_meta, AYUDA_TRAMO, resumen_serie,
                   residuos_top, atomos_por_residuo, primer_atomo_residuos, enlaces_top, numeros_atomicos,
                   con_membrana, LIPIDOS_MINIMO)

parser = argparse.ArgumentParser(description="Membrane: thickness, area per lipid and order parameters of the tails")
parser.add_argument("--range", "--tramo", dest="tramo", default="all", help=AYUDA_TRAMO + " (default: all)")
parser.add_argument("--stride", type=int, default=10, help="One frame out of N of the chunks (default: 10)")
parser.add_argument("--ring-width", type=float, default=5.0,
                    help="Width of the rings of the radial profile around the protein (Å, default: 5)")
args = parser.parse_args()
if args.stride < 1:
    print("- ERROR: --stride must be >= 1")
    sys.exit(1)
if not args.ring_width > 0:
    print("- ERROR: --ring-width must be > 0")
    sys.exit(1)

ap = AnalisisAP()

print(" --------------")
print("|   MEMBRANE   |")
print(" --------------")
print("")

RESULTADOS = "membrane_results"
PLOTS = "plots_membrane"
REJILLA = 1.0          # Å: lado de las celdas de la rejilla del área de Voronoi
MAX_PUNTOS = 40000     # celdas por hoja como mucho (una caja grande, celdas mayores)
LOSA = 5.0             # Å más allá de las cabezas medias de una hoja en los que un CA de la proteína aún ocupa sitio
TROZOS_POR_PASADA = 10
# El perfil radial: el anillo junto a la proteína y el de fuera que se dan en el resumen, los primeros con cabezas con
# P en las dos hojas en al menos esta fracción de los frames (los de dentro pueden quedar vacíos bajo la proteína)
FRACCION_ANILLO = 0.5
# Colas y cabezas de Lipid21/Lipid14 para el nombre del lípido (PA + PC + OL = POPC)
COLAS = {"PA": "P", "OL": "O", "ST": "S", "MY": "M", "LAL": "L", "LA": "L", "AR": "A", "DHA": "D"}
CABEZAS = {"PC": "PC", "PE": "PE", "PS": "PS", "PGR": "PG", "PGS": "PG", "PG": "PG", "PH-": "PA",
           "PI": "PI", "PI3": "PI3", "PI4": "PI4", "PI5": "PI5"}   # las de PI son de Lipid_ext
CARDIOLIPINA = "CLI"   # Lipid_ext: la cabeza de una cardiolipina, con 4 colas (PA CLI OL PA OL = POPOCL)
RE_CARBONO_LIPID21 = re.compile(r"^C1(\d+)$")  # C12 ... C118: el carbono 2 ... 18 de la cola

############### TOPOLOGÍA: LÍPIDOS, CABEZAS, C-H Y CA ################

archivo_top = ap.busca_top_original()
print(f"- Topology: {archivo_top}")
residuos = residuos_top(archivo_top)
atomos = atomos_por_residuo(archivo_top)
primeros = primer_atomo_residuos(archivo_top)
z_atomico = numeros_atomicos(archivo_top)
enlaces = enlaces_top(archivo_top)
residuo_de = np.zeros(primeros[-1], dtype=int)
for r in range(len(residuos)):
    residuo_de[primeros[r]:primeros[r + 1]] = r

es_lipido = [r in ap.MEMBRANE_RESIDUES for r in residuos]
if not con_membrana(residuos, ap.MEMBRANE_RESIDUES):
    print(f"- ERROR: {archivo_top} has no membrane (at least {LIPIDOS_MINIMO} residues of MEMBRANE_RESIDUES in "
          "config.py)")
    sys.exit(1)

# Moléculas de lípido: residuos de lípido unidos por un enlace (en Lipid21, cola-cabeza-cola)
padre = list(range(len(residuos)))


def raiz(r):
    while padre[r] != r:
        padre[r] = padre[padre[r]]
        r = padre[r]
    return r


vecinos = {}
for a, b in enlaces:
    ra, rb = residuo_de[a], residuo_de[b]
    vecinos.setdefault(a, []).append(b)
    vecinos.setdefault(b, []).append(a)
    if ra != rb and es_lipido[ra] and es_lipido[rb]:
        padre[raiz(ra)] = raiz(rb)
moleculas = {}
for r in range(len(residuos)):
    if es_lipido[r]:
        moleculas.setdefault(raiz(r), []).append(r)
moleculas = sorted(moleculas.values())


def nombre_cola(especie, nombre, k, repetida):
    """El nombre de una cola de un lípido de varios residuos (Lipid21) para su orden: su especie y su residuo ('POPC
    PA'), y con dos colas del mismo nombre (DPPC: PA, PA), cuál ('DPPC PA 2'). Antes solo el residuo: la PA de un
    POPC y la de un POPE, o las dos de un DPPC, se promediaban juntas"""
    return f"{especie} {nombre}" + (f" {k}" if repetida else "")


def nombre_lipido(res):
    """POPC para PA + PC + OL (Lipid21), DOPC para OL + PC + OL... o el residuo de un lípido de un residuo"""
    nombres = [residuos[r] for r in res]
    if len(nombres) == 1:
        return nombres[0]
    cabeza = [n for n in nombres if n in CABEZAS]
    colas = [n for n in nombres if n in COLAS]
    if len(cabeza) == 1 and len(colas) == 2 and len(nombres) == 3:
        letras = [COLAS[c] for c in colas]
        return ("D" + letras[0] if letras[0] == letras[1] else "".join(letras)) + CABEZAS[cabeza[0]]
    if nombres.count(CARDIOLIPINA) == 1 and len(colas) == 4 and len(nombres) == 5:  # los nombres de packmol-memgen
        letras = [COLAS[c] for c in colas]
        return ("T" + letras[0] if len(set(letras)) == 1 else "".join(letras)) + "CL"
    return "/".join(nombres)


lipidos = []  # {"especie", "residuos", "cabeza": [átomos], "p": bool}
for res in moleculas:
    todos = [i for r in res for i in range(primeros[r], primeros[r + 1])]
    fosforos = [i for i in todos if z_atomico[i] == 15]
    oxigenos = [i for i in todos if z_atomico[i] == 8]
    lipidos.append({"especie": nombre_lipido(res), "residuos": res,
                    "cabeza": fosforos or oxigenos[:1] or todos[:1], "p": bool(fosforos)})
especies = sorted({lp["especie"] for lp in lipidos})
print(f"- {len(lipidos)} lipids: " + ", ".join(f"{sum(lp['especie'] == s for lp in lipidos)} {s}" for s in especies))

# C-H de las colas (S_CD): en Lipid21 los residuos de cola; en un lípido de un residuo, sus carbonos. Sin los
# esteroles (sin P: el colesterol no tiene cola de acilo)
pares_ch, claves = [], []   # (C, H) y su clave (cola, carbono)
indice_clave, posicion_de = {}, {}


def colas_acilo(ats):
    """[(cola, [(carbono, posición)])] de un lípido de un residuo (CHARMM: POPC entero): cada cadena desde el C=O de
    su éster (o de su amida, la de una esfingomielina), C2, C3... siguiendo los carbonos. sn-1 si el éster va a un CH2
    del glicerol, sn-2 si a un CH. Antes se tomaban todos los C-H del residuo como una cola: la colina, el glicerol y
    las dos colas juntos"""
    res = []
    for c in ats:
        if z_atomico[c] != 6:
            continue
        oxigenos = [v for v in vecinos.get(c, []) if z_atomico[v] == 8]
        doble = [v for v in oxigenos if len(vecinos.get(v, [])) == 1]
        puente = [v for v in oxigenos if len(vecinos.get(v, [])) == 2] + [
            v for v in vecinos.get(c, []) if z_atomico[v] == 7]
        if len(doble) != 1 or len(puente) != 1:
            continue
        etiqueta = "N-acyl"
        if z_atomico[puente[0]] == 8:
            g = next((v for v in vecinos[puente[0]] if v != c), None)
            n_h = sum(1 for v in vecinos.get(g, []) if z_atomico[v] == 1)
            etiqueta = {2: "sn-1", 1: "sn-2"}.get(n_h, "acyl")
        cadena, previo = [], c
        actual = next((v for v in vecinos.get(c, []) if z_atomico[v] == 6), None)
        while actual is not None and len(cadena) < 40:
            cadena.append((actual, len(cadena) + 2))
            siguientes = [v for v in vecinos.get(actual, []) if z_atomico[v] == 6 and v != previo]
            previo, actual = actual, (siguientes[0] if len(siguientes) == 1 else None)
        res.append((etiqueta, cadena))
    return res


def apuntar(clave, i, posicion):
    """Los C-H del carbono i con su clave (solo si tiene H)"""
    for j in vecinos.get(i, []):
        if z_atomico[j] == 1:
            if clave not in indice_clave:
                indice_clave[clave] = len(claves)
                claves.append(clave)
                posicion_de[clave] = posicion
            pares_ch.append((i, j, indice_clave[clave]))


for lp in lipidos:
    if not lp["p"]:
        continue
    if len(lp["residuos"]) == 1:
        r = lp["residuos"][0]
        for etiqueta, cadena in colas_acilo(range(primeros[r], primeros[r + 1])):
            for i, posicion in cadena:
                apuntar((f"{lp['especie']} {etiqueta}", atomos[r][i - primeros[r]]), i, posicion)
        continue
    cabezas = {residuo_de[i] for i in lp["cabeza"]}
    colas_lp = [r for r in lp["residuos"] if r not in cabezas]
    for k, r in enumerate(colas_lp, start=1):
        cola = nombre_cola(lp["especie"], residuos[r], k, sum(residuos[x] == residuos[r] for x in colas_lp) > 1)
        for i in range(primeros[r], primeros[r + 1]):
            if z_atomico[i] == 6:
                apuntar((cola, atomos[r][i - primeros[r]]), i, None)

proteina = [r - 1 for r in ap.proteina(residuos, archivo_top)]
ca = [primeros[r] + atomos[r].index("CA") for r in proteina if "CA" in atomos[r]]
print(f"- {len(pares_ch)} tail C-H bonds in {len(claves)} carbons, {len(ca)} protein CA")

# Lo que saca cpptraj (en el orden del top) y dónde queda cada átomo
guardar = sorted({i for lp in lipidos for r in lp["residuos"] for i in range(primeros[r], primeros[r + 1])}
                 | set(ca))
posicion = {i: k for k, i in enumerate(guardar)}
mascara = ":" + indices_to_cpptraj_mask([r + 1 for r in range(len(residuos)) if es_lipido[r]])
if proteina:
    mascara = f"({mascara})|((:{indices_to_cpptraj_mask([r + 1 for r in proteina])})&@CA)"

cab_atomos = np.array([posicion[i] for lp in lipidos for i in lp["cabeza"]])
# los pesados de los lípidos (cabezas y colas): el centro de la bicapa sale de ellos
lip_pesados = np.array([posicion[i] for lp in lipidos for r in lp["residuos"] for i in range(primeros[r], primeros[r + 1])
                        if z_atomico[i] > 1])
cab_lipido = np.array([k for k, lp in enumerate(lipidos) for _ in lp["cabeza"]])
cab_n = np.bincount(cab_lipido, minlength=len(lipidos))
con_p = np.array([lp["p"] for lp in lipidos])
especie_de = np.array([especies.index(lp["especie"]) for lp in lipidos])
c_idx = np.array([posicion[c] for c, _, _ in pares_ch], dtype=int)
h_idx = np.array([posicion[h] for _, h, _ in pares_ch], dtype=int)
clave_idx = np.array([k for _, _, k in pares_ch], dtype=int)
ca_idx = np.array([posicion[i] for i in ca], dtype=int)

############### TROZOS Y TRAMO ################

# trajin de cada trozo con los frames del tramo (numeración global: frame g = offset + local)
trozos, total, inicio, fin, _, lecturas, _, ns_frame = ap.tramo_trozos(args.tramo, args.stride)

scratch = os.path.join(ap.scratch_dir, RESULTADOS)
plots = os.path.join(ap.scratch_dir, PLOTS)
os.makedirs(scratch, exist_ok=True)
os.makedirs(plots, exist_ok=True)

############### CADA FRAME ################


def imagen(v, caja):
    """Vectores con la imagen mínima (caja ortorrómbica)"""
    return v - caja * np.round(v / caja)


def centro_bicapa(z, lz):
    """z del plano medio de la bicapa: la media circular en z (periódica, Lz) de los pesados de todos los lípidos, que
    llenan la bicapa de una cabeza a la otra y no el agua. Antes, de las cabezas solas: con la bicapa más gruesa que
    media caja (poca agua) la media caía en el centro del agua, las hojas se cambiaban y 40 Å de grosor salían 20"""
    angulo = 2 * np.pi * np.asarray(z) / lz
    return math.atan2(np.sin(angulo).mean(), np.cos(angulo).mean()) * lz / (2 * np.pi)


def areas_voronoi(xy, caja):
    """Área (Å²) de la celda de Voronoi en xy de cada punto, con la caja periódica: una rejilla de celdas de ~REJILLA
    Å, cada celda para el punto más cercano (con un empate, el primero). Con scipy, los dos más cercanos de cada celda
    en un árbol con la caja periódica, y solo las celdas con los dos casi a la misma distancia contra todos los puntos,
    como sin él: el mismo punto en cada celda (antes todas las celdas contra todos los puntos, 4,9 de 6,1 s del job en
    una membrana de 256 lípidos)"""
    lx, ly = caja
    nx, ny = max(1, math.ceil(lx / REJILLA)), max(1, math.ceil(ly / REJILLA))
    if nx * ny > MAX_PUNTOS:
        f = math.sqrt(nx * ny / MAX_PUNTOS)
        nx, ny = max(1, int(nx / f)), max(1, int(ny / f))
    gx, gy = np.meshgrid((np.arange(nx) + 0.5) * lx / nx, (np.arange(ny) + 0.5) * ly / ny, indexing="ij")
    rejilla = np.column_stack([gx.ravel(), gy.ravel()])
    caja_xy = np.array([lx, ly])

    def mas_cercano(filas):  # contra todos los puntos: el primero de los que empatan
        d = imagen(rejilla[filas, None, :] - xy[None, :, :], caja_xy)
        return np.argmin((d ** 2).sum(axis=2), axis=1)

    if cKDTree is None or len(xy) < 2:
        cuenta = np.zeros(len(xy), dtype=int)
        for k in range(0, len(rejilla), 4000):  # por bloques: celdas x puntos
            cuenta += np.bincount(mas_cercano(slice(k, k + 4000)), minlength=len(xy))
        return cuenta * (lx * ly / (nx * ny))
    # el árbol pide los puntos en [0, L): uno que el floor de analizar deja justo en L va a 0 (el mismo punto)
    arbol = cKDTree(np.where(xy >= caja_xy, xy - caja_xy, xy), boxsize=caja_xy)
    distancia, vecino = arbol.query(rejilla, k=2)
    dueno = vecino[:, 0].copy()
    dudas = np.flatnonzero(distancia[:, 1] - distancia[:, 0] <= 64 * np.finfo(float).eps * max(1.0, lx, ly))
    for k in range(0, len(dudas), 4000):
        dueno[dudas[k:k + 4000]] = mas_cercano(dudas[k:k + 4000])
    return np.bincount(dueno, minlength=len(xy)) * (lx * ly / (nx * ny))


series = {"tiempo": [], "grosor": [], "z_arriba": [], "z_abajo": [], "n_arriba": [], "n_abajo": [], "lx": [],
          "ly": [], "apl_arriba": [], "apl_abajo": [], "voronoi": []}
suma_scd = np.zeros(len(claves))
n_scd = np.zeros(len(claves))
vor_suma = np.zeros((len(especies), 2))
vor_suma2 = np.zeros((len(especies), 2))
vor_n = np.zeros((len(especies), 2))
hoja_inicial = None
hoja_final = None
radial = {"bordes": None, "z_arriba": [], "z_abajo": [], "n_arriba": [], "n_abajo": [], "ca_arriba": []}


def cabezas_y_centro(x, lz):
    """La posición de la cabeza de cada lípido, el plano medio de la bicapa (de los pesados de los lípidos) y la z de
    cada cabeza respecto a él (con la imagen mínima)"""
    cab = np.column_stack([np.bincount(cab_lipido, weights=x[cab_atomos, k], minlength=len(cab_n)) / cab_n
                           for k in range(3)])
    centro = centro_bicapa(x[lip_pesados, 2], lz)
    return cab, centro, imagen(cab[:, 2] - centro, lz)


def eje_proteina(ca, caja_xy):
    """El eje de la proteína en xy: el centro de sus CA con la proteína entera. Cada CA en la imagen más cercana al
    anterior (los de una cadena van seguidos a 3,8 Å, y las cadenas de un complejo están en contacto): los trozos
    pueden tenerla partida por el borde de la caja o con sus cadenas en imágenes distintas"""
    if len(ca) == 1:
        return ca[0, :2].copy()
    pasos = imagen(np.diff(ca[:, :2], axis=0), caja_xy)
    return (ca[0, :2] + np.vstack([np.zeros(2), np.cumsum(pasos, axis=0)])).mean(axis=0)


def anillos_frame(xy, dz, arriba, eje, caja_xy, bordes):
    """Las cabezas de un frame (xy, su z respecto al plano medio de la bicapa y su hoja) en los anillos alrededor del
    eje de la proteína (bordes: sus radios, en xy con la caja periódica) -> (z media de las de arriba, z media de las
    de abajo, cuántas arriba, cuántas abajo), un valor por anillo (NaN en uno vacío). Solo hasta la mitad del lado
    menor de la caja: más allá, el anillo contaría dos veces a los mismos lípidos por sus imágenes"""
    r = np.linalg.norm(imagen(np.asarray(xy) - eje, caja_xy), axis=1)
    n = len(bordes) - 1
    k = np.searchsorted(bordes, r, side="right") - 1
    dentro = (k >= 0) & (k < n) & (r < min(caja_xy) / 2)
    res = []
    for hoja in (arriba, ~arriba):
        sel = dentro & hoja
        cuenta = np.bincount(k[sel], minlength=n)
        suma = np.bincount(k[sel], weights=dz[sel], minlength=n)
        res.append((np.where(cuenta > 0, suma / np.maximum(cuenta, 1), np.nan), cuenta))
    return res[0][0], res[1][0], res[0][1], res[1][1]


def resumen_radial(bordes, z_arriba, z_abajo, n_arriba, n_abajo, fraccion=0.5):
    """El perfil de todos los frames (frames x anillos) -> (anillos, cerca, lejos): de cada anillo, sus radios, las
    cabezas por frame de cada hoja, la fracción de frames con cabezas en las dos, y la z de cada hoja y el grosor
    (media ± error por bloques, resumen_serie, sin los frames en que el anillo está vacío). cerca y lejos: el primer y
    el último anillo con las dos hojas en al menos esa fracción de los frames (None sin ninguno)"""
    zu, zl = np.array(z_arriba, dtype=float), np.array(z_abajo, dtype=float)
    nu, nl = np.array(n_arriba, dtype=float), np.array(n_abajo, dtype=float)
    grosor = zu - zl
    anillos = []
    for j in range(len(bordes) - 1):
        anillos.append({"r": [round(float(bordes[j]), 2), round(float(bordes[j + 1]), 2)],
                        "n_arriba": round(float(nu[:, j].mean()), 2), "n_abajo": round(float(nl[:, j].mean()), 2),
                        "frames": round(float((~np.isnan(grosor[:, j])).mean()), 3),
                        "z_arriba": resumen_serie(zu[:, j]), "z_abajo": resumen_serie(zl[:, j]),
                        "grosor": resumen_serie(grosor[:, j])})
    validos = [j for j, a in enumerate(anillos) if a["frames"] >= fraccion and a["grosor"]]
    return anillos, (validos[0] if validos else None), (validos[-1] if validos else None)


def analizar(x, caja, t):
    global hoja_inicial, hoja_final
    lx, ly, lz = caja
    cab, centro, dz = cabezas_y_centro(x, lz)
    arriba = dz > 0
    if hoja_inicial is None:
        hoja_inicial = arriba.copy()
    hoja_final = arriba
    zp_arriba = dz[arriba & con_p].mean() if (arriba & con_p).any() else float("nan")
    zp_abajo = dz[~arriba & con_p].mean() if (~arriba & con_p).any() else float("nan")
    series["tiempo"].append(t)
    series["grosor"].append(zp_arriba - zp_abajo)
    series["z_arriba"].append(zp_arriba)
    series["z_abajo"].append(zp_abajo)
    series["n_arriba"].append(int(arriba.sum()))
    series["n_abajo"].append(int((~arriba).sum()))
    series["lx"].append(lx)
    series["ly"].append(ly)
    series["apl_arriba"].append(lx * ly / max(1, arriba.sum()))
    series["apl_abajo"].append(lx * ly / max(1, (~arriba).sum()))
    # Voronoi en cada hoja: las cabezas de sus lípidos y los CA de la proteína que están en esa hoja
    dz_ca = imagen(x[ca_idx, 2] - centro, lz) if len(ca_idx) else np.zeros(0)
    por_especie = np.zeros(len(especies))
    n_especie = np.zeros(len(especies))
    for h, (en_hoja, z_cab) in enumerate(((arriba, zp_arriba), (~arriba, zp_abajo))):
        if not en_hoja.any():
            continue
        limite = (z_cab if not math.isnan(z_cab) else dz[en_hoja].mean()) + (LOSA if h == 0 else -LOSA)
        ca_hoja = (dz_ca >= 0) & (dz_ca <= limite) if h == 0 else (dz_ca < 0) & (dz_ca >= limite)
        semillas = np.vstack([cab[en_hoja, :2], x[ca_idx[ca_hoja], :2]]) if len(ca_idx) else cab[en_hoja, :2]
        semillas = semillas - np.array([lx, ly]) * np.floor(semillas / np.array([lx, ly]))
        area = areas_voronoi(semillas, (lx, ly))[:en_hoja.sum()]
        esp = especie_de[en_hoja]
        np.add.at(vor_suma[:, h], esp, area)
        np.add.at(vor_suma2[:, h], esp, area ** 2)
        np.add.at(vor_n[:, h], esp, 1)
        np.add.at(por_especie, esp, area)
        np.add.at(n_especie, esp, 1)
    series["voronoi"].append(np.where(n_especie > 0, por_especie / np.maximum(n_especie, 1), np.nan))
    # El perfil radial: las cabezas con P de cada hoja por su distancia en xy al eje de la proteína
    if len(ca_idx):
        caja_xy = np.array([lx, ly])
        if radial["bordes"] is None:  # los anillos, con la caja del primer frame
            radio = math.floor(min(lx, ly) / 2 / args.ring_width) * args.ring_width
            radial["bordes"] = np.arange(0.0, radio + args.ring_width / 2, args.ring_width)
        zu, zl, nu, nl = anillos_frame(cab[con_p, :2], dz[con_p], arriba[con_p], eje_proteina(x[ca_idx], caja_xy),
                                       caja_xy, radial["bordes"])
        for clave, v in (("z_arriba", zu), ("z_abajo", zl), ("n_arriba", nu), ("n_abajo", nl)):
            radial[clave].append(v)
        radial["ca_arriba"].append(float((dz_ca > 0).mean()))
    # S_CD de cada carbono
    if len(c_idx):
        v = imagen(x[h_idx] - x[c_idx], np.array(caja))
        coseno = v[:, 2] / np.linalg.norm(v, axis=1)
        suma_scd[:] += np.bincount(clave_idx, weights=1.5 * coseno ** 2 - 0.5, minlength=len(claves))
        n_scd[:] += np.bincount(clave_idx, minlength=len(claves))


tmp = os.path.join(scratch, "membrane_tmp.nc")
n_leidos = 0
for k in range(0, len(lecturas), TROZOS_POR_PASADA):
    grupo = lecturas[k:k + TROZOS_POR_PASADA]
    entrada = os.path.join(scratch, "membrane.in")
    with open(entrada, "w") as f:
        f.write(f"parm {os.path.abspath(archivo_top)}\n")
        for trozo, a, b, _ in grupo:
            f.write(f"trajin {os.path.abspath(trozo)} {a} {b} {args.stride}\n")
        f.write(f"strip !({mascara})\ntrajout {tmp} netcdf\nrun\nquit\n")
    run_cpptraj(entrada, os.path.join(scratch, "membrane.out"))
    nc = netcdf_variables(tmp)
    coords, cajas = nc["coordinates"], nc.get("cell_lengths")
    if cajas is None:
        print("- ERROR: the trajectory has no box (cell_lengths): the membrane analysis needs it")
        sys.exit(1)
    globales = [g for _, _, _, gs in grupo if gs for g in gs]
    if len(globales) != len(coords):  # trozos que no son NetCDF: en orden, con el stride
        globales = list(range(n_leidos * args.stride + 1, (n_leidos + len(coords)) * args.stride + 1, args.stride))
    for i in range(len(coords)):
        analizar(np.asarray(coords[i], dtype=float), tuple(float(c) for c in cajas[i]),
                 globales[i] * ns_frame if ns_frame else float(globales[i]))
    n_leidos += len(coords)
    del nc, coords, cajas
    os.remove(tmp)
    print(f"  - {n_leidos} frames analysed ({grupo[-1][0]})", flush=True)

############### RESUMEN Y FICHEROS ################


eje = "time_ns" if ns_frame else "frame"
voronoi = np.array(series["voronoi"])
resumen = {"tramo": args.tramo, "inicio": inicio, "fin": fin, "stride": args.stride, "frames": n_leidos,
           "tiempo_ns": [round(series["tiempo"][0], 4), round(series["tiempo"][-1], 4)] if ns_frame else None,
           "lipidos": {s: {"arriba": int(((especie_de == i) & hoja_inicial).sum()),
                           "abajo": int(((especie_de == i) & ~hoja_inicial).sum())} for i, s in enumerate(especies)},
           "cambios_de_hoja": int(((hoja_inicial != hoja_final) & con_p).sum()),
           "ca_proteina": len(ca),
           "grosor": resumen_serie(series["grosor"]),
           "apl_caja": {"arriba": resumen_serie(series["apl_arriba"]), "abajo": resumen_serie(series["apl_abajo"])},
           "area_caja": resumen_serie(np.array(series["lx"]) * np.array(series["ly"])),
           "apl_voronoi": {}, "orden": []}
for i, s in enumerate(especies):
    d = {}
    for h, lado in enumerate(("arriba", "abajo")):
        if vor_n[i, h]:
            media = vor_suma[i, h] / vor_n[i, h]
            d[lado] = {"media": round(float(media), 2),
                       "sd": round(float(math.sqrt(max(0.0, vor_suma2[i, h] / vor_n[i, h] - media ** 2))), 2)}
    d["ambas"] = resumen_serie(voronoi[:, i]) if len(voronoi) else None
    resumen["apl_voronoi"][s] = d

# El perfil radial (con proteína): cada anillo, y el de junto a la proteína y el de fuera
resumen["radial"] = None
if radial["z_arriba"] and len(radial["bordes"]) > 1:
    anillos, cerca, lejos = resumen_radial(radial["bordes"], radial["z_arriba"], radial["z_abajo"],
                                           radial["n_arriba"], radial["n_abajo"], FRACCION_ANILLO)
    resumen["radial"] = {"ancho": args.ring_width, "fraccion": FRACCION_ANILLO,
                         "ca_arriba": round(float(np.mean(radial["ca_arriba"])), 3), "anillos": anillos,
                         "cerca": cerca, "lejos": lejos}


def posicion_carbono(cola, nombre, orden):
    if posicion_de.get((cola, nombre)):  # la de su cadena (un lípido de un residuo)
        return posicion_de[(cola, nombre)]
    m = RE_CARBONO_LIPID21.match(nombre)
    return int(m.group(1)) if m else orden


por_cola = {}
for k, (cola, carbono) in enumerate(claves):
    por_cola.setdefault(cola, []).append(k)
for cola, ks in por_cola.items():
    for orden, k in enumerate(ks, start=1):
        if n_scd[k]:
            resumen["orden"].append({"cola": cola, "carbono": claves[k][1],
                                     "posicion": posicion_carbono(cola, claves[k][1], orden),
                                     "scd": round(float(suma_scd[k] / n_scd[k]), 4)})

with open(os.path.join(scratch, "thickness.dat"), "w") as f:
    f.write("# Bilayer thickness: mean z of the P of the upper leaflet minus that of the lower one (Angstrom)\n")
    f.write(f"# {eje} thickness z_upper z_lower n_upper n_lower\n")
    for i in range(n_leidos):
        f.write(f"{series['tiempo'][i]:12.4f} {series['grosor'][i]:9.3f} {series['z_arriba'][i]:9.3f} "
                f"{series['z_abajo'][i]:9.3f} {series['n_arriba'][i]:5d} {series['n_abajo'][i]:5d}\n")
with open(os.path.join(scratch, "apl.dat"), "w") as f:
    f.write("# Area per lipid (Angstrom^2): box (Lx*Ly / lipids of the leaflet) and Voronoi (mean of each species)\n")
    f.write(f"# {eje} Lx Ly apl_box_upper apl_box_lower " + " ".join(f"voronoi_{s}" for s in especies) + "\n")
    for i in range(n_leidos):
        f.write(f"{series['tiempo'][i]:12.4f} {series['lx'][i]:9.3f} {series['ly'][i]:9.3f} "
                f"{series['apl_arriba'][i]:9.3f} {series['apl_abajo'][i]:9.3f} "
                + " ".join(f"{v:9.3f}" for v in voronoi[i]) + "\n")
with open(os.path.join(scratch, "order.dat"), "w") as f:
    f.write("# Order parameter of each tail carbon: S_CD = <(3 cos^2 theta - 1)/2>, C-H against z\n")
    f.write("# tail carbon position S_CD -S_CD\n")
    for o in resumen["orden"]:
        f.write(f"{o['cola']:<8} {o['carbono']:<6} {o['posicion']:4d} {o['scd']:9.4f} {-o['scd']:9.4f}\n")
if resumen["radial"]:
    with open(os.path.join(scratch, "radial.dat"), "w") as f:
        f.write("# Radial profile around the protein axis (the centre of its CA in xy): the P heads of each leaflet in "
                "rings by their distance in xy\n")
        f.write("# z: mean height of the P against the bilayer midplane (Angstrom) +- block error of the mean. n: P "
                "per frame. frames: fraction of the frames with P in both leaflets\n")
        f.write("# r_min r_max n_upper z_upper err_upper n_lower z_lower err_lower thickness err_thickness frames\n")

        def _cifras(d):
            return (f"{d['media']:9.3f} {d['error'] if d['error'] is not None else float('nan'):7.3f}" if d
                    else f"{float('nan'):9.3f} {float('nan'):7.3f}")
        for a in resumen["radial"]["anillos"]:
            f.write(f"{a['r'][0]:7.2f} {a['r'][1]:7.2f} {a['n_arriba']:7.2f} {_cifras(a['z_arriba'])} "
                    f"{a['n_abajo']:7.2f} {_cifras(a['z_abajo'])} {_cifras(a['grosor'])} {a['frames']:6.3f}\n")
with open(os.path.join(scratch, "summary.json"), "w") as f:
    json.dump(resumen, f, indent=1)

descripcion = f"{len(trozos)} chunks ({trozos[0]} ... {trozos[-1]})" if len(trozos) > 1 else trozos[0]
guardar_meta(scratch, "membrane", descripcion, inicio, fin, args.stride, ns_frame,
             {"tramo": args.tramo, "ancho_anillo": args.ring_width}, frames_trayectoria=total)

g = resumen["grosor"]
print(f"- Thickness (P-P): {g['media']:.2f} ± {g['error'] if g['error'] is not None else g['sd']:.2f} Å" if g
      else "- Thickness: no lipids with P in both leaflets")
for s, d in resumen["apl_voronoi"].items():
    if d.get("ambas"):
        print(f"- Area per lipid of {s} (Voronoi): {d['ambas']['media']:.1f} Å²")
if resumen["cambios_de_hoja"]:
    print(f"- {resumen['cambios_de_hoja']} lipids with P are in another leaflet at the end (flip-flop, or the "
          "leaflets are not well defined)")
rd = resumen["radial"]
if rd and rd["cerca"] is not None:
    def _anillo(j):
        a = rd["anillos"][j]
        g = a["grosor"]
        return (f"{g['media']:.2f} ± {g['error'] if g['error'] is not None else g['sd']:.2f} Å "
                f"(r {a['r'][0]:g}-{a['r'][1]:g} Å)")
    print(f"- Radial profile around the protein (rings of {rd['ancho']:g} Å): P-P next to it {_anillo(rd['cerca'])}, "
          f"in the outer ring {_anillo(rd['lejos'])}. {100 * rd['ca_arriba']:.0f} % of the protein CA above the "
          "bilayer midplane")
elif rd:
    print("- Radial profile around the protein: no ring has P in both leaflets in half of the frames")
elif not len(ca_idx):
    print("- Radial profile: no protein, no axis to measure it from")

############### PLOTS ################

print("- Making plots...")
estilo.aplicar()
t = np.array(series["tiempo"])

fig, ax = estilo.figura(estilo.UNA_COLUMNA)
estilo.serie_temporal(ax, t, series["grosor"], 0, "P-P")
if ns_frame:
    estilo.eje_tiempo(ax)
else:
    ax.set_xlabel("Frame")
ax.set_ylabel("Thickness (Å)")
estilo.rotulo(ax, "Bilayer thickness (P–P)")
estilo.guardar(fig, os.path.join(plots, "membrane_thickness"))

fig, ax = estilo.figura(estilo.UNA_COLUMNA)
estilo.serie_temporal(ax, t, series["apl_arriba"], 0, "box, upper")
estilo.serie_temporal(ax, t, series["apl_abajo"], 1, "box, lower")
for i, s in enumerate(especies):
    if len(voronoi) and not np.isnan(voronoi[:, i]).all():
        estilo.serie_temporal(ax, t, voronoi[:, i], 2 + i, f"{s} (Voronoi)")
if ns_frame:
    estilo.eje_tiempo(ax)
else:
    ax.set_xlabel("Frame")
ax.set_ylabel("Area per lipid (Å²)")
estilo.rotulo(ax, "Area per lipid")
estilo.leyenda(ax, loc="upper left", bbox_to_anchor=(1.0, 1.0))
estilo.guardar(fig, os.path.join(plots, "membrane_apl"))

if resumen["orden"]:
    fig, ax = estilo.figura(estilo.UNA_COLUMNA)
    for i, cola in enumerate(por_cola):
        puntos = sorted((o["posicion"], -o["scd"]) for o in resumen["orden"] if o["cola"] == cola)
        ax.plot([p for p, _ in puntos], [v for _, v in puntos], marker="o", markersize=2.5, linewidth=1,
                color=estilo.color(i), label=cola)
    ax.set_xlabel("Carbon")
    ax.set_ylabel("−S$_{CD}$")
    ax.set_ylim(bottom=min(0.0, ax.get_ylim()[0]))
    estilo.enteros(ax, "x")
    estilo.leyenda(ax)
    estilo.rotulo(ax, "Order parameter of the tails")
    estilo.guardar(fig, os.path.join(plots, "membrane_order"))


def figura_radial(rd, grosor):
    """La figura del perfil radial (rd: resumen["radial"]): la z de cada hoja y el grosor por anillo, con el de la caja
    entera (grosor, o None). La curva va del anillo cerca al lejos, los de la tabla y el log, y solo ella pone los
    límites de y. Los de fuera (vacíos en demasiados frames), en gris y sin banda: el que se sale del panel lleva además
    una flecha en su borde"""
    centros = [(a["r"][0] + a["r"][1]) / 2 for a in rd["anillos"]]
    buenos = range(rd["cerca"], rd["lejos"] + 1)

    def _curva(ax, clave, i, etiqueta):
        x = [centros[j] for j in buenos]
        d = [rd["anillos"][j][clave] for j in buenos]
        y = np.array([v["media"] if v else np.nan for v in d])
        err = np.array([(v["error"] if v["error"] is not None else v["sd"]) if v else np.nan for v in d])
        ax.plot(x, y, marker="o", markersize=2.5, linewidth=1, color=estilo.color(i), label=etiqueta)
        ax.fill_between(x, y - err, y + err, color=estilo.color(i), alpha=0.25, linewidth=0)

    def _de_fuera(ax, claves, etiqueta=None):
        abajo, arriba = ax.get_ylim()
        ax.set_ylim(abajo, arriba)  # los de la curva: nada de lo que se dibuja desde aquí los mueve
        puntos = [(centros[j], a[c]["media"]) for c in claves for j, a in enumerate(rd["anillos"])
                  if j not in buenos and a[c]]
        if not puntos:
            return
        ax.plot([x for x, _ in puntos], [y for _, y in puntos], marker="o", markersize=2.5, linestyle="none",
                color=estilo.GRIS, label=etiqueta)
        for x, y in puntos:
            if not abajo <= y <= arriba:
                ax.plot([x], [arriba if y > arriba else abajo], linestyle="none", markersize=4, clip_on=False,
                        marker=CARETUPBASE if y > arriba else CARETDOWNBASE, color=estilo.GRIS)

    fig, (ax1, ax2) = estilo.figura(estilo.UNA_COLUMNA, estilo.ALTO * 1.7, nrows=2, sharex=True)
    _curva(ax1, "z_arriba", 0, "upper leaflet")
    _curva(ax1, "z_abajo", 1, "lower leaflet")
    _de_fuera(ax1, ("z_arriba", "z_abajo"),
              f"too few frames with heads in\nboth leaflets (under {100 * rd['fraccion']:g} %)")
    ax1.set_ylabel("z of the P (Å)")
    estilo.leyenda(ax1)
    estilo.rotulo(ax1, "Radial profile around the protein")
    _curva(ax2, "grosor", 2, "P–P")
    _de_fuera(ax2, ("grosor",))
    if grosor:
        estilo.linea_referencia(ax2, grosor["media"], f"whole box ({grosor['media']:.2f} Å)")
    ax2.set_ylabel("Thickness (Å)")
    ax2.set_xlabel("Distance from the protein axis (Å)")
    estilo.leyenda(ax2)
    return fig


if rd and rd["cerca"] is not None:
    fig = figura_radial(rd, resumen["grosor"])
    estilo.guardar(fig, os.path.join(plots, "membrane_radial"))

print(f"- Results in {RESULTADOS}/ and plots in {PLOTS}/")
print("")
print("THE ANALYSIS HAS FINISHED")
ap.log_elapsed()
