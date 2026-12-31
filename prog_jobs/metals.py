# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Geometría de los sitios metálicos a lo largo de la dinámica (makep submit-metals): si cada metal se queda con los
mismos dadores, a qué distancia, y qué entra o sale de su esfera de coordinación.

Lee los trozos de la producción, no la *mdfull.nc: fulltraj quita el agua, y las aguas de un Mg2+ son la mitad de su
esfera. Una pasada de cpptraj con la estructura de partida del build delante (frame 0: el cristal o el modelo, antes
de minimizar) y la minimización (frame 1): autoimage, closest (las --waters aguas más cercanas por metal) y solo el
sitio (los residuos a REGION Å de algún metal en la partida) y esas aguas a un NetCDF del scratch. Lo demás con numpy:

- Metal = átomo de un metal de utils.Z_METALES (no los alcalinos): un ion, los Fe de un cluster, el del hemo. Sitio =
  el residuo del metal. Modelo: enlazado (MCPB.py: enlaces del metal a otros residuos en el top) o no enlazado.
- Dadores (filas de la tabla): los N, O y S de otros residuos a <= CORTE Å del metal en la partida y los que el top
  enlaza al metal (aunque estén más lejos); además, los N, O y S de ligandos entre CORTE y CERCA Å (el SD de la SAM
  junto al Fe único: distancias clave sin enlace). Por cada uno, la distancia en la partida, en la minimización y en
  la dinámica (media, desviación, mín, máx), la típica (sistema_utils.distancia_tipica) y el % de frames a ± su
  tolerancia, el % de frames que sigue a <= CORTE (unido) y su carga parcial del top. En un sitio no enlazado, una nota
  con los que se apartan de la típica y de la partida (sitios_metal_comun.texto_desvio_nonbonded: el 12-6-4 si están cargados).
- Agua: no se sigue cada una (closest guarda las más cercanas, no siempre las mismas): cuántas hay a <= CORTE.
- Número de coordinación por frame (N, O y S a <= CORTE, también los del mismo residuo: los S de un cluster, los N
  del hemo, y las aguas): en la partida, la media y el % de frames con el mismo. Dadores ganados (>= GANADO % de los
  frames sin estar en la partida) y perdidos (los de la partida que siguen unidos menos del 50 %).
- Núcleo de un cluster o del hemo (pares del mismo residuo: metal-pesado a <= CORTE y metal-metal a <= 3,5 Å en la
  partida), por pares de elementos: Fe-S 2,2-2,4 y Fe-Fe 2,6-2,8 Å en un [4Fe-4S] que se mantiene.

Resultados en metals_results/: summary.json, distances.dat (tiempo y una columna por dador) y coordination.dat
(tiempo, número de coordinación y aguas de cada metal). Plots en plots_metals/: una figura por sitio.
"""

import argparse
import json
import os
import re
import sys

import estilo
import numpy as np

from analisis import AnalisisAP, IONES_SOLVENTE
from utils import (run_cpptraj, netcdf_variables, indices_to_cpptraj_mask, guardar_meta, AYUDA_TRAMO, etiqueta_pdb,
                   numeracion_proyecto, top_num_atoms, AGUAS, metales_top, Z_METALES, NUCLEO_CAMBIO,
                   NUCLEO_MINIMO, cargas_top, deriva)
from sitios_metal_comun import (parametros_enlaces, sesgo_enlaces, texto_sesgo, catorce_build, metales_otro_ion,
                                texto_desvio_nonbonded, medias_bloques, texto_deriva)
from sistema_utils import CORTE_METAL  # noqa: E402
from sistema_utils import TOLERANCIA_METAL, distancia_tipica, aminoacido_por_atomos
import huella
from umbrales import UMBRALES  # noqa: E402
import lj1264
import restricciones
import topologia

parser = argparse.ArgumentParser(description="Metal sites: donors, distances and coordination number along the "
                                             "dynamics, against the starting structure")
parser.add_argument("--range", "--tramo", dest="tramo", default="all", help=AYUDA_TRAMO + " (default: all)")
parser.add_argument("--stride", type=int, default=None,
                    help="One frame out of N of the chunks (default: the smallest that leaves --max-frames)")
parser.add_argument("--max-frames", type=int, default=5000, dest="max_frames",
                    help="Frames analysed at most when --stride is not given (0 = all, default: 5000)")
parser.add_argument("--waters", type=int, default=10,
                    help="Closest waters kept in each frame per metal site, for the coordination (default: 10)")
args = parser.parse_args()
if args.stride is not None and args.stride < 1:
    print("- ERROR: --stride must be >= 1")
    sys.exit(1)

ap = AnalisisAP()

print(" ---------------")
print("|  METAL SITES  |")
print(" ---------------")
print("")

RESULTADOS = "metals_results"
PLOTS = "plots_metals"
CORTE = CORTE_METAL   # Å: un N, O o S a menos coordina el metal (el cut_off de MCPB.py; era una copia)
# Ca, Sr, Ba: esferas más anchas. Sus distancias, de la tabla de umbrales: las mismas en interactions
CORTE_ELEMENTO = {20: UMBRALES["METAL_D_MAX_CA"][0], 38: UMBRALES["METAL_D_MAX_SR"][0],
                  56: UMBRALES["METAL_D_MAX_BA"][0]}
CERCA = 4.0           # Å: N, O, S de un ligando sin coordinar pero cerca (distancias clave)
METAL_METAL = 3.5     # Å: dos metales del mismo residuo (núcleo de un cluster)
REGION = 8.0          # Å: residuos que se guardan alrededor de los metales
GANADO = 10.0         # % de los frames: un dador nuevo
UNIDO = 50.0          # % de los frames: un dador de la partida que sigue
SIMBOLO = {7: "N", 8: "O", 16: "S", 12: "MG", 20: "CA", 22: "TI", 23: "V", 24: "CR", 25: "MN", 26: "FE", 27: "CO",
           28: "NI", 29: "CU", 30: "ZN", 38: "SR", 42: "MO", 48: "CD", 56: "BA", 74: "W", 80: "HG"}
MAX_SERIES = 6        # dadores por panel en la figura


def corte_de(z):
    return CORTE_ELEMENTO.get(z, CORTE)


def elemento(z):
    return SIMBOLO.get(z, str(z))


############### TOP, METALES, REFERENCIAS ################

archivo_top = ap.busca_top_original()
print(f"- Topology: {archivo_top}")
T = topologia.Top(archivo_top)
etiquetas = T.residuos
metales = [m for m in metales_top(archivo_top) if m[2] not in IONES_SOLVENTE]
# los tipos de ion con el 12-6-4 en el top ([metals] X = nonbonded 1264): la nota de los dadores no lo propone otra vez
con_1264 = lj1264.c4_con_agua(archivo_top)
tipos_top = [t.strip() for t in lj1264._seccion_top(archivo_top, "AMBER_ATOM_TYPE", 4)] if con_1264 else []
if not metales:
    print(f"- ERROR: there are no metals in {archivo_top} (atoms of Mg, Ca, Mn, Fe, Co, Ni, Cu, Zn, Mo... that are "
          "not ions of the solution)")
    sys.exit(1)

natom = top_num_atoms(archivo_top)
partida, minimizada = ap.referencias_build(natom)
if not partida and not minimizada:
    print(ap.sin_referencias(natom, archivo_top))
    sys.exit(1)
referencias = [r for r in (partida, minimizada) if r]
print(f"- Start (frame 0): {partida or '-'} (the build: crystal or model)" + (
    f". Minimized: {minimizada}" if minimizada else ""))
ref_xyz = np.array(restricciones.leer_coordenadas(referencias[0]), dtype=float)
numeracion = numeracion_proyecto()
# r0 y k de cada enlace (los del metal, de MCPB.py): cuánto se aparta de su r0 cada enlace del sitio en la dinámica
parametros = parametros_enlaces(archivo_top)
catorce = catorce_build()  # lo que hizo el build con los 1-4 de dentro de cada sitio (mcpb_14)
otro_ion = metales_otro_ion()  # los que el review da como probablemente otro ion: la nota no recomienda mcpb
aguas = sorted({n for n in etiquetas if n in AGUAS})


def atomos(r):
    """Los átomos (índices desde 0) del residuo r (desde 1)"""
    return range(T.primeros[r - 1], T.primeros[r])


solvente = {r for r, n in enumerate(etiquetas, 1) if n in AGUAS or n in IONES_SOLVENTE}
res_metal = sorted({m[1] for m in metales})
idx_metal = np.array([m[0] for m in metales])
pesados = np.array([i for r in range(1, len(etiquetas) + 1) if r not in solvente for i in atomos(r) if T.z[i] > 1])
d = np.min(np.linalg.norm(ref_xyz[pesados][:, None, :] - ref_xyz[idx_metal][None, :, :], axis=2), axis=1)
region = sorted({T.residuo_de[i] + 1 for i in pesados[d <= REGION]} | set(res_metal))
print(f"- {len(metales)} metal atoms in {len(res_metal)} residues: "
      + ", ".join(etiqueta_pdb(etiquetas[r - 1], r, numeracion) for r in res_metal)
      + f". {len(region)} residues within {REGION:g} Å")

############### TROZOS Y TRAMO ################

trozos, total, inicio, fin, stride, lecturas, globales, ns_frame = ap.tramo_trozos(args.tramo, args.stride,
                                                                                    args.max_frames)

scratch = os.path.join(ap.scratch_dir, RESULTADOS)
plots = os.path.join(ap.scratch_dir, PLOTS)
tmp = os.path.join(scratch, "tmp")
os.makedirs(tmp, exist_ok=True)
os.makedirs(plots, exist_ok=True)

############### CPPTRAJ: UNA PASADA ###########

lineas = [f"parm {archivo_top}"] + [f"trajin {r}" for r in referencias]
for trozo, a, b, _ in lecturas:
    lineas.append(f"trajin {trozo} {a} {b} {stride}")
# Primero strip y luego closest: closest junta los residuos de una molécula no contigua (un cluster de MCPB.py
# enlazado a dos tramos de una cadena con un hueco) y cambia la numeración. Los metales, con la del top recortado
# (el top de la región lo escribe el último de los dos: el de strip tendría todas las aguas)
lineas += ["autoimage", f"strip !((:{indices_to_cpptraj_mask(region)})" + (f"|:{','.join(aguas)}" if aguas else "")
           + ")" + ("" if aguas else f" outprefix {tmp}/region")]
if aguas:
    antes = {r: sum(T.primeros[q] - T.primeros[q - 1] for q in region if q < r) for r in region}
    nuevos = [antes[T.residuo_de[i] + 1] + int(i) - T.primeros[T.residuo_de[i]] + 1 for i in idx_metal]
    lineas.append(f"closest {args.waters * len(res_metal)} @{indices_to_cpptraj_mask(nuevos)} oxygen "
                  f"outprefix {tmp}/region")
lineas += [f"trajout {tmp}/region.nc netcdf", "run", "quit"]
entrada = os.path.join(tmp, "metals.in")
with open(entrada, "w") as f:
    f.write("\n".join(lineas) + "\n")
print("- cpptraj on the chunks...")
run_cpptraj(entrada, os.path.join(tmp, "metals.out"))

region_top = os.path.join(tmp, f"region.{os.path.basename(archivo_top)}")
if not os.path.exists(region_top) or not os.path.exists(os.path.join(tmp, "region.nc")):
    print(f"- ERROR: cpptraj did not write the region of the metals (see {tmp}/metals.out)")
    sys.exit(1)
R = topologia.Top(region_top)
cargas_r = cargas_top(region_top)  # un dador cargado (carboxilato, fosfato): lo que el 12-6 no polariza
xyz = np.asarray(netcdf_variables(os.path.join(tmp, "region.nc"))["coordinates"], dtype=float)
n_soluto = len(region)
for orden in (region, T.orden_cpptraj(region)):  # closest junta los residuos de una molécula no contigua
    if [R.residuos[k] for k in range(min(n_soluto, len(R.residuos)))] == [etiquetas[r - 1] for r in orden]:
        region = orden
        break
else:
    print("- ERROR: the region of the metals does not have the expected residues")
    sys.exit(1)
n_ref = len(referencias)
n_fr = xyz.shape[0]
if n_fr != len(globales) + n_ref:
    print(f"- Warning: {n_fr} frames written ({len(globales) + n_ref} expected)")
md = slice(n_ref, n_fr)
n_md = n_fr - n_ref
tiempos = np.array([g * ns_frame for g in globales]) if ns_frame else np.arange(1, n_md + 1, dtype=float)
tiempos = tiempos[:n_md]


def en_region(i):
    """Índice en la región del átomo i (desde 0) del top completo"""
    r = T.residuo_de[i] + 1
    k = region.index(r)
    return R.primeros[k] + (i - T.primeros[r - 1])


res_de = np.array(R.residuo_de)
es_agua = res_de >= n_soluto
# cada agua en su imagen más cercana a su metal: closest las elige así pero no las mueve (junto a la cara de la celda,
# una de las dos aguas de un Mg no contaba)
_celdas = netcdf_variables(os.path.join(tmp, "region.nc"))
if "cell_lengths" in _celdas and "cell_angles" in _celdas:
    _grupos_agua = [list(range(R.primeros[k], R.primeros[k + 1])) for k in range(n_soluto, len(R.residuos))]
    _metales_region = [en_region(int(i)) for i in idx_metal]
    for _f in range(xyz.shape[0]):
        xyz[_f] = huella.junto_a(xyz[_f], huella.matriz_celda(_celdas["cell_lengths"][_f], _celdas["cell_angles"][_f]),
                                 xyz[_f][_metales_region], _grupos_agua)
agua_o = np.array([i for i in range(len(R.nombres)) if es_agua[i] and R.z[i] == 8], dtype=int)
dadores_region = np.array([i for i in range(len(R.nombres)) if not es_agua[i] and R.z[i] in (7, 8, 16)], dtype=int)
enlazados = {}
for a, b in T.enlaces:
    enlazados.setdefault(a, set()).add(b)
    enlazados.setdefault(b, set()).add(a)
proteina = set(ap.proteina(etiquetas, archivo_top))  # números del top, desde 1
es_proteina = {k: region[k] in proteina for k in range(n_soluto)}
etiqueta = {k: etiqueta_pdb(R.residuos[k], region[k], numeracion) for k in range(n_soluto)}


_canonico = {}


def residuo_canonico(k):
    """El aminoácido de un residuo de la región por sus átomos (una Met que MCPB.py renombra MT1 es MET), o su nombre:
    la típica del S de una Met con un Cu (2,50 Å) salía la de una Cys (2,20) en un sitio enlazado"""
    if k not in _canonico:
        _canonico[k] = aminoacido_por_atomos([R.nombres[i] for i in range(len(R.nombres)) if R.residuo_de[i] == k]) \
            or R.residuos[k]
    return _canonico[k]


def nombre_atomo(j):
    """'CYS A:33 SG' de un átomo de la región"""
    return f"{etiqueta[int(res_de[j])]} {R.nombres[j]}"


def dist(f, a, b):
    """Distancia de a (átomo o átomos) a b (un átomo) en el frame f (o en un slice de frames, con a un átomo)"""
    return np.linalg.norm(xyz[f, a] - xyz[f, b], axis=-1)


def estad(v):
    v = np.asarray(v, dtype=float)
    if not len(v):
        return None
    return {"media": round(float(v.mean()), 3), "sd": round(float(v.std()), 3), "min": round(float(v.min()), 3),
            "max": round(float(v.max()), 3)}


############### CADA SITIO ###########

estilo.aplicar()
resumen = {"partida": os.path.basename(partida) if partida else None,
           "minimizada": os.path.basename(minimizada) if minimizada else None, "tramo": args.tramo,
           "inicio": inicio, "fin": fin, "stride": stride, "frames": n_md, "aguas": args.waters,
           "criterios": {"corte": CORTE, "corte_elemento": {elemento(z): c for z, c in CORTE_ELEMENTO.items()},
                         "cerca": CERCA, "tolerancia": TOLERANCIA_METAL, "ganado": GANADO, "unido": UNIDO},
           "sitios": []}
columnas_d, columnas_nc = [], []
X0 = 0  # el frame de la partida (o de la minimización si no hay partida)
i_min = 1 if partida and minimizada else (0 if minimizada else None)

for r_metal in res_metal:
    k_metal = region.index(r_metal)
    nombre_sitio = etiqueta[k_metal]
    m_sitio = [m for m in metales if m[1] == r_metal]
    filas, metales_res, nucleo, pares_metal = [], [], {}, []
    r0_nucleo, sesgos, atomos_nucleo = {}, [], {}
    enlazado_top = False
    for (i_top, _, _, nom_m, z_m) in m_sitio:
        m = en_region(i_top)
        corte = corte_de(z_m)
        # Dadores de la partida: a <= corte, enlazados en el top (MCPB.py) y los N/O/S de ligandos cerca
        d0 = dist(X0, dadores_region, m) if len(dadores_region) else np.array([])
        unidos_top = {en_region(j): j for j in enlazados.get(i_top, ()) if T.residuo_de[j] + 1 != r_metal
                      and T.residuo_de[j] + 1 in region}
        enlazado_top = enlazado_top or bool(unidos_top)
        candidatos = []
        for j, dj in zip(dadores_region, d0):
            j = int(j)
            if res_de[j] == k_metal:
                continue
            if j in unidos_top:
                candidatos.append((j, "bond"))
            elif dj <= corte:
                candidatos.append((j, "coordination"))
            elif dj <= CERCA and not es_proteina.get(int(res_de[j]), False):
                candidatos.append((j, "near"))
        orden_tipo = {"bond": 0, "coordination": 1, "near": 2}
        candidatos.sort(key=lambda x: (orden_tipo[x[1]], float(dist(X0, x[0], m))))
        en_shell = {j for j, t in candidatos if t != "near"}
        for j, tipo in candidatos:
            serie = dist(slice(None), j, m)
            v_md = serie[md]
            tipica = (distancia_tipica(elemento(z_m), elemento(R.z[j]), residuo_canonico(R.residuo_de[j]))
                      if tipo != "near" else None)
            r0, k = parametros.get(tuple(sorted((i_top, unidos_top[j]))), (None, None)) if tipo == "bond" else (
                None, None)
            sesgo = float(v_md.mean()) - r0 if r0 and n_md else None
            sesgos.append(sesgo)
            fila = {"metal": nom_m, "elemento_metal": elemento(z_m), "dador": nombre_atomo(j),
                    "elemento": elemento(R.z[j]), "tipo": tipo, "tipica": tipica,
                    "partida": round(float(serie[0]), 3) if partida else None,
                    "minimizada": round(float(serie[i_min]), 3) if i_min is not None else None,
                    "dinamica": estad(v_md),
                    "unido_pct": round(100.0 * float((v_md <= corte).mean()), 1) if n_md else None,
                    "en_rango_pct": round(100.0 * float((np.abs(v_md - tipica) <= TOLERANCIA_METAL).mean()), 1)
                    if tipica and n_md else None,
                    "r0": round(r0, 4) if r0 else None, "k": round(k, 1) if r0 else None,
                    "sesgo": round(sesgo, 4) + 0.0 if sesgo is not None else None,
                    # las medias de los cuartos de la dinámica (sitios_metal_comun.medias_bloques): si el enlace deriva
                    "bloques": medias_bloques(v_md) if r0 and n_md else None,
                    "carga": round(cargas_r[j], 3) + 0.0 if j < len(cargas_r) else None}
            filas.append(fila)
            columnas_d.append((f"{nombre_sitio} {nom_m}-{fila['dador']}", v_md))
        # Número de coordinación y aguas, por frame
        nc = np.zeros(n_fr, int)
        n_agua = np.zeros(n_fr, int)
        cuenta = {}  # dador (no agua) -> nº de frames de la dinámica a <= corte
        # (los N, O y S del mismo residuo también: los S de un cluster, los N del hemo)
        otros = dadores_region
        en_shell |= {int(j) for j, dj in zip(dadores_region, d0) if dj <= corte}
        for f in range(n_fr):
            cerca_p = otros[dist(f, otros, m) <= corte] if len(otros) else []
            w = int((dist(f, agua_o, m) <= corte).sum()) if len(agua_o) else 0
            nc[f] = len(cerca_p) + w
            n_agua[f] = w
            if f >= n_ref:
                for j in cerca_p:
                    cuenta[int(j)] = cuenta.get(int(j), 0) + 1
        ganados = sorted(({"dador": nombre_atomo(j), "ocupacion": round(100.0 * c / n_md, 1)}
                          for j, c in cuenta.items() if j not in en_shell and n_md and 100.0 * c / n_md >= GANADO),
                         key=lambda x: -x["ocupacion"])
        perdidos = [x["dador"] for x in filas if x["tipo"] != "near" and x["unido_pct"] is not None
                    and x["unido_pct"] < UNIDO]
        valores, veces = np.unique(nc[md], return_counts=True) if n_md else (np.array([]), np.array([]))
        metales_res.append({
            "metal": nom_m, "elemento": elemento(z_m), "corte": corte,
            "nc": {"partida": int(nc[0]) if partida else None,
                   "minimizada": int(nc[i_min]) if i_min is not None else None,
                   "media": round(float(nc[md].mean()), 2) if n_md else None,
                   "moda": int(valores[np.argmax(veces)]) if n_md else None,
                   "igual_pct": round(100.0 * float((nc[md] == nc[0]).mean()), 1) if n_md else None,
                   "distribucion": {str(int(v)): round(100.0 * c / n_md, 1) for v, c in zip(valores, veces)}},
            "aguas": {"partida": int(n_agua[0]) if partida else None,
                      "minimizada": int(n_agua[i_min]) if i_min is not None else None,
                      "media": round(float(n_agua[md].mean()), 2) if n_md else None},
            "ganados": ganados, "perdidos": perdidos})
        columnas_nc.append((f"{nombre_sitio} {nom_m}", nc[md], n_agua[md]))
        # Núcleo: pares del mismo residuo (un cluster, el hemo)
        for j in range(R.primeros[k_metal], R.primeros[k_metal + 1]):
            if j == m or R.z[j] <= 1:
                continue
            d_j = float(dist(X0, j, m))
            if R.z[j] in Z_METALES:
                if j < m or d_j > METAL_METAL:
                    continue
            elif d_j > corte:
                continue
            par = f"{elemento(z_m)}-{elemento(R.z[j])}"
            serie = dist(slice(None), j, m)
            nucleo.setdefault(par, []).append(serie)
            # el r0 de los enlaces del núcleo (los Fe-S de un cluster de MCPB.py; los Fe-Fe no son enlaces)
            j_top = T.primeros[r_metal - 1] + (j - R.primeros[k_metal])
            r0 = parametros.get(tuple(sorted((i_top, j_top))), (None, None))[0]
            r0_nucleo.setdefault(par, []).append(r0)
            atomos_nucleo.setdefault(par, []).append(f"{nom_m}-{R.nombres[j]}")
            if r0 and n_md:
                sesgos.append(float(serie[md].mean()) - r0)
            if R.z[j] in Z_METALES:
                pares_metal.append((nom_m, R.nombres[j], dist(slice(None), j, m)))
    nucleo_res = []
    for par, series in sorted(nucleo.items()):
        S = np.array(series)  # pares x frames
        r0s = r0_nucleo[par]
        con_r0 = [n for n, r0 in enumerate(r0s) if r0]
        nucleo_res.append({"par": par, "n": len(series),
                           "r0": [round(min(r0s[n] for n in con_r0), 4), round(max(r0s[n] for n in con_r0), 4)]
                           if con_r0 else None,
                           "sesgo": round(float(np.mean([S[n, md].mean() - r0s[n] for n in con_r0])), 4) + 0.0
                           if con_r0 and n_md else None,
                           # cada enlace del núcleo (los 12 Fe-S de un [4Fe-4S]) con su r0 y su media - r0: en la ronda
                           # 8 del cluster solo salía la media de todos
                           "enlaces": [{"atomos": atomos_nucleo[par][n], "r0": round(r0s[n], 4),
                                        "sesgo": round(float(S[n, md].mean()) - r0s[n], 4) + 0.0,
                                        "bloques": medias_bloques(S[n, md])}
                                       for n in con_r0] if con_r0 and n_md else [],
                           "partida": [round(float(S[:, 0].min()), 3), round(float(S[:, 0].max()), 3)]
                           if partida else None,
                           "minimizada": [round(float(S[:, i_min].min()), 3), round(float(S[:, i_min].max()), 3)]
                           if i_min is not None else None,
                           "dinamica": estad(S[:, md].ravel()) if n_md else None})
    # el núcleo deformado (utils.NUCLEO_CAMBIO, NUCLEO_MINIMO): los metales de un cluster se juntan si los términos del
    # sitio no los sujetan (3CB8 con ángulos a 0: FE1-FE3 hasta 0,12 Å). Frente a la partida (o a la minimización)
    deformado = None
    if pares_metal and n_md:
        malos, peores = np.zeros(n_md, dtype=bool), []
        for a, b, serie in pares_metal:
            v = serie[md]
            mal = (v < NUCLEO_MINIMO) | (np.abs(v - serie[X0]) > NUCLEO_CAMBIO)
            malos |= mal
            if mal.any():
                peores.append({"par": f"{a}-{b}", "partida": round(float(serie[X0]), 3),
                               "min": round(float(v.min()), 3), "max": round(float(v.max()), 3),
                               "pct": round(100.0 * float(mal.mean()), 1)})
        deformado = {"pct": round(100.0 * float(malos.mean()), 1), "pares": peores}
    sitio = {"sitio": nombre_sitio, "residuo": r_metal, "nombre": R.residuos[k_metal],
             "modelo": "bonded" if enlazado_top else "nonbonded", "metales": metales_res, "distancias": filas,
             "nucleo": nucleo_res, "nucleo_deformado": deformado, "sesgo_enlaces": sesgo_enlaces(sesgos),
             "catorce": catorce.get(nombre_sitio), "otro_ion": nombre_sitio.split()[-1] in otro_ion,
             "lj1264": not enlazado_top and any(tipos_top[m[0]] in con_1264 for m in m_sitio)}
    resumen["sitios"].append(sitio)
    print(f"  - {nombre_sitio} ({sitio['modelo']}): " + ", ".join(
        f"{x['metal']} CN {x['nc']['partida'] if x['nc']['partida'] is not None else x['nc']['minimizada']} -> "
        f"{x['nc']['media']}" + (f" (lost {', '.join(x['perdidos'])})" if x["perdidos"] else "")
        + (f" (gained {', '.join(g['dador'] for g in x['ganados'][:3])})" if x["ganados"] else "")
        for x in metales_res))
    for x in filas:
        if x["tipo"] != "near" and x["dinamica"]:
            print(f"    {x['metal']}-{x['dador']}: start {x['partida'] if x['partida'] is not None else '-'}, "
                  f"MD {x['dinamica']['media']:.2f} ± {x['dinamica']['sd']:.2f} Å"
                  + (f" (r0 {x['r0']:.3f}, {x['sesgo']:+.3f})" if x.get("sesgo") is not None else "")
                  + (f", quarters apart by {deriva(x['bloques']):.3f}" if x.get("bloques") else "")
                  + f", bound {x['unido_pct']:.0f} %")
    for x in nucleo_res:
        if x["sesgo"] is not None:
            print(f"    core {x['par']} ({x['n']}): MD {x['dinamica']['media']:.2f} Å, r0 {x['r0'][0]:.3f}-"
                  f"{x['r0'][1]:.3f}, mean - r0 {x['sesgo']:+.3f} Å")
            for k in range(0, len(x["enlaces"]), 6):
                print("      " + ", ".join(f"{y['atomos']} {y['sesgo']:+.3f} (r0 {y['r0']:.3f})"
                                           for y in x["enlaces"][k:k + 6]))
    if sitio["sesgo_enlaces"]:
        s_ = sitio["sesgo_enlaces"]
        print(f"    bonds of the metals: mean - r0 {s_['media']:+.3f} Å ({s_['n']} bonds, {s_['min']:+.3f} to "
              f"{s_['max']:+.3f})")
        nota = texto_sesgo(nombre_sitio, s_, len(m_sitio), sitio["catorce"])
        if nota:
            print(f"    note: {nota}")
    nota = texto_desvio_nonbonded(sitio)
    if nota:
        print(f"    note: {nota}")
    nota = texto_deriva(sitio)
    if nota:
        print(f"    WARNING: {nota}")
    if deformado and deformado["pct"]:
        print(f"    WARNING: the core of {nombre_sitio} is deformed in {deformado['pct']:g} % of the frames (a "
              f"metal-metal distance more than {NUCLEO_CAMBIO:g} Å from the start or below {NUCLEO_MINIMO:g} Å): "
              + ", ".join(f"{x['par']} {x['partida']:.2f} -> {x['min']:.2f}-{x['max']:.2f} Å" for x in
                          deformado["pares"][:6])
              + ". The metals of a cluster are 1-3 pairs and only the bonds and angles of the site hold them: look "
                "at its force constants (site.json: constantes_cero, angulos_empiricos)")

    # La figura: un panel por metal con sus dadores (y la típica) y uno con el número de coordinación
    if not n_md:
        continue
    paneles = [mr["metal"] for mr in metales_res]
    fig, ejes = estilo.figura(estilo.DOS_COLUMNAS, 1.25 * (len(paneles) + 1) + 0.4, nrows=len(paneles) + 1,
                              sharex=True, squeeze=False)
    ejes = ejes[:, 0]
    for ax, nom_m in zip(ejes, paneles):
        propias = [x for x in filas if x["metal"] == nom_m][:MAX_SERIES]
        for n, x in enumerate(propias):
            col = next(v for nombre, v in columnas_d if nombre == f"{nombre_sitio} {nom_m}-{x['dador']}")
            estilo.serie_temporal(ax, tiempos, col, n, x["dador"] + (" (near)" if x["tipo"] == "near" else ""),
                                  alfa=0.15)
        # La típica ± tolerancia de cada dador: una banda gris (las que se solapan, juntas)
        bandas = []
        for t in sorted({x["tipica"] for x in propias if x["tipica"]}):
            if bandas and t - TOLERANCIA_METAL <= bandas[-1][1]:
                bandas[-1][1] = t + TOLERANCIA_METAL
            else:
                bandas.append([t - TOLERANCIA_METAL, t + TOLERANCIA_METAL])
        for a, b in bandas:
            ax.axhspan(a, b, color=estilo.GRIS_CLARO, alpha=0.3, linewidth=0, zorder=0)
        ax.set_ylabel("Distance (Å)")
        estilo.rotulo(ax, f"{nombre_sitio} {nom_m}")
        if propias:
            ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), fontsize=6, frameon=False)
    ax = ejes[-1]
    for n, (nombre, nc_md, _) in enumerate(c for c in columnas_nc if c[0].startswith(nombre_sitio + " ")):
        ax.step(tiempos, nc_md, where="mid", color=estilo.color(n), linewidth=0.8,
                label=nombre.split()[-1] if len(paneles) > 1 else None)
    estilo.enteros(ax)
    ax.set_ylabel("Coordination")
    estilo.rotulo(ax, "Coordination number (N, O, S and waters within the cutoff)")
    if len(paneles) > 1:
        ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), fontsize=6, frameon=False)
    estilo.eje_tiempo(ax)
    estilo.guardar(fig, os.path.join(plots, "site_" + re.sub(r"[^A-Za-z0-9]", "_", nombre_sitio)))

with open(os.path.join(scratch, "summary.json"), "w") as f:
    json.dump(resumen, f, indent=1)
with open(os.path.join(scratch, "distances.dat"), "w") as f:
    f.write("# time_ns  " + "  ".join(c[0].replace(" ", "_") for c in columnas_d) + "\n")
    for k in range(n_md):
        f.write(f"{tiempos[k]:12.4f} " + " ".join(f"{c[1][k]:7.3f}" for c in columnas_d) + "\n")
with open(os.path.join(scratch, "coordination.dat"), "w") as f:
    f.write("# time_ns  " + "  ".join(f"CN_{c[0].replace(' ', '_')} waters_{c[0].replace(' ', '_')}"
                                      for c in columnas_nc) + "\n")
    for k in range(n_md):
        f.write(f"{tiempos[k]:12.4f} " + " ".join(f"{c[1][k]:3d} {c[2][k]:3d}" for c in columnas_nc) + "\n")
for fichero in os.listdir(tmp):
    os.remove(os.path.join(tmp, fichero))
os.rmdir(tmp)

descripcion = f"{len(trozos)} chunks ({trozos[0]} ... {trozos[-1]})" if len(trozos) > 1 else trozos[0]
guardar_meta(scratch, "metals", descripcion, inicio, fin, stride, ns_frame,
             {"tramo": args.tramo, "waters": args.waters, "partida": resumen["partida"],
              "sitios": [s["sitio"] for s in resumen["sitios"]]}, frames_trayectoria=total)

print(f"- Results in {RESULTADOS}/ and plots in {PLOTS}/")
print("")
print("THE ANALYSIS HAS FINISHED")
ap.log_elapsed()
