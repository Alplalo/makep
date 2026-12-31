# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Medidas geométricas a lo largo de la dinámica: distancias, ángulos y diedros que define el usuario.

Se definen en measures.txt (en la carpeta de la simulación; o medidas.txt, el nombre de antes) y/o con --measure,
una por línea:

    nombre   máscara1 máscara2 [máscara3 [máscara4]]   [< umbral]

  2 máscaras = distancia (Å), 3 = ángulo (°), 4 = diedro (°). Máscaras de cpptraj; NAME#n = n-ésima aparición de
  ese residuo (:MOL#2@C7, como en MM-GBSA). Varios átomos en una máscara = su centro geométrico (geom). El umbral
  ("< 3.5", "> 120") da el % del tiempo que se cumple.

Una sola pasada de cpptraj sobre el tramo pedido de la trayectoria completa: distance (con imagen periódica) y, de
los ángulos y diedros, los centros de sus máscaras y la celda de cada frame, y el ángulo o el diedro con la imagen más
corta de cada vector (medidas_comun.medida_angular: angle y dihedral de cpptraj no la miran). Resultados en
measures_results/ (measures.dat con el tiempo y una columna por medida, summary.json con media, desviación, error de
la media por bloques, mín/máx y % bajo umbral) y plots en plots_measures/. Los diedros se promedian como ángulos
(media circular).
"""

import argparse
import json
import math
import os
import sys

import estilo
import numpy as np

from analisis import AnalisisAP, DEFAULT_STRIP_MASK
from utils import (run_cpptraj, guardar_meta, AYUDA_TRAMO,
                   texto_medida, error_media_bloques, NOMBRE_TIPO, top_num_atoms)
from medidas_comun import (cargar_medidas, comprobar_medidas, comparar_umbral, ABSOLUTO, FICHERO_MEDIDAS, UNIDAD_MEDIDA,
                           UNIDAD_MEDIDA_ASCII, cargar_fel, lineas_medidas, leer_vectores, medida_angular,
                           frames_distintos)
import fel

parser = argparse.ArgumentParser(description="Distances, angles and dihedrals along the run")
parser.add_argument("--file", "--fichero", dest="fichero", default=FICHERO_MEDIDAS,
                    help=f"File with the measures (default: {FICHERO_MEDIDAS})")
parser.add_argument("--measure", "--medida", dest="medida", action="append", default=[],
                    help='A single measure (it can be repeated): "name :MOL#1@C7 :45@OG [< 3.5]"')
parser.add_argument("--range", "--tramo", dest="tramo", default="all", help=AYUDA_TRAMO + " (default: all)")
parser.add_argument("--stride", type=int, default=1, help="One frame out of N (default: 1)")
parser.add_argument("--fel", nargs=2, action="append", default=[], metavar=("X", "Y"),
                    help="Free energy surface of two measures (it can be repeated. Or 'fel X Y' in the file)")
parser.add_argument("--temperature", "--temperatura", dest="temperatura", type=float, default=None,
                    help="Temperature of the run for -kT ln P (K, default: temp0 of the mdin of the run, or 300 if "
                         "there is none)")
args = parser.parse_args()

ap = AnalisisAP()

print(" ---------------------------------------")
print("|  MEASURES: DISTANCES, ANGLES, DIHEDRALS |")
print(" ---------------------------------------")
print("")

RESULTADOS = "measures_results"
PLOTS = "plots_measures"

try:
    medidas = cargar_medidas(args.fichero, args.medida)
    medidas_pedidas = [dict(m) for m in medidas]
    pares_fel = cargar_fel(args.fichero, args.fel, medidas)
except ValueError as e:
    print("- ERROR in the measures:\n  " + str(e).replace("\n", "\n  "))
    sys.exit(1)

archivo_top = ap.busca_top_fulltraj(DEFAULT_STRIP_MASK)
archivo_full = ap.busca_fulltraj()
try:
    # NAME#n se traduce con el top de la trayectoria (la aparición no cambia al quitar agua/iones)
    medidas, avisos = comprobar_medidas(medidas, archivo_top)
except ValueError as e:
    print(f"- ERROR in the measures (topology {archivo_top}):\n  " + str(e).replace("\n", "\n  "))
    sys.exit(1)
for a in avisos:
    print(f"- Warning: {a}")

n_total, inicio, fin, tiempo_por_frame = ap.tramo_completa(archivo_full, args.tramo)
print(f"- {archivo_full}: {n_total} frames. Range {args.tramo}: frames {inicio}-{fin}, one out of {args.stride}")

scratch = os.path.join(ap.scratch_dir, RESULTADOS)
plots = os.path.join(ap.scratch_dir, PLOTS)
os.makedirs(scratch, exist_ok=True)
os.makedirs(plots, exist_ok=True)

############ CPPTRAJ ###########

def valores_cpptraj(medidas_, salida_, centros_):
    """(frames, {nombre: [valor de cada frame]}) de lo que escribió cpptraj con lineas_medidas: las distancias de
    distance y los ángulos y diedros de los centros de sus máscaras con la imagen más corta de cada vector
    (medidas_comun.medida_angular: angle y dihedral de cpptraj no la miran), entre moléculas (m["imagen"]):
    dentro de una, sin ella. De cada medida con imagen, también la directa (_directa_<nombre>). A 3 decimales, como
    los de cpptraj"""
    columnas_, frames_ = {}, []
    if os.path.exists(salida_):
        with open(salida_) as f:
            cab = None
            for linea in f:
                partes = linea.split()
                if not partes:
                    continue
                if linea.startswith("#"):
                    cab = [c.lstrip("#") for c in partes]
                    columnas_ = {c: [] for c in cab}
                    continue
                for c, v in zip(cab, partes):
                    columnas_[c].append(float(v))
        frames_ = [int(v) for v in columnas_.pop(cab[0], [])] if cab else []
    angulares = [m for m in medidas_ if m["tipo"] != "distancia"]
    if angulares and os.path.exists(centros_):
        frames_v, vec = leer_vectores(centros_)
        frames_ = frames_ or frames_v
        celdas = list(zip(vec["_ux"], vec["_uy"], vec["_uz"]))
        sin_celda = ((0.0, 0.0, 0.0),) * 3
        for i, m in enumerate(angulares):
            serie, directa = [], []
            for f in range(len(frames_v)):
                centros = [vec[f"_c{i}_{j}"][f] for j in range(len(m["cpptraj"]))]
                v = medida_angular(centros, celdas[f] if m.get("imagen", True) else sin_celda)
                serie.append(round(v, 3) if v is not None else float("nan"))
                if m.get("imagen", True):
                    d = medida_angular(centros, sin_celda)
                    directa.append(round(d, 3) if d is not None else float("nan"))
            columnas_[m["nombre"]] = serie
            if directa:
                columnas_[f"_directa_{m['nombre']}"] = directa
    return frames_, columnas_


datos_cpptraj = os.path.join(scratch, "measures_cpptraj.dat")
centros_cpptraj = os.path.join(scratch, "measures_centers.dat")
entrada = os.path.join(scratch, "measures.in")
salida = os.path.join(scratch, "measures.out")
lineas = [f"parm {archivo_top}", f"trajin {archivo_full} {inicio} {fin} {args.stride}"]
for med in medidas:
    print(f"  - {med['nombre']} ({NOMBRE_TIPO[med['tipo']]}): {' '.join(med['mascaras'])}"
          + (f"  ->  {' '.join(med['cpptraj'])}" if med["cpptraj"] != med["mascaras"] else ""))
lineas += lineas_medidas(medidas, datos_cpptraj, centros_cpptraj, directas=True) + ["run", "quit"]
with open(entrada, "w") as f:
    f.write("\n".join(lineas) + "\n")

print(f"- Computing {len(medidas)} measures with cpptraj...")
run_cpptraj(entrada, salida)

frames, columnas = valores_cpptraj(medidas, datos_cpptraj, centros_cpptraj)
faltan = [m["nombre"] for m in medidas if not columnas.get(m["nombre"])
          or any(math.isnan(v) for v in columnas[m["nombre"]])]
if faltan:
    print(f"- ERROR: cpptraj did not give {', '.join(faltan)} (or two of its centres are at the same place in some "
          f"frame). Check {salida}")
    sys.exit(1)
# Entre moléculas, la imagen periódica: en los frames en que da otro valor que la directa, una de las dos no vale. O
# las moléculas están a los dos lados de la caja (la imagen acierta), o la celda no es la de las coordenadas: fulltraj
# gira cada frame con su ajuste y la celda del NetCDF no gira (la imagen falla). Se dice en cuántos
frames_imagen = {m["nombre"]: frames_distintos(columnas[m["nombre"]], columnas.pop(f"_directa_{m['nombre']}", []),
                                               m["tipo"]) for m in medidas}
for nombre, n in frames_imagen.items():
    if n:
        print(f"- Warning: {nombre}: in {n} of {len(frames)} frames the periodic image gives another value than the "
              "direct one (it measures between two molecules: across the box the image is right, but fulltraj "
              "rotates each frame with its fit and the cell of the full trajectory does not rotate, so there it can "
              "be wrong). Check those frames")


############ PARTIDA Y MINIMIZACIÓN ###########

def en_referencias():
    """Cada medida en la estructura de partida del build (el cristal o el modelo, antes de minimizar) y en la
    minimización: {nombre: {"partida": v, "minimizada": v}}. Con el top completo (el de la trayectoria no tiene el
    agua del rst7), con las máscaras traducidas con él. {} si no se puede (sin top completo ni estructuras)"""
    try:
        top = ap.busca_top_original()
    except SystemExit:
        return {}
    refs = [(k, r) for k, r in zip(("partida", "minimizada"), ap.referencias_build(top_num_atoms(top))) if r]
    if not refs:
        return {}
    try:
        traducidas, _ = comprobar_medidas([dict(m) for m in medidas_pedidas], top)
    except ValueError as e:
        print(f"- Warning: the measures cannot be taken in the starting structure ({e})")
        return {}
    salida_ref = os.path.join(scratch, "measures_reference.dat")
    centros_ref = os.path.join(scratch, "measures_reference_centers.dat")
    lineas_ref = [f"parm {top}"] + [f"trajin {r}" for _, r in refs]
    lineas_ref += lineas_medidas(traducidas, salida_ref, centros_ref) + ["run", "quit"]
    entrada_ref = os.path.join(scratch, "measures_reference.in")
    with open(entrada_ref, "w") as f:
        f.write("\n".join(lineas_ref) + "\n")
    run_cpptraj(entrada_ref, os.path.join(scratch, "measures_reference.out"))
    frames_ref, cols = valores_cpptraj(traducidas, salida_ref, centros_ref)
    valores = {}
    for c, serie in cols.items():
        for f, v in zip(frames_ref, serie):
            if 1 <= f <= len(refs) and not math.isnan(v):
                valores.setdefault(c, {})[refs[f - 1][0]] = round(float(v), 3)
    for fichero in (salida_ref, centros_ref, entrada_ref, os.path.join(scratch, "measures_reference.out")):
        if os.path.exists(fichero):
            os.remove(fichero)
    texto = {"partida": "start", "minimizada": "minimized"}
    print("- In the start (" + ", ".join(f"{texto[k]}: {os.path.basename(r)}" for k, r in refs) + "): " + ", ".join(
        f"{n} " + " / ".join(f"{v[k]:.2f}" for k, _ in refs if k in v) for n, v in valores.items()))
    return valores


referencia_valores = en_referencias()
# frame k analizado (1, 2...) = frame inicio + (k-1)*stride; frame i = el instante i * ns/frame
tiempos = [(inicio + (k - 1) * args.stride) * tiempo_por_frame for k in frames]

############ ESTADÍSTICA ###########


def estadistica(valores, tipo):
    """Media, desviación, error de la media por bloques, mín y máx. Diedros: media circular, y el resto sobre
    la diferencia con esa media en (-180, 180] (para que -179 y 179 no den una media de 0). El % del umbral de un
    diedro compara el valor de cpptraj, en (-180, 180]"""
    v = np.asarray(valores, dtype=float)
    if tipo == "diedro":
        rad = np.radians(v)
        media = math.degrees(math.atan2(np.mean(np.sin(rad)), np.mean(np.cos(rad))))
        desv = (v - media + 180.0) % 360.0 - 180.0
        err = error_media_bloques(desv.tolist())
        # mín y máx alrededor de la media (pueden pasar de ±180): antes los de cpptraj, y un diedro que oscila en
        # torno a 180 salía con -179,9 y 179,9
        return {"media": round(media, 3), "sd": round(float(np.std(desv)), 3),
                "error": round(err["sem"], 3) if err else None, "meseta": err["meseta"] if err else None,
                "min": round(media + float(desv.min()), 3), "max": round(media + float(desv.max()), 3)}
    err = error_media_bloques(v.tolist())
    return {"media": round(float(v.mean()), 3), "sd": round(float(v.std()), 3),
            "error": round(err["sem"], 3) if err else None, "meseta": err["meseta"] if err else None,
            "min": round(float(v.min()), 3), "max": round(float(v.max()), 3)}


resumen = {"tramo": args.tramo, "inicio": inicio, "fin": fin, "stride": args.stride, "frames": len(frames),
           "tiempo_ns": [round(tiempos[0], 4), round(tiempos[-1], 4)], "medidas": []}
for med in medidas:
    valores = columnas[med["nombre"]]
    fila = {"nombre": med["nombre"], "tipo": med["tipo"], "unidad": UNIDAD_MEDIDA[med["tipo"]],
            "mascaras": med["mascaras"], "cpptraj": med["cpptraj"]}
    fila.update(estadistica(valores, med["tipo"]))
    fila["imagen"] = bool(med.get("imagen", True))
    if frames_imagen.get(med["nombre"]):
        fila["frames_imagen_distinta"] = frames_imagen[med["nombre"]]
    fila.update(referencia_valores.get(med["nombre"], {}))
    if med["umbral"]:
        op, x = med["umbral"]
        fila["umbral"] = f"{op} {x:g}"
        fila["pct_umbral"] = round(100.0 * sum(comparar_umbral(v, med["umbral"]) for v in valores) / len(valores), 2)
    resumen["medidas"].append(fila)
    texto = f"  - {med['nombre']}: {fila['media']:.2f} ± {fila['sd']:.2f} {fila['unidad']}"
    if fila["error"] is not None:
        texto += f" (error of the mean {fila['error']:.2f})"
    if "pct_umbral" in fila:
        texto += f", {fila['umbral']}: {fila['pct_umbral']:.1f} % of the time"
    print(texto)

with open(os.path.join(scratch, "measures.dat"), "w") as f:
    f.write("# time_ns " + " ".join(f"{m['nombre']}({UNIDAD_MEDIDA_ASCII[m['tipo']]})" for m in medidas) + "\n")
    for i, t in enumerate(tiempos):
        f.write(f"{t:12.4f} " + " ".join(f"{columnas[m['nombre']][i]:10.3f}" for m in medidas) + "\n")
with open(os.path.join(scratch, "summary.json"), "w") as f:
    json.dump(resumen, f, indent=1)
for fichero in (datos_cpptraj, centros_cpptraj):
    if os.path.exists(fichero):
        os.remove(fichero)

guardar_meta(scratch, "measures", archivo_full, inicio, fin, args.stride, tiempo_por_frame,
             {"tramo": args.tramo, "centro": "geom", "imagen": "por_molecula",
              # las definiciones y los pares del FEL: status los compara con los de measures.txt de ahora
              "medidas": [texto_medida(m) for m in medidas_pedidas], "fel": [list(p) for p in pares_fel]})

########### PLOTS ###########

print("- Making plots...")
estilo.aplicar()
EJE = {"distancia": "Distance (Å)", "angulo": "Angle (°)", "diedro": "Dihedral (°)"}
for med, fila in zip(medidas, resumen["medidas"]):
    y = columnas[med["nombre"]]
    if med["tipo"] == "diedro":  # centrado en la media circular: sin saltos de 360° al cruzar ±180
        y = [fila["media"] + ((v - fila["media"] + 180.0) % 360.0 - 180.0) for v in y]
    fig, ax = estilo.figura()
    estilo.serie_temporal(ax, tiempos, y)
    if med["umbral"]:
        op, x = med["umbral"]
        estilo.linea_referencia(ax, x, f"{op} {estilo.con_unidad(f'{x:g}', fila['unidad'])} "
                                       f"({fila['pct_umbral']:.0f}% of time)")
        if op.startswith(ABSOLUTO):  # |x| > 120: también la de -120
            estilo.linea_referencia(ax, -x)
        estilo.leyenda_arriba(ax)
    estilo.eje_tiempo(ax)
    ax.set_ylabel(EJE[med["tipo"]])
    estilo.rotulo(ax, med["nombre"])
    estilo.guardar(fig, os.path.join(plots, med["nombre"]))

# Superficies de energía libre de los pares pedidos (diedros centrados en su media, como en sus gráficas)
resumen["fel"] = []
temperatura = ap.obtener_temperatura(args.temperatura) if pares_fel else None
for a, b in pares_fel:
    serie = {}
    for nombre in (a, b):
        med, fila = next((m, r) for m, r in zip(medidas, resumen["medidas"]) if m["nombre"] == nombre)
        v = columnas[nombre]
        if med["tipo"] == "diedro":
            v = [fila["media"] + ((x - fila["media"] + 180.0) % 360.0 - 180.0) for x in v]
        serie[nombre] = (v, f"{nombre} ({UNIDAD_MEDIDA[med['tipo']]})")
    info = fel.dibujar(serie[a][0], serie[b][0], serie[a][1], serie[b][1], os.path.join(plots, f"fel_{a}_{b}"),
                       rotulo="Free energy", temperatura=temperatura)
    if info:
        resumen["fel"].append(dict(info, x=a, y=b))
        print(f"  - Surface {a} / {b}: minimum at {a} = {info['min_x']:.2f}, {b} = {info['min_y']:.2f}"
              + (f"  (warning: {info['aviso']})" if info.get("aviso") else ""))
    else:  # antes se omitía sin decir nada
        print(f"  - Surface {a} / {b}: not made, {len(serie[a][0])} frames (it needs at least {fel.MIN_FRAMES}: "
              "a longer --range or a smaller --stride)")
if resumen["fel"]:
    with open(os.path.join(scratch, "summary.json"), "w") as f:
        json.dump(resumen, f, indent=1)

print(f"- Results in {RESULTADOS}/ and plots in {PLOTS}/")
print("")
print("THE ANALYSIS HAS FINISHED")
ap.log_elapsed()
