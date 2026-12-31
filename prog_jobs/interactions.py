# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Interacciones de cada ligando con su entorno a lo largo de la dinámica (makep submit-interactions), con el motor de
interacciones (interacciones.py) y sus criterios (umbrales.py).

Lee los trozos de la producción (fulltraj quita el agua, y aquí cuentan las aguas puente) directamente del NetCDF,
sin cpptraj: en cada frame, cada molécula entera a la imagen periódica más cercana al ligando (huella.Imagen, con la
celda del frame), y las aguas con su identidad del top (sin closest). Los frames se reparten entre las CPUs del job.
Delante, la estructura de partida del build (el cristal o el modelo con sus H): no es un frame, no entra en la
ocupación, y dice qué interacciones estaban ya.

Por ligando, en interactions_results/:
- summary.json (lo lee el portal sin numpy): cada interacción con su ocupación y su error por bloques, sus tramos y
  su vida, si estaba en la partida, sus átomos (la clase de equivalentes y los pares concretos), el puente salino en
  una fila con su puente de H, el agua puente con sus aguas, los lípidos de una membrana juntos (una fila por tipo,
  huella.LIPIDOS), las repulsiones entre cargas iguales, el frame representativo y los criterios con que se hizo
- <ficha>_events.npz: cada suceso frame a frame, con lo medido (interacciones.guardar): otro criterio sin releer
- <ficha>_representative.pdb (con el esqueleto de toda la proteína), <ficha>_snapshots.pdb (el snapshot de cada
  escalón del umbral del report que da otro frame), <ficha>_interactions.pml (PyMOL, un solo fichero) y
  <ficha>_interactions.csv
y la huella con el tiempo en plots_interactions/ (PNG y PDF).
"""

import argparse
import json
import math
import multiprocessing
import os
import re
import sys

import dibujo2d
import estilo
import numpy as np

from analisis import AnalisisAP, IONES_SOLVENTE
import huella
import interacciones as I
import restricciones
import topologia
import umbrales
from utils import (AYUDA_TRAMO, netcdf_variables, guardar_meta, leer_meta,
                   etiqueta_pdb, numeracion_proyecto, requested_cpus_from_env,
                   top_num_atoms, METODOS, leer_registro)

parser = argparse.ArgumentParser(description="Interactions of each ligand with its surroundings along the dynamics "
                                             "(H bonds, salt bridges, hydrophobic, pi, metal, water bridges), with "
                                             "their occupancy, error, lifetime and whether they were in the start")
parser.add_argument("--range", "--tramo", dest="tramo", default="all", help=AYUDA_TRAMO + " (default: all)")
parser.add_argument("--stride", type=int, default=None,
                    help="One frame out of N of the chunks (default: the smallest that leaves --max-frames)")
parser.add_argument("--max-frames", type=int, default=2000, dest="max_frames",
                    help="Frames analysed at most when --stride is not given (0 = all, default: 2000)")
parser.add_argument("--ligand", "--ligando", dest="ligando", default=None,
                    help="Only these ligands: residue names or tags separated by commas, e.g. FAD,NAD#2 (default: all)")
grupo_umbrales = parser.add_argument_group("thresholds (default: the criteria of makep)")
for _clave, _constante in umbrales.CLAVES_CONF.items():
    grupo_umbrales.add_argument("--" + _clave.replace("_", "-"), dest=_clave, default=None, metavar="X",
                                help=umbrales.ayuda_umbral(_clave).replace("%", "%%"))
args = parser.parse_args()
if args.stride is not None and args.stride < 1:
    print("- ERROR: --stride must be >= 1")
    sys.exit(1)
try:
    CRITERIOS = umbrales.juego({k: getattr(args, k) for k in umbrales.CLAVES_CONF})
except ValueError as e:
    print(f"- ERROR: {e}")
    sys.exit(1)

ap = AnalisisAP()

print(" ----------------")
print("|  INTERACTIONS  |")
print(" ----------------")
print("")

RESULTADOS = "interactions_results"
PLOTS = "plots_interactions"
JOB = "interactions"
MAX_FILAS = 25        # interacciones en la figura de la huella

cambiados = umbrales.cambiados(CRITERIOS)
if cambiados:
    print("- Thresholds that are not the default ones: "
          + ", ".join(f"{k.lower()} = {umbrales.texto_valor(k, v)} (default {umbrales.UMBRALES[k][0]:g})"
                      for k, v in cambiados.items()))
else:
    print("- Thresholds: the default ones of makep")

############### TOP, LIGANDOS, REFERENCIA ################

archivo_top = ap.busca_top_original()
print(f"- Topology: {archivo_top}")
T = topologia.Top(archivo_top)
etiquetas = T.residuos
n_atomos = [T.primeros[r + 1] - T.primeros[r] for r in range(len(etiquetas))]
proteina = {r - 1 for r in ap.proteina(etiquetas, archivo_top)}   # desde 0
pares, fichas, elegidos = ap.ligandos(archivo_top, etiquetas, n_atomos, args.ligando)

natom = top_num_atoms(archivo_top)
partida, minimizada = ap.referencias_build(natom)
referencia = partida or minimizada
if referencia:
    de_donde = ("starting structure of the build (crystal or model)" if partida
                else "minimized structure (the build one is not found or has other atoms)")
    print(f"- Start: {referencia}, the {de_donde}")
    ref_xyz = np.array(restricciones.leer_coordenadas(referencia), dtype=float)
else:
    print("- Warning: no starting or minimized structure with the atoms of the topology. The interactions are not "
          "compared with the start")
    ref_xyz = None
numeracion = numeracion_proyecto()
# las coordenadas 2D de cada ligando (PDBe), que el portal baja a 00_source/depiction/ (aquí no hay red)
SOURCE_2D = dibujo2d.carpeta_source()

############### TROZOS Y TRAMO ################

trozos, total, inicio, fin, stride, lecturas, globales, ns_frame = ap.tramo_trozos(args.tramo, args.stride,
                                                                                    args.max_frames)
frames = []   # (trozo, frame del trozo desde 0)
for trozo, a, b, gs in lecturas:
    if gs is None:
        print(f"- ERROR: {trozo} is not a NetCDF chunk: the interactions are read from NetCDF chunks")
        sys.exit(1)
    frames += [(trozo, k - 1) for k in range(a, b + 1, stride)][:len(gs)]
ns_paso = ns_frame * stride if ns_frame else None
tiempos = [g * ns_frame for g in globales] if ns_frame else [float(g) for g in globales]

scratch = os.path.join(ap.scratch_dir, RESULTADOS)
plots = os.path.join(ap.scratch_dir, PLOTS)
os.makedirs(scratch, exist_ok=True)
os.makedirs(plots, exist_ok=True)


def nombre_fichero(ficha):
    return re.sub(r"[^A-Za-z0-9]", "_", ficha)


def etiqueta(r):
    """El residuo r (desde 0) con su cadena y número del PDB: 'SER A:39'"""
    return etiqueta_pdb(etiquetas[r], r + 1, numeracion)


############### QUÍMICA ################

primera = np.array(netcdf_variables(frames[0][0])["coordinates"][frames[0][1]], dtype=float)
Q = I.Quimica(T, ref_xyz if ref_xyz is not None else primera, plano=CRITERIOS["RING_PLANAR_MAX"])
avisos_carga = Q.avisos_carga(tol=CRITERIOS["CHARGE_CHECK_TOL"])
for aviso in avisos_carga:
    print(f"- Warning: {aviso}. Its charged groups may be missing in the salt bridges")
MOLECULA = Q.cadenas()
IMAGEN = huella.Imagen(T.primeros, MOLECULA)
receptor = [r for r in range(len(etiquetas)) if not Q.agua[r] and etiquetas[r] not in IONES_SOLVENTE]
# los lípidos de una membrana se intercambian: van juntos, una fila por tipo (huella.LIPIDOS)
# (T.lipidos recorre todo el top cada vez: una sola)
LIPIDOS_TOP = T.lipidos
GRUPOS = huella.grupos_lipidos(etiquetas, receptor, LIPIDOS_TOP)
if GRUPOS:
    print(f"- Membrane: the interactions with its {len(T.moleculas_lipido())} lipids "
          f"({', '.join(sorted({etiquetas[r] for r in GRUPOS}))}) go in one row per type, '{huella.LIPIDOS}', with how "
          "many different lipids make it: the lipids exchange during the run")
# el esqueleto de la proteína: sobre él se superpone el snapshot de cada umbral al frame representativo
ESQUELETO = [a for r in sorted(proteina) for a in range(T.primeros[r], T.primeros[r + 1])
             if T.nombres[a].strip() in ("N", "CA", "C")]
planes = []
for residuo, nombre in elegidos:
    A = [residuo - 1]
    atomos = np.arange(T.primeros[residuo - 1], T.primeros[residuo])
    planes.append({"residuo": residuo, "nombre": nombre, "ficha": fichas[residuo], "A": A,
                   "B": [r for r in receptor if r != residuo - 1], "atomos": atomos[Q.z[atomos] > 1]})


def nuevo_motor(plan):
    return I.Motor(Q, plan["A"], plan["B"], I.criterios(**CRITERIOS))


def leer_frame(variables, k, atomos):
    """Las coordenadas del frame k de un trozo, con cada molécula en la imagen más cercana a esos átomos. El frame, con
    utils.leer_registro (os.pread) y no por el memmap: cada ligando relee los frames, y las páginas leídas se quedaban
    en la memoria del proceso (lo de hydration). Los mismos números"""
    celda = None
    if "cell_lengths" in variables:
        celda = huella.matriz_celda(variables["cell_lengths"][k], variables["cell_angles"][k])
    return IMAGEN.frame(np.asarray(leer_registro(variables["coordinates"], k), dtype=np.float64), celda, atomos)


def pasada(tarea):
    """Los frames de una tarea (un ligando y un tramo seguido de frames): los sucesos y las repulsiones"""
    k_plan, mis_frames = tarea
    plan = planes[k_plan]
    motor = nuevo_motor(plan)
    repulsion = huella.Repulsiones(Q, plan["A"], plan["B"], CRITERIOS["SALT_D_MAX"])
    abierto = (None, None)
    for trozo, k in mis_frames:
        if abierto[0] != trozo:
            abierto = (trozo, netcdf_variables(trozo))
        X = leer_frame(abierto[1], k, plan["atomos"])
        motor.frame(X)
        repulsion.frame(X)
    return k_plan, motor.exporta(), repulsion.exporta()


def dibujo_ligando(plan, X):
    """El dibujo 2D del ligando: con las coordenadas de PDBe de su código (por nombre de átomo o emparejando sus
    enlaces) o, sin ellas, la proyección de sus coordenadas X sobre su plano principal"""
    r = plan["A"][0]
    atomos = [a for a in range(T.primeros[r], T.primeros[r + 1]) if Q.z[a] >= 1]   # sin puntos extra
    local = {a: k for k, a in enumerate(atomos)}
    nombres = [T.nombres[a].strip() for a in atomos]
    elementos = [huella._SIMBOLO.get(int(Q.z[a]), "X") for a in atomos]
    enlaces = sorted({(min(local[a], local[b]), max(local[a], local[b])) for a in atomos for b in T.vecinos[a]
                      if b in local})
    for dep in dibujo2d.leer_de(SOURCE_2D, etiquetas[r]):     # su código o, con un nombre de MCPB.py, los posibles
        dibujo = dibujo2d.del_ligando(nombres, elementos, enlaces, dep)
        if dibujo:
            return dibujo
    return dibujo2d.proyeccion(nombres, elementos, enlaces, X[atomos])


cpus = max(1, min(requested_cpus_from_env() or 1, len(frames)))
tareas = []
for k_plan in range(len(planes)):
    cortes = np.linspace(0, len(frames), cpus + 1).astype(int)
    tareas += [(k_plan, frames[a:b]) for a, b in zip(cortes[:-1], cortes[1:]) if b > a]
print(f"- {len(planes)} ligand{'s' if len(planes) > 1 else ''}, {len(frames)} frames each, {cpus} CPU"
      f"{'s' if cpus > 1 else ''}...")
if cpus > 1:
    with multiprocessing.get_context("fork").Pool(cpus) as pool:
        partes = pool.map(pasada, tareas, chunksize=1)
else:
    partes = [pasada(t) for t in tareas]

############### POR LIGANDO ################


def figura_huella(datos, ruta, titulo):
    """La huella con el tiempo: una fila por interacción (de la más a la menos ocupada, desde el umbral), su barra de
    ocupación con el error por bloques y la marca de la partida, y a la derecha la tira de cuándo está"""
    filas = huella.filas_figura(datos["interacciones"], MAX_FILAS)
    if not filas:
        return False
    n = datos["frames"]
    alto = max(1.3, 0.55 + 0.19 * len(filas))
    fig, (ax, at) = estilo.figura(estilo.DOS_COLUMNAS, alto, ncols=2, sharey=True,
                                  gridspec_kw={"width_ratios": [1.0, 2.2], "wspace": 0.04})
    t0, dt = (tiempos[0], ns_paso) if ns_paso else (0.0, 1.0)
    for y, x in enumerate(filas):
        color = "#" + huella.COLOR_TIPO[x["tipo"]]
        ax.barh(y, x["ocupacion"], height=0.62, color=color, xerr=x["error"] or None,
                error_kw={"ecolor": estilo.NEGRO, "elinewidth": 0.6, "capsize": 1.5})
        if x["partida"] in ("yes", "possible"):
            ax.plot([-5], [y], marker="D", markersize=3.2, clip_on=False, color=estilo.NEGRO,
                    markerfacecolor=estilo.NEGRO if x["partida"] == "yes" else "white", markeredgewidth=0.6)
        at.broken_barh([(t0 + a * dt, largo * dt) for a, largo in x["tramos"]], (y - 0.31, 0.62), color=color,
                       linewidth=0, rasterized=len(x["tramos"]) > 400)
    ax.set_yticks(range(len(filas)))
    ax.set_yticklabels(huella.etiquetas_figura(filas, estilo.etiqueta_residuo), fontsize=6.5)
    ax.set_ylim(len(filas) - 0.5, -0.5)
    ax.set_xlim(0, 100)
    ax.set_xticks([0, 50, 100])
    ax.set_xlabel("Occupancy (% of frames)")
    ax.tick_params(axis="y", length=0, pad=9)
    at.tick_params(axis="y", length=0)
    at.set_xlim(t0, t0 + n * dt)
    at.set_xlabel("Time (ns)" if ns_paso else "Frame")
    # las que se enseñan o, si ninguna llega al umbral, todas (huella.filas_figura): cuántas de ellas se dibujan
    arriba = huella.arriba(datos["interacciones"])
    parte = estilo.parte_dibujada(len(filas), len(arriba or huella.principales(datos["interacciones"])),
                                  "the most frequent", f" at {huella.UMBRAL:g} % or more" if arriba else "")
    # el título, con los paneles ya colocados: constrained cuenta su centro y, si pasa del primer panel (con las
    # etiquetas largas), abría un hueco entre los dos y los estrechaba. Al guardar entra entero (estilo._con_titulos)
    fig.canvas.draw()
    fig.set_layout_engine("none")
    estilo.rotulo(ax, f"{titulo}{parte}. Diamond: in the start (hollow: possible)")
    estilo.guardar(fig, ruta)
    return True


COLOR_ATOMO = {"N": "#3050F8", "O": "#E8322D", "S": "#B8960A", "P": "#FF8000", "F": "#1FA01F", "CL": "#1FA01F",
               "BR": "#8B4513", "I": "#940094"}


def figura_2d(datos, ruta, titulo):
    """El diagrama 2D del ligando con las interacciones que se enseñan (las del umbral por defecto, las mismas que
    la tarjeta del report): cada una, una línea de puntos del color de su tipo del átomo del ligando a la etiqueta de
    su residuo, más gruesa cuanta más ocupación, con su % encima"""
    dib = datos["dibujo2d"]
    vis, pos = dibujo2d.del_umbral(dib, datos["interacciones"], huella.UMBRAL, huella.APARTE)
    if not vis:
        return False
    x0, y0, x1, y1 = dibujo2d.caja(dib, [pos])
    ancho = min(estilo.DOS_COLUMNAS, max(estilo.UNA_COLUMNA, 0.19 * (x1 - x0)))
    escala = ancho / (x1 - x0)                 # pulgadas por unidad del dibujo
    fig, ax = estilo.figura(ancho, escala * (y1 - y0) + 0.25)
    pt = 72.0 * escala                         # puntos por unidad
    xy = [(a[2], a[3]) for a in dib["atomos"]]
    for a, b, orden in dib["enlaces"]:
        (ax_, ay), (bx, by) = xy[a], xy[b]
        largo = math.hypot(bx - ax_, by - ay) or 1.0
        nx, ny = -(by - ay) / largo, (bx - ax_) / largo
        for lado in ((0.0,), (-0.13, 0.13), (-0.22, 0.0, 0.22))[min(orden, 3) - 1]:
            ax.plot([ax_ + lado * nx, bx + lado * nx], [ay + lado * ny, by + lado * ny], color=estilo.NEGRO,
                    linewidth=0.9, solid_capstyle="round", zorder=2)
    for nombre, elemento, x, y in dib["atomos"]:
        if elemento.upper() != "C":
            ax.text(x, y, elemento, ha="center", va="center", fontsize=0.72 * pt, zorder=3,
                    color=COLOR_ATOMO.get(elemento.upper(), estilo.NEGRO),
                    bbox={"boxstyle": "circle,pad=0.08", "facecolor": "white", "edgecolor": "none"})
    color_res = {}
    for _, x, ancla in vis:
        color = "#" + huella.COLOR_TIPO[x["tipo"]]
        px, py = pos[x["residuo"]]
        color_res.setdefault(x["residuo"], color)          # el de su interacción más frecuente
        ax.plot([ancla[0], px], [ancla[1], py], color=color, linewidth=0.6 + 1.6 * x["ocupacion"] / 100.0,
                linestyle=(0, (2.2, 1.6)), zorder=1)
        tx, ty = dibujo2d.punto_pct(ancla, (px, py), x["residuo"])
        ax.text(tx, ty, f"{x['ocupacion']:.0f} %",
                ha="center", va="center", fontsize=0.5 * pt, color=color, zorder=4,
                bbox={"boxstyle": "round,pad=0.12", "facecolor": "white", "edgecolor": "none"})
    for residuo, (px, py) in pos.items():
        ax.text(px, py, estilo.etiqueta_residuo(residuo), ha="center", va="center", fontsize=0.6 * pt, zorder=5,
                color=estilo.NEGRO, bbox={"boxstyle": "round,pad=0.3", "facecolor": "white",
                                          "edgecolor": color_res[residuo], "linewidth": 0.9})
    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)
    ax.set_aspect("equal")
    ax.axis("off")
    tipos = list(dict.fromkeys(x["tipo"] for _, x, _ in vis))
    ax.legend([plt_linea("#" + huella.COLOR_TIPO[t]) for t in tipos],
              [huella.NOMBRE_TIPO[t].replace("Pi", "π").replace("pi", "π") for t in tipos], loc="upper center",
              bbox_to_anchor=(0.5, 0.0), ncol=min(4, len(tipos)), frameon=False, fontsize=6.5, handlelength=2.2)
    estilo.rotulo(ax, f"{titulo}. Interactions in {huella.UMBRAL:g} % of the frames or more"
                  + ("" if dib["origen"] == "pdbe" else " (projection of the 3D structure)"))
    estilo.guardar(fig, ruta)
    return True


def plt_linea(color):
    from matplotlib.lines import Line2D
    return Line2D([0], [0], color=color, linewidth=1.4, linestyle=(0, (2.2, 1.6)))


estilo.aplicar()
resumen = {"version": 1, "paso": huella.PASO, "criterios": CRITERIOS,
           "cambiados": {k.lower(): v for k, v in cambiados.items()},
           "umbral": huella.UMBRAL, "conservada": huella.CONSERVADA, "avisos_carga": avisos_carga,
           "referencia": os.path.basename(referencia) if referencia else None,
           "referencia_es": ("build" if partida else "minimized") if referencia else None,
           "ns_por_paso": ns_paso, "ligandos": []}
for k_plan, plan in enumerate(planes):
    ficha, base = plan["ficha"], nombre_fichero(plan["ficha"])
    motor = nuevo_motor(plan)
    repulsion = huella.Repulsiones(Q, plan["A"], plan["B"], CRITERIOS["SALT_D_MAX"])
    if ref_xyz is not None:
        motor.frame(ref_xyz, partida=True)
    for k, parte, parte_rep in partes:
        if k == k_plan:
            motor.importa(parte)
            repulsion.importa(parte_rep)
    S = motor.sucesos(([tiempos[0]] if ref_xyz is not None else []) + tiempos)
    filas_P, P = I.presencia(S, "interaccion", sin_salinos=True, grupos=GRUPOS)
    # el snapshot de cada escalón del umbral: el del umbral por defecto es el frame representativo, y los de los
    # demás frames van superpuestos a él por el esqueleto de la proteína (la cinta es la del representativo)
    pasos = huella.escalones(P, [x["tipo"] for x in filas_P])
    rep = pasos[huella.UMBRAL]
    X_de = {rep: leer_frame(netcdf_variables(frames[rep][0]), frames[rep][1], plan["atomos"])}
    for f in sorted(set(pasos.values()) - {rep}):
        X_de[f] = huella.encajar(leer_frame(netcdf_variables(frames[f][0]), frames[f][1], plan["atomos"]),
                                 X_de[rep], ESQUELETO)
    X_rep = X_de[rep]
    datos = huella.resumir(motor, S, etiqueta, proteina, ns_paso, repulsion, X_de, pasos, GRUPOS)
    datos = dict({"ficha": ficha, "nombre": plan["nombre"], "residuo": plan["residuo"],
                  "etiqueta": etiqueta(plan["residuo"] - 1),
                  "tiempo_ns": [tiempos[0], tiempos[-1]] if ns_paso else None},
                 **datos)
    datos["representativo"] = {"frame": globales[rep], "ns": round(tiempos[rep], 6) if ns_paso else None,
                               "pdb": f"{base}_representative.pdb"}
    titulo = f"interactions of {datos['etiqueta']}"
    pdb, donde = huella.pdb_representativo(Q, X_rep, plan["A"], proteina, numeracion, datos["interacciones"], titulo)
    # dónde está cada residuo en ese PDB (cadena, número): para dibujarlo en el report
    datos["pdb_ligando"] = [list(donde[r]) for r in plan["A"] if r in donde]
    for x in datos["interacciones"]:
        x["pdb"] = list(donde[x["res"] - 1]) if x["res"] - 1 in donde else None
        for k in ("agua", "agua2"):
            r = (x.get("rep") or {}).get("res_" + k)
            if r and r - 1 in donde:
                x["rep"]["pdb_" + k] = list(donde[r - 1])
    with open(os.path.join(scratch, f"{base}_representative.pdb"), "w") as f:
        f.write(pdb)
    # los snapshots de los demás umbrales: su frame de la dinámica, y un MODEL cada uno en un solo PDB
    modelos = []
    for snap in datos["snapshots"]:
        f_snap = snap["frame"]
        snap.update(frame=globales[f_snap], ns=round(tiempos[f_snap], 6) if ns_paso else None)
        if snap["representativo"]:
            continue
        cuando = f"frame {snap['frame']}" + (f", {snap['ns']:g} ns" if ns_paso else "")
        modelos.append((f"thresholds {huella.texto_umbrales(snap['umbrales'])}, {cuando}", X_de[f_snap])
                       + huella.residuos_snapshot(datos["interacciones"], snap))
        snap["modelo"] = len(modelos)
        # el lípido de una fila de los lípidos en ese snapshot, dónde está en su PDB (la tarjeta lo resalta a él)
        for d in (snap.get("dibujo") or {}).values():
            if d.get("res_b"):
                d["pdb_b"] = list(huella.cadena_numero(Q, d["res_b"] - 1, numeracion, MOLECULA))
    if modelos:
        with open(os.path.join(scratch, f"{base}_snapshots.pdb"), "w") as f:
            f.write(huella.pdb_snapshots(Q, modelos, plan["A"], proteina, numeracion, titulo))
    with open(os.path.join(scratch, f"{base}_interactions.pml"), "w") as f:
        f.write(huella.pml(pdb, datos["interacciones"], donde, plan["A"], titulo, huella.UMBRAL))
    with open(os.path.join(scratch, f"{base}_interactions.csv"), "w") as f:
        f.write(huella.csv(datos["interacciones"]))
    tam = I.guardar(os.path.join(scratch, f"{base}_events.npz"), S)
    datos["ficheros"] = {"sucesos": f"{base}_events.npz", "pml": f"{base}_interactions.pml",
                         "csv": f"{base}_interactions.csv"}
    if modelos:
        datos["ficheros"]["snapshots"] = f"{base}_snapshots.pdb"
    if figura_huella(datos, os.path.join(plots, f"interactions_{base}_fingerprint"), datos["etiqueta"]):
        datos["ficheros"]["figura"] = f"interactions_{base}_fingerprint.png"
    # el diagrama 2D: el dibujo del ligando (PDBe o, sin él, la proyección de la partida o del frame representativo)
    datos["dibujo2d"] = dibujo_ligando(plan, ref_xyz if ref_xyz is not None else X_rep)
    if figura_2d(datos, os.path.join(plots, f"interactions_{base}_2d"), datos["etiqueta"]):
        datos["ficheros"]["figura_2d"] = f"interactions_{base}_2d.png"
    resumen["ligandos"].append(datos)

    # lo que se cuenta y se lista, lo mismo que en la tarjeta del report: los puentes por dos aguas, aparte
    filas = huella.principales(datos["interacciones"])
    arriba = huella.arriba(datos["interacciones"])
    aparte = len(datos["interacciones"]) - len(filas)
    print(f"\n  {ficha} ({datos['etiqueta']}): {len(filas)} interactions, {len(arriba)} of them in "
          f"{huella.UMBRAL:g} % of the frames or more"
          + (f" (and {aparte} bridge{'s' if aparte != 1 else ''} through two waters, in the CSV)" if aparte else "")
          + f". {len(S)} events kept ({tam / 1024:.0f} KB)")
    for x in arriba[:MAX_FILAS]:
        error = f" +/- {x['error']:.0f}" if x["error"] is not None else ""
        en_partida = {"yes": ", in the start", "possible": ", possible in the start"}.get(x["partida"], "")
        print(f"    {huella.NOMBRE_TIPO[x['tipo']]:<28} {x['residuo']:<12} {'/'.join(x['atomos_res']):<14} "
              f"{x['ocupacion']:5.1f}{error} %{en_partida}")
    for x in datos["repulsiones"]:
        print(f"  - Warning: {ficha} has a group of charge {x['carga']} ({'/'.join(x['atomos_lig'])}) within "
              f"{CRITERIOS['SALT_D_MAX']:g} A of {x['residuo']} ({'/'.join(x['atomos_res'])}), of the same charge, in "
              f"{x['ocupacion']:.0f} % of the frames: a repulsion")

############### LO DE ANTES (--ligand), RESUMEN Y METADATOS ################


def mismo_analisis(meta_antes, antes):
    """¿Las interacciones de antes (su summary.json y sus metadatos) son del mismo tramo de la misma dinámica, del
    método de ahora y con los mismos criterios? Si no, '' es por qué no"""
    if (meta_antes.get("inicio"), meta_antes.get("fin"), meta_antes.get("stride"),
            meta_antes.get("frames_trayectoria")) != (inicio, fin, stride, total):
        return "were made on another range or another length of the run"
    # (uno de un método de antes no tiene lo que añade el de ahora: los puentes de H estrictos por residuo)
    if (meta_antes.get("metodo") or 1) < METODOS.get(JOB, 1):
        return "were made with an earlier method of this analysis"
    if umbrales.distintos(antes.get("criterios"), CRITERIOS):
        return "were made with other thresholds"
    return ""


hechos = {x["ficha"] for x in resumen["ligandos"]}
faltan = []
descartados = []   # los ficheros de los ligandos de antes que no se quedan: se borran al final
if args.ligando:   # las de los demás ligandos que ya había, si son del mismo análisis
    try:
        with open(os.path.join(RESULTADOS, "summary.json")) as f:
            antes = json.load(f)
    except (OSError, ValueError):
        antes = {}
    meta_antes = leer_meta(RESULTADOS) or {}
    otros = [x for x in antes.get("ligandos") or [] if x.get("ficha") not in hechos
             and x.get("ficha") in set(fichas.values())]
    motivo = mismo_analisis(meta_antes, antes) if otros else ""
    ya_faltaban = (meta_antes.get("opciones") or {}).get("sin_rehacer") or []
    if otros and not motivo:
        resumen["ligandos"] = sorted(resumen["ligandos"] + otros, key=lambda x: x.get("residuo") or 0)
        print(f"\n- Kept the interactions of {', '.join(x['ficha'] for x in otros)} (same range of the same run, "
              "same thresholds)")
    elif otros:
        print(f"\n- The interactions of {', '.join(x['ficha'] for x in otros)} {motivo}: they are dropped (makep "
              "submit-interactions without --ligand redoes all of them)")
        for x in otros:   # sus ficheros y su figura, que ya no son de este análisis
            huella.quitar_ficheros(nombre_fichero(x["ficha"]), RESULTADOS, PLOTS, descartados)
    faltan = sorted(({x["ficha"] for x in otros if motivo} | set(ya_faltaban)) - hechos)

with open(os.path.join(scratch, "summary.json"), "w") as f:
    json.dump(resumen, f, separators=(",", ":"))

descripcion = f"{len(trozos)} chunks ({trozos[0]} ... {trozos[-1]})" if len(trozos) > 1 else trozos[0]
guardar_meta(scratch, JOB, descripcion, inicio, fin, stride, ns_frame,
             {"tramo": args.tramo, "ligandos": [x["ficha"] for x in resumen["ligandos"]], "criterios": CRITERIOS,
              "referencia": os.path.basename(referencia) if referencia else None, "sin_rehacer": faltan},
             frames_trayectoria=total)

############### LO QUE SOBRA DE UN ANÁLISIS DE ANTES ################
# Los resultados se copian a la carpeta sin borrar. Con todo ya escrito, lo que el guion borrará tras copiarlos: lo de
# un residuo de la cadena como ligando, lo de los ligandos descartados y, de los rehechos, el PDB de los snapshots si
# ahora todos los escalones dan el mismo frame y la figura del 2D si ninguna interacción llega al umbral
ap.quitar_restos_ligando(RESULTADOS + "/{f}_*", PLOTS + "/interactions_{f}_*")
for x in resumen["ligandos"]:
    if x["ficha"] in hechos:
        descartados += huella.sobran(nombre_fichero(x["ficha"]), RESULTADOS, PLOTS, x["ficheros"])
ap.borra_al_final(descartados)

print(f"\n- Results in {RESULTADOS}/ and plots in {PLOTS}/")
print("")
print("THE ANALYSIS HAS FINISHED")
ap.log_elapsed()
