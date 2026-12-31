# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
El mapa conformacional común de varias réplicas y estados (makep landscape): un PCA y unos clusters para todas las
dinámicas juntas, para poder compararlas. La regla y sus números: paisaje.py (numpy y scipy) y paisaje_comun.py (lo
que también usa el portal).

Lo envía el portal (core_37/landscape.py) desde la carpeta donde quedan los resultados, con la lista de carpetas en
landscape_input.json. No es un job de JOBS_CONFIG: no corre en una réplica, sino sobre varias.

1. De cada carpeta, los CA de los residuos comunes a todas (por su clave del PDB o de UniProt) en su parte
   equilibrada, leídos de su *mdfull.nc (numpy sobre el NetCDF, sin cpptraj), con uno de cada N frames.
2. Todos los frames sobre una misma referencia (la estructura media), sin las colas flexibles.
3. El PCA con un peso por frame para que cada réplica pese lo mismo, y cada réplica proyectada en esos ejes.
4. Unos clusters comunes (k-means sobre las primeras PC), con su representante.
5. La población de cada cluster en cada réplica y en cada estado, si dos estados lo pueblan distinto o la diferencia
   cabe en lo que varían las réplicas, si las réplicas de un estado exploran lo mismo y cuánto cambia todo con otra
   semilla, otras PC u otro número de clusters.

Resultados en landscape_results/ (landscape_<nombre>_results con --name): summary.json, populations.csv,
projections.csv, cluster_N.pdb, average_ca.pdb y landscape.pml. Figuras en plots_landscape/.
"""

import argparse
import json
import math
import os
import sys
import time

import estilo
import numpy as np

import superponer
import paisaje
import paisaje_comun as pc
import ca_pdb
from analisis import AnalisisAP
from utils import (netcdf_variables, guardar_meta, AYUDA_TRAMO, texto_ns, ns_por_frame_carpeta,
                   carpetas_distintas, leer_atomos)

parser = argparse.ArgumentParser(description="Common conformational landscape of several replicas and states")
parser.add_argument("--input", required=True, help="The JSON with the folders, written by makep landscape")
parser.add_argument("--name", default=None, help="Name of this landscape (its results folder)")
parser.add_argument("--range", "--tramo", dest="tramo", default=None,
                    help=AYUDA_TRAMO + " (default: the equilibrated part of each replica, from makep submit-rmsd)")
parser.add_argument("--frames", type=int, default=paisaje.FRAMES_REPLICA,
                    help=f"Frames of each replica at most (default: {paisaje.FRAMES_REPLICA}. 0: all)")
parser.add_argument("--tails", choices=("auto", "keep"), default="auto",
                    help="auto: leave out the flexible ends of each chain (default). keep: all the common residues")
parser.add_argument("--pcs", type=int, default=None,
                    help="Principal components for the clustering (default: those with "
                         f"{100 * paisaje.VARIANZA_PC:.0f} %% of the variance or more each, {paisaje.PC_MINIMO} to "
                         f"{paisaje.PC_MAXIMO})")
parser.add_argument("--clusters", type=int, default=None,
                    help=f"Number of clusters (default: the one with the best silhouette, {paisaje.K_MINIMO} to "
                         f"{paisaje.K_MAXIMO})")
parser.add_argument("--seed", type=int, default=paisaje.SEMILLA, help="Seed of the k-means")
parser.add_argument("--delta", type=float, default=paisaje.DELTA_POBLACION,
                    help="Smallest difference of population between two states that counts as a change "
                         f"(default: {paisaje.DELTA_POBLACION:g})")
args = parser.parse_args()

ap = AnalisisAP()

print(" ---------------------------------------")
print("|  COMMON CONFORMATIONAL LANDSCAPE      |")
print(" ---------------------------------------")
print("")

RESULTADOS = pc.carpeta_resultados(args.name)
PLOTS = pc.carpeta_plots(args.name)
tiempos = {}


def error(texto):
    print(f"- ERROR: {texto}")
    sys.exit(1)


def cuantos(n, palabra, plural=None):
    return f"{n} {palabra if n == 1 else (plural or palabra + 's')}"


############### LAS CARPETAS ################

try:
    with open(args.input) as f:
        entrada = json.load(f)
except (OSError, ValueError) as e:
    error(f"--input: {e}")
replicas = entrada.get("carpetas") or []
_, repetidas = carpetas_distintas([r["carpeta"] for r in replicas])
if repetidas:  # makep landscape ya las quita: un JSON escrito a mano. Contarlas dos veces da una convergencia falsa
    error(f"the same replica twice in {args.input} ("
          + ", ".join(f"{a} and {b}" for a, b in repetidas) + "): it would count as two replicas that agree")
if len(replicas) < 2:
    error("at least 2 folders are needed")
if args.pcs is not None and args.pcs < 1:
    error("--pcs must be at least 1")
if args.clusters is not None and args.clusters < 2:
    error("--clusters must be at least 2")
datos = []
for r in replicas:
    try:
        datos.append(pc.datos_carpeta(r["carpeta"], ap.proteina))
    except (ValueError, OSError, IndexError) as e:
        error(f"{r['nombre']}: {e}")
nombres = [r["nombre"] for r in replicas]
grupo_de = [r.get("grupo") for r in replicas]
con_grupos = all(grupo_de) and len(set(grupo_de)) > 1
nombres_grupos = list(dict.fromkeys(grupo_de)) if con_grupos else ["replicas"]
if not con_grupos:
    grupo_de = ["replicas"] * len(replicas)
indices_grupo = [[i for i, g in enumerate(grupo_de) if g == nombre] for nombre in nombres_grupos]
ref_grupo = entrada.get("ref") if con_grupos and entrada.get("ref") in nombres_grupos else nombres_grupos[0]

C = pc.comunes(datos)
n_comunes = len(C["claves"])
MODO = {"pdb": "their chain and number in the PDB (numbering.txt of the build)",
        "uniprot": "their UniProt number (the projects do not share the numbering of the PDB)",
        "top": "their number in the topology (a folder has no numbering.txt of makep system build)"}
print(f"- {cuantos(len(replicas), 'folder')}"
      + (f" in {len(nombres_grupos)} states or projects ({', '.join(nombres_grupos)}). Reference: {ref_grupo}"
         if con_grupos else " (replicas of one system)"))
print(f"- Common residues: {n_comunes} CA, matched by {MODO[C['modo']]}")
for nombre, d, fuera in zip(nombres, datos, C["fuera"]):
    if fuera:
        print(f"  {nombre}: {fuera} of its {len(d['ca'])} CA are not in all the folders and are left out")
if C["mutados"]:
    print(f"  {cuantos(len(C['mutados']), 'common residue')} with another amino acid in some folder (a mutation: its "
          "CA counts): " + ", ".join(f"{k} ({'/'.join(v)})" for k, v in C["mutados"][:10])
          + ("..." if len(C["mutados"]) > 10 else ""))
if n_comunes < paisaje.MIN_CA:
    error(f"only {n_comunes} common CA, at least {paisaje.MIN_CA} are needed. Are they the same protein, numbered "
          "the same way?")

############### LA PARTE DE CADA RÉPLICA Y SUS CA ################

t0 = time.time()


def ns_carpeta(carpeta):
    """El tiempo por frame de la dinámica de una carpeta (utils.ns_por_frame, la regla de status y de los jobs)"""
    return ns_por_frame_carpeta(carpeta)[0]


partes = []
for nombre, d in zip(nombres, datos):
    ns = ns_carpeta(d["carpeta"])
    try:
        tramo = pc.tramo_replica(d["carpeta"], d["frames"], ns, args.tramo)
    except ValueError as e:
        error(f"{nombre}: {e}")
    paso = pc.paso_frames(tramo["inicio"], tramo["fin"], args.frames)
    frames = list(range(tramo["inicio"], tramo["fin"] + 1, paso))
    partes.append(dict(tramo, stride=paso, frames=frames, ns=ns))
    print(f"- {nombre}: {os.path.basename(d['trayectoria'])}, {d['frames']} frames. {tramo['texto'][:1].upper()}"
          f"{tramo['texto'][1:]}: frames {tramo['inicio']}-{tramo['fin']}"
          + (f", one out of {paso}" if paso > 1 else "") + f" ({len(frames)} frames)")
    if tramo["origen"] == "half":
        print("  Warning: this replica keeps changing, so its populations are those of a run that has not settled")
    if len(frames) < paisaje.MIN_FRAMES:
        print(f"  Warning: only {len(frames)} frames. Its populations are those of very few structures")
n_frames = [len(p["frames"]) for p in partes]
limites = [(sum(n_frames[:i]), sum(n_frames[:i + 1])) for i in range(len(partes))]
F = sum(n_frames)
X = np.empty((F, n_comunes, 3), dtype=np.float32)
for (a, _), d, p, indices in zip(limites, datos, partes, C["indices"]):
    xyz = netcdf_variables(d["trayectoria"])["coordinates"]
    atomos = np.array([d["ca"][i]["atomo"] for i in indices])
    if xyz.shape[1] <= atomos.max():
        error(f"{d['trayectoria']} has {xyz.shape[1]} atoms, fewer than its topology {os.path.basename(d['top'])}")
    # de cada frame, solo el tramo de los Cα (utils.leer_atomos): antes frames enteros, también los lípidos y el agua
    for j, g in enumerate(p["frames"]):
        X[a + j] = leer_atomos(xyz, g - 1, atomos)
    del xyz
if not np.isfinite(X).all():
    error("a trajectory has coordinates that are not numbers")
w = paisaje.pesos_replicas(n_frames)
tiempos["lectura"] = round(time.time() - t0, 1)

############### EL AJUSTE A UNA MISMA REFERENCIA Y LAS COLAS ################

t0 = time.time()
ref, rmsd, vueltas = paisaje.ajuste_comun(X, w)
quitados = []
if args.tails == "auto":
    fluctuacion = paisaje.rmsf(X, w, ref)
    quitados = paisaje.colas(fluctuacion, pc.cadenas_comunes(C["modo"], C["claves"]))
    if quitados and n_comunes - len(quitados) >= paisaje.MIN_CA:
        print(f"- Flexible ends left out ({cuantos(len(quitados), 'residue')} with an RMSF above "
              f"{max(paisaje.COLA_FACTOR * float(np.median(fluctuacion)), paisaje.COLA_MINIMO):.1f} A, "
              f"{paisaje.COLA_FACTOR:g} times the median): "
              + ", ".join(pc.texto_clave(C["modo"], C["claves"][i]) for i in quitados[:12])
              + ("..." if len(quitados) > 12 else "") + ". --tails keep to keep them")
        sin_colas = set(quitados)
        quedan = np.array([i for i in range(n_comunes) if i not in sin_colas])
        X = np.ascontiguousarray(X[:, quedan, :])
        ref, rmsd, vueltas = paisaje.ajuste_comun(X, w)
    else:
        quitados = []
        quedan = np.arange(n_comunes)
else:
    quedan = np.arange(n_comunes)
N = X.shape[1]
print(f"- Fit: the {F} frames on their average structure ({N} CA, {vueltas} rounds). Mean RMSD to it: "
      f"{float((rmsd * w).sum()):.2f} A")
tiempos["ajuste"] = round(time.time() - t0, 1)

############### EL PCA ################

t0 = time.time()
A = paisaje.pca(X, w)
P = A["proyeccion"]
varianza = (A["valores"] / A["total"]) if A["total"] > 0 else np.zeros(len(A["valores"]))
if args.pcs is not None and args.pcs > P.shape[1]:
    error(f"--pcs {args.pcs}: only {P.shape[1]} components are computed")
n_pc = args.pcs or paisaje.numero_pc(A["valores"], A["total"])
print(f"- PCA (each replica with the same weight): PC1 {100 * varianza[0]:.1f} %, PC2 "
      f"{100 * varianza[1]:.1f} % of the variance. Clustering on {cuantos(n_pc, 'component')} "
      f"({100 * varianza[:n_pc].sum():.1f} %"
      + (", --pcs)" if args.pcs else f", the ones with {100 * paisaje.VARIANZA_PC:.0f} % or more each, "
                                     f"{paisaje.PC_MINIMO} to {paisaje.PC_MAXIMO})"))
tiempos["pca"] = round(time.time() - t0, 1)

############### LOS CLUSTERS ################

t0 = time.time()
Pk = P[:, :n_pc]
if F < paisaje.K_MINIMO + 1:  # elegir_k prueba de K_MINIMO clusters a F - 1: con menos, un traceback (max() vacío)
    error(f"only {F} frames in all the replicas: at least {paisaje.K_MINIMO + 1} are needed to look for clusters. "
          "Give a longer --range or a smaller --stride")
k_auto, siluetas, repartos = paisaje.elegir_k(Pk, w, semilla=args.seed)
if args.clusters:
    if args.clusters >= F:
        error(f"--clusters {args.clusters}: there are only {F} frames")
    k = args.clusters
    if k in repartos:
        centros, etiquetas = repartos[k]
    else:
        centros, etiquetas, _ = paisaje.kmeans(Pk, w, k, args.seed)
        centros, etiquetas = paisaje.ordenar_clusters(centros, etiquetas, w)
        siluetas[k] = paisaje.silueta(Pk, etiquetas, w)
else:
    k = k_auto
    centros, etiquetas = repartos[k]
silueta_k = siluetas[k]
debil = bool(silueta_k < paisaje.SILUETA_DEBIL)
print(f"- Clusters (k-means, seed {args.seed}): {k}"
      + (" (--clusters)" if args.clusters else " (the best silhouette)") + ". Silhouette: "
      + ", ".join(f"{n}: {s:.2f}" for n, s in sorted(siluetas.items())))
if debil:
    print(f"  Warning: a silhouette of {silueta_k:.2f} (below {paisaje.SILUETA_DEBIL:g}) is what a single continuous "
          "cloud cut by k-means gives: the clusters may not be separate states, and then the populations depend on "
          "where the borders fall")
tiempos["clusters"] = round(time.time() - t0, 1)

############### POBLACIONES, CAMBIOS Y CONVERGENCIA ################

t0 = time.time()
pobl = paisaje.poblaciones(etiquetas, limites, k)
por_grupo = {}
for nombre, indices in zip(nombres_grupos, indices_grupo):
    est = [paisaje.estadistica(pobl[indices, c]) for c in range(k)]
    por_grupo[nombre] = {"replicas": [nombres[i] for i in indices],
                         "media": [round(x[0], 4) for x in est],
                         "sd": [None if x[1] is None else round(x[1], 4) for x in est],
                         "ic95": [None if x[2] is None else round(x[2], 4) for x in est]}
print("- Populations (% of the frames of each replica):")
for i, nombre in enumerate(nombres):
    print(f"  {nombre:<24}" + "  ".join(f"C{c + 1} {100 * pobl[i, c]:5.1f}" for c in range(k)))
for nombre in nombres_grupos:
    g = por_grupo[nombre]
    print(f"  {'mean ' + nombre:<24}" + "  ".join(
        f"C{c + 1} {100 * g['media'][c]:5.1f}" + (f" +- {100 * g['ic95'][c]:.1f}" if g["ic95"][c] is not None else "")
        + pc.marca_rango(g["media"][c], g["ic95"][c]) for c in range(k)))
if any(pc.marca_rango(m, ic) for g in por_grupo.values() for m, ic in zip(g["media"], g["ic95"])):
    print(f"  {pc.NOTA_RANGO}")
cambios = []
if con_grupos:
    for nombre, indices in zip(nombres_grupos, indices_grupo):
        if nombre == ref_grupo:
            continue
        for c in range(k):
            d, ic, veredicto = paisaje.cambio(pobl[indices_grupo[nombres_grupos.index(ref_grupo)], c],
                                              pobl[indices, c], args.delta)
            cambios.append({"grupo": nombre, "ref": ref_grupo, "cluster": c + 1, "delta": round(d, 4),
                            "ic95": None if ic is None else round(ic, 4), "veredicto": veredicto})
    for x in cambios:
        if x["veredicto"] == "above the noise":
            print(f"- {x['grupo']} against {x['ref']}: cluster {x['cluster']} {100 * x['delta']:+.1f} points "
                  f"(+- {100 * x['ic95']:.1f}{pc.marca_rango(x['delta'], x['ic95'], -1.0, ', {}')}), above the noise "
                  "of the replicas")
    if not any(x["veredicto"] == "above the noise" for x in cambios):
        sin = all(x["veredicto"] == "no estimate" for x in cambios)
        print("- No difference of population between the states "
              + ("can be told from the noise: with one replica in a state there is no estimate of it" if sin
                 else "is above the noise of the replicas"))

bordes = paisaje.bordes_plano(P)
densidades = [paisaje.densidad(P[a:b, :2], bordes) for a, b in limites]
convergencia = {}
for nombre, indices in zip(nombres_grupos, indices_grupo):
    cv = paisaje.convergencia(pobl[indices], [densidades[i] for i in indices], [nombres[i] for i in indices])
    convergencia[nombre] = cv
    de = f" of {nombre}" if con_grupos else ""
    if cv["converge"] is None:
        print(f"- Convergence{de}: one replica, nothing to compare it with")
        continue
    print(f"- Convergence{de}: the populations of the replicas overlap {cv['solape_poblaciones']['minimo']:.2f}"
          f" at least (density in the PC1-PC2 plane: {cv['solape_densidad']['minimo']:.2f}). "
          + ("They sample the same" if cv["converge"] else "They do NOT sample the same"))
    for x in cv["solo_en"]:
        print(f"  Cluster {x['cluster']} is visited only by {x['replica']} ({100 * x['poblacion']:.0f} % of its "
              "frames)")
    for x in cv["falta_en"]:
        print(f"  Cluster {x['cluster']} is not visited by {x['replica']} ({100 * x['otras']:.0f} % in the others)")
tiempos["poblaciones"] = round(time.time() - t0, 1)

############### LA ROBUSTEZ ################

t0 = time.time()
R = paisaje.robustez(P, w, limites, indices_grupo, n_pc, k, etiquetas, A["valores"], A["total"], args.seed, siluetas)
print("- Robustness (adjusted Rand index with the clusters above, 1 = the same): other seeds "
      + f"{min(x['ari'] for x in R['semillas']):.2f} or more"
      + "".join(f", {x['n_pc']} PC {x['ari']:.2f}" for x in R["pcs"])
      + "".join(f", {x['k']} clusters {x['ari']:.2f}" for x in R["k"]))
if R["fragil"]:
    print("  Warning: the clusters are fragile: " + ". ".join(R["motivos"]))
tiempos["robustez"] = round(time.time() - t0, 1)

############### LOS REPRESENTANTES ################

t0 = time.time()
scratch = os.path.join(ap.scratch_dir, RESULTADOS)
plots = os.path.join(ap.scratch_dir, PLOTS)
for carpeta in (scratch, plots):
    os.makedirs(carpeta, exist_ok=True)


def replica_de_frame(indice):
    """(réplica, frame de su trayectoria desde 1) de un frame del conjunto"""
    for i, (a, b) in enumerate(limites):
        if a <= indice < b:
            return i, partes[i]["frames"][indice - a]
    raise IndexError(indice)


reps = []
for c, indice in enumerate(paisaje.representantes(Pk, etiquetas, centros)):
    if indice is None:
        continue
    i, frame = replica_de_frame(indice)
    d = datos[i]
    T = ca_pdb.nodos_top(d["top"], ap.proteina)
    en_pdb, _, _ = ca_pdb.claves_nodos(T, T["nodos"], d["carpeta"])
    todo = np.asarray(netcdf_variables(d["trayectoria"])["coordinates"][frame - 1], dtype=float)
    suyos = np.array([d["ca"][C["indices"][i][j]]["atomo"] for j in quedan])
    _, desvio, (centro_a, giro, centro_b) = superponer.encajar(todo[suyos], ref)
    todo = (todo - centro_a) @ giro + centro_b
    atomos_pdb = [(nombre.strip(), T["residuos"][r - 1]) + en_pdb[r] + (todo[T["primeros"][r - 1] + j],)
                  for r in T["proteina"] for j, nombre in enumerate(T["atomos"][r - 1])]
    fichero = f"cluster_{c + 1}.pdb"
    ns = partes[i]["ns"]
    with open(os.path.join(scratch, fichero), "w") as f:
        f.write(f"REMARK   makep landscape: representative of cluster {c + 1} of {k} (the frame closest to its "
                f"centre)\nREMARK   {nombres[i]}, frame {frame}"
                + (f" ({texto_ns(round(frame * ns, 3))} ns)" if ns else "")
                + f", superposed on the average structure by {N} CA (RMSD {desvio:.2f} A)\n"
                + "\n".join(superponer.lineas_pdb(atomos_pdb)) + "\nEND\n")
    reps.append({"cluster": c + 1, "replica": nombres[i], "grupo": grupo_de[i] if con_grupos else None,
                 "frame": frame, "ns": round(frame * ns, 4) if ns else None, "pdb": fichero,
                 "rmsd_media": round(desvio, 3),
                 "distancia_centro": round(float(np.sqrt(((Pk[indice] - centros[c]) ** 2).sum())), 3)})
    print(f"- Cluster {c + 1}: representative {nombres[i]} frame {frame}"
          + (f" ({texto_ns(round(frame * ns, 4))} ns)" if ns else "") + f" -> {fichero}")
# la media: los CA con los residuos de la primera carpeta
d0 = datos[0]
T0 = ca_pdb.nodos_top(d0["top"], ap.proteina)
en_pdb0, _, _ = ca_pdb.claves_nodos(T0, T0["nodos"], d0["carpeta"])
with open(os.path.join(scratch, "average_ca.pdb"), "w") as f:
    f.write("REMARK   makep landscape: average structure of the CA of the common residues (the reference of the "
            "fit)\n" + "\n".join(superponer.lineas_pdb(
                [("CA", d0["ca"][C["indices"][0][j]]["nombre"]) + en_pdb0[d0["ca"][C["indices"][0][j]]["res"]]
                 + (ref[n],) for n, j in enumerate(quedan)])) + "\nEND\n")
COLORES_PML = [c.lstrip("#") for c in estilo.COLORES] + ["F0E442", "000000"]
with open(os.path.join(scratch, "landscape.pml"), "w") as f:
    f.write("# makep landscape: the representative of each cluster, already superposed. In PyMOL: @landscape.pml\n")
    for x in reps:
        c = x["cluster"]
        f.write(f"load {x['pdb']}, cluster_{c}\n"
                f"set_color makep_c{c}, [0x{COLORES_PML[(c - 1) % len(COLORES_PML)][0:2]}, "
                f"0x{COLORES_PML[(c - 1) % len(COLORES_PML)][2:4]}, "
                f"0x{COLORES_PML[(c - 1) % len(COLORES_PML)][4:6]}]\n"
                f"color makep_c{c}, cluster_{c}\n")
    f.write("hide everything\nshow cartoon\nbg_color white\norient\n")
tiempos["representantes"] = round(time.time() - t0, 1)

############### LOS FICHEROS ################

lista_replicas = []
for i, (nombre, d, p) in enumerate(zip(nombres, datos, partes)):
    lista_replicas.append({
        "nombre": nombre, "grupo": grupo_de[i] if con_grupos else None, "carpeta": d["carpeta"],
        "trayectoria": os.path.basename(d["trayectoria"]), "frames_trayectoria": d["frames"],
        "fecha_completa": d["fecha_completa"], "top": os.path.basename(d["top"]),
        "inicio": p["inicio"], "fin": p["fin"], "stride": p["stride"], "frames": len(p["frames"]),
        "ns_por_frame": p["ns"], "tramo": p["origen"], "tramo_texto": p["texto"], "tramo_serie": p.get("serie"),
        "poblacion": [round(float(v), 4) for v in pobl[i]],
        "rmsd_media": round(float(rmsd[limites[i][0]:limites[i][1]].mean()), 3)})
resumen = {
    "version": 1, "nombre": args.name, "replicas": lista_replicas,
    "grupos": nombres_grupos if con_grupos else [], "ref": ref_grupo if con_grupos else None,
    "atomos": {"n": int(N), "comunes": n_comunes, "modo": C["modo"],
               "colas": [pc.texto_clave(C["modo"], C["claves"][i]) for i in quitados], "tails": args.tails,
               "mutados": [{"residuo": a, "nombres": b} for a, b in C["mutados"]],
               "residuos": [pc.texto_clave(C["modo"], C["claves"][i]) for i in quedan]},
    "frames": int(F), "frames_replica": args.frames, "tramo": args.tramo,
    "ajuste": {"vueltas": vueltas, "rmsd_medio": round(float((rmsd * w).sum()), 3)},
    "pca": {"varianza": [round(float(v), 5) for v in varianza], "n_pc": int(n_pc),
            "varianza_pc": round(float(varianza[:n_pc].sum()), 4), "pedidas": args.pcs,
            "criterio": paisaje.VARIANZA_PC},
    "clusters": {"k": int(k), "metodo": "kmeans", "semilla": args.seed, "pedidos": args.clusters,
                 "siluetas": {str(n): round(float(s), 4) for n, s in sorted(siluetas.items())},
                 "silueta": round(float(silueta_k), 4), "debil": debil,
                 "centros": [[round(float(v), 4) for v in fila] for fila in centros],
                 "representantes": reps},
    "poblaciones": por_grupo, "delta": args.delta, "cambios": cambios, "convergencia": convergencia,
    "robustez": R, "plano": {"bordes": [[round(v, 3) for v in par] for par in bordes]},
    "umbrales": {"visita": paisaje.POBLACION_VISITA, "ausente": paisaje.POBLACION_AUSENTE,
                 "solape": paisaje.SOLAPE_CONVERGE, "solape_densidad": paisaje.SOLAPE_DENSIDAD,
                 "silueta_debil": paisaje.SILUETA_DEBIL,
                 "ari_fragil": paisaje.ARI_FRAGIL, "delta_fragil": paisaje.DELTA_FRAGIL},
    "tiempos": tiempos}
with open(os.path.join(scratch, "populations.csv"), "w") as f:
    f.write("replica,state,cluster,population,frames\n")
    for i, nombre in enumerate(nombres):
        for c in range(k):
            f.write(f"{nombre},{grupo_de[i] if con_grupos else ''},{c + 1},{pobl[i, c]:.4f},"
                    f"{int(round(pobl[i, c] * n_frames[i]))}\n")
    f.write("\nstate,replicas,cluster,mean,sd,ci95\n")
    for nombre in nombres_grupos:
        g = por_grupo[nombre]
        for c in range(k):
            f.write(f"{nombre},{len(g['replicas'])},{c + 1},{g['media'][c]:.4f},"
                    + ("" if g["sd"][c] is None else f"{g['sd'][c]:.4f}") + ","
                    + ("" if g["ic95"][c] is None else f"{g['ic95'][c]:.4f}") + "\n")
n_col = max(2, n_pc)
with open(os.path.join(scratch, "projections.csv"), "w") as f:
    f.write("replica,state,frame,time_ns,cluster," + ",".join(f"PC{j + 1}" for j in range(n_col)) + "\n")
    for i, (a, b) in enumerate(limites):
        ns = partes[i]["ns"]
        for j in range(a, b):
            frame = partes[i]["frames"][j - a]
            f.write(f"{nombres[i]},{grupo_de[i] if con_grupos else ''},{frame},"
                    + (f"{frame * ns:.4f}" if ns else "") + f",{etiquetas[j] + 1},"
                    + ",".join(f"{v:.3f}" for v in P[j, :n_col]) + "\n")

############### PLOTS ################

t0 = time.time()
estilo.aplicar()
G = len(nombres_grupos)
# la densidad de cada estado en el plano PC1-PC2, con los mismos ejes y la misma escala
columnas = min(G, 3)
filas_fig = int(math.ceil(G / float(columnas)))
ancho = estilo.UNA_COLUMNA if columnas == 1 else estilo.DOS_COLUMNAS
fig, ejes = estilo.figura(ancho, 2.5 * filas_fig + 0.3, nrows=filas_fig, ncols=columnas, sharex=True, sharey=True,
                          squeeze=False)
dens_grupo = [sum(densidades[i] for i in indices) / len(indices) for indices in indices_grupo]
tope = max(float(d.max()) for d in dens_grupo) or 1.0
for n, (nombre, d) in enumerate(zip(nombres_grupos, dens_grupo)):
    ax = ejes[n // columnas][n % columnas]
    im = ax.imshow(np.ma.masked_less(d.T, tope * 0.005), origin="lower", aspect="auto", cmap="Blues", vmin=0,
                   vmax=tope, extent=(bordes[0][0], bordes[0][1], bordes[1][0], bordes[1][1]),
                   interpolation="bilinear")
    for c in range(k):
        ax.text(centros[c][0], centros[c][1] if n_pc > 1 else 0.0, str(c + 1), ha="center", va="center", fontsize=7,
                color=estilo.NEGRO, bbox={"boxstyle": "circle,pad=0.15", "fc": "white", "ec": estilo.NEGRO,
                                          "lw": 0.5})
    estilo.rotulo(ax, nombre if con_grupos else "All the replicas")
    if n // columnas == filas_fig - 1:
        ax.set_xlabel(f"PC1 (Å, {100 * varianza[0]:.0f} %)")
    if n % columnas == 0:
        ax.set_ylabel(f"PC2 (Å, {100 * varianza[1]:.0f} %)")
for n in range(G, filas_fig * columnas):
    ejes[n // columnas][n % columnas].set_visible(False)
barra = fig.colorbar(im, ax=ejes.ravel().tolist(), fraction=0.046, pad=0.03)
barra.set_label("Density (replicas weighted equally)")
estilo.guardar(fig, os.path.join(plots, "density"))


def figura_poblaciones(k, nombres_grupos, indices_grupo, por_grupo, pobl, con_grupos):
    """Las poblaciones de los k clusters: un punto por réplica y la media de cada estado con su intervalo"""
    G = len(nombres_grupos)
    fig, ax = estilo.figura(estilo.ancho_barras(k * G, por_barra=0.35), estilo.ALTO)
    hueco = 0.8 / G
    for n, (nombre, indices) in enumerate(zip(nombres_grupos, indices_grupo)):
        x = np.arange(k) + (n - (G - 1) / 2.0) * hueco
        g = por_grupo[nombre]
        ax.bar(x, [100 * v for v in g["media"]], width=hueco * 0.9, color=estilo.color(n), alpha=0.55,
               label=nombre if con_grupos else None, linewidth=0)
        if any(v is not None for v in g["ic95"]):
            # el intervalo, dentro de 0-100 (con dos réplicas la t es de 12,7 y se sale)
            media = [100 * v for v in g["media"]]
            abajo = [100 * min(v or 0, m) for v, m in zip(g["ic95"], g["media"])]
            arriba = [100 * min(v or 0, 1 - m) for v, m in zip(g["ic95"], g["media"])]
            fuera = [pc.fuera_de_rango(m, v) for v, m in zip(g["ic95"], g["media"])]
            barra = {"fmt": "none", "ecolor": estilo.NEGRO, "elinewidth": 0.8}
            dentro = [c for c in range(k) if not any(fuera[c])]
            if dentro:
                ax.errorbar(x[dentro], [media[c] for c in dentro],
                            yerr=[[abajo[c] for c in dentro], [arriba[c] for c in dentro]], capsize=2, **barra)
            # el extremo que se recorta no acaba ahí: una flecha que sale del panel (el otro, si cabe, con su tope)
            for c in range(k):
                y0, y1 = media[c] - abajo[c], media[c] + arriba[c]
                for sale, desde, limite in zip(fuera[c], (y1, y0), ("uplims", "lolims")):
                    if sale:
                        flecha = ax.errorbar(x[c], desde, yerr=y1 - y0, capsize=0 if all(fuera[c]) else 2,
                                             **{limite: True}, **barra)[1][0]
                        flecha.set(clip_on=False, markersize=5, markerfacecolor=estilo.NEGRO)
        for i in indices:
            ax.scatter(x, 100 * pobl[i], s=9, color=estilo.color(n), edgecolors=estilo.NEGRO, linewidths=0.4, zorder=3)
    ax.set_xticks(np.arange(k))
    ax.set_xticklabels([str(c + 1) for c in range(k)])
    # en dos líneas, partido ahí: en una no cabe en una columna, y con todo el paréntesis en la segunda tampoco
    ax.set_xlabel("Cluster (dots: replicas.\nBars: mean and its 95 % interval)")
    ax.set_ylabel("Population (% of frames)")
    ax.set_ylim(0, 100)
    if con_grupos:
        estilo.leyenda_arriba(ax)
    return fig


estilo.guardar(figura_poblaciones(k, nombres_grupos, indices_grupo, por_grupo, pobl, con_grupos),
               os.path.join(plots, "populations"))

# PC1 y PC2 frente al tiempo de cada réplica
con_tiempo = all(p["ns"] for p in partes)
fig, ejes = estilo.figura(estilo.DOS_COLUMNAS, 1.9 * 2 + 0.3, nrows=2, sharex=True)
rayas = ["-", (0, (5, 2)), (0, (1, 1.5)), (0, (6, 2, 1, 2))]
for eje, ax in enumerate(ejes):
    cuenta = {}
    for i, (a, b) in enumerate(limites):
        n = nombres_grupos.index(grupo_de[i])
        orden = cuenta.get(n, 0)
        cuenta[n] = orden + 1
        x = np.array(partes[i]["frames"]) * (partes[i]["ns"] if con_tiempo else 1)
        y = estilo.media_movil(P[a:b, eje])
        ax.plot(x, y, color=estilo.color(n if con_grupos else i), linestyle=rayas[orden % len(rayas)] if con_grupos
                else "-", linewidth=0.8, label=nombres[i] if eje == 0 else None)
    ax.set_ylabel(f"PC{eje + 1} (Å)")
    ax.margins(x=0)
ejes[1].set_xlabel("Time (ns)" if con_tiempo else "Frame")
if len(nombres) <= 12:
    ejes[0].legend(loc="lower right", bbox_to_anchor=(1.0, 1.0), borderaxespad=0.2, ncol=min(len(nombres), 4))
estilo.rotulo(ejes[0], "Projection of each replica (moving average)")
estilo.guardar(fig, os.path.join(plots, "pc_time"))
tiempos["figuras"] = round(time.time() - t0, 1)

with open(os.path.join(scratch, pc.RESUMEN), "w") as f:
    json.dump(resumen, f, indent=1)
opciones = {"replicas": [{k2: x[k2] for k2 in ("nombre", "grupo", "carpeta", "trayectoria", "frames_trayectoria",
                                              "fecha_completa", "inicio", "fin", "stride", "tramo")}
                         for x in lista_replicas],
            "tramo": args.tramo, "frames_replica": args.frames, "tails": args.tails, "ca": int(N),
            "colas": len(quitados), "modo": C["modo"], "n_pc": int(n_pc), "pcs": args.pcs, "k": int(k),
            "clusters": args.clusters, "semilla": args.seed, "delta": args.delta, "silueta": round(float(silueta_k), 4),
            "fragil": R["fragil"], "debil": debil}
guardar_meta(scratch, "landscape", datos[0]["trayectoria"], partes[0]["inicio"], partes[0]["fin"], partes[0]["stride"],
             partes[0]["ns"], opciones)

EN_INGLES = {"lectura": "reading the CA", "ajuste": "fit", "pca": "PCA", "clusters": "clusters",
             "poblaciones": "populations", "robustez": "robustness", "representantes": "representatives",
             "figuras": "plots"}
print("- Times (s): " + ", ".join(f"{EN_INGLES[n]} {v:g}" for n, v in tiempos.items()))
print(f"- Results in {RESULTADOS}/ and plots in {PLOTS}/")
print("")
print("THE ANALYSIS HAS FINISHED")
ap.log_elapsed()
