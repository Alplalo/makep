# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Puentes salinos y puentes de H de la proteína a lo largo de la dinámica (makep submit-bridges): los que hay, sin
tener que decir cuáles, para ver cuáles se ganan y se pierden de un estado a otro (makep compare WT L99A D70N).

Sobre la *mdfull.nc (sin agua), una pasada de cpptraj:
- hbond de la proteína consigo misma (criterio de cpptraj: D-A <= 3,0 Å, D-H···A >= 135°), con la serie de cada
  par; se juntan por par de residuos (algún puente entre los dos en ese frame) y se dice si es de cadena principal
  con cadena principal (bb-bb, lo que hace la estructura secundaria), de cadena principal con lateral (bb-sc) o entre
  laterales (sc-sc).
- Los átomos cargados a un NetCDF del scratch, y con numpy los puentes salinos: un grupo ácido (los O de ASP y GLU,
  el extremo C y los O no puente del fosfato de un residuo fosforilado) y uno básico (el NZ de LYS, los N de la
  guanidina de ARG, los de HIP, el extremo N) a <= --cutoff Å (4 Å, la distancia de Barlow y Thornton entre un O y
  un N).

Resultados en bridges_results/: summary.json (cada par de residuos con su ocupación, en % de frames, y el número
del PDB), saltbridges.dat, hbonds.dat, metadatos. Plots en plots_bridges/.
"""

import argparse
import json
import os
import sys

import estilo
import numpy as np

from analisis import AnalisisAP, DEFAULT_STRIP_MASK, leer_uuseries, atomo_hbond
from utils import (stride_max_frames, distancias, run_cpptraj, netcdf_variables, indices_to_cpptraj_mask, guardar_meta,
                   AYUDA_TRAMO, etiqueta_pdb, numeracion_proyecto, residuos_top,
                   aceptor_hbond)
import interacciones  # noqa: E402  (los grupos cargados por los enlaces del top, Quimica, y ocupacion)
import topologia

parser = argparse.ArgumentParser(description="Salt bridges and H bonds of the protein along the dynamics")
parser.add_argument("--range", "--tramo", dest="tramo", default="all", help=AYUDA_TRAMO + " (default: all)")
parser.add_argument("--stride", type=int, default=None,
                    help="One frame out of N (default: the smallest that leaves --max-frames)")
parser.add_argument("--max-frames", type=int, default=5000, dest="max_frames",
                    help="Frames analysed at most when --stride is not given (0 = all, default: 5000)")
parser.add_argument("--cutoff", type=float, default=4.0,
                    help="Salt bridge: the charged groups of the acid and the base with two atoms at most this far "
                         "(Å, default: 4.0)")
parser.add_argument("--min-occupancy", type=float, default=10.0, dest="min_ocupacion",
                    help="Pairs with at least this occupancy (%%) in the summary and the report (default: 10)")
args = parser.parse_args()

ap = AnalisisAP()

print(" --------------------------------------")
print("|  SALT BRIDGES AND H BONDS (PROTEIN)  |")
print(" --------------------------------------")
print("")

RESULTADOS = "bridges_results"
PLOTS = "plots_bridges"
CADENA_PRINCIPAL = {"N", "CA", "C", "O", "OXT", "H", "HA", "H1", "H2", "H3"}

archivo_top = ap.busca_top_fulltraj(DEFAULT_STRIP_MASK)
archivo_full = ap.busca_fulltraj()
residuos = residuos_top(archivo_top)
proteina = ap.proteina(residuos, archivo_top)
if not proteina:
    print("- ERROR: no protein residues")
    sys.exit(1)
numeracion = numeracion_proyecto()
etiqueta = {r: etiqueta_pdb(residuos[r - 1], r, numeracion) for r in proteina}

# Los grupos cargados de la proteína, por los enlaces del top: interacciones.Quimica, el mismo criterio que
# interactions. Carboxilato (ASP, GLU, el extremo C), fosfato (SEP, TPO, PTR, una fosfohistidina: sus O no puente),
# sulfato, tiolato (CYM), fenolato (TYM), amonio (LYS, el extremo N, también el de una Pro tras un NME o al principio),
# guanidinio (ARG), imidazolio (HIP)... Un ácido protonado (ASH, GLH) o una LYN no llevan carga. Antes por el nombre
# del residuo y sus átomos: un CYM, un TYM o un aminoácido modificado con carga no salían
T = topologia.Top(archivo_top)
Q = interacciones.Quimica(T)
en_proteina = set(proteina)
grupos = []  # (residuo, "acido"/"base", [índices de átomo desde 0])
for (signo, ats, r0), clase in zip(Q.cargados, Q.clase_cargado):
    if r0 + 1 in en_proteina:
        grupos.append((r0 + 1, "acido" if signo < 0 else "base", sorted(ats)))
grupos_fosfato = [(r0 + 1, "acido", sorted(ats)) for (_, ats, r0), clase in zip(Q.cargados, Q.clase_cargado)
                  if clase == "fosfato" and r0 + 1 in en_proteina]
cargados = sorted({i for _, _, ats in grupos for i in ats})
posicion = {i: k for k, i in enumerate(cargados)}

n_total, inicio, fin, ns_frame = ap.tramo_completa(archivo_full, args.tramo)
stride = stride_max_frames(inicio, fin, args.stride, args.max_frames)  # --max-frames 0: todos
n_frames = len(range(inicio, fin + 1, stride))
print(f"- {archivo_full}: {n_total} frames. Range {args.tramo}: frames {inicio}-{fin}, one out of {stride} "
      f"({n_frames} frames)")
print(f"- {len(proteina)} protein residues, {sum(g[1] == 'acido' for g in grupos)} acidic and "
      f"{sum(g[1] == 'base' for g in grupos)} basic groups")
if grupos_fosfato:
    print("- Phosphate groups counted as acids (their oxygens bonded only to P): "
          + ", ".join(etiqueta[r] for r, _, _ in grupos_fosfato))

scratch = os.path.join(ap.scratch_dir, RESULTADOS)
plots = os.path.join(ap.scratch_dir, PLOTS)
os.makedirs(scratch, exist_ok=True)
os.makedirs(plots, exist_ok=True)

mascara_prot = ":" + indices_to_cpptraj_mask(proteina)
entrada = os.path.join(scratch, "bridges.in")
lineas = [f"parm {archivo_top}", f"trajin {archivo_full} {inicio} {fin} {stride}",
          f"hbond HB {mascara_prot} avgout {scratch}/hb_avg.dat series uuseries {scratch}/hb_serie.nc"]
if cargados:
    lineas += [f"strip !@{indices_to_cpptraj_mask([i + 1 for i in cargados])}",
               f"trajout {scratch}/cargados.nc netcdf"]
lineas += ["run", "quit"]
with open(entrada, "w") as f:
    f.write("\n".join(lineas) + "\n")
print("- cpptraj: hbond of the protein and the charged atoms...")
run_cpptraj(entrada, os.path.join(scratch, "bridges.out"))

############### PUENTES SALINOS ################

salinos = []
# sin ácidos o sin bases no hay puentes salinos (antes los índices vacíos, float, paraban el job)
hay_pares = any(t == "acido" for _, t, _ in grupos) and any(t == "base" for _, t, _ in grupos)
if cargados and not hay_pares and os.path.exists(os.path.join(scratch, "cargados.nc")):
    os.remove(os.path.join(scratch, "cargados.nc"))
if cargados and hay_pares and os.path.exists(os.path.join(scratch, "cargados.nc")):
    # frame a frame del memmap (antes la trayectoria entera en float64 y una matriz frames x ácidos x bases: 308 MB
    # con 5000 frames y 200 + 200 grupos, ahora 78 MB, con las mismas ocupaciones)
    xyz = netcdf_variables(os.path.join(scratch, "cargados.nc"))["coordinates"]
    acidos = [(r, [posicion[i] for i in ats]) for r, t, ats in grupos if t == "acido"]
    bases = [(r, [posicion[i] for i in ats]) for r, t, ats in grupos if t == "base"]
    ia = np.array([i for _, ats in acidos for i in ats])
    ga = np.array([k for k, (_, ats) in enumerate(acidos) for _ in ats])
    ib = np.array([i for _, ats in bases for i in ats])
    gb = np.array([k for k, (_, ats) in enumerate(bases) for _ in ats])
    res_a = np.array([r for r, _ in acidos])[ga]  # el residuo de cada átomo
    res_b = np.array([r for r, _ in bases])[gb]
    # Por par de residuos: un residuo con dos grupos (el extremo y su cadena lateral) hace un puente con el otro en un
    # frame si lo hace alguno de los dos (antes la ocupación mayor de los dos: con uno en unos frames y el otro en los
    # demás salía la mitad): cada par de residuos cuenta una vez por frame
    cuenta, marcos = {}, {}
    for ra, _ in acidos:
        for rb, _ in bases:
            if ra != rb:
                cuenta.setdefault((ra, rb), 0)
    n_frames_sal = xyz.shape[0]
    for f in range(n_frames_sal):
        x = np.asarray(xyz[f], dtype=float)
        a, b = np.nonzero(distancias(x[ia], x[ib]) <= args.cutoff)  # cdist
        for par in set(zip(res_a[a].tolist(), res_b[b].tolist())):
            if par in cuenta:
                cuenta[par] += 1
                marcos.setdefault(par, []).append(f)
    del xyz
    os.remove(os.path.join(scratch, "cargados.nc"))
    for (ra, rb), n in cuenta.items():
        ocup = 100.0 * (n / n_frames_sal) if n_frames_sal else 0.0  # en este orden, como la media de antes
        if ocup > 0:
            # el error por bloques de la ocupación (interacciones.ocupacion): con él, makep compare da un intervalo
            # también con una réplica por grupo (tarjeta_interacciones.diferencia)
            serie = np.zeros(n_frames_sal, dtype=bool)
            serie[marcos[(ra, rb)]] = True
            error = interacciones.ocupacion(serie)["error"]
            salinos.append({"acido": etiqueta[ra], "base": etiqueta[rb], "residuos": [ra, rb],
                            "ocupacion": round(float(ocup), 1), "error": None if error is None else round(error, 1)})
    salinos.sort(key=lambda s: -s["ocupacion"])

############### PUENTES DE H ################


# Aceptores: los O y F, y solo los N con su par libre (utils.aceptor_hbond: el N sin H de una His, una Lys neutra). El
# hbond de cpptraj toma todos los N (el de la cadena principal, el NZ de una Lys, los de una Arg): esos se quitan aquí.
# No con un acceptormask: con las dos máscaras solapadas cpptraj pierde los pares de un donador que no es aceptor con un
# átomo que es las dos cosas (un N-H de la cadena principal con el OH de una Tyr). T: el Top de arriba


def acepta(residuo, atomo):
    i = next((k for k in range(T.primeros[residuo - 1], T.primeros[residuo]) if T.nombres[k].strip() == atomo), None)
    return i is None or aceptor_hbond(T.z, T.vecinos, i)


por_par = {}
for nombre, serie in leer_uuseries(os.path.join(scratch, "hb_serie.nc"))[1].items():
    partes = nombre.split("-")
    if len(partes) < 3 or not atomo_hbond(partes[0]) or not atomo_hbond(partes[1]):
        continue
    (_, ra, aa), (_, rd, ad) = atomo_hbond(partes[0]), atomo_hbond(partes[1])
    if ra == rd or ra not in etiqueta or rd not in etiqueta or not acepta(ra, aa):
        continue
    clase = "-".join(sorted("bb" if a in CADENA_PRINCIPAL else "sc" for a in (aa, ad)))
    clave = tuple(sorted((ra, rd)))
    p = por_par.setdefault(clave, {"serie": np.zeros(len(serie), dtype=bool), "clases": set(), "atomos": set(),
                                   "lateral": np.zeros(len(serie), dtype=bool)})
    p["serie"] |= serie
    if clase != "bb-bb":  # los frames con una cadena lateral en el puente, aparte (lo que es de cadena lateral)
        p["lateral"] |= serie
    p["clases"].add(clase)
    p["atomos"].add(f"{etiqueta[rd]}@{ad}–H···{etiqueta[ra]}@{aa}")
# Por par de residuos, la ocupación de todos sus puentes (alguno en el frame) y la de los que tienen una cadena lateral
# (ocupacion_lateral, la de su clase bb-sc o sc-sc). Antes solo la primera, con la clase de la cadena lateral: un par
# con el puente de los esqueletos en 2 frames y el de una cadena lateral en 1 salía como de cadena lateral al 100 %
# (GLN17-THR21 de 4DST), y era el 33 %
hbonds = []
for (r1, r2), p in por_par.items():
    ocup = 100.0 * float(p["serie"].mean()) if len(p["serie"]) else 0.0
    lateral = 100.0 * float(p["lateral"].mean()) if len(p["lateral"]) else 0.0
    clase = "sc-sc" if "sc-sc" in p["clases"] else "bb-sc" if "bb-sc" in p["clases"] else "bb-bb"
    errores = [interacciones.ocupacion(p[k])["error"] if len(p[k]) else None for k in ("serie", "lateral")]
    hbonds.append({"residuos": [r1, r2], "par": [etiqueta[r1], etiqueta[r2]], "ocupacion": round(ocup, 1),
                   "ocupacion_lateral": round(lateral, 1), "clase": clase, "atomos": sorted(p["atomos"])[:6],
                   "error": None if errores[0] is None else round(errores[0], 1),
                   "error_lateral": None if errores[1] is None else round(errores[1], 1)})
hbonds.sort(key=lambda h: -h["ocupacion"])
for f in ("hb_avg.dat", "hb_serie.nc"):
    if os.path.exists(os.path.join(scratch, f)):
        os.remove(os.path.join(scratch, f))

############### FICHEROS ################

resumen = {"tramo": args.tramo, "inicio": inicio, "fin": fin, "stride": stride, "frames": n_frames,
           "cutoff": args.cutoff, "min_ocupacion": args.min_ocupacion, "errores": "bloques",
           "puentes_salinos": [s for s in salinos if s["ocupacion"] >= 1.0],
           "hbonds": [h for h in hbonds if h["ocupacion"] >= 1.0]}
with open(os.path.join(scratch, "summary.json"), "w") as f:
    json.dump(resumen, f, indent=1)
with open(os.path.join(scratch, "saltbridges.dat"), "w") as f:
    f.write(f"# Salt bridges (charged groups of the acid and the base <= {args.cutoff:g} A), occupancy = % of "
            "frames\n")
    f.write("# acid  base  occupancy(%)\n")
    for s in salinos:
        f.write(f"{s['acido'].replace(' ', '_'):<14} {s['base'].replace(' ', '_'):<14} {s['ocupacion']:7.1f}\n")
with open(os.path.join(scratch, "hbonds.dat"), "w") as f:
    f.write("# H bonds between residues of the protein (any atom pair of the two), occupancy = % of frames, "
            "side_chain = % of frames with a side chain atom in the bond\n")
    f.write("# residue1  residue2  class  occupancy(%)  side_chain(%)\n")
    for h in hbonds:
        f.write(f"{h['par'][0].replace(' ', '_'):<14} {h['par'][1].replace(' ', '_'):<14} {h['clase']:<6} "
                f"{h['ocupacion']:7.1f} {h['ocupacion_lateral']:7.1f}\n")
# "fosfatos" solo si los hay: un bridges de antes en un sistema fosforilado no la tiene, y status lo da por
# desactualizado (vigencia.fosfatos_sin_contar); en los demás sistemas no cambia nada
guardar_meta(scratch, "bridges", archivo_full, inicio, fin, stride, ns_frame,
             dict({"tramo": args.tramo, "cutoff": args.cutoff},
                  **({"fosfatos": [f"{residuos[r - 1]}{r}" for r, _, _ in grupos_fosfato]} if grupos_fosfato else {})))

n_sal = sum(s["ocupacion"] >= args.min_ocupacion for s in salinos)
n_sc = sum(h["ocupacion_lateral"] >= args.min_ocupacion for h in hbonds)
print(f"- {n_sal} salt bridges and {n_sc} H bonds with side chains above {args.min_ocupacion:g} % "
      f"({sum(h['ocupacion'] >= args.min_ocupacion for h in hbonds)} H bonds in all)")

############### PLOT ################

estilo.aplicar()
principales = [s for s in salinos if s["ocupacion"] >= args.min_ocupacion][:25]
if principales:
    fig, ax = estilo.figura(estilo.UNA_COLUMNA, max(1.4, 0.55 + 0.16 * len(principales)))
    y = np.arange(len(principales))[::-1]
    ax.barh(y, [s["ocupacion"] for s in principales], color=estilo.color(0), height=0.62)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{estilo.etiqueta_residuo(s['acido'])}–{estilo.etiqueta_residuo(s['base'])}"
                        for s in principales], fontsize=6.5)
    ax.set_xlim(0, 100)
    ax.set_xlabel("Salt bridge occupancy (%)")
    ax.tick_params(axis="y", length=0)
    estilo.rotulo(ax, "Salt bridges")
    estilo.guardar(fig, os.path.join(plots, "saltbridges"))

print(f"- Results in {RESULTADOS}/ and plots in {PLOTS}/")
print("")
print("THE ANALYSIS HAS FINISHED")
ap.log_elapsed()
