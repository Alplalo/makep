# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
SASA (Solvent Accessible Surface Area): superficie accesible al disolvente, con el método LCPO de
Amber (cpptraj "surf"; Weiser, Shenkin y Still, J. Comput. Chem. 1999). Es la superficie que recorre
el centro de una sonda de 1,4 Å (una molécula de agua) rodando sobre los átomos: lo que se suele
llamar SASA en los artículos. (Antes se usaba "molsurf", que da la superficie molecular o de
contacto, más pequeña: no es la SASA.)

Se calcula, en los mismos frames:
  - proteína aislada (sin ligandos)
  - complejo (proteína + todos los ligandos/cofactores)
  - para cada ligando L, con receptor R = todo lo demás (proteína + los otros ligandos, como en MM-GBSA):
      SASA de L aislado, SASA de L dentro del complejo y SASA de R aislado
      -> % enterrado de L = 1 - (L en el complejo / L aislado)
      -> área de interfaz = (R aislado + L aislado - complejo) / 2

Resultados en sasa_results/: sasa_prot.dat, sasa_<LIG><n>.dat, sasa.dat (todo lo de cpptraj) y
summary.json (medias para makep report/compare). Plots en plots_sasa/.
"""

import argparse
import json
import math
import os
import statistics
import sys
import time


import estilo

from analisis import AnalisisAP, DEFAULT_STRIP_MASK
import trabajo
from utils import (run_cpptraj, netcdf_num_frames, indices_to_cpptraj_mask, guardar_meta, resolver_tramo,
                   validar_tramo, AYUDA_TRAMO, primer_atomo_residuos, requested_cpus_from_env, _seccion_top,
                   error_media_bloques, con_membrana, IONES_TOP, apuntar_tramo)

parser = argparse.ArgumentParser(description="SASA analysis (LCPO)")
parser.add_argument("--percent", "--porcentaje", dest="porcentaje", type=float, default=20.0,
                    help="Final percentage of the trajectory to analyse (default: 20)")
parser.add_argument("--stride", type=int, default=10,
                    help="Analyse one frame out of N (default: 10)")
parser.add_argument("--range", "--tramo", dest="tramo", default=None, help=AYUDA_TRAMO + " (overrides --percent)")
args = parser.parse_args()
try:
    tramo = validar_tramo(args.tramo or f"{args.porcentaje}%")
except ValueError as e:
    print(f"- ERROR: {e}")
    sys.exit(1)
if args.stride < 1:
    print("- ERROR: --stride must be >= 1")
    sys.exit(1)

ap = AnalisisAP()

print(" -------------------------")
print("|      SASA ANALYSIS      |")
print(" -------------------------")
print("")

RESULTADOS = "sasa_results"
AVISO_MEMBRANA_SASA = ("the system has a membrane: the SASA of the protein and of each ligand counts as exposed what "
                       "the lipids cover (they are not in the calculation)")
PLOTS = "plots_sasa"

############### TOP Y TRAYECTORIA ################

archivo_top_sin_agua = ap.busca_top_fulltraj(DEFAULT_STRIP_MASK)
residue_labels = ap.leer_top(archivo_top_sin_agua)
_, ligandos, nombres_lig, _, proteina = ap.clasificar_residuos(residue_labels, ranges=[], top=archivo_top_sin_agua)
if not proteina:
    print("- No protein residues found.")
    sys.exit(1)
# los iones que quedan en el top de la completa (los metales: los contraiones se van con el agua), en el complejo y en
# el receptor de cada ligando, como en MM-GBSA: un Mg que coordina el ligando le tapa parte de su superficie (un Zn
# no: en LCPO, como en cpptraj, no tiene esfera, lcpo._lcpo_atomo)
iones = [i + 1 for i, r in enumerate(residue_labels)
         if r in IONES_TOP and i + 1 not in proteina and i + 1 not in ligandos]
if iones:
    print(f"- The ions of the full trajectory go with the protein in the complex and the receptor: "
          f"{', '.join(f'{residue_labels[i - 1]}{i}' for i in iones)}")

# con membrana, lo que tapan los lípidos cuenta como expuesto (no entran en el cálculo): dicho en el log y en
# summary.json, como MM-GBSA
_top_original = ap.busca_top_original()
membrana = bool(_top_original) and con_membrana(ap.leer_top(_top_original), ap.MEMBRANE_RESIDUES)
if membrana:
    print(f"- WARNING: {AVISO_MEMBRANA_SASA}")

archivo_full = ap.busca_fulltraj()
num_frames_total = netcdf_num_frames(archivo_full)
if not num_frames_total:
    print(f"- ERROR: could not read the number of frames of {archivo_full}")
    sys.exit(1)
tiempo_por_frame = ap.obtener_tiempo_por_frame()
try:
    frame_inicial, frame_final = resolver_tramo(tramo, num_frames_total, tiempo_por_frame)  # cpptraj numera desde 1
except ValueError as e:
    print(f"- ERROR: {e}")
    sys.exit(1)
apuntar_tramo(frame_inicial, frame_final, tiempo_por_frame, num_frames_total)
print(f"- {archivo_full}: {num_frames_total} frames. Range {tramo}: frames {frame_inicial}-{frame_final}, "
      f"one out of {args.stride}")


def tiempo_de(indice):
    """Tiempo (ns) del indice-ésimo frame analizado (1, 2, ...) dentro de la trayectoria completa"""
    return (frame_inicial + (indice - 1) * args.stride) * tiempo_por_frame  # frame i = i·dt


############ CPPTRAJ: UNA SOLA PASADA ###########

# Máscaras explícitas (no ":1-N": los ligandos pueden ir entre cadenas)
m_prot = ":" + indices_to_cpptraj_mask(proteina)
m_todo = ":" + indices_to_cpptraj_mask(proteina + ligandos + iones)
etiquetas = [f"{n}{i}" for n, i in zip(nombres_lig, ligandos)]

scratch = os.path.join(ap.scratch_dir, RESULTADOS)  # jobs.py copia sasa_results y plots_sasa del scratch
plots = os.path.join(ap.scratch_dir, PLOTS)
os.makedirs(scratch, exist_ok=True)
os.makedirs(plots, exist_ok=True)
datos_cpptraj = os.path.join(scratch, "sasa.dat")
entrada = os.path.join(scratch, "sasa.in")
salida = os.path.join(scratch, "sasa.out")

# "surf X solutemask X" = SASA de X aislado; "surf X solutemask TODO" = la parte de X en el complejo
lineas = [f"parm {archivo_top_sin_agua}",
          f"trajin {archivo_full} {frame_inicial} {frame_final} {args.stride}",
          f"surf prot {m_prot} solutemask {m_prot} out {datos_cpptraj}",
          f"surf complejo {m_todo} solutemask {m_todo} out {datos_cpptraj}"]
for k, (etiqueta, residuo) in enumerate(zip(etiquetas, ligandos)):
    m_lig = f":{residuo}"
    m_rec = ":" + indices_to_cpptraj_mask(proteina + [r for r in ligandos if r != residuo] + iones)
    lineas += [f"surf L{k}_libre {m_lig} solutemask {m_lig} out {datos_cpptraj}",
               f"surf L{k}_complejo {m_lig} solutemask {m_todo} out {datos_cpptraj}",
               f"surf R{k}_libre {m_rec} solutemask {m_rec} out {datos_cpptraj}"]
lineas += ["run", "quit"]
with open(entrada, "w") as f:
    f.write("\n".join(lineas) + "\n")


def con_numpy():
    """Lo mismo que `cpptraj -i sasa.in` con lcpo.py (sasa.dat igual: a unos ulp de cpptraj, con sus 4 decimales los
    mismos valores) y las CPUs del job, frames a la vez. False si no se puede (sin scipy, un top sin números
    atómicos...): entonces cpptraj, como antes"""
    try:
        import lcpo
        primeros = primer_atomo_residuos(archivo_top_sin_agua)

        def atomos(residuos):
            return [a for r in residuos for a in range(primeros[r - 1], primeros[r])]

        todo = atomos(proteina + ligandos + iones)
        pedidos = [("prot", atomos(proteina), atomos(proteina)), ("complejo", todo, todo)]
        for k, residuo in enumerate(ligandos):
            lig, rec = atomos([residuo]), atomos(proteina + [r for r in ligandos if r != residuo] + iones)
            pedidos += [(f"L{k}_libre", lig, lig), (f"L{k}_complejo", todo, lig), (f"R{k}_libre", rec, rec)]
        if any(len(nombre) > 12 for nombre, _, _ in pedidos):
            raise ValueError("more ligands than the columns of cpptraj")
        hilos = requested_cpus_from_env()
        t0 = time.time()
        valores, avisos = lcpo.calcular(archivo_top_sin_agua, archivo_full, frame_inicial, frame_final, args.stride,
                                        pedidos, hilos)
    except Exception as e:  # lo que sea (ImportError, ValueError...): lo hace cpptraj
        print(f"  (cpptraj computes it: {e})")
        return False
    lcpo.escribir_dat(datos_cpptraj, valores)
    tipos = _seccion_top(archivo_top_sin_agua, "AMBER_ATOM_TYPE", 4)
    with open(salida, "w") as f:
        f.write("The LCPO surface areas of sasa.in, computed by prog_jobs/lcpo.py (numpy and scipy) and not by "
                "cpptraj: the same sums as cpptraj surf, the same values in sasa.dat.\n")
        for a, aviso in sorted(avisos.items()):
            f.write(f"Warning: atom {a + 1} type {tipos[a]}: {aviso}, as in cpptraj\n")
    n = len(valores["prot"])
    print(f"  {n} frames in {time.time() - t0:.0f} s ({hilos} thread{'s' if hilos > 1 else ''}, "
          f"prog_jobs/lcpo.py: the same as cpptraj surf)")
    return True


print(f"- Computing the SASA (LCPO) of the protein, the complex and {len(ligandos)} ligands/cofactors...")
# con lcpo.py (numpy) salvo MAKEP_MOTOR=cpptraj (o sasa=cpptraj), o si no se puede: cpptraj
calculado_con = "numpy"
if trabajo.motor_pedido("sasa") == "cpptraj" or not con_numpy():
    calculado_con = "cpptraj"
    run_cpptraj(entrada, salida)

# Leer todas las columnas (mismos frames para todo: nada de emparejar series distintas)
columnas = {}
with open(datos_cpptraj) as f:
    cabecera = None
    for linea in f:
        partes = linea.split()
        if not partes:
            continue
        if linea.startswith("#"):
            cabecera = [c.lstrip("#") for c in partes]
            columnas = {c: [] for c in cabecera}
            continue
        for c, v in zip(cabecera, partes):
            columnas[c].append(float(v))
if not columnas.get("prot"):
    print(f"- ERROR: cpptraj gave no SASA. Check {salida}")
    sys.exit(1)

frames = [int(v) for v in columnas[cabecera[0]]]
tiempos = [tiempo_de(i) for i in frames]


def media_sd(valores):
    v = [x for x in valores if not math.isnan(x)]
    if not v:
        return None
    return [round(statistics.mean(v), 2), round(statistics.pstdev(v), 2)]


def error_serie(valores):
    """{"error", "meseta"} de la media de la serie por bloques (utils.error_media_bloques, como medidas, membrana y
    estructura secundaria), o None con pocos frames. Antes solo la SD por frame: compare comparaba réplicas sin saber
    cuánto se fía de cada media"""
    err = error_media_bloques([x for x in valores if not math.isnan(x)])
    return {"error": round(err["sem"], 3), "meseta": err["meseta"]} if err else None


############ RESULTADOS ###########

with open(os.path.join(scratch, "sasa_prot.dat"), "w") as f:
    f.write("# time_ns  SASA_isolated_protein(A^2)  SASA_complex(A^2)\n")
    for t, p, c in zip(tiempos, columnas["prot"], columnas["complejo"]):
        f.write(f"{t:12.4f} {p:12.2f} {c:12.2f}\n")

resumen = {"metodo": "LCPO (cpptraj surf), 1.4 A probe", "tramo": tramo, "stride": args.stride,
           "frames": len(frames), "tiempo_ns": [round(tiempos[0], 3), round(tiempos[-1], 3)],
           "proteina": media_sd(columnas["prot"]), "complejo": media_sd(columnas["complejo"]), "ligandos": [],
           "errores": {"proteina": error_serie(columnas["prot"]), "complejo": error_serie(columnas["complejo"]),
                       "ligandos": {}}}
if membrana:
    resumen["membrana"] = AVISO_MEMBRANA_SASA

series_lig = {}
for k, etiqueta in enumerate(etiquetas):
    libre, en_complejo, rec = columnas[f"L{k}_libre"], columnas[f"L{k}_complejo"], columnas[f"R{k}_libre"]
    interfaz = [(r + l - c) / 2 for r, l, c in zip(rec, libre, columnas["complejo"])]
    enterrado = [100 * (1 - c / l) if l > 0 else math.nan for l, c in zip(libre, en_complejo)]
    series_lig[etiqueta] = (en_complejo, interfaz)
    with open(os.path.join(scratch, f"sasa_{etiqueta}.dat"), "w") as f:
        f.write("# time_ns  SASA_isolated(A^2)  SASA_in_complex(A^2)  interface(A^2)  buried(%)\n")
        for fila in zip(tiempos, libre, en_complejo, interfaz, enterrado):
            f.write("{:12.4f} {:12.2f} {:12.2f} {:12.2f} {:10.2f}\n".format(*fila))
    resumen["ligandos"].append({"ligando": etiqueta, "nombre": nombres_lig[k], "aislado": media_sd(libre),
                                "en_complejo": media_sd(en_complejo),
                                "interfaz": media_sd(interfaz), "enterrado_pct": media_sd(enterrado)})
    resumen["errores"]["ligandos"][etiqueta] = {"aislado": error_serie(libre), "en_complejo": error_serie(en_complejo),
                                                "interfaz": error_serie(interfaz),
                                                "enterrado_pct": error_serie(enterrado)}
    m = resumen["ligandos"][-1]
    print(f"  - {etiqueta}: SASA in the complex {m['en_complejo'][0]:.1f} Å² of {m['aislado'][0]:.1f} "
          f"({m['enterrado_pct'][0]:.0f} % buried), interface {m['interfaz'][0]:.1f} Å²")

with open(os.path.join(scratch, "summary.json"), "w") as f:
    json.dump(resumen, f, indent=1)
guardar_meta(scratch, "sasa", archivo_full, frame_inicial, frame_final, args.stride, tiempo_por_frame,
             {"tramo": tramo, "iones": [f"{residue_labels[i - 1]}{i}" for i in iones]}, calculado_con=calculado_con)

########### PLOTS ###########

print("- Making plots...")
estilo.aplicar()


def plot_serie(y, eje_y, nombre, i=0):
    fig, ax = estilo.figura()
    estilo.serie_temporal(ax, tiempos, y, i)
    estilo.eje_tiempo(ax)
    ax.set_ylabel(eje_y)
    estilo.guardar(fig, os.path.join(plots, nombre))


plot_serie(columnas["prot"], "Protein SASA (Å²)", "sasa_prot")
for i, (etiqueta, (en_complejo, interfaz)) in enumerate(series_lig.items()):
    plot_serie(en_complejo, f"{etiqueta} SASA in complex (Å²)", f"sasa_{etiqueta}", i)
    plot_serie(interfaz, f"{etiqueta} interface area (Å²)", f"sasa_interfaz_{etiqueta}", i)

# Figura resumen: fracción enterrada de cada ligando en el mismo panel (la que va al artículo)
if series_lig:
    fig, ax = estilo.figura()
    for i, etiqueta in enumerate(list(series_lig)[:len(estilo.COLORES)]):
        libre, en_complejo = columnas[f"L{i}_libre"], columnas[f"L{i}_complejo"]
        enterrado = [100 * (1 - c / l) if l > 0 else float("nan") for l, c in zip(libre, en_complejo)]
        estilo.serie_temporal(ax, tiempos, enterrado, i, etiqueta, alfa=0.15)
    estilo.eje_tiempo(ax)
    ax.set_ylabel("Buried SASA (%)")
    ax.set_ylim(0, 100)
    estilo.leyenda(ax, loc="best", ncol=2)
    estilo.guardar(fig, os.path.join(plots, "sasa_buried"))

# con todo ya escrito, lo que dejó uno de antes con un residuo de la cadena como ligando (lo borra el guion al copiar)
ap.quitar_restos_ligando("sasa_results/sasa_{e}.dat", "plots_sasa/sasa_{e}.*", "plots_sasa/sasa_interfaz_{e}.*")

print(f"- Results in {RESULTADOS}/ and plots in {PLOTS}/")
print("")
print("THE ANALYSIS HAS FINISHED")
ap.log_elapsed()
