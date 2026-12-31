# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

import os
import numpy as np
import argparse
import sys
import estilo
from analisis import AnalisisAP, DEFAULT_STRIP_MASK, PRIORIDADES_REF
from utils import build_strip_mask, run_cpptraj, protein_ca_mask, resolve_super_ref, netcdf_num_atoms, top_num_atoms, guardar_meta
from utils import netcdf_num_frames, AYUDA_TRAMO, cortes_cadena, umbral_sin_extremos
from utils import etiqueta_pdb, numeracion_proyecto, RMSD_LIGANDO, elegir_referencia, coincide_prioridad, sin_caps
from utils import letras_tramos, columnas_dat, guardar_json, apuntar_tramo
from utils import equilibracion_series, propuesta_equilibracion

"""
Programa para hacer RMSD y RMSF
"""

ap = AnalisisAP()

parser = argparse.ArgumentParser(description="RMSD and RMSF analysis")
parser.add_argument("--start", type=int, default=1, help="First frame (default: 1)")
parser.add_argument("--stop", type=int, help="Last frame (default: last)")
parser.add_argument("--stride", type=int, default=1, help="Stride (default: 1)")
parser.add_argument("--range", "--tramo", dest="tramo", default=None, help=AYUDA_TRAMO + " (overrides --start/--stop)")
parser.add_argument("--strip-mask", type=str, default=DEFAULT_STRIP_MASK,
                    help="Base strip mask (without ':')")
parser.add_argument("--remove-membrane", action="store_true",
                    help="Remove membrane residues if there are any")
parser.add_argument("--super-ref", type=str, default=None,
                    help="External reference: RMSD to it (PDB, or rst/crd together with --super-top)")
parser.add_argument("--super-top", type=str, default=None,
                    help="Topology of the external reference (not needed for a PDB)")
parser.add_argument("--super-mask", type=str, default=None,
                    help="System atoms for the RMSD to the reference (default: protein CA)")
parser.add_argument("--super-ref-mask", type=str, default=None,
                    help="Reference atoms (default: same as --super-mask)")
args = parser.parse_args()

try:
    super_rst, super_top = resolve_super_ref(args.super_ref, args.super_top)
except ValueError as e:
    print(f"- ERROR super_ref: {e}")
    sys.exit(1)
super_ref = None
if super_rst:
    super_mask = args.super_mask or protein_ca_mask(ap.AMINO_ACIDS, ".")
    super_ref = (super_rst, super_top, super_mask, args.super_ref_mask or super_mask)

print (" ------------------------")
print ("| RMSD AND RMSF ANALYSIS |")
print (" ------------------------")

##### VARIABLES ######

porcentaje_extremos_rmsf = 15.0

rango = []

# Todo lo que escribe va en su carpeta del scratch, con el nombre que tendrá en la del proyecto: el guion lo copia allí
# si acaba bien y, si falla, lo deja en rmsd.failed_<id> (jobs.lineas_resultados). De la del proyecto (la actual) lee
CARPETA = os.path.join(ap.scratch_dir, "rmsd")
PLOTS = "plots_rmsdf"
os.makedirs(CARPETA, exist_ok=True)


def generate_rmsd_top(top_file, ref_file, strip_mask, outprefix="RMSDMask", carpeta="", ruta_en=str):
    """La ruta del top sin strip_mask, <carpeta>/<outprefix>.<top_file>, que escribe cpptraj, o top_file si no quita
    nada. cpptraj corre en carpeta, con sus temporales. ruta_en: lo que lee, desde ella (AnalisisAP.rutas_cpptraj)"""
    if not strip_mask:
        return top_file

    cpptraj_inp = os.path.join(carpeta, "rmsd_top_cpptraj.in")
    cpptraj_out = os.path.join(carpeta, "rmsd_top_cpptraj.out")
    generated_top = os.path.join(carpeta, f"{outprefix}.{top_file}")

    if os.path.exists(generated_top):
        os.remove(generated_top)

    with open(cpptraj_inp, "w") as file_cpptraj:
        file_cpptraj.write(f"parm {ruta_en(top_file)}\n")
        file_cpptraj.write(f"trajin {ruta_en(ref_file)}\n")
        file_cpptraj.write("autoimage\n")
        file_cpptraj.write(f"strip :{strip_mask} outprefix {outprefix}\n")
        file_cpptraj.write("run\n")
        file_cpptraj.write("quit\n")

    run_cpptraj(cpptraj_inp, cpptraj_out, cwd=carpeta or None)

    os.remove(cpptraj_inp)
    os.remove(cpptraj_out)

    if not os.path.exists(generated_top):
        # una máscara que no quita nada (un top sin agua ni iones con la de por defecto): cpptraj no escribe el top, y
        # es el original (antes, FileNotFoundError: RMSDMask.<top>)
        print(f"- Nothing to strip ({strip_mask} is not in the system): the top for RMSD/RMSF is the original one")
        return top_file
    return generated_top

############### TOP ################

strip_mask = args.strip_mask

ref = ap.busca_referencia()
top_original = ap.busca_top_original()

strip_mask = build_strip_mask(ap, strip_mask, args.remove_membrane, top_original)
print(f"- Strip mask final RMSD/RMSF: {strip_mask}")

print("- Generating a dedicated top for RMSD/RMSF...")
archivo_top_sin_agua = generate_rmsd_top(top_original, ref, strip_mask, carpeta=CARPETA,
                                         ruta_en=ap.rutas_cpptraj(CARPETA))
nombre_top = os.path.basename(archivo_top_sin_agua)
print(f"- RMSD/RMSF top generated: {nombre_top}")


residue_labels = ap.leer_top(archivo_top_sin_agua)

protein_residues, non_protein_residues, nombres_noprot, dic_residues,all_protein_residues = ap.clasificar_residuos(
    residue_labels, rango, top=archivo_top_sin_agua)


############# TRAJECTORY #############

archivo_full = ap.busca_fulltraj()

# El top generado con la mascara de rmsd tiene que tener los mismos atomos que la trayectoria
n_traj, n_top = netcdf_num_atoms(archivo_full), top_num_atoms(archivo_top_sin_agua)
if n_traj is not None and n_top is not None and n_traj != n_top:
    print(f"- ERROR: {nombre_top} has {n_top} atoms but {archivo_full} has {n_traj}.")
    print(f"  The trajectory was made with another mask (in rmsd: '{strip_mask}').")
    print("  Use the same strip/membrane options as in fulltraj (e.g. --remove-membrane).")
    sys.exit(1)

tiempo_por_frame = ap.obtener_tiempo_por_frame()
if args.tramo:
    _, args.start, args.stop, _ = ap.tramo_completa(archivo_full, args.tramo, ns_frame=tiempo_por_frame)
    print(f"- Range {args.tramo}: frames {args.start}-{args.stop}")

############ RMSD/RMSF #############
# con menos de 2 frames no hay RMSF ni fluctuación que valga: acababa con rc=0, el RMSF todo cero y los metadatos de
# un análisis hecho
_total = netcdf_num_frames(archivo_full)
_fin = args.stop or _total
if _fin is not None and (_fin - (args.start or 1)) // max(1, args.stride or 1) + 1 < 2:
    print(f"- ERROR: frames {args.start}-{_fin} (one out of {args.stride or 1}): fewer than 2 frames, no RMSD or RMSF "
          "to compute. Give a longer --range")
    sys.exit(1)
apuntar_tramo(args.start, args.stop, tiempo_por_frame, _total)  # también sin --range (--start y --stop)

# La referencia del RMSD: la del sistema (busca_referencia: la minimización, min2, o sin ella la equilibración; la de
# fulltraj) con los átomos de la trayectoria, la misma para todo el tramo y, la min2, para todas las réplicas. Antes el
# primer frame del tramo: con --range 50% la curva empezaba en 0 a mitad de la dinámica. Si no sale con sus átomos, o
# la de la carpeta no es de PRIORIDADES_REF (el respaldo de busca_referencia: un restart cualquiera), el primer frame,
# como antes (y lo dice)
referencia = None
if not super_ref:
    if elegir_referencia([ref], PRIORIDADES_REF):
        referencia = ap.referencia_recortada(ref, top_original, archivo_top_sin_agua, [strip_mask, ""],
                                             os.path.join(ap.scratch_dir, "rmsd_reference.rst7"))
    if referencia:
        cual = "the minimized structure" if coincide_prioridad(ref, "min2") else "the equilibration, without a min2"
        print(f"- RMSD against {ref} ({cual}), the same for the whole range")
    else:
        print(f"- WARNING: {ref} is not the minimized or equilibrated structure with the atoms of "
              f"{nombre_top}: the RMSD is against the first frame of the range")

if super_ref:
    print(f"- Protein RMSD to the external reference (super_ref): {super_ref[0]}")
    print(f"  System mask: {super_ref[2]}")
    print(f"  Reference mask: {super_ref[3]}")

cadenas = ap.cadenas()
if cadenas:
    print("- Homo-oligomer: RMSD of each chain too ("
          + ", ".join(f"{letra} :{a}-{b}" for letra, (a, b) in zip(ap.letras_cadenas(cadenas), cadenas))
          + ")")

letras = ap.rmsd_rmsf(
    archivo_full,
    archivo_top_sin_agua,
    start_frame=args.start,
    stop_frame=args.stop,
    stride=args.stride,
    super_ref=super_ref,
    referencia=referencia,
    carpeta=CARPETA,
)

########## TIEMPO POR FRAME (calculado antes) ##########

# Datos para reconstruir el eje de tiempo fuera del job (makep compare)
guardar_json(os.path.join(CARPETA, "rmsd_info.json"),
             {"start": args.start, "stop": args.stop, "stride": args.stride,
              "ns_por_frame": tiempo_por_frame,
              "ligandos": {f"{n}{i}": n for n, i in zip(nombres_noprot, non_protein_residues)}})


def series_equilibracion():
    """Las series de las que se estima la parte equilibrada de la producción (utils.equilibracion_series): el RMSD de
    la proteína (rmsd_prot.dat, con los frames de la dinámica) y la energía potencial y la densidad de las salidas de
    Amber de los trozos (dinamica.py, la sección Dinámica del report: frame = tiempo / tiempo por frame)"""
    series = {}
    analizados, valores = columnas_dat(os.path.join(CARPETA, "rmsd_prot.dat"), 0, 1, estricto=True)
    series["rmsd"] = ([args.start + (int(k) - 1) * args.stride for k in analizados], valores)
    sys.path.append(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "core_37"))
    import dinamica  # solo biblioteca estándar (la usa el report en el portal)
    # cada registro en su tiempo (un trozo sin su .o deja su hueco: antes lo de después caía en frames de antes)
    t, _, _, _, eptot, dens = dinamica.serie_produccion(dinamica.trozos_produccion())[:6]
    if t and tiempo_por_frame:
        fr = [max(1, int(round(x / tiempo_por_frame))) for x in t]
        series["eptot"] = (fr, eptot)
        if all(d is not None for d in dens):  # NPT
            series["densidad"] = (fr, dens)
    return series


# La parte equilibrada de la producción (Chodera 2016): una propuesta de tramo para los análisis, que status y el
# report enseñan. No cambia el tramo de nada
try:
    equilibracion = equilibracion_series(series_equilibracion(), tiempo_por_frame)
except (OSError, ValueError, IndexError) as e:
    print(f"- Warning: could not estimate the equilibrated part ({e})")
    equilibracion = None
if equilibracion:
    for nombre, d in equilibracion["series"].items():
        print(f"- Equilibrated (Chodera 2016): {nombre} from frame {d['frame']}"
              + (f" ({d['ns']:g} ns)" if d["ns"] is not None else "") + f", {d['neff']:g} independent samples")
guardar_meta(os.path.join(CARPETA, "rmsd_meta.json"), "rmsd", archivo_full, args.start, args.stop, args.stride,
             tiempo_por_frame,
             {"strip_mask": strip_mask, "super_ref": super_ref[0] if super_ref else None, "tramo": args.tramo,
              "ligando": RMSD_LIGANDO, "referencia": os.path.basename(ref) if referencia else None,
              "umbral_por_cadena": True,
              "equilibracion": equilibracion})

########### PLOTS ###########

#### PLOT RMSD PROTEINA ####

print("- Making plots...")
estilo.aplicar()
plots = os.path.join(CARPETA, PLOTS)
os.makedirs(plots, exist_ok=True)


def leer_serie(nombre):
    """(tiempos en ns, valores) de un .dat de cpptraj del RMSD (frame k analizado -> frame de la trayectoria)"""
    analizados, valores = columnas_dat(os.path.join(CARPETA, nombre), 0, 1, estricto=True)
    # utils.ns_por_frame: frame i = i·dt
    return [(args.start + (int(k) - 1) * args.stride) * tiempo_por_frame for k in analizados], valores


tiempos, rmsd_data = leer_serie("rmsd_prot.dat")
fig, ax = estilo.figura()
estilo.serie_temporal(ax, tiempos, rmsd_data)
estilo.eje_tiempo(ax)
ax.set_ylabel(f"RMSD to {os.path.basename(super_ref[0])} (Å)" if super_ref else "Backbone RMSD (Å)")
ax.set_ylim(bottom=0)
propuesta = propuesta_equilibracion(equilibracion)  # desde dónde está equilibrada, si se propone
if propuesta and propuesta["ns"] is not None:
    ax.axvline(propuesta["ns"], color=estilo.GRIS, linestyle=(0, (3, 2)), linewidth=0.8, zorder=1)
    ax.text(propuesta["ns"], 0.98, " equilibrated", transform=ax.get_xaxis_transform(), ha="left", va="top",
            fontsize=7, color=estilo.NEGRO)
estilo.guardar(fig, os.path.join(plots, "rmsd_prot"))

##### PLOT RMSD LIGAND0/COFACTOR ####

# Mismo eje Y para todas las copias de un mismo ligando (se comparan a simple vista)
series_lig = {}
maximos_por_resname = {}
for nombre, i in zip(nombres_noprot, non_protein_residues):
    series_lig[(nombre, i)] = leer_serie(f"rmsd_ligand_{nombre}{i}.dat")
    maximos_por_resname[nombre] = max(maximos_por_resname.get(nombre, 0), max(series_lig[(nombre, i)][1]))

numeracion_lig = numeracion_proyecto()
for (nombre, i), (tiempos, rmsd_data) in series_lig.items():
    fig, ax = estilo.figura()
    estilo.serie_temporal(ax, tiempos, rmsd_data)
    estilo.eje_tiempo(ax)
    # con el número del PDB, como el resto del report (NDX A:602, no NDX249)
    ax.set_ylabel(f"{etiqueta_pdb(nombre, i, numeracion_lig)} RMSD (Å)")
    ax.set_ylim(0, maximos_por_resname[nombre] * 1.05)
    estilo.guardar(fig, os.path.join(plots, f"rmsd_{nombre}{i}"))

##### PLOT RMSF #####

frames, rmsf_data = columnas_dat(os.path.join(CARPETA, "rmsf_prot.dat"), 0, 1, estricto=True)
# los caps que puso el build (ACE, NME, NHE: en un hueco o en un extremo), fuera de la gráfica, del umbral y de los
# picos: su RMSF es el de un grupo terminal suelto. En 7BW1 el pico mayor era el NME de antes del hueco A:39-43 (el
# report, que no los lleva, daba otro máximo) y su tramo salía como "Chain B"
frames, rmsf_data = sin_caps(frames, rmsf_data, dic_residues)

# Threshold: sin los extremos de cada cadena (los de la proteína entera dejaban en un dímero el C-terminal de A y el
# N-terminal de B, que se mueven igual)
residuos_rmsf = [int(x) for x in frames]
try:
    cortes = cortes_cadena(archivo_top_sin_agua, residuos_rmsf)
except (OSError, ValueError):
    cortes = []
rmsf_data_calculo, fuera_umbral = umbral_sin_extremos(rmsf_data, residuos_rmsf, cortes, porcentaje_extremos_rmsf)
if fuera_umbral:
    # cortes_cadena parte por enlaces peptídicos: un hueco (con sus caps) parte la cadena en dos tramos
    print(f"- Leaving out the first and last {porcentaje_extremos_rmsf:g} % of the residues of each stretch joined by "
          f"peptide bonds (a chain, or its part between two gaps) for the RMSF threshold ({fuera_umbral} residues).")
else:
    print("- The RMSF exclusion percentage is too high or the protein is too short. Using the whole protein for the "
          "threshold.")

media_rmsf = np.mean(rmsf_data_calculo)
desviacion_rmsf = np.std(rmsf_data_calculo)

if desviacion_rmsf / media_rmsf > 0.5:
    k = 2.15
elif desviacion_rmsf / media_rmsf > 0.2:
    k = 1.85
else:
    k = 1.5

# y un suelo absoluto: en una proteína rígida, media + k·sd numeraba picos de 0,08 Å (0,5 Å)
SUELO_PICOS_RMSF = 0.5  # Å
threshold = max(media_rmsf + k * desviacion_rmsf, SUELO_PICOS_RMSF)

# Buscar los picos
picos = []
for i in range(1, len(rmsf_data) - 1):
    if rmsf_data[i] > threshold and rmsf_data[i] > rmsf_data[i - 1] and rmsf_data[i] > rmsf_data[i + 1]:
        picos.append(i)

# Dos columnas: el RMSF a la izquierda y, a la derecha, la lista de picos numerados (1 LYS45, 2 ...): los
# números en el gráfico no se pisan aunque haya picos juntos. Líneas verticales discontinuas entre cadenas
# (dímeros, heterooligómeros: donde se corta el enlace peptídico C-N en el top)
picos = [i for i in picos if int(frames[i]) in dic_residues]
MAX_LISTA = 40
ALTO_RMSF = 2.6
lineas = []
numeracion = numeracion_proyecto()
for n, i in enumerate(picos, start=1):
    nombre_res = etiqueta_pdb(dic_residues[int(frames[i])], int(frames[i]), numeracion)  # 'LYS A:45' (el del PDB)
    lineas.append(f"{n:>2}  {nombre_res}")
    print(f"  - RMSF peak {n}: {nombre_res} ({rmsf_data[i]:.2f} Å)")
if len(lineas) > MAX_LISTA:
    lineas = lineas[:MAX_LISTA] + [f"... +{len(lineas) - MAX_LISTA} (log)"]
if lineas:
    # la lista en columnas que caben a lo alto (antes en una: con muchos picos salía por debajo, la imagen crecía al
    # guardarla y el gráfico quedaba arriba, encogido)
    fig, ax = estilo.figura_con_lista(lineas, estilo.DOS_COLUMNAS, ALTO_RMSF)
else:
    fig, ax = estilo.figura(estilo.DOS_COLUMNAS, ALTO_RMSF)
ax.plot(frames, rmsf_data, color=estilo.color(0), linewidth=0.9, zorder=2)
estilo.linea_referencia(ax, threshold, f"Mean + {k:g} SD" if threshold > SUELO_PICOS_RMSF
                        else f"{SUELO_PICOS_RMSF:g} Å (the floor of the peaks)")
for b in cortes:
    ax.axvline(b - 0.5, color=estilo.GRIS, linestyle=(0, (2, 2)), linewidth=0.7, zorder=1)
if cortes:
    # "Chain A", "Chain B"... encima de cada tramo, con la letra del PDB (numbering.txt) del primer residuo del tramo
    # que la tiene (el primero puede ser un cap). Un hueco dentro de una cadena son dos tramos con la misma: entonces
    # la línea lleva "gap" y la letra va una vez
    grupos, huecos = letras_tramos([residuos_rmsf[0]] + cortes + [residuos_rmsf[-1] + 1], dic_residues, numeracion)
    for a in huecos:
        ax.text(a - 0.5, 1.01, "gap", transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=6,
                color=estilo.GRIS)
    if len(grupos) > 1:
        for letra, a, b in grupos:
            ax.text((a + b - 1) / 2, 1.06, f"Chain {letra}", transform=ax.get_xaxis_transform(), ha="center",
                    va="bottom", fontsize=7, color=estilo.NEGRO)
for n, i in enumerate(picos, start=1):
    ax.plot(frames[i], rmsf_data[i], "o", color=estilo.color(1), markersize=7, markeredgewidth=0, zorder=3)
    ax.text(frames[i], rmsf_data[i], str(n), ha="center", va="center", fontsize=5, fontweight="bold",
            color="white", zorder=4)
estilo.enteros(ax, "x")
estilo.eje_residuo_pdb(ax, "x", dic_residues, numeracion)
ax.set_ylabel("RMSF (Å)")
ax.set_ylim(0, max(rmsf_data) * 1.08)
ax.margins(x=0.01)
ax.legend(loc="upper left")
estilo.guardar(fig, os.path.join(plots, "rmsf_prot"))

########### LO DE UN RMSD DE ANTES ###########
# Con todo ya escrito, lo que este ya no da y se quedaría en la carpeta del proyecto junto a lo suyo: el RMSD de un
# residuo de la cadena (una S2P) como ligando y el de otras letras de cadena, que report y compare enseñarían, y el top
# recortado si con esta máscara no hay nada que quitar (era de otra). Lo borra el guion, si la copia también acaba bien
ap.quitar_restos_ligando("rmsd_ligand_{e}.dat", "plots_rmsdf/rmsd_{e}.*")
ap.quitar_rmsd_cadenas(letras)
if strip_mask and archivo_top_sin_agua == top_original and os.path.exists(f"RMSDMask.{top_original}"):
    ap.borra_al_final([f"RMSDMask.{top_original}"])
ap.log_elapsed()