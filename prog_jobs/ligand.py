# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Ficha de cada ligando a lo largo de la dinámica (makep submit-ligand): si sigue unido y dónde, frente a la estructura
de partida. Con qué interacciona lo dice el job interactions (interactions.py), con los criterios de makep.

Lee los trozos de la producción, no la *mdfull.nc. Por ligando, una pasada de cpptraj con la estructura de partida del
build delante (frame 0: el cristal o el modelo, con sus H, antes de minimizar; si no está, la minimización): autoimage
mode byvec (cada molécula en la imagen que sigue a la del frame 0: un ligando que sale del sitio no salta a otra
imagen y su RMSD es el de verdad), ajuste por los CA del bolsillo (los residuos a --pocket Å del ligando en la
partida, sin los lípidos de una membrana: se intercambian, y sus interacciones las da interactions en una fila por
tipo), symmrmsd de los pesados del ligando sin reajustarlo (la pose en el bolsillo, con los átomos equivalentes por
simetría), closest (las --waters aguas más cercanas al ligando, para las poses) y solo el bolsillo, el ligando y esas
aguas a un NetCDF del scratch. Lo demás con numpy:

- Pose: RMSD frente a la partida sin reajustar (mediana, % < 2 Å) y desplazamiento del centro del ligando.
- En el sitio: la parte de los residuos que lo tocan en la partida (pesados a <= CONTACTO Å) que lo siguen tocando;
  fuera si baja de EN_SITIO. Salidas: cada vez que pasa a fuera durante al menos MIN_FUERA frames seguidos.
- Contactos nativos (contactos_nativos): los pares de átomos pesados del ligando y de la proteína a menos de --cutoff
  Å (4,0) en la partida. Un residuo de la proteína conserva su contacto en un frame si alguno de sus pares nativos
  sigue a menos de --cutoff + TOLERANCIA_NATIVOS (5,0 Å: definir a 4,0 y romper a 5,0). Q, la fracción de los residuos
  nativos que lo conservan en cada frame, con su error
  por bloques, y la ocupación de cada residuo nativo con el suyo (utils.resumen_contactos). Es la definición de
  nativecontacts de cpptraj (byresidue, resseries present) con la partida de referencia.
- El átomo que más se mueve (peor_atomo) y las poses (la partida, la de RMSD mediano y la última).

Resultados en ligand_results/: summary.json, <ficha>_contacts.dat (residuo nativo, ocupación y su error),
<ficha>_time.dat (tiempo, RMSD, en el sitio, desplazamiento, Q) y <ficha>_poses.pdb (la partida, la pose de RMSD
mediano y la última, con el bolsillo y las aguas junto al ligando: para diapositivas). Plots en plots_ligand/.
"""

import argparse
import json
import os
import re
import sys
from multiprocessing import Pool

import estilo
import numpy as np

from analisis import AnalisisAP, IONES_SOLVENTE
from utils import (distancias, run_cpptraj, netcdf_variables, indices_to_cpptraj_mask, guardar_meta, AYUDA_TRAMO,
                   etiqueta_pdb, numeracion_proyecto,
                   requested_cpus_from_env, top_num_atoms, AGUAS, resumen_serie, leer_meta, atomo_que_mas_se_mueve,
                   METODOS, resumen_contactos, texto_q, columnas_dat, salida_job, apartar_fallidos, RC_PARCIAL)
import restricciones
import topologia

parser = argparse.ArgumentParser(description="Ligand card: pose, residence in the site and native contacts along "
                                             "the dynamics, against the starting structure")
parser.add_argument("--range", "--tramo", dest="tramo", default="all", help=AYUDA_TRAMO + " (default: all)")
parser.add_argument("--stride", type=int, default=None,
                    help="One frame out of N of the chunks (default: the smallest that leaves --max-frames)")
parser.add_argument("--max-frames", type=int, default=2000, dest="max_frames",
                    help="Frames analysed at most when --stride is not given (0 = all, default: 2000)")
parser.add_argument("--waters", type=int, default=50, help="Closest waters to the ligand kept in each frame, for "
                                                           "the poses (default: 50)")
parser.add_argument("--cutoff", type=float, default=4.0,
                    help="Native contacts: heavy atoms of the ligand and of the protein closer than this (Å) in the "
                         "starting structure (default: 4.0)")
parser.add_argument("--pocket", type=float, default=10.0,
                    help="Residues within this distance (Å) of the ligand in the starting structure: the pocket, "
                         "whose CA are used to superpose (default: 10)")
parser.add_argument("--ligand", "--ligando", dest="ligando", default=None,
                    help="Only these ligands: residue names or tags separated by commas, e.g. FAD,NAD#2 (default: all)")
args = parser.parse_args()
if args.stride is not None and args.stride < 1:
    print("- ERROR: --stride must be >= 1")
    sys.exit(1)

ap = AnalisisAP()

print(" ---------------")
print("|  LIGAND CARD  |")
print(" ---------------")
print("")

RESULTADOS = "ligand_results"
PLOTS = "plots_ligand"
# Dos cortes de "toca el ligando", a propósito distintos: 4,5 Å, el sitio
# del ligando que se sigue en la dinámica (ligand.CONTACTO, fuente.CORTE_SITIO), y 4,0 Å, el contacto de la
# partida (pockets.CONTACTO, derivacion.CONTACTO_PARTIDA, su.CORTE_SITIO_VACIO)
CONTACTO = 4.5        # Å: un residuo toca el ligando (en el sitio)
EN_SITIO = 0.25       # parte de los residuos de la partida que lo tienen que seguir tocando
MIN_FUERA = 2         # frames seguidos fuera para contar una salida
CONSERVADO = 50.0     # %: un contacto nativo se conserva si está en al menos esta parte de los frames
# Å: un par nativo (a menos de --cutoff en la partida) sigue mientras esté a menos de --cutoff + esto (definir a 4,0 y
# romper a 5,0). Con el mismo corte, un par a 3,9 Å que respira a 4,1 se perdía (en 7BW1, Q 0,36 con el
# ligando el 100 % en el sitio)
TOLERANCIA_NATIVOS = 1.0
AGUA_POSE = 3.5       # Å: las aguas a esta distancia de un N/O del ligando van a las poses
MAX_FILAS = 25        # residuos en la figura de los contactos nativos

############### TOP, LIGANDOS, REFERENCIA ################

archivo_top = ap.busca_top_original()
print(f"- Topology: {archivo_top}")
T = topologia.Top(archivo_top)
etiquetas = T.residuos
n_atomos = [T.primeros[r + 1] - T.primeros[r] for r in range(len(etiquetas))]
proteina = set(ap.proteina(etiquetas, archivo_top))  # números del top, desde 1
nombres_proteina = {etiquetas[r - 1] for r in proteina}
pares, fichas, elegidos = ap.ligandos(archivo_top, etiquetas, n_atomos, args.ligando)

natom = top_num_atoms(archivo_top)
partida, minimizada = ap.referencias_build(natom)
referencia = partida or minimizada
de_donde = ("starting structure of the build (crystal or model)" if partida
            else "minimized structure (the build one is not found or has other atoms)")
if not referencia:
    print(ap.sin_referencias(natom, archivo_top))
    sys.exit(1)
print(f"- Reference (frame 0): {referencia}, the {de_donde}")
ref_xyz = np.array(restricciones.leer_coordenadas(referencia), dtype=float)
numeracion = numeracion_proyecto()
aguas = sorted({n for n in etiquetas if n in AGUAS})

############### TROZOS Y TRAMO ################

trozos, total, inicio, fin, stride, lecturas, globales, ns_frame = ap.tramo_trozos(args.tramo, args.stride,
                                                                                    args.max_frames)

scratch = os.path.join(ap.scratch_dir, RESULTADOS)
plots = os.path.join(ap.scratch_dir, PLOTS)
os.makedirs(scratch, exist_ok=True)
os.makedirs(plots, exist_ok=True)


def nombre_fichero(ficha):
    return re.sub(r"[^A-Za-z0-9]", "_", ficha)


def atomos(r):
    """Los átomos (índices desde 0) del residuo r (desde 1)"""
    return range(T.primeros[r - 1], T.primeros[r])


def bolsillo_sin_lipidos(cerca, lipidos, molecula, nombres):
    """(el bolsillo, los lípidos que quedan fuera) de los residuos cerca del ligando (desde 1): los lípidos de una
    membrana (lipidos: sus residuos) no son del bolsillo, se intercambian. Los de fuera: {"n": cuántas moléculas
    (molecula: residuo -> su lípido; en Lipid21 un lípido son tres residuos), "tipos": sus nombres de residuo
    (nombres: los del top, desde 0)}, o None si no hay ninguno"""
    fuera = sorted(set(cerca) & set(lipidos))
    bolsillo = sorted(set(cerca) - set(lipidos))
    if not fuera:
        return bolsillo, None
    return bolsillo, {"n": len({molecula.get(r, r) for r in fuera}), "tipos": sorted({nombres[r - 1] for r in fuera})}


def sin_sitio(bolsillo, proteina):
    """¿Ningún residuo de proteína en el bolsillo de un ligando en la referencia (bolsillo y proteina: números de
    residuo)? No está en un sitio: sin ficha, que no tendría bolsillo ni contactos nativos (el 9LI de un hijo de 4DST,
    que ya se había ido en el padre: el job se caía con un IndexError antes de escribir la ficha del GCP)"""
    return not any(r in proteina for r in bolsillo)


############### EL BOLSILLO DE CADA LIGANDO (EN LA PARTIDA) ################

solvente = {r for r, n in enumerate(etiquetas, 1) if n in AGUAS or n in IONES_SOLVENTE}
# los lípidos de una membrana no son del bolsillo: se intercambian (cada uno en su fila daba una huella a medias, y
# "en el sitio" bajaba aunque el ligando no se moviera). Sus interacciones, en interactions (una fila por tipo)
LIPIDOS_TOP = T.lipidos   # (recorre todo el top cada vez que se lee: una sola)
LIPIDOS = {r for r, n in enumerate(etiquetas, 1) if n in LIPIDOS_TOP}
MOLECULA_LIPIDO = {r + 1: k for k, m in enumerate(T.moleculas_lipido()) for r in m} if LIPIDOS else {}
pesados_soluto = np.array([i for r in range(1, len(etiquetas) + 1) if r not in solvente for i in atomos(r)
                           if T.z[i] > 1])
residuo_de = np.array(T.residuo_de) + 1
planes, fuera_de_sitio = [], []
for residuo, nombre in elegidos:
    lig = [i for i in atomos(residuo) if T.z[i] > 1]
    d = np.min(distancias(ref_xyz[pesados_soluto], ref_xyz[lig]), axis=1)
    cerca = {int(residuo_de[i]) for i in pesados_soluto[d <= args.pocket]} - {residuo}
    bolsillo, lipidos_fuera = bolsillo_sin_lipidos(cerca, LIPIDOS, MOLECULA_LIPIDO, etiquetas)
    if sin_sitio(bolsillo, proteina):
        fuera_de_sitio.append(fichas[residuo])
        print(f"  - {fichas[residuo]} (residue {residuo}): no residue of the protein within {args.pocket:g} Å in the "
              "reference: it is not in a site there, so it has no card (its contacts: makep submit-interactions)")
        continue
    ca = [r for r in bolsillo if r in proteina]
    ajuste = ca if len(ca) >= 6 else sorted(proteina)
    planes.append({"residuo": residuo, "nombre": nombre, "ficha": fichas[residuo], "bolsillo": bolsillo,
                   "ajuste": ajuste, "carpeta": os.path.join(scratch, "tmp_" + nombre_fichero(fichas[residuo]))})
    print(f"  - {fichas[residuo]} (residue {residuo}): {len(bolsillo)} residues within {args.pocket:g} Å, fit on "
          f"{'their' if ajuste is ca else 'all the protein'} CA ({len(ajuste)})")
    if lipidos_fuera:
        planes[-1]["lipidos_fuera"] = lipidos_fuera
        print(f"    {lipidos_fuera['n']} lipid{'s' if lipidos_fuera['n'] != 1 else ''} of the membrane "
              f"({', '.join(lipidos_fuera['tipos'])}) {'are' if lipidos_fuera['n'] != 1 else 'is'} within "
              f"{args.pocket:g} Å too: they are not in the pocket or the site, because they exchange during the run. "
              "Their interactions, one row per type: makep submit-interactions")
if not planes:
    print(f"- ERROR: none of the ligands asked for ({', '.join(fuera_de_sitio)}) is in a site in the reference "
          f"({os.path.basename(referencia)}): there is no card to make")
    sys.exit(1)

############### CPPTRAJ: UNA PASADA POR LIGANDO ###########


def pasada(plan):
    """Ajuste por el bolsillo, RMSD sin reajustar y la región (bolsillo + ligando + aguas cercanas) a un NetCDF"""
    os.makedirs(plan["carpeta"], exist_ok=True)
    c = plan["carpeta"]
    lig = f":{plan['residuo']}"
    region = indices_to_cpptraj_mask(sorted(plan["bolsillo"] + [plan["residuo"]]))
    lineas = [f"parm {archivo_top}", f"reference {referencia} [partida]", f"trajin {referencia}"]
    for trozo, a, b, _ in lecturas:
        lineas.append(f"trajin {trozo} {a} {b} {stride}")
    # mode byvec: cada molécula "fija" (el ligando, las otras cadenas) en la imagen más parecida a la del frame 0 (la
    # partida, que es la referencia). Con bydist (la de siempre), un ligando que sale del sitio y se aleja de la
    # proteína salta a la imagen más cercana a su centro, y su RMSD frente a la partida sumaba un vector de la caja
    # (61 Å en vez de 28 en la ronda de makep system derive del cluster). Con el ligando en el sitio dan lo mismo
    lineas += ["autoimage mode byvec", f"rms ref [partida] (:{indices_to_cpptraj_mask(plan['ajuste'])})&@CA",
               f"symmrmsd ({lig})&!@H= ref [partida] nofit out {c}/rmsd.dat"]
    # Primero strip y luego closest (con el número del ligando en el top recortado): closest junta los residuos de
    # una molécula no contigua (un cluster de MCPB.py enlazado a dos tramos de una cadena con un hueco) y cambia la
    # numeración, y la máscara del strip ya no sería la de estos residuos
    # (el top de la región lo escribe el último de los dos: el de strip tendría todas las aguas)
    lineas.append(f"strip !((:{region})" + (f"|:{','.join(aguas)}" if aguas else "") + ")"
                  + ("" if aguas else f" outprefix {c}/region"))
    if aguas:
        nuevo = sorted(plan["bolsillo"] + [plan["residuo"]]).index(plan["residuo"]) + 1
        lineas.append(f"closest {args.waters} :{nuevo} oxygen outprefix {c}/region")
    lineas += [f"trajout {c}/region.nc netcdf", "run", "quit"]
    entrada = os.path.join(c, "ligand.in")
    with open(entrada, "w") as f:
        f.write("\n".join(lineas) + "\n")
    run_cpptraj(entrada, os.path.join(c, "ligand.out"))
    return plan["ficha"]


cpus = max(1, min(requested_cpus_from_env() or 1, len(planes)))
print(f"- cpptraj on the chunks ({len(planes)} ligands, {cpus} at a time)...")
if cpus > 1:
    with Pool(cpus) as pool:
        pool.map(pasada, planes)
else:
    for p in planes:
        pasada(p)

############### CONTACTOS NATIVOS ################


def contactos_nativos(xyz, lig, prot, residuo_de, corte, tolerancia=None):
    """{residuo: [nº de sus contactos nativos presentes en cada frame de la dinámica]} de un ligando: los pares de
    átomos (lig, prot: sus índices en xyz, los pesados del ligando y de la proteína) a menos de corte Å en el frame 0
    (la partida) son los nativos, y en cada frame siguiente se cuentan los que siguen a menos de corte + tolerancia
    (TOLERANCIA_NATIVOS: un par que respira no se pierde). Solo los
    residuos (residuo_de: el de cada átomo) con algún par nativo. Lo que da nativecontacts de cpptraj con
    byresidue, resseries present y la partida de referencia: las columnas de utils.resumen_contactos"""
    if not len(lig) or not len(prot):
        return {}
    a, b = np.nonzero(distancias(xyz[0][lig], xyz[0][prot]) < corte)
    if not len(a):
        return {}
    ia, ib = np.asarray(lig)[a], np.asarray(prot)[b]
    rotura = corte + (TOLERANCIA_NATIVOS if tolerancia is None else tolerancia)
    cerca = np.linalg.norm(xyz[1:, ia, :] - xyz[1:, ib, :], axis=2) < rotura   # frames x pares nativos
    res = np.asarray(residuo_de)[ib]
    return {int(r): cerca[:, res == r].sum(axis=1).tolist() for r in sorted(set(res.tolist()))}


def nativos_ficha(resumen, conservado=CONSERVADO):
    """Los contactos nativos de la ficha, del resumen de utils.resumen_contactos (None sin ninguno en la partida):
    {"n", "frames", "q" (media, sd, error por bloques, meseta), "conservados" (cuántos están en conservado % de los
    frames o más), "residuos": [{"residuo", "ocupacion" (%), "error" (puntos), "meseta"}] de menos a más ocupación
    (los que se pierden, delante)}"""
    if not resumen or not resumen.get("q"):
        return None
    residuos = [{"residuo": r, "ocupacion": round(100.0 * o["media"], 1),
                 "error": round(100.0 * o["error"], 1) if o.get("error") is not None else None,
                 "meseta": o.get("meseta")} for r, o in resumen["ocupacion"].items() if o]
    residuos.sort(key=lambda x: (x["ocupacion"], x["residuo"]))
    return {"n": resumen["nativos"], "frames": resumen["frames"], "q": resumen["q"],
            "conservados": sum(1 for x in residuos if x["ocupacion"] >= conservado), "residuos": residuos}


def figura_contactos(ficha, residuos):
    """La figura de los contactos nativos (residuos de nativos_ficha: los que más se pierden, delante): la ocupación de
    los MAX_FILAS primeros con su error por bloques. Si hay más, el título dice cuántos dibuja y cuáles"""
    filas = residuos[:MAX_FILAS]
    fig, ax = estilo.figura(estilo.ancho_barras(len(filas)), 2.4)
    ax.bar(range(len(filas)), [x["ocupacion"] for x in filas], width=0.7, color=estilo.color(0), zorder=2,
           yerr=[x["error"] or 0.0 for x in filas],
           error_kw={"ecolor": estilo.NEGRO, "elinewidth": 0.6, "capsize": 1.5})
    ax.set_xlim(-0.6, max(len(filas), 8) - 0.4)
    estilo.linea_referencia(ax, CONSERVADO)
    ax.set_xticks(range(len(filas)))
    ax.set_xticklabels([estilo.etiqueta_residuo(x["residuo"]) for x in filas], rotation=90, fontsize=6.5)
    ax.set_ylabel("Native contact kept (% of frames)")
    ax.set_ylim(0, 100)
    estilo.rotulo(ax, f"{ficha}: native contacts"
                  + estilo.parte_dibujada(len(filas), len(residuos), "the least kept"))
    return fig


############### CADA LIGANDO ###########

estilo.aplicar()
resumen = {"referencia": os.path.basename(referencia), "de_donde": de_donde, "tramo": args.tramo, "inicio": inicio,
           "fin": fin, "stride": stride, "frames": len(globales), "aguas": args.waters, "bolsillo_A": args.pocket,
           "criterios": {"contacto": CONTACTO, "en_sitio": EN_SITIO, "nativos": args.cutoff,
                         "rotura_nativos": args.cutoff + TOLERANCIA_NATIVOS,
                         "conservado": CONSERVADO}, "ligandos": []}
tiempos = np.array([g * ns_frame for g in globales]) if ns_frame else np.arange(1, len(globales) + 1, dtype=float)


def leer_rmsd(ruta):
    return np.array(columnas_dat(ruta, 1, estricto=True)[0])


def linea_pdb(serie, nombre, resn, cadena, numero, xyz, elemento):
    nm = nombre if len(nombre) == 4 else f" {nombre:<3}"
    return (f"{'ATOM  ' if resn in nombres_proteina else 'HETATM'}{serie % 100000:5d} {nm:<4} {resn:>3.3} {cadena:1.1}"
            f"{numero % 10000:4d}    {xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}  1.00  0.00          {elemento:>2.2}")


def fichas_de_antes(antes, meta_antes, hechos, fallos, tramo, opciones, ligandos=None):
    """Con --ligand, las fichas del summary.json de antes (antes, con sus metadatos meta_antes) de los demás ligandos
    (ni hechos ni fallos): (las que se quedan, las que no, por qué no). ligandos: las fichas de los ligandos de ahora.
    La de un residuo que ya no es un ligando (una S2P de la cadena, ahora proteína: sus ficheros los borra
    quitar_restos_ligando) ni se queda ni falta. Se quedan si son del mismo tramo de la misma
    dinámica (tramo: inicio, fin, stride y frames de ahora), de la versión del método de ahora (METODOS: una de antes no
    tiene lo que añade la de ahora, los contactos nativos, y con los metadatos nuevos status ya no la daría por
    desactualizada) y con las mismas opciones (OPCIONES_FICHA de opciones, las de ahora: con otro pocket o cutoff,
    summary.json mezclaba fichas bajo los metadatos de la última)"""
    otros = [x for x in antes if x.get("ficha") not in hechos and x.get("ficha") not in fallos
             and (ligandos is None or x.get("ficha") in ligandos)]
    mismo = (meta_antes.get("inicio"), meta_antes.get("fin"), meta_antes.get("stride"),
             meta_antes.get("frames_trayectoria")) == tuple(tramo)
    if otros and not mismo:
        return [], otros, "were made on another range or another length of the run"
    if otros and (meta_antes.get("metodo") or 1) < METODOS["ligand"]:
        return [], otros, "were made with an earlier method of this analysis"
    op_antes = meta_antes.get("opciones") or {}
    distintas = [f"{k} {op_antes.get(k)}" for k in OPCIONES_FICHA if op_antes.get(k) != opciones.get(k)]
    if otros and distintas:
        return [], otros, f"were made with other options ({', '.join(distintas)})"
    return otros, [], None


# Las opciones con que se hace una ficha: las de antes se conservan con --ligand solo si son las mismas
OPCIONES_FICHA = ("pocket", "waters", "cutoff", "referencia")


def sin_rehacer(fuera, meta_antes, hechos, fallos):
    """Los ligandos con ficha descartada y sin rehacer (las de antes que no se quedan, y las que ya faltaban y no se han
    pedido ahora): status los da por desactualizados y --outdated los rehace. No los que no se pidieron nunca (un
    --ligand a propósito en una dinámica nueva) ni los que fallan (cada --outdated los relanzaría para volver a
    fallar: el job acaba con error y lo dice)"""
    ya = (meta_antes.get("opciones") or {}).get("sin_rehacer") or []
    return sorted(({x["ficha"] for x in fuera} | set(ya)) - set(hechos) - set(fallos))


def peor_atomo(c, region_top, k_lig, nombres_pesados, frames=None):
    """(nombre, Å) del átomo pesado del ligando que más se aparta de la partida en la dinámica (utils.
    atomo_que_mas_se_mueve), en el marco del bolsillo y con los átomos equivalentes por simetría emparejados, o None.
    Una pasada aparte de cpptraj sobre region.nc (pequeña: el bolsillo y el ligando, ya ajustados; el primer frame es la
    partida) con symmrmsd remap, que cambia las coordenadas de los pesados y no las de sus H: en la pasada de la región
    estropearía su química. k_lig: el residuo del ligando en region_top (desde 0). frames: los de region.nc que
    cuentan (frames_peor_atomo: la partida y los de la dinámica con el ligando en el sitio); None, todos"""
    mascara = f":{k_lig + 1}&!@H="
    salida, entrada = os.path.join(c, "ligando_remap.nc"), os.path.join(c, "remap.in")
    with open(entrada, "w") as f:
        f.write(f"parm {region_top}\ntrajin {os.path.join(c, 'region.nc')}\n"
                f"symmrmsd {mascara} first nofit remap\nstrip !({mascara})\ntrajout {salida} netcdf\nrun\nquit\n")
    if not run_cpptraj(entrada, os.path.join(c, "remap.out"), check=False) or not os.path.exists(salida):
        return None
    xyz = netcdf_variables(salida)["coordinates"]
    if len(xyz) < 2 or len(xyz[0]) != len(nombres_pesados):  # @H= (por nombre) y los pesados (por Z), distintos
        return None
    usados = range(len(xyz)) if frames is None else [f for f in frames if f < len(xyz)]
    return atomo_que_mas_se_mueve([[tuple(a) for a in xyz[f]] for f in usados], nombres_pesados)


# El átomo que más se mueve, solo con los frames con el ligando en el sitio: con los de fuera es el ligando entero el
# que se aparta (ronda 11 del cluster: el 9LI de 4DST, en el sitio el 10 % de 200 ns, daba N16 a 22 Å, como cualquier
# otro de sus átomos), y no dice qué grupo se mueve. Con menos de estos frames en el sitio (y no toda la dinámica), no
# se da
MIN_FRAMES_SITIO = 10


def frames_peor_atomo(dentro):
    """Los frames de region.nc con los que se busca el átomo que más se mueve: la partida (0) y los de la dinámica con
    el ligando en el sitio (dentro: por frame, el 0 la partida), o None si son menos de MIN_FRAMES_SITIO (o de los que
    hay, si la dinámica tiene menos) o ninguno"""
    en_sitio = [f for f in range(1, len(dentro)) if dentro[f]]
    if not en_sitio or len(en_sitio) < min(MIN_FRAMES_SITIO, len(dentro) - 1):
        return None
    return [0] + en_sitio


ELEMENTO = {1: "H", 6: "C", 7: "N", 8: "O", 9: "F", 11: "NA", 12: "MG", 15: "P", 16: "S", 17: "CL", 19: "K",
            20: "CA", 25: "MN", 26: "FE", 27: "CO", 28: "NI", 29: "CU", 30: "ZN", 35: "BR", 53: "I"}

fallos = []  # ligandos que no se pudieron hacer: el job acaba con error y no salen en los metadatos
for plan in planes:
    ficha, c = plan["ficha"], plan["carpeta"]
    nombre_top = os.path.basename(archivo_top)
    region_top = os.path.join(c, f"region.{nombre_top}")
    if not os.path.exists(region_top) or not os.path.exists(os.path.join(c, "region.nc")):
        print(f"- ERROR: cpptraj did not write the region of {ficha} (see {c}/ligand.out)")
        fallos.append(ficha)
        continue
    R = topologia.Top(region_top)
    xyz = netcdf_variables(os.path.join(c, "region.nc"))["coordinates"]
    xyz = np.asarray(xyz, dtype=float)
    orden = sorted(plan["bolsillo"] + [plan["residuo"]])
    n_soluto = len(orden)
    for o in (orden, T.orden_cpptraj(orden)):  # closest junta los residuos de una molécula no contigua
        if [R.residuos[k] for k in range(min(n_soluto, len(R.residuos)))] == [etiquetas[r - 1] for r in o]:
            orden = o
            break
    else:
        print(f"- ERROR: the region of {ficha} does not have the expected residues")
        fallos.append(ficha)
        continue
    k_lig = orden.index(plan["residuo"])
    es_proteina = [k < n_soluto and orden[k] in proteina for k in range(len(R.residuos))]
    z = np.array(R.z)
    res_de = np.array(R.residuo_de)
    es_agua = np.array([k >= n_soluto for k in res_de])
    L = np.arange(R.primeros[k_lig], R.primeros[k_lig + 1])
    LH = L[z[L] > 1]
    P = np.array([i for i in range(len(R.nombres)) if not es_agua[i] and res_de[i] != k_lig])
    PH = P[z[P] > 1]
    PROT = np.array([i for i in PH if es_proteina[res_de[i]]], dtype=int)   # los pesados de la proteína del bolsillo
    WO = np.array([i for i in range(len(R.nombres)) if es_agua[i] and R.z[i] == 8])
    LP = LH[np.isin(z[LH], (7, 8))]   # los N/O del ligando: las aguas junto a ellos van a las poses
    etiqueta = {k: etiqueta_pdb(R.residuos[k], orden[k], numeracion) for k in range(n_soluto)}
    rmsd = leer_rmsd(os.path.join(c, "rmsd.dat"))
    n_fr = xyz.shape[0]
    if n_fr != len(globales) + 1 or len(rmsd) != n_fr:
        print(f"- Warning: {ficha}: {n_fr} frames written ({len(globales) + 1} expected)")
    n_md = n_fr - 1

    contactos = []  # set de residuos que tocan el ligando en cada frame
    for f in range(n_fr):
        cerca = distancias(xyz[f][LH], xyz[f][PH]) <= CONTACTO
        contactos.append({int(res_de[PH[j]]) for j in np.nonzero(cerca.any(axis=0))[0]})

    # En el sitio, salidas y desplazamiento del centro
    sitio0 = contactos[0]
    q = np.array([len(s & sitio0) / len(sitio0) if sitio0 else 0.0 for s in contactos])
    dentro = q >= EN_SITIO
    centro0 = xyz[0][LH].mean(axis=0)
    desplaz = np.array([np.linalg.norm(xyz[f][LH].mean(axis=0) - centro0) for f in range(n_fr)])
    salidas, primera, k_f = 0, None, 1
    while k_f < n_fr:
        if not dentro[k_f]:
            j = k_f
            while j < n_fr and not dentro[j]:
                j += 1
            if j - k_f >= MIN_FUERA:
                salidas += 1
                primera = primera if primera is not None else float(tiempos[k_f - 1])
            k_f = j
        else:
            k_f += 1
    md = slice(1, n_fr)
    r_md = rmsd[md] if len(rmsd) == n_fr else rmsd[1:]
    # Los contactos nativos (los de la partida, a --cutoff Å): Q de cada frame y la ocupación de cada residuo, con su
    # error por bloques. La serie de Q, para <ficha>_time.dat y su figura
    series_nat = contactos_nativos(xyz, LH, PROT, res_de, args.cutoff) if n_md else {}
    nativos = nativos_ficha(resumen_contactos(series_nat, etiqueta))
    q_nat = (np.array([[1.0 if v > 0 else 0.0 for v in serie] for serie in series_nat.values()]).mean(axis=0)
             if nativos else None)
    rs = resumen_serie(r_md.tolist()) if len(r_md) else None
    lig_res = {
        "ficha": ficha, "nombre": plan["nombre"], "residuo": plan["residuo"],
        "bolsillo": [etiqueta[orden.index(r)] for r in plan["bolsillo"]],
        "rmsd": {"mediana": round(float(np.median(r_md)), 3), "media": round(float(r_md.mean()), 3),
                 "p25": round(float(np.percentile(r_md, 25)), 3), "p75": round(float(np.percentile(r_md, 75)), 3),
                 "menor_2": round(100.0 * float((r_md < 2.0).mean()), 1), "max": round(float(r_md.max()), 3),
                 "error": rs.get("error") if rs else None} if len(r_md) else None,
        "desplazamiento": {"mediana": round(float(np.median(desplaz[md])), 3), "max": round(float(desplaz[md].max()), 3)}
        if n_md else None,
        "en_sitio": round(100.0 * float(dentro[md].mean()), 1) if n_md else None,
        "salidas": salidas, "primera_salida_ns": round(primera, 3) if primera is not None else None,
        "contactos_partida": sorted(etiqueta[k] for k in sitio0),
        "contactos_nativos": nativos,
    }
    # el átomo que más se aparta de la partida mientras está en el sitio: qué parte del ligando se mueve (un grupo
    # expuesto, un anillo). Si casi nunca está en el sitio, no se da (y la ficha dice por qué)
    usados = frames_peor_atomo(dentro) if n_md else None
    peor = peor_atomo(c, region_top, k_lig, [R.nombres[i] for i in LH], usados) if usados else None
    if peor:
        lig_res["peor_atomo"] = {"nombre": peor[0], "rmsd": peor[1], "frames": len(usados) - 1}
        print(f"  - {ficha}: the atom that moves most from the start is {peor[0]} ({peor[1]:.2f} Å RMS over its "
              f"{len(usados) - 1} frames in the site)")
    elif n_md and not usados:
        lig_res["peor_atomo"] = {"nombre": None, "frames": int(sum(1 for f in range(1, n_fr) if dentro[f]))}
        print(f"  - {ficha}: in the site in {lig_res['peor_atomo']['frames']} frames only: no atom that moves most")
    if plan.get("lipidos_fuera"):   # los lípidos de la membrana a --pocket Å en la partida, fuera del bolsillo
        lig_res["lipidos_fuera"] = plan["lipidos_fuera"]
    resumen["ligandos"].append(lig_res)
    print(f"  - {ficha}: pose RMSD median {lig_res['rmsd']['mediana']:.2f} Å ({lig_res['rmsd']['menor_2']:.0f} % < 2 Å), "
          f"in the site {lig_res['en_sitio']:.0f} %, {salidas} exits"
          if lig_res["rmsd"] else f"  - {ficha}: no frames")
    if nativos:
        print(f"  - {ficha}: fraction of native contacts ({nativos['n']} residues within {args.cutoff:g} Å in the "
              f"start): {texto_q(nativos['q'])}, {nativos['conservados']} of them kept in >= {CONSERVADO:g} % of the "
              "frames")
    elif n_md:
        print(f"  - {ficha}: no protein residue within {args.cutoff:g} Å in the start: no native contacts")

    # Ficheros
    base = nombre_fichero(ficha)
    with open(os.path.join(scratch, f"{base}_contacts.dat"), "w") as fh:
        fh.write(f"# {ficha}: native contacts (protein residues with a heavy atom within {args.cutoff:g} A of the "
                 f"ligand in the start), % of the frames in which each one is kept (a pair is kept up to "
                 f"{args.cutoff + TOLERANCIA_NATIVOS:g} A)\n")
        fh.write("# residue  occupancy(%)  block_error(points)\n")
        for x in (nativos or {}).get("residuos") or []:
            fh.write(f"{x['residuo'].replace(' ', '_'):<14} {x['ocupacion']:7.1f} "
                     f"{x['error'] if x['error'] is not None else float('nan'):7.1f}\n")
    with open(os.path.join(scratch, f"{base}_time.dat"), "w") as fh:
        fh.write("# time_ns  rmsd_A  in_site(0/1)  site_fraction  displacement_A  native_contacts_Q\n")
        for f in range(1, n_fr):
            fh.write(f"{tiempos[f - 1]:12.4f} {rmsd[f] if f < len(rmsd) else float('nan'):8.3f} {int(dentro[f])} "
                     f"{q[f]:6.3f} {desplaz[f]:8.3f} {q_nat[f - 1] if q_nat is not None else float('nan'):6.3f}\n")
    # Poses: la partida, la de RMSD mediano y la última, con el bolsillo y las aguas junto al ligando
    if n_md:
        k_med = 1 + int(np.argmin(np.abs(r_md - np.median(r_md))))
        with open(os.path.join(scratch, f"{base}_poses.pdb"), "w") as fh:
            fh.write(f"REMARK  makep ligand card of {ficha}: MODEL 1 start ({os.path.basename(referencia)}), MODEL 2 "
                     f"median pose ({tiempos[k_med - 1]:.2f} ns, RMSD {rmsd[k_med]:.2f} A), MODEL 3 last frame\n")
            for modelo, f in enumerate((0, k_med, n_fr - 1), 1):
                fh.write(f"MODEL     {modelo:4d}\n")
                X = xyz[f]
                cerca_w = set()
                if f > 0 and len(WO) and len(LP):
                    dlw = distancias(X[LP], X[WO]) <= AGUA_POSE
                    cerca_w = {int(res_de[WO[b]]) for b in np.nonzero(dlw.any(axis=0))[0]}
                serie = 0
                for i in range(len(R.nombres)):
                    k = int(res_de[i])
                    if k >= n_soluto and k not in cerca_w:
                        continue
                    if k < n_soluto:
                        cad, num = (etiqueta[k].split()[-1].split(":") + [""])[:2] if ":" in etiqueta[k] else \
                            ("", str(orden[k]))
                        try:
                            num = int(re.sub(r"\D", "", num) or orden[k])
                        except ValueError:
                            num = orden[k]
                    else:
                        cad, num = "W", k - n_soluto + 1
                    serie += 1
                    fh.write(linea_pdb(serie, R.nombres[i], R.residuos[k], cad or " ", num, X[i],
                                       ELEMENTO.get(R.z[i], "X")) + "\n")
                fh.write("ENDMDL\n")
            fh.write("END\n")

    # Plots: la pose en el tiempo (con Q debajo) y la ocupación de los contactos nativos
    if n_md:
        if q_nat is not None:
            fig, (ax, aq) = estilo.figura(estilo.DOS_COLUMNAS, 3.4, nrows=2, sharex=True,
                                          gridspec_kw={"height_ratios": [1.6, 1.0], "hspace": 0.08})
        else:
            fig, ax = estilo.figura(estilo.DOS_COLUMNAS, 2.2)
            aq = None
        estilo.serie_temporal(ax, tiempos[:len(r_md)], r_md, 0, "pose RMSD")
        estilo.linea_referencia(ax, 2.0, "2 Å")
        fuera = ~dentro[md]
        if fuera.any():
            ax.fill_between(tiempos[:len(fuera)], 0, 1, where=fuera, transform=ax.get_xaxis_transform(),
                            color=estilo.color(1), alpha=0.15, linewidth=0, label="out of the site")
        ax.set_ylabel("Pose RMSD to the start (Å)")
        ax.set_ylim(bottom=0)
        estilo.rotulo(ax, f"{ficha}: pose in the pocket")
        if aq is not None:
            estilo.serie_temporal(aq, tiempos[:len(q_nat)], q_nat, 0)
            aq.set_ylabel("Native contacts (Q)")
            aq.set_ylim(0, 1.05)
        estilo.eje_tiempo(aq if aq is not None else ax)
        estilo.guardar(fig, os.path.join(plots, f"ligand_{base}_pose"))
    if nativos and nativos["residuos"]:
        fig = figura_contactos(ficha, nativos["residuos"])
        estilo.guardar(fig, os.path.join(plots, f"ligand_{base}_contacts"))

    for f in os.listdir(c):  # la región ya está leída
        os.remove(os.path.join(c, f))
    os.rmdir(c)

# Con --ligand, las fichas de los demás ligandos que ya había (si son del mismo tramo de la misma dinámica): antes
# se copiaba un summary.json solo con los rehechos y las de los demás desaparecían del report y de compare
hechos = {x["ficha"] for x in resumen["ligandos"]}
opciones_ficha = {"pocket": args.pocket, "waters": args.waters, "cutoff": args.cutoff,
                  "referencia": os.path.basename(referencia)}
faltan = []  # sin --ligand se han pedido todos
if args.ligando:
    try:
        with open(os.path.join(RESULTADOS, "summary.json")) as f:
            antes = json.load(f).get("ligandos") or []
    except (OSError, ValueError, AttributeError):
        antes = []
    meta_antes = leer_meta(RESULTADOS) or {}
    quedan, fuera, motivo = fichas_de_antes(antes, meta_antes, hechos, fallos, (inicio, fin, stride, total),
                                            opciones_ficha, set(fichas.values()))
    faltan = sin_rehacer(fuera, meta_antes, hechos, fallos)
    if quedan:
        resumen["ligandos"] = sorted(resumen["ligandos"] + quedan, key=lambda x: x.get("residuo") or 0)
        print(f"- Kept the cards of {', '.join(x['ficha'] for x in quedan)} (same range of the same run)")
    if fuera:
        print(f"- The cards of {', '.join(x['ficha'] for x in fuera)} {motivo}: they are dropped (makep submit-ligand "
              "without --ligand redoes all of them)")

with open(os.path.join(scratch, "summary.json"), "w") as f:
    json.dump(resumen, f, indent=1)

descripcion = f"{len(trozos)} chunks ({trozos[0]} ... {trozos[-1]})" if len(trozos) > 1 else trozos[0]
guardar_meta(scratch, "ligand", descripcion, inicio, fin, stride, ns_frame,
             dict(opciones_ficha, tramo=args.tramo, ligandos=[x["ficha"] for x in resumen["ligandos"]],
                  sin_rehacer=faltan,  # las descartadas y sin rehacer: status dice cuáles faltan
                  fuera_de_sitio=fuera_de_sitio),  # sin ficha: ningún residuo de proteína cerca en la referencia
             frames_trayectoria=total)

print(f"- Results in {RESULTADOS}/ and plots in {PLOTS}/")
if fallos:
    print(f"- ERROR: no card for {', '.join(fallos)} (see the messages above)")
    ap.log_elapsed()
    rc = salida_job(len(hechos), len(fallos), scratch)
    if rc == RC_PARCIAL:  # las fichas de los demás están completas: se copian. Lo que quedó de los que no, aparte
        apartar_fallidos(scratch, [os.path.basename(p["carpeta"]) for p in planes if p["ficha"] in fallos])
    sys.exit(rc)
# con todo ya escrito y sin fallos (si no, no borra nada), lo que dejó uno de antes con un residuo de la cadena como
# ligando
ap.quitar_restos_ligando("ligand_results/{f}_*", "plots_ligand/ligand_{f}_*")
print("")
print("THE ANALYSIS HAS FINISHED")
ap.log_elapsed()
