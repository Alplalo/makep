# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Bolsillos a lo largo de la dinámica con mdpocket (fpocket 4: Le Guilloux et al., BMC Bioinformatics 2009;
Schmidtke et al., Bioinformatics 2011).

fpocket busca en cada frame las esferas alfa (esferas vacías que tocan 4 átomos) y las junta en bolsillos.
mdpocket lo hace en todos los frames y cuenta, en una rejilla de 1 Å, en qué fracción de frames hay un bolsillo en
cada punto (freq.dx, de 0 a 1) y cuántas esferas hay a su alrededor de media (dens.dx). Aquí:

1. cpptraj saca de la *mdfull.nc (ya alineada) la proteína y, con --ligands keep (por defecto), los ligandos, sin
   agua, iones ni lípidos, y además los átomos pesados de los ligandos y de los lípidos (para decir qué llena o toca
   cada bolsillo durante la dinámica).
2. mdpocket en trozos de frames en paralelo, todos empezando por el primer frame (la rejilla sale del primer frame
   de la trayectoria): la suma de los trozos menos las copias de ese frame da lo mismo que una sola pasada
   (comprobado: 0,00025 de diferencia, el redondeo a 3 decimales del .dx).
3. Bolsillo = cada región conexa (vecinos por cara) de puntos con frecuencia >= --frequency (50 %), de al menos
   MIN_PUNTOS puntos, de mayor a menor volumen.
4. Los --pockets mayores (ninguno por defecto con mdpocket: es el paso lento, ~6 veces la primera pasada por
   bolsillo) se siguen frame a frame (mdpocket con el bolsillo elegido, -w): volumen (el de fpocket, por
   Monte Carlo), superficie polar y apolar, número de esferas, hidrofobicidad y sus esferas alfa en cada frame (los
   átomos pesados que tocan una esfera a su radio lo forman: -> la fracción de frames de cada residuo; el
   mdpocket_atoms.pdb de mdpocket no vale, son siempre los mismos átomos). Abierto = con alguna esfera en esa región.
5. Los sitios de --site (residuos y/o ligandos, sitio_comun.resolver_sitio): los puntos que son bolsillo en algún frame a
   <= CERCA_SITIO Å de al menos la mitad de sus residuos, seguidos frame a frame como los bolsillos aunque no sean de
   los mayores, con la parte de cada bolsillo que cae en ellos.
6. Qué hay en cada bolsillo y sitio: la fracción de sus puntos a <= DENTRO Å (lo llena) y a <= CONTACTO Å (lo toca) de
   los átomos pesados de cada ligando y de los lípidos, de media en todos los frames.

mdpocket tiene dos fallos que aquí se evitan: copia cada argumento de la línea de órdenes en 8 bytes (con más de 7
letras, el nombre del programa incluido, corrompe la memoria y se cae al empezar) y con una trayectoria NetCDF se
cae al leer el primer frame. Se llama con argumentos cortos desde una carpeta por trozo y con DCD.

Con --engine makep (motor_bolsillos.py), los pasos 2 y 4 los hace el motor de makep en
vez de mdpocket: en una rejilla global de 0,5 Å, cada frame da el espacio que alcanza una sonda de 1,4 Å y, como
bolsillo, lo que no alcanza una de 3 Å desde fuera; se siguen todos los bolsillos, con el hueco accesible en su
región como volumen por frame y cómo es en cada frame (la superficie que da a él y su parte apolar, la carga, la
profundidad, las bocas, la forma y el enterramiento). Lo demás (regiones, sitios, ocupación, mitades, curvas,
ficheros) es lo mismo.

Membrana: sin los lípidos (--lipids content, por defecto), los surcos de la proteína que dan a la membrana salen como
bolsillos, y la ocupación por los lípidos dice cuánto de cada bolsillo llenan en la dinámica. Con --lipids wall
los lípidos se quedan en lo que ven mdpocket y el motor, como pared: esos surcos no son bolsillos, y la ocupación dice
cuánto toca cada bolsillo los lípidos.

Resultados en pockets_results/: pockets.pdb (los puntos de cada bolsillo: número de residuo = número de bolsillo,
B = % de frames), reference.pdb (el primer frame que ve mdpocket), pockets.pml (para PyMOL), pocket_<n>.dat (cada
bolsillo seguido, frame a frame), sites.pdb y site_<nombre>.dat (los de --site), residues.dat, summary.json,
metadatos y mdpocket/: los ficheros de mdpocket (mdpout_*, sus nombres por defecto) como los dejaría una pasada sobre
todos los frames (las rejillas, sus iso, la densidad por átomo y, en una carpeta por bolsillo y sitio seguido, sus
descriptores, esferas y átomos por frame) y un README.txt. Plots en plots_pockets/.
"""

import argparse
import gzip
import json
import math
import os
import re
import shutil
import struct
import subprocess
import sys
import textwrap
from concurrent.futures import ThreadPoolExecutor

import estilo
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

from analisis import AnalisisAP, DEFAULT_STRIP_MASK, MEMBRANE_RESIDUES, config
from utils import (stride_max_frames, run_cpptraj, netcdf_variables, indices_to_cpptraj_mask, guardar_meta,
                   AYUDA_TRAMO, resumen_serie, fichas_ligandos, numeracion_proyecto,
                   primer_atomo_residuos, numeros_atomicos, requested_cpus_from_env,
                   clave_pdb, etiqueta_pdb, con_membrana, carpeta_build, bolsillos_de_ligandos, soltar_cpus,
                   sha256_fichero, _seccion_top, replica_y_condicion)
from sitio_comun import (AYUDA_SITIO, resolver_sitio, AYUDA_SITIO_PUNTOS, AYUDA_SITIO_DESDE, leer_sitio_puntos,
                         puntos_pdb)
from sistema_utils import ligandos_no_montados
import sitio_puntos as spt
import ca_pdb

MAX_FRAMES = 1000

parser = argparse.ArgumentParser(description="Pockets along the trajectory with mdpocket (fpocket)")
parser.add_argument("--range", "--tramo", dest="tramo", default="all", help=AYUDA_TRAMO + " (default: all)")
parser.add_argument("--stride", type=int, default=None,
                    help="One frame out of N (default: the smallest that keeps --max-frames frames)")
parser.add_argument("--max-frames", type=int, default=MAX_FRAMES,
                    help=f"At most this many frames: above it the stride goes up (default: {MAX_FRAMES}, 0 = no limit)")
parser.add_argument("--frequency", type=float, default=50.0,
                    help="A grid point is part of a pocket if it is in a pocket in at least this %% of the frames "
                         "(default: 50)")
parser.add_argument("--pockets", type=int, default=None,
                    help="Pockets followed frame by frame, the largest ones and the pocket of each ligand: volume and "
                         "lining residues. With mdpocket the default is 0, none (only the map of pockets and the "
                         "--site): following is the slow step. With --engine makep any number but 0 follows all of "
                         "them, by default too")
parser.add_argument("--ligands", choices=["keep", "remove"], default="keep",
                    help="keep: the ligands are part of the structure (default). remove: their sites become pockets too")
parser.add_argument("--site", nargs="+", action="append", default=[], help=AYUDA_SITIO.replace("%", "%%"))
parser.add_argument("--site-points", nargs="+", action="append", default=[],
                    help=AYUDA_SITIO_PUNTOS.replace("%", "%%"))
parser.add_argument("--site-from", default=None, help=AYUDA_SITIO_DESDE.replace("%", "%%"))
parser.add_argument("--lipids", choices=["content", "wall"], default="content",
                    help="content: the lipids are removed and the report says how much of each pocket they fill "
                         "(default). wall: they stay as part of the structure, so the grooves that face the "
                         "membrane are not pockets")
parser.add_argument("--engine", choices=["mdpocket", "makep"], default="mdpocket",
                    help="mdpocket (fpocket 4, default) or makep (the grid engine of makep: the volume a 1.4 Å probe "
                         "reaches, 0.5 Å grid, every pocket followed)")
# Los bolsillos que se siguen sin --pockets: con mdpocket ninguno (seguir es el paso lento, ~6
# veces la primera pasada por bolsillo, 4,7 s por frame y bolsillo en el dímero de 9MQY; se piden con --pockets N o un
# sitio con --site). Con el motor de makep, todos (cualquier número que no sea 0; medir una región, milisegundos
# por frame)
BOLSILLOS_DEFECTO = {"mdpocket": 0, "makep": 5}
# Los valores del motor de makep (por defecto, los de motor_bolsillos.py: configurar): opción -> su nombre allí
VALORES_MOTOR = {"grid_step": "paso", "probe": "sonda", "large_probe": "sonda_grande", "trim": "recorte",
                 "min_frame_volume": "min_vol_frame", "min_pocket_volume": "min_vol_bolsillo",
                 "expanded_frequency": "frecuencia_ampliada", "open_volume": "abre", "close_volume": "cierra"}
for _opcion in VALORES_MOTOR:
    parser.add_argument("--" + _opcion.replace("_", "-"), type=float, default=None,
                        help="With --engine makep: one of its values (makep submit-pockets -h)")
args = parser.parse_args()
args.site = [x for grupo in args.site for x in grupo]
args.site_points = [x for grupo in args.site_points for x in grupo]
MOTOR = args.engine  # el que busca los bolsillos en cada frame: mdpocket o el de makep (motor_bolsillos.py)
if args.pockets is None:
    args.pockets = BOLSILLOS_DEFECTO[MOTOR]
valores_motor = {VALORES_MOTOR[k]: getattr(args, k) / (100.0 if k == "expanded_frequency" else 1.0)
                 for k in VALORES_MOTOR if getattr(args, k) is not None}
if args.stride is not None and args.stride < 1:
    print("- ERROR: --stride must be >= 1")
    sys.exit(1)
if args.max_frames < 0 or args.pockets < 0 or not 0 < args.frequency <= 100:
    print("- ERROR: --max-frames and --pockets must be >= 0 and --frequency between 0 and 100")
    sys.exit(1)
if valores_motor and MOTOR == "mdpocket":
    print(f"- Warning: {', '.join('--' + k.replace('_', '-') for k in VALORES_MOTOR if getattr(args, k) is not None)}"
          " only change the makep engine (--engine makep): not used with mdpocket")
if MOTOR == "makep" and (args.expanded_frequency or 0) > args.frequency:
    print(f"- ERROR: --expanded-frequency ({args.expanded_frequency:g} %) can not be above --frequency "
          f"({args.frequency:g} %)")
    sys.exit(1)

ap = AnalisisAP()

print(" -------------------------")
print("|  POCKETS (MDPOCKET)     |" if MOTOR == "mdpocket" else "|  POCKETS (MAKEP ENGINE) |")
print(" -------------------------")
print("")

RESULTADOS = "pockets_results"
PLOTS = "plots_pockets"
MIN_PUNTOS = 10              # puntos de la rejilla (Å³ con 1 Å) de un bolsillo, como mínimo
MIN_FRAMES_TROZO = 20        # frames de cada trozo de mdpocket como mínimo (cada uno repite el primer frame)
MIN_FRAMES_MITAD = 2         # frames de cada mitad como mínimo para el mapa por mitades (con menos, un trozo)
CERCA_RESIDUO = 4.0          # Å: residuos de un bolsillo que no se sigue (átomos pesados del primer frame)
DENTRO = 2.0                 # Å: un punto del bolsillo con un átomo de un ligando o un lípido a esta distancia: lleno
# (el corte de "toca el ligando" de la partida, 4,0 Å; el del sitio en la dinámica, 4,5 Å)
CONTACTO = 4.0               # Å: ... a esta distancia: lo toca
MIN_CONTACTO = 0.10          # fracción de los puntos que toca un ligando (o los lípidos) para nombrarlo
MIN_RESIDUO = 0.30           # fracción de los frames con el bolsillo abierto en que un residuo lo forma (para listarlo)
CERCA_SITIO = 6.0            # Å: los puntos de un --site, a esta distancia de al menos la mitad de sus residuos (el
                             # radio de las esferas alfa llega a 6,2 Å: hasta ahí llega el hueco que forman)
SITIO_FREQ = 0.02            # ... y bolsillo en al menos este % de los frames (y en uno): un sitio que casi nunca se
                             # abre también se sigue
SITIO_FRAMES = 0.10          # ... y cerca de esos residuos en al menos esta parte de los frames (decisión del usuario:
                             # con su posición media, un ligando que va y viene entre dos sitios hacía el sitio en
                             # medio, donde no está nunca)
MAX_RESIDUOS_MAPA = 60       # columnas del mapa de residuos
MDPOCKET = (os.environ.get("MAKEP_MDPOCKET")
            or os.path.join(os.path.expandvars(config.FPOCKET_ENV), "bin", "mdpocket"))

if MOTOR == "mdpocket":
    if not (os.path.isfile(MDPOCKET) and os.access(MDPOCKET, os.X_OK)):
        print(f"- ERROR: mdpocket not found at {MDPOCKET} (fpocket_env in [software] of the site profile, "
              "or MAKEP_MDPOCKET)")
        sys.exit(1)

############### TOP, QUÉ SE QUEDA Y TRAMO ################

archivo_top = ap.busca_top_fulltraj(DEFAULT_STRIP_MASK)
etiquetas_res = ap.leer_top(archivo_top)
_, ligandos, nombres_lig, nombres, proteina = ap.clasificar_residuos(etiquetas_res, ranges=[], top=archivo_top)
if not proteina:
    print("- No protein residues found.")
    sys.exit(1)
membrana = [r for r, n in nombres.items() if n in MEMBRANE_RESIDUES] \
    if con_membrana(list(nombres.values()), MEMBRANE_RESIDUES) else []
primeros = primer_atomo_residuos(archivo_top)
z_atomo = numeros_atomicos(archivo_top)
numeracion = numeracion_proyecto()


def atomos(residuos):
    return [a for r in residuos for a in range(primeros[r - 1], primeros[r])]


def pesados(residuos):
    return [a for a in atomos(residuos) if z_atomo[a] > 1]


def clave(r):
    """'A:45' (el número del PDB del build, utils.clave_pdb) o None"""
    return clave_pdb(r, nombres[r], numeracion)


def etiqueta_residuo(r):
    """'LYS A:45' (el número del PDB del build) o 'LYS45' (el del top)"""
    return etiqueta_pdb(nombres[r], r, numeracion)


def etiqueta_corta(r, con_cadena):
    """'LYS45' o 'A:LYS45' (marcas de las figuras), con el número del PDB si se sabe"""
    if not clave(r):
        return f"{nombres[r]}{r}"
    cadena, numero = clave(r).split(":", 1)
    return f"{cadena}:{nombres[r]}{numero}" if con_cadena else f"{nombres[r]}{numero}"


# Los --site: cada residuo de proteína y cada ligando, un grupo (sitio_comun.resolver_sitio, lo mismo que en el portal)
pedidos = []
nombres_sitio = set()
for texto in args.site:
    try:
        nombre, grupos_sitio = resolver_sitio(texto, etiquetas_res, list(zip(ligandos, nombres_lig)),
                                              set(proteina) | set(ligandos), numeracion)
    except ValueError as e:
        print(f"- ERROR: --site {texto}: {e}")
        sys.exit(1)
    nombre = nombre or texto
    base, k = nombre, 2
    while nombre in nombres_sitio:
        nombre, k = f"{base}_{k}", k + 1
    nombres_sitio.add(nombre)
    pedidos.append({"texto": texto, "nombre": nombre, "grupos": grupos_sitio})

# Los --site-points: un sitio por los puntos de un PDB (sitio_puntos.py); con --site-from, en el marco de esa estructura
pedidos_puntos = []
for texto in args.site_points:
    try:
        nombre, ruta = leer_sitio_puntos(texto)
        xyz_pedido = np.array(puntos_pdb(ruta), float)
    except ValueError as e:
        print(f"- ERROR: --site-points {texto}: {e}")
        sys.exit(1)
    base, k = nombre, 2
    while nombre in nombres_sitio:
        nombre, k = f"{base}_{k}", k + 1
    nombres_sitio.add(nombre)
    pedidos_puntos.append({"texto": texto, "nombre": nombre, "fichero": ruta, "xyz": xyz_pedido})
if args.site_from and not pedidos_puntos:
    print("- Warning: --site-from without --site-points: not used")


def lo_que_queda(proteina, ligandos, membrana, con_ligandos, lipidos):
    """Lo que ven mdpocket y el motor: la proteína, los ligandos con --ligands keep y los lípidos con --lipids wall
    (como pared, los surcos que dan a la membrana no son bolsillos) -> (residuos, si los lípidos son pared,
    lo que se quita: para el log, el report y el README)"""
    pared = bool(membrana) and lipidos == "wall"
    quedan = sorted(proteina + (ligandos if con_ligandos else []) + (membrana if pared else []))
    quitado = ["water", "ions"] + (["lipids"] if membrana and not pared else []) + ([] if con_ligandos else ["ligands"])
    return quedan, pared, quitado


con_ligandos = args.ligands == "keep"
quedan_res, lipidos_pared, quitado = lo_que_queda(proteina, ligandos, membrana, con_ligandos, args.lipids)
quedan = atomos(quedan_res)
# Grupos que se miran en cada bolsillo: cada ligando (su ficha: FAD, NAD#2...) y los lípidos juntos
grupos = []
for r, ficha in zip(ligandos, fichas_ligandos(list(zip(ligandos, nombres_lig)))):
    grupos.append({"grupo": ficha, "pdb": clave(r), "quitado": not con_ligandos,
                   "atomos": pesados([r])})
if membrana:
    grupos.append({"grupo": "lipids", "pdb": None, "quitado": not lipidos_pared, "atomos": pesados(membrana)})
grupos = [g for g in grupos if g["atomos"]]
print(f"- {'mdpocket' if MOTOR == 'mdpocket' else 'The engine'} sees {len(proteina)} protein residues"
      + (f" and {len(ligandos)} ligands" if con_ligandos and ligandos else "")
      + (f" and {len(membrana)} lipid residues" if lipidos_pared else "")
      + f" ({len(quedan)} atoms). Removed: {', '.join(quitado)}")
if membrana and lipidos_pared:
    print(f"- The {len(membrana)} membrane residues are part of the structure (--lipids wall): grooves that face the "
          "membrane are not pockets")
elif membrana:
    print(f"- {len(membrana)} membrane residues removed: grooves that face the membrane will look like pockets "
          "(see how much of each pocket the lipids fill, or --lipids wall)")
elif args.lipids == "wall":
    print("- --lipids wall: no membrane in this system")

archivo_full = ap.busca_fulltraj()
n_total, inicio, fin, tiempo_por_frame = ap.tramo_completa(archivo_full, args.tramo)
stride = stride_max_frames(inicio, fin, args.stride, args.max_frames, subir=True)
if stride != (args.stride or 1):
    print(f"- {math.ceil((fin - inicio + 1) / (args.stride or 1))} frames with stride {args.stride or 1}: more than "
          f"--max-frames {args.max_frames}, stride {stride}")
print(f"- {archivo_full}: {n_total} frames. Range {args.tramo}: frames {inicio}-{fin}, one out of {stride}")

scratch = os.path.join(ap.scratch_dir, RESULTADOS)
plots = os.path.join(ap.scratch_dir, PLOTS)
trabajo = os.path.join(ap.scratch_dir, "pockets_work")
for d in (scratch, plots):
    os.makedirs(d, exist_ok=True)
shutil.rmtree(trabajo, ignore_errors=True)
os.makedirs(trabajo)

############ CPPTRAJ: LO QUE VE MDPOCKET Y LOS ÁTOMOS QUE SE MIRAN EN LOS BOLSILLOS ###########

otros_res = sorted(set(ligandos + membrana) - set(quedan_res))
seleccion = sorted(set(quedan) | {a for g in grupos for a in g["atomos"]})
mascara = f"(:{indices_to_cpptraj_mask(quedan_res)})"
if otros_res:  # los átomos pesados de lo que mdpocket no ve (lípidos, ligandos con --ligands remove)
    mascara = f"({mascara}|((:{indices_to_cpptraj_mask(otros_res)})&!@/H))"
archivo_sel = os.path.join(trabajo, "sel.nc")
archivo_pdb = os.path.join(trabajo, "top.pdb")
print("- Extracting the frames with cpptraj...")
for nombre, lineas in (("frames", [f"trajin {archivo_full} {inicio} {fin} {stride}", f"strip !{mascara}",
                                   f"trajout {archivo_sel} netcdf"]),
                       ("pdb", [f"trajin {archivo_full} {inicio} {inicio}",
                                f"strip !(:{indices_to_cpptraj_mask(quedan_res)})", f"trajout {archivo_pdb} pdb"])):
    entrada = os.path.join(trabajo, f"{nombre}.in")
    with open(entrada, "w") as f:
        f.write("\n".join([f"parm {archivo_top}"] + lineas + ["run", "quit"]) + "\n")
    run_cpptraj(entrada, os.path.join(trabajo, f"{nombre}.out"))
coords = netcdf_variables(archivo_sel)["coordinates"]
n_frames = coords.shape[0]
if coords.shape[1] != len(seleccion):
    print(f"- ERROR: cpptraj wrote {coords.shape[1]} atoms, {len(seleccion)} expected")
    sys.exit(1)
posicion = {a: i for i, a in enumerate(seleccion)}
idx_quedan = np.array([posicion[a] for a in quedan])
for g in grupos:
    g["idx"] = np.array([posicion[a] for a in g["atomos"]])
tiempos = np.array([(inicio + i * stride) * tiempo_por_frame for i in range(n_frames)])

n_pdb = sum(1 for l in open(archivo_pdb) if l.startswith(("ATOM", "HETATM")))
if n_pdb != len(quedan):
    print(f"- ERROR: {archivo_pdb} has {n_pdb} atoms, {len(quedan)} expected")
    sys.exit(1)
# Los puntos de --site-points, en el marco de la completa: superpuestos desde --site-from por los Cα comunes (sobre su
# posición media en la completa) y, con o sin él, junto a la proteína (si no, están en otro marco). Antes de mdpocket
ajuste_puntos = None
if pedidos_puntos:
    nombres_at = _seccion_top(archivo_top, "ATOM_NAME", 4)
    ca_prot = [(r, a) for r in proteina for a in range(primeros[r - 1], primeros[r]) if nombres_at[a].strip() == "CA"]
    if args.site_from:
        muestra_ca = np.unique(np.linspace(0, n_frames - 1, min(n_frames, 50)).round().astype(int))
        ca_media = np.mean([np.asarray(coords[f], float)[[posicion[a] for _, a in ca_prot]] for f in muestra_ca],
                           axis=0)
        claves_pdb = [ca_pdb.cadena_numero(clave(r), r, "A") + (nombres[r],) for r, _ in ca_prot]
        ajuste_puntos, motivo = spt.ajuste(args.site_from, claves_pdb, [("", r, "", nombres[r]) for r, _ in ca_prot],
                                           ca_media)
        if motivo:
            print(f"- ERROR: --site-from: {motivo}")
            sys.exit(1)
        for pd in pedidos_puntos:
            pd["xyz"] = spt.mover(pd["xyz"], ajuste_puntos)
        print(f"- --site-from {args.site_from}: superposed on the full trajectory by {ajuste_puntos['ca']} CA "
              f"(numbering of the {ajuste_puntos['numeracion']}), RMSD {ajuste_puntos['rmsd']:.2f} Å: the points of "
              "--site-points move with it")
    xyz_prot0 = np.asarray(coords[0], float)[[posicion[a] for a in pesados(proteina)]]
    for pd in pedidos_puntos:
        cerca = spt.cerca_de_proteina(pd["xyz"], xyz_prot0, CERCA_SITIO)
        if cerca < spt.MIN_CERCA:
            print(f"- ERROR: --site-points {pd['texto']}: {100 * cerca:.0f} % of its {len(pd['xyz'])} points are "
                  f"within {CERCA_SITIO:g} Å of the protein in the first frame of the full trajectory: they are in "
                  "another frame. "
                  + ("Is --site-from the structure on which they were chosen?" if args.site_from else
                     "Give --site-from, the structure on which they were chosen (it is superposed on the full "
                     "trajectory and the points move with it)"))
            sys.exit(1)

# Índice entre los que ve mdpocket -> residuo del top
residuo_de = np.repeat(np.array(quedan_res), [primeros[r] - primeros[r - 1] for r in quedan_res])
es_proteina = np.isin(residuo_de, proteina)
pesado_quedan = np.array([z_atomo[a] > 1 for a in quedan])


############ MDPOCKET EN TROZOS ###########

def escribir_dcd(ruta, frames):
    """DCD de CHARMM (como lo lee el dcdplugin de mdpocket) con los átomos que ve mdpocket de esos frames"""
    n = len(idx_quedan)

    def registro(f, datos):
        f.write(struct.pack("<i", len(datos)))
        f.write(datos)
        f.write(struct.pack("<i", len(datos)))

    with open(ruta, "wb") as f:
        registro(f, b"CORD" + struct.pack("<9i", len(frames), 0, 1, len(frames), 0, 0, 0, 0, 0)
                 + struct.pack("<f", 1.0) + struct.pack("<10i", 0, 0, 0, 0, 0, 0, 0, 0, 0, 24))
        registro(f, struct.pack("<i", 1) + b"makep pockets".ljust(80))
        registro(f, struct.pack("<i", n))
        for i in frames:
            xyz = np.asarray(coords[i])[idx_quedan]
            for k in range(3):
                registro(f, np.ascontiguousarray(xyz[:, k], dtype="<f4").tobytes())


def mdpocket(carpeta, extra=()):
    """mdpocket con argumentos de 7 letras o menos (si no, se cae: ver arriba) -> código de salida"""
    with open(os.path.join(carpeta, "mdpocket.log"), "w") as log:
        r = subprocess.run(["mdp", "-t", "t.dcd", "-O", "dcd", "-f", "top.pdb", "-o", "m"] + list(extra),
                           executable=MDPOCKET, cwd=carpeta, stdout=log, stderr=subprocess.STDOUT)
    return r.returncode


def comprobar(carpeta, fichero):
    if not os.path.isfile(os.path.join(carpeta, fichero)) or os.path.getsize(os.path.join(carpeta, fichero)) == 0:
        print(f"- ERROR: mdpocket did not write {fichero} in {carpeta}. Its log:")
        with open(os.path.join(carpeta, "mdpocket.log"), errors="replace") as f:
            print("".join(f.readlines()[-15:]).replace("<mdpocket>", "\n<mdpocket>").strip()[-2000:])
        sys.exit(1)


cpus = requested_cpus_from_env()
if MOTOR == "mdpocket":
    k_trozos = max(1, min(cpus, n_frames // MIN_FRAMES_TROZO))
    # Un número par de trozos: los de la primera mitad de la dinámica y los de la segunda dan el mapa de cada mitad sin
    # volver a correr mdpocket (si un bolsillo está en el mismo sitio en las dos, mapa_por_mitades)
    if n_frames >= 2 * MIN_FRAMES_MITAD:
        k_trozos = max(2, k_trozos - k_trozos % 2)
    partes = [list(p) for p in np.array_split(np.arange(n_frames), k_trozos)]
    trozos = [p if i == 0 else [0] + p for i, p in enumerate(partes)]  # todos empiezan por el primer frame
    if k_trozos > 1:
        trozos.append([0])  # el primer frame solo: se resta k - 1 veces
    carpetas = []
    for i, frames in enumerate(trozos):
        c = os.path.join(trabajo, f"c{i:02d}")
        os.makedirs(c)
        escribir_dcd(os.path.join(c, "t.dcd"), frames)
        os.symlink(archivo_pdb, os.path.join(c, "top.pdb"))
        carpetas.append(c)
    print(f"- mdpocket on {n_frames} frames ({k_trozos} part{'s' if k_trozos > 1 else ''} with {cpus} CPUs)...")
    with ThreadPoolExecutor(max_workers=cpus) as ex:
        list(ex.map(mdpocket, carpetas))
    for c in carpetas:
        comprobar(c, "m_freq.dx")


def leer_dx(ruta):
    """.dx de mdpocket -> (cabecera, forma, origen, paso, valores)"""
    with open(ruta) as f:
        lineas = f.readlines()
    i = next(k for k, l in enumerate(lineas) if l.startswith("object 3"))
    cabecera = lineas[:i + 1]
    forma = origen = None
    pasos = []
    for l in cabecera:
        p = l.split()
        if l.startswith("object 1"):
            forma = tuple(int(x) for x in p[-3:])
        elif l.startswith("origin"):
            origen = np.array([float(x) for x in p[1:4]])
        elif l.startswith("delta"):
            pasos.append(float(p[1 + len(pasos)]))
    valores = np.array("".join(lineas[i + 1:]).split(), dtype=float)
    if forma is None or valores.size != forma[0] * forma[1] * forma[2]:
        raise ValueError(f"{ruta}: unexpected grid")
    return cabecera, forma, origen, np.array(pasos), valores


def escribir_dx(ruta, cabecera, valores, nota):
    """Como write_md_grid de mdpocket: tres valores por línea con "%.3f " y sin salto de línea al final"""
    with open(ruta, "w") as f:
        f.writelines(l for l in cabecera if l.startswith("#"))
        f.write(f"# makep: {nota}\n")
        f.writelines(l for l in cabecera if not l.startswith("#"))
        n3 = valores.size // 3 * 3
        filas = valores[:n3].reshape(-1, 3)
        resto = valores[n3:] if valores.size > n3 else filas[-1]
        np.savetxt(f, filas if valores.size > n3 else filas[:-1], fmt="%.3f %.3f %.3f ")
        f.write("".join(f"{v:.3f} " for v in resto))


if MOTOR == "mdpocket":
    rejillas, cabeceras, primer_trozo = {}, {}, {}
    mitades, n_mitad = None, None
    for nombre in ("freq", "dens"):
        leidas = [leer_dx(os.path.join(c, f"m_{nombre}.dx")) for c in carpetas]
        cab, forma, origen, paso = leidas[0][:4]
        if any(x[1] != forma or np.abs(x[2] - origen).max() > 1e-6 for x in leidas):
            print("- ERROR: the parts of mdpocket gave different grids (the first frame should fix it)")
            sys.exit(1)
        if k_trozos == 1:
            valores = leidas[0][4]
        else:
            # Cada trozo da cuentas / sus frames con 3 decimales, y las cuentas son enteras (frames con un bolsillo en
            # el punto, centros de esferas alrededor): con menos de 1000 frames por trozo se recuperan exactas
            exactas = max(len(t) for t in trozos) < 1000
            cuentas = [np.rint(x[4] * len(t)) if exactas else x[4] * len(t) for x, t in zip(leidas, trozos)]
            valores = np.clip((sum(cuentas[:k_trozos]) - (k_trozos - 1) * cuentas[-1]) / n_frames, 0, None)
            if nombre == "freq":
                # cada mitad: sus trozos, sin el primer frame repetido en los que no son el primero de la dinámica
                h = k_trozos // 2
                n_mitad = [sum(len(p) for p in partes[:h]), sum(len(p) for p in partes[h:])]
                mitades = [np.clip((sum(cuentas[:h]) - (h - 1) * cuentas[-1]) / n_mitad[0], 0, None).reshape(forma),
                           np.clip((sum(cuentas[h:k_trozos]) - (k_trozos - h) * cuentas[-1]) / n_mitad[1], 0,
                                   None).reshape(forma)]
        rejillas[nombre] = valores.reshape(forma)
        cabeceras[nombre] = cab
        primer_trozo[nombre] = leidas[0][4].reshape(forma)
    freq = rejillas["freq"]
    origen, paso = leidas[0][2], leidas[0][3]
    # El origen del .dx va con 2 decimales: el de verdad, de una iso de mdpocket si tiene algún punto (sus puntos son
    # origen + i·paso con 3 decimales)
    for iso in [os.path.join(c, f"m_{x}") for c in carpetas for x in ("freq_iso_0_5.pdb", "dens_iso_8.pdb")]:
        linea = next((l for l in open(iso) if l.startswith("ATOM")), None) if os.path.isfile(iso) else None
        if linea:
            p = np.array([float(linea[30:38]), float(linea[38:46]), float(linea[46:54])])
            origen = p - np.round((p - origen) / paso) * paso
            break

############ EL MOTOR DE MAKEP (--engine makep) ###########

# En cada frame, las máscaras de motor_bolsillos (accesible a la sonda, bolsillo, disolvente) sobre una rejilla global
# de 0,5 Å, en trozos de frames en paralelo (procesos con fork: el guion no se vuelve a ejecutar en cada uno). Se
# guardan empaquetadas (~50 KB por frame en KRAS) para medir después cada región sin repetir la geometría
if MOTOR == "makep":
    import motor_bolsillos as mb
    from concurrent.futures import ProcessPoolExecutor
    import multiprocessing
    try:  # los valores del motor de las opciones (los demás, los de por defecto); los procesos con fork los heredan
        mb.configurar(**valores_motor)
    except ValueError as e:
        print(f"- ERROR: {e}")
        sys.exit(1)
    if valores_motor:
        print(f"- Values of the engine changed from the defaults: "
              + ", ".join(f"--{k.replace('_', '-')} {getattr(args, k):g}" for k in VALORES_MOTOR
                          if getattr(args, k) is not None))
    radios_q, sin_radio = mb.radios_de([z_atomo[a] for a in quedan])
    if sin_radio:
        print(f"- Warning: elements without a radius of Bondi ({', '.join(str(z) for z in sin_radio)}): "
              f"{mb.RADIO_DESCONOCIDO:g} Å")
    # la caja de la proteína y los ligandos (con --lipids wall, los lípidos de fuera de ella no hacen falta)
    idx_caja = idx_quedan[~np.isin(residuo_de, membrana)]
    cajas = np.array([[np.asarray(coords[f])[idx_caja].min(axis=0), np.asarray(coords[f])[idx_caja].max(axis=0)]
                      for f in range(n_frames)], dtype=float)
    origen, paso, forma = mb.rejilla(cajas[:, 0].min(axis=0), cajas[:, 1].max(axis=0))
    k_trozos = max(1, min(cpus, n_frames))
    partes = [list(p) for p in np.array_split(np.arange(n_frames), k_trozos) if len(p)]
    print(f"- The engine on {n_frames} frames ({len(partes)} part{'s' if len(partes) > 1 else ''} with {cpus} CPUs): "
          f"grid of {paso[0]:g} Å, {np.prod(forma) / 1e6:.1f} M points, probe {mb.SONDA:g} Å, outside a probe of "
          f"{mb.SONDA_GRANDE:g} Å and {mb.RECORTE:g} Å from it")
    mascaras = [None] * n_frames
    tareas_mb = [(archivo_sel, p, idx_quedan, radios_q, origen, paso, forma) for p in partes]
    with ProcessPoolExecutor(max_workers=min(cpus, len(tareas_mb)),
                             mp_context=multiprocessing.get_context("fork"), initializer=soltar_cpus) as ex:
        for hechos in ex.map(mb.frames_en_trozo, tareas_mb):
            for f, acc_f, bol_f, dis_f in hechos:
                mascaras[f] = (acc_f, bol_f, dis_f)
    # El mapa de frecuencia (fracción de frames en que cada punto es bolsillo) y el de cada mitad de la dinámica
    cuenta, cuenta_1 = np.zeros(forma, np.int32), np.zeros(forma, np.int32)
    mitad = n_frames // 2
    for f in range(n_frames):
        m = mb.desempaquetar(mascaras[f][1], forma)
        cuenta += m
        if f < mitad:
            cuenta_1 += m
    freq = cuenta / float(n_frames)
    mitades, n_mitad = None, None
    if n_frames >= 2 * MIN_FRAMES_MITAD:
        n_mitad = [mitad, n_frames - mitad]
        mitades = [cuenta_1 / float(n_mitad[0]), (cuenta - cuenta_1) / float(n_mitad[1])]

############ BOLSILLOS: REGIONES CONEXAS DE PUNTOS FRECUENTES ###########


def componentes(mascara):
    """Regiones conexas (vecinos por cara) de una rejilla booleana -> [array (n, 3) de índices]"""
    quedan_p = set(map(tuple, np.argwhere(mascara).tolist()))
    regiones = []
    while quedan_p:
        semilla = quedan_p.pop()
        cola, region = [semilla], [semilla]
        while cola:
            i, j, k = cola.pop()
            for v in ((i + 1, j, k), (i - 1, j, k), (i, j + 1, k), (i, j - 1, k), (i, j, k + 1), (i, j, k - 1)):
                if v in quedan_p:
                    quedan_p.remove(v)
                    cola.append(v)
                    region.append(v)
        regiones.append(np.array(region))
    return regiones


umbral = args.frequency / 100.0
regiones = componentes(freq >= umbral)
voxel = float(np.prod(paso))
min_puntos = MIN_PUNTOS if MOTOR == "mdpocket" else int(math.ceil(mb.MIN_VOL_BOLSILLO / voxel - 1e-9))
grandes = sorted((r for r in regiones if len(r) >= min_puntos), key=lambda r: (-len(r), -freq[tuple(r.T)].mean()))
descartados = len(regiones) - len(grandes)
bolsillos = []
for n, idx in enumerate(grandes, start=1):
    xyz = origen + idx * paso
    f = freq[tuple(idx.T)]
    bolsillos.append({"id": n, "idx": idx, "xyz": xyz, "frecuencias": f, "volumen": round(len(idx) * voxel, 1),
                      "puntos": len(idx), "frecuencia_media": round(float(f.mean()), 3),
                      "frecuencia_max": round(float(f.max()), 3),
                      "centro": [round(float(x), 2) for x in xyz.mean(axis=0)], "seguido": False})
print(f"- {len(bolsillos)} pockets: regions of grid points in a pocket in >= {args.frequency:g} % of the frames "
      f"(at least {min_puntos * voxel:g} Å³" + (f", {descartados} smaller ones left out" if descartados else "")
      + ")")

# Residuos de cada bolsillo en el primer frame (los seguidos se cambian por su fracción de frames, abajo)
xyz0 = np.asarray(coords[0])[idx_quedan]
sel_prot = np.where(es_proteina & pesado_quedan)[0]


def residuos_cerca(xyz_region):
    lo, hi = xyz_region.min(axis=0) - CERCA_RESIDUO, xyz_region.max(axis=0) + CERCA_RESIDUO
    cand = sel_prot[np.all((xyz0[sel_prot] >= lo) & (xyz0[sel_prot] <= hi), axis=1)]
    cerca = set()
    for i in range(0, len(cand), 2000):
        bloque = cand[i:i + 2000]
        d2 = ((xyz0[bloque][:, None, :] - xyz_region[None, :, :]) ** 2).sum(-1).min(axis=1)
        cerca.update(int(residuo_de[a]) for a in bloque[d2 <= CERCA_RESIDUO ** 2])
    return [{"residuo": r, "nombre": nombres[r], "pdb": clave(r), "frecuencia": None} for r in sorted(cerca)]


for b in bolsillos:
    b["residuos"] = residuos_cerca(b["xyz"])
if lipidos_pared:  # con los lípidos como pared, un hueco entre lípidos lejos de la proteína no es de ella
    lejos = [b for b in bolsillos if not b["residuos"]]
    if lejos:
        bolsillos = [b for b in bolsillos if b["residuos"]]
        for n, b in enumerate(bolsillos, start=1):
            b["id"] = n
        descartados += len(lejos)
        print(f"- {len(lejos)} region{'s' if len(lejos) > 1 else ''} between lipids, with no protein atom within "
              f"{CERCA_RESIDUO:g} Å, left out")


def mapa_por_mitades(bolsillos, mitades, umbral):
    """Si cada bolsillo está en el mismo sitio en las dos mitades de la dinámica: su región en cada mitad son las
    regiones conexas de (frecuencia de esa mitad >= umbral) que tocan sus puntos, en la misma rejilla. -> {id:
    {"puntos": [a, b], "comunes", "union", "jaccard", "partes": [en a, en b], "con": [[otros bolsillos que esa región
    junta, en a], [en b]]}}. En 4 frames de 4DST, el bolsillo 1 compartía 954 de 1973 puntos entre las dos
    mitades (0,48) y el del 9LI 216 de 249 (0,87)"""
    forma = mitades[0].shape
    de_bolsillo = np.zeros(forma, dtype=np.int64)
    for b in bolsillos:
        de_bolsillo[tuple(b["idx"].T)] = b["id"]
    por_mitad = []
    for f in mitades:
        etiqueta = np.full(forma, -1, dtype=np.int64)
        comps = componentes(f >= umbral)
        for c, idx in enumerate(comps):
            etiqueta[tuple(idx.T)] = c
        suyos = {}
        for b in bolsillos:
            cs = sorted(set(etiqueta[tuple(b["idx"].T)].tolist()) - {-1})
            idx = np.concatenate([comps[c] for c in cs]) if cs else np.zeros((0, 3), dtype=int)
            planos = set(np.ravel_multi_index(tuple(idx.T), forma).tolist()) if len(idx) else set()
            otros = sorted(set(de_bolsillo[tuple(idx.T)].tolist()) - {0, b["id"]}) if len(idx) else []
            suyos[b["id"]] = (planos, len(cs), otros)
        por_mitad.append(suyos)
    res = {}
    for b in bolsillos:
        (pa, na, oa), (pb, nb, ob) = por_mitad[0][b["id"]], por_mitad[1][b["id"]]
        union = len(pa | pb)
        res[b["id"]] = {"puntos": [len(pa), len(pb)], "comunes": len(pa & pb), "union": union,
                        "jaccard": round(len(pa & pb) / union, 3) if union else None, "partes": [na, nb],
                        "con": [[int(x) for x in oa], [int(x) for x in ob]]}
    return res


# las dos mitades, pesadas por sus frames, son el mapa entero (lo mismo que se suma arriba): si no, no se dicen
if mitades is not None and np.abs((n_mitad[0] * mitades[0] + n_mitad[1] * mitades[1]) / n_frames - freq).max() > 1e-3:
    print("- Warning: the maps of the two halves do not add up to the whole one: the comparison by halves is left out")
    mitades = None
if mitades is not None:
    for i, m in mapa_por_mitades(bolsillos, mitades, umbral).items():
        bolsillos[i - 1]["mitades"] = dict(m, volumen=[round(x * voxel, 1) for x in m["puntos"]])
    print(f"- Pockets in each half of the run ({n_mitad[0]} and {n_mitad[1]} frames, the same grid and frequency): "
          + ", ".join(f"{b['id']} {b['mitades']['jaccard']:.2f}" for b in bolsillos[:8]
                      if b["mitades"]["jaccard"] is not None) + " (shared points / points in either)")


def cerca_de_atomos(xyz_puntos, xyz_atomos, radios):
    """Para cada radio, qué puntos tienen algún átomo a esa distancia o menos -> [array bool (puntos)]. Con cKDTree
    (el átomo más cercano de cada punto): antes, cada átomo marcaba en la rejilla los puntos de alrededor uno a uno,
    25 veces más lento y lo que no dejaba mirar todos los frames con lípidos"""
    from scipy.spatial import cKDTree
    if not len(xyz_atomos):
        return [np.zeros(len(xyz_puntos), bool) for _ in radios]
    d, _ = cKDTree(xyz_atomos).query(xyz_puntos, distance_upper_bound=max(radios) * (1 + 1e-6))
    return [d <= r for r in radios]


############ LOS SITIOS DE --site ###########

# Frames en los que se mira qué hay en cada región y la posición media de los residuos de los sitios: todos. Antes,
# 200 equiespaciados: con 996 frames, uno de cada 5, y un contacto en 1 de cada 5 frames salía al 0 o al 100 % según
# en cuál cayera. Con cKDTree (cerca_de_atomos) cuesta poco
frames_ocup = np.arange(n_frames)
sitios = []
if pedidos or pedidos_puntos:
    # Candidatos: los puntos que son bolsillo en algún frame (y en al menos SITIO_FREQ)
    cand_idx = np.argwhere(freq >= max(SITIO_FREQ, 0.999 / n_frames))
    cand_xyz = origen + cand_idx * paso
    de_bolsillo_rejilla = np.zeros(freq.shape, dtype=np.int64)
    for b in bolsillos:
        de_bolsillo_rejilla[tuple(b["idx"].T)] = b["id"]
def puntos_de_sitio(cand_xyz, grupos_por_frame, hacen_falta, cerca=CERCA_SITIO, fraccion=SITIO_FRAMES):
    """Qué candidatos son de un sitio: los que están a <= cerca de al menos hacen_falta de sus grupos en >= fraccion de
    los frames, frame a frame (no con su posición media). grupos_por_frame: por frame, [xyz de los pesados de cada
    grupo]. -> (bool por candidato, [bool por candidato: los que tiene cerca cada grupo en >= fraccion de los frames])"""
    n, en_sitio, por_grupo = 0, np.zeros(len(cand_xyz)), None
    for xyz_grupos in grupos_por_frame:
        n += 1
        cerca_g = [cerca_de_atomos(cand_xyz, x, (cerca,))[0] for x in xyz_grupos]
        if por_grupo is None:
            por_grupo = [np.zeros(len(cand_xyz)) for _ in cerca_g]
        for acumulado, c in zip(por_grupo, cerca_g):
            acumulado += c
        en_sitio += np.sum(cerca_g, axis=0) >= hacen_falta
    minimo = fraccion * n - 1e-9
    return en_sitio >= minimo, [x >= minimo for x in por_grupo or []]


def completar_sitio(sitio, idx):
    """Un sitio con sus puntos de la rejilla (idx): dónde están, su frecuencia, su centro, sus residuos y en qué
    bolsillos cae. Sin puntos, como está"""
    if not len(idx):
        return
    xyz = origen + idx * paso
    f = freq[tuple(idx.T)]
    en = de_bolsillo_rejilla[tuple(idx.T)]
    sitio.update({"idx": idx, "xyz": xyz, "frecuencias": f, "frecuencia_media": round(float(f.mean()), 3),
                  "frecuencia_max": round(float(f.max()), 3),
                  "centro": [round(float(x), 2) for x in xyz.mean(axis=0)],
                  "residuos": residuos_cerca(xyz),
                  # Qué bolsillos de los de arriba son (parte del sitio en cada uno)
                  "bolsillos": [{"id": int(i), "fraccion": round(float((en == i).mean()), 3)}
                                for i in sorted(set(en.tolist()) - {0}) if (en == i).mean() >= 0.1]})


for k, pd in enumerate(pedidos, start=1):
    etiquetas_grupos = [" ".join(etiqueta_residuo(r) for r in g) for g in pd["grupos"]]
    atomos_g = [[posicion[a] for a in pesados(g)] for g in pd["grupos"]]
    hacen_falta = 1 if len(pd["grupos"]) == 1 else math.ceil(len(pd["grupos"]) / 2)
    # los candidatos que pueden estar cerca en algún frame: los de la caja de los grupos en todos los frames
    todos = sum(atomos_g, [])
    caja = np.array([[np.asarray(coords[fr])[todos].min(axis=0), np.asarray(coords[fr])[todos].max(axis=0)]
                     for fr in frames_ocup], dtype=float)
    lo, hi = caja[:, 0].min(axis=0) - CERCA_SITIO, caja[:, 1].max(axis=0) + CERCA_SITIO
    en_caja = np.where(np.all((cand_xyz >= lo) & (cand_xyz <= hi), axis=1))[0]
    en_sitio, cerca_c = puntos_de_sitio(
        cand_xyz[en_caja], ([np.asarray(coords[fr], dtype=float)[a] for a in atomos_g] for fr in frames_ocup),
        hacen_falta)
    dentro = np.zeros(len(cand_idx), bool)
    dentro[en_caja[en_sitio]] = True
    cerca_de = []    # los candidatos cerca de cada grupo: los que aporta al sitio
    for c in cerca_c:
        suyos = np.zeros(len(cand_idx), bool)
        suyos[en_caja[c]] = True
        cerca_de.append(suyos)
    idx = cand_idx[dentro]
    # Cuántos puntos del sitio tiene cerca cada grupo: con la mitad de los grupos basta, así que uno puede no aportar
    # ninguno y seguía en "grupos" como si fuera parte del sitio (la Arg A:114 de 7BW1)
    aporte = [int((m & dentro).sum()) for m in cerca_de]
    sitio = {"id": k, "nombre": pd["nombre"], "definicion": pd["texto"], "grupos": etiquetas_grupos,
             "puntos_por_grupo": aporte,
             "sin_aporte": [eg for eg, n_g in zip(etiquetas_grupos, aporte) if not n_g] if len(idx) else [],
             "puntos": len(idx), "volumen": round(len(idx) * voxel, 1), "seguido": False, "residuos": []}
    completar_sitio(sitio, idx)
    sitios.append(sitio)
# Los de --site-points: los candidatos a spt.radio o menos de alguno de sus puntos (la zona que marcan)
for pd in pedidos_puntos:
    r_puntos = spt.radio(pd["xyz"])
    idx = cand_idx[spt.de_la_rejilla(cand_xyz, pd["xyz"], r_puntos)]
    marco = (f"superposed from {os.path.basename(args.site_from)} by {ajuste_puntos['ca']} CA, RMSD "
             f"{ajuste_puntos['rmsd']:.2f} Å" if ajuste_puntos else "in the frame of the full trajectory")
    sitio = {"id": len(sitios) + 1, "nombre": pd["nombre"],
             "definicion": f"the points of {os.path.basename(pd['fichero'])} ({len(pd['xyz'])}, {marco})",
             "grupos": [], "puntos_por_grupo": [], "sin_aporte": [],
             "puntos": len(idx), "volumen": round(len(idx) * voxel, 1), "seguido": False, "residuos": [],
             "de_puntos": {"fichero": os.path.basename(pd["fichero"]), "sha256": sha256_fichero(pd["fichero"]),
                           "puntos": len(pd["xyz"]), "radio": round(r_puntos, 2),
                           "desde": ({"fichero": os.path.basename(args.site_from), "ca": ajuste_puntos["ca"],
                                      "rmsd": ajuste_puntos["rmsd"], "numeracion": ajuste_puntos["numeracion"]}
                                     if ajuste_puntos else None)}}
    completar_sitio(sitio, idx)
    sitios.append(sitio)
if pedidos:
    print(f"- {len(pedidos)} site{'s' if len(pedidos) > 1 else ''} of --site: grid points within {CERCA_SITIO:g} Å of "
          f"at least half of their residues (of the ligand, for a ligand) in {100 * SITIO_FRAMES:.0f} % of the frames "
          "or more, and in a pocket in some frame")
if pedidos_puntos:
    print(f"- {len(pedidos_puntos)} site{'s' if len(pedidos_puntos) > 1 else ''} of --site-points: grid points within "
          "√3/2 of the spacing of their points (their zone) of a point, and in a pocket in some frame")
if sitios:
    for x in sitios:
        if not x["puntos"]:
            print(f"  - {x['nombre']}: never a pocket there in these frames (not followed)")
        elif x["sin_aporte"]:
            print(f"  - Warning: site {x['nombre']}: {', '.join(x['sin_aporte'])} "
                  f"{'is' if len(x['sin_aporte']) == 1 else 'are'} not within {CERCA_SITIO:g} Å of any point of the "
                  "site (the other residues make it), so the site does not reach "
                  f"{'it' if len(x['sin_aporte']) == 1 else 'them'}")

############ QUÉ HAY EN CADA BOLSILLO DURANTE LA DINÁMICA ###########

# Sobre la rejilla entera (un punto puede ser de un bolsillo y de un sitio): los puntos con algún átomo a <= CONTACTO y
# a <= DENTRO, y cada región cuenta los suyos (cerca_de_atomos)
regiones = bolsillos + [x for x in sitios if x["puntos"]]
if regiones and grupos:
    xyz_puntos = np.concatenate([r["xyz"] for r in regiones])
    tam = np.array([len(r["xyz"]) for r in regiones], dtype=float)
    inicios = np.concatenate([[0], np.cumsum(tam)[:-1]]).astype(int)
    lo, hi = xyz_puntos.min(axis=0) - CONTACTO, xyz_puntos.max(axis=0) + CONTACTO
    for g in grupos:
        dentro = np.zeros(len(regiones))
        toca = np.zeros(len(regiones))
        for fr in frames_ocup:
            xyz = np.asarray(coords[fr])[g["idx"]].astype(float)
            xyz = xyz[np.all((xyz >= lo) & (xyz <= hi), axis=1)]
            if not len(xyz):
                continue
            hit_d, hit_c = cerca_de_atomos(xyz_puntos, xyz, (DENTRO, CONTACTO))
            dentro += np.add.reduceat(hit_d.astype(float), inicios) / tam
            toca += np.add.reduceat(hit_c.astype(float), inicios) / tam
        for k, r in enumerate(regiones):
            c = toca[k] / len(frames_ocup)
            if c >= MIN_CONTACTO:
                r.setdefault("ocupacion", []).append({"grupo": g["grupo"], "pdb": g["pdb"], "quitado": g["quitado"],
                                                      "dentro": round(float(dentro[k] / len(frames_ocup)), 3),
                                                      "contacto": round(float(c), 3)})
    for r in regiones:
        r.setdefault("ocupacion", []).sort(key=lambda o: (-o["dentro"] if o["quitado"] else 0, -o["contacto"]))

############ LOS MAYORES Y EL DE CADA LIGANDO, FRAME A FRAME ###########

# El bolsillo de cada ligando se sigue aunque no esté entre los --pockets mayores (utils.bolsillos_de_ligandos: en 4
# frames de 4DST, el del 9LI era el 8.º por volumen y no se seguía). Con --pockets 0 (por defecto con mdpocket),
# ninguno (el mapa y --site), pero se dice cuál es el de cada ligando (sale de la ocupación, ya hecha: la tarjeta del
# Overview lo nombra)
de_ligandos = bolsillos_de_ligandos(bolsillos)
for b in bolsillos:
    if b["id"] in de_ligandos:
        b["de_ligando"] = de_ligandos[b["id"]]
seguidos = [b for b in bolsillos if b["id"] <= args.pockets or b["id"] in de_ligandos or MOTOR == "makep"] \
    if args.pockets else []
extra = [b for b in seguidos if b["id"] > args.pockets and b.get("de_ligando")]
if MOTOR == "makep" and seguidos:
    print(f"- The engine follows all the {len(seguidos)} pockets frame by frame")
elif extra:
    print("- Also followed, the pocket of each ligand: " + ", ".join(
        f"pocket {b['id']} ({', '.join(b['de_ligando'])})" for b in extra))
elif not seguidos and bolsillos:
    print("- No pocket followed frame by frame (--pockets 0, the default with mdpocket, as following is the slow "
          "step). --pockets N follows the N largest and the pocket of each ligand, and --site a site of yours")
a_seguir = [("p", b) for b in seguidos] + [("s", x) for x in sitios if x["puntos"]]


def etiqueta_region(tipo, b):
    return f"Pocket {b['id']}" if tipo == "p" else f"Site {b['nombre']}"


def escribir_puntos(ruta, lista, con_b=True, residuo="PCK", cadena="P"):
    """Puntos de los bolsillos en PDB (residuo PCK con el número del bolsillo; los sitios, STE con el suyo; B = % de
    frames). Registros ATOM: mdpocket no lee los HETATM del bolsillo elegido ("contains no atoms")"""
    with open(ruta, "w") as f:
        n = 0
        for b in lista:
            for (x, y, zz), fr in zip(b["xyz"], b["frecuencias"]):
                n += 1
                f.write(f"ATOM  {n % 100000:5d}  C   {residuo} {cadena}{b['id'] % 10000:4d}    {x:8.3f}{y:8.3f}{zz:8.3f}"
                        f"  1.00{100 * fr if con_b else 0:6.2f}           C\n")
        f.write("END\n")


if MOTOR == "mdpocket":
    tareas = []
    for tipo, b in a_seguir:
        for i in range(k_trozos):
            c = os.path.join(trabajo, f"{tipo}{b['id']}c{i:02d}")
            os.makedirs(c)
            os.symlink(os.path.join(carpetas[i], "t.dcd"), os.path.join(c, "t.dcd"))
            os.symlink(archivo_pdb, os.path.join(c, "top.pdb"))
            escribir_puntos(os.path.join(c, "pk.pdb"), [b], con_b=False)
            tareas.append((b, i, c))
    if tareas:
        print("- Following frame by frame "
              + " and ".join(x for x in (f"the {len(seguidos)} largest pockets" if seguidos else "",
                                         f"{len(a_seguir) - len(seguidos)} sites"
                                         if len(a_seguir) > len(seguidos) else "")
                             if x) + "...")
        with ThreadPoolExecutor(max_workers=cpus) as ex:
            list(ex.map(lambda t: mdpocket(t[2], ["-w", "pk.pdb"]), tareas))
        for _, _, c in tareas:
            comprobar(c, "m_descriptors.txt")


def leer_descriptores(ruta, n=None):
    """m_descriptors.txt de mdpocket -> (cabecera, filas). Con n (los frames del trozo), una fila por frame por su
    snapshot (desde 1): mdpocket 4.2.3 no escribe la de un frame sin ningún bolsillo en toda la proteína, y ese frame
    va con ceros (cerrado). Antes faltaba una fila y el job paraba sin decir nada de los demás"""
    with open(ruta) as f:
        cabecera = f.readline().split()
        filas = [[float(x) for x in l.split()] for l in f if l.strip()]
    if n is None:
        return cabecera, filas
    por_snapshot = {int(fila[0]): fila for fila in filas}
    if len(por_snapshot) != len(filas) or any(not 1 <= s <= n for s in por_snapshot):
        raise ValueError(f"{ruta}: snapshots {sorted(por_snapshot)[:5]}... for {n} frames")
    return cabecera, [por_snapshot.get(s) or [float(s)] + [0.0] * (len(cabecera) - 1) for s in range(1, n + 1)]


def snapshots_presentes(ruta):
    """Los snapshots (desde 1) que tienen fila en un m_descriptors.txt de mdpocket"""
    with open(ruta) as f:
        f.readline()
        return {int(float(l.split()[0])) for l in f if l.strip()}


def leer_esferas(ruta):
    """m_mdpocket.pdb del seguimiento: las esferas alfa del bolsillo en cada frame (un bloque por frame, cerrado con
    ENDMDL) -> [array (n, 4): centro y radio]"""
    frames, actual = [], []
    with open(ruta) as f:
        for l in f:
            if l.startswith("ATOM"):
                actual.append((float(l[30:38]), float(l[38:46]), float(l[46:54]), float(l.split()[-1])))
            elif l.startswith("ENDMDL"):
                frames.append(np.array(actual).reshape(-1, 4))
                actual = []
    return frames


# Los residuos que forman un bolsillo en un frame: los de los átomos pesados que tocan sus esferas alfa (cada esfera
# toca a su radio los 4 o más átomos que la definen; mdpocket_atoms.pdb no sirve: son siempre los mismos átomos, los
# de cerca de la región)
TOCA = 0.02  # Å: el radio va con 2 decimales en m_mdpocket.pdb
pesados_prot = np.where(pesado_quedan & es_proteina)[0]


def aperturas(abierto, ns_frame=None):
    """Las veces que se abre una región (tramos seguidos de frames abiertos) y la más larga: un 40 % abierto puede ser
    una apertura sostenida o muchas breves. -> {"frames_abierto", "aperturas", "apertura_max" (frames),
    "apertura_max_ns" (o None sin el tiempo por frame)}"""
    abierto = np.asarray(abierto, dtype=int)
    cambios = np.diff(np.concatenate([[0], abierto, [0]]))
    largos = np.flatnonzero(cambios == -1) - np.flatnonzero(cambios == 1)
    maximo = int(largos.max()) if len(largos) else 0
    return {"frames_abierto": int(abierto.sum()), "aperturas": int(len(largos)), "apertura_max": maximo,
            "apertura_max_ns": round(maximo * ns_frame, 4) if ns_frame else None}


def residuos_frame(f, esferas):
    if not len(esferas):
        return set()
    xyz = np.asarray(coords[f])[idx_quedan[pesados_prot]].astype(float)
    margen = esferas[:, 3].max() + 0.1
    cerca = np.where(np.all((xyz >= esferas[:, :3].min(axis=0) - margen)
                            & (xyz <= esferas[:, :3].max(axis=0) + margen), axis=1))[0]
    toca = np.zeros(len(cerca), bool)
    for i in range(0, len(esferas), 500):
        e = esferas[i:i + 500]
        d = np.sqrt(((e[:, None, :3] - xyz[cerca][None, :, :]) ** 2).sum(-1))
        toca |= (np.abs(d - e[:, 3:4]) <= TOCA).any(axis=0)
    return {int(r) for r in residuo_de[pesados_prot[cerca[toca]]]}


if MOTOR == "mdpocket":
    columnas_desc = None
    for tipo, b in a_seguir:
        filas, esferas, sin_fila = [], [], 0
        for i in range(k_trozos):
            c = os.path.join(trabajo, f"{tipo}{b['id']}c{i:02d}")
            try:
                cab, fs = leer_descriptores(os.path.join(c, "m_descriptors.txt"), len(trozos[i]))
            except ValueError as e:
                print(f"- ERROR: {etiqueta_region(tipo, b)}: {e}")
                sys.exit(1)
            columnas_desc = columnas_desc or cab
            salto = 0 if i == 0 else 1  # el primer frame repetido de los trozos 2..k
            # los frames sin fila de mdpocket (ningún bolsillo en toda la proteína): cerrados, y se cuentan aparte
            presentes = snapshots_presentes(os.path.join(c, "m_descriptors.txt"))
            sin_fila += sum(1 for sn in range(1 + salto, len(trozos[i]) + 1) if sn not in presentes)
            filas += fs[salto:]
            esferas += leer_esferas(os.path.join(c, "m_mdpocket.pdb"))[salto:]
        if len(filas) != n_frames or len(esferas) != n_frames:
            print(f"- ERROR: {etiqueta_region(tipo, b)}: mdpocket gave {len(filas)} frames "
                  f"({len(esferas)} with alpha spheres), {n_frames} expected")
            sys.exit(1)
        datos = np.array(filas)
        col = {n: j for j, n in enumerate(columnas_desc)}
        b["serie"] = datos
        b["frames_sin_fila"] = sin_fila
        volumen = datos[:, col["pock_volume"]]
        abierto = datos[:, col["nb_AS"]] > 0
        vol = resumen_serie(volumen)
        b.update({"seguido": True, "abierto": round(float(abierto.mean()), 3),
                  "volumen_frame": dict(vol, min=round(float(volumen.min()), 1), max=round(float(volumen.max()), 1),
                                        mediana=round(float(np.median(volumen)), 1)) if vol else None,
                  "volumen_abierto": resumen_serie(volumen[abierto]) if abierto.any() else None,
                  "asa": resumen_serie(datos[:, col["pock_asa"]]),
                  "asa_polar": resumen_serie(datos[:, col["pock_pol_asa"]]),
                  "asa_apolar": resumen_serie(datos[:, col["pock_apol_asa"]]),
                  "esferas": resumen_serie(datos[:, col["nb_AS"]]),
                  "hidrofobicidad": resumen_serie(datos[:, col["hydrophobicity_score"]])},
                 **aperturas(abierto, float(tiempos[1] - tiempos[0]) if n_frames > 1 else None))
        # Residuos: fracción de frames en que alguno de sus átomos pesados toca una esfera alfa del bolsillo
        cuenta = {}
        for f, es in enumerate(esferas):
            for r in residuos_frame(f, es):
                cuenta[r] = cuenta.get(r, 0) + 1
        # Se listan los que lo forman en >= MIN_RESIDUO de los frames en que está abierto (un sitio que se abre poco
        # también tiene sus residuos); la fracción es de todos los frames
        n_abierto = max(1, int(abierto.sum()))
        b["residuos"] = [{"residuo": r, "nombre": nombres[r], "pdb": clave(r), "frecuencia": round(c / n_frames, 3)}
                         for r, c in sorted(cuenta.items(), key=lambda x: (-x[1], x[0]))
                         if c / n_abierto >= MIN_RESIDUO]

# Con el motor, cada región en cada frame de sus máscaras: el hueco accesible a la sonda en su región ampliada (la
# suya y los puntos conectados de frecuencia >= mb.FRECUENCIA_AMPLIADA: volumen principal, sin umbral de
# enterramiento), en la estricta (núcleo), lo que es bolsillo en ese frame (encerrado: abierto si llega a
# mb.MIN_VOL_FRAME) y qué parte del hueco alcanza la sonda grande desde fuera (expuesto: un bolsillo que se aplana
# sigue con hueco en su región, pero expuesto). Los residuos: los de los átomos pesados cuya superficie está a
# mb.TOLERANCIA_BORDE del hueco
def preparar_agua():
    """El agua y los iones de cada frame (fase 3 del motor): fulltraj los quita de la completa, así que salen de los
    trozos de la producción (agua_md.preparar: la topología con agua y el .json de fulltraj con sus trozos en orden).
    -> (lo que necesita motor_bolsillos.medir_trozo, por qué no hay agua o None)"""
    import agua_md
    originales = [f for f in ap.busca_top() if not ap.es_top_stripeado(f)]
    if not originales:
        return None, "no topology with the water"
    agua, motivo = agua_md.preparar(originales[0], archivo_top, os.path.splitext(archivo_full)[0] + ".json",
                                    [inicio + i * stride for i in range(n_frames)], proteina, nombres)
    if agua is None:
        return None, motivo
    # los Cα de la completa, en el fichero que ve el motor (sel.nc)
    pares = [(t, posicion[f]) for t, f in zip(agua["ca_top"], agua["ca_full"]) if f in posicion]
    if len(pares) < 3:
        return None, "fewer than 3 CA to fit the chunks"
    agua["ca_top"] = np.array([t for t, _ in pares])
    agua["ca_sel"] = np.array([f for _, f in pares])
    return agua, None


if MOTOR == "makep" and a_seguir:
    print(f"- Measuring the {len(a_seguir)} followed regions in each frame...")
    ampliada = dict(zip([b["id"] for b in bolsillos], mb.regiones_ampliadas(freq, [b["idx"] for b in bolsillos])))
    columnas_desc = ["snapshot", "pock_volume", "core_volume", "enclosed_volume", "exposed_fraction"] \
        + mb.COLUMNAS_FASE2 + mb.COLUMNAS_FASE3 + mb.COLUMNAS_FASE4
    col = {n: j for j, n in enumerate(columnas_desc)}
    planos = [(np.ravel_multi_index(tuple((ampliada[b["id"]] if tipo == "p" else b["idx"]).T), freq.shape),
               np.ravel_multi_index(tuple(b["idx"].T), freq.shape)) for tipo, b in a_seguir]
    series = [np.zeros((n_frames, len(columnas_desc))) for _ in a_seguir]
    cuentas_res = [{} for _ in a_seguir]
    pes = np.flatnonzero(pesado_quedan & es_proteina)
    # La pared (lo que ve el motor): su polaridad (N, O, P y sus H), el Kyte y Doolittle de las cadenas laterales y la
    # carga de cada residuo (la de la topología: la protonación de verdad)
    from utils import cargas_top, _seccion_top
    nombres_at = _seccion_top(archivo_top, "ATOM_NAME", 4)
    cargas = cargas_top(archivo_top)
    carga_res = {int(r): round(sum(cargas[a] for a in atomos([int(r)])), 3) for r in set(residuo_de.tolist())}
    # y sus dadores y aceptores de puente de H (con los enlaces de la topología: la regla de interactions)
    from utils import enlaces_top
    pos_q = {a: k for k, a in enumerate(quedan)}
    vecinos_q = [[] for _ in quedan]
    for a1, a2 in enlaces_top(archivo_top):
        if a1 in pos_q and a2 in pos_q:
            vecinos_q[pos_q[a1]].append(pos_q[a2])
            vecinos_q[pos_q[a2]].append(pos_q[a1])
    don_q, acep_q, hs_q = mb.tipos_hbond([z_atomo[a] for a in quedan], vecinos_q)
    pared = {"idx": idx_quedan, "radios": radios_q, "residuo": residuo_de, "carga_res": carga_res,
             "polar": mb.polaridad_atomos([z_atomo[a] for a in quedan], np.asarray(coords[0], float)[idx_quedan]),
             "kd": mb.hidropatia_atomos([nombres[int(r)] for r in residuo_de], [nombres_at[a] for a in quedan],
                                        es_proteina), "don": don_q, "acep": acep_q, "hs": hs_q,
             "lipido": np.isin(residuo_de, membrana)}   # con --lipids wall: fuera de la capa de referencia del agua
    # El agua y los iones (fase 3): de los trozos de la producción, cada frame ajustado al de la completa
    agua, sin_agua = preparar_agua()
    if agua:
        agua["union"] = np.unique(np.concatenate([amp for amp, _ in planos]))
        # cada imagen de cada agua que cae en la esfera de la rejilla cuenta (agua_md.frame)
        semi = (np.array(freq.shape) - 1) * paso / 2
        agua["esfera"] = (origen + semi, float(np.linalg.norm(semi) + np.linalg.norm(paso)))
        print(f"- Water and ions of each pocket: {len(agua['o'])} waters and {len(agua['ion'])} ions of "
              f"{agua['top']}, from the chunks of the production fitted to the full trajectory"
              + (" (no .json of fulltraj: the chunks matched to its frames in the order fulltraj joins them, and "
                 "checked)" if agua.get("mapa") else ""))
    else:
        print(f"- No water or ions in the pockets: {sin_agua}")
    presencia = [[None] * n_frames for _ in a_seguir]
    iones_en = [[None] * n_frames for _ in a_seguir]
    densidad_agua = np.zeros(len(agua["union"]) if agua else 0, np.int64)
    con_agua, sin_casar, rmsd_agua, superficie = 0, 0, 0.0, [0, 0.0]
    # cada región en cada frame (mb.medir_frame), en los mismos trozos de frames y procesos que las máscaras
    de_bolsillo = [tipo == "p" for tipo, _ in a_seguir]
    juntos_frames = np.zeros((len(a_seguir), len(a_seguir)), int)  # frames en que cada par de bolsillos está junto
    tareas_mb = [(archivo_sel, [(f,) + mascaras[f] for f in p], pared, pes, planos, origen, paso, freq.shape,
                  dict(agua, trozo={f: agua["trozo"][f] for f in p}) if agua else None, de_bolsillo) for p in partes]
    with ProcessPoolExecutor(max_workers=min(cpus, len(tareas_mb)),
                             mp_context=multiprocessing.get_context("fork"), initializer=soltar_cpus) as ex:
        for hechos in ex.map(mb.medir_trozo, tareas_mb):
            if agua:
                densidad_agua += hechos["densidad"]
                con_agua, sin_casar = con_agua + hechos["con_agua"], sin_casar + hechos["sin_casar"]
                rmsd_agua = max(rmsd_agua, hechos["rmsd_max"])
                superficie = [superficie[0] + hechos["superficie"][0], superficie[1] + hechos["superficie"][1]]
            for f, filas, bordes, extras, juntos in hechos["frames"]:
                for k, m in juntos:
                    juntos_frames[k, m] += 1
                    juntos_frames[m, k] += 1
                for k, (fila, borde, extra) in enumerate(zip(filas, bordes, extras)):
                    series[k][f] = (f + 1,) + fila
                    for r in set(residuo_de[pes[borde]].tolist()):
                        cuentas_res[k][r] = cuentas_res[k].get(r, 0) + 1
                    if extra is not None:
                        presencia[k][f], iones_en[k][f] = extra
    if agua and sin_casar:
        print(f"- Warning: {sin_casar} frames without water (their chunk does not fit the full trajectory within "
              f"{mb.MAX_RMSD_AGUA:g} Å)")
    ns_frame = float(tiempos[1] - tiempos[0]) if n_frames > 1 else None
    for k_reg, ((tipo, b), datos, cuenta) in enumerate(zip(a_seguir, series, cuentas_res)):
        volumen = datos[:, col["pock_volume"]]
        # abierto con histéresis (fase 4): se abre con mb.ABRE Å³ de bolsillo en su región y se cierra por debajo de
        # mb.CIERRA (entre los dos, como estaba: el ruido en el umbral no son aperturas)
        abierto = mb.histeresis(datos[:, col["enclosed_volume"]])
        vol = resumen_serie(volumen)
        b["serie"] = datos
        b["frames_sin_fila"] = 0
        b.update({"seguido": True, "abierto": round(float(abierto.mean()), 3),
                  "volumen_frame": dict(vol, min=round(float(volumen.min()), 1), max=round(float(volumen.max()), 1),
                                        mediana=round(float(np.median(volumen)), 1)) if vol else None,
                  "volumen_abierto": resumen_serie(volumen[abierto]) if abierto.any() else None,
                  "volumen_nucleo": resumen_serie(datos[:, col["core_volume"]]),
                  "volumen_encerrado": resumen_serie(datos[:, col["enclosed_volume"]]),
                  "expuesto": resumen_serie(datos[:, col["exposed_fraction"]]),
                  "puntos_ampliada": int(len(ampliada[b["id"]])) if tipo == "p" else int(len(b["idx"])),
                  "esferas": None, "hidrofobicidad": None},
                 **aperturas(abierto, ns_frame), **mb.tiempos_de_vida(abierto, ns_frame))
        # Fusiones y divisiones (fase 4): en cuántas partes está la región en cada frame y con qué bolsillos comparte
        # una región de bolsillo del frame (los sitios no se juntan con nadie)
        b["dividido"] = round(float((datos[:, col["pieces"]] >= 2).mean()), 3)
        b["fusionado"] = round(float((datos[:, col["merged"]] >= 1).mean()), 3) if tipo == "p" else None
        b["fusiones"] = {str(a_seguir[m][1]["id"]): round(juntos_frames[k_reg, m] / n_frames, 3)
                         for m in np.argsort(-juntos_frames[k_reg], kind="stable")
                         if juntos_frames[k_reg, m]} if tipo == "p" else None
        # Cómo es en cada frame (fase 2, mb.COLUMNAS_FASE2): de los frames en que tiene hueco (NaN si no)
        for clave_fase2, columna in (("asa", "area"), ("asa_polar", "area_polar"), ("asa_apolar", "area_apolar"),
                                     ("fraccion_apolar", "apolar_fraction"), ("hidropatia", "hydropathy_kd"),
                                     ("carga", "charge"), ("profundidad_max", "depth_max"),
                                     ("profundidad_media", "depth_mean"), ("bocas", "mouths"),
                                     ("area_boca", "mouth_area"), ("encierro", "enclosure"),
                                     ("radio_giro", "radius_gyration"), ("anisotropia", "anisotropy"),
                                     ("enterramiento", "buriedness"), ("donadores", "donors"),
                                     ("aceptores", "acceptors"), ("donadores_sin_pareja", "unpaired_donors"),
                                     ("aceptores_sin_pareja", "unpaired_acceptors")):
            v = datos[:, col[columna]]
            b[clave_fase2] = resumen_serie(v[~np.isnan(v)]) if (~np.isnan(v)).any() else None
        # El agua y los iones (fase 3): de los frames con agua
        if agua:
            n_o, hay = datos[:, col["waters"]], ~np.isnan(datos[:, col["waters"]])
            con_hueco = hay & (datos[:, col["pock_volume"]] > 0)
            dens = datos[:, col["water_density"]]
            nombres_ion = sorted({x for lista in iones_en[k_reg] if lista for x in lista})
            b.update({"aguas": resumen_serie(n_o[hay]) if hay.any() else None,
                      "densidad_agua": resumen_serie(dens[~np.isnan(dens)]) if (~np.isnan(dens)).any() else None,
                      "seco": round(float((n_o[con_hueco] == 0).mean()), 3) if con_hueco.any() else None,
                      "residencia": mb.residencia(presencia[k_reg], ns_frame),
                      "iones": {x: {"media": round(float(np.mean([lista.count(x) for lista in iones_en[k_reg]
                                                                  if lista is not None])), 3),
                                    "frames": round(float(np.mean([x in lista for lista in iones_en[k_reg]
                                                                   if lista is not None])), 3)}
                                for x in nombres_ion}})
        n_abierto = max(1, int(abierto.sum()))
        b["residuos"] = [{"residuo": r, "nombre": nombres[r], "pdb": clave(r), "frecuencia": round(c / n_frames, 3)}
                         for r, c in sorted(cuenta.items(), key=lambda x: (-x[1], x[0]))
                         if c / n_abierto >= MIN_RESIDUO]
    # Cada par de regiones seguidas (fase 4): la correlación de su volumen por frame, con el N efectivo de sus
    # autocorrelaciones y su intervalo del 95 %, y los frames en que los dos bolsillos están juntos
    def region_id(tipo, b):
        return ["p", b["id"]] if tipo == "p" else ["s", b["nombre"]]
    pares_motor = {(k, m): {"a": region_id(*a_seguir[k]), "b": region_id(*a_seguir[m]), "r": r, "n_efectivo": ne,
                            "ic95": list(ic) if ic else None, "juntos": None}
                   for k, m, r, ne, ic in mb.correlaciones([x[:, col["pock_volume"]] for x in series])}
    for k, m in zip(*np.nonzero(np.triu(juntos_frames, 1))):
        pares_motor.setdefault((int(k), int(m)), {"a": region_id(*a_seguir[k]), "b": region_id(*a_seguir[m]),
                                                  "r": None, "n_efectivo": None, "ic95": None})
        pares_motor[(int(k), int(m))]["juntos"] = round(juntos_frames[k, m] / n_frames, 3)
    pares_motor = [pares_motor[x] for x in sorted(pares_motor)]

############ LAS CURVAS DE CADA REGIÓN SEGUIDA ###########

# (1) cuánto espacio de la región es bolsillo en al menos cada nivel de frecuencia (la misma región
# en todos los niveles, y en cuántas partes queda), del mapa de frecuencia; (2) en qué fracción de los frames su volumen
# llega a cada valor (un frame cerrado, 0). En summary.json y en curves_level.csv y curves_volume.csv
NIVELES = [round(0.05 * k, 2) for k in range(1, 21)]
PASO_VOLUMEN = 25.0   # Å³ entre los valores de la segunda curva


def niveles_con(umbral, niveles=NIVELES):
    """Los niveles de la curva con el de --frequency (52 % no es uno de los de 0,05 en 0,05): el visor del report
    tiene que poder enseñar el mapa al nivel al que se hizo el análisis"""
    return sorted(set(niveles) | ({round(umbral, 4)} if all(abs(umbral - n) > 1e-9 for n in niveles) else set()))


def curva_niveles(idx, frecuencias, forma, voxel, niveles=NIVELES):
    """El volumen de una región frente al nivel: de sus puntos (la misma región en todos los niveles), los que son
    bolsillo en esa parte de los frames o más, y las partes conexas en que quedan.
    -> [{"nivel", "puntos", "volumen", "partes": [volumen de cada parte, de mayor a menor]}]"""
    res = []
    for nivel in niveles:
        sel = idx[np.asarray(frecuencias) >= nivel - 1e-9]
        partes = []
        if len(sel):
            mascara = np.zeros(forma, bool)
            mascara[tuple(sel.T)] = True
            partes = sorted((len(c) for c in componentes(mascara)), reverse=True)
        res.append({"nivel": nivel, "puntos": int(len(sel)), "volumen": round(len(sel) * voxel, 1),
                    "partes": [round(x * voxel, 1) for x in partes]})
    return res


def curva_volumen(volumenes, paso=PASO_VOLUMEN):
    """En cuántos frames el volumen llega a cada valor (de 0 al mayor, de paso en paso; un frame cerrado tiene 0).
    -> [{"volumen", "frames", "de", "fraccion"}]"""
    v = np.asarray(volumenes, dtype=float)
    tope = paso * math.ceil(v.max() / paso) if len(v) and v.max() > 0 else 0.0
    res = []
    for x in np.arange(0.0, tope + paso / 2, paso):
        llegan = int((v >= x - 1e-9).sum())
        res.append({"volumen": round(float(x), 1), "frames": llegan, "de": int(len(v)),
                    "fraccion": round(llegan / len(v), 4) if len(v) else None})
    return res


niveles = niveles_con(umbral)
for tipo, b in a_seguir:
    b["curva_niveles"] = curva_niveles(b["idx"], b["frecuencias"], freq.shape, voxel, niveles)
    b["curva_volumen"] = curva_volumen(b["serie"][:, col["pock_volume"]])


def texto_ocupacion(b):
    partes = []
    for o in b.get("ocupacion", []):
        nombre = o["grupo"] + (f" {o['pdb']}" if o["pdb"] else "")
        if o["quitado"] and o["dentro"] >= MIN_CONTACTO:
            partes.append(f"{nombre} fill{'' if nombre == 'lipids' else 's'} {100 * o['dentro']:.0f} %")
        else:
            partes.append(f"next to {nombre} ({100 * o['contacto']:.0f} %)")
    for v in b.get("sitio_vacio") or []:  # como compare.ocupacion_bolsillo (el report)
        partes.append(f"the empty site of {v['ligando']} of the crystal, not built ({v['motivo']}: "
                      f"{v['comunes']} of its {v['residuos']} residues)")
    return ", ".join(partes)


def linea_region(b, texto):
    if b["seguido"] and b.get("volumen_frame"):
        v = b["volumen_frame"]
        texto += f", {v['media']:.0f} ± {v['sd']:.0f} Å³ per frame, open in {100 * b['abierto']:.0f} %"
    res = [etiqueta_residuo(x["residuo"]) for x in b["residuos"][:6]]
    if res:
        texto += f". Residues {', '.join(res)}" + (f" and {len(b['residuos']) - 6} more" if len(b["residuos"]) > 6
                                                   else "")
    ocupacion = texto_ocupacion(b)
    if ocupacion:
        texto += f". {ocupacion[0].upper()}{ocupacion[1:]}"
    print(texto)


# Los sitios de los ligandos del cristal que no se montan ([ligands] X = no, remove): si un bolsillo tiene la mitad o
# más de sus residuos, es su sitio vacío (en KRAS sin el GCP, el bolsillo mayor era el del GCP sin que nada lo dijera)
MIN_SITIO_VACIO = 0.5
_build = carpeta_build(".")
for v in ligandos_no_montados(_build) if _build else []:
    for b in bolsillos:
        comunes = len(set(v["residuos"]) & {x["pdb"] for x in b["residuos"] if x.get("pdb")})
        if comunes >= MIN_SITIO_VACIO * len(v["residuos"]):
            b.setdefault("sitio_vacio", []).append({"ligando": v["ligando"], "motivo": v["motivo"],
                                                    "residuos": len(v["residuos"]), "comunes": comunes})

for b in bolsillos[:max(len(seguidos), 10)]:
    linea_region(b, f"  - Pocket {b['id']}: {b['volumen']:.0f} Å³ in >= {args.frequency:g} % of the frames")
for x in sitios:
    if x["puntos"]:
        en = ", ".join(f"pocket {o['id']} ({100 * o['fraccion']:.0f} %)" for o in x["bolsillos"])
        linea_region(x, f"  - Site {x['nombre']}: {x['volumen']:.0f} Å³ in a pocket in some frame"
                     + (f" (in {en})" if en else ""))

############ FICHEROS ###########

shutil.copyfile(archivo_pdb, os.path.join(scratch, "reference.pdb"))


# El mapa de frecuencia para el visor 3D del report (con su deslizador del nivel): recortado a los puntos que llegan
# al primer nivel de la curva (si no cabe, a las regiones seguidas) y, en cada punto, a cuántos niveles de la curva
# llega (un byte por punto): k o más si y solo si la frecuencia >= el nivel k, como en curva_niveles, así que la iso
# del visor a un nivel tiene los mismos puntos que su curva, también al de --frequency (en centésimas, 52,5 % no
# se podía; con 52 %, el visor empezaba en 0,50)
MAPA_MARGEN = 3             # puntos de rejilla alrededor
MAX_PUNTOS_MAPA = 3000000   # como mucho (unos 4 MB en el HTML)


def mapa_recortado(freq, origen, paso, niveles, cajas=(), margen=MAPA_MARGEN, maximo=MAX_PUNTOS_MAPA):
    """El mapa de frecuencia recortado para el visor: la caja de los puntos que llegan al primer nivel (con margen)
    o, si pasa de maximo, la de las regiones de cajas (los índices de sus puntos). -> {"origen", "paso", "forma",
    "niveles", "valores": base64 de a cuántos niveles llega cada punto, en uint8 y en el orden del .dx (z la más
    rápida)}, o None si no hay nada o no cabe"""
    import base64
    cotas = np.asarray(niveles, dtype=float) - 1e-9   # la tolerancia de curva_niveles
    for indices in (np.argwhere(freq >= cotas[0]), np.concatenate(list(cajas)) if len(cajas) else np.zeros((0, 3))):
        if not len(indices):
            continue
        lo = np.maximum(indices.min(axis=0).astype(int) - margen, 0)
        hi = np.minimum(indices.max(axis=0).astype(int) + margen + 1, freq.shape)
        if int(np.prod(hi - lo)) > maximo:
            continue
        trozo = freq[lo[0]:hi[0], lo[1]:hi[1], lo[2]:hi[2]]
        valores = np.searchsorted(cotas, trozo, side="right").astype(np.uint8)
        return {"origen": [round(float(x), 4) for x in origen + lo * paso], "paso": [float(x) for x in paso],
                "forma": [int(x) for x in trozo.shape], "niveles": [float(x) for x in niveles],
                "valores": base64.b64encode(valores.tobytes()).decode()}
    return None


ELEMENTOS = {6: "C", 7: "N", 8: "O", 9: "F", 11: "Na", 12: "Mg", 15: "P", 16: "S", 17: "Cl", 19: "K", 20: "Ca",
             25: "Mn", 26: "Fe", 27: "Co", 28: "Ni", 29: "Cu", 30: "Zn", 34: "Se", 35: "Br", 53: "I"}


def linea_hetatm(k, resn, numero, z, xyz):
    """Una línea HETATM de un átomo de un ligando que mdpocket no ve (--ligands remove): su elemento por nombre"""
    el = ELEMENTOS.get(int(z), "X")
    nombre = f" {el:<3}" if len(el) == 1 else f"{el:<4}"
    return (f"HETATM{k % 100000:5d} {nombre} {resn[:3]:>3} L{numero % 10000:4d}    "
            f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}  1.00  0.00          {el.upper():>2}")


def pdb_visor(lineas, residuos, pesado, de_proteina, de_ligandos, extra=()):
    """El PDB del visor (el primer frame, el de reference.pdb y el mapa): el esqueleto de la proteína (N, CA, C, O: con
    él 3Dmol dibuja la cinta con sus hélices y láminas; antes solo los CA, una traza en la que no se reconocían) y los
    átomos pesados de los ligandos (HETATM). lineas: las ATOM/HETATM de reference.pdb, residuos y pesado: el residuo
    del top de cada una y si no es un H; extra: las de los ligandos que no están en reference.pdb"""
    fuera = []
    for linea, r, p in zip(lineas, residuos, pesado):
        if r in de_proteina and linea[12:16].strip() in ("N", "CA", "C", "O"):
            fuera.append("ATOM  " + linea[6:].rstrip())
        elif r in de_ligandos and p:
            fuera.append("HETATM" + linea[6:].rstrip())
    return "\n".join(fuera + list(extra)) + "\nEND\n"


mapa = mapa_recortado(freq, origen, paso, niveles, [b["idx"] for _, b in a_seguir])
if mapa:
    lineas_ref = [l for l in open(archivo_pdb) if l.startswith(("ATOM", "HETATM"))]
    quitados_lig = [] if con_ligandos else [
        linea_hetatm(k, nombres[r], r, z_atomo[a], coords[0][posicion[a]])
        for k, (r, a) in enumerate(((r, a) for r in ligandos for a in pesados([r])), start=len(lineas_ref) + 1)]
    mapa["pdb"] = pdb_visor(lineas_ref, residuo_de, [z_atomo[a] > 1 for a in quedan], set(proteina),
                            set(ligandos), quitados_lig)
    with open(os.path.join(scratch, "freq_map.json"), "w") as f:
        json.dump(mapa, f, separators=(",", ":"))

replica, condicion = replica_y_condicion(os.getenv("SLURM_SUBMIT_DIR") or ap.work_dir)
comunes_csv = f"{replica},{condicion},{args.tramo or 'all'},{inicio},{fin},{stride},{args.ligands}"
with open(os.path.join(scratch, "curves_level.csv"), "w") as f:
    f.write("# Each followed pocket and site: of its points (the same region at every level), those in a pocket in "
            "at least that fraction of the frames, their volume and the connected parts they make\n")
    f.write("region,replica,condition,range,first_frame,last_frame,stride,ligands,level,points,volume_A3,parts,"
            "part_volumes_A3\n")
    for tipo, b in a_seguir:
        for x in b["curva_niveles"]:
            f.write(f"{etiqueta_region(tipo, b)},{comunes_csv},{x['nivel']:.2f},{x['puntos']},{x['volumen']:g},"
                    f"{len(x['partes'])},{' '.join(f'{v:g}' for v in x['partes'])}\n")
with open(os.path.join(scratch, "curves_volume.csv"), "w") as f:
    f.write("# Each followed pocket and site: the frames in which its volume (fpocket) is at least each value, a "
            "closed frame with 0. frames_without_row: frames with no row of mdpocket (no pocket in the whole "
            "protein), counted as closed\n" if MOTOR == "mdpocket" else
            "# Each followed pocket and site: the frames in which its volume (the space a 1.4 Å probe reaches in its "
            "region, makep engine) is at least each value. frames_without_row: always 0\n")
    f.write("region,replica,condition,range,first_frame,last_frame,stride,ligands,volume_A3,frames_at_least,frames,"
            "fraction,frames_without_row\n")
    for tipo, b in a_seguir:
        for x in b["curva_volumen"]:
            f.write(f"{etiqueta_region(tipo, b)},{comunes_csv},{x['volumen']:g},{x['frames']},{x['de']},"
                    f"{x['fraccion']},{b['frames_sin_fila']}\n")
escribir_puntos(os.path.join(scratch, "pockets.pdb"), bolsillos)
con_puntos = [x for x in sitios if x["puntos"]]
if con_puntos:
    escribir_puntos(os.path.join(scratch, "sites.pdb"), con_puntos, residuo="STE", cadena="S")
with open(os.path.join(scratch, "pockets.pml"), "w") as f:
    f.write("# PyMOL: pymol pockets.pml (in pockets_results/). Each pocket in its color, its number at its centre\n"
            "load reference.pdb, protein\nload pockets.pdb, pockets\nhide everything\nshow cartoon, protein\n"
            "show sticks, protein and not polymer.protein and not hydro\nshow spheres, pockets\n"
            "set sphere_scale, 0.3, pockets\ncolor grey80, pockets\n")
    for i, b in enumerate(bolsillos[:len(estilo.COLORES)]):
        rgb = [int(estilo.COLORES[i][k:k + 2], 16) / 255 for k in (1, 3, 5)]
        f.write(f"set_color pocket{b['id']}, [{rgb[0]:.3f}, {rgb[1]:.3f}, {rgb[2]:.3f}]\n"
                f"color pocket{b['id']}, pockets and resi {b['id']}\n")
    for b in bolsillos[:20]:
        x, y, zz = b["centro"]
        f.write(f"pseudoatom label{b['id']}, pos=[{x}, {y}, {zz}], label={b['id']}\n")
    if con_puntos:  # los sitios de --site, en violeta y con su nombre
        f.write("load sites.pdb, sites\nhide everything, sites\nshow dots, sites\ncolor violet, sites\n")
        for x in con_puntos:
            cx, cy, cz = x["centro"]
            f.write(f'pseudoatom site_label{x["id"]}, pos=[{cx}, {cy}, {cz}], label="{x["nombre"]}"\n')
    f.write("hide nonbonded, label*\nhide nonbonded, site_label*\nset label_size, 20\nzoom pockets\n")
    # Dos niveles del mapa de frecuencia (los de la columna level de curves_level.csv): otro, con isomesh
    f.write("# The frequency map at two levels (level in curves_level.csv). Another one: isomesh level_90, freq, 0.90\n"
            + ("load mdpocket/mdpout_freq_grid.dx, freq\n" if MOTOR == "mdpocket" else "load freq_grid.dx, freq\n")
            + "isomesh level_50, freq, 0.50\ncolor skyblue, level_50\n"
              "isomesh level_70, freq, 0.70\ncolor orange, level_70\n")
    if MOTOR == "makep" and a_seguir and agua and con_agua:   # el agua en los bolsillos: el doble que en agua pura
        f.write("# The water in the pockets (relative to pure water): where it is twice as dense, hydration sites\n"
                "load water_density.dx, water\nisomesh water_2, water, 2.0\ncolor red, water_2\n")


def fichero_sitio(nombre):
    """site_<nombre>.dat sin caracteres que estorben en un nombre de fichero (A:120,A:318 -> A_120_A_318)"""
    return "site_" + re.sub(r"[^A-Za-z0-9_.+-]+", "_", nombre).strip("_") + ".dat"


for tipo, b in a_seguir:
    with open(os.path.join(scratch, f"pocket_{b['id']}.dat" if tipo == "p" else fichero_sitio(b["nombre"])),
              "w") as f:
        f.write(f"# {etiqueta_region(tipo, b)} frame by frame "
                + ("(mdpocket descriptors: volume in Å³, areas in Å²)\n" if MOTOR == "mdpocket" else
                   "(makep engine, volumes in Å³: pock_volume = the space a 1.4 Å probe reaches in its region, "
                   "core_volume = in the region at the frequency of the analysis, enclosed_volume = the part that is "
                   f"a pocket in that frame (it opens at {mb.ABRE:g} Å³ and closes below {mb.CIERRA:g} Å³), "
                   "exposed_fraction = the part of pock_volume that a 3 Å "
                   "probe reaches from outside. area, area_polar, area_apolar (Å²): the solvent accessible surface "
                   "of the atoms that faces that space (N, O, P and their H are polar), apolar_fraction, "
                   "hydropathy_kd: Kyte and Doolittle of the side chains weighted by their area, charge: of the "
                   "residues that face it (from the topology), depth_max and depth_mean (Å): from the outside, "
                   "mouths and mouth_area (Å²): openings to the outside, enclosure: the part of its border that is "
                   "wall, radius_gyration (Å), anisotropy (0 a sphere, 1 a line), buriedness: the fraction of 30 rays "
                   "of 8 Å that hit the protein. donors, acceptors: hydrogen bond donors (N, O with H) and "
                   "acceptors that face it, unpaired_donors, unpaired_acceptors: those without a hydrogen bond to "
                   "another atom the engine sees in that frame. waters: water oxygens in that space, water_density: "
                   "relative to "
                   "pure water, ions: ions in it. pieces: in how many pocket regions of the frame it is, merged: how "
                   "many other pockets share one of them (nan for a site). nan: no space, or no water, in that "
                   "frame)\n"))
        f.write("# time_ns " + " ".join(columnas_desc[1:]) + "\n")
        for t, fila in zip(tiempos, b["serie"]):
            f.write(f"{t:12.4f} " + " ".join(f"{v:g}" for v in fila[1:]) + "\n")
with open(os.path.join(scratch, "residues.dat"), "w") as f:
    f.write("# Residues of each pocket. Followed pockets: fraction of the frames in which they line it. The others: "
            f"heavy atoms within {CERCA_RESIDUO:g} Å of the pocket in the first frame (-)\n")
    f.write("# pocket (or site:<name>)  residue  name  pdb  fraction\n")
    for etiqueta, b in [(str(b["id"]), b) for b in bolsillos] + [(f"site:{x['nombre']}", x) for x in sitios]:
        for x in b["residuos"]:
            fr = "-" if x["frecuencia"] is None else f"{x['frecuencia']:.3f}"
            f.write(f"{etiqueta:>6} {x['residuo']:8d} {x['nombre']:>5} {x['pdb'] or '-':>8} {fr:>7}\n")


def alineado_de(ruta_json):
    """En qué coordenadas está la completa (el .json de fulltraj al lado): 'ref:<sha256 de su referencia>' o, con
    super_ref, 'super:<sha256 de su estructura y su top>:<máscaras>', o None si no se sabe. Dos réplicas con lo mismo
    tienen sus mapas en los mismos puntos de la rejilla global (compare los compara)"""
    try:
        with open(ruta_json) as f:
            m = json.load(f)
        huellas = m.get("huellas") or {}
        sr = m.get("super_ref")
        if sr:
            h = [huellas.get(x) for x in sr[:2]]
            return "super:" + ":".join(h) + ":" + "|".join(str(x) for x in sr[2:]) if all(h) else None
        return "ref:" + huellas[m["referencia"]] if huellas.get(m.get("referencia")) else None
    except (OSError, ValueError, AttributeError, TypeError, KeyError):
        return None


resumen = {"tramo": args.tramo, "inicio": inicio, "fin": fin, "stride": stride, "frames": n_frames,
           "tiempo_ns": [round(float(tiempos[0]), 4), round(float(tiempos[-1]), 4)] if n_frames else None,
           "frecuencia": umbral, "ligandos": args.ligands, "lipidos": args.lipids if membrana else None,
           "quitados": quitado, "rejilla": [float(x) for x in paso],
           "min_puntos": min_puntos, "min_volumen": round(min_puntos * voxel, 3), "descartados": descartados,
           "trozos": k_trozos, "dentro": DENTRO, "motor": MOTOR,
           "alineado": alineado_de(os.path.splitext(archivo_full)[0] + ".json"),
           "motor_parametros": None if MOTOR == "mdpocket" else {
               "paso": mb.PASO, "sonda": mb.SONDA, "sonda_grande": mb.SONDA_GRANDE, "recorte": mb.RECORTE,
               "min_vol_frame": mb.MIN_VOL_FRAME, "min_vol_bolsillo": mb.MIN_VOL_BOLSILLO,
               "frecuencia_ampliada": mb.FRECUENCIA_AMPLIADA, "abre": mb.ABRE, "cierra": mb.CIERRA,
               "cambiados": sorted(k for k in VALORES_MOTOR if getattr(args, k) is not None),
               "radios": "Bondi 1964, H 1.10 (Rowland and Taylor)",
               "sin_radio": sin_radio},
           "agua": ({"frames": con_agua, "sin_casar": sin_casar, "rmsd_max": round(rmsd_agua, 3),
                     "top": agua["top"], "densidad_pura": mb.DENSIDAD_AGUA, "estable": mb.ESTABLE,
                     "capa_superficie": mb.CAPA_SUPERFICIE, "sin_lipidos": lipidos_pared,
                     "densidad_superficie": round(superficie[0] / (superficie[1] * mb.DENSIDAD_AGUA), 3)
                     if superficie[1] else None} if agua
                    else {"motivo": sin_agua}) if MOTOR == "makep" and a_seguir else None,
           "pares": pares_motor if MOTOR == "makep" and a_seguir else None,
           "contacto": CONTACTO, "min_residuo": MIN_RESIDUO, "seguidos": len(seguidos),
           "mayores": min(args.pockets, len(bolsillos)) if MOTOR == "mdpocket" else len(seguidos),
           "frames_ocupacion": int(len(frames_ocup)),
           "cerca_sitio": CERCA_SITIO, "sitio_frames": SITIO_FRAMES,
           "mitades": {"frames": n_mitad} if mitades is not None else None,
           "replica": replica, "condicion": condicion,
           "bolsillos": [{k: v for k, v in b.items() if k not in ("idx", "xyz", "frecuencias", "serie")}
                         for b in bolsillos],
           "sitios": [dict({k: v for k, v in x.items() if k not in ("idx", "xyz", "frecuencias", "serie")},
                           fichero=fichero_sitio(x["nombre"]) if x["seguido"] else None) for x in sitios]}
with open(os.path.join(scratch, "summary.json"), "w") as f:
    json.dump(resumen, f, indent=1)

guardar_meta(scratch, "pockets", archivo_full, inicio, fin, stride, tiempo_por_frame,
             {"tramo": args.tramo, "frecuencia": args.frequency, "bolsillos": args.pockets, "ligandos": args.ligands,
              "max_frames": args.max_frames, "sitios": args.site, "motor": MOTOR, "lipidos": args.lipids,
              "sitios_puntos": [{"nombre": pd["nombre"], "fichero": os.path.abspath(pd["fichero"]),
                                 "sha256": sha256_fichero(pd["fichero"])} for pd in pedidos_puntos] or None,
              "sitio_desde": {"fichero": os.path.abspath(args.site_from), "sha256": sha256_fichero(args.site_from)}
              if ajuste_puntos else None,
              "valores_motor": {k: getattr(args, k) for k in VALORES_MOTOR if getattr(args, k) is not None}
              if MOTOR == "makep" and valores_motor else None})
if MOTOR == "makep":  # el mapa de frecuencia (el mdpout_freq_grid.dx de mdpocket), recortado a lo que no es 0
    mb.escribir_dx(os.path.join(scratch, "freq_grid.dx"), freq, origen, paso,
                   f"fraction of the {n_frames} frames in which each grid point is in a pocket (makep engine)")
    if a_seguir and agua and con_agua:  # el agua en las regiones de los bolsillos, frente al agua pura
        mapa_agua = np.zeros(freq.size)
        mapa_agua[agua["union"]] = densidad_agua / (con_agua * voxel * mb.DENSIDAD_AGUA)
        mb.escribir_dx(os.path.join(scratch, "water_density.dx"), mapa_agua.reshape(freq.shape), origen, paso,
                       f"density of the water oxygens in the regions of the pockets relative to pure water "
                       f"({mb.DENSIDAD_AGUA:g} per A3), over {con_agua} frames (makep engine)")
    if a_seguir:  # cada par de regiones seguidas (fase 4): la correlación de su volumen y los frames juntos
        def texto_region(x):
            return ("pocket " if x[0] == "p" else "site ") + str(x[1])
        with open(os.path.join(scratch, "pairs.csv"), "w") as f:
            f.write("region_a,region_b,volume_r,n_effective,r_ci95_low,r_ci95_high,together_fraction\n")
            for x in pares_motor:
                ic = x["ic95"] or ["", ""]
                f.write(",".join(str(v) for v in [texto_region(x["a"]), texto_region(x["b"]),
                                                  "" if x["r"] is None else x["r"],
                                                  "" if x["n_efectivo"] is None else x["n_efectivo"], ic[0], ic[1],
                                                  "" if x["juntos"] is None else x["juntos"]]) + "\n")

############ LA SALIDA DE MDPOCKET ###########

# mdpocket deja sus ficheros en la carpeta donde corre (mdpout_*: sus nombres sin -o). Aquí corre en trozos: en
# pockets_results/mdpocket/ queda lo que daría una pasada sobre todos los frames (con un trozo, sus ficheros tal cual)
SALIDA = os.path.join(scratch, "mdpocket")
ISO = {"freq": ("freq_iso_0_5.pdb", 0.5), "dens": ("dens_iso_8.pdb", 8.0)}  # M_MDP_DEFAULT_ISO_VALUE_* de mdpocket
DENSIDAD_ATOMO = 2.0  # Å: M_MDP_ATOM_DENSITY_DIST de mdpocket (la caja de cada átomo en all_atom_pdensities.pdb)


def escribir_iso(ruta, rejilla, umbral):
    """Como write_md_grid de mdpocket: los puntos de la rejilla con valor >= umbral, en su orden (x, y, z), con las
    cuentas de mdpocket en float32"""
    xyz = np.float32(origen) + np.argwhere(rejilla >= umbral).astype(np.float32) * np.float32(paso)
    with open(ruta, "w") as f:
        f.writelines(f"ATOM  {n:5d}  C   PTH     1    {x:8.3f}{y:8.3f}{zz:8.3f}{0:6.2f}{0:6.2f}\n"
                     for n, (x, y, zz) in enumerate(xyz.astype(float), start=1))


def densidad_atomos(xyz, dens, frames, o):
    """Como project_grid_on_atoms de mdpocket: B de cada átomo (xyz) = ln(1 + suma de la densidad en los puntos de su
    caja de ± DENSIDAD_ATOMO / (DENSIDAD_ATOMO / paso) / frames) (mdpocket divide dos veces por los frames, y una caja
    que empieza fuera de la rejilla suma 0). Las sumas con una suma acumulada en 3D"""
    forma = np.array(dens.shape)
    lo = np.floor((xyz - DENSIDAD_ATOMO - o) / paso).astype(int)
    hi = np.ceil((xyz + DENSIDAD_ATOMO - o) / paso).astype(int)
    fuera = np.any((lo < 0) | (lo >= forma), axis=1)
    a, b = np.clip(lo, 0, forma - 1), np.clip(hi, 0, forma - 1) + 1
    acum = np.zeros(tuple(forma + 1))
    acum[1:, 1:, 1:] = dens.cumsum(0).cumsum(1).cumsum(2)
    suma = sum(signo * acum[(b if i else a)[:, 0], (b if j else a)[:, 1], (b if k else a)[:, 2]]
               for i, j, k, signo in ((1, 1, 1, 1), (0, 1, 1, -1), (1, 0, 1, -1), (1, 1, 0, -1), (0, 0, 1, 1),
                                      (0, 1, 0, 1), (1, 0, 0, 1), (0, 0, 0, -1)))
    suma[fuera] = 0
    return np.log(1 + suma / (DENSIDAD_ATOMO / paso[0]) / frames)


def escribir_densidades_atomos(origen_pdb, ruta):
    """mdpout_all_atom_pdensities.pdb de todos los frames: las líneas del primer trozo (el mismo PDB) con el B de la
    rejilla sumada. El origen de mdpocket solo se sabe con 3 decimales y, si la caja de un átomo empieza o acaba
    justo en un plano de la rejilla, el resto decide de qué lado cae: en cada eje, el lado que da los B del primer
    trozo con su rejilla"""
    with open(origen_pdb) as f:
        lineas = f.readlines()
    atomos = [i for i, l in enumerate(lineas) if l.startswith(("ATOM", "HETATM"))]
    xyz = np.array([[float(lineas[i][c:c + 8]) for c in (30, 38, 46)] for i in atomos])
    b_trozo = np.array([float(lineas[i][60:66]) for i in atomos])
    lados = [np.array(x) * 4e-4 for x in ((sx, sy, sz) for sx in (-1, 1) for sy in (-1, 1) for sz in (-1, 1))]
    lado = max(lados, key=lambda d: int((np.abs(densidad_atomos(xyz, primer_trozo["dens"], len(trozos[0]),
                                                                origen + d) - b_trozo) < 0.0051).sum()))
    b = densidad_atomos(xyz, rejillas["dens"], n_frames, origen + lado)
    for i, v in zip(atomos, b):
        lineas[i] = f"{lineas[i][:60]}{v:6.2f}{lineas[i][66:]}"
    with open(ruta, "w") as f:
        f.writelines(lineas)


def bloques(ruta, fin):
    """Los bloques de un fichero de mdpocket que acaban con la línea fin (uno por frame)"""
    res, actual = [], []
    with open(ruta) as f:
        for l in f:
            actual.append(l)
            if l.rstrip("\n") == fin:
                res.append(actual)
                actual = []
    return res, actual


def juntar_seguimiento(tipo, b, destino):
    """Los ficheros del seguimiento de una región (mdpocket --selected_pocket) de todos los trozos uno detrás de otro:
    sin el primer frame de los trozos 2..k (el primero de la trayectoria, repetido) y con el número de frame de toda
    la trayectoria (snapshot desde 1, MODEL desde 0). Los descriptores, por su snapshot: el frame sin ningún bolsillo
    no tiene fila (como mdpocket). Las PDB por frame, con gzip (son de decenas de MB)"""
    os.makedirs(destino)
    trozo = [os.path.join(trabajo, f"{tipo}{b['id']}c{i:02d}") for i in range(k_trozos)]
    shutil.copyfile(os.path.join(trozo[0], "pk.pdb"), os.path.join(destino, "selected_pocket.pdb"))
    with open(os.path.join(destino, "mdpout_descriptors.txt"), "w") as f:
        antes = 0  # los frames de la trayectoria de los trozos anteriores
        for i, c in enumerate(trozo):
            with open(os.path.join(c, "m_descriptors.txt")) as g:
                cabecera = g.readline()
                filas = [l for l in g if l.strip()]
            if i == 0:
                f.write(cabecera)
            for l in filas:
                snapshot, resto = l.split(None, 1)
                if i and int(snapshot) == 1:
                    continue
                f.write(f"{antes + int(snapshot) - (1 if i else 0)} {resto}")
            antes += len(trozos[i]) - (1 if i else 0)
    # m_mdpocket.pdb: las esferas de cada frame y "ENDMDL" y una línea en blanco, sin MODEL
    with gzip.open(os.path.join(destino, "mdpout_mdpocket.pdb.gz"), "wt") as f:
        for i, c in enumerate(trozo):
            frames, _ = bloques(os.path.join(c, "m_mdpocket.pdb"), "")
            for bloque in frames[1 if i else 0:]:
                f.writelines(bloque)
    # m_mdpocket_atoms.pdb: "MODEL        k" (desde 0) ... "ENDMDL" por frame
    n = 0
    with gzip.open(os.path.join(destino, "mdpout_mdpocket_atoms.pdb.gz"), "wt") as f:
        for i, c in enumerate(trozo):
            frames, resto = bloques(os.path.join(c, "m_mdpocket_atoms.pdb"), "ENDMDL")
            for bloque in frames[1 if i else 0:]:
                f.writelines(f"MODEL        {n}\n" if l.startswith("MODEL") else l for l in bloque)
                n += 1
            if i == k_trozos - 1:
                f.writelines(resto)
    return n


if MOTOR == "mdpocket":
    os.makedirs(SALIDA)
    if k_trozos == 1:
        for nombre in ("freq", "dens"):
            shutil.copyfile(os.path.join(carpetas[0], f"m_{nombre}.dx"),
                            os.path.join(SALIDA, f"mdpout_{nombre}_grid.dx"))
            iso = ISO[nombre][0]
            shutil.copyfile(os.path.join(carpetas[0], f"m_{iso}"), os.path.join(SALIDA, f"mdpout_{iso}"))
        shutil.copyfile(os.path.join(carpetas[0], "m_all_atom_pdensities.pdb"),
                        os.path.join(SALIDA, "mdpout_all_atom_pdensities.pdb"))
    else:
        for nombre in ("freq", "dens"):
            escribir_dx(os.path.join(SALIDA, f"mdpout_{nombre}_grid.dx"), cabeceras[nombre],
                        rejillas[nombre].ravel(), f"the sum of {k_trozos} runs of mdpocket on parts of the {n_frames} "
                        "frames (see README.txt)")
            escribir_iso(os.path.join(SALIDA, f"mdpout_{ISO[nombre][0]}"), rejillas[nombre], ISO[nombre][1])
        escribir_densidades_atomos(os.path.join(carpetas[0], "m_all_atom_pdensities.pdb"),
                                   os.path.join(SALIDA, "mdpout_all_atom_pdensities.pdb"))
    carpetas_seguidas = []
    for tipo, b in a_seguir:
        carpeta = f"pocket_{b['id']}" if tipo == "p" else fichero_sitio(b["nombre"])[:-4]
        n = juntar_seguimiento(tipo, b, os.path.join(SALIDA, carpeta))
        if n != n_frames:
            print(f"- WARNING: mdpocket/{carpeta}/mdpout_mdpocket_atoms.pdb.gz has {n} frames, {n_frames} expected")
        carpetas_seguidas.append((carpeta, etiqueta_region(tipo, b)))
    que_ve = ["protein"] + (["ligands"] if con_ligandos and ligandos else []) + (["lipids"] if lipidos_pared else [])
    que_ve = ", ".join(que_ve[:-1]) + " and " + que_ve[-1] if len(que_ve) > 1 else que_ve[0]
    referencia = os.path.abspath(os.path.join(RESULTADOS, "reference.pdb"))  # donde queda tras copiarlo del scratch


    def parrafo(texto):
        return textwrap.fill(texto, 116).split("\n") + [""]


    lineas = (parrafo(f"mdpocket (fpocket 4) output, as one run of mdpocket on the {n_frames} frames would leave it: "
                      f"frames {inicio}-{fin} of {os.path.basename(archivo_full)}, one out of {stride}, "
                      f"{que_ve} without "
                      f"{', '.join(quitado[:-1])} and {quitado[-1]} (the atoms of ../reference.pdb).")
              + parrafo(f"makep ran mdpocket in {k_trozos} parts at the same time, each one starting with the first "
                        "frame (the grid comes from it), and put them together here: the grids are the sum of the "
                        "parts minus "
                        "the copies of the first frame (the same as one run), the iso files and the B factors of "
                        "mdpout_all_atom_pdensities.pdb come from them as mdpocket makes them, and the files of each "
                        "followed pocket are the parts one after the other, numbered over all the frames."
                        if k_trozos > 1 else "makep ran mdpocket once: these are its files as it wrote them.")
              + ["Pocket exploration (mdpocket on all the frames):",
                 "  mdpout_freq_grid.dx             fraction of the frames with a pocket at each grid point (0-1)",
                 "  mdpout_dens_grid.dx             mean number of alpha sphere centres around each grid point",
                 "  mdpout_freq_iso_0_5.pdb         the grid points in a pocket in at least half of the frames",
                 "  mdpout_dens_iso_8.pdb           the grid points with a density of 8 or more",
                 "  mdpout_all_atom_pdensities.pdb  the first frame with the pocket density around each atom as B "
                 "factor",
                 "",
                 "Pocket characterization (mdpocket --selected_pocket), a folder for each pocket and site that makep "
                 "followed:"]
              + [f"  {c + '/':<30} {etiqueta}" for c, etiqueta in carpetas_seguidas]
              + ["  with:",
                 "    selected_pocket.pdb           the grid points given to mdpocket (that pocket of "
                 "../pockets.pdb, or "
                 "that site)",
                 "    mdpout_descriptors.txt        its descriptors frame by frame (volume, areas, alpha spheres...)",
                 "    mdpout_mdpocket.pdb.gz        its alpha spheres in each frame (PyMOL reads it as it is, "
                 "gunzip it "
                 "for VMD)",
                 "    mdpout_mdpocket_atoms.pdb.gz  the atoms that line it in each frame", ""]
              + parrafo("To run mdpocket again (on a pocket of your own, for example), in another folder (it writes "
                        "the "
                        "same file names). This mdpocket copies each argument into 8 bytes and crashes, now or at the "
                        "end, if one is longer than 7 letters (the program name included), and it crashes with a "
                        "NetCDF "
                        "trajectory. So: a DCD with the atoms of reference.pdb, with cpptraj,")
              + [f"  parm {os.path.abspath(archivo_top)}",
                 f"  trajin {os.path.abspath(archivo_full)} {inicio} {fin} {stride}",
                 f"  strip !(:{indices_to_cpptraj_mask(quedan_res)})", "  trajout t.dcd dcd", ""]
              + parrafo("and mdpocket from bash with a short name and short file names (-w pk.pdb: follow the grid "
                        "points "
                        "of pk.pdb, in ATOM records, as selected_pocket.pdb, mdpocket does not read HETATM there):")
              + [f"  cp {referencia} ref.pdb",
                 f"  (exec -a mdp {MDPOCKET} -t t.dcd -O dcd -f ref.pdb)",
                 f"  (exec -a mdp {MDPOCKET} -t t.dcd -O dcd -f ref.pdb -w pk.pdb)"])
    with open(os.path.join(SALIDA, "README.txt"), "w") as f:
        f.write("\n".join(lineas) + "\n")

############ PLOTS ###########

if a_seguir:
    print("- Making plots...")
    estilo.aplicar()
    col = {n: j for j, n in enumerate(columnas_desc)}

    # Volumen de cada bolsillo seguido en el tiempo, y aparte el de los sitios de --site
    for nombre_fig, tipo_fig in (("pocket_volume", "p"), ("site_volume", "s")):
        lista = [(t, b) for t, b in a_seguir if t == tipo_fig][:len(estilo.COLORES)]
        if not lista:
            continue
        fig, ax = estilo.figura(estilo.DOS_COLUMNAS if len(lista) > 2 else estilo.UNA_COLUMNA)
        for i, (t, b) in enumerate(lista):
            estilo.serie_temporal(ax, tiempos, b["serie"][:, col["pock_volume"]], i, etiqueta_region(t, b),
                                  alfa=0.15 if len(lista) > 1 else 0.25)
        estilo.eje_tiempo(ax)
        ax.set_ylabel(("Pocket" if tipo_fig == "p" else "Site") + " volume (Å³)")
        ax.set_ylim(bottom=0)
        estilo.leyenda(ax, loc="upper left", bbox_to_anchor=(1.0, 1.0), siempre=tipo_fig == "s")
        estilo.guardar(fig, os.path.join(plots, nombre_fig))

    # Las dos curvas de cada región seguida: cuánto espacio es bolsillo en al menos cada nivel de frecuencia, y en qué
    # parte de los frames su volumen llega a cada valor (curves_level.csv y curves_volume.csv)
    lista = a_seguir[:len(estilo.COLORES)]
    fig, (ax1, ax2) = estilo.figura(estilo.DOS_COLUMNAS, estilo.ALTO, ncols=2)
    for i, (t, b) in enumerate(lista):
        ax1.plot([x["nivel"] for x in b["curva_niveles"]], [x["volumen"] for x in b["curva_niveles"]],
                 color=estilo.color(i), label=etiqueta_region(t, b))
        ax2.plot([x["volumen"] for x in b["curva_volumen"]], [100 * x["fraccion"] for x in b["curva_volumen"]],
                 color=estilo.color(i), drawstyle="steps-post")
    ax1.set_xlabel("Frequency level (fraction of the frames)")
    ax1.set_ylabel("Volume in a pocket at least that often (Å³)")
    ax1.set_ylim(bottom=0)
    ax2.set_xlabel("Volume per frame (Å³)")
    ax2.set_ylabel("Frames with at least that volume (%)")
    ax2.set_ylim(0, 100)
    estilo.leyenda(ax1, loc="upper right", siempre=True)
    estilo.guardar(fig, os.path.join(plots, "curves"))

    # Residuos que forman cada bolsillo seguido (fracción de frames)
    # Cada bolsillo con su parte de las columnas (sus residuos más frecuentes): si no, con muchos al 100 % los
    # primeros bolsillos se las quedan todas
    cupo = max(5, MAX_RESIDUOS_MAPA // len(a_seguir))
    usados = sorted({x["residuo"] for _, b in a_seguir for x in b["residuos"][:cupo]})
    if usados:
        mapa = np.zeros((len(a_seguir), len(usados)))
        for i, (_, b) in enumerate(a_seguir):
            for x in b["residuos"]:
                if x["residuo"] in usados:
                    mapa[i, usados.index(x["residuo"])] = x["frecuencia"]
        ancho = min(estilo.DOS_COLUMNAS, max(estilo.UNA_COLUMNA, 1.2 + 0.11 * len(usados)))
        fig, ax = estilo.figura(ancho, 0.9 + 0.22 * len(a_seguir))
        tono = LinearSegmentedColormap.from_list("tono", ["#FFFFFF", estilo.COLORES[0]])
        im = ax.imshow(mapa, aspect="auto", cmap=tono, vmin=0, vmax=1, interpolation="nearest")
        ax.set_yticks(range(len(a_seguir)))
        ax.set_yticklabels([etiqueta_region(t, b) for t, b in a_seguir])
        ax.set_xticks(range(len(usados)))
        varias = len({clave(r).split(":", 1)[0] for r in usados if clave(r)}) > 1
        ax.set_xticklabels([etiqueta_corta(r, varias) for r in usados], rotation=90, fontsize=6)
        ax.tick_params(length=0)
        for s in ax.spines.values():
            s.set_visible(False)
        barra = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02)
        barra.set_label("Frames lining it")
        barra.outline.set_visible(False)
        estilo.guardar(fig, os.path.join(plots, "pocket_residues"))

print(f"- Results in {RESULTADOS}/ and plots in {PLOTS}/ (pockets_results/pockets.pml opens them in PyMOL)")
shutil.rmtree(trabajo, ignore_errors=True)
print("")
print("THE ANALYSIS HAS FINISHED")
ap.log_elapsed()
