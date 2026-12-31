# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
El estado en disco de cada paso del proyecto (la minimización, la equilibración, las réplicas): una regla para todos
los que lo preguntan (makep status, report, makep system, replicas, min y derivar), sin imprimir nada: devuelve rutas
y quien lo usa lo pinta.
Se llama flujo y no estado: "estado" es en todos esos ficheros el estado de system.conf ([state X]) o el de SLURM.
"""

import collections
import glob
import os
import sys

if __package__ in (None, ""):
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    from modulos.config import JOBS_PATH
else:
    from .config import JOBS_PATH

if JOBS_PATH not in sys.path:
    sys.path.insert(0, JOBS_PATH)
from utils import EXT_RESTART, paso_amber_acabado  # noqa: E402
import sistema_utils as su  # noqa: E402


# ------------------------------------------------------------------------------------------------ minimización
def restart_min2(carpeta, nombre):
    """<nombre>_min2 con cualquier extensión de restart en la carpeta, no vacío, o None: la minimización hecha para
    makep status, report, makep system, replicas y min (status, report, replicas y makep system miraban solo que
    existiera, y un min2 vacío era una minimización hecha)"""
    for ext in EXT_RESTART:
        ruta = os.path.join(carpeta, f"{nombre}_min2{ext}")
        if os.path.isfile(ruta) and os.path.getsize(ruta):
            return ruta
    return None


# ------------------------------------------------------------------------------------------------ equilibración
# El último paso de una equilibración, por preferencia: el de makep (eq_press) y los de antes de makep (eq1 ... eq6)
FINALES_EQ = ("eq_press", "eq_6", "eq6")


def restart_eq(carpeta="."):
    """El restart con que acabó la equilibración de esa carpeta, o None: <x>eq_press (o el eq_6 / eq6 de una de antes
    de makep) con una extensión de restart, no vacío y con su paso acabado (utils.paso_amber_acabado). Un trozo no
    vale (<x>_eq_press_part1.rst: lo deja sub_eq.sh cuando pmemd.cuda para por la caja, y el paso sigue en el
    siguiente). Eran tres reglas: status (cualquier *eq_press*), makep replicas (*eq_press.rst o *eq_6.rst, sin mirar
    si el paso acabó: un pmemd que se caía en el NPT dejaba "eq done") y derivar (el de su nombre)"""
    for base in FINALES_EQ:
        for ext in EXT_RESTART:
            for f in sorted(glob.glob(os.path.join(glob.escape(carpeta), f"*{base}{ext}"))):
                if os.path.getsize(f) and paso_amber_acabado(f):
                    return os.path.normpath(f)
    return None


# ------------------------------------------------------------------------------------------------ réplicas
def con_ficheros(carpeta):
    """¿Hay algún fichero dentro (también en sus subcarpetas)? Un enlace a una carpeta cuenta (os.walk no entra en
    él): una rN/prod enlazada a otro disco es una réplica"""
    return any(nombres or any(os.path.islink(os.path.join(d, x)) for x in subcarpetas)
               for d, subcarpetas, nombres in os.walk(carpeta))


def es_replica(ruta):
    """¿Es esa carpeta (rN) una réplica? Con algún fichero dentro: una vacía la dejaba un makep replicas que fallaba
    al copiar (rN/eq y rN/prod vacías). status, report y makep min --with-replicas la contaban y makep replicas no"""
    return os.path.isdir(ruta) and con_ficheros(ruta)


# ------------------------------------------------------------------------------------------------ compuertas
# Lo que para un comando hasta que el usuario lo decide: su nombre, su opción --ignore-..., por cada comando
# que para (min, replicas, prod) la ayuda de esa opción en él, y lo que dicen makep status y makep system en su Next
# (siguiente; None si depende de lo que encontró: el de min_check lo escribe status). anadir_opciones las pone en el
# parser del comando
Compuerta = collections.namedtuple("Compuerta", "nombre opcion ayudas siguiente")
COMPUERTAS = (
    Compuerta("protonation", "--ignore-protonation-check", {
        "min": "Minimize even if the protonation on the built model (protonation_check.txt of the build) gives another "
               "charge state to some residue: the states stay as they were built (and makep replicas does not ask "
               "again for this build)",
        "replicas": "Start the replicas even if the protonation on the built model (protonation_check.txt of the "
                    "build) gives another charge state to some residue: the states stay as they were built"},
        "read {fichero}: put its lines in [protonation] and makep system build -q <queue> --overwrite, or keep the "
        "states as built with makep min (or replicas) ... --ignore-protonation-check"),
    Compuerta("stereo", "--ignore-stereo-check", {
        "min": "Minimize even if a ligand has stereocentres in the other configuration than in its CCD (a docking "
               "pose of another stereoisomer, system.json of the build): it is simulated as it is in the structure "
               "(and makep replicas does not ask again for this build)",
        "replicas": "Start the replicas even if a ligand has stereocentres in the other configuration than in its CCD "
                    "(system.json of the build): it is simulated as it is in the structure"},
        "fix the ligand flagged above (another stereoisomer than that of its code in the CCD) in the structure, or "
        "give it the code of that stereoisomer, and makep system build -q <queue> --overwrite. Or simulate it as it "
        "is with makep min (or replicas) ... --ignore-stereo-check"),
    Compuerta("min_check", "--ignore-min-check", {
        "replicas": "Start the replicas even if the check of the minimization (min_check.json: rings pierced by a "
                    "bond, inverted chiral centres, cis/trans flips) found problems"}, None),
    Compuerta("eq_check", "--ignore-eq-check", {
        "prod": "Start from an equilibration whose check (eq_check.json: density, temperature, structure) found "
                "problems"}, None),
)


def anadir_opciones(parser, comando):
    """Las opciones --ignore-... de las compuertas que paran ese comando (min, replicas, prod), en su orden"""
    for c in COMPUERTAS:
        if comando in c.ayudas:
            parser.add_argument(c.opcion, action="store_true", dest=c.opcion[2:].replace("-", "_"),
                                help=c.ayudas[comando])


def siguiente(nombre, **datos):
    """El Next de makep status y makep system cuando para esa compuerta (con sus datos: el fichero de la protonación,
    relativo a donde se dice). Cada uno tenía su frase"""
    return next(c.siguiente for c in COMPUERTAS if c.nombre == nombre).format(**datos)


def comprobar_build(bdir, estado, orden, args, por):
    """Las compuertas del build para makep min y makep replicas (por: "makep min"): la protonación sobre el modelo
    (su.comprobar_protonacion) y los estereoisómeros de los ligandos (su.comprobar_estereo). Las dos, para decir todo
    lo que para. True si se sigue. orden: el comando que se repite con la opción (lo que dice cada una)"""
    return all([su.comprobar_protonacion(bdir, estado, orden, args.ignore_protonation_check, args.dry_run,
                                         por + " --ignore-protonation-check"),
                su.comprobar_estereo(bdir, estado, orden, args.ignore_stereo_check, args.dry_run,
                                     por + " --ignore-stereo-check")])


# ------------------------------------------------------------------------------------------------ tipos de proyecto
# Los pasos de cada tipo de proyecto, en orden. Un proyecto derivado (makep system derive) no tiene makep min:
# cada réplica parte de su frame del padre y minimiza alrededor del ligando nuevo al empezar su equilibración (el
# protocolo "derived" de restricciones.PROTOCOLOS), y verify mira antes que el entorno del padre no cambió. Un tipo
# nuevo (un sistema preparado fuera con su eq...) es otra entrada, y status, makep system y min siguen sus pasos
FLUJOS = {"normal": ("build", "min", "replicas"), "derived": ("build", "verify", "replicas")}
# La orden de cada paso tras el build, para el Next de makep status, makep system y min ({n}: las réplicas)
ORDENES = {"min": "makep min -q <queue>",
           "verify": "makep system verify (the environment of the parent, unchanged)",
           "replicas": "makep replicas -n {n} -q <queue>"}


def tipo(bdir):
    """El tipo de proyecto (una clave de FLUJOS) del de esa carpeta de build: "derived" si lo hizo makep system
    derive (su derive.json)"""
    import derivacion  # aquí: la mayoría de los que importan flujo no lo necesitan
    return "derived" if derivacion.es_derivado(bdir) else "normal"


def tiene(tipo_proyecto, paso):
    """¿Ese tipo de proyecto tiene ese paso? (un derivado no tiene "min")"""
    return paso in FLUJOS[tipo_proyecto]


def ordenes(tipo_proyecto, desde=None, hasta=None, n=3):
    """El Next de los pasos de ese tipo tras el build, de desde a hasta (los dos incluidos; sin ellos, todos), unidos
    con ", then ". n: las réplicas que se proponen"""
    pasos = [p for p in FLUJOS[tipo_proyecto] if p in ORDENES]
    pasos = pasos[pasos.index(desde) if desde else 0:pasos.index(hasta) + 1 if hasta else None]
    return ", then ".join(ORDENES[p].format(n=n) for p in pasos)
