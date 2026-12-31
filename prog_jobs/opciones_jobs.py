# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Las opciones propias de los jobs con "params" en JOBS_CONFIG, en una tabla: de aquí salen sus argumentos de makep
submit-<job> (submit_job.create_parser), sus "opciones" de JOBS_CONFIG, sus claves de makep.conf con su conversor
(sim_config.CLAVES) y las listas de las que llevan un fichero (sim_config.CLAVES_FICHERO, submit_job.OPCIONES_FICHERO).
Antes cada opción se escribía en cinco sitios y uno se olvidaba sin que nada fallara.

Una opción nueva de un job de estos: su fila aquí y su argumento en el script del job. Los jobs de
antes (rmsd, sasa, mmgbsa, measures, el method y el target de cluster) siguen con sus opciones en create_parser y sus
claves propias en MAKEP_PARAMS (las de sus análisis ya hechos). Los umbrales de las interacciones salen de umbrales.py.

Biblioteca estándar y Python 3.7: lo importa el portal.
"""

import argparse
from collections import namedtuple

from utils import AYUDA_FRAMES, parsear_frames
from sitio_comun import AYUDA_SITIO, AYUDA_SITIO_DESDE, AYUDA_SITIO_PUNTOS, leer_sitio, leer_sitio_puntos

# ---------------------------------------------------------------------------------------------------- conversores
# Los de makep.conf: un ValueError con el porqué ("must be ..."). La línea de órdenes usa los mismos con tipo_argparse
# (que lo que acepta una lo acepte la otra), salvo las opciones de antes con su propio tipo de argparse (abajo).
SI = {"yes", "si", "sí", "true", "1", "on"}
NO = {"no", "false", "0", "off"}


def _bool(valor):
    v = valor.strip().lower()
    if v in SI:
        return True
    if v in NO:
        return False
    raise ValueError("must be yes/no")


def _int_positivo(valor):
    n = int(valor)
    if n < 1:
        raise ValueError("must be an integer >= 1")
    return n


def _entero_no_negativo(valor):
    n = int(valor)
    if n < 0:
        raise ValueError("must be an integer >= 0")
    return n


def _float_positivo(valor):
    x = float(valor)
    if x <= 0:
        raise ValueError("must be a number > 0")
    return x


def _ph(valor):
    x = float(valor)
    if not 0 <= x <= 14:
        raise ValueError("must be between 0 and 14")
    return x


def _fraccion(valor):
    x = float(valor)
    if not 0 <= x < 1:
        raise ValueError("must be a number from 0 to less than 1")
    return x


def _bloques(valor):
    n = int(valor)
    if n < 2:
        raise ValueError("must be an integer >= 2")
    return n


def _porcentaje(valor):
    x = float(valor)
    if not 0 < x <= 100:
        raise ValueError("must be between 0 and 100")
    return x


def _real_entre(lo, hi):
    """Un número entre lo y hi, los dos incluidos (las opciones del motor de bolsillos: fuera de ahí, un error)"""
    def conv(valor):
        x = float(valor)
        if not lo <= x <= hi:
            raise ValueError(f"must be a number from {lo:g} to {hi:g}")
        return x
    return conv


def _opcion(*validas):
    def conv(valor):
        if valor not in validas:
            raise ValueError(f"must be one of: {', '.join(validas)}")
        return valor
    return conv


def _texto(valor):
    return valor


def mascara(valor):
    """Una máscara de átomos (--strip-mask, --super-mask, --super-ref-mask, --protein-mask): en una línea, porque
    acaba en la entrada de cpptraj, donde un salto de línea es otra orden. Lo demás (espacios, $, comillas) pasa como
    está. La misma regla en la línea de órdenes, en makep.conf y en los metadatos que relee --outdated
    (jobs.error_mascaras)"""
    if "\n" in valor or "\r" in valor:
        raise ValueError("must be a mask in one line, and it has a line break")
    return valor


def _sitios(valor):
    """site = quinone=A:120,A:318 FAD (pockets): los sitios separados por espacios, cada uno como en --site"""
    sitios = valor.split()
    for x in sitios:
        leer_sitio(x)  # ValueError si no vale
    return sitios


def _sitios_puntos(valor):
    """site_points = bolsillo=pocket.pdb (pockets): los sitios por puntos separados por espacios, como --site-points"""
    sitios = valor.split()
    for x in sitios:
        leer_sitio_puntos(x)  # ValueError si no vale
    return sitios


def tipo_argparse(conv, nombre):
    """Un conversor de makep.conf como type de argparse: la línea de órdenes y makep.conf aceptan lo mismo (antes
    `--min-occupancy 150` o `--cutoff -1` pasaban por la CLI y makep.conf los rechazaba)"""
    def tipo(valor):
        try:
            return conv(valor)
        except ValueError as e:
            raise argparse.ArgumentTypeError(f"{valor!r} {e}" if "must" in str(e) else str(e))
    tipo.__name__ = nombre  # argparse: "invalid <clave> value"
    return tipo


# Los tipos de argparse de las opciones de antes (su mensaje es otro: "it must be ...")
def positive_int(value):
    n = int(value)
    if n < 1:
        raise argparse.ArgumentTypeError("it must be an integer >= 1")
    return n


def non_negative_int(value):
    n = int(value)
    if n < 0:
        raise argparse.ArgumentTypeError("it must be an integer >= 0")
    return n


def percentage(value):
    x = float(value)
    if not 0 < x <= 100:
        raise argparse.ArgumentTypeError("it must be a number between 0 and 100")
    return x


def site(value):
    """Un --site de pockets: la sintaxis aquí, los residuos al enviar (con el top)"""
    try:
        leer_sitio(value)
    except ValueError as e:
        raise argparse.ArgumentTypeError(str(e))
    return value


def site_puntos(value):
    """Un --site-points de pockets: la sintaxis aquí, el fichero al enviar (validar_envio.validar_envio)"""
    try:
        leer_sitio_puntos(value)
    except ValueError as e:
        raise argparse.ArgumentTypeError(str(e))
    return value


def frames_cli(valor):
    """--frames de rst2pdb: la sintaxis aquí, los frames de la trayectoria al enviar"""
    try:
        parsear_frames(valor)
    except ValueError as e:
        raise argparse.ArgumentTypeError(str(e))
    return valor.replace(" ", "")


# ---------------------------------------------------------------------------------------------------- la tabla
# Una fila por opción:
#   dest     el nombre en el Namespace, la clave de makep.conf y la de MAKEP_PARAMS (envia_job pasa --<dest> al job)
#   flags    sus nombres en la línea de órdenes (el primero sale en la ayuda); alias: los de antes, ocultos
#   ayuda    tal como se lee ("%" es un %: al añadirla se escapa)
#   cli      el type de argparse: CONF (el conversor de makep.conf con tipo_argparse), uno de los de arriba, o None
#   conf     el conversor de makep.conf; None: solo en la línea de órdenes (para una vez)
#   fichero  la opción lleva ficheros: su ruta, absoluta desde la carpeta donde se da (o la del makep.conf)
#   accion   "store_true", "lista" (cli.Lista: se repite y toma varios valores) o None
#   nargs, metavar, choices: los de argparse
CONF = "conf"
Opcion = namedtuple("Opcion", "dest flags ayuda cli conf fichero accion nargs metavar choices alias")


def op(dest, flags, ayuda, cli=CONF, conf=None, fichero=False, accion=None, nargs=None, metavar=None, choices=None,
       alias=()):
    return Opcion(dest, tuple(flags), ayuda, cli, conf, fichero, accion, nargs, metavar, choices, tuple(alias))


# Un mismo dest en varios jobs: el mismo conversor (makep.conf tiene una clave para todos)
_STRIDE = _int_positivo
_CUTOFF = _float_positivo
_WATERS = _int_positivo
_MAX_FRAMES = _entero_no_negativo
_LIGAND = _texto
_AYUDA_LIGAND = "Only these ligands: names or tags separated by commas, e.g. FAD,NAD#2 (default: all)"
_AYUDA_MAX_FRAMES = "Frames analysed at most when --stride is not given (0 = all, default: {})"
_AYUDA_STRIDE_TROZOS = "One frame out of N of the chunks (default: the smallest that keeps --max-frames)"


def _stride(ayuda):
    return op("stride", ["--stride"], ayuda, cli=positive_int, conf=_STRIDE)


def _max_frames(ayuda):
    return op("max_frames", ["--max-frames"], ayuda, cli=non_negative_int, conf=_MAX_FRAMES)


def _ligand():
    return op("ligand", ["--ligand"], _AYUDA_LIGAND, cli=None, conf=_LIGAND, alias=["--ligando"])


# Los valores del motor de makep en pockets (--engine makep; por defecto, los de motor_bolsillos.py)
_MOTOR = (
    ("grid_step", _real_entre(0.2, 1.0), "Å between the points of the grid (default: 0.5. 0.25 is about 8 times "
                                         "slower)"),
    ("probe", _real_entre(0.5, 3.0), "Å: the probe, the space it reaches is the volume (default: 1.4)"),
    ("large_probe", _real_entre(1.5, 8.0), "Å: the probe that defines the outside of a pocket (default: 3)"),
    ("trim", _real_entre(0.0, 3.0), "Å: closer than this to the outside is not a pocket (default: 1)"),
    ("min_frame_volume", _real_entre(0.0, 500.0), "Å³: a pocket region of one frame, at least (default: 10)"),
    ("min_pocket_volume", _real_entre(1.0, 5000.0), "Å³: a region of the map, at least, to be a pocket (default: 30)"),
    ("expanded_frequency", _porcentaje, "%: each pocket takes the points joined to it in a pocket in at least this % "
                                        "of the frames, for its volume per frame (default: 10)"),
    ("open_volume", _real_entre(1.0, 5000.0), "Å³ of pocket in its region: it opens (default: --min-pocket-volume)"),
    ("close_volume", _real_entre(0.0, 5000.0), "Å³: it closes below this (default: --min-frame-volume)"),
)

OPCIONES = {
    "fulltraj": [
        op("full", ["--full"], "Rebuild it from scratch. Without this, if there is already a *mdfull.nc with the same "
           "reference, strip mask and super_ref, its frames are reused and only the new chunks are processed",
           cli=None, accion="store_true", alias=["--completa"]),
    ],
    "rst2pdb": [
        op("pdb_frames", ["--frames"], AYUDA_FRAMES + " (instead of the restarts of the folder)", cli=frames_cli,
           metavar="FRAMES"),
        op("multimodel", ["--multimodel"], "With --frames, all of them in one PDB with a MODEL per frame (default: a "
           "PDB each)", cli=None, accion="store_true"),
        op("restarts", ["--rst", "--restarts"], "Only these restarts of the folder, not all of them (the PDB of the "
           "others stay as they are): file names or steps, x_md10.rst x_eq6.rst or md10,eq6 (md1 is not x_md10.rst). "
           "They are fitted to the same reference as when all are done", cli=None, nargs="+", metavar="RST"),
        op("membrane_view", ["--membrane-view"], "With a membrane: nothing fitted, the protein in the centre of the "
           "box plane and the bilayer flat at mid-height (to see the protein turn, tilt or anchor)", cli=None,
           conf=_bool, accion="store_true"),
    ],
    "cluster": [
        _max_frames("Above it the stride goes up (the matrix of pairs of hieragglo grows as frames²; 0 = no limit, "
                    "default: 10000)"),
        op("protein_mask", ["--protein-mask"], "The atoms of the protein clustering, an Amber mask (:1-120@CA,C,N,O). "
           "Default: the backbone (CA, C, N, O) of the protein residues", conf=mascara, metavar="MASK"),
    ],
    "pca": [
        op("modes", ["--modes"], "Principal components exported as a PDB each, the motion between its two extremes "
           "(default: 2)",
           cli=positive_int, conf=_int_positivo),
    ],
    "pockets": [
        _stride("One frame out of N (default: the smallest that keeps --max-frames frames)"),
        _max_frames("At most this many frames: above it the stride goes up (default: 1000, 0 = no limit). With 13 600 "
                    "atoms mdpocket takes about 1.6 s per frame, and each followed pocket about 5 s per frame more (in "
                    "parallel on the CPUs of the job)"),
        op("frequency", ["--frequency"], "A grid point is part of a pocket if it is in a pocket in at least this % of "
           "the frames (default: 50)", cli=percentage, conf=_porcentaje),
        op("pockets", ["--pockets"], "Pockets followed frame by frame, the N largest and the pocket of each ligand: "
           "volume and lining residues. With mdpocket the default is 0, none (only the map of pockets and the --site): "
           "following is the slow step. With --engine makep any number but 0 follows all of them, by default too",
           cli=non_negative_int, conf=_entero_no_negativo),
        op("ligands", ["--ligands"], "keep: the ligands are part of the structure and the pockets are the empty space "
           "left (default). remove: also their sites (the report says what fills each pocket)", cli=None,
           conf=_opcion("keep", "remove"), choices=["keep", "remove"]),
        op("site", ["--site"], AYUDA_SITIO, cli=site, conf=_sitios, accion="lista", nargs="+", metavar="SITE"),
        op("site_points", ["--site-points"], AYUDA_SITIO_PUNTOS, cli=site_puntos, conf=_sitios_puntos, accion="lista",
           nargs="+", metavar="[NAME=]PDB"),
        op("site_from", ["--site-from"], AYUDA_SITIO_DESDE, cli=None, conf=_texto, fichero=True, metavar="PDB"),
        op("engine", ["--engine"], "mdpocket (default) or makep: the grid engine of makep (the volume that a 1.4 Å "
           "probe reaches, 0.5 Å grid, every pocket followed; about 2 s per frame with 3000 atoms, in parallel on the "
           "CPUs of the job)", conf=_opcion("mdpocket", "makep")),
        op("lipids", ["--lipids"], "content: the lipids are removed and the report says how much of each pocket they "
           "fill (default). wall: they stay as part of the structure, so the grooves that face the membrane are not "
           "pockets", conf=_opcion("content", "wall")),
    ] + [op(dest, ["--" + dest.replace("_", "-")], "With --engine makep. " + texto, conf=conv)
         for dest, conv, texto in _MOTOR],
    "hydration": [
        _stride("One frame out of N of the chunks of the production (default: 1, every frame: the residence of the "
                "waters needs the real time between frames)"),
    ],
    "membrane": [
        _stride("One frame out of N of the chunks (default: 10)"),
        op("ring_width", ["--ring-width"], "Width of the rings of the radial profile around the protein (Å, default: "
           "5)", conf=_float_positivo),
    ],
    "secstruct": [
        _stride("One frame out of N (default: 10)"),
    ],
    "bridges": [
        _stride("One frame out of N (default: the smallest that keeps --max-frames)"),
        _max_frames(_AYUDA_MAX_FRAMES.format(5000)),
        op("cutoff", ["--cutoff"], "Salt bridge: the charged groups of the acid and the base (carboxylate, phosphate, "
           "thiolate... and ammonium, guanidinium, imidazolium) with two atoms at most this far (Å, default: 4.0)",
           conf=_CUTOFF),
        op("min_occupancy", ["--min-occupancy"], "Salt bridges above this occupancy (%) in the report and the figure "
           "(default: 10)", conf=_porcentaje),
    ],
    "ligand": [
        _stride(_AYUDA_STRIDE_TROZOS),
        _max_frames(_AYUDA_MAX_FRAMES.format(2000)),
        op("waters", ["--waters"], "Closest waters to the ligand kept in each frame, for the poses (default: 50)",
           cli=positive_int, conf=_WATERS),
        op("cutoff", ["--cutoff"], "Native contacts: heavy atoms of the ligand and of the protein closer than this (Å) "
           "in the starting structure (default: 4.0)", conf=_CUTOFF),
        op("pocket", ["--pocket"], "Residues within this distance (Å) of the ligand in the starting structure: the "
           "pocket, whose CA are used to superpose (default: 10)", conf=_float_positivo),
        _ligand(),
    ],
    "metals": [
        _stride(_AYUDA_STRIDE_TROZOS),
        _max_frames(_AYUDA_MAX_FRAMES.format(5000)),
        op("waters", ["--waters"], "Closest waters kept in each frame per metal site, for the coordination number "
           "(default: 10)", cli=positive_int, conf=_WATERS),
    ],
    "protonation": [
        _stride(_AYUDA_STRIDE_TROZOS),
        _max_frames("Frames analysed at most when --stride is not given, spread over the range (0 = all, default: "
                    "50)"),
        op("ph", ["--ph"], "pH (default: the one of the review of the project)", conf=_ph),
        op("pka_margin", ["--pka-margin"], "A median pKa closer than this to the pH is doubtful (default: pka_margin "
           "of the review of the project, 1.0 without it)", conf=_float_positivo),
    ],
    "interactions": [
        _stride(_AYUDA_STRIDE_TROZOS),
        _max_frames(_AYUDA_MAX_FRAMES.format(2000)),
        _ligand(),
    ],
}


# ---------------------------------------------------------------------------------------------------- derivados
def de(job):
    """Las opciones propias de un job ([] si no tiene)"""
    return OPCIONES.get(job, [])


def dests(job):
    """Los dest de las opciones de un job: su "opciones" de JOBS_CONFIG"""
    return [o.dest for o in de(job)]


def claves_conf():
    """{clave de makep.conf: conversor} de las opciones que van en makep.conf. Un mismo dest en dos jobs con otro
    conversor es un error de la tabla (makep.conf tiene una clave para todos)"""
    res = {}
    for job, ops in OPCIONES.items():
        for o in ops:
            if o.conf is None:
                continue
            if res.get(o.dest, o.conf) is not o.conf:
                raise ValueError(f"opciones_jobs: {o.dest!r} of {job} has another converter than in another job")
            res[o.dest] = o.conf
    return res


def solo_cli():
    """Las opciones que no van en makep.conf (se piden para una vez)"""
    return {o.dest for ops in OPCIONES.values() for o in ops if o.conf is None}


def claves_fichero():
    """Las claves de makep.conf que son un fichero (su ruta, desde la carpeta del makep.conf que la dice)"""
    return [o.dest for o in _unicas() if o.fichero]


def flags_fichero():
    """{flag: cuántos ficheros toma} de las opciones que llevan ficheros (submit_job.rutas_absolutas)"""
    return {f: (o.nargs if isinstance(o.nargs, int) else 1) for o in _unicas() if o.fichero for f in o.flags}


def _unicas():
    vistos, res = set(), []
    for ops in OPCIONES.values():
        for o in ops:
            if o.dest not in vistos:
                vistos.add(o.dest)
                res.append(o)
    return res


def anadir(parser, job, alias=None, lista=None):
    """Los argumentos de las opciones de un job en su subcomando de makep submit-<job>. alias: la función que registra
    los nombres de antes como ocultos (cli.alias); lista: la acción de las que se repiten (cli.Lista)"""
    for o in de(job):
        kw = {"dest": o.dest, "default": None, "help": o.ayuda.replace("%", "%%")}
        if o.accion == "store_true":
            kw["action"] = "store_true"
        elif o.accion == "lista":
            kw["action"] = lista
        if o.accion != "store_true":
            kw["type"] = tipo_argparse(o.conf, o.dest) if o.cli == CONF else o.cli
            if kw["type"] is None:
                del kw["type"]
        if o.nargs is not None:
            kw["nargs"] = o.nargs
        if o.metavar is not None:
            kw["metavar"] = o.metavar
        if o.choices is not None:
            kw["choices"] = list(o.choices)
        nombres = list(o.flags) + list((alias or (lambda *x: x))(*o.alias))
        parser.add_argument(*nombres, **kw)
