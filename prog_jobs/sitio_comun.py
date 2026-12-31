# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later
"""sitio_comun.py: el sitio de makep submit-pockets (--site, --site-points, --site-from) que comparten el job
(pockets.py) y el portal (opciones_jobs, sim_config y validar_envio): su ayuda, leerlo y resolverlo en el top.

Python 3.7 y la biblioteca estándar arriba (numpy, dentro de la función que lo usa): lo importa el portal. Estaba en
utils.py (lo de un solo job va a su <job>_comun.py, no a utils)
"""
import os
import re

from utils import fichas_ligandos


AYUDA_SITIO = ("A site to follow frame by frame even if it is not among the largest pockets: residues and/or ligands "
               "separated by commas, with an optional name before '=': quinone=A:120,A:318,A:380 (chain:number of the "
               "PDB, from numbering.txt of the build), FAD, NAD#2 (a ligand, as in mmgbsa), 45 or 45-50 (topology "
               "numbers). It can be repeated, and one --site can take several")

_RE_ITEM_SITIO = re.compile(r"(?:(?P<cadena>[A-Za-z0-9]{1,4}):(?P<a>-?\d+)(?:-(?P<b>-?\d+))?"
                            r"|:?(?P<ta>\d+)(?:-(?P<tb>\d+))?"
                            r"|(?P<lig>[A-Za-z0-9+'_-]{1,4}(?:#\d+)?))")

_RE_NOMBRE_SITIO = re.compile(r"[A-Za-z0-9_.+-]{1,40}")


def leer_sitio(texto):
    """'quinone=A:120,A:318-320,FAD' -> (nombre o None, ['A:120', 'A:318-320', 'FAD']). ValueError si no vale"""
    nombre = None
    if "=" in texto:
        nombre, texto = (x.strip() for x in texto.split("=", 1))
        if not _RE_NOMBRE_SITIO.fullmatch(nombre):
            raise ValueError(f"'{nombre}': the name of a site can only have letters, numbers and _ . + -")
    items = [x.strip() for x in texto.split(",") if x.strip()]
    if not items:
        raise ValueError("no residues or ligands")
    malos = [x for x in items if not _RE_ITEM_SITIO.fullmatch(x)]
    if malos:
        raise ValueError(f"not a residue or a ligand: {', '.join(malos)} (A:120, A:318-320, 45, FAD, NAD#2)")
    return nombre, items


AYUDA_SITIO_PUNTOS = ("A site given by points: a PDB of them (every ATOM or HETATM is a point, as a pocket chosen from "
                      "mdpocket), with an optional name before '=': mypocket=pocket.pdb. The points have to be in the "
                      "frame of the full trajectory, or give --site-from. It can be repeated")

AYUDA_SITIO_DESDE = ("The structure in whose frame the points of --site-points are (a PDB: the one on which they were "
                     "chosen, or a frame of the trajectory that mdpocket read): it is superposed on the full "
                     "trajectory by their common CA and the points move with it")


def leer_sitio_puntos(texto):
    """'bolsillo=pocket.pdb' -> ('bolsillo', 'pocket.pdb'); 'pocket.pdb' -> ('pocket', 'pocket.pdb'). ValueError si el
    nombre no vale o no hay fichero"""
    nombre, ruta = (x.strip() for x in texto.split("=", 1)) if "=" in texto else (None, texto.strip())
    if not ruta:
        raise ValueError(f"'{texto}': no file of points")
    if nombre is None:
        nombre = re.sub(r"[^A-Za-z0-9_.+-]", "_", os.path.splitext(os.path.basename(ruta))[0])[:40] or "points"
    if not _RE_NOMBRE_SITIO.fullmatch(nombre):
        raise ValueError(f"'{nombre}': the name of a site can only have letters, numbers and _ . + -")
    return nombre, ruta


def puntos_pdb(ruta):
    """Los puntos de un PDB (las coordenadas de todos sus ATOM y HETATM del primer modelo): [(x, y, z)]. ValueError
    si no se lee o no tiene ninguno"""
    puntos = []
    try:
        with open(ruta, errors="replace") as f:
            for linea in f:
                if linea.startswith("ENDMDL"):
                    break
                if linea.startswith(("ATOM", "HETATM")):
                    try:
                        puntos.append((float(linea[30:38]), float(linea[38:46]), float(linea[46:54])))
                    except ValueError:
                        continue
    except OSError as error:
        raise ValueError(f"{ruta} cannot be read ({error.strerror or error})")
    if not puntos:
        raise ValueError(f"{ruta} has no points (ATOM or HETATM records of a PDB)")
    return puntos


def resolver_sitio(texto, etiquetas, pares_ligandos, validos, numeracion):
    """
    Un --site de pockets con los residuos del top: (nombre o None, [[residuos del top de cada grupo]]). Cada residuo de
    proteína es un grupo y cada ligando otro (el sitio son los puntos cerca de al menos la mitad de los grupos).
    etiquetas: nombres de residuo del top (residuo 1 = etiquetas[0]); pares_ligandos: [(residuo, nombre)] de los
    ligandos; validos: residuos que pueden estar (proteína y ligandos); numeracion: la de numeracion_proyecto().
    ValueError con lo que no vale
    """
    nombre, items = leer_sitio(texto)
    fichas = {f: r for (r, _), f in zip(pares_ligandos, fichas_ligandos(pares_ligandos))}
    copias = {}
    for r, n in pares_ligandos:
        copias.setdefault(n, []).append(r)
    # 'A:45' -> residuo del top (sin los caps que puso el build: 'A:2<ACE')
    por_pdb = {clave: r for r, (clave, _) in numeracion.items() if "<" not in clave and ">" not in clave}
    grupos = []
    for item in items:
        m = _RE_ITEM_SITIO.fullmatch(item)
        if m.group("lig") is not None and not m.group("lig").isdigit():
            lig = m.group("lig")
            if lig in fichas:
                grupos.append([fichas[lig]])
            elif lig in copias:
                raise ValueError(f"{lig}: there are {len(copias[lig])} copies, say which one: "
                                 + ", ".join(f"{lig}#{k}" for k in range(1, len(copias[lig]) + 1)))
            else:
                raise ValueError(f"{lig}: no ligand with that name"
                                 + (f" (ligands: {', '.join(fichas)})" if fichas else " (there are no ligands)"))
        elif m.group("cadena") is not None:
            if not por_pdb:
                raise ValueError(f"{item}: chain:number needs the numbering.txt of makep system build (not found). "
                                 "Use topology numbers (45, 45-50)")
            a = int(m.group("a"))
            b = int(m.group("b")) if m.group("b") is not None else a
            claves = [f"{m.group('cadena')}:{n}" for n in range(min(a, b), max(a, b) + 1)]
            faltan = [c for c in claves if c not in por_pdb]
            if len(faltan) == len(claves):
                raise ValueError(f"{item}: not in the system (numbering.txt of the build)")
            grupos += [[por_pdb[c]] for c in claves if c in por_pdb]
        else:
            a = int(m.group("ta"))
            b = int(m.group("tb")) if m.group("tb") is not None else a
            for r in range(min(a, b), max(a, b) + 1):
                if r < 1 or r > len(etiquetas):
                    raise ValueError(f"{item}: the topology has {len(etiquetas)} residues")
                grupos.append([r])
    vistos, unicos = set(), []
    for g in grupos:
        if g[0] not in vistos:
            vistos.add(g[0])
            unicos.append(g)
    fuera = [g[0] for g in unicos if g[0] not in validos]
    if fuera:
        raise ValueError("not protein or a ligand (water, ions and lipids are removed for mdpocket): "
                         + ", ".join(f"{etiquetas[r - 1]}{r}" for r in fuera))
    return nombre, unicos
