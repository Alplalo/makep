# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later
"""
Superponer unas coordenadas sobre otras (mínimos cuadrados, Kabsch) y escribir átomos como líneas de un PDB: lo usan
makep landscape y los sitios de pockets (sitio_puntos.py).

numpy: lo usan los jobs, no el portal.
"""

import numpy as np

from utils import kabsch


def encajar(movil, fija):
    """(movil superpuesta a fija, RMSD, (centro de movil, giro, centro de fija)) por mínimos cuadrados (Kabsch), las
    dos (n, 3). Con lo último se lleva cualquier otro átomo: (x - centro de movil) @ giro + centro de fija"""
    movil, fija = np.asarray(movil, dtype=float), np.asarray(fija, dtype=float)
    ca, rot, cb = kabsch(movil, fija)
    sale = (movil - ca) @ rot + cb
    return sale, float(np.sqrt(((sale - fija) ** 2).sum(axis=1).mean())), (ca, rot, cb)


def lineas_pdb(atomos):
    """Las líneas ATOM de [(nombre de átomo, nombre de residuo, cadena, número, inserción, (x, y, z))]"""
    lineas = []
    for k, (atomo, residuo, cadena, numero, ins, (x, y, z)) in enumerate(atomos, start=1):
        campo = atomo if len(atomo) == 4 else f" {atomo:<3}"
        lineas.append(f"ATOM  {k % 100000:5d} {campo} {residuo[:3]:>3} {cadena}{numero:4d}{ins or ' '}   "
                      f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {atomo.strip()[0]:>2}")
    return lineas
