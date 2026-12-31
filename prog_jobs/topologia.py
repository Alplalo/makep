# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
La topología de Amber como la leen los análisis y el protocolo de la equilibración: Top (residuos, átomos, números
atómicos, vecinos y enlaces, el orden de closest de cpptraj, las moléculas de lípido) y qué residuos de un top son
lípidos de una membrana o proteína (lipidos_de, proteina_de), con los aminoácidos y los residuos de membrana de
config.py. En el portal (Python 3.7, sin numpy) y en los nodos. Estaba en restricciones.py, las restricciones de la
equilibración, que lo importa de aquí.
"""

import importlib.util
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from utils import (_seccion_top, residuos_top, primer_atomo_residuos, enlaces_top, numeros_atomicos,  # noqa: E402
                   con_membrana, proteina_top)


def _config():
    """core_37/modulos/config.py (aminoácidos, residuos de membrana, iones), como analisis.py"""
    ruta = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "core_37", "modulos", "config.py")
    spec = importlib.util.spec_from_file_location("config_makep", ruta)
    modulo = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(modulo)
    return modulo


_CFG = _config()
AMINO_ACIDS = set(_CFG.AMINO_ACIDS)
MEMBRANE_RESIDUES = set(_CFG.MEMBRANE_RESIDUES)


def lipidos_de(top):
    """Los nombres de residuo que en ese top son lípidos de una membrana (utils.con_membrana: hacen falta decenas; unos
    pocos con nombre de lípido son ligandos, la fosfocolina PC)"""
    return MEMBRANE_RESIDUES if con_membrana(top.residuos, MEMBRANE_RESIDUES) else set()


def proteina_de(top):
    """Los residuos de proteína de ese top (desde 0, como top.residuos): utils.proteina_top con los aminoácidos de
    config.py, la regla de los análisis"""
    return {r - 1 for r in proteina_top(top.residuos, AMINO_ACIDS, getattr(top, "ruta", None))}


class Top:
    """Lo que hace falta del top: residuos, átomos, números atómicos y vecinos"""

    def __init__(self, ruta):
        self.ruta = ruta
        self.residuos = residuos_top(ruta)
        self.primeros = primer_atomo_residuos(ruta)
        self.nombres = _seccion_top(ruta, "ATOM_NAME", 4)
        self.z = numeros_atomicos(ruta)
        self.residuo_de = []
        for r in range(len(self.residuos)):
            self.residuo_de += [r] * (self.primeros[r + 1] - self.primeros[r])
        self.vecinos = [[] for _ in self.nombres]
        self.enlaces = enlaces_top(ruta)
        for a, b in self.enlaces:
            self.vecinos[a].append(b)
            self.vecinos[b].append(a)

    def atomos(self, r):
        return range(self.primeros[r], self.primeros[r + 1])

    @property
    def lipidos(self):
        return lipidos_de(self)

    def orden_cpptraj(self, residuos):
        """Los residuos (desde 1) que quedan tras un strip en el orden en que los deja closest de cpptraj: si una
        molécula no es contigua (un cluster de MCPB.py enlazado a dos tramos de una cadena), pone juntos los residuos
        de cada molécula, por el primer átomo de cada una. Moléculas = las del top recortado (solo los enlaces entre
        esos residuos). Con moléculas contiguas, el mismo orden"""
        padre = list(range(len(self.nombres)))
        dentro = {r - 1 for r in residuos}

        def raiz(a):
            while padre[a] != a:
                padre[a] = padre[padre[a]]
                a = padre[a]
            return a

        for a, b in self.enlaces:
            if self.residuo_de[a] not in dentro or self.residuo_de[b] not in dentro:
                continue
            ra, rb = raiz(a), raiz(b)
            if ra != rb:
                padre[max(ra, rb)] = min(ra, rb)
        return sorted(residuos, key=lambda r: (raiz(self.primeros[r - 1]), r))

    def moleculas_lipido(self):
        """[[residuos]] de cada lípido: residuos de membrana unidos por enlaces (Lipid21: cola, cabeza, cola)"""
        padre = list(range(len(self.residuos)))
        # una vez: lipidos cuenta los nombres de todo el top, y aquí iba en cada residuo y cada enlace (75 000 átomos de
        # agua, 5,1 s solo esto al escribir las entradas de la eq)
        lipidos = self.lipidos

        def raiz(r):
            while padre[r] != r:
                padre[r] = padre[padre[r]]
                r = padre[r]
            return r

        for a, b in self.enlaces:
            ra, rb = self.residuo_de[a], self.residuo_de[b]
            if ra != rb and self.residuos[ra] in lipidos and self.residuos[rb] in lipidos:
                padre[raiz(ra)] = raiz(rb)
        grupos = {}
        for r, nombre in enumerate(self.residuos):
            if nombre in lipidos:
                grupos.setdefault(raiz(r), []).append(r)
        return sorted(grupos.values())
