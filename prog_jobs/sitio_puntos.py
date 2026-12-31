# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Un sitio de pockets dado por puntos (--site-points: un PDB de puntos, como un bolsillo escogido de un mdpocket): la
zona que marcan, y no unos residuos. Unos puntos son coordenadas fijas: valen en el marco de la estructura en que se
escogieron. La completa está alineada (fulltraj, sobre su referencia), así que con --site-from (esa estructura) se
superpone sobre la completa por sus Cα comunes (ca_pdb.emparejar, superponer.encajar) y los puntos
se mueven con ella. El sitio son los puntos de la rejilla del motor que caen en esa zona. Los usa prog_jobs/pockets.py;
aquí está lo que se prueba sin la dinámica. numpy y scipy.
"""

import math

import numpy as np

import superponer
import ca_pdb

MIN_CERCA = 0.5      # fracción de los puntos que tienen que estar junto a la proteína (a cerca Å de un átomo pesado en
                     # el primer frame de la completa): menos, y están en otro marco (hace falta --site-from)


def radio(xyz):
    """El radio con que cada punto toma los de la rejilla del motor: √3/2 de la distancia típica entre los puntos (la
    mediana de la de cada uno al más cercano). Con los de la rejilla de 1 Å de mdpocket, 0,87 Å, la mitad de la
    diagonal de su cubo: cubre la zona sin huecos. 0,5 Å como poco, y 1 Å con un solo punto"""
    xyz = np.asarray(xyz, float)
    if len(xyz) < 2:
        return 1.0
    from scipy.spatial import cKDTree
    d, _ = cKDTree(xyz).query(xyz, k=2)
    return max(0.5, math.sqrt(3) / 2 * float(np.median(d[:, 1])))


def ajuste(ruta, claves_pdb, claves_top, ca_fija):
    """La superposición de la estructura de ruta (un PDB) sobre la trayectoria por los Cα comunes (mismo aminoácido),
    con la numeración del PDB del build (claves_pdb: [(cadena, número, inserción, nombre)] de cada Cα de la proteína) o
    con la del top sin cadena (claves_top: la de una estructura escrita por cpptraj con la topología), la que empareja
    más. ca_fija: (n, 3), los mismos Cα en la trayectoria. -> ({"ca", "rmsd", "numeracion", "mutados", "centro_a",
    "giro", "centro_b"}, None) o (None, por qué no)"""
    try:
        ca = ca_pdb.leer_ca(ruta)
    except ValueError as e:
        return None, str(e)
    sin_cadena = [("",) + x[1:] for x in ca]
    opciones = [("PDB", ca_pdb.emparejar(claves_pdb, ca)), ("topology", ca_pdb.emparejar(claves_top, sin_cadena))]
    numeracion, e = max(opciones, key=lambda x: len(x[1]["pares"]))
    if len(e["pares"]) < ca_pdb.MIN_CA:
        return None, (f"{ruta} shares {len(e['pares'])} CA with the protein (same chain and number, or the same "
                      f"number of the topology, and the same amino acid), and at least {ca_pdb.MIN_CA} are needed")
    k = [i for i, _ in e["pares"]]
    movil = np.array([xyz for _, xyz in e["pares"]], float)
    _, rmsd, (centro_a, giro, centro_b) = superponer.encajar(movil, np.asarray(ca_fija, float)[k])
    return {"ca": len(k), "rmsd": round(rmsd, 3), "numeracion": numeracion, "mutados": len(e["mutados"]),
            "centro_a": centro_a, "giro": giro, "centro_b": centro_b}, None


def mover(xyz, a):
    """Los puntos llevados con la superposición de ajuste"""
    return (np.asarray(xyz, float) - a["centro_a"]) @ a["giro"] + a["centro_b"]


def de_la_rejilla(cand_xyz, xyz, r):
    """Qué candidatos (puntos de la rejilla del motor) tienen un punto del sitio a r o menos -> bool por candidato"""
    cand_xyz, xyz = np.asarray(cand_xyz, float), np.asarray(xyz, float)
    if not len(cand_xyz) or not len(xyz):
        return np.zeros(len(cand_xyz), bool)
    from scipy.spatial import cKDTree
    d, _ = cKDTree(xyz).query(cand_xyz, distance_upper_bound=r * (1 + 1e-9))
    return d <= r


def cerca_de_proteina(xyz, prot_xyz, cerca):
    """La fracción de los puntos con un átomo de prot_xyz a cerca Å o menos"""
    xyz, prot_xyz = np.asarray(xyz, float), np.asarray(prot_xyz, float)
    if not len(xyz) or not len(prot_xyz):
        return 0.0
    from scipy.spatial import cKDTree
    d, _ = cKDTree(prot_xyz).query(xyz, distance_upper_bound=cerca * (1 + 1e-9))
    return float((d <= cerca).mean())
