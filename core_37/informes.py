# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
informes.py: el registro de los análisis que se presentan: de cada job de
análisis de JOBS_CONFIG, el id de su sección (el ancla en el índice de report y de compare, y el enlace del Overview),
su título, su familia del índice (tema.ESTRUCTURA, LIGANDO, ENTORNO) y el módulo con su presentación (None: el
rmsd, que sigue en report.py y compare.py). Antes cada orquestador escribía los suyos, y el título y la familia de unos 13 iban
dos veces (report.main y compare.secciones_comparacion), y compare.RESULTADOS era una copia a mano de los
"resultados" de JOBS_CONFIG.

report (secciones_analisis) y makep status (las lineas_status de los que tienen status) recorren INFORMES, en el
orden del report. compare tiene su orden (MM-GBSA delante de las fichas) y sus secciones propias
(el resumen, las curvas, ΔRMSF, el mapa común, los puentes de H): de las del registro toma su id, su título y su
familia con rotulo(). Un job de análisis nuevo tiene su entrada aquí o en EXENTOS, con su porqué (unit.py lo
comprueba).

Python 3.7 (el portal). Solo usa tema y la configuración (modulos.config).
"""

import os
from collections import namedtuple

import tema
from modulos.config import JOBS_POR_SCRIPT

# job: el script de JOBS_CONFIG. compare: si compare tiene su sección (y busca las réplicas que solo tienen ese
# análisis, RESULTADOS). modulo: el informe_<x> con su presentación, o None. status: si su módulo tiene
# lineas_status() (lo que makep status dice de él, en este orden)
Informe = namedtuple("Informe", "job id titulo familia modulo compare status", defaults=(False,))

INFORMES = (
    Informe("rmsd", "rmsd", "RMSD / RMSF", tema.ESTRUCTURA, None, True),
    Informe("secstruct", "secstruct", "Secondary structure", tema.ESTRUCTURA, "informe_secstruct", True),
    Informe("cluster", "cluster", "Clustering", tema.ESTRUCTURA, "informe_cluster", False),
    Informe("pca", "pca", "PCA", tema.ESTRUCTURA, "informe_pca", False),
    Informe("ligand", "ligand", "Ligand cards", tema.LIGANDO, "ficha_ligando", True),
    Informe("interactions", "interactions", "Interactions", tema.LIGANDO, "tarjeta_interacciones", True),
    Informe("mmgbsa", "mmgbsa", "MM-GBSA", tema.LIGANDO, "informe_mmgbsa", True),
    Informe("sasa", "sasa", "SASA", tema.LIGANDO, "informe_sasa", True),
    Informe("pockets", "pockets", "Pockets", tema.LIGANDO, "informe_bolsillos", True),
    Informe("hydration", "hydration", "Water", tema.ENTORNO, "informe_agua", False),
    Informe("measures", "measures", "Distances, angles and dihedrals", tema.ENTORNO, "informe_medidas", True),
    Informe("bridges", "bridges", "Protein bridges", tema.ENTORNO, "informe_puentes", True),
    Informe("metals", "metals", "Metal sites", tema.ENTORNO, "sitios_metal", True),
    Informe("protonation", "protonation", "Protonation", tema.ENTORNO, "informe_protonacion", True, True),
    Informe("membrane", "membrane", "Membrane", tema.ENTORNO, "informe_membrana", True),
)

# Los jobs con metadatos que no son un análisis que se presenta
EXENTOS = {"amb2gro": "a conversion to GROMACS, not an analysis"}

_POR_ID = {x.id: x for x in INFORMES}


def informe(id_seccion):
    """La entrada del registro de esa sección (KeyError si no es de un análisis)"""
    return _POR_ID[id_seccion]


def rotulo(id_seccion):
    """(id, título, familia) de la sección de un análisis: lo que compare.Bloque y el índice necesitan"""
    x = _POR_ID[id_seccion]
    return x.id, x.titulo, x.familia


def carpeta_resultados(job):
    """La carpeta (o el fichero) de los resultados de un job en la de la dinámica: lo primero de su "resultados" en
    JOBS_CONFIG que no son sus figuras ('mmgbsa_results/*/summary.json' -> 'mmgbsa_results', 'rmsd_prot.dat')"""
    return next(r.split("/")[0] for r in JOBS_POR_SCRIPT[job]["resultados"] if not r.startswith("plots_"))


# Lo que hace de una carpeta una réplica para makep compare: tiene los resultados de algún análisis que compara
RESULTADOS = tuple(carpeta_resultados(x.job) for x in INFORMES if x.compare)


def faltan():
    """[(job, qué falta)] de los jobs de análisis de JOBS_CONFIG (los que dejan metadatos) sin su entrada en INFORMES
    ni en EXENTOS, y de las entradas de INFORMES que no son un job o cuyos resultados no se encuentran"""
    malos = [(s, "no entry in INFORMES nor in EXENTOS") for s, c in JOBS_POR_SCRIPT.items()
             if c.get("meta") and s not in {x.job for x in INFORMES} and s not in EXENTOS]
    for x in INFORMES:
        if x.job not in JOBS_POR_SCRIPT:
            malos.append((x.job, "not a job of JOBS_CONFIG"))
        elif not any(not r.startswith("plots_") for r in JOBS_POR_SCRIPT[x.job].get("resultados") or []):
            malos.append((x.job, "no results folder in JOBS_CONFIG"))
        if x.modulo and not os.path.exists(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                                        x.modulo + ".py")):
            malos.append((x.job, f"no module {x.modulo}.py"))
        elif x.status and not x.modulo:
            malos.append((x.job, "status without a module"))
    return malos
