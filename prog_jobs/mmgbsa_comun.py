# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later
"""mmgbsa_comun.py: lo del MM-GBSA que comparten el job (mmgbsa.py) y su informe en el portal
(informe_mmgbsa.py): el resultado que MMPBSA.py da por inconsistente y el de un sistema con membrana (los lípidos que
se quitan con el solvente).

Python 3.7 y la biblioteca estándar: lo importa el portal. Estaba en utils.py (lo de un solo job va a su <job>_comun.py,
no a utils)
"""
from utils import EXT_TOP, carpeta_build, con_membrana, es_top_stripeado, ficheros, leer_sistema, residuos_top


# MMPBSA.py avisa en FINAL_RESULTS_MMPBSA.dat cuando los términos de enlace del complejo (BOND, ANGLE, DIHED y 1-4) no
# se anulan con los del receptor y el ligando (más de 0,005 kcal/mol, SingleTrajBinding.delta). Con una sola
# trayectoria tienen que cancelarse: si no, las tres topologías no son los mismos átomos en el mismo orden (una
# molécula del build que no es contigua: un ligando covalente detrás de otros residuos, una cadena partida por caps) o
# el ligando está enlazado al receptor, y el ΔG no vale. Antes el job lo guardaba igual y report, compare y la ficha
# del ligando enseñaban "ΔG GDP 20984 kcal/mol" (KRAS G12C con sotorasib, estudio de usuarios del 04/11/2026)
AVISO_MMPBSA = "INCONSISTENCIES EXIST"

# Lo que se dice de un MM-GBSA así, en el job y en makep report
TEXTO_INCONSISTENTE = ("MMPBSA.py found that the bonded terms of the complex are not those of the receptor plus the "
                       "ligand (INCONSISTENCIES EXIST), so the result is not valid. The three topologies are not the "
                       "same atoms in the same order as the trajectory, or the ligand is bonded to the receptor. "
                       "Usually a molecule of the build does not have its atoms one after another (a covalent "
                       "ligand or an MCPB.py site placed after other molecules): makep system verify says which.")

# Un MM-GBSA de un sistema con membrana: los lípidos se quitan con el solvente y el solvente implícito es agua. Lo
# dice el job y, con "membrana_quitada" en summary.json y en los metadatos, makep report, makep compare y methods.txt
# junto al ΔG (antes solo el .out del job: el número salía como el de una proteína soluble, 7BW1)
TEXTO_MEMBRANA_MMGBSA = ("the lipids of the membrane were removed with the solvent and the implicit solvent is water, "
                         "so what the ligand has against the lipid tails is treated as exposed to water. This ΔG does "
                         "not compare with the one of a soluble protein, and it is less reliable the more of the "
                         "ligand faces the membrane")


def lipidos_del_top(archivo_top, nombres_membrana):
    """Los nombres de residuo de lípido (nombres_membrana: MEMBRANE_RESIDUES de config.py) de un top si son una
    membrana (con_membrana), ordenados. [] si no la tiene"""
    nombres = set(nombres_membrana)
    etiquetas = residuos_top(archivo_top)
    return sorted({r for r in etiquetas if r in nombres}) if con_membrana(etiquetas, nombres) else []


def membrana_de_la_carpeta(carpeta, nombres_membrana):
    """La membrana del sistema de una carpeta de producción, sin Amber (el portal): (los lípidos del build del proyecto,
    system.json "membrana" "lipidos": ['POPC']; [] si se montó sin membrana, None sin build de makep, los residuos de
    lípido del top original de la carpeta, el que no es NoWat/FTraj/dry; [] si no son una membrana, None si no hay)"""
    lipidos, residuos = None, None
    build = carpeta_build(carpeta)
    if build:
        try:
            lipidos = list(((leer_sistema(build) or {}).get("membrana") or {}).get("lipidos") or [])
        except AttributeError:
            pass
    try:
        originales = [f for f in ficheros(EXT_TOP, carpeta) if not es_top_stripeado(f)]
        if originales:
            residuos = lipidos_del_top(originales[0], nombres_membrana)
    except OSError:
        pass
    return lipidos, residuos


def lipidos_quitados(apuntado, carpeta, nombres_membrana):
    """Los lípidos sin los que se hizo el MM-GBSA de una carpeta de producción: lo que apuntó el job ("membrana_quitada"
    de summary.json) o, si no apuntó ninguno (un MM-GBSA de antes, sin la clave, o uno hecho sobre una trayectoria
    completa a la que fulltraj ya le quitó la membrana, remove_membrane = yes), lo que dice el sistema
    (membrana_de_la_carpeta: los residuos de lípido del top original o, sin él, los lípidos del build). [] si el
    sistema no tiene membrana. None si no se sabe (sin la clave, sin top original y sin build): el ΔG es el mismo, así
    que un análisis de antes no sale desactualizado, pero el aviso de la membrana tiene que salir igual"""
    if apuntado:
        return list(apuntado)
    lipidos, residuos = membrana_de_la_carpeta(carpeta, nombres_membrana)
    if residuos or lipidos:
        return residuos or lipidos
    if residuos is not None or lipidos is not None or apuntado is not None:
        return []
    return None


def mmpbsa_inconsistente(ruta):
    """¿Dice MMPBSA.py en ese FINAL_RESULTS_MMPBSA.dat que sus resultados no valen (AVISO_MMPBSA)? False si no se lee"""
    try:
        with open(ruta, errors="replace") as f:
            return AVISO_MMPBSA in f.read()
    except OSError:
        return False
