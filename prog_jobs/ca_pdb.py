# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later
"""
Los CA de la proteína de un top y los de un PDB, y cómo se emparejan (la misma cadena, número y aminoácido), sin numpy:
lo usan makep landscape y pockets, en los jobs y en el portal antes de enviar (Python 3.7, biblioteca estándar).
"""

from utils import (residuos_top, primer_atomo_residuos, atomos_por_residuo, cadenas_proteina, numeracion_proyecto)


def nodos_ca(nombres_residuo, atomos_residuo, primeros, proteina):
    """(nodos, fuera): los nodos son los CA de los residuos de proteína, [(residuo desde 1, índice del átomo desde
    0)] en el orden del top. fuera: los demás átomos que se llaman CA, [(residuo, nombre del residuo)]: el ion Ca2+
    de Amber (residuo CA, átomo CA) y los átomos CA de un ligando"""
    es_proteina = set(proteina)
    nodos, fuera = [], []
    for r, atomos in enumerate(atomos_residuo, start=1):
        for k, nombre in enumerate(atomos):
            if nombre.strip() == "CA":
                if r in es_proteina:
                    nodos.append((r, primeros[r - 1] + k))
                else:
                    fuera.append((r, nombres_residuo[r - 1]))
    return nodos, fuera


def cadena_numero(clave, residuo, letra):
    """(cadena, número, código de inserción) de un residuo para el PDB y PyMOL: de su clave del PDB ('A:57',
    'A:57B') o, si no la tiene, la letra de su cadena y el número del top"""
    if clave and ":" in clave:
        cadena, numero = clave.split(":", 1)
        if len(cadena) == 1 and numero[:-1].lstrip("-").isdigit() and numero[-1].isalpha():
            return cadena, int(numero[:-1]), numero[-1]
        if len(cadena) == 1 and numero.lstrip("-").isdigit():
            return cadena, int(numero), ""
    return (letra or "A")[:1], residuo % 10000, ""
# Nombres de Amber del mismo aminoácido (su protonación o un puente disulfuro): el mismo residuo para el ajuste
EQUIVALENTES = {"HIE": "HIS", "HID": "HIS", "HIP": "HIS", "CYX": "CYS", "CYM": "CYS", "ASH": "ASP", "GLH": "GLU",
                "LYN": "LYS", "HSD": "HIS", "HSE": "HIS", "HSP": "HIS", "S1P": "SEP", "T1P": "TPO", "Y1P": "PTR"}
# Los CA comunes (misma cadena, número e inserción, y el mismo aminoácido) que hacen falta para superponer. Con 3
# ya hay un ajuste, pero unos pocos pueden coincidir por casualidad con otra numeración: una propuesta
MIN_CA = 10


def nombre_base(nombre):
    """HIE, HID, HIP -> HIS, CYX -> CYS... (EQUIVALENTES). Los demás, tal cual"""
    nombre = str(nombre).strip().upper()
    return EQUIVALENTES.get(nombre, nombre)


def leer_ca(ruta):
    """Los CA del primer modelo de un PDB: [(cadena, número, inserción, nombre del residuo, (x, y, z))] en el orden
    del fichero (de una posición alternativa, la primera). ValueError si no se lee o no tiene ninguno"""
    ca, vistos = [], set()
    try:
        with open(ruta, errors="replace") as f:
            for linea in f:
                if linea.startswith("ENDMDL"):
                    break
                if not linea.startswith(("ATOM", "HETATM")) or linea[12:16].strip() != "CA":
                    continue
                try:
                    clave = (linea[21].strip(), int(linea[22:26]), linea[26].strip())
                    xyz = (float(linea[30:38]), float(linea[38:46]), float(linea[46:54]))
                except (ValueError, IndexError):
                    continue
                if clave not in vistos:
                    vistos.add(clave)
                    ca.append(clave + (linea[17:21].strip(), xyz))
    except OSError as error:
        raise ValueError(f"{ruta} cannot be read ({error.strerror or error})")
    if not ca:
        raise ValueError(f"{ruta} has no CA atoms (it has to be a PDB file)")
    return ca


def emparejar(claves, ca):
    """Los nodos que están en el PDB: {"pares": [(k, (x, y, z))] los del ajuste (el nodo k de claves y su CA del
    PDB, con el mismo aminoácido: nombre_base), "mutados": [(k, nombre del nodo, nombre en el PDB, (x, y, z))] los
    que están con otro aminoácido, "faltan": cuántos nodos no están, "sin_cadena": True si el PDB no tiene letras de
    cadena y se ha emparejado solo por el número (si no se repite en los nodos ni en el PDB)}.
    claves: [(cadena, número, inserción, nombre)] de los nodos; ca: lo de leer_ca.
    Los mutados no entran en el ajuste: un nombre distinto es una mutación o una numeración corrida, y desde aquí
    no se distinguen. Con MIN_CA iguales el ajuste está de sobra determinado y unas mutaciones no le quitan nada"""
    sin_cadena = all(not c for c, _, _, _, _ in ca)
    if sin_cadena:
        numeros_pdb = [(n, i) for _, n, i, _, _ in ca]
        numeros = [(n, i) for _, n, i, _ in claves]
        if len(set(numeros_pdb)) != len(numeros_pdb) or len(set(numeros)) != len(numeros):
            sin_cadena = False
    por_clave = {}
    for c, n, i, nombre, xyz in ca:
        por_clave.setdefault((n, i) if sin_cadena else (c, n, i), (nombre, xyz))
    res = {"pares": [], "mutados": [], "faltan": 0, "sin_cadena": sin_cadena}
    for k, (c, n, i, nombre) in enumerate(claves):
        suyo = por_clave.get((n, i) if sin_cadena else (c, n, i))
        if suyo is None:
            res["faltan"] += 1
        elif nombre_base(suyo[0]) == nombre_base(nombre):
            res["pares"].append((k, suyo[1]))
        else:
            res["mutados"].append((k, nombre, suyo[0], suyo[1]))
    return res


def claves_residuos(cadenas, residuos, numeracion=None, otros=()):
    """{residuo del top: (cadena, número, inserción)} para el PDB y PyMOL. Los de proteína, de sus cadenas
    (utils.cadenas_proteina). otros (los nodos que no son de proteína: un Ca2+): su clave de
    numbering.txt si la tienen o, si no, una letra de cadena que no sea de la proteína y su número del top"""
    letra = {r: c["cadena"] for c in cadenas for r in c["residuos"]}
    clave = {r: (c["pdb"] or {}).get(r) for c in cadenas for r in c["residuos"]}
    res = {r: cadena_numero(clave.get(r), r, letra.get(r)) for r in letra}
    usadas = {x[0] for x in res.values()}
    libre = next((x for x in "ZYXWVUTSRQPONMLKJIHGFEDCBA" if x not in usadas), "Z")
    for r in otros:
        x = (numeracion or {}).get(int(r))
        suya = x[0] if x and x[1] == residuos[r - 1] and "<" not in x[0] and ">" not in x[0] else None
        res[r] = cadena_numero(suya, r, libre)
    return res


def atomos_ca(atomos_residuo, primeros):
    """Todos los átomos que se llaman CA, [(residuo desde 1, índice del átomo desde 0)] en el orden del top: lo que
    toma la máscara @CA de cpptraj (los CA de la proteína, el Ca2+ de Amber y los CA de un ligando)"""
    return [(r, primeros[r - 1] + k) for r, atomos in enumerate(atomos_residuo, start=1)
            for k, nombre in enumerate(atomos) if nombre.strip() == "CA"]


def nodos_top(top, proteina_de):
    """Lo que hace falta de un top para los nodos: {"top", "residuos", "primeros", "atomos", "proteina", "nodos" (los
    CA de la proteína), "fuera" (los demás átomos CA), "todos" (todos los átomos CA)}.
    proteina_de(nombres de residuo, top) -> los residuos de proteína (AnalisisAP.proteina en el job,
    utils.proteina_top con los aminoácidos de config.py en el portal)"""
    residuos = residuos_top(top)
    primeros = primer_atomo_residuos(top)
    atomos = atomos_por_residuo(top)
    proteina = proteina_de(residuos, top)
    nodos, fuera = nodos_ca(residuos, atomos, primeros, proteina)
    return {"top": top, "residuos": residuos, "primeros": primeros, "atomos": atomos, "proteina": proteina,
            "nodos": nodos, "fuera": fuera, "todos": atomos_ca(atomos, primeros)}


def claves_nodos(d, nodos, carpeta=".", numeracion=None):
    """({residuo: (cadena, número, inserción)}, cadenas, de dónde salen) de los residuos de proteína del top de d
    (nodos_top) y de los nodos que no lo son. numeracion: otra en vez del
    numbering.txt del proyecto"""
    if numeracion is None:
        numeracion = numeracion_proyecto(carpeta)
    cadenas, origen = cadenas_proteina(d["top"], d["proteina"], {r: d["residuos"][r - 1] for r in d["proteina"]},
                                       carpeta, numeracion=numeracion)
    es_proteina = set(d["proteina"])
    otros = [r for r, _ in nodos if r not in es_proteina]
    return claves_residuos(cadenas, d["residuos"], numeracion, otros), cadenas, origen
