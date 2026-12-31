# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later
"""
Lo que comparten el portal y los jobs: una sola regla para status, report, compare, los análisis, el review y el build
(el orden de los trozos, el tiempo por frame, el tramo, la numeración del PDB, el sha256, el agua, las extensiones de
Amber, los metadatos). Python 3.7 y la biblioteca estándar arriba del módulo (numpy, dentro de la función que lo usa).
Lo de un solo job no va aquí: a su módulo o a su <job>_comun.py. Leer el top con residuos y vecinos: topologia.Top.

Las secciones, en este orden (sus cabeceras "# ---- <nombre>"). Cada una usa solo lo suyo y lo de las de antes
(tests/capas.py, en check.sh): lo nuevo va en la de su tema o, si lo usa una de antes, en la primera que lo usa.
- (arriba): las extensiones de Amber (EXT_*, ficheros, es_top_stripeado), sha256, escribir y leer JSON, texto_ns
- el top de Amber: las secciones del prmtop, átomos por residuo, enlaces, cargas, moléculas, HMR, la huella de los in
- residuos: agua, iones, membrana, proteína y sus cadenas, ligandos (fichas_ligandos), modificados, metales
- cpptraj: máscaras, las CPUs del job, el 12-6-4 y run_cpptraj
- NetCDF: la cabecera, los frames y sus tiempos, los restarts
- los trozos de la producción: su orden, huecos, huellas y el reloj (tiempo de cada frame)
- las trayectorias completas y sus tops
- las entradas de Amber: el namelist, dt, ntwx y los ns por frame
- la referencia y los restarts (elegir_referencia, coincide_prioridad)
- nombres de antes (ruta_compat, glob_preferente) y los ficheros de estado (migrar, leer_sistema, leer_review)
- el proyecto: build, review, numeración del PDB (etiqueta_pdb), cadenas
- metadatos de cada análisis: guardar_meta, huella_makep, METODOS, params_envio
- error de la media por bloques (error_media_bloques) y resúmenes de una serie (resumen_serie, deriva)
- la parte equilibrada (Chodera 2016)
- el tramo de la dinámica a analizar (resolver_tramo) y stride_max_frames
- frames sueltos (rst2pdb --frames) y el PDB de un frame
- medidas: nombres y texto
- geometría: distancias con la caja, imagen mínima, superposición (kabsch, superponer)
- texto en ASCII (a_ascii)
"""

import datetime
import glob
import hashlib
import json
import math
import os
import re
import stat
import subprocess
import sys
import unicodedata


# Extensiones de ficheros de Amber: una sola lista para todo el programa (portal y nodos)
EXT_TOP = (".top", ".parm", ".parm7", ".prmtop")

EXT_RESTART = (".rst", ".rst7", ".ncrst", ".r")

EXT_COORD = (".crd", ".inpcrd")

EXT_TRAYECTORIA = (".nc", ".x")

EXT_ENTRADA_SALIDA = (".mdin", ".in", ".mdout", ".out", ".o")  # el input o la salida de Amber de un trozo

EXT_SALIDA_AMBER = (".o", ".out", ".mdout")  # la salida (mdout) de un paso de Amber, en el orden en que se busca


def ficheros(extensiones, carpeta="."):
    """Ficheros de la carpeta con alguna de esas extensiones (ordenados; con la ruta si carpeta != '.')"""
    return sorted(f if carpeta == "." else os.path.join(carpeta, f)
                  for f in os.listdir(carpeta)
                  if f.endswith(tuple(extensiones)) and os.path.isfile(os.path.join(carpeta, f)))


def sha256_fichero(ruta):
    """sha256 de un fichero (replicas.json, params.json, site.json, system.json... los comparan entre sí)"""
    h = hashlib.sha256()
    with open(ruta, "rb") as f:
        for bloque in iter(lambda: f.read(1 << 20), b""):
            h.update(bloque)
    return h.hexdigest()


def escribir_atomico(ruta, datos, encoding=None):
    """Escribe datos (str o bytes) en ruta de una vez: a un fichero temporal de la misma carpeta y después os.replace.
    Un corte a mitad (la red, la cuota, Ctrl-C) deja el de antes o ninguno, nunca uno a medias que el siguiente tomaría
    por bueno (lo que baja el portal a 00_source/ no se vuelve a bajar si ya está)"""
    tmp = os.path.join(os.path.dirname(os.path.abspath(ruta)), f".{os.path.basename(ruta)}.{os.getpid()}.tmp")
    try:
        if isinstance(datos, bytes):
            with open(tmp, "wb") as f:
                f.write(datos)
        else:
            with open(tmp, "w", encoding=encoding) as f:
                f.write(datos)
        os.replace(tmp, ruta)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)


def escribir_json(ruta, datos, salto_final=False, **opciones):
    """json.dump(datos) a ruta con escribir_atomico (opciones: las de json.dumps, indent...; salto_final: con un salto
    de línea detrás, como replicas.json y derived_from.json)"""
    escribir_atomico(ruta, json.dumps(datos, **opciones) + ("\n" if salto_final else ""))


class ErrorEscritura(OSError):
    """Un fichero sin el que lo que hizo un job no vale no se ha podido escribir (guardar_json): cuál y por qué"""

    def __str__(self):
        return f"could not write {self.filename}: {self.strerror}"


def guardar_json(ruta, datos, **opciones):
    """escribir_json de lo que un job tiene que dejar (los metadatos, rmsd_info.json): si no puede (la cuota, el
    scratch lleno), un ErrorEscritura que dice el fichero, y el de antes queda como estaba"""
    try:
        escribir_json(ruta, datos, **opciones)
    except OSError as error:
        raise ErrorEscritura(error.errno, error.strerror or str(error), ruta) from error


def error_sin_traza(tipo, error, traza):
    """El sys.excepthook de los jobs (lo pone AnalisisAP): un ErrorEscritura que nadie recoge acaba el job con 1, como
    cualquier excepción, pero con una línea en el log y no una traza"""
    if issubclass(tipo, ErrorEscritura):
        print(f"- ERROR: {error}", flush=True)
    else:
        sys.__excepthook__(tipo, error, traza)


def es_top_stripeado(nombre):
    """True si el top es una versión stripeada (NoWat/FTraj/RMSDMask/dry): sin agua, iones, membrana..."""
    nombre = os.path.basename(nombre)
    return (nombre.startswith(("NoWat.", "FTraj.", "RMSDMask."))
            or "nowat" in nombre.lower() or "dry" in nombre.lower())


def leer_json(ruta, defecto=None, tipo=None):
    """Lo que tiene un JSON, o defecto si no se puede leer (no está, no es JSON) o, con tipo (dict, list...), si no
    es de ese tipo. Lo que hacían a mano unos 60 try/json.load y siete ayudantes. Sin ruta_compat: la pone quien
    llama"""
    try:
        with open(ruta, encoding="utf-8") as f:
            datos = json.load(f)
    except (OSError, ValueError):
        return defecto
    return datos if tipo is None or isinstance(datos, tipo) else defecto


def texto_ns(t):
    """Un tiempo en ns para nombres y mensajes, sin notación científica ni ceros de más: 150, 0.00004, 1234.568"""
    return f"{t:.6f}".rstrip("0").rstrip(".") or "0"


# ------------------------------------------------------------------ el top de Amber: secciones, átomos, enlaces, cargas
# La carga en las unidades de Amber (%FLAG CHARGE del parm7): 18,2223 por electrón. Y las aguas por Å³ en agua pura
# (33,4 por nm³ a 300 K): la referencia de hydration si su capa no basta y la del agua de los bolsillos. Cada
# una estaba en dos a cuatro módulos
CARGA_AMBER = 18.2223


def residuos_top(archivo_top):
    """Nombres de residuo (%FLAG RESIDUE_LABEL, bloques de 4 caracteres) de un top de Amber"""
    etiquetas, dentro = [], False
    with open(archivo_top, errors="replace") as f:
        for linea in f:
            if linea.startswith("%FLAG RESIDUE_LABEL"):
                dentro = True
            elif dentro:
                if linea.startswith("%FLAG"):
                    break
                if linea.startswith("%"):
                    continue
                linea = linea.rstrip("\n")
                etiquetas += [linea[i:i + 4].strip() for i in range(0, len(linea), 4) if linea[i:i + 4].strip()]
    return etiquetas


def top_num_atoms(archivo_top):
    """Numero de atomos de un top de Amber (primer entero de %FLAG POINTERS)"""
    try:
        with open(archivo_top) as f:
            en_pointers = False
            for linea in f:
                if linea.startswith("%FLAG"):
                    en_pointers = linea.startswith("%FLAG POINTERS")
                    continue
                if en_pointers and not linea.startswith("%"):
                    return int(linea.split()[0])
    except (OSError, ValueError, IndexError):
        pass
    return None


_SECCIONES_TOP = {}


def _seccion_top(archivo_top, flag, ancho):
    """Valores de un %FLAG del top de Amber (columnas de ancho fijo). Se lee una vez por proceso y sección, y cada
    llamada recibe su copia: makep system verify leía el mismo top 43 veces y report 16. La clave lleva el inodo, el
    tamaño y las fechas del fichero: un top reescrito se lee otra vez"""
    try:
        st = os.stat(archivo_top)
        clave = (os.path.realpath(archivo_top), st.st_ino, st.st_size, st.st_mtime_ns, st.st_ctime_ns, flag, ancho)
    except OSError:
        clave = None  # el open de abajo da el error de siempre
    if clave in _SECCIONES_TOP:
        return list(_SECCIONES_TOP[clave])
    valores = _leer_seccion_top(archivo_top, flag, ancho)
    if clave is not None:
        _SECCIONES_TOP[clave] = valores
        return list(valores)
    return valores


def _leer_seccion_top(archivo_top, flag, ancho):
    valores, dentro = [], False
    with open(archivo_top, errors="replace") as f:
        for linea in f:
            if linea.startswith("%FLAG"):
                if dentro:
                    break
                dentro = linea.split()[1] == flag
            elif dentro and not linea.startswith("%"):
                linea = linea.rstrip("\n")
                valores += [linea[i:i + ancho].strip() for i in range(0, len(linea), ancho) if linea[i:i + ancho].strip()]
    return valores


def atomos_por_residuo(archivo_top):
    """[[nombres de átomo del residuo 1], [... del 2], ...] del top"""
    nombres = _seccion_top(archivo_top, "ATOM_NAME", 4)
    punteros = [int(p) for p in _seccion_top(archivo_top, "RESIDUE_POINTER", 8)] + [len(nombres) + 1]
    return [nombres[punteros[i] - 1:punteros[i + 1] - 1] for i in range(len(punteros) - 1)]


# Los grupos de restricciones de la equilibración por pasos nombran los átomos por su número: solo valen con la
# topología para la que se escribieron. Copiados a otro sistema (en un estudio de FEP con dos sistemas casi iguales,
# b1 y b2 del 04/11/2026) sujetaban 187 H como cadena principal y dejaban libres 400 átomos pesados, y ni pmemd ni
# eq_check.json lo veían (este compara cuántos átomos tiene cada grupo en el .in y en la salida, no cuáles). El .in
# lleva la huella de qué átomo es cada número (huella_atomos) y sub_eq.sh no corre si la de la topología es otra
RE_HUELLA_IN = re.compile(r"^# Topology fingerprint: ([0-9a-f]{12})\b", re.M)


def huella_atomos(archivo_top):
    """(huella, nº de átomos) de qué átomo es cada número del top: el nombre de residuo y de átomo de cada uno, en
    orden (12 cifras hex del sha256). Dos tops con los mismos átomos en el mismo orden dan la misma aunque cambien las
    cargas, los parámetros o la fecha (no amber_md.huella_top, que lleva la de %VERSION). None si no se lee"""
    try:
        residuos, por_residuo = residuos_top(archivo_top), atomos_por_residuo(archivo_top)
    except (OSError, ValueError):
        return None
    if not por_residuo or len(residuos) != len(por_residuo):
        return None
    texto = "\n".join(f"{r} {' '.join(atomos)}" for r, atomos in zip(residuos, por_residuo))
    return hashlib.sha256(texto.encode()).hexdigest()[:12], sum(len(a) for a in por_residuo)


def linea_huella_in(archivo_top):
    """La línea de la cabecera de un .in con grupos de restricciones: la huella de su top. '' si no se lee"""
    h = huella_atomos(archivo_top)
    if not h:
        return ""
    return (f"# Topology fingerprint: {h[0]} ({h[1]} atoms of {os.path.basename(archivo_top)})\n"
            "# (the restraint groups below are atom numbers of that topology)\n")


def comprobar_huella_in(archivo_top, rutas):
    """Los errores de los .in (rutas) que llevan la huella de otro top: [texto]. Los que no la llevan (de antes, o
    propios) no se comprueban"""
    propia = huella_atomos(archivo_top)
    errores = []
    for ruta in rutas:
        try:
            with open(ruta, errors="replace") as f:
                m = RE_HUELLA_IN.search(f.read(4000))
        except OSError:
            continue
        if m and propia and m.group(1) != propia[0]:
            errores.append(f"{os.path.basename(ruta)} was written for another topology (fingerprint {m.group(1)}, "
                           f"{os.path.basename(archivo_top)} has {propia[0]}, {propia[1]} atoms): its restraint groups "
                           "are atom numbers of that system and here they would restrain other atoms. Write the "
                           "inputs again for this topology (makep, 5. inputs, 2. equilibration, or makep replicas)")
    return errores


# Masa de un H por encima de la cual el top tiene la masa repartida (HMR: 3,024 Da; un H normal, 1,008)
MASA_H_HMR = 2.0


def top_con_hmr(archivo_top):
    """¿Tiene el top los H con la masa repartida (HMR, parmed hmassrepartition)? Entonces la producción va a 4 fs.
    Por el número atómico (los tops de Amber >= 12 lo llevan) o, sin él, por el nombre del átomo"""
    try:
        masas = _seccion_top(archivo_top, "MASS", 16)
        z = _seccion_top(archivo_top, "ATOMIC_NUMBER", 8)
        es_h = [x == "1" for x in z] if z else [n.startswith("H") for n in _seccion_top(archivo_top, "ATOM_NAME", 4)]
    except OSError:
        return False
    return any(h and float(m) > MASA_H_HMR for h, m in zip(es_h, masas))


def primer_atomo_residuos(archivo_top):
    """Índice (desde 0) del primer átomo de cada residuo, y uno más con el total de átomos al final"""
    n = len(_seccion_top(archivo_top, "ATOM_NAME", 4))
    return [int(p) - 1 for p in _seccion_top(archivo_top, "RESIDUE_POINTER", 8)] + [n]


def enlaces_top(archivo_top):
    """Pares de átomos enlazados (índices desde 0) del top, con H y sin H (BONDS_INC_HYDROGEN y
    BONDS_WITHOUT_HYDROGEN: el top guarda 3 × el índice)"""
    pares = []
    for flag in ("BONDS_INC_HYDROGEN", "BONDS_WITHOUT_HYDROGEN"):
        v = [int(x) for x in _seccion_top(archivo_top, flag, 8)]
        pares += [(a // 3, b // 3) for a, b in zip(v[0::3], v[1::3])]
    return pares


def strip_de_moleculas_enteras(archivo_top, strip_mask):
    """True si el strip de cpptraj ':<strip_mask>' (nombres de residuo separados por comas: el de fulltraj) quita
    moléculas enteras (cada molécula, por los enlaces del top, entera dentro o entera fuera): las aguas y los iones.
    Entonces da lo mismo hacer el strip antes que el autoimage, que solo mira cada molécula frente a la primera, y el
    autoimage va sobre muchos menos átomos. False con números, comodines, algo que parta una molécula (un tramo de
    una cadena: autoimage vería dos) o la primera molécula entre las que se quitan (es el ancla del autoimage)"""
    nombres = {x.strip() for x in (strip_mask or "").split(",") if x.strip()}
    if not nombres or any(x[0].isdigit() or any(c in x for c in "*?@&|!()<>=:%") for x in nombres):
        return False
    residuos = residuos_top(archivo_top)
    primeros = primer_atomo_residuos(archivo_top)
    if not residuos or len(primeros) != len(residuos) + 1:
        return False
    padre = list(range(primeros[-1]))

    def raiz(a):
        while padre[a] != a:
            padre[a] = padre[padre[a]]
            a = padre[a]
        return a

    for a, b in enlaces_top(archivo_top):
        ra, rb = raiz(a), raiz(b)
        if ra != rb:
            padre[ra] = rb
    quita = {}  # molécula -> se quita (True) o no (False)
    for r, nombre in enumerate(residuos):
        fuera = nombre in nombres
        for a in range(primeros[r], primeros[r + 1]):
            m = raiz(a)
            if quita.setdefault(m, fuera) != fuera:
                return False
    return not quita[raiz(0)]


def numeros_atomicos(archivo_top):
    """El número atómico de cada átomo (%FLAG ATOMIC_NUMBER). Un top antiguo sin él: por la primera letra del
    nombre (H, C, N, O, P, S)"""
    valores = [int(x) for x in _seccion_top(archivo_top, "ATOMIC_NUMBER", 8)]
    if valores:
        return valores
    letra = {"H": 1, "C": 6, "N": 7, "O": 8, "P": 15, "S": 16}
    return [letra.get(n[:1].upper(), 0) for n in _seccion_top(archivo_top, "ATOM_NAME", 4)]


def oxigenos_fosfato(archivo_top):
    """{residuo (desde 1): [índices de átomo desde 0]} de los O no puente de los fosfatos del top: un O unido solo a
    un P (por los enlaces del top: vale con cualquier nombre de átomo, O1P u OP1). Los que llevan la carga de un
    fosfato (un residuo fosforilado SEP, TPO, PTR, S2P, una fosfohistidina; el O con H de un monoanión no cuenta, ni
    el O del éster)"""
    z = numeros_atomicos(archivo_top)
    vecinos = {}
    for a, b in enlaces_top(archivo_top):
        vecinos.setdefault(a, []).append(b)
        vecinos.setdefault(b, []).append(a)
    primeros = primer_atomo_residuos(archivo_top)
    res, r = {}, 0
    for i, zi in enumerate(z):
        while r + 2 < len(primeros) and primeros[r + 1] <= i:
            r += 1
        if zi == 8 and len(vecinos.get(i, ())) == 1 and z[vecinos[i][0]] == 15:
            res.setdefault(r + 1, []).append(i)
    return res


def cargas_top(archivo_top):
    """La carga parcial de cada átomo en e (%FLAG CHARGE va en unidades de Amber: 18,2223 por e)"""
    return [float(x) / CARGA_AMBER for x in _seccion_top(archivo_top, "CHARGE", 16)]


def moleculas_residuos(archivo_top):
    """{residuo (desde 1): su molécula (el primer residuo de ella)} por los enlaces entre residuos del top (el enlace
    peptídico, un disulfuro, un glicano, un sitio de MCPB.py: residuos_enlazados)"""
    n = len(residuos_top(archivo_top))
    padre = list(range(n + 1))

    def raiz(a):
        while padre[a] != a:
            padre[a] = padre[padre[a]]
            a = padre[a]
        return a
    for r, otros in residuos_enlazados(archivo_top).items():
        for o in otros:
            a, b = raiz(r), raiz(o)
            if a != b:
                padre[max(a, b)] = min(a, b)
    return {r: raiz(r) for r in range(1, n + 1)}


def residuos_enlazados(archivo_top):
    """{residuo (1-based): {residuos con los que comparte un enlace entre átomos pesados}} (%FLAG
    BONDS_WITHOUT_HYDROGEN): el enlace peptídico, un disulfuro, un glicano, un sitio metálico de MCPB.py..."""
    punteros = [int(p) for p in _seccion_top(archivo_top, "RESIDUE_POINTER", 8)]
    n_atomos = len(_seccion_top(archivo_top, "ATOM_NAME", 4))
    residuo = []
    for i, inicio in enumerate(punteros):
        fin = punteros[i + 1] if i + 1 < len(punteros) else n_atomos + 1
        residuo += [i + 1] * (fin - inicio)
    enlaces = [int(v) for v in _seccion_top(archivo_top, "BONDS_WITHOUT_HYDROGEN", 8)]
    res = {}
    for a, b in zip(enlaces[0::3], enlaces[1::3]):
        ra, rb = residuo[a // 3], residuo[b // 3]
        if ra != rb:
            res.setdefault(ra, set()).add(rb)
            res.setdefault(rb, set()).add(ra)
    return res


# ------------------------------------------------ residuos: agua, iones, membrana, proteína, cadenas, ligandos, metales
# Nombres de agua además de "WAT" (tops de otros orígenes): en un top nunca son ligandos. En un PDB, sin los que en
# el CCD son otra molécula (sistema_utils.AGUAS)
AGUAS = ("WAT", "HOH", "TIP3", "TP3", "SOL", "T3P", "SPC", "OPC", "DOD", "TIP", "H2O")

DENSIDAD_AGUA = 0.0334

# El agua y los iones de la disolución de otros campos de fuerza (CHARMM-GUI) que STRIP_MASK de config.py no tiene
SOLVENTE_OTROS = ("TIP3", "TP3", "SOL", "HOH", "POT", "CAL", "CES", "LIT", "RUB")


def residuos_pdb(lineas, partir_en_ter=False, ter_al_principio=True):
    """Los residuos de un PDB en su orden -> [(tras_ter, [sus líneas ATOM/HETATM])]. Un residuo son las líneas
    seguidas con la misma clave linea[17:27] (nombre, cadena, número e inserción, por su texto: vale también con el
    número en hybrid-36 o pasado el 9999). tras_ter: si hubo un TER desde el residuo anterior (en el primero,
    ter_al_principio si no lo hay); con partir_en_ter, un TER empieza otro residuo aunque la clave siga igual
    (verify: el k-ésimo es el residuo k de tleap). lineas: las del fichero, o el fichero abierto. Era la misma
    lectura en verificar, derivacion y limpiar_montado"""
    res, previo, ter = [], None, ter_al_principio
    for linea in lineas:
        if linea.startswith("TER"):
            ter = True
            if partir_en_ter:
                previo = None
            continue
        if not linea.startswith(("ATOM", "HETATM")):
            continue
        clave = linea[17:27]
        if clave != previo:
            res.append((ter, [linea]))
            previo, ter = clave, False
        else:
            res[-1][1].append(linea)
    return res


# Una membrana tiene decenas de lípidos (1AFO en POPC: 137, y en Lipid21 cada uno son tres residuos). Unos pocos
# residuos con nombre de lípido son ligandos que se llaman igual: la fosfocolina (PC) de la proteína C reactiva, el
# hidrogenofosfato (PI). Antes uno solo hacía de una proteína soluble una de membrana: los pasos de CHARMM-GUI y NPT
# semiisotrópico, que con un octaedro truncado sander no corre ("Cannot do non-isotropic scaling")
LIPIDOS_MINIMO = 20

# Iones de un solo átomo con el nombre de residuo de Amber (atomic_ions.lib) o de CHARMM (CHARMM-GUI: SOD, POT, CLA,
# CAL, ZN2...): no son ligandos. Antes un Zn2+ o un Ca2+ nonbonded salían como ligandos (un MM-GBSA del ion: -0,9 ±
# 16 kcal/mol), y el K+ de CHARMM-GUI (POT), uno por ion
IONES_TOP = {"Na+", "K+", "Cl-", "Li+", "Rb+", "Cs+", "F-", "Br-", "I-", "Tl+", "Ag+", "Cu+", "NA", "K", "CL", "LI",
             "RB", "CS", "BR", "IOD", "F", "MG", "CA", "ZN", "MN", "FE", "FE2", "CU", "CU1", "CO", "NI", "CD", "SR",
             "BA", "HG", "AL", "AG", "CR", "PD", "PT", "PB", "SOD", "POT", "CLA", "CAL", "ZN2", "CES", "LIT", "RUB",
             "BAR", "CD2", "MG2", "Mg2+", "Ca2+", "Zn2+"}


def con_membrana(etiquetas, membrana):
    """¿Son los lípidos de una membrana los residuos con nombre de lípido? Solo si hay al menos LIPIDOS_MINIMO"""
    nombres = set(membrana)
    return sum(1 for r in etiquetas if r in nombres) >= LIPIDOS_MINIMO


# Los remates de una cadena (antes de cadenas_proteina, que también los usa)
CAPS = ("ACE", "NME", "NHE")

ATOMOS_CADENA = ("N", "CA", "C")


def residuos_de_cadena(archivo_top, etiquetas, aminoacidos):
    """
    [números de residuo 1-based] de los residuos de la cadena de una proteína que no están en la lista de aminoácidos
    (config.AMINO_ACIDS): los que tienen N, CA y C y están unidos por un enlace peptídico (su C con el N de otro
    residuo o su N con el C de otro, %FLAG BONDS_WITHOUT_HYDROGEN: lo que mira cortes_cadena) a un residuo de proteína
    que no sea un remate, o a otro que ya se ha dado por de la cadena (se propaga: dos modificados seguidos). Un
    aminoácido modificado con otro nombre (la fosfoserina S2P de una base de parámetros externa) partía su cadena en
    dos y salía como ligando en todos los análisis. Siguen siendo ligandos lo unido por otro átomo (un glicano por el
    ND2 de la Asn, un covalente por el SG de una Cys), lo que no está unido (aunque tenga N, CA y C) y un péptido
    hecho solo de residuos que no están en la lista (con sus remates o sin ellos: no hay con qué anclarlo).
    [] si el top no se lee
    """
    lista = set(aminoacidos)
    fuera = lista | set(AGUAS) | IONES_TOP
    if not archivo_top or all(r in fuera for r in etiquetas):
        return []
    try:
        atomos = atomos_por_residuo(archivo_top)
        primeros = primer_atomo_residuos(archivo_top)
        enlaces = [int(v) for v in _seccion_top(archivo_top, "BONDS_WITHOUT_HYDROGEN", 8)]
    except (OSError, ValueError):
        return []
    if len(atomos) != len(etiquetas):
        return []
    candidatos = {r for r, nombre in enumerate(etiquetas) if nombre not in fuera
                  and all(a in atomos[r] for a in ATOMOS_CADENA)}  # desde 0
    if not candidatos:
        return []
    # los átomos C y N de la cadena principal de cada residuo que puede entrar en un enlace peptídico
    papel = {}
    for r, nombre in enumerate(etiquetas):
        if r in candidatos or nombre in lista:
            for a in ("C", "N"):
                if a in atomos[r]:
                    papel[primeros[r] + atomos[r].index(a)] = (r, a)
    vecinos = {}
    for a, b in zip(enlaces[0::3], enlaces[1::3]):
        x, y = papel.get(a // 3), papel.get(b // 3)
        if x and y and x[0] != y[0] and x[1] != y[1]:  # el C de uno con el N de otro
            vecinos.setdefault(x[0], set()).add(y[0])
            vecinos.setdefault(y[0], set()).add(x[0])
    de_cadena = set()
    pendientes = [r for r in vecinos if etiquetas[r] in lista and etiquetas[r] not in CAPS]
    while pendientes:
        for v in vecinos.get(pendientes.pop(), ()):
            if v in candidatos and v not in de_cadena:
                de_cadena.add(v)
                pendientes.append(v)
    return sorted(r + 1 for r in de_cadena)


# Los residuos de cadena por enlaces que ha visto este job ({top: ["S2P306"]}, apuntar_de_cadena): los que no
# estaban en la lista de aminoácidos de antes (config.AMINO_ACIDS_ANTES), estén o no en la de ahora. guardar_meta los
# apunta en "residuos_cadena" (solo si los hay) y status da por desactualizado un análisis de antes en un sistema que
# los tiene (vigencia.cadena_sin_apuntar)
_DE_CADENA = {}

# Los iones de un átomo con un nombre que no está en IONES_TOP que este job no ha tomado por ligandos (iones_sueltos):
# a los metadatos, como _DE_CADENA
_IONES_SUELTOS = {}


def un_atomo(archivo_top, etiquetas):
    """{residuo desde 1} de los residuos de un solo átomo pesado (número atómico > 1: no un punto extra ni un H) que no
    son agua: iones, también con un nombre que makep no conoce (un lantánido, el de otra base de parámetros). set()
    si el top no se lee"""
    try:
        primeros = primer_atomo_residuos(archivo_top)
        z = numeros_atomicos(archivo_top)
    except (OSError, ValueError):
        return set()
    if len(primeros) != len(etiquetas) + 1:
        return set()
    return {i for i, n in enumerate(etiquetas, start=1) if primeros[i] - primeros[i - 1] == 1
            and n not in AGUAS and (z[primeros[i - 1]] if primeros[i - 1] < len(z) else 0) > 1}


def iones_sueltos(archivo_top, etiquetas):
    """['GD301'] de los iones de un átomo (un_atomo) cuyo nombre no está en IONES_TOP: los que antes eran ligandos
    para rmsd, sasa, cluster, pockets, hydration y mmgbsa (y ahora no lo son en ningún job). Los apunta para los
    metadatos de este job"""
    res = [f"{etiquetas[i - 1]}{i}" for i in sorted(un_atomo(archivo_top, etiquetas))
           if etiquetas[i - 1] not in IONES_TOP]
    if res:
        _IONES_SUELTOS[str(archivo_top)] = res
    return res


def apuntar_de_cadena(archivo_top, etiquetas):
    """Apunta para los metadatos de este job los residuos de cadena por enlaces de ese top (etiquetas_de_cadena)"""
    _DE_CADENA[str(archivo_top)] = list(etiquetas)


def etiquetas_de_cadena(archivo_top, etiquetas, aminoacidos):
    """['S2P306'] de los residuos de cadena por enlaces de ese top (residuos_de_cadena), con su número en él"""
    return [f"{etiquetas[r - 1]}{r}" for r in residuos_de_cadena(archivo_top, etiquetas, aminoacidos)]


def restos_de_ligando(carpeta, patrones, pares, mismo_nombre=()):
    """
    Las rutas de carpeta (glob) de los resultados que dejó un análisis de antes con unos residuos de la cadena como
    ligandos (pares: [(número, nombre)] de residuos_de_cadena con la lista de antes, la S2P 306). El job copia lo suyo
    sin borrar lo de antes: después de rehacerlo, report y compare seguían enseñando la S2P como ligando. patrones: los
    nombres de esos resultados en el job, con {e} (la etiqueta, S2P306) y {f} (su ficha en un nombre de fichero, S2P o
    S2P_2, como las hacía el job de antes: fichas_ligandos entre ellos y los ligandos de ahora con su mismo nombre,
    mismo_nombre, que el job de antes contaba con ellos. Sin estos, la ficha de un XYZ306 de la cadena con otro XYZ700
    suelto salía "XYZ", que es la de ahora del suelto, y se borraban sus resultados: la de antes era "XYZ#1")
    """
    pares = sorted(set(pares))
    todos = sorted(set(pares) | set(mismo_nombre))
    fichas = dict(zip(todos, fichas_ligandos(todos)))
    rutas = set()
    for num, nombre in pares:
        e, f = f"{nombre}{num}", re.sub(r"[^A-Za-z0-9]", "_", fichas[num, nombre])
        for p in patrones:
            rutas.update(glob.glob(os.path.join(glob.escape(carpeta), p.format(e=e, f=f))))
    return sorted(rutas)


def texto_residuo_cadena(etiqueta):
    """Lo que dice el log de un job de un residuo de cadena por enlaces"""
    return (f"- {etiqueta} is not in the list of amino acids but is bonded to the chain by peptide bonds: taken as "
            "a residue of the protein")


def proteina_top(etiquetas, aminoacidos, archivo_top=None):
    """
    [números de residuo 1-based] de los residuos de proteína de un top: los que tienen nombre de aminoácido
    (aminoacidos: config.AMINO_ACIDS) y, con el top, los que no lo tienen pero son de la cadena por sus enlaces
    (residuos_de_cadena). Una sola regla para los jobs y el portal: etiquetas = residuos_top(archivo_top)
    """
    lista = set(aminoacidos)
    proteina = [i for i, r in enumerate(etiquetas, start=1) if r in lista]
    if archivo_top:
        proteina = sorted(proteina + residuos_de_cadena(archivo_top, etiquetas, aminoacidos))
    return proteina


def nombres_proteina(etiquetas, aminoacidos, archivo_top=None):
    """Los nombres de residuo de la proteína de ese top: la lista de aminoácidos y, detrás, los de sus residuos de
    cadena por enlaces. Para las máscaras de cpptraj por nombre (protein_ca_mask), que valen también en una referencia
    externa"""
    nombres = list(aminoacidos)
    for r in residuos_de_cadena(archivo_top, etiquetas, aminoacidos):
        if etiquetas[r - 1] not in nombres:
            nombres.append(etiquetas[r - 1])
    return nombres


def ligandos_top(etiquetas, aminoacidos, evitar, membrana, solvente=(), archivo_top=None):
    """
    [(número de residuo 1-based, nombre)] de los ligandos: todo lo que no es proteína (proteina_top), iones/solvente
    (RES_TO_AVOID, máscara de strip, AGUAS, IONES_TOP) ni membrana (si la hay: con_membrana). Mismo criterio en el
    portal y en el job.
    """
    fuera = set(evitar) | set(solvente) | set(AGUAS) | IONES_TOP
    if con_membrana(etiquetas, membrana):
        fuera |= set(membrana)
    proteina = set(proteina_top(etiquetas, aminoacidos, archivo_top))
    # un ion de un átomo no es un ligando, con cualquier nombre (por el top: un_atomo). Antes sí si su nombre no estaba
    # en IONES_TOP, y solo ligand e interactions lo quitaban
    iones = un_atomo(archivo_top, etiquetas) if archivo_top else set()
    if iones:
        iones_sueltos(archivo_top, etiquetas)
    return [(i, r) for i, r in enumerate(etiquetas, start=1) if i not in proteina and r not in fuera and i not in iones]


def fichas_ligandos(pares):
    """
    Nombre con el que pedir cada ligando a un job: 'FAD' si su nombre es único, 'NAD#2' (2ª aparición)
    si hay varios iguales. La aparición no cambia al quitar agua/iones (el número de residuo sí podría).
    """
    total = {}
    for _, nombre in pares:
        total[nombre] = total.get(nombre, 0) + 1
    vistos, fichas = {}, []
    for _, nombre in pares:
        vistos[nombre] = vistos.get(nombre, 0) + 1
        fichas.append(nombre if total[nombre] == 1 else f"{nombre}#{vistos[nombre]}")
    return fichas


def seleccionar_ligandos(pares, pedido):
    """Filtra [(n, nombre)] con 'FAD,NAD' (por nombre) o 'NAD#2' (2ª aparición de NAD); pedido vacío: todos"""
    if not pedido:
        return list(pares)
    fichas = fichas_ligandos(pares)
    pedidos = {x.strip().lstrip(":") for x in pedido.split(",") if x.strip()}
    return [p for p, ficha in zip(pares, fichas) if p[1] in pedidos or ficha in pedidos]


# Aminoácidos modificados de la cadena (MODRES del PDB, _pdbx_struct_mod_residue) -> su aminoácido de partida (el
# mon_nstd_parent_comp_id del CCD). Antes eran ligandos unidos a la cadena por los dos lados: se proponían fuera con
# caps (la pThr197 de PKA en 1ATP, la KCX201 que une el Mg2+ de la RuBisCO en 1GK8). Amber monta los de
# MODIFICADOS_AMBER; los demás se montan como su padre ([mutations], lo propone el review)
MODIFICADOS = {"SEP": "SER", "TPO": "THR", "PTR": "TYR", "S1P": "SER", "T1P": "THR", "Y1P": "TYR", "HYP": "PRO",
               "ALY": "LYS", "KCX": "LYS", "MLY": "LYS", "M3L": "LYS", "MLZ": "LYS", "LLP": "LYS", "LYZ": "LYS",
               "CSO": "CYS", "CME": "CYS", "CSD": "CYS", "OCS": "CYS", "CSX": "CYS", "CSS": "CYS", "SNC": "CYS",
               "SMC": "CYS", "CAS": "CYS", "NEP": "HIS", "HIC": "HIS", "MHS": "HIS", "TYS": "TYR", "TPQ": "TYR",
               "PCA": "GLU", "CGU": "GLU", "AGM": "ARG", "SAC": "SER", "MME": "MET", "FME": "MET", "MEN": "ASN",
               "IAS": "ASP", "BMT": "THR", "DDZ": "ALA", "TRQ": "TRP",
               # sin parámetros de Amber: la selenocisteína y la pirrolisina como su padre, y UNK (un residuo de la
               # cadena que no se sabe cuál es: una hélice poli-UNK de un cryo-EM) como Ala. Antes eran ligandos
               # dentro de la cadena (fuera, con caps) y una hélice de UNK, ligandos unidos entre sí
               "SEC": "CYS", "PYL": "LYS", "UNK": "ALA"}

# Los que no son el mismo residuo que su padre en una secuencia (fuente.MISMO, UNA_LETRA): U, O, X
SIN_LETRA_PADRE = {"SEC", "PYL", "UNK"}

# Los que Amber monta tal cual: (el leaprc que hace falta además del de la proteína, o None si ya están en sus
# librerías: HYP en amino12/amino19), su carga. Y la MSE con mse_to_met = no (antes tleap no la conocía)
MODIFICADOS_AMBER = {"SEP": ("phosaa", -2), "TPO": ("phosaa", -2), "PTR": ("phosaa", -2), "S1P": ("phosaa", -1),
                     "T1P": ("phosaa", -1), "Y1P": ("phosaa", -1), "HYP": (None, 0), "ALY": ("modAA", 0),
                     "MSE": ("modAA", 0)}

# Variantes de protonación/estado del mismo aminoácido: para reconocer cadenas iguales aunque una
# histidina sea HID en un monómero y HIE en el otro
_MISMO_AA = {"HID": "HIS", "HIE": "HIS", "HIP": "HIS", "HSD": "HIS", "HSE": "HIS", "HSP": "HIS", "CYX": "CYS",
             "CYM": "CYS", "ASH": "ASP", "GLH": "GLU", "LYN": "LYS", "LYH": "LYS", "ARN": "ARG", "TYM": "TYR",
             "MSE": "MET",
             # los de config.AMINO_ACIDS_NUEVOS: fosforilados de otras bases de parámetros (no van en MODIFICADOS: el
             # review montaría un S2P como su padre, sin el fosfato; los lee como SEP, TPO y PTR,
             # sistema_utils.ALIAS_FOSFORILADOS), fosfohistidinas, pH constante, GLYCAM y modAA
             "S2P": "SER", "T2P": "THR", "Y2P": "TYR", "H1D": "HIS", "H2D": "HIS", "H1E": "HIS", "H2E": "HIS",
             "AS4": "ASP", "AS2": "ASP", "GL4": "GLU", "GL2": "GLU", "NLN": "ASN", "OLS": "SER", "OLT": "THR",
             "OLP": "PRO", "AZF": "PHE", "CNX": "CYS", "CYF": "PHE"}


def cadenas_iguales(numeros, nombres, max_copias=24, parecido=0.9):  # hasta 24-meros (antes 8)
    """
    Homo-oligómero: residuos de proteína en orden (números y nombres) -> [(primero, último)] de cada copia
    de la cadena, o [] si la secuencia no es k copias iguales. El top de Amber no guarda la cadena: se busca
    el mayor k que parte la proteína en k trozos contiguos de igual longitud con >= 90 % de residuos iguales.
    """
    n = len(nombres)
    base = [_MISMO_AA.get(x, MODIFICADOS.get(x, x)) for x in nombres]
    for k in range(max_copias, 1, -1):
        if n % k or n // k < 5:
            continue
        largo = n // k
        trozos = [range(i * largo, (i + 1) * largo) for i in range(k)]
        if any(numeros[t[-1]] - numeros[t[0]] != largo - 1 for t in trozos):  # cada copia, contigua
            continue
        iguales = all(sum(base[a] == base[b] for a, b in zip(trozos[0], t)) >= parecido * largo for t in trozos[1:])
        if iguales:
            return [(numeros[t[0]], numeros[t[-1]]) for t in trozos]
    return []


def rmsf_por_residuo(atomos, primeros):
    """El RMSF de cada residuo, la media sin pesar del de sus átomos de la máscara (la cadena principal: N, CA, C, O).
    atomos: [(número del átomo desde 1, Å)] de atomicfluct byatom de cpptraj; primeros: primer_atomo_residuos del top.
    -> [(residuo desde 1, Å)]. byres de cpptraj pesa por la masa: el O más que el C, y con HMR los H se llevan masa de
    los pesados"""
    import bisect
    por_residuo = {}
    for n, valor in atomos:
        por_residuo.setdefault(bisect.bisect_right(primeros, n - 1), []).append(valor)
    return [(r, sum(v) / len(v)) for r, v in sorted(por_residuo.items())]


# Los elementos con 6-31G* (del H al Kr): RESP de los ligandos (HF/6-31G*) y los modelos QM de MCPB.py
# (B3LYP/6-31G*) no pueden con los demás (Pd, Pt, Cd, Hg, I...: hace falta una base con ECP, que makep no hace)
CON_631GS = {"H", "D", "HE", "LI", "BE", "B", "C", "N", "O", "F", "NE", "NA", "MG", "AL", "SI", "P", "S", "CL", "AR",
             "K", "CA", "SC", "TI", "V", "CR", "MN", "FE", "CO", "NI", "CU", "ZN", "GA", "GE", "AS", "SE", "BR", "KR"}

# Metales de los sitios (número atómico): Mg, Ca, Ti, V, Cr, Mn, Fe, Co, Ni, Cu, Zn, Sr, Mo, Cd, Ba, W, Hg. Los
# alcalinos no (los de la disolución se cambian por los del cristal)
Z_METALES = {12, 20, 22, 23, 24, 25, 26, 27, 28, 29, 30, 38, 42, 48, 56, 74, 80}


def aceptor_hbond(z, vecinos, i):
    """¿Acepta un puente de H el átomo i? (z: números atómicos, vecinos: listas de índices con los H). Un O o un F; un N
    con dos vecinos o menos (piridina, imina, nitrilo, el N sin H de una His) o una amina neutra (3 vecinos contando sus
    H, ninguno sp2 o sp, S, P, B ni un metal: también una Lys neutra). No un amonio (4 vecinos, también el cuaternario
    sin H), una amida, una anilina o una sulfonamida: como PLIP (Open Babel). Lo usan el motor de interacciones y los
    puentes de H de bridges (antes tomaba todos los N, O y F: un amonio cuaternario aceptaba)"""
    if z[i] in (8, 9):
        return True
    if z[i] != 7:
        return False
    if len(vecinos[i]) <= 2:
        return True
    return len(vecinos[i]) == 3 and not any(
        z[v] in Z_METALES or z[v] in (5, 15, 16) or (z[v] == 6 and len(vecinos[v]) <= 3) for v in vecinos[i])


# El núcleo de un cluster (los metales de un mismo residuo, excluidos entre sí como pares 1-3: solo los términos del
# sitio los separan): deformado si la distancia entre dos de sus metales cambia más de NUCLEO_CAMBIO desde la partida o
# baja de NUCLEO_MINIMO (Fe-Fe de un [4Fe-4S] 2,6-2,9 Å, Mn-Mn del Mn4CaO5 2,7-3,3, Cu-Cu del CuA 2,4-2,6). En 3CB8, con
# ángulos de MCPB.py a 0, FE1-FE3 bajó de 2,70 a 1,70 Å en la minimización y hasta 0,12 Å en la dinámica
NUCLEO_CAMBIO = 0.5

NUCLEO_MINIMO = 2.2


def metales_top(archivo_top):
    """Los átomos metálicos del top: [(índice del átomo desde 0, residuo desde 1, nombre del residuo, nombre del
    átomo, número atómico)]. Un ion (MG), un cluster (los Fe del SF4), el Fe del hemo"""
    z = numeros_atomicos(archivo_top)
    nombres = _seccion_top(archivo_top, "ATOM_NAME", 4)
    residuos = residuos_top(archivo_top)
    primeros = primer_atomo_residuos(archivo_top)
    res, r = [], 0
    for i, zi in enumerate(z):
        while r + 1 < len(primeros) - 1 and primeros[r + 1] <= i:
            r += 1
        if zi in Z_METALES:
            res.append((i, r + 1, residuos[r], nombres[i], zi))
    return res


def ligandos_enlazados(archivo_top, pares):
    """De los ligandos [(n, nombre)] (ligandos_top), {n: [nombres de los residuos a los que está enlazado]} de los
    que tienen un enlace con otro residuo: MM-GBSA no los puede separar en complejo, receptor y ligando (la SAM y el
    [4Fe-4S] de un sitio de MCPB.py, un glicano...)"""
    enlazados = residuos_enlazados(archivo_top)
    nombres = residuos_top(archivo_top)
    return {n: sorted({nombres[m - 1] for m in enlazados[n]}) for n, _ in pares if enlazados.get(n)}


# ----------------------------------------------------------------------- cpptraj: máscaras, las CPUs del job, el 12-6-4
def indices_to_cpptraj_mask(indices):
    """
    Convierte una lista de indices de residuo (1-based) en una mascara cpptraj
    compacta usando rangos, p.ej. [1, 2, 3, 5, 7, 8] -> "1-3,5,7-8"
    """
    indices = sorted(set(indices))
    if not indices:
        return ""

    ranges = []
    start = prev = indices[0]
    for idx in indices[1:]:
        if idx == prev + 1:
            prev = idx
            continue
        ranges.append((start, prev))
        start = prev = idx
    ranges.append((start, prev))

    return ",".join(f"{a}-{b}" if a != b else f"{a}" for a, b in ranges)


def mascara_residuos(residuos, atomos=None):
    """Máscara de cpptraj de esos residuos (y esos átomos): ':1-120,122-240@CA,C,N,O'. Con los residuos uno a uno, no
    del primero al último: un ligando entre dos cadenas de la topología (o en medio de una) entraba en el RMSD, el
    RMSF, el ajuste de fulltraj, el clustering y los contactos de la proteína"""
    return ":" + indices_to_cpptraj_mask(residuos) + (f"@{atomos}" if atomos else "")


def build_strip_mask(ap, base_mask, remove_membrane, top_file):
    """Build cpptraj strip mask, optionally appending membrane residue indices."""
    parts = [item.strip().lstrip(":") for item in base_mask.split(",") if item.strip()]
    # el agua y los iones de otros campos de fuerza que la máscara de Amber no tiene (CHARMM-GUI: TIP3, POT), solo si
    # están: así la máscara de un sistema de Amber sigue igual y su *mdfull.nc se puede reutilizar
    try:
        otros = [r for r in SOLVENTE_OTROS if r not in parts and r in set(residuos_top(top_file))]
    except (OSError, TypeError):
        otros = []
    if otros:
        parts.extend(otros)
        print(f"- Added {', '.join(otros)} (water and ions of another force field) to the strip mask")
    if remove_membrane:
        membrane_indices = ap.detectar_membrana(top_file)
        if membrane_indices:
            parts.extend(str(idx) for idx in membrane_indices)
            print(f"- Added {len(membrane_indices)} membrane residues to the strip mask")
        else:
            print("- Removing the membrane was requested, but no membrane was found in the system")
    seen = set()
    final_parts = []
    for token in parts:
        if token not in seen:
            seen.add(token)
            final_parts.append(token)
    return ",".join(final_parts)


def requested_cpus_from_env():
    """Número de CPUs pedidas a SLURM (variables de entorno del job)."""
    candidates = [
        os.getenv("SLURM_CPUS_PER_TASK"),
        os.getenv("SLURM_NTASKS"),
        os.getenv("SLURM_JOB_CPUS_PER_NODE"),
    ]
    for value in candidates:
        if not value:
            continue
        match = re.search(r"\d+", value)
        if match:
            return max(1, int(match.group(0)))
    return 1


def cpus_del_job():
    """Si este proceso quedó atado a menos CPUs que el que lo lanzó (el guion del job, con las que le dio SLURM), lo
    devuelve a las de ese. Una biblioteca que al importarse ata el proceso a una CPU (una OpenBLAS compilada con
    afinidad, al importar numpy) deja en esa sola a sus procesos y a los cpptraj que lance, que la heredan: los ocho de
    hydration compartían una en el cluster (11 % de CPU con 8 pedidas). -> (las que tenía, las que tiene ahora), o None
    si no cambió nada o no se puede saber"""
    if not hasattr(os, "sched_getaffinity"):
        return None
    try:
        mias, padre = os.sched_getaffinity(0), os.sched_getaffinity(os.getppid())
        if len(mias) >= len(padre):
            return None
        os.sched_setaffinity(0, padre)
        return len(mias), len(os.sched_getaffinity(0))
    except OSError:
        return None


def soltar_cpus():
    """Para el principio de un job y de cada uno de sus procesos (el initializer de un ProcessPoolExecutor): despierta
    el álgebra lineal de numpy (su BLAS y su OpenMP, que al arrancar en un proceso lo pueden atar a la primera CPU del
    job: en el cluster, los ocho procesos de hydration acababan en la misma en su primer np.linalg.inv) y le
    devuelve las CPUs de su padre (cpus_del_job) -> lo de cpus_del_job"""
    try:
        import numpy as np
        np.linalg.inv(np.eye(3))
        np.ones((16, 16)) @ np.ones((16, 16))
    except Exception:  # noqa: BLE001  (sin numpy, en el portal, o un BLAS roto: lo demás sigue igual)
        pass
    return cpus_del_job()


def cpptraj_log_tail(file_out, n=15):
    """Ultimas n lineas no vacias del log de cpptraj (donde suele estar el error)"""
    try:
        with open(file_out) as log:
            lineas = [linea.rstrip() for linea in log if linea.strip()]
        return lineas[-n:]
    except OSError:
        return [f"(could not read {file_out})"]


# El cpptraj de los análisis: otro con MAKEP_CPPTRAJ (cpptraj.OMP, para medirlo: tests/cluster/cpptraj_omp.py). Una ruta
# relativa (./bin/cpptraj) es de la carpeta donde empieza el programa, que run_cpptraj puede correrlo en otra (cwd). Un
# nombre solo se busca en el PATH
CPPTRAJ = os.environ.get("MAKEP_CPPTRAJ") or "cpptraj"
if os.path.dirname(CPPTRAJ):
    CPPTRAJ = os.path.abspath(CPPTRAJ)

# El término 12-6-4 (Li y Merz) de una topología: ParmEd add12_6_4 le añade LENNARD_JONES_CCOEF (el C4 de cada par de
# tipos). cpptraj de AmberTools 26 la lee y la usa en lo demás, pero se cae (segmentation fault, código -11) al
# recortarla: strip, parmstrip, closest (lo vio fulltraj en la ronda 9 del cluster; reproducido con un 4DST con
# 12-6-4). Sin esa sección, el recorte da la misma topología recortada que la del 12-6: el C4 solo entra en la energía
CCOEF_1264 = "%FLAG LENNARD_JONES_CCOEF"

RECORTES_CPPTRAJ = ("strip", "parmstrip", "closest")

_SIN_1264 = {}


def tiene_1264(top):
    """¿La topología tiene el término 12-6-4 (la sección LENNARD_JONES_CCOEF)?"""
    try:
        with open(top, errors="replace") as f:
            return any(linea.startswith(CCOEF_1264) for linea in f)
    except OSError:
        return False


def top_sin_1264(top, carpeta):
    """Una copia de la topología sin la sección LENNARD_JONES_CCOEF, en carpeta/sin_1264/ con el mismo nombre (una vez
    por fichero y fecha). Para que cpptraj la pueda recortar"""
    llave = (os.path.abspath(top), os.path.getmtime(top))
    if llave not in _SIN_1264:
        destino = os.path.join(carpeta, "sin_1264")
        os.makedirs(destino, exist_ok=True)
        copia = os.path.join(destino, os.path.basename(top))
        dentro = False
        with open(top, errors="replace") as f, open(copia, "w") as g:
            for linea in f:
                if linea.startswith("%FLAG"):
                    dentro = linea.startswith(CCOEF_1264)
                if not dentro:
                    g.write(linea)
        _SIN_1264[llave] = copia
    return _SIN_1264[llave]


def entrada_cpptraj_1264(file_inp, carpeta=None, cwd=None):
    """Si la entrada de cpptraj recorta (RECORTES_CPPTRAJ) y alguna de sus topologías ("parm <ruta>") tiene el
    12-6-4, la reescribe con la copia sin él (top_sin_1264, en carpeta: TMPDIR o la de la entrada) y lo dice. La
    geometría es la misma. cwd: la carpeta donde correrá cpptraj (run_cpptraj), de la que son sus rutas relativas.
    Lista de las topologías cambiadas"""
    with open(file_inp) as f:
        lineas = f.read().split("\n")
    if not any(l.split()[:1] and l.split()[0] in RECORTES_CPPTRAJ for l in lineas):
        return []
    carpeta = carpeta or os.environ.get("TMPDIR") or os.path.dirname(os.path.abspath(file_inp))
    cambiadas = []
    for i, linea in enumerate(lineas):
        p = linea.split()
        top = os.path.join(cwd or "", p[1]) if len(p) >= 2 and p[0] == "parm" else ""
        if os.path.isfile(top) and tiene_1264(top):
            copia = top_sin_1264(top, carpeta)
            lineas[i] = linea.replace(p[1], os.path.relpath(copia, cwd) if cwd else copia, 1)
            cambiadas.append(os.path.basename(top) if cwd else p[1])
    if cambiadas:
        with open(file_inp, "w") as f:
            f.write("\n".join(lineas))
        print(f"  - Note: {', '.join(cambiadas)} has the 12-6-4 term (LENNARD_JONES_CCOEF) and cpptraj crashes when it "
              "strips such a topology: it gets a copy without that section (the geometry is the same, only the "
              "energy uses it)", flush=True)
    return cambiadas


def run_cpptraj(file_inp, file_out, check=True, tail=15, cwd=None):
    """
    Ejecuta `cpptraj -i file_inp` guardando stdout y stderr en file_out.

    Si cpptraj falla, imprime las ultimas `tail` lineas del log para que el
    error quede en el .out del job. Con check=True lanza CalledProcessError
    (el job termina con codigo != 0 y SLURM lo marca como FAILED); con
    check=False solo avisa y devuelve False para que el llamador continue.

    cwd: la carpeta donde corre, si no es la actual (las rutas de su entrada son de ella; file_inp y file_out, de la
    actual). cpptraj parte las rutas por los espacios, también la de -i, y no abre una entre comillas: en un scratch
    con espacios, solo vale correr en él (AnalisisAP.rutas_cpptraj)
    """
    entrada_cpptraj_1264(file_inp, cwd=cwd)
    os.chmod(file_inp, stat.S_IRWXU)
    with open(file_out, "w") as log:
        result = subprocess.run([CPPTRAJ, "-i", os.path.relpath(file_inp, cwd) if cwd else str(file_inp)],
                                stdout=log, stderr=subprocess.STDOUT, cwd=cwd)
    if result.returncode == 0:
        return True

    # flush=True: si se llama desde un proceso de multiprocessing, sin flush
    # el mensaje se queda en el buffer y se pierde al terminar el proceso
    print(f"  ERROR: cpptraj failed (code {result.returncode}) with {file_inp}", flush=True)
    print("  " + "\n  ".join(cpptraj_log_tail(file_out, tail)), flush=True)
    if check:
        raise subprocess.CalledProcessError(result.returncode, [CPPTRAJ, "-i", str(file_inp)])
    return False


def protein_ca_mask(amino_acids, carpeta=None):
    """Mascara cpptraj con los CA de todos los aminoacidos: ':ALA,ARG,...@CA'. Con carpeta, también los de los
    residuos de cadena por enlaces del top original de esa carpeta (nombres_proteina: una S2P), que por nombre
    valen también en la referencia externa"""
    nombres = list(amino_acids)
    if carpeta is not None:
        for top in sorted(f for f in ficheros(EXT_TOP, carpeta) if not es_top_stripeado(os.path.basename(f))):
            nombres = nombres_proteina(residuos_top(top), amino_acids, top)
            break
    return ":" + ",".join(nombres) + "@CA"


def resolve_super_ref(super_ref, super_top=None):
    """
    Valida la referencia externa (super_ref) para el alineamiento.

    - PDB: no necesita topologia (cpptraj usa el propio PDB como parm).
    - rst/rst7/crd/...: necesita su topologia (super_top).

    Devuelve (ref, top) como rutas absolutas, o (None, None) si no se pidio.
    Lanza ValueError con un mensaje claro si falta algo.
    """
    if not super_ref:
        return None, None

    ref = os.path.abspath(os.path.expanduser(super_ref))
    if not os.path.isfile(ref):
        raise ValueError(f"The external reference does not exist: {ref}")

    if super_top:
        top = os.path.abspath(os.path.expanduser(super_top))
    elif ref.lower().endswith(".pdb"):
        top = ref
    else:
        raise ValueError(f"The reference {os.path.basename(ref)} is not a PDB: "
                         "its topology is also needed (--super-top)")

    if not os.path.isfile(top):
        raise ValueError(f"The topology of the external reference does not exist: {top}")

    return ref, top


# ------------------------------------------------------------------------- NetCDF: variables, frames, tiempos, restarts
# NetCDF clásico (CDF-1) y de 64 bits (CDF-2): el de las trayectorias de Amber y de cpptraj
_NC_TIPOS = {1: ("i1", 1), 2: ("S1", 1), 3: (">i2", 2), 4: (">i4", 4), 5: (">f4", 4), 6: (">f8", 8)}


def netcdf_variables(path, atributos=False):
    """
    Las variables de un NetCDF clásico o de 64 bits (trayectorias de Amber y cpptraj) solo con numpy, sin scipy ni
    netCDF4 (en los nodos no siempre están): {nombre: array} sobre el fichero con memmap (no se lee hasta usarlo).
    Las de registro (coordinates, cell_lengths, time...) con los frames delante: coordinates[i] = (átomos, 3) del
    frame i. Con un fichero que aún se está escribiendo, los registros que caben en él. ValueError si no es de esos
    formatos (HDF5/NetCDF4, ASCII). Con atributos=True, ({nombre: array}, {nombre: {atributo: valor}}): el texto como
    str y los números como lista (los datos de cpptraj guardan el nombre de cada serie en "legend")
    """
    import numpy as np
    datos = np.memmap(path, dtype=np.uint8, mode="r")
    if len(datos) < 8 or bytes(datos[:3]) != b"CDF" or datos[3] not in (1, 2):
        raise ValueError(f"{path} is not a classic or 64-bit offset NetCDF file")
    largo = 8 if datos[3] == 2 else 4  # tamaño de los offsets
    pos = [4]

    def entero(n=4):
        if pos[0] + n > len(datos):  # una cabecera rota: sin esto, una lista de mil millones de dimensiones
            raise ValueError(f"{path} has a broken NetCDF header")
        v = int.from_bytes(bytes(datos[pos[0]:pos[0] + n]), "big", signed=n == 4)
        pos[0] += n
        return v

    def nombre():
        n = entero()
        texto = bytes(datos[pos[0]:pos[0] + n]).decode("ascii", "replace")
        pos[0] += (n + 3) // 4 * 4
        return texto

    def leer_atributos():
        etiqueta, n = entero(), entero()
        res = {}
        for _ in range(n if etiqueta else 0):
            clave = nombre()
            tipo, m = entero(), entero()
            if atributos:
                dtype, bytes_tipo = _NC_TIPOS[tipo]
                trozo = bytes(datos[pos[0]:pos[0] + bytes_tipo * m])
                res[clave] = (trozo.decode("ascii", "replace").rstrip("\0") if tipo == 2
                              else np.frombuffer(trozo, dtype=dtype).tolist())
            pos[0] += (_NC_TIPOS[tipo][1] * m + 3) // 4 * 4
        return res

    registros = entero()
    etiqueta, n = entero(), entero()
    dims = []
    for _ in range(n if etiqueta else 0):
        dims.append((nombre(), entero()))
    leer_atributos()
    etiqueta, n = entero(), entero()
    variables = []
    de_cada = {}
    for _ in range(n if etiqueta else 0):
        nom = nombre()
        ids = [entero() for _ in range(entero())]
        de_cada[nom] = leer_atributos()
        tipo, tam, inicio = entero(), entero(), entero(largo)
        variables.append((nom, ids, tipo, tam, inicio))
    de_registro = [v for v in variables if v[1] and dims[v[1][0]][1] == 0]
    if len(de_registro) == 1:  # una sola variable de registro: sin relleno
        v = de_registro[0]
        paso_registro = _NC_TIPOS[v[2]][1] * int(np.prod([dims[i][1] for i in v[1][1:]] or [1]))
    else:
        paso_registro = sum(v[3] for v in de_registro)
    if de_registro and paso_registro:
        primero = min(v[4] for v in de_registro)
        registros = min(registros if registros != 0xFFFFFFFF else len(datos),
                        max(0, (len(datos) - primero) // paso_registro))
    res = {}
    for nom, ids, tipo, tam, inicio in variables:
        dtype, bytes_tipo = _NC_TIPOS[tipo]
        forma = [dims[i][1] for i in ids]
        if de_registro and ids and dims[ids[0]][1] == 0:
            forma[0] = registros
            pasos = [paso_registro]
        else:
            pasos = [] if not forma else [bytes_tipo * int(np.prod(forma[1:]))]
        for k in range(1, len(forma)):
            pasos.append(bytes_tipo * int(np.prod(forma[k + 1:])))
        res[nom] = np.ndarray(shape=tuple(forma), dtype=dtype, buffer=datos, offset=inicio, strides=tuple(pasos))
    return (res, de_cada) if atributos else res


_LECTURA = {}  # {fichero: descriptor}: leer_registro abre cada fichero una vez por proceso


def leer_atomos(coords, k, *grupos):
    """Las coordenadas (float) de unos grupos de átomos del frame k de una trayectoria (coordinates de
    netcdf_variables): np.asarray(coords[k], float)[grupo] de cada grupo, leyendo una sola vez el tramo de átomos que
    los cubre (leer_registro) y no el frame entero. Un array por grupo, o el array si se da uno. Lo usan hydration
    (la muestra de la región, una lectura por frame y no tres) y landscape (los Cα, sin los lípidos ni el agua de la
    completa: el 83 % de lo que se leía en 7BW1)."""
    import numpy as np
    grupos = [np.asarray(g, dtype=int) for g in grupos]
    llenos = [g for g in grupos if len(g)]
    if llenos:
        a, b = min(int(g.min()) for g in llenos), max(int(g.max()) for g in llenos) + 1
        x = np.asarray(leer_registro(coords, k, (a, b)), float)
        res = [x[g - a] for g in grupos]
    else:
        res = [np.zeros((0, 3)) for _ in grupos]
    return res[0] if len(res) == 1 else res


def leer_registro(var, k, tramo=None):
    """El registro k (el frame k) de una variable de netcdf_variables (coordinates, cell_lengths...), como var[k] pero
    leído con os.pread, sin mapearlo. Con memmap, cada frame leído se queda en la memoria del proceso (la RSS que
    cuenta sacct, aunque el sistema la pueda soltar) mientras el fichero sigue abierto: un job que lee los trozos de
    una producción entera (decenas de GB) llegaba a lo pedido (hydration en las réplicas de 200 ns de 4DST: 14-15 GiB
    en seff de 16). Una variable que no es de un memmap (o un registro que no es contiguo), var[k] copiado.
    tramo = (a, b): solo las filas a..b-1 del registro (los átomos a..b-1 de coordinates), lo mismo que var[k][a:b]
    leyendo solo sus bytes: hydration ajusta cada frame por los Cα de la completa, que van al principio, y leía el
    frame entero (en 7BW1, los 28 GB de la completa con los lípidos)"""
    import numpy as np
    n = var.shape[0]
    if k < 0:
        k += n
    if not 0 <= k < n:
        raise IndexError(f"record {k} of {n}")
    fila = var[k:k + 1]  # una vista de un registro (var[k] de una variable 1D es un escalar, no una vista)
    base = var
    while base is not None and not isinstance(base, np.memmap):
        base = getattr(base, "base", None)
    forma = tuple(var.shape[1:])
    tramo = tramo if tramo is not None and forma else None  # una variable de un valor por frame (time) no tiene filas
    a, b = (0, 0) if tramo is None else (max(0, int(tramo[0])), min(forma[0], int(tramo[1])))
    if base is None or not getattr(base, "filename", None) or not fila[0].flags.c_contiguous:
        return np.array(var[k] if tramo is None else var[k][a:b])
    fila_b = fila.dtype.itemsize * int(np.prod(forma[1:], dtype=np.int64))  # los bytes de una fila del registro
    inicio = fila.__array_interface__["data"][0] - base.__array_interface__["data"][0] + base.offset + a * fila_b
    fd = _LECTURA.get(base.filename)
    if fd is None:
        fd = _LECTURA[base.filename] = os.open(base.filename, os.O_RDONLY)
    if tramo is not None:
        forma = (max(0, b - a),) + forma[1:]
    nbytes = fila.dtype.itemsize * int(np.prod(forma, dtype=np.int64))
    datos = os.pread(fd, nbytes, inicio)
    if len(datos) < nbytes:
        raise ValueError(f"{base.filename}: record {k} is cut short")
    return np.frombuffer(datos, dtype=fila.dtype).reshape(forma)


def _cabecera_netcdf(cab):
    """(registros, dims [(nombre, tamaño)], variables [(nombre, ids de sus dims, tipo, tamaño, inicio)]) de la
    cabecera de un NetCDF clásico o de 64 bits (los primeros bytes del fichero), sin numpy, o None"""
    if len(cab) < 8 or cab[:3] != b"CDF" or cab[3] not in (1, 2):
        return None
    largo = 8 if cab[3] == 2 else 4  # tamaño de los offsets
    pos = [4]

    def entero(n=4):
        # más allá de lo leído: una cabecera más larga o rota (unos bytes cualesquiera tras numrecs pedían una lista de
        # mil millones de dimensiones, y status se quedaba sin memoria)
        if pos[0] + n > len(cab):
            raise IndexError(pos[0])
        v = int.from_bytes(cab[pos[0]:pos[0] + n], "big", signed=n == 4)
        pos[0] += n
        return v

    def nombre():
        n = entero()
        texto = cab[pos[0]:pos[0] + n].decode("ascii", "replace")
        pos[0] += (n + 3) // 4 * 4
        return texto

    def atributos():
        etiqueta, n = entero(), entero()
        for _ in range(n if etiqueta else 0):
            nombre()
            tipo, m = entero(), entero()
            pos[0] += (_NC_TIPOS[tipo][1] * m + 3) // 4 * 4

    try:
        registros = entero()
        etiqueta, n = entero(), entero()
        dims = [(nombre(), entero()) for _ in range(n if etiqueta else 0)]
        atributos()
        etiqueta, n = entero(), entero()
        variables = []
        for _ in range(n if etiqueta else 0):
            nom = nombre()
            ids = [entero() for _ in range(entero())]
            atributos()
            variables.append((nom, ids, entero(), entero(), entero(largo)))
    except (KeyError, IndexError):
        return None
    if pos[0] > len(cab):  # cabecera más larga de lo leído
        return None
    return registros, dims, variables


def netcdf_tiempos(path, frames=(0, 1, -1)):
    """
    El tiempo (ps) que Amber guarda en la variable 'time' de una trayectoria NetCDF, de esos frames (índices desde 0,
    -1 = el último), sin numpy (vale en el portal): {índice: ps}. None si no es un NetCDF clásico o no tiene 'time'
    (un mdcrd de texto, un NetCDF4). Así se sabe cuánto dura cada frame sin buscar el input que lo hizo
    """
    import struct
    try:
        with open(path, "rb") as f:
            cabecera = _cabecera_netcdf(f.read(65536))
            if not cabecera:
                return None
            registros, dims, variables = cabecera
            de_registro = [v for v in variables if v[1] and dims[v[1][0]][1] == 0]
            tiempo = next((v for v in de_registro if v[0] == "time" and len(v[1]) == 1 and v[2] in (5, 6)), None)
            if not tiempo:
                return None
            paso = sum(v[3] for v in de_registro) if len(de_registro) > 1 else _NC_TIPOS[tiempo[2]][1]
            f.seek(0, 2)
            caben = max(0, (f.tell() - min(v[4] for v in de_registro)) // paso) if paso else 0
            registros = min(registros, caben) if registros != 0xFFFFFFFF else caben
            formato, tam = (">f", 4) if tiempo[2] == 5 else (">d", 8)
            res = {}
            for i in frames:
                k = i if i >= 0 else registros + i
                if 0 <= k < registros:
                    f.seek(tiempo[4] + k * paso)
                    dato = f.read(tam)
                    if len(dato) == tam:
                        res[i] = struct.unpack(formato, dato)[0]
            return res
    except (OSError, KeyError, IndexError, struct.error):
        return None


def tiempo_restart(ruta):
    """
    El tiempo (ps) de un restart de Amber, sin numpy, o None: la variable 'time' de uno NetCDF (ntxo=2: sin dimensiones)
    o el segundo número de la segunda línea de uno de texto (átomos y tiempo). Con irest=1 la dinámica sigue contando
    desde él: lo que lleva un paso = (este tiempo - el de su partida) / dt
    """
    import struct
    try:
        with open(ruta, "rb") as f:
            cab = f.read(65536)
            if cab[:3] != b"CDF":
                lineas = cab.decode("ascii", "replace").splitlines()
                campos = lineas[1].split() if len(lineas) > 1 else []
                return float(campos[1].replace("D", "E")) if len(campos) > 1 else None
            cabecera = _cabecera_netcdf(cab)
            if not cabecera:
                return None
            _, dims, variables = cabecera
            v = next((v for v in variables if v[0] == "time" and v[2] in (5, 6)), None)
            if v is None:
                return None
            if v[1] and dims[v[1][0]][1] == 0:  # de registro: el del último frame
                return (netcdf_tiempos(ruta, (-1,)) or {}).get(-1)
            formato, tam = (">f", 4) if v[2] == 5 else (">d", 8)
            f.seek(v[4])
            return struct.unpack(formato, f.read(tam))[0]
    except (OSError, ValueError, KeyError, IndexError, struct.error):
        return None


def netcdf_num_frames(path):
    """
    Numero de frames de una trayectoria NetCDF (Amber), leido de la cabecera
    (campo numrecs) sin abrirla con cpptraj. Devuelve None si no es un NetCDF
    clasico o no se puede saber (p.ej. HDF5/NetCDF4 o fichero en streaming).
    """
    try:
        with open(path, "rb") as f:
            cabecera = f.read(12)
    except OSError:
        return None
    if len(cabecera) < 8 or cabecera[:3] != b"CDF":
        return None
    version = cabecera[3]
    if version in (1, 2):
        numrecs = int.from_bytes(cabecera[4:8], "big")
        return None if numrecs == 0xFFFFFFFF else numrecs
    if version == 5 and len(cabecera) >= 12:
        return int.from_bytes(cabecera[4:12], "big")
    return None


def netcdf_frames_escritos(path):
    """(frames que dice la cabecera, frames enteros que caben en el fichero) de una trayectoria NetCDF clásica o de 64
    bits, sin numpy (vale en el portal), o None si no se puede leer su cabecera. Un trozo cortado (un job que murió
    escribiendo, la cuota llena) dice más frames de los que tiene, y cpptraj lee los que faltan como ceros sin avisar"""
    try:
        with open(path, "rb") as f:
            cabecera = _cabecera_netcdf(f.read(65536))
            f.seek(0, 2)
            tam = f.tell()
    except OSError:
        return None
    return _registros_netcdf(cabecera, tam)[1:] if cabecera else None


def _registros_netcdf(cabecera, tam):
    """(bytes de un registro, los que dice la cabecera, los enteros que caben) de un NetCDF de tam bytes con esa
    cabecera (_cabecera_netcdf). Sin variables de registro, 0 bytes y los que dice"""
    registros, dims, variables = cabecera
    de_registro = [v for v in variables if v[1] and dims[v[1][0]][1] == 0]
    if not de_registro:
        return 0, registros, registros
    if len(de_registro) == 1:  # una sola variable de registro: sin relleno
        v = de_registro[0]
        paso = _NC_TIPOS[v[2]][1]
        for i in v[1][1:]:
            paso *= dims[i][1]
    else:
        paso = sum(v[3] for v in de_registro)
    caben = max(0, (tam - min(v[4] for v in de_registro)) // paso) if paso else registros
    if registros == 0xFFFFFFFF:  # en streaming: los que caben
        registros = caben
    return paso, registros, min(registros, caben)


def _netcdf_entero(cabecera, tam):
    """False si a un NetCDF de tam bytes con esa cabecera (_cabecera_netcdf) le falta parte de alguna variable: lo que
    numpy no deja abrir a netcdf_variables. Las de registro, con los frames enteros que tenga (una trayectoria a medias
    vale)"""
    _, dims, variables = cabecera
    paso, _, enteros = _registros_netcdf(cabecera, tam)
    for _, ids, tipo, _, inicio in variables:
        forma, veces, largo = [dims[i][1] for i in ids], 1, _NC_TIPOS[tipo][1]
        if forma and forma[0] == 0:
            forma, veces = forma[1:], enteros
        for n in forma:
            largo *= n
        if inicio + (paso * (veces - 1) + largo if veces else 0) > tam:
            return False
    return True


def netcdf_numeros(ruta, datos, nombre, trayectoria=True, todas=False):
    """
    Los números (en una lista, uno tras otro) de una variable float o double de un NetCDF clásico o de 64 bits, sin
    numpy (vale en el portal): los mismos que da netcdf_variables. datos: los bytes del fichero, ya leídos (ruta, para
    los errores). De una variable de registro (una trayectoria), los de sus frames enteros, o ValueError con
    trayectoria=False (se espera un restart). None si no está o no es de esos tipos. ValueError si no se entiende la
    cabecera o la variable está cortada (todas=True: cualquiera del fichero, como netcdf_variables: un restart sin el
    final de su caja no se da por bueno). Lo usan los dos lectores de restarts: derivacion.leer_restart y
    restricciones.leer_coordenadas
    """
    import struct
    cabecera = _cabecera_netcdf(datos[:1 << 20])
    if not cabecera:
        raise ValueError(f"{ruta}: its NetCDF header cannot be read")
    if todas and not _netcdf_entero(cabecera, len(datos)):
        raise ValueError(f"{ruta} is cut short")
    _, dims, variables = cabecera
    v = next((v for v in variables if v[0] == nombre and v[2] in (5, 6)), None)
    if v is None:
        return None
    forma, inicios = [dims[i][1] for i in v[1]], [v[4]]
    if forma and forma[0] == 0:
        if not trayectoria:
            raise ValueError(f"{ruta} is a trajectory, not a restart")
        paso, _, enteros = _registros_netcdf(cabecera, len(datos))
        forma, inicios = forma[1:], [v[4] + k * paso for k in range(enteros)]
    cuantos = 1
    for n in forma:
        cuantos *= n
    formato, tam = f">{cuantos}{'f' if v[2] == 5 else 'd'}", _NC_TIPOS[v[2]][1] * cuantos
    numeros = []
    for inicio in inicios:
        trozo = datos[inicio:inicio + tam]
        if len(trozo) != tam:
            raise ValueError(f"{ruta} is cut short")
        numeros += struct.unpack(formato, trozo)
    return numeros


BLOQUE_ANADIR = 1 << 26  # 64 MiB por escritura al añadir frames a una completa


def netcdf_anadir(completa, nuevos, bloque=BLOQUE_ANADIR):
    """Añade al final de `completa` los frames de `nuevos`, dos NetCDF clásicas o de 64 bits con la misma cabecera
    salvo el número de frames (las que escribe cpptraj con la misma topología): sus registros, copiados en escrituras
    grandes, y el número de frames en la cabecera al final (hasta entonces, quien la lea ve los frames de antes). Antes
    lo hacía cpptraj append, de 8 KiB en 8 KiB y reescribiendo la cabecera en cada frame, sobre la carpeta: en un NFS
    montado con sync, cada escritura espera al servidor. Lo que hubiera detrás de sus registros (un añadido
    cortado) se quita. Devuelve los frames que tiene ahora, o None sin tocarla si no se puede (otra cabecera, otro
    formato, frames que no están enteros en `nuevos`)"""
    try:
        with open(completa, "rb") as f:
            cab_c = f.read(65536)
        with open(nuevos, "rb") as f:
            cab_n = f.read(65536)
        tam_nuevos = os.path.getsize(nuevos)
    except OSError:
        return None
    hc, hn = _cabecera_netcdf(cab_c), _cabecera_netcdf(cab_n)
    if not hc or not hn or 0xFFFFFFFF in (hc[0], hn[0]):
        return None
    n_antes, dims, variables = hc
    n_nuevos = hn[0]
    de_registro = [v for v in variables if v[1] and dims[v[1][0]][1] == 0]
    if not de_registro:
        return None
    inicio = min(v[4] for v in de_registro)
    # todo lo de antes de los registros igual (dimensiones, atributos, variables, dónde empieza cada una y los datos que
    # no son de registro), salvo el número de frames: bytes 4 a 7
    if len(cab_c) < inicio or len(cab_n) < inicio or cab_c[:4] != cab_n[:4] or cab_c[8:inicio] != cab_n[8:inicio]:
        return None
    if len(de_registro) == 1:  # una sola variable de registro: sin relleno (como netcdf_frames_escritos)
        v = de_registro[0]
        paso = _NC_TIPOS[v[2]][1]
        for i in v[1][1:]:
            paso *= dims[i][1]
    else:
        paso = sum(v[3] for v in de_registro)
    if not paso or tam_nuevos < inicio + n_nuevos * paso or n_antes + n_nuevos > 0x7FFFFFFF:
        return None
    destino = inicio + n_antes * paso
    with open(nuevos, "rb") as fn, open(completa, "r+b") as fc:
        fc.truncate(destino)
        fn.seek(inicio)
        fc.seek(destino)
        quedan = n_nuevos * paso
        while quedan:
            datos = fn.read(min(bloque, quedan))
            if not datos:
                raise OSError(f"{nuevos} ends before its frames")
            fc.write(datos)
            quedan -= len(datos)
        fc.flush()
        os.fsync(fc.fileno())
        fc.seek(4)
        fc.write((n_antes + n_nuevos).to_bytes(4, "big"))
        fc.flush()
        os.fsync(fc.fileno())
    return n_antes + n_nuevos


def netcdf_num_atoms(path):
    """
    Numero de atomos de una trayectoria/restart NetCDF de Amber (dimension
    "atom" de la cabecera), sin cpptraj. None si no se puede leer.
    """
    try:
        with open(path, "rb") as f:
            datos = f.read(65536)
    except OSError:
        return None
    if len(datos) < 12 or datos[:3] != b"CDF" or datos[3] not in (1, 2, 5):
        return None
    ancho = 8 if datos[3] == 5 else 4  # CDF5 usa enteros de 8 bytes

    def entero(pos):
        return int.from_bytes(datos[pos:pos + ancho], "big"), pos + ancho

    pos = 4 + ancho  # magic + numrecs
    tag = int.from_bytes(datos[pos:pos + 4], "big")
    pos += 4
    if tag != 0x0A:  # NC_DIMENSION (0 = no hay dimensiones)
        return None
    n_dims, pos = entero(pos)
    for _ in range(n_dims):
        largo, pos = entero(pos)
        nombre = datos[pos:pos + largo].decode("ascii", "replace")
        pos += (largo + 3) // 4 * 4  # nombres con padding a 4 bytes
        valor, pos = entero(pos)
        if nombre == "atom":
            return valor
    return None


def paso_amber_acabado(restart):
    """¿Acabó el paso de Amber que escribió este restart? Por su salida (el mismo nombre, .o/.out/.mdout): sin la
    sección de tiempos del final ("5.  TIMINGS", también en una minimización; una dinámica escribe además "Final
    Performance Info") se paró a mitad y el restart es uno de ntwr (un pmemd que se cae en el primer NPT). Sin salida,
    como antes: el restart basta"""
    base = os.path.splitext(restart)[0]
    for ext in EXT_SALIDA_AMBER:
        if os.path.isfile(base + ext):
            with open(base + ext, "rb") as f:
                f.seek(max(0, os.path.getsize(base + ext) - 50000))
                final = f.read()
            return b"5.  TIMINGS" in final or b"Final Performance Info" in final
    return True


def restart_desbordado(ruta):
    """
    Nº de línea del primer campo desbordado ('****') de un restart de texto de Amber, o None. Con ntxo=1 cada
    coordenada tiene 12 caracteres (F12.7): una molécula que pasa de -999.9999999 Å (o de 9999.9999999) ya no cabe,
    Amber escribe asteriscos y pmemd no puede leerlo ("I could not understand line N"). Los NetCDF (ntxo=2) no
    tienen ese límite: None
    """
    try:
        with open(ruta, "rb") as f:
            if f.read(3) == b"CDF":
                return None
            f.seek(0)
            for n, linea in enumerate(f, start=1):
                if b"****" in linea:
                    return n
    except OSError:
        pass
    return None


def restart_num_atoms(ruta):
    """Numero de atomos de un restart/coordenadas de Amber: NetCDF (cabecera) o ASCII (2a linea), None si no"""
    n = netcdf_num_atoms(ruta)
    if n is not None:
        return n
    try:
        with open(ruta, errors="replace") as f:
            f.readline()
            return int(f.readline().split()[0])
    except (OSError, ValueError, IndexError):
        return None


def coordenadas_restart(ruta):
    """[(x, y, z)] de un restart o inpcrd de Amber de texto (el .rst7 de tleap) o NetCDF (con numpy), o None si no se
    lee. En el portal (sin numpy) solo los de texto"""
    try:
        with open(ruta, "rb") as f:
            cabeza = f.read(3)
        if cabeza == b"CDF":
            xyz = netcdf_variables(ruta)["coordinates"].reshape(-1, 3)
            return [tuple(float(v) for v in fila) for fila in xyz]
        with open(ruta, errors="replace") as f:
            f.readline()
            n = int(f.readline().split()[0])
            valores = []
            while len(valores) < 3 * n:
                linea = f.readline().rstrip("\n")
                if not linea:
                    break
                valores += [float(linea[k:k + 12]) for k in range(0, len(linea), 12) if linea[k:k + 12].strip()]
    except (OSError, ValueError, IndexError, KeyError, ImportError, AttributeError):
        return None
    return [tuple(valores[3 * i:3 * i + 3]) for i in range(n)] if len(valores) >= 3 * n else None


# ----------------------------------------------------------- los trozos de la producción: orden, huecos, huellas, reloj
# Los trozos que ha leído este job ({nombre: huella_trozo}, apuntar_trozos: los jobs que leen los trozos y no la
# completa, analisis.tramo_trozos). guardar_meta los apunta en "huellas_trozos" y status da el análisis por
# desactualizado si alguno ha cambiado o ya no está (trozos_leidos_cambiados)
_TROZOS_LEIDOS = {}


def apuntar_trozos(trozos):
    """Apunta para los metadatos de este job los trozos que lee y su huella"""
    _TROZOS_LEIDOS.clear()
    _TROZOS_LEIDOS.update((os.path.basename(t), huella_trozo(t)) for t in trozos)


def trozos_leidos_cambiados(meta):
    """Los trozos que leyó un análisis (huellas_trozos de sus metadatos) que ya no son los que eran o ya no están, en
    el orden de la dinámica"""
    huellas = meta.get("huellas_trozos")
    if not isinstance(huellas, dict):
        return []
    return sorted((t for t, h in huellas.items() if huella_trozo(t) != h), key=orden_trozos)


# Un paso de la equilibración que pmemd.cuda paró (la caja cambió demasiado) y sub_eq.sh siguió desde su último
# restart: lo del intento parado queda como <x>_part1.o/.x/.rst, <x>_part2... y lo del último con el nombre de siempre
RE_PARTE = re.compile(r"^(.+)_part(\d+)$")


def partes_salida(salida):
    """Las salidas de los trozos de un paso de Amber en orden (<x>_part1.o, <x>_part2.o...) y la del último (salida,
    si existe). Sin trozos, [salida]"""
    base, ext = os.path.splitext(salida)
    partes = []
    for f in glob.glob(glob.escape(base) + "_part[0-9]*" + glob.escape(ext)):
        m = RE_PARTE.match(os.path.splitext(f)[0])
        if m and m.group(1) == base:
            partes.append((int(m.group(2)), f))
    return [f for _, f in sorted(partes)] + ([salida] if os.path.isfile(salida) else [])


def unir_partes(registros):
    """Los registros (el tiempo en ps delante) de los trozos de un paso uno detrás de otro: de cada trozo, los de antes
    del primero del siguiente (el que se paró escribió energías después del restart del que siguió el otro)"""
    res = []
    for k, regs in enumerate(registros):
        siguiente = next((r[0][0] for r in registros[k + 1:] if r), None)
        res += [x for x in regs if siguiente is None or x[0] < siguiente]
    return res


def ns_por_frame_nc(chunks, muestra=6):
    """
    Tiempo por frame (ns) de los trozos de una dinámica, del tiempo que guarda cada NetCDF (netcdf_tiempos): en cada
    trozo con 2 o más frames, (último - primero) / (frames - 1). Con un frame por trozo, la diferencia entre el de uno
    y el del siguiente (si el tiempo sigue de un trozo al otro). Mira los primeros y los últimos 'muestra' trozos y se
    queda con el valor de la mayoría. None si no tienen tiempo (un mdcrd de texto) o no da un valor positivo
    """
    chunks = list(chunks)
    corte = min(muestra // 2, len(chunks))
    grupos = [chunks[:corte], chunks[max(corte, len(chunks) - (muestra - muestra // 2)):]]  # trozos seguidos
    valores = []
    for grupo in grupos:
        anterior = None
        for c in grupo:
            # los frames enteros: con uno cortado, los de la cabecera daban otro tiempo (el último, de otro frame)
            escritos = netcdf_frames_escritos(c)
            n = escritos[1] if escritos else netcdf_num_frames(c)
            t = netcdf_tiempos(c) if n else None
            if not t or 0 not in t:
                anterior = None
                continue
            # 4 cifras: el tiempo va en float32, y a 1 µs la resta lleva ruido (100,007 ps por 100)
            if n >= 2 and -1 in t and t[-1] > t[0]:
                valores.append(float(f"{(t[-1] - t[0]) / (n - 1):.4g}"))
            elif n == 1 and anterior is not None and t[0] > anterior:
                valores.append(float(f"{t[0] - anterior:.4g}"))
            anterior = t.get(-1, t[0])
    if not valores:
        return None
    ps = max(set(valores), key=valores.count)
    return ps / 1000.0


def _paso_trozo(tiempos, n):
    """(primer tiempo, paso) en ps de un trozo con sus tiempos {0, 1, n-1} (netcdf_tiempos), o None si no los tiene o
    no guarda a intervalos iguales. Con un frame, (tiempo, None)"""
    if not tiempos or 0 not in tiempos:
        return None
    if n == 1:
        return tiempos[0], None
    if n - 1 not in tiempos or 1 not in tiempos or tiempos[n - 1] <= tiempos[0]:
        return None
    paso = (tiempos[n - 1] - tiempos[0]) / (n - 1)
    if abs((tiempos[1] - tiempos[0]) - paso) > 0.05 * paso:  # dentro de un trozo, un ntwx
        return None
    return tiempos[0], paso


def reloj_trozos(trozos, n_trozo=None):
    """El tiempo de cada frame de una dinámica en trozos, del 'time' de sus NetCDF, sin numpy (el portal y los jobs):
    [(frames, t0, paso)] por trozo, en ns desde el inicio de la producción (t0, el de su primer frame; paso, entre los
    suyos). El frame 1 está a un paso del inicio, como en ns_por_frame (frame i = i·dt). Si todos guardan igual
    (lo normal: lee solo el primer trozo y el último), es exactamente frame i = i·dt. Con un bloque que guarda a otro
    ritmo (otro ntwx), frame i = i·dt daba otro frame y otra duración: 0,12 ns de una dinámica de 0,48, y --frames
    0.10ns sacaba el de 0,28 ns rotulado 0,10. None si algún trozo no tiene tiempo, o si
    el tiempo no sigue de un trozo al siguiente (vuelve a empezar o salta): entonces vale frame i = i·dt"""
    trozos = list(trozos)
    n_trozo = list(n_trozo) if n_trozo is not None else [netcdf_num_frames(t) for t in trozos]
    if not trozos or any(not n for n in n_trozo):
        return None

    def leido(k):
        n = n_trozo[k]
        return _paso_trozo(netcdf_tiempos(trozos[k], (0, 1, n - 1)), n)
    primero = leido(0)
    if not primero or primero[1] is None:
        return None
    paso = float(f"{primero[1]:.4g}")  # 4 cifras, como ns_por_frame_nc (el tiempo va en float32)
    origen = primero[0] - paso
    total = sum(n_trozo)
    ultimo = netcdf_tiempos(trozos[-1], (n_trozo[-1] - 1,))
    if ultimo and n_trozo[-1] - 1 in ultimo and abs(ultimo[n_trozo[-1] - 1] - origen - total * paso) <= 0.5 * paso:
        reloj, hechos = [], 0  # todos al mismo ritmo: i·dt exacto, sin leer los de en medio
        for n in n_trozo:
            reloj.append((n, (hechos + 1) * paso / 1000.0, paso / 1000.0))
            hechos += n
        return reloj
    reloj, fin_anterior = [], None
    for k in range(len(trozos)):
        dato = primero if k == 0 else leido(k)
        if not dato:
            return None
        t0, p = dato
        if fin_anterior is not None:
            salto = t0 - fin_anterior
            p = salto if p is None else p
            if salto <= 0 or abs(salto - p) > 0.05 * p:  # vuelve a empezar (CHARMM-GUI) o falta un trozo
                return None
        if p is None:
            return None
        p = float(f"{p:.4g}")
        reloj.append((n_trozo[k], round((t0 - origen) / 1000.0, 7), p / 1000.0))
        fin_anterior = t0 + (n_trozo[k] - 1) * p
    return reloj


def tiempo_frame(reloj, frame):
    """El tiempo (ns) del frame (numeración de toda la dinámica, desde 1) según reloj_trozos"""
    for n, t0, paso in reloj:
        if frame <= n:
            return round(t0 + (frame - 1) * paso, 7)
        frame -= n
    raise ValueError("frame beyond the run")


def frame_de_tiempo(reloj, ns):
    """El frame (desde 1) más cercano a ese instante (ns) según reloj_trozos; en un empate, el de antes"""
    mejor, distancia, antes = 1, None, 0
    for n, t0, paso in reloj:
        j = min(n - 1, max(0, int(round((ns - t0) / paso)) if paso else 0))
        for k in {max(0, j - 1), j, min(n - 1, j + 1)}:
            d = abs(t0 + k * paso - ns)
            if distancia is None or d < distancia - 1e-12 or (abs(d - distancia) <= 1e-12 and antes + k + 1 < mejor):
                mejor, distancia = antes + k + 1, d
        antes += n
    return mejor


def reloj_uniforme(reloj):
    """Si todos los trozos guardan al mismo ritmo (frame i = i·dt)"""
    return len({round(p, 9) for _, _, p in reloj}) <= 1


def texto_reloj(trozos, reloj):
    """'x_md1.nc ... x_md2.nc every 10 ps, x_md3.nc every 100 ps': cada tramo de trozos seguidos con su intervalo"""
    tramos = []
    for t, (_, _, p) in zip(trozos, reloj):
        if tramos and round(tramos[-1][2], 9) == round(p, 9):
            tramos[-1][1] = t
        else:
            tramos.append([t, t, p])
    return ", ".join((a if a == b else f"{a} ... {b}") + f" every {texto_ns(p * 1000)} ps" for a, b, p in tramos)


# Trayectorias de minimización/equilibración (sub_eq.sh las deja junto a la producción: <x>_eq_heat.x...)
RE_EQUILIBRACION = re.compile(r"eq_|eq\d|equil|heat|press|min\d|minim", re.IGNORECASE)

_RE_MD_TROZO = re.compile(r"md(\d+)(?:_k(\d+))?")

# Un trozo de la producción de makep prod: <x>_mdN.x o <x>_mdN_kM.x (también .nc)
# La salida de Amber de un bloque de la producción (x_md12.o, x_md12.out, x_md12.mdout): la de methods.txt y la de
# Simulation setup
RE_SALIDA_BLOQUE = re.compile(r"md\d+\.(?:o|out|mdout)$")

RE_TROZO_PROD = re.compile(r"_md\d+(?:_k\d+)?\.(?:x|nc)$")

# Una fecha en el nombre (prod_2026-11-03.nc, run_20261103.nc): su último número no es el de un bloque
_RE_FECHA_TROZO = re.compile(r"(?<!\d)(?:19|20)\d\d[-_]?[01]\d[-_]?[0-3]\d(?!\d)")


def _md_trozo(base):
    """El último mdN (o mdN_kM) del nombre de un trozo. Con otro 'md' y un número antes (1md3_md12.x: un PDB), el
    primero daba 3 a todos los trozos, y se ordenaban por el nombre (md1, md10, md100, md11...)"""
    ms = list(_RE_MD_TROZO.finditer(base))
    return ms[-1] if ms else None


def orden_trozos(nombre):
    """Clave para ordenar los trozos de una dinámica (y sus restarts) como los concatena fulltraj: por el N de x_mdN
    (los x_mdN_kM antes, del M más alto al más bajo) o, sin 'md', por el último número del nombre (block_001,
    step7_12). Lo usan los jobs (AnalisisAP), status y report"""
    base = os.path.basename(nombre)
    m = _md_trozo(base)
    if m:
        k = int(m.group(2)) if m.group(2) else -1
        clave = (1 if k == -1 else 0, -k, int(m.group(1)))
    else:
        numeros = re.findall(r"\d+", os.path.splitext(base)[0])
        clave = (2, 0, int(numeros[-1])) if numeros else (3, 0, 0)
    return clave + (base,)


def numero_trozo(nombre):
    """(número, inicio, fin) del número de bloque de un trozo en su nombre (sin la carpeta), por la regla de
    orden_trozos: el N de x_mdN (o de x_mdN_kM) o, sin 'md', el último número del nombre (block_001, step7_12). None
    si no tiene número"""
    base = os.path.basename(nombre)
    m = _md_trozo(base)
    if m:
        return int(m.group(1)), m.start(1), m.end(1)
    numeros = list(re.finditer(r"\d+", os.path.splitext(base)[0]))
    return (int(numeros[-1].group()), numeros[-1].start(), numeros[-1].end()) if numeros else None


def huecos_trozos(trozos):
    """Los trozos que faltan en la numeración de una dinámica, del 1 (o del 0, si está) al último, con el nombre que
    tendrían (el de uno que está con el número cambiado, con sus ceros: block_004.nc al lado de block_001.nc). fulltraj
    junta los que hay y los análisis cuentan el tiempo sin el que falta: 199 trozos de 5 ns numerados hasta md200
    daban 995 ns, sin que status ni fulltraj dijeran por qué (en una carpeta sin makep prod, que sí lo dice en sus
    bloques). Sin x_mdN y con 3 números o más que van de N en N (prod_100ns, prod_200ns...), los que faltan de N en
    N. Los de antes del primero, solo si son uno o dos (una serie que empieza en md101: los primeros, archivados).
    [] si no falta ninguno, si hay un trozo solo, si alguno no tiene número o lleva una fecha, si dos trozos sin mdN
    tienen el mismo último número (prod1_r3, prod2_r3: no es el de bloque) o si faltarían muchos más de los que hay"""
    numeros, nombres, de_md = {}, {}, True
    for t in trozos:
        base = os.path.basename(t)
        n = numero_trozo(t)
        if n is None or _RE_FECHA_TROZO.search(base):
            return []
        de_md = de_md and _md_trozo(base) is not None
        nombres.setdefault(n[0], set()).add(re.sub(r"_k\d+", "", os.path.splitext(base)[0]))
        if not de_md and len(nombres[n[0]]) > 1:
            return []
        numeros.setdefault(n[0], (t, n))
    if len(numeros) < 2:
        return []
    paso = 1
    if not de_md and len(numeros) >= 3:
        paso = 0
        for n in numeros:
            paso = math.gcd(paso, n)
    inicio = 0 if 0 in numeros else paso
    if min(numeros) - inicio > 2 * paso:
        inicio = min(numeros)
    if (max(numeros) - inicio) // paso + 1 > 2 * len(numeros) + 20:
        return []
    faltan = [k for k in range(inicio, max(numeros) + 1, paso) if k not in numeros]
    if not faltan:
        return []
    # los que faltan, con el nombre del primero cambiando su número (sin el _kM de un trozo de un bloque partido)
    plantilla, (_, a, b) = numeros[min(numeros)]
    base, carpeta = os.path.basename(plantilla), os.path.dirname(plantilla)
    base = base[:b] + re.sub(r"_k\d+", "", base[b:])
    ancho = b - a if base[a] == "0" and b - a > 1 else 0
    return [os.path.join(carpeta, base[:a] + str(k).zfill(ancho) + base[b:]) for k in faltan]


def texto_huecos(faltan, ns_trozo=None):
    """El aviso de huecos_trozos: cuáles faltan y qué supone. ns_trozo: lo que dura un trozo, si se sabe"""
    lista = ", ".join(os.path.basename(f) for f in faltan[:5]) + (f" and {len(faltan) - 5} more" if len(faltan) > 5
                                                                 else "")
    uno = len(faltan) == 1
    return (f"{len(faltan)} chunk{'' if uno else 's'} missing in the numbering ({lista}: deleted, or not run?). The "
            f"full trajectory joins the others without {'it' if uno else 'them'}, so in the time axis of the analyses "
            f"the frames after {'it' if uno else 'each one'} come earlier than their real time"
            + (f" ({texto_ns(ns_trozo)} ns per missing chunk)" if ns_trozo else ""))


def fecha_trozo(archivo):
    """mtime entero de un trozo. Solo para los .json de fulltraj de antes de huella_trozo (fechas)"""
    try:
        return int(os.path.getmtime(archivo))
    except OSError:
        return None


BLOQUE_HUELLA_TROZO = 1 << 16

# Las huellas ya calculadas en este proceso, por fichero y su stat: status mira los mismos trozos para la completa y
# para cada job que los lee. El ctime cambia con cualquier escritura y no se puede poner a mano (touch -d no lo toca)
_HUELLAS_TROZO = {}


def huella_trozo(archivo, bloque=BLOQUE_HUELLA_TROZO):
    """Huella del contenido de un trozo: su tamaño y el sha256 de sus primeros y sus últimos 64 KiB (la cabecera, los
    primeros átomos del primer frame, los últimos del último y su caja). Otra dinámica con los mismos frames da otra.
    Antes se miraba la fecha: un trozo sustituido conservándola (cp -p, rsync -a, touch -r) pasaba por el de antes y
    --outdated daba por buenos los análisis. Lee 128 KiB por trozo (el portal no tiene que leer
    trozos de 1 GB enteros); None si no se puede leer"""
    try:
        st = os.stat(archivo)
        clave = (os.path.abspath(archivo), st.st_size, st.st_mtime_ns, st.st_ctime_ns, st.st_ino, bloque)
        if clave in _HUELLAS_TROZO:
            return _HUELLAS_TROZO[clave]
        h = hashlib.sha256()
        with open(archivo, "rb") as f:
            h.update(f.read(bloque))
            if st.st_size > bloque:
                f.seek(max(bloque, st.st_size - bloque))
                h.update(f.read(bloque))
    except OSError:
        return None
    _HUELLAS_TROZO[clave] = f"{st.st_size}:{h.hexdigest()[:20]}"
    return _HUELLAS_TROZO[clave]


def trozo_cambiado(meta, trozo, ruta=None):
    """Si un trozo que concatenó fulltraj (meta = el .json de la completa) ya no es el que era: por su huella
    (huellas_trozos) y, en un .json de antes de ellas, por su fecha (fechas). ruta: dónde está ahora (por defecto, el
    nombre). Lo usan fulltraj (qué reutiliza) y status (si la completa está al día), los dos con esta"""
    ruta = ruta or trozo
    huellas = meta.get("huellas_trozos")
    if isinstance(huellas, dict) and trozo in huellas:
        return huellas[trozo] != huella_trozo(ruta)
    fechas = meta.get("fechas")
    return isinstance(fechas, dict) and trozo in fechas and fechas[trozo] != fecha_trozo(ruta)


def huellas_referencia(ref, super_ref=None):
    """{fichero: sha256} de lo que fija el sistema de coordenadas de una *mdfull.nc: la referencia de fulltraj y los
    ficheros de super_ref (su rst o PDB y su top). fulltraj las apunta en su .json (huellas)"""
    rutas = [ref] + list((super_ref or [])[:2])
    return {r: sha256_fichero(r) for r in dict.fromkeys(rutas) if r and os.path.isfile(r)}


def referencia_cambiada(meta):
    """El fichero de la referencia de una *mdfull.nc (meta = su .json de fulltraj) que ha cambiado desde que se hizo, o
    None. Antes fulltraj reutilizaba sus frames, alineados a la de antes, y alineaba los trozos nuevos a la de ahora:
    dos sistemas de referencia en la misma trayectoria. Un .json de antes de las huellas, por la fecha"""
    rutas = [meta.get("referencia")] + list((meta.get("super_ref") or [])[:2])
    rutas = [r for r in dict.fromkeys(rutas) if isinstance(r, str) and r]
    huellas = meta.get("huellas")
    if isinstance(huellas, dict):
        return next((r for r in rutas if r in huellas and os.path.isfile(r) and sha256_fichero(r) != huellas[r]), None)
    try:
        hecha = datetime.datetime.fromisoformat(meta["fecha"]).timestamp()
    except (KeyError, TypeError, ValueError):
        return None
    return next((r for r in rutas if os.path.isfile(r) and os.path.getmtime(r) > hecha + 1), None)


def lecturas_trozos(trozos, frames, inicio, fin, stride):
    """Los trajin de cada trozo con los frames del tramo [inicio, fin] (numeración global, desde 1), uno de cada
    stride: [(trozo, inicio local, fin local, [frames globales])]. Un trozo sin nº de frames (no NetCDF): entero"""
    lecturas, offset = [], 0
    for trozo, n in zip(trozos, frames):
        if n is None:
            lecturas.append((trozo, 1, "last", None))
            continue
        a, b = max(inicio, offset + 1), min(fin, offset + n)
        primero = inicio + -(-(a - inicio) // stride) * stride
        if primero <= b:
            lecturas.append((trozo, primero - offset, b - offset, list(range(primero, b + 1, stride))))
        offset += n
    return lecturas


# -------------------------------------------------------------------------------- las trayectorias completas y sus tops
def tops_recortados(archivos_top):
    """Los tops recortados que pueden ser los de la trayectoria completa, en el orden en que se prueban: FTraj.<top>
    (de fulltraj, con su máscara), NoWat.* / *nowat* / *dry* y RMSDMask.* (de rmsd)"""
    return list(dict.fromkeys([f for f in archivos_top if f.startswith("FTraj.")]
                              + [f for f in archivos_top if f.startswith("NoWat.") or "nowat" in f.lower()
                                 or "dry" in f.lower()]
                              + [f for f in archivos_top if f.startswith("RMSDMask.")]))


def top_trayectoria_completa(archivos_top, top_original, trayectoria):
    """El top de la trayectoria completa: el primero de tops_recortados y el original con sus mismos átomos. Sin poder
    leer los de la trayectoria, el primero de los recortados. -> (top o None, átomos de la trayectoria o None). La
    misma regla en los jobs (AnalisisAP.busca_top_fulltraj) y en el portal"""
    candidatos = tops_recortados(archivos_top)
    n_traj = netcdf_num_atoms(trayectoria) if trayectoria else None
    if n_traj is None:
        return (candidatos[0] if candidatos else None), None
    return next((t for t in candidatos + [top_original] if top_num_atoms(t) == n_traj), None), n_traj


def trayectorias_completas(carpeta="."):
    """Las trayectorias completas de la carpeta (NetCDF con full/traj/dry en el nombre, lo que filtrar_chunks deja
    fuera de los trozos), la *mdfull.nc de fulltraj primero. La misma regla en los jobs (AnalisisAP) y en el portal
    (validator): antes un job cogía el primero de os.listdir() y el top se elegía con otro"""
    try:
        nombres = os.listdir(carpeta)
    except OSError:
        return []
    candidatos = sorted(f for f in nombres if f.endswith(".nc") and any(x in f.lower() for x in ("full", "traj", "dry")))
    return [f for f in candidatos if f.endswith("mdfull.nc")] + [f for f in candidatos if not f.endswith("mdfull.nc")]


def filtrar_chunks(archivos):
    """
    De una lista de .nc/.x, deja solo los trozos de la dinamica a concatenar:
    - fuera trayectorias ya procesadas (full/traj/dry), las de GaMD (gamd0./gamd.) y las de la equilibracion
      (<x>_eq_heat.x, eq_press, step6.x_equilibration...: makep replicas las deja junto a la produccion)
    - si hay archivos "md" (protocolo propio), solo esos
    - si hay produccion de CHARMM-GUI (step7_*), solo esa
    """
    # por el nombre del fichero (no la ruta), y un trozo de makep prod (<x>_mdN.x) es un trozo aunque su <x> (el nombre
    # del sistema) parezca otra cosa: 1eq2_md1.x, 4dry_md1.x, plasmin1_md1.x, hsp_heat_md1.x salían como equilibración
    # o ya procesados, y el job decía "No valid trajectory file found"
    def otra(f):
        base = os.path.basename(f)
        return not RE_TROZO_PROD.search(base) and (
            any(x in base.lower() for x in ("full", "traj", "dry", "gamd0.", "gamd.")) or RE_EQUILIBRACION.search(base))

    chunks = [f for f in archivos if not otra(f)]
    md = [f for f in chunks if "md" in os.path.basename(f)]
    if md:
        chunks = md
    produccion = [f for f in chunks if f.startswith("step7")]
    if produccion:
        chunks = produccion
    return chunks


# -------------------------------------------------------------- las entradas de Amber: namelist, dt, ntwx, ns por frame
# Un número de un namelist de Fortran: 0.002, .002, 2.0d-3, 2E-3, -1
_NUMERO_FORTRAN = r"[+-]?(?:\d+\.?\d*|\.\d+)(?:[eEdD][+-]?\d+)?"

# Las claves del &cntrl que cambian el protocolo de una dinámica (no su salida ni su forma de escribirla): con otro
# valor a mitad de la producción, una trayectoria tendría dos protocolos. ntwx y nstlim cambian el tiempo por frame y
# el de cada trozo
CLAVES_PROTOCOLO = ("dt", "cut", "temp0", "ntt", "gamma_ln", "tautp", "ntp", "barostat", "pres0", "taup", "ntb",
                    "ntc", "ntf", "ntr", "nmropt", "ntwx", "nstlim")


def sin_comentarios_namelist(texto):
    """El texto de un input de Amber sin sus comentarios: las líneas que empiezan por # y, en las otras, de un ! fuera
    de comillas hasta el final de la línea (el ! de una máscara, restraintmask='!:WAT', no es un comentario). La regla
    de valor_namelist y de metodos.leer_cntrl: methods.txt leía dt=0.002, ! dt=0.004 como 4 fs"""
    lineas = []
    for linea in texto.splitlines():
        if linea.lstrip().startswith("#"):
            continue
        comilla = None
        for i, c in enumerate(linea):
            if comilla:
                comilla = None if c == comilla else comilla
            elif c in "'\"":
                comilla = c
            elif c == "!":
                linea = linea[:i]
                break
        lineas.append(linea)
    return "\n".join(lineas)


def _bloque_cntrl(texto):
    """(inicio, fin) del namelist &cntrl de un input de Amber (o de su eco en la salida): hasta su / en una línea, su
    &end o el namelist siguiente (&ewald, &wt...). None si no hay"""
    m = re.search(r"&cntrl\b", texto, re.I)
    if not m:
        return None
    fin = re.compile(r"(?m)^\s*/\s*$|&end\b|&(?!cntrl\b)\w+", re.I).search(texto, m.end())
    return m.start(), fin.start() if fin else len(texto)


def valor_namelist(texto, clave, entero=False):
    """El valor de una clave de un input de Amber (o del eco de su salida) como número, o None. Como lo lee Fortran: sin
    distinguir mayúsculas (DT = dt) y con los exponentes d/D (2.0d-3 = 0,002), sin los comentarios
    (sin_comentarios_namelist). Antes cada lector tenía su regex, en minúsculas y sin exponente: dt=2.0d-3 se leía
    2 ps, DT=0.004 no se veía (la comprobación de HMR no se hacía) y temp0=3.1d2 era 3,1 K"""
    limpio = sin_comentarios_namelist(texto)
    patron = re.compile(rf"(?<![\w%]){re.escape(clave)}\s*=\s*({_NUMERO_FORTRAN})", re.I)
    # Repetida dentro de &cntrl, Fortran se queda con la última (antes se leía la primera);
    # una clave que no está en &cntrl (las de &ewald), donde esté, como antes
    bloque = _bloque_cntrl(limpio)
    en_cntrl = list(patron.finditer(limpio, *bloque)) if bloque else []
    m = en_cntrl[-1] if en_cntrl else patron.search(limpio)
    if not m:
        return None
    try:
        v = float(m.group(1).lower().replace("d", "e"))
    except ValueError:
        return None
    return int(round(v)) if entero else v


def _dt_ntwx(ruta):
    """(dt en ps, ntwx) de un input o una salida de Amber, (None, None) si no aparecen"""
    try:
        with open(ruta, errors="replace") as f:
            texto = f.read(200000)
    except OSError:
        return None, None
    dt, ntwx = valor_namelist(texto, "dt"), valor_namelist(texto, "ntwx", entero=True)
    return dt, (ntwx if ntwx and ntwx > 0 else None)


def ns_por_frame(chunks, carpeta="."):
    """Tiempo por frame (ns) de una dinámica en trozos, con la misma regla en el portal (status, compare) y en los
    jobs (AnalisisAP.obtener_tiempo_por_frame) -> (ns o None, de dónde sale, avisos):
    1. el que guarda cada frame en el NetCDF de los trozos (ns_por_frame_nc)
    2. dt*ntwx del input o la salida de Amber de cada trozo (EXT_ENTRADA_SALIDA, la producción de CHARMM-GUI solo
       tiene step7_N.mdout). Con distintos, el de la mayoría de los frames, con un aviso
    3. el primero que lo tenga de mdin, los *.mdin y *.in de la carpeta y sus salidas (*.mdout, *.out, *.o), sin
       los de la equilibración y la minimización (RE_EQUILIBRACION: en una carpeta de CHARMM-GUI el primero era
       step6.1_equilibration.mdin, 5 ps por frame, y 1000 bloques de 1 ns salían como 50 ns)"""
    rutas = [os.path.join(carpeta, c) for c in chunks]
    ns = ns_por_frame_nc(rutas)
    if ns:
        return ns, f"the time stored in the NetCDF chunks, e.g. {os.path.basename(chunks[0])}", []
    por_trozo = []  # (trozo, frames, ns/frame o None, input)
    for c, ruta in zip(chunks, rutas):
        base = os.path.splitext(ruta)[0]
        entrada = next((base + e for e in EXT_ENTRADA_SALIDA if os.path.exists(base + e)), None)
        dt, ntwx = _dt_ntwx(entrada) if entrada else (None, None)
        por_trozo.append((os.path.basename(c), netcdf_num_frames(ruta), dt * ntwx / 1000.0 if dt and ntwx else None,
                          os.path.basename(entrada) if entrada else None))
    if por_trozo and all(x[2] for x in por_trozo):
        de_donde = f"dt*ntwx of the inputs of {len(por_trozo)} chunks, e.g. {por_trozo[0][3]}"
        if len({round(x[2], 9) for x in por_trozo}) == 1:
            return por_trozo[0][2], de_donde, []
        peso = {}
        for _, n, v, _ in por_trozo:
            peso[v] = peso.get(v, 0) + (n or 0)
        ns = max(peso, key=peso.get)
        return ns, de_donde, (["the chunks do not have the same time per frame:"]
                              + [f"  {c}: {v} ns/frame ({n} frames, {e})" for c, n, v, e in por_trozo]
                              + [f"Using {ns} ns/frame (that of most frames): the time axis is approximate"])
    for f in entradas_dinamica(carpeta):
        dt, ntwx = _dt_ntwx(os.path.join(carpeta, f))
        if dt and ntwx:
            return dt * ntwx / 1000.0, f"dt={dt} ps and ntwx={ntwx} of {f}", []
    return None, None, []


def trozos_dt(carpeta=".", frames=None):
    """Los trozos de la dinámica de una carpeta con los que se calcula su tiempo por frame (ns_por_frame), en el orden
    de fulltraj (orden_trozos): filtrar_chunks y sin los que tienen 0 frames en su cabecera (los de texto, sin cabecera
    NetCDF, se quedan: el input de su bloque dice el dt). Nombres sin la carpeta; [] sin ella. frames: {trozo: frames}
    ya leídos. La lista de los jobs (AnalisisAP.obtener_tiempo_por_frame), de compare y de landscape, que eran tres
    copias"""
    try:
        nombres = [f for f in os.listdir(carpeta) if f.endswith(EXT_TRAYECTORIA)]
    except OSError:
        return []
    frames = frames or {}

    def n(c):
        return frames[c] if c in frames else netcdf_num_frames(os.path.join(carpeta, c))
    return sorted((c for c in filtrar_chunks(nombres) if n(c) != 0), key=orden_trozos)


def ns_por_frame_carpeta(carpeta="."):
    """ns_por_frame de los trozos de la carpeta (trozos_dt): (ns, de dónde, avisos)"""
    return ns_por_frame(trozos_dt(carpeta), carpeta)


def entradas_dinamica(carpeta="."):
    """Los inputs y las salidas de Amber de la dinámica de la carpeta, en el orden en que se miran: mdin, los *.mdin y
    *.in y sus salidas (*.mdout, *.out, *.o), sin los de la equilibración y la minimización (RE_EQUILIBRACION)"""
    candidatos = ["mdin"] + [f for patron in ("*.mdin", "*.in", "*.mdout", "*.out", "*.o")
                             for f in sorted(os.path.basename(x) for x in glob.glob(os.path.join(carpeta, patron)))]
    return [f for f in candidatos if not RE_EQUILIBRACION.search(f)]


def temperatura_dinamica(carpeta="."):
    """(temp0 en K, de qué fichero) de la dinámica de la carpeta, o (None, None): el primero de entradas_dinamica que
    lo tenga (sin la equilibración: el calentamiento parte de 0 K). La T de -kT ln P en las superficies de energía
    libre (pca, measures): antes 300 K siempre, también en una membrana a 310 K (consejo del 10/11/2026)"""
    for f in entradas_dinamica(carpeta):
        try:
            with open(os.path.join(carpeta, f), errors="replace") as fh:
                t = valor_namelist(fh.read(200000), "temp0")
        except OSError:
            continue
        if t and t > 0:
            return t, f
    return None, None


# ----------------------------------------------------------------------------------------- la referencia y los restarts
def base_restart(nombre):
    """'9mqy_inter_min2.rst7' -> '9mqy_inter_min2' (sin extensión de restart)"""
    for ext in EXT_RESTART:
        if nombre.endswith(ext):
            return nombre[:-len(ext)]
    return nombre


def coincide_prioridad(archivo, prioridad):
    """
    ¿El restart es de ese paso? Se compara sin la extensión y sin que siga otro dígito:
    'min2' -> x_min2.rst, x_min2.r, x_min2.rst7 (no x_min20.rst); 'eq_press' -> x_eq_press.r (no el restart de un
    trozo que se paró, x_eq_press_part1.rst: RE_PARTE)
    """
    base = base_restart(os.path.basename(archivo))
    return re.search(re.escape(prioridad) + r"(?![0-9])(?!_part[0-9])", base) is not None


def elegir_referencia(restarts, prioridades):
    """Primer restart según el orden de prioridades (PRIORIDADES_REF), o None"""
    for prioridad in prioridades:
        for archivo in restarts:
            if coincide_prioridad(archivo, prioridad):
                return archivo
    return None


def elegir_restarts(pedidos, restarts):
    """Los restarts de la carpeta (restarts) que nombra --rst de rst2pdb: cada pedido, el nombre de un fichero
    (x_md10.rst; con otra extensión, el de la carpeta: x_md10.rst7) o su paso (md10, eq6, min2: coincide_prioridad,
    la regla de la referencia, así que md1 no es x_md10.rst), separados por espacios o comas. La regla del portal
    (submit_job) y del job.
    -> (los elegidos, sin repetir y en el orden de restarts; [los pedidos que no nombran ninguno])"""
    elegidos, sueltos = set(), []
    for pedido in (p for texto in pedidos for p in texto.replace(",", " ").split()):
        base = os.path.basename(pedido)
        hay = ([r for r in restarts if os.path.basename(r) == base]
               or [r for r in restarts if coincide_prioridad(r, base_restart(base))])
        if not hay:
            sueltos.append(pedido)
        elegidos.update(hay)
    return [r for r in restarts if r in elegidos], sueltos


def referencia_por_defecto(restarts, prioridades):
    """(referencia, de_respaldo): el restart que elegir_referencia da por las prioridades o, si ninguno coincide, el
    primero en el orden de los trozos (orden_trozos), de respaldo; (None, False) sin restarts. La regla de los jobs
    (analisis, fulltraj, rst2pdb) y de status y el report: status ordenaba el respaldo con otra regla y enseñaba otra
    referencia que la de los jobs (sys_heat.rst frente a sys_md1.rst)"""
    ref = elegir_referencia(restarts, prioridades)
    if ref:
        return ref, False
    if not restarts:
        return None, False
    return sorted(restarts, key=orden_trozos)[0], True


# -------------------------------------------------------------------------------- nombres de antes y ficheros de estado
# Ficheros y carpetas que makep escribía con nombre en castellano. Se escriben con el nombre nuevo y se siguen
# leyendo los antiguos (resultados y simulaciones de antes): ruta_compat() / glob_preferente()
NOMBRES_ANTIGUOS = {
    "summary.json": "resumen.json",
    "measures.txt": "medidas.txt",
    "measures_results": "medidas_results",
    "plots_measures": "plots_medidas",
    "measures.dat": "medidas.dat",
    "pairs.dat": "pares.dat",
    "count.dat": "numero.dat",
    "system.conf": "sistema.conf",
    "system_proposal.conf": "sistema_propuesta.conf",
    "review.txt": "revision.txt",
    "review.json": "revision.json",
    "system.json": "sistema.json",
    "numbering.txt": "numeracion.txt",
    "system_clean.pdb": "sistema_limpio.pdb",
    "parameters": "parametros",
    "prod_blocks.txt": "prod_bloques.txt",
}

# Prefijos de nombres con una parte variable (rmsd_chain_A.dat, failed_<fecha>/, system_build_123.out)
PREFIJOS_ANTIGUOS = {"rmsd_chain_": "rmsd_cadena_", "failed_": "fallo_", "system_review": "sistema_revisar",
                     "system_build": "sistema_montar"}


def variantes_nombre(ruta):
    """La ruta con el nombre nuevo y con cada combinación de nombres antiguos (el nuevo primero)"""
    variantes = [""]
    for parte in ruta.replace(os.sep, "/").split("/"):
        opciones = [parte]
        if parte in NOMBRES_ANTIGUOS:
            opciones.append(NOMBRES_ANTIGUOS[parte])
        for nuevo, viejo in PREFIJOS_ANTIGUOS.items():
            if parte.startswith(nuevo):
                opciones.append(viejo + parte[len(nuevo):])
        variantes = [f"{v}/{o}" if v else o for v in variantes for o in opciones]
    if ruta.startswith("/"):
        variantes = ["/" + v.lstrip("/") for v in variantes]
    return [v.replace("/", os.sep) for v in variantes]


def ruta_compat(ruta):
    """La ruta que existe: la del nombre nuevo o, si no está, la de un nombre antiguo. Si no hay ninguna, la nueva"""
    for v in variantes_nombre(ruta):
        if os.path.exists(v):
            return v
    return ruta


def glob_preferente(patron):
    """glob del patrón con el nombre nuevo; solo si no hay nada, con los antiguos. Tras relanzar un job con el nombre
    nuevo (measures_results/) la carpeta de antes (medidas_results/) sigue ahí pero ya no cuenta"""
    import glob as _glob
    for v in variantes_nombre(patron):
        rutas = sorted(_glob.glob(v))
        if rutas:
            return rutas
    return []


# La forma de cada fichero de estado, y la de MAKEP_PARAMS (params_de). Quien lo escribe pone "formato" (el
# de aquí) y su lector lo lleva a la forma de ahora con migrar: sin "formato" es el 0, lo escrito antes del 03/12/2026.
# Si una clave cambia de forma, su fichero sube de formato y la migración va en MIGRACIONES; los que lo leen no llevan
# la rama de antes
FORMATOS = {"system.json": 1, "review.json": 1, "replicas.json": 1, "MAKEP_PARAMS": 1}


def _flips_en_dict(datos):
    """review.json 0 -> 1: el [state X: flips] de cada alternativa del fork, de la lista de los que van con yes (un
    review de antes del 15/11/2026) a {clave: yes / no}"""
    for alt in datos.get("alternativas") or []:
        if isinstance(alt, dict) and isinstance(alt.get("flips"), list):
            alt["flips"] = {k: "yes" for k in alt["flips"]}


# (fichero, formato) -> lo que lo lleva al formato siguiente (cambia el dict). Sin entrada: no cambió de forma
MIGRACIONES = {("review.json", 0): _flips_en_dict}


def migrar(nombre, datos):
    """datos (lo leído de nombre: system.json, review.json, replicas.json o MAKEP_PARAMS) en la forma de FORMATOS, con
    su "formato": las migraciones de MIGRACIONES desde el suyo, en orden. Lo que no es un dict con algo (None, {} de un
    fichero que no está), tal cual; el de un makep más nuevo (formato mayor), también"""
    if not isinstance(datos, dict) or not datos:
        return datos
    n = datos.get("formato", 0)
    n = n if isinstance(n, int) else 0
    while n < FORMATOS[nombre]:
        paso = MIGRACIONES.get((nombre, n))
        if paso:
            paso(datos)
        n += 1
        datos["formato"] = n
    return datos


def leer_sistema(destino):
    """El system.json del build de destino (01_build o la carpeta de un estado), o el sistema.json de antes
    (ruta_compat), como dict en la forma de ahora (migrar). None si no está, no se lee o no es un dict, o sin destino
    (None: carpeta_build sin build). El único lector de system.json: antes se abría a mano en una veintena de sitios y
    solo unos lo buscaban con el nombre de antes"""
    if destino is None:
        return None
    return migrar("system.json", leer_json(ruta_compat(os.path.join(destino, "system.json")), tipo=dict))


def leer_review(carpeta="."):
    """El review.json de la carpeta del review (01_build), o el revision.json de antes (ruta_compat), como dict en la
    forma de ahora (migrar). None si no está, no se lee o no es un dict. El único lector de review.json, como
    leer_sistema de system.json: antes se abría a mano en trece sitios y solo unos lo buscaban con el nombre de antes.
    Qué review es del build y de system.conf lo dicen sistema_utils.review_del_build y review_es_de_conf"""
    return migrar("review.json", leer_json(ruta_compat(os.path.join(carpeta, "review.json")), tipo=dict))


def carpetas_distintas(carpetas):
    """(las carpetas sin repetir, [(repetida, la que ya estaba)]), en su orden. Dos rutas a la misma carpeta (un enlace,
    la absoluta y la relativa, ../r1/prod desde dentro) son la misma réplica: se comparan por el fichero (dispositivo e
    inodo, que ve también un montaje) o, si no se puede leer, por la ruta real. Antes contaban dos veces: landscape
    con una carpeta y un enlace a ella daba un solape de 1,00 (convergencia falsa), y compare una media de 5,33 Å con
    réplicas de 4 y 8 Å"""
    vistas, unicas, repetidas = {}, [], []
    for c in carpetas:
        try:
            st = os.stat(c)
            clave = (st.st_dev, st.st_ino)
        except OSError:
            clave = os.path.realpath(c)
        if clave in vistas:
            repetidas.append((c, vistas[clave]))
        else:
            vistas[clave] = c
            unicas.append(c)
    return unicas, repetidas


def texto_repetidas(repetidas):
    """La nota de las carpetas que se quitan por repetidas ('' si no hay)"""
    if not repetidas:
        return ""
    return ", ".join(f"{a} is the same folder as {b}" for a, b in repetidas) + ". Each folder counts once"


# -------------------------------------------------------------- el proyecto: build, review, numeración del PDB, cadenas
def umbral_sin_extremos(valores, residuos, cortes, porcentaje):
    """Los valores (el RMSF de cada residuo) con los que se calcula el umbral de los picos: sin el `porcentaje` % de
    cada extremo de cada cadena (cortes: el primer residuo de cada una salvo la primera, cortes_cadena). Una cadena
    demasiado corta para quitarle nada entra entera. -> (valores, cuántos se dejan fuera)"""
    limites = [0] + [residuos.index(c) for c in cortes if c in residuos] + [len(valores)]
    dentro = []
    for a, b in zip(limites, limites[1:]):
        n = int((b - a) * porcentaje / 100.0)
        dentro += valores[a + n:b - n] if n and 2 * n < b - a else valores[a:b]
    return dentro, len(valores) - len(dentro)


def cortes_cadena(archivo_top, residuos):
    """
    Dónde empieza cada cadena de proteína: [números de residuo] (1-based, del top) del primer residuo de cada
    cadena salvo la primera. Entre dos residuos seguidos de la lista hay corte si el C del primero no está enlazado
    al N del segundo (%FLAG BONDS_WITHOUT_HYDROGEN). Vale para homo- y heterooligómeros: el top no guarda la
    cadena, pero el enlace peptídico sí.
    """
    atomos = atomos_por_residuo(archivo_top)
    punteros = [int(p) for p in _seccion_top(archivo_top, "RESIDUE_POINTER", 8)]
    enlaces = [int(v) for v in _seccion_top(archivo_top, "BONDS_WITHOUT_HYDROGEN", 8)]
    pares = {(min(a, b), max(a, b)) for a, b in zip(enlaces[0::3], enlaces[1::3])}  # índices * 3

    def indice(res, nombre):
        nombres = atomos[res - 1]
        return (punteros[res - 1] - 1 + nombres.index(nombre)) * 3 if nombre in nombres else None

    orden = sorted(r for r in residuos if 1 <= r <= len(atomos))
    cortes = []
    for r, s in zip(orden, orden[1:]):
        c, n = indice(r, "C"), indice(s, "N")
        if c is None or n is None or (min(c, n), max(c, n)) not in pares:
            cortes.append(s)
    return cortes


def leer_numeracion(ruta):
    """numbering.txt de makep system build -> {residuo del top: (clave del PDB, nombre)}. La clave es 'A:12', o
    'A:2<ACE' / 'A:180>NME' para los caps que puso el build"""
    numeracion = {}
    with open(ruta) as f:
        for linea in f:
            p = linea.split()
            if len(p) >= 3 and not linea.startswith("#") and p[0].isdigit():
                numeracion[int(p[0])] = (p[1], p[2])
    return numeracion


def buscar_arriba(carpeta, nombre, niveles=4):
    """La carpeta `nombre` (00_source...) en esta carpeta o hasta `niveles` por encima, o None. La buscaban igual
    chembl y dibujo2d"""
    actual = os.path.abspath(carpeta)
    for _ in range(niveles + 1):
        candidata = os.path.join(actual, nombre)
        if os.path.isdir(candidata):
            return candidata
        padre = os.path.dirname(actual)
        if padre == actual:
            break
        actual = padre
    return None


def carpeta_build(carpeta="."):
    """La carpeta del build de este proyecto, o None: 01_build/ en esta carpeta o hasta 4 por encima y, con estados,
    01_build/<estado>/ del estado que esté en la ruta (N1H/r1/prod -> 01_build/N1H). La de numbering.txt"""
    actual = os.path.abspath(carpeta)
    debajo = []  # las carpetas de la ruta por debajo de 'actual'
    for _ in range(5):
        build = os.path.join(actual, "01_build")
        if os.path.isdir(build):
            for sub in debajo + [""]:
                if os.path.isfile(ruta_compat(os.path.join(build, sub, "numbering.txt"))):
                    return os.path.join(build, sub) if sub else build
            return None
        debajo.insert(0, os.path.basename(actual))
        actual = os.path.dirname(actual)
    return None


def review_build(carpeta="."):
    """La ruta del review.json del build del proyecto (el de carpeta_build o, con estados, el de 01_build/), o None.
    La estructura de partida está en su carpeta"""
    build = carpeta_build(carpeta)
    for d in ((build, os.path.dirname(build)) if build else ()):
        ruta = ruta_compat(os.path.join(d, "review.json"))
        if os.path.isfile(ruta):
            return ruta
    return None


def numeracion_proyecto(carpeta="."):
    """El numbering.txt del build de este proyecto ({} si no hay): el de carpeta_build"""
    build = carpeta_build(carpeta)
    if not build:
        return {}
    try:
        return leer_numeracion(ruta_compat(os.path.join(build, "numbering.txt")))
    except OSError:
        return {}


def replica_de_ruta(carpeta, raiz):
    """La réplica (r1, r2...) en la que está carpeta dentro del proyecto de raiz (r2/prod -> r2), o None"""
    rel = os.path.relpath(os.path.abspath(carpeta), os.path.abspath(raiz))
    primero = rel.split(os.sep)[0]
    return primero if re.fullmatch(r"r\d+", primero) else None


def estructura_build(carpeta=".", natom=None):
    """La estructura de partida del build del proyecto (<name>.rst7 de carpeta_build: el cristal o el modelo con sus H,
    antes de minimizar), con natom átomos si se da, o None. La referencia de la pose de un ligando ("el cristal").
    En un proyecto derivado (makep system derive: "derivado" de system.json) cada réplica parte de su frame del padre
    (<name>_start_rN.rst): desde rN/... es la suya, nunca la de r1 (que es el <name>.rst7 del build), y None si no
    está. Desde fuera de las réplicas, la de r1"""
    build = carpeta_build(carpeta)
    if not build:
        return None
    candidatas = []
    sistema = leer_sistema(build) or {}
    derivadas = ((sistema.get("derivado") or {}).get("replicas") or {}) if isinstance(sistema.get("derivado"), dict) \
        else {}
    rep = replica_de_ruta(carpeta, os.path.dirname(build)) if derivadas else None
    if rep:
        partida = (derivadas.get(rep) or {}).get("partida")
        ruta = os.path.join(build, partida) if partida else None
        return ruta if ruta and os.path.isfile(ruta) and (natom is None or restart_num_atoms(ruta) == natom) else None
    if sistema.get("rst7"):
        candidatas.append(os.path.join(build, sistema["rst7"]))
    candidatas += sorted(os.path.join(build, f) for f in os.listdir(build) if f.endswith(".rst7"))
    for ruta in candidatas:
        if os.path.isfile(ruta) and (natom is None or restart_num_atoms(ruta) == natom):
            return ruta
    return None


PLDDT_BAJO = 70  # por debajo, la cadena principal del modelo no es fiable (fuente.PLDDT_BAJO, el review)


def confianza_modelo(carpeta="."):
    """El pLDDT de cada residuo del modelo predicho del que parte el proyecto ({"A:12": 87.5}, el del CA, con la clave
    del PDB de numbering.txt), o {} si no parte de uno: lo dice el review.json del build (fuente.modelo, "predicted
    model (AlphaFold, pLDDT 75)") y el PDB es el suyo, en la carpeta del review. Para los análisis de un modelo: lo que
    se deshace en la dinámica, ¿era lo que la predicción ya daba como poco fiable?"""
    ruta = review_build(carpeta)
    if not ruta:
        return {}
    try:
        review = leer_review(os.path.dirname(ruta)) or {}
        if "pLDDT" not in str((review.get("fuente") or {}).get("modelo") or ""):
            return {}
        pdb = os.path.join(os.path.dirname(ruta), os.path.basename(str(review.get("pdb") or "")))
        valores = {}
        with open(pdb, errors="replace") as f:
            for linea in f:
                if linea.startswith("ATOM") and linea[12:16].strip() == "CA":
                    clave = f"{linea[21].strip()}:{int(linea[22:26])}{linea[26].strip()}"
                    valores.setdefault(clave, float(linea[60:66]))
    except (OSError, ValueError, AttributeError):
        return {}
    if valores and max(valores.values()) <= 1.0:  # ESMFold y algunos ColabFold: de 0 a 1
        valores = {k: 100.0 * v for k, v in valores.items()}
    return valores


# Un sufijo de una etiqueta de residuo: 'ARG 45 (other chain)'
_RE_SUFIJO = re.compile(r"^(.*?)(\s+\([^()]*\))?$")


def clave_pdb(residuo, nombre, numeracion):
    """'A:37': la cadena y el número del PDB de un residuo del top (numbering.txt del build, numeracion_proyecto), si
    el nombre coincide y no es un cap que puso el build ('A:2<ACE'). None si no se sabe"""
    x = (numeracion or {}).get(int(residuo))
    if x and x[1] == nombre and "<" not in x[0] and ">" not in x[0]:
        return x[0]
    return None


def sin_caps(residuos, valores, nombres):
    """(residuos, valores) sin los caps que puso el build (CAPS: ACE, NME, NHE, en un hueco o en un extremo): su
    valor (el RMSF) es el de un grupo terminal suelto. nombres: {residuo: nombre}. En 7BW1 el pico mayor del RMSF era el
    NME de antes del hueco A:39-43"""
    quedan = [k for k, r in enumerate(residuos) if nombres.get(int(r)) not in CAPS]
    return [residuos[k] for k in quedan], [valores[k] for k in quedan]


def letra_tramo(residuos, nombres, numeracion, n):
    """La letra de cadena de un tramo de residuos del top: la del PDB (numbering.txt) del primero que la tiene (el
    primero puede ser un cap, que no está en el PDB); sin ninguno, la n-ésima por orden (A, B...). La regla de los
    tramos de las gráficas por residuo (letras_tramos) y del RMSD de cada cadena (AnalisisAP.letras_cadenas, que
    miraba solo el primero: a un dímero B, C con un ACE delante le daba A y C)"""
    claves = (clave_pdb(r, nombres.get(r), numeracion) for r in residuos) if numeracion else ()
    return next((c.split(":")[0] for c in claves if c), None) or chr(65 + n % 26)


def letras_tramos(limites, nombres, numeracion):
    """Los tramos de una gráfica por residuo entre cortes de cadena (limites: [primero, corte, ..., último + 1]) ->
    ([[letra, desde, hasta]] de los tramos seguidos de una misma cadena, [residuo donde hay un hueco dentro de una
    cadena]). La letra, la de letra_tramo (el primero puede ser un cap: antes salía "Chain B" en una proteína de una
    cadena con un hueco); sin ninguna, A, B... por orden"""
    letras = [letra_tramo(range(a, b), nombres, numeracion, n) for n, (a, b) in enumerate(zip(limites, limites[1:]))]
    grupos, huecos = [], []
    for n, (a, b) in enumerate(zip(limites, limites[1:])):
        if grupos and grupos[-1][0] == letras[n]:
            huecos.append(a)
            grupos[-1][2] = b
        else:
            grupos.append([letras[n], a, b])
    return grupos, huecos


def etiqueta_pdb(nombre, residuo, numeracion):
    """'GLU A:37': el residuo del top con su cadena y número del PDB (clave_pdb). Si no se sabe, 'GLU36' (el número
    del top), como antes. Con el del top, los puentes de H de BI-2852 en 6GJ8 salían en GLU36/ASP53 (son Glu37/Asp54)
    y el mismo informe mezclaba ASP53 y A:54"""
    clave = clave_pdb(residuo, nombre, numeracion)
    return f"{nombre} {clave}" if clave else f"{nombre}{residuo}"


def a_pdb(etiqueta, numeracion):
    """Una etiqueta con el número del top ('GLU36', 'GLU 36', 'GLU(36)', 'ARG  45 (other chain)', '9LI201') ->
    'GLU A:37' con el del PDB (etiqueta_pdb), si el nombre coincide con el de numbering.txt. Las demás (ya con
    cadena, un ligando por su ficha), tal cual: vale también para resultados hechos antes (makep report y compare
    las convierten al enseñarlas)"""
    if not numeracion:
        return etiqueta
    cuerpo, sufijo = _RE_SUFIJO.match(str(etiqueta).strip()).groups()
    p = re.fullmatch(r"([A-Z0-9']{1,4})[\s_:(]+(-?\d+)\)?", cuerpo)
    candidatos = [(p.group(1), int(p.group(2)))] if p else [
        (cuerpo[:k], int(cuerpo[k:])) for k in range(1, min(4, len(cuerpo) - 1) + 1)
        if re.fullmatch(r"-?\d+", cuerpo[k:])]
    for nombre, numero in candidatos:  # 'CY1201': CY1 201 (o CY 1201)
        clave = clave_pdb(numero, nombre, numeracion)
        if clave:
            return f"{nombre} {clave}{sufijo or ''}"
    return etiqueta


def cadenas_proteina(archivo_top, proteina, nombres, carpeta=".", numeracion=None):
    """
    Las cadenas de proteína del top: [{"cadena": "A", "residuos": [números del top], "pdb": {residuo: clave} o
    None}] y de dónde salen ("numbering" o "bonds").
    - Con el numbering.txt del build del proyecto (makep system build), si sus nombres son los del top: la cadena
      del PDB de cada residuo (un hueco con caps sigue siendo la misma cadena) y su número en el PDB.
    - Si no, por los enlaces peptídicos (cortes_cadena): cada tramo seguido es una "cadena" (A, B... en orden), así
      que un hueco parte la cadena en dos.
    nombres: {residuo del top: nombre}. numeracion: la de otro sitio, con el formato de leer_numeracion, en vez del
    numbering.txt del proyecto
    """
    if numeracion is None:
        numeracion = numeracion_proyecto(carpeta)
    if numeracion and proteina:
        iguales = sum(1 for r in proteina if r in numeracion and numeracion[r][1] == nombres.get(r))
        if iguales == len(proteina):
            cadenas = {}
            for r in proteina:
                letra = numeracion[r][0].split(":", 1)[0]
                cadenas.setdefault(letra, []).append(r)
            return [{"cadena": c, "residuos": rs, "pdb": {r: numeracion[r][0] for r in rs}}
                    for c, rs in cadenas.items()], "numbering"
    try:
        cortes = set(cortes_cadena(archivo_top, proteina))
    except (OSError, ValueError, IndexError):
        cortes = set()
    tramos = []
    for r in sorted(proteina):
        if not tramos or r in cortes:
            tramos.append([])
        tramos[-1].append(r)
    return [{"cadena": _letra_cadena(i), "residuos": rs, "pdb": None} for i, rs in enumerate(tramos)], "bonds"


def _letra_cadena(i):
    """0 -> A, 25 -> Z, 26 -> AA..."""
    letras = ""
    i += 1
    while i:
        i, resto = divmod(i - 1, 26)
        letras = chr(65 + resto) + letras
    return letras


def replica_y_condicion(carpeta):
    """('r2', 'WT') de .../WT/r2/prod: la réplica y la carpeta que la tiene (el estado o el proyecto), para las curvas.
    Fuera de una réplica, ('', la carpeta)"""
    real = os.path.realpath(carpeta)
    if os.path.basename(real) in ("prod", "eq") and re.fullmatch(r"r\d+", os.path.basename(os.path.dirname(real))):
        real = os.path.dirname(real)
    if re.fullmatch(r"r\d+", os.path.basename(real)):
        return os.path.basename(real), os.path.basename(os.path.dirname(real))
    return "", os.path.basename(real)


# ------------------------------------------------------------------------------------------- metadatos de cada análisis
# Cada job deja un makep_meta.json (rmsd: rmsd_meta.json) con la trayectoria que usó y el tramo de
# frames: makep status/report dicen sobre qué parte de la dinámica está hecho y si la *mdfull.nc ha
# cambiado después (p.ej. al alargar la producción y reconcatenar). fulltraj deja <x>_mdfull.json
# con los trozos que concatenó.
META = "makep_meta.json"


def fecha_completa(trayectoria):
    """La fecha con la que fulltraj apuntó la *mdfull.nc en su .json (<x>_mdfull.json, "fecha"): cada vez que la
    rehace es otra, aunque tenga los mismos frames. None si no la hizo fulltraj"""
    try:
        with open(os.path.splitext(str(trayectoria))[0] + ".json") as f:
            datos = json.load(f)
    except (OSError, ValueError):
        return None
    return datos.get("fecha") if isinstance(datos, dict) and datos.get("job") == "fulltraj" else None


def _ultimo_frame(fin, n):
    """El último frame de un tramo hasta fin (None o 'last': el último) en una trayectoria de n (None: no se sabe)"""
    return n if fin in (None, "last") else (min(int(fin), n) if n else int(fin))


def _tramo_ns(inicio, fin, ns_por_frame):
    """El tramo en ns: frame i = el instante i * ns_por_frame (el 1 acaba el primer intervalo de escritura)"""
    return [round((int(inicio) - 1) * ns_por_frame, 6), round(fin * ns_por_frame, 6)]


# El tramo de la dinámica que usa este job (apuntar_tramo: AnalisisAP.tramo_completa y tramo_trozos, y los jobs que lo
# resuelven ellos), para la línea de sus figuras (estilo.guardar). Vacío: nadie lo ha apuntado
_TRAMO_USADO = {}


def apuntar_tramo(inicio, fin, ns_por_frame=None, n=None):
    """Apunta para las figuras de este job los frames que usa, con lo mismo que da a guardar_meta (fin None: hasta el
    último de los n de la trayectoria)"""
    _TRAMO_USADO.clear()
    _TRAMO_USADO.update(inicio=int(inicio), fin=_ultimo_frame(fin, n), ns_por_frame=ns_por_frame)


def tramo_usado():
    """'880–1100 ns' (o 'frames 8801–11000' sin el tiempo por frame) del tramo que apuntó este job, escrito como el
    report escribe el de los metadatos (vigencia.tramo). '' si no se sabe"""
    fin = _TRAMO_USADO.get("fin")
    if not fin:
        return ""
    if _TRAMO_USADO["ns_por_frame"]:
        a, b = _tramo_ns(_TRAMO_USADO["inicio"], fin, _TRAMO_USADO["ns_por_frame"])
        return f"{a:g}–{b:g} ns"
    return f"frames {_TRAMO_USADO['inicio']}–{fin}"


# El código de salida de un job que acabó sabiendo que solo algunas de sus cosas fallaron (un ligando, un PDB): escribió
# los resultados y los metadatos de las demás, y valen. envia_<job>.sh (jobs.lineas_resultados) los copia como los de un
# job acabado y acaba con 1, para que SLURM lo dé por fallido. Con cualquier otro código distinto de 0 lo que dejó no va
# encima de lo bueno. Ni el 1 (una excepción de Python) ni el 2 (argparse, o un guion que no está)
RC_PARCIAL = 3


def salida_job(hechos, fallos, carpeta=None):
    """El código con el que acaba un job que hizo `hechos` de sus cosas y falló en `fallos`: 0, RC_PARCIAL si alguna
    salió y 1 si no salió ninguna (no hay nada que copiar encima de lo de antes). carpeta: la del scratch donde
    guardar_meta ha tenido que dejar sus metadatos. Si no están, o no están enteros, también es 1: lo nuevo iría a la
    carpeta con los de antes, o con unos cortados"""
    if not fallos:
        return 0
    if carpeta and leer_meta(carpeta) is None:
        return 1
    return RC_PARCIAL if hechos else 1


def apartar_fallidos(carpeta, nombres):
    """Lleva lo que dejaron las cosas que fallaron (nombres: rutas dentro de carpeta, la de resultados del scratch) a
    <carpeta>.failed, con su misma ruta: con RC_PARCIAL el guion lo deja en <carpeta>.failed_<id>, y no encima de los
    resultados buenos que esa cosa tenga de antes"""
    for nombre in nombres:
        origen, destino = os.path.join(carpeta, nombre), os.path.join(carpeta + ".failed", nombre)
        if os.path.exists(origen):
            os.makedirs(os.path.dirname(destino), exist_ok=True)
            os.replace(origen, destino)


# Lo que sobra de un análisis de antes en la carpeta del proyecto: el job lo apunta en este fichero de su scratch, y lo
# borra el final de su guion (jobs.lineas_resultados), con los resultados nuevos ya en su sitio. Si lo borrara el job,
# una copia que falla después (la cuota) dejaba los de antes incompletos
POR_BORRAR = ".makep_stale"


def borrar_al_final(rutas, scratch, carpeta, aviso=""):
    """Apunta en scratch/POR_BORRAR (cada una con un nulo detrás) las rutas que el guion borrará de carpeta, la del
    proyecto, y en POR_BORRAR.log el aviso, que el guion dice entonces. Una de fuera de carpeta no se apunta"""
    relativas = [os.path.relpath(r, carpeta) for r in rutas]
    dentro = [r for r in relativas if r.split(os.sep)[0] not in (os.curdir, os.pardir)]
    if not dentro:
        return
    with open(os.path.join(scratch, POR_BORRAR), "ab") as f:
        f.write(b"".join(os.fsencode(r) + b"\0" for r in dentro))
    if aviso:
        with open(os.path.join(scratch, POR_BORRAR + ".log"), "a", encoding="utf-8") as f:
            f.write(aviso + "\n")


_RE_COPIA_JOB = re.compile(r"\.makep_new_\d+|.+\.failed_\d+")


def es_copia_job(nombre):
    """¿Es el nombre de una carpeta de la copia de un job que no son sus resultados? <nombre>.failed_<id> (lo que dejó
    uno que falló) o .makep_new_<id> (una copia sin acabar). Solo la nombra status: ni compare ni export la miran"""
    return bool(_RE_COPIA_JOB.fullmatch(nombre))


_HUELLAS = {}


def huella_makep(raiz=None):
    """Las 12 primeras cifras del sha256 del código de makep que corre (core_37, prog_jobs y prog_bash: los .py, .sh y
    .bash, y el Makefile), la misma en todas partes: review.json y system.json ("versiones"), makep_meta.json de cada
    análisis, methods.txt y el export. En el cluster no hay git y los ficheros se copian a mano: con ella se sabe qué
    copia corrió (tests/coherencia.py comprueba que la copia esté completa). Antes había dos que no se podían comparar:
    la de exportar (todo) y la de sistema_job (sus módulos, sin verificar.py)"""
    raiz = raiz or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    if raiz in _HUELLAS:
        return _HUELLAS[raiz]
    h = hashlib.sha256()
    rutas = [os.path.join(raiz, "Makefile")]
    for sub in ("core_37", "prog_jobs", "prog_bash"):
        for raiz_d, dirs, fich in sorted(os.walk(os.path.join(raiz, sub))):
            dirs[:] = sorted(d for d in dirs if d != "__pycache__")
            rutas += [os.path.join(raiz_d, f) for f in sorted(fich) if f.endswith((".py", ".sh", ".bash"))]
    for ruta in rutas:
        if os.path.isfile(ruta):
            h.update(os.path.relpath(ruta, raiz).replace(os.sep, "/").encode())
            with open(ruta, "rb") as g:
                h.update(g.read())
    _HUELLAS[raiz] = h.hexdigest()[:12]
    return _HUELLAS[raiz]


# Cómo es el RMSD de cada ligando del job rmsd (la opción "ligando" de rmsd_meta.json): de sus átomos pesados y con
# los átomos equivalentes por simetría emparejados (symmrmsd, como la ficha del ligando: el giro de un fenilo o de un
# carboxilato no es un movimiento). Uno con otro valor (o sin él) lo da status por desactualizado
RMSD_LIGANDO = "heavy atoms, symmetry"

# La versión del método de los análisis que cambiaron lo que calculan (makep_meta.json "metodo", que apunta
# guardar_meta; sin él, la 1): status da por desactualizado uno hecho con una anterior, dice qué cambió, y makep
# pipeline --outdated lo rehace. Lo que cambió en cada versión y a qué análisis de antes le toca está en
# core_37/vigencia.py (CAMBIOS: los jobs no importan ese módulo). unit.py mira que la de aquí sea la del último cambio
# de allí: al subir una versión, las dos
METODOS = {"pockets": 7, "hydration": 8, "rmsd": 5, "cluster": 2, "ligand": 7, "membrane": 3, "sasa": 2, "metals": 3,
           "interactions": 6, "protonation": 1, "landscape": 2, "mmgbsa": 2, "bridges": 3}


def atomo_que_mas_se_mueve(frames, nombres):
    """(nombre, Å) del átomo que más se aparta del primer frame (la partida) en los demás: la raíz de su desplazamiento
    cuadrático medio. frames: [[(x, y, z) de cada átomo]], con los átomos en el orden de nombres. None con menos de dos
    frames o sin átomos"""
    if len(frames) < 2 or not nombres:
        return None
    ref, resto = frames[0], frames[1:]
    medias = [math.sqrt(sum(sum((a - b) ** 2 for a, b in zip(f[i], ref[i])) for f in resto) / len(resto))
              for i in range(len(nombres))]
    i = max(range(len(nombres)), key=lambda k: medias[k])
    return nombres[i], round(medias[i], 2)


_VERSION_AMBER = {}


def version_amber():
    """{"cpptraj": "V7.6.2", "amberhome": ...} del Amber con que corre este proceso (el del nodo, `module load amber`),
    para los metadatos de cada análisis: otro Amber puede dar otros números (el DSSP de cpptraj, el LCPO). {} sin
    cpptraj en el PATH. Una vez por proceso"""
    if not _VERSION_AMBER:
        import shutil
        exe = shutil.which("cpptraj")
        if exe:
            try:
                salida = subprocess.run([exe, "--version"], stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                        universal_newlines=True, timeout=30).stdout
            except (OSError, subprocess.SubprocessError):
                salida = ""
            m = re.search(r"Version\s+(V?\d[\w.]*)", salida)
            _VERSION_AMBER.update(cpptraj=m.group(1) if m else None, amberhome=os.environ.get("AMBERHOME"))
        else:
            _VERSION_AMBER["cpptraj"] = None
    return {k: v for k, v in _VERSION_AMBER.items() if v}


def frames_repartidos(inicio, fin, n):
    """n frames de inicio a fin (los dos incluidos) repartidos por igual, sin repetir: todos si no hay más de n, el
    primero con n = 1. Un salto entero (como hacía MM-GBSA) da menos: 200 en 201 frames, uno de cada 2, eran 101"""
    ventana = fin - inicio + 1
    if ventana <= n:
        return list(range(inicio, fin + 1))
    if n <= 1:
        return [inicio]
    return [inicio + int(j * (ventana - 1) / (n - 1) + 0.5) for j in range(n)]


def guardar_meta(ruta, job, trayectoria, inicio=1, fin=None, stride=1, ns_por_frame=None, opciones=None,
                 frames_trayectoria=None, completa=None, frames=None, calculado_con=None):
    """Escribe el JSON de metadatos (ruta = fichero o carpeta, donde se crea makep_meta.json). Si no puede, un
    ErrorEscritura: unos resultados sin ellos quedarían en la carpeta con los de antes.
    fin=None/'last' = el último frame. frames_trayectoria: si la trayectoria no es NetCDF (p.ej. .xtc).
    completa: la fecha de la *mdfull.nc de la que sale (fecha_completa; por defecto, la de la trayectoria): status
    sabe así si fulltraj la rehizo después con los mismos frames (otro --super-ref: antes no se veía).
    frames: los analizados si no van a un salto fijo (frames_repartidos), con stride 1.
    calculado_con: con qué se calculó en un job que tiene más de un motor ("numpy", "cupy", "cpptraj"; trabajo.motor)"""
    if os.path.isdir(ruta):
        ruta = os.path.join(ruta, META)
    n = frames_trayectoria
    if n is None and str(trayectoria).endswith(".nc"):
        n = netcdf_num_frames(trayectoria)
    fin = _ultimo_frame(fin, n)
    datos = {"job": job, "fecha": datetime.datetime.now().isoformat(timespec="seconds"),
             "job_id": os.environ.get("SLURM_JOB_ID"), "trayectoria": os.path.basename(str(trayectoria)),
             "frames_trayectoria": n, "inicio": int(inicio), "fin": fin, "stride": int(stride),
             "frames_analizados": (len(frames) if frames is not None
                                   else len(range(int(inicio), fin + 1, int(stride))) if fin else None),
             "ns_por_frame": ns_por_frame, "opciones": opciones or {}, "params": params_envio(),
             "fecha_completa": completa or fecha_completa(trayectoria), "makep": huella_makep(),
             "metodo": METODOS.get(job, 1), "amber": version_amber()}
    if calculado_con:
        datos["calculado_con"] = calculado_con
    sueltos = sorted({e for lista in _IONES_SUELTOS.values() for e in lista})
    if sueltos:
        # solo si los hay: los iones de un átomo con un nombre que no está en IONES_TOP que este job no ha tomado por
        # ligandos (iones_sueltos). Un análisis de antes en un sistema así no la tiene, y status lo da por
        # desactualizado (vigencia.iones_sin_apuntar)
        datos["iones_sueltos"] = sueltos
    de_cadena = sorted({e for lista in _DE_CADENA.values() for e in lista})
    if de_cadena:
        # solo si los hay: los residuos que este job ha dado por proteína por sus enlaces (residuos_de_cadena). Un
        # análisis de antes en un sistema así no la tiene, y status lo da por desactualizado
        datos["residuos_cadena"] = de_cadena
    if _TROZOS_LEIDOS:
        datos["huellas_trozos"] = dict(_TROZOS_LEIDOS)
    if frames is not None:
        datos["frames"] = list(frames)
    if ns_por_frame and fin:
        datos["tramo_ns"] = _tramo_ns(inicio, fin, ns_por_frame)
        if n:
            datos["total_ns"] = round(n * ns_por_frame, 6)
    guardar_json(ruta, datos, indent=1)
    return datos


# MAKEP_PARAMS: los parámetros de un envío. Los escribe jobs.JobManager.envia_job en el guion de SLURM, el job los
# guarda en sus metadatos ("params", guardar_meta; fulltraj, en el .json de la completa) y makep pipeline --outdated
# se los vuelve a dar a envia_job: es un contrato que dura lo que duran los análisis hechos. Un dict JSON con su
# "formato" (FORMATOS) y los grupos que se dieron:
#   N_CPUS, MEM_GB, TIME: el envío (--cpus, --mem, --time)
#   TRAMO (--range), el de los frames del job ({start, stop, stride}: "frames_key" de JOBS_CONFIG), el de la máscara de
#     strip ({remove_membrane, strip_mask}: "strip_key") y SUPER_REF ({ref, top, mask, ref_mask})
#   el grupo de las opciones propias del job ("params" de JOBS_CONFIG: POCKETS, LIGAND, FULLTRAJ...): {dest: valor},
#     con los dest de prog_jobs/opciones_jobs.py; y UMBRALES_CLI, los umbrales de las interacciones que se dieron en
#     la línea de órdenes (vigencia.params_relanzar los conserva)
#   de los jobs de antes de "params": CLUSTERING_METHOD, CLUSTERING_TARGET, SASA_PORCENTAJE, SASA_STRIDE, MMGBSA
#     ({porcentaje, frames, igb, saltcon, ligando, decomp}) y MEDIDAS ({fichero, medida, stride, fel})
# Las claves no se cambian por cuenta propia (las de los análisis hechos las relee --outdated): renombrar un dest o un
# grupo sube el formato de MAKEP_PARAMS, con su migración en MIGRACIONES, y params_de da los de antes con el nombre
# nuevo


def params_envio():
    """Parámetros con los que se envió el job (MAKEP_PARAMS, lo escribe jobs.py en el script de SLURM, con su
    "formato"): makep pipeline --outdated los reutiliza para relanzarlo igual. None si no se envió con makep"""
    try:
        datos = json.loads(os.environ.get("MAKEP_PARAMS", ""))
        return datos if isinstance(datos, dict) else None
    except ValueError:
        return None


def params_de(meta):
    """Los parámetros del envío de un análisis (meta: sus metadatos, o el .json de la completa) en la forma de ahora
    (migrar) y sin su "formato": lo que se le da a envia_job para rehacerlo. None si no se envió con makep (sin
    "params"); {} si se envió con los valores por defecto. El único lector de "params" de unos metadatos"""
    params = (meta or {}).get("params")
    if not isinstance(params, dict):
        return None
    params = migrar("MAKEP_PARAMS", json.loads(json.dumps(params)))
    params.pop("formato", None)
    return params


def columnas_dat(ruta, *columnas, estricto=False):
    """Las columnas pedidas de un .dat de cpptraj (o de un .xvg), en listas de float de la misma longitud: una fila
    en la que no se lee alguna de ellas (cortada, '******' de cpptraj, texto) se salta entera, y los comentarios (# y
    @) también. ([], ...) sin el fichero. Antes cada lector del portal añadía x antes de leer y, y una fila mala
    desemparejaba la curva. Con estricto (los jobs, que leen lo que acaba
    de escribir cpptraj), esa fila es un ValueError que dice el fichero y la línea, y un fichero que no está, el
    OSError: el job acaba con error, como antes con su lector a mano, y no con una curva a la que le faltan frames"""
    salida = tuple([] for _ in columnas)
    try:
        with open(ruta) as f:
            for n, linea in enumerate(f, start=1):
                p = linea.split()
                if not p or p[0].startswith(("#", "@")):
                    continue
                try:
                    fila = [float(p[c]) for c in columnas]
                except (ValueError, IndexError):
                    if estricto:
                        raise ValueError(f"{ruta}, line {n}: no number in column "
                                         f"{', '.join(str(c + 1) for c in columnas)}: {linea.strip()[:80]}")
                    continue
                for lista, v in zip(salida, fila):
                    lista.append(v)
    except OSError:
        if estricto:
            raise
    return salida


def resumen_job(carpeta, resultados, clave):
    """El summary.json de <carpeta>/<resultados>/ si trae algo en clave (los "cargar" de los informes), o None"""
    datos = leer_json(os.path.join(carpeta, resultados, "summary.json"), tipo=dict)
    return datos if datos and datos.get(clave) else None


def leer_meta(ruta):
    """dict del JSON de metadatos (o de makep_meta.json dentro de la carpeta), None si no hay"""
    if os.path.isdir(ruta):
        ruta = os.path.join(ruta, META)
    return leer_json(ruta, tipo=dict)


# --------------------------------------------------------------- error de la media por bloques y resúmenes de una serie
# t de Student al 97,5 % (compare y informe_mmgbsa) (dos colas, 95 %) por grados de libertad; entre medias, lineal en 1/gl
_T975 = [(1, 12.706), (2, 4.303), (3, 3.182), (4, 2.776), (5, 2.571), (6, 2.447), (7, 2.365), (8, 2.306), (9, 2.262),
         (10, 2.228), (12, 2.179), (15, 2.131), (20, 2.086), (25, 2.060), (30, 2.042), (40, 2.021), (60, 2.000),
         (120, 1.980)]


def t_975(gl):
    """El cuantil 0,975 de la t de Student con gl grados de libertad (no enteros: los de Welch)"""
    if gl <= 1:
        return _T975[0][1]
    for (g0, t0), (g1, t1) in zip(_T975, _T975[1:]):
        if gl <= g1:
            f = (1 / g0 - 1 / gl) / (1 / g0 - 1 / g1)
            return t0 + f * (t1 - t0)
    g0, t0 = _T975[-1]
    return t0 + (1 - g0 / gl) * (1.960 - t0)


def intervalo_welch(a, b):
    """Semiancho del intervalo del 95 % de la diferencia de dos medias (media, varianza, n) con la t de Welch, o None
    con menos de 2 réplicas en alguno. Antes 1,96·SE, que con 2-4 réplicas es mucho más estrecho que el 95 % (con 2 y
    2, t = 4,3)"""
    if a[1] is None or b[1] is None:
        return None
    sa, sb = a[1] / a[2], b[1] / b[2]
    if sa + sb <= 0:
        return 0.0
    gl = (sa + sb) ** 2 / ((sa ** 2 / (a[2] - 1) if sa else 0) + (sb ** 2 / (b[2] - 1) if sb else 0))
    return t_975(gl) * math.sqrt(sa + sb)


PARTES_SERIE = 4  # la ocupación de una interacción por cuartos de la dinámica (ventanas_rle)


def ventanas_rle(tramos, n, partes=PARTES_SERIE):
    """La ocupación (%) de cada parte de una serie 0/1 de n frames dada por sus tramos [[inicio, largo]] (la rle de
    huella): la forma que una media y su meseta esconden. La parte k va del frame k*n//partes al (k+1)*n//partes.
    "meseta" es un sí o no del error por bloques: 7BW1 dio tres formas con el mismo False (una deriva que baja, un
    salto a otro estado, una que se estabiliza tarde), y cada una pide otra decisión. [] con menos frames que partes"""
    if partes < 1 or n < partes:
        return []
    bordes = [k * n // partes for k in range(partes + 1)]
    suma = [0] * partes
    for a, largo in tramos or []:
        b = min(n, a + largo)
        for k in range(partes):
            lo, hi = max(a, bordes[k]), min(b, bordes[k + 1])
            if hi > lo:
                suma[k] += hi - lo
    return [round(100.0 * x / (bordes[k + 1] - bordes[k]), 1) for k, x in enumerate(suma)]


def deriva_ventanas(ventanas):
    """La última parte menos la primera, en puntos de ocupación (None sin partes)"""
    return round(ventanas[-1] - ventanas[0], 1) if ventanas else None


def error_media_bloques(valores, min_bloques=8):
    """
    Error de la media de una serie temporal con frames correlacionados (Flyvbjerg y Petersen, J. Chem. Phys.
    1989): se agrupan los frames en bloques cada vez más grandes (de 2 en 2) y se calcula el error de la media
    de las medias de bloque. Mientras los bloques sean más cortos que el tiempo de correlación, el error crece;
    cuando ya son independientes, se estabiliza (meseta): ese es el error de verdad. La meseta, con el criterio de
    Lee et al. (Phys. Rev. E 2011, 83, 066706: el de pyblock).
    -> {"sem", "sd", "n", "n_ef" (frames independientes equivalentes), "bloque" (frames por bloque),
        "meseta" (False = no se estabiliza: dinámica corta para esa correlación, el error es una cota baja;
                  None = no se puede comprobar: pocos frames, o una serie constante (error 0: no hay fluctuación con
                  la que estimarlo, y "sin meseta" era decir de un ligando que no se suelta que su 1,00 +/- 0,00 es
                  una cota baja))}
    None si hay menos de 2 valores.
    """
    x = [float(v) for v in valores]
    n = len(x)
    if n < 2:
        return None
    media = sum(x) / n
    sd = math.sqrt(sum((v - media) ** 2 for v in x) / n)
    niveles = []  # (frames por bloque, nº de bloques, sem, error del sem)
    tam = 1
    while len(x) >= min(min_bloques, n):
        m = len(x)
        mu = sum(x) / m
        var = sum((v - mu) ** 2 for v in x) / m
        sem = math.sqrt(var / (m - 1)) if m > 1 else 0.0
        niveles.append((tam, m, sem, sem / math.sqrt(2 * (m - 1)) if m > 1 else 0.0))
        if m < 2 * min_bloques:
            break
        x = [(x[2 * i] + x[2 * i + 1]) / 2 for i in range(m // 2)]
        tam *= 2
    # Meseta: el primer bloque B (frames) con B³ > 2·n·(sem_B / sem_1)⁴ (Lee et al., Phys. Rev. E 2011, 83, 066706; el
    # criterio de pyblock): (sem_B / sem_1)² ~ 2τ, así que el bloque es largo frente al tiempo de correlación τ. Antes,
    # el primer nivel que no quedaba por debajo de los siguientes: con 8-15 bloques en el último, casi siempre había
    # "meseta", y en series AR(1) de 1000 frames con τ = 50 el error salía la mitad del de verdad
    s0 = niveles[0][2]
    elegido = next((nv for nv in niveles if s0 > 0 and nv[0] ** 3 > 2 * n * (nv[2] / s0) ** 4), None)
    if elegido:
        meseta = True
    else:  # sin meseta: el mayor de los niveles, una cota baja (None: pocos frames para saberlo)
        elegido, meseta = max(niveles, key=lambda nv: nv[2]), (False if len(niveles) > 1 and s0 > 0 else None)
    sem = max(elegido[2], s0)  # nunca por debajo del error ingenuo (frames independientes)
    return {"sem": sem, "sd": sd, "n": n, "n_ef": min(n, (sd / sem) ** 2) if sem > 0 else n,
            "bloque": elegido[0], "meseta": meseta}


# Lo que se dice cuando un job de ligandos no tiene ninguno (portal y jobs): un complejo proteína-proteína (un
# nanocuerpo con su diana, estudio de usuarios del 03/11/2026) no tiene ligando, y lo que sí hay para su interfaz
PISTA_SIN_LIGANDOS = ("With a protein-protein complex (a nanobody or an antibody with its target) there is no ligand: "
                      "the H bonds and salt bridges between its chains are in makep submit-bridges, and the distances "
                      "you choose in makep submit-measures")


def resumen_contactos(presencia, etiquetas=None):
    """Los contactos nativos de un ligando. presencia = {residuo: [contactos en cada frame]} (las columnas de resseries
    de nativecontacts: una por residuo que toca el ligando en la referencia). -> {"nativos", "frames", "q" (la fracción
    de los nativos presentes en cada frame, con su error por bloques: resumen_serie), "ocupacion": {etiqueta:
    resumen_serie de 0/1}}, o None sin columnas. La ficha de ligando (ligand.contactos_nativos) da esas columnas"""
    series = {r: v for r, v in presencia.items() if v}
    if not series:
        return None
    n = min(len(v) for v in series.values())
    q = [sum(1 for v in series.values() if v[k] > 0) / len(series) for k in range(n)]
    etiquetas = etiquetas or {}
    return {"nativos": len(series), "frames": n, "q": resumen_serie(q),
            "ocupacion": {str(etiquetas.get(r, r)): resumen_serie([1.0 if x > 0 else 0.0 for x in v[:n]])
                          for r, v in sorted(series.items(), key=lambda kv: str(kv[0]))}}


def texto_q(q):
    """'0.85 +/- 0.03 (block error)' de la fracción de contactos nativos de resumen_contactos, para el log de ligand:
    con un solo frame no hay error que dar (antes '+/- 0.00 (block error)'), y sin meseta, que es una cota baja"""
    if q.get("error") is None:
        return f"{q['media']:.2f} (one frame: no error)"
    return (f"{q['media']:.2f} +/- {q['error']:.2f} (block error"
            + (", a lower bound: no plateau" if q.get("meseta") is False else "") + ")")


def bolsillos_de_ligandos(bolsillos):
    """El bolsillo de cada ligando de un análisis de pockets (los lípidos no): de los bolsillos que lo nombran en su
    ocupación (>= MIN_CONTACTO de pockets.py), el que tiene más puntos a <= CONTACTO de él (la fracción por sus puntos;
    con empate, el mayor). -> {id del bolsillo: ['9LI A:201', ...]}. Lo usan el job (los sigue frame a frame aunque no
    estén entre los mayores) y status (un análisis de antes que no lo seguía)"""
    mejor = {}
    for b in bolsillos:
        for o in b.get("ocupacion") or []:
            if o.get("grupo") == "lipids":
                continue
            clave = (o["grupo"], o.get("pdb"))
            valor = (o["contacto"] * b["puntos"], -b["id"])
            if clave not in mejor or valor > mejor[clave][0]:
                mejor[clave] = (valor, b["id"])
    res = {}
    for (grupo, pdb), (_, n) in mejor.items():
        res.setdefault(n, []).append(grupo + (f" {pdb}" if pdb else ""))
    return res


def resumen_serie(valores):
    """Serie temporal -> {"media", "sd", "error" (de la media, por bloques), "meseta"} (sin los NaN), o None si no
    queda ningún valor"""
    v = [float(x) for x in valores if x is not None and not math.isnan(float(x))]
    if not v:
        return None
    err = error_media_bloques(v)
    media = sum(v) / len(v)
    sd = math.sqrt(sum((x - media) ** 2 for x in v) / len(v))
    return {"media": round(media, 3), "sd": round(sd, 3),
            "error": round(err["sem"], 3) if err else None, "meseta": err["meseta"] if err else None}


def deriva(bloques):
    """Lo que se separan las medias de los trozos (la mayor menos la menor), o None"""
    return round(max(bloques) - min(bloques), 4) + 0.0 if bloques else None


# ---------------------------------------------------------------------------------- la parte equilibrada (Chodera 2016)
def ineficiencia_estadistica(a):
    """g de una serie: cuántos valores seguidos hacen falta para uno independiente (pymbar statisticalInefficiency, la
    de Chodera 2016): 1 + 2·Σ (1 - t/N)·C(t), hasta el primer C(t) <= 0 después de t = 3, con la autocorrelación por
    FFT (la misma suma que el bucle de pymbar, en N log N). 1 si la serie es constante. Con numpy (en los jobs)"""
    import numpy as np
    a = np.asarray(a, dtype=float)
    n = a.size
    if n < 3:
        return 1.0
    d = a - a.mean()
    var = float(np.dot(d, d)) / n
    if var <= 0:
        return 1.0
    f = np.fft.rfft(d, 2 * n)
    suma = np.fft.irfft(f * np.conj(f), 2 * n)[:n]  # Σ_i d_i·d_(i+t)
    t = np.arange(1, n - 1)
    c = suma[1:n - 1] / ((n - t) * var)
    corte = np.nonzero((c <= 0) & (t > 3))[0]
    k = int(corte[0]) if corte.size else c.size
    return max(1.0, 1.0 + 2.0 * float(np.sum(c[:k] * (1.0 - t[:k] / n))))


def detectar_equilibracion(serie, candidatos=200):
    """Dónde empieza la parte equilibrada de una serie temporal (Chodera J. D., J. Chem. Theory Comput. 2016, 12,
    1799; pymbar detectEquilibration): el t0 con más valores independientes desde él, N_eff = (T - t0 + 1) / g(t0).
    Lo de antes de t0 es la relajación desde la partida; desde t0, la serie no deriva más de lo que fluctúa.
    -> {"t0": índice desde 0, "g", "neff", "n": T}, o None con menos de 10 valores o alguno que no es un número. Se
    prueba un t0 de cada T // candidatos"""
    import numpy as np
    a = np.asarray(list(serie), dtype=float)
    n = a.size
    if n < 10 or not np.all(np.isfinite(a)):
        return None
    mejor = None
    for t0 in range(0, n - 1, max(1, n // candidatos)):
        g = ineficiencia_estadistica(a[t0:])
        neff = (n - t0 + 1) / g
        if mejor is None or neff > mejor[2]:
            mejor = (t0, g, neff)
    return {"t0": mejor[0], "g": round(mejor[1], 2), "neff": round(mejor[2], 1), "n": n}


def equilibracion_series(series, ns_por_frame=None):
    """La parte equilibrada de la producción por cada serie (detectar_equilibracion) y la propuesta de tramo para los
    análisis: desde la última de ellas. series: {nombre: (frames de la dinámica, valores)} (el RMSD de la proteína,
    la energía potencial, la densidad). -> {"metodo", "series": {nombre: {"t0", "frame", "ns", "g", "neff", "n",
    "frames": [primero, último]}}, "frame", "ns", "de"} o None si ninguna serie da nada. Solo una propuesta: no cambia
    el tramo de ningún análisis"""
    res = {}
    for nombre, (frames, valores) in series.items():
        d = detectar_equilibracion(valores) if frames else None
        if d:
            frame = frames[d["t0"]]
            res[nombre] = dict(d, frame=frame, ns=round(frame * ns_por_frame, 4) if ns_por_frame else None,
                               frames=[frames[0], frames[-1]])
    if not res:
        return None
    de = max(res, key=lambda k: res[k]["frame"])
    return {"metodo": "Chodera 2016 (pymbar detectEquilibration)", "series": res, "frame": res[de]["frame"],
            "ns": res[de]["ns"], "de": de}


# Las series con las que se estima la parte equilibrada (equilibracion_series del job rmsd), como las lee el usuario
NOMBRE_SERIE_EQ = {"rmsd": "the protein RMSD", "eptot": "the potential energy", "densidad": "the density"}


def propuesta_equilibracion(eq):
    """Desde dónde se propone el tramo de los análisis ({"frame", "ns"}) con la parte equilibrada
    (equilibracion_series), o None: sin ella, o si la serie que más tarde se equilibra lo hace pasada la mitad de la
    dinámica. En la ronda 12, el RMSD de la proteína de 4DST pasa por varios estados de decenas de ns, y el método da
    el último tramo plano (170 de 200 ns en r2, 38 muestras independientes): analizar solo eso dejaría fuera el 85 %.
    Una regla para status, el report, el gráfico del rmsd y compare"""
    d = (eq or {}).get("series", {}).get((eq or {}).get("de"))
    if not d or d["t0"] > d["n"] / 2:
        return None
    return {"frame": eq["frame"], "ns": eq.get("ns")}


def ns_propuesto(ns):
    """El inicio que se propone para el tramo de los análisis, en ns al 0,1 de arriba: lo que status escribe en
    makep.conf (al más cercano podría empezar en un frame aún sin equilibrar)"""
    return math.ceil(ns * 10 - 1e-6) / 10


# -------------------------------------------------------------------------------------- tramo de la dinámica a analizar
AYUDA_TRAMO = ('Part of the run (its frames, also for the jobs that read the chunks): "50%%" (the last 50 %%), '
               '"500-1100ns", "500ns-" (from 500 ns to the end), "20000-40000" (frames, from 1), "all"')

_RE_TRAMO = re.compile(r"^(\d+(?:\.\d+)?)?(ns)?-(\d+(?:\.\d+)?)?(ns)?$")


def validar_tramo(texto):
    """Comprueba la sintaxis del tramo (sin mirar la trayectoria) y lo devuelve normalizado; ValueError si no vale"""
    t = str(texto).strip().lower().replace(" ", "")
    if t in ("all", "todo", "-"):  # "todo": como se escribía antes
        return "all"
    if t.endswith("%"):
        try:
            p = float(t[:-1])
        except ValueError:
            p = -1
        if not 0 < p <= 100:
            raise ValueError(f"percentage between 0 and 100: {texto}")
        return f"{p:g}%"
    m = _RE_TRAMO.match(t)
    if not m or (m.group(1) is None and m.group(3) is None):
        raise ValueError(f'invalid range: "{texto}" ({AYUDA_TRAMO.replace("%%", "%")})')
    if bool(m.group(2)) and m.group(3) and not m.group(4) or bool(m.group(4)) and m.group(1) and not m.group(2):
        t = t.replace("ns", "")  # "500-1100ns" / "500ns-1100": ns en los dos extremos
        t = re.sub(r"(\d)(-|$)", r"\1ns\2", t)
    a, b = m.group(1), m.group(3)
    if a and b and float(a) > float(b):
        raise ValueError(f"the start is after the end: {texto}")
    return t


def resolver_tramo(texto, n_frames, ns_por_frame=None):
    """(inicio, fin) en frames (desde 1, ambos incluidos) del tramo sobre una trayectoria de n_frames.
    Frame i = el instante i * ns_por_frame (como tramo_ns de los metadatos). ValueError si no vale"""
    t = validar_tramo(texto)
    if t == "all":
        return 1, n_frames
    if t.endswith("%"):
        # al menos un frame (con muy pocos, el 20 % de 4 frames daba 5-4)
        return max(1, n_frames - max(1, int(n_frames * float(t[:-1]) / 100)) + 1), n_frames
    a, b = t.split("-")
    en_ns = a.endswith("ns") or b.endswith("ns")
    a, b = a.replace("ns", ""), b.replace("ns", "")
    if en_ns:
        if not ns_por_frame:
            raise ValueError("range in ns but the time per frame (dt*ntwx) is unknown: use frames or %")
        # redondeado como el fin: 0.3/0.1 = 2.9999..., y 0.3ns- empezaba en el frame que 0-0.3ns acaba
        inicio = int(round(float(a) / ns_por_frame, 6)) + 1 if a else 1
        fin = int(round(float(b) / ns_por_frame, 6)) if b else n_frames
    else:
        inicio = int(float(a)) if a else 1
        fin = int(float(b)) if b else n_frames
    inicio, fin = max(1, inicio), min(n_frames, fin)
    if inicio > fin:
        raise ValueError(f"the range {texto} is outside the trajectory ({n_frames} frames)")
    return inicio, fin


def stride_max_frames(inicio, fin, stride, max_frames, subir=False):
    """El stride de un tramo con --max-frames, con las dos reglas de los jobs. Sin subir (los que leen los trozos,
    bridges): un --stride dado manda, y sin él el menor que deja max_frames frames o menos. Con subir (pockets,
    cluster: la matriz de pares): el stride dado (o 1) sube a ese menor si con él pasarían de max_frames. Sin
    max_frames (o 0), el dado o 1. Las dos estaban escritas a mano cuatro veces"""
    n = max(0, fin - inicio + 1)
    if not subir:
        return stride or (max(1, -(-n // max_frames)) if max_frames else 1)
    stride = stride or 1
    if max_frames and -(-n // stride) > max_frames:
        return -(-n // max_frames)
    return stride


# ------------------------------------------------------------------------------------ frames sueltos (rst2pdb --frames)
AYUDA_FRAMES = ("Frames of the run to write as PDB, separated by commas: a frame number (as in --range), a time in ns "
                "(the closest frame: 150ns) or first/last. E.g. 150ns,30000,last")


def parsear_frames(texto):
    """[("frame", n) | ("ns", t) | ("first",) | ("last",)] de --frames ('150ns,30000,last'), o ValueError. Solo la
    sintaxis: el portal la mira antes de enviar, y el job (resolver_frames) con los frames de la dinámica"""
    piezas = [x.strip().lower() for x in str(texto or "").split(",") if x.strip()]
    if not piezas:
        raise ValueError("no frames given (e.g. --frames 150ns,30000,last)")
    res = []
    for x in piezas:
        if x in ("first", "last"):
            res.append((x,))
            continue
        try:
            if x.endswith("ns"):
                t = float(x[:-2])
                if not 0 <= t < float("inf"):  # ni negativo, ni nan ni inf (float() los acepta)
                    raise ValueError
                res.append(("ns", t))
            else:
                n = int(x)
                if n < 1:
                    raise ValueError
                res.append(("frame", n))
        except ValueError:
            raise ValueError(f"'{x}' is not a frame: a frame number from 1, a time like 150ns, first or last")
    return res


def resolver_frames(texto, n_frames, ns_por_frame=None, reloj=None):
    """Los frames (numeración de toda la dinámica, desde 1, sin repetir, en el orden pedido) de --frames sobre una
    dinámica de n_frames. Un tiempo, el frame más cercano: por el tiempo de cada frame de los trozos (reloj_trozos) o,
    sin él, frame i = el instante i * ns_por_frame (como resolver_tramo). ValueError si alguno queda fuera o se pide un
    tiempo sin saber el de cada frame"""
    res = []
    for pieza in parsear_frames(texto):
        if pieza[0] == "first":
            f = 1
        elif pieza[0] == "last":
            f = n_frames
        elif pieza[0] == "frame":
            f = pieza[1]
        elif reloj:
            fin = tiempo_frame(reloj, n_frames)
            if pieza[1] > fin + reloj[-1][2] / 2:
                raise ValueError(f"{pieza[1]:g} ns is beyond the run ({texto_ns(fin)} ns, {n_frames} frames)")
            f = frame_de_tiempo(reloj, pieza[1])
        else:
            if not ns_por_frame:
                raise ValueError(f"{pieza[1]:g} ns but the time per frame (dt*ntwx) is unknown: use frame numbers")
            f = max(1, int(round(pieza[1] / ns_por_frame)))
            if f > n_frames:
                raise ValueError(f"{pieza[1]:g} ns is beyond the run ({n_frames * ns_por_frame:g} ns, {n_frames} "
                                 "frames)")
        if not 1 <= f <= n_frames:
            raise ValueError(f"frame {f} is outside the run ({n_frames} frames)")
        if f not in res:
            res.append(f)
    return res


def frames_leibles(trozos):
    """Los frames que se pueden leer de cada trozo de una dinámica (fulltraj y los jobs que leen los trozos): los
    enteros, no los que dice la cabecera. Un trozo cortado (la cuota llena, una copia a medias) dice más de los que
    tiene, y cpptraj lee los que faltan como ceros sin avisar: entraban en la completa como frames basura (hasta 134 Å
    con una caja de 62) y el job acababa bien. None si el trozo no es NetCDF. -> (frames, avisos). ValueError si está
    cortado uno que no es el último (los frames de detrás saldrían corridos); del último, los enteros, con un aviso"""
    frames, avisos = [], []
    for k, t in enumerate(trozos):
        escritos = netcdf_frames_escritos(t)
        if not escritos:
            frames.append(netcdf_num_frames(t))
            continue
        n, caben = escritos
        if caben < n:
            if k < len(trozos) - 1:
                raise ValueError(f"{os.path.basename(t)} is cut: its header says {n} frames and the file holds "
                                 f"{caben}. The frames of the chunks after it would be other ones")
            avisos.append(f"{os.path.basename(t)}: its header says {n} frames and the file holds {caben}. Only those "
                          "count (a run that goes on, or that stopped while writing)")
            n = caben
        frames.append(n)
    return frames, avisos


def frames_de_trozos(trozos):
    """Los frames de cada trozo de una dinámica para leer frames sueltos (rst2pdb --frames, en el job y en el portal):
    (frames de cada trozo, avisos), los de frames_leibles. ValueError si uno no es NetCDF (no se sabe dónde está cada
    frame) o si está cortado uno que no es el último (su cabecera dice más frames de los que tiene, y los de los
    trozos de detrás saldrían corridos). Del último, solo los frames enteros (una producción que sigue, o que murió
    escribiendo), con un aviso"""
    for t in trozos:
        if netcdf_frames_escritos(t) is None and netcdf_num_frames(t) is None:
            raise ValueError(f"{os.path.basename(t)} is not a NetCDF trajectory: --frames needs NetCDF chunks (to "
                             "know where each frame is)")
    return frames_leibles(trozos)


def nombre_pdb_frames(base, pedidos, ns_por_frame=None, multimodel=False, reloj=None):
    """El nombre (sin .pdb) del PDB de unos frames de la dinámica: uno suelto, <base>_f<N>_<t>ns (t, el de su trozo
    con reloj_trozos; sin él, N·ns_por_frame). Varios en uno (--multimodel), con todos los frames en el orden de los
    MODEL (hasta 6) o el primero, el último y una huella de la lista: dos listas distintas no se pisan"""
    if not multimodel:
        f = pedidos[0]
        t = tiempo_frame(reloj, f) if reloj else (f * ns_por_frame if ns_por_frame else None)
        return f"{base}_f{f}" + (f"_{texto_ns(t)}ns" if t is not None else "")
    if len(pedidos) <= 6:
        return f"{base}_frames_" + "-".join(f"f{f}" for f in pedidos)
    huella = hashlib.sha1(",".join(str(f) for f in pedidos).encode()).hexdigest()[:6]
    return f"{base}_{len(pedidos)}frames_f{pedidos[0]}-f{pedidos[-1]}_{huella}"


def pdb_hibrido36(ruta):
    """Qué números del PDB escribió cpptraj en hybrid-36, que ya no son los del top: {"atoms"} por encima de 99 999
    átomos (A0000 = 100 000), {"residues"} por encima de 9 999 residuos (A000 = 10 000), los dos, o set()"""
    cuales = set()
    with open(ruta) as f:
        for linea in f:
            if linea.startswith(("ATOM  ", "HETATM")):
                for nombre, campo in (("atoms", linea[6:11]), ("residues", linea[22:26])):
                    if not campo.strip().lstrip("-").isdigit():
                        cuales.add(nombre)
                if len(cuales) == 2:
                    break
    return cuales


def nota_hibrido36(cuales):
    """La nota de rst2pdb para un PDB con números en hybrid-36 (pdb_hibrido36), '' sin ellos. Con más de 9 999
    residuos y menos de 100 000 átomos (el agua de un sistema mediano: 4DST, 12 963 residuos y 53 864 átomos, ronda 12)
    solo cambian los números de residuo: los de átomo (@N, los de una región QM) siguen siendo los del top"""
    if "atoms" in cuales:
        return ("Note: it has more than 99999 atoms. From atom 100000 cpptraj numbers them in hybrid-36 (A0000 = "
                "100000), not as the topology and its masks (@N)"
                + (", and its residues above 9999 too (A000 = 10000)" if "residues" in cuales else "")
                + ". To keep the numbers, keep fewer atoms (--strip-mask) or count them in the topology")
    if "residues" in cuales:
        return ("Note: it has more than 9999 residues. From residue 10000 cpptraj numbers them in hybrid-36 (A000 = "
                "10000), not as the topology (:N). The atom numbers (@N) are those of the topology")
    return ""


def residuo_pdb_cpptraj(linea):
    """El nombre del residuo de una línea ATOM/HETATM de un PDB de cpptraj: uno de 4 letras (PIMA, POPC, CHL1, TIP3,
    los de CHARMM-GUI) lo escribe desde la columna 17, la del altLoc, y las columnas 18-21 darían 'IMA' (cpptraj no
    escribe altLoc)"""
    return (linea[16:21] if linea[16] != " " else linea[17:21]).strip()


def centrar_bicapa_pdb(ruta, lipidos, sueltos=()):
    """La vista de una membrana en un PDB de cpptraj (rst2pdb --membrane-view): la bicapa plana a media altura de la
    caja, sin girar nada (la proteína ya está en el centro del plano: autoimage anclado a ella). En cada MODEL, todo se
    mueve en z hasta que la media de los átomos de los lípidos (lipidos: sus nombres de residuo) quede en c/2 (la caja
    del CRYST1 de antes), y el agua (AGUAS) y los iones (sueltos: sus nombres) que quedan por encima o por debajo de la
    caja vuelven por el otro lado. Lo demás (la proteína, los ligandos, los lípidos) se mueve entero, sin cortarlo. ->
    cuántos MODEL se movieron (0 sin lípidos o sin una caja rectangular: el PDB se queda como estaba)"""
    with open(ruta) as f:
        lineas = f.readlines()
    caja, bloques, cajas, actual = None, [], [], []
    for i, linea in enumerate(lineas):
        if linea.startswith("CRYST1"):
            try:
                caja = [float(linea[a:b]) for a, b in ((6, 15), (15, 24), (24, 33), (33, 40), (40, 47), (47, 54))]
            except ValueError:
                caja = None
        elif linea.startswith(("ATOM  ", "HETATM")):
            if not actual:
                cajas.append(caja)
            actual.append(i)
        elif linea.startswith("ENDMDL") and actual:
            bloques.append(actual)
            actual = []
    if actual:
        bloques.append(actual)
    lipidos, envolver = set(lipidos), set(AGUAS) | set(sueltos)
    movidos = 0
    for idx, caja in zip(bloques, cajas):
        if not caja or caja[2] <= 0 or any(abs(x - 90.0) > 0.01 for x in caja[3:]):
            continue
        zs = [float(lineas[i][46:54]) for i in idx if residuo_pdb_cpptraj(lineas[i]) in lipidos]
        if not zs:
            continue
        c = caja[2]
        dz = c / 2.0 - sum(zs) / len(zs)
        grupos = []  # los átomos de cada residuo (nombre, cadena, número e inserción: columnas 17-27)
        for i in idx:
            if grupos and grupos[-1][0] == lineas[i][16:27]:
                grupos[-1][1].append(i)
            else:
                grupos.append((lineas[i][16:27], [i]))
        for clave, ii in grupos:
            vuelta = 0.0
            if residuo_pdb_cpptraj(lineas[ii[0]]) in envolver:
                zc = sum(float(lineas[i][46:54]) for i in ii) / len(ii) + dz
                vuelta = -c * math.floor(zc / c)
            for i in ii:
                linea = lineas[i]
                lineas[i] = linea[:46] + f"{float(linea[46:54]) + dz + vuelta:8.3f}" + linea[54:]
        movidos += 1
    if movidos:
        with open(ruta, "w") as f:
            f.writelines(lineas)
    return movidos


def strip_por_detras(etiquetas, strip_mask):
    """¿Quita la máscara de strip (nombres de residuo o números, separados por comas y sin ':') solo residuos que van
    detrás de todos los que quedan (el agua y los iones, al final del top)? Entonces cada átomo del PDB recortado tiene
    el número que en el top, el de las máscaras de Amber (@1234): lo que se mira en PyMOL (id) para una región QM.
    None si la máscara no es de nombres y números sueltos (no se sabe)"""
    partes = [p.strip() for p in str(strip_mask or "").split(",") if p.strip()]
    if any(not re.fullmatch(r"[A-Za-z0-9+\-']+", p) or "-" in p.strip("+-") for p in partes):
        return None
    numeros = {int(p) for p in partes if p.isdigit()}
    nombres = {p for p in partes if not p.isdigit()}
    quitados = [i for i, r in enumerate(etiquetas, 1) if i in numeros or r.strip() in nombres]
    quedan = [i for i in range(1, len(etiquetas) + 1) if i not in set(quitados)]
    return not quitados or not quedan or min(quitados) > max(quedan)


# --------------------------------------------------------------------------------------------- medidas: nombres y texto
NOMBRE_TIPO = {"distancia": "distance", "angulo": "angle", "diedro": "dihedral"}  # lo que se enseña


def texto_medida(medida):
    """'nombre máscaras [op umbral]': una medida (de leer_medidas) como la apunta measures en sus metadatos. status la
    compara con la de measures.txt de ahora (otro umbral u otros átomos: el análisis está desactualizado)"""
    umbral = medida.get("umbral")
    return (f"{medida['nombre']} {' '.join(medida['mascaras'])}"
            + (f" {umbral[0]} {float(umbral[1]):g}" if umbral else ""))


# ------------------------------------------------------ geometría: distancias con la caja, imagen mínima, superposición
_CDIST = []


def kabsch(movil, fija):
    """El giro de mínimos cuadrados (Kabsch, sin reflexión) que lleva los puntos movil (n, 3) sobre los de fija ->
    (centro de movil, giro, centro de fija): un punto x va a (x - centro de movil) @ giro + centro de fija. No cambia
    el tipo (float32 sigue en float32) y cada sitio aplica el giro y mide el RMSD a su manera: dan lo mismo que antes
    bit a bit. Era la misma cuenta en agua_md, caminos, huella y comprobar_eq. numpy,
    importado aquí: utils lo importa el portal"""
    import numpy as np
    cm, cf = movil.mean(axis=0), fija.mean(axis=0)
    U, _, Vt = np.linalg.svd((movil - cm).T @ (fija - cf))
    D = np.diag([1.0, 1.0, np.sign(np.linalg.det(U @ Vt)) or 1.0])
    return cm, U @ D @ Vt, cf


def distancias(a, b):
    """Las distancias entre cada punto de a (n, 3) y cada uno de b (m, 3): (n, m). Con scipy, su cdist, sin la matriz
    de las tres componentes de cada diferencia (en float64 las mismas que np.linalg.norm); sin scipy, con
    numpy"""
    import numpy as np
    if not _CDIST:
        try:
            from scipy.spatial.distance import cdist
        except ImportError:
            cdist = None
        _CDIST.append(cdist)
    if _CDIST[0] is None:
        return np.linalg.norm(np.asarray(a)[:, None, :] - np.asarray(b)[None, :, :], axis=2)
    return _CDIST[0](a, b)


def vectores_celda(caja):
    """Los tres vectores de la celda (filas) de una caja [a, b, c, alfa, beta, gamma] (grados), como los pone Amber:
    a en x, b en el plano xy. Sin numpy: la usan derive (derivacion.celda) y min_check"""
    a, b, c = caja[:3]
    al, be, ga = (math.radians(x) for x in caja[3:6])
    cx = c * math.cos(be)
    cy = c * (math.cos(al) - math.cos(be) * math.cos(ga)) / math.sin(ga)
    return [[a, 0.0, 0.0], [b * math.cos(ga), b * math.sin(ga), 0.0],
            [cx, cy, math.sqrt(max(0.0, c * c - cx * cx - cy * cy))]]


def imagen_minima(d, celda):
    """El vector d (x, y, z) en su imagen más corta en la celda periódica (sus tres vectores, como ucellx/y/z de
    cpptraj). Sin celda (todo 0), d tal cual. Ortorrómbica, componente a componente; si no (un octaedro truncado), las
    coordenadas fraccionarias redondeadas y la más corta de esa y sus 26 vecinas (el redondeo solo no siempre da la
    más corta en una celda no ortogonal)"""
    a, b, c = celda
    if all(abs(a[k]) < 1e-9 for k in range(3)):
        return tuple(d)
    if all(abs(v[k]) < 1e-9 for i, v in enumerate(celda) for k in range(3) if k != i):
        return tuple(d[k] - celda[k][k] * round(d[k] / celda[k][k]) for k in range(3))
    # d = f0 a + f1 b + f2 c: las fraccionarias por la regla de Cramer
    det = (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
           + a[2] * (b[0] * c[1] - b[1] * c[0]))

    def con(m):
        return (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
                + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]))
    f = [round(con([d if i == k else v for i, v in enumerate(celda)]) / det) for k in range(3)]
    base = [d[k] - f[0] * a[k] - f[1] * b[k] - f[2] * c[k] for k in range(3)]
    mejor = None
    for i in (-1, 0, 1):
        for j in (-1, 0, 1):
            for k in (-1, 0, 1):
                v = tuple(base[e] + i * a[e] + j * b[e] + k * c[e] for e in range(3))
                if mejor is None or sum(x * x for x in v) < sum(x * x for x in mejor) - 1e-12:
                    mejor = v
    return mejor


def superponer(moviles, fijos):
    """(R, t, rmsd): la rotación y la traslación que llevan los puntos moviles sobre fijos (x' = R x + t) con el mínimo
    RMSD. Método de Horn (cuaterniones): el vector propio del mayor valor propio de una matriz 4x4, por Jacobi. Sin
    numpy (el portal tiene Python 3.7 a secas)"""
    n = len(moviles)
    cm = [sum(p[k] for p in moviles) / n for k in range(3)]
    cf = [sum(p[k] for p in fijos) / n for k in range(3)]
    s = [[0.0] * 3 for _ in range(3)]
    for p, q in zip(moviles, fijos):
        for i in range(3):
            for j in range(3):
                s[i][j] += (p[i] - cm[i]) * (q[j] - cf[j])
    (sxx, sxy, sxz), (syx, syy, syz), (szx, szy, szz) = s
    m = [[sxx + syy + szz, syz - szy, szx - sxz, sxy - syx],
         [syz - szy, sxx - syy - szz, sxy + syx, szx + sxz],
         [szx - sxz, sxy + syx, -sxx + syy - szz, syz + szy],
         [sxy - syx, szx + sxz, syz + szy, -sxx - syy + szz]]
    valores, vectores = _jacobi(m)
    k = max(range(4), key=lambda i: valores[i])
    q0, q1, q2, q3 = (vectores[i][k] for i in range(4))
    r = [[q0 * q0 + q1 * q1 - q2 * q2 - q3 * q3, 2 * (q1 * q2 - q0 * q3), 2 * (q1 * q3 + q0 * q2)],
         [2 * (q1 * q2 + q0 * q3), q0 * q0 - q1 * q1 + q2 * q2 - q3 * q3, 2 * (q2 * q3 - q0 * q1)],
         [2 * (q1 * q3 - q0 * q2), 2 * (q2 * q3 + q0 * q1), q0 * q0 - q1 * q1 - q2 * q2 + q3 * q3]]
    t = [cf[i] - sum(r[i][j] * cm[j] for j in range(3)) for i in range(3)]
    suma = sum(sum((sum(r[i][j] * p[j] for j in range(3)) + t[i] - q[i]) ** 2 for i in range(3))
               for p, q in zip(moviles, fijos))
    return r, t, (suma / n) ** 0.5


def _jacobi(a, iteraciones=100):
    """Valores y vectores propios (en columnas) de una matriz simétrica pequeña, por rotaciones de Jacobi"""
    n = len(a)
    a = [fila[:] for fila in a]
    v = [[float(i == j) for j in range(n)] for i in range(n)]
    for _ in range(iteraciones):
        p, q = max(((i, j) for i in range(n) for j in range(i + 1, n)), key=lambda x: abs(a[x[0]][x[1]]))
        if abs(a[p][q]) < 1e-12:
            break
        theta = (a[q][q] - a[p][p]) / (2 * a[p][q])
        t = (1 if theta >= 0 else -1) / (abs(theta) + (theta * theta + 1) ** 0.5)
        c = 1 / (t * t + 1) ** 0.5
        sn = t * c
        for k in range(n):
            akp, akq = a[k][p], a[k][q]
            a[k][p], a[k][q] = c * akp - sn * akq, sn * akp + c * akq
        for k in range(n):
            apk, aqk = a[p][k], a[q][k]
            a[p][k], a[q][k] = c * apk - sn * aqk, sn * apk + c * aqk
        for k in range(n):
            vkp, vkq = v[k][p], v[k][q]
            v[k][p], v[k][q] = c * vkp - sn * vkq, sn * vkp + c * vkq
    return [a[i][i] for i in range(n)], v


# ------------------------------------------------------------------------------------------------------- texto en ASCII
# De fuente.py: los usan sistema_utils, grafo_mol, fuente y los jobs del
# sistema, y aquí no hacen falta imports dentro de las funciones para no cerrar el ciclo entre ellos
# Los ficheros de texto que se leen en el cluster (review.txt, system.conf, methods.txt, los logs de los jobs, los
# artículos de --papers) van en ASCII: un vi con LANG sin UTF-8 los lee como latin1, y la Å (C3 85 en UTF-8) salía como
# un cuadrado y ~E. Lo que no está aquí, sin su acento (NFKD), o '?'
A_ASCII = {"Å": "A", "·": "|", "°": " deg", "Δ": "d", "×": "x", "±": "+/-", "²": "^2", "³": "^3", "−": "-", "–": "-",
           "—": "-", "µ": "u", "μ": "u", "→": "->", "←": "<-", "≥": ">=", "≤": "<=", "≈": "~", "‘": "'", "’": "'",
           "“": '"', "”": '"', "…": "...", "•": "*", "α": "alpha", "β": "beta", "γ": "gamma", "δ": "delta",
           "ε": "epsilon", "ζ": "zeta", "η": "eta", "θ": "theta", "ι": "iota", "κ": "kappa", "λ": "lambda", "ν": "nu",
           "ξ": "xi", "π": "pi", "ρ": "rho", "σ": "sigma", "τ": "tau", "φ": "phi", "χ": "chi", "ψ": "psi",
           "ω": "omega", "ß": "ss", "æ": "ae", "ø": "o", "Ø": "O", "\u00a0": " "}


def a_ascii(texto):
    """El texto en ASCII (A_ASCII, o sin acentos): 'tilt 86°, ΔG -3.7' -> 'tilt 86 deg, dG -3.7'"""
    if texto.isascii():
        return texto
    res = []
    for c in texto:
        if ord(c) < 128:
            res.append(c)
        elif c in A_ASCII:
            res.append(A_ASCII[c])
        else:
            res.append(unicodedata.normalize("NFKD", c).encode("ascii", "ignore").decode() or "?")
    return "".join(res)
