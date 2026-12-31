# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later
"""medidas_comun.py: lo de makep submit-measures que comparten el job (measures.py) y el portal (submit_job,
validar_envio, jobs, vigencia, compare e informe_medidas): measures.txt (leerlo, traducir sus residuos por cadena y
número del PDB al top y comprobarlo), los umbrales, las unidades, los pares de la FEL y las medidas con la caja.

Python 3.7 y la biblioteca estándar arriba (numpy, dentro de la función que lo usa): lo importa el portal. Estaba en
utils.py (lo de un solo job va a su <job>_comun.py, no a utils)
"""
import math
import os
import re

from utils import (_MISMO_AA, atomos_por_residuo, imagen_minima, moleculas_residuos, numeracion_proyecto, residuos_top,
                   ruta_compat)


# Una por línea (measures.txt o --measure): nombre y 2, 3 o 4 máscaras de cpptraj (distancia, ángulo, diedro); al
# final, opcional, un umbral ("< 3.5"): % del tiempo que se cumple. NAME#n = n-ésima aparición de ese residuo
# (MOL#2, como en MM-GBSA), que se traduce al número de residuo del top que se use.
FICHERO_MEDIDAS = "measures.txt"  # antes medidas.txt: se sigue leyendo (ruta_compat)

TIPOS_MEDIDA = {2: "distancia", 3: "angulo", 4: "diedro"}  # claves internas (están en los summary.json)

UNIDAD_MEDIDA = {"distancia": "Å", "angulo": "°", "diedro": "°"}

# la de la cabecera de measures.dat: los ficheros de texto que escribe makep van en ASCII (como fuente.a_ascii). Nadie
# lee esa cabecera: report y compare toman nombre y unidad de summary.json
UNIDAD_MEDIDA_ASCII = {"distancia": "A", "angulo": "deg", "diedro": "deg"}

_RE_NOMBRE_MEDIDA = re.compile(r"^[A-Za-z][A-Za-z0-9_]*$")

# "< 3.5", o "|x| > 120" sobre el valor absoluto: un diedro trans es > 120 o < -120, y "> 120" no contaba un -175
_RE_UMBRAL = re.compile(r"\s*(\|x\|\s*)?(<=?|>=?)\s*(-?\d+(?:\.\d+)?)\s*$")

ABSOLUTO = "|x| "  # delante del operador del umbral: sobre el valor absoluto

_RE_APARICION = re.compile(r"([A-Za-z0-9+'_-]+)#(\d+)")


def leer_medidas(lineas, origen="measures"):
    """[{"nombre", "mascaras", "tipo", "umbral": (op, valor) o None}] de líneas de texto; ValueError con todos
    los errores juntos (línea a línea)"""
    medidas, errores, vistos = [], [], set()
    for n, linea in enumerate(lineas, start=1):
        texto = linea.split("#", 1)[0] if linea.lstrip().startswith("#") else re.sub(r"\s#(?!\d).*$", "", linea)
        texto = texto.strip()
        if not texto:
            continue
        donde = f"{origen}:{n}" if origen != "--measure" else f'--measure "{linea.strip()}"'
        if texto.split()[0] == "fel":  # "fel d1 a1": superficie de energía libre (leer_fel), no una medida
            continue
        umbral = None
        m = _RE_UMBRAL.search(texto)
        if m:
            umbral = ((ABSOLUTO if m.group(1) else "") + m.group(2), float(m.group(3)))
            texto = texto[:m.start()]
        partes = texto.split()
        nombre, mascaras = partes[0], partes[1:]
        if not _RE_NOMBRE_MEDIDA.match(nombre):
            errores.append(f"{donde}: name '{nombre}' (letters, digits and _, starting with a letter)")
            continue
        if nombre in vistos:
            errores.append(f"{donde}: '{nombre}' is repeated")
            continue
        raras = [x for x in mascaras if not x.startswith((":", "@", "(")) and not _RE_CADENA_NUMERO.match(x)]
        if raras:
            errores.append(f"{donde}: '{raras[0]}' is neither a mask (A:54@OD1, :45@CA, :MOL#2@C7, @1234) nor a "
                           "valid threshold (< 3.5, or |x| > 120 on the absolute value)")
            continue
        if len(mascaras) not in TIPOS_MEDIDA:
            errores.append(f"{donde}: {len(mascaras)} masks. Give 2 (distance), 3 (angle) or 4 (dihedral)")
            continue
        vistos.add(nombre)
        medidas.append({"nombre": nombre, "mascaras": mascaras, "tipo": TIPOS_MEDIDA[len(mascaras)],
                        "umbral": umbral})
    if errores:
        raise ValueError("\n".join(errores))
    return medidas


def cargar_medidas(fichero=FICHERO_MEDIDAS, sueltas=()):
    """Medidas del fichero (si existe) + las de --measure; ValueError si hay errores o no hay ninguna"""
    fichero = ruta_compat(fichero) if fichero else fichero
    lineas = []
    if fichero and os.path.exists(fichero):
        with open(fichero, errors="replace") as f:
            lineas = f.read().splitlines()
    medidas = leer_medidas(lineas, os.path.basename(fichero or FICHERO_MEDIDAS))
    sueltas_ok = leer_medidas(list(sueltas or []), "--measure")
    repetidas = {m["nombre"] for m in medidas} & {m["nombre"] for m in sueltas_ok}
    if repetidas:
        raise ValueError(f"--measure repeats names of the file: {', '.join(sorted(repetidas))}")
    medidas += sueltas_ok
    if not medidas:
        raise ValueError(f"there are no measures: create {fichero or FICHERO_MEDIDAS} or use --measure "
                         f'"name :LIG@C1 :45@OG"')
    return medidas


def leer_fel(lineas, origen="measures"):
    """Líneas "fel nombre1 nombre2" (superficie de energía libre de esas dos medidas) -> [(nombre1, nombre2)]"""
    pares, errores = [], []
    for n, linea in enumerate(lineas, start=1):
        texto = linea.split("#", 1)[0].strip()
        partes = texto.split()
        if not partes or partes[0] != "fel":
            continue
        if len(partes) != 3:
            errores.append(f"{origen}:{n}: 'fel' takes two measure names (fel d1 a1)")
            continue
        pares.append((partes[1], partes[2]))
    if errores:
        raise ValueError("\n".join(errores))
    return pares


def cargar_fel(fichero, sueltas, medidas):
    """Pares de medidas para la superficie de energía libre: líneas "fel x y" del fichero + --fel x y.
    ValueError si nombran medidas que no existen"""
    fichero = ruta_compat(fichero) if fichero else fichero
    lineas = []
    if fichero and os.path.exists(fichero):
        with open(fichero, errors="replace") as f:
            lineas = f.read().splitlines()
    pares = leer_fel(lineas, os.path.basename(fichero or FICHERO_MEDIDAS))
    pares += [tuple(p.split()) if isinstance(p, str) else tuple(p) for p in (sueltas or [])]
    nombres = {m["nombre"] for m in medidas}
    malos = [f"fel {a} {b}" for a, b in pares if a not in nombres or b not in nombres or a == b]
    if malos:
        raise ValueError(f"{', '.join(malos)}: they have to be two different measures among the defined ones "
                         f"({', '.join(sorted(nombres))})")
    return list(dict.fromkeys(pares))


# Un residuo por su cadena y número del PDB en una máscara de measures.txt: 'A:54@OD1', 'A:54-56@CA', 'B:52A'
_RE_CADENA_NUMERO = re.compile(r"(?<![A-Za-z0-9:@^'])([A-Za-z0-9]{1,4}):(-?\d+[A-Za-z]?)(?:-(-?\d+[A-Za-z]?))?"
                               r"(?=@|$|[\s,&|)<>!])")


def comprobar_residuo_top(mascara, clave, n, nombre, residuos):
    """ValueError si el residuo n de la topología que se usa (residuos: sus nombres en orden) no es el que numbering.txt
    dice que es clave (nombre, con los números del build). numbering.txt numera el top COMPLETO, y la trayectoria
    completa va con uno sin agua ni iones (y lo que venga detrás se corre): antes la medida del Na+ alostérico A:2402
    del A2A (el 304 del build) caía en el 304 del top recortado, la cabeza PA de un POPC, y salía 55,3 Å donde hay
    2,2 (estudio de usuarios del 04/11/2026). Otro estado del mismo residuo (HIE por HID, _MISMO_AA) vale. Sin
    residuos, nada"""
    if not residuos:
        return
    tiene = residuos[n - 1] if 1 <= n <= len(residuos) else None
    if tiene is not None and _MISMO_AA.get(tiene, tiene) == _MISMO_AA.get(nombre, nombre):
        return
    en_top = (f"residue {n} of this topology is {tiene}" if tiene is not None
              else f"this topology has {len(residuos)} residues")
    raise ValueError(f"{mascara}: {clave} is {nombre} in the build (residue {n}), but {en_top}. The topology of the "
                     f"trajectory is not that of the build (the full trajectory strips water and ions), so {clave} is "
                     "not where numbering.txt says. If it was stripped, make the full trajectory with a strip mask "
                     "that keeps it (makep submit-fulltraj --strip-mask)")


def traducir_mascara(mascara, residuos, numeracion=None):
    """':MOL#2@C7' -> ':<nº de residuo de la 2ª MOL>@C7' (residuos = nombres del top, en orden), y 'A:54@OD1' (cadena
    y número del PDB, numbering.txt del build: numeracion de numeracion_proyecto) -> ':<su número en el top>@OD1'.
    Antes solo valía el número del top, y measures y MM-GBSA hablaban del 53 donde el PDB y el artículo dicen
    Asp54"""
    if _RE_CADENA_NUMERO.search(mascara):
        por_clave = {clave: r for r, (clave, _) in (numeracion or {}).items()}

        def del_pdb(m):
            claves = [f"{m.group(1)}:{m.group(2)}"] + ([f"{m.group(1)}:{m.group(3)}"] if m.group(3) else [])
            faltan = [k for k in claves if k not in por_clave]
            if faltan:
                raise ValueError(f"{mascara}: {', '.join(faltan)} is not in the numbering.txt of the build" + (
                    "" if numeracion else " (there is none for this folder: use the number of the topology, :45)"))
            for k in claves:
                comprobar_residuo_top(mascara, k, por_clave[k], numeracion[por_clave[k]][1], residuos)
            return ":" + "-".join(str(por_clave[k]) for k in claves)
        mascara = _RE_CADENA_NUMERO.sub(del_pdb, mascara)

    def numero(m):
        nombre, n = m.group(1), int(m.group(2))
        posiciones = [i for i, r in enumerate(residuos, start=1) if r == nombre]
        if not posiciones:
            raise ValueError(f"{mascara}: there is no residue {nombre} in the top")
        if n < 1 or n > len(posiciones):
            raise ValueError(f"{mascara}: {nombre}#{n}, but there are only {len(posiciones)} {nombre}")
        return str(posiciones[n - 1])
    return _RE_APARICION.sub(numero, mascara)


# Una máscara simple: por números de residuo del top (':45', ':1-134', ':1-117,118-233') o por nombre (':ALA').
# Los números van primero y con sus rangos: antes ':1-134' caía en la alternativa del nombre (que acepta cifras y el
# guion) y se buscaba un residuo llamado "1-134" ("there is no residue 1-134"), aunque ':1,5' sí valía porque la coma
# la dejaba fuera de la expresión y la validaba cpptraj
_RE_MASCARA_SIMPLE = re.compile(r"^:(\d+(?:-\d+)?(?:,\d+(?:-\d+)?)*|[A-Za-z0-9+'_-]+)(?:@([A-Za-z0-9',+_-]+))?$")

_RE_INDICES = re.compile(r"^\d+(?:-\d+)?(?:,\d+(?:-\d+)?)*$")


def rangos_mascara(sel):
    """[(primero, último)] de una selección de residuos por número ('45' -> [(45, 45)], '1-117,118-233' ->
    [(1, 117), (118, 233)]), o None si no es por número (un nombre de residuo)"""
    if not _RE_INDICES.match(sel):
        return None
    tramos = []
    for trozo in sel.split(","):
        a, _, b = trozo.partition("-")
        tramos.append((int(a), int(b) if b else int(a)))
    return tramos


def residuos_de_mascara(mascara, residuos):
    """Los residuos (desde 1) de una máscara simple ya traducida (':45@CA', ':30-35,40@CA', ':MOL'), o None si no se
    sabe (una máscara compleja: la valida y la evalúa cpptraj)"""
    m = _RE_MASCARA_SIMPLE.match(mascara)
    if not m:
        return None
    tramos = rangos_mascara(m.group(1))
    if tramos is not None:
        return {r for a, b in tramos for r in range(a, b + 1)}
    return {i + 1 for i, x in enumerate(residuos) if x == m.group(1)} or None


def de_una_molecula(mascaras, residuos, moleculas):
    """True si todos los residuos de esas máscaras (traducidas) son de la misma molécula: la medida no necesita la
    imagen periódica (fulltraj deja cada molécula entera), y con ella una distancia de más de media caja salía la de
    la copia de al lado (de un extremo a otro de una proteína, 43,4 Å en vez de 55,6). False si no se sabe"""
    conjuntos = [residuos_de_mascara(t, residuos) for t in mascaras]
    if not moleculas or any(c is None for c in conjuntos):
        return False
    return len({moleculas.get(r) for c in conjuntos for r in c}) == 1


def comprobar_medidas(medidas, archivo_top, numeracion=None):
    """Traduce NAME#n y A:54 (el número del PDB, con numeracion o la de numeracion_proyecto() de la carpeta) y
    comprueba lo que se puede en el portal: residuos que existen y átomos de cada residuo (máscaras simples ':45@CA',
    'A:54@OD1', ':MOL#2@C7,C8'; las complejas las valida cpptraj).
    -> (medidas con "cpptraj": máscaras traducidas, avisos); ValueError con los errores"""
    if numeracion is None:
        numeracion = numeracion_proyecto()
    residuos = residuos_top(archivo_top)
    atomos = atomos_por_residuo(archivo_top)
    try:
        moleculas = moleculas_residuos(archivo_top)
    except (OSError, ValueError, IndexError):  # sin los enlaces del top: con la imagen, como antes
        moleculas = {}
    errores, avisos, salida = [], [], []
    for med in medidas:
        traducidas = []
        for mascara in med["mascaras"]:
            try:
                t = traducir_mascara(mascara, residuos, numeracion)
            except ValueError as e:
                errores.append(f"{med['nombre']}: {e}")
                continue
            traducidas.append(t)
            m = _RE_MASCARA_SIMPLE.match(t)
            if not m:
                continue
            sel, atms = m.group(1), m.group(2)
            tramos = rangos_mascara(sel)
            if tramos is not None:
                fuera = [f"{a}-{b}" if b > a else str(a) for a, b in tramos if not 1 <= a <= b <= len(residuos)]
                if fuera:
                    errores.append(f"{med['nombre']}: {mascara}: {', '.join(fuera)} is not in the top, which has "
                                   f"{len(residuos)} residues")
                    continue
                # los átomos, solo de un residuo suelto: en un rango cpptraj toma los que los tienen (de ':1-134@CA',
                # los CA), y pedirlos en todos daría error con un agua o un ion dentro del rango
                if atms and len(tramos) == 1 and tramos[0][0] == tramos[0][1]:
                    i = tramos[0][0]
                    faltan = [a for a in atms.split(",") if a not in atomos[i - 1]]
                    if faltan:
                        errores.append(f"{med['nombre']}: {mascara}: {residuos[i - 1]}{i} has no "
                                       f"{', '.join(faltan)} (it has {' '.join(atomos[i - 1])})")
            else:
                n = residuos.count(sel)
                if n == 0:
                    errores.append(f"{med['nombre']}: {mascara}: there is no residue {sel}")
                elif n > 1:
                    avisos.append(f"{med['nombre']}: {mascara} takes the {n} copies of {sel} (their center). "
                                  f"For a single one: {sel}#1, {sel}#2...")
                continue
            # Átomos de varias moléculas en una máscara: fulltraj deja cada una entera, pero dos pueden estar en
            # imágenes periódicas distintas y su centro queda en medio
            mols = {moleculas.get(r) for r in residuos_de_mascara(t, residuos) or ()} if moleculas else set()
            if len(mols) > 1:
                avisos.append(f"{med['nombre']}: {mascara} has atoms of {len(mols)} molecules. Their center can "
                              f"fall between two periodic images of them: a mask of one molecule is safer")
        # "imagen": la imagen periódica solo entre moléculas (dentro de una, cada molécula está entera)
        salida.append(dict(med, cpptraj=traducidas, imagen=not de_una_molecula(traducidas, residuos, moleculas)))
    if errores:
        raise ValueError("\n".join(errores))
    return salida, avisos


def comparar_umbral(valor, umbral):
    op, x = umbral
    if op.startswith(ABSOLUTO):
        valor, op = abs(valor), op[len(ABSOLUTO):]
    return {"<": valor < x, "<=": valor <= x, ">": valor > x, ">=": valor >= x}[op]


# angle y dihedral de cpptraj no miran la imagen periódica (distance sí): una medida entre dos moléculas a los dos
# lados de la caja salía otra (un ángulo de 71,6 en vez de 108,4 grados y un diedro de +90 en vez de -90).
# measures.py pide a cpptraj el centro geométrico de cada máscara y la celda de cada frame, y el ángulo y el diedro
# salen de aquí, con cada vector entre dos centros seguidos en su imagen más corta
def frames_distintos(valores, directos, tipo, tol=0.01):
    """En cuántos frames una medida con la imagen periódica da otro valor que la directa (sin ella): un diedro, por su
    diferencia en (-180, 180]. 0 sin la directa (una medida sin imagen, dentro de una molécula)"""
    def dif(a, b):
        d = a - b
        return (d + 180.0) % 360.0 - 180.0 if tipo == "diedro" else d
    return sum(1 for a, b in zip(valores, directos or [])
               if not (math.isnan(a) or math.isnan(b)) and abs(dif(a, b)) > tol)


def lineas_medidas(medidas, salida, centros, directas=False):
    """Las líneas de cpptraj de unas medidas: las distancias con distance ... geom (centro geométrico, a salida), con
    la imagen periódica entre moléculas y sin ella dentro de una (m["imagen"], comprobar_medidas) y, de los ángulos y
    diedros, el centro de cada máscara (vector center con todas las masas a 1: el geométrico, que vector no tiene) y
    los tres vectores de la celda (a centros). directas: también, de cada distancia con imagen, la directa
    (_directa_<nombre>, noimage): measures dice en cuántos frames difieren"""
    angulares = [m for m in medidas if m["tipo"] != "distancia"]
    distancias_ = [m for m in medidas if m["tipo"] == "distancia"]
    lineas = [f"distance {m['nombre']} {' '.join(m['cpptraj'])} geom" + ("" if m.get("imagen", True) else " noimage")
              + f" out {salida}" for m in distancias_]
    if directas:
        lineas += [f"distance _directa_{m['nombre']} {' '.join(m['cpptraj'])} geom noimage out {salida}"
                   for m in distancias_ if m.get("imagen", True)]
    if angulares:
        lineas.append("change mass of * to 1.0")
        lineas += [f"vector _c{i}_{j} center {mascara} out {centros}"
                   for i, m in enumerate(angulares) for j, mascara in enumerate(m["cpptraj"])]
        lineas += [f"vector _u{e} ucell{e} out {centros}" for e in "xyz"] + [f"precision {centros} 18 8"]
    return lineas


def leer_vectores(ruta):
    """(frames, {nombre: [(x, y, z) de cada frame]}) de un fichero de vectores de cpptraj (6 columnas cada uno: el
    vector y su origen)"""
    frames, datos, cab = [], {}, []
    with open(ruta) as f:
        for linea in f:
            p = linea.split()
            if not p:
                continue
            if p[0].startswith("#"):
                cab = [c.lstrip("#") for c in p[1:]]
                datos = {c: [] for c in cab}
                continue
            frames.append(int(float(p[0])))
            for k, c in enumerate(cab):
                datos[c].append(tuple(float(v) for v in p[1 + 6 * k:4 + 6 * k]))
    return frames, datos


def medida_angular(centros, celda):
    """El ángulo A-B-C (en B, grados, 0-180) o el diedro A-B-C-D (grados, en (-180, 180], el de cpptraj) de los
    centros de un frame, con cada vector entre centros seguidos en su imagen más corta (imagen_minima). None si no se
    puede (dos centros en el mismo sitio, tres en línea)"""
    v = [imagen_minima([centros[i + 1][k] - centros[i][k] for k in range(3)], celda)
         for i in range(len(centros) - 1)]

    def punto(x, y):
        return sum(x[k] * y[k] for k in range(3))

    def cruz(x, y):
        return (x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2], x[0] * y[1] - x[1] * y[0])
    if len(v) == 2:  # de B a A y de B a C
        ba, bc = [-x for x in v[0]], v[1]
        n = math.sqrt(punto(ba, ba) * punto(bc, bc))
        return math.degrees(math.acos(max(-1.0, min(1.0, punto(ba, bc) / n)))) if n > 1e-12 else None
    b1, b2, b3 = v
    n1, n2 = cruz(b1, b2), cruz(b2, b3)
    x = punto(n1, n2)
    y = punto(cruz(n1, n2), b2) / math.sqrt(punto(b2, b2)) if punto(b2, b2) > 1e-24 else 0.0
    if abs(x) < 1e-12 and abs(y) < 1e-12:
        return None
    ang = math.degrees(math.atan2(y, x))
    return 180.0 if ang <= -180.0 else ang
