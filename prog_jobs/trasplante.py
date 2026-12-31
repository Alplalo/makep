# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Ligandos que le faltan a un modelo (uno de AlphaFold no tiene cofactores ni metales), copiados de otra estructura:
makep system review modelo.pdb --transplant SF4=8FSI SAM=8FSI. Y las copias del homo-oligómero que no tiene
(oligomer=9FFC: del ensamblaje biológico de esa estructura, completar_oligomero), antes que los ligandos. Lo corre el
portal (Python 3.7, sin numpy) antes del review, y el review trabaja sobre lo que sale (<modelo>_transplant.pdb) como
sobre un PDB que ya trae esos ligandos y esas cadenas: propone [metals], [parameters], la protonación de lo que los
une...

Cómo se colocan:
- Cada cadena de proteína de la plantilla se empareja con una del modelo por su secuencia (fuente.alinear; la de más
  residuos iguales primero, una con una).
- El sitio de cada copia del ligando en la plantilla son los residuos de proteína con algún átomo pesado a menos de
  CORTE_SITIO de los suyos; su cadena es la que pone más residuos.
- Las copias pedidas de la misma plantilla y la misma cadena se colocan con UNA superposición (fuente.superponer) de
  la cadena principal (N, CA, C, O y CB) de todos sus sitios sobre los mismos residuos del modelo: así guardan su
  geometría entre ellas (la SAM unida al Fe único del [4Fe-4S] de una radical SAM).
- Solo los átomos pesados (los H los pone makep: ligandos.py o tleap). El modelo no se toca.
- Se avisa de los choques con el modelo (un pesado a menos de CHOQUE, o de CHOQUE_METAL si es un metal) y de un sitio
  que no se parece (RMSD > RMSD_ALTO o pocos residuos iguales): en un modelo con el sitio cerrado o abierto, el ligando
  no cabe tal cual. Un N/O del ligando cerca de un N/O del modelo que en la plantilla hacen un puente de H (a
  PUENTE_PLANTILLA o menos) es ese puente, que sale corto sobre otra cadena principal: se dice aparte, sin el aviso de
  choque, si no baja de CHOQUE_POLAR.
"""

import json
import math
import os
import re

import fuente
import sistema_utils as su
from utils import sha256_fichero as sha256, escribir_json

SUFIJO = su.SUFIJO_TRASPLANTE  # modelo.pdb -> modelo_transplant.pdb (+ modelo_transplant.json con lo que se hizo)
CARPETA = "templates"      # las plantillas, en 00_source/templates/<código>.cif
URL_PLANTILLA = "https://files.rcsb.org/download/{}.cif"
CORTE_SITIO = 6.0          # Å: residuos de proteína del sitio de un ligando en la plantilla
ATOMOS_SITIO = ("N", "CA", "C", "O", "CB")
CHOQUE = 2.2               # Å entre átomos pesados
CHOQUE_METAL = 1.8         # Å si uno es un metal (sus dadores están a 2,0-2,4 Å)
CHOQUE_POLAR = 2.0         # Å entre un N/O del ligando y un N/O del modelo que en la plantilla hacen un puente de H:
#                            más cerca es un choque (la HFT de 2AX6 en 2AMA: O11-OD1 de la Asn705, 2,57 Å en 2AX6 y
#                            2,11 aquí con el rotámero de 2AX6 sobre la cadena principal de 2AMA; un C-C a 2,1 sí choca)
PUENTE_PLANTILLA = 3.5     # Å: el mismo par en la plantilla, a distancia de puente de H
RMSD_ALTO = 1.5            # Å: la cadena principal del sitio no se parece
NUCLEO_SITIO = 0.8         # o su núcleo (superponer_nucleo) deja fuera más de esto de sus residuos
IGUALES_POCOS = 0.5        # fracción de residuos del sitio que son el mismo aminoácido
MIN_RESIDUOS = 3           # residuos del sitio emparejados para superponer
MISMA_COPIA = 0.9          # identidad entre dos cadenas para ser copias de la misma proteína (homo-oligómero)
IDENTIDAD_MINIMA = 0.25    # identidad (sobre lo alineado) para emparejar una cadena de la plantilla con una del modelo:
#                            una homóloga sí, una proteína sin relación (10-15 % por azar) no
MIN_LOCAL = 30             # residuos de un alineamiento local (otra proteína, solo un dominio parecido)
SITIO_ALINEADO = 0.7       # fracción del sitio de una copia que tiene que alinear con el modelo
RMSD_NUCLEO = 2.0          # Å: la superposición quita los residuos del sitio que más se apartan hasta llegar aquí...
NUCLEO = 0.6               # ...sin quedarse con menos de esta fracción del sitio
MARCA = "REMARK 999 transplant:"
AVISO = "WARNING: "        # las líneas de MARCA que son avisos (el review las pone con ! en la portada)

_RE_PEDIDO = re.compile(r"^(oligomer|[A-Za-z0-9]{1,5})=(.+?)(?::([A-Za-z0-9]{1,4}(?::-?\d+[A-Za-z]?)?))?$",
                        re.IGNORECASE)


def texto_rmsd(x):
    """'RMSD 0.58 Å over 107 backbone atoms of 22 residues', o con el núcleo si dejó residuos fuera: 'RMSD 1.71 Å over
    the core of 18 of 22 residues, 3.22 Å over all' (antes el del núcleo, como si fuera de todos)"""
    nucleo, todos = x.get("nucleo") or x["residuos_superpuestos"], x["residuos_superpuestos"]
    if nucleo < todos and x.get("rmsd_todos") is not None:
        return f"RMSD {x['rmsd']:.2f} Å over the core of {nucleo} of {todos} residues, {x['rmsd_todos']:.2f} Å over all"
    return f"RMSD {x['rmsd']:.2f} Å over {x['atomos_superpuestos']} backbone atoms of {todos} residues"


def rutas_absolutas(textos):
    """Los pedidos con la plantilla en un fichero, con su ruta absoluta (el review trabaja en 01_build/)"""
    res = []
    for t in textos:
        partes = []
        for x in t.split(","):
            m = _RE_PEDIDO.match(x.strip())
            if m and os.path.isfile(m.group(2)):
                x = f"{m.group(1)}={os.path.abspath(m.group(2))}" + (f":{m.group(3)}" if m.group(3) else "")
            partes.append(x)
        res.append(",".join(partes))
    return res


def leer_pedidos(textos):
    """['SF4=8FSI', 'SAM=8FSI:A', 'SF4=8A6T:B:706', 'ZN=../homolog.pdb', 'oligomer=9FFC'] -> [(resn, plantilla,
    cadena o None)]. La plantilla es un código del PDB (se descarga) o un fichero. Detrás, la cadena de las copias
    (SAM=8FSI:A) o una copia (SF4=8A6T:B:706, la que propone el review desde una homóloga: "B:706" en la tupla). Con
    oligomer, lo de detrás de ':' es el ensamblaje biológico (el primero si no se dice). ValueError si alguno no se
    entiende"""
    pedidos = []
    for t in textos:
        for x in t.split(","):
            x = x.strip()
            if not x:
                continue
            m = _RE_PEDIDO.match(x)
            if not m:
                raise ValueError(f"'{x}' is not RES=PDB (e.g. SF4=8FSI, SAM=8FSI:A for the copies of chain A, or "
                                 "SF4=8A6T:B:706 for one copy) nor oligomer=PDB (the copies of a homo-oligomer that "
                                 "the model lacks)")
            resn, plantilla, cadena = m.group(1).upper(), m.group(2), m.group(3)
            if resn == OLIGOMERO.upper():
                resn = OLIGOMERO
            if not os.path.isfile(plantilla):
                if not fuente._RE_CODIGO.fullmatch(plantilla):
                    raise ValueError(f"{plantilla} is neither a 4-letter PDB code nor a file")
                plantilla = plantilla.upper()
            pedidos.append((resn, plantilla, cadena))
    return pedidos


def es_codigo(plantilla):
    """¿Es un código del PDB (en mayúsculas, como lo deja leer_pedidos) y no un fichero?"""
    return bool(fuente._RE_CODIGO.fullmatch(plantilla)) and plantilla == plantilla.upper()


def _proteina(lista):
    """{cadena: [residuos de proteína]} sin los caps"""
    res = {}
    for r in lista:
        if r["tipo"] == "proteina" and r["resn"] not in ("ACE", "NME", "NHE"):
            res.setdefault(r["cadena"], []).append(r)
    return res


def _secuencia(rs):
    return "".join(fuente.una_letra(r["resn"]) for r in rs)


def _alineamiento(st, sm, hechas):
    """(pares, iguales) de dos secuencias, con caché (las copias de un homo-oligómero: un alineamiento)"""
    if (st, sm) not in hechas:
        pares = fuente.alinear(st, sm)
        hechas[(st, sm)] = (pares, sum(1 for i, j in pares if st[i] == sm[j]))
    return hechas[(st, sm)]


def emparejar_cadenas(prot_modelo, prot_plantilla, copias=False):
    """[{"plantilla": cadena de la plantilla, "cadena": la del modelo, "pares": {clave plantilla: clave modelo},
    "iguales", "alineados", "identidad"}]: cada cadena con una como mucho, primero las parejas con más residuos iguales
    (con las mismas, la de la misma letra). Con copias=True, además, una cadena del modelo sin pareja que es copia de
    otra que sí la tiene (>= MISMA_COPIA: el homodímero de un modelo con una plantilla monomérica) va con
    la misma cadena de la plantilla"""
    secs_m = {c: _secuencia(rs) for c, rs in prot_modelo.items()}
    secs_t = {c: _secuencia(rs) for c, rs in prot_plantilla.items()}
    hechas, candidatas = {}, []
    for ct in prot_plantilla:
        for cm in prot_modelo:
            pares, iguales = _alineamiento(secs_t[ct], secs_m[cm], hechas)
            if iguales >= MIN_RESIDUOS and iguales >= IDENTIDAD_MINIMA * len(pares) \
                    and len(pares) >= 0.5 * min(len(secs_t[ct]), len(secs_m[cm])):
                candidatas.append((iguales, ct == cm, ct, cm, pares))
    candidatas.sort(key=lambda x: (-x[0], not x[1]))

    def asignacion(ct, cm, pares, iguales):
        rt, rm = prot_plantilla[ct], prot_modelo[cm]
        return {"plantilla": ct, "cadena": cm, "pares": {rt[i]["clave"]: rm[j]["clave"] for i, j in pares},
                "iguales": iguales, "alineados": len(pares), "identidad": round(iguales / max(1, len(pares)), 3)}
    res, usadas_t, usadas_m = [], set(), set()
    for iguales, _, ct, cm, pares in candidatas:
        if ct in usadas_t or cm in usadas_m:
            continue
        usadas_t.add(ct)
        usadas_m.add(cm)
        res.append(asignacion(ct, cm, pares, iguales))
    if copias:
        for cm in prot_modelo:
            if cm in usadas_m:
                continue
            for a in list(res):
                pares, iguales = _alineamiento(secs_m[a["cadena"]], secs_m[cm], hechas)
                if iguales >= MISMA_COPIA * max(1, len(pares)) and len(pares) >= 0.5 * len(secs_m[cm]):
                    pares, iguales = _alineamiento(secs_t[a["plantilla"]], secs_m[cm], hechas)
                    res.append(asignacion(a["plantilla"], cm, pares, iguales))
                    usadas_m.add(cm)
                    break
    return res


def alinear_local_cadenas(rs_t, rs_m):
    """({clave de la plantilla: clave del modelo}, iguales, alineados) por un alineamiento local de sus secuencias"""
    st, sm = _secuencia(rs_t), _secuencia(rs_m)
    pares, _ = fuente.alinear_local(st, sm)
    return {rs_t[i]["clave"]: rs_m[j]["clave"] for i, j in pares}, sum(1 for i, j in pares if st[i] == sm[j]), \
        len(pares)


def superponer_nucleo(por_residuo, objetivo=None, fraccion=None, minimo=MIN_RESIDUOS, paso=0.0):
    """
    Superposición de la cadena principal de un sitio (por_residuo: {clave: [(punto de la plantilla, punto del
    modelo)]}) sin los residuos que no se parecen: mientras el RMSD pase de objetivo, se quita el residuo que más se
    aparta y se vuelve a superponer, sin bajar de fraccion del sitio ni de minimo residuos. Un lazo distinto al lado
    (la inserción de una ferredoxina justo detrás del motivo de un radical SAM) no estropea el resto. paso: con una
    cadena entera, se quita esa fracción de los que quedan cada vez (los que más se apartan), no uno a uno
    -> (R, t, rmsd del núcleo, [claves del núcleo])
    """
    objetivo = RMSD_NUCLEO if objetivo is None else objetivo
    claves = list(por_residuo)
    limite = max(minimo, (NUCLEO if fraccion is None else fraccion) * len(claves))
    while True:
        rr, tt, rmsd = fuente.superponer([a for k in claves for a, _ in por_residuo[k]],
                                         [b for k in claves for _, b in por_residuo[k]])
        if rmsd <= objetivo or len(claves) - 1 < limite:
            return rr, tt, rmsd, claves

        def desvio(k):
            d2 = [sum((fuente.aplicar({"R": rr, "t": tt}, *a)[i] - b[i]) ** 2 for i in range(3))
                  for a, b in por_residuo[k]]
            return sum(d2) / len(d2)
        n = min(max(1, int(paso * len(claves))), int(len(claves) - limite))  # aquí len(claves) - 1 >= limite
        fuera = set(sorted(claves, key=desvio, reverse=True)[:n])
        claves = [k for k in claves if k not in fuera]


def _pesados(r):
    return [a for a in r["atomos"] if a.get("elemento") not in ("H", "D")]


def _es_metal(a):
    return a.get("elemento", "") in su.ELEMENTOS_METAL


def sitio(copia, prot_plantilla):
    """Claves de los residuos de proteína de la plantilla con algún pesado a menos de CORTE_SITIO de la copia"""
    suyos = _pesados(copia)
    if not suyos:
        return []
    centro = [sum(a[e] for a in suyos) / len(suyos) for e in ("x", "y", "z")]
    radio = max(fuente.distancia_atomo(a, centro) for a in suyos) + CORTE_SITIO
    claves = []
    for rs in prot_plantilla.values():
        for r in rs:
            cerca = [a for a in _pesados(r) if fuente.distancia_atomo(a, centro) < radio]
            if any(su.distancia(a, b) < CORTE_SITIO for a in cerca for b in suyos):
                claves.append(r["clave"])
    return claves


CADENA_PRINCIPAL = ("N", "CA", "C", "O", "OXT")


def choques(atomos, otros):
    """[(distancia, átomo, otro)] de los pares a menos de CHOQUE (CHOQUE_METAL si uno es un metal). Con una rejilla
    de celdas de CHOQUE: una cadena nueva de 12 000 átomos frente a un modelo de 17 000, en segundos y no en minutos"""
    celdas = su.Rejilla(CHOQUE)
    for b in otros:
        celdas.meter(su.xyz(b), b)
    res = []
    for a in atomos:
        for b in celdas.cerca(su.xyz(a)):
            limite = CHOQUE_METAL if _es_metal(a) or _es_metal(b) else CHOQUE
            d = su.distancia(a, b)
            if d < limite:
                res.append((d, a, b))
    return res


def puente_en_plantilla(copia, a, rt, b):
    """La distancia en la plantilla entre el átomo a del ligando (copia: el de la plantilla) y el átomo b del modelo
    (rt: su residuo en la plantilla), si los dos son N u O y allí están a PUENTE_PLANTILLA o menos: un puente de H de
    la plantilla. None si no"""
    if not rt or a.get("elemento") not in ("N", "O") or b.get("elemento") not in ("N", "O"):
        return None
    at, bt = su.atomo(copia, a["nombre"]), su.atomo(rt, b["nombre"])
    if not at or not bt:
        return None
    d = su.distancia(at, bt)
    return d if d <= PUENTE_PLANTILLA else None


def _par(c, plantilla):
    """'O11 - ASN A:705 OD1 2.11 Å': un choque o un puente corto (con su distancia en la plantilla, si la lleva)"""
    d, a, b = c[:3]
    return f"{a} - {b} {d:.2f} Å" + (f" ({c[3]:.2f} Å in {plantilla})" if len(c) > 3 else "")


def copiar_rotamero(atomos, rt):
    """La cadena lateral del residuo rt de la plantilla sobre la cadena principal de un residuo del modelo (sus
    átomos): rt superpuesto por N, CA y C, así los enlaces quedan bien unidos. False si falta alguno de los tres"""
    def atomo(lista, nombre):
        return next((a for a in lista if a["nombre"] == nombre), None)
    pares = [(atomo(rt["atomos"], n), atomo(atomos, n)) for n in ("N", "CA", "C")]
    if not all(a and b for a, b in pares):
        return False
    rr, tt, _ = fuente.superponer([(a["x"], a["y"], a["z"]) for a, _ in pares],
                                  [(b["x"], b["y"], b["z"]) for _, b in pares])
    for a in atomos:
        b = atomo(rt["atomos"], a["nombre"])
        if a["nombre"] not in CADENA_PRINCIPAL and b:
            a["x"], a["y"], a["z"] = fuente.aplicar({"R": rr, "t": tt}, b["x"], b["y"], b["z"])
    return True


def _numero_libre(cadena, preferido, ocupados):
    """El número de la plantilla si en esa cadena del modelo está libre; si no, el siguiente al mayor"""
    usados = ocupados.setdefault(cadena, set())
    numero = preferido if preferido not in usados else max(usados | {0}) + 1
    usados.add(numero)
    return numero


DADORES_AJUSTE = 3          # átomos de la proteína que unen los metales de un grupo para reajustarlo sobre ellos
VUELTAS_AJUSTE = 4


def _girar_cys(rm, objetivo):
    """El SG de una Cys del modelo girado alrededor de CA-CB (chi1) hasta lo más cerca posible de objetivo (x, y, z):
    la longitud CB-SG y el ángulo CA-CB-SG no cambian"""
    ca, cb, sg = su.atomo(rm, "CA"), su.atomo(rm, "CB"), su.atomo(rm, "SG")
    if not (ca and cb and sg):
        return
    eje = [cb[e] - ca[e] for e in "xyz"]
    n = sum(v * v for v in eje) ** 0.5 or 1.0
    u = [v / n for v in eje]
    v = [sg[e] - cb[e] for e in "xyz"]
    w = [objetivo[i] - cb["xyz"[i]] for i in range(3)]
    va, wa = sum(a * b for a, b in zip(v, u)), sum(a * b for a, b in zip(w, u))
    radial_v = [v[i] - va * u[i] for i in range(3)]
    radial_w = [w[i] - wa * u[i] for i in range(3)]
    rv = sum(x * x for x in radial_v) ** 0.5
    rw = sum(x * x for x in radial_w) ** 0.5
    if rw < 1e-6:
        return
    for i, e in enumerate("xyz"):
        sg[e] = cb[e] + va * u[i] + rv * radial_w[i] / rw


COMPLETAR = 6.0       # Å: una Cys de la plantilla a menos de esto de un metal sin ligando es la que le falta
DISTANCIA_CYS = 2.3   # Å: el Fe-SG al que se gira la Cys del modelo que lo completa


def sin_ligando(copia, lista_t):
    """Los metales de una copia de la plantilla sin nada a menos de CORTE_METAL (N, O, S de otro residuo: la proteína,
    un ligando como la SAM del Fe único de un radical SAM, o un agua)"""
    metales = [a for a in _pesados(copia) if _es_metal(a)]
    if not metales:
        return []
    suya = su.esfera(metales)  # cada residuo por su esfera, no por su primer átomo
    cerca = [b for r in lista_t if r is not copia and r["atomos"]
             and not su.lejanas(suya, su.esfera(r["atomos"]), su.CORTE_METAL)
             for b in r["atomos"] if (b.get("elemento") or "").upper() in ("N", "O", "S")]
    return [a for a in metales if not any(su.distancia(a, b) <= su.CORTE_METAL for b in cerca)]


def girar_cys_a(rm, metal, d=DISTANCIA_CYS):
    """El SG de una Cys del modelo girado (chi1, cada 5°) a la distancia d del metal o lo más cerca de ella que deja
    su cadena principal. -> la distancia SG-metal que queda (None si le faltan átomos)"""
    ca, cb, sg = su.atomo(rm, "CA"), su.atomo(rm, "CB"), su.atomo(rm, "SG")
    if not (ca and cb and sg):
        return None
    eje = [cb[e] - ca[e] for e in "xyz"]
    n = sum(v * v for v in eje) ** 0.5 or 1.0
    u = [v / n for v in eje]
    v = [sg[e] - cb[e] for e in "xyz"]
    va = sum(a * b for a, b in zip(v, u))
    radial = [v[i] - va * u[i] for i in range(3)]
    perp = [u[1] * radial[2] - u[2] * radial[1], u[2] * radial[0] - u[0] * radial[2],
            u[0] * radial[1] - u[1] * radial[0]]
    mejor = None
    for k in range(72):
        ang = math.radians(5 * k)
        pos = [cb["xyz"[i]] + va * u[i] + math.cos(ang) * radial[i] + math.sin(ang) * perp[i] for i in range(3)]
        dist = fuente.distancia_atomo(metal, pos)
        if mejor is None or abs(dist - d) < abs(mejor[0] - d):
            mejor = (dist, pos)
    for i, e in enumerate("xyz"):
        sg[e] = mejor[1][i]
    return mejor[0]


def completar_coordinacion(puestas, lista_t, prot_t, de_plantilla, por_clave_m, usados):
    """
    Un metal sin ligando en la plantilla y una Cys de ella a menos de COMPLETAR (un cryo-EM con la Cys mal colocada:
    en 8A6T B, la C588 a 4,2 Å de un Fe de su [4Fe-4S] y la C615 a 5,1 Å del otro, cuando en 8BEW esas mismas
    posiciones lo unen a 2,26 Å): si esa posición es una Cys en el modelo que no une ya otro metal, se gira hacia el
    metal colocado. Sin Cys cerca no se hace nada (el Fe único de un radical SAM sin su SAM, el de la aconitasa). usados: las
    claves del modelo que ya unen un metal (se añaden las de aquí). -> [{"copia", "metal", "cys_t", "d_t", "clave",
    "resn", "modelo"}]
    """
    metales_t = [a for r in lista_t for a in _pesados(r) if _es_metal(a)]
    hechos = []
    for copia, _, _, atomos in puestas:
        colocado = {a["nombre"]: a for a in atomos}
        for mt in sin_ligando(copia, lista_t):
            candidatas = []
            for rs in prot_t.values():
                for rt in rs:
                    sg = su.atomo(rt, "SG")
                    if not sg or fuente.MISMO.get(rt["resn"], rt["resn"]) != "CYS":
                        continue
                    d = su.distancia(sg, mt)
                    # una que ya une otro metal de la plantilla no es la que le falta a este
                    if d < COMPLETAR and not any(su.distancia(sg, m) <= su.CORTE_METAL for m in metales_t):
                        candidatas.append((d, rt))
            for d, rt in sorted(candidatas, key=lambda x: x[0]):
                km = de_plantilla.get(rt["clave"])
                if not km or km in usados or fuente.MISMO.get(por_clave_m[km]["resn"], por_clave_m[km]["resn"]) \
                        != "CYS" or mt["nombre"] not in colocado:
                    continue
                dm = girar_cys_a(por_clave_m[km], colocado[mt["nombre"]])
                if dm is None:
                    continue
                usados.add(km)
                hechos.append({"copia": copia["clave"], "metal": mt["nombre"], "cys_t": f"CYS {rt['clave']}",
                               "d_t": round(d, 2), "clave": km, "resn": por_clave_m[km]["resn"],
                               "modelo": round(dm, 2)})
                break
    return hechos


def ajustar_a_dadores(puestas, laterales, r, t):
    """
    Los ligandos con metales de un grupo (puestas: [(copia de la plantilla, sitio, número, átomos colocados)]),
    colocados con la cadena principal del sitio (R, t), sobre los átomos que los unen en el modelo: los de laterales
    con motivo "metal" (la cadena lateral de la plantilla ya copiada) y los de los otros ligandos del grupo (el N y el
    O de la SAM). Por vueltas: cada Cys se gira (chi1) hacia donde queda su SG de la plantilla con la superposición de
    ahora, y los ligandos con metales se superponen de nuevo con sus dadores de la plantilla sobre los del modelo (los
    demás, como la SAM, se quedan con la de su sitio: en 8FSI la SAM de 3CB8 queda a 0,24 Å de la de verdad así y a
    0,52 Å moviéndola con el cluster). Se queda si las distancias metal-dador se parecen más a las de la plantilla.
    -> {"antes", "despues"} (desvío medio, Å) o None si no hay DADORES_AJUSTE dadores
    """
    metales_t = [a for copia, _, _, _ in puestas for a in _pesados(copia) if _es_metal(a)]
    if not metales_t:
        return None
    pares = []  # (átomo dador de la plantilla, átomo del modelo, residuo del modelo, metal de la plantilla, distancia)
    for km, (rm, rt, _, motivo) in laterales.items():
        if motivo != "metal":
            continue
        for bt in rt["atomos"]:
            if bt["nombre"] in CADENA_PRINCIPAL or bt.get("elemento") not in ("N", "O", "S"):
                continue
            cerca = [(su.distancia(m, bt), m) for m in metales_t]
            d, m = min(cerca, key=lambda x: x[0])
            bm = su.atomo(rm, bt["nombre"])
            if d <= su.CORTE_METAL and bm:
                pares.append((bt, bm, rm, m, d))
    # y los átomos de los otros ligandos del grupo que unen un metal (el N y el O de la SAM sobre el Fe único): se
    # quedan donde los puso su sitio, pero el cluster se ajusta también a ellos. Solo con las Cys, el Fe-O(SAM) pasaba
    # de 2,16 Å en 8FSI a 2,36 en el modelo de AlphaFold de PflA, el review lo daba por raro y proponía relax
    for copia, _, _, atomos in puestas:
        if any(_es_metal(a) for a in _pesados(copia)):
            continue
        for bt, bm in zip(_pesados(copia), atomos):
            if bt.get("elemento") not in ("N", "O", "S"):
                continue
            d, m = min(((su.distancia(m, bt), m) for m in metales_t), key=lambda x: x[0])
            if d <= su.CORTE_METAL:
                pares.append((bt, bm, None, m, d))
    if len(pares) < DADORES_AJUSTE:
        return None
    nombre_de = {id(m): (i, m["nombre"]) for i, (copia, _, _, _) in enumerate(puestas) for m in _pesados(copia)
                 if _es_metal(m)}

    def colocados(rr, tt):
        return [[fuente.aplicar({"R": rr, "t": tt}, a["x"], a["y"], a["z"]) for a in _pesados(copia)]
                for copia, _, _, _ in puestas]

    def desvio(pos):
        ds = []
        for bt, bm, _, m, d in pares:
            i, nombre = nombre_de[id(m)]
            k = [a["nombre"] for a in _pesados(puestas[i][0])].index(nombre)
            x = pos[i][k]
            ds.append(abs(((x[0] - bm["x"]) ** 2 + (x[1] - bm["y"]) ** 2 + (x[2] - bm["z"]) ** 2) ** 0.5 - d))
        return sum(ds) / len(ds)
    copia_sg = {id(bm): (bm["x"], bm["y"], bm["z"]) for _, bm, _, _, _ in pares}
    antes = desvio(colocados(r, t))
    rr, tt = r, t
    for _ in range(VUELTAS_AJUSTE):
        for bt, bm, rm, _, _ in pares:
            if rm is not None and fuente.MISMO.get(rm["resn"], rm["resn"]) == "CYS" and bm["nombre"] == "SG":
                _girar_cys(rm, fuente.aplicar({"R": rr, "t": tt}, bt["x"], bt["y"], bt["z"]))
        rr, tt, _ = fuente.superponer([(bt["x"], bt["y"], bt["z"]) for bt, _, _, _, _ in pares],
                                      [(bm["x"], bm["y"], bm["z"]) for _, bm, _, _, _ in pares])
    despues = desvio(colocados(rr, tt))
    if despues >= antes:  # no mejora: como estaba
        for _, bm, _, _, _ in pares:
            bm["x"], bm["y"], bm["z"] = copia_sg[id(bm)]
        return {"antes": round(antes, 2), "despues": round(antes, 2), "hecho": False}
    # solo los que tienen metales: los demás (la SAM junto al cluster) se quedan con la superposición de su sitio
    for (copia, _, _, atomos), pos in zip(puestas, colocados(rr, tt)):
        if any(_es_metal(a) for a in _pesados(copia)):
            for a, x in zip(atomos, pos):
                a["x"], a["y"], a["z"] = x
    return {"antes": round(antes, 2), "despues": round(despues, 2), "hecho": True}


OLIGOMERO = "oligomer"      # --transplant oligomer=9FFC: las copias del homo-oligómero que le faltan al modelo
RMSD_CADENA = 1.0           # la copia nueva se coloca con el núcleo de la cadena: sus CA a <= 1 Å de RMSD de la
NUCLEO_CADENA = 0.5         # plantilla (con 2 Å, un dominio girado 25° seguía dentro y la copia salía 1,7 Å movida),
CADENA_APARTE = 10          # al menos la mitad. Aviso si hay al menos 10 residuos a más de 2 x RMSD_NUCLEO
PASO_CADENA = 0.02          # fracción de residuos que se quita cada vez al buscar ese núcleo
CHOQUES_MUCHOS = 10         # pares de átomos: la copia nueva se mete en otra cadena del modelo


def _componer(a, b):
    """x -> a(b(x)) con matrices 3x4 (rotación | traslación)"""
    return [[sum(a[i][k] * b[k][j] for k in range(3)) + (a[i][3] if j == 3 else 0.0) for j in range(4)]
            for i in range(3)]


def _mover(m, a):
    """(x, y, z) de un átomo movido con una matriz 3x4"""
    return tuple(m[i][0] * a["x"] + m[i][1] * a["y"] + m[i][2] * a["z"] + m[i][3] for i in range(3))


IDENTIDAD = [[1.0, 0.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0]]


def ensamblaje(ruta, ident=None):
    """
    El ensamblaje biológico de una estructura (el primero, el del autor, o el que se pida): (id, [(cadena del autor,
    matriz 3x4, etiqueta)], oligómero o None). mmCIF: _pdbx_struct_assembly_gen y _pdbx_struct_oper_list (con
    operadores compuestos, (1)(2-3)). PDB: REMARK 350 BIOMT. Sin ensamblaje: las cadenas del fichero tal cual. Un
    ensamblaje con un operador que no se lee (sin su matriz entera, o una fila de BIOMT corta) no se usa: ValueError
    que lo dice. Antes se tomaba como la identidad y la copia caía encima del original, metal incluido
    """
    copias, olig, elegido = [], None, None

    def ilegible(op):
        raise ValueError(f"the biological assembly {elegido} of {os.path.basename(ruta)} has an operator that cannot "
                         f"be read ({op}): makep does not use that assembly")
    if su.es_cif(ruta):
        d = fuente.leer_cif(ruta, ["_pdbx_struct_assembly", "_pdbx_struct_assembly_gen", "_pdbx_struct_oper_list",
                                   "_pdbx_poly_seq_scheme", "_pdbx_nonpoly_scheme", "_pdbx_branch_scheme"])
        asym = {}
        for cat, campo in (("_pdbx_poly_seq_scheme", "pdb_strand_id"), ("_pdbx_nonpoly_scheme", "pdb_strand_id"),
                           ("_pdbx_branch_scheme", "pdb_asym_id")):
            for f in d.get(cat, []):
                asym.setdefault(f.get("asym_id"), f.get(campo))
        if not asym and d.get("_pdbx_struct_assembly_gen"):
            asym = fuente.asym_atom_site(ruta)
        oper = {}
        for f in d.get("_pdbx_struct_oper_list", []):
            try:
                oper[f.get("id")] = [[float(f[f"matrix[{i}][{j}]"]) for j in (1, 2, 3)] + [float(f[f"vector[{i}]"])]
                                     for i in (1, 2, 3)]
            except (KeyError, ValueError):
                pass
        ids = [a.get("id") for a in d.get("_pdbx_struct_assembly", [])] or \
            list(dict.fromkeys(g.get("assembly_id") for g in d.get("_pdbx_struct_assembly_gen", [])))
        elegido = ident if ident in ids else (ids[0] if ids and ident is None else None)
        if ident is not None and ident not in ids:
            raise ValueError(f"{os.path.basename(ruta)} has no biological assembly {ident} (it has "
                             f"{', '.join(ids) or 'none'})")
        olig = next(((a.get("oligomeric_details") or "").lower() or None for a in d.get("_pdbx_struct_assembly", [])
                     if a.get("id") == elegido), None)
        for g in (x for x in d.get("_pdbx_struct_assembly_gen", []) if x.get("assembly_id") == elegido):
            lista_asym = [x.strip() for x in (g.get("asym_id_list") or "").split(",") if x.strip()]
            cadenas = list(dict.fromkeys(asym.get(x, x) for x in lista_asym))
            combinaciones = [[]]
            for grupo in fuente.operadores_ensamblaje(g.get("oper_expression") or "1"):
                combinaciones = [c + [i] for c in combinaciones for i in grupo]
            for comb in combinaciones:
                m = IDENTIDAD
                for i in comb:  # (a)(b): primero b, después a
                    if i not in oper:
                        ilegible(i)
                    m = _componer(m, oper[i])
                etiqueta = "x".join(comb)
                copias += [(c, m, f"{c} (operator {etiqueta})") for c in cadenas]
    else:
        biomoleculas, actual = {}, None  # id: {"bloques": [{"cadenas", "ops"}], "olig"}
        with open(ruta, errors="replace") as f:
            for linea in f:
                if not linea.startswith("REMARK 350"):
                    continue
                t = linea[10:].strip()
                if t.startswith("BIOMOLECULE:"):
                    actual = biomoleculas.setdefault(t.split(":")[1].strip(), {"bloques": [], "olig": None})
                elif actual is None:
                    continue
                elif t.startswith("AUTHOR DETERMINED BIOLOGICAL UNIT:"):
                    actual["olig"] = t.split(":", 1)[1].strip().lower()
                elif "CHAINS:" in t:
                    nuevas = [c.strip() for c in t.split("CHAINS:", 1)[1].replace(" AND", ",").split(",") if c.strip()]
                    if t.startswith("APPLY") or not actual["bloques"]:
                        actual["bloques"].append({"cadenas": nuevas, "ops": []})
                    else:
                        actual["bloques"][-1]["cadenas"] += nuevas
                elif t.startswith("BIOMT") and actual["bloques"]:
                    p = t.split()
                    if p[0].endswith("1"):
                        actual["bloques"][-1]["ops"].append((p[1] if len(p) > 1 else "?", []))
                    if actual["bloques"][-1]["ops"]:
                        try:
                            fila = [float(x) for x in p[2:6]]
                        except ValueError:
                            fila = []
                        actual["bloques"][-1]["ops"][-1][1].append(fila)
        if ident is not None and ident not in biomoleculas:
            raise ValueError(f"{os.path.basename(ruta)} has no biological assembly {ident} (it has "
                             f"{', '.join(biomoleculas) or 'none'})")
        elegido = ident if ident is not None else next(iter(biomoleculas), None)
        if elegido is not None:
            olig = biomoleculas[elegido]["olig"]
            for b in biomoleculas[elegido]["bloques"]:
                for n, m in b["ops"]:
                    if len(m) != 3 or any(len(fila) != 4 for fila in m):
                        ilegible(n)
                for n, m in b["ops"] or [("1", IDENTIDAD)]:
                    copias += [(c, m, f"{c} (operator {n})") for c in b["cadenas"]]
    return elegido, copias, olig


# Cadenas con los dominios intercambiados (domain swapping): una cadena que sola no es globular (radio de giro de los CA
# >= EXTENDIDA veces el de una globular de su tamaño, 2,2·N^0,38 Å) y que con su copia por la simetría del cristal de
# algún ensamblaje biológico lo es bastante más (el radio de la pareja, frente al de una globular de 2N, al menos
# MEJORA por debajo). 5VWV (el dímero core/latch de BAK): la cadena A da 1,45 sola y 1,18 con su copia del
# ensamblaje 2; en las estructuras de review.sh, como mucho 1,18 (la subunidad pequeña de la RuBisCO, 1GK8)
EXTENDIDA = 1.3
MEJORA = 0.15
CERCA_SWAP = 10.0   # Å entre CA: los vecinos de un residuo, en su cadena (a más de 3 en la secuencia) o en la copia


def _d2(p, q):
    return (p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2 + (p[2] - q[2]) ** 2


def _rg(puntos):
    n = len(puntos)
    c = [sum(p[k] for p in puntos) / n for k in range(3)]
    return math.sqrt(sum(sum((p[k] - c[k]) ** 2 for k in range(3)) for p in puntos) / n)


def intercambio_dominios(ruta, lista, ensamblajes):
    """[{"cadena", "residuos", "rg", "globular", "pareja", "ensamblaje", "copia", "tramos": [(a, b)]}]: las cadenas de
    proteína que solas no están plegadas y que con su copia por la simetría del cristal de un ensamblaje biológico sí
    (ensamblajes: los de la cabecera, fuente.cabecera; solo los que usan simetría). tramos: los residuos (>= 4
    seguidos, con huecos de hasta 3) con más vecinos en la copia que en su propia cadena: los que se intercambian"""
    ids = [str(e["id"]) for e in ensamblajes or [] if e.get("simetria") and not e.get("trasplante")]
    if not ids:
        return []
    ca = {}
    for r in lista:
        if r["tipo"] == "proteina":
            a = next((a for a in r["atomos"] if a["nombre"] == "CA"), None)
            if a:
                ca.setdefault(r["cadena"], []).append((r["resi"], (a["x"], a["y"], a["z"])))
    sueltas = {}
    for c, rs in ca.items():
        if len(rs) >= 50:
            rg = _rg([p for _, p in rs])
            globular = 2.2 * len(rs) ** 0.38
            if rg >= EXTENDIDA * globular:
                sueltas[c] = (rg, globular)
    res = []
    for c, (rg, globular) in sorted(sueltas.items()):
        puntos = [p for _, p in ca[c]]
        mejor = None
        for ident in ids:
            try:
                _, copias, _ = ensamblaje(ruta, ident)
            except (ValueError, OSError):
                continue
            # solo un ensamblaje con la cadena tal cual: el 5 de 4RHV es solo el operador P (pasar al marco del
            # punto), y esa "copia" nunca está junto a la de verdad
            if not any(cad == c and fuente._identidad(m) for cad, m, _ in copias):
                continue
            for cad, m, etiqueta in copias:
                if cad != c or fuente._identidad(m):
                    continue
                otra = [tuple(sum(m[i][j] * p[j] for j in range(3)) + m[i][3] for i in range(3)) for p in puntos]
                # una copia encima de la cadena (un operador que solo cambia de marco: el 'P' de 4RHV) no es otra
                encima = sum(1 for q in otra if any(_d2(p, q) < 9.0 for p in puntos))
                if encima > 0.3 * len(otra):
                    continue
                pareja = _rg(puntos + otra) / (2.2 * (2 * len(puntos)) ** 0.38)
                # el par, globular de verdad (no solo mejor: dos varillas de un coiled coil juntas, 1D7M, bajaban de
                # 3,39 a 3,23 por dividir entre (2N)^0,38)
                if pareja <= min(rg / globular - MEJORA, EXTENDIDA) and (mejor is None or pareja < mejor[0]):
                    mejor = (pareja, ident, etiqueta, otra)
        if mejor is None:
            continue
        pareja, ident, etiqueta, otra = mejor
        cambian = []
        for k, (n, p) in enumerate(ca[c]):
            propios = sum(1 for j, (_, q) in enumerate(ca[c]) if abs(j - k) > 3 and _d2(p, q) < CERCA_SWAP ** 2)
            if sum(1 for q in otra if _d2(p, q) < CERCA_SWAP ** 2) > propios:
                cambian.append(n)
        tramos = []
        for n in cambian:
            if tramos and n - tramos[-1][1] <= 4:
                tramos[-1][1] = n
            else:
                tramos.append([n, n])
        tramos = [(a, b) for a, b in tramos if b - a >= 3]
        if not tramos:  # nada de la cadena está en la copia más que en ella: no se intercambia nada
            continue
        res.append({"cadena": c, "residuos": len(puntos), "rg": round(rg, 1), "globular": round(globular, 1),
                    "pareja": round(pareja, 2), "ensamblaje": ident, "copia": etiqueta, "tramos": tramos})
    return res


DISTANCIA_AGUA = 2.2   # Å: un agua copiada más cerca de otro pesado ya está (o choca)


def _cadenas_de(residuos, prot, corte=4.0):
    """{clave: cadena} de muchos residuos a la vez (las aguas del cristal): la de proteína más cercana (algún pesado a
    menos de corte), como _cadena_cercana, con una rejilla de celdas"""
    celdas = su.Rejilla(corte)
    for c, rs in prot.items():
        for x in rs:
            for b in _pesados(x):
                celdas.meter(su.xyz(b), (b, c))
    res = {}
    for r in residuos:
        mejor = (corte, None)
        for a in _pesados(r):
            for b, c in celdas.cerca(su.xyz(a)):
                d = su.distancia(a, b)
                if d < mejor[0]:
                    mejor = (d, c)
        if mejor[1]:
            res[r["clave"]] = mejor[1]
    return res


def _cadena_cercana(r, prot, corte=4.0):
    """La cadena de proteína más cercana a un ligando (algún pesado a menos de corte) o None"""
    mejor = (corte, None)
    for c, rs in prot.items():
        for x in rs:
            for a in _pesados(r):
                for b in _pesados(x):
                    if abs(a["x"] - b["x"]) < mejor[0]:
                        d = su.distancia(a, b)
                        if d < mejor[0]:
                            mejor = (d, c)
    return mejor[1]


def completar_oligomero(modelo, ruta, nombre_t, ident=None):
    """
    Las copias del homo-oligómero que le faltan al modelo, del ensamblaje biológico de la plantilla: cada cadena del
    modelo se empareja con una copia del ensamblaje (emparejar_cadenas) y cada copia que sobra y es la misma proteína
    que una cadena del modelo (>= MISMA_COPIA) es una copia nueva de esa cadena: la plantilla se lleva al modelo
    superponiendo su copia emparejada sobre la cadena (CA alineados) y la cadena del modelo se superpone sobre la copia
    que sobra. Con todos sus átomos (y su confianza: el pLDDT) y con los ligandos del modelo unidos a ella.
    -> {"copias": [...], "omitidas": [...], "atomos": [átomos nuevos], "ensamblaje": id, "oligomero"}
    """
    lista_m = su.residuos(modelo)
    prot_m = _proteina(lista_m)
    if not prot_m:
        raise ValueError("the model has no protein")
    lista_t = su.residuos(su.leer_pdb(ruta))
    prot_t = _proteina(lista_t)
    elegido, ops, olig = ensamblaje(ruta, ident)
    # Las copias del ensamblaje: los residuos de proteína de la cadena, movidos con su operador
    copias_t = {}
    for c, m, etiqueta in ops or [(c, IDENTIDAD, f"{c} (operator 1)") for c in prot_t]:
        if c not in prot_t:
            continue
        movidos = []
        for r in prot_t[c]:
            atomos = []
            for a in r["atomos"]:
                x, y, z = _mover(m, a)
                atomos.append(dict(a, x=x, y=y, z=z))
            movidos.append(dict(r, clave=f"{etiqueta}|{r['clave']}", atomos=atomos))
        copias_t[etiqueta] = movidos
    if len(copias_t) < 2:
        raise ValueError(f"the biological assembly {elegido or ''} of {nombre_t} has a single protein chain: it is not "
                         "an oligomer")
    parejas = emparejar_cadenas(prot_m, copias_t)
    hechas = {}
    usados = set(dict.fromkeys(r["cadena"] for r in lista_m))
    libres = su.letras_libres(usados)  # las 62 (antes 26: la copia 27 no entraba)
    secs_m = {c: _secuencia(rs) for c, rs in prot_m.items()}
    nuevos, copias, omitidas, agua_de = [], [], [], None
    fijos = [a for r in lista_m if r["tipo"] != "agua" for a in _pesados(r)]
    for etiqueta, rt in copias_t.items():
        if any(p["plantilla"] == etiqueta for p in parejas):
            continue
        # ¿De qué cadena del modelo es copia? La emparejada con una copia de la misma secuencia en la plantilla (otra
        # copia del homo-oligómero) y, si no hay, la más parecida (una homóloga, por encima de IDENTIDAD_MINIMA)
        # Entre las de la misma secuencia, la de la misma cadena de la plantilla (con la propia estructura, 1GK8:1, la
        # copia de C por la simetría es la cadena C, no la A, que es igual pero no la misma)
        st = _secuencia(rt)
        mejor = None
        for p in parejas:
            pares, iguales = _alineamiento(st, secs_m[p["cadena"]], hechas)
            misma = (_secuencia(copias_t[p["plantilla"]]) == st, p["plantilla"].split()[0] == etiqueta.split()[0])
            if pares and iguales >= IDENTIDAD_MINIMA * len(pares) and len(pares) >= 0.5 * len(secs_m[p["cadena"]]) \
                    and (mejor is None or (misma, iguales) > (mejor[3], mejor[2])):
                mejor = (p, pares, iguales, misma)
        if mejor is None:
            omitidas.append({"copia": etiqueta, "motivo": "another protein, not in the model"})
            continue
        p, pares, _, _ = mejor
        cm = p["cadena"]
        rm = prot_m[cm]
        # La plantilla en el sitio del modelo: su copia emparejada sobre la cadena del modelo (CA alineados)
        ref_t = {r["clave"]: r for r in copias_t[p["plantilla"]]}
        por_clave_m = {r["clave"]: r for r in rm}
        ca = {km: [((a["x"], a["y"], a["z"]), (b["x"], b["y"], b["z"]))]
              for kt, km in p["pares"].items()
              for a, b in [(su.atomo(ref_t[kt], "CA"), su.atomo(por_clave_m[km], "CA"))] if a and b}
        if len(ca) < 10:
            omitidas.append({"copia": etiqueta, "motivo": f"only {len(ca)} CA aligned with chain {cm} of the model"})
            continue
        # Con el núcleo: un dominio o unos lazos que el modelo tiene en otro sitio (otra conformación, un frame de
        # una dinámica) torcían la superposición de toda la cadena y con ella la copia nueva
        g_r, g_t, rmsd_ref, nucleo = superponer_nucleo(ca, RMSD_CADENA, NUCLEO_CADENA, 10, PASO_CADENA)
        g = [g_r[i] + [g_t[i]] for i in range(3)]
        rmsd_todos = fuente.superponer([x for k in ca for x, _ in ca[k]], [y for k in ca for _, y in ca[k]])[2]
        en_nucleo = set(nucleo)
        # Lo que se aparta (> 2 x RMSD_NUCLEO con la superposición del núcleo): en tramos, con lo que más se aparta
        desvio = {k: fuente.distancia_atomo(dict(zip("xyz", ca[k][0][1])), fuente.aplicar({"R": g_r, "t": g_t}, *ca[k][0][0]))
                  for k in ca}
        lejos = [k for k in sorted(ca, key=lambda k: (por_clave_m[k]["resi"], por_clave_m[k]["icode"]))
                 if desvio[k] > 2 * RMSD_NUCLEO]
        # La cadena del modelo sobre la copia que sobra (ya en el sitio del modelo), con los residuos del núcleo
        destino = []
        for i, j in pares:
            a, b = su.atomo(rm[j], "CA"), su.atomo(rt[i], "CA")
            if a and b and (rm[j]["clave"] in en_nucleo or len(en_nucleo) < 10):
                x, y, z = _mover(g, b)
                destino.append(((a["x"], a["y"], a["z"]), (x, y, z)))
        h_r, h_t, rmsd = fuente.superponer([a for a, _ in destino], [b for _, b in destino])
        h = [h_r[i] + [h_t[i]] for i in range(3)]
        if not libres:
            omitidas.append({"copia": etiqueta, "motivo": "no free chain letter"})
            continue
        letra = libres.pop(0)
        # La cadena y los ligandos del modelo unidos a ella (algún pesado a < 4 Å de la cadena)
        suyos = list(rm)
        for r in lista_m:
            if r["tipo"] not in ("proteina", "agua") and _cadena_cercana(r, prot_m) == cm:
                suyos.append(r)
        atomos, puestos = [], []
        otros_lig = [a for r in lista_m if r["tipo"] not in ("proteina", "agua", "cap") for a in _pesados(r)] + \
            [a for a in nuevos if a.get("elemento") not in ("H", "D")]
        for r in suyos:
            movidos = [dict(a, x=x, y=y, z=z, cadena=letra, cadena_pdb=letra)
                       for a in r["atomos"] for x, y, z in [_mover(h, a)]]
            pes = [a for a in movidos if a.get("elemento") not in ("H", "D")]
            if r["tipo"] not in ("proteina", "cap") and pes and any(
                    b["resn"] == r["resn"] and abs(b["x"] - pes[0]["x"]) < 1 and su.distancia(pes[0], b) < 1.0
                    for b in otros_lig):
                continue  # en un eje de simetría: su copia es él mismo (un EDO entre A y su copia en 1GK8)
            atomos += movidos
            puestos.append(r)
        # Y sus aguas del cristal (a < 4 Å de la cadena): la copia con la misma hidratación (sin ellas, en 5VWV
        # rehecho por su simetría, los tautómeros de las His de la copia salían otros y las aguas enterradas, solo de
        # una). Fuera las que caen sobre algo que ya está (un agua en el eje de simetría es la misma)
        cerca = (fijos + [a for r in lista_m if r["tipo"] == "agua" for a in _pesados(r)] + nuevos
                 + [a for a in atomos if a.get("elemento") not in ("H", "D")])
        if agua_de is None:  # una vez: la cadena de cada agua (1GK8, 4909 aguas: 1 min 50 s buscándola en cada copia)
            agua_de = _cadenas_de([r for r in lista_m if r["tipo"] == "agua"], prot_m)
        aguas = 0
        for r in lista_m:
            if r["tipo"] != "agua" or agua_de.get(r["clave"]) != cm:
                continue
            movidos = [dict(a, x=x, y=y, z=z, cadena=letra, cadena_pdb=letra)
                       for a in r["atomos"] for x, y, z in [_mover(h, a)]]
            o = [a for a in movidos if a.get("elemento") not in ("H", "D")]
            if o and not any(su.distancia(o[0], b) < DISTANCIA_AGUA for b in cerca if abs(o[0]["x"] - b["x"]) < 3):
                atomos += movidos
                cerca += o
                aguas += 1
        malos = choques([a for a in atomos if a.get("elemento") not in ("H", "D")], fijos + nuevos)
        # Las cadenas laterales de la interfaz que chocan: las dos cadenas llevan los rotámeros que el modelo tiene
        # solo (AlphaFold predijo un monómero). Si el residuo es el mismo en la plantilla, el rotámero de su copia
        # (la interfaz de la plantilla no choca)
        nueva = {}
        for a in atomos:
            nueva.setdefault((a["resi"], a["icode"]), []).append(a)
        plantilla_de = {(letra, rm[j]["resi"], rm[j]["icode"]): rt[i] for i, j in pares}
        por_clave_m_todo = {r["clave"]: r for r in lista_m}
        for q in parejas:
            ref = {r["clave"]: r for r in copias_t[q["plantilla"]]}
            for kt, km in q["pares"].items():
                r = por_clave_m_todo[km]
                plantilla_de[(r["cadena"], r["resi"], r["icode"])] = ref[kt]
        cambiadas = {}
        for _, a, b in malos:
            for x in (a, b):
                clave = (x["cadena"], x["resi"], x["icode"])
                rt_x = plantilla_de.get(clave)
                if x["nombre"] in CADENA_PRINCIPAL or not rt_x or clave in cambiadas:
                    continue
                destino_x = nueva.get((x["resi"], x["icode"])) if x["cadena"] == letra else \
                    por_clave_m_todo.get(su.clave_res(x["cadena"], x["resi"], x["icode"]), {}).get("atomos")
                if destino_x and fuente.MISMO.get(rt_x["resn"], rt_x["resn"]) == fuente.MISMO.get(
                        x["resn"], x["resn"]) and copiar_rotamero(destino_x, rt_x):
                    cambiadas[clave] = f"{x['resn']} {su.clave_res(*clave)}"
        if cambiadas:
            malos = choques([a for a in atomos if a.get("elemento") not in ("H", "D")], fijos + nuevos)
        malos.sort(key=lambda x: x[0])
        copias.append({"cadena": letra, "de": cm, "copia": etiqueta, "plantilla": nombre_t, "ensamblaje": elegido,
                       "rmsd": round(rmsd, 2), "rmsd_cadena": round(rmsd_ref, 2), "ca": len(ca),
                       "nucleo": len(nucleo), "rmsd_todos": round(rmsd_todos, 2),
                       "aparte": {"tramos": fuente.tramos_claves(lejos, 8), "n": len(lejos),
                                  "max": round(max([desvio[k] for k in lejos] or [0.0]), 1)},
                       "ligandos": [f"{r['resn']} {r['clave']}" for r in puestos if r["tipo"] not in ("proteina",
                                                                                                     "cap")],
                       "aguas": aguas,
                       "laterales": sorted(cambiadas.values()), "n_choques": len(malos),
                       "choques": [(round(d, 2), f"{a['resn']} {su.clave_res(letra, a['resi'], a['icode'])} "
                                                 f"{a['nombre']}",
                                    f"{b['resn']} {su.clave_res(b['cadena'], b['resi'], b['icode'])} {b['nombre']}")
                                   for d, a, b in malos[:20]]})
        nuevos += atomos
    return {"copias": copias, "omitidas": omitidas, "atomos": nuevos, "ensamblaje": elegido, "oligomero": olig}


def colocar(modelo, plantillas, pedidos):
    """
    modelo: átomos (su.leer_pdb). plantillas: {plantilla: ruta}. pedidos: leer_pedidos.
    -> {"colocados": [...], "omitidos": [{"resn", "plantilla", "motivo"}], "atomos": [átomos nuevos]}. ValueError si
    una plantilla no tiene el ligando pedido
    """
    lista_m = su.residuos(modelo)
    prot_m = _proteina(lista_m)
    if not prot_m:
        raise ValueError("the model has no protein: there is nothing to superpose the binding sites on")
    por_clave_m = {r["clave"]: r for r in lista_m}
    fijos = [a for r in lista_m if r["tipo"] != "agua" for a in _pesados(r)]
    ocupados = {}
    for r in lista_m:
        ocupados.setdefault(r["cadena"], set()).add(r["resi"])
    cadena_pdb = {r["cadena"]: r["atomos"][0].get("cadena_pdb", r["cadena"]) for r in lista_m}
    colocados, omitidos, nuevos = [], [], []
    # Lo que ya han puesto los grupos anteriores (otra plantilla, u otra copia de una homóloga lejana, con su propia
    # superposición): las cadenas laterales que cambiaron (no las vuelve a girar otro grupo: sus distancias y choques
    # ya se midieron así) y los ligandos (otro en el mismo sitio sería un duplicado)
    puestos = {}     # residuo del modelo -> {"motivo", "ligando": "SF4 B:705", "plantilla"}
    ya_puestos = []  # (centro, "SF4 B:705", plantilla)

    for plantilla in dict.fromkeys(p for _, p, _ in pedidos):
        lista_t = su.residuos(su.leer_pdb(plantillas[plantilla]))
        prot_t = _proteina(lista_t)
        nombre_t = plantilla if es_codigo(plantilla) else os.path.basename(plantilla)
        por_t = {}
        for a in emparejar_cadenas(prot_m, prot_t, copias=True):
            por_t.setdefault(a["plantilla"], []).append(a)
        por_clave_t = {r["clave"]: r for r in lista_t}
        cadena_de_t = {r["clave"]: c for c, rs in prot_t.items() for r in rs}
        # Las copias pedidas de esta plantilla, con su sitio y la cadena que lo hace
        grupos = {}
        locales = {}

        def parejas_locales(ct):
            """Las cadenas del modelo que se parecen a ct de la plantilla por un alineamiento local (una homóloga
            lejana o con otros dominios: la ferredoxina de una hidrogenasa frente a la de un CutD)"""
            if ct not in locales:
                locales[ct] = []
                for cm, rs_m in prot_m.items():
                    pares, iguales, n = alinear_local_cadenas(prot_t[ct], rs_m)
                    if n >= MIN_LOCAL and iguales >= IDENTIDAD_MINIMA * n:
                        locales[ct].append({"plantilla": ct, "cadena": cm, "pares": pares, "iguales": iguales,
                                            "alineados": n, "identidad": round(iguales / n, 3), "local": True})
            return locales[ct]
        for resn, _, cadena in [p for p in pedidos if p[1] == plantilla]:
            cadena, numero = (cadena.split(":", 1) + [None])[:2] if cadena else (None, None)
            copias = [r for r in lista_t if r["resn"] == resn and r["tipo"] != "proteina"
                      and (cadena is None or r["cadena"] == cadena)
                      and (numero is None or r["clave"] == f"{cadena}:{numero}")]
            if not copias:
                hay = sorted({r["resn"] for r in lista_t if r["tipo"] not in ("proteina", "agua")})
                donde = f" {cadena}:{numero}" if numero else (f" in chain {cadena}" if cadena else "")
                raise ValueError(f"{nombre_t} has no {resn}{donde} (it has {', '.join(hay) or 'no ligands'})")
            for copia in copias:
                claves = sitio(copia, prot_t)
                if not claves:
                    omitidos.append({"resn": resn, "plantilla": nombre_t, "copia": copia["clave"],
                                     "motivo": "no protein residue near it in the template"})
                    continue
                cuentas = {}
                for k in claves:
                    cuentas[cadena_de_t[k]] = cuentas.get(cadena_de_t[k], 0) + 1
                ct = max(cuentas, key=lambda c: (cuentas[c], c == copia["cadena"]))
                ks = [k for k in claves if cadena_de_t[k] == ct]
                minimo = max(MIN_RESIDUOS, SITIO_ALINEADO * len(ks))
                # La pareja global (la misma proteína) si alinea el sitio de esta copia; si no, la local
                parejas = [a for a in por_t.get(ct, []) if sum(1 for k in ks if k in a["pares"]) >= minimo] or \
                    [a for a in parejas_locales(ct) if sum(1 for k in ks if k in a["pares"]) >= minimo]
                if not parejas:
                    omitidos.append({"resn": resn, "plantilla": nombre_t, "copia": copia["clave"],
                                     "motivo": f"its site, in chain {ct} of {nombre_t}, does not align with any chain "
                                               "of the model"})
                    continue
                for a in parejas:  # en cada cadena del modelo que es esa (las dos copias de un homodímero)
                    # de la misma proteína, todas las copias de la cadena juntas (guardan su geometría entre ellas);
                    # de una homóloga lejana, cada una por su sitio (lo que el review evaluó y propone)
                    clave = (ct, a["cadena"], copia["clave"] if a.get("local") else None)
                    grupos.setdefault(clave, (a, []))[1].append((copia, ks))
        # Una superposición por pareja de cadenas: la cadena principal de todos sus sitios (los residuos de la cadena
        # que hace el sitio: con varias copias en el modelo, los de otra cadena no se saben emparejar)
        for (ct, cm, _), (pareja, copias) in grupos.items():
            claves = list(dict.fromkeys(k for _, ks in copias for k in ks))
            por_residuo, emparejados = {}, []
            for k in claves:
                km = pareja["pares"].get(k)
                if not km:
                    continue
                rt, rm = por_clave_t[k], por_clave_m[km]
                emparejados.append(k)
                for nombre in ATOMOS_SITIO:
                    a, b = su.atomo(rt, nombre), su.atomo(rm, nombre)
                    if a and b:
                        por_residuo.setdefault(k, []).append(((a["x"], a["y"], a["z"]), (b["x"], b["y"], b["z"])))
            if len(emparejados) < MIN_RESIDUOS:
                for copia, _ in copias:
                    omitidos.append({"resn": copia["resn"], "plantilla": nombre_t, "copia": copia["clave"],
                                     "motivo": f"only {len(emparejados)} of its {len(claves)} site residues align "
                                               f"with the model (chain {ct} of the template and {cm} of the model: "
                                               f"{100 * pareja['identidad']:.0f}% identity over "
                                               f"{pareja['alineados']} aligned residues)"})
                continue
            r, t, rmsd, nucleo = superponer_nucleo(por_residuo, RMSD_NUCLEO, NUCLEO, MIN_RESIDUOS)
            moviles = [a for k in por_residuo for a, _ in por_residuo[k]]
            rmsd_todos = fuente.superponer(moviles, [b for k in por_residuo for _, b in por_residuo[k]])[2]

            def mover(a):
                return tuple(sum(r[i][j] * (a["x"], a["y"], a["z"])[j] for j in range(3)) + t[i] for i in range(3))
            puestas = []
            for copia, ks in copias:
                numero = _numero_libre(cm, copia["resi"], ocupados)
                atomos = []
                for a in _pesados(copia):
                    x, y, z = mover(a)
                    atomos.append({"registro": "HETATM", "nombre": a["nombre"], "alt": "", "resn": copia["resn"],
                                   "cadena": cm, "cadena_pdb": cadena_pdb.get(cm, cm), "resi": numero,
                                   "icode": "", "x": x, "y": y, "z": z, "occ": 1.0, "b": a.get("b") or 0.0,
                                   "elemento": a["elemento"]})
                # ¿Ya está en el modelo? (un ligando con el mismo nombre en el mismo sitio)
                centro = [sum(a[e] for a in atomos) / len(atomos) for e in ("x", "y", "z")]
                ya = [x["clave"] for x in lista_m if x["resn"] == copia["resn"] and _pesados(x) and fuente.distancia_atomo(
                    {e: sum(a[e] for a in _pesados(x)) / len(_pesados(x)) for e in ("x", "y", "z")}, centro) < 2.0]
                if ya:
                    omitidos.append({"resn": copia["resn"], "plantilla": nombre_t, "copia": copia["clave"],
                                     "motivo": f"the model already has it there ({ya[0]})"})
                    ocupados[cm].discard(numero)
                    continue
                # ¿Lo ha puesto ya otro pedido? (el mismo sitio desde dos plantillas)
                antes = [(lig, pl) for c0, lig, pl in ya_puestos if fuente.distancia_atomo(dict(zip("xyz", c0)), centro) < 2.0]
                if antes:
                    omitidos.append({"resn": copia["resn"], "plantilla": nombre_t, "copia": copia["clave"],
                                     "motivo": f"{antes[0][0]} from {antes[0][1]} is already there (another request "
                                               "of --transplant)"})
                    ocupados[cm].discard(numero)
                    continue
                ya_puestos.append((tuple(centro), f"{copia['resn']} {su.clave_res(cm, numero)}", nombre_t))
                puestas.append((copia, ks, numero, atomos))
            # Una cadena lateral del modelo que choca con el ligando y es el mismo aminoácido en la plantilla: la de la
            # plantilla (compatible con el ligando, por construcción), movida con la misma superposición. Una His de
            # AlphaFold metida en el sitio de la adenina no la arregla una minimización
            de_modelo = {km: kt for kt, km in pareja["pares"].items()}
            de_plantilla = pareja["pares"]
            laterales = {}
            de_otro = {}  # dadores que ya puso otro grupo: no se tocan, pero se mide si llegan a este metal

            def lateral(km, kt, copia, motivo):
                if not km or not kt or km in laterales or km in de_otro:
                    return
                rm, rt = por_clave_m[km], por_clave_t[kt]
                if fuente.MISMO.get(rm["resn"], rm["resn"]) == fuente.MISMO.get(rt["resn"], rt["resn"]):
                    if km not in puestos:
                        laterales[km] = (rm, rt, copia["clave"], motivo)
                    elif motivo == "metal":
                        de_otro[km] = (rm, rt, copia["clave"], motivo)
            # Primero lo que une un metal o un cluster en la plantilla (su rotámero va con él), de todas las copias, y
            # después lo que choca: con dos clusters cerca, una Cys que choca con uno y une el otro es del que une
            for copia, _, _, atomos in puestas:
                metales = [a for a in _pesados(copia) if _es_metal(a)]
                for rs in prot_t.values():
                    for rt in rs:
                        if any(b["nombre"] not in CADENA_PRINCIPAL and b.get("elemento") in ("N", "O", "S")
                               and su.distancia(a, b) <= su.CORTE_METAL for a in metales for b in rt["atomos"]):
                            lateral(de_plantilla.get(rt["clave"]), rt["clave"], copia, "metal")
            for copia, _, _, atomos in puestas:
                for _, _, b in choques(atomos, fijos):
                    km = su.clave_res(b["cadena"], b["resi"], b["icode"])
                    if b["nombre"] not in CADENA_PRINCIPAL:
                        lateral(km, de_modelo.get(km), copia, "choque")
            for km, (rm, rt, _, _) in laterales.items():
                copiar_rotamero(rm["atomos"], rt)
            # Los metales sobre lo que los une en el modelo: con la cadena principal superpuesta, un sitio a 1-2 Å de
            # RMSD deja las Cys a 1,5-4 Å de su Fe (MCPB.py no las vería enlazadas). Se giran las Cys hacia donde las
            # tiene la plantilla y se vuelven a superponer los ligandos sobre sus dadores
            ajuste = ajustar_a_dadores(puestas, laterales, r, t)
            ligando_de = {copia["clave"]: f"{copia['resn']} {su.clave_res(cm, numero)}"
                          for copia, _, numero, _ in puestas}
            # Un metal que en la plantilla no tiene ligando, con la Cys de su motivo cerca: esa Cys hacia él
            usados = {km for km, x in laterales.items() if x[3] == "metal"} | set(de_otro) | {
                km for km, x in puestos.items() if x["motivo"] == "metal"}
            completados = completar_coordinacion(puestas, lista_t, prot_t, de_plantilla, por_clave_m, usados)
            for x in completados:
                puestos[x["clave"]] = {"motivo": "metal", "ligando": ligando_de[x["copia"]], "plantilla": nombre_t}
            for km, (_, _, de, motivo) in laterales.items():
                puestos[km] = {"motivo": motivo, "ligando": ligando_de[de], "plantilla": nombre_t}
            for copia, ks, numero, atomos in puestas:
                cadena = cm
                # Los enlaces metal-dador de la plantilla (de lo que lo une): en el modelo no son choques, pero si
                # no miden lo mismo que allí, la cadena principal del modelo no es la de la plantilla en ese sitio
                originales = {a["nombre"]: a for a in _pesados(copia) if _es_metal(a)}
                enlaces_metal = []
                for km, (rm, rt, de, motivo) in list(laterales.items()) + list(de_otro.items()):
                    if de != copia["clave"] or motivo != "metal":
                        continue
                    for bt in rt["atomos"]:
                        bm = su.atomo(rm, bt["nombre"])
                        if bm and bt["nombre"] not in CADENA_PRINCIPAL and bt.get("elemento") in ("N", "O", "S"):
                            for a in atomos:
                                if a["nombre"] in originales:
                                    d_t = su.distancia(originales[a["nombre"]], bt)
                                    if d_t <= su.CORTE_METAL:
                                        enlaces_metal.append((a, bm, d_t, su.distancia(a, bm), km))
                de_metal = {(id(a), id(b)) for a, b, _, _, _ in enlaces_metal}
                # Dadores que otro grupo ya giró hacia su metal: las plantillas no se ponen de acuerdo (su aviso, no
                # el de un sitio sin formar)
                conflictos = [dict(puestos[km], clave=km) for km, (_, _, de, _) in de_otro.items()
                              if de == copia["clave"] and puestos[km]["motivo"] == "metal"]
                enlaces_metal = [e for e in enlaces_metal if e[4] not in {y["clave"] for y in conflictos}]
                distintas = [{"metal": a["nombre"], "dador": f"{b['resn']} {km} {b['nombre']}", "modelo": round(dm, 2),
                              "plantilla": round(dt, 2)} for a, b, dt, dm, km in enlaces_metal
                             if abs(dm - dt) > su.TOLERANCIA_METAL and dm <= su.CORTE_METAL]
                # Los que no llegan: MCPB.py (y el review) solo unen lo que está a menos de CORTE_METAL
                lejos = [{"metal": a["nombre"], "dador": f"{b['resn']} {km} {b['nombre']}", "clave": km,
                          "modelo": round(dm, 2), "plantilla": round(dt, 2)} for a, b, dt, dm, km in enlaces_metal
                         if dm > su.CORTE_METAL]
                suyos = [x for x in choques(atomos, fijos + nuevos) if (id(x[1]), id(x[2])) not in de_metal]
                # Un puente de H de la plantilla que sale corto sobre la cadena principal del modelo no es un choque
                # (si no baja de CHOQUE_POLAR): antes "clashes with the model" en un ligando a 0,04 Å de su sitio
                lista_choques, cortos = [], []
                for d, a, b in suyos:
                    kb = su.clave_res(b["cadena"], b["resi"], b["icode"])
                    d_t = puente_en_plantilla(copia, a, por_clave_t.get(de_modelo.get(kb)), b)
                    par = (round(d, 2), a["nombre"], f"{b['resn']} {kb} {b['nombre']}")
                    par += (round(d_t, 2),) if d_t is not None else ()
                    (cortos if d_t is not None and d >= CHOQUE_POLAR else lista_choques).append(par)
                lista_choques.sort()
                cortos.sort()
                cambiadas = []
                for km, (rm, rt, de, motivo) in laterales.items():
                    if de != copia["clave"]:
                        continue
                    # La cadena lateral nueva, frente al resto del modelo (sin ella ni sus vecinos de cadena)
                    lateral = [a for a in rm["atomos"] if a["nombre"] not in CADENA_PRINCIPAL
                               and a.get("elemento") not in ("H", "D")]
                    resto = [b for b in fijos if b["cadena"] != rm["cadena"] or abs(b["resi"] - rm["resi"]) > 1]
                    malos = choques(lateral, resto)
                    cambiadas.append({"clave": km, "resn": rm["resn"], "de": rt["clave"], "motivo": motivo,
                                      "choque": round(min(d for d, _, _ in malos), 2) if malos else None})
                k_t = [k for k in ks if k in emparejados]
                iguales_k = sum(1 for k in k_t if fuente.MISMO.get(por_clave_t[k]["resn"], por_clave_t[k]["resn"])
                                == fuente.MISMO.get(por_clave_m[pareja["pares"][k]]["resn"],
                                                    por_clave_m[pareja["pares"][k]]["resn"]))
                colocados.append({
                    "resn": copia["resn"], "plantilla": nombre_t, "copia": copia["clave"],
                    "clave": su.clave_res(cadena, numero), "atomos": len(atomos), "cadena_plantilla": ct,
                    "identidad_cadena": pareja["identidad"], "sitio": len(ks), "emparejados": len(k_t),
                    "iguales": iguales_k, "rmsd": round(rmsd, 2), "atomos_superpuestos": len(moviles),
                    "residuos_superpuestos": len(emparejados), "nucleo": len(nucleo),
                    "rmsd_todos": round(rmsd_todos, 2), "local": bool(pareja.get("local")), "ajuste": ajuste,
                    "choques": lista_choques[:20],
                    "n_choques": len(lista_choques), "cortos": cortos[:20], "laterales": cambiadas,
                    "metal_distintas": distintas,
                    "metal_lejos": lejos, "conflictos": conflictos,
                    "completados": [x for x in completados if x["copia"] == copia["clave"]]})
                nuevos += atomos
    return {"colocados": colocados, "omitidos": omitidos, "atomos": nuevos}


def texto(colocados, omitidos, nombre_modelo="the model", oligo=None):
    """Las líneas de REMARK 999 transplant (y de lo que dice el portal): qué se hizo, cada copia y los avisos"""
    copias = (oligo or {}).get("copias") or []
    partes = [f"chain {x['cadena']} (a copy of {x['de']}, from {x['plantilla']})" for x in copias]
    partes += list(dict.fromkeys(f"{x['resn']} from {x['plantilla']}" for x in colocados))
    if not partes:
        lineas = ["nothing was added (see below)"]
    else:
        texto_ = (f"the model {nombre_modelo} completed from other structures (makep system review --transplant): "
                  f"{', '.join(partes)}.")
        if copias:
            texto_ += (" Each new chain is a copy of a chain of the model (all its atoms, with its confidence, and the "
                       "ligands bound to it" + (" and its crystal waters" if any(x.get("aguas") for x in copias)
                                                else "") + "), placed where that chain has another copy in the biological assembly of "
                       "the template: the template is superposed on the chain of the model (aligned CA), and the chain "
                       "of the model on the other copy.")
        if colocados:
            laterales = any(x.get("laterales") for x in colocados)
            texto_ += (" Each ligand is copied after superposing the backbone (N, CA, C, O, CB) of its binding-site "
                       f"residues (protein within {CORTE_SITIO:g} Å) in the template onto the same residues of the "
                       "model, found by aligning the sequences. Heavy atoms only (makep adds the H)."
                       + (" The side chains that bind a metal of the ligand in the template, or that clash with the "
                          "ligand, take the rotamer of the template when they are the same amino acid." if laterales
                          else ""))
        if copias and any(x.get("laterales") for x in copias):
            texto_ += (" Side chains at the interface that clash take the rotamer of the template when they are the "
                       "same amino acid.")
        texto_ += (" The rest of the model is not changed" if any(x.get("laterales") for x in colocados + copias)
                   else " The model itself is not changed")
        lineas = [texto_]
    for x in copias:
        lineas.append(f"chain {x['cadena']}: chain {x['de']} of the model placed as {x['copia']} of the biological "
                      f"assembly {x['ensamblaje'] or '-'} of {x['plantilla']}"
                      + (f" ({oligo['oligomero']})" if oligo.get("oligomero") else "")
                      + f": chain {x['de']} fits the template with RMSD {x['rmsd_cadena']:.2f} Å over "
                      + (f"{x['ca']} CA" if x.get("nucleo", x["ca"]) == x["ca"] else
                         f"its core of {x['nucleo']} of {x['ca']} CA ({x['rmsd_todos']:.2f} Å over all)")
                      + (f". With its ligands: {', '.join(x['ligandos'])}" if x["ligandos"] else "")
                      + (f". With its {fuente.plural(x['aguas'], 'crystal water')}" if x.get("aguas") else ""))
        aparte = x.get("aparte") or {}
        if aparte.get("n", 0) >= CADENA_APARTE:
            lineas.append(f"{AVISO}chain {x['de']} of the model is not like the template in {aparte['n']} residues "
                          f"({aparte['tramos']}: up to {aparte['max']:.1f} Å from the template, with the rest "
                          f"superposed). Chain {x['cadena']} is placed with the rest. If those residues are at the "
                          "interface, it is not where the template has it: look at it (another conformation, or a "
                          "model that is off there)")
        if x.get("laterales"):
            lineas.append(f"side chains at the interface of chain {x['cadena']} taken from {x['plantilla']} (they "
                          f"clashed, and they are the same amino acid): {', '.join(x['laterales'])}")
        if x["n_choques"]:
            peores = ", ".join(f"{a} - {b} {d:.1f} Å" for d, a, b in x["choques"][:3])
            if x["n_choques"] >= CHOQUES_MUCHOS:
                lineas.append(f"{AVISO}chain {x['cadena']} overlaps the rest of the model: {x['n_choques']} pairs of "
                              f"atoms closer than {CHOQUE:g} Å ({peores}). The other chains of the model are not "
                              "where the template has them, or the template is not the oligomer of this model: look "
                              "at it")
            else:
                lineas.append(f"chain {x['cadena']}: {x['n_choques']} pair{'s' if x['n_choques'] != 1 else ''} of "
                              f"atoms closer than {CHOQUE:g} Å to the rest of the model ({peores}): a minimization "
                              "fixes them")
    for x in (oligo or {}).get("omitidas") or []:
        lineas.append(f"copy {x['copia']} of the biological assembly not added: {x['motivo']}")
    if oligo and not copias and not (oligo.get("omitidas")):
        lineas.append("the model already has every copy of the biological assembly of the template")
    for x in colocados:
        lineas.append(f"{x['resn']} {x['clave']} from {x['plantilla']} {x['copia']} (template chain "
                      f"{x['cadena_plantilla']}, {100 * x['identidad_cadena']:.0f}% identity): site of {x['sitio']} "
                      f"residues, {x['emparejados']} in the model ({x['iguales']} the same amino acid). "
                      + texto_rmsd(x) + f". {x['atomos']} atoms")
        for motivo, que in (("metal", "they bind its metal in the template"),
                            ("choque", "they clashed with it in the model")):
            ls = [y for y in x.get("laterales") or [] if y["motivo"] == motivo]
            if ls:
                residuos = ", ".join(y["resn"] + " " + y["clave"] for y in ls)
                lineas.append(f"side chains of {residuos} taken from "
                              f"{x['plantilla']} ({que}, and they are the same amino acid): the rotamer of the "
                              "template, on the backbone of the model")
            for y in ls:
                if y["choque"] is not None:
                    lineas.append(f"{AVISO}the side chain of {y['resn']} {y['clave']} taken from {x['plantilla']} is "
                                  f"{y['choque']:.1f} Å from another atom of the model: look at it")
        if x.get("metal_distintas"):
            ds = ", ".join(f"{y['metal']} - {y['dador']} {y['modelo']:.2f} Å ({y['plantilla']:.2f} Å in "
                           f"{x['plantilla']})" for y in x["metal_distintas"])
            lineas.append(f"{AVISO}{x['resn']} {x['clave']}: bonds to its metal unlike the ones of the template "
                          f"(the backbone of the model is not the one of the template there): {ds}. With [metals] "
                          f"{x['clave']} = mcpb relax (review.txt, METALS) they are optimized before MCPB.py")
        if x.get("metal_lejos"):
            ds = ", ".join(f"{y['metal']} - {y['dador']} {y['modelo']:.2f} Å ({y['plantilla']:.2f} Å in "
                           f"{x['plantilla']})" for y in x["metal_lejos"])
            claves = list(dict.fromkeys(y["clave"] for y in x["metal_lejos"]))
            lineas.append(f"{AVISO}{x['resn']} {x['clave']}: {', '.join(claves)} "
                          f"{'binds' if len(claves) == 1 else 'bind'} it in the template but cannot reach it here "
                          f"({ds}): MCPB.py and the review only bind what is closer than {su.CORTE_METAL:g} Å, so "
                          f"{'it is' if len(claves) == 1 else 'they are'} left out of the site. The backbone of the "
                          "model does not let them reach it (the site is not formed in the model): better start from "
                          "a model where it is (for example the AlphaFold model of this chain) before adding it")
        for y in x.get("completados") or []:
            linea = (f"{x['resn']} {x['clave']}: {y['metal']} has no ligand in {x['plantilla']} (its {y['cys_t']} is "
                     f"{y['d_t']:.1f} Å away, a Cys placed badly there): {y['resn']} {y['clave']}, the same position "
                     "here, turned to it")
            if y["modelo"] <= su.CORTE_METAL:
                lineas.append(f"{linea} ({y['modelo']:.2f} Å)")
            else:
                lineas.append(f"{AVISO}{linea}, but it cannot reach it ({y['modelo']:.2f} Å, MCPB.py binds up to "
                              f"{su.CORTE_METAL:g} Å): that Fe is left without a ligand. Better a template where every "
                              "Fe has its Cys")
        for y in x.get("conflictos") or []:
            lineas.append(f"{AVISO}{x['resn']} {x['clave']}: {y['clave']} binds it in {x['plantilla']}, but it was "
                          f"already turned to {y['ligando']} (from {y['plantilla']}): left like that. The templates do "
                          "not agree on what it binds: look at it, or add the two from the same structure")
        if x["n_choques"]:
            peores = ", ".join(_par(c, x["plantilla"]) for c in x["choques"][:3])
            lineas.append(f"{AVISO}{x['resn']} {x['clave']} (from {x['plantilla']}) clashes with the model: "
                          f"{x['n_choques']} pair{'s' if x['n_choques'] != 1 else ''} of atoms closer than "
                          f"{CHOQUE:g} Å ({CHOQUE_METAL:g} Å for a metal, {CHOQUE_POLAR:.1f} Å for a hydrogen bond of "
                          f"the template): {peores}. A minimization fixes small ones. Large ones mean that the site "
                          "of the model is not the one of the template (open, closed, another rotamer): look at it")
        cortos = x.get("cortos") or []
        if cortos:
            uno = len(cortos) == 1
            lineas.append(f"{x['resn']} {x['clave']} (from {x['plantilla']}): {len(cortos)} hydrogen "
                          f"bond{'' if uno else 's'} of the template come{'s' if uno else ''} out short in the model, "
                          f"whose backbone is not exactly that of the template: "
                          f"{', '.join(_par(c, x['plantilla']) for c in cortos[:3])}. Not a clash (two N or O at "
                          f"{CHOQUE_POLAR:.1f} Å or more): the minimization lengthens {'it' if uno else 'them'}")
        # el núcleo se recorta hasta 2 Å: con su RMSD el aviso solo saltaba entre 1,5 y 2. También si deja fuera más de
        # una quinta parte del sitio (en la CutD con 8A6T, 1,71 Å en 18 de 22 residuos y 3,22 en todos)
        nucleo = x.get("nucleo") or x["residuos_superpuestos"]
        if x["rmsd"] > RMSD_ALTO or nucleo < NUCLEO_SITIO * x["residuos_superpuestos"] \
                or x["iguales"] < IGUALES_POCOS * max(1, x["emparejados"]):
            lineas.append(f"{AVISO}{x['resn']} {x['clave']} (from {x['plantilla']}): the site of the template is not "
                          f"like the one of the model ({texto_rmsd(x)}, {x['iguales']} of {x['emparejados']} "
                          "residues the same amino acid): the copied position is only a guess")
    for x in omitidos:
        lineas.append(f"{x['resn']} {x['copia']} of {x['plantilla']} not placed: {x['motivo']}")
    return lineas


_NO_CABECERA = ("ATOM", "HETATM", "ANISOU", "TER", "END", "ENDMDL", "MODEL", "CONECT", "MASTER", "SIGATM", "SIGUIJ")


def linea_atomo(a, serial):
    """Línea ATOM/HETATM con ocupación, factor B (en un modelo predicho, su confianza) y elemento. El número del
    residuo en hybrid-36 si no cabe en 4 columnas, como lo lee sistema_utils.leer_pdb (antes el 10004 con 5 cifras: las
    coordenadas se movían y el review perdía la proteína del _transplant.pdb)"""
    return su.linea_atomo("ATOM" if a.get("registro") == "ATOM" else "HETATM", serial, a["nombre"], a["resn"],
                          a.get("cadena_pdb") or a["cadena"][:1], a["resi"], a.get("icode"), a["x"], a["y"], a["z"],
                          a.get("elemento") or a["nombre"][:1], occ=a.get("occ", 1.0), b=a.get("b") or 0.0,
                          alt=a.get("alt"))


# Registros de la cabecera que son de una cadena (y la columna de la cadena): las copias nuevas llevan los mismos, así
# el review sabe qué son (su UniProt, su secuencia) como la cadena de la que salen
_DE_CADENA = {"DBREF ": 12, "DBREF1": 12, "DBREF2": 12, "SEQADV": 16, "SEQRES": 11}


def cabecera_copias(cabecera, copias):
    """La cabecera con los DBREF/SEQRES/SEQADV de cada cadena copiada repetidos para la copia (detrás de los de su
    tipo)"""
    if not copias:
        return cabecera
    res = list(cabecera)
    for registro, col in _DE_CADENA.items():
        suyas = [i for i, ln in enumerate(res) if ln.startswith(registro)]
        if not suyas:
            continue
        nuevas = [ln[:col] + x["cadena"] + ln[col + 1:] for x in copias for i in suyas
                  for ln in [res[i]] if len(ln) > col and ln[col] == x["de"]]
        res[suyas[-1] + 1:suyas[-1] + 1] = nuevas
    return res


def escribir(ruta_modelo, modelo, res, salida):
    """<modelo>_transplant.pdb: la cabecera del modelo (si es un PDB: el review sigue sabiendo que es un modelo de
    AlphaFold, su UniProt...), las líneas de MARCA, los átomos del modelo y los ligandos nuevos"""
    cabecera = []
    if not su.es_cif(ruta_modelo):
        with open(ruta_modelo, errors="replace") as f:
            for linea in f:
                if linea.startswith("ENDMDL"):
                    break
                if not linea.startswith(_NO_CABECERA):
                    cabecera.append(linea if linea.endswith("\n") else linea + "\n")
        cabecera = cabecera_copias(cabecera, res.get("copias") or [])
    with open(salida, "w") as f:
        f.writelines(cabecera)
        for x in res["lineas"]:  # en ASCII, como review.txt (un vi sin UTF-8 enseñaba la Å como basura)
            f.write(f"{MARCA} {fuente.a_ascii(x)}\n")
        serial, anterior = 0, None
        for a in modelo:
            if anterior is not None and a["cadena"] != anterior:
                f.write("TER\n")
            serial += 1
            f.write(linea_atomo(a, serial))
            anterior = a["cadena"]
        f.write("TER\n")
        anterior = None
        for a in res["atomos"]:
            if anterior is not None and (a["cadena"], a["resi"]) != anterior:
                f.write("TER\n")
            serial += 1
            f.write(linea_atomo(a, serial))
            anterior = (a["cadena"], a["resi"])
        if res["atomos"]:
            f.write("TER\n")
        f.write("END\n")


def info_de(ruta):
    """El .json de un <modelo>_transplant.pdb (lo que se pidió y lo que se colocó) o None"""
    try:
        with open(os.path.splitext(ruta)[0] + ".json") as f:
            return json.load(f)
    except (OSError, ValueError):
        return None


def resumen(info):
    """'chain B (a copy of A) and SF4 A:301 and SAM A:302 from 8FSI' (de info_de)"""
    por_plantilla = {}
    for x in (info or {}).get("copias") or []:
        por_plantilla.setdefault(x["plantilla"], []).append(f"chain {x['cadena']} (a copy of {x['de']})")
    for x in (info or {}).get("colocados") or []:
        por_plantilla.setdefault(x["plantilla"], []).append(f"{x['resn']} {x['clave']}")
    return ", ".join(" and ".join(v) + f" from {p}" for p, v in por_plantilla.items())


def lineas_de(ruta):
    """Las líneas de MARCA de un PDB (las lee el review para su sección STARTING STRUCTURE)"""
    try:
        with open(ruta, errors="replace") as f:
            return [ln[len(MARCA):].strip() for ln in f if ln.startswith(MARCA)]
    except OSError:
        return []


def hecho(salida, ruta_modelo, pedidos, plantillas, conjunto=None):
    """¿Ya está <modelo>_transplant.pdb con estos pedidos, este modelo (y el mismo del conjunto de RMN) y estas
    plantillas? (entonces no se rehace: pudo retocarse a mano). plantillas None: sin mirarlas (falta bajar una)"""
    try:
        with open(os.path.splitext(salida)[0] + ".json") as f:
            antes = json.load(f)
    except (OSError, ValueError):
        return False
    return (os.path.exists(salida) and antes.get("pedidos") == [list(p) for p in pedidos]
            and antes.get("sha256_modelo") == sha256(ruta_modelo)
            and (plantillas is None or antes.get("plantillas") == {p: sha256(r) for p, r in plantillas.items()})
            and (antes.get("conjunto") or {}).get("usado") == (conjunto or {}).get("usado"))


def renombrar(modelo, nuevos):
    """
    Los nombres de los residuos del modelo como dice lo que se ha colocado (el _transplant.pdb es la estructura sobre
    la que trabaja el review, y así dice lo mismo que system.conf): uno que une un metal toma el estado que eso implica
    (su.estado_coordinado: Cys -> CYM, His por ND1 -> HIE, por NE2 -> HID), y un CYX sin otro SG a menos de 2,5 Å pasa a
    CYS (su disulfuro era el de un modelo hecho sin el cluster: B:858-B:892 en un modelo de CutD).
    -> [{"clave", "de", "a", "por"}]
    """
    metales = [a for a in list(modelo) + list(nuevos)
               if _es_metal(a) and (a.get("elemento") or "").upper() not in su.ALCALINOS]
    lista = su.residuos(modelo)
    sgs = [(r, su.atomo(r, "SG")) for r in lista if fuente.MISMO.get(r["resn"], r["resn"]) == "CYS"]
    cambios = []
    for r in lista:
        if r["tipo"] != "proteina":
            continue
        unidos, por = set(), None
        for b in r["atomos"]:
            if b["nombre"] in CADENA_PRINCIPAL or b.get("elemento") not in ("N", "O", "S"):
                continue
            m = next((m for m in metales if su.distancia(b, m) <= su.CORTE_METAL), None)
            if m:
                unidos.add(b["nombre"])
                por = por or f"binds {m['resn']} {su.clave_res(m['cadena'], m['resi'], m.get('icode', ''))}"
        nuevo = su.estado_coordinado(r["resn"], unidos) if unidos else None
        if not nuevo and r["resn"] == "CYX":
            sg = su.atomo(r, "SG")
            if sg and not any(x is not r and s2 and su.distancia(sg, s2) <= su.SS_CORTE for x, s2 in sgs):
                nuevo, por = "CYS", f"no other SG within {su.SS_CORTE:g} Å"
        if nuevo and nuevo != r["resn"]:
            cambios.append({"clave": r["clave"], "de": r["resn"], "a": nuevo, "por": por})
            for a in r["atomos"]:
                a["resn"] = nuevo
    return cambios


def trasplantar(ruta_modelo, plantillas, pedidos, salida, conjunto=None):
    """Las copias del oligómero (oligomer=) y después los ligandos, sobre el modelo ya completo: escribe salida (PDB)
    y su .json -> {"colocados", "omitidos", "copias", "omitidas", "atomos", "lineas"}. conjunto: el de un modelo de
    RMN (fuente.conjunto_de): se trasplanta sobre su modelo usado, y el review lo dice"""
    modelo = su.leer_pdb(ruta_modelo, conjunto["usado"] if conjunto else None)
    oligo = None
    for _, plantilla, ident in [p for p in pedidos if p[0] == OLIGOMERO]:
        nombre_t = plantilla if es_codigo(plantilla) else os.path.basename(plantilla)
        r = completar_oligomero(modelo, plantillas[plantilla], nombre_t, ident)
        modelo = modelo + r["atomos"]
        if oligo is None:
            oligo = r
        else:
            oligo["copias"] += r["copias"]
            oligo["omitidas"] += r["omitidas"]
    ligandos = [p for p in pedidos if p[0] != OLIGOMERO]
    res = colocar(modelo, plantillas, ligandos) if ligandos else {"colocados": [], "omitidos": [], "atomos": []}
    res["renombrados"] = renombrar(modelo, res["atomos"])
    res["lineas"] = texto(res["colocados"], res["omitidos"], os.path.basename(ruta_modelo), oligo)
    if res["renombrados"]:
        res["lineas"].append("residues renamed by what they bind now (the review and system.conf say the same): "
                             + ", ".join(f"{x['de']} {x['clave']} -> {x['a']} ({x['por']})"
                                         for x in res["renombrados"]))
    res["copias"] = (oligo or {}).get("copias") or []
    res["omitidas"] = (oligo or {}).get("omitidas") or []
    escribir(ruta_modelo, modelo, res, salida)
    escribir_json(os.path.splitext(salida)[0] + ".json",
                  {"modelo": os.path.basename(ruta_modelo), "sha256_modelo": sha256(ruta_modelo),
                   "pedidos": [list(p) for p in pedidos], "plantillas": {p: sha256(r) for p, r in plantillas.items()},
                   "copias": res["copias"], "omitidas": res["omitidas"], "colocados": res["colocados"],
                   "omitidos": res["omitidos"], "renombrados": res["renombrados"], "lineas": res["lineas"],
                   "conjunto": conjunto}, indent=1)
    return res
