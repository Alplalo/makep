# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
La protonación a lo largo de la dinámica (makep submit-protonation): lo que comparten el job (protonation.py, en el
nodo), makep report, makep compare y las pruebas. Solo biblioteca estándar y sistema_utils (Python 3.7, sin numpy).

El review elige el estado de cada titulable con el pKa de PROPKA sobre la estructura de partida (sin ligandos, o con
ellos en el bolsillo de un ligando que se monta). Aquí está la regla con que se mira si esa elección se sostiene en
los frames de la producción: el estado que se montó (del nombre del residuo en la topología), a favor de qué estado
está cada pKa, el resumen de la serie y el veredicto. Los números de la regla, en un solo sitio (abajo): son
propuestas, no valores que se cambien por cuenta propia.
"""

import re

import sistema_utils as su

RESULTADOS = "protonation_results"
PLOTS = "plots_protonation"

# Lo que se propone (cada uno con su opción de makep submit-protonation y su clave de makep.conf)
MAX_FRAMES = 50       # frames de la producción como mucho, repartidos por el tramo (max_frames)
HORAS_AVISO = 2.0     # el --time del job por defecto (JOBS_CONFIG): con más, el job avisa (horas_estimadas)
MARGEN = 1.0          # unidades de pKa: el margen del review (pka_margin de system.conf); sin proyecto, este
# Los veredictos, del peor al mejor (el orden de las tablas)
CONTRADICE, DUDOSO, SOSTIENE = "contradicts", "doubtful", "holds"
VEREDICTOS = (CONTRADICE, DUDOSO, SOSTIENE)
# Los titulables con dos estados de carga en Amber y los que solo tienen uno (su pKa se da, sin otro estado que montar)
SOLO_UN_ESTADO = ("TYR", "ARG")
TITULABLES = tuple(su.CARGA_ESTADOS) + SOLO_UN_ESTADO
# El nombre de un ion de tleap que no es el del PDB (Na+ -> NA): el review los lee con el del PDB (su.IONES)
ION_PDB = {amber: pdb for pdb, amber in su.IONES.items() if amber != pdb and pdb not in su.COMO_DOS_MAS}

_RE_CLAVE = re.compile(r"^([^:]*):(-?\d+)([A-Za-z]?)$")


def horas_estimadas(frames, residuos, a_la_vez):
    """Las horas de PROPKA de unos frames: lo medido con propka_rapido (1,2 s por frame con 180 residuos, 2,2 con 356
    y 4,5 con 1065), en línea recta, entre los que van a la vez"""
    return frames * (0.5 + 0.0038 * residuos) / max(1, a_la_vez) / 3600.0


def partes_clave(clave):
    """'A:45B' -> ('A', 45, 'B'); None si no es la clave de un residuo del PDB (un cap que puso el build: 'A:2<ACE')"""
    m = _RE_CLAVE.match(clave or "")
    return (m.group(1), int(m.group(2)), m.group(3)) if m else None


def claves_soluto(etiquetas, numeracion):
    """{residuo del top (desde 1): clave del PDB} de lo que el build montó de la estructura (numbering.txt:
    utils.leer_numeracion) y ve PROPKA: sin las aguas, sin los caps que puso el build y sin los residuos cuyo nombre
    en el top no es el de numbering.txt (otro build). Lo que no está en numbering.txt (el agua de la caja, los
    contraiones, la membrana) no entra"""
    res = {}
    for r, nombre in enumerate(etiquetas, 1):
        x = numeracion.get(r)
        if not x or x[1] != nombre or partes_clave(x[0]) is None or su.es_agua(nombre):
            continue
        res[r] = x[0]
    return res


def estado_montado(resn, nombres=()):
    """(base, estado de Amber) de un residuo titulable de la topología, por su nombre (ASH, GLH, HID/HIE/HIP, LYN,
    CYM, CYX...) o, si el nombre no lo dice (HIS, o un nombre de MCPB.py: CM1, HD1), por sus átomos
    (su.aminoacido_por_atomos: los H que tiene). None si no es un titulable de TITULABLES"""
    estado = resn
    if resn == "HIS" or su.BASE.get(resn, resn) not in su.ESTADOS:
        estado = su.aminoacido_por_atomos(nombres) or resn
    base = su.BASE.get(estado, estado)
    return (base, estado) if base in TITULABLES else None


def protonado(base, estado):
    """True si el estado lleva el H titulable (HIP, ASH, GLH, LYS, CYS; TYR y ARG siempre)"""
    return base in SOLO_UN_ESTADO or estado == su.CARGA_ESTADOS[base][0]


def a_favor(pka, ph, con_h):
    """Cuántas unidades de pKa favorece el pKa al estado montado a ese pH: > 0, el pKa da ese estado (pKa > pH si
    lleva el H, pKa < pH si no); < 0, el otro"""
    return (pka - ph) if con_h else (ph - pka)


def veredicto(mediana, ph, con_h, margen=MARGEN):
    """El veredicto de un residuo por la mediana de su pKa en los frames: "doubtful" si está a menos del margen del pH
    (la regla del review: |pKa - pH| < pka_margin), "holds" si favorece al estado montado por el margen o más,
    "contradicts" si favorece al otro por el margen o más"""
    favor = a_favor(mediana, ph, con_h)
    if abs(favor) < margen:
        return DUDOSO
    return SOSTIENE if favor > 0 else CONTRADICE


def cuantil(ordenados, q):
    """El cuantil q (0-1) de unos valores ya ordenados, interpolando entre los dos vecinos (el de numpy por defecto)"""
    if not ordenados:
        return None
    pos = q * (len(ordenados) - 1)
    i = int(pos)
    j = min(i + 1, len(ordenados) - 1)
    return ordenados[i] + (ordenados[j] - ordenados[i]) * (pos - i)


def resumen_pka(serie, ph, con_h, margen=MARGEN):
    """El resumen de la serie de pKa de un residuo (uno por frame; None donde PROPKA no lo dio): n, mediana, cuartiles,
    mínimo y máximo, el % de frames cuyo pKa favorece al estado montado y el veredicto. Sin ningún valor, {"n": 0}"""
    valores = sorted(v for v in serie if v is not None)
    if not valores:
        return {"n": 0, "veredicto": None}
    mediana = cuantil(valores, 0.5)
    return {"n": len(valores), "mediana": round(mediana, 2), "q1": round(cuantil(valores, 0.25), 2),
            "q3": round(cuantil(valores, 0.75), 2), "min": round(valores[0], 2), "max": round(valores[-1], 2),
            "a_favor_pct": round(100.0 * sum(1 for v in valores if a_favor(v, ph, con_h) > 0) / len(valores), 1),
            "veredicto": veredicto(mediana, ph, con_h, margen)}


def a_mano(sistema):
    """Las claves de los residuos cuyo estado puso el usuario, por lo que apuntó el build en system.json: lo que su
    system.conf cambia en [protonation] de la propuesta del review ("decisiones"; con estados, la del estado) o, sin
    propuesta (un build sin review), todo [protonation] de la configuración que leyó"""
    decisiones = (sistema or {}).get("decisiones")
    if decisiones is None:
        return sorted(((sistema or {}).get("conf_leida") or {}).get("protonation") or {})
    return sorted(d["clave"] for d in decisiones if d.get("seccion") == "protonation")


def dudosos_review(pka_review, ph, margen, por_ligandos=()):
    """Las claves que el review dio por dudosas por su pKa (review.json "pka": {clave: 'pKa pKa_con_ligandos
    copias'}, '-' el que no hay): su.pka_dudoso con el pKa del que sale el estado (con ligandos para los de
    por_ligandos)"""
    res = []
    for clave, texto in (pka_review or {}).items():
        pka, pka_lig = leer_pka_review(texto)
        if pka is None:
            continue
        if su.pka_dudoso(pka, pka_lig, ph, margen, clave in por_ligandos and pka_lig is not None):
            res.append(clave)
    return res


def leer_pka_review(texto):
    """'6.31 5.80 4' de review.json "pka" -> (6.31, 5.8); '-' o lo que falte, None"""
    partes = (texto or "").split()
    return tuple(None if i >= len(partes) or partes[i] == "-" else float(partes[i]) for i in range(2))


def seguidos(titulables, bolsillo, dudosos, puestos_a_mano):
    """{clave: {"pocket": ['9LI A:201'], "doubtful": True, "by_hand": True}} de los titulables que se siguen (solo
    los motivos que tiene cada uno): los del bolsillo de un ligando montado en la partida (bolsillo: {clave: [los
    ligandos]}), los que el review dio por dudosos y los puestos a mano. Los demás no salen"""
    res = {}
    for clave in titulables:
        motivos = {}
        if bolsillo.get(clave):
            motivos["pocket"] = list(bolsillo[clave])
        if clave in dudosos:
            motivos["doubtful"] = True
        if clave in puestos_a_mano:
            motivos["by_hand"] = True
        if motivos:
            res[clave] = motivos
    return res


def texto_seguido(motivos):
    """'pocket of 9LI A:201, doubtful in the review, set by hand' de los motivos de un residuo (seguidos)"""
    partes = []
    if motivos.get("pocket"):
        partes.append("pocket of " + ", ".join(motivos["pocket"]))
    if motivos.get("doubtful"):
        partes.append("doubtful in the review")
    if motivos.get("by_hand"):
        partes.append("set by hand")
    return ", ".join(partes)


def residuos_modelo(claves, etiquetas, primeros, nombres, z, xyz):
    """
    Los residuos de un frame como los lee el review (la lista de sistema_utils.residuos: clave, resn, cadena, resi,
    icode, tipo y átomos con nombre, elemento y coordenadas), para sistema_job.protonar. claves: {residuo del top
    (desde 1): clave del PDB}, lo que entra (claves_soluto); etiquetas, primeros (el primer átomo de cada residuo,
    desde 0, y el total al final), nombres y z: los del top; xyz: las coordenadas de todos los átomos del top, o
    {átomo: (x, y, z)} de los que entran. Un ion con el nombre de tleap (Na+) va con el del PDB (NA), un metal con
    nombre de MCPB.py (ZN1) con su elemento y un aminoácido con nombre de MCPB.py (CM1) con el suyo (CYM): si no, el
    review los leería como ligandos
    """
    lista = []
    for r in sorted(claves):
        cadena, resi, icode = partes_clave(claves[r])
        atomos_r = range(primeros[r - 1], primeros[r])
        resn = etiquetas[r - 1]
        nombres_r = [nombres[i].strip() for i in atomos_r]
        elementos = [su.ELEMENTO_Z.get(z[i], "X") for i in atomos_r]
        if len(nombres_r) == 1:
            resn = ION_PDB.get(resn, resn)
            if resn not in su.IONES and elementos[0] in su.IONES and elementos[0] in su.ELEMENTOS_METAL:
                resn = elementos[0]
        elif resn not in su.AMINOACIDOS:
            resn = su.aminoacido_por_atomos(nombres_r) or resn
        atomos = [{"registro": "ATOM", "nombre": n, "resn": resn, "cadena": cadena, "resi": resi, "icode": icode,
                   "x": float(xyz[i][0]), "y": float(xyz[i][1]), "z": float(xyz[i][2]), "elemento": el}
                  for i, n, el in zip(atomos_r, nombres_r, elementos)]
        lista.append({"clave": claves[r], "resn": resn, "cadena": cadena, "resi": resi, "icode": icode,
                      "residuo_top": r, "atomos": atomos, "tipo": su.tipo_residuo(resn, len(atomos), atomos)})
    return lista


def orden_informe(residuos):
    """Los residuos de summary.json en el orden de las tablas: los seguidos primero, del peor veredicto al mejor y,
    dentro, por lo cerca que está la mediana del pH (el más dudoso arriba); los que no tienen pKa, al final"""
    def clave(x):
        v = x.get("veredicto")
        return (0 if x.get("seguido") else 1, VEREDICTOS.index(v) if v in VEREDICTOS else len(VEREDICTOS),
                abs(x.get("a_favor") or 0.0), x.get("residuo") or 0)
    return sorted(residuos, key=clave)
