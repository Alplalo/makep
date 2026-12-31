# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
makep system verify: la topología de un build frente a lo que se pidió (la configuración con la que se montó, que
guarda system.json, y numbering.txt). Lo usa el build al acabar (si algo no cuadra no deja system.json) y `makep system
verify` en el portal (Python 3.7, sin Amber ni numpy):

- el .parm7 es el del build (su sha256) y tiene carga 0
- cada molécula (los átomos unidos por enlaces) con sus átomos seguidos, como los bloques de ATOMS_PER_MOLECULE
  (moleculas_partidas: un ligando covalente detrás de otros residuos deja bloques que no son moléculas; aviso)
- cada residuo del soluto con el nombre de numbering.txt, y la carga de cada aminoácido y de cada ligando de makep
  system params (comprobar_cargas)
- cada estado de [protonation] y cada [mutations] en el nombre del residuo de la topología
- cada enlace de [bonds] y los de los sitios de MCPB.py (site.json) en los enlaces de la topología
- [ligands]: los que entran están (los del PDB en las cadenas que se montan) y los que no, no; remove, chains y los caps
  de los extremos pedidos
- el agua (el modelo, por sus cargas), el campo de fuerzas de la proteína (ff19SB lleva CMAP), la caja (octaedro
  truncado o rectangular) y su densidad, el HMR (la masa de los H), los iones (los que neutralizan y la sal: los pares
  con la concentración de system.conf y las aguas de la topología), las aguas del cristal (dónde las tiene
  system_clean.pdb: addIonsRand las cambiaba por iones) y el tipo y la carga de cada átomo de los sitios de MCPB.py
- mcpb_14 = exclude: ningún 1-4 entre átomos de un sitio de MCPB.py (sus metales y los unidos a ellos) se calcula
- el .rst7 es el del build (su sha256 y sus átomos), y los parámetros que han cambiado después (nota)
- ningún par de residuos que se interpenetran en el .rst7 (residuos_encima y se_interpenetran: su.SOLAPE_FRACCION de
  los átomos pesados del más pequeño a su.SOLAPE, 1 Å, o menos del otro, de cualquier elemento): dos copias o dos
  ligandos en el mismo sitio, un agua del cristal dentro de un ligando o dos iones en el mismo sitio es un error. Otro
  contacto a 1 Å o menos (dos átomos que chocan: una cola que pone makep) es un aviso con los átomos y la distancia, y
  un átomo con una coordenada que no es finita (nan o inf), un error
"""

import math
import os

import lj1264
import metales
import sistema_utils as su
from utils import _seccion_top, sha256_fichero, MASA_H_HMR, leer_numeracion, leer_json, CARGA_AMBER, residuos_pdb
from topologia import Top

# Carga formal de los aminoácidos de Amber (sus plantillas tienen carga entera por residuo); los demás de
# su.AMINOACIDOS, 0. Los extremos de cada tramo (entre TER) suman +1 (N) y -1 (C), salvo los caps
CARGA_AMINOACIDO = {"ASP": -1, "GLU": -1, "LYS": 1, "ARG": 1, "HIP": 1, "CYM": -1}
AGUA_4_PUNTOS = {"opc", "tip4pew", "fb4"}      # los modelos de agua con un punto sin masa (EPW)
# La carga más negativa del agua de cada modelo (la de su O, o la de su EPW): los de 3 puntos o los de 4 no se
# distinguen por sus puntos (antes TIP4P-Ew pasaba por OPC). De leaprc.water.<modelo> de AmberTools 26
CARGA_AGUA = {"opc": -1.35828, "tip3p": -0.834, "spce": -0.8476, "spceb": -0.8476, "tip4pew": -1.04844,
              "opc3": -0.89517, "fb3": -0.84845, "fb4": -1.05174}
# SPC/E y SPC/Eb tienen las mismas cargas: su O-H (Å) las distingue (frcmod.spce y frcmod.spceb)
OH_AGUA = {"spce": 1.0, "spceb": 1.01}
CON_CMAP = {"ff19SB"}                           # los campos de fuerzas de la proteína con CMAP (%FLAG CMAP_COUNT)
DENSIDAD_MINIMA = 0.80   # g/cm3: las cajas de agua de tleap, 0,84-0,92; la de la membrana de 1AFO con setBox vdw, 0,72
# pmemd.cuda para con <= 2 celdas de su rejilla en alguna dirección ("Small box detected"): con cut = 10 Å, el octaedro
# de verify_mini (4DST A:2-8) corrió a 40,6 Å de arista (33,2 Å entre caras) y paró en el primer NPT a 38,8 (31,7),
# en una RTX 3080 con Amber 26. En NPT la caja encoge un 4-5 % (la de tleap está a 0,84-0,92 g/cm3)
def anchura_gpu(corte):
    """Å entre caras opuestas por debajo de los que pmemd.cuda no arranca con ese cut ("Small box detected, with <= 2
    cells": su rejilla de celdas): unos 3 x (cut + 1). Ronda 10 del cluster (ACE-ALA-NME en OPC, octaedro, NPT de 20 ps
    en una RTX 3080): con 8 Å, 26 no arranca y 28 sí; con 10, 32 no y 34 sí (y 33,2 sí en verify_mini).
    Lo mira al empezar cada pmemd: una caja que encoge en NPT por debajo para en el paso siguiente de la eq"""
    return 3 * (corte + 1)


ENCOGE_NPT = 0.95
AGUA_MOVIDA = 0.2        # Å: un agua del cristal más lejos de donde la tiene system_clean.pdb (tras superponer los CA)
# Å por encima del r0 de la topología: un enlace entre átomos pesados estirado en el .rst7 de partida (aviso) o entre
# dos átomos que no se tocan (error): tleap hace el enlace que se le pide esté donde esté el otro átomo
ENLACE_LARGO_AVISO, ENLACE_LARGO_ERROR = 0.5, 2.0
IFBOX = {"octahedron": 2, "box": 1}             # POINTERS[27] del parm7: 1 caja rectangular, 2 octaedro truncado
ESTADOS_HIS = {"HIS", "HID", "HIE", "HIP"}


def residuos_limpio(ruta):
    """Los residuos de system_clean.pdb en orden (el k-ésimo es el residuo k de tleap): [{"resn", "atomos": {nombre:
    (x, y, z)}, "primero", "ultimo"}] (primero y último de su tramo entre TER). Por el orden y no por el número del PDB:
    con más de 9999 residuos preparar_pdb lo escribe módulo 10000 (antes verify daba cargas mal en cada extremo de
    tramo pasado el 9999 y el build de 6 copias de 1N7G con sus aguas acababa con 11 errores falsos)"""
    with open(ruta) as f:
        grupos = residuos_pdb(f, partir_en_ter=True)
    res = []
    for k, (tras_ter, lineas) in enumerate(grupos):
        res.append({"resn": lineas[0][17:21].strip(), "primero": tras_ter,
                    "ultimo": k + 1 == len(grupos) or grupos[k + 1][0],
                    "atomos": {l[12:16].strip(): (float(l[30:38]), float(l[38:46]), float(l[46:54])) for l in lineas}})
    return res


def comprobar_cargas(parm7, ruta_clean, numeracion, cargas_ligandos, tocados=()):
    """Errores de la topología frente a lo que se pidió, residuo a residuo del soluto: el nombre (el estado de
    [protonation]) y la carga entera (de los aminoácidos, por su nombre y si es extremo de un tramo de system_clean.pdb;
    de los ligandos de makep system params, la de su plan). tocados = residuos (número de tleap) de los sitios de
    MCPB.py, que tienen sus cargas. La carga 0 del sistema no lo comprueba: el build neutraliza con iones"""
    etiquetas = _seccion_top(parm7, "RESIDUE_LABEL", 4)
    punteros = [int(x) for x in _seccion_top(parm7, "RESIDUE_POINTER", 8)]
    cargas = [float(x) / CARGA_AMBER for x in _seccion_top(parm7, "CHARGE", 16)]
    punteros.append(len(cargas) + 1)
    # primeros y últimos residuos de cada tramo de system_clean.pdb (los TER que escribe preparar_pdb)
    limpio = residuos_limpio(ruta_clean)
    primeros = {k for k, r in enumerate(limpio, 1) if r["primero"]}
    ultimos = {k for k, r in enumerate(limpio, 1) if r["ultimo"]}
    errores = []
    for n, clave, resn in numeracion:
        if n > len(etiquetas) or n in tocados:
            continue
        q = sum(cargas[punteros[n - 1] - 1:punteros[n] - 1])
        if (resn in su.AMINOACIDOS or resn in su.MODIFICADOS_AMBER) and resn not in ("ACE", "NME"):
            if etiquetas[n - 1] != resn[:4]:
                errores.append(f"{clave} is {etiquetas[n - 1]} in the topology and {resn} in system_clean.pdb")
                continue
            esperada = CARGA_AMINOACIDO.get(resn, su.MODIFICADOS_AMBER.get(resn, (None, 0))[1]) \
                + (n in primeros) - (n in ultimos)
        elif resn in cargas_ligandos:
            esperada = cargas_ligandos[resn]
        else:
            continue
        if abs(q - esperada) > 0.01:
            errores.append(f"{clave} {resn}: charge {q:+.2f} in the topology, {esperada:+d} expected")
    return errores


def pares_esperados(sistema, carga, aguas, sal):
    """(pares de la sal que tendría que haber puesto el build, ', SLTCAP' o ''): con SLTCAP (su.iones_sltcap) los del
    menor de los dos iones, y en un build de antes (sin iones_sal en system.json) neutralizar y los pares encima"""
    if (sistema.get("iones_sal") or {}).get("metodo") == "sltcap":
        cat, an, _ = su.iones_sltcap(carga, aguas, sal)
        return min(cat, an), ", SLTCAP"
    return (round(sal * aguas / 55.5) if sal > 0 else 0), ""


def coordenadas_rst7(ruta):
    """(átomos, [(x, y, z)], caja [a, b, c, alfa, beta, gamma] o None) de un .rst7 de texto (el de tleap) o NetCDF
    (el de un proyecto derivado: derivacion.escribir_restart), o None si no se lee"""
    try:
        with open(ruta, "rb") as f:
            es_netcdf = f.read(3) == b"CDF"
        if es_netcdf:
            import derivacion  # aquí: solo para los derivados
            m = derivacion.leer_restart(ruta)
            return len(m["xyz"]), [tuple(p) for p in m["xyz"]], m["caja"]
    except (OSError, ValueError):
        return None
    try:
        with open(ruta) as f:
            lineas = f.read().splitlines()
        natom = int(lineas[1].split()[0])
    except (OSError, UnicodeDecodeError, IndexError, ValueError):
        return None
    valores, k = [], 2
    try:
        while len(valores) < 3 * natom:
            l = lineas[k].rstrip()
            valores += [float(l[i:i + 12]) for i in range(0, len(l), 12)]
            k += 1
        caja = [float(x) for x in lineas[-1].split()] if len(lineas) > k else None
    except (IndexError, ValueError):
        return None
    return natom, [tuple(valores[3 * i:3 * i + 3]) for i in range(natom)], caja if caja and len(caja) == 6 else None


CORTE_AGUA, CORTE_MEMBRANA = 8.0, 10.0  # los de protocolo.corte_de (prog_jobs no importa core_37)


def aviso_caja_gpu(ancho, membrana):
    """(aviso, nota) de una caja de ancho Å entre caras que en NPT (ENCOGE_NPT) queda por debajo de anchura_gpu del cut
    con el que makep la simulará (8 Å en agua, 10 con membrana), o "": el aviso, por debajo de la de su cut; la nota,
    en agua, si solo llega a la del 8 (las réplicas de un proyecto de antes, a 10 Å, y las nuevas que lo heredan,
    pararían)"""
    corte = CORTE_MEMBRANA if membrana else CORTE_AGUA
    if ancho is None:
        return "", ""
    if ancho * ENCOGE_NPT < anchura_gpu(corte):
        return (f"the box is {ancho:.1f} A across at its narrowest: it shrinks in NPT and pmemd.cuda stops below about "
                f"{anchura_gpu(corte):g} A with the cut of {corte:g} A of makep for a system "
                f"{'with a membrane' if membrana else 'in water'} (Small box detected). A larger buffer in system.conf "
                "(makep system build --overwrite)"), ""
    if not membrana and ancho * ENCOGE_NPT < anchura_gpu(CORTE_MEMBRANA):
        return "", (f"box {ancho:.1f} A across: enough for pmemd.cuda with the cut of {CORTE_AGUA:g} A of makep, not "
                    f"with {CORTE_MEMBRANA:g} A (about {anchura_gpu(CORTE_MEMBRANA):g} A), the cut of the replicas of "
                    "a project from before the cut of 8 A")
    return "", ""


def anchura_minima(caja):
    """La distancia más corta entre dos caras opuestas (Å) de una caja [a, b, c, alfa, beta, gamma] (el octaedro
    truncado de Amber: 0,816 de la arista), o None"""
    a, b, c = caja[:3]
    al, be, ga = (math.radians(x) for x in caja[3:6])
    if not math.sin(ga):
        return None
    va = (a, 0.0, 0.0)
    vb = (b * math.cos(ga), b * math.sin(ga), 0.0)
    cx = c * math.cos(be)
    cy = c * (math.cos(al) - math.cos(be) * math.cos(ga)) / math.sin(ga)
    vc = (cx, cy, math.sqrt(max(0.0, c * c - cx * cx - cy * cy)))

    def cruz(u, v):
        return (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0])

    volumen = abs(sum(x * y for x, y in zip(va, cruz(vb, vc))))
    caras = [math.sqrt(sum(x * x for x in cruz(u, v))) for u, v in ((vb, vc), (vc, va), (va, vb))]
    return min(volumen / x for x in caras) if volumen and all(caras) else None


def densidad(masa, caja):
    """g/cm3 de masa (uma) en una caja [a, b, c, alfa, beta, gamma] (Å, grados: el octaedro truncado, 109,47)"""
    a, b, c = caja[:3]
    ca, cb, cg = (math.cos(math.radians(x)) for x in caja[3:6])
    volumen = a * b * c * math.sqrt(max(0.0, 1 - ca * ca - cb * cb - cg * cg + 2 * ca * cb * cg))
    return masa * 1.66054 / volumen if volumen > 0 else None


def numeracion_tras_iones(numeracion, etiquetas):
    """numbering.txt [(n, clave, resn)] con los números de la topología: tleap pone los iones que añade (addIonsRand)
    delante del primer disolvente, y las aguas del cristal (las últimas del soluto en system_clean.pdb) quedan detrás de
    ellos. etiquetas = RESIDUE_LABEL del parm7. Los builds de antes apuntaban las aguas con el número de antes de
    añadir los iones"""
    iones = set(su.IONES.values())
    res, desfase = [], 0
    for n, clave, resn in numeracion:
        while 0 <= n - 1 + desfase < len(etiquetas) and etiquetas[n - 1 + desfase] != resn[:4] \
                and etiquetas[n - 1 + desfase] in iones:
            desfase += 1
        res.append((n + desfase, clave, resn))
    return res


def escribir_numeracion(ruta, numeracion):
    """numbering.txt: residuo de tleap (y de la topología), clave del PDB y nombre"""
    with open(ruta, "w") as f:
        f.write("# tleap (and topology) residue   PDB residue   name\n")
        for n, clave, resn in numeracion:
            f.write(f"{n:>8}   {clave:<12} {resn}\n")


def carga_parm7(ruta):
    """Carga total (e) del %FLAG CHARGE de un parm7"""
    return sum(float(x) for x in _seccion_top(ruta, "CHARGE", 16)) / CARGA_AMBER


def _oh_agua(parm7, atomos):
    """La distancia de equilibrio O-H (la más corta de sus enlaces con H) del agua de esos átomos (desde 0), o None"""
    dentro = set(atomos)
    b = [int(x) for x in _seccion_top(parm7, "BONDS_INC_HYDROGEN", 8)]
    eq = [float(x) for x in _seccion_top(parm7, "BOND_EQUIL_VALUE", 16)]
    r = [eq[b[i + 2] - 1] for i in range(0, len(b) - 2, 3) if b[i] // 3 in dentro and b[i + 1] // 3 in dentro
         and b[i + 2] - 1 < len(eq)]
    return min(r) if r else None


def enlaces_largos(parm7, coords):
    """Los enlaces entre átomos pesados (BONDS_WITHOUT_HYDROGEN) más largos que su r0 de la topología en más de
    ENLACE_LARGO_AVISO Å en esas coordenadas: [(exceso, i, j, d, r0)] de mayor a menor (átomos desde 0). Un [bonds]
    con el residuo equivocado, o un C-N de la cadena principal sobre un hueco sin TER: tleap los enlaza a 10 Å igual,
    y la minimización los junta arrastrando lo que tienen alrededor (consejo del 10/11/2026)"""
    b = [int(x) for x in _seccion_top(parm7, "BONDS_WITHOUT_HYDROGEN", 8)]
    eq = [float(x) for x in _seccion_top(parm7, "BOND_EQUIL_VALUE", 16)]
    largos = []
    for k in range(0, len(b) - 2, 3):
        i, j, t = b[k] // 3, b[k + 1] // 3, b[k + 2] - 1
        if t >= len(eq) or eq[t] <= 0 or max(i, j) >= len(coords):  # r0 = 0: terminos_cero
            continue
        d = math.sqrt(sum((x - y) ** 2 for x, y in zip(coords[i], coords[j])))
        if d - eq[t] > ENLACE_LARGO_AVISO:
            largos.append((d - eq[t], i, j, d, eq[t]))
    return sorted(largos, reverse=True)


def no_finitos(coords):
    """Cuántos átomos tienen alguna coordenada que no es un número finito (nan o inf)"""
    return sum(1 for p in coords if not all(math.isfinite(v) for v in p))


def residuos_encima(top, coords, corte=su.SOLAPE):
    """Los pares de residuos distintos con átomos pesados (número atómico > 1: sin los H ni los puntos sin masa del
    agua de 4 puntos) a corte Å o menos uno de otro en esas coordenadas, de la distancia más corta a la más larga:
    [{"residuos": (ra, rb) desde 0 con ra < rb, "cerca": cuántos pesados de cada uno están a corte o menos de un pesado
    del otro, "pesados": cuántos pesados tiene cada uno, "atomos": (i de ra, j de rb) el par más cercano (desde 0),
    "d": su distancia}]. Nada real está tan cerca entre dos residuos: un enlace covalente entre pesados pasa de 1,2 Å
    y un metal y su dador están a unos 2 Å. Si los dos residuos se interpenetran (se_interpenetran) es un sitio con dos
    cosas: dos copias o dos ligandos montados en el mismo sitio (un par que copias_superpuestas no ve), un agua del
    cristal dentro de un ligando, los iones repetidos por la simetría de un ensamblaje o un system.conf editado (M2b).
    Si no, dos átomos que chocan: una cola o un bucle que pone makep, una cadena lateral que completa tleap (M2c: dos
    átomos de la cola de 4DST a 0,96 Å). Con una rejilla de celdas de corte Å: cada átomo se compara solo con los de
    su celda y las vecinas, nunca todos los pares (el portal, sin numpy, con sistemas de más de 200.000 átomos). Un
    átomo con una coordenada que no es finita (no_finitos) queda fuera de la rejilla. Sin imágenes periódicas: tleap
    pone el disolvente y los iones sin solapes a través de la caja"""
    celdas, pesados = {}, {}
    for i, (z, p) in enumerate(zip(top.z, coords)):
        if z > 1:
            pesados[top.residuo_de[i]] = pesados.get(top.residuo_de[i], 0) + 1
            if all(math.isfinite(v) for v in p):
                celdas.setdefault((math.floor(p[0] / corte), math.floor(p[1] / corte), math.floor(p[2] / corte)),
                                  []).append(i)
    # la mitad de las 26 celdas vecinas (la otra mitad ve a esta): cada par de celdas una vez
    vecinas = [(dx, dy, dz) for dx in (-1, 0, 1) for dy in (-1, 0, 1) for dz in (-1, 0, 1) if (dx, dy, dz) > (0, 0, 0)]
    limite = corte * corte
    residuo_de = top.residuo_de
    pares = {}

    def medir(i, j):
        ri, rj = residuo_de[i], residuo_de[j]
        if ri == rj:
            return
        if ri > rj:
            i, j, ri, rj = j, i, rj, ri
        a, b = coords[i], coords[j]
        d2 = (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2
        if d2 <= limite:
            par = pares.setdefault((ri, rj), [set(), set(), d2, i, j])
            par[0].add(i)
            par[1].add(j)
            if d2 < par[2]:
                par[2:] = [d2, i, j]

    for (cx, cy, cz), dentro in celdas.items():
        for k, i in enumerate(dentro):
            for j in dentro[k + 1:]:
                medir(i, j)
        for dx, dy, dz in vecinas:
            otras = celdas.get((cx + dx, cy + dy, cz + dz))
            if otras:
                for i in dentro:
                    for j in otras:
                        medir(i, j)
    return sorted(({"residuos": (ra, rb), "cerca": (len(en_a), len(en_b)), "pesados": (pesados[ra], pesados[rb]),
                    "atomos": (i, j), "d": math.sqrt(d2)} for (ra, rb), (en_a, en_b, d2, i, j) in pares.items()),
                  key=lambda x: (x["d"], x["residuos"]))


def se_interpenetran(par):
    """El más pequeño de los dos residuos de un par de residuos_encima (0 o 1: el de menos pesados, a igualdad el
    primero) si su.SOLAPE_FRACCION o más de sus pesados están a su.SOLAPE o menos de un pesado del otro, o None. Es la
    medida de su.copias_superpuestas, con átomos de cualquier elemento: dos copias de un ligando, un agua dentro de un
    ligando (su único pesado), dos iones en el mismo sitio. Eso no se simula y el build para (M2c)"""
    k = 0 if par["pesados"][0] <= par["pesados"][1] else 1
    return k if par["cerca"][k] >= su.SOLAPE_FRACCION * par["pesados"][k] else None


def textos_encima(encima, top, clave_de, rst7, maximo=6):
    """(error, aviso) de los pares de residuos_encima en rst7, "" si no hay. El error, los pares que se interpenetran
    (se_interpenetran), con cuántos pesados del más pequeño están a su.SOLAPE del otro. El aviso, los demás contactos
    (dos átomos que chocan), con su par de átomos más cercano y la distancia: la minimización los separa y el
    científico mira cada uno y decide (informar, no decidir). Los residuos, por su clave de numbering.txt (clave_de:
    número de tleap -> clave), y hasta maximo pares de cada"""
    def residuo(r):
        return f"{top.residuos[r]} {clave_de.get(r + 1, r + 1)}"
    juntos, contactos = [], []
    for x in encima:
        (ra, rb), k = x["residuos"], se_interpenetran(x)
        if k is None:
            i, j = x["atomos"]
            contactos.append(f"{residuo(ra)} {top.nombres[i]} and {residuo(rb)} {top.nombres[j]} at {x['d']:.2f} A")
        else:
            t = x["pesados"][k]
            juntos.append((f"{residuo(ra)} and {residuo(rb)}",
                           f"{x['cerca'][k]} of the {t} heavy atom{'s' if t > 1 else ''} of "
                           f"{top.residuos[x['residuos'][k]]} within {su.SOLAPE:g} A of "
                           f"{top.residuos[x['residuos'][1 - k]]}"))
    error = aviso = ""
    if len(juntos) == 1:
        error = f"{juntos[0][0]} interpenetrate in {rst7} ({juntos[0][1]})"
    elif juntos:
        error = f"{len(juntos)} pairs of residues interpenetrate in {rst7}: " \
            + ", ".join(f"{a} ({b})" for a, b in juntos[:maximo])
    if juntos:
        error += (f" and {len(juntos) - maximo} more" if len(juntos) > maximo else "") \
            + ". Two copies or two ligands built in the same place, or a crystal water inside a ligand? Leave one " \
            "out with remove in system.conf and build again"
    if contactos:
        aviso = f"{len(contactos)} close contact{'s' if len(contactos) > 1 else ''} below {su.SOLAPE:g} A in " \
            f"{rst7}: {', '.join(contactos[:maximo])}" \
            + (f" and {len(contactos) - maximo} more" if len(contactos) > maximo else "") \
            + ". The minimization pushes them apart. Check them if a residue is one you placed: a tail or loop " \
            "added by makep, a side chain completed by tleap"
    return error, aviso


def terminos_cero(parm7):
    """Los tipos de enlace y de ángulo que usa la topología con constante de fuerza 0 o valor de equilibrio 0:
    [("bond"|"angle", texto)].
    Un par 1-2 o 1-3 no tiene término no enlazante, así que con k = 0 nada sujeta esa distancia. Salen de MCPB.py
    (media de Seminario negativa, o un tipo que no está en el modelo pequeño: k = 0 y r0 = 0) o de un "ATTN, need
    revision" de parmchk2 (k = 0, theta0 = 0), y antes llegaban a la dinámica sin aviso. En 1CA2, 4DST con sus ligandos
    y 1AFO en POPC, ninguno"""
    tipos = _seccion_top(parm7, "AMBER_ATOM_TYPE", 4)
    malos = []
    for clase, n, flags, fk, fe in (
            ("bond", 3, ("BONDS_INC_HYDROGEN", "BONDS_WITHOUT_HYDROGEN"), "BOND_FORCE_CONSTANT", "BOND_EQUIL_VALUE"),
            ("angle", 4, ("ANGLES_INC_HYDROGEN", "ANGLES_WITHOUT_HYDROGEN"), "ANGLE_FORCE_CONSTANT",
             "ANGLE_EQUIL_VALUE")):
        k = [float(x) for x in _seccion_top(parm7, fk, 16)]
        eq = [float(x) for x in _seccion_top(parm7, fe, 16)]
        usados = {}
        for flag in flags:
            v = [int(x) for x in _seccion_top(parm7, flag, 8)]
            for i in range(0, len(v) - n + 1, n):
                usados.setdefault(v[i + n - 1] - 1, tuple(tipos[abs(v[i + j]) // 3] for j in range(n - 1)))
        for t, ats in sorted(usados.items()):
            if t < len(k) and (k[t] <= 0 or eq[t] <= 0):
                valor = f"{eq[t]:.3f} A" if clase == "bond" else f"{math.degrees(eq[t]):.1f} deg"
                malos.append((clase, f"{clase} {'-'.join(ats)} with force constant {k[t]:g} and equilibrium {valor}"))
    return malos


def _leer_json(ruta):
    return leer_json(ruta, {})


def comprobar_1264(parm7, c, top, indice, apuntado=None):
    """[metals] X = nonbonded 1264 frente a la topología: los iones que lo piden (y solo ellos) tienen el C4 del 12-6-4
    con el agua, el de su agua (lj1264.C4_AGUA), y el 12-6 que apuntó el build (system.json "lj1264": el del set
    12-6-4, que tleap toma del frcmod de detrás del agua). -> (ok, errores)"""
    ok, errores = [], []
    pedidos = {}
    tipos = [t.strip() for t in _seccion_top(parm7, "AMBER_ATOM_TYPE", 4)]
    for clave, valor in (c.get("metals") or {}).items():
        try:
            pide = su.leer_metal(valor)["lj1264"]
        except ValueError:
            continue
        n = indice.get(clave)
        if pide and n is not None and n <= len(top.residuos):
            i = top.atomos(n - 1)[0]
            pedidos.setdefault(tipos[i], []).append((clave, i))
    hay = lj1264.c4_con_agua(parm7)
    if not pedidos and not hay:
        return ok, errores
    agua = c["general"].get("water")
    z = [int(x) for x in _seccion_top(parm7, "ATOMIC_NUMBER", 8)]
    cargas = [float(x) / CARGA_AMBER for x in _seccion_top(parm7, "CHARGE", 16)]
    for tipo in sorted(set(hay) - set(pedidos)):
        errores.append(f"{tipo} has the 12-6-4 term (LENNARD_JONES_CCOEF) and no line of [metals] asks for it "
                       "(nonbonded 1264)")
    for tipo, claves in sorted(pedidos.items()):
        nombres = ", ".join(k for k, _ in claves)
        if tipo not in hay:
            errores.append(f"[metals] {nombres} = nonbonded 1264, and {tipo} has no 12-6-4 term in the topology")
            continue
        i = claves[0][1]
        esperado = lj1264.C4_AGUA.get(agua, {}).get(f"{lj1264.Z_ION.get(z[i], '?')}{int(round(cargas[i]))}")
        if esperado is None or abs(hay[tipo] - esperado) > 1e-3:
            errores.append(f"{tipo}: C4 with the water {hay[tipo]:g} in the topology, {esperado} for {agua}")
        else:
            ok.append(f"[metals] {nombres} = nonbonded 1264: {tipo} with the 12-6-4 term (C4 with {agua} {esperado:g})")
        de = next((v for v in ((apuntado or {}).get("iones") or {}).values() if v.get("tipo") == tipo), None)
        if de:  # el 12-6 del set 12-6-4: A = eps (2 rmin)^12, B = 2 eps (2 rmin)^6 del par del ion consigo mismo
            a, b = lj1264.coeficientes_par(parm7, i, i)
            a0, b0 = de["eps"] * (2 * de["rmin"]) ** 12, 2 * de["eps"] * (2 * de["rmin"]) ** 6
            if abs(a - a0) > 1e-4 * a0 or abs(b - b0) > 1e-4 * b0:
                errores.append(f"{tipo}: its Lennard-Jones in the topology is not the one of the 12-6-4 set "
                               f"({de['rmin']:g} A, {de['eps']:g} kcal/mol, {de.get('frcmod')})")
    return ok, errores


def verificar(destino, sistema, carpeta=None):
    """
    La topología de un build (destino: la carpeta con el parm7, numbering.txt y system_clean.pdb) frente a lo que
    dice system.json (sistema: en el build, lo que va a escribir; carpeta: la del build, 01_build, para los site.json de
    los sitios de MCPB.py). -> (comprobado: [lo que cuadra], avisos: [lo que no se ha podido mirar], errores: [lo que
    no cuadra])
    """
    carpeta = carpeta or destino
    c = sistema["configuracion"]
    g = c["general"]
    parm7 = os.path.join(destino, sistema["top"])
    ok, avisos, errores = [], [], []
    if not os.path.isfile(parm7):
        return ok, avisos, [f"{sistema['top']} does not exist"]
    if sistema.get("sha256_top") and sha256_fichero(parm7) != sistema["sha256_top"]:
        errores.append(f"{sistema['top']} is not the one of the build (it changed after it: its sha256 is another)")
    top = Top(parm7)
    try:
        num = sorted((n, k, r) for n, (k, r) in leer_numeracion(os.path.join(destino, "numbering.txt")).items())
    except OSError:
        return ok, avisos, errores + ["numbering.txt cannot be read"]
    indice = {k: n for n, k, _ in num}

    def etiqueta(n):
        return top.residuos[n - 1] if 0 < n <= len(top.residuos) else None

    def atomo(clave, nombre):
        n = indice.get(clave)
        if n is None or n > len(top.residuos):
            return None
        return next((i for i in top.atomos(n - 1) if top.nombres[i] == nombre), None)

    q = carga_parm7(parm7)
    (errores if abs(q) > 0.01 else ok).append(f"total charge {q:+.3f}")

    def malos_de(lista):
        return [f"{k}: {etiqueta(n)} in the topology, {r} in numbering.txt" for n, k, r in lista
                if etiqueta(n) is None or etiqueta(n) != r[:4]]

    malos = malos_de(num)
    corregida = numeracion_tras_iones(num, top.residuos)
    if malos and not malos_de(corregida):  # un build de antes: las aguas del cristal detrás de los iones de tleap
        movidas = [k for (n, k, _), (m, _, _) in zip(num, corregida) if n != m]
        avisos.append(f"numbering.txt has the {len(movidas)} crystal waters with their numbers before tleap added the "
                      "ions (a build before 10/2026): in the topology they come after the ions. Only their PDB "
                      "labels in the analyses are affected (makep system build --overwrite writes it right)")
        num, malos = corregida, []
        indice.update({k: n for n, k, _ in num})
    errores += malos[:20] + ([f"... and {len(malos) - 20} more residue names"] if len(malos) > 20 else [])
    if not malos:
        ok.append(f"{len(num)} solute residues with the names of numbering.txt")
    bloques = [int(x) for x in _seccion_top(parm7, "ATOMS_PER_MOLECULE", 8)]
    if bloques:  # sin caja no hay ATOMS_PER_MOLECULE
        partidas, n_malos = moleculas_partidas(bloques, top)
        clave_de = {n: k for n, k, _ in num}
        avisos += [f"the molecule of {nombre_residuos(p, top, clave_de)} does not have its atoms one after another in "
                   "the topology (a covalent ligand or an MCPB.py site placed after other molecules). "
                   f"ATOMS_PER_MOLECULE can only hold runs of atoms, so {n_malos} of its blocks are not molecules, "
                   "and the programs that take the molecules from there see them wrong. MM-GBSA with this "
                   "build may not be valid (MMPBSA.py then writes INCONSISTENCIES EXIST and makep report says so)"
                   for p in partidas[:5]]
        if n_malos and not partidas:
            avisos.append(f"{n_malos} blocks of ATOMS_PER_MOLECULE are not the molecules of the bonds of the topology")
        if not n_malos:
            ok.append(f"{len(bloques)} molecules in ATOMS_PER_MOLECULE, each with its atoms one after another")

    # cargas de cada residuo: los aminoácidos por su nombre y extremos, los ligandos de makep la de su plan
    tocados = set()
    lineas_top = None  # el texto del parm7 (los diedros de mcpb_14), si hay sitios de MCPB.py
    cargas_top = [float(x) / CARGA_AMBER for x in _seccion_top(parm7, "CHARGE", 16)]
    tipos_top = _seccion_top(parm7, "AMBER_ATOM_TYPE", 4)
    for m in sistema.get("metales") or []:
        ruta_sitio = os.path.join(carpeta, m.get("carpeta", ""), "site.json")
        st = _leer_json(ruta_sitio)
        tocados |= {indice[a["clave"]] for a in st.get("atomos") or [] if a.get("clave") in indice}
        if not st.get("atomos"):
            # sin site.json (makep system params lo rehace y su finish falló, o lo borró alguien): no se sabe qué
            # átomos son del sitio. Los residuos del metal y los unidos a él en la topología quedan fuera de la carga
            # por residuo (sus cargas son las de RESP del sitio: antes salían CYM -0,45 y SAM +0,35 como errores)
            metal = {indice[x.split()[-1]] for x in m.get("metales") or [] if x.split()[-1] in indice}
            atomos_metal = {i for n in metal if n <= len(top.residuos) for i in top.atomos(n - 1)}
            tocados |= metal | {top.residuo_de[j] + 1 for i in atomos_metal for j in top.vecinos[i]}
            avisos.append(f"metal site {m.get('sitio')}: {os.path.relpath(ruta_sitio)} is not there (makep system "
                          "params has not made it, or its last job failed): the type and charge of its atoms, its "
                          "bonds and the charge of its residues are not checked")
            continue
        # el tipo y la carga de cada átomo del sitio (los set de leap.in: sin ellos el Zn de 1CA2 quedaba con +2 y
        # sus His con las cargas de siempre, y verify decía que bien)
        renombrados = m.get("tipos_renombrados") or {}
        malos_sitio = []
        for a in st.get("atomos") or []:
            i = atomo(a["clave"], a["nombre"])
            if i is None:
                malos_sitio.append(f"{a['clave']}@{a['nombre']} is not in the topology")
                continue
            tipo = renombrados.get(a["tipo"], a["tipo"])
            if tipos_top[i] != tipo or abs(cargas_top[i] - a["carga"]) > 1e-3:
                malos_sitio.append(f"{a['clave']}@{a['nombre']}: {tipos_top[i]} {cargas_top[i]:+.4f} in the topology, "
                                   f"{tipo} {a['carga']:+.4f} in site.json")
        errores += [f"metal site {m.get('sitio')}: {x}" for x in malos_sitio[:5]] + (
            [f"metal site {m.get('sitio')}: ... and {len(malos_sitio) - 5} more atoms"] if len(malos_sitio) > 5 else [])
        if st.get("atomos") and not malos_sitio:
            ok.append(f"metal site {m.get('sitio')}: the type and charge of its {len(st['atomos'])} atoms")
        for c1, a1, c2, a2 in st.get("enlaces") or []:
            i, j = atomo(c1, a1), atomo(c2, a2)
            if i is None or j is None or frozenset((i, j)) not in enlaces_de(top):
                errores.append(f"metal site {m.get('sitio')}: the bond {c1}@{a1} - {c2}@{a2} is not in the topology")
        if st.get("enlaces"):
            ok.append(f"metal site {m.get('sitio')}: its {len(st['enlaces'])} bonds")
        # mcpb_14: con exclude, ningún 1-4 entre átomos del sitio (sus metales y los unidos a ellos) se calcula
        if lineas_top is None:
            with open(parm7) as f:
                lineas_top = f.readlines()
        activos = metales.pares_14_sitios(lineas_top, [metales.atomos_sitio(top, indice, st)])[0][0]
        # la configuración con la que se montó: sin la clave, un build de antes de mcpb_14, que los dejaba (keep)
        if g.get("mcpb_14", su.DEFECTOS_ANTES["mcpb_14"]) == "exclude":
            if activos:
                errores.append(f"metal site {m.get('sitio')}: mcpb_14 = exclude, and {len(activos)} 1-4 interactions "
                               "between atoms of the site are computed in the topology")
            else:
                ok.append(f"metal site {m.get('sitio')}: no 1-4 interaction between atoms of the site (mcpb_14 = "
                          "exclude)")
        elif activos:
            ok.append(f"metal site {m.get('sitio')}: {len(activos)} 1-4 interactions between atoms of the site "
                      "(mcpb_14 = keep)")
    ok_1264, err_1264 = comprobar_1264(parm7, c, top, indice, sistema.get("lj1264"))
    ok += ok_1264
    errores += err_1264
    limpio = os.path.join(destino, "system_clean.pdb")
    if os.path.isfile(limpio):
        cargas = comprobar_cargas(parm7, limpio, num, {r: v["carga"] for r, v in
                                                       (sistema.get("parametros_makep") or {}).items()}, tocados)
        errores += cargas
        if not cargas:
            ok.append("the charge of each amino acid and ligand")
    else:
        avisos.append("system_clean.pdb is not there: the charge of each residue is not checked")

    # [protonation] y [mutations]: el nombre del residuo en la topología
    cadenas = None if g.get("chains", "all") == "all" else {x.strip() for x in g["chains"].split(",")}
    estados = 0
    for clave, estado in (c.get("protonation") or {}).items():
        if cadenas is not None and clave.split(":")[0] not in cadenas:
            continue
        if clave not in indice:
            avisos.append(f"[protonation] {clave} is not in the system")
            continue
        e = etiqueta(indice[clave])
        if e != estado[:4] and not (estado == "HIS" and e in ESTADOS_HIS):
            errores.append(f"[protonation] {clave} = {estado}: it is {e} in the topology")
        else:
            estados += 1
    if estados:
        ok.append(f"{estados} states of [protonation]")
    mutaciones = 0
    for clave, objetivo in (c.get("mutations") or {}).items():
        if clave not in indice:
            if cadenas is None or clave.split(":")[0] in cadenas:
                avisos.append(f"[mutations] {clave} is not in the system")
            continue
        esperado = (c.get("protonation") or {}).get(clave) or objetivo
        e = etiqueta(indice[clave])
        if e == esperado[:4] or (esperado in ESTADOS_HIS and e in ESTADOS_HIS) or (esperado == "CYS" and e == "CYX"):
            mutaciones += 1
        else:
            errores.append(f"[mutations] {clave} = {objetivo}: it is {e} in the topology")
    if mutaciones:
        ok.append(f"{mutaciones} mutation{'s' if mutaciones > 1 else ''}")

    # [bonds]: en los enlaces de la topología
    enlaces = 0
    for a, b in (c.get("bonds") or {}).items():
        (ca, aa), (cb, ab) = a.split("@", 1), b.split("@", 1)
        if cadenas is not None and (ca.split(":")[0] not in cadenas or cb.split(":")[0] not in cadenas):
            continue
        i, j = atomo(ca, aa), atomo(cb, ab)
        if i is None or j is None:
            errores.append(f"[bonds] {a} = {b}: {'the first' if i is None else 'the second'} atom is not in the "
                           "topology")
        elif frozenset((i, j)) not in enlaces_de(top):
            errores.append(f"[bonds] {a} = {b}: not bonded in the topology")
        else:
            enlaces += 1
    if enlaces:
        ok.append(f"{enlaces} bonds of [bonds]")

    # [ligands]: los que no entran no están
    nombres = {r for _, _, r in num}
    fuera = [r for r, v in (c.get("ligands") or {}).items() if v == "no" and r in nombres]
    errores += [f"[ligands] {r} = no, and it is in the topology" for r in fuera]

    # agua, caja, HMR
    wat = [i for i, r in enumerate(top.residuos) if r in su.AGUAS]
    if wat:
        puntos = top.primeros[wat[0] + 1] - top.primeros[wat[0]]
        esperados = 4 if g.get("water", "opc") in AGUA_4_PUNTOS else 3
        (ok if puntos == esperados else errores).append(
            f"water {g.get('water')}: {puntos} sites per molecule" + ("" if puntos == esperados else
                                                                      f", {esperados} expected"))
    punteros = _seccion_top(parm7, "POINTERS", 8)
    ifbox = int(punteros[27]) if len(punteros) > 27 else None
    caja = "box" if sistema.get("membrana") else g.get("box", "octahedron")
    if ifbox is not None and caja in IFBOX:
        (ok if ifbox == IFBOX[caja] else errores).append(
            f"{'truncated octahedron' if ifbox == 2 else 'rectangular box' if ifbox == 1 else f'IFBOX {ifbox}'}"
            + ("" if ifbox == IFBOX[caja] else f", {caja} asked for"))
    masas = [float(m) for m, z in zip(_seccion_top(parm7, "MASS", 16), top.z) if z == 1]
    con_hmr = bool(masas) and max(masas) > MASA_H_HMR
    pedido = g.get("hmr") == "yes"
    (ok if con_hmr == pedido else errores).append(
        ("hydrogen mass repartitioning" if con_hmr else "hydrogens of 1.008 Da (no HMR)")
        + ("" if con_hmr == pedido else f", hmr = {g.get('hmr')} asked for"))

    # iones: los que neutralizan y los pares de la sal, más los del cristal con el mismo nombre
    if "neutralizan" not in sistema:  # un build de antes no apuntaba los que neutralizan
        avisos.append("the ions are not counted (a build before 10/2026 does not say how many neutralize)")
    else:
        neutro = sistema.get("neutralizan") or {}
        cristal = [x.split()[0] for x in sistema.get("iones_cristal") or []]
        for ion in (g.get("cation", "Na+"), g.get("anion", "Cl-")):
            esperados = (sistema.get("pares_sal") or 0) + (neutro.get("n", 0) if neutro.get("ion") == ion else 0) \
                + sum(1 for x in cristal if su.IONES.get(x, x) == ion)  # "Cl- A:207": el nombre de la topología
            hay = sum(1 for r in top.residuos if r == ion)
            (ok if hay == esperados else errores).append(f"{hay} {ion}" + ("" if hay == esperados
                                                                           else f", {esperados} expected"))
    aguas = sistema.get("aguas_cristal") or {}
    if aguas.get("montadas") is not None:
        hay = sum(1 for _, _, r in num if r in su.AGUAS)
        (ok if hay == aguas["montadas"] else errores).append(
            f"{hay} crystal waters" + ("" if hay == aguas["montadas"] else f", {aguas['montadas']} in system.json"))
    ceros = terminos_cero(parm7)
    # un enlace a 0: nada sujeta esos dos átomos (un par 1-2 no tiene término no enlazante); un ángulo a 0 deja libre
    # ese ángulo, y en un sitio metálico los demás lo sujetan algo: aviso
    errores += [f"{x}: nothing holds those two atoms in the dynamics (a bonded pair has no nonbonded term). From "
                "MCPB.py (Seminario) or an ATTN of parmchk2" for c, x in ceros if c == "bond"][:10]
    avisos += [f"{x}: only the other terms hold that angle (in the [4Fe-4S] of 3CB8 the Fe of the cube came "
               "together). From MCPB.py (Seminario: a site made before mcpb_angles, makep system params redoes it with "
               "the empirical value) or an ATTN of parmchk2" for c, x in ceros if c == "angle"][:10]
    if not ceros:
        ok.append("no bond or angle with force constant 0")
    o2, a2, e2 = comprobar_pedido(destino, sistema, carpeta, top, num, indice, wat)
    return ok + o2, avisos + a2, errores + e2


# Lo que pueden diferir las distancias entre los átomos de un ligando renombrado en el .rst7 y en la estructura
TOLERANCIA_RENOMBRE = 0.1  # Å


def comprobar_renombres(c, g, carpeta, top, indice, coords=None, leida=None):
    """Los ligandos con un mol2 o un lib de [parameters] cuyos nombres no son los del PDB (su.renombres_parametros,
    calculado otra vez con la estructura y los ficheros de ahora): en la topología, el átomo con cada nombre del
    fichero tiene que ser el átomo de la estructura que lo tomó. Los nombres están siempre (tleap pone todos los
    de la plantilla, y los que no encuentra los coloca él), así que se miran las distancias entre sus pesados en
    el .rst7 (coords: [(x, y, z)] de cada átomo de la topología) frente a las de la estructura: con los nombres en
    otros átomos, o sin renombrar, no son las mismas. leida: [parameters] como lo escribió el usuario (system.json
    conf_leida: en "configuracion" el build cambia bcc / resp por los ficheros que hizo makep, que no son ficheros
    dados). -> (ok, avisos, errores)"""
    ok, avisos, errores = [], [], []
    if leida is not None:
        c = dict(c, parameters=leida)
    try:
        lista = su.residuos_conf(g, carpeta)
        renombres, malos = su.renombres_parametros(c, lista, carpeta)
    except (OSError, ValueError, KeyError, SystemExit):
        return ok, avisos, errores
    avisos += [f"{m} (the names of its atoms in the topology are not checked)" for m in malos]
    por_clave = {r["clave"]: r for r in lista}
    for x in renombres:
        n = indice.get(x["clave"])
        if n is None or n > len(top.residuos):
            continue  # (que no está ya lo dice [ligands])
        en_top = {top.nombres[i]: i for i in top.atomos(n - 1)}
        pesados = [(a, nuevo) for a, nuevo in zip(por_clave[x["clave"]]["atomos"], x["nuevos"])
                   if (a.get("elemento") or "").upper() not in ("H", "D")]
        faltan = [p for _, p in pesados if p not in en_top]
        if faltan:
            errores.append(f"[parameters] {x['resn']} {x['clave']}: its atoms should have the names of "
                           f"{x['fichero']}, and {', '.join(faltan[:6])}{' ...' if len(faltan) > 6 else ''} "
                           f"{'is' if len(faltan) == 1 else 'are'} not in the topology")
            continue
        if coords is None:
            avisos.append(f"{x['resn']} {x['clave']} is built with the names of {x['fichero']}: without the "
                          "coordinates of the build, it is not checked that each name is on its atom")
            continue
        peor = (0.0, None)
        for k, (a, na) in enumerate(pesados):
            for b, nb in pesados[k + 1:]:
                d_top = math.sqrt(sum((coords[en_top[na]][i] - coords[en_top[nb]][i]) ** 2 for i in range(3)))
                peor = max(peor, (abs(d_top - su.distancia(a, b)), f"{na}-{nb}"))
        if peor[0] > TOLERANCIA_RENOMBRE:
            errores.append(f"[parameters] {x['resn']} {x['clave']}: its atoms with the names of {x['fichero']} are "
                           f"not where the structure has them ({peor[1]} differs by {peor[0]:.2f} A): the names "
                           "are on other atoms, or tleap placed atoms it did not find")
        else:
            ok.append(f"renamed as its file of [parameters]: {su.texto_renombre(x)}")
    return ok, avisos, errores


def comprobar_pedido(destino, sistema, carpeta, top, num, indice, wat):
    """Lo de verificar que mira la topología frente a system.conf y la estructura, no frente a lo que apuntó el propio
    build (antes los pares de la sal x 3, todas las aguas con crystal_waters = buried, remove o caps sin hacer pasaban):
    el .rst7, las aguas del cristal en su sitio, el modelo de agua y el campo de fuerzas, los ligandos, remove, chains y
    los caps de los extremos, los pares de la sal, la densidad y los parámetros cambiados después. -> (ok, notas,
    errores)"""
    c = sistema["configuracion"]
    g = c["general"]
    parm7 = os.path.join(destino, sistema["top"])
    ok, avisos, errores = [], [], []
    limpio_ruta = os.path.join(destino, "system_clean.pdb")
    limpio = residuos_limpio(limpio_ruta) if os.path.isfile(limpio_ruta) else None

    # el .rst7: el del build y con los átomos del .parm7
    rst7 = os.path.join(destino, sistema.get("rst7") or "")
    leido = None
    if not sistema.get("rst7") or not os.path.isfile(rst7):
        errores.append(f"{sistema.get('rst7') or 'the .rst7'} does not exist")
    else:
        if sistema.get("sha256_rst7") and sha256_fichero(rst7) != sistema["sha256_rst7"]:
            errores.append(f"{sistema['rst7']} is not the one of the build (its sha256 is another)")
        leido = coordenadas_rst7(rst7)
        if leido is None:
            avisos.append(f"{sistema['rst7']} cannot be read as text: its coordinates are not checked")
        elif leido[0] != len(top.nombres):
            errores.append(f"{sistema['rst7']} has {leido[0]} atoms and {sistema['top']} {len(top.nombres)}")
            leido = None

    # los enlaces entre átomos pesados, cerca de su r0 en el .rst7 de partida
    if leido:
        largos = enlaces_largos(parm7, leido[1])
        clave_de = {n: k for n, k, _ in num}

        def nombre(i):
            n = top.residuo_de[i] + 1
            return f"{top.residuos[n - 1]} {clave_de.get(n, n)}@{top.nombres[i]}"
        textos = [(x, f"{nombre(i)} - {nombre(j)} at {d:.1f} A (r0 {r0:.2f})") for x, i, j, d, r0 in largos]
        graves = [t for x, t in textos if x > ENLACE_LARGO_ERROR]
        leves = [t for x, t in textos if x <= ENLACE_LARGO_ERROR]
        if graves:
            errores.append(f"{len(graves)} bond{'s' if len(graves) > 1 else ''} between atoms that are not next to "
                           f"each other in {sistema['rst7']} (more than {ENLACE_LARGO_ERROR:g} A over its equilibrium "
                           f"length): {', '.join(graves[:6])}" + (f" and {len(graves) - 6} more" if len(graves) > 6
                                                                   else "")
                           + ". A [bonds] line with another residue, or a chain break without its TER? tleap bonds "
                           "them anyway and the minimization would pull them together")
        if leves:
            avisos.append(f"{len(leves)} stretched bond{'s' if len(leves) > 1 else ''} in {sistema['rst7']} (more "
                          f"than {ENLACE_LARGO_AVISO:g} A over its equilibrium length): {', '.join(leves[:6])}"
                          + (f" and {len(leves) - 6} more" if len(leves) > 6 else "")
                          + ". The minimization relaxes them: check that they are the bonds you want")
        if not largos:
            ok.append("the bonds between heavy atoms near their equilibrium length")

        # dos residuos en el mismo sitio (M2b): la minimización explotaría o los separaría en algo sin sentido, así que
        # es un error. Dos átomos que chocan sin más (M2c), un aviso: la minimización los separa
        malos = no_finitos(leido[1])
        if malos:
            errores.append(f"{malos} atom{'s' if malos > 1 else ''} of {sistema['rst7']} with coordinates that are not "
                           "finite (nan or inf)")
        encima = residuos_encima(top, leido[1])
        error, aviso = textos_encima(encima, top, clave_de, sistema["rst7"])
        if error:
            errores.append(error)
        if aviso:
            avisos.append(aviso)
        if not encima:
            ok.append(f"no two residues on top of each other in {sistema['rst7']}")

    # las aguas del cristal, donde las tiene system_clean.pdb (tras superponer los CA): addIonsRand las cambiaba por
    # iones, y numbering.txt daba su nombre a otra agua
    if leido and limpio:
        pares = []
        for k, r in enumerate(limpio):
            if "CA" in r["atomos"] and (r["resn"] in su.AMINOACIDOS or r["resn"] in su.MODIFICADOS_AMBER) \
                    and k < len(top.residuos):
                i = next((i for i in top.atomos(k) if top.nombres[i] == "CA"), None)
                if i is not None:
                    pares.append((r["atomos"]["CA"], leido[1][i]))
        aguas_limpio = [r for r in limpio if r["resn"] in su.AGUAS]
        aguas_num = [(n, k) for n, k, r in num if r in su.AGUAS]
        if len(pares) >= 3 and aguas_limpio and len(aguas_limpio) == len(aguas_num):
            import fuente  # aquí: lo demás de verify no lo necesita
            rot, tras, _ = fuente.superponer([p for p, _ in pares], [q for _, q in pares])
            o = {"R": rot, "t": tras}
            movidas = []
            for r, (n, k) in zip(aguas_limpio, aguas_num):
                i = next((i for i in top.atomos(n - 1) if top.nombres[i] == "O"), None) \
                    if 0 < n <= len(top.residuos) and top.residuos[n - 1] in su.AGUAS else None
                o_limpio = r["atomos"].get("O")
                if i is None or o_limpio is None:
                    otro = top.residuos[n - 1] if 0 < n <= len(top.residuos) else "-"
                    movidas.append(f"{k} (residue {n} of the topology is {otro})")
                    continue
                d = math.sqrt(sum((x - y) ** 2 for x, y in zip(fuente.aplicar(o, *o_limpio), leido[1][i])))
                if d > AGUA_MOVIDA:
                    movidas.append(f"{k} ({d:.1f} A away)")
            if movidas:
                varias = len(movidas) > 1
                errores.append(f"{len(movidas)} crystal water{'s are' if varias else ' is'} not where system_clean.pdb "
                               f"has {'them' if varias else 'it'} (tleap replaced {'them' if varias else 'it'} with ions, "
                               "a build before 10/2026?): "
                               + ", ".join(movidas[:6]) + (f" and {len(movidas) - 6} more" if len(movidas) > 6 else "")
                               + ". makep system build --overwrite")
            else:
                ok.append(f"the {len(aguas_num)} crystal waters where system_clean.pdb has them")

    # el modelo de agua por sus cargas (antes solo los puntos: TIP4P-Ew pasaba por OPC, SPC/E por TIP3P)
    agua = g.get("water", "opc")
    if wat and agua in CARGA_AGUA:
        cargas = [float(x) / CARGA_AMBER for x in _seccion_top(parm7, "CHARGE", 16)]
        q = min(cargas[i] for i in top.atomos(wat[0]))
        hay = min(CARGA_AGUA, key=lambda m: abs(CARGA_AGUA[m] - q))
        oh = _oh_agua(parm7, top.atomos(wat[0]))
        if abs(CARGA_AGUA[agua] - q) <= 1e-3 and agua in OH_AGUA and oh and abs(oh - OH_AGUA[agua]) > 0.003:
            otra = next((m for m, d in OH_AGUA.items() if abs(oh - d) <= 0.003), "another model")
            errores.append(f"the water has the O-H of {otra} ({oh:.4f} A), {agua} asked for")
        elif abs(CARGA_AGUA[agua] - q) <= 1e-3:
            ok.append(f"water {agua} (its charges)")
        else:
            modelo = hay if abs(CARGA_AGUA[hay] - q) <= 1e-3 else "another model"
            errores.append(f"the water has the charges of {modelo} ({q:+.5f}), {agua} asked for")
    # el campo de fuerzas de la proteína: ff19SB lleva CMAP, los demás no
    if any(r in su.AMINOACIDOS for _, _, r in num):
        with open(parm7) as f:
            cmap = any(l.startswith("%FLAG CMAP_COUNT") for l in f)
        ff = g.get("force_field", "ff19SB")
        if cmap == (ff in CON_CMAP):
            ok.append(f"{ff} ({'with' if cmap else 'without'} CMAP)")
        else:
            errores.append(f"the topology {'has' if cmap else 'does not have'} CMAP terms, and {ff} "
                           f"{'has' if ff in CON_CMAP else 'does not'}: another protein force field?")

    # los ligandos que entran, remove, chains y los caps de los extremos pedidos (con la estructura del build)
    pdb = os.path.join(carpeta, sistema.get("pdb") or g.get("pdb", ""))
    try:
        lista = su.residuos(su.leer_pdb(pdb, g.get("model")))
    except (OSError, ValueError, SystemExit):
        lista = None
        avisos.append(f"{os.path.basename(pdb)} cannot be read: the ligands, remove and chains are not checked")
    if lista is not None:
        faltan = [f"{r['resn']} {r['clave']}" for r in lista if r["tipo"] in ("ligando", "aditivo")
                  and c["ligands"].get(r["resn"]) == "yes" and su.en_sistema(c, r) and r["clave"] not in indice]
        errores += [f"[ligands] {x.split()[0]} = yes, and {x} is not in the topology" for x in faltan[:10]]
        r_ok, r_avisos, r_errores = comprobar_renombres(
            c, g, carpeta, top, indice, leido[1] if leido else None,
            (sistema.get("conf_leida") or {}).get("parameters"))
        ok, avisos, errores = ok + r_ok, avisos + r_avisos, errores + r_errores
        try:
            rangos = su.leer_remove(g.get("remove"))
        except ValueError:
            rangos = []
        quitados = [r["clave"] for r in lista if r["tipo"] != "agua" and rangos and su.quitado(r, rangos)
                    and r["clave"] in indice]
        if quitados:
            errores.append(f"remove: {', '.join(quitados[:8])} {'are' if len(quitados) > 1 else 'is'} in the topology")
        if not faltan and not quitados:
            ok.append("the ligands of [ligands], and remove")
    cadenas = None if g.get("chains", "all") == "all" else {x.strip() for x in g["chains"].split(",")}
    if cadenas is not None:
        otras = sorted({k.split(":")[0] for _, k, _ in num if ":" in k} - cadenas)
        (errores if otras else ok).append(f"chains {g['chains']}" + (f", and the topology has chain "
                                                                      f"{', '.join(otras)}" if otras else ""))
    try:
        caps = su.leer_caps(g.get("caps"))
    except ValueError:
        caps = []
    # el cap de cada extremo pedido, al lado de su residuo en numbering.txt (los del build, A:2<ACE, y los que ya
    # traía el PDB, un ACE con su propia clave)
    por_cadena = {}
    for _, k, r in num:
        if ":" in k:
            por_cadena.setdefault(k.split(":")[0], []).append((k, r))
    sin_cap = []
    for cad, res in sorted(por_cadena.items()):
        prot = [i for i, (_, r) in enumerate(res) if (r in su.AMINOACIDOS or r in su.MODIFICADOS_AMBER)
                and r not in ("ACE", "NME")]
        if not prot:
            continue
        for lado, i, vecino, cap in (("N", prot[0], prot[0] - 1, "ACE"), ("C", prot[-1], prot[-1] + 1, "NME")):
            if ("termini" in caps or f"{cad}:{lado}" in caps) and not (0 <= vecino < len(res)
                                                                        and res[vecino][1] == cap):
                sin_cap.append(f"{cad}:{lado} ({res[i][0]})")
    if sin_cap:
        errores.append(f"caps: no cap at {', '.join(sin_cap)}")
    elif caps and any(x == "termini" or x.endswith((":N", ":C")) for x in caps):
        ok.append(f"caps = {g.get('caps')}")

    # los pares de la sal, con la concentración de system.conf y las aguas que tenía la caja (las de la topología
    # menos las del cristal más las que addIonsRand cambió por iones)
    sal = float(g.get("salt", 0) or 0)
    cation, anion = g.get("cation", "Na+"), g.get("anion", "Cl-")
    cristal = [su.IONES.get(x.split()[0], x.split()[0]) for x in sistema.get("iones_cristal") or []]
    if wat:
        mas = {ion: sum(1 for r in top.residuos if r == ion) - sum(1 for x in cristal if x == ion)
               for ion in (cation, anion)}
        caja_agua = len(wat) - sum(1 for _, _, r in num if r in su.AGUAS) + mas[cation] + mas[anion]
        pares = min(mas.values())
        # la carga que neutralizan (la del soluto y la de los lípidos): los iones de más de uno sobre el otro
        esperados, como = pares_esperados(sistema, mas[anion] - mas[cation], caja_agua, sal)
        (ok if abs(pares - esperados) <= 1 else errores).append(
            f"{pares} {cation}/{anion} pairs" + (f" ({sal:g} M with {caja_agua} waters{como})"
                                                if abs(pares - esperados) <= 1
                                                else f", {esperados} expected for {sal:g} M with {caja_agua} waters"
                                                f"{como}"))

    # la densidad (una caja mal hecha: la de la membrana con setBox vdw sin empaquetado perfecto, 0,72 g/cm3)
    if leido and leido[2]:
        rho = densidad(sum(float(m) for m in _seccion_top(parm7, "MASS", 16)), leido[2])
        if rho is not None:
            (ok if rho >= DENSIDAD_MINIMA else errores).append(
                f"density {rho:.2f} g/cm3" + ("" if rho >= DENSIDAD_MINIMA else f" (less than {DENSIDAD_MINIMA:g}: "
                                                                                 "gaps in the box?)"))
        # una caja que en NPT queda demasiado estrecha para pmemd.cuda: la equilibración pararía en la GPU
        aviso, nota = aviso_caja_gpu(anchura_minima(leido[2]), bool(sistema.get("membrana")))
        if aviso:
            avisos.append(aviso)
        if nota:
            ok.append(nota)

    # los parámetros que han cambiado después del build (los de los ligandos y los sitios de MCPB.py)
    cambiados = [f for f, h in (sistema.get("parametros") or {}).items()
                 if os.path.isfile(os.path.join(carpeta, f)) and sha256_fichero(os.path.join(carpeta, f)) != h]
    if cambiados:
        avisos.append(f"{', '.join(cambiados[:4])} changed after the build: the topology has the parameters of before "
                      "(makep system build --overwrite to use them)")
    return ok, avisos, errores


def enlaces_de(top):
    """Los enlaces de la topología como conjuntos de dos átomos (calculados una vez)"""
    if not hasattr(top, "_conjunto"):
        top._conjunto = {frozenset(e) for e in top.enlaces}
    return top._conjunto


def moleculas_partidas(bloques, top):
    """Las moléculas de verdad (los átomos unidos por enlaces) frente a ATOMS_PER_MOLECULE (bloques: los átomos de
    cada una, seguidos). tleap cuenta los átomos de cada molécula, pero solo sabe escribirlos como bloques seguidos: si
    una no va seguida (un ligando covalente o un sitio de MCPB.py detrás de otras moléculas: el MOV de KRAS detrás del
    segundo tramo, el SAM y el SF4 de 3CB8 detrás de un tramo corto), sus bloques ya no son moléculas y MMPBSA.py da
    INCONSISTENCIES EXIST (KRAS con sotorasib, el estudio de usuarios del 04/11/2026). -> ([[residuos (desde 0)] de
    cada molécula que no va seguida], cuántos bloques no son una molécula entera)"""
    padre = list(range(len(top.nombres)))

    def raiz(a):
        while padre[a] != a:
            padre[a] = padre[padre[a]]
            a = padre[a]
        return a

    for a, b in top.enlaces:
        ra, rb = raiz(a), raiz(b)
        if ra != rb:
            padre[max(ra, rb)] = min(ra, rb)
    tam, ultimo = {}, {}
    for i in range(len(padre)):
        r = raiz(i)
        tam[r] = tam.get(r, 0) + 1
        ultimo[r] = i
    # la raíz de cada molécula es su primer átomo (se une siempre a la menor): seguida si va de r a r + tamaño - 1
    partidas = [sorted({top.residuo_de[i] for i in range(len(padre)) if raiz(i) == r})
                for r in sorted(tam) if ultimo[r] - r + 1 != tam[r]]
    malos, inicio = 0, 0
    for n in bloques:
        r = raiz(inicio) if inicio < len(padre) else -1
        if r != inicio or tam[r] != n or ultimo[r] != inicio + n - 1:
            malos += 1
        inicio += n
    if inicio != len(padre):
        malos += 1
    return partidas, malos


def nombre_residuos(residuos, top, clave_de, maximo=6):
    """'A:1-A:104 and MOV A:303' de unos residuos (desde 0) de la topología, por sus claves del PDB (clave_de: número
    del top -> clave de numbering.txt): un tramo seguido con aminoácidos, de su primera a su última clave (sin los
    caps); uno sin ellos (ligandos, el SAM y el SF4 de un sitio de MCPB.py), cada residuo con su nombre"""
    tramos = []
    for r in residuos:
        if tramos and tramos[-1][-1] == r - 1:
            tramos[-1].append(r)
        else:
            tramos.append([r])
    def clave(r):
        return clave_de.get(r + 1) or f"residue {r + 1} of the topology"

    partes = []
    for t in tramos:
        dentro = [r for r in t if top.residuos[r] not in ("ACE", "NME", "NHE")] or t
        if any(top.residuos[r] in su.AMINOACIDOS for r in dentro):
            partes.append(clave(dentro[0]) if len(dentro) == 1 else f"{clave(dentro[0])}-{clave(dentro[-1])}")
        else:
            partes += [f"{top.residuos[r]} {clave(r)}" for r in dentro]
    if len(partes) > maximo:
        partes = partes[:maximo - 1] + [f"{len(partes) - maximo + 1} more"]
    return partes[0] if len(partes) == 1 else ", ".join(partes[:-1]) + " and " + partes[-1]


def informe(nombre, ok, avisos, errores):
    """Las líneas de makep system verify de un estado"""
    lin = [f"{nombre}: " + ("ERROR, the topology does not have what was asked for" if errores else
                            "the topology has what was asked for")]
    lin += [f"  ok: {x}" for x in ok]
    lin += [f"  note: {x}" for x in avisos]
    lin += [f"  ERROR: {x}" for x in errores]
    return lin
