# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Restricciones de la minimización y la equilibración de un sistema con membrana, como CHARMM-GUI Membrane Builder (sus
entradas de Amber: step6.0_minimization, step6.1 ... step6.6_equilibration y su README): en el portal (Python 3.7) y
en el nodo (python restricciones.py ...).

- Posicionales (ntr=1 con la entrada de grupos de Amber, como CHARMM-GUI: varios pesos en un mismo paso, que
  restraintmask no deja): la cadena principal de la proteína (N, CA, C, O), el resto de sus átomos pesados, los de
  los ligandos, los iones metálicos del cristal y las aguas que los coordinan, y la cabeza de cada lípido (sus P; un
  esterol, su O). Referencia: la estructura de partida (-ref)
- De diedros (nmropt=1, DISANG): la configuración de cada centro quiral de los lípidos (el C2 del glicerol, los C del
  inositol...) y cada doble enlace de sus colas (cis), con el valor que tienen en la estructura de partida (la de
  packmol-memgen es la buena: con solapes, al minimizar o en los primeros ps, un cis puede pasar a trans o un centro
  invertirse, y la dinámica no lo deshace)

Pasos (PASOS, los de CHARMM-GUI: 6.1 y 6.2 en NVT con dt 1 fs, 6.3 en NPT, 6.4-6.6 con dt 2 fs) y después el NPT de
5 ns sin restricciones de siempre (eq_press). La minimización (makep min) lleva los diedros con FC_MIN.

Sin membrana (PASOS_AGUA): las mismas posicionales de la proteína y los ligandos al calentar, que se sueltan en dos
pasos de NPT antes de eq_press (sin diedros).

    python restricciones.py diedros --top x.parm7 --coords x.rst7 --fc 250 --out min.rest
    python restricciones.py eq --top x.parm7 --coords x_min2.rst [--extra restraints_k10.list]
"""

import argparse
import math
import re
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from utils import (AGUAS, Z_METALES, residuos_top, con_membrana, proteina_top, leer_sistema,  # noqa: E402
                   netcdf_numeros)
# la topología (Top, qué es lípido y qué proteína, los aminoácidos de config.py): ANA8
from topologia import _CFG, AMINO_ACIDS, MEMBRANE_RESIDUES, lipidos_de, proteina_de, Top  # noqa: E402,F401


NO_LIGANDOS = set(_CFG.RES_TO_AVOID) | set(AGUAS)

# Los pasos de CHARMM-GUI: peso (kcal/mol/Å²) de la cadena principal, del resto de la proteína y los ligandos y de
# las cabezas de los lípidos, y fuerza de los diedros (kcal/mol/rad²; su README: 250, 100, 50, 50, 25 y nada en 6.6)
PASOS = [
    {"nombre": "eq_heat", "npt": False, "dt": 0.001, "ps": 125, "bb": 10.0, "sc": 5.0, "lip": 2.5, "fc": 250.0},
    {"nombre": "eq_step2", "npt": False, "dt": 0.001, "ps": 125, "bb": 5.0, "sc": 2.5, "lip": 2.5, "fc": 100.0},
    {"nombre": "eq_step3", "npt": True, "dt": 0.001, "ps": 125, "bb": 2.5, "sc": 1.0, "lip": 1.0, "fc": 50.0},
    {"nombre": "eq_step4", "npt": True, "dt": 0.002, "ps": 500, "bb": 1.0, "sc": 0.5, "lip": 0.5, "fc": 50.0},
    {"nombre": "eq_step5", "npt": True, "dt": 0.002, "ps": 500, "bb": 0.5, "sc": 0.1, "lip": 0.1, "fc": 25.0},
    {"nombre": "eq_step6", "npt": True, "dt": 0.002, "ps": 500, "bb": 0.1, "sc": 0.0, "lip": 0.0, "fc": 0.0},
]
FC_MIN = 250.0         # diedros de los lípidos en la minimización (step6.0 de CHARMM-GUI)
CALENTAR_PS = 100      # el primer paso sube de 0 K a la temperatura en estos ps (CHARMM-GUI empieza ya a ella)
# Un sistema en agua: calentar (0 -> T en CALENTAR_AGUA_PS y el resto del paso a T, NVT) con los pesados del soluto
# sujetos y soltarlos en dos pasos de NPT antes del NPT libre (eq_press). Sin ellas, un ligando de Kd mM, un cofactor
# trasplantado o un lazo de un modelo se podían ir en el calentamiento (1 ns sin nada) sin que se viera
PASOS_AGUA = [
    {"nombre": "eq_heat", "npt": False, "dt": 0.002, "ps": 1000, "bb": 10.0, "sc": 5.0, "lip": 0.0, "fc": 0.0},
    {"nombre": "eq_step2", "npt": True, "dt": 0.002, "ps": 500, "bb": 2.5, "sc": 1.0, "lip": 0.0, "fc": 0.0},
    {"nombre": "eq_step3", "npt": True, "dt": 0.002, "ps": 500, "bb": 0.5, "sc": 0.1, "lip": 0.0, "fc": 0.0},
]
CALENTAR_AGUA_PS = 500
# El último paso de toda equilibración de makep: 5 ns de NPT libre (el de un derivado, con restricciones)
PASO_FINAL = "eq_press"
# Los protocolos de la equilibración: sus pasos en orden (los .in y las salidas <name>_<paso>.o/.rst de sub_eq.sh) y lo
# que de él dicen replicas.json y makep replicas. water y membrane, los de makep replicas (escribir_in_pasos);
# classic, el de antes sin restricciones (menú 5.2), y own, los .in propios de la carpeta del sistema (los mismos
# nombres, {} son los .in); derived, la relajación de una réplica de un proyecto derivado (derivacion.pasos_relajacion,
# tras la minimización localizada de eq_min.in)
PROTOCOLOS = {
    "water": {"pasos": tuple(p["nombre"] for p in PASOS_AGUA) + (PASO_FINAL,),
              "texto": "standard (1 ns heating with the solute restrained, 1 ns NPT releasing it, then 5 ns NPT)"},
    "membrane": {"pasos": tuple(p["nombre"] for p in PASOS) + (PASO_FINAL,),
                 "texto": "membrane (6 steps releasing restraints, as CHARMM-GUI, + 5 ns NPT)"},
    "classic": {"pasos": ("eq_heat", PASO_FINAL),
                "texto": "classic (1 ns heating without restraints, then 5 ns NPT)"},
    "own": {"pasos": ("eq_heat", PASO_FINAL), "texto": "own ({} from the folder)"},
    "derived": {"pasos": ("eq_heat", "eq_step2", "eq_step3", PASO_FINAL),
                "texto": "derived (localized minimization around the new ligand, then a restrained relaxation)"},
}
CADENA_PRINCIPAL = {"N", "CA", "C", "O"}
# Un agua cuyo O está a menos de esto de un metal sujeto en la estructura de partida va con él: el corte del review
# (su.CORTE_METAL, 2,8 Å, metal_waters) y lo que se acerca al minimizar
AGUA_METAL = 3.0
TITULOS = {"bb": "makep protein backbone", "sc": "makep protein side chains and ligands", "lip": "makep lipid heads"}


def atomos_restringidos(top, coords=None):
    """{"bb": [...], "sc": [...], "lip": [...], "iones": [...], "aguas": [...]} (índices desde 0): la cadena principal
    de la proteína, el resto de sus átomos pesados, los de los ligandos y los iones metálicos (sc), y la cabeza de cada
    lípido (sus P o, si no tiene, sus O: un esterol). Los iones metálicos son los del cristal, también un MG (que va en
    RES_TO_AVOID: antes calentaba suelto y podía dejar su sitio) y no los alcalinos ni los haluros (los de la
    disolución, que se cambian). Con coords (la estructura de partida), también el O de las aguas que coordinan un
    metal sujeto (a AGUA_METAL: las de metal_waters; las dos del Mg2+ del GCP de KRAS). iones y aguas: los de sc que
    son eso (para decirlo)"""
    grupos = {"bb": [], "sc": [], "lip": [], "iones": [], "aguas": []}
    aguas = []
    lipidos = lipidos_de(top)
    proteina = proteina_de(top)
    for r, nombre in enumerate(top.residuos):
        if nombre in lipidos:
            continue
        atomos = list(top.atomos(r))
        if len(atomos) == 1 and top.z[atomos[0]] in Z_METALES:  # un ion metálico: MG, ZN, CA...
            grupos["sc"].append(atomos[0])
            grupos["iones"].append(atomos[0])
            continue
        if nombre in AGUAS:
            aguas += [i for i in atomos if top.z[i] == 8]
        if nombre in NO_LIGANDOS:
            continue
        for i in atomos:
            if top.z[i] > 1:
                es_bb = r in proteina and top.nombres[i] in CADENA_PRINCIPAL
                grupos["bb" if es_bb else "sc"].append(i)
    metales = [coords[i] for i in grupos["sc"] if top.z[i] in Z_METALES] if coords else []
    for o in aguas if metales else []:
        x = coords[o]
        if any(sum((x[k] - m[k]) ** 2 for k in range(3)) <= AGUA_METAL ** 2 for m in metales):
            grupos["sc"].append(o)
            grupos["aguas"].append(o)
    for residuos in top.moleculas_lipido():
        todos = [i for r in residuos for i in top.atomos(r)]
        cabeza = [i for i in todos if top.z[i] == 15] or [i for i in todos if top.z[i] == 8][:1]
        grupos["lip"] += cabeza
    return grupos


def tramos(indices):
    """[0, 1, 2, 5, 7, 8] -> [(1, 3), (6, 6), (8, 9)] (desde 1, como los lee Amber)"""
    res = []
    for i in sorted(indices):
        if res and i + 1 == res[-1][1] + 1:
            res[-1][1] = i + 1
        else:
            res.append([i + 1, i + 1])
    return [tuple(x) for x in res]


def texto_grupos(grupos, pesos):
    """La entrada de grupos de Amber (ntr=1 sin restraintmask) con los grupos de peso > 0, o '' si no hay ninguno.
    Rangos de átomos (ATOM a b), 4 por línea (< 80 caracteres: sander lee más, pmemd por si acaso)"""
    lineas = []
    for clave in ("bb", "sc", "lip"):
        if not pesos.get(clave) or not grupos.get(clave):
            continue
        lineas += [TITULOS[clave], f"{pesos[clave]:.1f}"]
        rangos = tramos(grupos[clave])
        for k in range(0, len(rangos), 4):
            lineas.append("ATOM " + " ".join(f"{a} {b}" for a, b in rangos[k:k + 4]))
        lineas.append("END")
    return "\n".join(lineas + ["END"]) + "\n" if lineas else ""


def nombre_sc(grupos):
    """Lo que lleva el grupo sc, para los comentarios de los .in (y de ahí methods.txt): 'side chains and ligands',
    con los iones metálicos y sus aguas si los hay"""
    if not grupos.get("iones") and not grupos.get("aguas"):
        return "side chains and ligands"
    if not grupos.get("aguas"):
        return "side chains, ligands and metal ions"
    return ("side chains, ligands, metal ions and the waters bound to metals" if grupos.get("iones")
            else "side chains, ligands and the waters bound to metals")


# ------------------------------------------------------------------------------------------------ diedros
def diedros_lipidos(top):
    """[(a, b, c, d, tipo)] (índices desde 0) de los lípidos: cada centro quiral (un C con 4 vecinos y como mucho un H:
    el diedro de tres de sus vecinos pesados alrededor de él, como el C3-C1-C2-O21 de CHARMM-GUI) y cada doble enlace
    C=C de las colas (dos C con 3 vecinos, sin O: el diedro de los C de la cadena a cada lado)"""
    res = []
    lipidos = lipidos_de(top)
    lipido = [top.residuos[top.residuo_de[i]] in lipidos for i in range(len(top.nombres))]
    for c, es in enumerate(lipido):
        if not es or top.z[c] != 6:
            continue
        vec = top.vecinos[c]
        pesados = sorted(v for v in vec if top.z[v] > 1)
        if len(vec) == 4 and len(pesados) >= 3:
            res.append((pesados[0], pesados[1], c, pesados[2], "chiral"))
        if len(vec) == 3 and not any(top.z[v] == 8 for v in vec):
            for d in vec:
                if d > c and lipido[d] and top.z[d] == 6 and len(top.vecinos[d]) == 3 \
                        and not any(top.z[v] == 8 for v in top.vecinos[d]):
                    a = [v for v in pesados if v != d]
                    b = sorted(v for v in top.vecinos[d] if v != c and top.z[v] > 1)
                    if a and b:
                        res.append((a[0], c, d, b[0], "double"))
    return res


def diedro(p1, p2, p3, p4):
    """Ángulo diedro (grados, -180..180)"""
    b0 = [p1[k] - p2[k] for k in range(3)]
    b1 = [p3[k] - p2[k] for k in range(3)]
    b2 = [p4[k] - p3[k] for k in range(3)]
    n1 = math.sqrt(sum(x * x for x in b1)) or 1.0
    b1 = [x / n1 for x in b1]
    v = [b0[k] - sum(b0[j] * b1[j] for j in range(3)) * b1[k] for k in range(3)]
    w = [b2[k] - sum(b2[j] * b1[j] for j in range(3)) * b1[k] for k in range(3)]
    x = sum(v[k] * w[k] for k in range(3))
    cruz = [b1[1] * v[2] - b1[2] * v[1], b1[2] * v[0] - b1[0] * v[2], b1[0] * v[1] - b1[1] * v[0]]
    y = sum(cruz[k] * w[k] for k in range(3))
    return math.degrees(math.atan2(y, x))


def leer_coordenadas(ruta):
    """[(x, y, z)] de un restart o inpcrd de Amber: NetCDF (utils.netcdf_numeros) o de texto. Sin numpy: también lo
    llama el portal (protocolo.coordenadas_partida: makep replicas), cuyo python3 puede no tenerlo"""
    with open(ruta, "rb") as f:
        datos = f.read(3)
        if datos == b"CDF":
            datos += f.read()
    if datos[:3] == b"CDF":
        plano = netcdf_numeros(ruta, datos, "coordinates", todas=True)
        if plano is None:
            raise ValueError(f"{ruta} has no coordinates")
        return [tuple(plano[i:i + 3]) for i in range(0, len(plano), 3)]
    with open(ruta, errors="replace") as f:
        f.readline()
        n = int(f.readline().split()[0])
        valores = []
        while len(valores) < 3 * n:
            linea = f.readline()
            if not linea:
                break
            valores += [float(linea[k:k + 12]) for k in range(0, len(linea.rstrip("\n")), 12)
                        if linea[k:k + 12].strip()]
    return [tuple(valores[3 * i:3 * i + 3]) for i in range(n)]


def texto_rest(diedros, coords, fc):
    """El fichero DISANG: una restricción de diedro por cada uno, con su valor en coords (r2 = r3 = el valor, sin
    margen, como CHARMM-GUI; r1 y r4 a ±180)"""
    lineas = [f"# makep: {len(diedros)} lipid dihedral restraints (chiral centres and cis double bonds), "
              f"{fc:g} kcal/mol/rad2, at their values in the starting structure"]
    for a, b, c, d, _ in diedros:
        x = diedro(coords[a], coords[b], coords[c], coords[d])
        lineas.append(f" &rst iat={a + 1},{b + 1},{c + 1},{d + 1}, r1={x - 180:.2f}, r2={x:.2f}, r3={x:.2f}, "
                      f"r4={x + 180:.2f}, rk2={fc:g}, rk3={fc:g}, /")
    return "\n".join(lineas) + "\n"


def escribir_rest(ruta, top, coords, fc, extra=None):
    """DISANG con los diedros de los lípidos (y, detrás, las restricciones de extra: el .list de --restraints)"""
    texto = texto_rest(diedros_lipidos(top), coords, fc) if fc else "# makep: no lipid dihedral restraints\n"
    if extra:
        with open(extra) as f:
            texto += f.read()
    with open(ruta, "w") as f:
        f.write(texto)


# ------------------------------------------------------------------------------------------------ minimización
# Las bellymask de los dos primeros pasos y min0.in: las usan el portal (makep min, menú 5.1) y sub_min.sh
# sander no lee una máscara de más de 256 caracteres
MAX_MASCARA = 250


def rangos(numeros):
    """[3, 4, 5, 9] -> '3-5,9'"""
    tramos = []
    for n in sorted(set(numeros)):
        if tramos and n == tramos[-1][1] + 1:
            tramos[-1][1] = n
        else:
            tramos.append([n, n])
    return ",".join(f"{a}-{b}" if b > a else str(a) for a, b in tramos)


def mascaras_min(top, libres=()):
    """bellymask de los dos primeros pasos de la minimización: (H de la proteína, aguas y lípidos: con membrana, los
    lípidos se relajan con el agua). Con el top, por rangos de residuos; sin él (makep min con el build aún en cola),
    por nombres de residuo (en el orden de config.py). La usan makep min y el menú 5.1 (antes el menú leía el top con su propio lector, que
    juntaba nombres de 4 letras seguidos, y solo soltaba el agua: con membrana, los lípidos quedaban quietos).
    libres: residuos (número del top) con la cadena lateral reconstruida por tleap, que se mueven ya en el primer
    paso (system.json, reconstruidos_tleap), si caben en la máscara"""
    if top and os.path.exists(top):
        etiquetas = residuos_top(top)
        prot = proteina_top(etiquetas, AMINO_ACIDS, top)
        # el agua con cualquiera de sus nombres (utils.AGUAS: WAT, TIP3, SOL...): con "WAT" solo, un top de otro
        # origen paraba con "no water residues"
        agua = [i for i, r in enumerate(etiquetas, start=1) if r in AGUAS]
        if not prot or not agua:
            raise ValueError(f"{top}: " + ("no protein residues" if not prot else "no water residues"))
        # del primer lípido o agua al último (los iones que addIonsRand pone entre las aguas, también: así la máscara
        # es corta, que sander no lee más de 256 caracteres)
        lipidos = set(MEMBRANE_RESIDUES) if con_membrana(etiquetas, MEMBRANE_RESIDUES) else set()
        solvente = [i for i, r in enumerate(etiquetas, start=1) if r in AGUAS or r in lipidos]
        mascara_h = f":{prot[0]}-{prot[-1]}&@H="
        if libres:
            con_libres = f"({mascara_h})|(:{rangos(libres)}&!@N,CA,C,O)"
            if len(con_libres) <= MAX_MASCARA:
                mascara_h = con_libres
        return mascara_h, f":{solvente[0]}-{solvente[-1]}"
    # los nombres con "-" o "+" (PH- de Lipid21, los iones de la disolución) con el comodín: en una máscara "-" sería
    # un rango. Antes se quedaban fuera: los iones y las cabezas PH- quietos en el segundo paso, como con el top no
    nombres = ["WAT", "Na=", "Cl=", "K="] + [r.rstrip("+-") + "=" if r[-1] in "+-" else r
                                             for r in _CFG.MEMBRANE_RESIDUES]
    return ":" + ",".join(_CFG.AMINO_ACIDS) + "&@H=", ":" + ",".join(dict.fromkeys(nombres))


def mascaras_min_libres(top, de_tleap=(), de_min_free=()):
    """mascaras_min con las cadenas laterales que se mueven ya en el primer paso: las que reconstruyó tleap (de_tleap)
    y las de [general] min_free (de_min_free), números del top. Si no caben todas en la máscara (sander no lee más de
    256 caracteres), las de tleap solas y, si tampoco, ninguna (se mueven en min2). Antes, con muchas en min_free se
    quedaban fuera también las de tleap que cabían solas. -> (máscara de los H, la del agua, ¿van las de tleap?, ¿van
    las de min_free?)"""
    de_tleap, de_min_free = sorted(set(de_tleap)), sorted(set(de_min_free) - set(de_tleap))
    todas = (de_tleap + de_min_free, (bool(de_tleap), bool(de_min_free)))
    for libres, van in (todas, (de_tleap, (True, False))):
        if not libres:
            continue
        mascara_h, mascara_agua = mascaras_min(top, libres)
        if "!@N,CA,C,O" in mascara_h:
            return (mascara_h, mascara_agua) + van
    return mascaras_min(top) + (False, False)


def texto_min0(mascara_h, de_tleap=None, min_free=()):
    """min0.in: los H de la proteína y las cadenas laterales que van en la máscara: las que reconstruyó tleap (de_tleap;
    None: si la máscara lleva cadenas laterales, como antes) y las de min_free (sus claves, 'A:20'). La cabecera dice
    cuáles: methods.txt la copia (antes decía "rebuilt by tleap" también de las de min_free)"""
    de_tleap = ("!@N,CA,C,O" in mascara_h and not min_free) if de_tleap is None else de_tleap
    return ("#\n"
            "# Minimization of the protein hydrogens"
            + (" and the side chains rebuilt by tleap" if de_tleap else "")
            + (f" and the side chains of {', '.join(min_free)} (min_free)" if min_free else "") + "\n"
            "#\n"
            "&cntrl\n"
            "  imin=1, maxcyc=10000, ncyc=2000,\n"
            "  drms=0.001, ntb=1, ntp=0, cut=10.0,\n"
            "  ibelly=1,\n"
            f"  bellymask='{mascara_h}',\n"
            "&end\n")


def reconstruidos(bdir, min_free=True):
    """Residuos (número del top) cuya cadena lateral se mueve ya en min0: las que puso tleap (system.json del build,
    reconstruidos_tleap) y las de [general] min_free (system.json, min_free: las que tenía system.conf al montar.
    min_free False: sin ellas, si el que llama las lee de system.conf)"""
    m = leer_sistema(bdir) or {}
    try:
        # y las de [general] min_free de system.conf (las que eligió el usuario), que el build apunta
        return sorted({x["top"] for x in (m.get("reconstruidos_tleap") or [])
                       + ((m.get("min_free") or []) if min_free else [])})
    except (KeyError, TypeError):
        return []


def min_free_build(bdir):
    """[(número del top, clave)] de las cadenas laterales de [general] min_free que apuntó el build (system.json)"""
    try:
        return [(x["top"], x["clave"]) for x in (leer_sistema(bdir) or {}).get("min_free") or []]
    except (KeyError, TypeError):
        return []


def escribir_min0(top, bdir, ruta="min0.in"):
    """min0.in de un makep min enviado con el build en cola (sub_min.sh, al empezar): con el top y las cadenas
    laterales que reconstruyó tleap (system.json del build), las que el portal aún no sabía. Antes min0 llevaba solo
    los H de la proteína por nombres, y una cadena reconstruida encima de otro residuo quedaba fija (HDAC8, estudio de
    usuarios del 04/11/2026). -> lo que dice el job"""
    if not os.path.isfile(top):  # sin él, mascaras_min daría la de nombres: la de antes
        raise OSError(f"{top} does not exist")
    libres, suyas = reconstruidos(bdir, min_free=False), min_free_build(bdir)
    mascara_h, _, van_tleap, van_suyas = mascaras_min_libres(top, libres, [n for n, _ in suyas])
    with open(ruta, "w") as f:
        f.write(texto_min0(mascara_h, van_tleap, [k for _, k in suyas] if van_suyas else ()))
    fuera = (f"The {len(libres)} side chains rebuilt by tleap" if libres and not van_tleap else "") \
        + (" and t" if libres and not van_tleap and suyas and not van_suyas else "T" if suyas and not van_suyas
           else "") + (f"he {len(suyas)} of min_free" if suyas and not van_suyas else "")
    return (f"{ruta}: protein hydrogens"
            + (f" and the {len(libres)} side chains rebuilt by tleap" if van_tleap else "")
            + (f" and the side chains of min_free ({', '.join(k for _, k in suyas)})" if van_suyas else "")
            + (f". {fuera} do not fit in the mask: they move in min2 (the whole system)" if fuera else ""))


def main(argv=None):
    p = argparse.ArgumentParser(description="Restraints of a membrane system (lipid dihedrals, as CHARMM-GUI), and "
                                            "min0.in of a minimization submitted before its build finished")
    p.add_argument("modo", choices=["diedros", "eq", "min0"])
    p.add_argument("--top", required=True)
    p.add_argument("--coords", default=None, help="Starting structure: the values of the dihedrals")
    p.add_argument("--fc", type=float, default=FC_MIN)
    p.add_argument("--out", default="min.rest")
    p.add_argument("--extra", default=None, help="Restraint file to add to each one (--restraints of makep)")
    p.add_argument("--build", default=None, help="min0: the build folder (its system.json)")
    args = p.parse_args(argv)
    if args.modo == "min0":
        try:
            print(escribir_min0(args.top, args.build or "."))
        except (OSError, ValueError) as e:
            print(f"ERROR: min0.in: {e}")
            return 1
        return 0
    if not args.coords:
        p.error("--coords is needed")
    top = Top(args.top)
    coords = leer_coordenadas(args.coords)
    if len(coords) != len(top.nombres):
        print(f"ERROR: {args.coords} has {len(coords)} atoms and {args.top} {len(top.nombres)}")
        return 1
    n = len(diedros_lipidos(top))
    if args.modo == "diedros":
        escribir_rest(args.out, top, coords, args.fc, args.extra)
        print(f"{args.out}: {n} lipid dihedral restraints ({args.fc:g} kcal/mol/rad2)")
        return 0
    for paso in PASOS:  # todos (el .in de cada paso lo lee): sin fuerza, sin restricciones
        escribir_rest(f"{paso['nombre']}.rest", top, coords, paso["fc"], args.extra)
    print(f"Lipid dihedral restraints (chiral centres and cis double bonds): {n}, released in "
          + ", ".join(f"{p['fc']:g}" for p in PASOS) + " kcal/mol/rad2")
    return 0


if __name__ == "__main__":
    sys.exit(main())
