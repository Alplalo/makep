# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: GPL-3.0-or-later

"""
El término 12-6-4 de Li y Merz para los iones no enlazados ([metals] X = nonbonded 1264 de system.conf), en el build.
El 12-6 de un ion divalente se queda corto con los dadores cargados: en 4DST, el Mg2+ con los O del GCP a 1,85-1,89 Å
(2,17-2,19 en el cristal); con el 12-6-4, 1,94-1,98 (ronda 9 del cluster). Dos partes, las dos sin ParmEd (al guardar
reordena los átomos de una molécula que no está seguida: el HMR y los 1-4 de los sitios también van por texto):

- el 12-6 del ion, el del set 12-6-4 de su agua (frcmod.ionslm_1264_opc...: el Mg2+ con 1,405 Å y 0,0165 kcal/mol en
  OPC, frente a 1,330 y 0,0072 del CM): un frcmod con solo los tipos de esos iones (texto_frcmod), que tleap carga
  detrás del leaprc del agua. Los demás iones (Na+, Cl-) siguen con el de su agua
- el C4 (LENNARD_JONES_CCOEF del parm7, ccoef y anadir_ccoef): lo de add12_6_4 de ParmEd (tools/add1264.py) entre el
  tipo del ion y cada tipo del sistema, C4 del ion con el agua / 1,444 x la polarizabilidad del otro tipo
  (lj_1264_pol.dat de Amber), y con el oxígeno del agua (OW), el C4 del ion con el agua. Un tipo que lj_1264_pol.dat no
  tiene (los de GAFF2 c5, c6, nz...: con ellos ParmEd para) toma la del primero de sus EQUA de PARMCHK.DAT que la tenga
  (c5 -> c3, nz -> n4), y si no hay ninguno (hb, los de MCPB.py), error

Amber 26 (pmemd y sander) lee la sección solo. cpptraj se cae al recortar un top con ella: utils.entrada_cpptraj_1264.
Biblioteca estándar y Python 3.7: lo importa sistema_utils (el portal) para AGUAS.
"""

import os
import re
import shutil

from utils import _seccion_top, escribir_atomico, CCOEF_1264, CARGA_AMBER

WATER_POL = 1.444  # Å^3: la polarizabilidad del agua de add12_6_4 (ParmEd)
# El set 12-6-4 de Li y Merz de cada agua de makep (el 12-6 del ion; spceb no tiene)
FRCMOD_1264 = {"opc": ("frcmod.ionslm_1264_opc",), "opc3": ("frcmod.ionslm_1264_opc3",),
               "tip3p": ("frcmod.ions234lm_1264_tip3p", "frcmod.ions1lm_1264_tip3p"),
               "spce": ("frcmod.ions234lm_1264_spce", "frcmod.ions1lm_1264_spce"),
               "tip4pew": ("frcmod.ions234lm_1264_tip4pew", "frcmod.ions1lm_1264_tip4pew"),
               "fb3": ("frcmod.ionslm_1264_fb3",), "fb4": ("frcmod.ionslm_1264_fb4",)}
AGUAS = tuple(FRCMOD_1264)
FRCMOD = "ions_1264.frcmod"  # el que escribe el build en su carpeta
# El C4 (kcal/mol·Å^4) de cada ion multivalente con el agua: DEFAULT_C4_PARAMS de ParmEd 4.3.1 (Li y Merz 2014, Li,
# Song y Merz 2015, Li et al. 2020 y 2021), el elemento y la carga
C4_AGUA = {
    "tip3p": {"Be2": 186.5, "Mg2": 132.9, "Ca2": 87.3, "V2": 195.7, "Cr2": 136.8, "Mn2": 146.1, "Fe2": 163,
        "Co2": 209.7, "Ni2": 212.8, "Cu2": 290.9, "Zn2": 231.6, "Sr2": 82.7, "Cd2": 185.6, "Sn2": 187.9, "Ba2": 71.9,
        "Hg2": 288.8, "Al3": 399, "Cr3": 258, "Fe3": 428, "Y3": 216, "In3": 347, "La3": 152, "Ce3": 230, "Pr3": 264,
        "Nd3": 213, "Sm3": 230, "Eu3": 259, "Gd3": 198, "Tb3": 235, "Dy3": 207, "Er3": 251, "Tm3": 282, "Lu3": 249,
        "Tl3": 456, "Zr4": 761, "Ce4": 706, "Hf4": 827, "Th4": 512, "U4": 1034, "Pu4": 828},
    "tip4pew": {"Be2": 228.5, "Mg2": 180.5, "Ca2": 128, "V2": 244.8, "Cr2": 177.4, "Mn2": 192.3, "Fe2": 201.1,
        "Co2": 252.8, "Ni2": 259.2, "Cu2": 339.2, "Zn2": 272.3, "Sr2": 118.9, "Cd2": 233.7, "Sn2": 231.4,
        "Ba2": 112.5, "Hg2": 335.2, "Al3": 488, "Cr3": 322, "Fe3": 519, "Y3": 294, "In3": 425, "La3": 243,
        "Ce3": 315, "Pr3": 348, "Nd3": 297, "Sm3": 314, "Eu3": 345, "Gd3": 280, "Tb3": 313, "Dy3": 298, "Er3": 328,
        "Tm3": 356, "Lu3": 331, "Tl3": 535, "Zr4": 895, "Ce4": 835, "Hf4": 956, "Th4": 625, "U4": 1183, "Pu4": 972},
    "spce": {"Be2": 188.1, "Mg2": 122.2, "Ca2": 89, "V2": 206.6, "Cr2": 131.2, "Mn2": 154.9, "Fe2": 155.4,
        "Co2": 209.2, "Ni2": 205.2, "Cu2": 304.4, "Zn2": 231.2, "Sr2": 96.3, "Cd2": 198.8, "Sn2": 201.1, "Ba2": 85.8,
        "Hg2": 300.2, "Al3": 406, "Cr3": 254, "Fe3": 442, "Y3": 209, "In3": 349, "La3": 165, "Ce3": 242, "Pr3": 272,
        "Nd3": 235, "Sm3": 224, "Eu3": 273, "Gd3": 186, "Tb3": 227, "Dy3": 206, "Er3": 247, "Tm3": 262, "Lu3": 247,
        "Tl3": 455, "Zr4": 760, "Ce4": 694, "Hf4": 810, "Th4": 513, "U4": 1043, "Pu4": 828},
    "opc3": {"Be2": 186, "Mg2": 117, "Ca2": 76, "V2": 201, "Cr2": 109, "Mn2": 137, "Fe2": 131, "Co2": 182,
        "Ni2": 207, "Cu2": 269, "Zn2": 199, "Sr2": 85, "Cd2": 200, "Sn2": 188, "Ba2": 77, "Hg2": 276, "Al3": 363,
        "Cr3": 209, "Fe3": 429, "Y3": 192, "In3": 330, "La3": 131, "Ce3": 215, "Pr3": 255, "Nd3": 184, "Sm3": 188,
        "Eu3": 233, "Gd3": 164, "Tb3": 199, "Dy3": 183, "Er3": 228, "Tm3": 246, "Lu3": 222, "Tl3": 437, "Zr4": 707,
        "Ce4": 653, "Hf4": 718, "Th4": 452, "U4": 980, "Pu4": 817},
    "opc": {"Be2": 214, "Mg2": 127, "Ca2": 86, "V2": 239, "Cr2": 132, "Mn2": 175, "Fe2": 154, "Co2": 204, "Ni2": 212,
        "Cu2": 291, "Zn2": 225, "Sr2": 87, "Cd2": 219, "Sn2": 199, "Ba2": 78, "Hg2": 289, "Al3": 399, "Cr3": 243,
        "Fe3": 531, "Y3": 260, "In3": 413, "La3": 165, "Ce3": 289, "Pr3": 311, "Nd3": 243, "Sm3": 236, "Eu3": 279,
        "Gd3": 222, "Tb3": 256, "Dy3": 243, "Er3": 298, "Tm3": 314, "Lu3": 289, "Tl3": 479, "Zr4": 804, "Ce4": 789,
        "Hf4": 847, "Th4": 598, "U4": 1123, "Pu4": 941},
    "fb3": {"Be2": 193, "Mg2": 128, "Ca2": 92, "V2": 212, "Cr2": 138, "Mn2": 149, "Fe2": 157, "Co2": 192, "Ni2": 223,
        "Cu2": 279, "Zn2": 217, "Sr2": 91, "Cd2": 201, "Sn2": 205, "Ba2": 78, "Hg2": 289, "Al3": 387, "Cr3": 232,
        "Fe3": 446, "Y3": 218, "In3": 343, "La3": 155, "Ce3": 251, "Pr3": 291, "Nd3": 211, "Sm3": 218, "Eu3": 261,
        "Gd3": 191, "Tb3": 226, "Dy3": 219, "Er3": 256, "Tm3": 285, "Lu3": 250, "Tl3": 464, "Zr4": 769, "Ce4": 701,
        "Hf4": 787, "Th4": 507, "U4": 1044, "Pu4": 817},
    "fb4": {"Be2": 227, "Mg2": 133, "Ca2": 109, "V2": 234, "Cr2": 159, "Mn2": 181, "Fe2": 187, "Co2": 206,
        "Ni2": 218, "Cu2": 313, "Zn2": 239, "Sr2": 103, "Cd2": 227, "Sn2": 215, "Ba2": 95, "Hg2": 331, "Al3": 427,
        "Cr3": 286, "Fe3": 502, "Y3": 268, "In3": 403, "La3": 211, "Ce3": 294, "Pr3": 326, "Nd3": 256, "Sm3": 257,
        "Eu3": 302, "Gd3": 238, "Tb3": 270, "Dy3": 253, "Er3": 304, "Tm3": 320, "Lu3": 303, "Tl3": 514, "Zr4": 845,
        "Ce4": 771, "Hf4": 837, "Th4": 601, "U4": 1140, "Pu4": 919},
}
Z_ION = {4: "Be", 12: "Mg", 13: "Al", 20: "Ca", 23: "V", 24: "Cr", 25: "Mn", 26: "Fe", 27: "Co", 28: "Ni", 29: "Cu",
         30: "Zn", 38: "Sr", 39: "Y", 40: "Zr", 48: "Cd", 49: "In", 50: "Sn", 56: "Ba", 57: "La", 58: "Ce", 59: "Pr",
         60: "Nd", 62: "Sm", 63: "Eu", 64: "Gd", 65: "Tb", 66: "Dy", 68: "Er", 69: "Tm", 71: "Lu", 72: "Hf",
         80: "Hg", 81: "Tl", 90: "Th", 92: "U", 94: "Pu"}


def amberhome():
    """La carpeta de Amber del job ($AMBERHOME o la del tleap del PATH) o None"""
    for base in (os.environ.get("AMBERHOME"), os.path.dirname(os.path.dirname(shutil.which("tleap") or ""))):
        if base and os.path.isdir(os.path.join(base, "dat", "leap", "parm")):
            return base
    return None


def tipo_ion(resn, base):
    """El tipo de Amber del ion de un residuo (MG -> Mg2+) en atomic_ions.lib, o None"""
    try:
        with open(os.path.join(base, "dat", "leap", "lib", "atomic_ions.lib")) as f:
            texto = f.read()
    except OSError:
        return None
    m = re.search(r'^!entry\.%s\.unit\.atoms table.*\n\s*"[^"]*"\s+"([^"]+)"' % re.escape(resn), texto, re.M)
    return m.group(1) if m else None


def leer_frcmod(ruta):
    """{tipo: {"masa", "rmin", "eps", "comentario"}} de las secciones MASS y NONBON de un frcmod (el comentario de su
    línea NONBON: el set y el artículo, que sistema_job.citas_iones lee)"""
    res, seccion = {}, None
    with open(ruta) as f:
        next(f, None)  # el título
        for linea in f:
            p = linea.split()
            if not p:
                seccion = None
                continue
            if p[0] in ("MASS", "NONB", "NONBON", "BOND", "ANGL", "ANGLE", "DIHE", "IMPR", "HBON", "CMAP"):
                seccion = p[0]
                continue
            try:
                if seccion == "MASS":
                    res.setdefault(p[0], {})["masa"] = float(p[1])
                elif seccion in ("NONB", "NONBON"):
                    res.setdefault(p[0], {}).update(rmin=float(p[1]), eps=float(p[2]), comentario=" ".join(p[3:]))
            except (IndexError, ValueError):
                continue
    return res


def parametros_1264(tipos, agua, base):
    """{tipo: {"masa", "rmin", "eps", "frcmod"}} del set 12-6-4 del agua para esos tipos de ion. ValueError si el agua
    no tiene set o algún tipo no está en él"""
    if agua not in FRCMOD_1264:
        raise ValueError(f"water = {agua} has no 12-6-4 set of Li and Merz (it has {', '.join(AGUAS)})")
    res = {}
    for nombre in FRCMOD_1264[agua]:
        ruta = os.path.join(base, "dat", "leap", "parm", nombre)
        if not os.path.isfile(ruta):
            continue
        for t, v in leer_frcmod(ruta).items():
            if t in tipos and t not in res and "rmin" in v:
                res[t] = dict(v, frcmod=nombre)
    faltan = sorted(set(tipos) - set(res))
    if faltan:
        raise ValueError(f"{', '.join(faltan)}: not in the 12-6-4 set of Li and Merz for {agua} "
                         f"({', '.join(FRCMOD_1264[agua])} of {base})")
    return res


def texto_frcmod(params, agua):
    """El frcmod que tleap carga detrás del leaprc del agua: el 12-6 del set 12-6-4 de esos tipos"""
    lineas = [f"12-6 part of the 12-6-4 set of Li and Merz for {agua} (makep: [metals] nonbonded 1264)", "MASS"]
    lineas += [f"{t:<5} {v['masa']:g}" for t, v in sorted(params.items()) if "masa" in v]
    lineas += ["", "NONBON"]
    lineas += [f"  {t:<5} {v['rmin']!s}  {v['eps']!s}    {v.get('comentario') or v['frcmod']}"
               for t, v in sorted(params.items())]
    return "\n".join(lineas) + "\n\n"


def polarizabilidades(base):
    """{tipo: polarizabilidad (Å^3)} de lj_1264_pol.dat (las dos primeras columnas, como ParmEd)"""
    res = {}
    with open(os.path.join(base, "dat", "leap", "parm", "lj_1264_pol.dat")) as f:
        for linea in f:
            p = linea.split()
            try:
                res.setdefault(p[0], float(p[1]))
            except (IndexError, ValueError):
                continue
    return res


def equivalentes(base):
    """{tipo: [los de sus líneas EQUA, en orden]} de PARMCHK.DAT (lo que parmchk2 toma por el mismo tipo)"""
    res, actual = {}, None
    try:
        with open(os.path.join(base, "dat", "antechamber", "PARMCHK.DAT")) as f:
            for linea in f:
                p = linea.split()
                if p and p[0] == "PARM" and len(p) > 1:
                    actual = p[1]
                elif p and p[0] == "EQUA" and len(p) > 1 and actual:
                    res.setdefault(actual, []).append(p[1])
    except OSError:
        pass
    return res


def ccoef(parm7, residuos, agua, pol, equiv):
    """(los valores de LENNARD_JONES_CCOEF, info) para los iones de esos residuos (MG...), como add12_6_4 de ParmEd con
    la máscara de sus nombres. info: {"iones": {tipo: C4 con el agua}, "sustituidos": {tipo: el de su EQUA}}.
    ValueError si un tipo no tiene polarizabilidad, el ion no tiene C4 con esa agua o dos tipos con los mismos
    Lennard-Jones tienen otra polarizabilidad (ParmEd también para)"""
    if agua not in C4_AGUA:
        raise ValueError(f"water = {agua} has no 12-6-4 set of Li and Merz (it has {', '.join(AGUAS)})")
    ntypes = int(_seccion_top(parm7, "POINTERS", 8)[1])
    tipos = [t.strip() for t in _seccion_top(parm7, "AMBER_ATOM_TYPE", 4)]
    indices = [int(x) for x in _seccion_top(parm7, "ATOM_TYPE_INDEX", 8)]
    cargas = [float(x) for x in _seccion_top(parm7, "CHARGE", 16)]
    z = [int(x) for x in _seccion_top(parm7, "ATOMIC_NUMBER", 8)]
    etiquetas = [x.strip() for x in _seccion_top(parm7, "RESIDUE_LABEL", 4)]
    punteros = [int(x) for x in _seccion_top(parm7, "RESIDUE_POINTER", 8)] + [len(tipos) + 1]
    npi = [int(x) for x in _seccion_top(parm7, "NONBONDED_PARM_INDEX", 8)]
    n = len(_seccion_top(parm7, "LENNARD_JONES_ACOEF", 16))
    metal = {}  # índice de tipo de Lennard-Jones -> (tipo, clave del C4: Mg2)
    for r, nombre in enumerate(etiquetas):
        if nombre in residuos:
            for a in range(punteros[r] - 1, punteros[r + 1] - 1):
                metal.setdefault(indices[a], (tipos[a], f"{Z_ION.get(z[a], '?')}{int(round(cargas[a] / CARGA_AMBER))}"))
    if not metal:
        raise ValueError(f"no atom of {', '.join(sorted(residuos))} in {parm7}")
    por_indice = {}
    for t, i in zip(tipos, indices):
        if t not in por_indice.setdefault(i, []):
            por_indice[i].append(t)
    sustituidos, sin = {}, []

    def pol_de(t):
        if t in pol:
            return pol[t]
        e = next((x for x in equiv.get(t, []) if x in pol), None)
        if e is None:
            sin.append(t)
            return None
        sustituidos[t] = e
        return pol[e]
    valores = [0.0] * n
    info = {}
    for mi in sorted(metal):
        tipo, clave = metal[mi]
        c4 = C4_AGUA[agua].get(clave)
        if c4 is None:
            raise ValueError(f"{tipo} ({clave}): no C4 of the 12-6-4 for it with {agua}")
        info[tipo] = c4
        for j in range(1, ntypes + 1):
            ts = por_indice.get(j)
            if not ts:
                continue
            pols = [pol_de(t) for t in ts]
            if None in pols:
                continue
            if len(set(pols)) > 1:
                raise ValueError(f"the atom types {', '.join(ts)} share their Lennard-Jones parameters but not their "
                                 "polarizability (lj_1264_pol.dat)")
            a, b = sorted((mi - 1, j - 1))
            k = npi[ntypes * a + b] - 1
            if k < 0:
                raise ValueError(f"{parm7} has 10-12 terms (NONBONDED_PARM_INDEX < 0): not with the 12-6-4")
            if ts == ["OW"]:
                valores[k] = c4  # el ion con el agua: el C4 del set
            else:
                valores[k] += c4 / WATER_POL * pols[0]
    if sin:
        raise ValueError(f"no polarizability for the atom types {', '.join(sorted(set(sin)))} (not in lj_1264_pol.dat, "
                         "nor an equivalent in PARMCHK.DAT): the 12-6-4 needs it for every type")
    return valores, {"iones": info, "sustituidos": dict(sorted(sustituidos.items()))}


def anadir_ccoef(parm7, valores, salida=None):
    """El parm7 (o salida) con la sección LENNARD_JONES_CCOEF (la de antes, si la había, fuera), detrás de
    LENNARD_JONES_BCOEF: lo demás queda como estaba"""
    with open(parm7) as f:
        lineas = f.readlines()
    i = next((k for k, l in enumerate(lineas) if l.startswith(CCOEF_1264)), None)
    if i is not None:
        fin = next((k for k in range(i + 1, len(lineas)) if lineas[k].startswith("%FLAG")), len(lineas))
        del lineas[i:fin]
    b = next(k for k, l in enumerate(lineas) if l.startswith("%FLAG LENNARD_JONES_BCOEF"))
    fin = next((k for k in range(b + 1, len(lineas)) if lineas[k].startswith("%FLAG")), len(lineas))
    bloque = [CCOEF_1264 + "\n", "%COMMENT For 12-6-4 potential used for ions\n", "%FORMAT(5E16.8)\n"]
    bloque += ["".join("%16.8E" % v for v in valores[k:k + 5]) + "\n" for k in range(0, len(valores), 5)]
    escribir_atomico(salida or parm7, "".join(lineas[:fin] + bloque + lineas[fin:]))


def c4_con_agua(top):
    """{tipo de átomo: C4} de los tipos con el término 12-6-4 con el agua (su par con OW con C4 distinto de 0) en una
    topología, {} sin la sección LENNARD_JONES_CCOEF: qué iones tienen el 12-6-4 (verify, metals)"""
    c4 = [float(x) for x in _seccion_top(top, "LENNARD_JONES_CCOEF", 16)]
    if not c4:
        return {}
    ntypes = int(_seccion_top(top, "POINTERS", 8)[1])
    tipos = [t.strip() for t in _seccion_top(top, "AMBER_ATOM_TYPE", 4)]
    indices = [int(x) for x in _seccion_top(top, "ATOM_TYPE_INDEX", 8)]
    npi = [int(x) for x in _seccion_top(top, "NONBONDED_PARM_INDEX", 8)]
    de_indice = {}
    for t, i in zip(tipos, indices):
        de_indice.setdefault(i, t)
    ow = next((i for t, i in zip(tipos, indices) if t == "OW"), None)
    if ow is None:
        return {}
    res = {}
    for i, t in de_indice.items():
        a, b = sorted((i - 1, ow - 1))
        k = npi[ntypes * a + b] - 1
        if i != ow and 0 <= k < len(c4) and c4[k]:
            res[t] = c4[k]
    return res


def coeficientes_par(top, i, j):
    """(A, B) del Lennard-Jones 12-6 entre los átomos i y j (desde 0) de una topología"""
    ntypes = int(_seccion_top(top, "POINTERS", 8)[1])
    indices = [int(x) for x in _seccion_top(top, "ATOM_TYPE_INDEX", 8)]
    npi = [int(x) for x in _seccion_top(top, "NONBONDED_PARM_INDEX", 8)]
    a, b = sorted((indices[i] - 1, indices[j] - 1))
    k = npi[ntypes * a + b] - 1
    return (float(_seccion_top(top, "LENNARD_JONES_ACOEF", 16)[k]),
            float(_seccion_top(top, "LENNARD_JONES_BCOEF", 16)[k]))
