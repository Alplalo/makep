# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Los parámetros de un ligando (makep system params --ligand RES): las cargas AM1-BCC o RESP (Gaussian), los
tipos de GAFF2 con antechamber y parmchk2, y su revisión (la carga entera, los tipos, los términos por
analogía, los quinoides). Sale de sistema_job.py: sistema_job.main lo llama, y de sistema_job
toma lo del build que usa (va después en tests/capas.py). La QM que comparte con los metales (correr, cola,
gaussian, recursos_job), de parametros_metal.
"""

import datetime
import math
import os
import re
import shutil
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from utils import escribir_json  # noqa: E402
import ligandos as ligandos_mod  # noqa: E402
import lj1264  # noqa: E402
import sistema_utils as su  # noqa: E402
from parametros_metal import cola, correr, gaussian, recursos_job, resp_de_modulo  # noqa: E402
from sistema_job import en_ph, linea_pdb, version_gaff, version_qm, versiones  # noqa: E402


# ------------------------------------------------------------------------------------------------- params de un ligando
GAUSSIAN_OPT = "B3LYP/6-31G*"       # geometría antes del ESP (resp_opt = hydrogens: solo los H)
GAUSSIAN_ESP = "HF/6-31G* SCF=Tight Pop=MK IOp(6/33=2,6/42=6,6/50=1)"   # el ESP de Amber/GAFF para RESP
# el número atómico de cada elemento (su.ELEMENTO_Z al revés): era una tabla de 19 y un Cu, un Co o un Li de un ligando
# contaban 0 electrones
NUMERO_ATOMICO = {el: z for z, el in su.ELEMENTO_Z.items()}


def contar_electrones(atomos, carga):
    """Los electrones de una molécula: atomos [(nombre, elemento, xyz)] y su carga. ValueError con un elemento que no
    está en la tabla (su.SIMBOLOS): antes contaba 0 y la paridad salía de otra molécula"""
    raros = sorted({el for _, el, _ in atomos if el.upper() not in NUMERO_ATOMICO})
    if raros:
        raise ValueError(f"unknown element {', '.join(raros)}: the number of electrons cannot be checked")
    return sum(NUMERO_ATOMICO[el.upper()] for _, el, _ in atomos) - carga


def fallo(rc):
    """' (Segmentation fault)' si el código de salida es el de un programa que acabó así"""
    return " (Segmentation fault)" if rc in (-11, 139) else ""


def cargas_mol2(ruta):
    """[(índice de línea, carga)] de la sección ATOM de un mol2"""
    res, dentro = [], False
    with open(ruta) as f:
        lineas = f.readlines()
    for i, linea in enumerate(lineas):
        if linea.startswith("@<TRIPOS>"):
            dentro = linea.startswith("@<TRIPOS>ATOM")
            continue
        if dentro and linea.strip():
            res.append((i, float(linea.split()[8])))
    return lineas, res


def nombres_mol2(ruta, atomos):
    """Pone en el mol2 los nombres de átomo del PDB, en orden (antechamber escribe CL1 como Cl1, y tleap, que
    distingue mayúsculas, no casaba los cloros del 9LI de 4DST con la plantilla). atomos = [(nombre, elemento, xyz)]
    de la entrada: antechamber los deja en el mismo orden y redondea las coordenadas a 0,001 Å, así que cada uno tiene
    que estar donde estaba (antes solo se miraba cuántos había)"""
    lineas, cargas = cargas_mol2(ruta)
    if len(cargas) != len(atomos):
        raise SystemExit(f"ERROR: {ruta} has {len(cargas)} atoms and the ligand {len(atomos)}")
    for (i, _), (nombre, _, xyz) in zip(cargas, atomos):
        c = lineas[i].split()
        if max(abs(float(c[2 + k]) - xyz[k]) for k in range(3)) > 0.01:
            raise SystemExit(f"ERROR: atom {c[0]} of {os.path.basename(ruta)} ({c[1]}) is not where {nombre} was: "
                             "antechamber changed the order of the atoms")
    nombres = [n for n, _, _ in atomos]
    for (i, _), nombre in zip(cargas, nombres):
        lineas[i] = re.sub(r"^(\s*\d+\s+)\S+", lambda m: m.group(1) + nombre, lineas[i])
    with open(ruta, "w") as f:
        f.writelines(lineas)


RESTO_MAXIMO = 0.01  # e: más que el redondeo de antechamber/RESP (0,000-0,005 en 31 ligandos) es otra carga
# parmchk2: un término por analogía con esta penalización o más se dice (params.json, el log y makep system). Las torsiones
# de un enlace de un anillo aromático (cp/cq son los C que unen dos anillos y, dentro de su anillo, son ca) con una
# analogía así toman el término genérico del gaff2.dat: en el imatinib (STI), cp-nb del anillo de pirimidina salía de
# ca-ca-ne-c2 (una amina de cadena: 0,87, penalización 709), 5,5 veces más blando que X -ca-nb-X (9,6)
PENALIZACION_ALTA = 100
# El impropio que escribe parmchk2 cuando no encuentra ninguna analogía ("Using the default value", sin penalización):
# (kcal/mol, fase, periodicidad). Uno por analogía con penalización alta que acaba en este mismo valor no lleva nada que
# revisar que no lleve el de por defecto, que no se avisa: va aparte (impropios_por_defecto). 7BW1: el c2-c2-nh-c5 del
# NADPH salía por defecto en NDX y "same as c3-ca-na-ca, penalty 314" en el aducto con la dutasterida, con el mismo
# 1,1/180/2. En 107 ligandos del CCD (GAFF2 2.2.30): 12 de los 16 impropios con penalización >= 100 eran este; los 4 de
# 10,5 se siguen avisando. Ninguna de las 112 torsiones con penalización alta tenía genérica X -a-b-X en el gaff2.dat
# (si la tuviera, parmchk2 no la escribiría)
IMPROPIO_PARMCHK2 = (1.1, 180.0, 2.0)
AROMATICOS_GAFF = {"ca", "cp", "cq", "nb"}
COMO_CA = {"cp": "ca", "cq": "ca"}
AVISO_ANTECHAMBER = "bond types may be wrong"  # antechamber -j 4 se inventa los órdenes de enlace y acaba con 0


def tipos_mol2(ruta):
    """({nombre: tipo GAFF}, [(nombre, nombre)] enlaces) de un mol2 de antechamber"""
    tipos, ids, enlaces, seccion = {}, {}, [], None
    with open(ruta) as f:
        for linea in f:
            if linea.startswith("@<TRIPOS>"):
                seccion = linea.strip()[9:]
                continue
            c = linea.split()
            if seccion == "ATOM" and len(c) >= 6:
                ids[c[0]] = c[1]
                tipos[c[1]] = c[5]
            elif seccion == "BOND" and len(c) >= 3 and c[1] in ids and c[2] in ids:
                enlaces.append((ids[c[1]], ids[c[2]]))
    return tipos, enlaces


def _en_anillo(enlaces, a, b, maximo=8):
    """¿Está el enlace a-b en un anillo (de como mucho maximo átomos)?"""
    vecinos = {}
    for x, y in enlaces:
        vecinos.setdefault(x, set()).add(y)
        vecinos.setdefault(y, set()).add(x)
    frente, vistos = {a}, {a}
    for _ in range(maximo - 1):
        frente = {v for n in frente for v in vecinos.get(n, ()) if not (n == a and v == b)} - vistos
        if b in frente:
            return True
        vistos |= frente
    return False


def genericos_gaff(ruta_dat):
    """{(tipo, tipo): (idivf, pk, fase, periodicidad)} de las torsiones genéricas X -a-b-X del gaff2.dat (o gaff.dat)"""
    res = {}
    if not ruta_dat:
        return res
    try:
        with open(ruta_dat, errors="replace") as f:
            for linea in f:
                if linea[:3] != "X -" or linea[8:11] != "-X " or linea[2] != "-" or linea[5] != "-":
                    continue
                try:
                    v = linea[11:].split()
                    res[(linea[3:5].strip(), linea[6:8].strip())] = (int(v[0]), float(v[1]), float(v[2]), float(v[3]))
                except (IndexError, ValueError):
                    continue
    except OSError:
        pass
    return res


def ruta_gaff_dat(gaff):
    """El gaff2.dat (o gaff.dat) de la AmberTools del job: $AMBERHOME o la carpeta del tleap del PATH
    (lj1264.amberhome)"""
    base = lj1264.amberhome()
    ruta = os.path.join(base, "dat", "leap", "parm", f"{gaff}.dat") if base else None
    return ruta if ruta and os.path.isfile(ruta) else None


def aviso_antechamber(trabajo, log, resn):
    """antechamber vuelve a deducir los órdenes de enlace (-j 4) y, si no le cuadran, dice "The assigned bond types may
    be wrong", se inventa uno (un C=C en un G3P al que le faltaban dos O) y acaba con 0: eso no vale"""
    try:
        with open(os.path.join(trabajo, log), errors="replace") as f:
            texto = f.read()
    except OSError:
        return
    if AVISO_ANTECHAMBER in texto:
        raise SystemExit(f"ERROR: antechamber could not work out the bond orders of {resn} (\"The assigned bond types "
                         f"may be wrong\" in work/{log}): its structure does not add up with its charge (a missing "
                         f"atom, a wrong H). Check {resn}_h.pdb, or give its mol2 + frcmod in [parameters]")


def quinoides(mol, mol2):
    """Los anillos aromáticos de 6 C de la molécula (por el CCD o por su Kekulé) que antechamber tipó como no aromáticos
    (cc, cd... en vez de ca/cp/cq): con sus órdenes de enlace (-j 4) los fenilos del DAPI (+2) salían quinoides, la forma
    neutra con las amidinas como C=C. -> [nombres de los átomos de esos anillos]"""
    tipos, _ = tipos_mol2(mol2)
    g = ligandos_mod._Grafo(mol)
    res = []
    for r in g.anillos:
        if len(r) == 6 and all(g.el(x) == "C" for x in r) and g.aromatico_anillo(r) \
                and any(tipos.get(x) not in (None, "ca", "cp", "cq") for x in r):
            res += [x for x in r if x not in res]
    return res


MAX_ATOMOS_TERMINO = 4  # los sitios de un término por analogía que se nombran (un tipo repetido da muchos)


def atomos_termino(seccion, t, tipos, enlaces):
    """Dónde cae en la molécula un término del frcmod (seccion BOND, ANGLE, DIHE o IMPROPER, t: sus tipos GAFF, 'X' =
    cualquiera): [tuplas de nombres de átomos] en el orden del término (el impropio, con el átomo central el tercero,
    como lo escribe parmchk2), sin repetir las que son la misma al revés. tipos y enlaces, de tipos_mol2"""
    vec = {}
    for a, b in enlaces:
        vec.setdefault(a, []).append(b)
        vec.setdefault(b, []).append(a)

    def es(nombre, tipo):
        return tipo == "X" or tipos.get(nombre) == tipo
    t = [x for x in t if x]
    res, vistos = [], set()

    def poner(q, clave=None):
        clave = clave or min(q, q[::-1])
        if clave not in vistos:
            vistos.add(clave)
            res.append(q)
    if seccion == "BOND" and len(t) == 2:
        for a, b in enlaces:
            if (es(a, t[0]) and es(b, t[1])) or (es(a, t[1]) and es(b, t[0])):
                poner((a, b) if es(a, t[0]) and es(b, t[1]) else (b, a))
    elif seccion in ("ANGLE", "ANGL") and len(t) == 3:
        for b in sorted(vec):
            if es(b, t[1]):
                for a in vec[b]:
                    for c in vec[b]:
                        if a != c and es(a, t[0]) and es(c, t[2]):
                            poner((a, b, c))
    elif seccion == "DIHE" and len(t) == 4:
        for b in sorted(vec):
            for c in vec[b]:
                if es(b, t[1]) and es(c, t[2]):
                    for a in vec[b]:
                        for d in vec[c]:
                            if len({a, b, c, d}) == 4 and es(a, t[0]) and es(d, t[3]):
                                poner((a, b, c, d))
    elif seccion in ("IMPROPER", "IMPR") and len(t) == 4:
        for c in sorted(vec):
            if es(c, t[2]) and len(vec[c]) >= 3:
                for a in vec[c]:
                    for b in vec[c]:
                        for d in vec[c]:
                            if len({a, b, d}) == 3 and es(a, t[0]) and es(b, t[1]) and es(d, t[3]):
                                poner((a, b, c, d), (c, tuple(sorted((a, b, d)))))
    return res


def resumen_analogias(detalle):
    """'6 dihedrals around the bond C3N-C4N, 1 improper at C3N': dónde caen los términos por analogía (detalle de
    revisar_frcmod), juntos por el enlace central de las torsiones, el átomo central de un ángulo o de un impropio y
    el enlace de un término de enlace. Los 7 de NDX (7BW1) estaban en el mismo enlace y el aviso solo daba los tipos"""
    grupos = {}
    for x in detalle:
        sitios = set()
        for q in x["atomos"]:
            if x["clase"] == "dihedral":
                sitios.add("the bond " + "-".join(sorted(q[1:3])))
            elif x["clase"] == "bond":
                sitios.add("the bond " + "-".join(sorted(q)))
            else:
                sitios.add(q[1] if x["clase"] == "angle" else q[2])
        for sitio in sorted(sitios) or ["atoms that are not found in the mol2"]:
            grupos.setdefault((x["clase"], sitio), []).append(x)
    partes = []
    for (clase, sitio), xs in grupos.items():
        if clase == "bond":  # "1 bond, C3N-C4N" (antes "1 bond of the bond C3N-C4N")
            partes.append(f"{len(xs)} bond{'s' if len(xs) > 1 else ''}, {sitio.replace('the bond ', '')}")
            continue
        prep = "around" if sitio.startswith("the bond") else "at"
        partes.append(f"{len(xs)} {clase}{'s' if len(xs) > 1 else ''} {prep} {sitio}")
    # un término de tipos repetidos cae en varios sitios y cuenta en cada uno: la lista suma más que los términos (DAP:
    # 10 términos, 16 en la lista), y se dice
    return ", ".join(partes) + (" (a term of repeated atom types is counted at each place where it falls)"
                                if sum(len(xs) for xs in grupos.values()) > len(detalle) else "")


def revisar_frcmod(frcmod, mol2, ruta_dat, detalle=None):
    """Lo que dejó parmchk2 en el frcmod: (ATTN: líneas "need revision", que tleap usa con k = 0; corregidas: las
    torsiones de un enlace aromático de anillo cambiadas por la genérica; altas: las demás con PENALIZACION_ALTA o
    más, cada una con los átomos de la molécula en que cae, por nombre; por_defecto: los impropios con esa penalización
    y el valor que pone parmchk2 sin analogía, IMPROPIO_PARMCHK2, dichos igual pero aparte). Reescribe el frcmod con
    las corregidas. detalle: una lista en la que deja cada alta ({"clase", "tipos", "como", "penalizacion", "atomos":
    [tuplas de nombres]}), para resumen_analogias"""
    tipos, enlaces = tipos_mol2(mol2)
    genericos = genericos_gaff(ruta_dat)
    with open(frcmod) as f:
        lineas = f.readlines()
    attn, corregidas, altas, por_defecto, seccion = [], [], [], [], None
    for i, linea in enumerate(lineas):
        if linea.strip() in ("MASS", "BOND", "ANGLE", "ANGL", "DIHE", "IMPROPER", "IMPR", "NONBON", "NONB"):
            seccion = linea.strip()
            continue
        if "ATTN" in linea:
            attn.append(linea.strip())
            continue
        m = re.search(r"penalty score=\s*([\d.]+)", linea)
        if not m or float(m.group(1)) < PENALIZACION_ALTA:
            continue
        pena = float(m.group(1))
        # los tipos del término: 2 en un enlace, 3 en un ángulo, 4 en una torsión o un impropio (antes siempre 4
        # columnas: "bond c6-ce-3-0." con el principio de la constante de fuerza)
        t = [linea[k:k + 2].strip() for k in (0, 3, 6, 9)][:{"BOND": 2, "ANGLE": 3, "ANGL": 3}.get(seccion, 4)]
        if seccion == "DIHE" and t[1] in AROMATICOS_GAFF and t[2] in AROMATICOS_GAFF:
            pares = [(x, y) for x, y in enlaces if {tipos.get(x), tipos.get(y)} == {t[1], t[2]}]
            gen = genericos.get((COMO_CA.get(t[1], t[1]), COMO_CA.get(t[2], t[2]))) \
                or genericos.get((COMO_CA.get(t[2], t[2]), COMO_CA.get(t[1], t[1])))
            if pares and all(_en_anillo(enlaces, x, y) for x, y in pares) and gen:
                b, c = COMO_CA.get(t[1], t[1]), COMO_CA.get(t[2], t[2])
                antes = linea[11:].split("same as")[-1].split(",")[0].strip()
                lineas[i] = (f"{linea[:11]} {gen[0]:3d} {gen[1]:8.3f} {gen[2]:13.3f} {gen[3]:16.3f}      makep: bond of "
                             f"an aromatic ring, X -{b}-{c}-X of gaff (parmchk2: same as {antes}, penalty {pena:.0f})\n")
                corregidas.append(f"{'-'.join(t)}: X -{b}-{c}-X {gen[1]:g}/{gen[0]} instead of {antes} (penalty "
                                  f"{pena:.0f})")
                # una analogía de varios términos: los de periodicidad negativa van en las líneas de antes del mismo
                # cuarteto, sin la penalización, y tleap los sumaría al genérico
                k = i - 1
                while k >= 0 and lineas[k][:11] == linea[:11] and "penalty score" not in lineas[k]:
                    lineas[k] = ""
                    k -= 1
                continue
        como = re.search(r"(?i)same as\s+(.+?)\s*,\s*penalty", linea)
        clase = {"DIHE": "dihedral", "ANGL": "angle", "IMPR": "improper"}.get(seccion, seccion.lower())
        # dónde cae: los átomos por su nombre (el aviso solo daba los tipos, que no sitúan nada: 7BW1)
        sitios = atomos_termino(seccion, t, tipos, enlaces)
        texto = (f"{clase} {'-'.join(x for x in t if x)} like "
                 f"{como.group(1).strip() if como else 'a general term'} (penalty {pena:.0f})"
                 + (" at " + ", ".join("-".join(q) for q in sitios[:MAX_ATOMOS_TERMINO])
                    + (f" and {len(sitios) - MAX_ATOMOS_TERMINO} more" if len(sitios) > MAX_ATOMOS_TERMINO else "")
                    if sitios else ""))
        if clase == "improper" and _valores(linea[11:], 3) == IMPROPIO_PARMCHK2:
            por_defecto.append(texto)
            continue
        altas.append(texto)
        if detalle is not None:
            detalle.append({"clase": clase, "tipos": [x for x in t if x], "como": como.group(1).strip() if como
                            else None, "penalizacion": pena, "atomos": [list(q) for q in sitios]})
    if corregidas:
        with open(frcmod, "w") as f:
            f.writelines(lineas)
    return attn, corregidas, altas, por_defecto


def _valores(texto, n):
    """Los n primeros números de texto (los parámetros de una línea del frcmod, tras los tipos), redondeados, o None"""
    try:
        return tuple(round(float(x), 4) for x in texto.split()[:n])
    except ValueError:
        return None


def cargas_enteras(ruta, carga):
    """Reparte en el mol2 lo que le falta a la suma de cargas para ser la carga entera (antechamber deja 0,999 o
    -4,002: con varios ligandos el sistema no quedaba neutro). -> lo que se repartió. Si falta más de RESTO_MAXIMO, las
    cargas son de otra especie (otra carga neta que la del plan): ERROR, no se reparte"""
    lineas, cargas = cargas_mol2(ruta)
    resto = carga - sum(q for _, q in cargas)
    # sqm escribe las cargas con 3 decimales: el redondeo crece con la raíz de los átomos (con 0,01 fijo, un 5 % de los
# ligandos de 300 átomos y un 12 % de los de 500 paraban sin motivo)
    if abs(resto) > max(RESTO_MAXIMO, 0.0015 * math.sqrt(len(cargas))):
        raise SystemExit(f"ERROR: the charges of {os.path.basename(ruta)} add up to {carga - resto:+.3f}, not to the "
                         f"charge {carga:+d} of the plan: they are of another species, not a rounding")
    nuevas = [round(q + resto / len(cargas), 6) for _, q in cargas]
    k = max(range(len(nuevas)), key=lambda j: abs(nuevas[j]))
    nuevas[k] = round(nuevas[k] + carga - sum(nuevas), 6)
    for (i, _), q in zip(cargas, nuevas):
        lineas[i] = re.sub(r"\S+(\s*)$", lambda m: f"{q:.6f}" + m.group(1), lineas[i])
    with open(ruta, "w") as f:
        f.writelines(lineas)
    return resto


def gjf(nombre, ruta, atomos, carga, de_chk, congelar, cpus, mem_gb, opt=True):
    """Entrada de Gaussian: optimización (los pesados congelados si congelar) o el ESP para RESP (de_chk: con la
    geometría de la optimización, del .chk). -> True si cambia la que había (sin contar %mem y %nprocshared)"""
    cab = [f"%nprocshared={cpus}", f"%mem={mem_gb}GB", f"%chk={nombre}.chk"]
    if opt:
        cab.append(f"#P {GAUSSIAN_OPT} Opt SCF=Tight")
        titulo = f"{nombre}: " + ("H optimized, heavy atoms as in the crystal" if congelar else "optimized")
    else:
        cab.append(f"#P {GAUSSIAN_ESP}" + (" Geom=Check Guess=Read" if de_chk else ""))
        titulo = f"{nombre}: HF/6-31G* electrostatic potential for RESP"
    lin = cab + ["", f"{titulo} (makep system params)", "", f"{carga} 1"]
    if opt or not de_chk:
        for n, el, xyz in atomos:
            simbolo = el[0] + el[1:].lower()
            lin.append(f"{simbolo:<3} {-1 if congelar and el != 'H' else 0:>2} {xyz[0]:12.6f} {xyz[1]:12.6f} {xyz[2]:12.6f}")
    lin.append("")
    if not opt:
        lin += [f"{nombre}.gesp", ""]

    def sin_link0(texto):
        return [ln for ln in texto.splitlines() if not ln.lower().startswith(("%mem", "%nprocshared"))]

    texto = "\n".join(lin) + "\n"
    try:
        with open(ruta) as f:
            igual = sin_link0(f.read()) == sin_link0(texto)
    except OSError:
        igual = False
    if not igual:
        with open(ruta, "w") as f:
            f.write(texto)
    return not igual


def borrar_gaussian(trabajo, nombre):
    """Lo que dejó Gaussian de un ligando (logs, .chk, intentos): para empezar de nuevo"""
    for f in os.listdir(trabajo):
        if f.startswith(nombre) and (f.endswith((".log", ".chk", ".gesp")) or "_restart." in f):
            os.remove(os.path.join(trabajo, f))


def parametros(args):
    """
    makep system params en el nodo: los parámetros de un ligando de [parameters] RES = bcc / resp, en
    parameters/RES/: RES.mol2 (tipos GAFF, cargas AM1-BCC o RESP), RES.frcmod (parmchk2), RES_h.pdb (el ligando con
    los H que se le pusieron) y params.json (método, carga, receta de protonación, sha256 del CCD); work/ con lo
    intermedio (sqm, Gaussian)
    """
    faltan = su.faltan_programas("params")
    if faltan:  # sin el módulo amber
        raise SystemExit(f"ERROR: {', '.join(faltan)} not found: the params need Amber "
                         "(module amber of the queue in the site profile)")
    carpeta = os.getcwd()
    p = su.leer_conf()
    c = su.conf_estado(p, args.state)
    g = c["general"]
    resn = args.ligand
    metodo = su.metodo_parametros(c["parameters"].get(resn))
    if not metodo:
        raise SystemExit(f"ERROR: [parameters] {resn} is not bcc or resp")
    if g.get("gaff", "gaff2") == "no":
        raise SystemExit("ERROR: gaff = no, and the ligands made by makep use GAFF atom types (gaff2 or gaff)")
    lista = su.residuos_conf(g)
    destino = os.path.dirname(su.ficheros_auto(resn, carpeta)[0])
    trabajo = os.path.join(destino, "work")
    copias = su.copias_ligando(c, lista, resn)
    plan = ligandos_mod.plan(resn, metodo, su.ruta_ccd(resn, carpeta), copias,
                             {"gaff": g.get("gaff"), "resp_opt": g.get("resp_opt")}, destino,
                             metal=su.unidos_a_metal(lista, c=c), carga=su.carga_parametros(c["parameters"].get(resn)),
                             covalente=su.covalentes_de(lista, copias), ph=su.ph_review(carpeta) or ligandos_mod.PH)
    if plan["error"]:
        raise SystemExit(f"ERROR: {plan['error']}")
    if plan["hecho"] and not args.overwrite:
        print(f"{resn}: already made with {metodo}, charge {plan['carga']:+d} ({os.path.relpath(destino)}/)")
        return 0
    os.makedirs(trabajo, exist_ok=True)
    mol, receta = plan["mol"], plan["receta"]
    copia = next(r for r in lista if r["clave"] == plan["copia"] and r["resn"] == resn)
    cristal = {a["nombre"]: [a["x"], a["y"], a["z"]] for a in copia["atomos"] if a["elemento"] not in ("H", "D")}
    entorno = [[a["x"], a["y"], a["z"]] for r in lista if r is not copia for a in r["atomos"]
               if a["elemento"] not in ("H", "D")]
    metales_cerca = [[a["x"], a["y"], a["z"]] for r in lista if r is not copia for a in r["atomos"]
                     if a["elemento"].upper() in su.ELEMENTOS_METAL]
    atomos = ligandos_mod.con_h(mol, receta, cristal, entorno, metales_cerca)
    q = receta["carga"]
    try:
        electrones = contar_electrones(atomos, q)
    except ValueError as e:
        raise SystemExit(f"ERROR: {resn}: {e}")
    if electrones % 2:
        raise SystemExit(f"ERROR: {resn} with charge {q:+d} has an odd number of electrons ({electrones})")
    estructura = plan.get("fuente") == "estructura"
    print(f"{resn}: {metodo}, charge {q:+d} " + ("from its own H in the structure" if estructura else en_ph(plan))
          + (f" ({', '.join(receta['motivos'])})" if receta["motivos"] else "")
          + f", {len(atomos)} atoms with H, from {plan['copia']}")
    for n in receta["notas"]:
        print(f"  note: {n}")
    for a, b, d in ligandos_mod.h_que_chocan(atomos):
        print(f"  WARNING: {a} and {b} are {d:.2f} A apart (less than {ligandos_mod.H_H_MIN:g} A): two H on "
              "neighbouring atoms that clash. The minimization separates them, but check the geometry of the ligand")
    with open(os.path.join(trabajo, f"{resn}_in.mol2"), "w") as f:
        f.write(ligandos_mod.mol2(mol, receta, atomos, resn))
    with open(os.path.join(destino, f"{resn}_h.pdb"), "w") as f:
        for i, (n, el, xyz) in enumerate(atomos, start=1):
            a = {"registro": "HETATM", "nombre": n, "resn": resn, "cadena": copia["cadena"], "resi": 1, "icode": "",
                 "x": xyz[0], "y": xyz[1], "z": xyz[2], "elemento": el}
            f.write(linea_pdb(a, i))
        f.write("END\n")
    gaff = g.get("gaff", "gaff2")
    salida = os.path.join(destino, f"{resn}.mol2")
    t0 = datetime.datetime.now()

    def ultimo_antechamber(j):
        """El antechamber que da las cargas (AM1-BCC, o las de RESP con -c rc) y los tipos de GAFF. j = None: con los
        órdenes de enlace que deduce él (-j 4, como siempre); "5": con los de la receta (los del CCD con los H de
        protonar, una estructura de Lewis con sus cargas). -> True si dice que sus órdenes pueden estar mal"""
        if metodo == "bcc":
            orden = ["antechamber", "-i", f"{resn}_in.mol2", "-fi", "mol2", "-o", f"{resn}.mol2", "-fo", "mol2",
                     "-c", "bcc", "-nc", str(q), "-m", "1", "-at", gaff, "-rn", resn, "-pf", "y",
                     "-ek", ligandos_mod.EK_BCC]
        else:
            orden = ["antechamber", "-i", f"{resn}_in.mol2", "-fi", "mol2", "-o", f"{resn}.mol2", "-fo", "mol2",
                     "-c", "rc", "-cf", "resp.chg", "-nc", str(q), "-at", gaff, "-rn", resn, "-pf", "y"]
        if os.path.exists(os.path.join(trabajo, f"{resn}.mol2")):
            os.remove(os.path.join(trabajo, f"{resn}.mol2"))
        rc = correr(orden + (["-j", j] if j else []), trabajo, "antechamber.log")
        if rc != 0 or not os.path.isfile(os.path.join(trabajo, f"{resn}.mol2")):
            raise SystemExit(f"ERROR: antechamber ({'AM1-BCC' if metodo == 'bcc' else 'RESP charges to the mol2'}) "
                             "failed. work/antechamber.log:\n" + cola(os.path.join(trabajo, "antechamber.log"))
                             + (cola(os.path.join(trabajo, "sqm.out")) if metodo == "bcc" else ""))
        with open(os.path.join(trabajo, "antechamber.log"), errors="replace") as f:
            return AVISO_ANTECHAMBER in f.read()

    if metodo == "resp":  # Gaussian y el ajuste RESP (las de AM1-BCC las hace ultimo_antechamber, abajo)
        cpus, mem_gb = recursos_job()
        if not shutil.which("g16"):
            raise SystemExit("ERROR: g16 is not in the PATH (the job loads the Gaussian of [gaussian] in the site "
                             "profile)")
        os.environ.setdefault("GAUSS_SCRDIR", os.environ.get("TMPDIR") or trabajo)
        opt = g.get("resp_opt", "hydrogens")
        # las dos entradas ahora: si alguna cambia (otros H, otra carga...) o con --overwrite, lo de Gaussian de antes
        # no vale. Si no, gaussian() sigue lo que un intento anterior dejó a medias (TIMEOUT)
        cambia = opt != "none" and gjf(resn, os.path.join(trabajo, f"{resn}_opt.gjf"), atomos, q, None,
                                       opt == "hydrogens", cpus, mem_gb)
        cambia = gjf(resn, os.path.join(trabajo, f"{resn}_esp.gjf"), atomos, q, opt != "none", False, cpus, mem_gb,
                     opt=False) or cambia
        if cambia or args.overwrite:
            borrar_gaussian(trabajo, resn)
        if opt != "none":
            print(f"  {resn}_opt.gjf: {GAUSSIAN_OPT} optimization of "
                  f"{'the H only' if opt == 'hydrogens' else 'all atoms'}", flush=True)
            gaussian(trabajo, f"{resn}_opt.gjf", t0)
        gaussian(trabajo, f"{resn}_esp.gjf", t0)
        # RESP en dos etapas como antechamber -c resp (espgen + respgen + resp, con los equivalentes iguales), pero
        # con el resp de resp_de_modulo: antechamber usa el de $AMBERHOME (amber/26), que en el cluster acaba con
        # Segmentation fault. Después, esas cargas al mol2 con los nombres del PDB (el de Gaussian tiene otros
        # nombres, en el mismo orden)
        con_resp = resp_de_modulo(trabajo)
        for orden, log_paso, sale, entorno in (
                (["espgen", "-i", f"{resn}_esp.log", "-o", "esp.dat"], "espgen.log", "esp.dat", None),
                (["antechamber", "-i", f"{resn}_esp.log", "-fi", "gout", "-o", "resp.ac", "-fo", "ac", "-nc", str(q),
                  "-m", "1", "-at", gaff, "-pf", "y"], "antechamber_resp.log", "resp.ac", None),
                (["respgen", "-i", "resp.ac", "-o", "resp1.in", "-f", "resp1"], "respgen_1.log", "resp1.in", None),
                (["respgen", "-i", "resp.ac", "-o", "resp2.in", "-f", "resp2"], "respgen_2.log", "resp2.in", None),
                (["resp", "-O", "-i", "resp1.in", "-o", "resp1.out", "-e", "esp.dat", "-t", "qout_stage1"],
                 "resp_1.log", "qout_stage1", con_resp),
                (["resp", "-O", "-i", "resp2.in", "-o", "resp2.out", "-e", "esp.dat", "-q", "qout_stage1", "-t",
                  "qout_stage2"], "resp_2.log", "qout_stage2", con_resp)):
            ruta_sale = os.path.join(trabajo, sale)
            if os.path.exists(ruta_sale):
                os.remove(ruta_sale)
            rc = correr(orden, trabajo, log_paso, entorno=entorno)
            if rc != 0 or not os.path.isfile(ruta_sale) or not os.path.getsize(ruta_sale):
                otra = f"resp{log_paso[-5]}.out" if orden[0] == "resp" else None
                raise SystemExit(f"ERROR: {orden[0]} (RESP) failed{fallo(rc)}. work/{log_paso}:\n"
                                 + cola(os.path.join(trabajo, log_paso))
                                 + (f"work/{otra}:\n" + cola(os.path.join(trabajo, otra)) if otra else "")
                                 + ("If resp crashed (Segmentation fault): resp_module in [software] of the site "
                                    "profile loads another one" if orden[0] == "resp" else ""))
        aviso_antechamber(trabajo, "antechamber_resp.log", resn)
        with open(os.path.join(trabajo, "qout_stage2")) as f:  # 8 por línea, 10 columnas cada una
            cargas = [ln[i:i + 10].strip() for ln in f for i in range(0, len(ln.rstrip()), 10)]
        if len(cargas) != len(atomos):
            raise SystemExit(f"ERROR: RESP gave {len(cargas)} charges for {len(atomos)} atoms")
        with open(os.path.join(trabajo, "resp.chg"), "w") as f:
            f.write("\n".join(cargas) + "\n")
    # Primero con los órdenes de enlace que deduce antechamber; si no le cuadran ("may be wrong") o dejan términos
    # sin parámetros (ATTN de parmchk2), con los de la receta (-j 5): en el losartán (LSN) el tetrazolato salía con un
    # N "n1" (sp) en el anillo, sin aviso de antechamber y con un ángulo cd-n1-nc a 0
    frcmod = os.path.join(destino, f"{resn}.frcmod")
    ordenes = "antechamber"
    for j in (None, "5"):
        mal = ultimo_antechamber(j)
        if mal and not j:
            print(f"  antechamber could not work out the bond orders of {resn} (\"may be wrong\"): again with the "
                  "bond orders of the CCD and the H of makep (-j 5)")
            continue
        if mal:
            aviso_antechamber(trabajo, "antechamber.log", resn)
        quinoide = quinoides(mol, os.path.join(trabajo, f"{resn}.mol2"))
        if quinoide and not j:
            print(f"  antechamber typed the aromatic ring of {' '.join(quinoide[:6])} as not aromatic (a quinoid, "
                  "other bonds and charges): again with the bond orders of the CCD and the H of makep (-j 5)")
            continue
        if quinoide:
            print(f"  WARNING: with the bond orders of the CCD the ring of {' '.join(quinoide[:6])} is still typed as "
                  f"not aromatic: check the atom types of {resn}.mol2")
        shutil.copy2(os.path.join(trabajo, f"{resn}.mol2"), salida)
        nombres_mol2(salida, atomos)
        resto = cargas_enteras(salida, q)
        correr(["parmchk2", "-i", salida, "-f", "mol2", "-o", frcmod, "-s", gaff], trabajo, "parmchk2.log")
        if not os.path.isfile(frcmod):
            raise SystemExit("ERROR: parmchk2 failed. work/parmchk2.log:\n"
                             + cola(os.path.join(trabajo, "parmchk2.log")))
        donde = []
        lineas_attn, corregidas, penalizadas, por_defecto = revisar_frcmod(frcmod, salida, ruta_gaff_dat(gaff), donde)
        if lineas_attn and not j:
            print(f"  parmchk2 left {len(lineas_attn)} term(s) without parameters with the bond orders of antechamber "
                  f"({' / '.join(lineas_attn[:3])}): again with the bond orders of the CCD and the H of makep (-j 5)")
            continue
        ordenes = "recipe (-j 5)" if j else "antechamber"
        break
    if lineas_attn:
        raise SystemExit(f"ERROR: parmchk2 found no parameter for {len(lineas_attn)} term(s) of {resn} and left them "
                         "with force constant 0 (ATTN, need revision), which tleap would use as they are: "
                         + " / ".join(lineas_attn[:5]) + f". Check its structure ({resn}_h.pdb) or give its frcmod in "
                         "[parameters]")
    for x in corregidas:
        print(f"  {x}: the torsion of a bond inside an aromatic ring, not one of a chain")
    if penalizadas:
        print(f"  WARNING: {len(penalizadas)} term(s) of the frcmod by analogy with a penalty of "
              f"{PENALIZACION_ALTA} or more (check them): {resumen_analogias(donde)}. " + ", ".join(penalizadas[:8])
              + (" ..." if len(penalizadas) > 8 else ""))
    if por_defecto:
        print(f"  note: {len(por_defecto)} improper(s) of the frcmod by analogy with a penalty of {PENALIZACION_ALTA} "
              f"or more have {IMPROPIO_PARMCHK2[0]:g} kcal/mol, the value parmchk2 gives an improper when it finds no "
              "analogy at all, so the penalty says nothing about them" + (" (not counted in the warning)" if penalizadas
                                                                           else "") + ": "
              + ", ".join(por_defecto[:8]) + (" ..." if len(por_defecto) > 8 else ""))
    attn = 0
    info = {"resn": resn, "metodo": metodo, "carga": q, "gaff": gaff, "atomos": plan["atomos"],
            "receta": {"quitar": receta["quitar"], "poner": receta["poner"]}, "motivos": receta["motivos"],
            "notas": receta["notas"], "copia": plan["copia"], "fuente": plan.get("fuente", "ccd"),
            "ph": plan.get("ph", ligandos_mod.PH), "residuo_carga": round(resto, 6),
            "attn": attn, "torsiones_anillo": corregidas, "penalizados": penalizadas, "ordenes_enlace": ordenes,
            "penalizados_donde": resumen_analogias(donde) if penalizadas else "", "impropios_por_defecto": por_defecto,
            "fecha": datetime.datetime.now().isoformat(timespec="seconds"),
            "job_id": os.environ.get("SLURM_JOB_ID"), "amberhome": os.environ.get("AMBERHOME"),
            "minutos": round((datetime.datetime.now() - t0).seconds / 60, 1)}
    if estructura:
        info["estructura_sha256"] = ligandos_mod.huella_estructura(mol)
    else:
        info.update({"ccd": os.path.relpath(su.ruta_ccd(resn, carpeta), destino),
                     "ccd_sha256": ligandos_mod.sha256(su.ruta_ccd(resn, carpeta))})
    if metodo == "bcc":
        info["geometria"] = ligandos_mod.GEOMETRIA_BCC
    if metodo == "resp":
        info.update({"resp_opt": g.get("resp_opt"), "gaussian": {"opt": GAUSSIAN_OPT, "esp": GAUSSIAN_ESP,
                                                                 "g16root": os.environ.get("g16root")}})
    info["versiones"] = versiones("ambertools")
    if version_gaff(ruta_gaff_dat(gaff)):
        info["versiones"][gaff] = version_gaff(ruta_gaff_dat(gaff))
    if metodo == "resp" and version_qm(trabajo):
        info["versiones"]["qm"] = version_qm(trabajo)
    escribir_json(os.path.join(destino, su.FICHERO_PARAMS), info, indent=1, ensure_ascii=False)
    print(f"{resn}: {os.path.relpath(salida)} and {os.path.relpath(frcmod)} ({metodo}, charge {q:+d}, "
          f"{info['minutos']} min" + (f", {len(penalizadas)} parameters by analogy to check" if penalizadas else "")
          + (f", {resto:+.4f} spread to make the charge an integer" if abs(resto) >= 1e-4 else "") + ")")
    return 0
