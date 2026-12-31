# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Montaje del sistema (makep system), en el nodo: Python del entorno mol (pdb2pqr, propka) + módulo amber (tleap).

    python sistema_job.py review --pdb 9mqy.pdb [--ph 7] [--protonation pdb2pqr|propka|none]
        -> review.txt (lo que hay en el PDB y lo dudoso), review.json y system.conf (propuesta; si ya hay uno,
           system_proposal.conf: no se pisa lo que hayas editado)
    python sistema_job.py build [--state N1H ...]
        -> por estado (o aquí si no hay estados): <estado>/system_clean.pdb, leap.in, leap.log, <name>.parm7/.rst7/
           .pdb, numbering.txt (residuo de tleap <-> cadena:número del PDB) y system.json (todo con sha256)
    python sistema_job.py params --ligand RES [--state N1H]
        -> parameters/RES/: RES.mol2 + RES.frcmod de [parameters] RES = bcc (AM1-BCC) / resp (Gaussian + RESP)
"""

import argparse
import configparser
import datetime
import glob
import io
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import textwrap
from types import SimpleNamespace

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
# parametros_ligando, parametros_metal y montar_derivado importan sistema_job (lo del build que usan): corriendo como
# guion, que sea este módulo y no otra copia
if __name__ == "__main__":
    sys.modules.setdefault("sistema_job", sys.modules[__name__])
import sistema_utils as su  # noqa: E402
from utils import sha256_fichero as sha256, top_con_hmr, escribir_json  # noqa: E402
import utils as utils_top  # noqa: E402
import fuente  # noqa: E402
import ligandos as ligandos_mod  # noqa: E402  (ligandos es una variable de revisar: los HETATM)
import metales  # noqa: E402
import metodos  # noqa: E402
import trasplante  # noqa: E402
import homologas  # noqa: E402
import tautomeros  # noqa: E402
import chembl  # noqa: E402
import literatura  # noqa: E402
import lj1264  # noqa: E402
import verificar  # noqa: E402
import derivacion  # noqa: E402
from verificar import carga_parm7  # noqa: E402

CAJAS = {"opc": "OPCBOX", "tip3p": "TIP3PBOX", "spce": "SPCBOX", "spceb": "SPCBOX", "tip4pew": "TIP4PEWBOX",
         "opc3": "OPC3BOX", "fb3": "FB3BOX", "fb4": "FB4BOX"}


def linea_pdb(a, serial, resn=None, nombre=None, registro=None):
    """Una línea ATOM/HETATM en columnas fijas (nombres de 1-3 letras desde la columna 14, como el PDB)"""
    cadena = a.get("cadena_pdb", a["cadena"])
    return su.linea_atomo(registro or a["registro"], serial, nombre or a["nombre"], resn or a["resn"],
                          "" if cadena == "_" else cadena, a["resi"], a["icode"], a["x"], a["y"], a["z"], a["elemento"],
                          hybrid36=False, columna_13=False)


def linea_pdb_resn4(a, serial, resn, nombre, registro):
    """Como linea_pdb, pero con nombres de residuo de 4 letras (Na+ y Cl- caben en 3; esto es por si acaso)"""
    cadena = a.get("cadena_pdb", a["cadena"])
    return su.linea_atomo(registro, serial, nombre, resn, "" if cadena == "_" else cadena, a["resi"], a["icode"],
                          a["x"], a["y"], a["z"], a["elemento"], hybrid36=False, columna_13=False, resn_izquierda=True)


def ejecutable(nombre):
    """El del entorno de este Python (pdb2pqr, propka3) o el del PATH"""
    propio = os.path.join(os.path.dirname(sys.executable), nombre)
    return propio if os.path.exists(propio) else shutil.which(nombre)


# ------------------------------------------------------------------------------------------------ revisar
# Una fila del resumen de PROPKA: "   ASP  16 A     3.47       3.80". La etiqueta es "{tipo:<3}{número:>4}{cadena:>2}",
# así que con 4 cifras no hay espacio ("ASP1010 A"); antes se pedía y la lectura paraba ahí (2RH1: 4 de 114 grupos).
# Los grupos de los ligandos llevan el nombre del átomo ("9LI N16 A") y no casan: se saltan
_RE_PKA = re.compile(r"\s+([A-Z][A-Z+-]{1,2})\s*(-?\d+)\s+(\S)\s+(-?\d+\.\d+)")


def leer_pka(texto):
    """{(resn, cadena, resi): pKa} del resumen de PROPKA ("SUMMARY OF THIS PREDICTION")"""
    i = texto.find("SUMMARY OF THIS PREDICTION")
    pka = {}
    if i < 0:
        return pka
    for linea in texto[i:].splitlines()[2:]:
        if linea.startswith("-"):  # fin del resumen
            break
        m = _RE_PKA.match(linea)
        if m:
            pka[(m.group(1), m.group(3), int(m.group(2)))] = float(m.group(4))
    return pka


# Letras de cadena para la entrada de pdb2pqr y PROPKA (una por cadena; con más de 62 se repiten con otros números)
LETRAS_PROPKA = su.LETRAS_LIBRES


def sin_cadena_principal(r):
    """¿Le falta al residuo de proteína la cadena principal (el CA, o el N y el C)? Ni pdb2pqr ni tleap la rehacen: el
    review se paraba (la Gly H:246 de 1DWC con solo el N, la Ser L:14L de 1H8D con solo el OG). Sin solo el N (la Cys
    L:1 de 1H8D, la del disulfuro con la cadena H) sí: se queda"""
    nombres = {a["nombre"] for a in r["atomos"]}
    return "CA" not in nombres or not nombres & {"N", "C"}


def pdb_proteina(lista, ruta, con_ligandos=False):
    """
    PDB para pdb2pqr / PROPKA: la proteína (y, con_ligandos, ligandos e iones; sin aguas ni aditivos), cada cadena con
    una letra suya y los residuos numerados 1..N sin códigos de inserción, sin H ni D, con los nombres de base (HIE ->
    HIS: con el nombre de un estado de Amber ni pdb2pqr ni PROPKA lo titulan), MSE -> MET, los modificados como su
    padre, y sin los residuos sin N, CA o C. -> {(letra, número): clave}. Antes iban las letras y los números del
    autor: pdb2pqr y PROPKA no miran el código de inserción y juntaban los residuos de un mismo número (las Asp
    H:100A/B/F de 1HZH con el mismo pKa, los N-terminales de L:1A-1H de 1PPB), un número negativo no se leía de
    vuelta (resi % 10000) y con más de 62 cadenas dos compartían letra. Los ligandos van detrás, con números siguientes
    (los números no se repiten entre cadenas)
    """
    letra_de, mapa, filas, numero = {}, {}, [], 0
    proteina = [r for r in lista if r["tipo"] == "proteina" and not sin_cadena_principal(r)]
    otros = [r for r in lista if con_ligandos and r["tipo"] in ("ligando", "ion")]
    for r in proteina + otros:
        if r["cadena"] not in letra_de:
            letra_de[r["cadena"]] = LETRAS_PROPKA[len(letra_de) % len(LETRAS_PROPKA)]
        letra = letra_de[r["cadena"]]
        # los números, seguidos entre cadenas: PROPKA pierde la cadena lateral del primer residuo de una cadena que
        # empieza con el mismo número que otra (la His B:3 de 1R30 con las dos cadenas desde el 1)
        numero = numero % 9999 + 1
        while (letra, numero) in mapa:
            numero = numero % 9999 + 1
        mapa[(letra, numero)] = r["clave"]
        filas.append((r, letra, numero))
    n = 0
    with open(ruta, "w") as f:
        previa = None
        for r, letra, numero in filas:
            if previa is not None and (r["cadena"], r["tipo"] == "proteina") != previa:
                f.write("TER\n")
            previa = (r["cadena"], r["tipo"] == "proteina")
            # SEP, KCX...: como su padre, con sus átomos (pdb2pqr no los conoce). A PROPKA con los ligandos, enteros (el
            # fosfato de la pThr197 de 1ATP sube el pKa de la His87 de 4,3 a 5,3)
            padre = su.MODIFICADOS.get(r["resn"]) if not con_ligandos else None
            permitidos = set(["N", "CA", "C", "O", "OXT"] + su.CADENA.get(padre, "").split()) if padre else None
            base = su.BASE.get(r["resn"], r["resn"]) if r["tipo"] == "proteina" else r["resn"]
            for a in r["atomos"]:
                if a["elemento"] in ("H", "D") or (permitidos is not None and a["nombre"] not in permitidos):
                    continue
                n += 1
                b = dict(a, cadena_pdb=letra, resi=numero, icode="")
                if r["resn"] == "MSE":
                    f.write(linea_pdb(b, n, "MET", "SD" if a["nombre"] == "SE" else a["nombre"], "ATOM"))
                elif padre:
                    f.write(linea_pdb(b, n, padre, a["nombre"], "ATOM"))
                elif r["resn"] in su.MODIFICADOS:
                    f.write(linea_pdb(b, n, r["resn"], a["nombre"], "HETATM"))
                elif r["tipo"] == "proteina":
                    f.write(linea_pdb(b, n, base, a["nombre"], "ATOM"))
                else:
                    f.write(linea_pdb(b, n))
        f.write("END\n")
    return mapa


def pka_por_clave(pka, mapa):
    """{(resn de PROPKA, clave): pKa} de leer_pka ({(resn, letra, número): pKa}) con el mapa de pdb_proteina"""
    return {(resn, mapa[(letra, numero)]): v for (resn, letra, numero), v in pka.items() if (letra, numero) in mapa}


def con_propka_rapido(programa, ruta):
    """La orden de propka3 / pdb2pqr30 con prog_jobs/propka_rapido.py (lo mismo, más deprisa en un cristal grande),
    con el Python de su #! (el del entorno con PROPKA). La orden de siempre si no se puede o con
    MAKEP_PROPKA_RAPIDO=0"""
    rapido = os.path.join(os.path.dirname(os.path.abspath(__file__)), "propka_rapido.py")
    if os.environ.get("MAKEP_PROPKA_RAPIDO") == "0" or not os.path.exists(rapido):
        return [ruta]
    try:
        with open(ruta, errors="replace") as f:
            primera = f.readline()
    except OSError:
        return [ruta]
    python = primera[2:].strip().split()[0] if primera.startswith("#!") and primera[2:].strip() else ""
    if not os.path.isabs(python) or not os.path.exists(python) or "python" not in os.path.basename(python):
        return [ruta]
    return [python, rapido, programa]


def lanzar_en(orden, carpeta, nombre):
    """Popen de la orden en esa carpeta, con su salida a <nombre>.stdout/.stderr (sin tuberías: dos a la vez con
    mucha salida no se bloquean)"""
    salidas = [open(os.path.join(carpeta, f"{nombre}.{x}"), "w") for x in ("stdout", "stderr")]
    try:
        return subprocess.Popen(orden, cwd=carpeta, stdout=salidas[0], stderr=salidas[1], text=True), salidas
    except OSError:
        for f in salidas:
            f.close()
        raise


def esperar(lanzado):
    """(código, stdout, stderr) de lo de lanzar_en"""
    proceso, salidas = lanzado
    rc = proceso.wait()
    textos = []
    for f in salidas:
        f.close()
        with open(f.name, errors="replace") as g:
            textos.append(g.read())
    return rc, textos[0], textos[1]


DIFERENCIA_COPIAS = 2.0  # unidades de pKa entre las copias promediadas de un residuo: más, se dice


def protonar(lista, metodo, ph, carpeta_tmp):
    """
    {clave: {"estado", "pka", "pka_ligando", "base"}} de los residuos titulables; y avisos.
    pdb2pqr: nombres de pdb2pqr (PROPKA sin ligandos + red de puentes de H). En todos los métodos, PROPKA con los
    ligandos (pka_ligando) si se puede: pdb2pqr los quita y en el bolsillo el pKa puede cambiar una unidad
    """
    avisos = []
    resultado = {}
    titulables = [r for r in lista if r["tipo"] == "proteina" and su.BASE.get(r["resn"], r["resn"]) in su.ESTADOS]
    for r in titulables:
        base = su.BASE.get(r["resn"], r["resn"])
        resultado[r["clave"]] = {"base": base, "estado": su.ESTADOS[base][0], "pka": None, "pka_ligando": None,
                                 "original": r["resn"]}
    if not titulables:  # sin proteína (un ADN: 1BNA) pdb2pqr se para con un error
        return resultado, avisos
    propka = ejecutable("propka3")
    pdb2pqr = ejecutable("pdb2pqr30") or ejecutable("pdb2pqr")
    if metodo == "pdb2pqr" and not pdb2pqr:
        raise SystemExit("ERROR: pdb2pqr not found in the environment (pip install pdb2pqr propka). Or use "
                         "--protonation propka / none")
    # Sin lo de un review anterior: sin TMPDIR (--here) review_tmp/ se queda en la carpeta, pdb2pqr añade a su log y
    # leer_pka tomaba el primer resumen, el del review de antes (un segundo review leía los pKa del primero)
    for f in ("pdb2pqr.log", "pdb2pqr.pdb", "pdb2pqr.pqr", "propka_con_ligandos.pka"):
        if os.path.exists(os.path.join(carpeta_tmp, f)):
            os.remove(os.path.join(carpeta_tmp, f))
    # Los dos a la vez (el job del review pide 2 CPUs): en un cristal grande son casi todo el review
    ordenes = {}
    if metodo in ("pdb2pqr", "propka") and propka:
        entrada = os.path.join(carpeta_tmp, "propka_con_ligandos.pdb")
        mapa_ligandos = pdb_proteina(lista, entrada, con_ligandos=True)
        ordenes["propka"] = con_propka_rapido("propka3", propka) + [os.path.basename(entrada)]
    elif metodo in ("pdb2pqr", "propka"):
        avisos.append("propka3 not found in the environment: no pKa with the ligands")
    if metodo == "pdb2pqr":
        mapa = pdb_proteina(lista, os.path.join(carpeta_tmp, "proteina.pdb"))
        ordenes["pdb2pqr"] = con_propka_rapido("pdb2pqr30", pdb2pqr) + [
            "--ff=AMBER", "--ffout=AMBER", "--titration-state-method=propka", f"--with-ph={ph}", "--keep-chain",
            "--pdb-output", "pdb2pqr.pdb", "proteina.pdb", "pdb2pqr.pqr"]
    procesos = {}
    try:
        for k, orden in ordenes.items():
            procesos[k] = lanzar_en(orden, carpeta_tmp, k)
    except OSError:  # el segundo no arranca: el primero no se queda corriendo
        for p in procesos.values():
            p[0].kill()
            esperar(p)
        raise
    terminados = {k: esperar(p) for k, p in procesos.items()}

    if "propka" in terminados:
        rc, _, err = terminados["propka"]
        salida = os.path.join(carpeta_tmp, "propka_con_ligandos.pka")
        if rc == 0 and os.path.exists(salida):
            with open(salida) as f:
                pka = pka_por_clave(leer_pka(f.read()), mapa_ligandos)
            for clave, d in resultado.items():
                d["pka_ligando"] = pka.get((d["base"], clave))
        else:
            avisos.append("PROPKA with the ligands failed: " + (err.strip().splitlines() or ["?"])[-1][:200])

    if metodo == "pdb2pqr":
        rc, out, err = terminados["pdb2pqr"]
        salida = os.path.join(carpeta_tmp, "pdb2pqr.pdb")
        if rc != 0 or not os.path.exists(salida):
            raise SystemExit("ERROR: pdb2pqr failed:\n" + "\n".join((err or out).splitlines()[-15:]))
        nombres = {}
        with open(salida) as f:
            for linea in f:
                if linea.startswith(("ATOM", "HETATM")):
                    clave = mapa.get((linea[21].strip(), int(linea[22:26])))
                    if clave:
                        nombres[clave] = linea[17:20].strip()
        log = os.path.join(carpeta_tmp, "pdb2pqr.log")
        pka = {}
        if os.path.exists(log):
            with open(log) as f:
                pka = pka_por_clave(leer_pka(f.read()), mapa)
        for clave, d in resultado.items():
            if clave in nombres and nombres[clave] in su.ESTADOS.get(d["base"], []):
                d["estado"] = nombres[clave]
            d["pka"] = pka.get((d["base"], clave))
        # Si se leen pocos, los dudosos y la comparación con los ligandos se pierden sin que se vea
        # los que PROPKA lee con su nombre estándar (una CYM que une un cluster, o un fosforilado, no tienen pKa)
        de_propka = [d for k, d in resultado.items() if d["base"] in ("HIS", "ASP", "GLU", "LYS", "CYS", "TYR", "ARG")
                     and d["original"] not in su.MODIFICADOS and k in nombres]
        con_pka = sum(1 for d in de_propka if d["pka"] is not None)
        if con_pka < 0.9 * len(de_propka):
            avisos.append(f"PROPKA gave a pKa to only {con_pka} of the {len(de_propka)} titratable residues: the "
                          "doubtful ones may be missing (a PROPKA version with another output?)")
    elif metodo == "propka":
        for d in resultado.values():
            p = d["pka_ligando"]
            if p is None:
                continue
            b = d["base"]
            if b == "HIS":
                d["estado"] = "HIP" if p > ph else "HIE"
            elif b in ("ASP", "GLU"):
                d["estado"] = su.ESTADOS[b][1] if p > ph else b
            elif b == "LYS":
                d["estado"] = "LYN" if p < ph else "LYS"
            elif b == "CYS":
                d["estado"] = "CYM" if p < ph else "CYS"
            d["pka"] = p
    return resultado, avisos


# Los residuos cuyo otro estado no tiene Amber (ni ff14SB ni ff19SB): su nombre y qué sería
SIN_OTRO_ESTADO = {"TYR": ("TYM", "the phenolate"), "ARG": ("ARN", "the neutral Arg")}


def protonado(estado):
    """True si el estado lleva el H titulable (para comparar con lo que diría el pKa)"""
    return estado in ("HIP", "ASH", "GLH", "LYS", "CYS", "TYR", "ARG")


def tramos_residuos(residuos):
    """'A:301-308, D:101-102' (números seguidos de la misma cadena juntos)"""
    partes, previo = [], None
    for r in residuos:
        if previo and r["cadena"] == previo["cadena"] and r["resi"] == previo["resi"] + 1 and not r["icode"]:
            partes[-1][1] = r["resi"]
        else:
            partes.append([f"{r['cadena']}:{r['resi']}{r['icode']}", r["resi"]])
        previo = r
    return ", ".join(ini if str(fin) == ini.split(":")[1] else f"{ini}-{fin}" for ini, fin in partes)


def propuesta_metal(st):
    """El modelo que propone el review para un metal o cluster: ('mcpb' / 'nonbonded' / None si no va en [metals],
    por qué). Los clusters Fe-S solo enlazados. Un metal de transición que coordinan dos o más residuos, enlazado
    (MCPB.py): con el modelo de Lennard-Jones la coordinación se pierde. Pt y Pd unidos a algo, también (sus enlaces son
    covalentes). Mg2+, Ca2+ y los alcalinos, nonbonded. Sin 6-31G* (después del Kr: Pd, Pt, Cd, Hg...) MCPB.py no se
    puede hacer: nonbonded si Amber tiene su ion, y si no, ninguno"""
    if st["tipo"] == "cluster":
        return "mcpb", "Fe-S cluster: only as a bonded model"
    if st["tipo"] == "cofactor":
        return None, ("cofactor with a metal: give its parameters in [parameters] (makep only splits ions and Fe-S "
                      "clusters)")
    if st["alcalino"]:
        return None, "alkali ion: nonbonded"
    if st.get("n_cadena"):  # el amino N-terminal o una amida de la cadena principal: sin un H que Amber le pone
        return None, "bound by a backbone N that has lost its H, which makep cannot build: see the warning"
    el = st["residuo"]["atomos"][0]["elemento"].upper()
    n = len(st["residuos"])
    nombre = el[0] + el[1:].lower()
    enlazado = None
    if el in ("PT", "PD") and n:  # con 1 residuo salía nonbonded
        enlazado = "Pt and Pd make covalent bonds that a Lennard-Jones ion does not keep"
    elif el in su.GRUPO_D and n >= 2:
        enlazado = f"transition metal bound to {n} residues: the nonbonded model may lose the coordination"
    if enlazado and el in su.CON_631GS:
        return "mcpb", enlazado + (": only as a bonded model" if el in ("PT", "PD") else "")
    if st["resn"] not in su.IONES:  # sin ion de Lennard-Jones en Amber (PT4, AU3, GA, los Mo y W...)
        return None, ((f"makep cannot model {nombre}: B3LYP/6-31G* of MCPB.py has no basis for it (6-31G* stops at Kr) "
                       "and " if el not in su.CON_631GS else "")
                      + f"Amber has no Lennard-Jones ion for {st['resn']}. Give its parameters in [parameters]")
    if enlazado:
        return "nonbonded", (f"{enlazado}, but a bonded model of {nombre} needs a basis set with an ECP (6-31G* "
                             "stops at Kr), which makep does not do yet. For the bonded site, published parameters "
                             "in [parameters]")
    return "nonbonded", ("bound to " + (f"{n} residue{'s' if n > 1 else ''}" if n else "no residue")
                         + (": ion with its Lennard-Jones parameters" if el not in su.GRUPO_D else "")
                         + (f". Amber has no Lennard-Jones ion for {su.COMO_DOS_MAS[st['resn']]}: nonbonded builds it "
                            f"as the 2+ ion ({su.IONES[st['resn']]}, charge +2), mcpb keeps its +3"
                            if st["resn"] in su.COMO_DOS_MAS else ""))


def texto_carga_metal(st, carga=None, multiplicidad=None):
    """'[4Fe-4S]2+ (2.5 per Fe), multiplicity 19 (high spin)' / 'Zn2+, multiplicity 1'"""
    q, desap, por_metal = su.carga_metal(st, carga)
    if st["tipo"] == "cluster":
        n_fe = sum(1 for a in st["residuo"]["atomos"] if a["elemento"].upper() == "FE")
        n_s = sum(1 for a in st["residuo"]["atomos"] if a["elemento"].upper() == "S")
        nombre = f"[{n_fe}Fe-{n_s}S]{'' if abs(q) == 1 else f'{abs(q):g}'}{'+' if q > 0 else '-' if q < 0 else ''} " \
                 f"({por_metal:.3g} per Fe)"
        m = multiplicidad or desap + 1
        return f"{nombre}, multiplicity {m}" + (" (high spin)" if not multiplicidad and desap else "")
    el = st["residuo"]["atomos"][0]["elemento"].upper()
    if st["tipo"] == "ion" and carga is None and st["residuo"]["resn"] not in su.CARGA_ION:
        # sin carga no hay espín: antes "Mo2+, multiplicity 3", inventados
        return f"{el[0]}{el[1:].lower()} (makep does not know the charge of {st['residuo']['resn']}: charge=<n>)"
    nombre = f"{el[0]}{el[1:].lower()}{'' if abs(q) == 1 else f'{abs(q):g}'}{'+' if q >= 0 else '-'}"
    m = multiplicidad or desap + 1
    espin = su.etiqueta_espin(el, q, desap) if st["tipo"] == "ion" else ""  # Cu2+ d9 sin etiqueta: solo hay uno
    return f"{nombre}, multiplicity {m}" + (f" ({espin})" if espin and not multiplicidad else "")


# Otro estado de oxidación de los metales de un átomo que cambian en las enzimas (el de por defecto: su.CARGA_ION)
OTRA_OXIDACION = {"FE": (2, 3), "CU": (1, 2), "MN": (2, 3), "CO": (2, 3)}


def otros_estados(st):
    """[(etiqueta, texto)] para METALS de un sitio con mcpb: los otros estados de oxidación (un cluster reducido u
    oxidado, los que puede tener con Fe2+/Fe3+, o el otro estado de un Fe, Cu, Mn o Co) y, con la SAM unida a un
    [4Fe-4S], lo que es cada uno en una enzima radical SAM"""
    q = su.carga_metal(st, (st.get("conf") or {}).get("carga"))[0]  # en el review, la de por defecto
    res = []
    if st["tipo"] == "cluster":
        sam = st["resn"] == "SF4" and any(resn == "SAM" for _, _, resn, _, _, _ in st["enlaces"])
        if sam and q == 2:
            res.append(("state", "[4Fe-4S]2+ with SAM bound is the resting state of a radical SAM enzyme"))
        for otra, cual in ((q - 1, "reduced"), (q + 1, "oxidized")):
            try:
                texto = texto_carga_metal(st, otra)
            except ValueError:
                continue
            if sam and otra == 1:
                cual = "reduced: in a radical SAM enzyme the state that gives SAM the electron that cleaves it"
            res.append(("other state", f"charge={otra:g}: {texto}, {cual}"))
    else:
        el = st["residuo"]["atomos"][0]["elemento"].upper()
        res += [("other state", f"charge={otra:g}: {texto_carga_metal(st, otra)}")
                for otra in OTRA_OXIDACION.get(el, ()) if otra != q]
    return res


y = fuente.y  # 'a, b and c' (en fuente, junto a plural)


def otro_ion(st):
    """¿Todas las distancias de los dadores de un sitio metálico (sin aguas, al menos dos) son más largas que las
    típicas? Entonces lo más probable es otro ion (un Na+ o un agua tomados por un Mg2+: el MG A:208 de 4DST, a 2,4-2,7
    Å de tres O de la cadena principal) o uno de ocupación parcial, no una estructura mal puesta"""
    otros = [e for e in st["enlaces"] if e[5] != "agua"]
    largas = [x for x in st["raras"] if x[4] > x[5]]
    return len(otros) >= 2 and len(largas) == len(otros)


def raras_vistas(st):
    """Las distancias raras de un sitio metálico que el review dice: sin las de un átomo que cuelga del dador que une el
    metal (su.sitios_metal, "agrupados"). Solo para el texto: lo que se decide (relax, otro_ion, qué se mueve en la
    optimización) sale de todas, st["raras"]"""
    return [x for x in st["raras"] if (x[0], x[1], x[3]) not in (st.get("agrupados") or {})]


def texto_relax_agrupados(st):
    """Por qué átomos se propone relax en un sitio cuyas distancias raras son todas de átomos que cuelgan de un dador:
    'O2 OXY A:157 2.68 Å, bonded to the O1 that binds', o '' si alguna es de un dador (raras_vistas)"""
    if raras_vistas(st):
        return ""
    partes = []
    for m, clave, resn, at, d, _ in st["raras"]:
        dador, por = st["agrupados"][(m, clave, at)]
        partes.append(f"{at} {resn} {clave} {d:.2f} Å, bonded {f'through {por} ' if por else ''}to the {dador} that "
                      "binds")
    return " and ".join(partes)


def causa_raras(st):
    """Por qué un sitio metálico tiene distancias raras (otro_ion o la estructura)"""
    if otro_ion(st):
        return ("all its donors are farther than typical: maybe it is another ion (a Na+, K+ or a water taken for it) "
                "or one of partial occupancy")
    return "the structure is off there"


def texto_casi(st):
    """La nota de los dadores de un sitio metálico entre CORTE_METAL y CASI_METAL (su.sitios_metal, "casi"), o '' """
    if not st.get("casi"):
        return ""
    n = len(st["casi"])
    return (", ".join(f"{resn} {clave} {at} at {d:.2f} Å of {m}" for m, clave, resn, at, d in st["casi"])
            + f": close to the metal but beyond the {su.CORTE_METAL:g} Å that bind it (the cutoff of MCPB.py), so "
            f"{'they are' if n > 1 else 'it is'} not in the model. A donor a little too far in the structure can "
            "still bind the metal: check it")


def texto_suelto(st, general):
    """Lo que se dice de un ion que no une ningún residuo (solo aguas, o nada, a CORTE_METAL), detrás de 'it': de qué
    puede ser y cómo quitarlo. general: [general] de lo que se monta, con su remove (si ya quita algo, se añade)"""
    return ("may be of the crystallization or of the solvent: "
            + (f"add {st['clave']} to remove to leave it out" if str(general.get("remove") or "").strip() else
               f"remove = {st['clave']} leaves it out"))


def texto_raras(st, modelo, relax=True):
    """El aviso de un sitio metálico con distancias raras (las filas con ! de su tabla en METALS). relax: mcpb relax
    en su línea de [metals]"""
    texto = f"unusual distances ({len(raras_vistas(st))}, marked !): {causa_raras(st)}"
    if modelo == "mcpb" and relax:
        texto += (". relax proposed in [metals]: before MCPB.py, GFN2-xTB optimizes the residues that bind it with "
                  "the rest fixed, and both QM models and the build use that geometry")
    elif modelo == "mcpb":
        texto += (". Without relax in [metals] these are what MCPB.py and the build start from (relax: GFN2-xTB "
                  "fixes them first)")
    return texto


def texto_sin_ligando(st, ya=()):
    """Los metales de un cluster sin nada a CORTE_METAL ('' si no hay): con una cadena lateral que podría unirlo cerca
    es un dador mal colocado (aviso), sin ninguna, un sitio abierto (nota). ya: claves que otro aviso ya dice (los
    dadores de la plantilla que no llegan: esos metales no se repiten). -> (texto, aviso)"""
    sin = [x for x in st.get("sin_ligando") or [] if not any(c[0] in ya for c in x["cerca"])]
    if not sin:
        return "", False
    partes, aviso = [], False
    for x in sin:
        if x["cerca"]:
            aviso = True
            partes.append(x["metal"] + ": " + ", ".join(
                f"{resn} {clave} {at} at {d:.2f} Å" + (f" (binds {otro} now)" if otro else "")
                for clave, resn, at, d, otro in x["cerca"][:2]))
        else:
            partes.append(f"{x['metal']}: no side chain that could bind it within {su.CERCA_SIN_LIGANDO:g} Å")
    texto = (f"{y(x['metal'] for x in sin)} {'has' if len(sin) == 1 else 'have'} no ligand within "
             f"{su.CORTE_METAL:g} Å ({', '.join(partes)})")
    if aviso:
        texto += (". In a Fe-S cluster every Fe has its ligand: that side chain is placed badly (a template or a model "
                  "made without the cluster), and MCPB.py would make the site without it. Better a template where "
                  "every Fe has its ligand (makep system review --transplant, see HOMOLOGS)")
    else:
        texto += (". An open site (the unique Fe of a radical SAM enzyme binds SAM there, that of aconitase its "
                  "substrate): MCPB.py makes it with that Fe bound only to the cluster")
    return texto, aviso


def texto_aguas_sitio(claves, por_que_agua, mcpb):
    """La fila waters de un sitio de METALS: sus aguas y, de cada una, si se monta y por qué (por_que_agua, de la
    vista: motivos_por_agua). Si ninguna se monta, solo las claves (nada del montaje, ni la nota del modelo enlazado).
    Si todas por lo mismo, las claves con su motivo ('(kept: metal_waters = yes)' o '(kept: crystal_waters = all)':
    también las que entran por crystal_waters). Si no, cada grupo con lo suyo ('not kept' las que no se
    montan), también si ninguna entra por metal_waters: una que se monta no hace montadas a las demás (el any()
    de antes). mcpb: el modelo enlazado de MCPB.py, que deja fuera de él las que se montan (la nota es solo de
    ellas)"""
    nota = "left out of the bonded model, nonbonded" if mcpb else ""
    motivos = [por_que_agua.get(a) for a in claves]
    if not any(motivos):
        return ", ".join(claves)
    if len(set(motivos)) == 1:
        return ", ".join(claves) + f" (kept: {motivos[0]}{f', {nota}' if nota else ''})"
    grupos = {}
    for a, m in zip(claves, motivos):
        grupos.setdefault(f"kept: {m}" if m else "not kept", []).append(a)
    return (", ".join(f"{', '.join(ks)} ({t})" for t, ks in grupos.items())
            + (f". The kept ones are {nota}" if nota else ""))


def lineas_metales(sitios, propuestas, numero_de=None, en_metals=None, relax=(), por_que_agua=None, sueltos=None,
                   en_remove=(), *, montados, cadenas_montadas=None):
    """El cuerpo de la sección METALS de review.txt: cada metal o cluster con el modelo que se propone y una tabla de
    lo que lo une (! en las distancias raras, y de qué dador cuelga un átomo unido a otro más cercano, alineada entre
    sitios), y lo que es cada modelo. La fila del sitio dice su ocupación (ocupacion_ligando). en_metals: las claves
    de los que van en [metals] (los de las cadenas que no se montan, no). relax: las claves con mcpb relax.
    por_que_agua: {clave: por qué se monta} de las aguas que monta la vista (motivos_por_agua): la fila waters dice
    de cada agua del sitio si se monta, nunca de todas por una. sueltos: {clave: texto_suelto}
    de los iones que se montan y no unen ningún residuo. en_remove: las claves de los que remove deja fuera.
    montados: las claves de la vista del montaje efectivo (rv.monta.lista): la ocupación de un metal que no se monta
    dice lo del cristal y nada del montaje. cadenas_montadas: las cadenas que se montan (rv.monta.cadenas): un
    sitio fuera de en_metals cuya cadena se monta no dice "its chain is not built" (la de la propuesta no es la que
    se monta tras --again: 4INS con chains = C,D). None: las de los sitios de en_metals, como antes"""
    por_que_agua, sueltos = por_que_agua or {}, sueltos or {}
    numero_de = numero_de or {}
    if not sitios:
        return []
    lin = fuente.parrafo(f"What binds each metal or cluster within {su.CORTE_METAL:g} Å, and the model proposed in "
                         "[metals]")
    filas_de = {}
    for st in sitios:
        raras = {(m, clave, at): ref for m, clave, _, at, _, ref in raras_vistas(st)}
        notas = {k: f"unusual (typical {ref:.2f})" for k, ref in raras.items()}
        for k, (dador, por) in st["agrupados"].items():
            notas[k] = f"bonded {f'through {por} ' if por else ''}to {dador}, which binds it: one donor"
        filas_de[st["clave"]] = [([f"{m}-{at}", f"{resn} {clave}", f"{d:.2f} Å", notas.get((m, clave, at), "")],
                                  "!" if (m, clave, at) in raras else " ")
                                 for m, clave, resn, at, d, _ in st["enlaces"]]
    minimos = fuente.anchos_tabla([f for v in filas_de.values() for f, _ in v])
    con_otros = False
    for st in sitios:
        modelo, motivo = propuestas[st["clave"]]
        if modelo and en_metals is not None and st["clave"] not in en_metals:
            modelo, motivo = None, (f"it is in remove, {modelo} if you build it" if st["clave"] in en_remove else
                                    f"its chain is not built, {modelo} if it were"
                                    if cadenas_montadas is None or st["residuo"]["cadena"] not in cadenas_montadas
                                    else f"not in the chains proposed, {modelo} if it were")
        cab = ""
        if modelo == "mcpb":
            try:
                cab = texto_carga_metal(st) + ": "
            except ValueError:
                pass
        # lo que dice el cristal del ion o del cluster, como en HETATM (y del montaje, si se monta)
        ocupacion = ocupacion_ligando(st["residuo"], st["clave"] in montados)
        lin += [""] + fuente.campo(f"{st['resn']} {st['clave']}", f"{cab}{modelo or 'not in [metals]'} ({motivo})"
                                   + (f", {ocupacion}" if ocupacion else ""), 2)
        filas = filas_de[st["clave"]]
        if filas:
            lin += fuente.tabla([f for f, _ in filas], 4, [m for _, m in filas], minimos=minimos)
        else:
            lin += fuente.parrafo(f"nothing within {su.CORTE_METAL:g} Å", 4)
        if st["aguas"]:
            lin += fuente.campo("waters", texto_aguas_sitio(st["aguas"], por_que_agua, modelo == "mcpb"))
        if st["clave"] in sueltos:
            lin += fuente.linea_aviso(f"{st['resn']} {st['clave']} binds no residue, so it is not a metal site. It "
                                      f"{sueltos[st['clave']]}", numero_de.get(f"metal:{st['clave']}"), nota=True)
        if modelo == "mcpb":
            try:
                for etiqueta, texto in otros_estados(st):
                    lin += fuente.campo(etiqueta, texto)
                    con_otros = True
            except ValueError:  # una carga imposible en [metals]: ya lo dice el aviso de system.conf
                pass
        if raras_vistas(st):
            lin += fuente.linea_aviso(texto_raras(st, modelo, st["clave"] in relax),
                                      numero_de.get(f"metal:{st['clave']}"))
        texto, aviso = texto_sin_ligando(st)
        if texto:
            lin += fuente.linea_aviso(texto, numero_de.get(f"metal:{st['clave']}"), nota=not aviso)
        if texto_casi(st):
            lin += fuente.linea_aviso(texto_casi(st), numero_de.get(f"metal:{st['clave']}"), nota=True)
        for texto in dict.fromkeys(st.get("puentes") or ()):
            lin += fuente.linea_aviso(texto, numero_de.get(f"metal:{st['clave']}"))
        for _, texto in dict.fromkeys(st.get("dadores_raros") or ()):
            lin += fuente.linea_aviso(texto, numero_de.get(f"metal:{st['clave']}"))
        if su.texto_n_cadena(st):
            lin += fuente.linea_aviso(su.texto_n_cadena(st), numero_de.get(f"metal:{st['clave']}"))
    lin += [""] + fuente.parrafo(
        "Models: mcpb = bonded model made by MCPB.py (makep system params), nonbonded = an ion with its Lennard-Jones "
        "parameters, nonbonded 1264 = the same with the 12-6-4 term of Li and Merz (the polarization by charged "
        "donors, phosphates or carboxylates, that the 12-6 ion lacks)")
    if any(m == "mcpb" for m, _ in propuestas.values()):
        lin += [""] + fuente.parrafo(f"What makep system params computes for a site with mcpb (MCPB.py, Gaussian "
                                     f"{metales.METODO_QM}):") + lineas_qm_metal(con_otros)
        lin += fuente.campo(
            "relax", "with [metals] X = mcpb relax (proposed when the distances to the metal are unusual: a model, a "
            "frame of another MD), GFN2-xTB first optimizes in the large model the residues that bind it and the H, "
            "with the rest fixed (the cluster core and the ligands if their distances are normal, and the cuts). Both "
            "QM models and the build use that geometry, and makep system shows the distances before and after", 4, 14)
        lin += fuente.campo(
            "qm", "with qm = orca in [general], the same models are computed with ORCA 6 instead of Gaussian (B3LYP/G "
            "6-31G* with RIJCOSX, prog_jobs/puente_orca.py), and with qm = mixed the optimization of the small model "
            "and the large model with ORCA and the frequencies with Gaussian (in 3CB8, the faster of each). The d "
            "functions of ORCA are spherical and those of Gaussian "
            "Cartesian, so the numbers differ a little", 4, 14)
    return lin


def lineas_qm_metal(con_otros=False):
    """Lo que se calcula en un sitio con mcpb y lo que significan la carga y el espín (review.txt, METALS).
    con_otros: algún sitio tiene sus otros estados de oxidación debajo"""
    return (fuente.campo(
        "small model", "the metals and the side chains that bind them, cut and capped with H. Gaussian optimizes its H "
        "(mcpb_opt = hydrogens: the bonds and angles to the metal as in the crystal) or all of it (all: the Hessian "
        "of a minimum, with the equilibrium values still those of the crystal), then the Hessian (Freq). The force "
        "constants of the bonds and angles to the metal come from it (Seminario method)",
        4, 14)
        + fuente.campo(
            "large model", "the same residues whole (with their backbone, capped): its electrostatic potential "
            "(Merz-Kollman), to which the RESP charges of every atom of the site are fitted", 4, 14)
        + fuente.campo(
            "charge", "the oxidation state of the metal or cluster ([metals] charge=). By default that of its code in "
            "the PDB (FE is Fe3+, FE2 Fe2+, CU Cu2+, CU1 Cu+, a cluster in its resting state" + (", the others under "
            "each site" if con_otros else "") + "), and deposited structures do not always use the right code (FE "
            "for a Fe2+ site): check it with what is known of the protein. The charges and force constants are those "
            "of that state and stay fixed in the MD: a classical model has no electron transfer and no bond made or "
            "broken. To compare two states, build both ([state X: metals])", 4, 14)
        + fuente.campo(
            "spin", "the multiplicity of the QM models ([metals] multiplicity=). By default high spin for the 3d "
            "metals and the clusters (all the unpaired electrons parallel, also between the Fe of a cluster: "
            "ferromagnetic), one determinant that converges, as MCPB.py is usually run. Low spin for the 4d and 5d "
            "metals (Pt2+, Pd2+), Co(III), Ni(III) and a square-planar Ni2+. The Fe(III) of a Fe nitrile hydratase is "
            "low spin too: multiplicity=2. The real ground state of a Fe-S cluster is antiferromagnetic (S = 0 in "
            "[4Fe-4S]2+, 1/2 in [4Fe-4S]+), which needs broken-symmetry DFT and is not done here: a multiplicity "
            "below high spin on a site with several open-shell metals is refused (multiplicity 1 gives a "
            "closed-shell wavefunction far above the real state, and one in between an uncontrolled spin state). "
            "In a B3LYP/6-31G* [2Fe-2S](SH)4 model at the crystal geometry, broken symmetry changes the charges by "
            "about 0.05 e at most and the force constants of the core by up to about 17 % (those of the Cys "
            "unchanged), and with mcpb_opt = hydrogens the geometry is that of the structure. If the cluster itself "
            "matters, compare with published Fe-S parameters (Carvalho and Swart, J. Chem. Inf. Model. 2014). "
            "Metals after Kr (Pd, Pt, Cd, Hg...) have no 6-31G* basis: makep does not build them with MCPB.py", 4, 14)
        + fuente.campo(
            "residues", "those that bind a metal get the state it implies (CYM, HID or HIE in [protonation]) and a "
            "ligand amine bound to it stays neutral", 4, 14)
        + fuente.campo(
            "time", "the small model is the long part: hours to more than a day, much more with mcpb_opt = all. A job "
            "that runs out of time is not lost: makep system params again goes on from where it stopped (--cpus N asks "
            "for more CPUs than the default, up to those of a node)", 4, 14))


def texto_partida(orig, partes):
    """El aviso de una cadena del fichero que leer_pdb partió en varias (su.cadenas_partidas)"""
    motivos = list(dict.fromkeys(m for _, _, _, m in partes if m))
    return (f"chain {orig} of the file holds {len(partes)} chains ({'. '.join(motivos)}, with no peptide bond in "
            "between): read as " + ", ".join(f"{c} ({orig}:{a}-{b} of the file)" if c == orig or len(partes) < 2
                                             else f"{c} (the next {orig}:{a}-{b})" for c, a, b, _ in partes)
            + ". The residue numbers stay, only the letter changes: review.txt, system.conf and the build use these "
            "letters. If it is really one chain, fix the numbering (or the TER and OXT) in the file")


def modificados(prot):
    """Los aminoácidos modificados de la cadena (SEP, KCX...): (los que Amber monta, los que se montan como su padre)"""
    mods = [r for r in prot if r["resn"] in su.MODIFICADOS]
    return [r for r in mods if r["resn"] in su.MODIFICADOS_AMBER], [r for r in mods if r["resn"] not in su.MODIFICADOS_AMBER]


def claves_modificados(rs):
    """'KCX A,C,E,G:201, SMC A,C,E,G:256': las copias del mismo residuo en una"""
    orden = list(dict.fromkeys(r["cadena"] for r in rs))
    grupos = {}
    for r in rs:
        grupos.setdefault((r["resn"], r["clave"].split(":", 1)[1]), []).append(r["cadena"])
    return ", ".join(f"{resn} {fuente.tramo_cadenas(cs, orden)}:{num}" for (resn, num), cs in grupos.items())


def texto_modificados(amber):
    """'phosphorylated: charge -2, the dianion of pH 7 (S1P, T1P, Y1P in [protonation] for -1)' y lo de los demás"""
    partes = []
    fosfo = sorted({r["resn"] for r in amber if su.MODIFICADOS_AMBER[r["resn"]][0] == "phosaa"})
    if fosfo:
        partes.append("phosphorylated, leaprc.phosaa: " + ", ".join(
            f"{x} {su.MODIFICADOS_AMBER[x][1]:+d}" for x in fosfo)
            + ". At pH 7 the phosphate is mostly a dianion, the monoanion (-1) is "
            + ", ".join(e for x in fosfo for e in su.ESTADOS.get(x, [])[1:]) + " in [protonation]")
    otros = sorted({r["resn"] for r in amber} - set(fosfo))
    if otros:
        partes.append(", ".join(otros) + ": in the Amber libraries")
    return ". ".join(partes)


def texto_alias(amber):
    """'. S2P B:306 of the file is built as SEP (...)' de los fosforilados que el fichero trae con el nombre de otra
    base de parámetros (su.ALIAS_FOSFORILADOS, "resn_fichero"), o '' """
    alias = [r for r in amber if r.get("resn_fichero")]
    if not alias:
        return ""
    partes = []
    for r in alias:
        cambios = [(a["nombre_fichero"], a["nombre"]) for a in r["atomos"] if a.get("nombre_fichero")]
        partes.append(f"{r['resn_fichero']} {r['clave']} of the file is built as {r['resn']}"
                      + (f" with its phosphate oxygens {', '.join(x for x, _ in cambios)} renamed "
                         f"{', '.join(y for _, y in cambios)}" if cambios else ""))
    return (". " + ", ".join(partes) + ": the same residue under the name of another parameter set, here with the "
            "phosaa parameters of Amber and charge -2 (not the ones the structure was run with)")


def texto_alias_no(lig):
    """Por qué un S2P, T2P o Y2P no se lee como el SEP, TPO o PTR de phosaa (su.alias_fosforilado), o '' """
    if not lig.get("alias_no"):
        return ""
    return (f" ({lig['resn']} is the name of {su.ALIAS_FOSFORILADOS[lig['resn']]} in other parameter sets, but "
            f"{lig['alias_no']}: it is not read as {su.ALIAS_FOSFORILADOS[lig['resn']]})")


def nombre_cap(lado):
    """'ACE before A:1' o 'NME after A:9': el cap de un lado (clave, "N" o "C")"""
    return f"ACE before {lado[0]}" if lado[1] == "N" else f"NME after {lado[0]}"


MAX_EXTREMOS = 12  # los caps de los extremos que nombra su frase (los demás, "and n more"): no son un problema


def frase_extremos(reg, numero_de, cerca):
    """INV_EXTREMOS: 'Chain ends capped in the build: ACE before A:1, NME after A:348'. No dice si el extremo es el
    de la proteína (eso es de UniProt, SOURCE)"""
    lados = reg["lados"]
    return ("Chain ends capped in the build: " + ", ".join(nombre_cap(x) for x in lados[:MAX_EXTREMOS])
            + (f" and {len(lados) - MAX_EXTREMOS} more" if len(lados) > MAX_EXTREMOS else ""))


def motivo_cap_pdb(x):
    """Por qué no se usa un ACE/NME del PDB (un registro de del_pdb de caps_que_pone)"""
    if x["motivo"] in (FUERA_CADENA, FUERA_REMOVE):
        return f"{x['cierra'][0]} is not built ({POR_QUE_FUERA[x['motivo']]})"
    if x["motivo"] == CAP_NO_PEDIDO:
        return f"caps does not ask for an {nombre_cap(x['cierra'])}"
    if x["motivo"] == CAP_SIN_PESADOS:
        return "it has no heavy atoms"
    return f"another {x['nombre']} of the PDB closes {x['cierra'][0]} (the build uses the last one in the file)"


def frase_del_pdb(reg, numero_de, cerca):
    """INV_DEL_PDB: los ACE/NME del PDB, todos. Si se usan todos, la frase de siempre ('They stay'); si no, los que se
    quedan y, de cada uno de los demás, por qué no se usa"""
    caps = reg["caps"]
    texto = (f"Caps already in the PDB{fuente.ref_item(numero_de.get('caps:pdb'))}: "
             + ", ".join(f"{x['nombre']} {x['clave']}" for x in caps))
    usados = [f"{x['nombre']} {x['clave']}" for x in caps if x["usado"]]
    if len(usados) == len(caps):
        return texto + ". They stay (the build keeps their coordinates)"
    partes = [", ".join(usados) + (" stays (the build keeps its coordinates)" if len(usados) == 1 else
                                   " stay (the build keeps their coordinates)")] if usados else []
    partes += [f"{x['nombre']} {x['clave']} is not used: {motivo_cap_pdb(x)}" for x in caps if not x["usado"]]
    return texto + ". " + ". ".join(partes)


def frase_sin_escribir(reg, numero_de, cerca):
    """INV_SIN_ESCRIBIR: 'Requested but not written: NME after H:268 (CA, C or O missing)'. Todos: son un problema"""
    return "Requested but not written: " + ", ".join(f"{nombre_cap(x)} ({reg['motivos'][x]})" for x in reg["lados"])


COLA_HUECOS = (" with neutral ACE/NME ends instead of charged termini, which are not real. Better model them first "
               "(Modeller, PDBFixer, AlphaFold) if they are close to what you study")


def frase_huecos(reg, numero_de, cerca):
    """INV_HUECOS: la cabecera de los huecos. Todos cerrados por los dos lados, sobre los residuos del PDB: la frase de
    siempre, byte a byte. Si no, cuántos cierra caps = gaps por los dos lados de los de lo que se monta ('would close'
    sin gaps en caps: los que se podrían). Sin filas, 'No gaps' (lineas_cadenas la pone en la línea de lo que no hay)"""
    ref = fuente.ref_item(numero_de.get("caps:gaps"))
    if not reg["filas"]:
        return "No gaps"
    if reg["como_antes"]:
        return f"Gaps ({reg['filas']}): caps = gaps{ref} closes them" + COLA_HUECOS
    if not reg["montados"]:
        return f"Gaps ({reg['filas']}): none is in what is built"
    return (f"Gaps ({reg['filas']}): caps = gaps{ref} {'closes' if reg['que'] == INV_MONTADO else 'would close'} "
            f"{reg['cerrados']} of the {fuente.plural(reg['montados'], 'gap')} in what is built on both sides"
            + COLA_HUECOS)


def frase_hueco(reg, numero_de, cerca):
    """INV_HUECO: una fila, 'between A:148 and A:156 (C-N 7.9 Å)' (los residuos y la distancia del PDB) y lo que es
    distinto en lo que se monta: su cadena no se monta, no es un hueco ahí, está entre otros residuos o el PDB no lo
    tiene ('between A:21 and A:23 (made by remove)'). Y de uno de lo que se monta que no se cierra, qué cap se escribe y
    por qué no el otro (sin gaps en caps, el que no se podría escribir). cerca: las claves cerca del foco"""
    a, b = reg["residuos"]
    if reg["relacion"] == HUECO_NUEVO:
        texto = f"between {a} and {b} (made by {reg['motivo'] or 'what is not built'})"
    else:
        d = reg["distancia"]
        texto = f"between {a} and {b}" + (f" (C-N {d:.1f} Å)" if d else " (C or N missing)")
    texto += ", near the focus" if a in cerca or b in cerca else ""
    extras, motivo = [], f" ({reg['motivo']})" if reg["motivo"] else ""
    if reg["relacion"] == HUECO_SIN_CADENA:
        extras.append(f"its chain is not built{motivo}")
    elif reg["relacion"] == HUECO_NO:
        extras.append(f"not a gap in what is built{motivo}")
    elif reg["relacion"] == HUECO_OTROS:
        extras.append(f"in what is built between {reg['en_build'][0]} and {reg['en_build'][1]}{motivo}")
    elif reg["relacion"] == HUECO_PARTE:
        extras.append(f"in what is built part of the gap between {reg['en_build'][0]} and {reg['en_build'][1]}"
                      + motivo)
    estados = reg["estados"]
    if reg["que"] == INV_MONTADO and reg["estado"] != CERRADO:
        hechos = [x for x in reg["lados"] if estados[x] in (LADO_ESCRITO, LADO_DEL_PDB)]
        extras += [f"only the {nombre_cap(x)} is written" for x in hechos]
        extras += [f"no {nombre_cap(x)} ({reg['motivos'][x]})" for x in reg["lados"] if estados[x] == LADO_FALTA]
    elif reg["que"] == INV_POSIBLE:
        extras += [f"no {nombre_cap(x)} could be written ({reg['motivos'][x]})" for x in reg["lados"]
                   if estados[x] == LADO_IMPOSIBLE]
    return texto + (": " + ", ".join(extras) if extras else "")


def frase_caps(reg, numero_de=None, cerca=frozenset()):
    """La frase de un registro del inventario de los caps y los huecos (inventario_caps), con su escritor (uno por
    tipo). numero_de: los números de los puntos (la referencia al punto, donde estaba). cerca: las claves de cerca del
    foco (', near the focus' en la fila de un hueco)"""
    escritores = {INV_DEL_PDB: frase_del_pdb, INV_EXTREMOS: frase_extremos, INV_SIN_ESCRIBIR: frase_sin_escribir,
                  INV_HUECOS: frase_huecos, INV_HUECO: frase_hueco}
    return escritores[reg["tipo"]](reg, numero_de or {}, cerca)


# ------------------------------------------------- los caps y los huecos de los demás textos (V5b.3), de los registros
# PROTEIN IN THE MODEL, SOURCE, CHECK IN y el comentario de caps: de los mismos registros que CHAINS (la fila de un
# hueco del inventario, rv.monta.inventario) o del registro de un extremo (registro_lado, de rv.monta.caps). Tres
# clases de afirmación, sin mezclarlas: lo que se monta (solo de la vista), la evidencia del PDB y la propuesta (como
# propuesta)
def registro_lado(datos, lado):
    """El registro de un lado (clave, "N" o "C"), solo de la vista (datos: rv.monta.caps, caps_que_pone): {"lado",
    "estado" (LADO_DEL_PDB, LADO_ESCRITO, LADO_FALTA, LADO_IMPOSIBLE o LADO_POSIBLE), "motivo" (el de la nota de
    preparar_pdb, o por qué no se podría escribir) y "origen" (la clave del ACE/NME del PDB que se escribe, o None)}.
    La única regla del estado de un lado: también la de inventario_caps"""
    lado = tuple(lado)
    reusados = dict(datos["reusados"])
    if lado in reusados:
        estado, motivo = LADO_DEL_PDB, None
    elif lado in datos["escritos"]:
        estado, motivo = LADO_ESCRITO, None
    elif lado in datos["sin_escribir"]:
        estado, motivo = LADO_FALTA, datos["sin_escribir"][lado]
    # sin pedirlo: un ACE/NME del PDB que cierra ese lado se usaría
    elif lado in datos["no_caben"] and not any(tuple(x["cierra"]) == lado and x["motivo"] == CAP_NO_PEDIDO
                                               for x in datos["del_pdb"]):
        estado, motivo = LADO_IMPOSIBLE, datos["no_caben"][lado]
    else:
        estado, motivo = LADO_POSIBLE, None
    return {"lado": lado, "estado": estado, "motivo": motivo, "origen": reusados.get(lado)}


def registros_extremos(datos):
    """{"A:N": registro_lado} de los dos extremos de cada cadena que se monta (datos["extremos"]: su primer y su último
    residuo en lo que se monta, con remove también). Una cadena que no se monta no está"""
    res = {}
    for c, primero, ultimo in datos["extremos"]:
        res[f"{c}:N"] = registro_lado(datos, (primero, "N"))
        res[f"{c}:C"] = registro_lado(datos, (ultimo, "C"))
    return res


def lado_efectivo(monta, clave, lado):
    """El lado de lo que se monta donde va el cap del lado (clave, lado) de la estructura: el suyo si su residuo se
    monta y, si remove lo quita, el del residuo de proteína de su cadena que se monta más cerca hacia dentro (N: el
    siguiente, C: el anterior). None si no queda ninguno (su cadena no se monta). monta: rv.monta (su lista y el orden
    de los residuos de proteína de la estructura, orden)"""
    montados = {r["clave"] for r in monta.lista if r["tipo"] == "proteina"}
    if clave in montados:
        return (clave, lado)
    cad = dict(monta.orden).get(clave)
    ks = [k for k, c in monta.orden if c == cad]
    if clave not in ks:
        return None
    i = ks.index(clave)
    return next(((k, lado) for k in (ks[i + 1:] if lado == "N" else ks[:i][::-1]) if k in montados), None)


def registro_extremo(monta, cadena, clave, lado):
    """El registro (registro_lado) del extremo de la estructura (clave, lado) de cadena en lo que se monta: el del
    lado efectivo (lado_efectivo) si es un corte de lo que se monta (el extremo de su cadena o un lado de un hueco:
    H:246 de 1H8D, que da al hueco H:246-H:259) y, si no, el del extremo de su cadena. None si su cadena no se monta"""
    datos = monta.caps
    efectivo = lado_efectivo(monta, clave, lado)
    if efectivo is None:
        return None
    cortes = {x for _, p, u in datos["extremos"] for x in ((p, "N"), (u, "C"))}
    cortes |= {x for a, b in datos["huecos"] for x in ((a, "C"), (b, "N"))}
    if efectivo in cortes:
        return registro_lado(datos, efectivo)
    return registros_extremos(datos).get(f"{cadena}:{lado}")


def extremos_del_punto(extremos, monta):
    """[(extremo, registro)] de los extremos de la propuesta (['A:N'], rv.extremos) cuya cadena se monta: los que
    explica el punto caps:ends de CHECK IN, cada uno con el registro del extremo de su cadena en lo que se monta (lo
    que pide 'A:N' en caps: registros_extremos)"""
    regs = registros_extremos(monta.caps)
    return [(x, regs[x]) for x in extremos if x in regs]


def con_cap(reg):
    """¿Escribe el build un cap en el lado de este registro (uno nuevo o uno del PDB)?"""
    return reg["estado"] in (LADO_ESCRITO, LADO_DEL_PDB)


def frase_extremo_imposible(reg):
    """CHECK IN, un extremo de la propuesta donde no se puede escribir un cap (reg: registro_lado, LADO_IMPOSIBLE):
    'H:268 cannot get a cap (no NME after H:268: C or O missing)'. Una posibilidad, no lo que se monta"""
    return f"{reg['lado'][0]} cannot get a cap (no {nombre_cap(reg['lado'])}: {reg['motivo']})"


def frase_extremo(reg, ref=""):
    """Lo que se monta en el extremo de una cadena (reg: registro_lado), PROTEIN IN THE MODEL y CHECK IN: 'A:4 gets a
    cap', 'L:1 has no cap (no ACE before L:1: N, CA or C missing)' o 'A:1 has no cap (not in caps)'. ref: la
    referencia al punto de los extremos, con el cap"""
    k = reg["lado"][0]
    if con_cap(reg):
        return f"{k} gets a cap{ref}"
    if reg["estado"] == LADO_FALTA:
        return f"{k} has no cap (no {nombre_cap(reg['lado'])}: {reg['motivo']})"
    return f"{k} has no cap (not in caps)"


def frase_extremo_fuente(reg, clave, ref="", propuesto=False):
    """SOURCE, lo que sigue a la clave de un extremo que no es el de la proteína (clave: la del PDB): 'is not an end
    of the protein: capped. '. reg: registro_lado del extremo de su cadena en lo que se monta (None: no se monta). Si
    el cap va en otro residuo (remove), cuál: 'capped (ACE before A:4)'. propuesto: con su punto de CHECK IN ('cap
    proposed', con ref)"""
    if reg is None:
        return "is not an end of the protein, but no cap: its chain is not built. "
    if con_cap(reg):
        donde = f" ({nombre_cap(reg['lado'])})" if reg["lado"][0] != clave else ""
        return f"is not an end of the protein: {'cap proposed' + donde + ref if propuesto else 'capped' + donde}. "
    if reg["estado"] == LADO_FALTA:
        return f"is not an end of the protein, but no cap: no {nombre_cap(reg['lado'])} ({reg['motivo']}). "
    return "is not an end of the protein, but no cap: not in caps. "


def frase_cierre(fila, ref=""):
    """PROTEIN IN THE MODEL, tras 'A gap between A:148 and A:156': lo que se monta en ese hueco del PDB (fila: la suya
    del inventario, INV_HUECO, o None). Cerrado por los dos lados entre sus mismos residuos, ': caps = gaps' (la de
    siempre); entre otros, los dos caps que lo cierran; si no, lo que se escribe y lo que no. Nada si caps no lo pide,
    si su cadena no se monta o si no es un hueco en lo que se monta"""
    if not fila or fila["que"] != INV_MONTADO or not fila["lados"]:
        return ""
    a, b = fila["lados"]
    if fila["estado"] == CERRADO:
        if fila["relacion"] == HUECO_IGUAL:
            return f": caps = gaps{ref}"
        return f": the {nombre_cap(a)} and the {nombre_cap(b)} close it{ref}"
    return ": not closed, " + _lados_abiertos(fila)


def _lados_abiertos(fila):
    """'only the NME after L:1C is written, no ACE before L:1 (N, CA or C missing)': los dos lados de un hueco que no
    se cierra (fila del inventario)"""
    estados = fila["estados"]
    partes = [f"only the {nombre_cap(x)} is written" for x in fila["lados"] if estados[x] in (LADO_ESCRITO,
                                                                                              LADO_DEL_PDB)]
    partes += [f"no {nombre_cap(x)} ({fila['motivos'][x]})" for x in fila["lados"] if estados[x] == LADO_FALTA]
    return ", ".join(partes) or "no cap is written"


def frase_hueco_punto(fila):
    """CHECK IN, un hueco de lo que se monta (fila del inventario con sus lados): 'H:147-H:150 closed' o 'L:1C-L:1 with
    only the NME after L:1C (no ACE before L:1: N, CA or C missing)'"""
    x, y = fila["en_build"]
    if fila["estado"] == CERRADO:
        return f"{x}-{y} closed"
    estados = fila["estados"]
    hechos = [nombre_cap(z) for z in fila["lados"] if estados[z] in (LADO_ESCRITO, LADO_DEL_PDB)]
    faltan = [f"no {nombre_cap(z)}: {fila['motivos'][z]}" for z in fila["lados"] if estados[z] == LADO_FALTA]
    return (f"{x}-{y} with " + (f"only the {hechos[0]}" if hechos else "no cap")
            + (f" ({', '.join(faltan)})" if faltan else ""))


def mismos_caps(a, b):
    """¿Son el mismo valor de caps (su.leer_caps), aunque se escriban en otro orden?"""
    try:
        return su.leer_caps(a) == su.leer_caps(b)
    except ValueError:
        return " ".join(str(a).split()) == " ".join(str(b).split())


def prefijo_caps(parte, uso, propuesto):
    """El principio de un punto de CHECK IN que explica una parte de la propuesta de caps (parte: 'gaps', 'A:N'):
    'caps = gaps' si system.conf tiene el valor propuesto y, si no (--again con otro), el valor en uso con la parte
    como propuesta, como el de crystal_waters: 'caps = no (gaps proposed)'. Sin parte (la propuesta no pondría nada
    ahí con lo que se monta), solo el valor en uso"""
    if mismos_caps(uso, propuesto):
        return f"caps = {parte}"
    return (f"caps = {uso}" if str(uso).strip() else "caps is empty") + (f" ({parte} proposed)" if parte else "")


def huecos_cerrados(inventario):
    """Las filas del inventario de los huecos de lo que se monta si caps = gaps los cierra todos por los dos lados,
    sobre los residuos del PDB, y los demás huecos del PDB son de cadenas que no se montan (lo que decían siempre el
    punto de CHECK IN y el comentario de caps, que entonces es cierto). Si no, None"""
    filas = [x for x in inventario if x["tipo"] == INV_HUECO]
    montados = [x for x in filas if x["lados"]]
    if montados and all(x["que"] == INV_MONTADO and x["relacion"] == HUECO_IGUAL and x["estado"] == CERRADO
                        for x in montados) and all(x["relacion"] == HUECO_SIN_CADENA for x in filas if not x["lados"]):
        return montados
    return None


def punto_huecos(inventario, prefijo, cerca=frozenset()):
    """El punto de CHECK IN de los huecos (caps:gaps), del inventario. Todos los de lo que se monta cerrados por los
    dos lados sobre los residuos del PDB (huecos_cerrados): el de siempre, byte a byte ('caps = gaps: 2 gaps (...)
    closed with neutral ACE/NME'). Si no, lo que cierra en lo que se monta, cada hueco con su estado (los que no se
    cierran primero), o sin gaps en caps lo que haría caps = gaps, como posibilidad. cerca: las claves de cerca del
    foco (sus huecos, primero)"""
    cab = next(x for x in inventario if x["tipo"] == INV_HUECOS)
    filas = [x for x in inventario if x["tipo"] == INV_HUECO]
    cola = ". Better model them first if they are close to what you study"
    cerrados = huecos_cerrados(inventario)
    if cerrados:
        primeros = sorted(cerrados, key=lambda x: not (x["residuos"][0] in cerca or x["residuos"][1] in cerca))
        return (f"{prefijo}: {fuente.plural(len(cerrados), 'gap')} ("
                + ", ".join(f"{a}-{b}" for a, b in (x["residuos"] for x in primeros[:3]))
                + (" ..." if len(cerrados) > 3 else "") + ") closed with neutral ACE/NME" + cola)
    montados = [x for x in filas if x["lados"]]
    if not montados:  # (los del PDB: no los que abre remove, HUECO_NUEVO)
        return (f"{prefijo}: none of the {fuente.plural(len(huecos_del_pdb(inventario)), 'gap')} of the PDB is a gap "
                "in what is built (nothing to close)")
    if cab["que"] != INV_MONTADO:
        return (f"{prefijo}: no gap is closed in what is built. caps = gaps would close {cab['cerrados']} of the "
                f"{fuente.plural(len(montados), 'gap')} in what is built on both sides" + cola)
    orden = sorted(montados, key=lambda x: x["estado"] == CERRADO)
    return (f"{prefijo}: {cab['cerrados']} of the {fuente.plural(len(montados), 'gap')} in what is built closed with "
            "neutral ACE/NME (" + ", ".join(frase_hueco_punto(x) for x in orden[:3])
            + (" ..." if len(orden) > 3 else "") + ")" + cola)


def punto_caps_pdb(del_pdb, dichos, prefijo):
    """El punto de CHECK IN de los ACE/NME del PDB (caps:pdb). dichos: los de la propuesta ('ACE A:0'), la evidencia;
    de cada uno, lo que hace la vista (del_pdb: rv.monta.caps). Todos usados: el de siempre ('They stay as they are');
    si no, los que se quedan y por qué no los demás (motivo_cap_pdb, el de CHAINS)"""
    texto = f"{prefijo}: the PDB already has {', '.join(dichos)}"
    regs = [x for x in del_pdb if f"{x['nombre']} {x['clave']}" in dichos]
    if all(x["usado"] for x in regs):
        return texto + " there. They stay as they are"
    usados = [f"{x['nombre']} {x['clave']}" for x in regs if x["usado"]]
    partes = [", ".join(usados) + (" stays as it is" if len(usados) == 1 else " stay as they are")] if usados else []
    partes += [f"{x['nombre']} {x['clave']} is not used: {motivo_cap_pdb(x)}" for x in regs if not x["usado"]]
    return texto + ". " + ". ".join(partes)


def huecos_del_pdb(inventario):
    """Las filas del inventario de los huecos del PDB (no las de los que abre remove, HUECO_NUEVO: no son del PDB)"""
    return [x for x in inventario if x["tipo"] == INV_HUECO and x["relacion"] != HUECO_NUEVO]


def motivo_huecos(inventario):
    """Lo que dice de los huecos el comentario de caps (motivo_caps), del inventario: todos los de lo que se monta
    cerrados sobre los del PDB (huecos_cerrados), el de siempre ('2 gaps'). Si no, los del PDB (sin los que abre
    remove) y cuántos de los de lo que se monta se cierran"""
    cab = next(x for x in inventario if x["tipo"] == INV_HUECOS)
    cerrados = huecos_cerrados(inventario)
    if cerrados:
        return fuente.plural(len(cerrados), "gap")
    pdb = fuente.plural(len(huecos_del_pdb(inventario)), "gap")
    if cab["montados"]:
        return f"{pdb} in the PDB, {cab['cerrados']} of the {cab['montados']} in what is built closed on both sides"
    return f"{pdb} in the PDB, none in what is built"


def motivo_caps(inventario, extremos, pide_huecos, hay_pdb):
    """El comentario automático de makep de caps en system.conf, de lo que se monta con la propuesta (rv.monta): los
    huecos (motivo_huecos), los extremos de las cadenas que se montan que no son los de la proteína (y los que no se
    escriben, por qué) y los ACE/NME del PDB. extremos: extremos_del_punto, los de la propuesta en lo que se monta.
    pide_huecos: la propuesta pide gaps. hay_pdb: la propuesta pide los ACE/NME del PDB"""
    motivos = [motivo_huecos(inventario)] if pide_huecos else []
    if extremos:
        faltan = [reg for _, reg in extremos if reg["estado"] == LADO_FALTA]
        motivos.append(f"{len(extremos)} chain end{'s' if len(extremos) > 1 else ''} that "
                       f"{'are' if len(extremos) > 1 else 'is'} not the protein's (review.txt, SOURCE"
                       + "".join(f", no {nombre_cap(x['lado'])}: {x['motivo']}" for x in faltan) + ")")
    if hay_pdb:
        motivos.append("the ACE/NME already in the PDB (review.txt, CHAINS)")
    return "neutral ACE/NME ends where the chain is cut: " + (" and ".join(motivos) or "none in what is built")


def extremos_de_caps(monta):
    """[(extremo, registro)] de los extremos que pide el caps de monta ('A:N', en el orden de su valor) en las cadenas
    que se montan, cada uno con su registro (registros_extremos), sin los que cierra un ACE/NME del PDB (esos son 'the
    ACE/NME already in the PDB'). termini pide los de todas (V5B3-R4: no 'none in what is built' de 1F88 con caps =
    termini, que escribe el ACE delante de A:1 y el NME tras A:348). Los que explica el comentario de caps
    (motivo_caps_vista)"""
    regs = registros_extremos(monta.caps)
    pedidos = dict.fromkeys(x.strip() for x in str(monta.general.get("caps") or "").split(","))
    if "termini" in pedidos:
        pedidos.update(dict.fromkeys(regs))
    return [(x, regs[x]) for x in pedidos if x in regs and regs[x]["estado"] != LADO_DEL_PDB]


def motivo_caps_vista(monta):
    """El comentario automático de caps (motivo_caps) de lo que se monta con el caps de monta (lo_que_monta): sus
    huecos si pide gaps, sus extremos (extremos_de_caps) y los ACE/NME del PDB si alguno se usa. Con --again y otro caps
    en system.conf, el de la propuesta sale de su vista (vista_con_caps: las chains y el remove en uso, V5B3-R2)"""
    pedidos = su.leer_caps_seguro(monta.general.get("caps"))
    return motivo_caps(monta.inventario, extremos_de_caps(monta), "gaps" in pedidos,
                       any(x["usado"] for x in monta.caps["del_pdb"]))


def vista_con_caps(monta, lista, caps):
    """La vista (lo_que_monta) de la configuración de monta con otro valor de caps (la propuesta, con --again y otro
    caps en system.conf): las mismas chains, remove y [ligands]. monta si es su mismo valor"""
    if mismos_caps(monta.general.get("caps", ""), caps):
        return monta
    return lo_que_monta(dict(monta.conf, general=dict(monta.general, caps=caps)), lista)


def caps_de_textos(monta, numero_de, extremos):
    """Lo que PROTEIN IN THE MODEL (fuente.lineas_composicion) y SOURCE (fuente.lineas_review) dicen de los caps, como
    datos de la vista (fuente.py no la lee). Cada extremo posible de la estructura (el primer y el último residuo de
    cada cadena, y los dos lados de cada hueco del PDB: monta.orden y monta.inventario) con el registro de su lado en lo
    que se monta (registro_extremo: el suyo si es un corte, o el del residuo que remove deja), y el de cada cadena que
    se monta (registros_extremos, para otro residuo). extremos: los de la propuesta (rv.extremos): los del punto
    caps:ends llevan su referencia ('cap proposed').
    -> (portada, fuente_): portada {(clave, "N"): 'A:4 gets a cap (item 3)', "A:N": el de su cadena, (a, b): ': caps =
    gaps (item 2)'} (lo que sigue a 'A gap between a and b' de cada hueco del PDB); fuente_ {(clave, "N") o "A:N": lo
    que sigue a la clave del extremo en SOURCE}"""
    n = numero_de.get("caps:ends")
    # (los del punto caps:ends, si su lado es el extremo de su cadena en lo que se monta: lo que el punto explica)
    en_punto = {x: reg["lado"] for x, reg in extremos_del_punto(extremos, monta)} if n else {}
    de_cadena = registros_extremos(monta.caps)
    cadena_de = dict(monta.orden)
    candidatos = {}
    for k, cad in monta.orden:
        candidatos.setdefault(cad, []).append(k)
    candidatos = [(c, (ks[0], "N")) for c, ks in candidatos.items()] + [(c, (ks[-1], "C"))
                                                                        for c, ks in candidatos.items()]
    candidatos += [(cadena_de.get(x[0]), x) for h in huecos_del_pdb(monta.inventario)
                   for x in ((h["residuos"][0], "C"), (h["residuos"][1], "N"))]
    portada, fuente_ = {}, {}

    def poner(clave, cad, k, lado, reg):
        ref = fuente.ref_item(n) if reg is not None and en_punto.get(f"{cad}:{lado}") == reg["lado"] else ""
        if reg is not None:
            portada[clave] = frase_extremo(reg, ref)
        fuente_[clave] = frase_extremo_fuente(reg, k, ref, bool(ref))

    for cad, (k, lado) in candidatos:
        poner((k, lado), cad, k, lado, registro_extremo(monta, cad, k, lado))
    for x, reg in de_cadena.items():
        cad, lado = x.split(":")
        poner(tuple(reg["lado"]), cad, reg["lado"][0], lado, reg)  # el extremo de la cadena en lo que se monta
        poner(x, cad, None, lado, reg)  # (el de otro residuo: el de su cadena, que dice dónde va su cap)
    portada.update({tuple(x["residuos"]): frase_cierre(x, fuente.ref_item(numero_de.get("caps:gaps")))
                    for x in huecos_del_pdb(monta.inventario)})
    return portada, fuente_


def lineas_cadenas(prot, cadenas, f465, faltan, alternas, bolsillo, numero_de, inventario=None, partidas=None,
                   cerca=frozenset(), fuera=None):
    """El cuerpo de la sección CHAINS de review.txt: cada cadena (las iguales, en una fila), los átomos pesados que
    faltan (los de los bolsillos y los de cerca del foco primero) y las posiciones alternativas. Una cadena del fichero
    con varias dentro (partidas), su aviso arriba. cerca: las claves de los residuos a menos de FOCO_CERCA Å del foco.
    Los caps y los huecos (los de cerca del foco primero), solo de inventario (rv.monta.inventario, inventario_caps):
    una frase por registro (frase_caps), y nada más de ellos.
    fuera: {clave: motivo FUERA_*} de lo que no se monta (rv.monta.fuera). Los residuos del PDB son la evidencia
    y se listan todos; que se montan (un modificado, que tleap rehace sus átomos) solo se dice de los que se montan, y
    de los demás, que no (y por qué). None: todo se monta"""
    fuera = fuera or {}
    inventario = inventario or []
    filas_huecos = [x for x in inventario if x["tipo"] == INV_HUECO]
    vistas = {}
    for c in cadenas:
        rs = [r for r in prot if r["cadena"] == c]
        # con su código de inserción (1DWC: GLU1H ... ASP14L, no GLU1 ... ASP14)
        fila = (f"{len(rs)} residues", f"{rs[0]['resn']}{rs[0]['resi']}{rs[0].get('icode') or ''} ... "
                f"{rs[-1]['resn']}{rs[-1]['resi']}{rs[-1].get('icode') or ''}",
                f"the file says {len(f465[c])} {'is' if len(f465[c]) == 1 else 'are'} missing (unobserved residues)"
                if f465.get(c) else "")
        vistas.setdefault(fila, []).append(c)
    lin = fuente.tabla([[fuente.tramo_cadenas(cs, cadenas)] + list(f) for f, cs in vistas.items()], 2)
    for orig, partes in (partidas or {}).items():
        lin += fuente.linea_aviso(texto_partida(orig, partes), numero_de.get(f"partida:{orig}"))
    # ningún hueco: la frase de la cabecera sin filas del inventario, la primera de lo que no hay
    cabeceras = [x for x in inventario if x["tipo"] == INV_HUECOS]
    no_hay = [frase_caps(x, numero_de, cerca) for x in cabeceras if not x["filas"]]
    no_hay += [t for t, v in (("no missing heavy atoms", faltan), ("no alternate locations", alternas)) if not v]
    if no_hay:
        texto = ", ".join(no_hay)
        lin += fuente.parrafo(texto[0].upper() + texto[1:])
    amber, padre = modificados(prot)
    # los que no se montan (chains, remove): lo que tiene el PDB, sin decir cómo se montan
    no_montados = [r for r in amber + padre if r["clave"] in fuera]
    amber = [r for r in amber if r["clave"] not in fuera]
    padre = [r for r in padre if r["clave"] not in fuera]
    if amber:
        lin += fuente.parrafo(f"Modified amino acids that Amber builds{fuente.ref_item(numero_de.get('mod:amber'))}: "
                              + claves_modificados(amber) + " (" + texto_modificados(amber)
                              + ")" + texto_alias(amber))
    if no_montados:
        lin += fuente.parrafo("Modified amino acids that are not built: " + claves_modificados(no_montados)
                              + " (" + texto_motivos_fuera([r["clave"] for r in no_montados], fuera) + ")")
    if padre:
        lin += fuente.parrafo(f"Modified amino acids without Amber parameters{fuente.ref_item(numero_de.get('mod:padre'))}"
                              ": " + claves_modificados(padre) + ". [mutations] builds "
                              "them as their parent amino acid (" + ", ".join(sorted({f"{r['resn']} as "
                                                                                     f"{su.MODIFICADOS[r['resn']]}"
                                                                                     for r in padre}))
                              + "): what the parent does not have is lost. Their parameters in [parameters] keep them")
    # los caps y los huecos: una frase por registro del inventario, y nada más
    for tipo in (INV_DEL_PDB, INV_EXTREMOS, INV_SIN_ESCRIBIR):
        for reg in (x for x in inventario if x["tipo"] == tipo):
            lin += fuente.parrafo(frase_caps(reg, numero_de, cerca))
    for reg in (x for x in cabeceras if x["filas"]):
        lin += [""] + fuente.parrafo(frase_caps(reg, numero_de, cerca))
        for x in sorted(filas_huecos, key=lambda x: not (x["residuos"][0] in cerca or x["residuos"][1] in cerca)):
            lin += fuente.parrafo(frase_caps(x, numero_de, cerca), 4)
    if faltan:
        tipos, resn = {}, {}
        for r in prot:
            if r["clave"] in faltan:
                tipos[r["resn"]] = tipos.get(r["resn"], 0) + 1
                resn[r["clave"]] = r["resn"]
        en_bolsillo = [k for k in faltan if k in bolsillo]
        en_foco = [k for k in faltan if k in cerca and k not in bolsillo]
        lin += [""] + fuente.parrafo(
            f"Missing heavy atoms ({fuente.plural(len(faltan), 'residue')}: "
            + ", ".join(f"{n} {k}" for k, n in sorted(tipos.items(), key=lambda x: -x[1])) + ")"
            + (f". {len(en_bolsillo)} in a ligand pocket{fuente.ref_item(numero_de.get('faltan_bolsillo'))}"
               if en_bolsillo else ". None is in a ligand pocket")
            + (f", {len(en_foco)} more near the focus" if en_foco else ""))
        # los de los bolsillos y los de cerca del foco, uno por fila; los demás, juntos por residuo y átomos
        filas = [[resn[k], " ".join(faltan[k]), f"{k} (pocket of {', '.join(sorted(set(bolsillo[k])))})"]
                 for k in en_bolsillo]
        filas += [[resn[k], " ".join(faltan[k]), f"{k} (near the focus)"] for k in en_foco]
        juntos = {}
        for k in faltan:
            if k not in bolsillo and k not in en_foco:
                juntos.setdefault((resn[k], " ".join(faltan[k])), []).append(k)
        filas += [[r, a, fuente.tramos_claves(ks)] for (r, a), ks in juntos.items()]
        lin += fuente.tabla(filas[:30], 4)
        if len(filas) > 30:
            lin += fuente.parrafo(f"... and {len(filas) - 30} more rows", 4)
        # tleap rehace solo los que se montan: los que chains o remove dejan fuera, dichos aparte
        sin_montar = [k for k in faltan if k in fuera]
        lin += fuente.parrafo(("tleap builds them" if not sin_montar else "tleap builds the ones that are built")
                              + " with the geometry of its template and the minimization relaxes them. "
                              "In a ligand pocket, better model them first (Modeller, PDBFixer...)"
                              + (". Not built: " + texto_no_montados(
                                  sin_montar, fuera, list(dict.fromkeys(k.split(":")[0] for k in faltan)))
                                 if sin_montar else ""), 4)
    if alternas:
        lin += [""] + fuente.parrafo(f"Alternate locations in {fuente.plural(len(alternas), 'residue')} "
                                     f"({fuente.tramos_claves(alternas, 15)}): the one with the highest occupancy is "
                                     "used")
    return lin


OCUPACION_LLENA = 0.99  # un ligando con la ocupación media de sus átomos pesados por debajo: no está siempre ahí


def ocupacion_ligando(r, montada):
    """Lo que dice el cristal de un ligando o un ion: 'partial occupancy (0.50)', 'two or more positions, the one
    with the highest occupancy (0.60) is built' o None. Una ocupación 0 en todos (un PDB escrito por cpptraj o por un
    programa de modelado) no cuenta. En una posición especial (r["especial"], fuente.marcar_especiales), 'occupancy
    0.33 on a special position (REMARK 375): ...' aunque sea 1: es de una copia y de sus copias por simetría.
    montada: la copia está en la vista del montaje efectivo (su clave en rv.monta.lista). Lo que dice el cristal se
    dice siempre; lo que se afirma del montaje ('is built', 'the build makes it whole'), solo de una copia que se
    monta. De una que no, sin más: por qué no se monta lo dice donde se describe (CHAINS, METALS, CHECK IN)"""
    pesados = [a for a in r["atomos"] if a["elemento"] != "H"] or r["atomos"]
    if not pesados:
        return None
    occ = sum(a["occ"] for a in pesados) / len(pesados)
    posiciones = None
    if any(a.get("altloc") for a in pesados):
        # la de los átomos con letra (la posición elegida, su._altlocs): con la media de todos, los que no tienen
        # alternativa (a 1,0) la subían (4 de 20 a 0,60 daban 0,92)
        con_letra = [a["occ"] for a in pesados if a.get("alt")] or [occ]
        occ = sum(con_letra) / len(con_letra)
        posiciones = (f"two or more positions, the one with the highest occupancy ({occ:.2f}) is built" if montada
                      else f"two or more positions (the highest occupancy is {occ:.2f})")
    if r.get("especial"):
        return ((f"{posiciones}, " if posiciones else "") + (f"occupancy {occ:.2f} " if occ > 0 else "")
                + "on a special position (REMARK 375): the crystal shares it with its symmetry copies"
                + (", and the build makes it whole" if montada else ""))
    if posiciones:
        return posiciones
    if 0 < occ < OCUPACION_LLENA:
        return f"partial occupancy ({occ:.2f})"
    return None


def por_ocupacion(rs, montados):
    """[(ocupacion_ligando, 'A:1, B:1')] de las copias de un ligando o un ion que tienen algo que decir, juntas las que
    dicen lo mismo. montados: las claves de la vista del montaje efectivo (rv.monta.lista): una copia que se monta y
    otra que no dicen cosas distintas"""
    claves = {}
    for r in rs:
        texto = ocupacion_ligando(r, r["clave"] in montados)
        if texto:
            claves.setdefault(texto, []).append(r["clave"])
    return [(t, fuente.tramos_claves(ks)) for t, ks in claves.items()]


def ocupacion_copias(rs, montados):
    """Lo de por_ocupacion en un texto ('' si no hay nada): con varias copias, 'partial occupancy (0.50) in A:1, B:1'.
    Lo de una posición especial, que es una frase, al final y en la suya: 'In A:301, occupancy 0.50 on a special
    position (REMARK 375): ...'. montados: como en por_ocupacion"""
    if len(rs) == 1:
        return ocupacion_ligando(rs[0], rs[0]["clave"] in montados) or ""
    normales = ", ".join(f"{t} in {ks}" for t, ks in por_ocupacion([r for r in rs if not r.get("especial")],
                                                                    montados))
    especiales = [f"In {ks}, {t}" for t, ks in por_ocupacion([r for r in rs if r.get("especial")], montados)]
    return ". ".join(([normales] if normales else []) + especiales)


def nombre_escrito(nombre):
    """El nombre de una molécula para review.txt: con alguna minúscula, como está escrito (en la química cuentan: N,
    2S, L). Todo en mayúsculas (casi todos los HETNAM y muchos del CCD: 'HEME C'), en minúsculas"""
    return nombre if any(c.islower() for c in nombre) else nombre.lower()


def nombre_ligando(resn, fte):
    """El nombre de un ligando para review.txt, o None: el del CCD (00_source/ccd/<resn>.cif) si está y es esta
    molécula (no "otra"). Si no, el de la cabecera, que en un PDB va en mayúsculas y partido en líneas (la PPACK de
    1PPB salía como 'd-phenylalanyl-n-[(2s,3s)-6-{[amino(iminio) methyl]amino}...')"""
    ccd = fte["ligandos"].get(resn) or {}
    nombre = ccd["nombre"] if ccd.get("nombre") and not ccd.get("otra") else fte["nombres"].get(resn)
    return nombre_escrito(nombre) if nombre else None


def lineas_hetatm(lista, ligandos, aditivos, iones, aguas, fte, parametros, marcas_plan, con_metal, carpeta,
                  numero_de, por_tipo, *, montados):
    """El cuerpo de la sección HETATM de review.txt: cada ligando (las copias iguales en un bloque) con sus
    parámetros y lo que dice su CCD, los aditivos, los iones y las aguas. montados: las claves de la vista del montaje
    efectivo (rv.monta.lista), con las que la ocupación de cada copia dice si se monta (ocupacion_ligando)"""
    lin = []
    incompletos = {x.get("clave"): x for x in por_tipo.get("ligand_incomplete", [])}
    covalentes = {}  # y los de los nombres de otro programa y los centros quirales invertidos, por copia
    for x in (por_tipo.get("ligand_covalent", []) + por_tipo.get("ligand_names", []) + por_tipo.get("ligand_stereo", [])
              + por_tipo.get("ligand_other", [])):
        covalentes.setdefault(x.get("clave"), []).append(x)
    por_resn = {}
    for r in ligandos:
        por_resn.setdefault(r["resn"], []).append(r)
    for resn, copias in por_resn.items():
        # bloques: las copias completas con los mismos átomos, juntas, y cada copia incompleta en el suyo
        bloques = {}
        for r in copias:
            con_h = any(a["elemento"] == "H" for a in r["atomos"])
            bloques.setdefault((len(r["atomos"]), con_h, r["clave"] if r["clave"] in incompletos else None),
                               []).append(r)
        param = (", ".join(parametros[resn]) if parametros[resn] else
                 f"made by makep ({su.metodo_hecho(resn, carpeta)}, parameters/{resn}/)"
                 if su.metodo_hecho(resn, carpeta) else
                 "bonded model of MCPB.py (METALS)" if resn in con_metal and resn in su.CLUSTERS
                 else "NOT FOUND (here, in parameters/, in the project folder)")
        for i, ((n_at, con_h, _), rs) in enumerate(bloques.items()):
            cerca = [len(su.cercanos(lista, r, 4.0)) for r in rs]
            atomos = f"{n_at} atoms ({'with' if con_h else 'no'} H)"
            if len(rs) == 1:
                cab = f"{resn} {rs[0]['clave']}"
                valor = f"{atomos}, {cerca[0]} residues within 4 Å"
            else:
                cab = f"{resn} x{len(rs)} {rs[0]['clave']} ... {rs[-1]['clave']}"
                cadenas_rs = [r["cadena"] for r in rs]
                nombres = cadenas_rs if len(set(cadenas_rs)) == len(rs) else [r["clave"] for r in rs]
                valor = f"{atomos} each, residues within 4 Å: " + ", ".join(f"{c} {k}" for c, k in zip(nombres, cerca))
            lin += fuente.campo("ligand", fuente.celda(cab, 15) + valor, 2, 9)
            campos = []
            nombre = nombre_ligando(resn, fte)
            if i == 0 and nombre:
                campos.append(("name", ("", nombre, "")))
            campos.append(("parameters", param))
            ccd = fte["ligandos"].get(resn)
            if i == 0 and ccd and ccd.get("otra") and not parametros[resn] and resn not in con_metal:
                otra = f"{resn} in the CCD is another molecule ({ccd['formula'] or '?'}"
                campos.append(("CCD", (f"{otra}, ", nombre_escrito(ccd["nombre"]), "): not used") if ccd.get("nombre")
                               else f"{otra}): not used"))
                campos += marcas_plan.get(resn, [])
            elif i == 0 and ccd and not parametros[resn] and resn not in con_metal:
                campos.append(("CCD", f"{ccd['formula'] or '?'}, formal charge in the CCD "
                               + (f"{ccd['carga']:+d}" if ccd["carga"] else "0" if ccd["carga"] == 0 else "?")))
                if ccd["smiles"]:
                    campos.append(("SMILES", ccd["smiles"]))
                campos += marcas_plan.get(resn, [])
            elif i == 0 and not parametros[resn] and resn not in con_metal:
                campos += marcas_plan.get(resn, [])
            # la pose del cristal: un ligando que no está siempre ahí o con varias posiciones es menos seguro
            texto_ocupacion = ocupacion_copias(rs, montados)
            if texto_ocupacion:
                # la de una posición especial es una frase con sus dos puntos: lo de la pose, en otra
                campos.append(("crystal", texto_ocupacion
                               + (". The" if any(r.get("especial") for r in rs) else ": the")
                               + " pose is less certain, look at its electron density before trusting it"))
            if i == 0:  # lo medido en la proteína del proyecto (ChEMBL, lo bajó el portal)
                medida, datos_chembl = chembl.principal(chembl.carpeta_fuente(carpeta), resn, carpeta)
                if medida:
                    otras = len(chembl.medidas(datos_chembl)) - 1
                    campos.append(("measured", f"{chembl.texto_medida(medida)} on {medida['diana']} (ChEMBL "
                                   f"{datos_chembl['molecula']}" + (f", {otras} more" if otras else "") + ")"))
            for etiqueta, texto in campos:  # (antes, nombre, después): los que llevan el nombre de una molécula
                lin += (fuente.campo_nombre(etiqueta, *texto, sangria=11, ancho=15) if isinstance(texto, tuple)
                        else fuente.campo(etiqueta, texto, 11, 15))
            for r in rs:
                for x in ([incompletos[r["clave"]]] if r["clave"] in incompletos else []) + covalentes.get(r["clave"],
                                                                                                         []):
                    lin += fuente.linea_aviso(x["texto"], numero_de.get(x["texto"]), nota=x["nota"], sangria=11)
    por_aditivo = {}
    for r in aditivos:
        por_aditivo.setdefault(r["resn"], []).append(r)
    for resn, rs in por_aditivo.items():  # una fila por aditivo (5TWA tiene 18 EDO)
        # en una posición especial: lo del montaje, con su condición, de las copias que se montan. De las otras, lo
        # del cristal
        especiales = [r for r in rs if r.get("especial")]
        lin += fuente.campo("additive", fuente.celda(f"{resn}" + (f" x{len(rs)}" if len(rs) > 1 else "")
                                                      + f" {tramos_residuos(rs)}", 15)
                            + su.motivo_aditivo(resn, fte.get("cristalizacion")) + ": proposed to be removed"
                            + (f" ({su.ADITIVO_OPCIONAL[resn]})" if resn in su.ADITIVO_OPCIONAL else "")
                            + "".join(f". In {ks}, {t} if you keep it" for t, ks in
                                      por_ocupacion([r for r in especiales if r["clave"] in montados], montados))
                            + "".join(f". In {ks}, {t}" for t, ks in
                                      por_ocupacion([r for r in especiales if r["clave"] not in montados], montados)),
                            2, 9)
        for r in rs:  # un nucleótido tomado como aditivo: la nota de lo que le falta (notas_nucleotidos), en su fila
            x = incompletos.get(r["clave"])
            if x and nota_nucleotido(x):
                lin += fuente.linea_aviso(x["texto"], numero_de.get(x["texto"]), nota=True, sangria=11)
    por_ion = {}
    for r in iones:  # los metales, cada uno (con su sitio en METALS), y los demás iones juntos por nombre
        por_ion.setdefault(r["clave"] if r["resn"] in su.METALES else r["resn"], []).append(r)
    for rs in por_ion.values():
        r = rs[0]
        if len(rs) == 1:
            cab = f"{r['resn']} {r['clave']}"
        else:
            cab = f"{r['resn']} x{len(rs)} {tramos_residuos(rs)}"
        lin += fuente.campo("ion", fuente.celda(cab, 15) + ", ".join(
            x for x in ("metal (METALS)" if r["resn"] in su.METALES else "", ocupacion_copias(rs, montados)) if x),
                            2, 9)
    lin += fuente.campo("waters", str(len(aguas)), 2, 9)
    return lin


def plegar_filas(filas, grupos, cadenas):
    """Las filas de protonación iguales de las copias de la misma proteína (mismo número, estado y textos, con las
    claves de su cadena como plantilla), en una con la clave 'A-H:350'. Devuelve (filas, una plegada o None)"""
    juntas = {}
    for f in filas:
        cadena, numero = f["clave"].split(":", 1)
        # en la tabla de los dudosos no sale el comentario entero (con el tautómero y las aguas de cada copia)
        norma = tuple((k, fuente.con_plantilla(v, cadena) if isinstance(v, str) else v) for k, v in sorted(f.items())
                      if k != "clave" and not (k == "texto" and f.get("tipo") == "dudoso"))
        juntas.setdefault((grupos.get(cadena, cadena), numero, norma), []).append(f)
    res, ejemplo = [], None
    for (_, numero, _), fs in juntas.items():
        if len(fs) == 1:
            res.append(fs[0])
            continue
        cs = [f["clave"].split(":", 1)[0] for f in fs]
        nombre = fuente.tramo_cadenas(cs, cadenas)
        g = {k: fuente.con_plantilla(v, cs[0]).replace(fuente.PLANTILLA, nombre) if isinstance(v, str) else v
             for k, v in fs[0].items()}
        g["clave"], g["n"] = f"{nombre}:{numero}", len(fs)
        ejemplo = ejemplo or (g["clave"], numero, nombre)
        res.append(g)
    # por proteína y número de residuo: las filas de las copias (A-C,F-H:612 y D,E:612) quedan juntas
    orden_grupo = list(dict.fromkeys(grupos.get(c, c) for c in cadenas))

    def orden(f):
        c, numero = f["clave"].split(":", 1)
        c = re.split(r"[-,]", c)[0]
        n = re.match(r"-?\d+", numero)
        return (orden_grupo.index(grupos.get(c, c)) if grupos.get(c, c) in orden_grupo else 0,
                int(n.group()) if n else 0, cadenas.index(c) if c in cadenas else 0)
    return sorted(res, key=orden), ejemplo


# El foco del review (makep system review --focus): lo que se estudia. Lo que avisa el review de un residuo a menos de
# FOCO_CERCA Å de él va primero (en CHECK IN y en CHAINS) y la portada dice cuánto es. En los 39 casos congelados, de
# 506 avisos por residuo, el 10 % estaba a <= 5 Å de un ligando o un metal y la mitad a más de 10 Å
FOCO_CERCA = 10.0


def leer_foco(texto, lista):
    """--focus 'DHT, A:25, A:20-30' -> (claves de sus residuos, lo que no está en la estructura). Un código (DHT, ZN)
    son todos los residuos con ese nombre; A:25, un residuo; A:20-30, ese tramo de la cadena A"""
    por_clave = {r["clave"] for r in lista}
    claves, faltan = [], []
    for tok in re.split(r"[,\s]+", texto or ""):
        if not tok:
            continue
        tramo = re.fullmatch(r"([^:]+):(-?\d+)-(-?\d+)", tok)
        if tramo:
            c, a, b = tramo.group(1), int(tramo.group(2)), int(tramo.group(3))
            suyos = [r["clave"] for r in lista if r["cadena"] == c and a <= int(r["resi"]) <= b]
        elif ":" in tok:
            suyos = [tok] if tok in por_clave else []
        else:
            suyos = [r["clave"] for r in lista if r["resn"] == tok.upper()]
        if suyos:
            claves += [k for k in suyos if k not in claves]
        else:
            faltan.append(tok)
    return claves, faltan


# Donde se une un azúcar de una glicosilación: el ND2 de una Asn (N-) y el OG de una Ser o una Thr (O-)
GLICOSILADOS = (("ASN", "ND2"), ("SER", "OG"), ("THR", "OG1"))
# Los azúcares del CCD que se ven en las glicosilaciones (y los libres más comunes): lo unido a esos átomos es un
# glicano solo si es uno de ellos. El OG de una Ser y el OG1 de una Thr son también el nucleófilo de las serina
# hidrolasas y del proteasoma: la penicilina G en la Ser70 de TEM-1 (1FQG, PNM) o el bortezomib en la Thr1 (BO2) se
# tomaban por glicanos, quedaban fuera del foco y el build no paraba. Una lista y no el tipo del CCD
# (_chem_comp.type): el CCD no siempre está en 00_source/ (sin red) y el review daría otra cosa. Un azúcar que no
# esté aquí cuenta como un ligando (del foco: se pide decidir, el lado seguro)
SACARIDOS = frozenset((
    "NAG", "NDG", "NGA", "A2G", "BMA", "MAN", "BM3", "M6P", "FUC", "FUL", "FCA", "FCB", "GAL", "GLA", "GLC", "BGC",
    "SIA", "SLB", "NGC", "XYS", "XYP", "GCU", "BDP", "IDS", "SGN", "GCS", "PA1", "RAM", "ARA", "AHR", "RIB", "FRU",
    "LAT", "MAL", "SUC", "TRE", "NGS", "MAG", "G6P", "GC4", "ADA", "GTR", "KDO", "LGU", "MAV", "BEM", "GUP", "RIP",
    "32O", "FUB", "GLF", "GZL", "NG6", "ASG", "SGC", "GNS", "IDR", "GCD", "UAP"))


def glicanos(covalentes):
    """Las claves de los ligandos de una glicosilación: los azúcares (SACARIDOS) unidos a una Asn, una Ser o una Thr
    (GLICOSILADOS) y los unidos a ellos, la cadena de azúcares (los NAG y MAN de la rodopsina, 1F88). Otro ligando
    unido a esos átomos (un acil-enzima en la Ser catalítica) no lo es"""
    raices, unidos = set(), {}
    for e in covalentes:
        lig, otro = e["ligando"], e["otro"]
        if otro["tipo"] == "proteina":
            if (su.BASE.get(otro["resn"], otro["resn"]), e["atomo_otro"]) in GLICOSILADOS and lig["resn"] in SACARIDOS:
                raices.add(lig["clave"])
        else:
            unidos.setdefault(lig["clave"], set()).add(otro["clave"])
            unidos.setdefault(otro["clave"], set()).add(lig["clave"])
    vistos, pila = set(raices), list(raices)
    while pila:
        for k in unidos.get(pila.pop(), ()):
            if k not in vistos:
                vistos.add(k)
                pila.append(k)
    return vistos


def lipidos_sueltos(ligandos, covalentes, fte):
    """En una proteína de membrana (el aviso de fuente.membrana), las claves de los lípidos y detergentes del cristal
    (fuente.es_lipido_cristal) que no están unidos a la proteína (el palmitato de una Cys es de ella): con ellos,
    "cerca del foco" era casi toda la proteína (21 ligandos en 4EIY, 20 de ellos lípidos). En una soluble, ninguno: un
    lípido puede ser el ligando (el palmitato de una proteína que une ácidos grasos)"""
    if not (fte.get("membrana") or {}).get("aviso"):
        return []
    unidos = {e["ligando"]["clave"] for e in covalentes if e["otro"]["tipo"] == "proteina"}
    return [r["clave"] for r in ligandos if fuente.es_lipido_cristal(r) and r["clave"] not in unidos]


def ligandos_del_foco(ligandos, covalentes, fte):
    """Sin --focus, las claves de los ligandos que son del foco, en su orden: los que no son de una glicosilación
    (glicanos) ni los lípidos del cristal de una proteína de membrana (lipidos_sueltos). La única regla de qué ligando
    se estudia: la leen covalentes_esenciales (antes de saber los metales) y foco_por_defecto"""
    sin = glicanos(covalentes) | set(lipidos_sueltos(ligandos, covalentes, fte))
    return [r["clave"] for r in ligandos if r["clave"] not in sin]


def foco_por_defecto(ligandos, covalentes, sitios, fte):
    """Sin --focus: los ligandos del foco (ligandos_del_foco) y los metales que entran (no Na+ ni K+); sin ninguno,
    los sitios de unión y los residuos catalíticos de UniProt que están en el modelo, y sin ellos los lípidos del
    cristal. -> (claves, de dónde, los lípidos que quedan fuera)"""
    lipidos = lipidos_sueltos(ligandos, covalentes, fte)
    claves = ligandos_del_foco(ligandos, covalentes, fte) + [st["clave"] for st in sitios if not st["alcalino"]]
    if claves:
        return list(dict.fromkeys(claves)), "the ligands and metals", lipidos
    claves = [k for st in fte.get("sitios") or [] for k in st["residuos"]]
    claves += [x["clave"] for a in fte.get("activos") or [] for x in a["residuos"]]
    if claves or not lipidos:
        return list(dict.fromkeys(claves)), "the UniProt sites of the model" if claves else None, lipidos
    return lipidos, "the ligands and metals", []


def cerca_del_foco(lista, claves, corte=FOCO_CERCA):
    """Las claves de los residuos de proteína con algún átomo pesado a menos de corte Å del foco (y las del foco)"""
    por_clave = {r["clave"]: r for r in lista}
    cerca = {k for k in claves if k in por_clave and por_clave[k]["tipo"] == "proteina"}
    for k in claves:
        if k in por_clave:
            cerca.update(r["clave"] for r in su.cercanos(lista, por_clave[k], corte))
    return cerca


def claves_montadas(lista, general, ligandos):
    """Las claves de lo que se monta (su.en_sistema con general y [ligands]: las cadenas, remove, los ligandos que
    entran y los iones del cristal)"""
    c = {"general": general, "ligands": ligandos}
    return {r["clave"] for r in lista if su.en_sistema(c, r)}


def cerca_montado(lista, claves, general, ligandos):
    """cerca_del_foco con solo lo que se monta (claves_montadas): el foco y lo que está cerca de él"""
    dentro = claves_montadas(lista, general, ligandos)
    return cerca_del_foco([r for r in lista if r["clave"] in dentro], [k for k in claves if k in dentro])


def en_el_foco(clave, cerca, cadenas):
    """¿Está cerca del foco el residuo de una clave, también plegada ('A-C,F:350': alguna de esas copias)?"""
    if clave in cerca:
        return True
    letras, _, numero = clave.partition(":")
    for parte in letras.split(","):
        a, _, b = parte.partition("-")
        de = cadenas[cadenas.index(a):cadenas.index(b) + 1] if b and a in cadenas and b in cadenas else [a]
        if any(f"{c}:{numero}" in cerca for c in de):
            return True
    return False


# Como mucho tantas alternativas de un dudoso cerca del foco (cada una es un estado: su build, su minimización y sus
# réplicas)
FORK_MAX = 3


def alternativas_foco(filas_prot, cerca, grupos, elegidas=None, maximo=FORK_MAX, fuera=(), comun=None,
                      montados=None, acopladas=()):
    """Los dudosos de protonación cerca del foco con su otro estado, para simular los dos: [(nombre del estado,
    {clave: estado}, fila)]. Las copias de la misma proteína con el mismo número y el mismo estado van juntas (si una
    está cerca, todas: las copias no se separan). comun (su.copias_por_secuencia): también las de otra numeración
    (A:79 y B:512 del dímero de Ndh, el estado A79B512_HIP; antes A79_HIP y B512_HIP, cada uno con una copia). Van
    primero por el orden del review (cambia con el ligando, catalítico, bolsillo, |pKa - pH|). elegidas: las cadenas que se montan (chains; None, todas): las demás no entran
    ni cuentan como cerca del foco (con chains = A, la cruzaína de 2OZ2 daba [state AC161_ASH] con el Asp161 de la
    copia C, que no se monta). montados: las claves que se montan (claves_montadas; None, todas): un residuo quitado
    con remove no vuelve al fork por su copia de otra cadena que sí está cerca. fuera: claves que no hacen estados
    (los residuos de un sitio de metal vacío: CYS frente a CYM sin el metal no es una alternativa). acopladas:
    las copias que se tocan (igualar_copias): un par en dos estados de carga (la díada de la proteasa del VIH de 1HSG,
    A:25 ASH y B:25 ASP) da además el intercambio de los dos (AB25_swap: A ASP y B ASH), que no
    cuenta en maximo"""
    juntas = {}
    for f in filas_prot:
        if (f["tipo"] != "dudoso" and not f.get("catalitico")) or not f.get("alternativa") or f["clave"] in fuera:
            continue
        cadena, numero = f["clave"].split(":", 1)
        if elegidas is not None and cadena not in elegidas or montados is not None and f["clave"] not in montados:
            continue
        copia = (comun or {}).get(f["clave"]) or (grupos.get(cadena, cadena), numero)
        juntas.setdefault((copia, f["estado"], f["alternativa"]), []).append(f)
    elegidas = [fs for fs in juntas.values() if any(f["clave"] in cerca for f in fs)]
    elegidas.sort(key=lambda fs: min(f.get("orden") or (9, 9) for f in fs))
    # los dudosos hasta maximo y, además, los catalíticos de UniProt que no lo son (solo añade estados)
    dudosas = [fs for fs in elegidas if any(f["tipo"] == "dudoso" for f in fs)]
    cataliticas = [fs for fs in elegidas if not any(f["tipo"] == "dudoso" for f in fs)]
    res, nombres = [], set()
    for fs in dudosas[:maximo] + cataliticas[:maximo]:
        partes = [f["clave"].split(":", 1) for f in fs]
        if len({n for _, n in partes}) == 1:  # AB79_HIP; con otra numeración en cada copia, A79B512_HIP
            nombre = f"{''.join(c for c, _ in partes)}{partes[0][1]}_{fs[0]['alternativa']}"
        else:
            nombre = f"{''.join(c + n for c, n in partes)}_{fs[0]['alternativa']}"
        while nombre in nombres:
            nombre += "b"
        nombres.add(nombre)
        # la fila de cada copia, para su pKa en el comentario (bloque_fork: antes el de la primera en todas)
        fila = dict(fs[0], copias={f["clave"]: f for f in fs})
        res.append((nombre, {f["clave"]: f["alternativa"] for f in fs}, fila))
    # el par acoplado: cada uno con el estado del otro (el % de un sitio aislado no vale para un par)
    por_copia = {}
    for (copia, _, _), fs in juntas.items():
        for f in fs:
            if f["clave"] in acopladas:
                por_copia.setdefault(copia, []).append(f)
    for fs in por_copia.values():
        if len(fs) != 2 or fs[0]["estado"] != fs[1]["alternativa"] or fs[0]["alternativa"] != fs[1]["estado"] \
                or not any(f["clave"] in cerca for f in fs):
            continue
        partes = [f["clave"].split(":", 1) for f in fs]
        nombre = (f"{''.join(c for c, _ in partes)}{partes[0][1]}" if partes[0][1] == partes[1][1]
                  else "".join(c + n for c, n in partes)) + "_swap"
        while nombre in nombres:
            nombre += "b"
        nombres.add(nombre)
        res.append((nombre, {f["clave"]: f["alternativa"] for f in fs}, dict(fs[0], copias={f["clave"]: f for f in fs},
                                                                           par=True)))
    return res


def cuentas_foco(cerca, dudosas, giros, cortes, faltan):
    """[(clave, cuántos cerca del foco, cuántos en total, nombre con {} para la s del plural)] de lo que el review
    avisa por residuo"""
    return [("dudosos", sum(1 for f in dudosas if f["clave"] in cerca), len(dudosas), "doubtful protonation{}"),
            ("giros", sum(1 for k in giros if k in cerca), len(giros), "flipped side chain{}"),
            ("huecos", sum(1 for a, b, _ in cortes if a in cerca or b in cerca), len(cortes), "gap{}"),
            ("faltan_atomos", sum(1 for k in faltan if k in cerca), len(faltan), "residue{} missing heavy atoms")]


def texto_foco(foco, pedido, dudosas, giros, cortes, faltan, resn_de):
    """La fila Focus de la portada: el foco y cuánto de lo que avisa el review por residuo está a menos de FOCO_CERCA
    Å de él (lo que va primero en CHECK IN y en CHAINS)"""
    if not foco["claves"]:
        return ("none: no ligand, metal or UniProt site in the model (makep system review --focus A:25,A:40-60 puts "
                "first what is near what you study)" + texto_no_foco(foco))
    if pedido:
        quien = pedido
    elif foco["de"] == "the ligands and metals":
        nombres = [f"{resn_de.get(k, '')} {k}".strip() for k in foco["claves"]]
        quien = ", ".join(nombres[:4]) + (f" and {len(nombres) - 4} more" if len(nombres) > 4 else "")
        quien += " (the ligands and metals, or --focus)"
    else:
        quien = f"{foco['de']} ({fuente.plural(len(foco['claves']), 'residue')}, or --focus)"
    cuentas = [x for x in cuentas_foco(foco["cerca"], dudosas, giros, cortes, faltan) if x[2]]
    if any(n for _, n, _, _ in cuentas):
        cerca_de = (", ".join(f"{n} of {total} {nombre.format('' if total == 1 else 's')}"
                              for _, n, total, nombre in cuentas)
                    + " (they go first in CHECK IN and CHAINS)")
    elif cuentas:
        cerca_de = ("none of what the review flags by residue ("
                    + ", ".join(f"{total} {nombre.format('' if total == 1 else 's')}"
                                for _, _, total, nombre in cuentas) + ", all farther)")
    else:
        cerca_de = "nothing that the review flags by residue"
    return (quien + f". Within {FOCO_CERCA:g} Å of it: {cerca_de}" + texto_no_foco(foco)
            + texto_sin_lipidos(foco, resn_de))


def texto_sin_lipidos(foco, resn_de):
    """Los lípidos del cristal que el foco por defecto deja fuera (lipidos_sueltos), y cómo estudiar uno"""
    copias = {}
    for k in foco.get("lipidos") or []:
        copias[resn_de[k]] = copias.get(resn_de[k], 0) + 1
    if not copias:
        return ""
    return (". Not in it: the lipids and detergents of the crystal ("
            + ", ".join(f"{n} x{v}" if v > 1 else n for n, v in copias.items())
            + f"). If you study one of them: --focus {next(iter(copias))}")


def texto_no_foco(foco):
    """Lo de --focus que no está en la estructura"""
    return f". Not in the structure: {', '.join(foco['no_encontrados'])}" if foco["no_encontrados"] else ""


def lineas_protonacion(filas_prot, reconstruidos, prot_estados, avisos, grupos, cadenas, ph, margen, numero_de,
                       giros=None):
    """El cuerpo de la sección PROTONATION de review.txt: los dudosos (una tabla con su pKa y lo que habría del otro
    estado, los que cambian con el ligando y los catalíticos primero), los unidos a un metal, los que tienen un
    comentario, el resto por estado y las cadenas laterales giradas. Las copias de la misma proteína que dicen lo
    mismo, en una fila ('A-H:350')"""
    filas, ejemplo = plegar_filas(filas_prot, grupos, cadenas)
    intro = ("Listed (and in [protonation]): every His, the states that are not the standard one, the doubtful ones, "
             "the catalytic residues of UniProt and the residues whose state a bound metal sets (CYM, HID/HIE). The "
             "rest gets the standard state (charged ASP/GLU/LYS/ARG). pKa: PROPKA, with ligands: PROPKA with the "
             "ligands (when it differs). Copies of the same protein with the same surroundings get one state, the one "
             "of their mean pKa. The tautomer of a neutral His: the one whose H and free N make the best H bonds with "
             "everything around (protein, ligands, crystal waters). In a tie the one of pdb2pqr, and HIE if nothing "
             "is around")
    if any(f.get("sin_ligandos") for f in filas):  # solo si alguno toma su estado del pKa con ligandos
        intro += (". A residue in the pocket of a ligand that is built (within 5 A of it, not next to a bonded metal "
                  "site) takes the state of its pKa with ligands, and its row says the one it would have without them")
    if ejemplo:
        intro += f". {ejemplo[0]} = residue {ejemplo[1]} of chains {ejemplo[2]}"
    lin = fuente.parrafo(intro)
    ancho = max([7] + [len(f["clave"]) for f in filas])

    def cuantas(fs):
        n = sum(f.get("n", 1) for f in fs)
        return f"{n}" + (f" in {fuente.plural(len(fs), 'row')}" if n != len(fs) else "")
    dudosas = sorted((f for f in filas if f["tipo"] == "dudoso"), key=lambda f: f.get("orden") or (9, 9))
    if dudosas:
        con_lig = any(f["pka_lig"] for f in dudosas)
        por_que = any(f["por_que"] for f in dudosas)
        con_otro = any(f.get("otro") for f in dudosas)
        cab = ["residue", "state", "pKa"] + (["with ligands"] if con_lig else []) + (["other state"] if con_otro else
                                                                                    []) + (["why"] if por_que else [])
        # 'F HID' de "in other chains: F HID, G HIP" sin partir
        tabla = [[f["clave"], f["estado"], f["pka"]] + ([f["pka_lig"]] if con_lig else [])
                 + ([f.get("otro") or ""] if con_otro else [])
                 + ([re.sub(r"\b[A-Za-z0-9]{1,4} [A-Z]{3}\b", lambda m: fuente.junto(m.group(0)), f["por_que"])]
                    if por_que else []) for f in dudosas]
        n = numero_de.get("protonation")
        lin += [""] + fuente.parrafo(
            f"Doubtful ({cuantas(dudosas)}{', item ' + str(n) if n else ''}): pKa within {margen:g} of the pH (other "
            "state = how much of it there is at this pH), or the ligands would change the state"
            + (", or a carboxylate next to an acceptor without H, with a pKa of at least "
               f"{PKA_SIN_H_DUDOSO:g} or when the acceptor is of a ligand or another carboxylate (it may be ASH or "
               "GLH, see why)" if any(f.get("sin_h") for f in dudosas) else "")
            + ". Those that change with a ligand first, then the catalytic ones and those of a pocket")
        lin += fuente.tabla(tabla, 4, ["?"] * len(tabla), cab, minimos=(ancho, 5))
    for tipo, titulo in (("metal", "Bound to a metal"), ("nota", "With a remark")):
        fs = [f for f in filas if f["tipo"] == tipo]
        if fs:
            lin += ["", f"  {titulo} ({cuantas(fs)})"]
            lin += fuente.tabla([[f["clave"], f["estado"], f["texto"]] for f in fs], 4, minimos=(ancho, 5))
    resto = [f for f in filas if f["tipo"] == "resto"]
    if resto:
        por_estado = {}
        for f in resto:
            por_estado.setdefault(f["estado"], []).append(f["clave"])
        lin += ["", f"  The rest, by state ({cuantas(resto)})"] + fuente.estados(list(por_estado.items()))
    if reconstruidos:
        otro = [f"{k} {e} ({p:.1f})" if p is not None else f"{k} {e}" for k, (e, p) in reconstruidos.items()
                if e != su.ESTADOS[prot_estados[k]["base"]][0] or (p is not None and abs(p - ph) < margen)]
        lin += [""] + fuente.parrafo(
            f"{fuente.plural(len(reconstruidos), 'titratable residue')} with the side chain not in the model "
            f"({fuente.tramos_claves(list(reconstruidos), 20)}): standard state (the pKa of a side chain rebuilt by "
            "pdb2pqr means nothing)" + (". With the rebuilt one, PROPKA said: " + ", ".join(otro) if otro else ""))
    if giros:
        n = numero_de.get("flips")
        lin += [""] + fuente.parrafo(
            f"Side chains flipped ({len(giros)}{', item ' + str(n) if n else ''}, in [flips]): turned 180 deg, as the C "
            "and N of a His ring, or the O and N of an amide, can be swapped in a structure (an X-ray map does not tell "
            "them apart, and NMR and predicted models do not settle it either). Flipped when that makes clearly better "
            "H bonds"
            + (". In an ASH or GLH, the H on the other O of the carboxyl than the one Amber gives it (OD2/OE2), when "
               "its H bonds are better there" if any(resn in tautomeros.CON_H_CARBOXILO for resn, _ in giros.values())
               else ""))
        lin += fuente.tabla([[k, resn, ", ".join(que[:4])] for k, (resn, que) in giros.items()], 4,
                            minimos=(ancho, 5))
    for a in avisos:
        lin += fuente.linea_aviso(a, numero_de.get(a), sangria=2)
    return lin


def numerar(puntos):
    """Ordena los puntos de la portada de review.txt (los de system.conf por sección y opción, lo que no está en el
    modelo y lo que conviene saber, los avisos primero), les da número y resuelve los textos que citan otros puntos.
    Devuelve ({texto entero de un aviso o clave: número}, {sección de los detalles: [números]})"""
    puntos.sort(key=lambda p: (p["grupo"], p["orden"]))
    numero_de, items_de = {}, {}
    for n, p in enumerate(puntos, 1):
        p["n"] = n
        for k in p["largos"]:
            numero_de.setdefault(k, n)
        items_de.setdefault(p["seccion"], []).append(n)
    for p in puntos:
        if callable(p["texto"]):
            p["texto"] = p["texto"](numero_de)
    return numero_de, items_de


def resumen_trasplante(pdb):
    """Lo que se colocó desde otras estructuras en el PDB de partida (makep system review --transplant), para
    system.json y methods.txt, o None"""
    info = trasplante.info_de(pdb)
    if not info:
        return None
    return {"modelo": info.get("modelo"), "pedidos": info.get("pedidos"),
            "copias": [{k: x.get(k) for k in ("cadena", "de", "copia", "plantilla", "ensamblaje", "rmsd_cadena",
                                               "ligandos", "n_choques")} for x in info.get("copias") or []],
            "colocados": [{k: x.get(k) for k in ("resn", "clave", "plantilla", "copia", "rmsd", "laterales",
                                                  "n_choques")} for x in info.get("colocados") or []]}


# Las secciones de system.conf, en su orden: los puntos de la portada de review.txt van en ese orden
SECCIONES_CONF = ["[general]", "[ligands]", "[parameters]", "[protonation]", "[flips]", "[bonds]", "[metals]",
                  "[mutations]"]


# Las funciones largas partidas en fases (montar_estado, parametros_metal): comparten un SimpleNamespace, _SIN es lo
# que una fase puede leer antes de que otra lo asigne y _SIGUE, que una fase con un return no ha salido
_SIN, _SIGUE = object(), object()


class Revision:
    """Lo que comparten las fases de revisar (makep system review): cada una toma de aquí lo que usa (al principio) y
    deja lo que hace (al final). Y los puntos de la portada de review.txt (punto, textos, alguno_aviso)"""
    # los extremos que no están en UniProt de las cadenas identificadas por parecido (_propuesta): ninguno
    sin_uniprot, quitar_sin_uniprot, valor_sin_uniprot, caps_sin_uniprot = (), "", "", ()
    # lo que se monta (lo_que_monta): con --again desde _leer_estructura, en un primer review desde _propuesta. Hasta
    # entonces, None
    monta = None
    # el registro de los comentarios de makep del fichero que se escribe (su.comentarios_conf: _escribir_conf y
    # _escribir_again), para review.json. None: ninguno (--again sin el registro de antes, again_sin_registro)
    comentarios_makep, again_sin_registro = None, False

    def punto(self, grupo, tag, texto, ver, largos=(), m=" ", opcion=None):
        """grupo 0: CHECK IN system.conf, 1: NOT IN THE MODEL, 2: GOOD TO KNOW. largos: los textos enteros (o claves)
        que el punto resume, para poner su número donde están"""
        opciones = [x[0] for x in su.OPCIONES]
        orden = ((SECCIONES_CONF.index(tag), opciones.index(opcion) if opcion in opciones else 0) if grupo == 0
                 else (m != "!", 0) if grupo == 2 else (0, 0)) + (len(self.puntos),)
        self.puntos.append({"grupo": grupo, "orden": orden, "marca": m, "tag": tag, "texto": texto, "seccion": ver,
                            "largos": list(largos)})

    def textos(self, tipo):
        """Los textos enteros de los avisos de la fuente de ese tipo"""
        return [x["texto"] for x in self.por_tipo.get(tipo, [])]

    def alguno_aviso(self, largos):
        """'!' si alguno de esos textos es un aviso (no una nota)"""
        return "!" if any(not x["nota"] for x in self.info if x["texto"] in largos) else " "


def ph_de(texto, meta, pdb):
    """El pH del review: un número, o con --ph sample el de la muestra de RMN (REMARK 210) o, en un cristal, el de la
    cristalización (REMARK 280, o sus categorías del mmCIF), y lo dice. SystemExit si la estructura no lo dice"""
    if su.ph_o_muestra(texto) != "sample":
        return float(texto)
    de_rmn = (meta.get("nmr") or {}).get("ph")
    ph = de_rmn if de_rmn is not None else meta.get("ph")
    if ph is None:
        raise SystemExit(f"ERROR: --ph sample: {os.path.basename(pdb)} does not say the pH of its sample (REMARK 210 "
                         "of NMR or REMARK 280 of a crystal). Give the pH as a number (--ph 7.4)")
    print(f"pH {ph:g}: the one of the {'NMR sample' if de_rmn is not None else 'crystallization'} (--ph sample)")
    return float(ph)


def lo_que_monta(c, lista, sin_decidir=(), enlaces=None):
    """rv.monta: la configuración que describe el review y lo que se deriva de ella, calculado una vez en cuanto se
    sabe. c: en un primer review, la propuesta ({"general": g, "ligands": los de la propuesta}, _propuesta); con
    --again, el system.conf del usuario (rv.again.base, _leer_estructura). Sus dicts son los de c, no copias. Aparte
    quedan lo dado con --set (rv.dadas), la propuesta (rv.g) y la del review anterior (rv.propuesta_again).
    sin_decidir: los ligandos que la propuesta deja sin línea en [ligands] hasta que se decida (los esenciales).
    En c van como = no, y la vista los da como lo que son, sin decidir (RV-01 de P4a.1, el RET de 1F88).
    enlaces: en un primer review, las líneas activas de [bonds] de la propuesta ({lado: lado}, enlace_ligando_activo),
    que solo lee la vista: con ligand_order = chain cada ligando unido va tras su tramo (tras_su_tramo), como en el
    build. c no las lleva. Con --again, None: las de c (el [bonds] del usuario).
    -> SimpleNamespace: conf (c), general y ligands (su [general] y su [ligands]), elegidas (las cadenas de chains, o
    None con chains = all: la forma de rv.elegidas), cadenas (las que se montan: con chains = all, todas las de la
    estructura, también las que solo tienen metales, iones o aguas), claves (las de lo que se monta, su.en_sistema:
    también un ACE/NME del PDB que caps no usa), sin_copias (los ligandos y aditivos de los que chains y remove no
    dejan ninguna copia, diga lo que diga [ligands]), aguas y motivos_aguas (las aguas del cristal que se montan y
    lo que lo decide, como las da aguas_que_monta) y aguas_pdb (las aguas del cristal de las cadenas que se montan).
    Los textos de las aguas las leen con aguas_de_la_vista.
    Y la vista del montaje efectivo (montaje_efectivo, la misma selección que preparar_pdb): lista (los residuos de la
    estructura que se montan, en el orden del build) y fuera ({clave: motivo FUERA_*} de los que no). Los textos que
    dicen qué se monta la leen a ella, no la estructura entera (tests/lecturas_texto.py). Y sus enlaces:
    enlaces, enlaces_fuera y cyx, los de [bonds] que hace el build (enlaces_que_monta). En un primer review, enlaces
    lleva todas las líneas activas de la propuesta, también los disulfuros (_propuesta). Y caps: los caps y los huecos
    de lo que se monta como datos (caps_que_pone), e inventario: sus registros con los huecos del PDB (inventario_caps),
    lo único que lee CHAINS de los caps y los huecos (V5b.2). orden: [(clave, cadena)] de los residuos de proteína de
    la estructura, en su orden (dónde va el cap de un extremo que remove quita: lado_efectivo, V5b.3)"""
    g = c["general"]
    elegidas = None if g.get("chains", "all") == "all" else {x.strip() for x in g["chains"].split(",")}
    nombres = dict.fromkeys(r["resn"] for r in lista if r["tipo"] in ("ligando", "aditivo"))
    c_vista = dict(c, ligands={n: v for n, v in c["ligands"].items() if n not in sin_decidir})
    if enlaces is not None:
        c_vista["bonds"] = enlaces
    vista = montaje_efectivo(c_vista, lista, estricto=False)
    orden = [(r["clave"], r["cadena"]) for r in lista if r["tipo"] == "proteina"]
    return SimpleNamespace(
        conf=c, general=g, ligands=c["ligands"], elegidas=elegidas,
        cadenas=set(elegidas) if elegidas is not None else {r["cadena"] for r in lista},
        claves={r["clave"] for r in lista if su.en_sistema(c, r)},
        sin_copias=[n for n in nombres if not su.copias_ligando(c, lista, n)], aguas=vista.aguas,
        motivos_aguas=vista.motivos_aguas, aguas_pdb=vista.aguas_pdb, lista=vista.lista, fuera=vista.fuera,
        enlaces=vista.enlaces, enlaces_fuera=vista.enlaces_fuera, cyx=vista.cyx, caps=vista.caps,
        inventario=inventario_caps(vista.caps, su.huecos(lista), vista.fuera, orden), orden=orden)


def revisar(args):
    """makep system review: la propuesta de cómo montar la estructura (system.conf), lo que hay que revisar y por qué
    (review.txt), un resumen (review.json) y lo leído de la cabecera (00_source/). Por fases, en este orden: cada una
    usa lo que dejaron las anteriores en un Revision"""
    rv = _leer_estructura(args)
    _disulfuros_covalentes(args, rv)
    _protonacion(args, rv)
    _parametros(args, rv)
    _propuesta(args, rv)
    if rv.again:  # makep system review --again: solo [protonation], [flips] y el fork, en el system.conf del usuario
        _escribir_again(args, rv)
    else:
        _escribir_conf(args, rv)
    # review.txt: una portada (qué es, qué revisar en system.conf, lo que no está en el modelo y lo que conviene
    # saber, con números) y los detalles por secciones, cada aviso entero donde están sus datos
    _preparar_puntos(args, rv)
    _puntos_conf(rv)
    _puntos_fuera_del_modelo(rv)
    _puntos_saber(rv)
    rv.numero_de, rv.items_de = numerar(rv.puntos)
    _portada(args, rv)
    _portada_puntos(rv)
    _detalles(args, rv)
    _guardar_resumen(args, rv)
    _imprimir(rv)
    return 0


def _leer_estructura(args):
    """La estructura (residuos, cadenas, ligandos, huecos, disulfuros...), su fuente (cabecera, UniProt), lo
    trasplantado y lo que tienen las homólogas"""
    rv = Revision()
    rv.again = leer_again() if getattr(args, "again", False) else None
    carpeta = os.getcwd()
    tmp = os.path.join(os.environ.get("TMPDIR") or carpeta, "review_tmp")
    os.makedirs(tmp, exist_ok=True)
    # De dónde sale la estructura (cabecera del PDB): mutaciones, colas, ensamblaje biológico, calidad
    carpeta_fuente = args.source or carpeta
    meta, origen_meta = fuente.cabecera(args.pdb, [carpeta_fuente])
    # Un conjunto de RMN: el modelo que se usa (--set model=N, el representativo de la entrada o el más cercano a la
    # media). El de un _transplant.pdb (un modelo) es el del conjunto del que salió (su .json)
    pedido = dict(x.partition("=")[::2] for x in args.set or []).get("model")
    # --again: el modelo que monta system.conf. Del fichero y no de rv.monta, que se calcula sobre los residuos de ese
    # modelo (al final de esta fase)
    if rv.again:
        pedido = rv.again.base["general"].get("model") or None
    conjunto = (trasplante.info_de(args.pdb) or {}).get("conjunto")
    usado = None
    if not conjunto:
        conjunto = fuente.conjunto_de(args.pdb, pedido, meta)
        usado = conjunto["usado"] if conjunto else None
    atomos = su.leer_pdb(args.pdb, usado)
    if not atomos:
        raise SystemExit(f"ERROR: {args.pdb} has no atoms (ATOM/HETATM)")
    # el lípido del medio de cristalización (OLC) es un ligando si las condiciones de la entrada se conocen y no nombran
    # una fase cúbica: antes de leer los residuos
    su.aplicar_medio(meta.get("cristalizacion"))
    lista = su.nombres_ccd(su.residuos(atomos), carpeta)  # una pose de docking: los nombres de su CCD
    prot = [r for r in lista if r["tipo"] == "proteina"]
    cadenas = []
    for r in prot:
        if r["cadena"] not in cadenas:
            cadenas.append(r["cadena"])
    ligandos = [r for r in lista if r["tipo"] == "ligando"]
    aditivos = [r for r in lista if r["tipo"] == "aditivo"]
    iones = [r for r in lista if r["tipo"] == "ion"]
    aguas = [r for r in lista if r["tipo"] == "agua"]
    cortes = su.huecos(lista)
    faltan = {r["clave"]: su.faltan_pesados(r) for r in prot}
    faltan = {k: v for k, v in faltan.items() if v}
    alternas = sorted({r["clave"] for r in lista if any(a["altloc"] for a in r["atomos"])})
    ss = su.disulfuros(lista)
    ph = ph_de(args.ph, meta, args.pdb)
    margen = float(args.pka_margin)
    fuente.ensamblaje_trasplante(meta, (trasplante.info_de(args.pdb) or {}).get("copias") or [])
    fuente.cadena_sin_letra(meta, su.letras_sin_cadena(lista))
    partidas = su.cadenas_partidas(lista)  # una letra con varias cadenas (un trímero todo como cadena A)
    fuente.cabecera_partidas(meta, partidas)
    fuente.marcar_especiales(meta, lista)  # lo que está en un eje de simetría del cristal (REMARK 375)
    # Residuos que no se ven: los del PDB o, si no tiene cabecera, los de la cabecera de su entrada (00_source/)
    f465 = su.faltan_465(args.pdb) or (su.faltan_465(origen_meta) if origen_meta != args.pdb else {})
    # residuos sin cadena principal: ni pdb2pqr ni tleap la rehacen (se proponen en remove: _propuesta). Tampoco
    # cuentan en la fuente: el extremo de su cadena es el residuo de antes (el que lleva el cap)
    sin_cp = [r for r in prot if sin_cadena_principal(r)]
    fte = fuente.analizar(meta, lista, f465, ph, fuente.en_linea(carpeta_fuente), conjunto,
                          {r["clave"] for r in sin_cp})
    # Una cadena que sola no está plegada y con su copia por la simetría del cristal sí (los dominios intercambiados:
    # el dímero core/latch de BAK de 5VWV): sola en agua, lo que se intercambia queda al aire
    try:
        intercambiadas = trasplante.intercambio_dominios(args.pdb, lista, meta.get("ensamblajes"))
    except Exception as e:  # noqa: BLE001 (una comprobación más: el review sigue sin ella)
        print(f"  (the check of swapped domains could not run: {type(e).__name__}: {e})")
        intercambiadas = []
    for x in intercambiadas:
        orden = f"oligomer={meta['codigo'].upper()}:{x['ensamblaje']}" if meta.get("codigo") else None
        tramos = ", ".join(f"{x['cadena']}:{a}-{b}" for a, b in x["tramos"])
        fuente.avisar(fte, "domain_swap", f"chain {x['cadena']} is not folded on its own (radius of gyration "
                      f"{x['rg']:g} Å, about {x['globular']:g} Å for a globular chain of {x['residuos']} residues): "
                      + (f"{tramos} pack" if tramos else "it packs") + " on its copy made with crystal symmetry in "
                      f"biological assembly {x['ensamblaje']} (the domains are swapped between the two). Alone in water "
                      "those parts are exposed and the run is not of the folded protein: "
                      + (f"build the assembly with --transplant {orden} (review again with it)" if orden else
                         "build the assembly with its copy"), cadena=x["cadena"], trasplante=orden)
    # ADN y ARN: makep system no los monta (antes se proponían como ligandos sin parámetros, con los extremos 5' sin
    # fosfato en remove, y no se decía que no se puede). Lo que le falta a cada uno, en una nota (notas_nucleotidos)
    nucleicos = [r for r in lista if nucleotido_de_acido(r)]
    notas_nucleotidos(fte, nucleicos)
    if nucleicos:
        cadenas_na = sorted({r["cadena"] for r in nucleicos})
        fuente.avisar(fte, "nucleic_acid", f"{fuente.plural(len(nucleicos), 'nucleotide')} of DNA or RNA (chain"
                      f"{'s' if len(cadenas_na) > 1 else ''} {','.join(cadenas_na)}): makep system builds proteins "
                      "with their ligands, not nucleic acids (it does not load OL15 or OL3). The proposal takes them "
                      "as ligands without parameters, and the build stops there: build this system by hand with "
                      "tleap, or leave them out (chains)", cadenas=cadenas_na)
    saltadas = getattr(atomos, "saltadas", ())  # líneas ATOM/HETATM que leer_pdb no entiende: fuera del sistema
    if saltadas:
        linea, motivo = saltadas[0]
        donde = f"line {linea}" if isinstance(linea, int) else linea
        fuente.avisar(fte, "lines_skipped", fuente.plural(len(saltadas), "atom line") + " of "
                      f"{os.path.basename(args.pdb)} could not be read and are left out of the system ({donde}: "
                      f"{motivo}" + (", ..." if len(saltadas) > 1 else "") + "). Check the file", lineas=len(saltadas))
    # Un aminoácido con el nombre de otro programa (su.OTROS_NOMBRES, LYH): se lee con el de Amber, y se dice
    otros_nombres = {}
    for r in lista:
        if r.get("resn_fichero") in su.OTROS_NOMBRES:
            otros_nombres.setdefault(r["resn_fichero"], []).append(r["clave"])
    for viejo, claves in otros_nombres.items():
        nuevo = su.OTROS_NOMBRES[viejo]
        fuente.avisar(fte, "residue_names", f"{fuente.y(claves)} {'are' if len(claves) > 1 else 'is'} named {viejo} "
                      f"in the file, which is not a residue of the Amber force fields: read as "
                      f"{'' if len(claves) > 1 else 'a '}{nuevo}{'s' if len(claves) > 1 else ''}, and the protonation "
                      f"is proposed as for any {nuevo}", nota=True, claves=claves)
    # Disulfuros que dice la cabecera (SSBOND / _struct_conn) o las otras copias, aunque pasen del corte de 2,5 Å
    # y los de UniProt (un modelo predicho o un PDB sin cabecera no tienen SSBOND)
    declarados = (meta.get("disulfuros") or []) + [dict(x, origen="uniprot")
                                                   for x in fte.get("disulfuros_uniprot") or []]
    ss, ss_origen, ss_lejos, ss_simetria = su.disulfuros_declarados(lista, ss, declarados, su.grupos_de_cadenas(lista))
    for a, b, d, como in ss_lejos:
        de = {"header": "the header (SSBOND)", "uniprot": "UniProt"}.get(como, "the other copies of the protein")
        fuente.avisar(fte, "disulfide_far", f"{a} - {b} is a disulfide in {de}, but here their SG are {d:.2f} Å apart: "
                      f"not proposed (built as free Cys). {su.consejo_disulfuro_lejos(d)}", a=a, b=b, d=d)
    ss, ss_repetidos = su.un_disulfuro_por_cys(ss)
    for a, b, d, (a2, b2, d2) in ss_repetidos:
        comun = a if a in (a2, b2) else b
        fuente.avisar(fte, "disulfide_shared", f"{a} - {b} ({d:.2f} Å) is not proposed: {comun} is already in the "
                      f"disulfide {a2} - {b2} ({d2:.2f} Å), and a Cys makes only one (alternate conformations, or a "
                      "metal or a ligand between them? Check the structure)", a=a, b=b, d=d)
    if ss_simetria:
        fuente.avisar(fte, "disulfide_symmetry", fuente.plural(len(ss_simetria), "disulfide") + " of the header with a "
                      "copy made by crystal symmetry (" + ", ".join(f"{a} - {b}" for a, b in ss_simetria) + "): that "
                      "copy is not in the file, so those Cys are built free", nota=True)
    # Los artículos sobre el sistema (makep system review --papers los busca en el portal: literatura.py)
    nota_art = literatura.texto_nota(literatura.leer(carpeta_fuente))
    if nota_art:
        fuente.avisar(fte, "papers", nota_art, nota=True)
    # Ligandos colocados desde otras estructuras (makep system review --transplant, en el portal: trasplante.py)
    trasplantado = trasplante.lineas_de(args.pdb)
    info_trasplante = trasplante.info_de(args.pdb) if trasplantado else None
    # Metales, clusters y cofactores que tienen las estructuras homólogas y al modelo le faltan (el portal las busca y
    # las baja: 00_source/homologs.json, homologas.py)
    hom = homologas.analizar(lista, carpeta_fuente)
    rv.carpeta, rv.tmp, rv.lista, rv.prot, rv.cadenas, rv.ligandos = carpeta, tmp, lista, prot, cadenas, ligandos
    rv.aditivos, rv.iones, rv.aguas, rv.cortes, rv.faltan = aditivos, iones, aguas, cortes, faltan
    rv.alternas, rv.ss, rv.ph, rv.margen, rv.carpeta_fuente, rv.meta = alternas, ss, ph, margen, carpeta_fuente, meta
    rv.origen_meta, rv.partidas, rv.f465, rv.fte, rv.trasplantado = origen_meta, partidas, f465, fte, trasplantado
    rv.conjunto = conjunto
    rv.info_trasplante, rv.hom, rv.ss_origen = info_trasplante, hom, ss_origen
    rv.sin_cp = sin_cp
    # Los iones de la cristalización o del derivado para las fases (los nombran sus condiciones, no ocupan un sitio de
    # UniProt y unen menos de 3 residuos): fuera de los sitios metálicos (sus Cys no son CYM) y propuestos en remove
    ocupantes = {o["clave"] for st in fte.get("sitios") or [] for o in st.get("ocupantes") or []}
    rv.cristalizacion = su.iones_de_cristalizacion(lista, fuente.metales_cristalizacion(fte.get("cristalizacion")),
                                                   ocupantes)
    if rv.sin_cp:
        fuente.avisar(fte, "no_backbone", fuente.plural(len(rv.sin_cp), "residue") + " without their backbone ("
                      + ", ".join(f"{r['resn']} {r['clave']}" for r in rv.sin_cp[:8])
                      + (" ..." if len(rv.sin_cp) > 8 else "") + "): neither pdb2pqr nor tleap can rebuild their "
                      "backbone, so they are left out of the protonation and proposed in remove",
                      cadenas=list(dict.fromkeys(r["cadena"] for r in rv.sin_cp)))
    # --again: lo que se monta ya se sabe (el system.conf del usuario), y lo leen las fases que siguen. En un primer
    # review es la propuesta, que se sabe en _propuesta
    if rv.again:
        rv.monta = lo_que_monta(rv.again.base, lista)
    return rv


def _unen(a, b, que, de_metal):
    """'A:57 and A:60 bind X' (el mismo sitio) o 'A:57 binds X and A:60 binds Y' (lo que dice que(k))"""
    ks = [k for k in (a, b) if k in de_metal]
    if len(ks) == 2 and que(a) == que(b):
        return f"{a} and {b} bind {que(a)}"
    return " and ".join(f"{k} binds {que(k)}" for k in ks)


# Dos copias del mismo residuo titulable con sus átomos titulables a menos de esto (Å) comparten su protón (un par
# acoplado, como la díada de la proteasa del VIH) y no se promedian (_protonacion). Con las cadenas laterales a 6 Å,
# las Lys98 del eje del trímero de 1TNF se separaban y una salía LYN
COPIAS_JUNTAS = 4.0
ATOMOS_TITULABLES = {"OD1", "OD2", "OE1", "OE2", "ND1", "NE2", "SG"}  # sin las Lys: dos aminas no comparten un protón


def texto_covalente(enlaces, es, sin_montar, en_remove="", sin_hacer=None):
    """El aviso de un ligando unido covalentemente, uno con todos sus enlaces (enlaces, los suyos en el orden de
    su.enlaces_covalentes): primero a qué está unido y después, una vez por clase de enlace y en el orden del primero
    de cada una, qué se hace con ellos: los de una Cys (su.enlace_construible), los de la proteína que el build no
    puede montar y los de otro ligando. Con más de una clase (el PJE de 6LU7: una Cys, una Leu y el 010), cada texto
    nombra los enlaces de los que habla (antes "this bond", "it" y "Two ligands", sin decir cuál). es: lo suyo de
    covalentes_esenciales, o None. sin_montar: las claves de los ligandos de su.grupos_sin_montar. en_remove: lo de
    su.copias_en_remove, si no se monta por eso (su enlace, para cuando se monte). Antes un aviso por enlace: el hemo
    de 1HRC, el párrafo entero dos veces. sin_hacer: {línea de [bonds]: por qué no la hace el build, o None} de la
    vista (enlace_sin_hacer, avisos_enlaces_fuera): de un enlace a una Cys que no se hace no dice CYX, solo de
    los que se hacen, y uno entre dos ligandos que se hace está activo, no comentado"""
    lig = enlaces[0]["ligando"]
    resn = lig["resn"]
    varios = len(enlaces) > 1
    clases = {}
    for e in enlaces:
        clase = "cys" if su.enlace_construible(e) else "proteina" if e["otro"]["tipo"] == "proteina" else "ligando"
        clases.setdefault(clase, []).append(e)
    mezcla = len(clases) > 1
    # (solo llega aquí el que se monta sacando una copia de remove: el de un enlace que el build no puede montar no
    # está en fuera_remove, y su línea de [ligands] dice que necesita un residuo modificado)
    partes = [f"{resn} is left out, {en_remove}: take one out of remove and set {resn} = yes to build it"] \
        if en_remove else []
    for clase, suyos in clases.items():
        uno = len(suyos) == 1
        otros = list(dict.fromkeys(f"{e['otro']['resn']} {e['otro']['clave']}" for e in suyos))
        estos = f"{'bond' if uno else 'bonds'} to {fuente.y(otros)}"  # con varias clases, cuáles
        lineas, cyx = fuente.y(su.linea_enlace(e) for e in suyos), fuente.y(e["otro"]["clave"] for e in suyos)
        if clase == "cys" and lig["clave"] in sin_montar and not en_remove:
            # unido además a algo que no se monta (el PJE de 6LU7, a la Cys145 y a la Leu C:4): su línea de [bonds]
            # va comentada (antes el aviso decía "Proposed in [bonds]" y [bonds] no la tenía). Si lo que no se monta
            # es de otro ligando del grupo, lo dicen los avisos de ese
            donde = "its other bonds in this warning" if mezcla else "its other warnings here"
            cuales = f"the {estos}" if mezcla else "this bond" if uno else "these bonds"
            partes.append(f"makep could build {cuales} alone ({lineas} in [bonds], {cyx} as CYX), but {resn} is also "
                          f"bound to what it cannot build ({donde}): the {'bond is' if uno else 'bonds are'} not "
                          "proposed in [bonds] and "
                          + (f"{resn} has no line in [ligands] until you decide" if es else
                             f"{resn} is proposed out ({resn} = no in [ligands])"))
        elif clase == "cys":
            # (con la receta de la forma unida, como mínimo hasta que haya un generador)
            de_cys = fuente.y(dict.fromkeys(e["otro"]["resn"] for e in suyos))
            a_cys = fuente.y(f"{e['otro']['resn']} {e['otro']['clave']}" for e in suyos) if varios else de_cys
            # los que la vista no hace: lo que se encontró en el PDB y por qué no se hace, nunca CYX. Los que sí
            # hace siguen con sus Cys CYX: el hemo de 1HRC con una sola de sus dos líneas activas
            sin = sin_hacer or {}
            no_hechos = [e for e in suyos if sin.get(su.linea_enlace(e))]
            hechos = [e for e in suyos if not sin.get(su.linea_enlace(e))]
            k_si = list(dict.fromkeys(e["otro"]["clave"] for e in hechos))
            k_no = [k for k in dict.fromkeys(e["otro"]["clave"] for e in no_hechos) if k not in k_si]
            que_no = ", ".join(f"{su.linea_enlace(e)}: {sin[su.linea_enlace(e)]}" for e in no_hechos)
            no_cyx = f", so {fuente.y(k_no)} {'is' if len(k_no) == 1 else 'are'} not CYX" if k_no else ""
            abre = (f"Of the {estos}, not made now ({que_no}){no_cyx}. Made now: proposed in [bonds] "
                    f"({fuente.y(su.linea_enlace(e) for e in hechos)}, {fuente.y(k_si)} as CYX)" if no_hechos and hechos
                    else f"The {estos} {'is' if uno else 'are'} not made now ({que_no}){no_cyx}" if no_hechos and mezcla
                    else f"Not made now ({que_no}){no_cyx}" if no_hechos else "")
            partes.append((abre + (f". The parameters of {resn}" if mezcla else ". Its parameters") if no_hechos else
                           f"If you build it, the {estos} {'goes' if uno else 'go'} in [bonds] ({lineas}, {cyx} as "
                           f"CYX). The parameters of {resn}" if en_remove else
                           f"The {estos} {'is' if uno else 'are'} proposed in [bonds] ({lineas}, {cyx} as CYX). The "
                           f"parameters of {resn}" if mezcla else
                           f"Proposed in [bonds] ({lineas}, {cyx} as CYX). Its parameters")
                          + " have to be those of the bonded form, and its CCD entry is the free molecule (makep "
                          "cannot make them): give them in [parameters]"
                          + ("" if en_remove else f", or {resn} = no in [ligands] (and remove "
                             f"{'that line' if uno else 'those lines'}) to build without it")
                          + f". The usual recipe: {resn} bonded to {a_cys} capped with ACE and NME, as one molecule, "
                          f"its charges (RESP or AM1-BCC) with those of the {de_cys} atoms fixed to the ones of the "
                          "force field, and a frcmod with the bond, angle and torsion terms across the "
                          f"{'bond' if uno else 'bonds'} (parmchk2 on that molecule)")
        elif clase == "proteina":
            por_residuo = {}  # con varios enlaces, cada residuo con su clave y sus átomos
            for e in suyos:
                quien = e["otro"]["resn"] + (f" {e['otro']['clave']}" if varios else "")
                por_residuo.setdefault(quien, []).append(e["atomo_otro"])
            if mezcla and len(por_residuo) == 1:  # el residuo ya está dicho en estos
                ats, = por_residuo.values()
                unidos = f"bonded by its {fuente.y(ats)}, it"
            else:
                unidos = fuente.y(f"{quien} bonded by its {fuente.y(ats)}" for quien, ats in por_residuo.items())
            que = (f"makep cannot build {f'the {estos}' if mezcla else 'it'} ({unidos}"
                   + (" needs a modified residue with its own parameters)" if len(por_residuo) == 1 else
                      " need modified residues with their own parameters)"))
            partes.append(que + (f", and {resn if mezcla else 'it'} is {es['motivos'][lig['clave']]}: {resn} has no "
                                 f"line in [ligands] and the build does not go on until you decide. {resn} = no builds "
                                 f"the system without it. {texto_via(es['vias'][lig['clave']])}" if es else
                                 f": {f'{resn} is ' if mezcla else ''}proposed out ({resn} = no in [ligands]), the "
                                 "system without it"))
        else:
            # los que la vista hace (una línea que el usuario activó): activos, no "commented there". Y los
            # activos que la vista aparta, con por qué (estado_linea)
            sin = sin_hacer or {}
            hechas = [x for x in map(su.linea_enlace, suyos) if x in sin and not sin[x]]
            apartadas = [x for x in map(su.linea_enlace, suyos) if sin.get(x) and sin[x] != NO_EN_BONDS]
            no_hecho = (f"not made now ({', '.join(dict.fromkeys(sin[x] for x in apartadas))})" if apartadas else "")
            if not hechas and not apartadas:
                donde = "commented there"
            elif len(hechas) == len(suyos):
                # con sus líneas: los dos átomos de cada enlace que se dice hecho (la propiedad 7 los mira)
                donde = f"{fuente.y(hechas)} active there and made now"
            elif len(apartadas) == len(suyos):
                donde = f"active there but {no_hecho}"
            else:
                donde = ", ".join([f"{fuente.y(hechas)} active there and made now"] * bool(hechas)
                                  + [f"{fuente.y(apartadas)} active there but {no_hecho}"] * bool(apartadas)
                                  + ["the rest commented"] * (len(hechas) + len(apartadas) < len(suyos)))
            partes.append((f"The {estos} {'joins' if uno else 'join'} {'two' if len(otros) == 1 else 'several'} "
                           "ligands (a glycan" if mezcla else
                           "Two ligands bonded to each other (a glycan" if uno else
                           f"Ligands bonded to each other ({resn} {lig['clave']} to {fuente.y(otros)}: a glycan")
                          + ", or one molecule in several residues): with the parameters of the whole molecule and the "
                          f"{'bond' if uno else 'bonds'} in [bonds] ({donde})"
                          + ("" if en_remove else f", or {resn} = no in [ligands] to build without them"))
    return (f"{resn} {lig['clave']} is covalently bound to {fuente.y(su.texto_enlace(e) for e in enlaces)}: built "
            f"without the {'bonds' if varios else 'bond'}, the minimization pulls them apart. " + ". ".join(partes))


def _disulfuros_covalentes(args, rv):
    """Los disulfuros con una Cys de un sitio metálico y los ligandos unidos covalentemente: sus avisos, los esenciales
    (covalentes_esenciales) y un péptido unido a ellos fuera (_peptidos_unidos)"""
    fte, hom, ss, lista, ligandos = rv.fte, rv.hom, rv.ss, rv.lista, rv.ligandos
    # Un "disulfuro" con una Cys que une un metal o un cluster según UniProt (o la homóloga revisada) o según las
    # estructuras homólogas: puede ser un artefacto del modelo (las Cys de un cluster que falta, juntas). Con una, o
    # con las dos del mismo sitio (un apo oxidado puede tenerlo), se monta lo que hay, con aviso. Con las dos de sitios
    # distintos (B:858 del segundo [4Fe-4S] y B:892 del tercero en un modelo de CutD) es un artefacto de un modelo
    # hecho sin ellos: la propuesta deja su línea de [bonds] comentada (Cys libres)
    de_metal = fuente.cisteinas_de_metales(fte)
    sitios_cys = [set(x["residuos"]) for x in fte.get("sitios") or [] if fuente.ligando_metalico(x["ligando"])]
    if hom:
        homologas.clasificar(hom)  # aquí para saber qué sitios faltan (con chains se vuelve a hacer más abajo)
        for s_h in hom["sitios"]:
            if s_h["estado"] == "falta" and s_h["categoria"] == "metal":
                dadores = homologas.dadores_sitio(s_h)
                sitios_cys.append(dadores)
                for k in dadores:
                    de_metal.setdefault(k, homologas.nombre(s_h["codigo"], "homologous structures"))
    ss_dudosos = [(a, b, d) for a, b, d in ss if a in de_metal or b in de_metal]

    ss_artefacto = [(a, b, d) for a, b, d in ss_dudosos if a in de_metal and b in de_metal
                    and not any(a in x and b in x for x in sitios_cys)]
    for a, b, d in ss_dudosos:
        if (a, b, d) in ss_artefacto:
            texto = (f"{a} and {b} have their SG at {d:.2f} Å (a disulfide by distance), but {a} binds "
                     f"{de_metal[a]} and {b} binds {de_metal[b]}: two different metal sites, so the bond is an "
                     "artifact of a model made without them. Left out (commented in [bonds]): built as free Cys. "
                     "Uncomment its line to build it as in the structure. Adding the clusters (--transplant) turns "
                     "each Cys to its metal")
        else:
            texto = (f"{a} and {b} have their SG at {d:.2f} Å (a disulfide by distance), but "
                     + _unen(a, b, lambda k: de_metal[k], de_metal)
                     + ": it may be an artifact of the model (the Cys of a missing cluster or metal). Built as in "
                     "the structure: comment its line in [bonds] to leave them as free Cys")
        fuente.avisar(fte, "disulfide_metal", texto, a=a, b=b, d=d)
    # Ligandos unidos covalentemente a otro residuo (el nitrilo de 1VSN al SG de la Cys25): antes se montaban sin el
    # enlace (con los parámetros de la molécula libre) y la minimización los separaba. El enlace a una Cys va en
    # [bonds] (CYX), y sus parámetros tienen que ser los de la forma unida (ligandos.plan no hace los del CCD)
    covalentes = su.enlaces_covalentes(lista, ligandos)
    cys_covalentes = {e["otro"]["clave"] for e in covalentes if su.enlace_construible(e)}
    # Un ligando dentro de la cadena, unido al C del residuo de antes y al N del de después (el cromóforo CRO de la GFP
    # de 1EMA, hecho con sus residuos 65-67): antes un aviso por enlace, como si fuera un ligando unido a la proteína
    en_cadena = su.dentro_de_cadena(covalentes)
    _peptidos_unidos(args, rv, covalentes)
    esenciales = covalentes_esenciales(args, rv, covalentes, en_cadena)
    sin_montar = {r["clave"] for gr in su.grupos_sin_montar(covalentes) for r in gr["ligandos"]}
    por_ligando = {}  # un aviso por ligando (por su clave), no por enlace: el hemo de 1HRC, unido a dos Cys
    for e in covalentes:
        por_ligando.setdefault(e["ligando"]["clave"], []).append(e)
    for enlaces in por_ligando.values():
        lig = enlaces[0]["ligando"]
        es = esenciales.get(lig["resn"])
        if lig["clave"] in en_cadena:
            antes, despues = en_cadena[lig["clave"]]["C"]["otro"], en_cadena[lig["clave"]]["N"]["otro"]
            fuente.avisar(fte, "ligand_covalent", f"{lig['resn']} {lig['clave']} is part of the chain, bound to "
                           f"{antes['resn']} {antes['clave']} and {despues['resn']} {despues['clave']} by peptide bonds: a "
                           "residue made from residues of the chain (a chromophore, a modified amino acid). makep cannot "
                           "build a residue of its own inside a chain" + texto_alias_no(lig)
                           + (f". {lig['resn']} has no line in [ligands] and the build does not go on until you "
                              f"decide: {lig['resn']} = no builds the chain capped at {antes['clave']} and "
                              f"{despues['clave']}, without it (the run is not of the whole protein). "
                              f"{texto_via(es['vias'][lig['clave']])}" if es else
                              f": proposed out ([ligands] {lig['resn']} = no) and the chain capped at "
                              f"{antes['clave']} and {despues['clave']}, so the run is not of the whole protein"),
                           clave=lig["clave"], resn=lig["resn"], cadenas=[lig["cadena"]])
            continue
        fuente.avisar(fte, "ligand_covalent", texto_covalente(enlaces, es, sin_montar),
                      clave=lig["clave"], resn=lig["resn"], cadenas=[lig["cadena"]])
    rv.de_metal, rv.ss_dudosos, rv.ss_artefacto, rv.covalentes = de_metal, ss_dudosos, ss_artefacto, covalentes
    rv.cys_covalentes, rv.en_cadena, rv.esenciales = cys_covalentes, en_cadena, esenciales


# La vía para montar un grupo covalente esencial que makep no puede montar (covalentes_esenciales), según el caso
# (via_covalente): siempre un residuo propio hecho a mano fuera de makep. Antes una sola frase para todos, que citaba
# GLYCAM-06 y la GFP en el retinal de 1F88 y el retinal en la GFP de 1EMA, y nada que valiera para un inhibidor.
# Valen para cualquier proteína: ni un residuo, ni un mutante, ni una entrada, ni un artículo de una en particular (el
# "Glu113 in rhodopsin" salía también en la bacteriorrodopsina de 1C3W, y la S65T de 1EMA en otras fluorescentes).
# {it}, {its}, {res}: una o varias moléculas, y los residuos de la proteína a los que se une ("Cys A:145")
VIAS = {
    "retinal": "To keep {it}, the Lys and the retinal go as one residue with published parameters: the Schiff base, "
               "protonated in the dark state with its counterion charged, built by hand outside makep (tleap)",
    "chromophore": "To keep {it}, the chromophore goes as a residue of its own with published parameters, in the "
                   "protonation state you choose (neutral or anionic: which one depends on the protein and the state "
                   "studied), built by hand outside makep (tleap)",
    "inhibitor": "To keep {it}, {its} bonded form has to be parametrized by hand outside makep: a residue of its own "
                 "made from a fragment with the {res} (GAFF2 atom types, RESP or AM1-BCC charges), loaded with tleap",
    "glycan": "To keep {it}, glycans have published parameters (GLYCAM-06, with the residue they are linked to as a "
              "residue of its own), built by hand outside makep (tleap)",
    None: "To keep {it}, {its} bonded form needs a residue of its own with its parameters, built by hand outside "
          "makep (tleap)"}
RETINALES = ("RET",)
# los cromóforos de las proteínas fluorescentes en el CCD (hechos con tres residuos de la cadena)
CROMOFOROS = ("CRO", "CR2", "CRQ", "GYS", "CSY", "CRF", "NRQ", "CH6", "PIA", "CRK", "CR8", "SYG")


def via_covalente(ligandos, con_proteina, en_cadena):
    """El caso de un grupo covalente que no se monta, para decir cómo se haría (VIAS): ("chromophore" | "retinal" |
    "glycan" | "inhibitor" | None, los residuos de la proteína). ligandos: los del grupo. con_proteina: sus enlaces con
    la proteína. Un inhibidor o un acil-enzima: unido a una cadena lateral (la Cys145 de 6LU7, la Ser70 de 1FQG), con
    todos los residuos a los que se une así, en el orden de los enlaces ("His A:57 and Ser A:195", la PPACK en la
    trombina: antes solo el primero)"""
    if any(r["clave"] in en_cadena and r["resn"] in CROMOFOROS for r in ligandos):
        return ("chromophore", None)
    if any(e["ligando"]["resn"] in RETINALES and su.BASE.get(e["otro"]["resn"], e["otro"]["resn"]) == "LYS"
           and e["atomo_otro"] == "NZ" for e in con_proteina):
        return ("retinal", None)
    if any(r["resn"] in SACARIDOS for r in ligandos):
        return ("glycan", None)
    laterales = list(dict.fromkeys(
        f"{su.BASE.get(e['otro']['resn'], e['otro']['resn']).capitalize()} {e['otro']['clave']}"
        for e in con_proteina if e["atomo_otro"] not in ("N", "C", "CA", "O", "OXT")))
    if laterales:
        return ("inhibitor", fuente.y(laterales))
    return (None, None)


def texto_via(via, uno=True):
    """La frase de VIAS de un caso de via_covalente, para una molécula o para varias"""
    return VIAS[via[0]].format(it="it" if uno else "them", its="its" if uno else "their", res=via[1])


def _grupo_de(clave, covalentes):
    """Las claves de los ligandos unidos entre sí (una molécula en varios residuos) con el de esa clave, y él"""
    juntos, pila = {clave}, [clave]
    while pila:
        k = pila.pop()
        for e in covalentes:
            if e["otro"]["tipo"] in ("ligando", "aditivo") and k in (e["ligando"]["clave"], e["otro"]["clave"]):
                for x in (e["ligando"]["clave"], e["otro"]["clave"]):
                    if x not in juntos:
                        juntos.add(x)
                        pila.append(x)
    return juntos


def peptidos_unidos(prot, covalentes, maximo=fuente.PEPTIDO_MAX):
    """Las cadenas de un péptido (hasta maximo residuos, con otra cadena de proteína más larga) que son el centro
    peptídico de una molécula en varios residuos (el N3 de 6LU7, 02J-ALA-VAL-LEU-PJE-010: la cadena C): unidas por
    los dos extremos de su cadena principal (el N de su primer residuo y el C del último) a ligandos, enlaces que el
    build no puede montar, o por uno solo a un ligando (o lo unido a él) que además está unido a otra cadena de
    proteína (el PJE con la Cys145). Con un solo extremo y nada más no: un inhibidor peptídico con un capuchón en el N
    (Cbz, Boc, biotina) es el péptido que se estudia, y se monta sin el capuchón (con ACE). -> {cadena: {"ligandos":
    [esos ligandos], "extremos": "NC", "N" o "C", "ademas": el enlace con otra cadena o None}}"""
    por_cadena = {}
    for r in prot:
        por_cadena.setdefault(r["cadena"], []).append(r["clave"])
    mayor = max([len(v) for v in por_cadena.values()] or [0])
    extremos = {}
    for e in covalentes:
        o = e["otro"]
        ks = por_cadena.get(o["cadena"]) if o["tipo"] == "proteina" else None
        if not ks or len(ks) > maximo or len(ks) >= mayor:
            continue
        if (e["atomo_otro"] == "N" and o["clave"] == ks[0]) or (e["atomo_otro"] == "C" and o["clave"] == ks[-1]):
            ligs = extremos.setdefault(o["cadena"], {}).setdefault(e["atomo_otro"], [])
            if e["ligando"] not in ligs:
                ligs.append(e["ligando"])
    res = {}
    for cadena, x in extremos.items():
        ligs = [r for lado in ("N", "C") for r in x.get(lado, [])]
        suyos = set().union(*[_grupo_de(r["clave"], covalentes) for r in ligs])
        ademas = next((e for e in covalentes if e["ligando"]["clave"] in suyos and e["otro"]["tipo"] == "proteina"
                       and e["otro"]["cadena"] != cadena), None)
        if len(x) == 2 or ademas:
            res[cadena] = {"ligandos": ligs, "extremos": "".join(lado for lado in "NC" if lado in x), "ademas": ademas}
    return res


def _peptidos_unidos(args, rv, covalentes):
    """Un péptido que es el centro de una molécula con ligandos que el build no puede montar (peptidos_unidos) se
    propone fuera con ellos (chains), antes de la protonación: el review calcula sobre las cadenas que propone. Antes
    quedaba dentro, sin ellos, como "a peptide" con caps (la cadena C de 6LU7, en el bolsillo de la Mpro). Con
    --set chains, lo que se dio. Con --again también se propone (review.txt dice la propuesta y system.conf no se
    toca: la protonación va sobre lo que monta). Antes no, y review.txt volvía a la propuesta de antes (caps =
    C:N, C:C con chains = A en system.conf). Deja rv.peptidos_fuera: {cadena: sus ligandos}"""
    fte, lista = rv.fte, rv.lista
    rv.peptidos_fuera = {}
    peptidos = peptidos_unidos(rv.prot, covalentes)
    dadas = dict(par.partition("=")[::2] for par in args.set or [])
    if not peptidos or dadas.get("chains") or dadas.get("cadenas"):
        return
    base = fte["chains"].split(",") if fte.get("chains") else list(dict.fromkeys(r["cadena"] for r in lista))
    quedan = [c for c in base if c not in peptidos]
    if not quedan or len(quedan) == len(base):
        return
    n_de = {}
    for r in rv.prot:
        n_de[r["cadena"]] = n_de.get(r["cadena"], 0) + 1

    def como(x):  # por dónde está unido
        nombres = ", ".join(f"{r['resn']} {r['clave']}" for r in x["ligandos"])
        if x["extremos"] == "NC":
            return f"bound by both ends of its backbone to {nombres}"
        return (f"bound by the {x['extremos']} end of its backbone to {nombres}, bound in turn to "
                f"{x['ademas']['otro']['resn']} {x['ademas']['otro']['clave']}")
    motivo = ". ".join(f"chain {c} is a peptide of {fuente.plural(n_de[c], 'residue')} {como(x)}, which makep cannot "
                       "build: the peptide part of one molecule with them, left out with them"
                       for c, x in peptidos.items() if c in base)
    fte["motivo_chains"] = ". ".join(x for x in (fte.get("motivo_chains") if fte.get("chains") else None, motivo) if x)
    fte["chains"] = ",".join(quedan)
    rv.peptidos_fuera = {c: x["ligandos"] for c, x in peptidos.items() if c in base}


def covalentes_esenciales(args, rv, covalentes, en_cadena):
    """Los grupos unidos covalentemente que el build no puede montar (su.grupos_sin_montar) y que son esenciales
    para lo que se estudia: del foco (el retinal de 1F88, el N3 de 6LU7), unidos a un residuo del foco (con --focus
    A:296, el retinal de la Lys296: antes solo contaba el ligando y se proponía RET = no) o parte de la cadena (el
    cromóforo de la GFP, 1EMA). Antes se proponían fuera ([ligands] X = no) y el build seguía sin ellos: ahora su
    línea de [ligands] va comentada y el build no sigue hasta que se decida (su.errores_sin_decidir, con los mismos
    grupos). En cualquier cadena: un péptido que se propone fuera con ellos (_peptidos_unidos) no lo decide. Con
    --again, solo los que no tienen línea en system.conf (los demás ya se decidieron).
    -> {RES: {"e": el enlace que se dice (de su primera copia), "por_que": 'in the focus...', 'bound to the focus...',
    'part of the chain' o 'one molecule with ...' (también de la primera), "cadena": si es él parte de la cadena,
    "claves": [sus residuos], "vias": {clave: via_covalente de su grupo}, "enlaces": {clave: el enlace que se dice de
    esa copia, visto desde ella} y "motivos": {clave: el por_que de esa copia, o de qué copia lo es si su grupo no es
    esencial} de todos (la copia de otra cadena está unida a otra Cys y es una molécula con otros residuos)}}"""
    # el foco aún sin los metales (rv.foco se calcula en _protonacion): aquí no hacen falta
    foco = set(leer_foco(args.focus, rv.lista)[0] if getattr(args, "focus", "")
               else ligandos_del_foco(rv.ligandos, covalentes, getattr(rv, "fte", None) or {}))
    con_prot = [e for e in covalentes if e["otro"]["tipo"] == "proteina"]

    def suyo(r):  # por qué es esencial ese residuo por sí mismo, o None
        if r["clave"] in en_cadena:
            return "part of the chain"
        if r["clave"] in foco:
            return "in the focus of the review (what is studied)"
        if any(e["ligando"] is r and e["otro"]["clave"] in foco for e in con_prot):
            return "bound to the focus of the review (what is studied)"
        return None
    grupos = su.grupos_sin_montar(covalentes)
    primeros = [next((r for r in gr["ligandos"] if suyo(r)), None) for gr in grupos]
    # los unidos por un péptido que se propone fuera con ellos son una molécula (el 02J y el PJE del N3 de 6LU7, con
    # la cadena C en medio): si un grupo es esencial, el otro también (con --focus A:145, el 02J)
    for ligs in (getattr(rv, "peptidos_fuera", None) or {}).values():
        suyos = [i for i, gr in enumerate(grupos) if any(r in gr["ligandos"] for r in ligs)]
        dado = next((primeros[i] for i in suyos if primeros[i] is not None), None)
        for i in suyos:
            primeros[i] = primeros[i] or dado
    # los que el build no pide decidir (su.grupos_que_deciden, con el remove y las cadenas de --set, los de la propuesta
    # o, con --again, los de system.conf) ya están decididos: los que remove deja fuera enteros, y la copia de una
    # cadena que no se monta si la que se decide está en remove (1F88 con remove = A:977 y chains = A: el RET B:978).
    # Antes su línea decía que sin decidir no seguía, y seguía. Un nombre que aún se decide conserva todas sus copias.
    # Con --again, rv.monta. En un primer review la propuesta aún no está (sale en _propuesta): una selección previa
    # con lo que se sabe ya (--set y las cadenas de la fuente)
    if rv.again:
        c_build = rv.monta.conf
    else:
        dadas = dict(par.partition("=")[::2] for par in getattr(args, "set", None) or [])
        c_build = {"general": {"remove": dadas.get("remove"), "chains": dadas.get("chains") or dadas.get("cadenas")
                               or (getattr(rv, "fte", None) or {}).get("chains") or "all"}, "ligands": {}}
    por_decidir = {n for _, sin in su.grupos_que_deciden(c_build, covalentes, grupos) for n in sin}
    primeros = [x if not su.grupo_quitado(c_build, gr) and any(
        r["resn"] in por_decidir or r["resn"] in c_build["ligands"] for r in gr["ligandos"]) else None
        for gr, x in zip(grupos, primeros)]
    res, vias_de, enlaces_de, motivos = {}, {}, {}, {}
    for gr, primero in zip(grupos, primeros):
        claves = [r["clave"] for r in gr["ligandos"]]
        via = via_covalente(gr["ligandos"], [e for e in con_prot if e["ligando"]["clave"] in claves], en_cadena)
        vias_de.update(dict.fromkeys(claves, via))
        if primero is None:
            continue
        for r in gr["ligandos"]:
            # el enlace que se dice: uno suyo con la proteína (antes el del foco, y el de una cadena lateral antes que
            # el de la cadena principal: el PJE de 6LU7 es un inhibidor covalente por la Cys145, no por la Leu C:4)
            # o, si no tiene, el que lo une al grupo
            suyos = sorted((x for x in con_prot if x["ligando"] is r),
                           key=lambda x: (x["otro"]["clave"] not in foco, x["atomo_otro"] in ("N", "C")))
            e = suyos[0] if suyos else next(
                x for x in covalentes if (x["ligando"] is r and x["otro"]["clave"] in claves)
                or (x["otro"] is r and x["ligando"]["clave"] in claves))
            enlaces_de[r["clave"]] = e if e["ligando"] is r else dict(
                e, ligando=r, atomo=e["atomo_otro"], otro=e["ligando"], atomo_otro=e["atomo"])
            # el de cada copia (antes el de la primera: "NAG D:1 (one molecule with FUC C:3 ...", de otro glicano)
            motivos[r["clave"]] = (suyo(r) or
                                   f"one molecule with {primero['resn']} {primero['clave']}, {suyo(primero)}")
            if r["resn"] in res:
                res[r["resn"]]["claves"].append(r["clave"])
                continue
            if rv.again and r["resn"] in rv.monta.ligands:
                continue
            res[r["resn"]] = {"e": e, "cadena": r["clave"] in en_cadena, "claves": [r["clave"]], "vias": vias_de,
                              "enlaces": enlaces_de, "motivos": motivos, "por_que": motivos[r["clave"]]}
    # una copia de un grupo que no es esencial (con --focus D:3, el otro glicano) no tiene línea por la que sí lo es
    for r in (r for gr, primero in zip(grupos, primeros) if primero is None for r in gr["ligandos"]):
        if r["resn"] in res:
            d = res[r["resn"]]
            motivos[r["clave"]] = f"a copy of {r['resn']} {d['claves'][0]}, {d['por_que']}"
    # y la vía del que tiene una (la del inhibidor, por la Cys145), por clave: la de cada copia es la suya (el 02J de
    # la cadena D, por la Cys145 de la B)
    for ligs in (getattr(rv, "peptidos_fuera", None) or {}).values():
        suyas = [vias_de[r["clave"]] for r in ligs if r["resn"] in res and vias_de[r["clave"]][0]]
        for r in ligs:
            if suyas and not vias_de[r["clave"]][0]:
                vias_de[r["clave"]] = suyas[0]
    return res


def carboxilatos_alcalinos(sitios, estados):
    """Los Asp y Glu que unen un Na+ o un K+ por un O del carboxilato: {clave: (estado cargado, texto, cambiado)}. Se
    proponen cargados con su nota (un carboxilato que une un catión lo está, y el pKa de PROPKA no ve el
    ion: el D52 del sitio del Na+ de 4EIY). cambiado: el pKa daba el protonado"""
    por_res = {}
    for st in sitios:
        if not st["alcalino"]:
            continue
        for _, clave, resn, atomo, _, tipo in st["enlaces"]:
            base = su.BASE.get(resn, resn)
            if tipo == "proteina" and clave in estados and base in su.GIROS_CARBOXILO \
                    and atomo in su.GIROS_CARBOXILO[base][0]:
                por_res.setdefault(clave, {}).setdefault(f"{st['resn']} {st['clave']}", set()).add(atomo)
    res = {}
    for clave, por_ion in por_res.items():
        cargado = su.CARGA_ESTADOS[estados[clave]["base"]][1]
        texto = "binds " + " and ".join(f"{ion} by {' '.join(sorted(ats))}" for ion, ats in sorted(por_ion.items()))
        res[clave] = (cargado, texto, estados[clave]["estado"] != cargado)
    return res


def igualar_copias(prot_estados, lista, comun, bolsillo, fuera, ph):
    """
    Las copias de la misma proteína (comun: su.copias_por_secuencia, {clave: (grupo, número)}, también con otra
    numeración) con el mismo entorno (bolsillo: {clave: ['RES A:201', ...]}) toman el estado de carga de su pKa medio (prot_estados de protonar, que se cambia aquí). Sin los de
    fuera (unidos a un metal, cadenas laterales que no están, Cys unidas a un ligando) ni los CYX. Antes cada copia
    tomaba el de su pKa y salían tetrámeros asimétricos por el ruido de PROPKA (1N7G A:94 ASH y B:94 ASP). Dos copias
    que se tocan (sus átomos titulables a menos de COPIAS_JUNTAS) no: son un par acoplado (la díada Asp25/Asp25' de la
    proteasa del VIH, 1HSG, pKa 9,1 y 5,1: con la media, 7,1, salían las dos protonadas). -> (copias {clave: (pKa
    medio, pKa medio con ligandos, [pKa de cada copia])}, acopladas {clave}). Solo las que se tocan quedan acopladas:
    las demás copias del grupo se promedian entre ellas (antes, un par A-B que se tocaba dejaba sin promediar también
    a C y D, a 100 Å, y D podía cambiar de estado). Lo usan el review y la protonación sobre el
    modelo del build (protonacion_modelo)
    """
    def entorno_de(k):
        return frozenset(x.split()[0] for x in bolsillo.get(k, []))
    juntas = {}
    for clave, d in prot_estados.items():
        if d["base"] not in su.CARGA_ESTADOS or clave in fuera or d["estado"] == "CYX" or d["pka"] is None:
            continue
        # con el residuo: una copia mutada (Asp en una, Glu en otra) no se promedia con las demás
        juntas.setdefault((comun.get(clave, clave), d["base"], entorno_de(clave)), []).append(clave)
    copias = {}
    res_de = {r["clave"]: r for r in lista}

    def titulables(k):  # los átomos que llevan la carga o el H que se pone y se quita
        return [a for a in (res_de.get(k) or {}).get("atomos", []) if a["nombre"] in ATOMOS_TITULABLES]

    def se_tocan(ks):
        """Las de ks con algún átomo titulable a menos de COPIAS_JUNTAS de otra de ks"""
        lados = [titulables(k) for k in ks]
        res = set()
        for i in range(len(lados)):
            for j in range(i + 1, len(lados)):
                if any(math.sqrt((p["x"] - q["x"]) ** 2 + (p["y"] - q["y"]) ** 2 + (p["z"] - q["z"]) ** 2)
                       < COPIAS_JUNTAS for p in lados[i] for q in lados[j]):
                    res.update((ks[i], ks[j]))
        return res
    acopladas = set()
    for claves in juntas.values():
        if len(claves) < 2:
            continue
        tocan = se_tocan(claves)
        acopladas.update(tocan)
        claves = [k for k in claves if k not in tocan]
        if len(claves) < 2:
            continue
        pkas = [prot_estados[k]["pka"] for k in claves]
        media = sum(pkas) / len(pkas)
        lig = [prot_estados[k]["pka_ligando"] for k in claves if prot_estados[k]["pka_ligando"] is not None]
        for k in claves:
            prot_estados[k]["estado"] = su.estado_carga(prot_estados[k]["base"], media > ph, prot_estados[k]["estado"])
            copias[k] = (media, sum(lig) / len(lig) if lig else None, pkas)
    return copias, acopladas


# Un residuo del bolsillo de un ligando que se monta toma el estado de su pKa
# con ligandos (PROPKA con ellos), no el de sin ligandos, que queda en el comentario. La Lys35 de 7BW1 se proponía LYN
# con pKa 6,8 cuando con el NADP a 2,85 Å de su NZ es 10,6. No en un cluster Fe-S, un cofactor con metal o un sitio
# que se propone enlazado (MCPB.py) ni a su alrededor: PROPKA no sabe de esos metales (3CB8 A:79 junto al SF4)
REGLA_PKA = "ligandos_bolsillo"  # review.json "regla_pka": el build compara con la regla con que se hizo el review
BOLSILLO = 5.0                   # Å de un ligando: su bolsillo


def residuos_por_ligandos(lista_m, prot_estados, fuera, no_montados=()):
    """Las claves de los titulables (los de dos estados de carga, su.CARGA_ESTADOS) cuyo estado sale del pKa con
    ligandos: a menos de BOLSILLO de un ligando sin metal de lista_m (lo que se monta; no_montados: los nombres de los
    que no entran), con pKa con y sin ligandos, que no están en fuera (unidos a un metal, cadenas laterales que no
    están, Cys de un enlace, mutados) ni a menos de BOLSILLO de un cluster, un cofactor con metal o un metal que se
    propone enlazado"""
    junto_a_metal = set()
    for st in su.sitios_metal(lista_m):
        if st["tipo"] in ("cluster", "cofactor") or propuesta_metal(st)[0] == "mcpb":
            junto_a_metal.update(r["clave"] for r in su.cercanos(lista_m, st["residuo"], BOLSILLO))
    res = set()
    for lig in lista_m:
        if lig["tipo"] != "ligando" or lig["resn"] in no_montados or su.metales_de(lig):
            continue
        for r in su.cercanos(lista_m, lig, BOLSILLO):
            d = prot_estados.get(r["clave"])
            if d and d["base"] in su.CARGA_ESTADOS and d["pka"] is not None and d["pka_ligando"] is not None \
                    and d["estado"] != "CYX" and r["clave"] not in fuera and r["clave"] not in junto_a_metal:
                res.add(r["clave"])
    return res


def misma_regla_copias(por_ligandos, copias):
    """por_ligandos sin las copias igualadas (igualar_copias: las de un mismo pKa medio) que no están todas: las copias
    con el mismo entorno toman un estado, con una regla (una junto a un metal enlazado y las otras no: ninguna)"""
    grupos = {}
    for clave, (_, _, pkas) in copias.items():
        grupos.setdefault(id(pkas), set()).add(clave)
    fuera = set()
    for claves in grupos.values():
        if claves & por_ligandos and not claves <= por_ligandos:
            fuera |= claves
    return por_ligandos - fuera


def estados_con_ligandos(prot_estados, copias, por_ligandos, ph):
    """Pone a los residuos de por_ligandos (residuos_por_ligandos) el estado de su pKa con ligandos (el medio de sus
    copias si las tiene, igualar_copias). Una His neutra conserva su tautómero. -> las claves a las que les cambia"""
    cambian = set()
    for clave in sorted(por_ligandos):
        d = prot_estados[clave]
        pka_lig = copias[clave][1] if clave in copias else d["pka_ligando"]
        if pka_lig is None:
            continue
        nuevo = su.estado_carga(d["base"], pka_lig > ph, d["estado"])
        if nuevo != d["estado"]:
            cambian.add(clave)
            d["estado"] = nuevo
    return cambian


def pka_con_ligando(pka, pka_lig, cambia_lig):
    """(¿se da el pKa con ligandos junto al de sin ellos?, con cuántos decimales los dos): si se distinguen con un
    decimal, o si están a cada lado del pH (cambia_lig), y entonces con dos decimales si redondean igual (7,04 y 6,96
    a pH 7). Antes el de con ligandos no salía, y la portada decía "H:57 HID  with ligands (HIP 7.0 without)", sin el
    número"""
    distintos = pka_lig is not None and (pka is None or abs(pka_lig - pka) >= 0.05
                                         and f"{pka_lig:.1f}" != f"{pka:.1f}")
    return bool(distintos or cambia_lig), 2 if cambia_lig and not distintos else 1


def por_ligandos_del_build(revision, montados, estados, fuera, copias, ph):
    """En el build (protonacion_modelo): los residuos que toman su estado del pKa con ligandos, con ese estado ya
    puesto en estados, si el review de la propuesta se hizo con esa regla (review.json "regla_pka"). Con un review de
    antes, ninguno: se compara con el pKa sin ligandos, como entonces (un proyecto de antes no cambia ni se para)"""
    if revision.get("regla_pka") != REGLA_PKA:
        return set()
    por_ligandos = misma_regla_copias(residuos_por_ligandos(montados, estados, fuera), copias)
    estados_con_ligandos(estados, copias, por_ligandos, ph)
    return por_ligandos


def cadenas_propuestas(args, fte):
    """Las cadenas que monta la propuesta del review: las de --set chains=... o, si no, las que propone el ensamblaje
    (fte["chains"]). None: todas"""
    dadas = dict(par.partition("=")[::2] for par in args.set or [])
    cadenas_conf = dadas.get("chains") or dadas.get("cadenas") or fte.get("chains") or "all"
    return None if cadenas_conf == "all" else {x.strip() for x in cadenas_conf.split(",")}


def papeles_ligandos(lista, carpeta, unidos=None):
    """{(clave, átomo): papel en un puente de H ('D', 'A', 'DA' o None)} de los N y O de los ligandos de lista, por
    los H con que se montan (tautomeros.papel_ligando): los suyos si la pose los trae y se monta con ellos (la misma decisión
    que ligandos.plan: la primera copia tiene H y desde_estructura la acepta; una pose con solo los H polares se monta
    del CCD) o, si no, los de su CCD con la receta de ligandos.protonar (lo que hace makep system params: los grupos a
    pH ~7, y los átomos unidos a un metal, unidos: su.unidos_a_metal). carpeta: donde está 00_source/ccd (su.ruta_ccd).
    Un ligando sin CCD, con átomos que su CCD no tiene (otra molécula con ese código) o que no se lee, sin entrada: sus
    N y O quedan como 'DA' (no se sabe), como antes. Antes todos lo eran: el carbonilo O1 de la finasterida de 7BW1,
    sin H, "daba" a la Glu57"""
    res, moleculas, con_sus_h = {}, {}, {}
    for r in lista:
        if r["tipo"] != "ligando":
            continue
        try:
            pes = [a for a in r["atomos"] if (a.get("elemento") or "").upper() not in ("H", "D")]
            hs = [a for a in r["atomos"] if (a.get("elemento") or "").upper() in ("H", "D")]
            if r["resn"] not in con_sus_h:  # como ligandos.plan: por la primera copia
                con_sus_h[r["resn"]] = False
                if hs:
                    try:
                        ligandos_mod.desde_estructura(r)
                        con_sus_h[r["resn"]] = True
                    except ValueError:
                        pass
            if hs and con_sus_h[r["resn"]]:  # con sus propios H: los de cada N/O, y sus vecinos pesados por distancia
                _, vec = ligandos_mod.enlazados_por_distancia(pes)
                for i, a in enumerate(pes):
                    if (a.get("elemento") or "").upper() not in ("N", "O"):
                        continue
                    n_h = sum(1 for h in hs if su.distancia(a, h) < 1.25)
                    n = n_h + len(vec[i])
                    # (no se sabe si un N de tres vecinos es plano: con H, da y quizá acepta; sin H, como antes)
                    res[(r["clave"], a["nombre"])] = (
                        "DA" if (a["elemento"].upper() == "N" and n == 3)
                        else tautomeros.papel_ligando(a["elemento"].upper(), n_h, n, False))
                continue
            if r["resn"] not in moleculas:
                ruta = su.ruta_ccd(r["resn"], carpeta)
                moleculas[r["resn"]] = ligandos_mod.molecula(ruta) if ruta and os.path.isfile(ruta) else None
            base = moleculas[r["resn"]]
            if not base or any(a["nombre"] not in base["atomos"] for a in pes):
                continue
            mol = ligandos_mod.recortar(base, {a["nombre"] for a in pes})
            de_metal = (unidos or {}).get(r["clave"], ())
            receta = ligandos_mod.protonar(mol, metal=de_metal if isinstance(de_metal, dict) else list(de_metal))
            quitar = set(receta["quitar"])
            sp2 = {n for a, b, orden, aromatico in mol["enlaces"] if orden >= 2 or aromatico for n in (a, b)}
            for a in pes:
                n = a["nombre"]
                el = mol["atomos"][n]["elemento"]
                if el not in ("N", "O") or n not in mol["vecinos"]:
                    continue
                vecinos = [v for v in mol["vecinos"][n] if v not in quitar]
                n_h = sum(1 for v in vecinos if ligandos_mod._es_h(mol, v)) + receta["poner"].count(n)
                pesados = [v for v in vecinos if not ligandos_mod._es_h(mol, v)]
                plano = n in sp2 or any(v in sp2 for v in pesados)
                res[(r["clave"], n)] = tautomeros.papel_ligando(el, n_h, len(pesados) + n_h, plano)
        except Exception as e:  # la receta de un ligando raro no para el review: sus N y O, como antes
            print(f"  note: the H of {r['resn']} {r['clave']} could not be worked out for the H bonds ({e})")
            res = {k: v for k, v in res.items() if k[0] != r["clave"]}
    return res


# Un carboxilato pegado a un aceptor sin H (tautomeros.carboxilatos_sin_h), en [protonation] y en la portada
TEXTO_SIN_H = "{atomo} is {d:.2f} A from {otro}, which has no H"
# Solo se marca dudoso (el "?" de la portada) con un pKa de al menos esto o frente a un ligando u otro carboxilato:
# frente al O del esqueleto y con un pKa bajo se queda en una nota del comentario (decisión del usuario, 14/11/2026:
# el aviso salía en muchas estructuras por un O del esqueleto)
PKA_SIN_H_DUDOSO = 5.0


def protonacion_puesta(again):
    """{clave: estado} de [protonation] que el usuario puso a mano (makep system review --again: lo que su system.conf
    cambia de la propuesta del review anterior, su.decisiones). Sin --again, nada. Antes se tomaban todas las líneas
    de [protonation], también las que escribió el review: un ASH que el review ya no propone (su ligando ahora
    fuera) seguía decidiendo su [flips], y el build lo rechazaba (af_pfla_transplant con SAM = no)"""
    if not again:
        return {}
    return {d["clave"]: d["montado"] for d in su.decisiones(again.revision.get("propuesta"), again.base) or []
            if d["seccion"] == "protonation" and d["montado"]}


def carboxilo_con_h(puesto, propuesto):
    """ASH o GLH si el carboxilo de un Asp/Glu lleva H (hay que decidir en cuál de sus O): el estado puesto a mano si
    lo hay (protonacion_puesta) y, si no, el que propone el review ahora. None si es un carboxilato"""
    estado = puesto or propuesto
    return estado if estado in tautomeros.CON_H_CARBOXILO else None


def marca_sin_h(aviso, pka, base):
    """Lo que el aviso de un carboxilato (carboxilatos_sin_h, o None) pone en la fila de su residuo: {"motivo": el
    de su comentario en [protonation], "dudoso": si lo marca (sin_h_dudoso), "portada": el texto con que la portada
    lo nombra ('' si es solo una nota)}. pka: el del que sale su estado. base: ASP o GLU"""
    if not aviso:
        return {"motivo": "", "dudoso": False, "portada": ""}
    texto = TEXTO_SIN_H.format(**aviso)
    dudoso = sin_h_dudoso(aviso, pka)
    return {"motivo": f"{texto}: one of the two has an H that the pKa does not see, it may be "
                      f"{'ASH' if base == 'ASP' else 'GLH'}", "dudoso": dudoso, "portada": texto if dudoso else ""}


def extremos_c_libres(args, rv, lista_m):
    """Las claves de los residuos que acaban una cadena (o un tramo) de lo que se monta (lista_m) sin un cap: su O
    del esqueleto es de un carboxilato, como su OXT (carboxilatos_sin_h). Los caps: los de system.conf con --again,
    los de --set caps= o, si no, los que propondrá el review (los huecos y los extremos que no son los de la
    proteína, _propuesta). Corre en _protonacion: en un primer review, antes de que la propuesta (rv.monta) esté, y
    los caps son una selección previa. Con --again, rv.again.base es rv.monta.conf"""
    if rv.again:
        caps = rv.again.base["general"].get("caps")
    else:
        dadas = dict(par.partition("=")[::2] for par in getattr(args, "set", None) or [])
        caps = dadas.get("caps")
        if caps is None:
            caps = ", ".join(["gaps"] + [f"{cad}:C" for cad, ext in ((rv.fte or {}).get("extremos") or {}).items()
                                         if (ext.get("C") or {}).get("artificial")])
    try:
        c = {"general": {"chains": "all", "remove": "", "caps": caps or "no"}, "ligands": {}}
        return {r["clave"] for r, lado, _ in su.extremos_sin_cap(c, lista_m) if lado == "C"}
    except (ValueError, KeyError, TypeError):
        return set()


def sin_h_dudoso(aviso, pka):
    """¿Marca dudoso al residuo el aviso de su carboxilato (carboxilatos_sin_h)? pka = el del que sale su estado"""
    return aviso["de"] in ("ligando", "carboxilato") or (pka is not None and pka >= PKA_SIN_H_DUDOSO)


def aditivos_como_ligandos(montados):
    """Los residuos que se montan con sus aditivos como ligandos (copias: la lista no se toca): un aditivo que entra
    ([ligands] X = yes) cuenta como un ligando más en los bolsillos, en PROPKA con ligandos y en los tautómeros, en
    review --again (modelo_conf) y en el build (protonacion_modelo), como el OLC que el review lee como ligando"""
    return [dict(r, tipo="ligando") if r["tipo"] == "aditivo" else r for r in montados]


def modelo_conf(lista, c):
    """Lo que monta la configuración c, para la protonación de makep system review --again: la proteína, los ligandos y
    los iones que entran (su.en_sistema: chains, remove, [ligands], crystal_ions), las aguas del cristal de las cadenas
    que se montan (todas: con ellas se deciden los tautómeros, como en el primer review) y cada residuo de [mutations]
    con su nombre nuevo y los átomos que conserva (su.atomos_mutados: pdb2pqr pone el resto con su plantilla).
    -> (lista, {clave: nombre de [mutations]} de los mutados que se montan)"""
    g = c["general"]
    cadenas = None if g.get("chains", "all") == "all" else {x.strip() for x in g["chains"].split(",")}
    objetivos = {k: su.objetivo_mutacion(v) for k, v in (c.get("mutations") or {}).items()}
    res, mutados = [], {}
    for r in lista:
        if r["tipo"] == "agua":
            if cadenas is None or r["cadena"] in cadenas:
                res.append(r)
            continue
        if not su.en_sistema(c, r):
            continue
        obj = objetivos.get(r["clave"]) if r["tipo"] == "proteina" else None
        r = aditivos_como_ligandos([r])[0]  # un aditivo que se monta ([ligands] X = yes) es un ligando más
        if obj:
            r = dict(r, resn=obj[1], atomos=[dict(a, resn=obj[1]) if "resn" in a else a
                                             for a in su.atomos_mutados(r, obj[1])])
            mutados[r["clave"]] = obj[0]
        res.append(r)
    return res, mutados


def metales_quitados(args, rv):
    """Las claves de los metales y clusters que el remove de --set deja fuera (vacío con --again: modelo_conf ya los
    quita de lo que se monta)"""
    if rv.again:
        return set()
    g = {"remove": dict(par.partition("=")[::2] for par in args.set or []).get("remove")}
    return {r["clave"] for r in rv.lista if r["tipo"] != "proteina" and su.metales_de(r) and su.en_remove(g, r)}


def _protonacion(args, rv):
    """Protonación (pdb2pqr/PROPKA), bolsillos, lo que coordina cada metal y las líneas de [protonation]"""
    lista, ph, tmp, ligandos, faltan, ss = rv.lista, rv.ph, rv.tmp, rv.ligandos, rv.faltan, rv.ss
    ss_artefacto, cys_covalentes, margen = rv.ss_artefacto, rv.cys_covalentes, rv.margen
    # los metales que no deciden nada: los de la cristalización y los que --set remove deja fuera (con --again ya no
    # están en lista_m)
    de_cristal, quitados = {st["clave"] for st in rv.cristalizacion}, metales_quitados(args, rv)
    # la protonación, los bolsillos, la media de las copias, los tautómeros y los giros, sobre las cadenas que monta la
    # propuesta: con todo el cristal, en la cruzaína de 2OZ2 con chains = A el Asp161 salía dudoso por el inhibidor de
    # la copia C, y en 1T6U A:44 LYN por la media con las 11 copias que no se montan
    if rv.again:  # makep system review --again: sobre lo que monta system.conf (rv.monta), con sus mutaciones
        lista_m, mutados = modelo_conf(lista, rv.monta.conf)
        montadas = rv.monta.elegidas
        ligandos_m = [r for r in lista_m if r["tipo"] == "ligando"]
    else:
        # un primer review: la propuesta (rv.monta) sale en _propuesta, después. Una selección previa con las cadenas
        # que propondrá y lo que sabe ya que deja fuera (fuera_de_la_propuesta)
        montadas, mutados = cadenas_propuestas(args, rv.fte), {}
        # sin los ligandos e iones que la propuesta deja fuera (fuera_de_la_propuesta): ni PROPKA con ligandos ni los
        # bolsillos los cuentan, como en el build
        rv.fuera_propuesta = fuera_de_la_propuesta(args, rv, montadas, su.unidos_a_metal(
            [r for r in lista if r["clave"] not in de_cristal | quitados]))
        lista_m = [r for r in lista if (montadas is None or r["cadena"] in montadas)
                   and r["clave"] not in rv.fuera_propuesta]
        ligandos_m = [r for r in ligandos if (montadas is None or r["cadena"] in montadas)
                      and r["clave"] not in rv.fuera_propuesta]
    en_modelo = {r["clave"] for r in lista_m}
    prot_estados, avisos = protonar(lista_m, args.protonation, ph, tmp)

    # Bolsillos: residuos a menos de 5 Å de cada ligando (para marcar lo que más importa revisar)
    bolsillo = {}
    for lig in ligandos_m:
        for r in su.cercanos(lista_m, lig, 5.0):
            bolsillo.setdefault(r["clave"], []).append(f"{lig['resn']} {lig['clave']}")
    # Sitios metálicos: lo que coordina cada metal o cluster, el modelo que se propone ([metals]) y el estado de los
    # residuos que lo coordinan (la Cys sin el H del SG, la His con el H en el otro N, la amina de un ligando neutra)
    # (con --again, solo los metales que se montan: con crystal_ions = no, una Cys de un Zn que no entra no es CYM)
    con_todos = [r for r in (lista_m if rv.again else lista) if r["clave"] not in de_cristal]
    # sitios_dentro: los que deciden (la coordinación, la protonación, las cargas de los ligandos y el foco). sitios:
    # también los que --set remove deja fuera, que review.txt y la línea comentada de [metals] dicen como referencia.
    # Antes decidían: 3CB8 con remove = A:500 daba la SAM con carga 0 (params la hacía +1) y las Cys del SF4 CYM, y
    # 1SPD sin sus Zn, la His63 puente HIE con su HE2 encima del Cu (el build paraba)
    lista_metal = [r for r in con_todos if r["clave"] not in quitados]
    sitios_dentro = su.sitios_metal(lista_metal)
    unidos = su.unidos_a_metal(lista_metal)
    sitios = sitios_dentro
    if quitados:
        orden = {r["clave"]: i for i, r in enumerate(lista)}
        sitios = sorted(sitios_dentro + [st for st in su.sitios_metal(con_todos) if st["clave"] in quitados],
                        key=lambda st: orden[st["clave"]])
    coordina = {}  # clave -> (estado, texto)
    giros_metal = {}  # clave -> (resn, por qué): una amida unida a un metal por su N se gira (la une su O)
    # lo que une cada residuo a todos los sitios (antes sitio a sitio y ganaba el último: la His63 de 1SPD, que une el
    # Zn por ND1 y el Cu por NE2, salía HIE con su HE2 encima del Cu)
    por_res = {}  # (clave, resn) -> {sitio: {átomo: (metal, distancia)}}
    for st in sitios_dentro:
        if st["alcalino"]:
            continue
        for m, clave, resn, atomo, d, tipo in st["enlaces"]:
            if tipo == "proteina":
                por_res.setdefault((clave, resn), {}).setdefault(id(st), (st, {}))[1][atomo] = (m, d)
    for (clave, resn), de_sitio in por_res.items():
        atomos = {at for _, ats in de_sitio.values() for at in ats}
        texto = "binds " + " and ".join(f"{st['resn']} {st['clave']} by {' '.join(sorted(ats))}"
                                        for st, ats in de_sitio.values())
        uniones = {at: (st, m, d) for st, ats in de_sitio.values() for at, (m, d) in ats.items()}
        if su.BASE.get(resn, resn) == "HIS" and {"ND1", "NE2"} <= atomos and uniones["ND1"][0] is not uniones["NE2"][0]:
            # un imidazolato puente entre dos sitios (sin H en ningún N): Amber no tiene ese residuo. El H, en el N del
            # otro metal si uno es un Zn (el que se queda: en la SOD1 reducida se rompe el enlace con el Cu y la His63
            # queda HIE) y, si no, en el del metal más lejano. Antes siempre por la distancia, y 1SPD salía HIE en la
            # cadena A y HID en la B por 0,1 Å. Con los dos N en el mismo cluster es una His mal puesta (lo dicen sus
            # distancias raras)
            con_h = max(("ND1", "NE2"), key=lambda at: (uniones[at][1].upper() != "ZN", uniones[at][2]))
            estado = "HID" if con_h == "ND1" else "HIE"
            st_h, m_h, _ = uniones[con_h]
            def de(at):
                st, m, d = uniones[at]
                return (f"{st['resn']} {st['clave']}" if m == st["resn"] else f"{m} of {st['resn']} {st['clave']}") \
                    + f" by {at} {d:.2f} Å"
            aviso = (f"{resn} {clave} bridges two metals (" + " and ".join(de(at) for at in ("ND1", "NE2"))
                     + f"): an imidazolate with no H on either N, and Amber has no residue for it. As {estado} its H on "
                     f"{con_h} sits on the {m_h}: give it a residue of your own, or build one of the metals only")
            coordina[clave] = (estado, texto + " (a bridging imidazolate: see METALS)")
            for st, _ in de_sitio.values():
                st.setdefault("puentes", []).append(aviso)
            continue
        # Un dador que la química no da: el N de una amida (un metal une su O: la amida está girada en el modelo, el
        # mapa no distingue O de N; 1F88) y el N de una Arg (unida a un metal pierde un H y queda neutra, y Amber no
        # tiene una Arg neutra: la Arg260 de BioB en su [2Fe-2S], 1R30). Antes se tomaban como cualquier dador
        base = su.BASE.get(resn, resn)
        amida = {"ASN": ("ND2", "OD1"), "GLN": ("NE2", "OE1")}.get(base)
        if amida and amida[0] in atomos and amida[1] not in atomos:
            st_, m_, d_ = uniones[amida[0]]
            giros_metal[clave] = (resn, [f"{amida[0]} {d_:.2f} Å from {m_}: a metal binds the O of an amide, not its N"])
            st_.setdefault("dadores_raros", []).append((
                f"{resn} {clave} by its amide N: flipped in [flips]",
                f"{resn} {clave} binds {m_} by its amide N {amida[0]} ({d_:.2f} Å): a metal binds the O of an amide, "
                f"so the amide is flipped in [flips] (O and N swapped: the map does not tell them apart)"))
        if base == "ARG" and atomos & {"NE", "NH1", "NH2"}:
            for st_, ats in de_sitio.values():
                st_.setdefault("dadores_raros", []).append((
                    f"{resn} {clave} by {' '.join(sorted(ats))}: built as ARG (+1)",
                    f"{resn} {clave} binds {st_['resn']} {st_['clave']} by {' '.join(sorted(ats))}: an Arg that binds "
                    "a metal gives it a lone pair, so it has lost an H and is neutral, and Amber has no neutral Arg. It "
                    "is built as ARG (+1): check the charge of the site, or give it a residue of your own"))
        debe = su.estado_coordinado(resn, atomos)
        if debe:
            coordina[clave] = (debe, texto)

    # Cadenas laterales que no están en el modelo (cryo-EM, densidad débil): pdb2pqr las reconstruye con su plantilla
    # para PROPKA y el pKa de esa geometría no significa nada (en 9MQY salían ASH y GLH de cadenas inventadas).
    # Estado estándar (HIE las His), y lo que habría dicho PROPKA, en review.txt
    reconstruidos = {}
    for clave, d in prot_estados.items():
        if [x for x in faltan.get(clave, []) if x not in ("N", "CA", "C", "O")]:
            reconstruidos[clave] = (d["estado"], d["pka_ligando"] if d["pka_ligando"] is not None else d["pka"])
            d["estado"] = su.ESTADOS[d["base"]][0]
    # --again: un residuo de [mutations] lleva la cadena lateral de la plantilla de pdb2pqr y su pKa no dice nada: el
    # estado que nombra la mutación (HID) o el estándar
    for clave, nombre in mutados.items():
        d = prot_estados.get(clave)
        if d:
            reconstruidos.pop(clave, None)
            d["estado"] = nombre if nombre in su.ESTADOS[d["base"]] else su.ESTADOS[d["base"]][0]

    # Un CYX del PDB sin otro SG a menos de 2,5 Å (un sistema de antes, una Cys que el trasplante giró hacia un metal)
    # es una Cys libre: como CYX sin [bonds], tleap dejaría el S sin enlace
    en_ss = {k for a, b, d in ss if (a, b, d) not in ss_artefacto for k in (a, b)}
    for clave, d in prot_estados.items():
        if d["estado"] == "CYX" and clave not in en_ss:
            d["estado"] = "CYS"
        elif d["base"] == "CYS" and clave in en_ss:  # un disulfuro de la cabecera o de las otras copias (> 2,5 Å)
            d["estado"] = "CYX"
    for clave, (estado, _) in coordina.items():
        if clave in prot_estados:
            prot_estados[clave]["estado"] = estado
            reconstruidos.pop(clave, None)

    # Copias de la misma proteína (homo-oligómeros): el mismo estado de carga en todas, el de su pKa medio, salvo que su
    # entorno sea otro (un ligando en el bolsillo de unas y no de otras). Antes cada copia tomaba el de su pKa y salían
    # tetrámeros asimétricos por el ruido de PROPKA (1N7G A:94 ASH y B:94 ASP)
    grupos = su.grupos_de_cadenas(lista)
    comun = su.copias_por_secuencia(lista_m)  # lo que se monta, como en el build (protonacion_modelo)
    fuera_pka = set(coordina) | set(reconstruidos) | set(cys_covalentes) | set(mutados)
    copias, acopladas = igualar_copias(prot_estados, lista, comun, bolsillo, fuera_pka, ph)
    rv.acopladas = acopladas  # (el par acoplado en el fork)
    # el bolsillo de un ligando que se monta: el estado del pKa con ligandos. Los esenciales que el build no
    # puede montar no entran
    por_ligandos = residuos_por_ligandos(lista_m, prot_estados, fuera_pka, set(rv.esenciales))
    por_ligandos = misma_regla_copias(por_ligandos, copias)
    estados_con_ligandos(prot_estados, copias, por_ligandos, ph)
    rv.por_ligandos = por_ligandos
    # un Asp o Glu que une un Na+ o un K+: cargado, con su nota. Antes de los giros: un ASP no busca dónde va su H
    con_alcalino = carboxilatos_alcalinos(sitios_dentro, prot_estados)
    for clave, (cargado, _, _) in con_alcalino.items():
        prot_estados[clave]["estado"] = cargado

    # Tautómero de cada His neutra y giros de los anillos de His y de las amidas de Asn/Gln por los puentes de H con
    # todo lo de alrededor (ligandos, aguas, iones: pdb2pqr solo ve la proteína). tautomeros.py
    tautomero, giros = {}, {}  # clave -> lo que lo decide (None: nada); clave -> (resn, por qué)
    rv.sin_h = {}  # clave -> el carboxilato pegado a un aceptor sin H (tautomeros.carboxilatos_sin_h)
    if args.protonation in ("pdb2pqr", "propka"):
        candidatos, carboxilos = [], []
        puestos_a_mano = protonacion_puesta(rv.again)
        # ni los residuos unidos a un ligando (la His57 de 1PPB, unida al PPACK: su "choque" con él la giraba y rompía
        # la tríada catalítica), ni en el entorno los ligandos que se proponen fuera (_propuesta: unidos a la proteína
        # por algo que el build no monta)
        unidos_lig = {e["otro"]["clave"] for e in rv.covalentes}
        fuera = {e["ligando"]["resn"] for e in rv.covalentes if e["otro"]["tipo"] == "proteina"
                 and not su.enlace_construible(e)}
        for r in rv.prot:
            clave, base = r["clave"], su.BASE.get(r["resn"], r["resn"])
            if clave not in en_modelo:
                continue
            if (base not in su.GIROS and base not in su.GIROS_CARBOXILO) or clave in coordina \
                    or clave in giros_metal or clave in reconstruidos or \
                    clave in unidos_lig or clave in mutados or \
                    [x for x in faltan.get(clave, []) if x not in ("N", "CA", "C", "O")]:
                continue
            d = prot_estados.get(clave)
            if base == "HIS" and d and d["estado"] in ("HID", "HIE", "HIP"):
                candidatos.append((r, d["estado"], d["estado"] if args.protonation == "pdb2pqr" else None))
            elif base in ("ASN", "GLN"):
                candidatos.append((r, base, None))
            elif base in su.GIROS_CARBOXILO:
                # un ASH/GLH (el que se propone o, con --again, el puesto a mano): en qué O va su H. Tras las His y
                # las amidas, que ya están decididas cuando le toca
                estado_cx = carboxilo_con_h(puestos_a_mano.get(clave), d and d["estado"])
                if estado_cx:
                    carboxilos.append((r, estado_cx, None))
        candidatos += carboxilos
        # el entorno, solo lo que se monta: en 1T6U con chains = A, el tautómero de la His A:35 se decidía por una Thr
        # de la cadena C, que no se monta
        entorno = [r for r in lista_m if r["tipo"] != "aditivo" and r["resn"] not in fuera]
        # los N y O de los ligandos, con los H con que se montan (antes todos podían dar y aceptar)
        entorno_h = tautomeros.Entorno(entorno, papeles=papeles_ligandos(entorno, rv.carpeta, su.unidos_a_metal(
            [r for r in entorno if r["clave"] not in {st["clave"] for st in rv.cristalizacion}])))
        decidido = tautomeros.decidir(entorno_h, candidatos) if candidatos else {}
        for r, estado, _ in candidatos:
            e, giro, que = decidido[r["clave"]]
            if estado in ("HID", "HIE"):
                prot_estados[r["clave"]]["estado"] = e
                tautomero[r["clave"]] = que
            if giro:  # (de un ASH/GLH: con el estado, que es por lo que se "gira")
                giros[r["clave"]] = (estado if estado in tautomeros.CON_H_CARBOXILO else r["resn"], que)
        # un carboxilato (Asp/Glu que se propone cargado) pegado a un átomo que solo acepta: entre los dos hay un H
        # que el pKa no ve. Con el entorno ya decidido (las amidas giradas, los tautómeros)
        rv.entorno_h = entorno_h  # para el H de los ASH/GLH de los estados del fork (giros_fork)
        rv.sin_h = {x["clave"]: x for x in tautomeros.carboxilatos_sin_h(entorno_h, [
            r for r in rv.prot if r["clave"] in en_modelo and r["clave"] not in coordina
            and r["clave"] not in reconstruidos and r["clave"] not in mutados
            and (prot_estados.get(r["clave"]) or {}).get("estado") in ("ASP", "GLU")
            and not [x for x in faltan.get(r["clave"], []) if x not in ("N", "CA", "C", "O")]],
            protonados={k for k, d in prot_estados.items() if d["estado"] in tautomeros.CON_H_CARBOXILO},
            ligandos={r["clave"] for r in entorno if r["tipo"] == "ligando"},
            extremos_c=extremos_c_libres(args, rv, lista_m))}
    # también con protonation = none: un metal no une el N de una amida (los de las cadenas que se montan)
    giros.update({k: v for k, v in giros_metal.items() if k in en_modelo})

    # Residuos catalíticos de UniProt (o de la homóloga revisada): siempre listados
    cataliticos = {x["clave"] for g in rv.fte.get("activos") or [] for x in g["residuos"]}
    # Para "in other chains": el estado de las copias de la misma proteína (las de otro entorno pueden diferir)
    por_numero = {}
    for clave, d in prot_estados.items():
        por_numero.setdefault(comun.get(clave, clave), {})[clave] = d["estado"]

    def otro_estado(d, protonado_ahora):
        if d["base"] == "HIS":  # de una HIP, la neutra puede ser cualquiera (antes siempre HIE: la His57 de la tríada
            return "HID/HIE" if protonado_ahora else "HIP"  # de 1DWC es HID)
        con, sin = su.CARGA_ESTADOS.get(d["base"], (None, None))
        return sin if protonado_ahora else con

    def fraccion(pka, protonado_):
        """Lo que hay a ese pH del estado protonado (o del otro)"""
        f = 1.0 / (1.0 + 10 ** (ph - pka))
        return f if protonado_ else 1.0 - f

    lineas_prot = []
    filas_prot = []  # lo mismo para review.txt: {clave, estado, tipo (dudoso, metal, nota, resto), pka, pka_lig, por_que,
    dudosos = 0      # texto, otro, orden}
    sin_amber = []   # (clave, residuo, pKa) de las Tyr y Arg que el pKa da en un estado que Amber no tiene
    for clave, d in prot_estados.items():
        if clave in cys_covalentes:  # unida a un ligando por su SG: CYX por [bonds]
            continue
        if clave in mutados:  # --again: solo una His con el estado estándar (el que nombra [mutations] ya va allí)
            if d["base"] == "HIS" and mutados[clave] == "HIS":
                lineas_prot.append((clave, d["estado"], "mutated in [mutations]: side chain from the template, HIE by "
                                    "default, its tautomer and pKa are a guess"))
                filas_prot.append({"clave": clave, "estado": d["estado"], "tipo": "nota", "texto": lineas_prot[-1][2]})
            continue
        if clave in reconstruidos:  # solo las His se listan (todas van en [protonation])
            if d["base"] == "HIS":
                lineas_prot.append((clave, d["estado"], "side chain not in the model (rebuilt): HIE by default, "
                                    "its tautomer and pKa are a guess"
                                    + (" · pocket of " + ", ".join(sorted(set(bolsillo[clave]))) if clave in bolsillo
                                       else "")))
                filas_prot.append({"clave": clave, "estado": d["estado"], "tipo": "nota", "texto": lineas_prot[-1][2]})
            continue
        if clave in coordina:  # el pKa de PROPKA (sin el metal) no dice nada de un residuo que coordina un metal
            lineas_prot.append((clave, d["estado"], coordina[clave][1]))
            filas_prot.append({"clave": clave, "estado": d["estado"], "tipo": "metal", "texto": coordina[clave][1]})
            continue
        motivos = []
        pka, pka_lig = (copias[clave][:2] if clave in copias else (d["pka"], d["pka_ligando"]))
        prot_ahora = protonado(d["estado"])
        # el pKa del que sale el estado: con ligandos en el bolsillo de un ligando que se monta, si no sin ellos
        de_ligandos = clave in por_ligandos and pka_lig is not None
        pka_dec = pka_lig if de_ligandos else pka
        dudoso_pka = pka_dec is not None and abs(pka_dec - ph) < margen
        if dudoso_pka:
            # (cuál, solo si el de sin ligandos no lo está: si no, la línea ya se entiende)
            motivos.append(f"doubtful: pKa within {margen:g} of the pH"
                           + (" (the pKa with ligands)" if de_ligandos and abs(pka - ph) >= margen else ""))
        cambia_lig = (pka is not None and pka_lig is not None and d["base"] in su.CARGA_ESTADOS
                      and (pka > ph) != (pka_lig > ph))
        if clave in con_alcalino:  # (cargado por el Na+ o el K+: los ligandos solo cuentan si llevan la contraria)
            cambia_lig = cambia_lig and (pka_lig > ph) != prot_ahora
        if cambia_lig and de_ligandos:
            nuevo = otro_estado(d, prot_ahora)
            motivos.append("state from the pKa with ligands (in the pocket of a ligand that is built): without them "
                           f"it would be {nuevo} ({100 * fraccion(pka, not prot_ahora):.0f} %)")
        elif cambia_lig:
            nuevo = otro_estado(d, prot_ahora)
            motivos.append(f"with the ligands it would be {nuevo} ({100 * fraccion(pka_lig, not prot_ahora):.0f} %)")
        numero = clave.split(":", 1)[1]
        otros = {k: e for k, e in por_numero[comun.get(clave, clave)].items() if protonado(e) != prot_ahora}
        if otros:
            por_que = ("a coupled pair: the copies touch each other" if clave in acopladas else "other surroundings")
            # la cadena si la copia tiene el mismo número ('F HID'), y si no la clave entera ('B:512 HIP')
            motivos.append(f"in other chains ({por_que}): " + ", ".join(
                f"{k.split(':', 1)[0] if k.split(':', 1)[1] == numero else k} {e}" for k, e in sorted(otros.items())))
        # copias promediadas cuyo pKa difiere más de DIFERENCIA_COPIAS: se dice, sin cambiar el estado (el del promedio;
        # marcarlas en vez de promediar en silencio. La TTR saldría asimétrica con uno por copia)
        if clave in copias and max(copias[clave][2]) - min(copias[clave][2]) > DIFERENCIA_COPIAS:
            motivos.append(f"the pKa of the copies differ by more than {DIFERENCIA_COPIAS:g}: the mean decides the "
                           "state of all of them, and each one may need its own")
        # el otro estado de una Tyr o una Arg (el fenolato, la Arg neutra) no lo tiene Amber: si el pKa lo da, se monta
        # el normal, pero se dice (antes no salía nada: las Tyr de 4JEC a pH 11,5, pKa 9,6)
        if d["base"] in SIN_OTRO_ESTADO and pka is not None and pka < ph:
            nombre, que = SIN_OTRO_ESTADO[d["base"]]
            motivos.append(f"the pKa makes it {que} ({100 * fraccion(pka, False):.0f} %), which Amber does not have "
                           f"(no {nombre} in ff14SB or ff19SB): built as {d['base']}")
            sin_amber.append((clave, d["base"], pka))
        # con el nombre de un estado de Amber o CHARMM en la entrada (un frame de una dinámica, un PDB de CHARMM-GUI):
        # se titula igual (antes iba tal cual a pdb2pqr y no se titulaba) y se dice cuál era
        if d["original"] != d["base"] and d["original"] != d["estado"] and d["original"] not in su.MODIFICADOS:
            motivos.append(f"{d['original']} in the input")
        if clave in con_alcalino:
            cargado, texto_alc, cambiado = con_alcalino[clave]
            motivos.append(texto_alc + (f": proposed {cargado}, a carboxylate that binds a cation is charged"
                                        if cambiado else ""))
        if clave in cataliticos:
            motivos.append("catalytic residue (UniProt)")
        de_sin_h = marca_sin_h(rv.sin_h.get(clave), pka_dec, d["base"])
        if de_sin_h["motivo"]:
            motivos.append(de_sin_h["motivo"])
        if clave in bolsillo:
            motivos.append("pocket of " + ", ".join(sorted(set(bolsillo[clave]))))
        if args.protonation == "none" and d["base"] == "HIS":
            motivos.append("not analysed: HIE by default")
        if d["base"] == "HIS" and d["estado"] != "HIP" and clave in tautomero:
            que = tautomero[clave]
            motivos.append("tautomer: " + (", ".join(que[:3]) if que else "no H bond decides, HIE by default"
                                           if que is None else f"no H bond decides, {d['estado']} as pdb2pqr"))
        if d["estado"] == "CYX":  # disulfuro: va en [bonds] (su pKa no dice nada)
            continue
        estandar = d["estado"] == su.ESTADOS[d["base"]][0]
        importante = [m for m in motivos if not m.startswith(("pocket", "in other"))]
        if d["base"] != "HIS" and estandar and not importante:  # estado normal y nada dudoso: no hace falta listarlo
            continue
        if d["base"] == "CYS" and d["estado"] == "CYS" and not motivos:
            continue
        # un carboxilato a menos de DIST_SIN_H de un átomo que solo acepta: se avisa, sin cambiar el estado (decisión
        # del usuario), y es dudoso si su pKa es alto o el aceptor es de un ligando u otro carboxilato (sin_h_dudoso:
        # si no, una nota). Sin estado alternativo en el fork: el pKa no lo apoya y el build pararía en él
        de_pka = dudoso_pka or cambia_lig
        # (un carboxilato que une un Na+ o un K+ y el pKa daba protonado: dudoso, con el protonado como alternativa)
        de_alcalino = clave in con_alcalino and con_alcalino[clave][2]
        dudoso = de_pka or de_sin_h["dudoso"] or de_alcalino
        dudosos += 1 if dudoso else 0
        txt_pka = []
        con_ligando, nd = pka_con_ligando(pka, pka_lig, cambia_lig)
        if pka is not None:
            txt_pka.append(f"pKa {pka:.{nd}f}" + (f" (mean of {len(copias[clave][2])} copies, "
                                                 f"{min(copias[clave][2]):.1f}-{max(copias[clave][2]):.1f})"
                                                 if clave in copias else ""))
        if con_ligando:
            txt_pka.append(f"with ligands {pka_lig:.{nd}f}")
        otro = ""
        if (dudoso_pka or de_alcalino) and d["base"] in su.CARGA_ESTADOS and pka_dec is not None:
            otro = f"{otro_estado(d, prot_ahora)} {100 * fraccion(pka_dec, not prot_ahora):.0f} %"
        comentario = " · ".join(txt_pka + motivos)
        lineas_prot.append((clave, d["estado"], comentario))
        prioridad = 0 if cambia_lig else 1 if clave in cataliticos else 2 if clave in bolsillo else 3
        filas_prot.append({"clave": clave, "estado": d["estado"],
                           "tipo": "dudoso" if dudoso else "nota" if comentario else "resto", "texto": comentario,
                           "pka": f"{pka:.{nd}f}" if pka is not None else "",
                           "pka_lig": f"{pka_lig:.{nd}f}" if con_ligando else "", "otro": otro,
                           # el estado sale del pKa con ligandos y sin ellos sería el otro: la portada lo dice
                           "sin_ligandos": otro_estado(d, prot_ahora) if cambia_lig and de_ligandos else "",
                           # el otro estado (el de la otra carga) de un dudoso: para simular los dos (alternativas_foco)
                           # (y el de un catalítico de UniProt: el fork lo ofrece cerca del foco)
                           "alternativa": su.estado_carga(d["base"], not prot_ahora, d["estado"])
                           if (de_pka or de_alcalino or clave in cataliticos) and d["base"] in su.CARGA_ESTADOS
                           else "", "catalitico": clave in cataliticos,
                           # (solo el que marca dudoso: va a la portada. El otro es una nota de su comentario)
                           "sin_h": de_sin_h["portada"],
                           "sin_h_nota": bool(de_sin_h["motivo"] and not de_sin_h["dudoso"]),
                           # a 6 decimales: la media de 8 copias es múltiplo de 0,00125 y con 2 decimales caía en el
                           # límite del redondeo (5A0U: A-H:401 antes o después de A-E,G:560 según el ruido de la suma)
                           "orden": (prioridad, round(abs(pka_dec - ph), 6) if pka_dec is not None else 9),
                           "por_que": " · ".join(m for m in motivos if not m.startswith(("doubtful", "tautomer")))})
    # el pKa con el que se decidió cada titulable (con sus copias, la media), con los ligandos y de cuántas copias
    # ('6.31 5.80 4', '-' sin él: una línea por residuo en review.json): la protonación sobre el modelo del build
    # (protonacion_modelo) lo compara con el del modelo
    pka_usado = {}
    for clave, d in prot_estados.items():
        pka, pka_lig = copias[clave][:2] if clave in copias else (d["pka"], d["pka_ligando"])
        if pka is not None or pka_lig is not None:
            pka_usado[clave] = " ".join(["-" if x is None else f"{x:.2f}" for x in (pka, pka_lig)]
                                        + ([str(len(copias[clave][2]))] if clave in copias else []))
    rv.pka_usado = pka_usado
    # el foco: lo que se estudia (--focus) o, sin él, los ligandos y los metales (o los sitios de UniProt)
    if getattr(args, "focus", ""):
        claves_foco, no_foco = leer_foco(args.focus, lista)
        de_foco, lipidos = None, []
    else:
        (claves_foco, de_foco, lipidos), no_foco = foco_por_defecto(ligandos, rv.covalentes, sitios_dentro, rv.fte), []
    rv.foco = {"claves": claves_foco, "de": de_foco, "no_encontrados": no_foco, "lipidos": lipidos,
               "cerca": cerca_del_foco(lista, claves_foco)}
    # con --again, activos si system.conf ya los tenía activos
    rv.fork = getattr(args, "fork", False) or bool(rv.again and "proposal" in su.estados(rv.again.p))
    rv.prot_estados, rv.avisos, rv.bolsillo, rv.sitios, rv.unidos = prot_estados, avisos, bolsillo, sitios, unidos
    rv.sitios_dentro = sitios_dentro
    rv.coordina, rv.reconstruidos, rv.grupos, rv.lineas_prot = coordina, reconstruidos, grupos, lineas_prot
    rv.comun = comun
    rv.filas_prot, rv.dudosos, rv.giros, rv.copias_prot = filas_prot, dudosos, giros, copias
    rv.tautomero = tautomero
    rv.sin_amber = sin_amber


def _parametros(args, rv):
    """Los parámetros de cada ligando: los que hay y los que puede hacer makep (planes, con su carga)"""
    carpeta, ligandos, aditivos, fte, sitios = rv.carpeta, rv.ligandos, rv.aditivos, rv.fte, rv.sitios_dentro
    carpeta_fuente, unidos, lista = rv.carpeta_fuente, rv.unidos, rv.lista
    # Parámetros de los ligandos: en esta carpeta, parameters/ (o parametros/, el nombre de antes) y las de --library
    carpetas_param = carpetas_parametros(args, carpeta)
    nombres_lig = []
    for r in ligandos + aditivos:
        if r["resn"] not in nombres_lig:
            nombres_lig.append(r["resn"])
    parametros = {n: su.buscar_parametros(n, carpetas_param) for n in nombres_lig}

    # Ligandos sin parámetros con su CCD (00_source/ccd/): los puede hacer makep system params (bcc), con las copias
    # de las cadenas que se proponen. Las copias incompletas se proponen fuera (remove)
    dadas = {par.partition("=")[0]: par.partition("=")[2] for par in args.set or []}
    cadenas_prop = dadas.get("chains") or dadas.get("cadenas") or fte["chains"] or "all"
    dadas_ch = dadas.get("chains") or dadas.get("cadenas")
    if dadas_ch and fte.get("chains") and dadas_ch != fte["chains"]:
        # el aviso del ensamblaje decía "chains = A,B proposed" aunque se hubiera dado otra cosa (--chains C,D)
        viejo = f": chains = {fte['chains']} proposed"
        for x in fte.get("avisos_info") or []:
            if x["tipo"] == "assembly_subset" and viejo in x["texto"]:
                nuevo = x["texto"].replace(viejo, f": chains = {dadas_ch} given instead (--chains)")
                fte["avisos"] = [nuevo if a == x["texto"] else a for a in fte.get("avisos") or []]
                x["texto"] = nuevo
    elegidas_lig = None if cadenas_prop == "all" else {x.strip() for x in cadenas_prop.split(",")}
    planes, quitar_lig, marcas_plan = {}, [], {}
    con_metal = {r["resn"] for r in ligandos if su.metales_de(r)}  # clusters y cofactores con un metal
    # unidos a un metal con modelo enlazado (la SAM de las radical SAM): sus cargas salen de MCPB.py, no de parámetros
    # publicados. Con un ion nonbonded (el Mg2+ del GCP de KRAS) los publicados valen
    al_metal = {st_e[2] for st in sitios if not st["alcalino"] and propuesta_metal(st)[0] == "mcpb"
                for st_e in st["enlaces"]}
    # los que tienen parámetros publicados (no si está unido a un metal: sus cargas salen de MCPB.py, ni si ese nombre
    # es otra molécula o lleva sus propios H y nombres)
    publicado = {n for n in nombres_lig if n in ligandos_mod.PUBLICADOS and n not in al_metal
                 and not (fte["ligandos"].get(n) or {}).get("otra")}
    for n in nombres_lig:
        metodo = su.metodo_hecho(n, carpeta) or "bcc"
        if su.metodo_hecho(n, carpeta):  # hechos por makep: se propone el método (copias, H), no sus ficheros
            parametros[n] = []
        if parametros[n] or n in su.ADITIVOS or n in con_metal:
            continue
        ruta = os.path.join(carpeta_fuente, fuente.CARPETA_CCD, f"{n}.cif")
        copias = [r for r in ligandos if r["resn"] == n and (elegidas_lig is None or r["cadena"] in elegidas_lig)]
        destino_n = os.path.dirname(su.ficheros_auto(n, carpeta)[0])
        pl = ligandos_mod.plan(n, metodo, ruta, copias, {"gaff": su.DEFECTOS["gaff"]}, destino_n, metal=unidos,
                               ph=float(rv.ph),
                               covalente=su.covalentes_de(lista, copias))
        incompletas = []
        if pl["incompletas"] and len(pl["incompletas"]) < len(copias):
            # las de un nucleótido de un ácido nucleico no van a remove (incompletas_a_remove), y el plan es igual el
            # de las copias completas
            incompletas = incompletas_a_remove(pl, copias)
            quitar_lig += incompletas
            completas = [r for r in copias if r["clave"] not in pl["incompletas"]]
            pl = ligandos_mod.plan(n, metodo, ruta, completas, {"gaff": su.DEFECTOS["gaff"]}, destino_n, metal=unidos,
                                   ph=float(rv.ph),
                                   covalente=su.covalentes_de(lista, completas))
        elif pl["incompletas"] and nucleotido_de_acido(copias[0]):
            # todas las de un nucleótido incompletas (una hebra corta con DC solo en el extremo 5'): el error del plan
            # no las propone en remove (error_sin_remove)
            pl["error"] = error_sin_remove(pl)
        pl["metodo"] = metodo
        planes[n] = pl
        if pl.get("otra") or pl.get("fuente") == "estructura":
            publicado.discard(n)
        # qué es, por sus pesados, si el nombre no es el suyo en el CCD (MOL con los del FAD)
        otra = (fte["ligandos"].get(n) or {}).get("otra") or pl.get("otra")
        marcas_plan[n] = []
        if otra or pl.get("fuente") == "estructura":
            pes = {}
            for a in copias[0]["atomos"] if copias else []:
                if a["elemento"] not in ("H", "D"):
                    pes[a["elemento"]] = pes.get(a["elemento"], 0) + 1
            iguales = homologas.por_formula(homologas.leer(carpeta_fuente), pes) if copias else []
            marcas_plan[n].append(("formula", ligandos_mod.formula(copias[0], True) + (
                ": the heavy atoms of " + " or ".join(f"{c}" + (f" ({x.lower()})" if x else "") for c, x in iguales)
                + " (cofactor of homologous structures)" if iguales else "")))
        if pl["error"]:  # (etiqueta, texto) de los campos del ligando en HETATM
            if os.path.isfile(ruta) or otra:
                marcas_plan[n].append(("makep", f"cannot make its parameters: {pl['error']}"))
            continue
        de_h = pl.get("fuente") == "estructura"
        marcas_plan[n] += [("makep", f"[parameters] {n} = {metodo} proposed"
                           + (" (already made: parameters/)" if pl["hecho"] else "") + f", charge {pl['carga']:+d} "
                           + ("from its own H in the structure, not the CCD" if de_h else en_ph(pl))
                           + (f" ({', '.join(pl['motivos'])})" if pl["motivos"] else "" if de_h else " (as in the CCD)")
                           + (f", without {', '.join(incompletas)} (not all their atoms: "
                              + ("add them to remove)" if "remove" in dadas else "proposed in remove)")
                              if incompletas else ""))]
        marcas_plan[n] += [("note", x) for x in pl["notas"]]
        if n in su.RE_MEDIO:  # el lípido del medio que aquí es un ligando (su.aplicar_medio): por qué, y cómo quitarlo
            marcas_plan[n].append(("note", f"{su.motivo_aditivo(n, fte.get('cristalizacion'))} ({n} = no in "
                                           "[ligands] leaves it out)"))
        if n in su.MEDIO_CRISTAL:  # un detergente o un lípido del medio: se dice, no se decide
            marcas_plan[n].append(("note", f"{su.MEDIO_CRISTAL[n]}: from the purification or the crystallization "
                                           f"unless you know it is functional ({n} = no in [ligands] leaves it out)"))
        if n in publicado:
            marcas_plan[n].append(("note", "published parameters exist for this cofactor (AMBER parameter database, "
                                           "Bryce group): better those, in parameters/"))
        elif n in ligandos_mod.ANALOGOS:
            padre = ligandos_mod.ANALOGOS[n]
            marcas_plan[n].append(("note", f"{n} is a non-hydrolysable analog of {padre}: the published polyphosphate "
                                           f"parameters (Meagher 2003, AMBER parameter database) are those of {padre}, "
                                           f"not of {n}. To simulate the {padre}-bound protein, {padre} in its place "
                                           "(the bridging C, N or S of the analog replaced by O)"))
    rv.nombres_lig, rv.parametros, rv.dadas, rv.planes = nombres_lig, parametros, dadas, planes
    rv.quitar_lig, rv.marcas_plan, rv.con_metal, rv.publicado = quitar_lig, marcas_plan, con_metal, publicado


def texto_hidroxamato(n, pl):
    """'. The hydroxamate ... charge=0 builds it' de un ligando del CCD con un hidroxamato unido al metal que se propone
    anión (que el review pregunte, con el anión propuesto), o ''"""
    pl = pl or {}
    receta = pl.get("receta") or {}
    if pl.get("error") or pl.get("fuente") == "estructura" or not receta.get("opcionales") \
            or any(m.startswith("hydroxamic acid bound to the metal kept neutral") for m in receta["motivos"]):
        return ""
    neutra = pl["carga"] + len(receta["opcionales"])
    return (f". Its hydroxamate bound to the metal ({' '.join(receta['opcionales'])}) is proposed as the anion (MMPs, "
            f"urease), and HDACs may bind the neutral acid (Wu 2011): {n} = {pl['metodo']} charge={neutra} builds it")


def remove_exacto(claves, lista):
    """El valor de remove que deja fuera justo esos residuos (claves) de lista: sus tramos (fuente.tramos_claves), o uno
    a uno si un tramo quitaría también otro residuo (con código de inserción: A:14-18 quita también A:18A)"""
    valor = fuente.tramos_claves(claves)
    try:
        rangos = su.leer_remove(valor)
    except ValueError:
        return ", ".join(claves)
    return valor if {r["clave"] for r in lista if su.quitado(r, rangos)} == set(claves) else ", ".join(claves)


def sin_uniprot_fuera(rv, general, elegidas, dado):
    """Los residuos de los extremos que no están en UniProt de una cadena identificada por parecido (M1) se quedan,
    salvo que el remove de system.conf (general, el dado con --set remove: dado) los deje fuera. Entonces el extremo de
    la cadena es el de después de ellos (tras), con su cap si es artificial, y el aviso tag y la fila ADDED lo dicen.
    Con remove dado, system.conf no lleva su línea comentada: los que se quedan se quitan añadiéndolos a remove"""
    fte = rv.fte
    xs = [x for x in fte.get("sin_uniprot") or [] if elegidas is None or x["cadena"] in elegidas]
    de_clave = {r["clave"]: r for r in rv.lista}
    for x in xs:
        x["sin_linea"] = dado
        x["fuera"] = all(k in de_clave and su.en_remove(general, de_clave[k]) for k in x["claves"])
        if x["fuera"] and x.get("tras"):
            fte["extremos"][x["cadena"]][x["lado"]] = x["tras"]
    if not any(x["fuera"] or x["sin_linea"] for x in xs):
        return
    fuera = {k for x in xs if x["fuera"] for k in x["claves"]}
    caps = [f"{x['cadena']}:{x['lado']}" for x in xs if x.get("cap") and not x["fuera"]]
    for x in fte.get("avisos_info") or []:
        d = x.get("sin_uniprot")
        if x["tipo"] == "tag" and d:
            nuevo = ". ".join(([d["resto"]] if d["resto"] else [])
                              + [fuente.texto_sin_uniprot(d["guardados"], d["comos"], d["orden"], fuera, caps)])
            fte["avisos"] = [nuevo if a == x["texto"] else a for a in fte.get("avisos") or []]
            x["texto"] = nuevo


def caps_fusion(x, g):
    """', and add gaps to caps' para quitar una proteína fusionada, o '' si caps ya lo lleva"""
    return "" if x["caps"] in {s.strip() for s in (g.get("caps") or "").split(",")} else \
        f", and add {x['caps']} to caps"


def en_ph(pl):
    """'at pH ~7' (o 'at pH 4.6'): el pH al que hace la receta de un ligando (el del review)"""
    ph = float((pl or {}).get("ph", ligandos_mod.PH))
    return "at pH ~7" if abs(ph - 7.0) < 1e-9 else f"at pH {ph:g}"


def comentario_plan(n, pl, publicado=()):
    """El comentario de la línea de [parameters] de un ligando que hace makep (X = bcc / resp): la carga, de dónde
    sale, las otras que podría tener y las notas (hidroxamato, parámetros publicados, análogo). Lo escriben el review
    (_escribir_conf) y --again, que lo rehace cuando la carga cambia (su.parametros_again: con un metal en remove, la
    SAM de 3CB8 pasa de +0 a +1)"""
    de_h = pl.get("fuente") == "estructura"
    return (f"charge {pl['carga']:+d} "
            + ("from its own H" if de_h else en_ph(pl))
            + (f": {', '.join(pl['motivos'])}" if pl["motivos"] else " (as in the CCD)" if not de_h else "")
            + (". Could also be " + " or ".join(f"{x:+d}" for x in pl["otras"]) + " (review.txt, HETATM)"
               if pl.get("otras") else "")
            + (f". Neutral hydroxamic acid: {n} = {pl['metodo']} charge="
               f"{pl['carga'] + len(pl['receta']['opcionales'])} (review.txt)" if texto_hidroxamato(n, pl) else "")
            + (". Published parameters exist (AMBER parameter database): better those" if n in publicado
               else f". A {ligandos_mod.ANALOGOS[n]} analog (review.txt, HETATM)" if n in ligandos_mod.ANALOGOS
               else ""))


def _texto_lejos(x):
    """'B:855, B:896 bind it in 8A6T but are 4.07, 3.16 Å away here' (x = lejos_de[clave] de _propuesta: dadores de la
    plantilla que no llegan)"""
    ks = list(x["dadores"])
    return (f"{', '.join(ks)} {'binds' if len(ks) == 1 else 'bind'} it in {x['plantilla']} but "
            f"{'is' if len(ks) == 1 else 'are'} {', '.join(f'{d:.2f}' for d in x['dadores'].values())} Å "
            "away here")


def carpetas_parametros(args, carpeta):
    """Dónde se buscan los parámetros de los ligandos: la carpeta, parameters/ (o parametros/), las del proyecto y
    las de --library"""
    carpetas_param = [".", "parameters", "parametros"]
    if os.path.basename(carpeta) == "01_build":  # proyecto: también los de su carpeta (la de arriba)
        carpetas_param += ["..", os.path.join("..", "parameters"), os.path.join("..", "parametros")]
    return carpetas_param + [b.strip() for b in (args.library or "").split(",") if b.strip()]


def copias_incompletas(args, rv, elegidas, unidos):
    """Las claves de las copias incompletas de un ligando que la propuesta manda a remove (las que _parametros pone en
    quitar_lig, con sus mismas reglas: un ligando sin parámetros, que no es un aditivo ni lleva metal, con alguna copia
    completa, y no un nucleótido de un ácido nucleico: incompletas_a_remove), antes de la protonación: PROPKA con
    ligandos y los bolsillos no las cuentan"""
    res = []
    for n in dict.fromkeys(r["resn"] for r in rv.ligandos):
        if n in su.ADITIVOS or any(su.metales_de(r) for r in rv.ligandos if r["resn"] == n):
            continue
        if not su.metodo_hecho(n, rv.carpeta) and su.buscar_parametros(n, carpetas_parametros(args, rv.carpeta)):
            continue
        copias = [r for r in rv.ligandos if r["resn"] == n and (elegidas is None or r["cadena"] in elegidas)]
        pl = ligandos_mod.plan(n, su.metodo_hecho(n, rv.carpeta) or "bcc",
                               os.path.join(rv.carpeta_fuente, fuente.CARPETA_CCD, f"{n}.cif"), copias,
                               {"gaff": su.DEFECTOS["gaff"]}, os.path.dirname(su.ficheros_auto(n, rv.carpeta)[0]),
                               metal=unidos, covalente=su.covalentes_de(rv.lista, copias),
                               ph=float(getattr(rv, "ph", ligandos_mod.PH)))
        res += incompletas_a_remove(pl, copias)
    return res


def nucleotido_de_acido(r):
    """¿Es r un nucleótido de ADN o ARN (su.NUCLEOTIDOS) que el review toma como ligando o aditivo (los del aviso
    nucleic_acid)? makep system no monta ácidos nucleicos: al que le faltan pesados del CCD (el primero de cada hebra,
    sin su fosfato 5') no se le propone en remove como una copia incompleta. Antes se quitaba un nucleótido de cada
    hebra del dúplex de 1BNA (remove = A:1, B:13)"""
    return r["resn"] in su.NUCLEOTIDOS and r["tipo"] in ("ligando", "aditivo")


def incompletas_a_remove(pl, copias):
    """Las claves de las copias incompletas de un ligando que la propuesta manda a remove. pl: su plan con todas sus
    copias (ligandos.plan). Si alguna copia está completa, las incompletas que no son un nucleótido de un ácido nucleico
    (nucleotido_de_acido). Lo leen _parametros (quitar_lig) y copias_incompletas: las mismas reglas en los dos"""
    if not pl["incompletas"] or len(pl["incompletas"]) >= len(copias):
        return []
    de_clave = {r["clave"]: r for r in copias}
    return [k for k in pl["incompletas"] if not nucleotido_de_acido(de_clave[k])]


def error_sin_remove(pl):
    """El error del plan (ligandos.plan) de un nucleótido de un ácido nucleico (nucleotido_de_acido) con todas sus
    copias incompletas, sin su 'Leave them out (remove = ...) or complete them first': no se propone en remove. Lo que
    le falta a cada una está en su nota (notas_nucleotidos), y [parameters] sigue en missing"""
    return pl["error"].split(". Leave them out (remove = ")[0]


FOSFATO_5 = ("P", "OP1", "OP2")  # los pesados del fosfato 5' que no tiene el primer nucleótido de una hebra (y OP3)


def texto_nucleotido_incompleto(resn, clave, faltan):
    """La nota de un nucleótido de un ácido nucleico (nucleotido_de_acido) al que le faltan esos pesados del CCD
    (faltan): sin P, OP1 y OP2 (y OP3) es el extremo 5' de su hebra, y si no se dice cuáles le faltan. Se queda"""
    if set(FOSFATO_5) <= set(faltan) <= set(FOSFATO_5) | {"OP3"}:
        return (f"{resn} {clave} has no 5' phosphate ({' '.join(faltan)}): the 5' end of its strand, not an "
                "incomplete copy")
    return (f"{resn} {clave} lacks {fuente.plural(len(faltan), 'heavy atom')} of the CCD ({' '.join(faltan)}): kept, "
            "as part of the nucleic acid that makep does not build (see the nucleic_acid warning)")


def notas_nucleotidos(fte, nucleicos):
    """Los avisos ligand_incomplete de la fuente de los nucleótidos de un ácido nucleico (nucleicos: los de
    nucleotido_de_acido), en notas que dicen lo que les falta (texto_nucleotido_incompleto): no van a remove, no se
    propone nada. En su fila de HETATM, sin punto en la portada (nota_nucleotido)"""
    claves = {r["clave"] for r in nucleicos}
    viejos = [x for x in fte.get("avisos_info") or [] if x["tipo"] == "ligand_incomplete" and x.get("clave") in claves]
    textos = {x["texto"] for x in viejos}
    fte["avisos"] = [a for a in fte.get("avisos") or [] if a not in textos]
    fte["avisos_info"] = [x for x in fte.get("avisos_info") or [] if x not in viejos]
    for resn in dict.fromkeys(r["resn"] for r in nucleicos):
        for x in ((fte.get("ligandos") or {}).get(resn) or {}).get("incompletos") or []:
            if x["clave"] in claves:
                fuente.avisar(fte, "ligand_incomplete", texto_nucleotido_incompleto(resn, x["clave"], x["faltan"]),
                              nota=True, resn=resn, clave=x["clave"])


def nota_nucleotido(x):
    """¿Es el aviso x (de fte["avisos_info"]) la nota de un nucleótido al que le faltan pesados (notas_nucleotidos)?
    No lleva punto en la portada: no se propone nada"""
    return x["tipo"] == "ligand_incomplete" and bool(x.get("nota"))


def fuera_de_la_propuesta(args, rv, elegidas, unidos):
    """Las claves de los ligandos e iones de las cadenas que se montan que la propuesta del primer review deja fuera,
    sabidas antes de la protonación: las copias incompletas, los iones de la cristalización y las copias superpuestas
    (a remove, si no se dio --set remove), y los ligandos de [ligands] X = no (los esenciales que el build no puede
    montar y los de un enlace covalente que no se construye: un glicano, lo unido a una Ser, dos ligandos unidos).
    PROPKA con ligandos, los bolsillos y el estado del pKa con ligandos se calculan sin ellos, como hará el build
    y como hace --again con modelo_conf. Antes contaban: en 4EY7 con una copia incompleta del E20 la His447 tomaba el
    estado del pKa con un ligando que se quita y el build paraba con la propuesta sin tocar"""
    dadas = {par.partition("=")[0]: par.partition("=")[2] for par in args.set or []}

    def dentro(r):
        return elegidas is None or r["cadena"] in elegidas
    incompletas = copias_incompletas(args, rv, elegidas, unidos)
    fuera = set()
    if dadas.get("crystal_ions") == "no":  # --set crystal_ions=no: ningún ion del cristal entra
        fuera.update(r["clave"] for r in rv.lista if r["tipo"] == "ion" and dentro(r))
    if "remove" in dadas:  # --set remove=...: lo que quita, y nada más va a remove
        try:
            quita = su.leer_remove(dadas["remove"])
            fuera.update(r["clave"] for r in rv.lista if r["tipo"] in ("ligando", "ion") and su.quitado(r, quita))
        except ValueError:
            pass
    else:
        fuera.update(incompletas)
        fuera.update(st["clave"] for st in rv.cristalizacion if dentro(st["residuo"]))
        # los pares solo entre residuos de las cadenas que se montan, como en _propuesta (M2-05)
        fuera.update(x["sobra"]["clave"] for x in su.copias_superpuestas([r for r in rv.lista if dentro(r)]))
    nombres = set(rv.esenciales) | set(ligandos_fuera_cov(rv.covalentes, elegidas, incompletas))
    fuera.update(r["clave"] for r in rv.lista if r["tipo"] in ("ligando", "aditivo") and r["resn"] in nombres
                 and dentro(r))
    return fuera


def protonacion_sobre_otra_cosa(rv, c, lista, elegidas):
    """[("with", claves), ("without", claves)] de los ligandos e iones con que se calculó la protonación del primer
    review (los de las cadenas que se montan menos rv.fuera_propuesta) y que la propuesta c no monta, o al revés.
    [] si coinciden (o con --again, que calcula sobre modelo_conf)"""
    if getattr(rv, "again", None) or not hasattr(rv, "fuera_propuesta"):
        return []
    con, sin = [], []
    for r in lista:
        if r["tipo"] not in ("ligando", "ion") or not (elegidas is None or r["cadena"] in elegidas):
            continue
        entra, contado = su.en_sistema(c, r), r["clave"] not in rv.fuera_propuesta
        if contado and not entra:
            con.append(r["clave"])
        elif entra and not contado:
            sin.append(r["clave"])
    return [x for x in (("with", con), ("without", sin)) if x[1]]


def enlace_ligando_activo(e, fuera_cov, fuera_remove):
    """¿Va activa en el [bonds] de la propuesta la línea del enlace covalente e de un ligando (covalentes_dentro)? Solo
    la de un ligando que entra (ni en fuera_cov ni en fuera_remove) unido al SG de una Cys (su.enlace_construible). Una
    sola decisión para la escritura de [bonds] (_escribir_conf), ligand_order y la vista del primer review
    (lo_que_monta): con ligand_order = chain la vista ordena los ligandos como el build"""
    n = e["ligando"]["resn"]
    return su.enlace_construible(e) and n not in fuera_cov and n not in fuera_remove


def cys_fuera(a, b, g, por_clave):
    """Las Cys del disulfuro a-b que chains o remove de [general] g dejan fuera (por_clave: los residuos de la
    estructura)"""
    return [k for k in (a, b) if k in por_clave and not su.en_sistema({"general": g, "ligands": {}}, por_clave[k])]


def disulfuro_activo(a, b, d, ss_artefacto, g, por_clave):
    """¿Va activa en el [bonds] de la propuesta la línea del disulfuro a-b? Ni el artefacto de dos sitios de metal ni
    uno con una sola Cys fuera (la otra quedaría CYX sin pareja): comentadas. Con las dos fuera, activa (el build la
    salta). Una sola decisión para _escribir_conf y la vista del primer review"""
    return (a, b, d) not in ss_artefacto and len(cys_fuera(a, b, g, por_clave)) != 1


def ligandos_fuera_cov(covalentes, elegidas, quitar_lig):
    """{nombre: su enlace} de los ligandos que la propuesta deja fuera ([ligands] X = no) por un enlace covalente que
    el build no puede montar. covalentes: rv.covalentes. elegidas: las cadenas que se montan (None: todas). quitar_lig:
    las copias incompletas que van a remove (sus enlaces no cuentan)"""
    covalentes_dentro = [e for e in covalentes if (elegidas is None or e["ligando"]["cadena"] in elegidas)
                         and e["ligando"]["clave"] not in quitar_lig]
    # los que el build no puede montar (unidos a una Ser, una Lys, el ND2 de un Asn: un glicano) se proponen fuera
    fuera_cov = {}
    for e in covalentes_dentro:
        if e["otro"]["tipo"] == "proteina" and not su.enlace_construible(e):
            fuera_cov.setdefault(e["ligando"]["resn"], e)
        elif e["otro"]["tipo"] in ("ligando", "aditivo"):
            # dos ligandos unidos (un disacárido, una molécula en varios residuos): sin los parámetros de la molécula
            # entera no se montan, y dentro sin su enlace el build no dejaba (2RH1: los GLC B:1-B:2)
            fuera_cov.setdefault(e["ligando"]["resn"], e)
            fuera_cov.setdefault(e["otro"]["resn"], e)
    # Un glicano en su propia cadena unido a una que se monta (1F88: NAG C:1 al ASN A:15, con chains = A) tampoco se
    # puede montar: antes quedaba NAG = yes con NAG = missing, y la propuesta no pasaba su.comprobar_conf
    for e in covalentes:
        if elegidas is not None and e["ligando"]["cadena"] not in elegidas and e["otro"]["tipo"] == "proteina" \
                and e["otro"]["cadena"] in elegidas and not su.enlace_construible(e):
            fuera_cov.setdefault(e["ligando"]["resn"], e)
    return fuera_cov


def avisos_en_remove(rv, fuera_remove):
    """El aviso de enlace covalente (texto_covalente) de los ligandos con todas sus copias en remove, otra vez: cuando
    se escribió no se sabía, y decía que su enlace se propone en [bonds], donde va comentado"""
    fte = rv.fte
    sin_montar = {r["clave"] for gr in su.grupos_sin_montar(rv.covalentes) for r in gr["ligandos"]}
    for x in fte.get("avisos_info") or []:
        if x["tipo"] == "ligand_covalent" and x.get("resn") in fuera_remove and x.get("clave") not in rv.en_cadena:
            nuevo = texto_covalente([e for e in rv.covalentes if e["ligando"]["clave"] == x["clave"]], None, sin_montar,
                                    fuera_remove[x["resn"]][0])
            fte["avisos"] = [nuevo if a == x["texto"] else a for a in fte["avisos"]]
            x["texto"] = nuevo


def avisos_enlaces_fuera(rv, fuera_remove):
    """Los avisos de los enlaces que la vista no hace, otra vez, cuando ya se sabe lo que se monta (rv.monta): el
    de enlace covalente (texto_covalente) de un ligando unido a una Cys cuyo enlace no se hace (un lado que no se
    monta: [ligands] X = no tras --again, chains) y el de un disulfuro con una Cys de un metal (disulfide_metal) que
    no se hace. Antes decían 'A:265 as CYX' y 'Built as in the structure' de lo que el build no hace (P4A2-12). Y lo
    que el build hace con una línea que el usuario activó: el disulfuro artefacto de dos sitios de metal y el
    enlace entre dos ligandos, que la propuesta deja comentados"""
    fte, monta = rv.fte, rv.monta
    sin_montar = {r["clave"] for gr in su.grupos_sin_montar(rv.covalentes) for r in gr["ligandos"]}
    for x in fte.get("avisos_info") or []:
        nuevo = None
        if (x["tipo"] == "ligand_covalent" and x.get("resn") not in fuera_remove and x.get("clave") not in rv.en_cadena
                and x.get("clave") not in sin_montar):
            es = [e for e in rv.covalentes if e["ligando"]["clave"] == x["clave"]]
            # los de una Cys: por qué no se hacen (enlace_sin_hacer). Los de dos ligandos: hecho, activo y apartado, o comentado
# (estado_linea)
            sin_hacer = {su.linea_enlace(e): enlace_sin_hacer(*su.linea_enlace(e).split(" = "), monta)
                         if su.enlace_construible(e) else estado_linea(*su.linea_enlace(e).split(" = "), monta)
                         for e in es if su.enlace_construible(e) or e["otro"]["tipo"] != "proteina"}
            if any(sin_hacer[su.linea_enlace(e)] for e in es if su.enlace_construible(e)) or any(
                    sin_hacer[su.linea_enlace(e)] != NO_EN_BONDS for e in es if e["otro"]["tipo"] != "proteina"):
                nuevo = texto_covalente(es, rv.esenciales.get(x["resn"]), sin_montar, sin_hacer=sin_hacer)
        elif x["tipo"] == "disulfide_metal" and x.get("a") and x.get("b"):
            por_que = enlace_sin_hacer(f"{x['a']}@SG", f"{x['b']}@SG", monta)
            viejo = "Built as in the structure: comment its line in [bonds] to leave them as free Cys"
            artefacto = "Left out (commented in [bonds]): built as free Cys. Uncomment its line to build it as in " \
                "the structure"
            if por_que and viejo in x["texto"]:
                nuevo = x["texto"].replace(viejo, f"Not built: {por_que}")
            elif por_que is None and artefacto in x["texto"]:
                # el artefacto con su línea activa (el usuario la descomentó): el build lo hace
                nuevo = x["texto"].replace(artefacto, f"Its line is active in [bonds]: built as in the structure "
                                                      f"({x['a']} and {x['b']} as CYX). Comment it to build them as "
                                                      "free Cys")
            elif por_que and artefacto in x["texto"] and linea_activa(f"{x['a']}@SG", f"{x['b']}@SG", monta):
                nuevo = x["texto"].replace(artefacto, f"Its line is active in [bonds] and not built: {por_que}")
            elif por_que and por_que != NO_EN_BONDS and artefacto in x["texto"]:
                # comentada, y una Cys o las dos no se montan: no "built as free Cys"
                nuevo = x["texto"].replace(artefacto, f"Left out (commented in [bonds]), and {por_que}")
        elif x["tipo"] == "disulfide_far" and x.get("a") and x.get("b") and x.get("d") is not None:
            # el disulfuro de la cabecera, de UniProt o de las otras copias con los SG lejos: la evidencia (la
            # distancia y de dónde sale) queda, y lo que hace el build con lo que se monta (el usuario siguió el
            # consejo y añadió su línea a [bonds])
            a, b = f"{x['a']}@SG", f"{x['b']}@SG"
            por_que = enlace_sin_hacer(a, b, monta)
            viejo = f"not proposed (built as free Cys). {su.consejo_disulfuro_lejos(x['d'])}"
            if viejo in x["texto"] and por_que is None:
                nuevo = x["texto"].replace(viejo, f"not proposed, but its line is active in [bonds]: built as a "
                                                  f"disulfide ({x['a']} and {x['b']} as CYX)")
            elif viejo in x["texto"] and linea_activa(a, b, monta):
                nuevo = x["texto"].replace(viejo, f"not proposed, and its line in [bonds] is not built: {por_que}")
            elif viejo in x["texto"] and por_que != NO_EN_BONDS:
                nuevo = x["texto"].replace(viejo, f"not proposed ({por_que})")
        elif x["tipo"] == "microheterogeneity" and x.get("clave") in monta.fuera and x.get("nombres"):
            # un residuo con microheterogeneidad que la vista no monta: la frase, de los datos del aviso
            nuevo = fuente.texto_microheterogeneidad(x["clave"], x["nombres"], x["resn"],
                                                     texto_motivos_fuera([x["clave"]], monta.fuera))
        if nuevo and nuevo != x["texto"]:
            fte["avisos"] = [nuevo if a == x["texto"] else a for a in fte["avisos"]]
            if x["tipo"] == "microheterogeneity":  # (una nota)
                fte["notas"] = [nuevo if a == x["texto"] else a for a in fte.get("notas") or []]
            x["texto"] = nuevo


def _propuesta(args, rv):
    """Lo que propone system.conf: [general] (chains, remove, caps, membrane...), los metales y lo que falta en el
    modelo. Avisos de las homólogas"""
    sitios, ph, margen, prot, fte, dadas, hom = rv.sitios, rv.ph, rv.margen, rv.prot, rv.fte, rv.dadas, rv.hom
    quitar_lig, covalentes, lista, cortes, parametros = rv.quitar_lig, rv.covalentes, rv.lista, rv.cortes, rv.parametros
    planes, nombres_lig, info_trasplante = rv.planes, rv.nombres_lig, rv.info_trasplante
    propuestas = {st["clave"]: propuesta_metal(st) for st in sitios}
    # (--again: el system.conf del usuario, en el que solo se rehacen [protonation], [flips] y el fork)
    nombre_conf = os.path.basename(rv.again.ruta) if rv.again else su.destino_propuesta()
    # el system.conf del review anterior, sin tocar: se reemplaza (el de un modelo, antes del de su _transplant.pdb)
    reemplaza = not rv.again and nombre_conf == su.FICHERO_CONF and os.path.exists(su.FICHERO_CONF)
    g = dict(su.DEFECTOS)
    g.update({"pdb": os.path.basename(args.pdb), "name": su.nombre_sistema(args.pdb), "ph": f"{ph:g}",
              "protonation": args.protonation,
              "pka_margin": f"{margen:g}", "library": args.library or "", "focus": getattr(args, "focus", "") or ""})
    for par in args.set or []:  # --set water=tip3p (las opciones de [general] que se dieron con flags)
        clave, _, valor = par.partition("=")
        clave = su.ANTIGUOS["claves"].get(clave, clave)
        if clave in su.DEFECTOS:
            g[clave] = valor
    if any(r["resn"] == "MSE" for r in prot) is False:
        g.pop("mse_to_met")
    motivos_conf = {}  # comentario de una opción cuando la propuesta sale de la cabecera del PDB
    if "name" not in dadas and su.motivo_nombre(args.pdb):  # name = system: por qué no es el del PDB
        motivos_conf["name"] = su.motivo_nombre(args.pdb)
    # el modelo de un conjunto de RMN (un _transplant.pdb, con un modelo, no lo lleva: es el del conjunto del que salió)
    if rv.conjunto and len(su.modelos(args.pdb)) > 1:
        cj = rv.conjunto
        g["model"] = str(cj["usado"])
        motivos_conf["model"] = (f"model of the NMR ensemble ({cj['modelos']} models): "
                                 + {"conf": "the one asked for", "representative": "the representative conformer of "
                                    "the entry", "closest": "the one closest to the average",
                                    "first": "the first"}[cj["como"]] + " (review.txt, SOURCE)")
    else:
        g.pop("model", None)
    if fte["chains"] and "chains" not in dadas and "cadenas" not in dadas:
        g["chains"] = fte["chains"]
        motivos_conf["chains"] = fte["motivo_chains"]
    elegidas = None if g["chains"] == "all" else {x.strip() for x in g["chains"].split(",")}
    if hom:
        homologas.clasificar(hom, elegidas)
        juntos = homologas.con_uniprot(hom, fte.get("sitios"))
        for x in [y for y in fte.get("avisos_info") or [] if y["tipo"] == "empty_site"]:
            s_h = next((juntos[id(st)] for st in x.get("sitios") or [] if id(st) in juntos), None)
            if s_h:  # el sitio vacío de UniProt, con dónde lo tienen las homólogas (y de dónde copiarlo)
                x["estructura_homologa"] = s_h
                if not x.get("trasplante"):
                    x["trasplante"] = homologas.pedido(s_h)
                    fte.setdefault("trasplante", []).append(x["trasplante"])
        for s_h in hom["sitios"]:
            if s_h["estado"] == "falta" and not s_h.get("uniprot") and not s_h["fuera"]:
                fuente.avisar(fte, "homolog_site", homologas.texto_falta(s_h), sitio=s_h, cadenas=[s_h["cadena"]],
                               trasplante=homologas.pedido(s_h))
                fte.setdefault("trasplante", []).append(homologas.pedido(s_h))
        # Las quinonas de las homólogas (el sustrato: no se propone) con la que usa el organismo (menaquinona en Mtb)
        nota_q = homologas.texto_quinonas(hom, fte.get("quinona"))
        if nota_q:
            fuente.avisar(fte, "quinone_site", nota_q, nota=True)
    quitar = [x for x in fte["remove"] if elegidas is None or x["cadena"] in elegidas]
    if quitar and "remove" not in dadas:
        g["remove"] = ", ".join(f"{x['cadena']}:{x['desde']}" + (f"-{x['hasta']}" if x["hasta"] != x["desde"] else "")
                                for x in quitar)
        motivos_conf["remove"] = ("expression tag at the chain end (not part of the protein): "
                                  + ", ".join(", ".join(x["residuos"]) for x in quitar))
    if quitar_lig and "remove" not in dadas:
        g["remove"] = ", ".join(([g["remove"]] if g.get("remove") else []) + quitar_lig)
        motivos_conf["remove"] = ((motivos_conf["remove"] + ". ") if "remove" in motivos_conf else "") + \
            f"ligand copies without all their atoms: {', '.join(quitar_lig)}"
    sin_cp = [r["clave"] for r in rv.sin_cp if elegidas is None or r["cadena"] in elegidas]
    rv.sin_cp_quitados = bool(sin_cp) and "remove" not in dadas
    if sin_cp and "remove" not in dadas:
        g["remove"] = ", ".join(([g["remove"]] if g.get("remove") else []) + sin_cp)
        motivos_conf["remove"] = ((motivos_conf["remove"] + ". ") if "remove" in motivos_conf else "") + \
            f"residues without their backbone (tleap cannot rebuild it): {', '.join(sin_cp)}"
    # Los iones de la cristalización (los de rv.cristalizacion): fuera, cada uno con lo que une
    de_cristal = [st for st in rv.cristalizacion if elegidas is None or st["residuo"]["cadena"] in elegidas]
    if de_cristal and "remove" not in dadas:
        g["remove"] = ", ".join(([g["remove"]] if g.get("remove") else []) + [st["clave"] for st in de_cristal])
        motivos_conf["remove"] = ((motivos_conf["remove"] + ". ") if "remove" in motivos_conf else "") + \
            "ions of the crystallization or of a derivative for phasing: " + ", ".join(st["clave"] for st in de_cristal)
    if de_cristal:
        unen = [f"{st['resn']} {st['clave']}" + (" (binds " + ", ".join(dict.fromkeys(
            f"{e[2]} {e[1]}" for e in st["enlaces"] if e[5] != "agua")) + ")" if any(
            e[5] != "agua" for e in st["enlaces"]) else " (binds no residue)") for st in de_cristal]
        fuente.avisar(fte, "crystallization_ions", fuente.plural(len(de_cristal), "ion") + " that the "
                      "crystallization conditions name, outside the binding sites of UniProt and bound to fewer than "
                      f"{su.DADORES_SITIO} residues: " + ", ".join(unen) + ". They are of the crystallization or of a "
                      "derivative for phasing, not of the protein, so they are left out of the metal sites (the "
                      "residues they bind keep their own state)"
                      + (" and proposed in remove" if "remove" not in dadas else "")
                      + ". If one is of the protein, take it out of remove and give it its line in [metals]", nota=True)
    # Dos residuos en el mismo sitio (su.copias_superpuestas; el portal no deja montar los dos): otra posición del
    # mismo ligando o ion (otro número, un ion sobre un eje de simetría), o dos ligandos distintos modelados en el
    # mismo sitio (el PFB y el BRB de 1HLD). Fuera el de menos ocupación (con la misma, el de menos átomos). Cuál de
    # dos ligandos distintos es el bueno lo decide el usuario: el texto dice por qué se propone uno y cómo montar el
    # otro. Solo cuentan los pares de dos residuos de las cadenas que se montan, antes de elegir cuál sobra (M2-05:
    # con el PFB en la cadena B y el BRB en la A, con chains = A el BRB A:1003 iba a remove y la nota proponía el
    # PFB B:1001, que no se monta: la cadena A se quedaba sin su único ligando)
    sobran = su.copias_superpuestas([r for r in lista if elegidas is None or r["cadena"] in elegidas])
    mismas = [x for x in sobran if x["queda"]["resn"] == x["sobra"]["resn"]]
    distintos = [x for x in sobran if x["queda"]["resn"] != x["sobra"]["resn"]]
    if sobran and "remove" not in dadas:
        g["remove"] = ", ".join(([g["remove"]] if g.get("remove") else []) + [x["sobra"]["clave"] for x in sobran])
        if mismas:
            motivos_conf["remove"] = ((motivos_conf["remove"] + ". ") if "remove" in motivos_conf else "") + \
                "another position of a ligand or ion (the one of less occupancy): " + \
                ", ".join(x["sobra"]["clave"] for x in mismas)
        for x in distintos:
            motivos_conf["remove"] = ((motivos_conf["remove"] + ". ") if "remove" in motivos_conf else "") + \
                f"{su.texto_copia(x)}. {x['queda']['resn']} {x['queda']['clave']} proposed: {su.porque_queda(x)}. " \
                + su.texto_construir_otro(x)
    for x in mismas:
        fuente.avisar(fte, "ligand_overlap", su.texto_copia(x) + f": only {x['queda']['clave']} is built"
                      + (f" (remove = {x['sobra']['clave']} proposed)" if "remove" not in dadas else ""), nota=True)
    for x in distintos:
        q = f"{x['queda']['resn']} {x['queda']['clave']}"
        fuente.avisar(fte, "ligand_overlap", su.texto_copia(x) + (
            f". {q} is proposed (remove = {x['sobra']['clave']}): {su.porque_queda(x)}. {su.texto_construir_otro(x)}"
            if "remove" not in dadas else
            f". Keep one of the two with remove ({q} would be the one proposed: {su.porque_queda(x)})"), nota=True)
    covalentes_dentro = [e for e in covalentes if (elegidas is None or e["ligando"]["cadena"] in elegidas)
                         and e["ligando"]["clave"] not in quitar_lig]
    fuera_cov = ligandos_fuera_cov(covalentes, elegidas, quitar_lig)
    # Los que no tienen ninguna copia en las cadenas que se montan (el MAN del glicano de la cadena B de 1F88): = no,
    # no entran (su.en_sistema) y, sin parámetros, el build no pasaba
    fuera_cadenas = [n for n in rv.nombres_lig if elegidas is not None and n not in fuera_cov
                     and not any(r["resn"] == n and r["cadena"] in elegidas for r in rv.ligandos + rv.aditivos)]
    # Los que tienen todas sus copias en remove: = no, con su porqué (con = yes no entraba nada y system.conf no lo
    # decía). {nombre: ('all its copies are in remove', sus claves)}
    # general: el [general] de lo que se monta. Con --again, el de rv.monta (el system.conf del usuario). En un primer
    # review rv.monta aún no está (sus [ligands] salen de aquí abajo): el g de la propuesta, que con sus chains y su
    # remove ya puestos es el mismo dict que tendrá rv.monta
    general = rv.monta.general if rv.again else g
    todas_remove = {n: su.copias_en_remove({"general": general}, lista, n) for n in nombres_lig
                    if n not in rv.esenciales}
    todas_remove = {n: x for n, x in todas_remove.items() if x}
    fuera_remove = {n: x for n, x in todas_remove.items() if n not in su.ADITIVOS and n not in fuera_cov}
    avisos_en_remove(rv, fuera_remove)
    # y los que ya se dejan fuera por otra cosa (un aditivo, un enlace que no se puede montar): su línea dice las dos
    rv.tambien_remove = {n: x for n, x in todas_remove.items() if n not in fuera_remove}
    dentro, extremos = [], []  # huecos y extremos artificiales que se cierran con caps (la portada de review.txt)
    # Los ACE/NME que ya trae el PDB (un sistema montado, un frame de una dinámica): se quedan, con caps
    caps_pdb, prot_de = {}, {}
    for r in prot:
        prot_de.setdefault(r["cadena"], []).append(r["clave"])
    for r in lista:
        if r["tipo"] == "cap" and (elegidas is None or r["cadena"] in elegidas):
            ks = prot_de.get(r["cadena"]) or [None]
            extremo = r["cap_de"] == (ks[0] if r["lado"] == "N" else ks[-1])
            caps_pdb.setdefault(f"{r['cadena']}:{r['lado']}" if extremo else "gaps", []).append(
                f"{r['resn']} {r['clave']}")
    sin_uniprot_fuera(rv, general, elegidas, "remove" in dadas)
    if "caps" not in dadas:
        caps, motivos = [], []
        fuera = {k for x in quitar for k in x["claves"]}
        dentro = [x for x in cortes if (elegidas is None or x[0].split(":")[0] in elegidas)
                  and x[0] not in fuera and x[1] not in fuera]
        if dentro:
            caps.append("gaps")
            motivos.append(f"{len(dentro)} gap{'s' if len(dentro) > 1 else ''}")
        extremos = [f"{cad}:{lado}" for cad, ext in fte["extremos"].items() for lado in ("N", "C")
                    if (elegidas is None or cad in elegidas) and ext[lado]["artificial"]
                    and f"{cad}:{lado}" not in caps_pdb]
        if extremos:
            caps += extremos
            motivos.append(f"{len(extremos)} chain end{'s' if len(extremos) > 1 else ''} that "
                           f"{'are' if len(extremos) > 1 else 'is'} not the protein's (review.txt, SOURCE)")
        if caps_pdb:
            caps += [k for k in caps_pdb if k not in caps]
            motivos.append("the ACE/NME already in the PDB (review.txt, CHAINS)")
        if caps:
            g["caps"] = ", ".join(caps)
            motivos_conf["caps"] = "neutral ACE/NME ends where the chain is cut: " + " and ".join(motivos)
    # La orientación en la membrana, con los residuos que monta esta propuesta (chains, remove): la misma decisión
    # que tomarán el portal y el job con este system.conf (fuente.orientacion_build). Si no es la de analizar (la
    # propuesta cambió con --chains o --set remove=), se queda esta
    mem = fte.get("membrana") or {}
    if mem.get("orientacion"):
        d = fuente.orientacion_membrana(fuente.leer_opms(rv.carpeta_fuente), su.proteina_montada(
            {"general": g}, lista), fte.get("evidencia_orientacion"))
        mem["orientacion"], mem["opm"] = d, d["elegida"]
    # membrane solo si es una proteína de membrana: con una orientación aceptada se puede montar en una bicapa
    if not mem.get("aviso") and "membrane" not in dadas:
        g.pop("membrane", None)
    elif "membrane" not in dadas:
        o = mem.get("opm") or {}
        motivos_conf["membrane"] = (
            f"membrane protein (review.txt, MEMBRANE). A lipid or a mix and its ratio (POPC, POPE:POPOCL:POPI "
            f"33:36:31) builds it in a bilayer placed as in OPM {o['pdbid'].upper()} ({fuente.FICHERO_POSICION} shows "
            "where). Which lipids are Lipid21 and which Lipid_ext: review.txt, MEMBRANE"
            if o.get("estado") == "aceptada" else
            f"membrane protein (review.txt, MEMBRANE), but the orientation of OPM {o['pdbid'].upper()} is only a "
            "candidate, not accepted (review.txt, MEMBRANE): only in water" if o.get("estado") == "dudosa" else
            f"membrane protein (review.txt, MEMBRANE), but the orientation of OPM {o['pdbid'].upper()} is rejected "
            "for this model (review.txt, MEMBRANE): only in water" if o.get("pdbid") and o.get("metricas")
            else "membrane protein (review.txt, MEMBRANE), but OPM has no orientation for it: only in water")
    # resp_opt solo si algún ligando lo puede usar (los que hace makep: bcc, que se puede cambiar a resp)
    if not any(not parametros[n] and planes.get(n) and not planes[n]["error"] for n in nombres_lig):
        g.pop("resp_opt")
    # [metals]: los metales y clusters de las cadenas que se proponen, con su modelo (mcpb_opt solo si hay mcpb)
    de_cadenas = [st for st in sitios if elegidas is None or st["residuo"]["cadena"] in elegidas]
    # los que remove deja fuera van comentados, con lo que serían (activos, el build paraba: el SF4 de 3CB8 con
    # remove = A:500). Los que une un N de la cadena principal (Ni-SOD), también: ya está decidido
    rv.metales_remove = [st for st in de_cadenas if (propuestas[st["clave"]][0] or st.get("n_cadena"))
                         and su.en_remove(general, st["residuo"])]
    de_cadenas = [st for st in de_cadenas if st not in rv.metales_remove]
    en_metals = [st for st in de_cadenas if propuestas[st["clave"]][0]]
    # los que une un N de la cadena principal (Ni-SOD): fuera de [metals], comentados con su porqué
    rv.n_cadena = [st for st in de_cadenas if st.get("n_cadena") and not propuestas[st["clave"]][0]]
    if not any(propuestas[st["clave"]][0] == "mcpb" for st in en_metals):
        for clave in ("mcpb_opt", "mcpb_angles", "qm"):
            if clave not in dadas:
                g.pop(clave)
    # mcpb_14 solo con un sitio de mcpb con varios metales (un cluster, o dos metales con un dador común): con uno solo
    # no hay 1-4 entre átomos del sitio (metales.MODOS_14)
    con_mcpb = [st for st in en_metals if propuestas[st["clave"]][0] == "mcpb"]
    dadores_mcpb = [{x[1] for x in st["enlaces"]} for st in con_mcpb]
    if "mcpb_14" not in dadas and not (
            any(sum(1 for a in st["residuo"]["atomos"] if a["elemento"].upper() in su.ELEMENTOS_METAL) > 1
                for st in con_mcpb)
            or any(a & b for k, a in enumerate(dadores_mcpb) for b in dadores_mcpb[k + 1:])):
        g.pop("mcpb_14")
    # ligand_order solo cuando importa: un ligando unido a la proteína por una línea activa de [bonds]
    if "ligand_order" not in dadas and not any(enlace_ligando_activo(e, fuera_cov, fuera_remove)
                                               for e in covalentes_dentro):
        g.pop("ligand_order")
    # con distancias raras, relax: GFN2-xTB arregla la esfera de coordinación antes de MCPB.py (metales.py)
    con_linea = en_metals + rv.metales_remove
    relax_de = {st["clave"] for st in con_linea if propuestas[st["clave"]][0] == "mcpb" and st["raras"]}
    # metales trasplantados con dadores de la plantilla que no llegan (trasplante.py, metal_lejos): sin ellos
    # MCPB.py hace el sitio con menos residuos (un modelo de CutD: un [4Fe-4S] unido a una sola Cys)
    lejos_de = {}
    for x in (info_trasplante or {}).get("colocados") or []:
        for lj in x.get("metal_lejos") or []:
            lejos_de.setdefault(x["clave"], {"plantilla": x["plantilla"], "dadores": {}})["dadores"].setdefault(
                lj["clave"], []).append(lj["modelo"])
    for st in con_linea:
        if st["clave"] in lejos_de:
            # los que llegan a otro metal del mismo cluster sí lo unen
            unidos = {clave for _, clave, _, _, _, tipo in st["enlaces"] if tipo == "proteina"}
            d = lejos_de[st["clave"]]["dadores"]
            lejos_de[st["clave"]]["dadores"] = {k: min(v) for k, v in d.items() if k not in unidos}
    lejos_de = {k: v for k, v in lejos_de.items() if v["dadores"]}
    desordenados = [x for x in fte.get("remove_desordenados") or [] if elegidas is None or x["cadena"] in elegidas]
    desordenados = desordenados if "remove" not in dadas else []
    valor_desordenados = ", ".join(([g["remove"]] if g.get("remove") else [])
                                   + [fuente.tramos_claves(x["claves"]) for x in desordenados])
    # los residuos de los extremos que no se alinean de una cadena identificada por parecido: se quedan, y quitarlos
    # es una opción (M1): su remove, comentado, con los caps que haría falta (los del residuo de después, artificial)
    sin_uniprot = [x for x in fte.get("sin_uniprot") or [] if (elegidas is None or x["cadena"] in elegidas)
                   and "remove" not in dadas]
    rv.sin_uniprot = sin_uniprot
    rv.quitar_sin_uniprot = ", ".join(remove_exacto(x["claves"], lista) for x in sin_uniprot)
    rv.valor_sin_uniprot = ", ".join(([g["remove"]] if g.get("remove") else [])
                                     + ([rv.quitar_sin_uniprot] if sin_uniprot else []))
    rv.caps_sin_uniprot = [f"{x['cadena']}:{x['lado']}" for x in sin_uniprot if x.get("cap")]
    # una proteína fusionada para cristalizar: se queda, y quitarla es una opción: su remove, comentado
    fusiones = [x for x in fte.get("avisos_info") or [] if x["tipo"] == "fusion" and "remove" not in dadas
                and (elegidas is None or x["cadenas"][0] in elegidas)]
    # aguas del cristal que coordinan un metal que entra: el build las monta aunque crystal_waters = no (las dos del
    # Mg2+ de KRAS). Sin ninguna, la opción no se escribe
    # (los esenciales que no se pueden montar, sin línea hasta que se decida: no entran, como con = no)
    c_prop = {"general": g, "ligands": {n: "no" if n in su.ADITIVOS or n in fuera_cov or n in fuera_cadenas
                                        or n in fuera_remove or n in rv.esenciales else "yes" for n in nombres_lig}}
    # (la decisión, de la propuesta. El motivo, de lo que monta la vista: abajo, con rv.monta)
    aguas_metal = su.aguas_de_metales(c_prop, lista, sitios)
    if aguas_metal:
        motivos_conf["metal_waters"] = None
    elif "metal_waters" not in dadas:
        g.pop("metal_waters")
    # Aguas del cristal enterradas (rayos X): crystal_waters = buried. Llenan cavidades a las que el disolvente tarda
    # en llegar (2REG tiene 38 de 269). Las de ocupación parcial que chocan con el altloc elegido, no. Sin método (un
    # PDB sin cabecera, lo que deja la preparación para docking): sus aguas son de un cristal (un modelo predicho no
    # trae, y un sistema montado se desmonta antes); antes no se proponían y 2AMA perdía el agua A:7, puente entre el
    # O3 de la DHT y la Arg752
    enterradas = {}
    metodo = (fte.get("metodo") or "").upper()
    if rv.aguas and "crystal_waters" not in dadas and (
            "DIFFRACTION" in metodo or "CRYSTALLOGRAPHY" in metodo or (not metodo and not fte.get("modelo"))):
        en_sis = [r for r in lista if (elegidas is None or r["cadena"] in elegidas)
                  and (r["tipo"] in ("proteina", "ion") or c_prop["ligands"].get(r["resn"]) == "yes")]
        aguas_sis = [r for r in rv.aguas if elegidas is None or r["cadena"] in elegidas]
        chocan = su.aguas_que_chocan(aguas_sis, en_sis)
        enterradas = {k: v for k, v in su.aguas_enterradas(aguas_sis, en_sis).items() if k not in chocan}
        if enterradas:  # la decisión, de la propuesta. El motivo, de lo que monta la vista (abajo, con rv.monta)
            g["crystal_waters"] = "buried"
            motivos_conf["crystal_waters"] = None
    # Lo que se monta (rv.monta), una vez: en un primer review, la propuesta, ya entera ([general] con crystal_waters y
    # metal_waters, y [ligands]). Con --again ya está (el system.conf del usuario, _leer_estructura). Lo de abajo lo lee
    # (la vista lleva además las líneas activas de [bonds] de los ligandos, las que escribe _escribir_conf: con
    # ligand_order = chain ordenan los ligandos como el build, el ACM y el PLM de 2RH1 tras su tramo)
    # (y los disulfuros activos, V4: los textos dicen CYX solo de los que hace el build, enlaces_que_monta)
    if not rv.again:
        por_clave_ss = {r["clave"]: r for r in lista}
        enlaces = {f"{a}@SG": f"{b}@SG" for a, b, d in rv.ss
                   if disulfuro_activo(a, b, d, rv.ss_artefacto, g, por_clave_ss)}
        enlaces.update(su.linea_enlace(e).split(" = ") for e in covalentes_dentro
                       if enlace_ligando_activo(e, fuera_cov, fuera_remove))
        rv.monta = lo_que_monta({"general": g, "ligands": c_prop["ligands"]}, lista, sin_decidir=rv.esenciales,
                                enlaces=enlaces)
    avisos_enlaces_fuera(rv, fuera_remove)
    # Los motivos de crystal_waters y metal_waters (system.conf y CHECK IN) dicen lo que monta la vista: cuántas
    # aguas se quedan, cuáles y por qué. Con --again, la del system.conf del usuario: si su crystal_waters no es el de
    # la propuesta, lo que monta con el suyo (el punto de CHECK IN dice el de la propuesta como propuesta)
    # (rv.motivos_vista: los de todas las claves de GENERAL_DE_LA_VISTA, con los que --again rehace los comentarios
    # automáticos de system.conf)
    rv.motivos_vista = motivos_de_la_vista(aguas_de_la_vista(rv.monta), not metodo, len(rv.aguas))
    for k in GENERAL_DE_LA_VISTA:
        if k in motivos_conf:
            motivos_conf[k] = rv.motivos_vista[k]
    # El de caps (V5b.3): de lo que se monta con la propuesta, no de los huecos de todo el PDB. Con --again y otro caps
    # en system.conf, de la vista con el caps de la propuesta y las chains y el remove en uso (rv.monta_caps,
    # vista_con_caps: comentario_valor la dice como propuesta. V5B3-R2: antes, '4 gaps and 6 chain ends' de 5TWA con
    # chains = A, y los 12 huecos de 1H8D con 1 cerrado)
    rv.caps_propuesta = g.get("caps", "")
    rv.monta_caps = vista_con_caps(rv.monta, lista, rv.caps_propuesta)
    if "caps" in motivos_conf:
        motivos_conf["caps"] = motivo_caps_vista(rv.monta_caps)
    # los extremos de cada aviso ends_unknown (los de fuente.py: sin saber si son de la proteína, con su UniProt), para
    # el punto de CHECK IN, que calla si todos tienen el ACE/NME del PDB en lo que se monta
    rv.extremos_sin_decidir = {
        x["texto"]: [(c, lado) for c in x.get("cadenas") or [] for lado in ("N", "C")
                     if ((fte.get("extremos") or {}).get(c) or {}).get(lado, {}).get("artificial", False) is None
                     and fte["extremos"][c][lado].get("uniprot") is not None]
        for x in fte.get("avisos_info") or [] if x["tipo"] == "ends_unknown"}
    # los que system.conf deja fuera (X = no): sus [parameters] van comentados y nadie los pide. Los esenciales no, que
    # esperan a que se decida. Con --again, los del system.conf del usuario, y también los que se quedaron sin línea en
    # [ligands] y ya no se deciden (sin línea no se monta nada: su.en_sistema), como el RET de 1F88 con su copia en
    # remove
    lig_conf = rv.monta.ligands
    rv.ligandos_no = ({n for n in nombres_lig if lig_conf.get(n, "no") != "yes" and n not in rv.esenciales}
                      if rv.again else
                      {n for n, v in lig_conf.items() if v == "no" and n not in rv.esenciales})
    for n in rv.ligandos_no & set(rv.marcas_plan):  # y HETATM no dice que se proponen (con --again, tampoco)
        linea = f"[parameters] {n} = {(planes.get(n) or {}).get('metodo')}"
        por_que = (f"[ligands] {n} = no" + ("" if rv.again else " proposed")) if lig_conf.get(n) == "no" else \
            f"[ligands] has no line for {n}, so nothing of it is built"
        si_entra = f"{linea} if you build it ({por_que})"
        rv.marcas_plan[n] = [(k, x.replace(f"{linea} proposed", si_entra, 1)) for k, x in rv.marcas_plan[n]]
    # Un ion que no une ningún residuo (solo aguas, o nada) no es un sitio: se dice, y cómo quitarlo. Solo texto (su
    # modelo no cambia), de los que se montan y no de uno trasplantado, que no es del cristal, ni de los de la
    # cristalización (rv.cristalizacion), que ya tienen su aviso
    ya_dichos = {x["clave"] for x in (info_trasplante or {}).get("colocados") or [] if x.get("clave")}
    ya_dichos |= {st["clave"] for st in rv.cristalizacion}
    rv.sueltos = {st["clave"]: texto_suelto(st, rv.monta.general) for st in sitios
                  if st["tipo"] == "ion" and not st["residuos"] and st["clave"] not in ya_dichos
                  and su.en_sistema({"general": rv.monta.general, "ligands": {}}, st["residuo"])}
    # Lo que según UniProt (o la homóloga) falta en el modelo: solo como posibilidad (por defecto, lo que hay)
    faltan_sitio = [x for x in fte.get("sitios") or [] if not x["ocupantes"] and fuente.ligando_metalico(x["ligando"])
                    and (elegidas is None or x["cadena"] in elegidas)]
    faltan_hom = [x for x in (hom or {}).get("sitios") or [] if x["estado"] == "falta" and x["categoria"] == "metal"
                  and not x.get("uniprot") and not x["fuera"]]
    rv.propuestas, rv.nombre_conf, rv.reemplaza, rv.g = propuestas, nombre_conf, reemplaza, g
    rv.motivos_conf, rv.elegidas, rv.quitar, rv.covalentes_dentro = motivos_conf, elegidas, quitar, covalentes_dentro
    # los dudosos cerca del foco con su otro estado, de las cadenas que se montan: estados para simular los dos
    # (comentados, o con --fork activos). El foco, solo lo que se monta: con RET = no (1F88) el fork hacía tres
    # estados en el bolsillo vacío del retinal, y en 1T6U uno junto al Ni de una cadena que no se monta
    # (rv.monta: con --again, lo que monta system.conf)
    cad_fork = rv.monta.elegidas
    cerca_fork = cerca_montado(rv.lista, rv.foco["claves"], rv.monta.general, rv.monta.ligands)
    # ni los residuos de un sitio de metal vacío que importa, los mismos que van con ! en CHECK IN (fuente.
    # sitio_que_falta): CYS frente a CYM sin el metal no es una alternativa (la Cys176 del sitio del Zn estructural
    # de p53 en el modelo de AlphaFold, af_p53). El de un cristal o de RMN sin un cofactor es una nota (un estado apo de
    # verdad: el Zn de BAK en 5VWV, el Cu/Zn del péptido Abeta de 1IYT) y sus residuos sí hacen estados
    vacios = {k for x in fte.get("avisos_info") or [] if fuente.sitio_que_falta(x) for s in x.get("sitios") or []
              for k in s["residuos"]}
    rv.alternativas = alternativas_foco(rv.filas_prot, cerca_fork, rv.grupos, cad_fork, fuera=vacios, comun=rv.comun,
                                        montados=rv.monta.claves,
                                        acopladas=getattr(rv, "acopladas", ()))
    rv.alternativas = giros_fork(rv.alternativas, getattr(rv, "entorno_h", None), rv.prot, rv.giros)
    # los que se quedan sin estado por eso (el punto de [protonation] lo dice)
    rv.fork_sin_metal = [f["clave"] for f in rv.filas_prot if f["tipo"] == "dudoso" and f.get("alternativa")
                         and f["clave"] in vacios and f["clave"] in cerca_fork
                         and (cad_fork is None or f["clave"].split(":", 1)[0] in cad_fork)]
    rv.fuera_cov, rv.dentro, rv.extremos, rv.caps_pdb, rv.en_metals = fuera_cov, dentro, extremos, caps_pdb, en_metals
    # red de seguridad: la protonación se calculó (fuera_de_la_propuesta) con los ligandos e iones que monta esta
    # propuesta. Si no, se dice: el build, que calcula sobre lo que monta, podría dar otro estado
    distintos = protonacion_sobre_otra_cosa(rv, {"general": g, "ligands": c_prop["ligands"]}, lista, elegidas)
    if distintos:
        fuente.avisar(fte, "protonation_model", "the protonation was computed "
                      + " and ".join(f"{como} {', '.join(ks[:8])}{' ...' if len(ks) > 8 else ''}"
                                     for como, ks in distintos)
                      + f", unlike what this proposal builds: makep system review --again recomputes it on what "
                      f"{rv.nombre_conf if hasattr(rv, 'nombre_conf') else 'system.conf'} builds")
    rv.fuera_cadenas, rv.fuera_remove = fuera_cadenas, fuera_remove
    rv.relax_de, rv.lejos_de, rv.desordenados = relax_de, lejos_de, desordenados
    rv.valor_desordenados = valor_desordenados
    rv.fusiones = fusiones
    rv.faltan_sitio, rv.faltan_hom = faltan_sitio, faltan_hom
    # las aguas que se montan (rv.monta, la regla del build): los tautómeros con aguas que no se montan y las aguas
    # puente
    marcar_aguas_fuera(rv, rv.monta.aguas)
    rv.aguas_puente = aguas_puente(rv.lista, rv.monta.conf, rv.monta.aguas)
    marcar_bicapa(rv, rv.monta.general)


# Los átomos que llevan la carga de cada titulable, y su estado cargado (marcar_bicapa)
ATOMOS_CARGA = {"ASP": ("OD1", "OD2"), "GLU": ("OE1", "OE2"), "LYS": ("NZ",), "ARG": ("NE", "NH1", "NH2"),
                "HIS": ("ND1", "NE2")}
ESTADO_CARGADO = {"ASP": "ASP", "GLU": "GLU", "LYS": "LYS", "ARG": "ARG", "HIS": "HIP"}
BICAPA_BORDE = 5.0  # Å dentro de las caras del núcleo hidrofóbico (z = +-mitad): el núcleo de la bicapa


def marcar_bicapa(rv, g):
    """Un titulable cargado en el núcleo de la bicapa (sus átomos cargados a menos de mitad - BICAPA_BORDE del centro,
    con la orientación de OPM aceptada y la membrana en lo que se monta, g: [general]): PROPKA no ve la membrana y lo
    da cargado (E122 de 2RH1 a z = -2,4 Å). Montado en agua no hay bicapa: KRAS
    (monotópica) con la orientación de Rheb (1XTQ) marcaba la Glu63 del switch II. Una marca, no una decisión: su línea
    de [protonation] lo dice (si no tenía, la tiene con el estado que se propone) y GOOD TO KNOW lo resume. ->
    rv.en_bicapa: {clave: z}"""
    rv.en_bicapa, rv.bicapa_si_se_monta = {}, False
    o = ((rv.fte.get("membrana") or {}).get("opm") or {})
    try:
        sin_membrana = su.leer_membrana(g.get("membrane")) is None
    except ValueError:
        sin_membrana = True
    # una proteína de membrana con membrane = no (la propuesta del primer review, que decide el usuario): la marca
    # sale ya, "si se monta en membrana". Antes solo tras poner membrane = POPC y review --again, que casi nadie corre:
    # la Glu57 de 7BW1 (z -7,9) se montó sin que nadie viera la marca. También con --again: su membrane = no no se
    # distingue del de la propuesta, y poner después membrane = POPC no pide otro --again
    if sin_membrana and (rv.fte.get("membrana") or {}).get("aviso"):
        sin_membrana, rv.bicapa_si_se_monta = False, True
    if sin_membrana or o.get("estado") != "aceptada" or not o.get("orientacion") or not o.get("mitad"):
        rv.bicapa_si_se_monta = False
        return
    nucleo = float(o["mitad"]) - BICAPA_BORDE
    por_clave = {r["clave"]: r for r in rv.prot}
    for clave, d in rv.prot_estados.items():
        r = por_clave.get(clave)
        if r is None or d["base"] not in ATOMOS_CARGA or d["estado"] != ESTADO_CARGADO[d["base"]]:
            continue
        zs = [fuente.aplicar(o["orientacion"], a["x"], a["y"], a["z"])[2] for a in r["atomos"]
              if a["nombre"] in ATOMOS_CARGA[d["base"]]]
        if zs and abs(sum(zs) / len(zs)) < nucleo:
            rv.en_bicapa[clave] = round(sum(zs) / len(zs), 1)
    if not rv.en_bicapa:
        rv.bicapa_si_se_monta = False
        return
    orden = {r["clave"]: i for i, r in enumerate(rv.prot)}
    donde = "in the core of the bilayer" + (" if it is built in a membrane" if rv.bicapa_si_se_monta else "")
    nota = {k: f"{donde} (z {z:+.1f} A, OPM {o['pdbid'].upper()}): PROPKA does not see the "
               "membrane, so the charged state is doubtful there" for k, z in rv.en_bicapa.items()}
    con_linea = {k for k, _, _ in rv.lineas_prot}
    rv.lineas_prot = sorted([(k, e, f"{com} · {nota[k]}" if k in nota and com else nota.get(k, com))
                             for k, e, com in rv.lineas_prot]
                            + [(k, rv.prot_estados[k]["estado"], nota[k]) for k in nota if k not in con_linea],
                            key=lambda x: orden.get(x[0], len(orden)))
    for f in rv.filas_prot:
        if f["clave"] in nota:
            f["texto"] = f"{f['texto']} · {nota[f['clave']]}" if f.get("texto") else nota[f["clave"]]
    con_fila = {f["clave"] for f in rv.filas_prot}
    rv.filas_prot += [{"clave": k, "estado": rv.prot_estados[k]["estado"], "tipo": "nota", "texto": nota[k]}
                      for k in nota if k not in con_fila]


D_AGUA_PUENTE = 3.5  # Å: el agua puente de la ficha del ligando (ligand.py, D_AGUA)


def aguas_puente(lista, c, montadas, corte=D_AGUA_PUENTE):
    """Las aguas del cristal (de las cadenas que se montan) con un N u O de un ligando que se monta y uno de la proteína
    a menos de corte: [{"clave", "ligando", "residuos", "montada"}]. Las que no se montan se pierden sin que nadie lo
    decida (el agua A:7 de 2AMA, entre la DHT y la Arg752, con crystal_waters = no): el review lo dice"""
    ligs = [r for r in lista if r["tipo"] == "ligando" and su.en_sistema(c, r)]
    if not ligs:
        return []
    g = c["general"]
    cadenas = None if g.get("chains", "all") == "all" else {x.strip() for x in g["chains"].split(",")}
    prot = [r for r in lista if r["tipo"] == "proteina" and su.en_sistema(c, r)]

    def polares(rs):
        return [(r, a) for r in rs for a in r["atomos"] if a["elemento"] in ("N", "O")]
    p_lig, p_prot = polares(ligs), polares(prot)
    res = []
    for w in lista:
        if w["tipo"] != "agua" or (cadenas is not None and w["cadena"] not in cadenas):
            continue
        o = next((a for a in w["atomos"] if a["elemento"] == "O"), None)
        if o is None:
            continue
        # por la distancia sola: con dos a la misma, sorted compararía los residuos (dicts) y el review se caía
        cerca_l = sorted(((su.distancia(o, a), r, a) for r, a in p_lig if su.distancia(o, a) <= corte),
                         key=lambda x: x[0])
        if not cerca_l:
            continue
        cerca_p = {}
        for r, a in p_prot:
            d = su.distancia(o, a)
            if d <= corte and (r["clave"] not in cerca_p or d < cerca_p[r["clave"]][0]):
                cerca_p[r["clave"]] = (d, r, a)
        if not cerca_p:
            continue
        d_l, r_l, a_l = cerca_l[0]
        res.append({"clave": w["clave"], "resn": w["resn"],
                    "ligando": f"{r_l['resn']} {r_l['clave']} {a_l['nombre']} {d_l:.1f} A",
                    "residuos": [f"{r['resn']} {r['clave']} {a['nombre']} {d:.1f} A"
                                 for d, r, a in sorted(cerca_p.values(), key=lambda x: x[0])],
                    "montada": w["clave"] in montadas})
    return res


def marcar_aguas_fuera(rv, montadas):
    """Los tautómeros de las His y los giros se deciden con todas las aguas del cristal de las cadenas que se montan,
    y la propuesta (c: crystal_waters, metal_waters) monta menos. Se dice (4DST
    A:27 y A:95, 2REG A:236, 1F88 A:278): cada agua de sus motivos que no se monta lleva "(not built)" en [protonation],
    [flips] y review.txt. montadas: las aguas que monta la propuesta (aguas_que_monta). -> rv.aguas_fuera: [claves de
    los residuos marcados]"""
    fuera = [f"{r['resn']} {r['clave']}" for r in rv.aguas if r["clave"] not in montadas]
    patron = re.compile(r"\b(" + "|".join(re.escape(t) for t in fuera) + r")\b(?! \(not built\))") if fuera else None
    marcados = []

    def marcar(texto, clave):
        nuevo = patron.sub(r"\1 (not built)", texto) if patron and texto else texto
        if nuevo != texto and clave not in marcados:
            marcados.append(clave)
        return nuevo
    rv.lineas_prot = [(k, e, marcar(com, k)) for k, e, com in rv.lineas_prot]
    for f in rv.filas_prot:
        f["texto"] = marcar(f.get("texto") or "", f["clave"])
    rv.giros = {k: (resn, [marcar(t, k) for t in que]) for k, (resn, que) in rv.giros.items()}
    rv.aguas_fuera = marcados


def bloque_protonacion(metodo, ph, g, lineas_prot, lista):
    """[protonation] de system.conf (la cabecera, sus comentarios y una línea por residuo de lineas_prot: (clave,
    estado, comentario)). g: [general] de lo que se monta (caps, force_field)"""
    res = ["[protonation]",
           "# chain:number = Amber name. What is not here: the standard state (charged ASP/GLU/LYS/ARG, HIE)",
           f"# Proposal of {metodo} at pH {ph:g}. 'with ligands' = PROPKA pKa with the ligands"]
    # Un estado que Amber no tiene en un extremo sin cap (ASH en un N-terminal: su.SIN_EXTREMO) se propone estándar
    # (antes se proponía y el build paraba en verify, tras el tleap entero)
    sin_ext = {x["clave"]: x for x in su.estados_sin_extremo(
        {"general": g, "protonation": {k: e for k, e, _ in lineas_prot}, "mutations": {}}, lista)}
    for clave, estado, comentario in lineas_prot:
        x = sin_ext.get(clave)
        if x and su.ESTANDAR_EXTREMO.get(estado):
            comentario = (f"{comentario}. " if comentario else "") + (
                f"Predicted {estado}, but {g.get('force_field', 'ff19SB')} has no {x['lado']}-terminal {estado} "
                f"(this end has no cap): {su.ESTANDAR_EXTREMO[estado]}. For {estado}, a cap: caps = "
                + ("gaps" if x["hueco"] else f"{x['cadena']}:{x['lado']}"))
            estado = su.ESTANDAR_EXTREMO[estado]
        res.append(f"{clave} = {estado}".ljust(19) + (f" # {comentario}" if comentario else ""))
    return res


def bloque_giros(giros):
    """[flips] de system.conf: giros = {clave: (resn, por qué)}"""
    res = ["[flips]", "# chain:number = yes: the His ring or the Asn/Gln amide turned 180 deg (ND1<->CD2 and "
           "CE1<->NE2, OD1<->ND2, OE1<->NE2). Proposed when that makes clearly better H bonds (review.txt, "
           "PROTONATION)"]
    if any(resn in tautomeros.CON_H_CARBOXILO for resn, _ in giros.values()):  # solo si hay alguno
        res.append("# In an ASH or GLH: its H on the other O of the carboxyl (OD1<->OD2, OE1<->OE2. Amber puts it on "
                   "OD2/OE2). Proposed when its H bonds are better there")
    for k, (resn, que) in giros.items():
        res.append(f"{k} = yes".ljust(19) + f" # {resn}: " + ", ".join(que[:3]))  # nunca ";" en lo que se lee
    return res


def giros_fork(alternativas, entorno, prot, giros=None):
    """Las alternativas del fork (alternativas_foco) con, en su fila, "flips": {clave: por qué} de los ASH/GLH de ese
    estado cuyo H va mejor en el otro O del carboxilo (tautomeros.opciones_carboxilo con el entorno ya decidido): su
    estado lleva [state X: flips]. Proponer GLH es media decisión, la otra media es en qué O va el H. Y "sin_giro":
    {clave: su estado} de los que la base gira como ASH/GLH (giros: los de [flips] de la base, {clave: (estado, por
    qué)}) y en ese estado pasan a ASP/GLU: su [state X: flips] lleva clave = no. Sin él el estado heredaba el yes
    de la base y el build lo rechazaba (los dos O de un carboxilato no tienen nada que elegir: 3CB8, A79_GLU)"""
    por_clave = {r["clave"]: r for r in prot}
    res = []
    for nombre, cambios, fila in alternativas:
        flips, sin_giro = {}, {}
        for clave, estado in cambios.items():
            if estado in tautomeros.CON_H_CARBOXILO and clave in por_clave and entorno is not None:
                giro, que = tautomeros.decidir_carboxilo(tautomeros.opciones_carboxilo(
                    entorno, dict(por_clave[clave], resn=estado)))
                if giro:
                    flips[clave] = que
            elif estado not in tautomeros.CON_H_CARBOXILO \
                    and ((giros or {}).get(clave) or ("",))[0] in tautomeros.CON_H_CARBOXILO:
                sin_giro[clave] = estado
        fila = dict(fila, flips=flips) if flips else fila
        res.append((nombre, cambios, dict(fila, sin_giro=sin_giro) if sin_giro else fila))
    return res


def flips_de_fila(fila):
    """{clave: yes / no} del [state X: flips] de una alternativa del fork (giros_fork): lo que va a review.json"""
    return dict({k: "yes" for k in fila.get("flips") or {}}, **{k: "no" for k in fila.get("sin_giro") or {}})


def bloque_fork(alternativas, activos):
    """Los estados del fork en system.conf (el párrafo que los explica, [state proposal] y cada alternativa con su
    protonación), activos o comentados"""
    pre = "" if activos else "# "
    cataliticos = any(f.get("catalitico") and f["tipo"] != "dudoso" for _, _, f in alternativas)
    texto = ("Doubtful protonations " + ("and catalytic residues (UniProt) " if cataliticos else "")
             + "near the focus (review.txt, PROTONATION): simulating the proposal and their "
             "other state tells whether the result depends on them. One folder per state, makep replicas in each "
             "and makep compare " + " ".join(["proposal"] + [n for n, _, _ in alternativas])
             + ("" if activos else ". Remove the # to use them (makep system review --fork writes them active)"))
    res = ["# " + x for x in textwrap.wrap(texto, 116)] + [f"{pre}[state proposal]"]
    for nombre, cambios, f in alternativas:
        res += [f"{pre}[state {nombre}]", f"{pre}[state {nombre}: protonation]"]
        for k, e in cambios.items():
            g = (f.get("copias") or {}).get(k, f)
            res.append(f"{pre}{k} = {e}".ljust(33) + f" # proposed: {g['estado']}, pKa {g['pka']}"
                       + (f", {g['pka_lig']} with ligands" if g.get("pka_lig") else ""))
        if f.get("flips") or f.get("sin_giro"):
            res.append(f"{pre}[state {nombre}: flips]")
            # el H de ese ASH/GLH, en el otro O de su carboxilo
            res += [f"{pre}{k} = yes".ljust(33) + f" # {cambios[k]}: " + ", ".join(que[:3])
                    for k, que in (f.get("flips") or {}).items()]
            # el que la base gira como ASH/GLH y aquí es un carboxilato: sin girar
            res += [f"{pre}{k} = no".ljust(33) + f" # {e}: no H to place, its two O are not swapped as in [flips]"
                    for k, e in (f.get("sin_giro") or {}).items()]
    return res


def leer_again():
    """makep system review --again: system.conf como está (ruta, texto, sus bytes, lectura, base y huella) y el
    review.json del review anterior. SystemExit si falta algo"""
    ruta = su.ruta_conf()
    try:
        with open(ruta, "rb") as f:
            crudo = f.read()  # (los bytes: _escribir_again no escribe si ya no son estos)
        texto = io.TextIOWrapper(io.BytesIO(crudo)).read()  # (como open(ruta).read())
        p = su.leer_conf(ruta)
        revision = utils_top.leer_review()  # o el revision.json de antes
        if revision is None:
            raise OSError("there is none that can be read")
    except (OSError, ValueError, configparser.Error) as e:
        raise SystemExit(f"ERROR: --again needs {su.FICHERO_CONF} and the review.json of a review here ({e})")
    if not isinstance(revision, dict) or not revision.get("propuesta"):
        raise SystemExit("ERROR: review.json has no proposal (a review of before 01/11/2026?): makep system review "
                         "<pdb> -q <queue> first")
    return SimpleNamespace(ruta=ruta, texto=texto, crudo=crudo, p=p, base=su.conf_estado(p), revision=revision,
                           huella=su.huella_conf(ruta), registro=registro_comentarios(revision, os.path.basename(ruta)))


# El registro de los comentarios que makep escribió en su system.conf (su.comentarios_conf: {sección: {clave:
# comentario}}), en review.json: {"texto": {"comentarios_makep": {fichero: registro}}}, aparte de "propuesta". Bajo
# "texto" porque es texto y no una decisión (frozen_review.PROSA_JSON). Cada fichero con el suyo: el de
# system_proposal.conf no es el de system.conf. --again rehace un comentario solo si es el apuntado, byte a byte
CAMPO_REGISTRO = "comentarios_makep"
# También bajo "texto": el caps que propone esta ronda de --again (rv.caps_propuesta), el que explican el comentario de
# caps y CHECK IN, solo si no es el de "propuesta", que es la del primer review (1F88 con --set chains=B propone "gaps,
# B:C" y --again, sin él, "gaps"). "propuesta" no cambia: con ella se miran las decisiones del usuario (V5B3-R4)
CAMPO_CAPS_RONDA = "caps_propuesta"


def texto_revision(rv, nombre, propuesta):
    """{"texto": {...}} de review.json, o {} sin nada que apuntar: los comentarios que makep escribió en nombre
    (CAMPO_REGISTRO, C1. Ninguno con --again en una carpeta de antes del registro) y, con --again, el caps que propone
    esta ronda si no es el de propuesta (CAMPO_CAPS_RONDA)"""
    texto = {}
    if rv.comentarios_makep is not None:
        texto[CAMPO_REGISTRO] = {nombre: rv.comentarios_makep}
    ronda = getattr(rv, "caps_propuesta", None)
    if rv.again and ronda is not None and not mismos_caps(
            ronda, ((propuesta or {}).get("general") or {}).get("caps", "")):
        texto[CAMPO_CAPS_RONDA] = ronda
    return {"texto": texto} if texto else {}


def registro_comentarios(revision, nombre):
    """El registro de comentarios de makep del fichero nombre (system.conf) en review.json (revision), o None: un
    review.json de antes del registro, o de un review que escribió otro fichero"""
    texto = revision.get("texto") if isinstance(revision, dict) else None
    res = (texto.get(CAMPO_REGISTRO) or {}).get(nombre) if isinstance(texto, dict) else None
    return res if isinstance(res, dict) else None


def _escribir_again(args, rv):
    """makep system review --again: en system.conf solo [protonation], [flips] y los estados del fork, calculados sobre
    lo que monta ahora, con lo que el usuario había puesto a mano (lo que su system.conf cambiaba de la propuesta), y
    las líneas del review en [parameters] de los ligandos que ya no entran o que entran ahora (su.parametros_again), y
    el comentario automático de makep de las claves de GENERAL_DE_LA_VISTA y de [bonds], con lo que monta ahora
    (su.rehacer_comentarios: solo el que es el del registro de review.json, byte a byte, nunca un valor ni un
    comentario del usuario. Sin registro, ninguno). El resto del fichero queda como estaba, byte a byte. Antes, una
    copia (su.COPIA_AGAIN), y se escribe de una vez. Si system.conf cambió mientras corría el job (un valor o un
    byte), no escribe nada"""
    ag = rv.again
    base, prop_vieja = ag.base, ag.revision["propuesta"]
    bloque_p = bloque_protonacion(args.protonation, rv.ph, base["general"], rv.lineas_prot, rv.lista)
    bloque_g = bloque_giros(rv.giros)
    ds = su.decisiones(prop_vieja, base) or []
    a_mano = {sec: {d["clave"]: d["montado"] for d in ds if d["seccion"] == sec} for sec in ("protonation", "flips")}
    por_clave = {r["clave"]: r for r in rv.lista}
    objetivos = {k: su.objetivo_mutacion(v) for k, v in (base.get("mutations") or {}).items()}
    # una línea que el usuario quitó de un residuo que ahora está en [mutations] era de otro residuo (la A:25 = ASH
    # de un Asp que pasa a His): no se hereda. Antes la His mutada salía comentada y el build paraba por ella
    for sec in a_mano:
        a_mano[sec] = {k: v for k, v in a_mano[sec].items() if v is not None or not objetivos.get(k)}

    def invalido_p(k, v):  # una línea puesta a mano que ya no vale: el residuo es otro por [mutations]
        r = por_clave.get(k)
        if r is None:
            return "there is no such residue in the PDB"
        b = (objetivos.get(k) or (None, None))[1] or su.BASE.get(r["resn"], r["resn"])
        return None if v in su.ESTADOS.get(b, []) else f"it is {b} now" + (" ([mutations])" if objetivos.get(k)
                                                                          else "")

    def invalido_g(k, v):
        r = por_clave.get(k)
        return "there is no such residue in the PDB" if r is None else \
            "it is in [mutations] now" if v == "yes" and objetivos.get(k) else None
    lineas_p, quitados = su.fusionar_a_mano(bloque_p, a_mano["protonation"], invalido_p, "protonation")
    # (con las líneas de comentario que el usuario puso: por qué eligió un estado. Antes --again las quitaba)
    lineas_p = su.con_comentarios(lineas_p, su.comentarios_propios(ag.texto, "protonation", lineas_p))
    lineas_g = []
    if rv.giros or any(v for v in a_mano["flips"].values()):
        lineas_g, q_g = su.fusionar_a_mano(bloque_g, a_mano["flips"], invalido_g, "flips")
        lineas_g = su.con_comentarios(lineas_g, su.comentarios_propios(ag.texto, "flips", lineas_g))
        quitados += q_g
    # el fork: se rehace salvo que un estado suyo esté montado o editado (entonces queda como estaba)
    alt_viejas = ag.revision.get("alternativas") or []
    nombres_viejos = [a["estado"] for a in alt_viejas]
    tocado = su.fork_tocado(ag.p, alt_viejas)
    if not tocado:
        try:
            su.region_fork(ag.texto.split("\n"), set(nombres_viejos) | {"proposal"})
        except ValueError as e:
            tocado = str(e)
    fork = None if tocado else (nombres_viejos, bloque_fork(rv.alternativas, rv.fork) if rv.alternativas else [])
    if tocado:  # siguen los de antes (el build los compara con su propuesta)
        # (con sus [state X: flips], que también escribió el review: review.json no los pierde)
        rv.alternativas = [(a["estado"], a.get("protonacion") or {},
                            {"flips": {k: [] for k, v in su.flips_alternativa(a).items() if v == "yes"},
                             "sin_giro": {k: "" for k, v in su.flips_alternativa(a).items() if v == "no"}})
                           for a in alt_viejas]
    texto = ag.texto  # (el que leyó al empezar: antes de escribir se mira que sigue ahí, byte a byte)

    def ascii_(xs):
        return [fuente.a_ascii(x) for x in xs]
    # el comentario de la carga de cada ligando que hace makep, otra vez: con un metal menos (remove) la carga es otra,
    # y la línea de la propuesta anunciaba la de antes (la SAM de 3CB8, +0 con su cluster y +1 sin él)
    # Los comentarios de makep, los del registro de review.json (byte a byte). Sin registro (un review de antes),
    # ninguno se rehace: todos quedan, y review.txt lo dice (rv.again_sin_registro)
    registro = ag.registro or {}
    comentarios = {n: (pl["metodo"], fuente.a_ascii(comentario_plan(n, pl, rv.publicado)))
                   for n, pl in rv.planes.items() if not pl["error"]}
    texto, comentados, activos, cargas, ahora_par, suyos_par = su.parametros_again(
        texto, ag.p, prop_vieja, rv.esenciales, rv.ligandos_no, comentarios, registro.get("parameters"))
    rehechos, ajenos, rehechos_b, ajenos_b = [], [], [], []
    # el comentario automático de las claves de [general] cuyo hecho ya lee la vista (GENERAL_DE_LA_VISTA: las aguas
    # del cristal), otra vez con lo que monta ahora (rv.motivos_vista). El que escribió o cambió el usuario queda, y
    # review.txt lo dice. La ayuda de la opción también (no dice nada de lo que se monta). Nunca un valor
    nuevos_g = {k: fuente.a_ascii(v) for k, v in rv.motivos_vista.items() if k in GENERAL_DE_LA_VISTA}
    # y el de chains: el motivo de la propuesta si system.conf monta sus cadenas y, si no, la propuesta como
    # propuesta (comentario_chains). Nunca el valor
    # Lo mismo el de remove: su valor en system.conf no es el de la propuesta, y su motivo era el de la propuesta
    # (V5A-R2: 'residues without their backbone: H:259 ...' detrás de remove = I:9)
    motivos_g = getattr(rv, "motivos_conf", None) or {}
    # Y el de caps (V5b.3): lo que monta ahora si system.conf tiene la propuesta y, si no, la propuesta como propuesta
    # (antes se quedaba el de la propuesta tras otro caps: 'none in what is built' con caps = termini)
    for k, defecto in (("chains", "all"), ("remove", ""), ("caps", "")):
        if k == "caps" and motivos_g.get(k) and mismos_caps(rv.monta.general.get(k, defecto), rv.g.get(k, defecto)):
            nuevos_g[k] = fuente.a_ascii(motivos_g[k])
        elif motivos_g.get(k):
            nuevos_g[k] = fuente.a_ascii(comentario_valor(k, rv.monta.general.get(k, defecto), rv.g.get(k, defecto),
                                                          motivos_g[k]))
        elif k == "caps" and (registro.get("general") or {}).get(k):
            # la propuesta de ahora no pide ningún cap: la ayuda de la opción, como en un primer review, y no el motivo
            # de los que pedía otra ronda (V5B3-R8: 6LU7 con chains = A,C y después chains = A y caps = no se quedaba
            # con '2 chain ends that are not the protein's', los de C)
            nuevos_g[k] = fuente.a_ascii(su.ayuda_opcion(k))
    # y el de cada línea activa de [bonds]: si el build hace el enlace, con lo que monta ahora
    # (comentarios_enlaces). Nunca un valor
    nuevos_b = {k: fuente.a_ascii(v) for k, v in comentarios_enlaces(rv).items()}
    # y el de [ligands] de un ligando fuera de las cadenas que se montaban, con las de ahora
    nuevos_l = comentarios_ligandos_cadenas(rv, registro.get("ligands") or {})
    # y el de [mutations] de cada modificado sin parámetros de Amber que su línea monta como su padre: que se monta o
    # que no, con la vista de ahora (V5A-R1: chains = H,L o I:9 en remove, y al revés). Uno con otro valor, no
    nuevos_m = {k: fuente.a_ascii(v) for k, v in comentarios_modificados(
        rv, dict(ag.p.items("mutations")) if ag.p.has_section("mutations") else {}).items()}
    rehechos_l, ajenos_l, rehechos_m, ajenos_m = [], [], [], []
    if ag.registro is not None:
        texto, rehechos, ajenos = su.rehacer_comentarios(
            texto, nuevos_g, registro.get("general") or {},
            ayudas={k: fuente.a_ascii(su.ayuda_opcion(k)) for k in nuevos_g})
        texto, rehechos_b, ajenos_b = su.rehacer_comentarios(texto, nuevos_b, registro.get("bonds") or {},
                                                             seccion="bonds")
        texto, rehechos_l, ajenos_l = su.rehacer_comentarios(texto, nuevos_l, registro.get("ligands") or {},
                                                             seccion="ligands")
        texto, rehechos_m, ajenos_m = su.rehacer_comentarios(texto, nuevos_m, registro.get("mutations") or {},
                                                             seccion="mutations")
    rv.again_comentarios = (rehechos + [f"[ligands] {n}" for n in rehechos_l]
                            + [f"[mutations] {k}" for k in rehechos_m],
                            ajenos + [f"[ligands] {n}" for n in ajenos_l]
                            + [f"[mutations] {k}" for k in ajenos_m])  # (solo para review.txt)
    rv.again_enlaces = rehechos_b, ajenos_b  # (solo para review.txt)
    rv.again_sin_registro = ag.registro is None  # (solo para review.txt)
    bloques = ascii_(lineas_p) + ascii_(lineas_g) + ([] if fork is None else ascii_(fork[1]))
    nuevo = su.sustituir_bloques(texto, ascii_(lineas_p), ascii_(lineas_g),
                                 None if fork is None else (fork[0], ascii_(fork[1])))
    # el registro nuevo (su.registro_again): lo que makep escribe ahora, tal cual en la línea que transforma (los
    # comentarios rehechos, la línea de [parameters] que comenta o activa con el comentario suyo, y los bloques) y lo
    # del registro que sigue byte a byte. Sin registro, ninguno: lo empieza el próximo review que escriba su system.conf
    escritos = {"general": {k: " " + nuevos_g[k] for k in rehechos},
                "bonds": {k: " " + nuevos_b[k] for k in rehechos_b}, "parameters": suyos_par,
                "ligands": {k: " " + nuevos_l[k] for k in rehechos_l},
                "mutations": {k: " " + nuevos_m[k] for k in rehechos_m}}
    rv.comentarios_makep = None if ag.registro is None else su.registro_again(registro, nuevo, escritos, bloques)
    # system.conf como está ahora, justo antes de escribir: el usuario puede haberlo cambiado mientras el job esperaba
    # o corría. Byte a byte (también un comentario, que huella_conf no ve, o los fines de línea): no se pisa
    try:
        with open(ag.ruta, "rb") as f:
            cambiado = f.read() != ag.crudo
    except OSError:
        cambiado = True
    if cambiado:
        raise SystemExit(f"ERROR: {rv.nombre_conf} changed while this job ran: nothing written (what it computed is "
                         f"for the {rv.nombre_conf} it read when it started). Run makep system review --again again")
    shutil.copyfile(ag.ruta, su.COPIA_AGAIN)
    utils_top.escribir_atomico(ag.ruta, nuevo)
    ahora_p = su.valores_bloque(bloque_p)
    ahora_g = su.valores_bloque(bloque_g) if rv.giros else {}
    rv.propuesta_again = {k: v for k, v in dict(prop_vieja, parameters=ahora_par, protonation=ahora_p,
                                                flips=ahora_g).items() if v}
    rv.again_hecho = {
        "cambios": su.cambios_montaje(ag.revision, base) or [],
        "antes": {"protonation": prop_vieja.get("protonation") or {}, "flips": prop_vieja.get("flips") or {}},
        "ahora": {"protonation": ahora_p, "flips": ahora_g},
        "a_mano": [{"seccion": sec, "clave": k, "valor": v} for sec in ("protonation", "flips")
                   for k, v in a_mano[sec].items() if not any(q[0] == k for q in quitados)],
        "quitados": [{"clave": k, "valor": v, "motivo": m} for k, v, m in quitados],
        "fork": {"antes": nombres_viejos, "ahora": [n for n, _, _ in rv.alternativas], "intacto": tocado},
        "copia": su.COPIA_AGAIN}
    rv.again_parametros = comentados, activos, cargas  # (solo para review.txt)
    # los metales que pierden lo que los une por lo que cambió (KRAS con GCP = no: el Mg2+ sin sus fosfatos)
    metales_fuera = su.dadores_fuera(base, rv.lista)
    if metales_fuera:
        rv.again_hecho["metales"] = metales_fuera


# El comentario automático de [ligands] de un ligando que no tiene copias en las cadenas que se montan
# (_escribir_conf), y el que lo rehace --again cuando ya las tiene (comentarios_ligandos_cadenas)
FUERA_DE_CADENAS = "not in the chains that are built (chains = "
DENTRO_DE_CADENAS = "in the chains that are built (chains = "


def comentarios_ligandos_cadenas(rv, registro):
    """{ligando: su comentario de ahora} de las líneas de [ligands] cuyo comentario de makep (registro: {ligando:
    comentario}, el de review.json) es uno de los dos de pertenencia (FUERA_DE_CADENAS, DENTRO_DE_CADENAS): makep
    system review --again lo rehace con las cadenas que se montan ahora (rv.monta). Antes quedaba 'chains = B'
    tras cambiar chains a all, y el de DENTRO_DE_CADENAS no se rehacía al volver a B (V5A-R3)"""
    res = {}
    for n, comentario in registro.items():
        if not comentario.strip().startswith((FUERA_DE_CADENAS, DENTRO_DE_CADENAS)):
            continue
        chains = rv.monta.general.get("chains", "all")
        dentro = any(r["resn"] == n and r["cadena"] in rv.monta.cadenas for r in rv.lista)
        res[n] = f"{DENTRO_DE_CADENAS if dentro else FUERA_DE_CADENAS}{chains})"
    return res


def comentario_modificado(r, fuera):
    """El comentario automático de makep de la línea de [mutations] de un modificado sin parámetros de Amber (r), que
    lo monta como su padre: que se monta así si la vista lo monta (fuera: rv.monta.fuera) y, si no, que no se monta y
    por qué (el TYS I:9 de 1H8D en remove). _escribir_conf lo escribe y --again lo rehace (_escribir_again)"""
    if r["clave"] not in fuera:
        return f"{r['resn']} has no Amber parameters: built as its parent amino acid (review.txt, CHAINS)"
    return (f"{r['resn']} has no Amber parameters, and {r['clave']} is not built now ("
            + texto_motivos_fuera([r["clave"]], fuera) + "): as its parent amino acid if you build it")


def comentarios_modificados(rv, mutaciones):
    """{clave: su comentario de ahora (comentario_modificado)} de las líneas de [mutations] (mutaciones: {clave: valor},
    tal cual en system.conf) que montan un modificado sin parámetros de Amber como su padre: makep system review
    --again los rehace con la vista (V5A-R1). El valor, en mayúsculas o minúsculas, como lo lee el build
    (su.objetivo_mutacion): con I:9 = tyr en 1H8D y chains = H,L, seguía diciendo que se monta (V5A-R6)"""
    return {r["clave"]: comentario_modificado(r, rv.monta.fuera)
            for r in modificados([r for r in rv.lista if r["tipo"] == "proteina"])[1]
            if (mutaciones.get(r["clave"]) or "").strip().upper() == su.MODIFICADOS[r["resn"]]}


def texto_again(hecho, nombre_conf, parametros=((), (), ()), comentarios=((), ()), enlaces=((), ()),
                sin_registro=False):
    """La sección de arriba de review.txt tras makep system review --again: lo que cambió en lo que se monta y lo que
    eso cambió en [protonation], [flips] y los estados del fork. parametros: los ligandos con su línea de [parameters]
    comentada, los que la tienen activa otra vez y aquellos cuya carga se ha vuelto a calcular (su.parametros_again).
    comentarios: las claves de [general] con su comentario automático rehecho con lo que se monta ahora, y las que
    tienen uno que no es de makep, que queda como estaba (su.rehacer_comentarios). enlaces: lo mismo de las líneas
    activas de [bonds] (comentarios_enlaces). sin_registro: review.json no tiene el registro de los comentarios
    de makep (un review de antes): ninguno se rehízo, y una línea lo dice"""
    res = ["WHAT YOUR CHANGES CHANGED (makep system review --again)"]

    def fila(etiqueta, texto):
        res.extend(fuente.campo(etiqueta, texto, 2, 16))
    fila("what is built", ", ".join(hecho["cambios"]) if hecho["cambios"] else
         "the same as what the previous review computed on (the result should be the same)")
    par = [f"{txt}: {', '.join(ns)}" for txt, ns in zip(("Commented, not built ([ligands] = no)",
                                                         "Active again, built or to decide",
                                                         "Charge computed again on what is built now"),
                                                        parametros) if ns]
    if par:
        fila("[parameters]", ". ".join(par))
    rehechos, ajenos = comentarios

    def los_comentarios(ks):
        return f"the comment{'s' if len(ks) > 1 else ''} of {' and '.join(ks)}"
    gen = ([f"{los_comentarios(rehechos)} rewritten with what is built now"] if rehechos else []) + (
        [f"{los_comentarios(ajenos)} {'are' if len(ajenos) > 1 else 'is'} not makep's own (you wrote or changed "
         f"{'them' if len(ajenos) > 1 else 'it'}), so {'they are' if len(ajenos) > 1 else 'it is'} left as "
         f"{'they were' if len(ajenos) > 1 else 'it was'} and may not say what is built now (HETATM, METALS)"]
        if ajenos else [])
    if gen:
        fila("[general]", ". ".join(gen))
    # [bonds]: las líneas cuyo comentario de makep se rehízo y las que tienen uno del usuario
    rb, ab = enlaces
    gen_b = ([f"the comment{'s' if len(rb) > 1 else ''} of {', '.join(rb)} rewritten with what is built now"]
             if rb else []) + (
        [f"the comment{'s' if len(ab) > 1 else ''} of {', '.join(ab)} {'are' if len(ab) > 1 else 'is'} not makep's "
         f"own, so {'they are' if len(ab) > 1 else 'it is'} left as {'they were' if len(ab) > 1 else 'it was'} and "
         "may not say what is built now (DISULFIDES, HETATM)"] if ab else [])
    if gen_b:
        fila("[bonds]", ". ".join(gen_b))
    if sin_registro:  # los comentarios de makep no se reconocen por lo que dicen: sin registro, quedan todos
        # (una línea: cabe tras la etiqueta en las 120 columnas)
        fila("makep comments",
             "not rewritten (no record in review.json). May describe an earlier build: see values and review.txt")
    for sec in ("protonation", "flips"):
        a, b = hecho["antes"][sec], hecho["ahora"][sec]
        partes = [f"{k} {a[k]} -> {b[k]}" if k in a and k in b else f"{k} {b[k]} (new)" if k in b else
                  f"{k} {a[k]} (not proposed now)" for k in list(b) + [x for x in a if x not in b]
                  if a.get(k) != b.get(k)]
        fila(f"[{sec}]", ", ".join(partes) if partes else "the same lines as the previous proposal")
    if hecho["a_mano"]:
        fila("kept", "as you set them: " + ", ".join(
            f"[{x['seccion']}] {x['clave']} = {x['valor']}" if x["valor"] is not None else
            f"[{x['seccion']}] {x['clave']} (you had removed it: left commented)" for x in hecho["a_mano"]))
    if hecho["quitados"]:
        fila("removed", "lines you had set that no longer apply: " + ", ".join(
            f"{x['clave']} = {x['valor']} ({x['motivo']})" for x in hecho["quitados"]))
    f = hecho["fork"]
    if f["intacto"]:
        fila("fork", f"the states of the fork are left as they were ({f['intacto']})")
    elif f["antes"] or f["ahora"]:
        fila("fork", "states " + (", ".join(["proposal"] + f["antes"]) if f["antes"] else "none") + " -> "
             + (", ".join(["proposal"] + f["ahora"]) if f["ahora"] else "none"))
    for x in hecho.get("metales") or []:
        fila("! metal", x)
    com = (f"{los_comentarios(rehechos)}, " if rehechos else "") + ("the comments of those lines of [bonds], " if rb
                                                                     else "")
    res.extend(fuente.parrafo(f"Only {'those lines of [parameters], ' if par else ''}{com}[protonation], [flips] and "
                              f"the states of the fork were rewritten in {nombre_conf}, the rest is as you left it. "
                              f"The previous one: {hecho['copia']}", 2))
    return res


def _escribir_conf(args, rv):
    """system.conf (o system_proposal.conf si el de antes se editó) con la propuesta y sus motivos"""
    trasplantado, info_trasplante, fte, ph, g = rv.trasplantado, rv.info_trasplante, rv.fte, rv.ph, rv.g
    motivos_conf, desordenados, valor_desordenados = rv.motivos_conf, rv.desordenados, rv.valor_desordenados
    fusiones = rv.fusiones
    nombres_lig, fuera_cov, planes, parametros = rv.nombres_lig, rv.fuera_cov, rv.planes, rv.parametros
    publicado, con_metal, lineas_prot, ss = rv.publicado, rv.con_metal, rv.lineas_prot, rv.ss
    ss_artefacto, ss_dudosos, covalentes_dentro = rv.ss_artefacto, rv.ss_dudosos, rv.covalentes_dentro
    en_metals, propuestas, relax_de, lejos_de = rv.en_metals, rv.propuestas, rv.relax_de, rv.lejos_de
    faltan_sitio, faltan_hom, elegidas, nombre_conf = rv.faltan_sitio, rv.faltan_hom, rv.elegidas, rv.nombre_conf
    conf = [f"# {su.FICHERO_CONF}: how the system is built (makep system build)",
            f"# Proposal of makep system review ({datetime.datetime.now():%Y-%m-%d %H:%M}) for {args.pdb}.",
            "# Check it (above all what is flagged in [protonation]) and change what you want. Details: review.txt"]
    if trasplantado:
        conf += ["#", f"# Starting structure: {(info_trasplante or {}).get('modelo') or 'the model'} with "
                 f"{trasplante.resumen(info_trasplante) or 'ligands from other structures'}, placed by makep system "
                 "review --transplant (review.txt, STARTING STRUCTURE)"]
    # pH, método y margen: solo para la propuesta de [protonation] (el build no los lee), en un comentario
    cristal = (f" (the crystal was grown at pH {fte['ph_cristal']:g})" if fte["ph_cristal"] is not None
               and abs(fte["ph_cristal"] - ph) >= fuente.DIFERENCIA_PH else "")
    conf += ["#", f"# Review at pH {g['ph']}{cristal} with {g['protonation']}, doubtful = pKa within {g['pka_margin']} "
             "of the pH" + (f", ligand parameters also searched in {g['library']}" if g["library"] else "")
             + (f", focus {g['focus']}" if g.get("focus") else "") + ".",
             "#   The build does not read them (only the review, for [protonation]). Other values: makep system review "
             "--ph 6.5 ..."]
    if fte["avisos"]:
        conf += ["#", "# From the header of the PDB and UniProt (review.txt, SOURCE):"] + [f"#   {a}" for a in fte["avisos"]]
    conf += ["", "[general]"]
    # una proteína de membrana (el aviso del review, o membrane ya puesto): box y buffer dicen qué son con membrana
    de_membrana = "membrane" in motivos_conf or str(g.get("membrane", "no")).strip().lower() != "no"
    for k, _, _, _ in su.OPCIONES:
        if k not in g or k in su.SOLO_REVIEW:
            continue
        if k in motivos_conf:
            conf.append(f"{k} = {g[k]}".ljust(33) + f" # {motivos_conf[k]}")
        else:
            conf.append(f"{k} = {g[k]}".ljust(33) + f" # {su.ayuda_opcion(k, de_membrana)}")
        if k == "remove" and desordenados:
            # Extremos desordenados de un modelo predicho: comentado (quitarlos es una decisión)
            conf.append(f"# remove = {valor_desordenados}".ljust(33)
                        + f" # with the ends of pLDDT < {fuente.PLDDT_DESORDEN} "
                        "(disordered in the prediction): uncomment to leave them out, and add "
                        + ", ".join(f"{x['cadena']}:{x['lado']}" for x in desordenados)
                        + " to caps (the chain is cut there)")
        if k == "remove" and rv.sin_uniprot:
            # Los extremos que no están en UniProt de una cadena identificada por parecido: comentado (M1)
            conf.append(f"# remove = {rv.valor_sin_uniprot}".ljust(33)
                        + " # with the end residues not in UniProt (kept, as the chain was matched to UniProt by "
                        "similarity): uncomment to leave them out, in place of the remove line above"
                        + (f", and add {', '.join(rv.caps_sin_uniprot)} to caps (the chain is cut there)"
                           if rv.caps_sin_uniprot else ""))
        for x in fusiones if k == "remove" else []:
            conf.append(f"# remove = {', '.join(([g['remove']] if g.get('remove') else []) + [x['quitar']])}".ljust(33)
                        + f" # with the {x['nombre']} fused to crystallize it: uncomment to leave it out"
                        + caps_fusion(x, g) + " (the chain is cut there)")
    conf += ["", "[ligands]", "# yes / no: the ones that go into the system (crystallization additives: no)"]
    for n in nombres_lig:
        es_aditivo = n in su.ADITIVOS
        if n in rv.esenciales:  # esencial y no se puede montar: sin línea hasta que se decida
            d = rv.esenciales[n]
            conf.append(f"# {n} = no".ljust(33) + " # " + (
                "part of the chain (peptide bonds to the residues before and after it)" if d["cadena"] else
                f"{d['por_que'].split(' (')[0]}, covalently bound to {su.texto_enlace(d['e'], n)}")
                + ": makep cannot build it. Decide: without a line here the build does not go on. Remove the # to "
                "build the system without it (review.txt, HETATM)")
            continue
        # fuera además por remove: los dos motivos, y lo que haría falta para montarlo
        ademas = ", and {} ({}): ".format(rv.tambien_remove[n][0], ", ".join(rv.tambien_remove[n][1])) \
            if n in rv.tambien_remove else ""
        if n in fuera_cov:
            conf.append(f"{n} = no".ljust(33) + (
                " # part of the chain (peptide bonds to the residues before and after it): makep cannot build it"
                if fuera_cov[n]["ligando"]["clave"] in rv.en_cadena else
                f" # covalently bound to {su.texto_enlace(fuera_cov[n], n)}: makep cannot build it")
                + ("" if not ademas else f"{ademas}its bond to the protein needs a modified residue with its own "
                   "parameters" if any(e["ligando"]["resn"] == n and e["otro"]["tipo"] == "proteina"
                                       and not su.enlace_construible(e) for e in rv.covalentes) else
                   f"{ademas}to build it, take one out of remove, set yes and give the parameters that its bond needs")
                + " (review.txt, HETATM)")
            continue
        if n in rv.fuera_cadenas and not es_aditivo:
            conf.append(f"{n} = no".ljust(33) + f" # {FUERA_DE_CADENAS}{g['chains']})")
            continue
        if n in rv.fuera_remove:
            donde, claves = rv.fuera_remove[n]
            conf.append(f"{n} = no".ljust(33) + f" # {donde} ({', '.join(claves)}): take one out of remove and set yes "
                        "to build it")
            continue
        opcional = su.ADITIVO_OPCIONAL.get(n, "")
        if ademas:
            opcional = "take one out of remove and set yes to build it" + (
                f". {opcional[0].upper()}{opcional[1:]}" if opcional else "")
        conf.append((f"{n} = {'no' if es_aditivo else 'yes'}".ljust(33) + " "
                     + ("# " + su.motivo_aditivo(n, rv.fte.get("cristalizacion"))
                        + (f"{ademas or ': '}{opcional}" if opcional else "") if es_aditivo else
                        # el lípido del medio que aquí se propone como ligando: por qué
                        "# " + su.motivo_aditivo(n, rv.fte.get("cristalizacion")) if n in su.RE_MEDIO else "")
                     ).rstrip())
    conf += ["", "[parameters]", "# files of each ligand (mol2/lib/off/prep + frcmod), separated by spaces",
             "# paths relative to this folder or absolute. 'missing' = not found (searched here, in parameters/, "
             "in the project folder and in library)",
             "# bcc / resp = made by makep (makep system params, or build first) in parameters/<RES>/ from its CCD "
             f"entry, with H {en_ph({'ph': ph})}" + ("" if abs(float(ph) - 7.0) < 1e-9 else " (that of the review)")
             + ", or from the structure with its own H if it has them all:",
             "#   bcc: AM1-BCC (antechamber, minutes). resp: RESP with Gaussian (HF/6-31G* ESP, hours, see resp_opt)",
             "#   the charge is in the comment: if that protonation is not the one you want, give your own files",
             "#   (or, for a ligand with its own H, X = bcc charge=<n>)"]
    for n in nombres_lig:
        pl = planes.get(n)
        if parametros[n]:
            linea = f"{n} = {' '.join(parametros[n])}"
        elif pl and not pl["error"]:
            linea = f"{n} = {pl['metodo']}".ljust(33) + " # " + comentario_plan(n, pl, publicado)
        elif n in con_metal and n in su.CLUSTERS:
            linea = f"{n} = mcpb".ljust(33) + " # Fe-S cluster: its parameters come from MCPB.py ([metals])"
        elif n in con_metal:
            linea = f"{n} = missing".ljust(33) + " # cofactor with a metal: makep cannot make them, give the " \
                "published ones"
        else:
            linea = f"{n} = missing" + ("".ljust(33 - len(n) - 10) + " # makep cannot make them: review.txt"
                                        if pl and pl["error"] else "")
        conf.append(su.parametros_comentados(n, linea) if n in rv.ligandos_no else linea)
    conf += [""] + bloque_protonacion(args.protonation, ph, g, lineas_prot, rv.lista)
    if rv.giros:
        conf += [""] + bloque_giros(rv.giros)
    conf += ["", "[bonds]", "# chain:number@atom = chain:number@atom (tleap bond). Disulfides (SG-SG < 2.5 Å, or up "
             f"to {su.SS_DECLARADO:g} Å if the header or the other copies have it): those CYS become CYX"]
    por_clave = {r["clave"]: r for r in rv.lista}
    for a, b, d in ss:
        if (a, b, d) in ss_artefacto:
            conf.append(f"# {a}@SG = {b}@SG".ljust(33) + " # " + comentario_apartado("ss_artefacto", f"{d:.2f}", a, b))
            continue
        fuera = cys_fuera(a, b, g, por_clave)
        if not disulfuro_activo(a, b, d, ss_artefacto, g, por_clave):
            # con una Cys que chains o remove dejan fuera, la otra quedaría como CYX sin su pareja
            conf.append(f"# {a}@SG = {b}@SG".ljust(33) + " # " + comentario_apartado("ss_uno", f"{d:.2f}", fuera[0]))
            continue
        # las dos fuera: activa, y el build la salta (leap_in solo enlaza lo que se monta, y comprobar_contra_pdb
        # solo para con una fuera). Comentada, al ampliar chains las dos Cys se montaban libres con los SG a 2 Å
        # sin aviso: comprobar_contra_pdb no ve las líneas comentadas. --again rehace el comentario
        conf.append(f"{a}@SG = {b}@SG".ljust(33) + " # " + comentario_disulfuro(
            f"{d:.2f}", SS_DE.get(rv.ss_origen.get((a, b)), ""), (a, b, d) in ss_dudosos, fuera))
    for e in covalentes_dentro:  # ligandos unidos covalentemente (review.txt, HETATM)
        lig = e["ligando"]
        if lig["resn"] in fuera_cov and e["otro"]["tipo"] != "proteina":
            continue  # entre dos copias de un ligando que se propone fuera (los NAG de un glicano)
        if lig["resn"] in fuera_cov:
            # el ligando no entra ([ligands] X = no, unido además a otra cosa): su enlace a una Cys, comentado (antes
            # activo: 6LU7, el N3 unido a la Cys145 y a la Leu C:4, y comprobar_contra_pdb no dejaba montar)
            conf.append(f"# {su.linea_enlace(e)}".ljust(33) + " # " + comentario_apartado(
                "cov_esencial" if lig["resn"] in rv.esenciales else "cov_fuera", f"{e['d']:.2f}", lig["resn"]))
            continue
        if lig["resn"] in rv.fuera_remove:  # activo, su.comprobar_contra_pdb no deja montar: X = no
            conf.append(f"# {su.linea_enlace(e)}".ljust(33) + " # " + comentario_apartado(
                "cov_remove", f"{e['d']:.2f}", lig["resn"]))
            continue
        if enlace_ligando_activo(e, fuera_cov, rv.fuera_remove):  # la misma decisión que la vista (_propuesta)
            conf.append(su.linea_enlace(e).ljust(33) + " # " + comentario_covalente(
                lig["resn"], f"{e['d']:.2f}", e["otro"]["clave"], enlace_sin_hacer(*su.linea_enlace(e).split(" = "),
                                                                                    rv.monta)))
        else:
            conf.append(f"# {su.linea_enlace(e)}".ljust(33) + f" # covalent bond of {lig['resn']} ({e['d']:.2f} Å): "
                        + ("makep cannot build it (a modified residue): review.txt, HETATM" if e["otro"]["tipo"] ==
                           "proteina" else "two ligands, uncomment it with the parameters of the whole molecule"))
    conf += ["", "[metals]",
             "# chain:number of a metal ion or Fe-S cluster = how it is modelled (review.txt, METALS: what is computed "
             "and what it means):",
             "#   mcpb: bonded model made by MCPB.py (makep system params: Gaussian of a small model for the force "
             "constants and of a large one for the RESP charges of the site).",
             "#     charge=<n>: oxidation state of the ion or cluster (default: that of its PDB code, FE = Fe3+, FE2 = "
             "Fe2+, not always right in deposited structures. SF4: 2 = [4Fe-4S]2+, the resting state, 1 = reduced), "
             "fixed during the MD",
             "#     multiplicity=<2S+1>: spin of the QM models (default: high spin for the 3d metals and clusters, all "
             "unpaired electrons parallel, low spin for the 4d and 5d, Co(III), Ni(III) and a square-planar Ni2+. The "
             "real state of a Fe-S cluster is antiferromagnetic: broken symmetry, not done here, and a lower "
             "multiplicity is refused on a site with several open-shell metals)",
             "#     relax: GFN2-xTB first optimizes the residues that bind it (unusual distances in the structure), and "
             "MCPB.py and the build start from there",
             "#   nonbonded: an ion with the Lennard-Jones parameters of Amber (also what is not here)",
             "#     1264: with the 12-6-4 term of Li and Merz (the polarization by charged donors, phosphates or "
             "carboxylates, that the 12-6 ion lacks), for every ion of that kind"]
    for st in en_metals + rv.metales_remove:
        modelo, motivo = propuestas[st["clave"]]
        por_res = {}
        for _, clave, resn, at, _, tipo in st["enlaces"]:
            if tipo != "agua":
                por_res.setdefault((clave, resn, tipo), []).append(at)
        quien = [f"{clave} {' '.join(sorted(set(ats)))}" if tipo == "proteina" else
                 f"{resn} {clave} {' '.join(sorted(set(ats)))}" for (clave, resn, tipo), ats in por_res.items()]
        comentario = f"{st['resn']}"
        if modelo == "mcpb":
            comentario += f" {texto_carga_metal(st)}"
        comentario += ": " + (", ".join(quien) if quien else motivo)
        if st["clave"] in relax_de:
            comentario += (f". relax: {texto_relax_agrupados(st) or 'unusual distances to the metal'} (review.txt, "
                           "METALS)")
        if st["clave"] in lejos_de:
            comentario += f". Not bound: {_texto_lejos(lejos_de[st['clave']])} (review.txt, STARTING STRUCTURE)"
        ya = (lejos_de.get(st["clave"]) or {}).get("dadores") or ()
        sin = [x["metal"] for x in st["sin_ligando"] if x["cerca"] and not any(c[0] in ya for c in x["cerca"])]
        if sin:
            comentario += f". {y(sin)} without a ligand: a side chain placed badly (review.txt, METALS)"
        if not modelo:  # unido por un N de la cadena principal, y en remove: solo puede ir como un ion libre
            modelo = "nonbonded"
            comentario += ". A free ion, with the H that the backbone N lost 1 A from it (review.txt, METALS)"
        linea = f"{st['clave']} = {modelo}{' relax' if st['clave'] in relax_de else ''}"
        if st in rv.metales_remove:
            tambien = f" (and set {st['resn']} = yes)" if st["resn"] in rv.ligandos_no else ""
            conf.append(f"# {linea}".ljust(33) + f" # {st['clave']} is in remove: take it out of remove{tambien} to "
                        f"build this site. {comentario}")
            continue
        conf.append(linea.ljust(33) + f" # {comentario}")
        if st["clave"] in rv.sueltos:  # en su línea (no cabe en la del ion)
            conf.append(f"#   {st['resn']} {st['clave']} {rv.sueltos[st['clave']]}")
    for st in rv.n_cadena:
        conf.append(f"# {st['clave']} = mcpb".ljust(33) + f" # {st['resn']}: not proposed, bound by a backbone N that "
                    "has lost its H (review.txt, METALS): makep cannot build it. Without a line here the build does "
                    f"not go on: {st['clave']} = nonbonded (a free ion, those H 1 A from it) or remove = {st['clave']}")
    if faltan_sitio or faltan_hom:
        conf.append("# Not in the model, but in UniProt, its closest reviewed homolog or homologous structures "
                    "(review.txt, SOURCE and HOMOLOGS). The default builds the model as it is.")
        conf.append("#   To include one: makep system review <pdb> --transplant RES=PDB (it copies it from a structure "
                    "that has it, superposed on the site), or put it in the PDB and review again:")
        for x in faltan_sitio:
            conf.append(f"#   {fuente.nombre_sitio(x)}"
                        + f" at {fuente.tramos_claves(x['residuos'])} ({x['acceso']}"
                        + (f", homolog {x['homologa']['identidad'] * 100:.0f}%" if x.get("homologa") else "") + ")")
        for x in faltan_hom:
            conf.append(f"#   {homologas.nombre(x['codigo'])} at {fuente.tramos_claves(x['residuos'])} (homologous "
                        "structures, best "
                        f"{x['mejor']['plantilla']}: --transplant {homologas.pedido(x)})")
    conf += ["", "[mutations]", "# chain:number = amino acid (or an Amber state as HID): the side chain is rebuilt by "
             "tleap. Remove the # to use one"]
    for r in modificados([r for r in rv.lista if r["tipo"] == "proteina"])[1]:
        if elegidas is None or r["cadena"] in elegidas:
            # (la línea, como siempre. Su comentario dice que se monta solo si la vista lo monta: con --set remove=I:9
            # el TYS de 1H8D no se monta)
            conf.append(f"{r['clave']} = {su.MODIFICADOS[r['resn']]}".ljust(33)
                        + f" # {comentario_modificado(r, rv.monta.fuera)}")
    for x in fte["mutaciones"]:
        if elegidas is None or x["cadena"] in elegidas:
            corta = fuente.mutacion_corta(x["ref_resn"], x["ref_num"], x["resn"])
            conf.append(f"# {x['clave']} = {x['ref_resn']}".ljust(33) + f" # engineered mutation {corta} "
                        f"({fuente.de_uniprot(x['acceso'])} has {x['ref_resn']}): this line runs the wild type")
    if rv.alternativas:
        conf += [""] + bloque_fork(rv.alternativas, rv.fork)
    conf += ["", "# States (e.g. two protonations of the cofactor): each one is built in its own folder with the "
             "above", "# plus what changes here. Remove the # to use them:",
             "# [state N1H]", "# name = system",
             "# [state N1H: parameters]", "# FDH = parameters/FADH2_N1H.lib parameters/FADH2.frcmod",
             "# [state O2H: parameters]", "# FDH = parameters/FADH2_O2H.lib parameters/FADH2.frcmod",
             "# (or the wild type and the mutant: [state WT], [state WT: mutations] with A:12 = GLY, and [state G12D].",
             "# A [state X: ...] section needs its [state X], even if empty)", ""]
    texto = fuente.a_ascii("\n".join(conf))
    with open(nombre_conf, "w") as f:
        f.write(texto)
    # los comentarios que escribió, tal cual: el registro de review.json (_guardar_resumen), el de este fichero. Lo que
    # makep system review --again puede rehacer
    rv.comentarios_makep = su.comentarios_conf(texto)


def _cadenas_de(x):
    """Las cadenas de las que habla un aviso (None si no se sabe)"""
    if x.get("cadenas"):  # tag, oligomer, disordered_ends, ends_unknown
        return x["cadenas"]
    if x.get("cadena"):  # mutation
        return [x["cadena"]]
    if x["tipo"] == "empty_site":
        return [s["cadena"] for s in x.get("sitios") or []]
    if x["tipo"] in ("ligand_incomplete", "ligand_names", "ligand_stereo", "ligand_other"):
        return [x["clave"].split(":")[0]] if x.get("clave") else None
    return None


def _preparar_puntos(args, rv):
    """Lo que usan los puntos de la portada: los avisos de la fuente por tipo y los de cadenas que no se montan"""
    fte, elegidas, sitios = rv.fte, rv.elegidas, rv.sitios
    with open(args.pdb, errors="replace") as f:  # de un sistema montado (sistema_red.desmontar en el portal)
        rehecho = [ln[len("REMARK 999 makep:"):].strip() for ln in f if ln.startswith("REMARK 999 makep:")]
    info = fte.get("avisos_info") or []
    por_tipo = {}
    for x in info:
        por_tipo.setdefault(x["tipo"], []).append(x)
    puntos = []
    # los de cadenas que no se montan (chains = A): van con chains, no en un punto suyo
    # (los de un grupo covalente esencial no: son del punto de [ligands], donde hay que decidir. Con chains = A en
    # 6LU7 los WARNING de HETATM del N3 remitían al punto de chains)
    # (ni las notas de los nucleótidos a los que les faltan pesados: no llevan punto, nota_nucleotido)
    fuera = [x["texto"] for x in info if elegidas is not None and _cadenas_de(x) and not nota_nucleotido(x)
             and not set(_cadenas_de(x)) & elegidas
             and not (x["tipo"] == "ligand_covalent" and x.get("resn") in rv.esenciales)]
    # y las distancias raras de los sitios metálicos de esas cadenas
    fuera += [f"metal:{st['clave']}" for st in sitios if elegidas is not None
              and (raras_vistas(st) or texto_sin_ligando(st)[1] or st.get("n_cadena"))
              and st["residuo"]["cadena"] not in elegidas]
    # dónde están esos avisos enteros (SOURCE, HETATM, METALS): el "see" del punto que los junta
    seccion_de = dict({x["texto"]: fuente.seccion_de_aviso(x["tipo"]) for x in info},
                      **{k: "METALS" for k in fuera if k.startswith("metal:")})
    ver_fuera = ", ".join(dict.fromkeys(["SOURCE"] + [seccion_de.get(k, "SOURCE") for k in fuera]))
    rv.rehecho, rv.info, rv.por_tipo, rv.puntos, rv.fuera = rehecho, info, por_tipo, puntos, fuera
    rv.seccion_de, rv.ver_fuera = seccion_de, ver_fuera


def _puntos_conf(rv):
    """CHECK IN system.conf: un punto por decisión, en el orden del fichero"""
    motivos_conf, punto, g, ver_fuera, textos = rv.motivos_conf, rv.punto, rv.g, rv.ver_fuera, rv.textos
    fuera, seccion_de, por_tipo, quitar, quitar_lig = rv.fuera, rv.seccion_de, rv.por_tipo, rv.quitar, rv.quitar_lig
    desordenados, valor_desordenados, alguno_aviso = rv.desordenados, rv.valor_desordenados, rv.alguno_aviso
    dentro, extremos, fte, grupos, cadenas = rv.dentro, rv.extremos, rv.fte, rv.grupos, rv.cadenas
    caps_pdb, dadas, aditivos, nombres_lig = rv.caps_pdb, rv.dadas, rv.aditivos, rv.nombres_lig
    parametros, planes, publicado, con_metal = rv.parametros, rv.planes, rv.publicado, rv.con_metal
    fuera_cov, filas_prot, lineas_prot, de_metal = rv.fuera_cov, rv.filas_prot, rv.lineas_prot, rv.de_metal
    ss_dudosos, ss_artefacto, covalentes_dentro = rv.ss_dudosos, rv.ss_artefacto, rv.covalentes_dentro
    en_metals, propuestas, coordina, relax_de = rv.en_metals, rv.propuestas, rv.coordina, rv.relax_de
    lejos_de, elegidas, monta = rv.lejos_de, rv.elegidas, rv.monta
    # [general]: chains y remove, los de la configuración que se describe (rv.monta). Con --again, si la propuesta es
    # otra, como propuesta con su motivo (valor_propuesto). Antes el valor y el motivo de la propuesta, como si
    # fueran los de system.conf
    chains_vista = monta.general.get("chains", "all")
    if "chains" in motivos_conf:
        propuesto = g["chains"]
        punto(0, "[general]", valor_propuesto("chains", chains_vista, propuesto, motivos_conf["chains"]), ver_fuera,
              textos("assembly_subset") + fuera, "!", "chains")
    elif fuera:
        punto(2, "", f"{fuente.plural(len(fuera), 'warning')} about chains that chains = {chains_vista} leaves out "
              "(not built)", ", ".join(dict.fromkeys(seccion_de.get(k, "SOURCE") for k in fuera)), fuera, " ")
    partes, largos = [], []
    if "remove" in motivos_conf:
        propuesto = g["remove"]
        partes.append(valor_propuesto("remove", monta.general.get("remove", ""), propuesto, motivos_conf["remove"]))
        largos += [x["texto"] for x in por_tipo.get("tag", []) if quitar and x["texto"] not in fuera]
        largos += [x["texto"] for x in por_tipo.get("ligand_incomplete", []) if x.get("clave") in quitar_lig]
        if rv.sin_cp_quitados:  # los residuos sin cadena principal: su aviso, con el punto (no aparte)
            largos += [x for x in textos("no_backbone") if x not in fuera]
    if desordenados:
        partes.append(f"{', '.join(fuente.tramos_claves(x['claves']) for x in desordenados)} have pLDDT < "
                      f"{fuente.PLDDT_DESORDEN} (disordered): in MD they wander and make the box bigger. To leave them "
                      f"out, uncomment \"# remove = {valor_desordenados}\" and add "
                      + ", ".join(f"{x['cadena']}:{x['lado']}" for x in desordenados) + " to caps")
        largos += [x for x in textos("disordered_ends") if x not in fuera]
    if rv.sin_uniprot:
        partes.append(f"{rv.quitar_sin_uniprot} are end residues not in UniProt, kept (the chain was matched to "
                      "UniProt by similarity): part of the protein or a tag. To leave them out, uncomment "
                      f"\"# remove = {rv.valor_sin_uniprot}\" in place of the remove line above it"
                      + (f" and add {', '.join(rv.caps_sin_uniprot)} to caps" if rv.caps_sin_uniprot else ""))
        largos += [x for x in textos("tag") if x not in fuera and x not in largos]
    for x in rv.fusiones:
        partes.append(f"{x['nombre']} {x['quitar']} is fused into the chain to crystallize it and holds the protein "
                      "around it (in a GPCR, the cytoplasmic ends of TM5 and TM6). It stays in the run. To leave it "
                      "out, uncomment its \"# remove\" line" + caps_fusion(x, g))
        largos.append(x["texto"])
    if partes:
        punto(0, "[general]", ". ".join(partes), ", ".join(dict.fromkeys(seccion_de.get(k, "SOURCE") for k in largos))
              or "HETATM", largos,
              alguno_aviso(largos), "remove")
    # caps (V5b.3): lo que se cierra y lo que lleva cap, de lo que se monta (rv.monta.inventario y registro_lado); la
    # propuesta, con el valor en uso si system.conf tiene otro (prefijo_caps). Antes, de los huecos de todo el PDB y de
    # la propuesta: 'caps = gaps: 12 gaps ... closed' en 1H8D, con 1 de 2 cerrado
    # (sin caps en la vista, nada de ellos: una vista a medias)
    caps_uso, caps_vista = monta.general.get("caps", ""), getattr(monta, "caps", None)
    regs_ext = registros_extremos(caps_vista) if caps_vista else {}
    caps_prop = getattr(rv, "caps_propuesta", caps_uso)
    if dentro:
        punto(0, "[general]", punto_huecos(monta.inventario, prefijo_caps("gaps", caps_uso, caps_prop),
                                           rv.foco["cerca"]), "CHAINS", ["caps:gaps"], " ", "caps")
    # los extremos de la propuesta cuyas cadenas se montan, cada uno con su registro en lo que se monta (no los de
    # cadenas que no se montan: 5TWA con chains = A)
    del_punto = extremos_del_punto(extremos, monta) if caps_vista else [(x, None) for x in extremos]
    if del_punto:  # las copias de la misma proteína con el mismo motivo, juntas (B-G:336)
        juntos, peptidos = {}, {}
        for x, _ in del_punto:
            cad, lado = x.split(":")
            e = fte["extremos"][cad][lado]
            if e.get("peptido"):  # un péptido sintético (1XJ7 B): sus dos extremos en una frase
                peptidos.setdefault(cad, []).append(x)
                continue
            juntos.setdefault((grupos.get(cad, cad), lado, fuente.con_plantilla(e["clave"], cad),
                               fuente.con_plantilla(e["motivo"], cad)), []).append(cad)
        frases = [f"{clave} is not an end of the protein ({motivo})".replace(fuente.PLANTILLA,
                                                                              fuente.tramo_cadenas(cs, cadenas))
                  for (_, _, clave, motivo), cs in juntos.items()]
        frases += [f"{' and '.join(xs)}: chain {cad} is a peptide of "
                   f"{fuente.plural(fte['extremos'][cad][xs[0].split(':')[1]]['peptido'], 'residue')} that is not in "
                   "UniProt (its DBREF names the PDB entry itself), as a rule a synthetic piece of a longer protein "
                   "where its ends are not charged" for cad, xs in peptidos.items()]
        # (y los que caps pide y el build no escribe, y los que no se podrían escribir, con su motivo: de la vista. La
        # biología del extremo es evidencia; que acaben en un ACE/NME neutro, solo si alguno se escribe o se podría)
        regs = [reg for _, reg in del_punto if reg]
        frases += [frase_extremo(reg) for reg in regs if reg["estado"] == LADO_FALTA]
        frases += [frase_extremo_imposible(reg) for reg in regs if reg["estado"] == LADO_IMPOSIBLE]
        neutros = not regs or any(x["estado"] not in (LADO_FALTA, LADO_IMPOSIBLE) for x in regs)
        punto(0, "[general]", prefijo_caps(", ".join(x for x, _ in del_punto), caps_uso, caps_prop) + ": "
              + ". ".join(frases) + (". Neutral ACE/NME ends where the chain is cut" if neutros else ""), "SOURCE",
              ["caps:ends"], " ", "caps")
    if caps_pdb and "caps" not in dadas:
        # la parte propuesta del prefijo, con otro caps en system.conf: solo los lados que usarían sus ACE/NME con la
        # propuesta y las chains y el remove en uso (rv.monta_caps; V5B3-R6: no B:N de 1SPD con chains = A). Todos los
        # del PDB y por qué no se usan, aparte (la evidencia, punto_caps_pdb)
        vista_prop = getattr(getattr(rv, "monta_caps", None), "caps", None)
        partes = list(caps_pdb) if mismos_caps(caps_uso, caps_prop) or not vista_prop else [
            k for k, xs in caps_pdb.items()
            if any(y["usado"] and f"{y['nombre']} {y['clave']}" in xs for y in vista_prop["del_pdb"])]
        punto(0, "[general]", punto_caps_pdb((caps_vista or {}).get("del_pdb") or [],
                                             [x for xs in caps_pdb.values() for x in xs],
                                             prefijo_caps(", ".join(partes), caps_uso, caps_prop)),
              "CHAINS", ["caps:pdb"], " ", "caps")
    callados = set()  # avisos que no van en la portada
    callados.update(x["texto"] for x in por_tipo.get("ligand_incomplete", []) if nota_nucleotido(x))  # solo en HETATM
    for x in por_tipo.get("ends_unknown", []):
        # todos sus extremos con el ACE/NME del PDB en lo que se monta (la vista: antes, la propuesta y una regex sobre
        # el texto del aviso)
        suyos = (getattr(rv, "extremos_sin_decidir", None) or {}).get(x["texto"]) or []
        if suyos and all(regs_ext.get(f"{c}:{lado}", {}).get("estado") == LADO_DEL_PDB for c, lado in suyos):
            callados.add(x["texto"])
        elif x["texto"] not in fuera:
            punto(0, "[general]", x["texto"], "SOURCE", [x["texto"]], " ", "caps")
    if "membrane" in motivos_conf:
        punto(0, "[general]", f"membrane = {g['membrane']}: {motivos_conf['membrane']}", "MEMBRANE",
              textos("membrane"), "!", "membrane")
    if "crystal_waters" in motivos_conf:
        # el valor de la configuración que se describe (rv.monta), y el de la propuesta, si es otro, como propuesta.
        # El motivo ya dice lo que monta la vista (_propuesta)
        cw, propuesto = rv.monta.general.get("crystal_waters", "no"), g["crystal_waters"]
        punto(0, "[general]", f"crystal_waters = {cw}" + (f" ({propuesto} proposed)" if propuesto != cw else "")
              + f": {motivos_conf['crystal_waters']}", "HETATM", ["crystal_waters"], " ", "crystal_waters")
    # [ligands]
    if aditivos:
        por_aditivo = {}
        for r in aditivos:
            por_aditivo.setdefault(r["resn"], []).append(r)
        otros = [f"{n}: {su.motivo_aditivo(n, rv.fte.get('cristalizacion'))}" for n in por_aditivo
                 if n in su.MOTIVO_ADITIVO]
        punto(0, "[ligands]", ", ".join(f"{n} {tramos_residuos(rs)}" if len(rs) <= 2 else f"{n} x{len(rs)}"
                                        for n, rs in por_aditivo.items())
              + (" = no (crystallization additives" if len(otros) < len(por_aditivo) else " = no (")
              + ". ".join([""] * (len(otros) < len(por_aditivo)) + otros) + ")", "HETATM")
    # [ligands]: los grupos covalentes esenciales que el build no puede montar, sin línea: hay que decidir
    if rv.esenciales:
        partes, vias, en_la_cadena = [], [], False
        for n, d in rv.esenciales.items():
            # las copias de las cadenas que se montan (el RET B:978 de 1F88 con chains = A no) o, sin ninguna, todas.
            # Las de la vista (con --again, las del system.conf del usuario)
            ks = [x for x in d["claves"] if x.split(":")[0] in monta.cadenas] or d["claves"]
            k = ks[0] + (f" (and {len(ks) - 1} more)" if len(ks) > 1 else "")
            # la vía, la de la copia que se dice (antes la de la primera: con chains = B, los residuos de la A)
            vias.append(d["vias"][ks[0]])
            # parte de la cadena, por nombre: lo unido a uno que lo es (un ZZZ al OH del CRO) no lo es él (antes se
            # decidía por grupo y el review caía con StopIteration al buscar sus enlaces peptídicos). Y el motivo y los
            # enlaces, los de la copia que se dice (antes los de la primera: "0G6 B:300 ... is covalently bound to HIS
            # A:57")
            ec = rv.en_cadena.get(ks[0])
            if ec:
                partes.append(f"{n} {k} is part of the chain (peptide bonds to {ec['C']['otro']['resn']} "
                              f"{ec['C']['otro']['clave']} and {ec['N']['otro']['resn']} {ec['N']['otro']['clave']})")
                en_la_cadena = True
            else:
                partes.append(f"{n} {k} ({d['motivos'][ks[0]].split(' (')[0]}) is covalently bound to "
                              f"{su.texto_enlace(d['enlaces'][ks[0]], n)}")
        nombres = list(rv.esenciales)
        uno = len(nombres) == 1
        # el péptido que se propone fuera con ellos (chains): X = no lo deja fuera también. Solo si la vista lo deja
        # fuera (con --again y su cadena en chains, se monta)
        pep = [c for c, ligs in rv.peptidos_fuera.items() if any(r["resn"] in rv.esenciales for r in ligs)
               and c not in monta.cadenas]
        sin_el = (" (the chain capped where it is cut: not the whole protein)" if en_la_cadena
                  else " (then the run is not of what is studied)")
        if pep:
            sin_el = (f" and without the peptide between them, chain {', '.join(pep)}, left out by chains = "
                      f"{chains_vista}" + sin_el)
        # la vía: la de su caso. Con varios, sin la general si hay otra (el 02J de 6LU7, el otro extremo del N3)
        vias = list(dict.fromkeys(vias))
        vias = [v for v in vias if v[0]] or vias
        punto(0, "[ligands]", ". ".join(partes) + f". makep cannot build {'it' if uno else 'them'}: decide. Without a "
              f"line for {', '.join(nombres)} in [ligands] the build does not go on. "
              + ", ".join(f"{n} = no" for n in nombres) + f" build{'s' if uno else ''} the system without "
              + ("it" if uno else "them") + sin_el + ". " + ". ".join(texto_via(v, uno) for v in vias),
              "HETATM", [x["texto"] for x in por_tipo.get("ligand_covalent", []) if x.get("resn") in rv.esenciales
                         and x["texto"] not in fuera], "!")
    # [ligands]: los que se quedan sin ninguna copia por remove
    fuera_remove = getattr(rv, "fuera_remove", {})
    for n, (donde, claves) in fuera_remove.items():
        if rv.again:  # lo que escribió el usuario: lo mismo que dirá el build (su.avisos_conf)
            if rv.monta.ligands.get(n) == "yes":
                punto(0, "[ligands]", f"{n} = yes but {donde} ({', '.join(claves)}): nothing of {n} is built", "HETATM",
                      [], "!")
            continue
        punto(0, "[ligands]", f"{n} = no: {donde} ({', '.join(claves)}). To build it, take one out of remove and set "
              f"{n} = yes", "HETATM")
    # [parameters]
    partes, alarma, por_hacer, largos = [], False, False, []
    # los que system.conf deja fuera (X = no) no piden parámetros (5PTI con --again: con UNX = no, el review seguía
    # pidiendo UNX = bcc), ni los que no tienen ninguna copia que montar
    fuera_conf = set(getattr(rv, "ligandos_no", ())) | set(fuera_remove)
    for n in nombres_lig:
        if parametros[n] or n in su.ADITIVOS or n in fuera_conf:
            continue
        pl = planes.get(n)
        if pl and not pl["error"]:
            de_h = pl.get("fuente") == "estructura"
            partes.append(f"{n} = {pl['metodo']}" + (f", already made (parameters/{n}/)" if pl["hecho"] else "")
                          + f": charge {pl['carga']:+d} "
                          + (f"from its own H ({', '.join(pl['motivos']) or 'neutral'})"
                             + (". With the same H it could be " + " or ".join(f"{x:+d}" for x in pl["otras"])
                                + f": {n} = {pl['metodo']} charge=<n> if so" if pl["otras"] else "")
                             if de_h else f"{en_ph(pl)} ({', '.join(pl['motivos']) or 'as in the CCD'})")
                          + texto_hidroxamato(n, pl)
                          + (". Published parameters exist: better those" if n in publicado else ""))
            por_hacer = por_hacer or not pl["hecho"]
        elif n in con_metal and n in su.CLUSTERS:
            partes.append(f"{n} = mcpb: Fe-S cluster, its parameters come from MCPB.py ([metals])")
        elif n in con_metal:
            partes.append(f"{n} = missing: cofactor with a metal, makep cannot make them (give the published ones)")
            alarma = True
        elif n in fuera_cov or n in rv.fuera_cadenas:  # un esencial que espera a que se decida: el punto de [ligands]
            continue
        elif pl and pl.get("covalente"):  # el aviso entero en HETATM, con el punto de [bonds]
            partes.append(f"{n} = missing: covalently bound, it needs the parameters of its bonded form (the [bonds] "
                          "item below)")
            alarma = True
        else:
            partes.append(f"{n} = missing: " + (f"makep cannot make them ({pl['error']})" if pl else "not found"))
            alarma = True
            # sus copias incompletas son el motivo (las que no se proponen en remove)
            largos += [x["texto"] for x in por_tipo.get("ligand_incomplete", []) if x.get("resn") == n
                       and x.get("clave") not in quitar_lig and x["texto"] not in fuera and not nota_nucleotido(x)]
    if partes:
        piden = [n for n in nombres_lig if n not in fuera_conf]
        de_h = any((planes.get(n) or {}).get("fuente") == "estructura" for n in piden)
        punto(0, "[parameters]", ". ".join(partes) + (
            (". makep makes them (makep system params, or build first)" if de_h else
             ". makep makes them from the CCD (makep system params, or build first)") if por_hacer else ""),
              "HETATM", largos, "!" if alarma or any((planes.get(n) or {}).get("otras") or texto_hidroxamato(
                  n, planes.get(n)) for n in piden) else " ")
    # [protonation]: lo de cerca del foco, primero
    cerca, en_foco = rv.foco["cerca"], lambda k: en_el_foco(k, rv.foco["cerca"], cadenas)
    dudosas = sorted([f for f in filas_prot if f["tipo"] == "dudoso"], key=lambda f: f["clave"] not in cerca)

    def corto(f):  # el pKa del que sale el estado (sin ligandos) y, si cambia, el de con ligandos (antes solo ese)
        if f.get("sin_ligandos"):  # el estado sale del pKa con ligandos: los dos pKa y el estado de sin ellos
            return fuente.junto(f"{f['clave']} {f['estado']} {f['pka_lig']} with ligands") + " " + fuente.junto(
                f"({f['sin_ligandos']} {f['pka']} without)")
        return fuente.junto(f"{f['clave']} {f['estado']} {f['pka']}".strip()
                            + (f" ({f['pka_lig']} with ligands)" if f["pka_lig"] else ""))
    if lineas_prot:
        if not dudosas:
            texto = f"{len(lineas_prot)} entries, none doubtful"
        elif len(dudosas) > 8:
            primeras = sorted(plegar_filas(dudosas, grupos, cadenas)[0],
                              key=lambda f: (not en_foco(f["clave"]), f.get("orden") or (9, 9)))[:4]
            texto = (f"{len(dudosas)} doubtful of {len(lineas_prot)}. First: "
                     + ", ".join(corto(f) for f in primeras) + " (state, pKa). The list is in PROTONATION")
        else:
            texto = (f"{len(dudosas)} doubtful of {len(lineas_prot)}: "
                     + ", ".join(corto(f) for f in dudosas) + " (state, pKa)")
        de_lig = [f for f in filas_prot if f.get("sin_ligandos")]
        if de_lig:  # la propuesta no es la del pKa sin ligandos: dicho en la portada, no solo "doubtful"
            texto += (". In the pocket of a ligand that is built the state is the one of the pKa with ligands: "
                      + ", ".join(fuente.junto(f"{f['clave']} {f['estado']}") + f" (not {f['sin_ligandos']})"
                                  for f in de_lig[:6]) + (" ..." if len(de_lig) > 6 else ""))
        con_sin_h = [f for f in filas_prot if f.get("sin_h")]
        if con_sin_h:  # un carboxilato pegado a un aceptor sin H: puede ser ASH/GLH (se avisa, no se cambia)
            texto += (". A carboxylate next to an acceptor without H (one of the two has an H, it may be ASH or GLH): "
                      + ", ".join(fuente.junto(f["clave"]) + f" ({f['sin_h']})" for f in con_sin_h[:4])
                      + (" ..." if len(con_sin_h) > 4 else ""))
        if rv.alternativas:
            pares = [n for n, _, f in rv.alternativas if f.get("par")]
            cats = [n for n, _, f in rv.alternativas if f.get("catalitico") and f["tipo"] != "dudoso"]
            texto += (f". Near the focus, {', '.join(n for n, _, _ in rv.alternativas)}: their other state as "
                      f"{'states' if rv.fork else 'commented states'} at the end of "
                      f"{rv.nombre_conf}, to simulate both and compare"
                      + (f" ({', '.join(pares)}: a coupled pair whose copies touch, each with the state of the other)"
                         if pares else "")
                      + (f" ({', '.join(cats)}: catalytic in UniProt, not doubtful)" if cats else ""))
        if rv.fork_sin_metal:  # los de un sitio de metal vacío no hacen estados
            ks = rv.fork_sin_metal
            texto += (f". {', '.join(ks)} {'is' if len(ks) == 1 else 'are'} near the focus but in an empty metal site: "
                      "no state with the other charge (that depends on the metal, which is not in the model)")
        if rv.sin_amber:
            texto += (". " + fuente.plural(len(rv.sin_amber), "residue") + " in a state Amber does not have, built as "
                      "the usual one: " + ", ".join(f"{k} {b} {p:.1f}" for k, b, p in rv.sin_amber[:4])
                      + (" ..." if len(rv.sin_amber) > 4 else "") + " (own parameters, or another pH)")
        punto(0, "[protonation]", texto, "PROTONATION", ["protonation"],
              "!" if rv.sin_amber else "?" if dudosas else " ")
    if rv.giros:
        tipos = {}
        for k, (resn, _) in sorted(rv.giros.items(), key=lambda x: x[0] not in cerca):
            tipos.setdefault(resn if resn in tautomeros.CON_H_CARBOXILO else su.BASE.get(resn, resn), []).append(k)
        punto(0, "[flips]", f"{fuente.plural(len(rv.giros), 'side chain')} flipped 180 deg for better H bonds ("
              + ", ".join(f"{b} {', '.join(ks[:6])}{' ...' if len(ks) > 6 else ''}" for b, ks in sorted(tipos.items()))
              + "): the C and N of a His ring, or the O and N of an amide, can be swapped in a structure"
              + (", and the H of an ASH or GLH goes on the O of its carboxyl with the better H bonds"
                 if any(b in tautomeros.CON_H_CARBOXILO for b in tipos) else ""), "PROTONATION",
              ["flips"], " ")
    # [bonds]: los disulfuros con una Cys de un sitio metálico (el aviso entero en DISULFIDES)

    def con_item(k, numero_de):
        """'[4Fe-4S] cluster 2 (Q30W71, item 5)': el ligando del sitio de una Cys, con el punto de su sitio vacío (de
        UniProt o de las estructuras homólogas)"""
        texto = de_metal[k]
        vacio = next((x["texto"] for x in por_tipo.get("empty_site", []) for s in x.get("sitios") or []
                      if k in s["residuos"]), None) or next(
            (x["texto"] for x in por_tipo.get("homolog_site", []) if k in homologas.dadores_sitio(x["sitio"])), None)
        n = numero_de.get(vacio)
        if not n:
            return texto
        return texto[:-1] + f", item {n})" if texto.endswith(")") else texto + f" (item {n})"
    for a, b, d in ss_dudosos:
        largo = next(x["texto"] for x in por_tipo.get("disulfide_metal", []) if (x.get("a"), x.get("b")) == (a, b))
        # el artefacto: lo que hace el build con su línea (punto_artefacto)
        if (a, b, d) in ss_artefacto:
            punto(0, "[bonds]", lambda numero_de, a=a, b=b, d=d: punto_artefacto(
                a, b, d, rv.monta, con_item(a, numero_de), con_item(b, numero_de)), "DISULFIDES", [largo], "!")
            continue
        # "is built as a disulfide" solo si la vista lo hace: si no, por qué no
        sin_hacer = enlace_sin_hacer(f"{a}@SG", f"{b}@SG", rv.monta)
        punto(0, "[bonds]", lambda numero_de, a=a, b=b, d=d, s=sin_hacer: (
            f"{a}@SG = {b}@SG ({d:.2f} Å) " + (f"is not built ({s}), but " if s else "is built as a disulfide, but ")
            + _unen(a, b, lambda k: con_item(k, numero_de), de_metal)
            + (": maybe an artifact of the model" if s else
               ": maybe an artifact of the model. Comment its line for free Cys")), "DISULFIDES", [largo], "!")
    # [bonds]: los disulfuros de más de 2,5 Å que se proponen porque la cabecera o las otras copias los tienen, y los
    # de la cabecera que no se proponen (SG lejos)
    declarados = [(a, b, d) for a, b, d in rv.ss if (a, b) in rv.ss_origen]
    if declarados:
        quien = ("the header (SSBOND), UniProt or the other copies have it"
                 if any(rv.ss_origen[(a, b)] == "uniprot" for a, b, _ in declarados)
                 else "the header (SSBOND) or the other copies have it")
        punto(0, "[bonds]", f"{fuente.plural(len(declarados), 'disulfide')} beyond 2.5 Å proposed because {quien}: "
              + ", ".join(f"{a} - {b} ({d:.2f} Å)" for a, b, d in declarados),
              "DISULFIDES", ["ss_declarados"], " ")
    for x in por_tipo.get("disulfide_far", []) + por_tipo.get("disulfide_shared", []):
        punto(0, "[bonds]", x["texto"], "DISULFIDES", [x["texto"]], "!")
    # [bonds]: los ligandos unidos covalentemente, uno por nombre (el aviso entero de cada copia en HETATM). Los
    # esenciales que no se pueden montar, no: van en el punto de [ligands] (hay que decidir)
    # Ni los que se quedan sin copias por remove (el suyo, arriba: no hay enlace que montar)
    covalentes_dentro = [e for e in covalentes_dentro if e["ligando"]["resn"] not in rv.esenciales
                         and e["ligando"]["resn"] not in fuera_remove]
    if covalentes_dentro:
        claves_cov = {e["ligando"]["clave"] for e in covalentes_dentro}
        por_resn_cov = {}
        for e in covalentes_dentro:
            por_resn_cov.setdefault(e["ligando"]["resn"], []).append(e)
        partes = []
        for resn, es in por_resn_cov.items():
            e = fuera_cov.get(resn) or next((x for x in es if su.enlace_construible(x)), es[0])
            n_copias = len({x["ligando"]["clave"] for x in es})
            cual = (f"{resn} {e['ligando']['clave']}" + (f" (and {n_copias - 1} more)" if n_copias > 1 else "")
                    + f" to {su.texto_enlace(e)}")
            # el enlace entre dos ligandos que hace la vista (una línea que el usuario activó), no la propuesta
            hecho_lig = e["otro"]["tipo"] != "proteina" and not enlace_sin_hacer(*su.linea_enlace(e).split(" = "),
                                                                                  rv.monta)
            # y el activo que la vista aparta (chains sin la cadena del disacárido), con por qué
            apartado_lig = (e["otro"]["tipo"] != "proteina" and not hecho_lig
                            and estado_linea(*su.linea_enlace(e).split(" = "), rv.monta) != NO_EN_BONDS)
            if all(x["ligando"]["clave"] in rv.en_cadena for x in es):
                partes.append(f"{resn} {e['ligando']['clave']}"
                              + (f" (and {n_copias - 1} more)" if n_copias > 1 else "")
                              + " is part of the chain (peptide bonds to the residues before and after it), which "
                              f"makep cannot build: proposed out ([ligands] {resn} = no), the chain capped there")
            elif hecho_lig:
                partes.append(f"{cual}: two ligands bonded to each other, its line {su.linea_enlace(e)} active in "
                              "[bonds] and made now, they need the parameters of the whole molecule (makep cannot "
                              "make them)")
            elif apartado_lig:
                por_que_lig = enlace_sin_hacer(*su.linea_enlace(e).split(" = "), rv.monta)
                partes.append(f"{cual}: two ligands bonded to each other, its line active in [bonds] but not made "
                              f"now ({por_que_lig})")
            elif resn in fuera_cov and e["otro"]["tipo"] != "proteina":
                # dos ligandos unidos (los GLC de la maltosa de 2RH1): no es un residuo modificado (antes "GLC bonded
                # by its C1 needs a modified residue")
                partes.append(f"{cual}: two ligands bonded to each other, they need the parameters of the whole "
                              f"molecule (makep cannot make them): proposed out ([ligands] {resn} = no)")
            elif resn in fuera_cov:
                partes.append(f"{cual} cannot be built ({e['otro']['resn']} bonded by its {e['atomo_otro']} needs a "
                              f"modified residue): proposed out ([ligands] {resn} = no)")
            elif su.enlace_construible(e) and enlace_sin_hacer(*su.linea_enlace(e).split(" = "), rv.monta):
                # el enlace que la vista no hace (ACM = no tras --again): lo encontrado y por qué no, sin CYX
                partes.append(f"{cual}: not made now ({enlace_sin_hacer(*su.linea_enlace(e).split(' = '), rv.monta)}), "
                              f"so {e['otro']['clave']} is not CYX")
            elif su.enlace_construible(e):
                partes.append(f"{cual}: in [bonds] ({e['otro']['clave']} as CYX), it needs the parameters of its bonded "
                              "form (makep cannot make them)")
            else:
                partes.append(f"{cual}: two ligands, commented in [bonds], they need the parameters of the whole "
                              "molecule")
        punto(0, "[bonds]", "Covalently bound ligands: " + ". ".join(partes), "HETATM",
              [x["texto"] for x in por_tipo.get("ligand_covalent", []) if x.get("clave") in claves_cov], "!")
    # [metals]: los que remove deja fuera. Con --again, las líneas del usuario (lo que dirá el build, su.avisos_conf)
    quitados = getattr(rv, "metales_remove", ())
    if quitados:
        punto(0, "[metals]", ", ".join(f"{st['resn']} {st['clave']}" for st in quitados)
              + (" is in remove: its line is commented, with how to build it" if len(quitados) == 1 else
                 " are in remove: their lines are commented, with how to build them"), "METALS")
    for k in su.metales_en_remove(rv.monta.conf, rv.lista) if rv.again else ():
        punto(0, "[metals]", f"{k} = {rv.monta.conf['metals'][k]} but {k} is in remove: the site is not built",
              "METALS", [], "!")
    # un punto por sitio con mcpb, uno para todos los nonbonded
    nonbonded = []
    for st in en_metals:
        if propuestas[st["clave"]][0] != "mcpb":
            nonbonded.append(st)
            continue
        por_estado = {}
        for _, clave, resn, _, _, tipo in st["enlaces"]:
            if tipo == "proteina":
                por_estado.setdefault(coordina.get(clave, (resn,))[0], [])
                if clave not in por_estado[coordina.get(clave, (resn,))[0]]:
                    por_estado[coordina.get(clave, (resn,))[0]].append(clave)
        try:
            carga_txt = " " + texto_carga_metal(st)
        except ValueError:
            carga_txt = ""
        texto = (f"{st['clave']} = mcpb: {st['resn']}{carga_txt}"
                 + "".join(f", {', '.join(ks)} as {e}" for e, ks in por_estado.items()))
        vistas = raras_vistas(st)
        if vistas:
            refs = {ref for *_, ref in vistas}
            texto += (". Unusual " + ", ".join(f"{m}-{at} {clave} {d:.2f} Å" + ("" if len(refs) == 1 else
                                                                                 f" (typical {ref:.2f})")
                                               for m, clave, _, at, d, ref in vistas)
                      + (f" (typical {refs.pop():.2f})" if len(refs) == 1 else "")
                      + (": relax proposed (GFN2-xTB first)" if st["clave"] in relax_de
                         else f": {causa_raras(st)}"))
        elif st["clave"] in relax_de:  # solo por átomos que cuelgan de un dador: de cuáles
            texto += f". relax proposed (GFN2-xTB first) for {texto_relax_agrupados(st)}"
        if st["clave"] in lejos_de:
            texto += (f". {_texto_lejos(lejos_de[st['clave']])}: left out of the site (the site is not formed in the "
                      f"model, relax does not bring {'it' if len(lejos_de[st['clave']]['dadores']) == 1 else 'them'} in)")
        sin_lig, aviso_lig = texto_sin_ligando(st, (lejos_de.get(st["clave"]) or {}).get("dadores") or ())
        if sin_lig:
            texto += ". " + sin_lig
        for x in dict.fromkeys(st.get("puentes") or ()):
            texto += ". " + x.split(" (")[0] + ": a bridging imidazolate, which Amber has no residue for"
        for corto, _ in dict.fromkeys(st.get("dadores_raros") or ()):
            texto += ". " + corto
        punto(0, "[metals]", texto, "METALS", [f"metal:{st['clave']}"],
              "!" if vistas or st["clave"] in lejos_de or aviso_lig or st.get("puentes")
              or st.get("dadores_raros") else " ")
    if nonbonded:
        por_resn = {}
        for st in nonbonded:
            por_resn.setdefault(st["resn"], []).append(st)
        texto = ", ".join(", ".join(f"{st['clave']} = nonbonded" for st in sts) + f" ({resn})"
                          for resn, sts in por_resn.items())
        raras = {}
        for st in nonbonded:
            el = st["residuo"]["atomos"][0]["elemento"]
            for m, clave, resn, at, d, ref in raras_vistas(st):
                raras.setdefault((el[0].upper() + el[1:].lower(), at[0], ref), []).append(d)
        if raras:
            texto += ". " + ", ".join(
                f"{len(ds)} unusual {m}-{x} distance{'s' if len(ds) > 1 else ''}, "
                + (f"{min(ds):.2f}-{max(ds):.2f}" if len(ds) > 1 else f"{ds[0]:.2f}") + f" Å (typical {ref:.2f})"
                for (m, x, ref), ds in raras.items())
            con_raras = [st for st in nonbonded if raras_vistas(st)]
            otro = [st["clave"] for st in con_raras if otro_ion(st)]
            partes = ["the structure is off there"] if len(otro) < len(con_raras) else []
            if otro:
                partes.append(f"{'In' if partes else 'in'} {', '.join(otro)} all the donors are farther than typical: "
                              "maybe another ion (a Na+, K+ or a water taken for it) or one of partial occupancy")
            texto += ": " + ". ".join(partes)
        puentes = list(dict.fromkeys(x for st in nonbonded for x in st.get("puentes") or ()))
        for x in puentes:
            texto += ". " + x.split(" (")[0] + ": a bridging imidazolate, which Amber has no residue for"
        dadores_raros = list(dict.fromkeys(x for st in nonbonded for x, _ in st.get("dadores_raros") or ()))
        for x in dadores_raros:
            texto += ". " + x
        punto(0, "[metals]", texto, "METALS", [f"metal:{st['clave']}" for st in nonbonded],
              "!" if raras or puentes or dadores_raros else " ")
    for st in rv.n_cadena:
        texto = su.texto_n_cadena(st)
        punto(0, "[metals]", f"{st['clave']} ({st['resn']}) not in [metals]: "
              + texto[len(f"{st['resn']} {st['clave']} is "):] + ". " + su.decision_n_cadena(st), "METALS",
              [f"metal:{st['clave']}"], "!")
    # [mutations]: los modificados sin parámetros de Amber, como su padre; los que monta Amber, en GOOD TO KNOW. Solo
    # los que se montan (la vista, V5a: antes los de las cadenas de la propuesta, y uno en remove se decía montado)
    amber, padre = modificados([r for r in monta.lista if r["tipo"] == "proteina"])
    if padre:
        # el que une un metal pierde lo que lo une (la KCX201 de la RuBisCO une el Mg2+ por su carbamato)
        claves_padre = {r["clave"] for r in padre}
        con_metal = sorted({f"{resn} {clave} binds {st['resn']} {st['clave']} by {atomo}" for st in rv.sitios
                            if st not in getattr(rv, "metales_remove", ())  # (uno en remove no se monta)
                            for _, clave, resn, atomo, _, _ in st["enlaces"] if clave in claves_padre})
        punto(0, "[mutations]", claves_modificados(padre) + ": modified amino acid" + ("s" if len(padre) > 1 else "")
              + " without Amber parameters, built as " + ", ".join(sorted({su.MODIFICADOS[r["resn"]] for r in padre}))
              + " (the modification is lost)"
              + (". " + ", ".join(con_metal[:2]) + (" ..." if len(con_metal) > 2 else "")
                 + ": without it the metal site changes" if con_metal else "")
              + (". SEC is a selenocysteine: as CYS the active site of a selenoenzyme (TrxR, GPx) is not the same"
                 if any(r["resn"] == "SEC" for r in padre) else "")
              + (". UNK is a residue whose amino acid is not known (built as ALA: its side chain is made up)"
                 if any(r["resn"] == "UNK" for r in padre) else ""),
              "CHAINS", ["mod:padre"], "!")
    if amber:
        punto(2, "", claves_modificados(amber) + ": modified amino acid" + ("s" if len(amber) > 1 else "")
              + " built with their Amber parameters (" + texto_modificados(amber) + ")" + texto_alias(amber),
              "CHAINS", ["mod:amber"], "!" if any(r.get("resn_fichero") for r in amber) else " ")
    muts = [x for x in fte["mutaciones"] if elegidas is None or x["cadena"] in elegidas]
    if muts:
        largos = [x["texto"] for x in por_tipo.get("mutation", []) if x.get("clave") in {m["clave"] for m in muts}]
        cortas = [fuente.mutacion_corta(x["ref_resn"], x["ref_num"], x["resn"]) for x in muts]
        if len(muts) == 1:
            x = muts[0]
            texto = (f"{cortas[0]} is an engineered mutation ({x['clave']} is {x['resn']}, "
                     f"{fuente.de_uniprot(x['acceso'])} has {x['ref_resn']}): the run is of the mutant. For the "
                     f"wild type, uncomment \"# {x['clave']} = {x['ref_resn']}\"")
        else:
            texto = (f"{len(muts)} engineered mutations (" + ", ".join(f"{c} {x['clave']}" for c, x in zip(cortas, muts))
                     + "): the run is of the mutant. For the wild type, uncomment their lines in [mutations]")
        punto(0, "[mutations]", texto, "SOURCE", largos, "!")
    rv.callados = callados


def _puntos_fuera_del_modelo(rv):
    """NOT IN THE MODEL: lo que se podría añadir (por defecto se monta el modelo como está)"""
    fte, por_tipo, fuera, faltan_sitio, punto = rv.fte, rv.por_tipo, rv.fuera, rv.faltan_sitio, rv.punto
    confianza = "pLDDT" if (fte.get("modelo") or {}).get("escala") == "plddt" else "local quality"
    for x in por_tipo.get("empty_site", []):
        if x["texto"] in fuera:
            continue
        sx = x.get("sitios") or []
        s0 = sx[0]
        datos = [", ".join(fuente.tramos_claves(s["residuos"]) for s in sx)]
        if s0.get("confianza") is not None:
            datos.append(f"{confianza} {s0['confianza']:g}")
        if s0.get("homologa"):
            datos.append(f"{s0['conservados']} of {len(s0['residuos']) + s0['fuera']} residues conserved")
        texto = (f"{fuente.nombre_sitio(s0)}: its site in "
                 + (f"the homolog {s0['acceso']}" if s0.get("homologa") else f"UniProt {s0['acceso']}")
                 + f" ({', '.join(datos)}) is empty")
        donde = ((". Structures with it: " + ", ".join(f"{e} ({' '.join(l)})" for e, l in x["estructuras"][:3])
                  if x.get("estructuras") else "")
                 + (f". Homologous structures have it there ({fuente.plural(x['estructura_homologa']['entradas'], 'structure')}"
                    f", best {x['estructura_homologa']['mejor']['plantilla']} "
                    f"{x['estructura_homologa']['mejor']['cadena_t']} with site RMSD "
                    f"{x['estructura_homologa']['mejor']['rmsd']:.1f} Å: HOMOLOGS)" if x.get("estructura_homologa")
                    else ""))
        en_conf = any(s in faltan_sitio for s in sx)
        if fuente.sitio_que_falta(x):  # el sitio de un metal o un cluster que importa: un aviso en CHECK IN
            # qué pasa sin él y qué se hace: otro review con --transplant, no una línea de system.conf (antes el texto
            # del opcional, que no decía ni lo uno ni lo otro)
            punto(0, "[metals]", texto + ": built as it is, the run is of the protein without it (the residues that "
                  "bind it in their free state: a structural site can lose its fold, a catalytic one does not work)"
                  + donde
                  + (f". To add it, review again with --transplant {x['trasplante']} (the command is below: it is not "
                     "a line of system.conf" + (", which only lists the site, commented, under [metals])" if en_conf
                                                else ")") if x.get("trasplante") else
                     ". makep has no structure to copy it from: put it in the PDB and review again"
                     + (". system.conf lists the site, commented, under [metals]" if en_conf else "")),
                  "SOURCE", [x["texto"]], "!")
        else:
            # por qué no es un aviso aunque sea un metal (fuente.sitio_que_falta)
            motivo = (f". UniProt says of it: {next(s['nota'] for s in sx if s.get('nota'))}. One copy alone does not "
                      "hold it" if x.get("compartido") else
                      f". The site of {', '.join(x['con_sustrato'])} is empty too: add both or none"
                      if x.get("con_sustrato") else "")
            punto(1, "starting PDB", texto + motivo + donde
                  + (f". To add it: --transplant {x['trasplante']}" if x.get("trasplante") else "")
                  + (". system.conf lists it, commented, under [metals]" if en_conf else ""),
                  "SOURCE", [x["texto"]], "+")
    for x in por_tipo.get("homolog_site", []):
        if x["texto"] not in fuera:
            punto(1, "starting PDB", homologas.texto_punto(x["sitio"]), "HOMOLOGS", [x["texto"]], "+")
    for x in por_tipo.get("oligomer", []):
        if x["texto"] in fuera:
            continue
        o = x if "n" in x else fte["oligomero"]
        k = o["n"] - o["copias"]
        # las copias que faltan, con aviso como las que sobran: deciden lo que se simula
        punto(0, "[general]", f"the other {'copy' if k == 1 else f'{k} copies'} of the homo {o['n']}-mer: "
              f"{o['uniprot']}. The interfaces and sites between copies are not simulated"
              + (f". To add {'it' if k == 1 else 'them'}: review again with --transplant {x['trasplante']} (a command, "
                 "not a line of system.conf)" if x.get("trasplante") else ""),
              "SOURCE", [x["texto"]], "!", "chains")
    for x in por_tipo.get("assembly_symmetry", []):
        e = fte["ensamblaje"]
        movidas, fuera_fichero = e.get("movidas", e["copias"]), e.get("fuera_fichero") or []
        de_sim = e.get("de_simetria") or e["cadenas"]
        # cuántas copias más de esas cadenas (antes "the 2 copies of A, C", que en 6LU7 se leía como cuatro copias: es
        # una copia más de A y de C)
        veces = movidas // len(de_sim) if de_sim and movidas % len(de_sim) == 0 else None
        cuantas = ("one more copy" if veces == 1 else f"{veces} more copies" if veces else
                   f"{movidas} more chains, copies")
        partes = ([f"{cuantas} of {', '.join(de_sim)} made with crystal symmetry"] if movidas else []) \
            + ([f"{', '.join(fuera_fichero)} (not in the file)"] if fuera_fichero else [])
        # el nombre del oligómero cuenta todas las cadenas, también los péptidos (6LU7, "tetrameric": un dímero de la
        # proteasa con un péptido en cada copia)
        n_de = {}
        for r in getattr(rv, "prot", None) or []:
            n_de[r["cadena"]] = n_de.get(r["cadena"], 0) + 1
        peps = [c for c in e["cadenas"] if 0 < n_de.get(c, 0) <= fuente.PEPTIDO_MAX
                and any(n_de.get(o, 0) > fuente.PEPTIDO_MAX for o in e["cadenas"])]
        texto = (f"biological assembly {e['id']} ({e.get('oligomero') or '?'}"
                 + (f", counting the peptide{'s' if len(peps) > 1 else ''} {', '.join(peps)}" if peps else "")
                 + f"), {e.get('total', '?')} chains: {' and '.join(partes)}")
        hacer = (f"To build the copies, review again with --transplant {x['trasplante']}" if x.get("trasplante") else
                 "makep does not build them yet")
        if fuente.oligomero_obligado(x):  # el de los autores: un aviso en CHECK IN
            punto(0, "[general]", f"{texto}: not in the model, so the run is not the assembly the authors give. In an "
                  "oligomer a copy can need the others: residues of one copy in the sites of another, the interfaces "
                  f"that hold its fold. {hacer}" + (" (the command is below: it is not a line of system.conf)"
                                                    if x.get("trasplante") else ""),
                  "SOURCE", [x["texto"]], "!", "chains")
        else:  # el de un programa (PISA...): también un aviso
            punto(0, "[general]", f"{texto}: not in the model. The interfaces and sites between copies are not "
                  f"simulated. {hacer}" + (" (a command, not a line of system.conf)" if x.get("trasplante") else ""),
                  "SOURCE", [x["texto"]], "!", "chains")


def _puntos_saber(rv):
    """GOOD TO KNOW: avisos primero, y lo que no tiene su sitio en los otros puntos"""
    partidas, punto, por_tipo, avisos, rehecho = rv.partidas, rv.punto, rv.por_tipo, rv.avisos, rv.rehecho
    trasplantado, faltan, bolsillo, prot, fte = rv.trasplantado, rv.faltan, rv.bolsillo, rv.prot, rv.fte
    sitios, en_metals, fuera, puntos, info = rv.sitios, rv.en_metals, rv.fuera, rv.puntos, rv.info
    callados = rv.callados
    for orig in partidas:
        punto(2, "", texto_partida(orig, partidas[orig]), "CHAINS", [f"partida:{orig}"], "!")
    for x in por_tipo.get("domain_swap", []) + por_tipo.get("predicted", []) + por_tipo.get("low_resolution", []):
        punto(2, "", x["texto"], "SOURCE", [x["texto"]], "!")
    for a in avisos:
        punto(2, "", a, "PROTONATION", [a], "!")
    if rv.en_bicapa:  # titulables cargados en el núcleo de la bicapa: PROPKA no ve la membrana (una marca)
        ks = sorted(rv.en_bicapa, key=lambda k: abs(rv.en_bicapa[k]))
        punto(2, "", f"{fuente.plural(len(ks), 'charged residue')} in the core of the bilayer"
              + (" if it is built in a membrane" if getattr(rv, "bicapa_si_se_monta", False) else "") + " ("
              + ", ".join(f"{k} z {rv.en_bicapa[k]:+.1f} A" for k in ks[:5]) + (" ..." if len(ks) > 5 else "")
              + "): PROPKA does not see the membrane, so their charged state is doubtful (marked in [protonation])",
              "PROTONATION", ["en_bicapa"])
    # aguas del cristal puente entre un ligando y la proteína que no se montan, con su motivo de la vista (las que
    # chocan, ningún crystal_waters las monta)
    fuera_p = [x for x in rv.aguas_puente if not x["montada"]]
    if fuera_p:
        vista_aguas = aguas_de_la_vista(rv.monta)
        for t in texto_aguas_puente(fuera_p, vista_aguas.chocarian, vista_aguas.cw):
            punto(2, "", t, "HETATM", ["aguas_puente"])
    if rv.aguas_fuera:  # tautómeros y giros decididos con aguas del cristal que la propuesta no monta
        n = len(rv.aguas_fuera)
        punto(2, "", f"{fuente.plural(n, 'His tautomer')} or side-chain flip{'s' if n > 1 else ''} decided with "
              "crystal waters that are not built (" + ", ".join(rv.aguas_fuera[:6])
              + (" ..." if n > 6 else "") + "): marked (not built) in [protonation] and [flips]. The solvent takes "
              "their place in the MD, or crystal_waters keeps them", "PROTONATION", ["aguas_fuera"])
    for x in rehecho[1:]:
        if x.startswith(su.NO_RECONOCIDO):
            punto(2, "", x, "STARTING STRUCTURE", [x], "!")
    for x in trasplantado[1:]:
        if x.startswith(trasplante.AVISO):
            punto(2, "", x[len(trasplante.AVISO):], "STARTING STRUCTURE", [x], "!")
    en_bolsillo = [k for k in faltan if k in bolsillo]
    # el punto, de los que se montan (la vista): tleap no rehace uno que chains o remove deja fuera
    montados_b = [k for k in en_bolsillo if k not in rv.monta.fuera]
    if montados_b:
        resn_de = {r["clave"]: r["resn"] for r in prot}
        punto(2, "", f"{fuente.plural(len(montados_b), 'residue')} of a ligand pocket "
              f"{'lacks' if len(montados_b) == 1 else 'lack'} heavy atoms ("
              + ", ".join(f"{k} {resn_de[k]}" for k in montados_b[:6]) + (" ..." if len(montados_b) > 6 else "")
              + "): tleap builds them, better model them first", "CHAINS", ["faltan_bolsillo"], "!")
    for t in ("crystal_ph", "nmr", "assembly_authors", "assembly_other"):
        for x in por_tipo.get(t, []):
            punto(2, "", x["texto"], "SOURCE", [x["texto"]], "!" if not x["nota"] else " ")
    for n in fte["no_coincide"]:
        punto(2, "", f"the header does not match the file: {n}", "SOURCE", [f"the header does not match the file: {n}"])
    if fte["otras_diferencias"]:
        tipos_dif = sorted({x["tipo"] for x in fte["otras_diferencias"]})
        punto(2, "", f"{fuente.plural(len(fte['otras_diferencias']), 'other difference')} with UniProt ("
              + ", ".join(tipos_dif) + ")"
              + (": the entry does not say why (SEQADV CONFLICT). If some are engineered mutations, [mutations] reverts "
                 "them" if any((t or "").lower() == "conflict" for t in tipos_dif) else ""),
              "SOURCE", ["otras_diferencias"])
    for x in rehecho[1:]:
        if es_cyx_antiguas(x):
            punto(2, "", f"CYX of the old system that are no disulfide here (no SG within 2.5 Å): "
                  f"{x[len(su.CYX_ANTIGUOS):]}. Built as CYS unless you add the bond in [bonds]", "STARTING STRUCTURE",
                  [x])
    for st in sitios:  # distancias raras o un Fe sin dador de un sitio que no va en [metals] (alcalino, cofactor)
        sin_lig, aviso_lig = texto_sin_ligando(st)
        vistas = raras_vistas(st)
        if (vistas or aviso_lig) and st not in en_metals and f"metal:{st['clave']}" not in fuera \
                and st not in getattr(rv, "metales_remove", ()):  # (uno en remove no se monta)
            punto(2, "", f"{st['resn']} {st['clave']} (not in [metals]): "
                  + ". ".join(t for t in (texto_raras(st, None) if vistas else "", sin_lig if aviso_lig else "")
                              if t), "METALS", [f"metal:{st['clave']}"], "!")
    puestos = {k for p in puntos for k in p["largos"]}
    for x in info:  # lo que no tiene su sitio arriba (un aviso nuevo de fuente.py no se pierde)
        if x["texto"] not in puestos and x["texto"] not in callados:
            punto(2, "", x["texto"], fuente.seccion_de_aviso(x["tipo"]), [x["texto"]], " " if x["nota"] else "!")
    rv.en_bolsillo = en_bolsillo


def _portada(args, rv):
    """La portada de review.txt: cabecera y STRUCTURE (entrada, cadenas, ligandos, lo que falta)"""
    ph, margen, nombre_conf, reemplaza, rehecho = rv.ph, rv.margen, rv.nombre_conf, rv.reemplaza, rv.rehecho
    fte, trasplantado, info_trasplante, cadenas, prot = rv.fte, rv.trasplantado, rv.info_trasplante, rv.cadenas, rv.prot
    sitios, planes, propuestas, ligandos, iones = rv.sitios, rv.planes, rv.propuestas, rv.ligandos, rv.iones
    f465, cortes, faltan, en_bolsillo, g, aditivos = rv.f465, rv.cortes, rv.faltan, rv.en_bolsillo, rv.g, rv.aditivos
    aguas, alternas, ss = rv.aguas, rv.alternas, rv.ss
    ahora = datetime.datetime.now()
    nombre_pdb = os.path.basename(args.pdb)
    portada = [fuente.doble(), fuente.a_los_lados(f"REVIEW OF {args.pdb}", f"makep system review, {ahora:%Y-%m-%d %H:%M}"),
               f"pH {ph:g}" + (" (the one of the sample, --ph sample)" if su.ph_o_muestra(args.ph) == "sample" else "")
               + f", protonation: {args.protonation}, doubtful = pKa within {margen:g} of the pH"]
    portada += fuente.parrafo(f"Recomputed in {nombre_conf} by makep system review --again on what it builds now: "
                              "[protonation], [flips] and the states of the fork (WHAT YOUR CHANGES CHANGED, below). "
                              "Check them, then makep system build"
                              if rv.again else
                              f"Proposal in {nombre_conf}"
                              + (" (it replaces the one of the previous review, which had not been edited)"
                                 if reemplaza else "") + ": check it, then makep system build"
                              if nombre_conf == su.FICHERO_CONF else
                              f"Proposal in {nombre_conf}: {os.path.basename(su.ruta_conf())} was edited after the "
                              "previous review and is not changed. makep system build builds "
                              f"{os.path.basename(su.ruta_conf())}: compare them (diff "
                              f"{os.path.basename(su.ruta_conf())} {nombre_conf}) and copy what you want", 0)
    portada += ["Left margin: ! warning, ? doubtful protonation state, + optional addition (grep '^[!?+]' review.txt "
                "lists them)", fuente.doble(), ""]
    if rv.again:
        portada += texto_again(rv.again_hecho, nombre_conf, rv.again_parametros, rv.again_comentarios,
                               getattr(rv, "again_enlaces", ((), ())), rv.again_sin_registro) + [""]
    portada += ["STRUCTURE"]

    def fila(etiqueta, texto):
        portada.extend(fuente.campo(etiqueta, texto, 2, 10))
    if rehecho:
        m = re.search(r"rebuilt from (the built system )?(\S+)", rehecho[0])
        de = m.group(2) if m else "?"
        fila("From", (f"a system built before ({de}), rebuilt as {nombre_pdb}: its protonation and metal sites are "
                      "proposed again, its parameters are not used" if not m or m.group(1) else
                      f"{de}, with residues renamed by MCPB.py: {nombre_pdb} has their usual names. Its parameters are "
                      "not used")
             + (". No header: each chain identified by its sequence" if fte.get("por_secuencia") else ""))
    if trasplantado:
        laterales = sum(len(x.get("laterales") or []) for x in (info_trasplante or {}).get("colocados") or [])
        fila("Added", (trasplante.resumen(info_trasplante) or "ligands from other structures")
             + " (makep system review --transplant)"
             + (f", with {fuente.plural(laterales, 'side chain')} of the template" if laterales else "")
             + ": see STARTING STRUCTURE")
    modelo = fte.get("modelo")
    if modelo:
        plddt = modelo["escala"] == "plddt"
        texto = (f"{fuente.tipo_modelo(modelo)} model ({modelo['programa'] or 'program unknown'}"
                 + (f" {modelo['version']}" if modelo.get("version") else "") + "), not an experimental structure")
        if modelo["media"]:
            texto += (f". Mean {'pLDDT' if plddt else 'local quality'}: "
                      + ", ".join(f"{c} {v:g}" for c, v in modelo["media"].items())
                      + f". {fuente.plural(len(modelo['baja']), 'residue')} below "
                      f"{fuente.PLDDT_BAJO if plddt else fuente.QMEAN_BAJO} (backbone not reliable)"
                      + (f", {len(modelo['desordenados'])} below {fuente.PLDDT_DESORDEN} (disordered)" if plddt else ""))
        if modelo["plantillas"] and not plddt:
            t = modelo["plantillas"][0]
            texto += (f". Template {t['pdb'] or '(no PDB code)'}" + (f" {t['cadena']}" if t.get("cadena") else "")
                      + (f" ({t['identidad']:g}% identity)" if t.get("identidad") else ""))
        fila("Entry", texto)
    elif fte.get("codigo") or fuente.datos_metodo(fte):
        texto = ", ".join(([fte["codigo"]] if fte.get("codigo") else []) + fuente.datos_metodo(fte))
        e = fte.get("ensamblaje")
        if e:
            if e.get("es_el_fichero"):
                cuales = "the file is the assembly"
            elif e["cadenas"]:
                cuales = (f"chains {', '.join(e['cadenas'])}"
                          + (f" (+{e['movidas']} {'copy' if e['movidas'] == 1 else 'copies'} made with crystal "
                             "symmetry)" if e.get("movidas") else "")
                          + (f", {', '.join(e['fuera_fichero'])} not in the file" if e.get("fuera_fichero") else "")
                          + ("" if e.get("movidas") or e.get("fuera_fichero") else f" of {', '.join(cadenas)}"))
            else:
                cuales = "none of its chains is a protein chain of the file"
            texto += f". Biological assembly {e['id']}: {e.get('oligomero') or '?'} ({e['quien']}), {cuales}"
        fila("Entry", texto)
    elif fte.get("por_secuencia") and not rehecho:
        fila("Entry", "no header: each chain identified by its sequence (SOURCE)")
    elif not fte.get("hay_cabecera", True) and not fte.get("identificacion"):
        fila("Entry", "no header and nothing to compare with (SOURCE)")
    if fuente.titulo_entrada(fte):
        fila("Title", fuente.titulo_entrada(fte))
    # Chains: las cadenas iguales (misma proteína, tramo y residuos) en una fila
    ident = fte.get("identificacion") or {}
    filas_cad = {}
    for c in cadenas:
        rs = [r for r in prot if r["cadena"] == c]
        d = fte["cadenas"].get(c) or {"referencias": [], "uniprot": [None, None]}
        refs = [r for r in d["referencias"] if r.get("acceso")]
        quien = []
        for r in refs:
            u = (fte.get("uniprot") or {}).get(r["acceso"])
            if not u:
                quien.append(f"{r['base'] or 'ref'} {r['acceso']}")
                continue
            tramo = (f"{d['uniprot'][0]}-{d['uniprot'][1]}" if len(refs) == 1 and d["uniprot"][0] is not None
                     else f"{r['ref'][0]}-{r['ref'][1]}" if r["ref"][0] is not None else "")
            de = f" of {u['longitud']}" if u.get("longitud") else ""
            if r.get("base") == fuente.BASE_UNIPARC:
                quien.append(f"{u.get('nombre') or '?'}, only in UniParc ({r['acceso']}, {tramo}{de})")
            else:
                producto = (fte.get("productos") or {}).get(c)
                quien.append(f"{u.get('nombre') or '?'}, UniProt {r['acceso']} {tramo}{de}"
                             + (f" ({u['organismo']})" if u.get("organismo") else "")
                             + (f", {fuente.texto_producto(producto).rsplit(' (', 1)[0]}"
                                if producto and producto["acceso"] == r["acceso"] else ""))
        if not refs and c in ident:
            h = (fuente.mas_parecidas(ident[c], 1) or [None])[0]
            quien.append(f"unknown (closest {fuente.nombre_entidad(h)} {h['identidad'] * 100:.0f}%)" if h
                         else "unknown")
        texto = f"{len(rs)} residues ({rs[0]['resn']}{rs[0]['resi']}-{rs[-1]['resn']}{rs[-1]['resi']})"
        if quien:
            texto += ". " + ", ".join(quien)
        h = next((h for h in fte.get("homologas") or [] if h["cadena"] == c), None)
        if h:
            texto += (f". Annotations from the closest reviewed homolog, {h['acceso']} "
                      f"({h['identidad'] * 100:.0f}% identity)")
        if modelo and c in ident:
            hits = sorted(ident[c].get("rcsb") or [], key=lambda h: -h["identidad"])
            mismas = list(dict.fromkeys(h.get("entrada") or h["entidad"] for h in hits
                                        if fuente.misma_proteina(h, ident[c])))
            # de cada grupo de secuencias se guardan unas pocas: los grupos dicen cuántas hay (sin grupos, un
            # identity.json de antes, la búsqueda traía como mucho ACIERTOS)
            total = fuente.mas_en_grupos(ident[c])
            tope = not total and sum(1 for h in hits if not h.get("computado")) >= fuente.ACIERTOS
            if mismas:
                texto += (f". {'At least ' if tope else ''}{fuente.plural(max(total, len(mismas)), 'structure')} of it "
                          f"in the PDB (" + ", ".join(mismas[:3]) + (" ..." if max(total, len(mismas)) > 3 else "")
                          + ")")
        filas_cad.setdefault(texto, []).append(c)
    for i, (texto, cs) in enumerate(filas_cad.items()):
        portada += fuente.fila_cadenas("Chains" if i == 0 else "", fuente.tramo_cadenas(cs, cadenas),
                                       texto.replace(" residues (", " residues each (", 1) if len(cs) > 1 else texto)
    # Ligands: cada nombre una vez, con su carga, su sitio de UniProt y a qué está unido (un cluster)
    primero_en = {}
    for x in fte.get("sitios") or []:
        if x["ocupantes"]:
            primero_en.setdefault(x["ocupantes"][0]["clave"], fuente.nombre_sitio(x, frase=True))
    sitio_de = {st["clave"]: st for st in sitios}

    def detalles(r, resumido=False):
        """Lo que se dice de un ligando o ion en Ligands. resumido: a qué está unido, por nombres (3 CYS and SAM),
        para juntar las copias"""
        res = []
        pl = planes.get(r["resn"])
        if pl and not pl["error"]:
            res.append(f"{pl['carga']:+d}" + (" by its H" if pl.get("fuente") == "estructura" else " " + en_ph(pl)))
        st = sitio_de.get(r["clave"])
        if st and propuestas[st["clave"]][0] == "mcpb":
            try:
                nombre = texto_carga_metal(st).split(" (")[0].split(",")[0]
            except ValueError:
                nombre = st["resn"]
            unidos = list(dict.fromkeys((k, resn, tipo) for _, k, resn, _, _, tipo in st["enlaces"] if tipo != "agua"))
            if resumido:
                cuenta = {}
                for _, resn, tipo in unidos:
                    cuenta[(resn, tipo)] = cuenta.get((resn, tipo), 0) + 1
                unidos_a = [f"{n} {resn}" if tipo == "proteina" else resn for (resn, tipo), n in cuenta.items()]
            else:
                unidos_a = [k if tipo == "proteina" else f"{resn} {k}" for k, resn, tipo in unidos]
            res.append(f"{nombre}{' cluster' if st['tipo'] == 'cluster' else ''} bound to {y(unidos_a)}")
        if r["clave"] in primero_en:
            res.append(f"in the {primero_en[r['clave']]}")
        return res
    partes = []
    por_resn = {}
    for r in ligandos + iones:
        por_resn.setdefault(r["resn"], []).append(r)
    for resn, rs in por_resn.items():
        # las copias que dicen lo mismo, juntas (SF4 x2 de un dímero); las demás, cada una (MG A:203 en el sitio de
        # Mg y MG A:208 no)
        juntas = {}
        for r in rs:
            juntas.setdefault(tuple(detalles(r, True)), []).append(r)
        for det, cs in juntas.items():
            if len(cs) == 1:
                det = detalles(cs[0])
                partes.append(f"{resn} {cs[0]['clave']}" + (f" ({', '.join(det)})" if det else ""))
            else:
                claves = ", ".join(r["clave"] for r in cs) if len(cs) <= 3 else f"{cs[0]['clave']} ... {cs[-1]['clave']}"
                partes.append(f"{resn} x{len(cs)} ({', '.join((claves,) + det)})")
    fila("Ligands", ", ".join(partes) if partes else "none")
    n465 = sum(len(v) for v in f465.values())
    n_sin = len(rv.sin_cp)  # los sin cadena principal (en remove) tampoco son modelo: los extremos los cuentan
    if n465 or n_sin or cortes or faltan:
        partes = []
        if n465 or n_sin:
            n_n = sum(d["sin_modelo_n"] for d in fte["cadenas"].values())
            n_c = sum(d["sin_modelo_c"] for d in fte["cadenas"].values())
            donde = [f"{k} {t}" for k, t in ((n_n, "at the N-terminus"), (n_c, "at the C-terminus"),
                                             (max(n465 + n_sin - n_n - n_c, 0), "inside")) if k]
            if n_sin:
                partes.append(f"{fuente.plural(n465 + n_sin, 'residue')} not in the model ("
                              + (f"{n465} not observed, " if n465 else "") + f"{n_sin} without their backbone"
                              + (f": {', '.join(donde)}" if donde else "") + ")")
            else:
                partes.append(f"{fuente.plural(n465, 'residue')} not observed"
                              + (f" ({', '.join(donde)})" if donde else ""))
        else:
            partes.append("no unobserved residues")
        partes.append(fuente.plural(len(cortes), "gap") if cortes else "no gaps")
        if faltan:
            tipos = {}
            for r in prot:
                if r["clave"] in faltan:
                    tipos[r["resn"]] = tipos.get(r["resn"], 0) + 1
            orden = sorted(tipos.items(), key=lambda x: -x[1])
            partes.append(f"{fuente.plural(len(faltan), 'residue')} missing heavy atoms ("
                          + ", ".join(f"{n} {k}" for k, n in orden[:4]) + (" ..." if len(orden) > 4 else "") + ", "
                          + (f"{len(en_bolsillo)} in a ligand pocket" if en_bolsillo else "none in a ligand pocket")
                          + ")")
        else:
            partes.append("no missing heavy atoms")
        fila("Missing", ", ".join(partes))
    else:
        fila("Missing", "nothing: no unobserved residues, no gaps, no missing heavy atoms")
    fila("Focus", texto_foco(rv.foco, getattr(args, "focus", ""), [f for f in rv.filas_prot if f["tipo"] == "dudoso"],
                             rv.giros, cortes, faltan, {r["clave"]: r["resn"] for r in rv.lista}))
    de_cristal = [r for r in aditivos if r["resn"] not in su.MOTIVO_ADITIVO]
    otros = [fuente.plural(len(de_cristal), "crystallization additive") if de_cristal else "no additives"]
    for n in dict.fromkeys(r["resn"] for r in aditivos if r["resn"] in su.MOTIVO_ADITIVO):
        rs = [r for r in aditivos if r["resn"] == n]
        otros.append(f"{n} {rs[0]['clave'] if len(rs) == 1 else f'x{len(rs)}'} ({su.MOTIVO_ADITIVO[n].split(',')[0]})")
    if not iones:
        otros.append("no ions")
    # las aguas del cristal: cuántas tiene el PDB (la evidencia) y, de la vista del montaje efectivo, cuáles se quedan
    # y por qué (ni la propuesta ni todas las de las cadenas)
    n_aguas = len(aguas)
    otros.append(f"{fuente.plural(n_aguas, 'crystal water')} ({frase_aguas(aguas_de_la_vista(rv.monta), n_aguas)})"
                 if n_aguas else "no crystal waters")
    otros_txt = ", ".join(otros)
    fila("Also", (fuente.plural(len(alternas), "residue") + " with alternate locations" if alternas
                  else "no alternate locations") + ", " + (fuente.plural(len(ss), "disulfide") if ss else "no disulfides")
         + ". " + otros_txt[0].upper() + otros_txt[1:])
    mem = fte.get("membrana")
    if mem:
        fila("Membrane", f"{mem['resumen']}: " + (f"membrane protein (membrane = {g.get('membrane', 'no')} in "
                                                  f"{nombre_conf})" if mem["aviso"] else
                                                  "built in water, membrane is not proposed") + " (MEMBRANE)")
    # Qué de cada cadena es la proteína de verdad, qué de ella no está y qué no es de ella (las copias, juntas). Las
    # cadenas que se montan, de la vista (rv.monta.cadenas, V5a: con --again, las del system.conf del usuario)
    por_aditivo = {}
    for r in aditivos:
        por_aditivo[r["resn"]] = por_aditivo.get(r["resn"], 0) + 1
    # (los caps y los huecos, de lo que se monta: caps_de_textos, V5b.3. Antes, del valor de caps de la propuesta)
    portada += fuente.lineas_composicion(fte, cadenas, rv.numero_de,
                                         caps_de_textos(rv.monta, rv.numero_de, rv.extremos)[0],
                                         rv.monta.cadenas,
                                         [(k, n, su.MOTIVO_ADITIVO.get(k)) for k, n in sorted(
                                             por_aditivo.items(), key=lambda x: (-x[1], x[0]))])
    rv.nombre_pdb, rv.portada, rv.mem = nombre_pdb, portada, mem


def _portada_puntos(rv):
    """Los puntos de la portada, por grupos, con el comando que trasplanta todo lo que se puede copiar"""
    g, portada, nombre_conf, dadas, fte, por_tipo = rv.g, rv.portada, rv.nombre_conf, rv.dadas, rv.fte, rv.por_tipo
    fuera, info_trasplante, nombre_pdb, puntos = rv.fuera, rv.info_trasplante, rv.nombre_pdb, rv.puntos
    # crystal_waters y metal_waters, los de la configuración que se describe (rv.monta: tras --again, los del usuario)
    general = general_portada(g, rv.monta.general)
    portada += ["", f"CHECK IN {nombre_conf} (in its order. ! = warning, see X = where the evidence is)"]
    portada += fuente.item(None, " ", "[general]", ("as default or given: " if any(k in dadas for k in g) else
                                                    "as default: ") + general)
    # Todos los que se pueden copiar de una estructura, en un comando (con lo que ya se trasplantó antes)
    nuevos = [x for x in fte.get("trasplante") or [] if any(y.get("trasplante") == x for y in por_tipo.get(
        "empty_site", []) + por_tipo.get("oligomer", []) + por_tipo.get("homolog_site", []) if y["texto"] not in fuera)]
    antes = [f"{r}={p}" + (f":{c}" if c else "") for r, p, c in (info_trasplante or {}).get("pedidos") or []]
    comando = (f"makep system review {(info_trasplante or {}).get('modelo') or nombre_pdb} --transplant "
               f"{' '.join(antes + nuevos)} -q <queue>") if nuevos else None
    for grupo, titulo in ((0, None), (1, "NOT IN THE MODEL (optional: by default the model is built as it is. To add "
                                         "one, review again with --transplant RES=PDB, which copies it from a "
                                         "structure that has it, or put it in the PDB)"), (2, "GOOD TO KNOW")):
        ps = [p for p in puntos if p["grupo"] == grupo]
        if titulo and ps:
            portada += [""] + fuente.parrafo(titulo, 0)
        for p in ps:
            portada += fuente.item(p["n"], p["marca"], p["tag"], p["texto"], p["seccion"])
        # tras NOT IN THE MODEL o, si no hay, tras CHECK IN (un sitio de metal vacío que importa va ahí)
        if ps and comando and (grupo == 1 or (grupo == 0 and not any(q["grupo"] == 1 for q in puntos))):
            lo = "it" if len(nuevos) == 1 else "them"
            portada += fuente.parrafo(f"To add {lo}, from the structures named above: {comando}", 6)


def _detalles(args, rv):
    """Los detalles de review.txt por secciones (cada aviso entero donde están sus datos), y review.txt"""
    items_de, rehecho, trasplantado, numero_de = rv.items_de, rv.rehecho, rv.trasplantado, rv.numero_de
    info_trasplante, fte, origen_meta, grupos, g = rv.info_trasplante, rv.fte, rv.origen_meta, rv.grupos, rv.g
    cadenas, elegidas, hom, mem, por_tipo, prot = rv.cadenas, rv.elegidas, rv.hom, rv.mem, rv.por_tipo, rv.prot
    f465, faltan, alternas, bolsillo = rv.f465, rv.faltan, rv.alternas, rv.bolsillo
    partidas, ligandos, aditivos, iones = rv.partidas, rv.ligandos, rv.aditivos, rv.iones
    aguas, lista, parametros, marcas_plan, con_metal = rv.aguas, rv.lista, rv.parametros, rv.marcas_plan, rv.con_metal
    carpeta, sitios, propuestas, en_metals, relax_de = rv.carpeta, rv.sitios, rv.propuestas, rv.en_metals, rv.relax_de
    ss, ss_artefacto, ph, lineas_prot = rv.ss, rv.ss_artefacto, rv.ph, rv.lineas_prot
    nombre_conf, dudosos, filas_prot, reconstruidos = rv.nombre_conf, rv.dudosos, rv.filas_prot, rv.reconstruidos
    prot_estados, avisos, margen, portada = rv.prot_estados, rv.avisos, rv.margen, rv.portada
    # lo que se monta (la vista del montaje efectivo): la ocupación de HETATM y METALS afirma algo del montaje solo de
    # una copia que está en ella
    montados = {r["clave"] for r in rv.monta.lista}
    detalles_txt, nombres = [], []

    def seccion(nombre, clave, cuerpo, en_regla=None):
        # los puntos que la tienen de "see" y los que se citan en ella (un punto de chains con avisos de HETATM)
        citados = {int(n) for x in cuerpo for m in re.finditer(r"\bitems? (\d+(?:, \d+)*)", x)
                   for n in m.group(1).split(", ")}
        refs = sorted(set(items_de.get(clave, [])) | citados)
        nombres.append(en_regla or nombre)
        detalles_txt.extend(["", fuente.regla(nombre, (f"item {refs[0]}" if len(refs) == 1 else
                                                       "items " + ", ".join(map(str, refs))) if refs else None)]
                            + cuerpo)
    if rehecho or trasplantado:
        cuerpo = []
        if rehecho:
            cuerpo += fuente.parrafo(rehecho[0][0].upper() + rehecho[0][1:])
            for x in rehecho[1:]:
                if es_cyx_antiguas(x):
                    cuerpo += fuente.linea_aviso(x, numero_de.get(x), nota=True)
                elif x.startswith(su.NO_RECONOCIDO):
                    cuerpo += fuente.linea_aviso(x, numero_de.get(x))
                else:
                    cuerpo += fuente.parrafo(x, 4)
            cuerpo += fuente.parrafo("The states of the old system (protonation, metal sites) are proposed again "
                                     "below. Its parameters are not used: makep makes them (or give them in "
                                     "[parameters])")
        if trasplantado:
            cuerpo += fuente.parrafo(trasplantado[0][0].upper() + trasplantado[0][1:])
            for x in trasplantado[1:]:
                if x.startswith(trasplante.AVISO):
                    cuerpo += fuente.linea_aviso(x[len(trasplante.AVISO):], numero_de.get(x))
                else:
                    cuerpo += fuente.parrafo(x, 4)
            pedidos = " ".join(f"{r}={p}" + (f":{c}" if c else "")
                               for r, p, c in (info_trasplante or {}).get("pedidos") or [])
            cuerpo += fuente.parrafo("The added ligands are reviewed below like any ligand of a PDB (parameters, "
                                     "metal sites, the protonation of what binds them)"
                                     + (f". It was made with --transplant {pedidos}" if pedidos else ""))
        seccion("STARTING STRUCTURE", "STARTING STRUCTURE", cuerpo)
    # (las cadenas que se montan, de la vista: rv.monta.cadenas)
    seccion("SOURCE", "SOURCE", fuente.lineas_review(fte, os.path.basename(origen_meta), numero_de, grupos,
                                                     caps_de_textos(rv.monta, numero_de, rv.extremos)[1],
                                                     rv.monta.cadenas))
    if hom:
        seccion("HOMOLOGS", "HOMOLOGS", homologas.lineas_seccion(hom, numero_de, fuente.parrafo, fte.get("quinona")))
    if mem:
        seccion("MEMBRANE", "MEMBRANE", fuente.lineas_membrana(mem, fte.get("codigo") or "", [
            (x["texto"], numero_de.get(x["texto"])) for x in por_tipo.get("membrane", [])])
            + lineas_lipidos(g.get("membrane")))
    seccion(f"CHAINS ({len(cadenas)})", "CHAINS",
            lineas_cadenas(prot, cadenas, f465, faltan, alternas, bolsillo, numero_de, rv.monta.inventario, partidas,
                           rv.foco["cerca"], rv.monta.fuera),
            "CHAINS")
    hay = [fuente.plural(len(x), t) for x, t in ((ligandos, "ligand"), (aditivos, "additive"), (iones, "ion")) if x]
    seccion("HETATM: " + ", ".join(hay + [fuente.plural(len(aguas), "water")]) if hay else
            f"HETATM: no ligands or ions, {fuente.plural(len(aguas), 'water')}", "HETATM",
            lineas_hetatm(lista, ligandos, aditivos, iones, aguas, fte, parametros, marcas_plan, con_metal, carpeta,
                          numero_de, por_tipo, montados=montados), "HETATM")
    seccion(f"METALS ({len(sitios)})" if sitios else "METALS: none", "METALS",
            lineas_metales(sitios, propuestas, numero_de, {st["clave"] for st in en_metals}, relax_de,
                           motivos_por_agua(aguas_de_la_vista(rv.monta)), rv.sueltos,
                           {st["clave"] for st in rv.metales_remove}, montados=montados,
                           cadenas_montadas=rv.monta.cadenas))
    cuerpo = []
    if ss:
        # Los pares encontrados en el PDB son la evidencia y se listan todos. CYX, solo de los que hace el build (la
        # vista: enlace_sin_hacer). Los demás dicen por qué no (en 4INS con chains = A,B, los de C y D)
        # El artefacto de dos sitios de metal va aparte ("left out below", su aviso), salvo si la vista lo hace (el
        # usuario descomentó su línea)
        sin_hacer = {(a, b): enlace_sin_hacer(f"{a}@SG", f"{b}@SG", rv.monta) for a, b, _ in ss}
        artefacto = {(a, b) for a, b, _ in ss_artefacto if sin_hacer[(a, b)]}
        sin_hacer = {k: v for k, v in sin_hacer.items() if k not in artefacto}
        excepto = [x for x, si in (("the ones not built", any(sin_hacer.values())),
                                   ("the ones left out below", artefacto)) if si]
        cuerpo = fuente.parrafo(f"SG-SG < 2.5 Å, or up to {su.SS_DECLARADO:g} Å if the header (SSBOND) or the other "
                                "copies of the protein have it, proposed in [bonds] (those CYS become CYX)"
                                + (f", except {' and '.join(excepto)}" if excepto else ""))
        de = {"header": "SSBOND of the header", "uniprot": "a disulfide in UniProt",
              "copies": "a disulfide in the other copies"}
        filas = [[f"{a} - {b}", f"{d:.2f} Å"] + ([de[rv.ss_origen[(a, b)]]] if (a, b) in rv.ss_origen else [])
                 + ([f"not built: {sin_hacer[(a, b)]}"] if sin_hacer.get((a, b)) else []) for a, b, d in ss]
        minimos = fuente.anchos_tabla(filas)
        for (a, b, d), fila_ss in zip(ss, filas):
            cuerpo += fuente.tabla([fila_ss], 4, minimos=minimos)
            for x in por_tipo.get("disulfide_metal", []):
                if (x.get("a"), x.get("b")) == (a, b):
                    cuerpo += fuente.linea_aviso(x["texto"], numero_de.get(x["texto"]))
    otros_ss = (por_tipo.get("disulfide_far", []) + por_tipo.get("disulfide_shared", [])
                + por_tipo.get("disulfide_symmetry", []))
    if otros_ss:
        cuerpo += [""] if cuerpo else []
        for x in otros_ss:
            cuerpo += fuente.linea_aviso(x["texto"], numero_de.get(x["texto"]), nota=x["nota"], sangria=2)
    seccion(f"DISULFIDES ({len(ss)})" if ss else "DISULFIDES: none", "DISULFIDES", cuerpo)
    seccion(f"PROTONATION ({args.protonation}, pH {ph:g}): {len(lineas_prot)} in {nombre_conf}, {dudosos} doubtful",
            "PROTONATION", lineas_protonacion(filas_prot, reconstruidos, prot_estados, avisos, grupos, cadenas, ph,
                                              margen, numero_de, rv.giros), f"PROTONATION ({len(lineas_prot)})")
    # Con todas las secciones (STARTING STRUCTURE de un --transplant) no caben con sus números: sin ellos, y si no,
    # con comas
    cortos = [x.split(" (")[0].split(":")[0] for x in nombres]
    regla_detalles = next((r for r in (fuente.doble("DETAILS: " + t) for t in (
        " · ".join(nombres), " · ".join(cortos), ", ".join(cortos))) if len(r) <= fuente.ANCHO), fuente.doble("DETAILS"))
    portada += ["", regla_detalles]
    lineas = [fuente.a_ascii(x.rstrip()) for x in portada + detalles_txt]
    with open("review.txt", "w") as f:
        f.write("\n".join(lineas) + "\n")
    rv.lineas = lineas


def propuesta_conf(ruta):
    """Lo que propone un system.conf (sin estados): {"general": {...}, sección: {...}} o None si no se lee"""
    try:
        c = su.conf_estado(su.leer_conf(ruta))
    except (OSError, ValueError) as e:
        print(f"WARNING: {ruta} cannot be read back ({e})")
        return None
    return {k: v for k, v in c.items() if v}


def _guardar_resumen(args, rv):
    """review.json, 00_source/source.json y sequence.fasta, y la estructura orientada como en OPM"""
    ph, cadenas, prot, ligandos, aditivos, iones = rv.ph, rv.cadenas, rv.prot, rv.ligandos, rv.aditivos, rv.iones
    aguas, cortes, faltan, ss, lineas_prot, dudosos = rv.aguas, rv.cortes, rv.faltan, rv.ss, rv.lineas_prot, rv.dudosos
    nombres_lig, parametros, con_metal, planes = rv.nombres_lig, rv.parametros, rv.con_metal, rv.planes
    propuestas, sitios, nombre_conf, avisos, hom = rv.propuestas, rv.sitios, rv.nombre_conf, rv.avisos, rv.hom
    fte, origen_meta, carpeta_fuente, meta, lista = rv.fte, rv.origen_meta, rv.carpeta_fuente, rv.meta, rv.lista
    f465 = rv.f465
    # la propuesta tal como quedó en el fichero: el build apunta lo que se cambió a mano (decisiones). Con --again, la
    # del review con lo que se acaba de calcular: lo demás de system.conf lo decidió el usuario
    propuesta = rv.propuesta_again if rv.again else propuesta_conf(nombre_conf)
    resumen = {"formato": utils_top.FORMATOS["review.json"],  # (utils.leer_review lo lee con utils.migrar)
               "pdb": args.pdb, "sha256_pdb": sha256(args.pdb),
               "fecha": datetime.datetime.now().isoformat(timespec="seconds"),
               "ph": ph, "protonacion": args.protonation, "cadenas": cadenas, "residuos": len(prot),
               "ligandos": [f"{r['resn']} {r['clave']}" for r in ligandos], "aditivos": len(aditivos),
               "iones": [f"{r['resn']} {r['clave']}" for r in iones], "aguas": len(aguas), "huecos": len(cortes),
               "faltan_atomos": len(faltan), "disulfuros": len(ss), "en_conf": len(lineas_prot), "dudosos": dudosos,
               # el tautómero de las His por sus puentes de H y las cadenas laterales giradas (tautomeros.py), y las
               # copias con el mismo estado (el de su pKa medio)
               "tautomeros": args.protonation in ("pdb2pqr", "propka"), "giros": list(rv.giros),
               "copias_igualadas": len(rv.copias_prot),
               # los clusters con mcpb no: sus parámetros los hace MCPB.py. Ni los que [ligands] deja fuera
               "sin_parametros": [n for n in nombres_lig if not parametros[n] and n not in su.ADITIVOS
                                  and n not in rv.ligandos_no and not (n in con_metal and n in su.CLUSTERS)],
               "parametros_makep": {n: {"metodo": pl["metodo"], "carga": pl["carga"], "motivos": pl["motivos"]}
                                    for n, pl in planes.items() if not pl["error"]},
               # otro_ion: los análisis no recomiendan un modelo enlazado para fijar unas distancias que son de otro ion
               # (sin modelo, uno en remove: su línea de [metals] va comentada)
               "metales": [dict({"clave": st["clave"], "resn": st["resn"],
                                 "modelo": None if st in rv.metales_remove else propuestas[st["clave"]][0],
                                 "residuos": st["residuos"]}, **({"otro_ion": True} if otro_ion(st) else {}))
                           for st in sitios],
               # con --again, sin sha256: system.conf tiene lo que decidió el usuario (un review nuevo no lo pisa)
               "conf": nombre_conf, "sha256_conf": None if rv.again else sha256(nombre_conf), "avisos": avisos,
               "homologas": homologas.resumen(hom) if hom else None,
               # los puntos con ! de la portada (número, sección y texto): si se monta la propuesta sin tocar, makep
               # system build y makep system los repiten (antes se montaba sin que nadie los hubiera mirado)
               "puntos_aviso": [{"n": x["n"], "tag": x["tag"], "texto": fuente.a_ascii(x["texto"])}
                                for x in rv.puntos if x["marca"] == "!"],
               # las aguas del cristal puente entre un ligando y la proteína, y si la propuesta las monta
               "aguas_puente": rv.aguas_puente,
               # los estados de los dudosos cerca del foco (system.conf, comentados o con --fork activos)
               "alternativas": [dict({"estado": n, "protonacion": c},
                                     **({"flips": flips_de_fila(f)} if flips_de_fila(f) else {}))
                                for n, c, f in rv.alternativas],
               # el foco (--focus o, sin él, los ligandos y los metales, o los sitios de UniProt) y lo que está cerca
               "foco": {"claves": rv.foco["claves"], "de": rv.foco["de"] or "--focus",
                        "no_encontrados": rv.foco["no_encontrados"], "distancia": FOCO_CERCA,
                        # los lípidos del cristal que deja fuera (lipidos_sueltos), solo si hay alguno
                        **({"lipidos": rv.foco["lipidos"]} if rv.foco["lipidos"] else {}),
                        "residuos_cerca": len(rv.foco["cerca"]),
                        "cerca": {k: n for k, n, _, _ in cuentas_foco(
                            rv.foco["cerca"], [f for f in rv.filas_prot if f["tipo"] == "dudoso"], rv.giros, rv.cortes,
                            rv.faltan)}},
               "propuesta": propuesta, **texto_revision(rv, nombre_conf, propuesta),
               "margen_pka": args.pka_margin,
               # {clave: 'pKa pKa_con_ligandos [copias]'}: el build los compara con los del modelo que monta
               "pka": rv.pka_usado, "regla_pka": REGLA_PKA,
               # los que toman con la regla otro estado que el de su pKa sin ligandos: {clave: [el que toman, el de sin
               # ligandos]} (methods.txt los nombra). Solo si hay alguno
               **({"por_ligandos_cambian": {f["clave"]: [f["estado"], f["sin_ligandos"]] for f in rv.filas_prot
                                            if f.get("sin_ligandos")}}
                  if any(f.get("sin_ligandos") for f in rv.filas_prot) else {}),
               "versiones": versiones(*{"pdb2pqr": ("pdb2pqr", "propka"), "propka": ("propka",)}.get(
                   args.protonation, ())),
               "fuente": {"codigo": fte["codigo"], "metodo": fte["metodo"], "resolucion": fte["resolucion"],
                          # un conjunto de RMN: cuántos modelos, el que se usa y por qué, y la muestra
                          "modelos": (rv.conjunto or {}).get("modelos"),
                          **({"modelo_nmr": (rv.conjunto or {}).get("usado"),
                              "como_modelo": (rv.conjunto or {}).get("como"),
                              # el _transplant.pdb de un modelo del conjunto tiene solo ese
                              "modelos_en_fichero": len(su.modelos(args.pdb)),
                              "nmr": fuente.resumen_nmr(fte.get("nmr"))} if fte.get("nmr") else {}),
                          "uniprot": sorted(fte.get("uniprot") or {}),
                          "modelo_programa": (fte.get("modelo") or {}).get("programa"),
                          "modelo_version": (fte.get("modelo") or {}).get("version"),
                          "ph_cristal": fte["ph_cristal"], "cabecera": fte["hay_cabecera"],
                          "identificacion": fuente.identificacion_corta(
                              fte.get("identificacion"), {h["cadena"] for h in fte.get("homologas") or []})
                          if fte.get("por_secuencia") else [],
                          "modelo": fuente.modelo_corto(fte.get("modelo")),
                          # con la copia (cluster 2: el 1 está) y de dónde sale (la homóloga)
                          "sitios_vacios": list(dict.fromkeys(
                              fuente.nombre_sitio(x) + (f" (homolog {x['acceso']})" if x.get("homologa") else "")
                              for x in fte.get("sitios") or [] if not x["ocupantes"])),
                          "de": os.path.relpath(origen_meta),
                          "ensamblaje": fte["ensamblaje"], "chains": fte["chains"],
                          "mutaciones": [x["clave"] for x in fte["mutaciones"]],
                          "extra": [x["clave"] for x in fte["extra"]], "avisos": fte["avisos"],
                          "membrana": fte["membrana"]["resumen"] if fte.get("membrana") and fte["membrana"]["aviso"]
                          else None}}
    # la variante del modelo frente a UniProt (G12D), para elegir la medida de ChEMBL de esa variante
    # (chembl.variante_proyecto, con lo que cambie [mutations]). Solo si hay mutaciones
    variante = [{"clave": x["clave"], "ref_resn": x["ref_resn"], "ref_num": x["ref_num"], "resn": x["resn"]}
                for x in fte["mutaciones"] if x.get("ref_num")]
    if variante:
        resumen["fuente"]["variante"] = variante
    # número de UniProt = número del modelo + desfase, por cadena (de DBREF, sin otra numeración): el de una mutación
    # que el usuario pone en [mutations] de un residuo que no era una mutación del modelo (chembl.variante_proyecto)
    desfases = {c: d["desfase"] for c, d in sorted((fte.get("cadenas") or {}).items()) if d.get("desfase") is not None}
    if desfases:
        resumen["fuente"]["desfase_uniprot"] = desfases
    if rv.again:  # lo que se monta con lo que se ha calculado (makep system lo compara con system.conf) y qué cambió
        resumen["montaje"] = su.montaje(rv.monta.conf)
        resumen["again"] = rv.again_hecho
    if fte.get("membrana"):  # la orientación en la membrana con esta propuesta
        resumen["orientacion"] = fuente.resumen_orientacion(fte["membrana"].get("orientacion"))
    # lo de UniProt con lo que el portal y el job la vuelven a decidir con el system.conf que se monte
    # (fuente.orientacion_build), siempre: sin ello no se acepta (también con membrane = en una que el review no ve)
    resumen["evidencia_orientacion"] = fte.get("evidencia_orientacion")
    escribir_json("review.json", resumen, indent=1, ensure_ascii=False)
    # 00_source/ (en un proyecto; si no, aquí): lo leído de la cabecera y la secuencia de cada cadena
    os.makedirs(carpeta_fuente, exist_ok=True)
    escribir_json(os.path.join(carpeta_fuente, "source.json"),
                  {"pdb": os.path.relpath(args.pdb, carpeta_fuente),
                   "cabecera_de": os.path.relpath(origen_meta, carpeta_fuente),
                   "fecha": resumen["fecha"], "metadatos": meta, "analisis": fte}, indent=1, ensure_ascii=False)
    # Orientada como en OPM: el modelo con los planos de la membrana, para verlo (aunque se monte en agua). También la
    # dudosa (para verla y decidir), con lo que le falta; la rechazada no
    o = (fte.get("membrana") or {}).get("opm") or {}
    if o.get("orientacion"):
        h = o["homologa"]
        fuente.pdb_membrana(lista, o["orientacion"], o["mitad"], fuente.FICHERO_POSICION, notas=[
            f"makep system review: {args.pdb} oriented like OPM {o['pdbid'].upper()} ("
            + fuente.texto_homologa(h)
            + f"), RMSD {o['orientacion']['rmsd']:g} A over {o['orientacion']['pares']} CA",
            f"OPM: {o['detalle']}"] + ([f"NOT ACCEPTED (only a candidate): {x}" for x in o["motivos"]]
                                       if o.get("estado") == "dudosa" else []))
    elif os.path.exists(fuente.FICHERO_POSICION):  # la de un review anterior: ya no vale
        os.remove(fuente.FICHERO_POSICION)
    secuencias = fuente.fasta(meta, lista, f465, fte["codigo"] or su.nombre_sistema(args.pdb), fte.get("composicion"))
    if secuencias:
        with open(os.path.join(carpeta_fuente, "sequence.fasta"), "w") as f:
            f.write(secuencias)


def _imprimir(rv):
    """La portada en una terminal (--here) o todo en el log del job, y qué fichero se escribió"""
    lineas, portada, nombre_conf, reemplaza = rv.lineas, rv.portada, rv.nombre_conf, rv.reemplaza
    if sys.stdout.isatty():  # en una terminal (--here): la portada, que no se vaya arriba con los detalles
        print("\n".join(lineas[:len(portada) - 2]))
        # desde la raíz: 01_build/review.txt (rutas reales: con un enlace en medio, la relativa no existiría)
        ruta = os.path.relpath(os.path.realpath("review.txt"), os.path.realpath(os.environ.get("PWD") or "."))
        print(f"\nDetails: {ruta} ({len(lineas)} lines, less {ruta})")
    else:  # el log del job: todo
        print("\n".join(lineas))
    if rv.again:
        # las líneas de [parameters] que se tocaron, si las hay: el mensaje decía que lo demás quedaba como estaba
        par = "some lines of [parameters], " if any(getattr(rv, "again_parametros", ())) else ""
        # (y los comentarios automáticos de [general] rehechos con lo que se monta: su.rehacer_comentarios)
        rehechos = getattr(rv, "again_comentarios", ((), ()))[0]
        par += f"the comments of {' and '.join(rehechos)}, " if rehechos else ""
        par += "some comments of [bonds], " if getattr(rv, "again_enlaces", ((), ()))[0] else ""
        print(f"Rewritten in {nombre_conf}: {par}[protonation], [flips] and the states of the fork (the rest as it "
              f"was, the previous one in {su.COPIA_AGAIN}). What changed: the top of review.txt")
        return
    print(f"Written {nombre_conf}" + (f" ({su.ruta_conf()} was edited and is not touched: compare them with diff "
                                       f"{su.ruta_conf()} {nombre_conf})" if nombre_conf != su.FICHERO_CONF else
                                       " (it replaces the unedited one of the previous review)" if reemplaza else ""))


# ------------------------------------------------------------------------------------------------ build
# Por qué no se monta un residuo de la estructura (montaje_efectivo, rv.monta.fuera). Son claves, no frases: cada texto
# dice el hecho con sus palabras
FUERA_CADENA = "chains"  # su cadena no está en chains (también un agua, un cap o un ion)
FUERA_REMOVE = "remove"  # remove lo quita (un agua no: las decide crystal_waters)
FUERA_LIGANDO_NO = "ligand_no"  # [ligands] X = no (o cualquier valor que no es yes)
FUERA_SIN_DECIDIR = "undecided"  # un ligando o aditivo sin línea activa en [ligands]: sin decidir (un esencial)
FUERA_IONES = "crystal_ions_no"  # crystal_ions = no
FUERA_AGUA = "water_not_chosen"  # un agua del cristal que crystal_waters (y metal_waters) no elige
FUERA_AGUA_CHOCA = "water_clash"  # un agua de ocupación parcial que choca con el altloc elegido (aguas_que_monta)
FUERA_CAP = "cap_not_used"  # un ACE/NME del PDB que caps no usa (en 1SPD con caps = A:N, el ACE B:0)
# Por qué no se usa un ACE/NME del PDB (caps_que_pone: el campo motivo de su registro). También FUERA_CADENA y
# FUERA_REMOVE, los de su residuo, el que cierra: nunca la cadena del propio cap
CAP_NO_PEDIDO = "not_in_caps"  # caps no pide un cap en ese lado de su residuo
CAP_OTRO = "another_cap"  # otro ACE/NME del PDB cierra el mismo lado (se usa el último del fichero)
CAP_SIN_PESADOS = "no_heavy_atoms"  # no tiene ningún átomo pesado (no hay coordenadas que poner)
# Lo que dicen los textos de los enlaces de [bonds] de cada motivo (motivo_enlace_fuera)
POR_QUE_FUERA = {FUERA_CADENA: "chains", FUERA_REMOVE: "remove", FUERA_LIGANDO_NO: "[ligands] = no",
                 FUERA_SIN_DECIDIR: "no line in [ligands]", FUERA_IONES: "crystal_ions = no"}
NO_EN_BONDS = "not in [bonds]"  # un enlace del PDB sin su línea activa en [bonds] (enlace_sin_hacer)


def texto_motivos_fuera(claves, fuera):
    """'chains' o 'chains, remove': por qué no se montan esas claves (fuera: rv.monta.fuera), cada motivo una vez"""
    return ", ".join(dict.fromkeys(POR_QUE_FUERA.get(fuera.get(k), "not in the structure") for k in claves))


def texto_no_montados(claves, fuera, orden):
    """'the ones of chains C, D (chains) and H:259, H:261-268 (remove)': los residuos de claves que no se montan
    (fuera: rv.monta.fuera), los de una cadena que chains deja fuera por su cadena y los demás por sus claves, cada
    grupo con su motivo. orden: las cadenas, en su orden"""
    de_cadena = list(dict.fromkeys(k.split(":")[0] for k in claves if fuera.get(k) == FUERA_CADENA))
    otras = [k for k in claves if fuera.get(k) != FUERA_CADENA]
    partes = ([f"the ones of chain{'s' if len(de_cadena) > 1 else ''} "
               f"{fuente.tramo_cadenas(de_cadena, orden).replace(',', ', ')} (chains)"] if de_cadena else [])
    if otras:
        partes.append(f"{fuente.tramos_claves(otras)} ({texto_motivos_fuera(otras, fuera)})")
    return " and ".join(partes)


def valor_propuesto(clave, vista, propuesto, motivo):
    """El punto de CHECK IN de una opción de [general] que decide qué se monta (chains, remove). vista: su valor
    en la configuración que describe el review (rv.monta.general), propuesto: el de la propuesta, y motivo: el de la
    propuesta. Si son el mismo, 'chains = A: <motivo>'. Si no (--again con otro valor), el de la vista, y la propuesta
    como propuesta con su motivo: 'chains = A, B (chains = A proposed: <motivo>)'. El motivo de la propuesta nunca
    justifica otro valor, ni se dice de lo que se monta"""
    if " ".join(str(vista).replace(",", ", ").split()) == " ".join(str(propuesto).replace(",", ", ").split()):
        return f"{clave} = {vista}: {motivo}"
    ahora = f"{clave} = {vista}" if str(vista).strip() else f"{clave} is empty"
    return f"{ahora} ({clave} = {propuesto} proposed: {motivo})"


def comentario_valor(clave, vista, propuesto, motivo):
    """El comentario automático de makep de chains o remove en system.conf: el motivo de la propuesta si
    system.conf tiene su valor, y si no, la propuesta como propuesta ('chains = A proposed: <motivo>'). --again lo
    rehace (_escribir_again, solo el que escribió makep)"""
    texto = valor_propuesto(clave, vista, propuesto, motivo)
    return motivo if texto.startswith(f"{clave} = {vista}: ") else f"{clave} = {propuesto} proposed: {motivo}"


def comentario_chains(vista, propuesto, motivo):
    """El de chains (comentario_valor)"""
    return comentario_valor("chains", vista, propuesto, motivo)


def enlaces_que_monta(bonds, montados, atomos=None):
    """La regla de [bonds] del build: una línea enlaza (el bond de tleap, leap_in) solo si sus dos residuos se
    montan (montados: sus claves). La misma para la vista (montaje_efectivo) y los textos, así que no discrepan.
    -> (activos: [(a, b)] en el orden de [bonds], apartados: {(a, b): [las claves de sus lados que no se montan]}).
    Con los dos lados fuera el build la salta; con uno, el portal no deja montar (comprobar_contra_pdb: la otra Cys
    quedaría CYX sin pareja, el ligando = no tiene que decidirse). Ninguno de los dos es un enlace del build.
    atomos ({clave: los nombres de sus átomos}, la vista): con sus dos residuos montados, un lado sin su átomo en el
    PDB también lo aparta, con ese lado entero ('A:11@SG'): el portal no deja montar (comprobar_contra_pdb, 'has no
    atom'). leap_in no lo pasa: no llega a montarse"""
    activos, apartados = [], {}
    for a, b in bonds.items():
        sin = [x.split("@")[0] for x in (a, b) if x.split("@")[0] not in montados]
        if not sin and atomos is not None:
            sin = [x for x in (a, b) if "@" in x and x.split("@")[1] not in atomos.get(x.split("@")[0], ())]
        if sin:
            apartados[(a, b)] = sin
        else:
            activos.append((a, b))
    return activos, apartados


def motivo_enlace_fuera(sin, fuera, quien="side"):
    """Por qué no se hace un enlace de [bonds]: 'neither Cys is built (chains)' o 'B:7 is not built (chains)'. sin:
    las claves de sus lados que no se montan, fuera: el motivo de cada una (rv.monta.fuera), quien: 'Cys' o 'side'"""
    por = ", ".join(dict.fromkeys(POR_QUE_FUERA.get(fuera.get(k), "not in the structure") for k in sin))
    return f"neither {quien} is built ({por})" if len(sin) > 1 else f"{sin[0]} is not built ({por})"


def enlace_sin_hacer(a, b, monta):
    """None si el build hace el enlace a = b ('A:6@SG', 'A:11@SG'): una línea activa de [bonds] con sus dos residuos
    montados (la vista: monta.enlaces). Si no, por qué no, como lo dicen los textos: un lado o los dos que no se
    montan (motivo_enlace_fuera), un lado sin su átomo en el PDB ('A:11 has no atom SG', como el portal), o
    'not in [bonds]' (NO_EN_BONDS: su línea va comentada o no está)"""
    if any({x, y} == {a, b} for x, y in monta.enlaces):
        return None
    montadas = {r["clave"] for r in monta.lista}
    sin = [x.split("@")[0] for x in (a, b) if x.split("@")[0] not in montadas]
    quien = "Cys" if a.endswith("@SG") and b.endswith("@SG") else "side"
    if sin:
        return motivo_enlace_fuera(sin, monta.fuera, quien)
    sin_atomo = next((v for (x, y), v in (getattr(monta, "enlaces_fuera", None) or {}).items() if {x, y} == {a, b}),
                     [])
    sin_atomo = [x for x in sin_atomo if "@" in x]
    return ", ".join(f"{x.split('@')[0]} has no atom {x.split('@')[1]}" for x in sin_atomo) or NO_EN_BONDS


def linea_activa(a, b, monta):
    """¿Está activa la línea a = b en el [bonds] que describe la vista, la haga o no el build (monta.enlaces y
    monta.enlaces_fuera)? Una comentada, o que no está, no está en ninguna de las dos"""
    return any({x, y} == {a, b} for x, y in list(monta.enlaces) + list(getattr(monta, "enlaces_fuera", None) or {}))


def punto_artefacto(a, b, d, monta, de_a, de_b):
    """El punto de CHECK IN del disulfuro a-b (d Å) entre dos sitios de metal distintos (de_a y de_b: lo que une cada
    Cys, con su item), con lo que hace el build con su línea (la vista monta): la hace (el usuario la
    descomentó), activa y apartada (una Cys o las dos fuera: por qué, enlace_sin_hacer), comentada con una Cys o las
    dos fuera (por qué), o comentada con las dos montadas (la propuesta: las dos libres)"""
    por_que = enlace_sin_hacer(f"{a}@SG", f"{b}@SG", monta)
    sitios = f"{a} binds {de_a} and {b} binds {de_b}, two different sites: an artifact of the model"
    if por_que is None:
        return f"{a}@SG = {b}@SG ({d:.2f} Å) is built as a disulfide (its line is active), but {sitios}. Comment its " \
            "line for free Cys"
    if linea_activa(f"{a}@SG", f"{b}@SG", monta):
        return f"{a}@SG = {b}@SG ({d:.2f} Å) is active in [bonds] but not built ({por_que}): {sitios}"
    if por_que != NO_EN_BONDS:
        return f"{a}@SG = {b}@SG ({d:.2f} Å) left out (commented, and {por_que}): {sitios}"
    return f"{a}@SG = {b}@SG ({d:.2f} Å) left out (commented): {sitios}, built as free Cys. Uncomment it to build " \
        "the disulfide"


def estado_linea(a, b, monta):
    """El de un enlace entre dos ligandos para texto_covalente: None si el build lo hace, por qué no si su línea está
    activa y la vista la aparta (chains sin la cadena del disacárido), NO_EN_BONDS si va comentada"""
    por_que = enlace_sin_hacer(a, b, monta)
    return por_que if por_que is None or linea_activa(a, b, monta) else NO_EN_BONDS


def montaje_efectivo(c, lista, sitios=None, estricto=True):
    """Lo que monta la configuración c en la estructura lista, y por qué no lo demás: la única selección del build.
    preparar_pdb escribe exactamente esto, y el review lo describe (lo_que_monta, rv.monta.lista y rv.monta.fuera).
    Pura: no escribe nada ni cambia c ni lista.
    Elige como el build: las cadenas de chains; fuera lo de remove (las aguas no: en 2REG tienen los números de la
    His-tag); la proteína; los ligandos y aditivos con [ligands] X = yes; los iones con crystal_ions = yes; las aguas
    del cristal de aguas_que_monta. Ordena como se escribe system_clean.pdb (proteína cadena a cadena, ligandos, iones
    y aguas; con ligand_order = chain, cada ligando unido por [bonds] tras su tramo) y decide los caps (caps) sobre lo
    que se monta, con los ACE/NME que ya trae el PDB donde caps los pide. su.en_sistema no basta: da por montados los
    dos ACE de 1SPD con caps = A:N, y solo se monta el de A.
    c: {"general", "ligands"} (y "bonds", para ligand_order = chain). sitios: los sitios de metal de las aguas (por
    defecto, los de lista). estricto: un remove o un caps que no se entienden son un ValueError (el build); sin él, el
    que no se entiende se lee vacío, como en su.en_sistema, y el otro vale (el review de un system.conf editado, que lo
    dice en otro sitio).
    -> SimpleNamespace:
      lista: los residuos de la estructura que se montan, en el orden en que se escriben, con los ACE/NME del PDB que
        caps usa delante o detrás de su residuo (los caps nuevos no son residuos de la estructura: cap_n y cap_c)
      elegidos: los mismos sin esos ACE/NME (lo que recorre preparar_pdb)
      fuera: {clave: motivo} de cada residuo de la estructura que no se monta (FUERA_*: el primero que lo deja fuera)
      aguas y motivos_aguas: las aguas del cristal que se montan y lo que lo decide, como las da aguas_que_monta
      cortes (las claves tras un hueco de lo que se monta), cap_n y cap_c (las claves con un ACE delante o un NME
      detrás), caps_pdb ({(clave, "N" o "C"): el ACE/NME del PDB que se usa}), caps (los caps y los huecos de lo que se
      monta como datos: lo pedido, lo escrito, por qué no, los pares, los ACE/NME del PDB; caps_que_pone), quitados
      (los residuos que remove quita en las cadenas que se montan, aguas no) y aguas_pdb (las aguas del cristal de
      esas cadenas): las cuentas del build
      enlaces y enlaces_fuera: las líneas de [bonds] de c que el build hace (sus dos residuos se montan) y las que
        aparta, con las claves que no se montan o el átomo que falta (enlaces_que_monta, la regla de leap_in y del
        portal), y cyx: las Cys de los enlaces que se hacen por su SG"""
    g = c["general"]
    cadenas = None if g.get("chains", "all") == "all" else {x.strip() for x in g["chains"].split(",")}
    ligands = c.get("ligands") or {}
    # cada opción por su lado: sin estricto, un caps mal escrito no se lleva un remove bueno (ni al revés)
    try:
        rangos = su.leer_remove(g.get("remove"))
    except ValueError:
        if estricto:
            raise
        rangos = []
    try:
        caps = su.leer_caps(g.get("caps"))
    except ValueError:
        if estricto:
            raise
        caps = set()
    iones = g.get("crystal_ions", "yes") == "yes"
    aguas, motivos_aguas = aguas_que_monta(c, lista, sitios)
    elegidos, fuera, quitados, aguas_pdb = [], {}, 0, 0
    for r in lista:
        t = r["tipo"]
        if cadenas is not None and r["cadena"] not in cadenas:
            fuera[r["clave"]] = FUERA_CADENA
            continue
        if rangos and t != "agua" and su.quitado(r, rangos):  # remove: colas, una copia incompleta de un ligando...
            quitados += 1
            fuera[r["clave"]] = FUERA_REMOVE
            continue
        if t == "proteina":
            elegidos.append(r)
        elif t in ("ligando", "aditivo"):
            valor = ligands.get(r["resn"])
            if valor == "yes":
                elegidos.append(r)
            else:
                fuera[r["clave"]] = FUERA_SIN_DECIDIR if valor is None else FUERA_LIGANDO_NO
        elif t == "ion":
            if iones:
                elegidos.append(r)
            else:
                fuera[r["clave"]] = FUERA_IONES
        elif t == "agua":
            aguas_pdb += 1
            if r["clave"] in aguas:
                elegidos.append(r)
            else:
                fuera[r["clave"]] = FUERA_AGUA_CHOCA if r["clave"] in motivos_aguas["chocan"] else FUERA_AGUA
        else:  # un ACE/NME del PDB (tipo cap): entra si caps lo usa (abajo)
            fuera[r["clave"]] = FUERA_CAP

    # Orden fijo, sea cual sea el del fichero (un mmCIF pone los ligandos y aguas de cada cadena tras ella; un PDB,
    # al final): proteína (cadena a cadena), ligandos, iones y aguas. Así el mismo sistema da la misma topología
    orden = {"proteina": 0, "ligando": 1, "aditivo": 1, "ion": 2, "agua": 3}
    elegidos.sort(key=lambda r: orden[r["tipo"]])
    if g.get("ligand_order", su.DEFECTOS["ligand_order"]) == "chain":
        elegidos = tras_su_tramo(elegidos, c.get("bonds") or {})
    # Huecos de lo que se monta (quitar residuos de en medio también abre uno), extremos de cada tramo de proteína y
    # los caps que se piden y se ponen (caps_que_pone)
    huecos = [(a, b) for a, b, _ in su.huecos(elegidos)]
    cortes = {b for _, b in huecos}
    datos_caps, caps_pdb = caps_que_pone(elegidos, lista, caps, huecos, fuera)
    cap_n = {k for k, lado in datos_caps["pedidos"] if lado == "N"}
    cap_c = {k for k, lado in datos_caps["pedidos"] if lado == "C"}
    montados = []
    for r in elegidos:
        if r["tipo"] == "proteina" and (r["clave"], "N") in caps_pdb:
            montados.append(caps_pdb[r["clave"], "N"])
        montados.append(r)
        if r["tipo"] == "proteina" and (r["clave"], "C") in caps_pdb:
            montados.append(caps_pdb[r["clave"], "C"])
    for r in caps_pdb.values():
        fuera.pop(r["clave"], None)
    # [bonds]: los enlaces que hace el build y los que aparta, con la regla de leap_in (enlaces_que_monta), y las
    # Cys que quedan CYX por un enlace que se hace
    de_clave = {r["clave"]: r for r in elegidos}
    enlaces, enlaces_fuera = enlaces_que_monta(c.get("bonds") or {}, de_clave,
                                               {k: {x["nombre"] for x in r["atomos"]} for k, r in de_clave.items()})
    cyx = {x.split("@")[0] for par in enlaces for x in par
           if x.endswith("@SG") and de_clave[x.split("@")[0]]["tipo"] == "proteina"}
    return SimpleNamespace(lista=montados, elegidos=elegidos, fuera=fuera, aguas=aguas, motivos_aguas=motivos_aguas,
                           cortes=cortes, cap_n=cap_n, cap_c=cap_c, caps_pdb=caps_pdb, caps=datos_caps,
                           quitados=quitados, aguas_pdb=aguas_pdb, enlaces=enlaces, enlaces_fuera=enlaces_fuera,
                           cyx=cyx)


def caps_que_pone(elegidos, lista, caps, huecos, fuera):
    """Los caps de lo que se monta, como datos: lo que pide caps y lo que escribe preparar_pdb, con la regla de átomos
    de los caps nuevos (su.sin_ace, su.sin_nme: la de cap_ace, cap_nme y las notas de preparar_pdb). Pura.
    elegidos: lo que se monta, en el orden del build (montaje_efectivo). lista: la estructura entera (los ACE/NME del
    PDB). caps: el de su.leer_caps. huecos: [(a, b)] de su.huecos(elegidos). fuera: {clave: motivo} de montaje_efectivo.
    Un lado es (clave del residuo, "N" o "C"): un ACE delante o un NME detrás.
    -> (datos, caps_pdb). caps_pdb: {lado: el ACE/NME del PDB que se usa}. datos (rv.monta.caps):
      pedidos: los lados donde caps pide un cap. escritos: los que preparar_pdb escribe (con un ACE/NME del PDB, o uno
        nuevo si su residuo tiene los átomos). sin_escribir: {lado: motivo} de los pedidos que no (FALTA_ACE, FALTA_NME:
        las palabras de la nota de preparar_pdb)
      no_caben: {lado: motivo} de cada lado de un tramo que se monta (el primero y el último de cada tramo de cadena,
        los dos de cada hueco) donde no se puede poner un cap nuevo, pida lo que pida caps
      huecos: [(a, b)] de lo que se monta, los dos residuos de cada hueco. extremos: [(cadena, primero, último)] de cada
        cadena que se monta, uno por cadena en el orden de escritura: su primer y su último residuo, aunque otra cadena
        parta sus líneas ATOM en dos tramos (V5B1-R3: los caps de cada tramo siguen siendo los del build, por tramos
        seguidos de una cadena, sin cortar por los huecos). pares: [(a, b)] de los huecos con los dos
        caps escritos (el NME tras a y, justo detrás, el ACE delante de b), sin nada entre ellos al escribir (un
        ligando unido tras el tramo de a, con ligand_order = chain, los separa)
      del_pdb: [{"clave", "nombre", "cadena", "cierra": lado, "usado", "motivo"}] de cada ACE/NME del PDB (tipo cap),
        en el orden del fichero: motivo None si se usa y, si no, el de su residuo (FUERA_CADENA, FUERA_REMOVE),
        CAP_NO_PEDIDO, CAP_SIN_PESADOS o CAP_OTRO. Decide el residuo que cierra, no la cadena del cap: uno de otra
        cadena del fichero también se usa. reusados: {lado: clave del ACE/NME del PDB que se escribe ahí}"""
    cortes = {b for _, b in huecos}
    prot = [r for r in elegidos if r["tipo"] == "proteina"]
    pedidos, no_caben, extremos = set(), {}, {}
    for k, r in enumerate(prot):
        primero = k == 0 or prot[k - 1]["cadena"] != r["cadena"]
        ultimo = k == len(prot) - 1 or prot[k + 1]["cadena"] != r["cadena"]
        # el primero y el último de cada cadena (uno por cadena); los caps, por tramos seguidos (primero, ultimo)
        extremos.setdefault(r["cadena"], [r["cadena"], r["clave"], r["clave"]])[2] = r["clave"]
        lado_n, lado_c = (r["clave"], "N"), (r["clave"], "C")
        if primero or r["clave"] in cortes:
            if su.sin_ace(r):
                no_caben[lado_n] = su.sin_ace(r)
        if ultimo or prot[k + 1]["clave"] in cortes:
            if su.sin_nme(r):
                no_caben[lado_c] = su.sin_nme(r)
        if (primero and ("termini" in caps or f"{r['cadena']}:N" in caps)) or \
                (r["clave"] in cortes and "gaps" in caps):
            pedidos.add(lado_n)
        if (ultimo and ("termini" in caps or f"{r['cadena']}:C" in caps)) or \
                (not ultimo and prot[k + 1]["clave"] in cortes and "gaps" in caps):
            pedidos.add(lado_c)
    # los ACE/NME que ya trae el PDB (con algún átomo pesado: sus coordenadas), por el residuo al que cierran (el
    # último, si hay dos), y de ellos los que caps usa. Uno en remove o de otra cadena también, si cierra un residuo
    # que se monta: el build pone sus coordenadas
    del_pdb = [r for r in lista if r["tipo"] == "cap"]
    con_pesados = {(r["cap_de"], r["lado"]): r for r in del_pdb
                   if any(a["elemento"] not in ("H", "D") for a in r["atomos"])}
    caps_pdb = {lado: r for lado, r in con_pesados.items() if lado in pedidos}
    registros = []
    for r in del_pdb:
        lado = (r["cap_de"], r["lado"])
        if caps_pdb.get(lado) is r:
            motivo = None
        elif fuera.get(r["cap_de"]) in (FUERA_CADENA, FUERA_REMOVE):
            motivo = fuera[r["cap_de"]]
        elif lado not in pedidos:
            motivo = CAP_NO_PEDIDO
        elif not any(a["elemento"] not in ("H", "D") for a in r["atomos"]):
            motivo = CAP_SIN_PESADOS
        else:
            motivo = CAP_OTRO
        registros.append({"clave": r["clave"], "nombre": r["resn"], "cadena": r["cadena"], "cierra": lado,
                          "usado": motivo is None, "motivo": motivo})
    sin_escribir = {lado: no_caben[lado] for lado in pedidos if lado not in caps_pdb and lado in no_caben}
    escritos = pedidos - set(sin_escribir)
    # una pareja: los dos caps seguidos en el orden de escritura (el de elegidos). Un ligando unido tras el tramo de a
    # (ligand_order = chain, tras_su_tramo) va entre el NME y el ACE, y entonces no lo son
    orden = {r["clave"]: i for i, r in enumerate(elegidos) if r["tipo"] == "proteina"}
    datos = {"pedidos": pedidos, "escritos": escritos, "sin_escribir": sin_escribir, "no_caben": no_caben,
             "huecos": huecos, "extremos": [tuple(x) for x in extremos.values()],
             "pares": [(a, b) for a, b in huecos if (a, "C") in escritos and (b, "N") in escritos
                       and orden[b] == orden[a] + 1],
             "del_pdb": registros, "reusados": {lado: r["clave"] for lado, r in caps_pdb.items()}}
    return datos, caps_pdb


# ------------------------------------------------------------ el inventario de los caps y los huecos de CHAINS (V5b.2)
# Primero los registros (inventario_caps, datos planos), después las frases (frase_caps, una por registro): CHAINS no
# escribe nada más de los caps ni de los huecos, y nada lee un hecho de una frase. El tipo de cada registro
INV_DEL_PDB = "pdb_caps"  # los ACE/NME que ya trae el PDB, todos, cada uno con si se usa y por qué no
INV_EXTREMOS = "chain_ends"  # los caps nuevos que se escriben fuera de un hueco (los extremos de cada tramo)
INV_SIN_ESCRIBIR = "not_written"  # los caps pedidos que no se escriben, fuera de un hueco, con su motivo
INV_HUECOS = "gaps"  # la cabecera de los huecos: cuántos cierra caps = gaps por los dos lados en lo que se monta
INV_HUECO = "gap"  # una fila: un hueco del PDB (y lo que es en lo que se monta) o uno que solo tiene lo que se monta
# Qué es: lo que se monta ahora, lo que haría caps = gaps (caps no lo pide) o la evidencia del PDB
INV_MONTADO, INV_POSIBLE, INV_PDB = "built", "possible", "pdb"
# Lo que es en lo que se monta un hueco del PDB (la relación de su fila), y el de uno que el PDB no tiene
HUECO_IGUAL = "same"  # el mismo hueco, entre los mismos residuos
HUECO_OTROS = "other_residues"  # un hueco entre otros residuos (remove quita alguno de los suyos)
HUECO_PARTE = "part"  # parte de un hueco de lo que se monta que ya cuenta otra fila (remove junta dos huecos)
HUECO_SIN_CADENA = "chain_not_built"  # su cadena no se monta (chains)
HUECO_NO = "not_a_gap"  # no es un hueco en lo que se monta (remove quita un lado y todo lo de detrás o delante)
HUECO_NUEVO = "new"  # un hueco de lo que se monta que el PDB no tiene (remove quita residuos de en medio)
# El estado de cada lado de un hueco de lo que se monta (el NME tras el primero, el ACE delante del segundo)
LADO_ESCRITO = "written"  # un cap nuevo
LADO_DEL_PDB = "pdb"  # un ACE/NME del PDB (su registro es el de INV_DEL_PDB)
LADO_FALTA = "not_written"  # pedido y no escrito (su motivo: las palabras de la nota de preparar_pdb)
LADO_POSIBLE = "possible"  # caps no lo pide, y se podría escribir
LADO_IMPOSIBLE = "impossible"  # caps no lo pide, y no se podría escribir (su motivo)
# El estado de un hueco de lo que se monta: cerrado (sus dos caps escritos), con uno o sin ninguno. Sin gaps en caps,
# si se podría cerrar o no
CERRADO, CON_UNO, SIN_CAPS = "closed", "one_cap", "no_cap"
SE_PUEDE, NO_SE_PUEDE = "closable", "not_closable"


def inventario_caps(datos, cortes, fuera, orden):
    """El inventario de los caps y los huecos de CHAINS: [registro], datos planos, del que sale cada frase (frase_caps,
    una por registro). Pura. datos: los caps de la vista (rv.monta.caps, caps_que_pone). cortes: los huecos del PDB, la
    evidencia ([(a, b, distancia C-N o None)] de su.huecos sobre la estructura). fuera: {clave: motivo FUERA_*} de la
    vista. orden: [(clave, cadena)] de los residuos de proteína de la estructura, en el orden del fichero.
    Cada registro: "tipo" (INV_*), "que" (INV_MONTADO, INV_POSIBLE o INV_PDB), "lados" ([(clave, "N" o "C")]),
    "estado" y "motivos" ({lado: motivo}). Y según el tipo:
      INV_DEL_PDB: "caps", los registros del_pdb de datos (todos, en el orden del fichero). lados: los que se usan
      INV_EXTREMOS: lados, los caps nuevos que se escriben y no son de un hueco
      INV_SIN_ESCRIBIR: lados, los pedidos que no se escriben y no son de un hueco (con su motivo)
      INV_HUECOS: siempre uno (sin filas, el de 'No gaps'). "filas" (cuántas), "montados" (los huecos de lo que se
        monta), "cerrados" (de ellos, los que tienen los dos caps escritos o, sin gaps en caps, los que se podrían
        cerrar) y "como_antes" (todos cerrados, sobre los residuos del PDB: la frase de siempre)
      INV_HUECO: "residuos" ((a, b): los del PDB o, en uno que el PDB no tiene, los de lo que se monta), "distancia",
        "relacion" (HUECO_*: HUECO_SIN_CADENA si no se monta ningún residuo de su cadena, por chains o remove),
        "en_build" ((x, y): el hueco de lo que se monta, o None), "motivo" (lo que no se monta y lo cambia: 'remove',
        'chains'), lados [(x, "C"), (y, "N")] con su LADO_* en "estados" (solo la fila que
        cuenta ese hueco: no la de HUECO_PARTE)
    Completo: cada cap escrito está en un registro y solo en uno (uno del PDB, en INV_DEL_PDB: en la fila de un hueco
    es LADO_DEL_PDB), y lo están cada ACE/NME del PDB, cada hueco del PDB, cada hueco de lo que se monta y cada cap
    pedido que no se escribe"""
    escritos, reusados = set(datos["escritos"]), set(datos["reusados"])
    sin_escribir = dict(datos["sin_escribir"])
    huecos = [tuple(x) for x in datos["huecos"]]
    lados_hueco = {lado for a, b in huecos for lado in ((a, "C"), (b, "N"))}
    pide = bool(lados_hueco & set(datos["pedidos"]))  # solo gaps pide un lado de un hueco
    pos = {k: i for i, (k, _) in enumerate(orden)}
    cadena_de = dict(orden)
    construidas = {x[0] for x in datos["extremos"]}  # las cadenas de las que se monta algún residuo

    def por_orden(lados):
        return sorted(lados, key=lambda x: (pos.get(x[0], len(pos)), x[1] == "C"))
    res = []
    if datos["del_pdb"]:
        usados = [x["cierra"] for x in datos["del_pdb"] if x["usado"]]
        res.append({"tipo": INV_DEL_PDB, "que": INV_PDB, "caps": [dict(x) for x in datos["del_pdb"]], "lados": usados,
                    "estado": "all_used" if len(usados) == len(datos["del_pdb"]) else "not_all_used", "motivos": {}})
    nuevos = por_orden(x for x in escritos - reusados if x not in lados_hueco)
    if nuevos:
        res.append({"tipo": INV_EXTREMOS, "que": INV_MONTADO, "lados": nuevos, "estado": LADO_ESCRITO, "motivos": {}})
    faltan = por_orden(x for x in sin_escribir if x not in lados_hueco)
    if faltan:
        res.append({"tipo": INV_SIN_ESCRIBIR, "que": INV_MONTADO, "lados": faltan, "estado": LADO_FALTA,
                    "motivos": {x: sin_escribir[x] for x in faltan}})

    def estado_lado(lado):
        reg = registro_lado(datos, lado)  # (la regla, una vez: también la de los demás textos)
        return reg["estado"], reg["motivo"]

    def de_la_vista(x, y):
        lados = [(x, "C"), (y, "N")]
        estados = {lado: estado_lado(lado)[0] for lado in lados}
        motivos = {lado: estado_lado(lado)[1] for lado in lados if estado_lado(lado)[1]}
        hechos = sum(1 for e in estados.values() if e in (LADO_ESCRITO, LADO_DEL_PDB))
        if pide:
            estado = CERRADO if hechos == 2 else CON_UNO if hechos else SIN_CAPS
        else:
            estado = SE_PUEDE if all(e == LADO_POSIBLE for e in estados.values()) else NO_SE_PUEDE
        return {"que": INV_MONTADO if pide else INV_POSIBLE, "en_build": (x, y), "lados": lados, "estados": estados,
                "motivos": motivos, "estado": estado}
    sin_vista = {"que": INV_PDB, "en_build": None, "lados": [], "estados": {}, "motivos": {}, "estado": None}
    filas, contados = [], set()
    for a, b, d in cortes:
        fila = {"tipo": INV_HUECO, "residuos": (a, b), "distancia": d,
                "motivo": texto_motivos_fuera([k for k in (a, b) if k in fuera], fuera) or None}
        if cadena_de.get(a) not in construidas:
            # su cadena no se monta: chains la deja fuera, o remove quita todos sus residuos (V5B2-R4)
            fila.update(sin_vista, relacion=HUECO_SIN_CADENA,
                        motivo=POR_QUE_FUERA[FUERA_CADENA] if FUERA_CADENA in (fuera.get(a), fuera.get(b))
                        else fila["motivo"])
        elif (a, b) in huecos:
            fila.update(de_la_vista(a, b), relacion=HUECO_IGUAL)
            contados.add((a, b))
        else:
            # el hueco de lo que se monta que lo contiene: de la misma cadena, de antes de a hasta después de b
            cubre = next(((x, y) for x, y in huecos if cadena_de.get(x) == cadena_de.get(a)
                          and pos.get(x, len(pos)) <= pos.get(a, -1) and pos.get(b, len(pos)) <= pos.get(y, -1)), None)
            if cubre is None:
                fila.update(sin_vista, relacion=HUECO_NO)
            elif cubre in contados:
                fila.update(sin_vista, relacion=HUECO_PARTE, en_build=cubre)
            else:
                fila.update(de_la_vista(*cubre), relacion=HUECO_OTROS)
                contados.add(cubre)
        filas.append(fila)
    for x, y in huecos:
        if (x, y) not in contados:
            entre = [k for k, _ in orden[pos[x] + 1:pos[y]] if k in fuera] if x in pos and y in pos else []
            filas.append(dict(de_la_vista(x, y), tipo=INV_HUECO, residuos=(x, y), distancia=None,
                              relacion=HUECO_NUEVO, motivo=texto_motivos_fuera(entre, fuera) if entre else None))
    # la cabecera, siempre: sin filas es la de ningún hueco ('No gaps', V5B2-R5)
    montados = [f for f in filas if f["lados"]]
    res.append({"tipo": INV_HUECOS, "que": INV_MONTADO if pide else INV_POSIBLE, "lados": [], "motivos": {},
                "estado": None, "filas": len(filas), "montados": len(montados),
                "cerrados": sum(1 for f in montados if f["estado"] in (CERRADO, SE_PUEDE)),
                "como_antes": pide and all(f["relacion"] == HUECO_IGUAL and f["estado"] == CERRADO
                                           for f in filas)})
    return res + filas


def aguas_que_monta(c, lista, sitios=None):
    """Las aguas del cristal que monta la configuración c ({clave}) y lo que lo decide ({"metal": {clave: metales},
    "enterradas": set, "chocan": set}). Las que coordinan un metal que entra (metal_waters = yes, por defecto), aunque
    crystal_waters = no; con crystal_waters = all, todas; buried, las enterradas en lo que se monta; una distancia, las
    de alrededor de un ligando o un ion metálico (no Na+ ni K+) que entran. En todos los modos, fuera las de ocupación
    parcial que chocan con el altloc elegido (1A6M, 4INS). Solo las de las cadenas que se montan (remove no las quita:
    en 2REG tienen los números de la His-tag).
    Lo que entierra, lo que choca y los ligandos e iones de la distancia son los residuos que se montan (su.en_sistema:
    chains, remove, [ligands] y crystal_ions): un ligando = yes con todas sus copias en remove deja las mismas aguas que
    con = no (1HSG con remove = B:902, el MK1) y un trozo de proteína en remove (una His-tag, el lisozima T4 de 2RH1) no
    entierra ninguna. Tampoco echa ninguna por chocar: el choque es con un átomo del sistema, y uno que no se monta no
    está en el sitio del agua"""
    g = c["general"]
    cadenas = None if g.get("chains", "all") == "all" else {x.strip() for x in g["chains"].split(",")}
    sitios = su.sitios_metal(lista) if sitios is None else sitios
    cw = g.get("crystal_waters", "no")
    de_metales = su.aguas_de_metales(c, lista, sitios)
    aguas_metal = de_metales if g.get("metal_waters", "yes") == "yes" else {}
    # los tipos de antes (los ACE/NME del PDB no: en_sistema no sabe si caps los monta), y de ellos los que entran
    entorno_agua = [r for r in lista if r["tipo"] in ("proteina", "ion", "ligando", "aditivo") and su.en_sistema(c, r)]
    aguas_c = [r for r in lista if r["tipo"] == "agua" and (cadenas is None or r["cadena"] in cadenas)]
    # las que chocarían con lo que se monta con cualquier crystal_waters (los textos: ningún valor las monta). Con
    # crystal_waters = no ninguna se echa por chocar (chocan), pero los textos lo dicen igual
    chocarian = su.aguas_que_chocan(aguas_c, entorno_agua)
    chocan = chocarian if cw != "no" else set()
    enterradas = set(su.aguas_enterradas(aguas_c, entorno_agua)) if cw == "buried" else set()
    lig_cerca, corte = [], None
    if cw not in ("no", "all", "buried"):
        corte = float(cw)
        lig_cerca = [r for r in entorno_agua if r["tipo"] in ("ligando", "aditivo")]
        # y las de alrededor de un ion metálico que entra (no Na+ ni K+): antes solo las de los ligandos
        lig_cerca += [st["residuo"] for st in sitios if st["tipo"] == "ion" and not st["alcalino"]
                      and su.en_sistema(c, st["residuo"])]
    # las de la distancia (cerca): también lo que dicen los textos (aguas_de_la_vista)
    cerca = {r["clave"] for r in aguas_c
             if lig_cerca and any(su.cercanos([r], lig, corte, ("agua",)) for lig in lig_cerca)}
    # cristal: las que monta crystal_waters solo, sin metal_waters (los textos: lo que haría metal_waters = no)
    cristal = {r["clave"] for r in aguas_c if r["clave"] not in chocan and (
        cw == "all" or r["clave"] in enterradas or r["clave"] in cerca)}
    montadas = cristal | {r["clave"] for r in aguas_c if r["clave"] in aguas_metal}
    # de_metal: las de las cadenas que se montan que unen un metal que entra, diga lo que diga metal_waters (los textos
    # de metal_waters: cuáles monta otra cosa con metal_waters = no)
    claves_c = {r["clave"] for r in aguas_c}
    return montadas, {"metal": aguas_metal, "enterradas": enterradas, "chocan": chocan, "cerca": cerca,
                      "chocarian": chocarian, "de_metal": {k: v for k, v in de_metales.items() if k in claves_c},
                      "cristal": cristal}


def aguas_de_la_vista(monta):
    """Las aguas del cristal que se montan y por qué, de la vista del montaje efectivo (rv.monta: aguas y
    motivos_aguas, de aguas_que_monta). Es lo único de lo que un texto dice qué aguas se quedan, cuántas y por qué: ni
    de la propuesta (rv.g, rv.enterradas) ni de todas las aguas de las cadenas.
    -> SimpleNamespace: cw y mw (los crystal_waters y metal_waters de la configuración que describe el review),
    montadas ({clave}), metal ({clave: ['MG A:202'...]} de las que se montan por un metal), enterradas y cerca (las que
    se montan por enterradas o por la distancia), chocan (las que se quedan fuera por chocar), chocarian (las que no
    monta ningún crystal_waters porque chocarían), de_metal ({clave: metales} de las de las cadenas que se montan que
    unen un metal que entra, diga lo que diga metal_waters), de_cadenas (cuántas aguas del cristal tienen las cadenas
    que se montan) y cristal (las que monta crystal_waters solo: las que se quedarían con metal_waters = no)"""
    general, motivos, montadas = monta.general, monta.motivos_aguas, set(monta.aguas)
    return SimpleNamespace(
        cw=str(general.get("crystal_waters", "no")), mw=general.get("metal_waters", "yes"), montadas=montadas,
        metal={k: v for k, v in motivos["metal"].items() if k in montadas},
        enterradas=(motivos["enterradas"] - motivos["chocan"]) & montadas,
        cerca=set(motivos.get("cerca", ())) & montadas, chocan=motivos["chocan"] - montadas,
        chocarian=set(motivos.get("chocarian", motivos["chocan"])) - montadas,
        de_metal=dict(motivos.get("de_metal", motivos["metal"])), de_cadenas=monta.aguas_pdb,
        cristal=set(motivos.get("cristal", montadas - set(motivos["metal"]))) & montadas)


def _unen(metal):
    """'the 2 that bind MG A:202' o 'the one that binds MG A:202' de las aguas metal ({clave: metales})"""
    unen = ", ".join(dict.fromkeys(m for v in metal.values() for m in v))
    return f"the {len(metal)} that bind {unen}" if len(metal) > 1 else f"the one that binds {unen}"


def frase_aguas(info, n_pdb):
    """Qué aguas del cristal se montan y por qué (info: aguas_de_la_vista), sin el número del PDB: 'the 6 buried are
    kept: crystal_waters = buried, and the 2 that bind MG A:202: metal_waters = yes'. n_pdb: las aguas del cristal
    del PDB (la evidencia), con las que se ve si crystal_waters = all las monta todas"""
    cw, metal = info.cw, info.metal
    unen = list(dict.fromkeys(m for v in metal.values() for m in v))
    txt_metal = ((f", and the {len(metal)} that bind" if len(metal) > 1 else ", and the one that binds")
                 + f" {', '.join(unen)}: metal_waters = yes" if metal and cw != "all" else "")
    if cw == "no":
        return "not kept: crystal_waters = no" + txt_metal.replace(", and the", ", except the")
    if cw == "all":
        if len(info.montadas) == n_pdb:
            return "kept: crystal_waters = all"
        # las que no: las de las cadenas que no se montan y las de ocupación parcial que chocan con lo que se monta
        fuera = n_pdb - info.de_cadenas
        return (f"{len(info.montadas)} kept: crystal_waters = all"
                + (f", {fuente.plural(fuera, 'other')} in chains that are not built" if fuera else "")
                + (f", {len(info.chocan)} of partial occupancy that clash with what is built" if info.chocan else ""))
    if cw == "buried":
        return f"the {len(info.enterradas)} buried are kept: crystal_waters = buried" + txt_metal
    return (f"the {len(info.cerca)} within {cw} Å of a ligand or a metal ion are kept: crystal_waters = {cw}"
            + txt_metal)


def motivo_enterradas(info, sin_cabecera):
    """El motivo de crystal_waters = buried (el comentario de system.conf y el punto de CHECK IN), con lo que monta la
    vista (info: aguas_de_la_vista): cuántas de las aguas del cristal de las cadenas que se montan están enterradas
    y se quedan. sin_cabecera: el PDB no tiene cabecera (sus aguas se toman como de un cristal)"""
    n, de = len(info.enterradas), info.de_cadenas
    # sin enterradas, el no es solo de las enterradas: las de un metal que entra se quedan (metal_waters = yes)
    otras = (f"only {_unen(info.metal)} {'are' if len(info.metal) > 1 else 'is'} kept, metal_waters = yes"
             if info.metal else "none is kept")
    return ((f"{n} of the {de} crystal waters {'is' if n == 1 else 'are'} buried (at most 5 % of their surface open "
             "to the solvent): kept, the solvent takes long to fill those cavities" if n else
             f"none of the {de} crystal waters of the chains that are built is buried (at most 5 % of their surface "
             f"open to the solvent): {otras}")
            + (" (the file has no header: its waters are taken as those of a crystal)" if sin_cabecera else "")
            + f". {otros_valores_aguas(info)}")


def otros_valores_aguas(info):
    """'no: none, all: every one': lo que montaría cada uno de los otros valores de crystal_waters, de la vista (info:
    aguas_de_la_vista). Con no, las de un metal que entra si metal_waters = yes (info.metal: con yes son todas
    las que monta). Con all, las de las cadenas que se montan menos las que chocan (chocarian: ninguna se monta)"""
    no = f"only {_unen(info.metal)} (metal_waters = yes)" if info.metal else "none"
    k, de = len(info.chocarian), info.de_cadenas
    todas = (f"{de - k} of the {de} ({k} of partial occupancy {'clashes' if k == 1 else 'clash'} with what is built)"
             if k else "every one")
    return f"no: {no}, all: {todas}"


def motivo_metal_waters(info):
    """El motivo de metal_waters (el comentario de system.conf), con lo que monta la vista (info: aguas_de_la_vista):
    las aguas de las cadenas que se montan que unen un metal que entra (de_metal) y, con metal_waters = no, las que
    monta igual crystal_waters (no las deja fuera metal_waters). Con yes, lo que haría no: dejar fuera las que no monta
    crystal_waters solo (info.cristal)"""
    de = info.de_metal
    if not de:
        return "no crystal water of the chains that are built binds a metal that is built: none is kept for that"
    unen = ", ".join(dict.fromkeys(m for v in de.values() for m in v))
    pre = f"{fuente.plural(len(de), 'crystal water')} {'binds' if len(de) == 1 else 'bind'} {unen}: "
    if info.mw != "no":
        igual = [k for k in de if k in info.cristal]
        resto = len(de) - len(igual)
        no = ("leave them out" if not igual else
              f"crystal_waters = {info.cw} keeps {'it' if len(de) == 1 else 'them'} all the same" if not resto else
              f"crystal_waters = {info.cw} keeps {len(igual)} of them ({', '.join(igual)}) all the same and the "
              f"{'other' if resto == 1 else f'other {resto}'} {'is' if resto == 1 else 'are'} left out")
        return pre + f"kept even with crystal_waters = no (no: {no})"
    otras = [k for k in de if k in info.montadas]
    if not otras:
        return pre + "metal_waters = no leaves them out (yes: kept even with crystal_waters = no)"
    if len(otras) == len(de):
        return (pre + f"crystal_waters = {info.cw} keeps {'it' if len(de) == 1 else 'them'}, metal_waters = no does "
                "not change that (yes: kept even with crystal_waters = no)")
    resto = len(de) - len(otras)
    return (pre + f"crystal_waters = {info.cw} keeps {len(otras)} of them ({', '.join(otras)}) and metal_waters = no "
            f"leaves out the {'other' if resto == 1 else f'other {resto}'} (yes: kept even with crystal_waters = no)")


def texto_aguas_puente(fuera_p, chocarian, cw):
    """Los textos de GOOD TO KNOW de las aguas del cristal puente entre un ligando y la proteína que no se montan
    (fuera_p: las de aguas_puente con montada False), con su motivo de la vista: las que chocarían (chocarian, de
    aguas_de_la_vista: ningún crystal_waters las monta) aparte de las demás (crystal_waters = all las monta, y una
    distancia si no es ya la opción). cw: el crystal_waters de la configuración que se describe"""
    def detalle(xs):
        return (", ".join(f"{x['resn']} {x['clave']}: {x['ligando'].rsplit(' ', 2)[0]} and "
                          + ", ".join(t.rsplit(' ', 2)[0] for t in x["residuos"][:2]) for x in xs[:3])
                + (" ..." if len(xs) > 3 else ""))

    def cabeza(xs):
        return (f"{fuente.plural(len(xs), 'crystal water')} between a ligand and the protein "
                f"{'is' if len(xs) == 1 else 'are'} not built ({detalle(xs)}): ")
    res = []
    libres = [x for x in fuera_p if x["clave"] not in chocarian]
    chocan = [x for x in fuera_p if x["clave"] in chocarian]
    if libres:
        res.append(cabeza(libres) + ("crystal_waters = all, or a distance in A around the ligands, keeps them"
                                     if cw in ("no", "buried") else "crystal_waters = all keeps them")
                   + ". The solvent may take a while to fill the site")
    if chocan:
        uno = len(chocan) == 1
        res.append(cabeza(chocan) + f"{'it has' if uno else 'they have'} partial occupancy and "
                   f"{'clashes' if uno else 'clash'} with what is built, so no crystal_waters keeps "
                   f"{'it' if uno else 'them'}. The solvent may take a while to fill the site")
    return res


def motivos_por_agua(info):
    """{clave: por qué se monta} de cada agua del cristal que se monta (info: aguas_de_la_vista): 'metal_waters =
    yes' o 'crystal_waters = buried'... (METALS). Con crystal_waters = all, todas por all: las monta igual, y
    metal_waters no cambia nada (lo que dicen frase_aguas y motivo_metal_waters). Antes la fila waters de un sitio
    con todas sus aguas montadas por all decía metal_waters = yes y callaba el motivo"""
    return {k: "metal_waters = yes" if k in info.metal and info.cw != "all" else f"crystal_waters = {info.cw}"
            for k in info.montadas}


# Lo de [general] que dice CHECK IN, en su orden. crystal_waters y metal_waters, de la configuración que describe el
# review (general_portada)
GENERAL_PORTADA = ("name", "force_field", "water", "box", "buffer", "cation", "salt", "crystal_waters", "metal_waters",
                   "hmr")
AGUAS_GENERAL = ("crystal_waters", "metal_waters")
# Las claves de [general] cuyo hecho ya lee la vista del montaje efectivo (las aguas del cristal). Su comentario
# automático (el motivo que escribe makep) sale de motivos_de_la_vista, y --again lo rehace (_escribir_again,
# su.rehacer_comentarios) si es el que escribió makep, byte a byte (el registro de review.json)
GENERAL_DE_LA_VISTA = ("crystal_waters", "metal_waters")


# [bonds]: el comentario automático de makep de cada línea activa dice si el build hace el enlace (la vista:
# enlace_sin_hacer), y --again lo rehace con lo que se monta ahora (comentarios_enlaces, su.rehacer_comentarios con
# seccion = "bonds"). Antes "neither Cys is built now" quedaba tras ampliar chains, y "A:265 is built as CYX" tras
# ACM = no. Solo el que escribió makep, byte a byte (el registro de review.json): uno del usuario, aunque solo
# cambie la distancia, queda, y review.txt lo dice
SS_DE = {"header": " (SSBOND of the header)", "uniprot": " (a disulfide in UniProt)",
         "copies": " (a disulfide in the other copies)"}
SS_DUDOSO = (", but a Cys of a metal or cluster site (review.txt, DISULFIDES): it may be an artifact. Comment this "
             "line to build them as free Cys")
SS_NINGUNA = ", neither Cys is built now (chains, remove): the build skips it"


def comentario_apartado(tipo, d, x, y=None):
    """El comentario automático de una línea de [bonds] que la propuesta deja comentada (_escribir_conf), con la
    distancia d ('2.05'). tipo: 'ss_artefacto' (el disulfuro x-y de dos sitios de metal), 'ss_uno' (x, la Cys que no
    se monta), 'cov_esencial', 'cov_fuera' y 'cov_remove' (el enlace a una Cys del ligando x que no entra). Si el
    usuario activa la línea con él, es de makep: --again lo rehace (está en el registro, su.comentarios_conf)"""
    return {"ss_artefacto": f"{d} Å, left out: {x} and {y} bind two different metal sites (review.txt, DISULFIDES), "
                            "an artifact of the model. Uncomment it to build it",
            "ss_uno": f"{d} Å, left out: {x} is not built (chains, remove). Uncomment it if you build both",
            "cov_esencial": f"covalent bond of {x} ({d} Å): makep cannot build {x}, decide in [ligands] (review.txt, "
                            "HETATM)",
            "cov_fuera": f"covalent bond of {x} ({d} Å): {x} is left out ([ligands] {x} = no, review.txt, HETATM)",
            "cov_remove": f"covalent bond of {x} ({d} Å), left out ([ligands] {x} = no). Uncomment it if you build "
                          "it"}[tipo]


def comentario_disulfuro(d, de, dudoso, sin):
    """El comentario automático de la línea activa de un disulfuro en [bonds]: la distancia (d, '2.05'), de dónde sale
    (de: SS_DE) y lo que hace el build con lo que se monta (sin: sus Cys que no se montan). Las dos fuera: el build
    la salta. Una: la otra quedaría CYX sin pareja, el portal no deja montar. Ninguna: el disulfuro, con la nota del
    artefacto si dudoso (una Cys de un sitio de metal)"""
    if len(sin) > 1:
        return f"{d} Å{SS_NINGUNA}"
    if sin:
        return (f"{d} Å{de}, {sin[0]} is not built now (chains, remove) and the other one is: build both, or comment "
                "this line")
    return f"{d} Å{de}" + (SS_DUDOSO if dudoso else "")


def comentario_covalente(resn, d, otro, sin_hacer):
    """El comentario automático de la línea activa del enlace de un ligando a una Cys (otro) en [bonds]: CYX solo si
    el build lo hace (sin_hacer: enlace_sin_hacer, None si lo hace)"""
    if sin_hacer:
        return (f"covalent bond of {resn} ({d} Å): not made now ({sin_hacer}), {otro} is not CYX. {resn} needs the "
                "parameters of its bonded form")
    return f"covalent bond of {resn} ({d} Å): {otro} is built as CYX. {resn} needs the parameters of its bonded form"


def comentarios_enlaces(rv):
    """{lado izquierdo: el comentario automático de ahora} de cada línea activa de [bonds] del system.conf del usuario
    (rv.again.base, el que describe rv.monta) que es un disulfuro de rv.ss o el enlace de un ligando a una Cys (lo
    que rehace --again). Los demás (una línea que escribió el usuario) no tienen uno de makep"""
    bonds = rv.again.base.get("bonds") or {}
    if not bonds:
        return {}
    monta = rv.monta
    montadas = {r["clave"] for r in monta.lista}
    ss = {(f"{a}@SG", f"{b}@SG"): (a, b, d) for a, b, d in rv.ss}
    cov = {tuple(su.linea_enlace(e).split(" = ")): e for e in rv.covalentes if su.enlace_construible(e)}
    res = {}
    for a, b in bonds.items():
        if (a, b) in ss:
            x, y, d = ss[(a, b)]
            res[a] = comentario_disulfuro(f"{d:.2f}", SS_DE.get(rv.ss_origen.get((x, y)), ""), ss[(a, b)] in
                                          rv.ss_dudosos, [k for k in (x, y) if k not in montadas])
        elif (a, b) in cov:
            e = cov[(a, b)]
            res[a] = comentario_covalente(e["ligando"]["resn"], f"{e['d']:.2f}", e["otro"]["clave"],
                                          enlace_sin_hacer(a, b, monta))
    return res


def motivos_de_la_vista(info, sin_cabecera, n_pdb):
    """{clave: el comentario automático} de las claves de GENERAL_DE_LA_VISTA, de lo que monta la vista (info:
    aguas_de_la_vista): el de crystal_waters (motivo_enterradas con buried, si no frase_aguas) y el de metal_waters
    (motivo_metal_waters). sin_cabecera: el PDB no tiene cabecera. n_pdb: las aguas del cristal del PDB"""
    return {"crystal_waters": (motivo_enterradas(info, sin_cabecera) if info.cw == "buried"
                               else frase_aguas(info, n_pdb)),
            "metal_waters": motivo_metal_waters(info)}


def general_portada(propuesta, efectiva):
    """'name = x, ..., crystal_waters = buried, hmr = no': lo de [general] (GENERAL_PORTADA) de la propuesta (rv.g) y,
    de crystal_waters y metal_waters, el valor de la configuración que describe el review (efectiva: rv.monta.general,
    con --again el system.conf del usuario), con el de la propuesta, si es otro, como propuesta"""
    res = []
    for k in GENERAL_PORTADA:
        if k not in propuesta:  # (metal_waters, sin aguas de un metal: la propuesta no lo escribe)
            continue
        if k not in AGUAS_GENERAL:
            res.append(f"{k} = {propuesta[k]}")
            continue
        valor = efectiva.get(k, su.DEFECTOS.get(k))
        res.append(f"{k} = {valor}" + (f" ({propuesta[k]} proposed)" if propuesta[k] != valor else ""))
    return ", ".join(res)


def preparar_pdb(c, lista, destino, auto=None, sitios=None):
    """
    system_clean.pdb con lo que dice la configuración: las cadenas, los ligandos y aditivos, los iones y las aguas
    elegidos, por ese orden (cada grupo en el orden del PDB); nombres de protonación y CYX; sin los H de la proteína
    (tleap los pone con sus nombres); TER al final de cada cadena, en los huecos y tras cada residuo que no es
    proteína. También: residuos quitados (remove), mutaciones (cadena lateral fuera, tleap la reconstruye) y caps
    ACE/NME (caps). Los ligandos de auto (los de makep system params: {resn: plan}) van con los H que se les
    pusieron, con los nombres de su mol2. sitios: los sitios de metal con los que se deciden las aguas (por defecto,
    los de lista; el build con relax pasa los del PDB, de antes de mover el sitio)
    -> ([(nº de tleap, clave, resn)], {"caps": [...], "mutaciones": [...], "quitados": n, "avisos": [...]})
    """
    g = c["general"]
    mutaciones = {k: su.objetivo_mutacion(v) for k, v in c.get("mutations", {}).items()}
    hecho = {"caps": [], "mutaciones": [], "quitados": 0, "avisos": [], "aguas_pdb": 0, "aguas_cristal": 0,
             "aguas_metal": [], "montados": []}  # montados: los residuos tal como se escriben (protonacion_modelo)
    sitios = su.sitios_metal(lista) if sitios is None else sitios
    # Qué se monta, en qué orden y con qué caps: montaje_efectivo, la misma vista que describe el review (rv.monta).
    # Aquí no se elige nada más: el build y lo que dice review.txt no pueden discrepar
    vista = montaje_efectivo(c, lista, sitios)
    info_aguas = vista.motivos_aguas
    aguas_metal = info_aguas["metal"]
    hecho["aguas_enterradas"] = len(info_aguas["enterradas"] - info_aguas["chocan"])
    hecho["aguas_chocan"] = len(info_aguas["chocan"])
    hecho["quitados"], hecho["aguas_pdb"] = vista.quitados, vista.aguas_pdb
    elegidos = vista.elegidos
    aguas_cristal = [r for r in elegidos if r["tipo"] == "agua"]
    hecho["aguas_cristal"] = len(aguas_cristal)
    hecho["aguas_metal"] = [f"{r['clave']} ({', '.join(aguas_metal[r['clave']])})" for r in aguas_cristal
                            if r["clave"] in aguas_metal]
    ss = {}
    for a, b in c["bonds"].items():
        for lado in (a, b):
            clave, at = lado.split("@")
            if at == "SG":
                ss[clave] = True

    cortes, cap_n, cap_c = vista.cortes, vista.cap_n, vista.cap_c
    pesados = [[a["x"], a["y"], a["z"]] for r in elegidos for a in r["atomos"] if a["elemento"] not in ("H", "D")] \
        if cap_n else []
    # los ACE/NME que ya trae el PDB y que caps usa: con sus coordenadas (sus pesados, tleap pone los H)
    del_pdb = {k: {a["nombre"]: [a["x"], a["y"], a["z"]] for a in r["atomos"] if a["elemento"] not in ("H", "D")}
               for k, r in vista.caps_pdb.items()}

    # Residuos numerados 1..N en el orden de escritura (el de la topología): tleap usa el número del PDB en
    # mol.N (bond) y con varias cadenas se repiten (A:33 y B:33). numbering.txt guarda el original
    numeracion, n_atomo = [], 0
    lineas = []
    previo = None
    nme_previo = None  # (cadena, clave, posiciones) del último NME puesto: el ACE del otro lado del hueco lo evita

    def escribir_cap(nombre_cap, posiciones, base, clave, del_pdb=False):
        nonlocal n_atomo
        n = len(numeracion) + 1
        for nombre_at, xyz in posiciones.items():
            n_atomo += 1
            a = dict(base, x=xyz[0], y=xyz[1], z=xyz[2], resi=n, icode="", elemento=nombre_at[0])
            lineas.append(linea_pdb(a, n_atomo, nombre_cap, nombre_at, "ATOM"))
        numeracion.append((n, f"{clave}{'<' if nombre_cap == 'ACE' else '>'}{nombre_cap}", nombre_cap))
        hecho["caps"].append(f"{nombre_cap} {'before' if nombre_cap == 'ACE' else 'after'} {clave}")
        if del_pdb:  # los que ya traía el PDB: no son un cambio
            hecho.setdefault("caps_pdb", []).append(hecho["caps"][-1])

    for r in elegidos:
        t = r["tipo"]
        nuevo = len(numeracion) + 1
        if t == "proteina":
            base = su.BASE.get(r["resn"], r["resn"])
            mut = mutaciones.get(r["clave"])
            if mut:  # [mutations]: el residuo nuevo, con la cadena principal y lo que comparten
                if r["clave"] in ss:
                    raise SystemExit(f"ERROR: {r['clave']} is in [mutations] and in [bonds] by its SG")
                hecho["mutaciones"].append(f"{r['clave']} {r['resn']} -> {mut[0]}")
                base = mut[1]
                r = dict(r, resn=base, atomos=su.atomos_mutados(r, base))
            resn = c["protonation"].get(r["clave"])
            if not resn and mut and mut[0] != mut[1]:
                resn = mut[0]  # A:57 = HID: ese estado (si [protonation] no dice otro)
            if resn and resn not in su.ESTADOS.get(base, []):
                raise SystemExit(f"ERROR: [protonation] {r['clave']} = {resn}, but that residue is {r['resn']}")
            if not resn:
                resn = ("CYX" if r["clave"] in ss else "CYS") if base == "CYS" else (
                    "HIE" if base == "HIS" else ("MET" if r["resn"] == "MSE" and g.get("mse_to_met") == "yes" else
                                                 (base if r["resn"] in su.BASE and base in su.ESTADOS else r["resn"])))
            if r["clave"] in ss and resn != "CYX":
                raise SystemExit(f"ERROR: {r['clave']} is in [bonds] by its SG and in [protonation] as {resn}")
            if resn == "CYX" and r["clave"] not in ss:
                raise SystemExit(f"ERROR: {r['clave']} is CYX but its SG bond is not in [bonds] (tleap "
                                 "would leave the S unbonded)")
            if previo is not None and (previo["tipo"] != "proteina" or previo["cadena"] != r["cadena"]
                                       or r["clave"] in cortes):
                lineas.append("TER\n")
            if r["clave"] in cap_n:
                pos = del_pdb.get((r["clave"], "N")) or su.cap_ace(r, pesados)
                if pos:
                    escribir_cap("ACE", pos, r["atomos"][0], r["clave"], (r["clave"], "N") in del_pdb)
                    # En un hueco de uno o dos residuos los dos caps quieren el sitio del que falta (el metilo del
                    # NME y el del ACE): cap_ace evita el NME (está en pesados) pero puede no haber sitio
                    if nme_previo and nme_previo[0] == r["cadena"]:
                        d = min(sum((u - v) ** 2 for u, v in zip(x, y)) ** 0.5 for x in pos.values()
                                for y in nme_previo[2].values())
                        if d < 2.5:
                            hecho["avisos"].append(
                                f"the NME after {nme_previo[1]} and the ACE before {r['clave']} are {d:.1f} A apart "
                                "(a short gap): makep min separates them, but a gap of a few residues is better "
                                "modeled than capped")
                    nuevo = len(numeracion) + 1
                else:
                    hecho["avisos"].append(f"no ACE before {r['clave']}: {su.sin_ace(r)}")
            # [flips]: el anillo de la His o la amida de Asn/Gln girados 180° (los nombres intercambiados)
            girar = not mut and c.get("flips", {}).get(r["clave"]) == "yes"
            if girar:
                hecho.setdefault("giros", []).append(f"{r['clave']} {r['resn']}")
            r = dict(r, atomos=[dict(a, resi=nuevo, icode="") for a in r["atomos"]])
            hecho["montados"].append(dict(r, atomos=[dict(a, nombre=su.girar_atomo(base, a["nombre"])) if girar else a
                                                     for a in r["atomos"]]))
            for a in r["atomos"]:
                if a["elemento"] in ("H", "D") or (a["nombre"] == "OXT" and r["clave"] in cap_c):
                    continue
                n_atomo += 1
                # MSE -> MET: el Se pasa a S (SD). Con mse_to_met = no se queda MSE con su SE, el de la plantilla de
                # ff19SB_modAA (antes también pasaba a SD y tleap paraba: "SD does not have a type")
                if resn == "MET" and r["resn"] == "MSE" and a["nombre"] == "SE":
                    a = dict(a, elemento="S")
                    nombre = "SD"
                else:
                    nombre = a["nombre"]
                if girar:
                    nombre = su.girar_atomo(base, nombre)
                lineas.append(linea_pdb(a, n_atomo, resn, nombre, "ATOM"))
            numeracion.append((nuevo, r["clave"], resn))
            if r["clave"] in cap_c:
                pos = del_pdb.get((r["clave"], "C")) or su.cap_nme(r)
                if pos:
                    escribir_cap("NME", pos, r["atomos"][0], r["clave"], (r["clave"], "C") in del_pdb)
                    nme_previo = (r["cadena"], r["clave"], pos)
                    pesados.extend(pos.values())  # antes cap_ace no lo veía: metilos a 0,6-2 Å en un hueco de 1
                else:
                    hecho["avisos"].append(f"no NME after {r['clave']}: {su.sin_nme(r)}")
        else:
            original = r
            if t != "agua":
                hecho["montados"].append(r)
            r = dict(r, atomos=[dict(a, resi=nuevo, icode="") for a in r["atomos"]])
            if previo is not None:
                lineas.append("TER\n")
            if t == "agua":
                resn = "WAT"
                atomos = [(a, {"OW": "O"}.get(a["nombre"], a["nombre"])) for a in r["atomos"] if a["elemento"] == "O"]
            elif t == "ion":
                resn = su.IONES[r["resn"]]
                atomos = [(a, su.ATOMO_ION.get(resn, resn)) for a in r["atomos"]]
            elif auto and r["resn"] in auto:  # con los H de makep system params (cada copia, sobre sus pesados)
                resn = r["resn"]
                cristal = {a["nombre"]: [a["x"], a["y"], a["z"]] for a in r["atomos"] if a["elemento"] not in ("H", "D")}
                centro = [sum(v[i] for v in cristal.values()) / len(cristal) for i in range(3)]
                cerca_lig = [a for o in elegidos if o is not original for a in o["atomos"]
                             if a["elemento"] not in ("H", "D")
                             and sum((a[k] - centro[i]) ** 2 for i, k in enumerate("xyz")) < 400.0]
                entorno = [[a["x"], a["y"], a["z"]] for a in cerca_lig]
                metales_cerca = [[a["x"], a["y"], a["z"]] for a in cerca_lig if a["elemento"].upper() in
                                 su.ELEMENTOS_METAL]
                atomos = [(dict(r["atomos"][0], x=xyz[0], y=xyz[1], z=xyz[2], elemento=el), n)
                          for n, el, xyz in ligandos_mod.con_h(auto[resn]["mol"], auto[resn]["receta"], cristal, entorno,
                                                               metales_cerca)]
            else:
                resn = r["resn"]
                atomos = [(a, a["nombre"]) for a in r["atomos"]]
            for a, nombre in atomos:
                n_atomo += 1
                lineas.append(linea_pdb_resn4(a, n_atomo, resn, nombre, "HETATM") if len(resn) > 3
                              else linea_pdb(a, n_atomo, resn, nombre, "HETATM"))
            numeracion.append((nuevo, r["clave"], resn))
        previo = r
    lineas.append("TER\nEND\n")
    with open(os.path.join(destino, "system_clean.pdb"), "w") as f:
        f.writelines(lineas)
    return numeracion, hecho


def unidad_parametros(ficheros, resn, rel):
    """Líneas de tleap para cargar los ficheros de un ligando"""
    lineas = []
    for f in ficheros:
        ruta = rel(f)
        ext = os.path.splitext(f)[1].lower()
        if ext == ".frcmod":
            lineas.append(f"loadamberparams {ruta}")
        elif ext in (".lib", ".off"):
            lineas.append(f"loadoff {ruta}")
        elif ext == ".mol2":
            lineas.append(f"{resn} = loadmol2 {ruta}")
        else:
            lineas.append(f"loadamberprep {ruta}")
    # frcmod después de las unidades no importa a tleap, pero primero se leen para que se vea el orden lógico
    return sorted(lineas, key=lambda l: not l.startswith("loadamberparams"))


def sal_e_iones(carga, aguas, sal):
    """(pares de la sal, (cationes, aniones) de SLTCAP o None si no se sabe la carga del soluto: entonces neutralizar
    y los pares encima, lo de antes). Los pares son los del menor de los dos (los otros |Q| neutralizan)"""
    if carga is None:
        return (round(sal * aguas / 55.5) if sal > 0 else 0), None, (sal * aguas / 55.5 if sal > 0 else 0.0)
    cat, an, n0 = su.iones_sltcap(carga, aguas, sal)
    return min(cat, an), (cat, an), n0


def leap_in(c, numeracion, rel, n_sal=None, solo_contar=False, carga=None, membrana=None, metal=None,
            guardar_soluto=None, iones=None, frcmod_1264=None):
    """Texto de leap.in. solo_contar: primera pasada (hasta solvatar, para la carga y las aguas). carga: la del
    soluto (de la primera pasada), para poner solo el ion que neutraliza. membrana: {} en la primera pasada (solo el
    soluto con sus H, solute.pdb, para empaquetar la membrana a su alrededor) o {"caja": (x, y, z)} en la segunda
    (el soluto + membrane.pdb de packmol-memgen, en vez de solvatar). iones: (cationes, aniones) de SLTCAP
    (su.iones_sltcap; sin ellos, neutralizar y n_sal pares encima, lo de antes). metal: los sitios de MCPB.py
    ({"plantillas": [(resn, mol2)], "tipos": {tipo: elemento}, "frcmods", "enlaces": [(n, átomo, n, átomo)], "sets":
    [(n, átomo, tipo, carga)]}). guardar_soluto: solo cargar y guardar el soluto con sus H en ese PDB (para MCPB.py).
    frcmod_1264: el frcmod del 12-6 de los iones con el 12-6-4 (lj1264.texto_frcmod), lo último antes del sistema"""
    g = c["general"]
    metal = metal or {}
    # Rehacerlo (tleap -f leap.in) pisa el parm7 y el rst7 del build y pone los iones en otro sitio (addIonsRand es al
    # azar): no es "it can be rerun" como decía
    lineas = ["# leap.in written by makep system build. tleap -f leap.in in this folder overwrites the topology and the",
              "# coordinates of the build, with the ions in other places (addIonsRand is random): run it in a copy"]
    if membrana and membrana.get("lipid_ext"):
        # Lipid_ext (cardiolipina, PI...: la extensión de packmol-memgen) carga GLYCAM_06j entero: antes que la
        # proteína, como hace packmol-memgen, para que los tipos que comparten (H1, H2...) sean los de la proteína
        lineas += ["source leaprc.lipid21", f"addPath {membrana['lipid_ext']}", "source leaprc.lipid_ext"]
    lineas += [f"source leaprc.protein.{g['force_field']}", f"source leaprc.water.{g['water']}"]
    # aminoácidos modificados que Amber monta (fosforilados, ALY, MSE): su leaprc, después del de la proteína
    extra, sin = su.leaprc_modificados([r for _, _, r in numeracion], g["force_field"])
    if sin:
        raise SystemExit(f"ERROR: {', '.join(sin)} has no Amber parameters for {g['force_field']}")
    lineas += [f"source {x}" for x in extra]
    if membrana is not None and not membrana.get("lipid_ext"):
        lineas.append("source leaprc.lipid21")
    # con sus parámetros: los ligandos que entran y lo demás del sistema que tiene una línea en [parameters] (un
    # aminoácido modificado: [parameters] ALY = mi.lib se ignoraba sin [ligands] ALY = yes y tleap montaba el de
    # ff19SB_modAA, y KCX = ..., lo que pide comprobar_contra_pdb, acababa en tleap sin plantilla)
    # 'missing' (la marca del review: no se encontraron) no es un fichero: antes llegaba a tleap como
    # 'loadamberprep missing' y el build paraba en el nodo (un [parameters] ACE = missing con los caps de makep)
    def ficheros(k):
        return [f for f in c["parameters"].get(k, "").split() if f.lower() != "missing"]
    ligandos = [k for k, v in c["ligands"].items() if v == "yes"]
    ligandos += [k for k in dict.fromkeys(r for _, _, r in numeracion) if k not in ligandos and ficheros(k)]
    # GAFF con cualquier ligando con parámetros (antes solo con un mol2: los de un .lib o un .prepi con tipos de GAFF
    # se quedaban sin sus enlaces: "Could not find bond parameter for atom types: c3 - c3"). Sus tipos (en minúsculas)
    # no son los de la proteína, el agua ni los iones
    if ligandos and g["gaff"] != "no" and any(f.lower() != "mcpb" for k in ligandos for f in ficheros(k)):
        lineas.append(f"source leaprc.{g['gaff']}")
    if metal.get("tipos"):  # los tipos nuevos de los sitios de MCPB.py (metales y lo que los coordina)
        lineas.append("addAtomTypes {")
        lineas += [f'        {{ "{t}"  "{el}" "sp3" }}' for t, el in sorted(metal["tipos"].items())]
        lineas.append("}")
    for k in ligandos:
        if c["parameters"].get(k, "").strip().lower() != "mcpb":  # los clusters: plantillas de metal
            lineas += unidad_parametros(ficheros(k), k, rel)
    for resn, ruta in metal.get("plantillas", []):
        lineas.append(f"{resn} = loadmol2 {ruta}")
    for ruta in metal.get("frcmods", []):
        lineas.append(f"loadamberparams {ruta}")
    if frcmod_1264:  # [metals] X = nonbonded 1264: el 12-6 del set 12-6-4 de esos iones, sobre todo lo de antes
        # (el agua, Lipid21, GAFF, los frcmod de [parameters]: tleap se queda con el último)
        lineas.append(f"loadamberparams {frcmod_1264}")
    lineas.append("mol = loadpdb system_clean.pdb")
    indice = {clave: n for n, clave, _ in numeracion}
    # solo las de sus dos residuos montados: la regla de la vista (enlaces_que_monta), que dicen los textos
    for a, b in enlaces_que_monta(c["bonds"], indice)[0]:
        (ca, aa), (cb, ab) = a.split("@"), b.split("@")
        lineas.append(f"bond mol.{indice[ca]}.{aa} mol.{indice[cb]}.{ab}")
    if guardar_soluto:
        lineas += [f"savepdb mol {guardar_soluto}", "quit"]
        return "\n".join(lineas) + "\n"
    if metal.get("enlaces"):  # los enlaces con los metales, y el tipo y la carga de cada átomo de los sitios
        lineas.append("# metal sites (MCPB.py, makep system params)")
        lineas += [f"bond mol.{n1}.{a1} mol.{n2}.{a2}" for n1, a1, n2, a2 in metal["enlaces"]]
        for n, atomo, tipo, q in metal["sets"]:
            lineas += [f"set mol.{n}.{atomo} type {tipo}", f"set mol.{n}.{atomo} charge {q:.6f}"]
    if membrana is not None and solo_contar:
        lineas += ["charge mol", "savepdb mol solute.pdb", "quit"]
        return "\n".join(lineas) + "\n"
    if not solo_contar:
        lineas.append("check mol")  # contactos y cargas del soluto (con el agua: N^2, minutos con 10^5 átomos)
    lineas.append("charge mol")
    if membrana:  # la membrana y el agua de packmol-memgen, en una caja rectangular
        lineas.append(f"mem = loadpdb {MEMBRANA_PDB}")
        for n in membrana.get("cardiolipinas") or []:  # la cabeza CLI con sus 4 colas (PA CLI OL PA OL), como lo
            lineas += [f"bond mem.{n}.C11B mem.{n + 2}.C12", f"bond mem.{n}.C21B mem.{n + 3}.C12",  # une
                       f"deletebond mem.{n + 2}.C12 mem.{n + 3}.C12"]                               # packmol-memgen
        lineas.append("mol = combine {mol mem}")
        if membrana.get("caja"):
            x, y, z = membrana["caja"]
            lineas.append(f"set mol box {{{x:.3f} {y:.3f} {z:.3f}}}")
        else:  # sin CRYST1: como hace packmol-memgen cuando monta él (la caja que abarca los radios de vdW)
            lineas.append("setBox mol vdw")
    else:
        caja = CAJAS[g["water"]]
        lineas.append(f"{'solvateOct' if g['box'] == 'octahedron' else 'solvateBox'} mol {caja} {float(g['buffer']):g}")
    if solo_contar:
        lineas.append("quit")
        return "\n".join(lineas) + "\n"
    # Las aguas del cristal (las WAT de system_clean.pdb) no son disolvente para addIonsRand: las cambiaba por iones
    # como a las de la caja (en 4DST, en el 4 % de los builds un agua del Mg2+, con un Na+ a 2,4 Å de él) y numbering.txt
    # daba su nombre a otras aguas. Así los iones van detrás de ellas y su número es el de system_clean.pdb
    cristal = [n for n, _, resn in numeracion if resn == "WAT"]
    if cristal:
        lineas.append("# crystal waters: not solvent for addIonsRand (it would replace them with ions)")
        lineas += [f"set mol.{n} restype undefined" for n in cristal]
    # Neutralizar y sal con addIonsRand (cambia aguas al azar por iones): addIons2 calcula una rejilla de cargas de
    # toda la caja y tarda minutos (5 min con 65 000 átomos). Con 0, los que hagan falta para neutralizar
    if iones is not None:  # SLTCAP: los dos números de una vez (un 0 en addIonsRand es "neutralizar")
        pon = [(ion, n) for ion, n in zip((g["cation"], g["anion"]), iones) if n > 0]
        if pon:
            lineas.append("addIonsRand mol " + " ".join(f"{ion} {n}" for ion, n in pon))
    else:
        if carga is None or carga < -0.5:
            lineas.append(f"addIonsRand mol {g['cation']} 0")
        if carga is None or carga > 0.5:
            lineas.append(f"addIonsRand mol {g['anion']} 0")
        if n_sal:
            lineas.append(f"addIonsRand mol {g['cation']} {n_sal} {g['anion']} {n_sal}")
    lineas += [f"saveamberparm mol {g['name']}.parm7 {g['name']}.rst7",
               f"savepdb mol {g['name']}_tleap.pdb", "quit"]  # no <name>.pdb: con name = el del PDB lo pisaba
    return "\n".join(lineas) + "\n"


MEMBRANA_PDB = "membrane.pdb"        # lípidos y agua de packmol-memgen (sin el soluto), en la carpeta del build
AGUA_MEMBRANA = 17.5                 # Å de agua sobre la membrana o la proteína en z (lo de packmol-memgen)
CABEZA_CARDIOLIPINA = "CLI"          # Lipid_ext: la cabeza de una cardiolipina, con 4 colas


def lipidos_ff(lipidos):
    """{lípido: "lipid21" / "lipid_ext"} de membrane = (su.catalogo_lipidos, de memgen.parm de packmol-memgen) y la
    carpeta de Lipid_ext (data/ de packmol-memgen) si alguno es de ahí. SystemExit si alguno no lo tiene
    packmol-memgen o es de grano grueso (SIRAH)"""
    carpeta = su.datos_memgen()
    catalogo = su.catalogo_lipidos(carpeta)
    if catalogo is None:
        raise SystemExit("ERROR: membrane needs the lipids of packmol-memgen (its memgen.parm), and its data folder "
                         "was not found in the Amber of the PATH")
    malos = [x for x in lipidos if x not in catalogo]
    if malos:
        raise SystemExit(f"ERROR: membrane: {', '.join(malos)} not among the lipids of packmol-memgen (packmol-memgen "
                         "--available_lipids_all lists them all)")
    cg = [x for x in lipidos if catalogo[x]["ff"] == "sirah"]
    if cg:
        raise SystemExit(f"ERROR: membrane: {', '.join(cg)} {'is' if len(cg) == 1 else 'are'} coarse-grained (SIRAH), "
                         "not for an all-atom system")
    ff = {x: catalogo[x]["ff"] for x in lipidos}
    return ff, (carpeta if "lipid_ext" in ff.values() else None)


def texto_lipidos(ff):
    """'POPE (Lipid21), POPOCL and POPI (Lipid_ext)'"""
    por_ff = {}
    for x, f in ff.items():
        por_ff.setdefault(f, []).append(x)
    return ", ".join(f"{' and '.join(xs)} ({su.FF_LIPIDOS.get(f, f)})" for f, xs in por_ff.items())


def lineas_lipidos(valor):
    """Las líneas de MEMBRANE de review.txt con los lípidos que valen en membrane = (memgen.parm de packmol-memgen),
    de Lipid21 y de Lipid_ext, y de cuál es cada uno de membrane = valor. [] sin packmol-memgen en el PATH"""
    catalogo = su.catalogo_lipidos()
    if not catalogo:
        return []
    n = {}
    for x in catalogo.values():
        n[x["ff"]] = n.get(x["ff"], 0) + 1
    lin = ["", "  Lipids for membrane = (those of packmol-memgen: packmol-memgen --available_lipids_all lists them)"]
    lin += fuente.campo("Lipid21", f"{n.get('lipid21', 0)}: PC, PE, PG, PS and PA heads with two tails of L (12:0), "
                        "M (14:0), P (16:0), S (18:0), O (18:1), A (20:4) or H (22:6) (POPC, POPE, DOPG...), "
                        "sphingomyelins (PSM...) and cholesterol (CHL1)", 4, 14)
    lin += fuente.campo("Lipid_ext", f"{n.get('lipid_ext', 0)}: cardiolipins (POPOCL, TOCL...), PI and its phosphates "
                        "(POPI, POPI3...), lyso lipids (1LPC...), ergosterol and plant sterols (ERG, SIT...). A beta "
                        "extension of the packmol-memgen authors (on Lipid17/Lipid21 and GLYCAM06), loaded with "
                        "leaprc.lipid_ext", 4, 14)
    mem = su.leer_membrana(valor) if valor else None
    if mem:
        ff = {x: catalogo[x]["ff"] for x in mem[0] if x in catalogo}
        fuera = [x for x in mem[0] if x not in catalogo]
        lin += fuente.campo("membrane =", ", ".join(x for x in (texto_lipidos(ff), (", ".join(fuera) + " not in "
                                                                                  "packmol-memgen") if fuera else "")
                                                     if x), 4, 14)
    return lin


def mover_pdb(ruta, funcion):
    """Reescribe las coordenadas de los ATOM/HETATM de un PDB: (x, y, z) -> funcion(x, y, z)"""
    with open(ruta) as f:
        lineas = f.readlines()
    with open(ruta, "w") as f:
        for l in lineas:
            if l.startswith(("ATOM", "HETATM")):
                x, y, z = funcion(float(l[30:38]), float(l[38:46]), float(l[46:54]))
                l = f"{l[:30]}{x:8.3f}{y:8.3f}{z:8.3f}{l[54:]}"
            f.write(l)


def orientacion_opm(carpeta, c, lista):
    """La orientación en la membrana de este estado (fuente.orientacion_build: la misma decisión que tomó el portal al
    enviarlo y que toma el review con su propuesta) -> (la referencia de OPM elegida, con su transformación, y lo que
    se apunta en system.json: fuente, procedencia, correspondencias, métricas, motivos, avisos y el sha256 de las
    coordenadas de OPM). Si no está aceptada no se sabe dónde va la membrana: SystemExit"""
    d = fuente.orientacion_build(c, lista, carpeta)
    if d["estado"] != "aceptada":
        raise SystemExit("ERROR: membrane needs the protein oriented in the membrane, and "
                         f"{fuente.texto_sin_orientacion(d)}. membrane = no builds it in water")
    e = d["elegida"]
    registro = fuente.resumen_orientacion(d)
    ruta = next((x["pdb"] for d0 in (os.path.join(carpeta, "..", "00_source"), carpeta)
                 for x in (fuente.leer_opms(d0) or {}).get("entradas") or []
                 if x["pdbid"] == e["pdbid"] and x.get("pdb")), None)
    registro["elegida"]["sha256"] = sha256(ruta) if ruta else None
    return e, registro


def empaquetar_membrana(destino, lipidos, proporcion, distancia, reempaquetar=False):
    """packmol-memgen alrededor de destino/membrane_pack/solute.pdb (ya orientado: --preoriented, sin protonar ni
    iones, que pone tleap): bilayer.pdb. -> (ruta, reutilizado) o SystemExit con el final de su salida. Si el
    bilayer.pdb que hay salió del mismo soluto con las mismas opciones (pack.json), se reutiliza: packmol tarda (28 min
    con 1AFO en 137 POPC) y un build que falla después (la carga, un parámetro) no tiene por qué repetirlo.
    reempaquetar (makep system build --repack): otro empaquetado con otra semilla (--random de packmol-memgen: sin ella
    sale siempre el mismo), si el de antes deja anillos atravesados (comprobar_min.py). pack.json no la apunta: el
    siguiente build reutiliza este"""
    sub = os.path.join(destino, "membrane_pack")
    cmd = ["packmol-memgen", "--pdb", "solute.pdb", "--lipids", ":".join(lipidos), "--ratio", ":".join(proporcion),
           "--preoriented", "--notprotonate", "--keepligs", "--nocounter", "--dist", f"{distancia:g}",
           "--dist_wat", f"{max(AGUA_MEMBRANA, distancia):g}", "--noprogress", "--overwrite", "-o", "bilayer.pdb",
           "--log", "packmol-memgen.log"]
    salida = os.path.join(sub, "bilayer.pdb")
    ruta_huella = os.path.join(sub, "pack.json")
    huella = {"solute_sha256": sha256(os.path.join(sub, "solute.pdb")), "command": cmd}
    try:
        with open(ruta_huella) as f:
            if json.load(f) == huella and os.path.getsize(salida) > 0 and not reempaquetar:
                return salida, True
    except (OSError, ValueError):
        pass
    if reempaquetar:
        cmd = cmd + ["--random"]
    # el packmol del PATH (el de amber/26 en el cluster): packmol-memgen 2026 no mira PACKMOL_PATH, solo --packmol (y
    # si no, el suyo o el de $AMBERHOME). Fuera de pack.json, como --random: los empaquetados de antes siguen valiendo
    if shutil.which("packmol"):
        cmd = cmd + ["--packmol", shutil.which("packmol")]
    if os.path.exists(ruta_huella):
        os.remove(ruta_huella)
    with open(os.path.join(sub, "packmol-memgen.out"), "w") as f:
        f.write(" ".join(cmd) + "\n")
        f.flush()
        r = subprocess.run(cmd, cwd=sub, stdout=f, stderr=subprocess.STDOUT)
    if r.returncode != 0 or not os.path.exists(salida):
        with open(os.path.join(sub, "packmol-memgen.out")) as f:
            final = f.read().splitlines()[-15:]
        raise SystemExit("ERROR: packmol-memgen could not pack the membrane (membrane_pack/packmol-memgen.out):\n  "
                         + "\n  ".join(final))
    escribir_json(ruta_huella, huella, indent=1)
    return salida, False


def empaquetado_imperfecto(carpeta):
    """La máxima violación (Å) si packmol acabó sin un empaquetado perfecto ("ENDED WITHOUT PERFECT PACKING": escribe
    lo mejor que encontró, bilayer.pdb_FORCED, y packmol-memgen sigue con eso) o None. Con mezclas de lípidos grandes
    pasa (1AFO en POPE:POPOCL:POPI: 4,7 Å, colas que se solapan): la minimización suele arreglarlo"""
    try:
        with open(os.path.join(carpeta, "packmol.log"), errors="replace") as f:
            texto = f.read()
    except OSError:
        return None
    if "WITHOUT PERFECT PACKING" not in texto:
        return None
    v = re.findall(r"Maximum violation of target distance:\s*([\d.]+)", texto)
    return float(v[-1]) if v else 0.0


def carga_membrana(carpeta, catalogo=None):
    """La carga de los lípidos que puso packmol-memgen en carpeta (membrane_pack/): la que dice su log ("The lipids
    contribute a charge of -120") o, si no, la de memgen.parm por los que pide packmol.inp. None si no se sabe. La
    2ª pasada de tleap neutraliza con ella (con POPC daba igual: con PI -1 y cardiolipina -2 quedaba en -116)"""
    try:
        with open(os.path.join(carpeta, "packmol-memgen.log"), errors="replace") as f:
            m = re.search(r"lipids contribute a charge of (-?\d+)", f.read())
        if m:
            return int(m.group(1))
    except OSError:
        pass
    catalogo = catalogo if catalogo is not None else su.catalogo_lipidos()
    try:
        with open(os.path.join(carpeta, "packmol.inp")) as f:
            pedidos = re.findall(r"^structure\s+(\S+?)\.pdb\b.*?^\s*number\s+(\d+)", f.read(), re.M | re.S)
    except OSError:
        return None
    total = 0
    for nombre, n in pedidos:
        if nombre in ("WAT", "solute") or nombre.startswith("PROT") or nombre.endswith(("+", "-")):
            continue
        q = ((catalogo or {}).get(nombre) or {}).get("carga")
        if q is None:
            return None
        total += q * int(n)
    return total


def caja_empaquetado(carpeta):
    """La caja periódica (x, y, z) del empaquetado de packmol-memgen (membrane_pack/): la caja en la que empaquetó
    ("Box information" de su log: x_len, y_len, z_len) más la tolerancia de packmol.inp (2 Å), la distancia que deja
    entre moléculas, también al otro lado del borde. None si no se sabe. setBox vdw (lo de antes) toma los átomos que
    se salen de la caja, y sin empaquetado perfecto se salen hasta 3 Å: en 1AFO en POPC, 77,2 x 77,0 x 94,3 Å con una
    caja de empaquetado de 69,2 x 69,2 x 90,7 (24 % más de área, 0,72 g/cm3 y huecos de 7 Å en el borde)"""
    try:
        with open(os.path.join(carpeta, "packmol-memgen.log"), errors="replace") as f:
            texto = f.read()
        with open(os.path.join(carpeta, "packmol.inp"), errors="replace") as f:
            m = re.search(r"^\s*tolerance\s+([\d.]+)", f.read(), re.M)
    except OSError:
        return None
    lados = [re.findall(rf"{k}_len\s*=\s*([\d.]+)", texto) for k in "xyz"]
    if not all(lados):
        return None
    tolerancia = float(m.group(1)) if m else 2.0
    return tuple(round(float(v[-1]) + tolerancia, 3) for v in lados)


def separar_membrana(soluto, empaquetado, salida):
    """El empaquetado de packmol-memgen es el soluto (los mismos átomos, en el mismo orden, quizá movido en xy) y
    después lípidos y agua. Escribe lo segundo en salida y devuelve (caja (x, y, z) del CRYST1 o None si no hay,
    desplazamiento del soluto, {residuo: cuántos}, [número en salida de la cabeza de cada cardiolipina])"""
    def atomos(ruta):
        with open(ruta) as f:
            return [l for l in f if l.startswith(("ATOM", "HETATM"))]
    suyo = atomos(soluto)
    caja, lineas, n = None, [], 0
    with open(empaquetado) as f:
        todo = f.readlines()
    for l in todo:
        if l.startswith("CRYST1"):
            caja = tuple(float(l[k:k + 9]) for k in (6, 15, 24))
    mov = []
    for l in todo:
        if l.startswith(("ATOM", "HETATM")):
            n += 1
            if n <= len(suyo):
                if n in (1, len(suyo)):
                    a = suyo[n - 1]
                    mov.append(tuple(float(l[k:k + 8]) - float(a[k:k + 8]) for k in (30, 38, 46)))
                continue
        elif not l.startswith("TER") or n <= len(suyo) or not lineas:
            continue
        lineas.append(l)
    if len(mov) != 2 or max(abs(a - b) for a, b in zip(*mov)) > 0.01:
        raise SystemExit("ERROR: the protein in the packed membrane is not the one given to packmol-memgen")
    # Residuos numerados 1, 2, 3... (packmol da el mismo número a la cabeza y las colas de un lípido): tleap los
    # numera así (tras el 9999, el 0 es el 10000) y las uniones de cada cardiolipina van por ese número
    cuenta, previo, n_res, cardiolipinas, nuevas = {}, None, 0, [], []
    for l in lineas:
        if l.startswith("TER"):
            previo = None
        elif l.startswith(("ATOM", "HETATM")):
            if l[17:27] != previo:
                previo = l[17:27]
                n_res += 1
                cuenta[l[17:20].strip()] = cuenta.get(l[17:20].strip(), 0) + 1
                if l[17:20].strip() == CABEZA_CARDIOLIPINA:
                    cardiolipinas.append(n_res)
            l = f"{l[:22]}{n_res % 10000:4d}{l[26:]}"
        nuevas.append(l)
    with open(salida, "w") as f:
        f.writelines(nuevas + ["END\n"])
    return caja, mov[0], cuenta, cardiolipinas


# Los save... de tleap y cuántos ficheros escriben (lo que va detrás de ellos son opciones: saveMol2 x f.mol2 1). Los
# que no están aquí se quedan como están (en la carpeta del build)
_RE_GUARDA = re.compile(r"^(\s*)(save\w*)\s+(\S+)\s+(.*?)\s*$", re.I)
FICHEROS_SAVE = {"saveamberparm": 2, "saveamberparmpol": 2, "saveamberparmpert": 2, "saveamberparmnetcdf": 2,
                 "savepdb": 1, "saveoff": 1, "savemol2": 1, "savemol3": 1}


def salidas_a(texto, local):
    """(texto, nombres): los ficheros de los save... de tleap (FICHEROS_SAVE, sin sus opciones) que son nombres sueltos
    (en la carpeta donde corre) con la carpeta local delante, y esos nombres. Sin local o con espacios en su ruta (tleap
    la partiría), nada cambia"""
    if not local or re.search(r"\s", local):
        return texto, []
    lineas, nombres = [], []
    for linea in texto.split("\n"):
        m = _RE_GUARDA.match(linea)
        n = FICHEROS_SAVE.get(m.group(2).lower()) if m else None
        resto = m.group(4).split() if m else []
        if n and len(resto) >= n and all("/" not in f for f in resto[:n]):
            nombres += resto[:n]
            linea = " ".join([m.group(1) + m.group(2), m.group(3)] + [os.path.join(local, f) for f in resto[:n]]
                             + resto[n:])
        lineas.append(linea)
    return "\n".join(lineas), nombres


def tleap(destino, texto, nombre="leap.in"):
    """tleap en destino (las entradas, con sus rutas relativas, y leap.in tal como se correría a mano), con lo que
    guarda (salidas_a: la topología, las coordenadas, los PDB) en el scratch del job y copiado después a destino de una
    vez (traer_de_local). En un NFS montado con sync, escribirlo línea a línea tardaba 10 veces más (ronda
    10 del cluster, 4DST: 16,9 s frente a 1,7). Si algo de lo que guardó no llega a destino (el disco lleno), para:
    seguir dejaría el build con nada o con el fichero de un build anterior. Sin $TMPDIR (o si es la misma carpeta), en
    destino, como antes"""
    with open(os.path.join(destino, nombre), "w") as f:
        f.write(texto)
    local = carpeta_local(destino, "tleap")
    texto_local, nombres = salidas_a(texto, local)
    if not nombres:
        if local:
            shutil.rmtree(local, ignore_errors=True)
        r = subprocess.run(["tleap", "-f", nombre], cwd=destino, capture_output=True, text=True)
        return r.returncode, r.stdout + r.stderr
    entrada = local + ".in"  # fuera de local: de local solo vuelve lo que guarda tleap
    for f in nombres:  # los de un build anterior: si la copia de vuelta falla, que no queden pasando por los nuevos
        if os.path.isfile(os.path.join(destino, f)):
            os.remove(os.path.join(destino, f))
    try:
        with open(entrada, "w") as f:
            f.write(texto_local)
        r = subprocess.run(["tleap", "-f", entrada], cwd=destino, capture_output=True, text=True)
    finally:
        hechos = {f: os.path.getsize(os.path.join(local, f)) for f in os.listdir(local)
                  if os.path.isfile(os.path.join(local, f))}
        traer_de_local(local, destino, "")
        shutil.rmtree(local, ignore_errors=True)
        if os.path.exists(entrada):
            os.remove(entrada)
    perdidos = [f for f, n in sorted(hechos.items()) if not os.path.isfile(os.path.join(destino, f))
                or os.path.getsize(os.path.join(destino, f)) != n]
    if perdidos:
        raise SystemExit(f"ERROR: tleap wrote {', '.join(perdidos)} in the scratch of the job and "
                         f"{'they' if len(perdidos) > 1 else 'it'} could not be copied to {destino} (is the disk "
                         "full?). The build stops here, so that it does not go on with an old or missing file")
    return r.returncode, r.stdout + r.stderr


def tras_su_tramo(elegidos, enlaces):
    """Cada ligando unido por [bonds] a un residuo de proteína, justo detrás del tramo de cadena de ese residuo (hasta
    el cambio de cadena o un hueco): así es una molécula seguida en la topología (ligand_order = chain).
    Antes iba tras toda la proteína y verify avisaba (moleculas_partidas): cpptraj y autoimage no lo ven como una
    molécula. elegidos: en el orden del build (la proteína primero). Uno unido a dos tramos, tras el primero"""
    de_clave = {}
    for r in elegidos:
        de_clave.setdefault(r["clave"], []).append(r)
    unido = {}
    for a, b in enlaces.items():
        ka, kb = a.split("@")[0], b.split("@")[0]
        for lig, prot in ((ka, kb), (kb, ka)):
            rl = [r for r in de_clave.get(lig, []) if r["tipo"] == "ligando"]
            if rl and any(r["tipo"] == "proteina" for r in de_clave.get(prot, [])):
                unido.setdefault(id(rl[0]), (rl[0], prot))
    if not unido:
        return elegidos
    cortes = {b for _, b, _ in su.huecos(elegidos)}
    prot = [r for r in elegidos if r["tipo"] == "proteina"]
    fin, tramo = {}, []
    for k, r in enumerate(prot):
        tramo.append(r["clave"])
        if k == len(prot) - 1 or prot[k + 1]["cadena"] != r["cadena"] or prot[k + 1]["clave"] in cortes:
            fin.update({x: r["clave"] for x in tramo})
            tramo = []
    detras = {}
    for lig, p in unido.values():
        detras.setdefault(fin[p], []).append(lig)
    res = []
    for r in elegidos:
        if id(r) in unido:
            continue
        res.append(r)
        if r["tipo"] == "proteina":
            res += detras.get(r["clave"], [])
    return res


def errores_leap(log):
    """(errores, avisos) del log de tleap"""
    errores, avisos = [], []
    lineas = log.splitlines()
    for i, linea in enumerate(lineas):
        l = linea.strip()
        if "Warning!" in l and any("split into" in x for x in lineas[i + 1:i + 3]):
            continue  # Lipid21: cada lípido del PDB son tres residuos (cabeza y colas), y tleap lo dice
        if "Name change in pdb file residue" in l or "split into" in l:
            continue
        if re.search(r"FATAL|Error!|Could not open|Could not find|does not have a type|Unknown residue|"
                     r"No sp2 improper|Failed to generate parameters|^Error", l):
            errores.append(l)
        elif re.search(r"Created a new atom named|Warning!|WARNING|No torsion terms", l):
            # "** No torsion terms for  ca-ca-nb-cp": tleap deja ese diedro sin término (tipos sin parámetros); antes no
            # se recogía
            j = i
            if l.endswith("Warning!") and i + 1 < len(lineas) and lineas[i + 1].strip():
                j, l = i + 1, lineas[i + 1].strip()  # '.../teLeap: Warning!' y el aviso en la línea siguiente
            if l.startswith("Close contact") and j + 1 < len(lineas) and ".R<" in lineas[j + 1]:
                l += ": " + lineas[j + 1].strip().lstrip("-").strip()  # con sus residuos (.R<SF4 247>.A<FE2 2>...)
            avisos.append(l)
    return errores, avisos


# Los términos que tleap no encuentra ("Could not find bond parameter for atom types: SH - c3", "... angle parameter
# for atom types: 2C - SH - c3", "No torsion terms for atom types: 2C-SH-c3-cc")
RE_SIN_TERMINO = re.compile(r"Could not find (bond|angle) parameter(?: for atom types)?:\s*(.+?)\s*$"
                            r"|No torsion terms for(?: atom types)?:?\s*(\S+)")


def terminos_enlace(log):
    """Lo que tleap no encuentra entre tipos de Amber (sin minúsculas: SH, 2C) y de GAFF (minúsculas: c3, hc): los
    términos a través de un enlace covalente de [bonds] entre un residuo y un ligando, que los parámetros del ligando
    libre no traen (el error del build lo dice). '' si no hay"""
    vistos = {"bond": [], "angle": [], "torsion": []}
    for linea in log.splitlines():
        m = RE_SIN_TERMINO.search(linea)
        if not m:
            continue
        que, tipos = (m.group(1), m.group(2)) if m.group(1) else ("torsion", m.group(3))
        partes = [x.strip() for x in tipos.split("-") if x.strip()]
        if any(re.search(r"[a-z]", x) for x in partes) and any(not re.search(r"[a-z]", x) for x in partes):
            texto = "-".join(partes)
            if texto not in vistos[que]:
                vistos[que].append(texto)
    if not any(vistos.values()):
        return ""
    partes = [f"{que}{'s' if len(xs) > 1 else ''} " + ", ".join(xs[:6]) + (" ..." if len(xs) > 6 else "")
              for que, xs in vistos.items() if xs]
    return ("Terms between atom types of Amber (a residue) and of GAFF (a ligand) are missing: " + "; ".join(partes)
            + ". They are those of a covalent bond in [bonds], and the parameters of the free ligand do not have them: "
            "give them in a frcmod of the ligand in [parameters] (makep does not make the parameters of a bonded "
            "form, review.txt HETATM)")


RE_CONTACTO = re.compile(r"Close contact of ([\d.]+) angstroms.*?\.R<(\S+) (\d+)>\.A<(\S+) \d+> and "
                         r"\.R<(\S+) (\d+)>\.A<(\S+) \d+>")


def reconstruidos_tleap(nuevos, numeracion, avisos):
    """Los residuos con pesados que no estaban en el PDB y puso tleap con su plantilla, sin mirar choques (cadenas
    laterales de REMARK 470, lo nuevo de una mutación; el OXT de un extremo no cuenta): [{"top": n, "clave", "resn",
    "atomos", "contactos": los de tleap con un pesado suyo, 'CE 0.96 A from O MET A:169'}]. makep min los suelta en
    min0 (antes seguían donde los puso tleap hasta min2: en 4DST el CE de la Lys A:178 a 0,96 Å de un O)"""
    clave_de = {n: (clave, resn) for n, clave, resn in numeracion}
    por_residuo = {}
    for _, n, atomo in nuevos:  # el log tiene las dos pasadas de tleap: cada átomo, una vez
        if atomo != "OXT" and atomo not in por_residuo.get(int(n), []):
            por_residuo.setdefault(int(n), []).append(atomo)
    contactos = {}
    for a in avisos:
        m = RE_CONTACTO.search(a)
        if not m:
            continue
        d, r1, n1, a1, r2, n2, a2 = m.groups()
        for (n, at), (n_otro, r_otro, at_otro) in (((int(n1), a1), (int(n2), r2, a2)),
                                                   ((int(n2), a2), (int(n1), r1, a1))):
            if n in por_residuo and not at.startswith("H"):
                clave_otro = clave_de.get(n_otro, (f"{r_otro} {n_otro}",))[0]
                contactos.setdefault(n, []).append((float(d), f"{at} {float(d):.2f} A from {at_otro} {r_otro} "
                                                              f"{clave_otro}"))
    return [{"top": n, "clave": clave_de.get(n, (str(n), "?"))[0], "resn": clave_de.get(n, ("", "?"))[1],
             "atomos": ats, "contactos": [t for _, t in sorted(set(contactos.get(n, [])))]}
            for n, ats in sorted(por_residuo.items())]


def texto_reconstruidos(reconstruidos, maximo=8):
    """'LYS A:174, LYS A:175 ...' (como mucho maximo)"""
    return ", ".join(f"{x['resn']} {x['clave']}" for x in reconstruidos[:maximo]) \
        + (f" and {len(reconstruidos) - maximo} more" if len(reconstruidos) > maximo else "")


def contactos_metal(avisos):
    """Los contactos de tleap con un átomo de un metal (un H de la SAM a 1,35 Å del Fe): 'FE2 SF4 247 - HN1 SAM 248
    1.35 Å'. Los de entre H de la proteína son normales antes de minimizar; uno con un metal es un H mal puesto"""
    res = []
    for a in avisos:
        m = RE_CONTACTO.search(a)
        if not m:
            continue
        d, r1, n1, a1, r2, n2, a2 = m.groups()
        def es_metal(resn, atomo):
            # NTHR/CTHR: los extremos de tleap. Un H que empieza por HG (el HG21 de una Thr) no es mercurio
            aa = resn in su.AMINOACIDOS or (len(resn) == 4 and resn[0] in "NC" and resn[1:] in su.AMINOACIDOS)
            if aa or (atomo.upper().startswith("H") and resn.upper() != "HG"):
                return False
            return re.sub(r"[\d']", "", atomo).upper() in su.ELEMENTOS_METAL
        if es_metal(r1, a1) or es_metal(r2, a2):
            res.append(f"{a1} {r1} {n1} - {a2} {r2} {n2} {float(d):.2f} Å")
    return res


def parametros_auto(c, lista, carpeta):
    """[parameters] RES = bcc / resp: los de makep system params (parameters/RES/), comprobados contra lo de ahora.
    Pone en c["parameters"] sus ficheros. -> {resn: plan} (con los H que se les pusieron, para system_clean.pdb)"""
    su.sin_ligandos_en_remove(c, lista)  # (el sitio de un metal no pasa por comprobar_contra_pdb: parametros_metal)
    g = c["general"]
    auto = {}
    for res, incluir in c["ligands"].items():
        metodo = su.metodo_parametros(c["parameters"].get(res))
        if incluir != "yes" or not metodo:
            continue
        mol2_f, frcmod_f, _ = su.ficheros_auto(res, carpeta)
        copias = su.copias_ligando(c, lista, res)
        pl = ligandos_mod.plan(res, metodo, su.ruta_ccd(res, carpeta), copias,
                               {"gaff": g.get("gaff"), "resp_opt": g.get("resp_opt")}, os.path.dirname(mol2_f),
                               metal=su.unidos_a_metal(lista, c=c), carga=su.carga_parametros(c["parameters"].get(res)),
                               covalente=su.covalentes_de(lista, copias),
                               ph=su.ph_review(carpeta) or ligandos_mod.PH)
        if pl["error"]:
            raise SystemExit(f"ERROR: {pl['error']}")
        if not pl["hecho"]:
            raise SystemExit(f"ERROR: the parameters of {res} ({metodo}) are {pl['por_que']}: makep system params "
                             "-q <queue> (makep system build submits them first)")
        c["parameters"][res] = f"{os.path.relpath(mol2_f, carpeta)} {os.path.relpath(frcmod_f, carpeta)}"
        auto[res] = dict(pl, metodo=metodo)
    return auto


def plantilla_cluster(r, ruta, tipos=None, cargas=None):
    """mol2 de un cluster (SF4...) sin enlaces: la plantilla de tleap (los tipos y cargas de cada átomo se ponen
    después con set, los enlaces con bond)"""
    metales.mol2_atomos(ruta, r["resn"], [(a["nombre"], (tipos or {}).get(a["nombre"], a["elemento"][:2].upper()),
                                           (cargas or {}).get(a["nombre"], 0.0), a["x"], a["y"], a["z"])
                                          for a in r["atomos"]])


def metal_para_leap(sitios_mcpb, numeracion, lista, destino):
    """
    Lo de los sitios de MCPB.py para leap_in: tipos nuevos (los de un segundo sitio que repiten nombre, cambiados:
    metales.tipos_unicos), sus frcmod (con esos nombres, en la carpeta del build), plantillas de los clusters, los
    enlaces con los metales y el tipo y la carga de cada átomo (set). Los átomos con la clave del PDB
    (A:29 SG) pasan al número de residuo de tleap con la numeración del build
    """
    res = {"tipos": {}, "frcmods": [], "plantillas": [], "enlaces": [], "sets": [], "renombrados": {}}
    if not sitios_mcpb:
        return res
    indice = {clave: n for n, clave, _ in numeracion}
    por_clave = {r["clave"]: r for r in lista}
    mapas = metales.tipos_unicos([(pl["grupo"]["nombre"], st) for pl, st in sitios_mcpb])
    plantillas = {}
    for pl, st in sitios_mcpb:
        nombre, mapa = pl["grupo"]["nombre"], mapas[pl["grupo"]["nombre"]]
        res["renombrados"][nombre] = mapa
        frcmod = os.path.join(pl["carpeta"], metales.FICHERO_FRCMOD)
        if mapa:  # con los tipos de este sitio cambiados de nombre
            with open(frcmod) as f:
                texto = metales.renombrar_tipos_frcmod(f.read(), mapa)
            frcmod = os.path.join(destino, f"metal_{nombre}.frcmod")
            with open(frcmod, "w") as f:
                f.write(texto)
        res["frcmods"].append(os.path.relpath(frcmod, destino))
        for t, el in st["tipos"].items():
            res["tipos"][mapa.get(t, t)] = el
        faltan = sorted({a["clave"] for a in st["atomos"] if a["clave"] not in indice})
        if faltan:
            raise SystemExit(f"ERROR: the metal site {nombre} needs {', '.join(faltan)}, which is not in the system "
                             "(chains, remove, [ligands])")
        for a in st["atomos"]:
            tipo = mapa.get(a["tipo"], a["tipo"])
            res["sets"].append((indice[a["clave"]], a["nombre"], tipo, a["carga"]))
            r = por_clave.get(a["clave"])
            if r and r["resn"] in su.CLUSTERS:
                plantillas.setdefault(r["resn"], (r, {}, {}))
                if plantillas[r["resn"]][0] is r:
                    plantillas[r["resn"]][1][a["nombre"]] = tipo
                    plantillas[r["resn"]][2][a["nombre"]] = a["carga"]
        res["enlaces"] += [(indice[c1], a1, indice[c2], a2) for c1, a1, c2, a2 in st["enlaces"]]
    for resn, (r, tipos, cargas) in plantillas.items():
        plantilla_cluster(r, os.path.join(destino, f"{resn}_template.mol2"), tipos, cargas)
        res["plantillas"].append((resn, f"{resn}_template.mol2"))
    return res


# La protonación otra vez sobre lo que se monta (makep system build, cada estado). El review decide los estados con
# la estructura entera (todas las cadenas, los residuos que remove quita, sin las mutaciones ni los giros) y el build
# monta otra cosa: una cadena de un dímero deja al aire su interfaz, una mutación cambia a sus vecinos. Aquí, PROPKA
# (con pdb2pqr, como el review) sobre lo que se monta, con las mismas reglas que el review (las copias con su pKa
# medio, sin los unidos a un metal ni las cadenas laterales que no están) frente al estado que se monta. No cambia
# nada: lo dice (protonation_check.txt, el log y system.json) con las líneas de system.conf para usarlo
FICHERO_PROTONACION = su.FICHERO_PROTONACION
CERCA_CAMBIO = 10.0  # Å: lo que cambió del review a esto de un residuo se dice con él
DESPLAZADO = 1.0     # unidades de pKa: los que se movieron más que esto del review, con el mismo estado (informativo)


def cambios_del_review(c, lista, hecho):
    """[(texto, residuo)] de lo que el build cambia de la estructura del review: lo que no se monta (cadenas, remove,
    ligandos, iones) y los residuos mutados, girados y movidos por el relax de un sitio de MCPB.py (hecho
    "relajados": antes protonation_check.txt decía "the same structure" con el sitio de HDAC8 relajado). Una cadena
    entera que no se monta, un texto"""
    montado = {r["clave"] for r in hecho["montados"]}
    g = c["general"]
    cadenas = None if g["chains"] == "all" else {x.strip() for x in g["chains"].split(",")}
    res = []
    for r in lista:  # los aditivos no: PROPKA no los ve (pdb_proteina), ni en el review ni aquí
        if r["clave"] in montado or r["tipo"] not in ("proteina", "ligando", "ion") or not r["atomos"]:
            continue
        if cadenas is not None and r["cadena"] not in cadenas:
            texto = f"chain {r['cadena']} (not built)"
        elif r["tipo"] == "proteina":
            texto = f"{r['clave']} (removed)"
        else:
            texto = f"{r['resn']} {r['clave']} (not built)"
        res.append((texto, r))
    mutados = {x.split()[0]: x for x in hecho.get("mutaciones") or []}
    girados = {x.split()[0]: x for x in hecho.get("giros") or []}
    relajados = set(hecho.get("relajados") or ())
    # cada cosa por su lado: una His girada y movida por el relax de su sitio tiene las dos
    for r in hecho["montados"]:
        if r["clave"] in mutados:
            res.append((mutados[r["clave"]], r))
        if r["clave"] in girados:
            res.append((f"{girados[r['clave']]} flipped", r))
        if r["clave"] in relajados:
            res.append((f"{r['clave']} {r['resn']} relaxed (xTB)", r))
    return res


def cambios_del_estado(base, c, lista):
    """[(texto, residuo)] de lo que la configuración de un estado (c) monta distinto de la base: residuos que entran o
    no (chains, remove, [ligands], crystal_ions) y mutaciones distintas. Sin las aguas"""
    res = []
    for r in lista:
        if r["tipo"] == "agua" or not r["atomos"]:
            continue
        en_base, en_estado = su.en_sistema(base, r), su.en_sistema(c, r)
        if en_base != en_estado:
            res.append((f"{r['resn']} {r['clave']} ({'not built' if en_base else 'built'} in this state)", r))
    por_clave = {r["clave"]: r for r in lista}
    mb, me = base.get("mutations") or {}, c.get("mutations") or {}
    for k in sorted(set(mb) | set(me)):
        if mb.get(k) != me.get(k) and k in por_clave:
            res.append((f"{k} {me.get(k) or por_clave[k]['resn']} in this state", por_clave[k]))
    return res


def juntar_cadenas(textos, orden):
    """Los 'chain B (not built)' de unos textos de cambios_del_review en uno ('chains B-L (not built)'), donde estaba
    el primero. orden: las cadenas en el orden del fichero"""
    fuera = [t.split()[1] for t in textos if t.startswith("chain ") and t.endswith(" (not built)")]
    if len(fuera) < 2:
        return list(textos)
    res = []
    for t in textos:
        if t.startswith("chain ") and t.endswith(" (not built)"):
            if t.split()[1] == fuera[0]:
                res.append(f"chains {fuente.tramo_cadenas(fuera, orden).replace(',', ', ')} (not built)")
        else:
            res.append(t)
    return res


def cerca_de(r, cambios, corte=CERCA_CAMBIO):
    """Los textos de cambios_del_review con algún átomo pesado a menos de corte de r (sin repetir, en su orden)"""
    vistos = []
    for texto, x in cambios:
        if x is not r and texto not in vistos and su.cercanos([x], r, corte, (x["tipo"],)):
            vistos.append(texto)
    return vistos


def leer_pka_review(texto):
    """'6.31 5.80 4' de review.json "pka" -> (6.31, 5.8, 4); '-' o lo que falte, None"""
    partes = (texto or "").split()
    numero = [None if i >= len(partes) or partes[i] == "-" else float(partes[i]) for i in range(2)]
    return numero[0], numero[1], int(partes[2]) if len(partes) > 2 else None


def comparar_protonacion(estados, montado, fuera, mutados, a_mano, copias, del_review, ph, margen, por_ligandos=()):
    """
    estados (de protonar sobre el modelo, con las copias igualadas) frente a montado ({clave: nombre del build}) ->
    {"otro_estado", "a_mano", "con_ligandos", "desplazados"}: listas de {clave, residuo, montado, modelo, pka,
    pka_ligandos, pka_review, pka_ligandos_review, copias_review, copias, dudoso, mutado}. otro_estado: el pKa del modelo da la otra carga
    (la regla del review: el pKa sin ligandos, o la media de sus copias); a_mano: lo mismo de un estado puesto a mano
    en system.conf (se respeta); con_ligandos: con los ligandos que se montan daría la otra y en el review no;
    desplazados: el mismo estado con el pKa a más de DESPLAZADO del review. Sin los de fuera (unidos a un metal,
    cadenas laterales que no están), los CYX y los que no tienen pKa. por_ligandos: los que toman su estado del pKa
    con ligandos (residuos_por_ligandos, ya puesto en estados): dudoso por ese pKa, y "por_ligandos" True
    """
    res = {"otro_estado": [], "a_mano": [], "con_ligandos": [], "desplazados": []}
    for clave, d in estados.items():
        if d["base"] not in su.CARGA_ESTADOS or clave not in montado or clave in fuera or montado[clave] == "CYX":
            continue
        pka, pka_lig = copias[clave][:2] if clave in copias else (d["pka"], d["pka_ligando"])
        if pka is None:
            continue
        rev = leer_pka_review(del_review.get(clave))
        p_rev, l_rev = rev[0], rev[1]
        protonado_ahora = protonado(montado[clave])
        x = {"clave": clave, "residuo": d["base"], "montado": montado[clave], "modelo": d["estado"],
             "pka": round(pka, 2), "pka_ligandos": None if pka_lig is None else round(pka_lig, 2),
             "pka_review": p_rev, "pka_ligandos_review": l_rev, "copias_review": rev[2],
             "copias": len(copias[clave][2]) if clave in copias else None,
             "mutado": clave in mutados}
        de_lig = clave in por_ligandos and pka_lig is not None  # su estado sale del pKa con ligandos: dudoso por él
        # dudoso como en el review: el pKa del que sale el estado a menos del margen del pH, o los dos pKa a cada lado
        # del pH. Antes solo lo primero: el estado del fork con la alternativa de un residuo así (A35_LYN de 7BW1, que
        # el propio review propone para simular los dos) paraba el build
        x["dudoso"] = su.pka_dudoso(pka, pka_lig, ph, margen, de_lig)
        if de_lig:
            x["por_ligandos"] = True
        if protonado(d["estado"]) != protonado_ahora:
            res["a_mano" if clave in a_mano else "otro_estado"].append(x)
        elif pka_lig is not None and (pka_lig > ph) != protonado_ahora and not (
                l_rev is not None and (l_rev > ph) != protonado_ahora) and clave not in a_mano:
            res["con_ligandos"].append(x)
        elif (l_rev if de_lig and l_rev is not None else p_rev) is not None and abs(
                (pka_lig if de_lig else pka) - (l_rev if de_lig and l_rev is not None else p_rev)) >= DESPLAZADO:
            res["desplazados"].append(x)  # (el pKa del que sale el estado, frente al mismo del review)
    for v in res.values():
        v.sort(key=lambda x: (x["dudoso"], -abs(x["pka"] - ph), x["clave"]))
    return res


def texto_pka(x, donde=""):
    """'pKa 7.8, 6.3 in the review (mean of 2 copies)' de una fila de comparar_protonacion (donde: ' on the built
    model' detrás del primero)"""
    texto, rev = su.pka_del_estado(x)  # el pKa del que sale el estado: con ligandos en el bolsillo de uno que se monta
    t = f"{texto}{donde}" + (f" (mean of {x['copias']} copies)" if x["copias"] else "")
    if rev is not None:
        t += f", {rev:.1f} in the review" + (f" (mean of {x['copias_review']} copies)" if x["copias_review"] else "")
    return t


def protonacion_modelo(c, lista, hecho, numeracion, revision, a_mano, estado, tmp, heredables=None):
    """
    PROPKA (con pdb2pqr, como el review) sobre lo que se monta (hecho["montados"] de preparar_pdb: las cadenas, sin lo
    que remove quita, con las mutaciones, los giros, los ligandos y los iones que entran) con el pH, el método y el
    margen del review (revision; sin él, los de system.conf), frente al estado que se monta (numeracion). a_mano: los
    residuos cuyo estado se puso a mano (se respetan: se dicen aparte). heredables (un estado): (las claves puestas a
    mano en la base que el estado no pone, cambios_del_estado): uno de ellos con otra carga en el modelo y cerca de lo
    que el estado cambia va aparte (heredados_cerca: el build para). -> dict para system.json (hecho False y el motivo
    si no se pudo), con "lineas" (las de protonation_check.txt)
    """
    g = c["general"]
    metodo = revision.get("protonacion") or g.get("protonation") or "pdb2pqr"
    ph = float(revision.get("ph") if revision.get("ph") is not None else g.get("ph", su.DEFECTOS["ph"]))
    margen = float(revision.get("margen_pka") if revision.get("margen_pka") is not None
                   else g.get("pka_margin", su.DEFECTOS["pka_margin"]))
    base = {"hecho": False, "ph": ph, "metodo": metodo, "margen": margen}
    if metodo == "none":
        return dict(base, motivo="the review did not predict them (protonation = none)")
    if metodo == "pdb2pqr" and not (ejecutable("pdb2pqr30") or ejecutable("pdb2pqr")):
        return dict(base, motivo="pdb2pqr is not in the environment of the job")
    if metodo == "propka" and not ejecutable("propka3"):
        return dict(base, motivo="propka3 is not in the environment of the job")
    # (un aditivo que se monta, [ligands] X = yes, es un ligando más, como en el review: sus bolsillos y PROPKA con él)
    montados = aditivos_como_ligandos(hecho["montados"])
    try:
        estados, avisos = protonar(montados, metodo, ph, tmp)
    except (SystemExit, OSError, ValueError) as e:  # que no pare el build: lo dice
        return dict(base, motivo=f"{metodo} failed ({str(e).strip().splitlines()[0][:150] if str(e).strip() else e})")
    montado = {clave: resn for _, clave, resn in numeracion}
    por_clave = {r["clave"]: r for r in montados}
    # las mismas reglas que el review: sin los unidos a un metal (su estado lo da el metal), sin las cadenas laterales
    # que no están en la estructura (su pKa no dice nada) y sin las Cys de [bonds]
    fuera = set()
    for clave, ats in su.unidos_a_metal(montados).items():
        r = por_clave.get(clave)
        if r and r["tipo"] == "proteina" and (su.estado_coordinado(r["resn"], set(ats))
                                              or {"ND1", "NE2"} <= set(ats)):
            fuera.add(clave)
    # y los Asp y Glu que unen un Na+ o un K+: cargados, su pKa no ve el ion
    fuera |= set(carboxilatos_alcalinos(su.sitios_metal(montados), estados))
    mutados = {x.split()[0] for x in hecho.get("mutaciones") or []}
    for r in lista:
        if r["tipo"] == "proteina" and r["clave"] not in mutados and \
                [x for x in su.faltan_pesados(r) if x not in ("N", "CA", "C", "O")]:
            fuera.add(r["clave"])
    bolsillo = {}
    for lig in (r for r in montados if r["tipo"] == "ligando"):
        for r in su.cercanos(montados, lig, 5.0):
            bolsillo.setdefault(r["clave"], []).append(f"{lig['resn']} {lig['clave']}")
    copias, _ = igualar_copias(estados, montados, su.copias_por_secuencia(montados), bolsillo, fuera, ph)
    # la regla del review con que se hizo la propuesta: con REGLA_PKA, el bolsillo de un ligando que se monta toma el
    # estado del pKa con ligandos. Con un review de antes (sin "regla_pka"), el de sin ligandos, como entonces
    por_ligandos = por_ligandos_del_build(revision, montados, estados, fuera | mutados, copias, ph)
    cmp = comparar_protonacion(estados, montado, fuera, mutados, a_mano, copias, revision.get("pka") or {}, ph,
                               margen, por_ligandos)
    cambios = cambios_del_review(c, lista, hecho)
    for v in cmp.values():
        for x in v:
            x["cerca"] = cerca_de(por_clave[x["clave"]], cambios)
    # lo puesto a mano en la base y heredado por un estado que cambia algo cerca (un apo sin el ATP junto a una His
    # puesta HIP en la base): nadie lo miraba. El build para; se decide una vez
    cmp["heredados_cerca"] = []
    if heredables:
        claves_h, cambios_estado = heredables
        for x in list(cmp["a_mano"]):
            cerca_e = cerca_de(por_clave[x["clave"]], cambios_estado) if x["clave"] in claves_h else []
            if cerca_e:
                cmp["a_mano"].remove(x)
                cmp["heredados_cerca"].append(dict(x, heredado=True, cerca=cerca_e))
    # una His de [mutations] (HIS, no HID/HIE/HIP) sin su línea en [protonation]: se montaba HIE sin que nadie
    # decidiera su tautómero. El build para; el modelo propone el de pdb2pqr
    cmp["mutados_sin_estado"] = []
    for clave, nombre in sorted((c.get("mutations") or {}).items()):
        if (su.objetivo_mutacion(nombre) or (None,))[0] != "HIS" or clave in (c.get("protonation") or {}) \
                or clave not in montado:
            continue
        d = estados.get(clave) or {}
        cmp["mutados_sin_estado"].append({
            "clave": clave, "residuo": "HIS", "montado": "HIE" if montado[clave] == "HIS" else montado[clave],
            "modelo": d.get("estado") if d.get("estado") in su.ESTADOS["HIS"] else "HIE",
            "pka": None if d.get("pka") is None else round(d["pka"], 2), "pka_ligandos": None, "pka_review": None,
            "pka_ligandos_review": None, "copias_review": None, "copias": None, "dudoso": False, "mutado": True,
            "sin_estado": True, "cerca": []})
    res = dict(base, hecho=True, avisos=avisos, **cmp)
    orden = list(dict.fromkeys(r["cadena"] for r in lista))
    for v in cmp.values():
        for x in v:
            x["cerca"] = juntar_cadenas(x["cerca"], orden)
    res["lineas"] = lineas_protonacion_modelo(res, estado, juntar_cadenas(sorted({t for t, _ in cambios}), orden),
                                              bool(revision))
    return res


def lineas_protonacion_modelo(res, estado, n_cambios, con_review):
    """protonation_check.txt (las líneas, en ASCII al escribirlo). n_cambios: los textos de lo que el build cambia"""
    sec = f"[state {estado}: protonation]" if estado else "[protonation]"
    lin = [fuente.doble(f"makep system build: protonation on the built model{f' (state {estado})' if estado else ''}"),
           ""]
    lin += fuente.parrafo(
        f"{'pdb2pqr and PROPKA' if res['metodo'] == 'pdb2pqr' else 'PROPKA'} again on what is built, at pH "
        f"{res['ph']:g} with the rules of the review (the copies of a protein with their mean pKa, without the "
        "residues bound to a metal or with side chains that are not in the structure). "
        + ("The review decided the states on the chains of its proposal" if con_review else
           "There is no review of this PDB: the states are those of system.conf")
        + (". What the build changes from it: " + ", ".join(n_cambios[:12]) + (" ..." if len(n_cambios) > 12 else "")
           if n_cambios else ". The build changes nothing that the pKa sees (the same structure)")
        + ". Nothing here changes the build: to use a state, put its line in " + sec + " of system.conf and run makep "
        "system build -q <queue> --overwrite. With another charge state that is not doubtful (nor of a mutated "
        "residue), or a mutated His without its state, the build stops here, before tleap, until you decide: makep "
        "system build -q <queue> --apply-protonation-check (it writes the states of the built model in system.conf) "
        "or --keep-protonation (it keeps them as they are, as your decision)")
    def filas(xs, con_estado=True):
        f = []
        for x in xs:
            if x.get("sin_estado"):
                f.append([x["clave"], x["montado"], x["modelo"], "mutated to HIS in [mutations] without its state in "
                          f"{sec}: built as {x['montado']} by default, the model (a side chain from the template) "
                          f"gives {x['modelo']}"])
                continue
            otro = [texto_pka(x)]
            if x["pka_ligandos"] is not None and f"{x['pka_ligandos']:.1f}" != f"{x['pka']:.1f}" \
                    and not x.get("por_ligandos"):
                otro.append(f"with the built ligands {x['pka_ligandos']:.1f}" + (
                    f" ({x['pka_ligandos_review']:.1f} with those of the review)"
                    if x["pka_ligandos_review"] is not None else ""))
            if x.get("por_ligandos"):
                otro.append("in the pocket of a built ligand: the state is the one of the pKa with ligands")
            if x["dudoso"]:
                pka_x = x["pka_ligandos"] if x.get("por_ligandos") and x["pka_ligandos"] is not None else x["pka"]
                otro.append(f"doubtful: pKa within {res['margen']:g} of the pH"
                            if abs(pka_x - res["ph"]) < res["margen"] else
                            "doubtful: the pKa with and without the ligands are on both sides of the pH")
            if x["mutado"]:
                otro.append("mutated: its side chain is rebuilt, so its pKa is a guess")
            if x["cerca"]:
                otro.append("near " + ", ".join(x["cerca"][:4]) + (" ..." if len(x["cerca"]) > 4 else ""))
            elif x["copias_review"] and not x["copias"]:
                otro.append(f"the review used the mean of {x['copias_review']} copies")
            f.append([x["clave"], x["montado"], x["modelo"] if con_estado else "", " · ".join(otro)])
        return f
    grupos = (("otro_estado", "Another charge state on the built model", True),
              ("a_mano", "Set by hand in system.conf (kept)", True),
              ("con_ligandos", "With the built ligands it would be the other state (in the review it was not)",
               False),
              ("desplazados", f"The same state, with the pKa moved {DESPLAZADO:g} or more from the review", False),
              ("mutados_sin_estado", "Mutated His without a state (nobody decided its tautomer)", True),
              ("heredados_cerca", "Set by hand in the base, near what this state changes (decide it for this state)",
               True))
    for k, titulo, con_estado in grupos:
        if not res.get(k):
            continue
        lin += ["", fuente.regla(f"{titulo.upper()}", f"{len(res[k])}")]
        lin += fuente.tabla(filas(res[k], con_estado), cabecera=["residue", "built", "model" if con_estado else "",
                                                                 "why"])
    if not (res["otro_estado"] or res["a_mano"] or res["con_ligandos"] or res["desplazados"]
            or res.get("mutados_sin_estado") or res.get("heredados_cerca")):
        lin += [""] + fuente.parrafo("All the charge states of the built model are the ones that are built.")
    if res["otro_estado"] or res.get("mutados_sin_estado") or res.get("heredados_cerca"):
        lin += ["", fuente.regla("LINES FOR SYSTEM.CONF"), ""] + fuente.parrafo(
            f"To build them (in {sec}, replacing a line of the same residue), then makep system build -q <queue> "
            "--overwrite (makep system build --apply-protonation-check writes the ones that stop the build):")
        lin += ["", sec] + [f"{x['clave']} = {x['modelo']}  # " + (
            "mutated His, the state of the model" if x.get("sin_estado") else texto_pka(x, " on the built model"))
            for x in res["otro_estado"] + list(res.get("mutados_sin_estado") or [])
            + list(res.get("heredados_cerca") or [])]
    for a in res.get("avisos") or []:
        lin += [""] + fuente.parrafo(f"note: {a}")
    return lin + [""]


def resumen_protonacion_modelo(res, carpeta):
    """La línea del log del build (y su marca: WARNING si alguno no es dudoso)"""
    if not res.get("hecho"):
        return f"  note: protonation not checked on the built model: {res.get('motivo')}"
    otros = res["otro_estado"]
    fichero = os.path.normpath(os.path.join(carpeta, FICHERO_PROTONACION))
    if not otros:
        notas = [fuente.plural(len(res["a_mano"]), "state") + " set by hand kept" if res["a_mano"] else "",
                 f"{len(res['con_ligandos'])} would change with the built ligands" if res["con_ligandos"] else ""]
        return ("  protonation on the built model: the same charge states as built"
                + "".join(f", {t}" for t in notas if t) + f" ({fichero})")
    # (lo que paraba el build llega aquí si se decidió mantenerlo: makep system build --keep-protonation)
    para = any(not x["dudoso"] and not x["mutado"] for x in otros)
    cambian = ", ".join(f"{x['clave']} {x['montado']} -> {x['modelo']}" for x in otros[:4])
    return (f"  {'WARNING' if para else 'note'}: protonation on the built model: "
            f"{fuente.plural(len(otros), 'residue')} with another charge state ({cambian}"
            + (" ..." if len(otros) > 4 else "") + "). Nothing was changed"
            + (" (kept as built, as you decided)" if para else "") + f": see {fichero}")


# HMR: los H a 3,024 Da y lo que ganan, quitado del pesado al que están unidos (sin los de las aguas), como
# HMassRepartition de ParmEd (sus SOLVENT_NAMES, su orden). Antes lo hacía ParmEd (hmassrepartition + outparm), y al
# guardar reordena los átomos de una molécula que no está seguida (rediscover_molecules con fix_broken): un cluster de
# MCPB.py unido a la cadena A y a la SAM, con la cadena B en medio (3CB8, ronda 6 del cluster), o un ligando covalente
# de la A detrás de la B. El parm7 quedaba con otro orden que el .rst7 de tleap
AGUAS_HMR = {"WAT", "HOH", "TIP3", "TIP4", "TIP5", "SPCE", "SPC", "SWM4", "SWM6", "SOL"}
MASA_H_REPARTIDA = 3.024


def repartir_masa_h(entrada, salida, masa=MASA_H_REPARTIDA):
    """El HMR sobre el texto del parm7 de tleap: solo cambia la sección MASS, lo demás queda como estaba (el orden de
    los átomos, ATOMS_PER_MOLECULE...). Con las mismas masas que da ParmEd (comprobado en 1CA2 y 4DST)"""
    z = [int(x) for x in utils_top._seccion_top(entrada, "ATOMIC_NUMBER", 8)]
    masas = [float(x) for x in utils_top._seccion_top(entrada, "MASS", 16)]
    if not z or len(z) != len(masas):
        raise SystemExit(f"ERROR: HMR: {entrada} has no ATOMIC_NUMBER for every atom")
    etiquetas = utils_top._seccion_top(entrada, "RESIDUE_LABEL", 4)
    punteros = [int(x) for x in utils_top._seccion_top(entrada, "RESIDUE_POINTER", 8)] + [len(masas) + 1]
    residuo = [""] * len(masas)
    for r, nombre in enumerate(etiquetas):
        for a in range(punteros[r] - 1, punteros[r + 1] - 1):
            residuo[a] = nombre
    vecinos = [set() for _ in masas]
    for flag in ("BONDS_INC_HYDROGEN", "BONDS_WITHOUT_HYDROGEN"):
        v = [int(x) for x in utils_top._seccion_top(entrada, flag, 8)]
        for k in range(0, len(v) - 2, 3):
            i, j = abs(v[k]) // 3, abs(v[k + 1]) // 3
            vecinos[i].add(j)
            vecinos[j].add(i)
    for i in range(len(masas)):
        if z[i] != 1 or residuo[i] in AGUAS_HMR:
            continue
        pesado = next((j for j in sorted(vecinos[i]) if z[j] != 1), None)
        if pesado is None:  # un H unido solo a otros H: ParmEd tampoco lo toca
            continue
        pasa = masa - masas[i]
        masas[i] = masa
        masas[pesado] -= pasa
    malos = [i + 1 for i in range(len(masas)) if masas[i] <= 0 and z[i] > 0]
    if malos:
        raise SystemExit(f"ERROR: HMR leaves atoms {malos[:5]} with a mass <= 0")
    with open(entrada) as f:
        lineas = f.readlines()
    flag = next(n for n, l in enumerate(lineas) if l.startswith("%FLAG MASS"))
    inicio = flag + 2
    fin = next((n for n in range(inicio, len(lineas)) if lineas[n].startswith("%")), len(lineas))
    if not lineas[flag + 1].startswith("%FORMAT(5E16.8)"):
        raise SystemExit(f"ERROR: HMR: MASS of {entrada} is not in 5E16.8")

    def bloque(valores):
        return ["".join("%16.8E" % m for m in valores[k:k + 5]) + "\n" for k in range(0, len(valores), 5)]

    if bloque([float(x) for x in utils_top._seccion_top(entrada, "MASS", 16)]) != lineas[inicio:fin]:
        raise SystemExit(f"ERROR: HMR: the MASS section of {entrada} cannot be written back as it is")
    utils_top.escribir_atomico(salida, "".join(lineas[:inicio] + bloque(masas) + lineas[fin:]))


def iones_1264(c, lista):
    """{resn: [claves]} de los iones de [metals] X = nonbonded 1264 que entran en el sistema (su.errores_1264 ya pidió
    que todos los de un mismo residuo vayan igual: el término va con su tipo de Lennard-Jones)"""
    res = {}
    por_clave = {r["clave"]: r for r in lista}
    for clave, valor in (c.get("metals") or {}).items():
        try:
            v = su.leer_metal(valor)
        except ValueError:
            continue
        r = por_clave.get(clave)
        if v["lj1264"] and r is not None and su.en_sistema(c, r):
            res.setdefault(r["resn"], []).append(clave)
    return res


def preparar_1264(c, lista, destino):
    """[metals] X = nonbonded 1264: el frcmod con el 12-6 del set 12-6-4 de esos iones en destino (lj1264.FRCMOD, para
    leap_in) -> (su nombre, {"agua", "iones": {resn: {"claves", "tipo", "rmin", "eps", "frcmod"}}}) o (None, None)"""
    iones = iones_1264(c, lista)
    if not iones:
        return None, None
    base = lj1264.amberhome()
    if not base:
        raise SystemExit("ERROR: [metals] ... = nonbonded 1264: the data folder of Amber was not found ($AMBERHOME or "
                         "the tleap of the PATH)")
    agua = c["general"]["water"]
    tipos = {resn: lj1264.tipo_ion(resn, base) for resn in iones}
    sin = [resn for resn, t in tipos.items() if not t]
    if sin:
        raise SystemExit(f"ERROR: [metals] nonbonded 1264: {', '.join(sin)} is not an ion of atomic_ions.lib")
    try:
        params = lj1264.parametros_1264(set(tipos.values()), agua, base)
    except ValueError as e:
        raise SystemExit(f"ERROR: [metals] nonbonded 1264: {e}")
    with open(os.path.join(destino, lj1264.FRCMOD), "w") as f:
        f.write(lj1264.texto_frcmod(params, agua))
    return lj1264.FRCMOD, {"agua": agua, "iones": {resn: dict(claves=iones[resn], tipo=tipos[resn],
                                                              **params[tipos[resn]]) for resn in iones}}


def aplicar_1264(parm7, info):
    """El C4 del 12-6-4 de esos iones en el parm7 (lj1264.ccoef y anadir_ccoef, por texto) -> {"c4_agua": {tipo: C4},
    "sustituidos": {tipo: el de su EQUA}}. Comprueba que el par del ion con el agua quedó con su C4"""
    base = lj1264.amberhome()
    try:
        valores, res = lj1264.ccoef(parm7, set(info["iones"]), info["agua"], lj1264.polarizabilidades(base),
                                    lj1264.equivalentes(base))
    except (ValueError, OSError) as e:
        raise SystemExit(f"ERROR: [metals] nonbonded 1264: {e}")
    lj1264.anadir_ccoef(parm7, valores)
    if not utils_top.tiene_1264(parm7):
        raise SystemExit(f"ERROR: the 12-6-4 term (LENNARD_JONES_CCOEF) is not in {parm7}")
    return {"c4_agua": res["iones"], "sustituidos": res["sustituidos"]}


def catorce_sitios(parm7, sitios_mcpb, numeracion, modo):
    """mcpb_14 (metales.MODOS_14) en el build: con exclude, el parm7 sin los 1-4 entre átomos de cada sitio de MCPB.py
    (sus metales y los unidos a ellos: solo los hay con varios metales). -> [{"modo", "pares"}] de cada sitio (los
    quitados, o con keep los que se calculan), y lo dice en el log"""
    if not sitios_mcpb:
        return []
    top = verificar.Top(parm7)
    indice = {clave: n for n, clave, _ in numeracion}
    grupos = [metales.atomos_sitio(top, indice, st) for _, st in sitios_mcpb]
    with open(parm7) as f:
        pares = metales.pares_14_sitios(f.readlines(), grupos)
    try:
        quitados = metales.excluir_14(parm7, parm7, grupos) if modo == "exclude" else None
    except ValueError as e:
        raise SystemExit(f"ERROR: mcpb_14 = exclude: {e}")
    res = []
    for k, ((pl, _), (activos, _)) in enumerate(zip(sitios_mcpb, pares)):
        n = len(quitados[k]) if quitados is not None else len(activos)
        res.append({"modo": modo, "pares": n})
        if n:
            print(f"  {'note: ' if modo == 'keep' else ''}{metales.texto_14(n, pl['grupo']['nombre'], modo)}",
                  flush=True)
    return res


def _montar_estado_comprobar(mt):
    """La configuración del estado y el PDB, comprobados frente a lo que se monta"""
    carpeta, estado, p = mt.carpeta, mt.estado, mt.p
    c = su.conf_estado(p, estado)
    errores = su.comprobar_conf(c, carpeta)
    if errores:
        raise SystemExit(f"ERROR in {os.path.basename(su.ruta_conf(carpeta))}" + (f" (state {estado})" if estado else "")
                         + ":\n  " + "\n  ".join(errores))
    g = c["general"]
    for x in su.avisos_conf(c, carpeta):
        print(f"WARNING: {x}")
    destino = os.path.join(carpeta, estado) if estado else carpeta
    os.makedirs(destino, exist_ok=True)

    def rel(f):
        return os.path.relpath(os.path.join(carpeta, f), destino)

    lista = su.residuos_conf(g, carpeta)
    errores = su.comprobar_contra_pdb(c, lista, estado)
    # los ligandos con un mol2 o un lib de [parameters] de otros nombres: con los del fichero (y los de [bonds]). Si
    # no se pueden emparejar, error aquí (antes paraba tleap, o montaba cada átomo con el tipo y la carga de otro)
    renombres, malos = ([], []) if errores else su.renombres_parametros(c, lista, carpeta)
    errores += malos
    if errores:
        raise SystemExit(f"ERROR in {os.path.basename(su.ruta_conf(carpeta))}" + (f" (state {estado})" if estado else "")
                         + ":\n  " + "\n  ".join(errores))
    su.aplicar_renombres(c, lista, renombres)
    mt.c, mt.destino, mt.g, mt.lista, mt.rel, mt.renombres = c, destino, g, lista, rel, renombres


def _montar_estado_parametros(mt):
    """Los parámetros de los ligandos, la orientación en la membrana y los sitios de MCPB.py (con su relax)"""
    c, carpeta, estado, g, lista, p = mt.c, mt.carpeta, mt.estado, mt.g, mt.lista, mt.p
    auto = parametros_auto(c, lista, carpeta)
    # En membrana, la orientación se decide con el PDB tal como lo leyó el portal (antes de las coordenadas de un relax)
    # (un proyecto derivado no empaqueta la membrana: es la del frame del padre)
    orientado = orientacion_opm(carpeta, c, lista) if su.leer_membrana(g.get("membrane")) \
        and not getattr(mt, "derivado", False) else None
    # [metals] X = mcpb: los de makep system params (parameters/metal_<sitio>/), comprobados contra lo de ahora
    sitios_mcpb = []
    for pl in metales.planes(p, estado, carpeta, lista):
        if pl["error"]:
            raise SystemExit(f"ERROR: {pl['error']}")
        if not pl["hecho"]:
            raise SystemExit(f"ERROR: the parameters of the metal site {metales.texto_sitio(pl['grupo'])} are "
                             f"{pl['por_que']}: makep system params -q <queue> (makep system build submits them first)")
        with open(os.path.join(pl["carpeta"], metales.FICHERO_SITIO)) as f:
            sitios_mcpb.append((pl, json.load(f)))
        for clave, e in pl["receta"]["estados"].items():
            c["protonation"].setdefault(clave, e)
    relajados = set()  # los residuos que movió el relax: la protonación sobre el modelo los cuenta como cambio
    # Las aguas de los metales se deciden con el PDB, como la orientación: el relax solo mueve las que ya coordinaban el
    # metal en el PDB (aguas_relax) y, con el metal 0,1 A más allá, el agua del Zn de 1CA2 (2,7 A) se quedaba fuera
    sitios_partida = su.sitios_metal(lista) if any(metales.relajadas(st) for _, st in sitios_mcpb) else None
    for _, st in sitios_mcpb:  # [metals] X = mcpb relax: los residuos del sitio como los dejó GFN2-xTB
        nuevas = metales.relajadas(st)
        for r in lista if nuevas else ():
            for a in r["atomos"]:
                xyz = nuevas.get((r["clave"], a["nombre"]))
                if xyz:
                    a["x"], a["y"], a["z"] = xyz
                    relajados.add(r["clave"])
    mt.auto, mt.orientado, mt.sitios_mcpb, mt.relajados = auto, orientado, sitios_mcpb, relajados
    mt.sitios_partida = sitios_partida


def _montar_estado_preparar(mt):
    """system_clean.pdb, numbering.txt y lo de los metales para tleap"""
    auto, c, destino, estado, lista, sitios_mcpb = mt.auto, mt.c, mt.destino, mt.estado, mt.lista, mt.sitios_mcpb
    t0 = datetime.datetime.now()

    def paso(texto):
        print(f"  {estado or 'system'}: {texto} ({(datetime.datetime.now() - t0).total_seconds():.0f} s)", flush=True)

    numeracion, hecho = preparar_pdb(c, lista, destino, auto, mt.sitios_partida)
    hecho["relajados"] = sorted(mt.relajados)
    hecho["avisos"] += su.dadores_fuera(c, lista, mt.sitios_partida)  # un metal sin lo que lo une en el cristal
    if mt.sitios_partida is not None and c["general"].get("metal_waters", "yes") == "yes":
        # las aguas de un metal que el relax dejó más lejos: se montan, y se dice
        lejos = sorted(set(su.aguas_de_metales(c, None, mt.sitios_partida))
                       - set(su.aguas_de_metales(c, lista)))
        if lejos:
            hecho["avisos"].append(f"the relax moved the metal away from the crystal water(s) {', '.join(lejos)} "
                                   f"(beyond {su.CORTE_METAL} A): kept, they bind it in the PDB")
    for x in hecho["avisos"]:
        print(f"  WARNING: {x}")
    metal = metal_para_leap(sitios_mcpb, numeracion, lista, destino)
    verificar.escribir_numeracion(os.path.join(destino, "numbering.txt"), numeracion)
    mt.hecho, mt.metal, mt.numeracion, mt.paso = hecho, metal, numeracion, paso


def _montar_estado_protonacion(mt):
    """La protonación otra vez sobre lo que se monta, antes de tleap y de packmol: no cambia
    nada, lo dice en protonation_check.txt. Los estados puestos a mano: lo que este system.conf cambia de la propuesta
    del review (de este PDB) o, sin review, todo lo de [protonation]"""
    c, carpeta, destino, estado, g, hecho = mt.c, mt.carpeta, mt.destino, mt.estado, mt.g, mt.hecho
    lista, numeracion, p, paso = mt.lista, mt.numeracion, mt.p, mt.paso
    revision, de_este = su.review_del_build(carpeta, g["pdb"])
    leida = su.conf_estado(p, estado)
    a_mano = su.protonacion_a_mano(revision if de_este else None, estado, leida)
    heredables = None
    if estado:  # lo puesto a mano en la base que este estado hereda (sin ponerlo él) y lo que cambia de la base
        base = su.conf_estado(p, None)
        propios = dict(p.items(f"state {estado}: protonation")) if p.has_section(f"state {estado}: protonation") \
            else {}
        claves_h = {k for k in su.protonacion_a_mano(revision if de_este else None, None, base) & a_mano
                    if k not in propios}
        heredables = (claves_h, cambios_del_estado(base, leida, lista)) if claves_h else None
    with tempfile.TemporaryDirectory(prefix="makep_pka_") as tmp:
        prot_modelo = protonacion_modelo(c, lista, hecho, numeracion, revision if de_este else {}, a_mano, estado,
                                         tmp, heredables)
    if prot_modelo.get("hecho"):
        with open(os.path.join(destino, FICHERO_PROTONACION), "w") as f:
            f.write(fuente.a_ascii("\n".join(prot_modelo["lineas"])))
    elif os.path.exists(os.path.join(destino, FICHERO_PROTONACION)):  # el de un build de antes: ya no vale
        os.remove(os.path.join(destino, FICHERO_PROTONACION))
    paso("protonation on the built model")
    # Otra carga que no es dudosa, o una His mutada sin estado: el build para aquí, antes de tleap y de packmol (con
    # membrana, packmol tarda hasta un día y un cambio de protonación lo repetía). Salvo lo que el usuario decidió
    # mantener (makep system build --keep-protonation)
    aceptados = su.aceptados_protonacion(destino)
    pendientes = [x for x in su.pendientes_protonacion(prot_modelo)
                  if (x["clave"], x["montado"], x["modelo"]) not in aceptados]
    if pendientes:
        print("\n".join(fuente.a_ascii(x) for x in prot_modelo["lineas"]), flush=True)
        raise ParadaProtonacion(estado, pendientes)
    mt.de_este, mt.prot_modelo, mt.revision = de_este, prot_modelo, revision


class ParadaProtonacion(Exception):
    """El build de un estado para antes de tleap: la protonación sobre el modelo da otra carga que no es dudosa, o una
    His mutada no tiene su estado (makep system build --apply-protonation-check o --keep-protonation)"""

    def __init__(self, estado, pendientes):
        super().__init__(estado)
        self.estado, self.pendientes = estado, pendientes


def _montar_estado_tleap(mt):
    """tleap (con la membrana de packmol-memgen si hay), la carga, los iones y lo que reconstruyó"""
    aguas, c, destino, estado, g, iones, log = mt.aguas, mt.c, mt.destino, mt.estado, mt.g, mt.iones, mt.log
    metal, n0_sal, n_sal, numeracion, orientado = mt.metal, mt.n0_sal, mt.n_sal, mt.numeracion, mt.orientado
    paso, reempaquetar, rel, sitios_mcpb = mt.paso, mt.reempaquetar, mt.rel, mt.sitios_mcpb
    sal = float(g["salt"])
    membrana = su.leer_membrana(g.get("membrane"))
    frcmod_1264, info_1264 = preparar_1264(c, mt.lista, destino)
    info_membrana = None
    if membrana:
        # En membrana: el soluto orientado como en OPM (membrana en z, centro en 0), con sus H (1ª pasada de tleap),
        # packmol-memgen pone lípidos y agua alrededor, y la 2ª pasada junta el soluto y eso y pone los iones
        if not shutil.which("packmol-memgen") or not shutil.which("packmol"):
            raise SystemExit("ERROR: membrane needs packmol-memgen and packmol (AmberTools), and they are not in the PATH")
        ff_lip, lipid_ext = lipidos_ff(membrana[0])  # Lipid21 o Lipid_ext (cardiolipina, PI...) de cada lípido
        anionicos = su.lipidos_anionicos(membrana[0])
        if anionicos and g.get("cation") == "Na+":  # un aviso, el catión lo decide el usuario
            print(f"  WARNING (membrane): {', '.join(anionicos)} {'are' if len(anionicos) > 1 else 'is'} anionic and "
                  "the cation is Na+, which binds the anionic heads more than K+ (the cation of the cytoplasm). For "
                  "K+: cation = K+ in system.conf", flush=True)
        opm, registro_orientacion = orientado
        o = opm["orientacion"]
        for x in opm["avisos"]:
            print(f"  WARNING (orientation in the membrane): {x}", flush=True)
        limpio = os.path.join(destino, "system_clean.pdb")
        mover_pdb(limpio, lambda x, y, z: fuente.aplicar(o, x, y, z))
        rc, log = tleap(destino, leap_in(c, numeracion, rel, solo_contar=True, membrana={}, metal=metal,
                                         frcmod_1264=frcmod_1264), "leap_soluto.in")
        errores, _ = errores_leap(log)
        carga_soluto = re.findall(r"Total (?:unperturbed )?charge:\s*(-?[\d.]+)", log)
        if errores or not os.path.exists(os.path.join(destino, "solute.pdb")):
            raise SystemExit("ERROR: tleap (1st pass: the solute):\n  " + "\n  ".join((errores or log.splitlines())[-20:]))
        os.remove(os.path.join(destino, "leap_soluto.in"))
        sub = os.path.join(destino, "membrane_pack")
        os.makedirs(sub, exist_ok=True)
        shutil.move(os.path.join(destino, "solute.pdb"), os.path.join(sub, "solute.pdb"))
        paso(f"1st tleap pass: solute charge {carga_soluto[-1] if carga_soluto else '?'}, oriented like OPM "
             f"{opm['pdbid'].upper()} (RMSD {o['rmsd']:g} Å). packmol-memgen ({':'.join(membrana[0])}: "
             f"{texto_lipidos(ff_lip)})...")
        empaquetado, reutilizado = empaquetar_membrana(destino, membrana[0], membrana[1], float(g["buffer"]),
                                                       reempaquetar)
        caja, mov, cuenta, cardiolipinas = separar_membrana(os.path.join(sub, "solute.pdb"), empaquetado,
                                                            os.path.join(destino, MEMBRANA_PDB))
        mover_pdb(limpio, lambda x, y, z: (x + mov[0], y + mov[1], z + mov[2]))
        aguas = [str(cuenta.get("WAT", 0))]
        q_lip = carga_membrana(sub)
        violacion = empaquetado_imperfecto(sub)
        if violacion is not None:
            print(f"  WARNING: packmol did not reach a perfect packing (maximum violation {violacion:.1f} Å: some "
                  "lipids overlap). The minimization (makep min) usually fixes it: check that its energies go down "
                  "and that no lipid tail goes through a ring", flush=True)
        paso(f"packmol-memgen{' (the packing of the previous build: same solute and options)' if reutilizado else ''}: "
             f"{aguas[0]} waters, lipid residues "
             + ", ".join(f"{k} {v}" for k, v in sorted(cuenta.items()) if k != "WAT")
             + (f", lipid charge {q_lip:+d}" if q_lip else ""))
        info_membrana = {"lipidos": membrana[0], "proporcion": membrana[1], "caja": None,
                         "residuos": cuenta, "opm": opm["pdbid"], "homologa": opm["homologa"],
                         "rmsd": o["rmsd"], "mitad": opm["mitad"], "campos": ff_lip, "carga_lipidos": q_lip,
                         "violacion_packmol": violacion, "orientacion": registro_orientacion}
        if caja is None:  # sin CRYST1: la caja en la que empaquetó, no la que abarcan sus átomos (setBox vdw)
            caja = caja_empaquetado(sub)
            if caja is None:
                print("  WARNING: the packing box of packmol-memgen was not found in its log: the box is the one that "
                      "spans the atoms (setBox vdw), larger than the packed system if packmol did not reach a perfect "
                      "packing", flush=True)
        de_membrana = {"caja": caja, "lipid_ext": lipid_ext, "cardiolipinas": cardiolipinas}
        # la carga que neutralizar: la del soluto y la de los lípidos (PI -1, cardiolipina -2...)
        carga_previa = float(carga_soluto[-1]) + (q_lip or 0) if carga_soluto and q_lip is not None else None
        n_sal, iones, n0_sal = sal_e_iones(carga_previa, int(aguas[0]), sal)
        rc, log = tleap(destino, leap_in(c, numeracion, rel, n_sal, membrana=de_membrana, carga=carga_previa,
                                         metal=metal, iones=iones, frcmod_1264=frcmod_1264))
    else:
        # 1ª pasada (segundos): carga del soluto y cuántas aguas mete la caja (para los pares de la sal: c·N_agua/55.5)
        rc, log = tleap(destino, leap_in(c, numeracion, rel, solo_contar=True, metal=metal, frcmod_1264=frcmod_1264),
                        "leap_contar.in")
        errores, _ = errores_leap(log)
        aguas = re.findall(r"Added (\d+) residues", log)
        carga_soluto = re.findall(r"Total (?:unperturbed )?charge:\s*(-?[\d.]+)", log)
        if errores or not aguas:
            raise SystemExit("ERROR: tleap (1st pass: load and solvate):\n  "
                             + "\n  ".join((errores or log.splitlines())[-20:]))
        os.remove(os.path.join(destino, "leap_contar.in"))
        paso(f"1st tleap pass: {aguas[-1]} waters, solute charge {carga_soluto[-1] if carga_soluto else '?'}")
        carga_previa = float(carga_soluto[-1]) if carga_soluto else None
        n_sal, iones, n0_sal = sal_e_iones(carga_previa, int(aguas[-1]), sal)
        rc, log = tleap(destino, leap_in(c, numeracion, rel, n_sal, carga=carga_previa, metal=metal, iones=iones,
                                         frcmod_1264=frcmod_1264))
    with open(os.path.join(destino, "leap.out"), "w") as f:
        f.write(log)
    paso("tleap")
    errores, avisos = errores_leap(log)
    parm7 = os.path.join(destino, f"{g['name']}.parm7")
    if errores or not os.path.exists(parm7) or os.path.getsize(parm7) == 0:
        raise SystemExit("ERROR: tleap could not build the system" + (f" ({estado})" if estado else "") + ":\n  "
                         + "\n  ".join(([terminos_enlace(log)] if terminos_enlace(log) else [])
                                        + (errores or ["(see leap.log)"])[:25]))
    if info_1264:  # el C4 del 12-6-4 en el parm7, por texto (lj1264.py)
        info_1264.update(aplicar_1264(parm7, info_1264))
        paso("12-6-4 of " + ", ".join(f"{v['tipo']} ({len(v['claves'])})" for v in info_1264["iones"].values())
             + (": polarizability of " + ", ".join(f"{t} from {e}" for t, e in info_1264["sustituidos"].items())
                if info_1264["sustituidos"] else ""))
    if info_membrana:  # la caja con la que quedó (setBox vdw o el CRYST1): la última línea del rst7
        with open(os.path.join(destino, f"{g['name']}.rst7")) as f:
            ultima = f.read().splitlines()[-1].split()
        info_membrana["caja"] = [round(float(x), 3) for x in ultima[:3]]
    carga = carga_parm7(parm7)
    # tleap pone los iones que añade delante del primer disolvente. Con las aguas del cristal fuera del disolvente
    # (restype undefined) van detrás de ellas y nada cambia; numeracion_tras_iones lo comprueba con los nombres de la
    # topología (en los builds de antes, las aguas del cristal quedaban detrás de los iones)
    numeracion = verificar.numeracion_tras_iones(numeracion, utils_top._seccion_top(parm7, "RESIDUE_LABEL", 4))
    verificar.escribir_numeracion(os.path.join(destino, "numbering.txt"), numeracion)
    if abs(carga) > 0.01:
        raise SystemExit(f"ERROR: the total charge is {carga:.3f} e, not 0. Check the charges of the ligands")
    # mcpb_14: los 1-4 entre átomos de un sitio de MCPB.py con varios metales, en el texto del parm7 y antes del HMR
    # (el de con y el de sin quedan igual en eso)
    catorce = catorce_sitios(parm7, sitios_mcpb, numeracion, g.get("mcpb_14", su.DEFECTOS["mcpb_14"]))
    natom = None
    with open(parm7) as f:
        for linea in f:
            if linea.startswith("%FLAG POINTERS"):
                next(f)
                natom = int(next(f).split()[0])
                break
    if not membrana:
        aguas = re.findall(r"Added (\d+) residues", log)
    # los iones que neutralizan son los que tleap añade de más sobre los pares de la sal (con SLTCAP, |Q|)
    n_neutro = sum(int(x) for x in re.findall(r"Adding (\d+) counter ions", log)) - 2 * (n_sal or 0)
    ion_neutro = g["cation"] if (carga_previa or 0) < 0 else g["anion"]
    nuevos = re.findall(r"Added missing heavy atom: \.R<(\S+) (\d+)>\.A<(\S+)", log)
    reconstruidos = reconstruidos_tleap(nuevos, numeracion, avisos)
    mt.aguas, mt.avisos, mt.carga, mt.catorce, mt.info_membrana = aguas, avisos, carga, catorce, info_membrana
    mt.ion_neutro, mt.iones, mt.log, mt.membrana, mt.n0_sal = ion_neutro, iones, log, membrana, n0_sal
    mt.n_neutro, mt.n_sal, mt.natom, mt.nuevos, mt.numeracion = n_neutro, n_sal, natom, nuevos, numeracion
    mt.parm7, mt.reconstruidos, mt.lj1264 = parm7, reconstruidos, info_1264


def _montar_estado_registro(mt):
    """HMR, el review del build, los parámetros y la protonación sobre el modelo que se monta"""
    auto, c, carpeta, destino, g = mt.auto, mt.c, mt.carpeta, mt.destino, mt.g
    lista, metal, numeracion, parm7, paso = mt.lista, mt.metal, mt.numeracion, mt.parm7, mt.paso
    revision, de_este, sitios_mcpb = mt.revision, mt.de_este, mt.sitios_mcpb
    # HMR: <name>.parm7 es el top con la masa repartida (lo usan min, réplicas y producción, que con él va a 4 fs) y
    # el de antes se queda como <name>_nohmr.parm7. Antes era al revés (<name>_hmr.parm7 aparte): nadie lo usaba y
    # todo corría a 2 fs, aunque methods.txt dijera 4 fs
    hmr = None
    if g.get("hmr") == "yes":
        sin_hmr = f"{g['name']}_nohmr.parm7"
        os.replace(parm7, os.path.join(destino, sin_hmr))
        repartir_masa_h(os.path.join(destino, sin_hmr), parm7)
        hmr = f"{g['name']}.parm7"
        paso("HMR")
        if not top_con_hmr(parm7):
            raise SystemExit(f"ERROR: the hydrogen masses of {hmr} were not repartitioned")

    # El review con el que se montó: sus opciones (ph, protonation y pka_margin solo las lee él: en configuracion
    # salían las de por defecto aunque se hubiera hecho con --ph 6.5) y lo que se cambió de su propuesta
    for k, v in (("ph", revision.get("ph")), ("protonation", revision.get("protonacion")),
                 ("pka_margin", revision.get("margen_pka"))):
        if de_este and v is not None:
            g[k] = f"{v:g}" if isinstance(v, float) else str(v)
    tipo_de = {r["clave"]: r["tipo"] for r in lista}
    en_sitio = {x[0] for x in metal["sets"]}  # los de los sitios de MCPB.py: los dice su párrafo
    iones_cristal = [f"{resn} {clave}" for n, clave, resn in numeracion if tipo_de.get(clave) == "ion"
                     and n not in en_sitio]
    for r, v in (auto or {}).items():  # con qué versiones se hicieron los parámetros de cada ligando
        params_json = metodos.leer_json(su.ficheros_auto(r, carpeta)[2])
        v["versiones"] = params_json.get("versiones")
        v["torsiones_anillo"] = params_json.get("torsiones_anillo")
    # los 3+ sin Lennard-Jones en Amber (Mn3+, Co3+, Ni3+) se montan como el ion 2+: methods.txt lo dice
    como_2 = [f"{su.COMO_DOS_MAS[r['resn']]} {r['clave']}" for r in lista if r["tipo"] == "ion"
              and r["resn"] in su.COMO_DOS_MAS and su.en_sistema(c, r)
              and (c.get("metals") or {}).get(r["clave"], "").split()[:1] != ["mcpb"]]
    ficheros_param = sorted({f for k, v in c["ligands"].items() if v == "yes" for f in c["parameters"][k].split()
                             if f.lower() != "mcpb"})
    ficheros_param += [os.path.relpath(os.path.join(pl["carpeta"], x), carpeta) for pl, _ in sitios_mcpb
                       for x in (metales.FICHERO_SITIO, metales.FICHERO_FRCMOD)]
    mt.como_2, mt.ficheros_param, mt.hmr, mt.iones_cristal = como_2, ficheros_param, hmr, iones_cristal


# Las claves de system.json, en su orden. Las pone escribir_sistema, el único que lo escribe: con todas las del build
# (_montar_estado_salida) o, en un proyecto derivado (montar_derivado), con las suyas y las de HEREDADAS_DERIVADO del
# system.json del padre (lo que el derive no cambia). Una clave nueva va aquí, y el derive dice qué hace con ella
CLAVES_SISTEMA = (
    "estado", "fecha", "job_id", "amberhome", "configuracion", "pdb", "sha256_pdb", "conf_leida", "conf", "sha256_conf",
    "parametros", "top", "sha256_top", "rst7", "sha256_rst7", "hmr", "atomos", "residuos_soluto", "aguas_caja",
    "aguas_topologia", "pares_sal", "neutralizan", "iones_sal", "carga", "atomos_pesados_añadidos",
    "reconstruidos_tleap", "min_free", "modificados", "avisos_tleap", "cambios", "aguas_cristal", "parametros_makep",
    "iones_cristal", "iones_como_2", "parametros_iones", "lj1264", "ficheros_amber", "review", "decisiones",
    "montaje_sin_recalcular", "versiones", "membrana", "trasplante", "metales", "protonacion_modelo", "estereo",
    "renombrados")
HEREDADAS_DERIVADO = ("aguas_caja", "modificados", "cambios", "iones_como_2", "parametros_iones", "ficheros_amber",
                      "membrana", "trasplante")


def escribir_sistema(partes, destino, carpeta, auto, sitios_mcpb, error, padre=None, derivado=None):
    """El único que escribe system.json (y methods.txt, que sale de él): las claves de CLAVES_SISTEMA de partes o, con
    padre (el system.json del padre de un proyecto derivado), las de HEREDADAS_DERIVADO de él (las que tenga: un padre
    de antes puede no tenerlas), y derivado al final. Antes eran dos escritores con las mismas claves a mano, y el del
    derive heredaba en silencio todo lo demás del padre. Comprueba la topología con verificar (error: lo que
    dice el SystemExit si no cuadra) y devuelve lo escrito"""
    heredadas = HEREDADAS_DERIVADO if padre is not None else ()
    faltan = [k for k in CLAVES_SISTEMA if k not in partes and k not in heredadas]
    sobran = [k for k in partes if k not in CLAVES_SISTEMA or k in heredadas]
    if faltan or sobran:  # de quien programa: una clave que no está en CLAVES_SISTEMA, o que no dice de dónde sale
        raise RuntimeError(f"system.json: missing {faltan}, not in CLAVES_SISTEMA {sobran}")
    salida = {"formato": utils_top.FORMATOS["system.json"]}  # (utils.leer_sistema lo lee con utils.migrar)
    salida.update((k, partes[k] if k in partes else padre[k]) for k in CLAVES_SISTEMA
                  if k in partes or k in (padre or {}))
    if derivado is not None:
        salida["derivado"] = derivado
    # La topología frente a lo que se pidió (verificar.py, lo mismo que makep system verify): cada residuo con su nombre
    # y su carga (la total sale 0 siempre: se neutraliza con iones), [protonation], [mutations], [bonds], los enlaces
    # de los sitios de MCPB.py, el agua, la caja, el HMR, los iones y las aguas del cristal
    bien, notas_v, malas = verificar.verificar(destino, salida, carpeta)
    if malas:
        raise SystemExit(f"ERROR: {error}:\n  " + "\n  ".join(malas[:25]))
    salida["verificacion"] = {"ok": bien, "notas": notas_v}
    escribir_json(os.path.join(destino, "system.json"), salida, indent=1, ensure_ascii=False)
    with open(os.path.join(destino, FICHERO_METODOS), "w") as f:
        f.write(fuente.a_ascii(metodos.texto(salida, carpeta, auto, sitios_mcpb)))
    return salida


def _montar_estado_salida(mt):
    """system.json (verificado) y methods.txt"""
    aguas, auto, avisos, c, carga, carpeta = mt.aguas, mt.auto, mt.avisos, mt.c, mt.carga, mt.carpeta
    catorce, como_2, de_este, destino, estado = mt.catorce, mt.como_2, mt.de_este, mt.destino, mt.estado
    ficheros_param, g, hecho, hmr, info_membrana = mt.ficheros_param, mt.g, mt.hecho, mt.hmr, mt.info_membrana
    ion_neutro, iones, iones_cristal, lista, log = mt.ion_neutro, mt.iones, mt.iones_cristal, mt.lista, mt.log
    membrana, metal, n0_sal, n_neutro, n_sal, natom = mt.membrana, mt.metal, mt.n0_sal, mt.n_neutro, mt.n_sal, mt.natom
    nuevos, numeracion, p, parm7, prot_modelo = mt.nuevos, mt.numeracion, mt.p, mt.parm7, mt.prot_modelo
    reconstruidos, revision, sitios_mcpb = mt.reconstruidos, mt.revision, mt.sitios_mcpb
    partes = {"estado": estado, "fecha": datetime.datetime.now().isoformat(timespec="seconds"),
              "job_id": os.environ.get("SLURM_JOB_ID"), "amberhome": os.environ.get("AMBERHOME"),
              # (sin lo que no se monta de un ligando o un metal en remove, que está aparte solo para los avisos)
              "configuracion": su.sin_apartados(c), "pdb": g["pdb"],
              "sha256_pdb": sha256(os.path.join(carpeta, g["pdb"])),
              # tal como la leyó (sin lo que el build pone): con ella makep system dice si este estado ha cambiado
              "conf_leida": su.conf_estado(p, estado),
              "conf": os.path.basename(su.ruta_conf(carpeta)), "sha256_conf": sha256(su.ruta_conf(carpeta)),
              "parametros": {f: sha256(os.path.join(carpeta, f)) for f in ficheros_param},
              "top": f"{g['name']}.parm7", "sha256_top": sha256(parm7),
              "rst7": f"{g['name']}.rst7", "sha256_rst7": sha256(os.path.join(destino, f"{g['name']}.rst7")),
              "hmr": hmr, "atomos": natom, "residuos_soluto": len(numeracion), "aguas_caja": int(aguas[0]) if aguas else None,
              # las de la topología (las del cristal y las de la caja que addIonsRand no cambió por iones)
              "aguas_topologia": sum(1 for r in utils_top._seccion_top(parm7, "RESIDUE_LABEL", 4) if r in su.AGUAS),
              "pares_sal": n_sal, "neutralizan": {"ion": ion_neutro, "n": n_neutro} if n_neutro > 0 else None,
              # cómo se pusieron (verify y methods.txt): SLTCAP, o neutralizar y los pares encima (sin carga conocida)
              "iones_sal": {"metodo": "sltcap" if iones is not None else "pares", "n0": round(n0_sal, 2),
                            "cationes": iones[0] if iones else None, "aniones": iones[1] if iones else None},
              "carga": round(carga, 4), "atomos_pesados_añadidos": len(nuevos), "reconstruidos_tleap": reconstruidos,
              # [general] min_free: las cadenas laterales que makep min suelta además en su primer paso
              "min_free": [{"top": n, "clave": clave, "resn": resn} for n, clave, resn in su.min_free_top(
                  c, lista, {n: (clave, resn) for n, clave, resn in numeracion})],
              "modificados": [f"{resn} {clave}" for _, clave, resn in numeracion
                              if resn in su.MODIFICADOS_AMBER and resn != "MSE"],
              "avisos_tleap": avisos[:50],
              "cambios": {"quitados": hecho["quitados"], "mutaciones": hecho["mutaciones"], "caps": hecho["caps"],
                          "caps_pdb": hecho.get("caps_pdb") or [], "giros": hecho.get("giros") or []},
              "aguas_cristal": {"pdb": hecho["aguas_pdb"], "montadas": hecho["aguas_cristal"],
                                "enterradas": hecho.get("aguas_enterradas", 0), "chocan": hecho.get("aguas_chocan", 0),
                                "metal": hecho["aguas_metal"]},
              "parametros_makep": {r: {"metodo": v["metodo"], "carga": v["carga"], "versiones": v.get("versiones")}
                                   for r, v in auto.items()},
              "iones_cristal": iones_cristal, "iones_como_2": como_2,
              "parametros_iones": citas_iones(log, g["water"], tipos_iones(parm7),
                                              [os.path.join(destino, lj1264.FRCMOD)] if mt.lj1264 else ()),
              "lj1264": mt.lj1264,
              "ficheros_amber": ficheros_amber(log, os.path.join(destino, "leap.in")),
              "review": {"pdb": revision.get("pdb"), "fecha": revision.get("fecha"), "sha256_pdb":
                         revision.get("sha256_pdb"), "ph": revision.get("ph"), "protonacion": revision.get("protonacion"),
                         "margen_pka": revision.get("margen_pka"), "versiones": revision.get("versiones")}
              if de_este else None,
              "decisiones": su.decisiones(su.propuesta_estado(revision, estado), su.conf_estado(p, estado))
              if de_este else None,
              # lo que se monta cambiado desde que el review calculó [protonation] (montado con --as-is: sin makep
              # system review --again)
              "montaje_sin_recalcular": su.montaje_cambiado(carpeta, p) or None,
              "versiones": dict(versiones("ambertools", 
                                          *(["packmol-memgen"] if membrana else [])), **gaff_del_log(log)),
              "membrana": info_membrana, "trasplante": resumen_trasplante(os.path.join(carpeta, g["pdb"])),
              "metales": [{"sitio": pl["grupo"]["nombre"], "metales": [f"{t['resn']} {t['clave']}" for t in
                                                                      pl["grupo"]["sitios"]],
                           "carpeta": os.path.relpath(pl["carpeta"], carpeta), "carga": st["carga"],
                           "multiplicidad": st["multiplicidad"], "enlaces": len(st["enlaces"]),
                           "tipos_renombrados": metal["renombrados"].get(pl["grupo"]["nombre"], {}),
                           "catorce": c14}
                          for (pl, st), c14 in zip(sitios_mcpb, catorce)],
              "protonacion_modelo": {k: v for k, v in prot_modelo.items() if k != "lineas"},
              # los ligandos con centros quirales con la otra configuración que en su CCD: makep min y replicas paran
              "estereo": su.estereo_ligandos(c, lista),
              # los ligandos que se montan con los nombres de su fichero de [parameters] (no los del PDB)
              "renombrados": [{k: x[k] for k in ("resn", "clave", "fichero", "mapa", "rmsd", "simetrias", "invertidos")}
                              for x in mt.renombres]}
    mt.salida = escribir_sistema(partes, destino, carpeta, auto, sitios_mcpb,
                                 "the topology does not have what system.conf asks for")


def _montar_estado_resumen(mt):
    """Lo que se dice al acabar"""
    avisos, carga, carpeta, destino, estado, g = mt.avisos, mt.carga, mt.carpeta, mt.destino, mt.estado, mt.g
    hecho, hmr, info_membrana, ion_neutro, membrana = mt.hecho, mt.hmr, mt.info_membrana, mt.ion_neutro, mt.membrana
    n_neutro, n_sal, natom, nuevos, numeracion = mt.n_neutro, mt.n_sal, mt.natom, mt.nuevos, mt.numeracion
    prot_modelo, reconstruidos, salida = mt.prot_modelo, mt.reconstruidos, mt.salida
    print(f"{estado or 'system'}: {g['name']}.parm7 / .rst7 in {os.path.relpath(destino, carpeta)}/: "
          f"{natom} atoms, {len(numeracion)} solute residues, {salida['aguas_topologia']} waters, "
          + (f"{n_neutro} {ion_neutro} to neutralize, " if n_neutro > 0 else "")
          + f"{n_sal} {g['cation']}/{g['anion']} pairs, charge {carga:+.3f}"
          + (f", membrane {':'.join(membrana[0])} ({texto_lipidos(info_membrana['campos'])}, "
             f"{sum(v for k, v in info_membrana['residuos'].items() if k != 'WAT')} lipid residues) in a "
             f"{' x '.join(f'{x:.0f}' for x in info_membrana['caja'])} Å box" if membrana else "")
          + (f", {len(nuevos)} heavy atom{'s' if len(nuevos) > 1 else ''} added by tleap" if nuevos else "")
          + (f", {len(avisos)} tleap warnings (leap.out)" if avisos else "") + (", hydrogen mass repartitioning (4 fs in production, without it: "
                                                           f"{g['name']}_nohmr.parm7)" if hmr else ""))
    cambios = resumen_cambios(hecho)
    if cambios:
        print(f"  changed from the PDB: {cambios}")
    print(resumen_protonacion_modelo(prot_modelo, os.path.relpath(destino, carpeta)))
    for x in salida["renombrados"]:
        print(f"  renamed: {su.texto_renombre(x)}")
    for x in salida["estereo"]:
        print(f"  WARNING: {x['resn']} {x['clave']} is built with {su.texto_estereo(x)}, as it is in the structure. "
              "makep min and makep replicas stop until you decide (makep system says how)")
    if hecho["aguas_cristal"]:
        print(f"  crystal waters: {hecho['aguas_cristal']} of {hecho['aguas_pdb']} kept"
              + (f" ({len(hecho['aguas_metal'])} bind a metal, metal_waters = yes: "
                 + ", ".join(hecho["aguas_metal"][:6]) + (" ..." if len(hecho["aguas_metal"]) > 6 else "") + ")"
                 if hecho["aguas_metal"] else ""))
    if reconstruidos:
        print(f"  side chains rebuilt by tleap (not in the PDB): {len(reconstruidos)} residue"
              f"{'s' if len(reconstruidos) > 1 else ''} ({texto_reconstruidos(reconstruidos)}). makep min moves them "
              "from its first step")
    choques = [x for x in reconstruidos if x["contactos"]]
    if choques:
        print("  WARNING: rebuilt side chains in close contact (tleap): "
              + ", ".join(f"{x['resn']} {x['clave']} {x['contactos'][0]}" for x in choques[:6])
              + (" ..." if len(choques) > 6 else "") + ". Check them after makep min (a side chain through a ring is "
              "not fixed by the minimization: min_check.json)")
    con_metal_leap = contactos_metal(avisos)
    if con_metal_leap:
        print(f"  WARNING: tleap close contacts with a metal (topology numbering): {', '.join(con_metal_leap)}. A H "
              "pointing to a metal or an atom on top of it: check it in the structure before makep min")
    print(f"  {os.path.relpath(os.path.join(destino, FICHERO_METODOS), carpeta)}: a draft of the methods section "
          "(what was built, with references)")
    return 0


def montar_estado(p, estado, carpeta, reempaquetar=False):
    if p.has_section(derivacion.SECCION):  # un proyecto derivado (makep system derive): sin solvatar ni empaquetar
        from montar_derivado import montar_derivado  # aquí: importa este módulo (tests/capas.py)
        return montar_derivado(p, estado, carpeta)
    mt = SimpleNamespace(p=p, estado=estado, carpeta=carpeta, reempaquetar=reempaquetar)
    # lo que una fase puede leer antes de que otra lo asigne
    for _x in ['aguas', 'iones', 'log', 'n0_sal', 'n_sal', 'prot_modelo']:
        setattr(mt, _x, _SIN)
    _montar_estado_comprobar(mt)
    _montar_estado_parametros(mt)
    _montar_estado_preparar(mt)
    _montar_estado_protonacion(mt)
    _montar_estado_tleap(mt)
    _montar_estado_registro(mt)
    _montar_estado_salida(mt)
    return _montar_estado_resumen(mt)


def resumen_cambios(hecho):
    """Lo que el build cambió respecto al PDB (remove, [mutations], caps), en una línea ('' si nada)"""
    partes = []
    if hecho.get("quitados"):
        partes.append(f"{hecho['quitados']} residue{'s' if hecho['quitados'] > 1 else ''} removed")
    if hecho.get("mutaciones"):
        partes.append("mutations " + ", ".join(hecho["mutaciones"]))
    caps = [x for x in hecho.get("caps") or [] if x not in (hecho.get("caps_pdb") or [])]
    if caps:
        partes.append(f"{len(caps)} cap{'s' if len(caps) > 1 else ''} (" + ", ".join(caps[:6])
                      + (" ..." if len(caps) > 6 else "") + ")")
    if hecho.get("giros"):
        partes.append(f"{len(hecho['giros'])} side chain{'s' if len(hecho['giros']) > 1 else ''} flipped ([flips])")
    return ". ".join(partes)


def montar(args):
    faltan = su.faltan_programas("build")
    if faltan:  # sin el módulo amber
        raise SystemExit(f"ERROR: {', '.join(faltan)} not found: the build needs Amber "
                         "(module amber of the queue in the site profile)")
    carpeta = os.getcwd()
    p = su.leer_conf()
    malas = su.errores_secciones(p)
    if malas:
        raise SystemExit(f"ERROR in {os.path.basename(su.ruta_conf())}:\n  " + "\n  ".join(malas))
    todos = su.estados(p)
    pedidos = args.state or todos or [None]
    for e in pedidos:
        if e and e not in todos:
            raise SystemExit(f"ERROR: there is no [state {e}] in {os.path.basename(su.ruta_conf())} "
                             f"(there are: {', '.join(todos) or 'none'})")
    for e in pedidos:
        c = su.conf_estado(p, e)
        parm7 = os.path.join(carpeta, e or ".", f"{c['general']['name']}.parm7")
        if os.path.exists(parm7) and not args.overwrite:
            raise SystemExit(f"ERROR: {os.path.relpath(parm7)} already exists and is not overwritten "
                             "(--overwrite to rebuild it)")
    parados = []
    for e in pedidos:
        destino = os.path.join(carpeta, e) if e else carpeta
        if os.path.exists(os.path.join(destino, su.FICHERO_PARADA_PROTONACION)):  # la de un build de antes
            os.remove(os.path.join(destino, su.FICHERO_PARADA_PROTONACION))
        try:
            montar_con_respaldo(p, e, carpeta, reempaquetar=getattr(args, "repack", False))
        except ParadaProtonacion as x:  # se apunta, y los demás estados se montan
            os.makedirs(destino, exist_ok=True)
            utils_top.escribir_json(os.path.join(destino, su.FICHERO_PARADA_PROTONACION), {
                "estado": e, "fecha": datetime.datetime.now().isoformat(timespec="seconds"),
                "pendientes": x.pendientes, "conf_leida": su.conf_estado(p, e)}, indent=1)
            parados.append((e, x.pendientes))
    if parados:
        donde = ", ".join(f"{e or 'system'} (" + ", ".join(x["clave"] for x in xs) + ")" for e, xs in parados)
        raise SystemExit(
            f"ERROR: the build stopped before tleap in {donde}"
            + ": on the built model the pKa gives another charge state that is not doubtful (or a mutated His has no "
            "state). makep system build -q <queue> --apply-protonation-check writes the states of the model in "
            "system.conf and builds, --keep-protonation keeps them as they are (your decision) and builds. "
            f"{FICHERO_PROTONACION} (above) says why")
    return 0


# El build de antes mientras se hace otro (--overwrite): si el nuevo falla, vuelve tal cual. Antes un --overwrite que
# fallaba dejaba el .parm7 nuevo con el system.json de antes (makep min lo aceptaba) y, si fallaba tleap, numbering.txt
# nuevo con la topología de antes: las etiquetas del PDB de los análisis de las réplicas hechas, de otros residuos


def productos_build(nombre):
    """Los ficheros de un build que usa lo que viene después (min, réplicas, los análisis, report)"""
    return ["system.json", FICHERO_METODOS, "numbering.txt", "system_clean.pdb", MEMBRANA_PDB, FICHERO_PROTONACION,
            f"{nombre}.parm7", f"{nombre}.rst7", f"{nombre}_tleap.pdb", f"{nombre}_nohmr.parm7"]


def apartar_build(destino):
    """Mueve el build terminado de destino (el que tiene system.json) a destino/previous_build/ y devuelve esa carpeta,
    o None si no hay ninguno terminado (un build que falló no se guarda; uno que se quedó en previous_build/ porque el
    siguiente no acabó, sí). Uno de antes (sistema.json, numeracion.txt...) también, con los nombres de ahora: antes
    no se guardaba"""
    respaldo = os.path.join(destino, su.BUILD_ANTERIOR)
    meta = utils_top.leer_sistema(destino)
    if meta is None:
        # sin uno terminado: el de un build que SLURM mató a medias, si lo hay, sigue siendo el de antes
        return respaldo if os.path.isfile(os.path.join(respaldo, "system.json")) else None
    nombre = os.path.splitext(str(meta.get("top") or ""))[0]
    if os.path.isdir(respaldo):
        shutil.rmtree(respaldo)
    os.makedirs(respaldo)
    for f in productos_build(nombre):
        origen = utils_top.ruta_compat(os.path.join(destino, f))
        if os.path.exists(origen):
            os.replace(origen, os.path.join(respaldo, f))
    return respaldo


def devolver_build(destino, respaldo, nombre):
    """Lo contrario de apartar_build, tras un build que falló: quita lo que dejó (los ficheros de productos_build con
    el nombre de ahora) y devuelve los del build de antes"""
    for f in productos_build(nombre):
        if os.path.isfile(os.path.join(destino, f)):
            os.remove(os.path.join(destino, f))
    for f in os.listdir(respaldo):
        os.replace(os.path.join(respaldo, f), os.path.join(destino, f))
    os.rmdir(respaldo)


def montar_con_respaldo(p, estado, carpeta, reempaquetar=False):
    """montar_estado sin dejar un build a medias: el de antes se aparta y vuelve si este falla (también si falla la
    verificación). Si SLURM lo mata (tiempo, memoria) se queda en previous_build/ y el build nuevo no tiene system.json:
    makep min no parte de él (su.build_terminado) y makep system lo da por fallido"""
    destino = os.path.join(carpeta, estado) if estado else carpeta
    respaldo = apartar_build(destino)
    try:
        montar_estado(p, estado, carpeta, reempaquetar)
    except BaseException:
        if respaldo:
            devolver_build(destino, respaldo, su.conf_estado(p, estado)["general"]["name"])
            print(f"  {estado or 'system'}: the previous build is kept as it was (the files of this one are removed: "
                  "leap.log and leap.out say what happened)", flush=True)
        raise
    if respaldo:
        shutil.rmtree(respaldo)


# ------------------------------------------------------------------------------------------------ versiones
# Las versiones de los programas con los que se hizo cada cosa (review.json, system.json, params.json, site.json y
# methods.txt): la orden y la expresión que saca el número de su salida. AmberTools: la de sander (tleap, antechamber,
# parmchk2 y MCPB.py no la dicen)
VERSIONES = {
    "ambertools": (["sander", "--version"], r"[Vv]ersion\s+(\d[\w.]*)"),
    "pdb2pqr": (["pdb2pqr", "--version"], r"pdb2pqr\s+(\d[\w.]*)"),
    "propka": (["propka3", "--version"], r"propka3?\s+(\d[\w.]*)"),
    "parmed": (["parmed", "--version"], r"[Vv]ersion\s+(\d[\w.]*)"),
}


def version_de(programa):
    """La versión de un programa de VERSIONES (o None). AmberTools sin sander: la del paquete de conda de su tleap"""
    orden, patron = VERSIONES[programa]
    if shutil.which(orden[0]):
        try:
            r = subprocess.run(orden, capture_output=True, text=True, timeout=120)
            m = re.search(patron, r.stdout + r.stderr)
            if m:
                return m.group(1)
        except (OSError, subprocess.SubprocessError):
            pass
    if programa == "ambertools" and shutil.which("tleap"):
        raiz = os.path.dirname(os.path.dirname(os.path.realpath(shutil.which("tleap"))))
        for d in (raiz, os.environ.get("AMBERHOME") or raiz):
            m = [re.match(r"ambertools-(\d[\w.]*?)-", os.path.basename(x))
                 for x in sorted(glob.glob(os.path.join(d, "conda-meta", "ambertools-*.json")))]
            if m and m[-1]:
                return m[-1].group(1)
    return None


def version_memgen():
    """La versión de packmol-memgen (no tiene --version): la de su paquete, con el Python de su #!"""
    ruta = shutil.which("packmol-memgen")
    if not ruta:
        return None
    try:
        with open(ruta, errors="replace") as f:
            python = f.readline()[2:].strip().split()[0]
        r = subprocess.run([python, "-c", "from importlib.metadata import version; print(version('packmol_memgen'))"],
                           capture_output=True, text=True, timeout=60)
        return r.stdout.strip() or None if r.returncode == 0 else None
    except (OSError, IndexError, subprocess.SubprocessError):
        return None


RE_VERSION_QM = (re.compile(r"Gaussian (\d+):\s+\S*?G\d+Rev([A-Z]\.\d+)"), re.compile(r"Program Version\s+(\d[\w.]*)"))


def version_mcpb(carpeta):
    """La versión de MCPB.py de la cabecera de su log ("*  Welcome to use the MCPB.py program  *" y en la línea
    siguiente "*  Version 2026  *"), o None"""
    for nombre in ("mcpb_1.log", "mcpb_2.log", "mcpb_4.log"):
        try:
            with open(os.path.join(carpeta, nombre), errors="replace") as f:
                m = re.search(r"the MCPB\.py program\s*\*\s*\n\*\s*Version\s+(\S+)", f.read(20000))
        except OSError:
            continue
        if m:
            return m.group(1)
    return None


def version_qm(carpeta, qm=None):
    """'Gaussian 16 Rev. B.01' / 'ORCA 6.1.1' de las salidas de los cálculos de una carpeta de trabajo (su cabecera), o
    None. Con qm = mixed, las dos ('ORCA 6.1.1 and Gaussian 16 Rev. B.01')"""
    hallados = {}
    for ruta in sorted(glob.glob(os.path.join(carpeta, "*.log")) + glob.glob(os.path.join(carpeta, "*.out"))):
        try:
            with open(ruta, errors="replace") as f:
                for i, linea in enumerate(f):
                    if i > 300:
                        break
                    m = RE_VERSION_QM[0].search(linea)
                    if m:
                        hallados.setdefault("gaussian", f"Gaussian {m.group(1)} Rev. {m.group(2)}")
                        break
                    m = RE_VERSION_QM[1].search(linea)
                    if m:
                        hallados.setdefault("orca", f"ORCA {m.group(1)}")
                        break
        except OSError:
            continue
        if qm != "mixed" and hallados:
            return next(iter(hallados.values()))
    if qm == "mixed" and hallados:
        return " and ".join(hallados[k] for k in ("orca", "gaussian") if k in hallados)
    return next(iter(hallados.values()), None)


def huella_codigo():
    """La huella del código de makep con el que corre esto (utils.huella_makep: la misma que el export, los metadatos
    de los análisis y methods.txt)"""
    return utils_top.huella_makep()


RE_BUSQUEDA_LEAP = re.compile(r"-I: Adding (\S+) to search path")


def tipos_iones(parm7):
    """Los tipos de átomo de los residuos de un átomo que no son agua (los iones: Na+, Cl-, Mg2+...)"""
    etiquetas = utils_top._seccion_top(parm7, "RESIDUE_LABEL", 4)
    punteros = [int(x) for x in utils_top._seccion_top(parm7, "RESIDUE_POINTER", 8)]
    tipos = utils_top._seccion_top(parm7, "AMBER_ATOM_TYPE", 4)
    punteros.append(len(tipos) + 1)
    return sorted({tipos[punteros[i] - 1] for i, e in enumerate(etiquetas)
                   if punteros[i + 1] - punteros[i] == 1 and e not in su.AGUAS})


def ficheros_amber(log, leap_in):
    """{nombre: sha256} de los leaprc que carga leap.in (la ruta; source) y de lo que cargan ellos (loadamberparams, loadoff,
    loadamberprep, otro source): los ficheros de AmberTools que usó tleap, en las carpetas que dice su log (-I: Adding
    ...). Otra versión de AmberTools o un fichero cambiado da otro sha256. Los de makep (los
    parámetros de los ligandos), en "parametros"""
    rutas = [m.group(1) for m in RE_BUSQUEDA_LEAP.finditer(log)]
    carga = re.compile(r"(?im)^\s*(?:\w+\s*=\s*)?(?:source|loadamberparams|loadoff|loadamberprep)\s+(\S+)")
    try:
        with open(leap_in, errors="replace") as f:
            pendientes = re.findall(r"(?im)^\s*source\s+(\S+)", f.read())
    except OSError:
        return {}
    res = {}
    while pendientes:
        nombre = pendientes.pop(0)
        if nombre in res:
            continue
        ruta = nombre if os.path.isabs(nombre) and os.path.isfile(nombre) else next(
            (os.path.join(d, nombre) for d in rutas if os.path.isfile(os.path.join(d, nombre))), None)
        if not ruta:
            continue
        res[nombre] = sha256(ruta)
        if os.path.basename(nombre).startswith("leaprc"):
            with open(ruta, errors="replace") as f:
                pendientes += carga.findall(f.read())
    return res


def citas_iones(log, agua, tipos, despues=()):
    """{tipo de átomo: 'CM set: Li et al., JCTC, 2020, 16, 4429'}: de dónde salen los parámetros de esos iones (y de
    qué conjunto: HFE, CM, IOD, 12-6-4), como lo dice el comentario de su línea NONBON (o la primera línea del fichero)
    en el último frcmod que carga leaprc.water.<agua> que los tiene (tleap se queda con el último), o en uno de
    despues (rutas: los que carga leap.in detrás, el de lj1264.FRCMOD). Las carpetas, las que dice el log de tleap
    (-I: Adding ...)"""
    rutas = [m.group(1) for m in RE_BUSQUEDA_LEAP.finditer(log)]
    cmd = [r for r in rutas if r.rstrip("/").endswith("cmd")]
    parm = [r for r in rutas if r.rstrip("/").endswith("parm")]
    leaprc = next((os.path.join(d, f"leaprc.water.{agua}") for d in cmd
                   if os.path.isfile(os.path.join(d, f"leaprc.water.{agua}"))), None)
    if not leaprc:
        return {}
    with open(leaprc, errors="replace") as f:
        ficheros = re.findall(r"(?im)^\s*(?:\w+\s*=\s*)?loadamberparams\s+(\S+)", f.read())
    res = {}
    for nombre in ficheros + list(despues):
        ruta = nombre if os.path.isabs(nombre) and os.path.isfile(nombre) else next(
            (os.path.join(d, nombre) for d in parm if os.path.isfile(os.path.join(d, nombre))), None)
        if not ruta:
            continue
        with open(ruta, errors="replace") as f:
            lineas = f.read().splitlines()
        titulo = re.search(r"\bfrom (.+?)\s*$", lineas[0]) if lineas else None
        dentro = False
        for linea in lineas:
            if linea.startswith("NONB"):
                dentro = True
                continue
            partes = linea.split()
            if not dentro or len(partes) < 3 or partes[0] not in tipos:
                continue
            comentario = " ".join(partes[3:])
            m = re.search(r"\bfrom (.+?)\s*$", comentario)
            conjunto = re.match(r"([\w-]+) set\b", comentario)  # HFE, CM, IOD, 12-6-4 (los de Li y Merz)
            if m or titulo:
                res[partes[0]] = (f"{conjunto.group(1)} set: " if conjunto and m else "") + (m or titulo).group(1)
    return res


def versiones(*programas):
    """{programa: versión} de esos programas (los que no se saben, fuera) y "makep": la huella del código"""
    res = {}
    for p in programas:
        v = version_memgen() if p == "packmol-memgen" else version_de(p)
        if v:
            res[p] = v
    res["makep"] = huella_codigo()
    return res


# ------------------------------------------------------------------------------------------------ params
FICHERO_METODOS = "methods.txt"     # el borrador de la sección de métodos que deja el build (metodos.py)


def pila_sin_limite():
    """
    Sube el límite de la pila de este proceso (y así el de todo lo que lanza: g16, antechamber y su resp, MCPB.py, que
    llama a resp, xtb) al máximo que deja el sistema. En los nodos es de 8 MB (ulimit -s 8192): xtb pide pila sin
    límite y resp acabó con Segmentation fault en una prueba en el cluster (falta confirmar que fuera por la pila; el
    perfil de Gaussian también la pone sin límite). -> el límite en KB (None = sin límite)
    """
    import resource
    blando, duro = resource.getrlimit(resource.RLIMIT_STACK)
    if blando != duro:
        try:
            resource.setrlimit(resource.RLIMIT_STACK, (duro, duro))
            blando = duro
        except (ValueError, OSError):
            pass
    return None if blando == resource.RLIM_INFINITY else blando // 1024


PRIMERO = ("out", "_trj.xyz", "xyz")  # lo que hace falta para seguir: al traer, antes que lo demás


def carpeta_local(trabajo, nombre):
    """Una carpeta nueva en el scratch del job ($TMPDIR) para correr ahí, o None (sin TMPDIR, o es la misma carpeta
    que trabajo: se corre en trabajo, como antes)"""
    tmp = os.environ.get("TMPDIR")
    if not tmp or not os.path.isdir(tmp):
        return None
    real_tmp, real_trabajo = os.path.realpath(tmp), os.path.realpath(trabajo)
    if real_trabajo == real_tmp or real_trabajo.startswith(real_tmp + os.sep):
        return None
    d = os.path.join(tmp, f"makep_{nombre}")
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d)
    return d


def traer_de_local(local, trabajo, prefijo, todo=True):
    """Copia a trabajo los ficheros de local que empiezan por prefijo (sin los temporales .tmp de ORCA): primero los de
    PRIMERO; todo=False, solo esos. Cada uno con otro nombre y os.replace: si SLURM mata el job a mitad de una copia,
    no deja en trabajo un fichero cortado con el nombre de verdad"""
    nombres = sorted(f for f in os.listdir(local) if f.startswith(prefijo) and ".tmp" not in f
                     and os.path.isfile(os.path.join(local, f)))
    primero = [f for f in nombres if any(f == prefijo + ("." if not e.startswith("_") else "") + e for e in PRIMERO)]
    for f in primero + ([f for f in nombres if f not in primero] if todo else []):
        temporal = os.path.join(trabajo, f".{f}.copying")
        try:
            shutil.copy2(os.path.join(local, f), temporal)
            os.replace(temporal, os.path.join(trabajo, f))
        except OSError as e:
            print(f"  WARNING: {f} could not be copied back to {trabajo}: {e}", flush=True)


def gaff_del_log(log):
    """{"gaff2": '2.2.30'} del gaff2.dat (o gaff.dat) que cargó tleap según su log ("Loading parameters: ..."): el de
    la topología, que puede no ser el del $AMBERHOME del job de params"""
    res = {}
    for ruta in re.findall(r"Loading parameters: (\S*/(gaff2?)\.dat)", log or ""):
        v = version_gaff(ruta[0])
        if v:
            res[ruta[1]] = v
    return res


def version_gaff(ruta_dat):
    """'2.2.30' de la primera línea del gaff2.dat ('AMBER General Force Field ... (Version 2.2.30, Oct 2025)'), o None"""
    try:
        with open(ruta_dat, errors="replace") as f:
            m = re.search(r"Version\s+([\d.]+)", f.readline())
    except (OSError, TypeError):
        return None
    return m.group(1) if m else None


def es_cyx_antiguas(linea):
    """¿Es la línea de los CYX sin disulfuro (su.CYX_ANTIGUOS) del REMARK 999 de un _start.pdb? Los de ahora la
    escriben en ASCII y los de antes con 'Å' (no se rehacen): las dos valen, y la Å y la A ocupan lo mismo"""
    return fuente.a_ascii(linea).startswith(fuente.a_ascii(su.CYX_ANTIGUOS))


class SalidaAscii:
    """sys.stdout / sys.stderr con lo que se escribe en ASCII (fuente.a_ascii)"""
    def __init__(self, salida):
        self.salida = salida

    def write(self, texto):
        return self.salida.write(fuente.a_ascii(texto))

    def __getattr__(self, nombre):
        return getattr(self.salida, nombre)


def conf_cambiada(huella, accion="build"):
    """El ERROR de un job de build o params que empieza con otro system.conf que el que había al enviarlo (huella:
    su.huella_conf de entonces, None en un job enviado sin ella), o None. Antes hacía lo que dijera system.conf al
    empezar: lo que makep system no había comprobado, con los recursos pedidos para el de antes (un params de bcc, con 1
    CPU y sin Gaussian, que pasa a resp) y sin los jobs que habría enviado antes"""
    if not huella:
        return None
    conf = os.path.basename(su.ruta_conf())
    try:
        ahora = su.huella_conf()
    except (OSError, configparser.Error) as e:
        return f"ERROR: {conf} cannot be read now ({e}), and it could when this job was submitted. Nothing done"
    if ahora == huella:
        return None
    if accion in ("review", "revisar"):  # --again: lo calcularía para lo que montaba el system.conf de antes
        return (f"ERROR: {conf} changed after this job was submitted. Nothing done (it would recompute on what was "
                "built before): run makep system review --again -q <queue> again")
    return (f"ERROR: {conf} changed after this job was submitted. Nothing done (makep system did not check what it "
            "says now, and the job may have the resources of another recipe): send it again with makep system build "
            "-q <queue> (or makep system params)")


def main():
    parser = argparse.ArgumentParser(description="System building (makep system)")
    sub = parser.add_subparsers(dest="accion", required=True)
    # Con los nombres de antes también (revisar/montar, --protonacion...): un sub_sistema.sh escrito antes de
    # copiar esta versión
    r = sub.add_parser("review", aliases=["revisar"])
    r.add_argument("--pdb", required=True)
    r.add_argument("--ph", default=su.DEFECTOS["ph"])
    r.add_argument("--protonation", "--protonacion", default=su.DEFECTOS["protonation"],
                   type=lambda v: su.ANTIGUOS["valores"].get(v, v), choices=su.VALIDOS["protonation"])
    r.add_argument("--pka-margin", "--margen-pka", default=su.DEFECTOS["pka_margin"], dest="pka_margin")
    r.add_argument("--library", "--biblioteca", default="")
    r.add_argument("--focus", "--foco", default="")
    r.add_argument("--fork", action="store_true")
    r.add_argument("--set", "--poner", nargs="*", default=None, metavar="KEY=VALUE")
    r.add_argument("--source", default=None, help="Folder for source.json and sequence.fasta (00_source/)")
    r.add_argument("--again", action="store_true", help="[protonation], [flips] and the fork again, on system.conf")
    r.add_argument("--conf-hash", default=None, help="su.huella_conf when it was submitted (--again)")
    m = sub.add_parser("build", aliases=["montar"])
    m.add_argument("--state", "--estado", nargs="+", default=None)
    m.add_argument("--overwrite", "--sobrescribir", action="store_true")
    m.add_argument("--repack", action="store_true")
    m.add_argument("--conf-hash", default=None, help="su.huella_conf when it was submitted")
    q = sub.add_parser("params")
    q.add_argument("--ligand", default=None)
    q.add_argument("--metal", default=None, help="Metal site (A500): MCPB.py, with --step")
    q.add_argument("--step", default="prep", choices=metales.PASOS)
    q.add_argument("--state", default=None)
    q.add_argument("--overwrite", action="store_true")
    q.add_argument("--conf-hash", default=None, help="su.huella_conf when it was submitted")
    args = parser.parse_args()
    sys.stdout = SalidaAscii(sys.stdout)  # el log del job (system_<acción>_<job>.out) también se lee con vi
    sys.stderr = SalidaAscii(sys.stderr)  # y van al mismo log: los SystemExit("ERROR ... Å") y las trazas
    pila = pila_sin_limite()  # xtb y resp necesitan pila (los nodos dan 8 MB): lo que se lance aquí la hereda
    cambiado = conf_cambiada(getattr(args, "conf_hash", None), args.accion)
    if cambiado:
        raise SystemExit(cambiado)
    if args.accion == "params" and pila is not None:
        print(f"  note: the stack limit is {pila} KB and cannot be raised here (ulimit -s): resp (RESP charges) and xtb "
              "may crash with Segmentation fault", flush=True)
    if args.accion == "params":
        if args.metal:
            from parametros_metal import parametros_metal  # aquí: importa este módulo (tests/capas.py)
            return parametros_metal(args)
        if not args.ligand:
            parser.error("params needs --ligand or --metal")
        from parametros_ligando import parametros  # aquí: importa este módulo (tests/capas.py)
        return parametros(args)
    try:
        return revisar(args) if args.accion in ("review", "revisar") else montar(args)
    except su.MasCadenas as e:
        raise SystemExit(f"ERROR: {args.pdb if args.accion in ('review', 'revisar') else 'the structure'} has {e}")


if __name__ == "__main__":
    sys.exit(main())
