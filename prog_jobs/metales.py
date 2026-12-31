# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Sitios metálicos con MCPB.py ([metals] X = mcpb en system.conf): lo comparten el portal
(core_37/modulos/sistema_params.py, Python 3.7: plan y receta) y el job de makep system params
(prog_jobs/sistema_job.py: los pasos).

Un sitio = los metales o clusters que comparten algo que los coordina (sistema_utils.grupos_mcpb). Cuatro jobs:

    prep     tleap pone los H del soluto, se parte cada cluster (cada Fe un residuo FE, los S2- en un residuo con el
             nombre del cluster: MCPB.py solo reconoce un metal como residuo FE/FE de un átomo) y MCPB.py -s 1 escribe
             las entradas de Gaussian del modelo pequeño (cadenas laterales: constantes de fuerza) y del grande
             (cargas RESP)
    small    Gaussian: optimización (solo los H con mcpb_opt = hydrogens) y frecuencias (con todos los átomos libres,
             frecuencias_sin_congelar), formchk
    large    Gaussian: el potencial electrostático (Merz-Kollman) del modelo grande
    finish   MCPB.py -s 2 (Seminario) y -s 3 (RESP): tipos, cargas, enlaces y el frcmod del sitio en
             parameters/metal_<sitio>/site.json y site.frcmod

El build no usa los residuos renombrados de MCPB.py (CY1, S41...): carga el sistema con sus nombres de siempre
(CYM, SF4, SAM) y pone a cada átomo del sitio su tipo y su carga (set) y los enlaces con el metal (bond). Así los
análisis ven la misma proteína, el mismo cluster y el mismo ligando.
"""

import datetime
import hashlib
import json
import math
import os
import re
import textwrap

import puente_orca
import sistema_utils as su
from utils import sha256_fichero as sha256, escribir_atomico, residuos_pdb

PASOS = ("prep", "small", "large", "finish")
FICHERO_SITIO = "site.json"
FICHERO_FRCMOD = "site.frcmod"
FICHERO_PREP = "prep.json"
METODO_QM = "B3LYP/6-31G*"                # el de MCPB.py (modelo pequeño y grande)
SCF_ABIERTA = "SCF=(XQC,MaxCycle=512)"    # capa abierta (Fe en alto espín): converge mejor
# Tipos de átomo libres para los sitios a partir del segundo de un mismo sistema (MCPB.py usa siempre M1..., Y1...)
POOL_TIPOS = [f"{letra}{i}" for letra in "JEVWRL" for i in range(1, 10)]


def nombre_cluster_s(resn):
    """El residuo de los S2- de un cluster partido para MCPB.py: el mismo nombre del cluster (SF4 solo con S1-S4)"""
    return resn


def elemento_simbolo(el):
    """'FE' -> 'Fe'"""
    return el[0] + el[1:].lower()


# ------------------------------------------------------------------------------------------------ receta y plan
def estados_sitio(c, lista, grupo):
    """{clave: estado de Amber} de los aminoácidos que coordinan los metales del sitio: el de [protonation] o, si no
    lo dice, el que implica la coordinación (CYM...)"""
    por_res = {}
    for t in grupo["sitios"]:
        for _, clave, _, atomo, _, tipo in t["enlaces"]:
            if tipo == "proteina":
                por_res.setdefault(clave, set()).add(atomo)
    por_clave = {r["clave"]: r for r in lista}
    res = {}
    for clave, atomos in por_res.items():
        r = por_clave[clave]
        res[clave] = c["protonation"].get(clave) or su.estado_coordinado(r["resn"], atomos) \
            or su.BASE.get(r["resn"], r["resn"])
    return res


def ligandos_sitio(lista, grupo):
    """{resn: [claves]} de los ligandos (no aminoácidos ni metales del sitio) que coordinan sus metales"""
    por_clave = {r["clave"]: r for r in lista}
    res = {}
    for clave in grupo["residuos"]:
        r = por_clave[clave]
        if r["tipo"] in ("ligando", "aditivo"):
            res.setdefault(r["resn"], []).append(clave)
    return res


def receta(c, lista, grupo):
    """Lo que define los parámetros de un sitio: si algo cambia, se rehacen"""
    g = c["general"]
    claves = [t["clave"] for t in grupo["sitios"]] + grupo["residuos"]
    por_clave = {r["clave"]: r for r in lista}
    h = hashlib.sha256()
    for clave in claves:
        for a in por_clave[clave]["atomos"]:
            if a["elemento"] not in ("H", "D"):
                h.update(f"{clave} {a['nombre']} {a['x']:.2f} {a['y']:.2f} {a['z']:.2f}\n".encode())
    res = {"sitios": [{"clave": t["clave"], "resn": t["resn"], "carga": su.carga_metal(t, t["conf"]["carga"])[0]}
                      for t in grupo["sitios"]],
           "residuos": grupo["residuos"], "estados": estados_sitio(c, lista, grupo),
           "ligandos": {resn: (c["parameters"].get(resn) or "").strip() for resn in ligandos_sitio(lista, grupo)},
           "carga": grupo["carga"], "multiplicidad": grupo["multiplicidad"],
           "force_field": g.get("force_field"), "water": g.get("water"), "gaff": g.get("gaff"),
           "mcpb_opt": g.get("mcpb_opt", su.DEFECTOS.get("mcpb_opt")), "coordenadas": h.hexdigest(),
           "relax": bool(grupo.get("relax")), "qm": g.get("qm", su.DEFECTOS.get("qm", "gaussian")),
           "aguas_relax": aguas_relax(c, lista, grupo),
           # los [flips] de sus residuos: el build intercambia los nombres (ND1<->CD2, OE1<->NE2) y el modelo es otro.
           # Antes no contaban: un giro añadido después dejaba los parámetros del sitio sin girar
           "giros": sorted(k for k in claves if (c.get("flips") or {}).get(k) == "yes")}
    # Gaussian con los pesados congelados en la optimización: las frecuencias, con todos los átomos libres
    # (frecuencias_sin_congelar). Solo en ese caso: un sitio de antes (sin la clave) tenía la Hessiana del metal a 0
    # y se rehace; los de mcpb_opt = all y los de ORCA estaban bien y siguen valiendo
    if res["qm"] == "gaussian" and res["mcpb_opt"] == "hydrogens":
        res["hessiana"] = "free"
    # con mcpb_opt = all, los valores de equilibrio de la estructura (xstru 1): un sitio de antes (sin la clave) los
    # tenía de la geometría optimizada, y se rehace (solo el finish)
    if res["mcpb_opt"] == "all":
        res["equilibrio"] = "structure"
    # los ángulos de media de Seminario negativa (o también los que quedan por debajo) con la constante empírica de
    # MCPB.py (angulos_empiricos): solo cambia el finish
    res["angulos"] = g.get("mcpb_angles", su.DEFECTOS.get("mcpb_angles", "negative"))
    return res


# Lo que se añadió a la receta después: un site.json o prep.json de antes, sin la clave, vale como este valor
RECETA_DEFECTOS = {"relax": False, "qm": "gaussian", "giros": [], "aguas_relax": []}


def texto_qm(qm):
    """El programa y el método de los modelos QM: 'Gaussian B3LYP/6-31G*', 'ORCA B3LYP/G 6-31G*' o, con qm = mixed,
    los dos"""
    if qm == "mixed":
        return f"ORCA {puente_orca.METODO} and Gaussian {METODO_QM} for the frequencies"
    return f"ORCA {puente_orca.METODO}" if qm == "orca" else f"Gaussian {METODO_QM}"


def programa_de(qm, entrada):
    """Qué programa corre una entrada de Gaussian de MCPB.py (<n>_small_opt.com...): 'orca' o 'gaussian'. Con qm =
    mixed, ORCA la optimización del modelo pequeño y el modelo grande (en 3CB8, 2,6 veces más rápido optimizando y 1,7
    con el modelo grande) y Gaussian las frecuencias (2 veces más rápido: el 69 % del tiempo de ORCA se iba en la
    respuesta del SCF de la Hessiana analítica)"""
    if qm == "mixed":
        return "gaussian" if entrada.endswith("_small_fc.com") else "orca"
    return "orca" if qm == "orca" else "gaussian"


def salida_orca(trabajo, entrada):
    """La salida de ORCA de una entrada de Gaussian de MCPB.py (<n>_small_opt.com -> <n>_small_opt_orca.out)"""
    return os.path.join(trabajo, entrada[:-len(".com")] + "_orca.out")


def misma_receta(antes, ahora):
    """Las claves de la receta que cambian (antes = la de un site.json o prep.json)"""
    antes = antes or {}
    return [k for k, v in ahora.items() if antes.get(k, RECETA_DEFECTOS.get(k)) != v]


def planes(p, estado, carpeta, lista, rehaciendo=()):
    """
    Los sitios con mcpb de un estado: [{"grupo", "receta", "carpeta" (parameters/metal_<sitio>[_<estado>]/),
    "hecho": bool, "por_que", "error", "en_trabajo": los pasos que un intento anterior dejó hechos en work/}]. Con un
    estado cuya receta no es la de la configuración común, su propia carpeta (dos oxidaciones del cluster en dos
    estados no se pisan). rehaciendo = ligandos cuyos parámetros se van a rehacer: los sitios que los tienen, también
    (MCPB.py usa su mol2)
    """
    c = su.conf_estado(p, estado)
    base = su.conf_estado(p, None) if estado else None
    try:
        grupos = su.grupos_mcpb(c, lista)
    except ValueError as e:
        return [{"grupo": None, "error": str(e), "hecho": False, "por_que": "", "receta": None, "carpeta": None}]
    try:
        grupos_base = {gr["nombre"]: gr for gr in su.grupos_mcpb(base, lista)} if base else {}
        comunes = {nombre: receta(base, lista, gr) for nombre, gr in grupos_base.items()}
    except ValueError:
        grupos_base, comunes = {}, {}
    propios = dict(p.items(f"state {estado}: metals")) if estado and p.has_section(f"state {estado}: metals") else {}
    nombre_de = {r["clave"]: r["resn"] for r in lista}
    res = []
    # lo que une cada metal en la base, metal a metal: un grupo que se parte en un estado (el dador que unía dos
    # metales no se monta: A500_A501 pasa a A500 y A501) no se encuentra por su nombre. Sin grupos_mcpb: un sitio de
    # la base que da error (y que el estado hace nonbonded) dejaba sin referencia a todos los demás
    dadores_base = su.dadores_mcpb(base, lista) if base else {}
    for gr in grupos:
        # un estado que deja fuera algo que une el metal en la base (un apo sin el ATP de 1ATP): sin eso es otro
        # sitio, con su propio QM (un día). Solo si el estado lo pide ([state X: metals]); antes salía solo
        perdidos = list(dict.fromkeys(x for t in gr["sitios"] for x in dadores_base.get(t["clave"]) or []
                                      if x not in t["residuos"]))
        if perdidos and not any(t["clave"] in propios for t in gr["sitios"]):
            res.append({"grupo": gr, "receta": None, "carpeta": None, "hecho": False, "por_que": "", "error": (
                f"state {estado}: the metal site {texto_sitio(gr)} loses "
                + ", ".join(f"{nombre_de.get(x, '')} {x}".strip() for x in perdidos)
                + " (not built in this state). Without it, it is another site with its own QM. In this state: make "
                f"it nonbonded ([state {estado}: metals] {gr['sitios'][0]['clave']} = nonbonded), or build what binds "
                f"it, or ask for that other site ([state {estado}: metals] {gr['sitios'][0]['clave']} = mcpb)")})
            continue
        rec = receta(c, lista, gr)
        propia = estado and comunes.get(gr["nombre"]) != rec
        destino = su.carpeta_metal(gr["nombre"], carpeta, estado if propia else None)
        pl = {"grupo": gr, "receta": rec, "carpeta": destino, "hecho": False, "por_que": "", "error": None}
        sitio = os.path.join(destino, FICHERO_SITIO)
        try:
            with open(sitio) as f:
                hecho = json.load(f)
        except (OSError, ValueError):
            pl["por_que"] = "not made yet"
            res.append(pl)
            continue
        distintas = misma_receta(hecho.get("receta"), rec)
        # un sitio de antes de mcpb_angles (sin la clave: los ángulos de media negativa se quedaban en 0) vale igual
        # si no tenía ninguno de esos
        if "angulos" in distintas and "angulos" not in (hecho.get("receta") or {}) and rec["angulos"] == "negative" \
                and not any(x["tipo"] == "angle" and x["motivo"] == "negative"
                            for x in hecho.get("constantes_cero") or []):
            distintas.remove("angulos")
        cambiados = [resn for resn, x in (hecho.get("ligandos_sha") or {}).items()
                     if resn in rehaciendo or (os.path.isfile(os.path.join(carpeta, x["ruta"]))
                                               and sha256(os.path.join(carpeta, x["ruta"])) != x["sha256"])]
        if cambiados:
            pl["por_que"] = f"made with other parameters of {', '.join(cambiados)}"
        elif distintas:
            pl["por_que"] = "made with another " + ", ".join(dict.fromkeys(
                {"sitios": "charge", "residuos": "set of residues", "estados": "protonation of its residues",
                 "ligandos": "ligand parameters", "carga": "charge", "multiplicidad": "multiplicity",
                 "relax": "relax option", "qm": "QM program (qm)", "giros": "[flips] of its residues",
                 "aguas_relax": "set of crystal waters in the relax (before, the waters of the metal were left out "
                                "and the metal moved towards the residues)",
                 "hessiana": "frequency calculation (the old one left the frozen heavy atoms out of the Hessian: "
                             "0 force constants for the metal)",
                 "angulos": "rule for the angle force constants (mcpb_angles: before, those with a negative "
                            "Seminario average stayed at 0)",
                 "equilibrio": "source of the equilibrium values (mcpb_opt = all: before, those of the optimized "
                               "model, now those of the structure)",
                 "coordenadas": "structure"}.get(k, k) for k in distintas))
        elif not os.path.isfile(os.path.join(destino, FICHERO_FRCMOD)):
            pl["por_que"] = f"{FICHERO_FRCMOD} is missing"
        else:
            pl["hecho"] = True
        res.append(pl)
    for pl in res:  # lo que dejó en work/ un intento que no acabó (sigue desde ahí)
        pl["en_trabajo"] = set() if pl["hecho"] or pl["error"] else pasos_hechos(pl, carpeta, rehaciendo)
    return res


def texto_sitio(gr):
    """'SF4 A:500 (+2, multiplicity 19)'"""
    return (" + ".join(f"{t['resn']} {t['clave']}" for t in gr["sitios"])
            + f" ({gr['carga']:+g}, multiplicity {gr['multiplicidad']})")


# ------------------------------------------------------------------------------------------------ relax
# [metals] X = mcpb relax: antes de las entradas de Gaussian, GFN2-xTB optimiza en el modelo grande de MCPB.py los
# residuos que unen el metal (prog_jobs/relajar_sitio.py, con el Python del entorno de xTB) con el resto congelado:
# lo que ya está bien (el núcleo de un cluster con distancias normales, un ligando bien unido) y los cortes no se
# mueven, y así lo de fuera del modelo sigue encajando. Para estructuras de cualquier origen (un frame de otra
# dinámica, un modelo) con distancias metal-dador raras: los modelos pequeño y grande y el build salen de la misma
# geometría (relax.json -> site.json)
FICHERO_RELAX = "relax.json"
CLUSTER_FE_S = (2.15, 2.45)    # Å: Fe-S dentro de un cluster que se da por buena (típica 2,28)
CLUSTER_FE_FE = (2.5, 3.0)     # Å: Fe-Fe


def nucleo_normal(sitio):
    """True si un cluster tiene sus Fe-S y Fe-Fe internos en lo normal (se congela al relajar)"""
    fe = [a for a in sitio["residuo"]["atomos"] if a["elemento"].upper() == "FE"]
    s = [a for a in sitio["residuo"]["atomos"] if a["elemento"].upper() == "S"]
    fes = [su.distancia(a, b) for a in fe for b in s if su.distancia(a, b) < 2.8]
    fefe = [su.distancia(a, b) for i, a in enumerate(fe) for b in fe[i + 1:]]
    return bool(fes) and all(CLUSTER_FE_S[0] <= d <= CLUSTER_FE_S[1] for d in fes) \
        and all(CLUSTER_FE_FE[0] <= d <= CLUSTER_FE_FE[1] for d in fefe)


def aguas_relax(c, lista, grupo):
    """Las aguas del cristal que coordinan los metales de un sitio con relax y que el build monta (metal_waters =
    yes): entran en el modelo de GFN2-xTB con sus H y libres, y el build las pone donde las deja. Sin ellas, el Zn de
    1CA2 buscaba su cuarto ligando entre las His (se movía 0,88 Å) y su agua quedaba a 2,95 Å"""
    if not grupo.get("relax") or c["general"].get("metal_waters", "yes") != "yes":
        return []
    return sorted(su.aguas_de_metales(c, lista, grupo["sitios"]))


def hidrogenos_agua(o, metal, d=0.9572, angulo=104.52):
    """Los dos H de un agua del cristal (solo su O) que coordina un metal: a d Å del O y con ese ángulo H-O-H, en un
    plano que contiene la dirección metal -> O y apuntando lejos del metal (el relax los coloca después)"""
    b = [o[k] - metal[k] for k in range(3)]
    nb = math.sqrt(sum(x * x for x in b)) or 1.0
    b = [x / nb for x in b]
    a = (1.0, 0.0, 0.0) if abs(b[0]) < 0.9 else (0.0, 1.0, 0.0)
    p = [b[1] * a[2] - b[2] * a[1], b[2] * a[0] - b[0] * a[2], b[0] * a[1] - b[1] * a[0]]
    np_ = math.sqrt(sum(x * x for x in p))
    p = [x / np_ for x in p]
    c, s = math.cos(math.radians(angulo / 2)), math.sin(math.radians(angulo / 2))
    return ([o[k] + d * (c * b[k] + s * p[k]) for k in range(3)],
            [o[k] + d * (c * b[k] - s * p[k]) for k in range(3)])


def residuos_tipos(atomos, grupo):
    """{tipo de Amber: nombre del residuo} de los dadores de un sitio de MCPB.py, para la distancia típica por residuo
    (su.distancia_tipica: el S de una Met con un Cu). atomos: los del sitio ({"clave", "tipo"}, de la huella de
    MCPB.py); grupo: el de su.grupos_mcpb, con el nombre del residuo de cada dador en los enlaces de sus sitios. Un
    tipo que llevan átomos de residuos con nombres distintos no entra: vale la típica del elemento"""
    resn = {e[1]: e[2] for t in grupo.get("sitios", []) for e in t["enlaces"]}
    por_tipo = {}
    for a in atomos:
        por_tipo.setdefault(a["tipo"], set()).add(resn.get(a["clave"]))
    return {t: next(iter(n)) for t, n in por_tipo.items() if len(n) == 1 and None not in n}


def r0_raros(texto, elementos, residuos=None):
    """Los enlaces metal-dador de la sección BOND de un frcmod de MCPB.py con un r0 a más de su.TOLERANCIA_METAL de la
    distancia típica (su.distancia_rara): el modelo enlazado mantiene esa distancia (la del cristal con mcpb_opt =
    hydrogens). elementos: {tipo de Amber: elemento} de los átomos del sitio. residuos: {tipo: nombre del residuo}
    de los dadores (residuos_tipos), para la típica que depende del residuo, la misma que usan el review y metals.py
    (sin él, un Cu-S de Met a 2,55 Å que el review daba por bueno salía aquí a 0,35 Å de los 2,20 de una Cys).
    [{"enlace", "metal", "dador", "r0", "tipica"}]"""
    residuos = residuos or {}
    res, dentro = [], False
    for ln in texto.split("\n"):
        if ln.startswith(("MASS", "ANGL", "DIHE", "IMPR", "NONB")):
            dentro = False
        if ln.startswith("BOND"):
            dentro = True
            continue
        if not dentro or len(ln) < 6 or ln[2] != "-":
            continue
        a, b = ln[0:2].strip(), ln[3:5].strip()
        try:
            r0 = float(ln[5:].split()[1])
        except (ValueError, IndexError):
            continue
        ea, eb = (elementos.get(a) or "").upper(), (elementos.get(b) or "").upper()
        if (ea in su.ELEMENTOS_METAL) == (eb in su.ELEMENTOS_METAL):  # ni metal-dador (C-N) ni metal-metal
            continue
        metal, dador = (ea, eb) if ea in su.ELEMENTOS_METAL else (eb, ea)
        tipica = su.distancia_rara(metal, dador, r0, residuos.get(b if ea in su.ELEMENTOS_METAL else a))
        if tipica is not None:
            res.append({"enlace": f"{a}-{b}", "metal": metal, "dador": dador, "r0": r0, "tipica": tipica})
    return res


def libres_relax(grupo):
    """Las claves de lo que se mueve al relajar un sitio: los residuos de proteína que unen sus metales, los ligandos
    con alguna distancia al metal rara, los iones sueltos y los clusters cuyo núcleo no es normal"""
    libres = set()
    for t in grupo["sitios"]:
        raras = {clave for _, clave, _, _, _, _ in t["raras"]}
        for _, clave, _, _, _, tipo in t["enlaces"]:
            if tipo == "proteina" or (tipo != "agua" and clave in raras):
                libres.add(clave)
        if t["tipo"] != "cluster" or not nucleo_normal(t):
            libres.add(t["clave"])
    return libres


def carga_multiplicidad(ruta_com):
    """(carga, multiplicidad) de una entrada de Gaussian (la línea tras el título)"""
    with open(ruta_com) as f:
        lineas = f.read().splitlines()
    blancos = 0
    for linea in lineas:
        if not linea.strip():
            blancos += 1
            continue
        if blancos == 2 and re.fullmatch(r"\s*-?\d+\s+\d+\s*", linea):
            q, m = linea.split()
            return int(q), int(m)
    raise ValueError(f"{ruta_com}: no charge and multiplicity line")


def leer_modelo(ruta):
    """Los átomos de un modelo de MCPB.py (<sitio>_large.pdb): [(serial, nombre, resn, resi, [x, y, z])]"""
    res = []
    with open(ruta) as f:
        for ln in f:
            if ln.startswith(("ATOM", "HETATM")):
                res.append((int(ln[6:11]), ln[12:16].strip(), ln[17:20].strip(), int(ln[22:26]),
                            [float(ln[30:38]), float(ln[38:46]), float(ln[46:54])]))
    return res


def relajadas(sitio_json):
    """{(clave, nombre): [x, y, z]} de los átomos pesados que movió el relax de un sitio (site.json), o {}"""
    r = (sitio_json or {}).get("relax") or {}
    return {(clave, nombre): xyz for clave, atomos in (r.get("coordenadas") or {}).items()
            for nombre, xyz in atomos.items()}


# ------------------------------------------------------------------------------------------------ prep
def leer_pdb_tleap(ruta):
    """Residuos de un PDB de tleap (savepdb): [{"n", "resn", "atomos": [(nombre, x, y, z, elemento)]}] en orden. n,
    su número de orden desde 1 (el del top: tleap los numera así) y un residuo, las líneas seguidas con la misma
    clave de texto (utils.residuos_pdb). Antes, por int(linea[22:26]): pasado el 9999 tleap escribe el número en
    cinco columnas y se leía otro, y dos residuos seguidos con el mismo número se juntaban"""
    with open(ruta) as f:
        grupos = residuos_pdb(f)
    res = []
    for n, (_, lineas) in enumerate(grupos, start=1):
        atomos = []
        for linea in lineas:
            nombre = linea[12:16].strip()
            el = linea[76:78].strip().upper() or re.sub(r"[^A-Za-z]", "", nombre)[:1].upper()
            atomos.append((nombre, float(linea[30:38]), float(linea[38:46]), float(linea[46:54]), el))
        res.append({"n": n, "resn": lineas[0][17:21].strip(), "atomos": atomos})
    return res


def linea_mcpb(serial, nombre, resn, resi, x, y, z, el):
    """Línea ATOM/HETATM con las columnas que lee MCPB.py (pymsmt.mol.pdbio)"""
    nombre = nombre if len(nombre) == 4 else f" {nombre:<3}"
    return (f"{'ATOM  '}{serial:>5} {nombre}{' '}{resn:>3} A{resi:>4}    {x:8.3f}{y:8.3f}{z:8.3f}"
            f"{1.0:6.2f}{0.0:6.2f}          {el:>2}\n")


def renombres_mcpb(nombres):
    """MCPB.py toma por aminoácido (C-terminal con OXT, o uno más) cualquier residuo con N, CA, C y O, y la SAM los
    tiene: {nombre: otro} para esos átomos de un ligando (mismo elemento, la primera letra), o {} si no hace falta"""
    nombres = set(nombres)
    if not {"N", "CA", "C", "O"} <= nombres:
        return {}
    res = {}
    for n in ("N", "CA", "C", "O", "OXT"):
        if n in nombres:
            nuevo = next(f"{n[0]}{x}{k}" for k in range(1, 100) for x in ("Q",) if f"{n[0]}{x}{k}" not in nombres)
            nombres.add(nuevo)
            res[n] = nuevo
    return res


def renombrar_mol2(ruta, mapa):
    """Los nombres de átomo de un mol2 (la copia para MCPB.py) según mapa"""
    if not mapa:
        return
    with open(ruta) as f:
        lineas = f.readlines()
    dentro = False
    for i, linea in enumerate(lineas):
        if linea.startswith("@<TRIPOS>"):
            dentro = linea.startswith("@<TRIPOS>ATOM")
            continue
        partes = linea.split()
        if dentro and len(partes) >= 9 and partes[1] in mapa:
            lineas[i] = re.sub(r"^(\s*\d+\s+)\S+", lambda m: m.group(1) + mapa[partes[1]], linea)
    with open(ruta, "w") as f:
        f.writelines(lineas)


def pdb_mcpb(soluto, numeracion, grupo, otros_metales, salida, renombres=None):
    """
    El PDB que lee MCPB.py: el soluto de tleap (con H), sin aguas ni los metales de fuera del sitio (otros_metales:
    sus claves), con cada cluster del sitio partido (un residuo FE por Fe, átomo FE, y los S2- en un residuo con el
    nombre del cluster) y cada ion como residuo y átomo con su elemento (ZN/ZN). Átomos y residuos numerados de 1 en
    adelante. renombres = {resn: {nombre: otro}} (renombres_mcpb). -> {"atomos": {serial: [clave, nombre en el
    sistema]}, "metales": [serial]}
    """
    claves = {n: clave for n, clave, _ in numeracion}
    del_sitio = {t["clave"]: t for t in grupo["sitios"]}
    mapa, metales, lineas = {}, [], []
    serial, resi = 0, 0

    def poner(nombre, resn, x, y, z, el, clave, nombre_sistema):
        nonlocal serial
        serial += 1
        lineas.append(linea_mcpb(serial, nombre, resn, resi, x, y, z, el))
        mapa[serial] = [clave, nombre_sistema]

    for r in leer_pdb_tleap(soluto):
        clave = claves.get(r["n"])
        if r["resn"] in ("WAT", "HOH") or (clave in otros_metales and clave not in del_sitio):
            continue
        if clave in del_sitio:  # con los átomos del PDB (los metales no los mueve tleap) y sus elementos
            t = del_sitio[clave]
            atomos = [(a["nombre"], a["x"], a["y"], a["z"], a["elemento"].upper()) for a in t["residuo"]["atomos"]]
            if t["tipo"] == "cluster":
                for nombre, x, y, z, el in atomos:
                    if el == "FE":
                        resi += 1
                        poner("FE", "FE", x, y, z, "FE", clave, nombre)
                        metales.append(serial)
                resi += 1
                for nombre, x, y, z, el in atomos:
                    if el == "S":
                        poner(nombre, nombre_cluster_s(t["resn"]), x, y, z, "S", clave, nombre)
            else:
                nombre, x, y, z, el = atomos[0]
                resi += 1
                poner(el, el, x, y, z, el, clave, r["atomos"][0][0])
                metales.append(serial)
            lineas.append("TER\n")
            continue
        resi += 1
        mapa_r = (renombres or {}).get(r["resn"], {})
        for nombre, x, y, z, el in r["atomos"]:
            poner(mapa_r.get(nombre, nombre), r["resn"][:3], x, y, z, el, clave, nombre)
    lineas.append("END\n")
    with open(salida, "w") as f:
        f.writelines(lineas)
    return {"atomos": mapa, "metales": metales}


def mol2_atomos(ruta, resn, atomos):
    """mol2 de un residuo sin enlaces (iones, los S2- de un cluster): atomos = [(nombre, tipo, carga, x, y, z)]"""
    lin = ["@<TRIPOS>MOLECULE", resn, f"{len(atomos):5d}{0:6d}{1:6d}{0:6d}{0:6d}", "SMALL", "USER_CHARGES", "", "",
           "@<TRIPOS>ATOM"]
    for i, (nombre, tipo, carga, x, y, z) in enumerate(atomos, start=1):
        lin.append(f"{i:7d} {nombre:<4}    {x:10.4f}{y:10.4f}{z:10.4f} {tipo:<4} {1:6d} {resn:<4} {carga:12.6f}")
    lin += ["@<TRIPOS>BOND", "@<TRIPOS>SUBSTRUCTURE",
            f"     1 {resn}          1 TEMP              0 ****  ****    0 ROOT", ""]
    with open(ruta, "w") as f:
        f.write("\n".join(lin))


# MCPB.py con el numpy de AmberTools 26 (2.5): numpy.linalg.eig devuelve complejos aunque la parte imaginaria sea
# 0 (matriz simétrica) y el paso 2 (Seminario) se para en round(). Se corre con su Python y eig devolviendo la parte
# real cuando la imaginaria es despreciable (lo que hacía numpy 1.x)
PARCHE_EIG = """
import sys, runpy, numpy, numpy.linalg as L
_eig, _eigvals = L.eig, L.eigvals
def _real(w):
    return w.real if numpy.iscomplexobj(w) and numpy.allclose(w.imag, 0, atol=1e-8 * (abs(w).max() + 1)) else w
def eig(a):
    w, v = _eig(a)
    w2 = _real(w)
    return (w2, v.real) if w2 is not w else (w, v)
def eigvals(a):
    return _real(_eigvals(a))
L.eig, L.eigvals = eig, eigvals
sys.argv[0] = MCPB
runpy.run_path(MCPB, run_name="__main__")
"""


def orden_mcpb(mcpb, *argumentos):
    """La orden para correr MCPB.py (ruta, la del PATH) con PARCHE_EIG y su propio Python (el de su primera línea)"""
    with open(mcpb) as f:
        primera = f.readline().strip()
    python = primera[2:].split()[0] if primera.startswith("#!") and "env" not in primera else "python"
    return [python, "-c", f"MCPB = {mcpb!r}\n" + PARCHE_EIG] + list(argumentos)


def entrada_mcpb(ruta, nombre, pdb, metales, ion_mol2, naa_mol2, frcmods, g, multiplicidad):
    """mcpb.in (MCPB.py -i): el modelo grande sin optimizar (large_opt 0), la multiplicidad de los dos modelos"""
    gaff = {"gaff2": 2, "gaff": 1}.get(g.get("gaff"), 0)
    lin = [f"original_pdb {pdb}", f"group_name {nombre}", f"cut_off {su.CORTE_METAL:g}",
           "ion_ids " + " ".join(str(i) for i in metales), "ion_mol2files " + " ".join(ion_mol2)]
    if naa_mol2:
        lin.append("naa_mol2files " + " ".join(naa_mol2))
    if frcmods:
        lin.append("frcmod_files " + " ".join(frcmods))
    # MCPB.py no conoce SPC/Eb (pymsmtError al leer mcpb.in): sus iones son los de SPC/E (leaprc.water.spceb carga
    # los de SPC/E), y el agua solo elige los Lennard-Jones del metal
    agua = {"spceb": "spce"}.get(g["water"], g["water"])
    lin += [f"force_field {g['force_field']}", f"water_model {agua}", f"gaff {gaff}", "software_version g16",
            "large_opt 0", f"smmodel_spin {multiplicidad}", f"lgmodel_spin {multiplicidad}",
            f"xstru {xstru(g.get('mcpb_opt', 'hydrogens'))}", ""]
    with open(ruta, "w") as f:
        f.write("\n".join(lin))


def xstru(mcpb_opt):
    """xstru de mcpb.in: 1 (los valores de equilibrio de los enlaces y ángulos del metal, de la estructura del modelo
    pequeño; las constantes, de la Hessiana) con mcpb_opt = all, que optimiza el modelo entero: así las constantes
    salen de un mínimo y el sitio no se aparta de la estructura (sin él, en alto espín los Fe-Fe de un cluster quedaban
    0,1-0,2 Å más largos). Con hydrogens los pesados ya están donde la estructura: 0, como hace MCPB.py"""
    return 1 if mcpb_opt == "all" else 0


def poner_xstru(ruta, valor):
    """mcpb.in con la línea xstru (la cambia o la añade): el finish la pone según la receta, también en un work/ de
    antes"""
    with open(ruta) as f:
        lineas = [ln for ln in f.read().splitlines() if not ln.split()[:1] == ["xstru"]]
    while lineas and not lineas[-1].strip():
        lineas.pop()
    with open(ruta, "w") as f:
        f.write("\n".join(lineas + [f"xstru {valor}", ""]))


def electrones(salida_mcpb):
    """(electrones del modelo pequeño, del grande) que dice MCPB.py -s 1"""
    peq = re.findall(r"Totally there are (\d+) electrons in the small model", salida_mcpb)
    gra = re.findall(r"Totally there are (\d+) electrons in the large model", salida_mcpb)
    return (int(peq[-1]) if peq else None, int(gra[-1]) if gra else None)


def editar_gaussian(ruta, ruta_nueva=None, congelar=False, frecuencias=False, abierta=False):
    """
    Cambia una entrada de Gaussian de MCPB.py: congelar = los átomos que no son H con la marca -1 (optimización de
    los H, el resto como en el cristal); frecuencias = Freq en vez de Opt=CalcAll (Hessiana en esa geometría, sin
    volver a optimizar); abierta = SCF para capa abierta. %Mem y %NProcShared se ponen al correr (recursos)
    """
    with open(ruta) as f:
        lineas = f.read().splitlines()
    res, en_ruta, en_geom, blancos, de_ruta = [], False, False, 0, []
    for linea in lineas:
        if linea.startswith("#"):
            en_ruta = True
        if en_ruta and not linea.strip():
            en_ruta = False
            if abierta and "scf" not in " ".join(de_ruta).lower():
                res.append(SCF_ABIERTA)  # en su línea (la primera de MCPB.py ya es larga)
            blancos += 1
            res.append(linea)
            continue
        if en_ruta:
            if frecuencias:
                linea = linea.replace("Opt=CalcAll", "Freq")
            de_ruta.append(linea)
            res.append(linea)
            continue
        if not linea.strip():
            blancos += 1
            en_geom = False
            res.append(linea)
            continue
        # tras la ruta: título, en blanco, "carga multiplicidad", átomos
        if blancos == 2 and re.fullmatch(r"\s*-?\d+\s+\d+\s*", linea):
            en_geom = True
            res.append(linea)
            continue
        if en_geom and congelar:
            partes = linea.split()
            if len(partes) == 4 and partes[0] not in ("H", "h"):
                linea = f"{partes[0]:<3} -1 {float(partes[1]):12.6f} {float(partes[2]):12.6f} {float(partes[3]):12.6f}"
            elif len(partes) == 4:
                linea = f"{partes[0]:<3}  0 {float(partes[1]):12.6f} {float(partes[2]):12.6f} {float(partes[3]):12.6f}"
        res.append(linea)
    with open(ruta_nueva or ruta, "w") as f:
        f.write("\n".join(res) + "\n")


def recursos_gaussian(ruta, cpus, mem_gb):
    """%NProcShared y %Mem de la entrada (los del job de Gaussian)"""
    with open(ruta) as f:
        texto = f.read()
    texto = re.sub(r"(?im)^%nprocshared=.*$", f"%NProcShared={cpus}", texto)
    texto = re.sub(r"(?im)^%mem=.*$", f"%Mem={mem_gb}GB", texto)
    with open(ruta, "w") as f:
        f.write(texto)


# ------------------------------------------------------------------------------------------------ seguir
# Un Gaussian que no acaba en el día de la partición (TIMEOUT) no se pierde: al volver a enviar, lo que ya acabó no
# se repite y una optimización sigue desde la última geometría de su .log. Lo usan el job (parametros_metal.gaussian)
# y el portal (pasos_hechos: qué jobs del sitio no hace falta volver a enviar)
ENTRADAS_PASO = {"small": ("small_opt", "small_fc"), "large": ("large_mk",)}


def entradas_gaussian(nombre, paso=None):
    """Las entradas de Gaussian de MCPB.py de un paso (small / large) o de los dos, en orden"""
    pasos = [paso] if paso else ["small", "large"]
    return [f"{nombre}_{x}.com" for p in pasos for x in ENTRADAS_PASO[p]]


def termino_bien(ruta_log):
    """True si el .log de Gaussian acaba con Normal termination"""
    try:
        with open(ruta_log, "rb") as f:
            f.seek(0, os.SEEK_END)
            f.seek(max(0, f.tell() - 2000))
            return b"Normal termination" in f.read()
    except OSError:
        return False


def ruta_gaussian(ruta_entrada):
    """Las líneas de la ruta (#...) de una entrada de Gaussian, juntas"""
    with open(ruta_entrada) as f:
        lineas = f.read().splitlines()
    res, dentro = [], False
    for linea in lineas:
        if linea.startswith("#"):
            dentro = True
        if dentro:
            if not linea.strip():
                break
            res.append(linea.strip())
    return " ".join(res)


def chk_de(ruta_entrada):
    """El %Chk de una entrada (relativo a su carpeta) o None"""
    with open(ruta_entrada) as f:
        for linea in f:
            if linea.lower().startswith("%chk="):
                return linea.split("=", 1)[1].strip()
    return None


def partes_gaussian(lineas):
    """Dónde está cada parte de una entrada de Gaussian con la geometría escrita (link0, la ruta hasta una línea en
    blanco, el título, la carga y la multiplicidad, los átomos hasta una línea en blanco): (primera línea de la ruta,
    la línea en blanco tras ella, la línea de carga y multiplicidad, la línea en blanco tras los átomos) o None"""
    i_ruta = next((k for k, ln in enumerate(lineas) if ln.startswith("#")), None)
    if i_ruta is None:
        return None
    k = i_ruta
    while k < len(lineas) and lineas[k].strip():
        k += 1
    fin_ruta = k
    k += 1
    while k < len(lineas) and lineas[k].strip():
        k += 1
    i_carga = k + 1
    fin = i_carga + 1
    while fin < len(lineas) and lineas[fin].strip():
        fin += 1
    return i_ruta, fin_ruta, i_carga, fin


def lineas_ruta(ruta, ancho=72):
    """Una ruta de Gaussian en líneas de hasta `ancho` caracteres (Gaussian junta las líneas hasta la línea en blanco;
    así ninguna se hace más larga que las de MCPB.py)"""
    return textwrap.wrap(ruta, ancho, break_long_words=False, break_on_hyphens=False)


RE_OPT = re.compile(r"(?i)(?<![\w/=])opt(?:=(\([^)]*\)|[^\s(]+))?(?=\s|$)")
RE_GEOM_CHK = re.compile(r"(?i)\bgeom=\(?[^\s)]*(allcheck|check)[^\s)]*\)?")


def lee_chk(ruta):
    """True si la entrada toma la geometría del .chk (Geom=Check / AllCheckpoint)"""
    return bool(RE_GEOM_CHK.search(ruta))


def opciones_opt(ruta):
    """Las opciones de Opt de una ruta ([] si es Opt sin más), o None si no es una optimización"""
    m = RE_OPT.search(ruta)
    if not m:
        return None
    return [x.strip() for x in (m.group(1) or "").strip("()").split(",") if x.strip()]


def metodo_scf(ruta_log):
    """El método del último "SCF Done:  E(RB3LYP) = ..." de un .log de Gaussian (RB3LYP, UB3LYP, RHF...) o None"""
    try:
        with open(ruta_log, errors="replace") as f:
            metodos = re.findall(r"SCF Done:\s+E\(([^)]+)\)", f.read())
    except OSError:
        return None
    return metodos[-1] if metodos else None


def pasos_opt(ruta_log):
    """El último 'Step number N' de un .log de Gaussian (0 si la optimización no hizo ninguno)"""
    try:
        with open(ruta_log, errors="replace") as f:
            pasos = re.findall(r"Step number\s+(\d+)", f.read())
    except OSError:
        return 0
    return int(pasos[-1]) if pasos else 0


def apartar_log(ruta_log):
    """<x>.log -> <x>_try<N>.log (el primer N libre): el intento anterior no se pierde. -> la ruta nueva"""
    base = ruta_log[:-len(".log")]
    n = 1
    while os.path.exists(f"{base}_try{n}.log"):
        n += 1
    os.rename(ruta_log, f"{base}_try{n}.log")
    return f"{base}_try{n}.log"


def pasos_agotados(ruta_log):
    """El máximo de pasos de una optimización que se paró por haberlos hecho todos ("Number of steps exceeded"), o
    None si no se paró por eso"""
    try:
        with open(ruta_log, errors="replace") as f:
            texto = f.read()
    except OSError:
        return None
    if "Number of steps exceeded" not in texto:
        return None
    maximos = re.findall(r"out of a maximum of\s+(\d+)", texto)
    return int(maximos[-1]) if maximos else pasos_opt(ruta_log)


def ultima_geometria(ruta_log):
    """Las coordenadas (Å) del último bloque "Input orientation" completo de un .log de Gaussian (o del último
    "Standard orientation" si no hay ninguno): [(x, y, z)] en el orden de la entrada, o None"""
    try:
        with open(ruta_log, errors="replace") as f:
            texto = f.read()
    except OSError:
        return None
    for cabecera in ("Input orientation:", "Standard orientation:"):
        i = texto.rfind(cabecera)
        while i >= 0:
            coords = []
            for ln in texto[i:].splitlines()[5:]:  # cabecera, raya, dos líneas de títulos y raya
                if ln.strip().startswith("---"):
                    break
                try:
                    coords.append(tuple(float(x) for x in ln.split()[-3:]))
                except ValueError:
                    coords = []
                    break
            else:
                coords = []  # cortado antes de la raya del final
            if coords:
                return coords
            i = texto.rfind(cabecera, 0, i)
    return None


def entrada_reinicio(ruta_entrada, log_antes):
    """
    Si la entrada es una optimización y el intento anterior (log_antes) hizo algún paso, escribe <x>_restart<ext>: la
    misma entrada (ruta, átomos congelados con -1, lo que va detrás) con la última geometría de ese log, una
    optimización nueva desde ahí. No con Opt=Restart: en el cluster, g16 B.01 perdía los átomos congelados (con los
    pesados congelados, un C-C pasó de 1,65 a 0,97 Å) y con solo "#P Opt=(Restart)" calculaba con RHF/STO-3G. Si se
    paró por haber hecho todos sus pasos, con un MaxCycles mayor. -> (ruta, paso) o None (empezar de nuevo)
    """
    ruta = ruta_gaussian(ruta_entrada)
    opciones = opciones_opt(ruta)
    paso = pasos_opt(log_antes)
    geometria = ultima_geometria(log_antes)
    if opciones is None or not paso or not geometria:
        return None
    with open(ruta_entrada) as f:
        lineas = f.read().splitlines()
    partes = partes_gaussian(lineas)
    if partes is None:
        return None
    i_ruta, fin_ruta, i_carga, fin = partes
    inicio = i_carga + 1
    atomos = lineas[inicio:fin]
    if len(atomos) != len(geometria) or any(len(ln.split()) < 4 for ln in atomos):
        return None
    nuevas = [" ".join(ln.split()[:-3]) + "".join(f" {v:14.8f}" for v in xyz) for ln, xyz in zip(atomos, geometria)]
    maximo = pasos_agotados(log_antes)
    if maximo:
        opciones = [o for o in opciones if not o.lower().startswith("maxcyc")] \
            + [f"MaxCycles={max(2 * maximo, maximo + 50)}"]
        ruta = RE_OPT.sub(lambda m: f"Opt=({','.join(opciones)})", ruta, count=1)
    base, ext = os.path.splitext(ruta_entrada)
    nueva = f"{base}_restart{ext}"
    with open(nueva, "w") as f:
        f.write("\n".join(lineas[:i_ruta] + lineas_ruta(ruta) + lineas[fin_ruta:inicio] + nuevas + lineas[fin:]) + "\n")
    return nueva, paso


# ------------------------------------------------------------------------------------------------ frecuencias
def congelados_gaussian(ruta_entrada):
    """Los átomos (desde 0) con la marca -1 (congelados) de una entrada de Gaussian con la geometría escrita"""
    with open(ruta_entrada) as f:
        lineas = f.read().splitlines()
    partes = partes_gaussian(lineas)
    if partes is None or lee_chk(ruta_gaussian(ruta_entrada)):
        return []
    _, _, i_carga, fin = partes
    return [k for k, ln in enumerate(lineas[i_carga + 1:fin]) if len(ln.split()) >= 5 and ln.split()[1] == "-1"]


def fc_con_congelados(trabajo, nombre):
    """True si las frecuencias del modelo pequeño (<n>_small_fc.com) toman del .chk la geometría de una optimización
    con átomos congelados (y con ella los congelados: frecuencias_sin_congelar)"""
    try:
        return lee_chk(ruta_gaussian(os.path.join(trabajo, f"{nombre}_small_fc.com"))) \
            and bool(congelados_gaussian(os.path.join(trabajo, f"{nombre}_small_opt.com")))
    except OSError:
        return False


TITULO_MIXTO = "small model frequencies at the geometry optimized with ORCA (qm = mixed), no atom frozen"


def frecuencias_mixto_hecho(trabajo, nombre):
    """True si <n>_small_fc.com ya es la de qm = mixed (frecuencias_en con mixto)"""
    try:
        with open(os.path.join(trabajo, f"{nombre}_small_fc.com")) as f:
            return TITULO_MIXTO in f.read()
    except OSError:
        return False


def frecuencias_en(trabajo, nombre, geometria, titulo, mixto=False):
    """
    Reescribe <n>_small_fc.com con esa geometría (Å, en el orden de los átomos de <n>_small_opt.com) escrita y sin
    marcas de congelados, la carga y la multiplicidad de la optimización y la ruta de MCPB.py sin Geom=AllCheckpoint.
    mixto (qm = mixed: la optimización la hizo ORCA y no hay .chk): Freq también donde MCPB.py pone Opt=CalcAll
    (mcpb_opt = all: la geometría ya es un mínimo, el de ORCA), sin Guess=Read y con 5D (las d esféricas de ORCA: la
    misma base). Un <n>_small_fc.log que hubiera es de las frecuencias de antes: se aparta (<x>_try<N>.log).
    -> el .log apartado o None. ValueError si la geometría no tiene los átomos del modelo pequeño
    """
    fc = os.path.join(trabajo, f"{nombre}_small_fc.com")
    with open(os.path.join(trabajo, f"{nombre}_small_opt.com")) as f:
        lo = f.read().splitlines()
    _, _, i_carga, fin = partes_gaussian(lo)
    atomos = lo[i_carga + 1:fin]
    if not geometria or len(geometria) != len(atomos):
        raise ValueError(f"the geometry for {nombre}_small_fc.com has {len(geometria or [])} atoms, the small model "
                         f"{len(atomos)}")
    with open(fc) as f:
        lf = f.read().splitlines()
    i_ruta = next(k for k, ln in enumerate(lf) if ln.startswith("#"))
    k = i_ruta
    while k < len(lf) and lf[k].strip():
        k += 1
    ruta = [RE_GEOM_CHK.sub("", ln) for ln in lf[i_ruta:k]]
    if mixto:
        ruta = [re.sub(r"(?i)\bguess=\(?read\)?", "", re.sub(r"(?i)\bopt=\(?calcall[^\s)]*\)?", "Freq", ln))
                for ln in ruta]
        if not re.search(r"(?i)\b5d\b", " ".join(ruta)):
            ruta.append("5D")
    ruta = [re.sub(r"\s{2,}", " ", ln).rstrip() for ln in ruta]
    nuevas = [f"{ln.split()[0]:<3}" + "".join(f" {v:14.8f}" for v in xyz) for ln, xyz in zip(atomos, geometria)]
    with open(fc, "w") as f:
        f.write("\n".join(lf[:i_ruta] + [ln for ln in ruta if ln.strip()]
                          + ["", titulo, "", lo[i_carga].strip()] + nuevas + ["", ""]) + "\n")
    log_fc = fc[:-len(".com")] + ".log"
    return apartar_log(log_fc) if os.path.exists(log_fc) else None


def frecuencias_sin_congelar(trabajo, nombre):
    """
    Con mcpb_opt = hydrogens la optimización del modelo pequeño lleva congelado (-1) todo lo que no es H, y las
    frecuencias de MCPB.py toman la geometría del .chk (Geom=AllCheckpoint) con sus congelados: g16 los deja fuera de
    la Hessiana y MCPB.py -s 2 daba 0 en todas las constantes del metal (1CA2 con g16 B.01 en el cluster: los tres
    enlaces Zn-N y sus nueve ángulos, con dos "divide by zero" de numpy y nada más). Reescribe <n>_small_fc.com con la
    geometría final de la optimización (su último Input orientation) escrita y sin marcas, la carga y la multiplicidad
    de la optimización y la ruta de MCPB.py sin Geom=AllCheckpoint (Guess=Read: los orbitales, del .chk). Un
    <n>_small_fc.log que hubiera es de las frecuencias de antes: se aparta (<x>_try<N>.log).
    -> None si no hacía falta, o (True, el .log apartado o None). ValueError si el .log de la optimización no tiene
    la geometría
    """
    if not fc_con_congelados(trabajo, nombre):
        return None
    log_opt = os.path.join(trabajo, f"{nombre}_small_opt.log")
    geometria = ultima_geometria(log_opt)
    if not geometria:
        raise ValueError(f"work/{os.path.basename(log_opt)} has no geometry of the small model")
    return True, frecuencias_en(trabajo, nombre, geometria,
                                "small model frequencies at its optimized geometry, no atom frozen")


def hessiana_nula(ruta_fchk):
    """
    Los átomos (desde 0) cuyas filas de la Hessiana de un .fchk ("Cartesian Force Constants", el triángulo inferior
    por filas) son todas 0, y cuántos átomos tiene: ([i], n). MCPB.py -s 2 saca de ahí las constantes de Seminario, y
    con un átomo fuera de la Hessiana las suyas salen 0 sin que lo diga. ([], 0) si no lo puede leer
    """
    try:
        with open(ruta_fchk, errors="replace") as f:
            lineas = f.read().splitlines()
    except OSError:
        return [], 0

    def bloque(titulo):
        for k, ln in enumerate(lineas):
            if ln.startswith(titulo) and "N=" in ln:
                n, valores, j = int(ln.split("N=")[1]), [], k + 1
                while len(valores) < n and j < len(lineas):
                    valores.extend(lineas[j].split())
                    j += 1
                return [float(x) for x in valores[:n]]
        return []
    n = len(bloque("Current cartesian coordinates")) // 3
    fc = bloque("Cartesian Force Constants")
    if not n or len(fc) != 3 * n * (3 * n + 1) // 2:
        return [], 0
    maximo, k = [0.0] * (3 * n), 0
    for i in range(3 * n):
        for j in range(i + 1):
            v = abs(fc[k])
            k += 1
            maximo[i] = max(maximo[i], v)
            maximo[j] = max(maximo[j], v)
    return [a for a in range(n) if max(maximo[3 * a:3 * a + 3]) < 1e-10], n


def pasos_hechos(pl, carpeta, rehaciendo=()):
    """
    Lo que se puede aprovechar del work/ de un sitio por hacer (un intento anterior que no acabó, p.ej. un TIMEOUT de
    Gaussian): {"prep", "small", "large"}. Nada si el prep.json es de otra receta, de otros parámetros de sus ligandos
    o falta alguna entrada de Gaussian
    """
    trabajo = os.path.join(pl["carpeta"], "work")
    try:
        with open(os.path.join(trabajo, FICHERO_PREP)) as f:
            prep = json.load(f)
    except (OSError, ValueError):
        return set()
    # solo las frecuencias (hessiana): el prep y el modelo grande valen, el pequeño se mira abajo. Los ángulos
    # (angulos) y los valores de equilibrio (equilibrio, xstru) son del finish: lo de work/ vale entero
    if [k for k in misma_receta(prep.get("receta"), pl["receta"]) if k not in ("hessiana", "angulos", "equilibrio")]:
        return set()
    for resn, x in (prep.get("ligandos_sha") or {}).items():
        ruta = os.path.join(carpeta, x["ruta"])
        if resn in rehaciendo or not os.path.isfile(ruta) or sha256(ruta) != x["sha256"]:
            return set()
    nombre = pl["grupo"]["nombre"]
    if not all(os.path.isfile(os.path.join(trabajo, e)) for e in entradas_gaussian(nombre)):
        return set()
    res = {"prep"}
    qm = pl["receta"].get("qm")
    for paso in ("small", "large"):
        bien = True
        for e in entradas_gaussian(nombre, paso):
            if programa_de(qm, e) == "orca":  # las salidas de ORCA, y lo que el puente escribe (el .log del ESP)
                bien = bien and puente_orca.hecho(salida_orca(trabajo, e), e.endswith("_opt.com")) \
                    and (paso != "large" or os.path.isfile(os.path.join(trabajo, f"{nombre}_large_mk.log")))
            else:
                bien = bien and termino_bien(os.path.join(trabajo, e[:-len(".com")] + ".log"))
        if paso == "small":  # el .fchk, y de unas frecuencias con todos los átomos libres
            bien = bien and os.path.isfile(os.path.join(trabajo, f"{nombre}_small_opt.fchk")) \
                and (qm != "gaussian" or not fc_con_congelados(trabajo, nombre)) \
                and (qm != "mixed" or frecuencias_mixto_hecho(trabajo, nombre))
        if bien:
            res.add(paso)
    return res


def a_medias(pl):
    """Las optimizaciones de Gaussian del sitio que un intento anterior dejó a medias: [(entrada, último paso, su
    máximo de pasos si se paró por hacerlos todos o None)]"""
    trabajo = os.path.join(pl["carpeta"], "work")
    res = []
    for e in entradas_gaussian(pl["grupo"]["nombre"]):
        if programa_de((pl.get("receta") or {}).get("qm"), e) == "orca":
            out = salida_orca(trabajo, e)
            if os.path.isfile(out) and not puente_orca.hecho(out, True) and puente_orca.ciclos(out):
                res.append((e, puente_orca.ciclos(out), puente_orca.agotados(out)))
            continue
        log = os.path.join(trabajo, e[:-len(".com")] + ".log")
        if os.path.isfile(log) and not termino_bien(log) and pasos_opt(log):
            res.append((e, pasos_opt(log), pasos_agotados(log)))
    return res


# ------------------------------------------------------------------------------------------------ finish
RE_NUMERO = re.compile(r"(?<![\w.])-?\d+(?:\.\d*)?(?:[eE][-+]?\d+)?")  # no el 64 de np.float64(...)


def constantes_cero(ruta_log):
    """
    Los tipos de enlace y de ángulo a los que MCPB.py -s 2 (mcpb_2.log) dejó la constante de fuerza en 0: la media de
    Seminario salió negativa ("treat is as 0"), no hay ninguno de ese tipo en el modelo pequeño ("treat it as 0") o
    todas salieron 0 sin más (la Hessiana es 0 entre esos átomos: con los congelados en las frecuencias, y MCPB.py
    solo da un "divide by zero" de numpy). Las constantes van como [89.6] o, con numpy 2, [np.float64(89.6)].
    -> [{"tipo": "bond"|"angle", "nombre": "Y1-M1-Y2", "motivo": "negative"|"missing"|"zero", "valores": [...]}]
    """
    try:
        with open(ruta_log, errors="replace") as f:
            lineas = f.read().splitlines()
    except OSError:
        return []
    bloques, actual = [], None
    for ln in lineas:
        m = re.match(r"\s*For (bond|angle)type: (\S+?)\.\s", ln)
        if m:
            actual = {"tipo": m.group(1), "nombre": m.group(2), "valores": [], "motivo": None}
            bloques.append(actual)
        elif actual and "force constant(s) is(are):" in ln:
            actual["valores"] = [float(x) for x in RE_NUMERO.findall(ln.split(":", 1)[1])]
        elif actual and re.search(r"treat (is|it) as 0", ln):
            actual["motivo"] = "negative" if "negative" in ln else "missing"
    for b in bloques:
        if not b["motivo"] and b["valores"] and all(v == 0 for v in b["valores"]):
            b["motivo"] = "zero"
    return [b for b in bloques if b["motivo"]]


# Las constantes de los ángulos del método empírico de MCPB.py (-s 2e: Yu, Li y Merz, JCTC 2018, 14, 242, escrito
# para el Zn, fcfit_ep_angle de pymsmt), en kcal/mol/rad²: el metal en el vértice 35 y, con el metal en un extremo,
# por el elemento del vértice. Con mcpb_opt = hydrogens la Hessiana del modelo pequeño no es la de un mínimo (en 3CB8,
# 15 frecuencias imaginarias) y la media de Seminario de algunos ángulos sale negativa: MCPB.py los deja en 0 y en la
# dinámica nada los sujeta. En el [4Fe-4S] de 3CB8 (ronda 4 del cluster, 25/10/2026: 10 ángulos a 0 con Gaussian y 9
# con ORCA, sobre todo Fe-S-Fe) los Fe-Fe del cubo, excluidos entre sí como 1-3, se juntaban ya en la minimización
# (FE1-FE3 de 2,70 a 1,70 Å) y en la dinámica hasta 0,12 Å, con los 12 Fe-S en su sitio
EMPIRICO_VERTICE_METAL = 35.0
EMPIRICO_POR_VERTICE = {"S": 70.0, "N": 50.0, "O": 50.0}
MODOS_ANGULOS = ("negative", "floor")  # mcpb_angles: solo los de media negativa, o también los que quedan por debajo


def angulo_empirico(elementos):
    """La constante del método empírico de MCPB.py para un ángulo de elementos (a, vértice, c) ('FE', 'S', 'FE'), o
    None si no tiene metal o el vértice no es S, N ni O"""
    a, b, c = (e.upper() for e in elementos)
    if b in su.ELEMENTOS_METAL:
        return EMPIRICO_VERTICE_METAL
    if a in su.ELEMENTOS_METAL or c in su.ELEMENTOS_METAL:
        return EMPIRICO_POR_VERTICE.get(b)
    return None


def angulos_empiricos(texto, ceros, elementos, modo="negative"):
    """
    El frcmod de MCPB.py (texto) con la constante empírica (angulo_empirico) en los ángulos con un metal cuya media de
    Seminario salió negativa (ceros, de constantes_cero) y, con modo floor, también en los que quedan por debajo de
    ella. elementos = {tipo: elemento} de los átomos del sitio (los tipos nuevos de MCPB.py y los de sus vecinos).
    -> (texto nuevo, [{"nombre", "seminario": [valores] o la constante del frcmod, "k", "theta0", "por_que"}])
    """
    negativos = {}
    for c in ceros:
        if c["tipo"] == "angle" and c["motivo"] == "negative":
            partes = c["nombre"].replace(" ", "").split("-")
            negativos[frozenset(["-".join(partes), "-".join(reversed(partes))])] = c
    lineas, cambios, dentro = texto.split("\n"), [], False
    for i, ln in enumerate(lineas):
        if ln.startswith(("MASS", "BOND", "DIHE", "IMPR", "NONB")):
            dentro = False
        if ln.startswith("ANGL"):
            dentro = True
            continue
        if not dentro or len(ln) < 9 or ln[2] != "-" or ln[5] != "-":
            continue
        tipos = [ln[0:2].strip(), ln[3:5].strip(), ln[6:8].strip()]
        nombre = "-".join(tipos)
        try:
            k, theta0 = (float(x) for x in ln[8:].split()[:2])
        except ValueError:
            continue
        els = [elementos.get(t) for t in tipos]
        if None in els or angulo_empirico(els) is None:
            continue
        clave = next((c for c in negativos if nombre in c), None)
        if clave:
            por_que, seminario = "negative", negativos[clave]["valores"]
        elif modo == "floor" and k < angulo_empirico(els):
            por_que, seminario = "below", k
        else:
            continue
        nuevo = angulo_empirico(els)
        lineas[i] = (f"{ln[:8]}  {nuevo:7.2f}    {theta0:7.2f}    makep: empirical value of MCPB.py (Yu, Li and Merz "
                     f"2018), the Seminario {'average was negative' if por_que == 'negative' else f'one was {k:g}'}")
        cambios.append({"nombre": nombre, "seminario": seminario, "k": nuevo, "theta0": theta0, "por_que": por_que})
    return "\n".join(lineas), cambios


def texto_empiricos(cambios):
    """Lo que cambió angulos_empiricos, para el log del finish y makep system ('' si nada)"""
    if not cambios:
        return ""
    neg = [c["nombre"] for c in cambios if c["por_que"] == "negative"]
    bajo = [c["nombre"] for c in cambios if c["por_que"] == "below"]
    partes = ([f"{len(neg)} with a negative Seminario average, which MCPB.py leaves at 0 ({', '.join(neg)})"]
              if neg else []) + ([f"{len(bajo)} below it (mcpb_angles = floor: {', '.join(bajo)})"] if bajo else [])
    return (f"{len(cambios)} angle force constant(s) of the site take the empirical value of MCPB.py (Yu, Li and Merz "
            f"2018: {EMPIRICO_VERTICE_METAL:g} kcal/mol/rad2 with the metal at the vertex, "
            + ", ".join(f"{v:g} through {e}" for e, v in EMPIRICO_POR_VERTICE.items())
            + "): " + ", and ".join(partes))


# mcpb_14: las interacciones 1-4 entre átomos de un sitio de MCPB.py (sus metales y los átomos unidos a ellos). Con un
# solo metal no hay ninguna (dos dadores del mismo metal son 1-3), así que solo cuentan en un sitio con varios metales:
# un cluster Fe-S, dos metales con un puente. MCPB.py toma los valores de equilibrio de la estructura (o del mínimo de
# QM) y las deja: cada Fe (+0,6) atrae el S del cubo que tiene enfrente, las SG de los otros Fe y los N y O de la SAM,
# mientras que lo que se repelería (Fe-Fe, S-S) es 1-3 y está excluido. En el [4Fe-4S] de 3CB8 (ronda 6 del cluster,
# 01/11/2026: 19 pares, sobre cada Fe 15-25 kcal/mol/Å hacia el centro) todos los enlaces del metal quedaban por debajo
# de su r0 (los Fe-S del cubo -0,07 Å de media, Fe-N de la SAM -0,16, Fe-O -0,27) y algún Fe-Fe por debajo de 2,4 Å en
# el 10-15 % de los frames. Sin ellas: +0,005, -0,04 y +0,05 Å, y ningún frame, frente a 0,001 Å entre dos réplicas
# con los mismos parámetros. keep: como MCPB.py. exclude: el build marca esos diedros con "ignore end" (el tercer
# índice en negativo, como hace tleap con los anillos), sobre el texto del parm7 (ParmEd reordena los átomos de una
# molécula no contigua al guardar)
MODOS_14 = ("keep", "exclude")
DIEDROS_TOP = ("DIHEDRALS_INC_HYDROGEN", "DIHEDRALS_WITHOUT_HYDROGEN")


def atomos_sitio(top, indice, sitio_json):
    """Los átomos (de la topología, desde 0) de un sitio de MCPB.py para mcpb_14: sus metales (los átomos de site.json
    con un elemento metálico) y los unidos a ellos en la topología. top = topologia.Top, indice = {clave del PDB:
    residuo de la topología, desde 1} (numbering.txt)"""
    metales_top = set()
    for a in sitio_json.get("atomos") or []:
        if str(a.get("elemento", "")).upper() not in su.ELEMENTOS_METAL or a.get("clave") not in indice:
            continue
        n = indice[a["clave"]]
        if 0 < n <= len(top.residuos):
            metales_top |= {i for i in top.atomos(n - 1) if top.nombres[i] == a["nombre"]}
    return metales_top | {j for i in metales_top for j in top.vecinos[i]}


def _bloques_diedros(lineas):
    """{flag: (primera línea de datos, línea siguiente a la última)} de los diedros del parm7 (10I8)"""
    res, flag = {}, None
    for n, ln in enumerate(lineas):
        if ln.startswith("%FLAG"):
            flag = ln.split()[1]
        elif ln.startswith("%FORMAT") and flag in DIEDROS_TOP:
            if not ln.startswith("%FORMAT(10I8)"):
                raise ValueError(f"{flag} is in {ln.strip()}, not 10I8")
            fin = next((m for m in range(n + 1, len(lineas)) if lineas[m].startswith("%")), len(lineas))
            res[flag] = (n + 1, fin)
    return res


def _enteros_10i8(lineas):
    vals = []
    for ln in lineas:
        ln = ln.rstrip("\n")
        vals += [int(ln[k:k + 8]) for k in range(0, len(ln), 8) if ln[k:k + 8].strip()]
    return vals


def _escribir_10i8(vals):
    return ["".join("%8d" % v for v in vals[k:k + 10]) + "\n" for k in range(0, len(vals), 10)] or ["\n"]


def pares_14_sitios(lineas, sitios):
    """De las líneas de un parm7: [(activos, ignorados)] de cada sitio (un conjunto de átomos desde 0), los pares 1-4
    (i, j) con i < j de los diedros cuyos dos extremos son átomos del sitio, con el 1-4 calculado o con "ignore end"
    (el tercer índice en negativo: tleap lo pone en los anillos y en los términos de Fourier que se repiten)"""
    res = [(set(), set()) for _ in sitios]
    for flag, (a, b) in _bloques_diedros(lineas).items():
        vals = _enteros_10i8(lineas[a:b])
        for k in range(0, len(vals) - 4, 5):
            i, j = abs(vals[k]) // 3, abs(vals[k + 3]) // 3
            for s, (activos, ignorados) in zip(sitios, res):
                if i in s and j in s:
                    (ignorados if vals[k + 2] < 0 else activos).add((min(i, j), max(i, j)))
    for activos, ignorados in res:  # un par con un diedro calculado y otro marcado se calcula (una vez)
        ignorados -= activos
    return res


def excluir_14(entrada, salida, sitios):
    """mcpb_14 = exclude: el parm7 con "ignore end" en los diedros cuyos dos extremos son átomos de un mismo sitio
    (sitios: [conjunto de átomos desde 0], de atomos_sitio). Solo cambia el signo del tercer índice de esos diedros
    (DIHEDRALS_INC_HYDROGEN y DIHEDRALS_WITHOUT_HYDROGEN): lo demás, igual línea a línea. -> [pares quitados de cada
    sitio: [(i, j)] desde 0]"""
    with open(entrada) as f:
        lineas = f.readlines()
    nuevas = list(lineas)
    quitados = [set() for _ in sitios]
    for flag, (a, b) in sorted(_bloques_diedros(lineas).items(), key=lambda x: -x[1][0]):
        vals = _enteros_10i8(lineas[a:b])
        if _escribir_10i8(vals) != lineas[a:b]:
            raise ValueError(f"{flag} of {entrada} cannot be written back as it is")
        for k in range(0, len(vals) - 4, 5):
            i, l3, j = abs(vals[k]) // 3, vals[k + 2], abs(vals[k + 3]) // 3
            for s, q in zip(sitios, quitados):
                if i in s and j in s and l3 >= 0:
                    if l3 == 0:  # el átomo 1 no puede ir en negativo (tleap no lo pone en tercer lugar)
                        raise ValueError(f"a dihedral of {entrada} with the first atom third cannot be marked")
                    vals[k + 2] = -l3
                    q.add((min(i, j), max(i, j)))
        nuevas[a:b] = _escribir_10i8(vals)
    texto = "".join(nuevas)
    # lo que ya no se calcula (otro diedro del mismo par puede seguir calculándolo: no debería quedar ninguno)
    quedan = [act for act, _ in pares_14_sitios(nuevas, sitios)]
    if any(quedan):
        raise ValueError(f"1-4 pairs still computed inside a metal site of {entrada}: {sorted(quedan[0])[:3]}")
    if entrada != salida or any(quitados):
        escribir_atomico(salida, texto)  # de una vez: un corte no deja un parm7 a medias
    return [sorted(q) for q in quitados]


def texto_14(n, sitio, modo):
    """La línea del log del build y de makep system para los 1-4 de dentro de un sitio ('' si no tiene)"""
    if not n:
        return ""
    if modo == "exclude":
        return (f"metal site {sitio}: {n} 1-4 interaction{'s' if n > 1 else ''} between atoms of the site (its metals "
                "and the atoms bonded to them) left out (mcpb_14 = exclude)")
    return (f"metal site {sitio}: {n} 1-4 interaction{'s' if n > 1 else ''} between atoms of the site (its metals and "
            "the atoms bonded to them), as MCPB.py leaves them. In the [4Fe-4S] of 3CB8 they kept every bond of the "
            "site 0.04-0.27 A below its r0 and a Fe-Fe below 2.4 A in 10-15 % of the frames, and in the [2Fe-2S] of "
            "1CZP the bonds 0.04 A below (0.02 without them). mcpb_14 = exclude leaves them out")


def s2(ruta):
    """El último <S**2> de una salida de Gaussian ("<S**2>= 30.0234") o de ORCA ("Expectation value of <S**2>"), o
    None (capa cerrada, o no está)"""
    try:
        with open(ruta, errors="replace") as f:
            texto = f.read()
    except OSError:
        return None
    valores = re.findall(r"<S\*\*2>\s*=\s*(-?\d+\.\d+)", texto) + re.findall(
        r"Expectation value of <S\*\*2>\s*:\s*(-?\d+\.\d+)", texto)
    return float(valores[-1]) if valores else None


def frecuencias_imaginarias(ruta):
    """Las frecuencias imaginarias (cm-1, negativas) de una salida de frecuencias de Gaussian ("Frequencies --") o de
    ORCA ("6:  -71.23 cm**-1 ***imaginary mode***"), o None si no tiene frecuencias. Antes solo las contaba
    tests/cluster/fes_gaussian.py: con mcpb_opt = hydrogens salen (los pesados no están en un mínimo), con all no
    tendría que haber ninguna"""
    try:
        with open(ruta, errors="replace") as f:
            texto = f.read()
    except OSError:
        return None
    gau = [float(x) for linea in re.findall(r"Frequencies --(.*)", texto) for x in linea.split()]
    orca = [float(x) for x in re.findall(r"^\s*\d+:\s+(-?\d+\.\d+)\s+cm\*\*-1", texto, re.M)]
    todas = gau or orca
    if not todas:
        return None
    return sorted(x for x in todas if x < 0)


def texto_imaginarias(imaginarias, mcpb_opt):
    """La nota (o el aviso con mcpb_opt = all) de las frecuencias imaginarias del modelo pequeño, '' si no hay"""
    if not imaginarias:
        return ""
    texto = (f"{len(imaginarias)} imaginary frequenc{'y' if len(imaginarias) == 1 else 'ies'} in the small model "
             f"({imaginarias[0]:.0f}" + (f" to {imaginarias[-1]:.0f}" if len(imaginarias) > 1 else "") + " cm-1)")
    if mcpb_opt == "all":
        return texto + ": with mcpb_opt = all the small model should be at a minimum, so its Hessian is not that of one"
    return texto + ": expected with mcpb_opt = hydrogens (the heavy atoms are where the structure has them)"


def texto_s2(valores, multiplicidad):
    """El aviso de un <S**2> que se aparta más de 0,1 del de su multiplicidad (contaminación de espín, o la
    función de onda de otro estado), '' si no"""
    s = (multiplicidad - 1) / 2
    malos = {k: v for k, v in valores.items() if v is not None and abs(v - s * (s + 1)) > 0.1}
    if not malos:
        return ""
    return (f"<S**2> of the QM models is {', '.join(f'{v:.3f} ({k})' for k, v in malos.items())}, and multiplicity "
            f"{multiplicidad} expects {s * (s + 1):.2f}: spin contamination or another state. Check the spin "
            "populations of the metals in work/")


def texto_ceros(ceros, explicar=False):
    """El aviso de las constantes de fuerza que MCPB.py dejó en 0 (constantes_cero), '' si no hay ninguna. explicar:
    con qué pasa en la MD y qué se puede hacer (el log del job)"""
    if not ceros:
        return ""

    def lista(motivo):
        return ", ".join(c["tipo"] + " " + c["nombre"] for c in ceros if c["motivo"] == motivo)
    partes = ([f"the Seminario average was negative for {lista('negative')}"] if lista("negative") else []) \
        + ([f"no {lista('missing')} in the small model"] if lista("missing") else []) \
        + ([f"the Hessian of the small model is 0 for {lista('zero')}"] if lista("zero") else [])
    texto = f"MCPB.py set {len(ceros)} force constant(s) to 0 ({', and '.join(partes)})"
    if not explicar:
        return texto
    texto += ". In the MD nothing but the other terms holds them" + (
        ", and a bond with 0 does not hold the metal (a bonded pair has no nonbonded term)"
        if any(c["tipo"] == "bond" for c in ceros) else "")
    if lista("negative"):
        texto += (". With mcpb_opt = hydrogens the heavy atoms of the small model are not at a minimum and some "
                  "curvatures can come out negative: mcpb_opt = all (the whole small model optimized before the "
                  "frequencies: the force constants from a minimum, the equilibrium values still those of the "
                  "structure) often avoids it, and takes much longer. mcpb relax first ([metals]) moves only the "
                  "donors that are off")
    if lista("missing"):
        texto += (". A type the small model does not have keeps a force constant and an equilibrium value of 0: "
                  "see which atoms of the site are in the small model (work/*_small.pdb)")
    if lista("zero"):
        texto += ". A Hessian of 0 means that the frequency calculation left those atoms out, as it does with frozen atoms"
    return texto + ". See work/mcpb_2.log"


def leer_huella_estandar(ruta):
    """El standard.fingerprint de MCPB.py: ({"resid-RES-atomo": (serial, tipo nuevo)}, [(serial, serial) de LINK])"""
    tipos, enlaces = {}, []
    with open(ruta) as f:
        for linea in f:
            partes = linea.split()
            if not partes:
                continue
            if partes[0] == "LINK":
                enlaces.append((int(partes[1].split("-")[0]), int(partes[2].split("-")[0])))
            elif len(partes) >= 5 and partes[3] == "->":
                tipos[partes[0]] = (int(partes[1]), partes[2], partes[4])
    return tipos, enlaces


def leer_cargas(ruta_huella_grande, ruta_chg):
    """{"resid-RES-atomo": carga RESP} del modelo grande (large.fingerprint en el orden de resp2.chg)"""
    with open(ruta_huella_grande) as f:
        claves = [ln.strip() for ln in f if ln.strip()]
    with open(ruta_chg) as f:
        cargas = [float(x) for x in f.read().split()]
    if len(cargas) < len(claves):
        raise ValueError(f"{ruta_chg} has {len(cargas)} charges for {len(claves)} atoms of the large model")
    return dict(zip(claves, cargas))


def renombrar_tipos_frcmod(texto, mapa):
    """El frcmod con los tipos cambiados (mapa {viejo: nuevo}, nombres de 2 letras): las columnas de tipos de cada
    sección (MASS y NONBON: la primera; BOND/ANGL/DIHE/IMPR: 'A-B-C' al principio)"""
    if not mapa:
        return texto
    res, seccion = [], None
    for linea in texto.splitlines():
        cab = linea.strip().upper()
        if cab in ("MASS", "BOND", "ANGL", "ANGLE", "DIHE", "DIHEDRAL", "IMPR", "IMPROPER", "NONB", "NONBON", "CMAP"):
            seccion = cab[:4]
            res.append(linea)
            continue
        if seccion in ("MASS", "NONB") and linea.strip():
            sangria = len(linea) - len(linea.lstrip())
            tipo = linea[sangria:sangria + 2]
            linea = linea[:sangria] + f"{mapa.get(tipo.strip(), tipo.strip()):<2}" + linea[sangria + 2:]
        elif seccion in ("BOND", "ANGL", "DIHE", "IMPR") and linea.strip():
            n = {"BOND": 2, "ANGL": 3, "DIHE": 4, "IMPR": 4}[seccion]
            cab = linea[:3 * n - 1]
            tipos = [cab[3 * i:3 * i + 2] for i in range(n)]
            nuevos = [f"{mapa.get(t.strip(), t.strip()):<2}" for t in tipos]
            linea = "-".join(nuevos) + linea[3 * n - 1:]
        res.append(linea)
    return "\n".join(res) + "\n"


def tipos_unicos(sitios_json):
    """Para varios sitios en un mismo sistema: {nombre del sitio: {tipo viejo: nuevo}}. El primero se queda con los de
    MCPB.py y los demás toman de POOL_TIPOS los que repitan"""
    usados, res = set(), {}
    libres = [t for t in POOL_TIPOS]
    for nombre, s in sitios_json:
        mapa = {}
        for t in s["tipos"]:
            if t in usados:
                nuevo = next(x for x in libres if x not in usados and x not in s["tipos"])
                libres.remove(nuevo)
                mapa[t] = nuevo
                usados.add(nuevo)
            else:
                usados.add(t)
        res[nombre] = mapa
    return res


def distancia(a, b):
    return math.sqrt(sum((a[i] - b[i]) ** 2 for i in range(3)))


def ahora():
    return datetime.datetime.now().isoformat(timespec="seconds")
