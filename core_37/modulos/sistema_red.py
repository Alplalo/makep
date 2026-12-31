# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Lo que el review de makep system baja de fuera, en el portal (el job no tiene red): el PDB o el mmCIF del RCSB y
su cabecera (traer_pdb, preparar_fuente), UniProt (las cadenas, sus isoformas, sus coberturas, --uniprot a mano),
las homólogas y el trasplante de lo que falta, los péptidos, los artículos, OPM y PDBTM (bajar_datos), con lo que
pasa si falla la red (RED, RED_O_RESPUESTA, es_falta_de_red). Estaba en core_37/sistema.py.
"""

import datetime
import http.client
import json
import os
import re
import shutil
import ssl
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

from modulos.config import JOBS_PATH
from modulos import proyecto

if JOBS_PATH not in sys.path:
    sys.path.insert(0, JOBS_PATH)
import sistema_utils as su  # noqa: E402
import dibujo2d  # noqa: E402
import fuente  # noqa: E402
import trasplante  # noqa: E402
import homologas  # noqa: E402
import literatura  # noqa: E402
import chembl  # noqa: E402
from utils import escribir_atomico, escribir_json, sha256_fichero as sha256, leer_json  # noqa: E402


RCSB = "https://files.rcsb.org/download/{}"  # .pdb o .cif (las estructuras grandes solo están en mmCIF)

RCSB_CABECERA = "https://files.rcsb.org/header/{}.cif"  # solo la cabecera (sin coordenadas) de una entrada

# Lo que da una descarga que falla: OSError (sin red, URLError, HTTPError, timeout) y lo de http.client que no es un
# OSError (IncompleteRead, la respuesta cortada a mitad, y BadStatusLine): antes esos dos salían como una traza.
# RED_O_RESPUESTA, también una respuesta que no se entiende (JSON roto, una página de error)
RED = (OSError, http.client.HTTPException)

RED_O_RESPUESTA = RED + (ValueError,)



def es_falta_de_red(e):
    """¿Es una descarga que falla por la red (sin conexión, sin DNS, tiempo agotado: las demás tampoco irán)
    y no por el sitio? Un certificado que este Python no acepta es de ese sitio: en 5PTI, el de data.rcsb.org
    (PDBTM) en el portal, con files.rcsb.org y UniProt bajando bien"""
    return not isinstance(getattr(e, "reason", None) or e, ssl.SSLError)



def pedir_json(url, cuerpo=None, intentos=2):
    """El JSON de una URL (con cuerpo: un POST de JSON, el GraphQL o la búsqueda del RCSB). Un 500 suelto del RCSB, de
    PDBe o de UniProt se repite una vez. Sin resultados (204, respuesta vacía): {}"""
    peticion = urllib.request.Request(url, data=json.dumps(cuerpo).encode(),
                                      headers={"Content-Type": "application/json"}) if cuerpo else url
    try:
        with urllib.request.urlopen(peticion, timeout=60) as r:
            datos = r.read()
    except urllib.error.HTTPError as e:
        if e.code < 500 or intentos <= 1:
            raise
        time.sleep(3)
        return pedir_json(url, cuerpo, intentos - 1)
    return json.loads(datos.decode("utf-8")) if datos.strip() else {}



def traer_pdb(pdb):
    """El PDB en esta carpeta (lo copia si está en otra; un código de 4 letras sin fichero, del RCSB). Nombre o None"""
    if os.path.isfile(pdb):
        nombre = os.path.basename(pdb)
        if os.path.normpath(pdb) != nombre and not (os.path.exists(nombre) and os.path.samefile(pdb, nombre)):
            if os.path.exists(nombre) and sha256(nombre) != sha256(pdb):
                print(f"There is already a different {nombre} here (not {pdb}). It is not overwritten")
                return None
            shutil.copy2(pdb, nombre)
            print(f"Copied {os.path.relpath(pdb)} to {os.path.basename(os.getcwd())}/")
        return nombre
    if fuente._RE_CODIGO.fullmatch(pdb):
        ya = [f"{pdb.lower()}{ext}" for ext in (".pdb", ".cif") if os.path.isfile(f"{pdb.lower()}{ext}")]
        if ya:  # ya descargado: no se vuelve a bajar (ni se pisa)
            return ya[0]
        error = None
        for ext in (".pdb", ".cif"):  # sin formato PDB (estructuras grandes): el mmCIF
            nombre = f"{pdb.lower()}{ext}"
            try:
                with urllib.request.urlopen(RCSB.format(pdb.upper() + ext), timeout=30) as r:
                    datos = r.read()
                escribir_atomico(nombre, datos)
                print(f"Downloaded {pdb.upper()} from the RCSB -> "
                      f"{os.path.join(os.path.basename(os.getcwd()), nombre)}")
                return nombre
            except RED as e:
                error = e
        proxy = "" if os.environ.get("https_proxy") or os.environ.get("HTTPS_PROXY") else (
            ". If this machine reaches the internet through a proxy, set it first: export https_proxy=http://...")
        print(f"Could not download {pdb.upper()} from the RCSB ({error}). Download it by hand and give me the file"
              + proxy)
        return None
    print(f"{pdb} does not exist (and it is not a 4-letter PDB code)")
    return None



def comprobar_nombres(pdb, modelo=None):
    """su.NombreMal si un residuo de la estructura tiene un nombre que makep no admite, antes de bajar nada y de enviar
    el job: en el primer modelo (el que lee bajar_datos) y en el que usará el job de un conjunto de RMN (modelo: el de
    --model o el de system.conf). Que no se lea por otra cosa lo dice el job"""
    try:
        su.leer_pdb(pdb)
        conjunto = fuente.conjunto_de(pdb, modelo)
        if conjunto:
            su.leer_pdb(pdb, conjunto["usado"])
    except su.NombreMal:
        raise
    except (OSError, ValueError, SystemExit):
        pass



def uniprot_a_mano(textos):
    """{cadena: acceso} de --uniprot (A=P15207, A,B=P15207, una vez o varias). ValueError si uno no se lee"""
    res = {}
    for texto in textos or []:
        cadenas, _, acceso = texto.partition("=")
        cadenas = [c.strip() for c in cadenas.split(",") if c.strip()]
        acceso = acceso.strip().upper()
        if not cadenas or not fuente.es_acceso(acceso) or any(len(c) != 1 for c in cadenas):
            raise ValueError(f"--uniprot {texto}: it is CHAIN=ACCESSION (A=P15207, or A,B=P15207)")
        res.update({c: acceso for c in cadenas})
    return res



def trasplantar(pdb, textos, carpeta_fuente, modelo=None):
    """
    --transplant SF4=8FSI SAM=8FSI: baja cada plantilla a 00_source/templates/<código>.cif (o usa el fichero dado),
    coloca los ligandos en el modelo (trasplante.py) y escribe <pdb>_transplant.pdb, que es lo que revisa el review.
    Si ya está hecho con lo mismo (pedidos, modelo y plantillas), no se rehace. modelo: el de un conjunto de RMN
    (--model; si no, el que elegiría el review: fuente.conjunto_de) -> nombre o None
    """
    try:
        pedidos = trasplante.leer_pedidos(textos)
    except ValueError as e:
        print(f"--transplant: {e}")
        return None
    salida = os.path.splitext(pdb)[0] + trasplante.SUFIJO + ".pdb"
    try:
        conjunto = fuente.conjunto_de(pdb, modelo)
    except SystemExit as e:
        print(str(e))
        return None
    plantillas = {}
    for plantilla in dict.fromkeys(p for _, p, _ in pedidos):
        if os.path.isfile(plantilla):
            plantillas[plantilla] = os.path.abspath(plantilla)
            continue
        # Una copia de una homóloga que propuso el review: su cadena ya está en 00_source/homologs/
        cadenas = {(c or "").split(":")[0] for _, p, c in pedidos if p == plantilla}
        if len(cadenas) == 1 and "" not in cadenas:
            ruta = os.path.join(carpeta_fuente, homologas.CARPETA, homologas.fichero_cadena(plantilla, cadenas.pop()))
            if os.path.exists(ruta):
                plantillas[plantilla] = ruta
                continue
        ruta = os.path.join(carpeta_fuente, trasplante.CARPETA, f"{plantilla.lower()}.cif")
        if not os.path.exists(ruta):
            if trasplante.hecho(salida, pdb, pedidos, None, conjunto):  # el que se va a usar, antes de bajar nada
                comprobar_nombres(salida)
            try:
                with urllib.request.urlopen(trasplante.URL_PLANTILLA.format(plantilla), timeout=60) as r:
                    datos = r.read()
                if not datos.lstrip().startswith(b"data_"):
                    raise ValueError("not an mmCIF file")
            except RED_O_RESPUESTA as e:
                print(f"Could not download {plantilla} from the RCSB ({getattr(e, 'reason', None) or e}). Download "
                      f"it by hand and give the file: --transplant RES=path/to/{plantilla.lower()}.cif")
                return None
            os.makedirs(os.path.dirname(ruta), exist_ok=True)
            escribir_atomico(ruta, datos)
            print(f"Downloaded {plantilla} from the RCSB -> {os.path.relpath(ruta)} (template of --transplant)")
        plantillas[plantilla] = ruta
    if trasplante.hecho(salida, pdb, pedidos, plantillas, conjunto):
        comprobar_nombres(salida)  # pudo retocarse a mano
        print(f"{salida}: already made from {pdb} with these ligands and templates (delete it to make it again): the "
              "review uses it")
        return salida
    try:
        res = trasplante.trasplantar(pdb, plantillas, pedidos, salida, conjunto)
    except (OSError, ValueError) as e:
        print(f"--transplant: {e}")
        return None
    if not res["colocados"] and not res["copias"]:
        print("--transplant: nothing was added:")
        for linea in res["lineas"][1:]:
            print(f"  {linea}")
        for ruta in (salida, os.path.splitext(salida)[0] + ".json"):
            if os.path.exists(ruta):
                os.remove(ruta)
        return None
    nombres = ", ".join([f"chain {x['cadena']} ({x['plantilla']})" for x in res["copias"]]
                        + list(dict.fromkeys(f"{x['resn']} ({x['plantilla']})" for x in res["colocados"])))
    print(f"{pdb} + {nombres} -> {salida} (the review uses it. {pdb} is not touched):")
    for linea in res["lineas"][1:]:
        print(f"  \033[33m{linea}\033[0m" if linea.startswith(trasplante.AVISO) else f"  {linea}")
    return salida



def desmontar(pdb, carpeta_ccd):
    """
    Un sistema ya montado (la salida de tleap de otro: agua, contraiones, sin cadenas, residuos de MCPB.py) ->
    <nombre>_start.pdb, la estructura de partida que usa el review (su.limpiar_montado; el original no se toca). Baja
    a carpeta_ccd los CCD de los ligandos que podrían ser uno renombrado por MCPB.py (SM1 -> SAM). -> nombre o None
    """
    def buscar_ccd(codigo):
        ruta = os.path.join(carpeta_ccd, f"{codigo}.cif")
        if not os.path.exists(ruta):
            try:
                with urllib.request.urlopen(fuente.URL_CCD.format(codigo), timeout=20) as r:
                    datos = r.read()
            except RED:
                return None
            if not datos.lstrip().startswith(b"data_"):
                return None
            os.makedirs(carpeta_ccd, exist_ok=True)
            escribir_atomico(ruta, datos)
        return ruta

    base, _ = os.path.splitext(pdb)
    salida = base + su.SUFIJO_INICIO + ".pdb"
    montado = su.sistema_montado(pdb)
    que = "a built system" if montado else "a structure with residues renamed by MCPB.py"
    if os.path.exists(salida):
        # ya rehecho (y quizá retocado a mano): no se pisa, salvo que el fichero de partida haya cambiado
        origen = su.origen_inicio(salida)
        if origen == sha256(pdb) or (origen is None and os.path.getmtime(salida) >= os.path.getmtime(pdb)):
            comprobar_nombres(salida)
            print(f"{pdb} is {que}: the review uses {salida}, the starting structure rebuilt from it before "
                  f"(delete it to rebuild it)")
            return salida
        antes = base + su.SUFIJO_INICIO + "_before.pdb"
        os.replace(salida, antes)
        print(f"{pdb} changed after {salida} was rebuilt from it: it is rebuilt again (the one of before is now "
              f"{antes})")
    try:
        res = su.limpiar_montado(pdb, salida, buscar_ccd)
    except (OSError, ValueError) as e:
        print(f"{pdb} looks like {que}, and it could not be turned into a starting structure: {e}")
        return None
    if montado:
        mcpb = ", and residues renamed by MCPB.py" if res["renombrados"] or res["clusters"] else ""
        print(f"{pdb} is a built system (the output of tleap, with water and ions{mcpb}): the review uses {salida}, "
              f"rebuilt from it as a starting structure ({pdb} is not touched)")
    else:
        print(f"{pdb} has residues with the names MCPB.py gave them ({', '.join(su.renombrados_mcpb(pdb))}): the "
              f"review uses {salida}, with their usual names ({pdb} is not touched)")
    for linea in res["lineas"]:
        print(f"  {linea}")
    return salida



def preparar_fuente(original, pdb, carpeta, a_mano=None):
    """00_source/: una copia del PDB de partida (si no está ya) y, si no tiene cabecera (un PDB preparado a mano) y
    se sabe su código, la cabecera de esa entrada del RCSB (<código>_header.cif): de ahí salen mutaciones, colas,
    ensamblaje biológico, resolución y pH. Después, UniProt y el CCD de los ligandos (bajar_datos). Sin red, el
    review sigue igual y lo dice"""
    os.makedirs(carpeta, exist_ok=True)
    nombre = os.path.basename(original)
    destino = os.path.join(carpeta, nombre)
    # el _start de un sistema montado o un _transplant salen de otro: el original es aquel, no se copian
    derivado = os.path.splitext(nombre)[0].endswith((su.SUFIJO_INICIO, su.SUFIJO_TRASPLANTE))
    if not derivado and os.path.realpath(original) != os.path.realpath(destino):
        if not os.path.exists(destino):
            shutil.copy2(original, destino)
            print(f"Copied {os.path.relpath(original)} to {proyecto.SOURCE}/ (the original structure of the project)")
        elif sha256(destino) != sha256(original):
            print(f"{proyecto.SOURCE}/{nombre} is another file with the same name: it is not overwritten")
    meta = fuente.metadatos(pdb)
    cod = fuente.codigo(pdb, meta)
    cabecera = os.path.join(carpeta, f"{cod.lower()}_header.cif") if cod else None
    if not fuente.tiene_cabecera(meta) and cabecera and not os.path.exists(cabecera):
        try:
            with urllib.request.urlopen(RCSB_CABECERA.format(cod), timeout=20) as r:
                datos = r.read()
            escribir_atomico(cabecera, datos)
            print(f"{nombre} has no header: the one of {cod} is in {proyecto.SOURCE}/{os.path.basename(cabecera)} "
                  "(mutations, tags, biological assembly...)")
        except RED as e:
            print(f"{nombre} has no header and the one of {cod} could not be downloaded from the RCSB ({e}): the "
                  "review will not compare it with UniProt nor check its biological assembly")
            return
    bajar_datos(pdb, carpeta, a_mano)



def buscar_articulos(pdb, carpeta):
    """makep system review --papers: los artículos sobre lo que hay en el sistema (literatura.py), de la UniProt de
    cada cadena (la de la cabecera o la que dio su secuencia), su código del PDB y los de las estructuras parecidas
    (>= MISMA_FAMILIA de identidad, de identity.json), y si es de membrana -> 00_source/papers/<tipo>.txt"""
    meta, _ = fuente.cabecera(pdb, [carpeta])
    accesos = list(fuente.accesos_uniprot(meta))
    identidad = ((fuente.en_linea(carpeta) or {}).get("identidad") or {}).get("cadenas") or {}
    accesos += [x["uniprot"] for x in identidad.values() if x.get("uniprot")]
    entradas = {}
    for acc in dict.fromkeys(accesos):
        try:
            with open(os.path.join(carpeta, fuente.CARPETA_UNIPROT, f"{acc}.json")) as f:
                entradas[acc] = json.load(f)
        except (OSError, ValueError):
            continue
    codigos = [meta["codigo"].upper()] if meta.get("codigo") else []
    codigos += [h["entrada"] for x in identidad.values() for h in x.get("rcsb") or []
                if h.get("entrada") and not h.get("computado") and (h.get("identidad") or 0) >= MISMA_FAMILIA]
    codigos = list(dict.fromkeys(codigos))[:literatura.MAX_CODIGOS]
    membrana = any(fuente.membrana_uniprot(e)["tipo"] for e in entradas.values())
    if not entradas and not codigos:
        print("--papers: nothing to search with (no UniProt entry for the chains and no PDB code)")
        return
    print("--papers: searching Europe PMC...")
    res = literatura.buscar(entradas, codigos, membrana)
    if not res["busquedas"]:
        print(f"--papers: Europe PMC could not be reached ({', '.join(res['fallos'])})")
        return
    cuenta = literatura.escribir(res, carpeta, datetime.date.today().strftime("%d/%m/%Y"))
    print(f"Papers about the system: {len(res['articulos'])} in {proyecto.SOURCE}/{literatura.CARPETA}/ "
          f"({literatura.resumen(cuenta)}), from {len(res['busquedas'])} searches"
          + (f". Failed: {', '.join(res['fallos'])}" if res["fallos"] else ""))



MISMA_FAMILIA = 0.8   # identidad de las estructuras parecidas cuyos artículos se buscan (--papers)



def bajar_datos(pdb, carpeta, a_mano=None):
    """00_source/uniprot/<acceso>.json (rest.uniprot.org: dónde empieza y acaba la proteína madura, para los caps) y
    00_source/ccd/<ID>.cif (files.rcsb.org: carga formal, SMILES y átomos de cada ligando) de lo que aún no esté.
    El job no tiene red: usa lo que haya aquí. Si la primera descarga falla por la red, no prueba las demás. Un residuo
    con un nombre que no se admite para antes de pedir nada (su.NombreMal)"""
    try:
        atomos = su.leer_pdb(pdb)
    except su.NombreMal:
        raise
    except (OSError, ValueError):
        atomos = []
    meta, origen = fuente.cabecera(pdb, [carpeta])
    accesos = fuente.accesos_uniprot(meta)
    for texto, cadenas in fuente.accesos_malos(meta).items():
        quien, como, su_ = ("chains", "the chains are taken as ones", "their") if len(cadenas) > 1 else \
            ("chain", "the chain is taken as one", "its")
        quien += " " + ", ".join(cadenas)
        dice = f"{texto!r} as the UniProt of {quien}, which is not an accession (as P01116): it" if texto else \
            f"no accession for the UniProt of {quien}: that reference"
        print(f"The header of {os.path.basename(origen)} gives {dice} is not used, and {como} without a DBREF"
              + ("" if accesos else f", by {su_} sequence"))
    if not accesos or meta.get("modelo") or not revisadas(accesos):
        # Sin DBREF: cada cadena por su secuencia. Un modelo predicho, también con DBREF: las estructuras de la misma
        # proteína dicen qué ligandos y qué oligómero le faltan. Una UniProt sin revisar (TrEMBL): la homóloga
        # revisada más parecida tiene las anotaciones (sitios de unión, residuos catalíticos, cofactores)
        accesos = list(dict.fromkeys(accesos + identificar_cadenas(pdb, carpeta, a_mano)))
    elif a_mano:
        print(f"--uniprot is not used: the chains of {os.path.basename(pdb)} have their UniProt in its header (DBREF)")
    pedir = [(fuente.CARPETA_UNIPROT, acc, fuente.URL_UNIPROT.format(acc), f"{acc}.json") for acc in accesos]
    try:
        su.aplicar_medio(meta.get("cristalizacion"))  # el OLC que aquí es un ligando: su 2D y ChEMBL, también
        residuos_pdb = su.residuos(atomos)
        ligandos = sorted({r["resn"] for r in residuos_pdb if r["tipo"] == "ligando"})
        # y el de un aditivo que alguna vez se monta (el lípido del medio de cristalización: OLC = yes y OLC = bcc)
        opcionales = sorted({r["resn"] for r in residuos_pdb if r["resn"] in su.ADITIVO_OPCIONAL} - set(ligandos))
    except (OSError, ValueError):
        ligandos, opcionales = [], []
    pedir += [(fuente.CARPETA_CCD, lig, fuente.URL_CCD.format(lig), f"{lig}.cif") for lig in ligandos + opcionales]
    # Segmentos de membrana de esta estructura (PDBTM en el RCSB), si se sabe su código
    if meta.get("codigo"):
        pedir.append(("", "membrane segments (PDBTM)", fuente.URL_RCSB_GRAPHQL,
                      fuente.FICHERO_RCSB.format(meta["codigo"].lower())))
    hechos, fallos = [], []
    sin_red = False
    while pedir:
        sub, que, url, fichero = pedir.pop(0)
        destino = os.path.join(carpeta, sub, fichero)
        if sin_red:
            if not os.path.exists(destino):
                fallos.append(que)
            continue
        if not os.path.exists(destino):
            try:
                if url == fuente.URL_RCSB_GRAPHQL:
                    peticion = urllib.request.Request(url, data=json.dumps(fuente.consulta_rcsb(
                        fichero[len("rcsb_"):-5])).encode(), headers={"Content-Type": "application/json"})
                else:
                    peticion = url
                with urllib.request.urlopen(peticion, timeout=20) as r:
                    datos = r.read()
                if fichero.endswith(".json"):
                    json.loads(datos.decode("utf-8"))  # que sea la entrada y no una página de error
                elif not datos.lstrip().startswith(b"data_"):
                    raise ValueError("not an mmCIF file")
            except (urllib.error.HTTPError, ValueError) as e:  # ese no (un ID que no existe, una página de error)
                fallos.append(f"{que} ({e})")
                continue
            except RED as e:  # sin red: las demás tampoco (un certificado que no se acepta es solo de ese sitio)
                fallos.append(f"{que} ({getattr(e, 'reason', None) or e})")
                sin_red = es_falta_de_red(e)
                continue
            os.makedirs(os.path.dirname(destino), exist_ok=True)
            escribir_atomico(destino, datos)
            hechos.append(que)
        # Proteína de membrana: las revisadas de su familia (otras especies), que pueden saber más de su topología
        if sub == fuente.CARPETA_UNIPROT and not fichero.startswith("family_"):
            entrada = leer_json(destino, tipo=dict)
            if entrada is None:
                continue
            familia = fuente.familia_panther(entrada)
            if familia and fuente.membrana_uniprot(entrada)["tipo"]:
                nombre = fuente.FICHERO_FAMILIA.format(familia)
                if not any(x[3] == nombre for x in pedir):
                    pedir.append((fuente.CARPETA_UNIPROT, f"family {familia}", fuente.URL_FAMILIA.format(familia),
                                  nombre))
    if not sin_red:
        r = isoformas_dbref(pdb, meta, carpeta)
        if r:
            hechos.append(r)
        r = bajar_opm(meta, carpeta)
        if r == "error":
            fallos.append("OPM")
        elif r:
            hechos.append(r)
        # Las estructuras de la misma proteína con más de ella resuelto: el review lo dice (GOOD TO KNOW)
        r = buscar_coberturas(meta, carpeta)
        if r == "error":
            fallos.append("what other structures of the protein have")
        elif r:
            hechos.append(r)
        # Las homólogas con metales, clusters o cofactores: el review mira si al modelo le falta alguno
        r = buscar_homologas(pdb, carpeta)
        if r:
            hechos.append(r)
        # Las afinidades medidas de cada ligando (ChEMBL, por la InChIKey de su CCD) en la proteína de las cadenas
        con_ccd = [lig for lig in ligandos if lig not in su.ADITIVOS]
        if any(chembl.hace_falta(carpeta, lig) for lig in con_ccd):
            _buscando(f"measured affinities of {', '.join(con_ccd)} (ChEMBL)")
        r, f = chembl.asegurar(carpeta, con_ccd, accesos)
        if r:
            hechos.append(f"ChEMBL ({', '.join(r)})")
        fallos += [f"ChEMBL {x}" for x in f]
        # Las coordenadas 2D de cada ligando (PDBe): el diagrama de sus interacciones (el job interactions no tiene
        # red). Si falta alguna no se avisa: ese ligando se dibuja como una proyección de su 3D
        r, _ = dibujo2d.bajar(carpeta, con_ccd)
        if r:
            hechos.append(f"2D drawing of {', '.join(r)} (PDBe)")
    if hechos:
        print(f"Downloaded to {proyecto.SOURCE}/: {', '.join(hechos)} (UniProt: where the protein starts and ends, "
              "and its membrane. CCD: charge, SMILES and atoms of each ligand. OPM: where it sits in the membrane. "
              "Homologous structures: which metals and cofactors the model may lack. ChEMBL: measured affinities "
              "of the ligands. PDBe: the 2D drawing of each ligand, for the report of its interactions)")
    if fallos:
        print(f"Could not download {', '.join(fallos)}: the review uses only the header of the PDB for "
              f"{'them' if len(fallos) > 1 else 'it'}")



def _buscando(que):
    """Dice qué se está buscando: con un servicio lento, makep system review pasaba minutos callado (4 min, KRAS)"""
    print(f"Looking for {que}: from seconds to some minutes...", flush=True)


def buscar_coberturas(meta, carpeta):
    """
    Qué tienen resuelto (residuos con coordenadas) las estructuras del PDB de cada UniProt de las cadenas: la lista de
    PDBe (best_structures) y, de las primeras fuente.COBERTURA_ENTRADAS, los residuos sin coordenadas de cada cadena
    del RCSB -> 00_source/pdb_coverage.json (fuente.FICHERO_COBERTURA). El review dice si alguna tiene bastante más
    que el modelo. No se repite si ya está con las mismas UniProt. -> texto para la línea de lo bajado, None o "error"
    """
    identidad = leer_json(os.path.join(carpeta, fuente.FICHERO_IDENTIDAD))
    accesos = fuente.accesos_cobertura(meta, identidad)
    if not accesos:
        return None
    destino = os.path.join(carpeta, fuente.FICHERO_COBERTURA)
    previo = {}
    try:
        with open(destino) as f:
            hecho = json.load(f)
        if hecho.get("version") == fuente.VERSION_COBERTURA:
            previo = hecho.get("accesos") or {}
            if sorted(previo) == sorted(accesos):
                return None
    except (OSError, ValueError, AttributeError):
        pass

    # lo de cada UniProt que ya está (de un intento que se cortó en otra) no se vuelve a pedir
    res = {acc: previo[acc] for acc in accesos if acc in previo}
    try:
        for acc in accesos:
            if acc in res:
                continue
            _buscando(f"other structures of {acc} in the PDB (PDBe, RCSB)")
            try:
                entradas = fuente.entradas_mejores(pedir_json(fuente.URL_MEJORES.format(acc)), meta.get("codigo"))
            except urllib.error.HTTPError as e:
                if e.code != 404:  # 404: ninguna estructura de esa UniProt
                    raise
                entradas = []
            observados = []
            for i in range(0, len(entradas), fuente.COBERTURA_LOTE):
                observados += fuente.observados(pedir_json(fuente.URL_RCSB_GRAPHQL, fuente.consulta_observados(
                    entradas[i:i + fuente.COBERTURA_LOTE])), acc)
            res[acc] = observados
    except RED_O_RESPUESTA as e:
        print(f"Could not find out what the other structures of the protein have ({getattr(e, 'reason', None) or e})")
        if res:  # las que sí: el siguiente review pide solo las que faltan
            escribir_json(destino, {"version": fuente.VERSION_COBERTURA, "accesos": res}, indent=1)
        return "error"
    escribir_json(destino, {"version": fuente.VERSION_COBERTURA, "accesos": res}, indent=1)
    n = sum(len(v) for v in res.values())
    return f"what {n} structures of {', '.join(accesos)} have ({fuente.FICHERO_COBERTURA})"



def buscar_homologas(pdb, carpeta, max_identidad=None):
    """
    Estructuras homólogas del PDB con metales, clusters o cofactores (homologas.py): la búsqueda por secuencia de cada
    cadena (desde el 25 % de identidad), sus ligandos, y de las elegidas solo su cadena (ModelServer del RCSB) ->
    00_source/homologs/ y 00_source/homologs.json. El review mira si al modelo le falta alguno. Si ya se buscaron
    estas secuencias, no se vuelve a buscar. max_identidad: sin las más parecidas que eso (el benchmark, para una
    proteína sin estructuras propias). -> texto para la línea de lo bajado, o None
    """
    try:
        secuencias = fuente.secuencias_cadenas(su.residuos(su.leer_pdb(pdb)))
    except (OSError, ValueError):
        return None
    if not secuencias:
        return None
    hecho = homologas.leer(carpeta)
    # las mismas secuencias: no se vuelve a buscar, salvo que alguna cadena no se pudiera bajar por la red (antes sus
    # fallos no se repetían nunca). Las que ya están en homologs/ no se bajan otra vez
    if hecho and sorted(set(hecho.get("secuencias", {}).values())) == sorted(set(secuencias.values())) and \
            not hecho.get("repetir", bool(hecho.get("fallos"))):
        return None
    carpeta_h = os.path.join(carpeta, homologas.CARPETA)
    pedir = pedir_json
    _buscando("homologous structures with metals or cofactors (RCSB, PDBe)")

    try:
        ruta_cof = os.path.join(carpeta_h, homologas.FICHERO_COFACTORES)
        if not os.path.exists(ruta_cof):
            datos = pedir(homologas.URL_COFACTORES)
            os.makedirs(carpeta_h, exist_ok=True)
            escribir_json(ruta_cof, datos)
        with open(ruta_cof) as f:
            cofactores = homologas.leer_cofactores(json.load(f))
        primera = {}
        for c, seq in secuencias.items():  # copias de la misma proteína: una búsqueda
            primera.setdefault(seq, c)
        aciertos = {c: [h for h in homologas.aciertos_agrupados(pedir(fuente.URL_RCSB_SECUENCIA,
                                                                       homologas.consulta_busqueda(seq)))
                        if max_identidad is None or h["identidad"] < max_identidad]
                    for seq, c in primera.items()}
        ids = sorted({h["entidad"] for hs in aciertos.values() for h in hs})
        dets = {}
        for i in range(0, len(ids), 100):
            dets.update(homologas.detalles(pedir(fuente.URL_RCSB_GRAPHQL, homologas.consulta_detalles(ids[i:i + 100]))))
    except RED_O_RESPUESTA as e:
        print(f"Homologous structures could not be searched ({getattr(e, 'reason', None) or e}): the review will "
              "not say which metals or cofactors they have that the model lacks")
        return None
    plantillas, reservas = {}, {}

    def anadir(p, c):
        q = plantillas.setdefault((p["entrada"], p["cadena"]), dict(p, de=[]))
        if c not in q["de"]:
            q["de"].append(c)
        q["ligandos"].update(p["ligandos"])
        q["nombres"].update(p["nombres"])
        q["frecuencia"].update(p["frecuencia"])
        q.setdefault("formulas", {}).update(p.get("formulas") or {})

    for c, hs in aciertos.items():
        reserva = {}
        for p in homologas.elegir(hs, dets, cofactores, reserva):
            anadir(p, c)
        for clave, r in reserva.items():
            reservas[clave + (c,)] = r
    fallos, repetir = [], []

    def bajar(entrada, cadena):
        """La cadena de la homóloga en 00_source/homologs/ (si no está ya) -> su ruta, o None"""
        ruta = os.path.join(carpeta_h, homologas.fichero_cadena(entrada, cadena))
        if os.path.exists(ruta):
            return ruta
        try:
            with urllib.request.urlopen(homologas.URL_CADENA.format(entrada.lower(), cadena), timeout=60) as r:
                datos = r.read()
            if not datos.lstrip().startswith(b"data_") or b"_atom_site." not in datos:
                raise ValueError("no atoms")
        except RED_O_RESPUESTA as e:
            fallos.append(f"{entrada}:{cadena} ({getattr(e, 'reason', None) or e})")
            if not isinstance(e, ValueError) and not (isinstance(e, urllib.error.HTTPError) and e.code < 500):
                # la red o el servidor (no un 404 ni una cadena sin átomos): el siguiente review lo vuelve a probar
                repetir.append(fallos[-1])
            return None
        os.makedirs(carpeta_h, exist_ok=True)
        escribir_atomico(ruta, datos)
        return ruta

    for (entrada, cadena) in list(plantillas):
        if not bajar(entrada, cadena):
            del plantillas[(entrada, cadena)]
    # Un cluster con algún metal sin ligando en todas sus plantillas (8A6T B y 8BEW B, el mismo cryo-EM): las
    # siguientes de otros grupos, hasta una que los tenga todos
    for (_, codigo, c), r in reservas.items():
        completos = [homologas.cluster_completo(os.path.join(carpeta_h, homologas.fichero_cadena(*x)), codigo,
                                                plantillas[x].get("s")) for x in r["elegidas"] if x in plantillas]
        if True in completos or False not in completos:  # alguna bien, o ninguna con el cluster en lo que se alinea
            continue
        for p in r["mas"]:
            ruta = bajar(p["entrada"], p["cadena"])
            if not ruta:
                continue
            anadir(p, c)
            if homologas.cluster_completo(ruta, codigo, p.get("s")):
                break
    escribir_json(os.path.join(carpeta, homologas.FICHERO),
                  {"version": homologas.VERSION, "pdb": os.path.basename(pdb), "secuencias": secuencias,
                   "aciertos": {c: len(hs) for c, hs in aciertos.items()},
                   "plantillas": list(plantillas.values()), "fallos": fallos, "repetir": bool(repetir)}, indent=1)
    if fallos:
        print(f"Could not download {', '.join(fallos)} (homologous structures): the review goes on without them")
    if not plantillas:
        return f"no homologous structure with metals or cofactors ({homologas.FICHERO})"
    codigos = sorted({k for p in plantillas.values() for k in p["ligandos"]})
    return (f"{len(plantillas)} chains of homologous structures with {', '.join(codigos)} "
            f"({homologas.CARPETA}/)")



def revisadas(accesos):
    """¿Están todos esos accesos de UniProt revisados (Swiss-Prot)? Sin red: sí (no se busca nada más)"""
    try:
        with urllib.request.urlopen(fuente.consulta_revisadas([a.split("-")[0] for a in accesos]), timeout=30) as r:
            hay = {x.get("primaryAccession") for x in json.loads(r.read().decode("utf-8")).get("results") or []}
    except RED_O_RESPUESTA:
        return True
    return all(a.split("-")[0] in hay for a in accesos)



class _SinRedirigir(urllib.request.HTTPRedirectHandler):
    """Sin seguir las redirecciones (la búsqueda de péptidos de UniProt da su Location en http://)"""
    def redirect_request(self, *args, **kwargs):
        return None



def buscar_peptidos(seq):
    """La entrada de UniProtKB más idéntica a la secuencia entre las que tienen más de sus péptidos (UniProt peptide
    search, fuente.peptidos): un trabajo por péptido, todo como mucho fuente.ESPERA_PEPTIDOS -> {"buscados",
    "con_entradas", "sin_respuesta", "mejor": fuente.mejor_por_peptidos o None}. OSError si no contesta ninguno"""
    peps = fuente.peptidos(seq)
    abrir = urllib.request.build_opener(_SinRedirigir).open
    fin = time.time() + fuente.ESPERA_PEPTIDOS

    def plazo():  # cada petición, como mucho 20 s y nunca pasado el tiempo de la búsqueda
        return max(1.0, min(20.0, fin - time.time()))

    # Enviar y esperar en el mismo bucle: el servicio a veces contesta 503 o no contesta al enviar, y ese péptido se
    # vuelve a enviar en la vuelta siguiente
    por_enviar, trabajos, resultados, vacios, fallos = list(peps), {}, {}, {}, []
    while (por_enviar or trabajos) and time.time() < fin:
        for p in list(por_enviar):
            datos = urllib.parse.urlencode({"peps": p, "lEQi": "off", "spOnly": "off"}).encode()
            try:
                with abrir(urllib.request.Request(fuente.URL_PEPTIDOS, data=datos), timeout=plazo()) as r:
                    donde = r.headers.get("Location")
            except urllib.error.HTTPError as e:  # sin redirigir, un 303 llega como error
                donde = e.headers.get("Location") if e.code in (301, 302, 303) else None
                if not donde:
                    fallos.append(str(e))
                    if e.code < 500:  # no es que esté ocupado: ese péptido no se busca
                        por_enviar.remove(p)
            except RED as e:
                fallos.append(str(getattr(e, "reason", None) or e))
                donde = None
            if donde:
                trabajos[p] = re.sub(r"^http://", "https://", donde)
                por_enviar.remove(p)
        for p, url in list(trabajos.items()):
            try:
                with abrir(url, timeout=plazo()) as r:
                    accesos = [a for a in r.read().decode("utf-8").strip().split(",") if a] if r.status == 200 \
                        else None
                # vacía: ninguna entrada lo tiene o (a veces, con el servicio lento) aún no: se cree a la segunda
                vacios[p] = vacios.get(p, 0) + (accesos == [])
                if accesos or vacios[p] >= 2:
                    resultados[p] = accesos
                    del trabajos[p]
            except urllib.error.HTTPError as e:
                if e.code not in (302, 303, 503):  # 303 o 503: aún no ha acabado
                    del trabajos[p]
            except RED:  # a veces no contesta (o corta) y luego sí
                pass
        if por_enviar or trabajos:
            time.sleep(5)
    if peps and not resultados:  # se apunta como error: el siguiente review lo vuelve a probar
        raise OSError(f"no answer in {fuente.ESPERA_PEPTIDOS} s" + (f", {fallos[-1]}" if fallos else ""))
    candidatas = fuente.candidatas_peptidos(resultados)
    mejor = None
    if candidatas:
        with urllib.request.urlopen(fuente.URL_ACCESOS.format(",".join(a for a, _ in candidatas)), timeout=60) as r:
            mejor = fuente.mejor_por_peptidos(seq, json.loads(r.read().decode("utf-8")), dict(candidatas))
    return {"buscados": len(peps), "con_entradas": sum(1 for v in resultados.values() if v),
            "sin_respuesta": len(trabajos) + len(por_enviar), "mejor": mejor}



def aplicar_a_mano(cadenas, a_mano):
    """La UniProt que eligió el usuario para cada cadena (--uniprot A=P15207, fuente.uniprot_a_mano), y lo dice. True
    si cambió algo (hay que reescribir identity.json)"""
    if not a_mano:
        return False
    cambiado, faltan = fuente.uniprot_a_mano(cadenas, a_mano)
    for c in faltan:
        print(f"--uniprot {c}={a_mano[c]}: {c} is not a protein chain of the model (it has "
              f"{', '.join(sorted(cadenas)) or 'none'}): not used")
    puestas = [f"{c} = UniProt {a}" for c, a in a_mano.items() if c in cadenas]
    if puestas:
        print(f"Chosen with --uniprot: {', '.join(puestas)} (in {proyecto.SOURCE}/{fuente.FICHERO_IDENTIDAD})")
    return cambiado



def identificar_cadenas(pdb, carpeta, a_mano=None):
    """
    Sin DBREF (un modelo de otro, de AlphaFold, un sistema ya montado): cada cadena de proteína por su secuencia, la
    exacta en UniParc y las parecidas en la búsqueda por secuencia del RCSB (estructuras y AlphaFold DB), con lo que
    es cada una (data.rcsb.org). -> 00_source/identity.json (fuente.FICHERO_IDENTIDAD) y los accesos de UniProt de
    las cadenas que se identifican, para bajarlos. Si ya se buscaron estas secuencias, no se vuelve a buscar. a_mano:
    {cadena: acceso} de --uniprot, que manda sobre la elegida por la secuencia (también en lo buscado antes)
    """
    try:
        secuencias = fuente.secuencias_cadenas(su.residuos(su.leer_pdb(pdb)))
    except (OSError, ValueError):
        return []
    if not secuencias:
        return []
    destino = os.path.join(carpeta, fuente.FICHERO_IDENTIDAD)
    try:
        with open(destino) as f:
            hecho = json.load(f)
        # la búsqueda de péptidos que falló (el servicio no contestó) se repite
        if {c: x["secuencia"] for c, x in hecho["cadenas"].items()} == secuencias and \
                hecho.get("version") == fuente.VERSION_IDENTIDAD and not any(
                    (x.get("peptidos") or {}).get("error") for x in hecho["cadenas"].values()):
            if aplicar_a_mano(hecho["cadenas"], a_mano):
                escribir_json(destino, hecho, indent=1)
            print(f"Chains identified by their sequence before: "
                  f"{', '.join(fuente.identificacion_corta(hecho['cadenas']))} ({proyecto.SOURCE}/"
                  f"{fuente.FICHERO_IDENTIDAD}, delete it to search again)")
            return list(dict.fromkeys(a for x in hecho["cadenas"].values() for a in (
                x.get("uniprot"), x.get("canonica"), (x.get("homologa") or {}).get("acceso"))
                + tuple(m["acceso"] for m in fuente.mas_largas(x)) if a))
    except (OSError, ValueError, KeyError, TypeError):
        pass

    pedir = pedir_json

    cadenas, buscadas = {}, {}
    try:
        for c, seq in secuencias.items():
            if seq in buscadas:  # copias de la misma proteína: una búsqueda
                cadenas[c] = dict(cadenas[buscadas[seq]], igual_que=buscadas[seq])
                continue
            buscadas[seq] = c
            uniparc = fuente.resumen_uniparc(pedir(fuente.URL_UNIPARC.format(fuente.md5_secuencia(seq))))
            if uniparc and len(uniparc["activos"]) > 1:
                uniparc["revisadas"] = [r.get("primaryAccession") for r in (pedir(fuente.consulta_revisadas(
                    uniparc["activos"])).get("results") or [])]
            if uniparc and not uniparc["activos"]:  # solo en UniParc: de dónde viene (RefSeq, PDB, EMBL...)
                try:
                    uniparc["bases"] = fuente.resumen_bases(pedir(fuente.URL_UNIPARC_BASES.format(uniparc["upi"])))
                except RED_O_RESPUESTA:  # no hace falta para lo demás
                    pass
            # Estructuras en grupos de secuencias al 95 % (unas pocas de cada uno: las parecidas son proteínas
            # distintas) y modelos de AlphaFold DB
            aciertos = fuente.aciertos_por_grupo(pedir(fuente.URL_RCSB_SECUENCIA, fuente.consulta_secuencia(
                seq, agrupar=True))) + fuente.aciertos_rcsb(pedir(fuente.URL_RCSB_SECUENCIA, fuente.consulta_secuencia(
                    seq, "computational", fuente.ACIERTOS_AFDB)))
            cadenas[c] = {"secuencia": seq, "uniparc": uniparc, "rcsb": aciertos, "buscada": True}
        ids = sorted({h["entidad"] for x in cadenas.values() for h in x["rcsb"]})
        detalles = {}
        for i in range(0, len(ids), 100):
            detalles.update(fuente.detalles_entidades(pedir(fuente.URL_RCSB_GRAPHQL,
                                                            fuente.consulta_entidades(ids[i:i + 100]))))
    except RED_O_RESPUESTA as e:  # sin red o un servicio caído: el review sigue sin saber qué es
        print(f"The file has no header and its chains could not be identified by sequence "
              f"({getattr(e, 'reason', None) or e}): the review will not know what they are")
        return []
    contadas = {}
    for c, x in cadenas.items():
        for h in x["rcsb"]:
            h.update(detalles.get(h["entidad"]) or {})
        x["secuencia"] = secuencias[c]
        # Varias UniProt que la secuencia no distingue (el receptor de andrógenos humano, de rata y de chimpancé): las
        # estructuras de cada una en todo el PDB, para elegir la de más (en los aciertos solo hay unas pocas de cada)
        candidatas = fuente.candidatas_uniprot(x) if not x.get("igual_que") else []
        if len(candidatas) > 1:
            for a in candidatas:
                if a not in contadas:
                    try:
                        contadas[a] = int(pedir(fuente.URL_RCSB_SECUENCIA, fuente.consulta_por_uniprot(a))
                                          .get("total_count") or 0)
                    except (RED_O_RESPUESTA + (TypeError, ValueError)):
                        contadas[a] = None
            x["estructuras_uniprot"] = {a: contadas[a] for a in candidatas if contadas.get(a) is not None}
        x["uniprot"], x["como"] = fuente.elegir_uniprot(x)
        if not x["uniprot"] and not x.get("igual_que"):
            # Ni la secuencia exacta en UniProtKB ni nada al >= 95 % en el RCSB: sus péptidos en toda UniProtKB
            print(f"Chain {c}: not in UniProtKB with this exact sequence and nothing at >= "
                  f"{fuente.MISMA_PROTEINA * 100:.0f}% in the RCSB. Searching UniProtKB for its peptides "
                  f"(UniProt peptide search, up to {fuente.ESPERA_PEPTIDOS} s)")
            try:
                x["peptidos"] = buscar_peptidos(x["secuencia"])
            except RED_O_RESPUESTA as e:
                x["peptidos"] = {"error": str(getattr(e, "reason", None) or e)}
                print(f"  could not search ({x['peptidos']['error']})")
            x["uniprot"], x["como"] = fuente.elegir_uniprot(x)
        if x["como"] in ("rcsb", "peptidos") and not x.get("igual_que"):
            # La UniProt de una estructura parecida es la canónica: el modelo puede ser de otra isoforma (KRAS4B)
            try:
                iso = fuente.elegir_isoforma(x["secuencia"], fuente.isoformas(pedir(
                    fuente.URL_ISOFORMAS.format(x["uniprot"]))))
            except RED_O_RESPUESTA:
                iso = None
            if iso and iso != x["uniprot"]:
                x["canonica"], x["uniprot"] = x["uniprot"], iso
        if not x.get("igual_que"):
            # Sin UniProt revisada: la homóloga revisada más parecida (sitios de unión, residuos catalíticos y
            # cofactores que la entrada propia, de TrEMBL o de UniParc, no tiene)
            candidatas = fuente.candidatas_homologas(x)[:20]
            propia = (x["uniprot"] or "").split("-")[0]  # una isoforma: la canónica
            try:
                revisadas = {r.get("primaryAccession") for r in pedir(fuente.consulta_revisadas(
                    ([propia] if propia else []) + [a for a, _ in candidatas])).get("results") or []} \
                    if candidatas else set()
            except RED_O_RESPUESTA:
                revisadas = set()
            if propia not in revisadas:
                acc, h = next(((a, h) for a, h in candidatas if a in revisadas), (None, None))
                if acc:
                    x["homologa"] = {"acceso": acc, "identidad": h["identidad"], "entidad": h["entidad"],
                                     "cobertura": round(fuente.cobertura(h), 2)}
    for c, x in cadenas.items():
        if x.get("igual_que"):
            x.update({k: cadenas[x["igual_que"]].get(k)
                      for k in ("uniprot", "como", "canonica", "homologa", "peptidos", "estructuras_uniprot")
                      if cadenas[x["igual_que"]].get(k)})
    aplicar_a_mano(cadenas, a_mano)
    escribir_json(destino, {"pdb": os.path.basename(pdb), "version": fuente.VERSION_IDENTIDAD, "cadenas": cadenas},
                  indent=1)
    print(f"Chains identified by their sequence (UniParc, RCSB): "
          f"{', '.join(fuente.identificacion_corta(cadenas))} "
          f"({proyecto.SOURCE}/{fuente.FICHERO_IDENTIDAD}, review.txt SOURCE)")
    # de una isoforma, también la canónica (dónde está la proteína y su familia: fuente.en_linea), la homóloga, y
    # la UniProt más larga de la misma secuencia de una estructura (la CutC de 1128 de la de 792: los extremos)
    return list(dict.fromkeys(a for x in cadenas.values() for a in (
        x["uniprot"], x.get("canonica"), (x.get("homologa") or {}).get("acceso"))
        + tuple(m["acceso"] for m in fuente.mas_largas(x)) if a))



def isoformas_dbref(pdb, meta, carpeta):
    """Con DBREF a la canónica de UniProt, ¿es el modelo de otra isoforma? (4DST es KRAS4B y su DBREF dice P01116,
    KRAS4A). Si una cadena tiene al menos fuente.ISOFORMA_DIFERENCIAS residuos distintos de la canónica que el SEQADV
    no explica, la isoforma que más se parece -> 00_source/isoforms.json (y se baja su entrada). No se repite si el PDB
    no cambia. Lo que se devuelve va a la línea "Downloaded" (None si nada)"""
    destino = os.path.join(carpeta, fuente.FICHERO_ISOFORMAS)
    huella = sha256(pdb)
    try:
        with open(destino) as f:
            if json.load(f).get("sha256") == huella:
                return None
    except (OSError, ValueError):
        pass
    secuencias, inactivas = {}, {}
    for acc in fuente.accesos_uniprot(meta):
        datos = leer_json(os.path.join(carpeta, fuente.CARPETA_UNIPROT, f"{acc}.json"), tipo=dict)
        if datos is None:
            continue
        if fuente.inactiva(datos) is not None:  # ya no está en UniProt: la entrada en que se dividió, por secuencia
            inactivas[acc] = fuente.inactiva(datos)
        else:
            secuencias[acc] = (datos.get("sequence") or {}).get("value") or ""
    if any(not secuencias.get(acc) and acc not in inactivas for acc in fuente.accesos_uniprot(meta)):
        # sin la entrada de alguna canónica (no se pudo bajar) no se sabe: sin isoforms.json, el siguiente review lo
        # mira otra vez (antes se apuntaba sin esa cadena y no se repetía)
        return None
    try:
        lista = su.residuos(su.leer_pdb(pdb))
        difs = fuente.diferencias_dbref(meta, lista, secuencias, su.faltan_465(pdb))
    except (OSError, ValueError):
        return None
    cadenas, vistas, candidatas = {}, {}, {}
    if inactivas:  # 1D3Z: P62988 (ubiquitina) se dividió en P0CG47, P0CG48, P62979 y P62987
        del_modelo = fuente.secuencias_cadenas(lista)
        for destinos in inactivas.values():
            for otra in destinos:
                if otra in candidatas:
                    continue
                try:
                    with urllib.request.urlopen(fuente.URL_UNIPROT.format(otra), timeout=30) as r:
                        datos = r.read()
                    candidatas[otra] = (datos, (json.loads(datos.decode("utf-8")).get("sequence") or {})
                                        .get("value") or "")
                except RED_O_RESPUESTA:
                    return None  # sin red: el siguiente review lo intenta
        for ref in meta.get("referencias") or []:
            c, acc = ref.get("cadena"), ref.get("acceso")
            if ref.get("base") != "UNP" or acc not in inactivas or c not in del_modelo or c in cadenas:
                continue
            opciones = [(a, candidatas[a][1]) for a in inactivas[acc] if a in candidatas and candidatas[a][1]]
            elegida = (fuente.elegir_isoforma(del_modelo[c], opciones) if len(opciones) > 1
                       else (opciones[0][0] if opciones else None))
            if elegida:
                cadenas[c] = {"canonica": acc, "isoforma": elegida, "inactiva": inactivas[acc],
                              "distintos": len(del_modelo[c]) - fuente.iguales(del_modelo[c], candidatas[elegida][1])}
    for c, d in sorted(difs.items()):
        if d["secuencia"] not in vistas:
            try:
                with urllib.request.urlopen(fuente.URL_ISOFORMAS.format(d["acceso"]), timeout=30) as r:
                    lista = fuente.isoformas(json.loads(r.read().decode("utf-8")))
            except RED_O_RESPUESTA:
                return None  # sin red o sin respuesta: el siguiente review lo intenta
            vistas[d["secuencia"]] = fuente.elegir_isoforma(d["secuencia"], lista)
        iso = vistas[d["secuencia"]]
        cadenas[c] = {"canonica": d["acceso"], "isoforma": iso if iso and iso != d["acceso"] else None,
                      "distintos": len(d["distintos"])}
    bajadas = []
    for iso in sorted({x["isoforma"] for x in cadenas.values() if x["isoforma"]}):
        fichero = os.path.join(carpeta, fuente.CARPETA_UNIPROT, f"{iso}.json")
        if os.path.exists(fichero):
            continue
        if iso in candidatas:  # ya bajada para elegirla
            escribir_atomico(fichero, candidatas[iso][0])
            bajadas.append(iso)
            continue
        try:
            with urllib.request.urlopen(fuente.URL_UNIPROT.format(iso), timeout=30) as r:
                datos = r.read()
            json.loads(datos.decode("utf-8"))
        except RED_O_RESPUESTA:
            return None
        escribir_atomico(fichero, datos)
        bajadas.append(iso)
    escribir_json(destino, {"pdb": os.path.basename(pdb), "sha256": huella, "cadenas": cadenas}, indent=1)
    otras = [f"{c} {x['isoforma']}" for c, x in sorted(cadenas.items()) if x["isoforma"] and "inactiva" not in x]
    nuevas = [f"{c} {x['isoforma']}" for c, x in sorted(cadenas.items()) if "inactiva" in x]
    return ", ".join((["isoform of " + ", ".join(otras)] if otras else [])
                     + ([f"inactive UniProt of the DBREF, instead {', '.join(nuevas)}"] if nuevas else [])) or None



def bajar_opm(meta, carpeta):
    """00_source/opm.json (+ opm_<pdbid>.pdb, las coordenadas orientadas): la entrada de OPM de esta estructura o, si
    no está y UniProt dice membrana, las de otras estructuras de la misma proteína y de su familia que tenga
    (fuente.candidatos_opm), hasta fuente.OPM_DESCARGAS distintas: el review evalúa cada una con el modelo y se queda
    con la que vale (fuente.orientacion_membrana). Si esta estructura no está, primero se baja el índice de OPM (todas
    sus entradas con sus nombres de UniProt: fuente.indice_opm), y con él las entradas de OPM de la misma proteína van
    primero y sin buscarlas una a una. Lo que se devuelve va a la línea "Downloaded": None si no hay nada que bajar,
    "error" si falló la red (se vuelve a probar en el siguiente review). Lo que se buscó se apunta y no se vuelve a
    buscar (un opm.json de una versión de antes, sí)"""
    destino = os.path.join(carpeta, fuente.FICHERO_OPM)
    candidatos = fuente.candidatos_opm(meta.get("codigo"), carpeta)
    hecho = fuente.leer_opms(carpeta)
    if (hecho is not None and hecho.get("version") == fuente.OPM_VERSION) or not candidatos:
        return None

    def pedir(ruta, espera=20):
        with urllib.request.urlopen(fuente.URL_OPM + ruta, timeout=espera) as r:
            return json.loads(r.read().decode("utf-8"))

    buscadas, entradas, por_id, indice = [], [], {}, None

    def buscar(pdbid, homologa):
        """La entrada de OPM de pdbid (y sus coordenadas): True si es esta estructura y ya no hace falta otra"""
        buscadas.append(pdbid)
        if indice and pdbid in indice:
            ids = [indice[pdbid]["id"]]
        elif indice:  # no es una entrada principal: como mucho, otra representación de una
            ids = []
        else:
            ids = [o["id"] for o in pedir(f"primary_structures?search={pdbid}").get("objects") or []
                   if o.get("pdbid") == pdbid]
        if not ids:  # una estructura que OPM tiene como otra representación de una principal
            tabla = pedir(f"secondary_representations?search={pdbid}").get("table") or {}
            ids = [o["primary_structure_id"] for o in tabla.get("objects") or []
                   if o.get("pdbid") == pdbid and o.get("primary_structure_id")]
        if not ids:
            return False
        if ids[0] in por_id:  # la misma entrada de OPM (7OFM es otra representación de 7OFO)
            por_id[ids[0]].setdefault("tambien", []).append(pdbid)
            return False
        entrada = pedir(f"primary_structures/{ids[0]}")
        archivo = None
        # esta estructura: sus coordenadas (las del modelo), o las de la principal de OPM. Otra: las de la principal
        # (la que OPM tiene por representativa: 7OFO, en nanodiscos, antes que 7OFM, en micelas)
        orden = (pdbid, entrada.get("pdbid")) if homologa is None else (entrada.get("pdbid"), pdbid)
        for p in dict.fromkeys(x for x in orden if x):
            try:
                with urllib.request.urlopen(fuente.URL_OPM_PDB.format(p), timeout=30) as r:
                    datos = r.read()
            except urllib.error.HTTPError:
                continue
            if b"\nATOM" in datos:
                escribir_atomico(os.path.join(carpeta, fuente.FICHERO_OPM_PDB.format(p)), datos)
                archivo = p
                break
        x = {"pdbid": pdbid, "archivo": archivo, "homologa": homologa, "entrada": entrada}
        if homologa is not None and archivo and archivo != pdbid:  # se usa la principal: se la nombra a ella
            x.update(pdbid=archivo, tambien=[pdbid])
        por_id[ids[0]] = x
        entradas.append(x)
        return homologa is None and bool(archivo)

    try:
        propia = candidatos[0] if candidatos[0][1] is None else None
        if not (propia and buscar(*propia)):  # esta estructura no está: el índice de OPM, y con él las demás
            try:
                indice = fuente.indice_opm(pedir(fuente.URL_OPM_INDICE[len(fuente.URL_OPM):], 90))
            except RED_O_RESPUESTA:  # sin él, una a una como antes
                indice = None
            for pdbid, homologa in fuente.candidatos_opm(meta.get("codigo"), carpeta, indice):
                if pdbid in buscadas:
                    continue
                if sum(1 for x in entradas if x["archivo"]) >= fuente.OPM_DESCARGAS:
                    break
                buscar(pdbid, homologa)
    except RED_O_RESPUESTA:  # sin red, OPM caído o una respuesta que no es JSON
        return "error"
    escribir_json(destino, {"version": fuente.OPM_VERSION, "buscadas": buscadas, "indice": indice is not None,
                            "entradas": entradas})
    if not entradas:
        return None
    return "OPM " + ", ".join(x["pdbid"].upper() + ((" (same protein)" if x["homologa"].get("misma") else
                                                     " (same family)") if x["homologa"] else "") for x in entradas)
