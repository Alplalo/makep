# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Afinidades medidas de cada ligando en ChEMBL (EBI, sin clave ni registro), para ponerlas al lado del ΔG de MM-GBSA.

El portal (Python 3.7, solo la biblioteca estándar) las busca en makep system review (sistema_red.bajar_datos) y, si
faltan, en makep report (`asegurar`): por la InChIKey del CCD del ligando (00_source/ccd/<ID>.cif) la molécula de
ChEMBL (la InChIKey entera y, si no está, la misma conectividad: los 14 primeros caracteres, otro estereoisómero o
protonación), por la UniProt de las cadenas las dianas de ChEMBL de esa proteína, y las actividades de la molécula
(Kd, Ki, IC50, EC50) -> 00_source/chembl/<ID>.json. Una molécula que no está también se apunta (no se vuelve a
buscar); un error del servidor se reintenta pasados REINTENTAR días.

Lo que se enseña (`medidas`): las de la proteína del proyecto, primero las de unión (assay_type B) y Kd > Ki > IC50 >
EC50, sin repetidas. pK = 9 - log10(valor en nM) y ΔG = -RT ln(10) pK (kcal/mol, a la temperatura de la dinámica): de
un IC50 o un EC50 no es una constante de disociación, y el ΔG de MM-GBSA no tiene la entropía ni la desolvatación
bien: compara el orden de una serie, no el valor.
"""

import datetime
import http.client
import json
import math
import os
import re
import urllib.error
import urllib.parse
import urllib.request

from utils import escribir_json, buscar_arriba, leer_review

URL_BASE = "https://www.ebi.ac.uk/chembl/api/data/"
URL_MOLECULA = URL_BASE + "molecule?molecule_structures__standard_inchi_key={}&format=json"
URL_CONECTIVIDAD = URL_BASE + "molecule?molecule_structures__standard_inchi_key__startswith={}&format=json&limit=20"
URL_DIANAS = URL_BASE + "target?target_components__accession={}&format=json&limit=100"
# Solo sobre las dianas del proyecto: sin filtro, un compuesto muy medido (un inhibidor de quinasas) pasa de 1000
# actividades y las de la proteína del proyecto podían no estar entre las primeras
URL_ACTIVIDADES = (URL_BASE + "activity?molecule_chembl_id={}&target_chembl_id__in={}"
                   "&standard_type__in=Kd,Ki,IC50,EC50&format=json&limit=1000")
URL_FICHA = "https://www.ebi.ac.uk/chembl/compound_report_card/{}/"
CARPETA = "chembl"          # en 00_source/
VERSION = 2                 # 2: actividades filtradas por las dianas del proyecto (las de la 1 podían faltar)
TIPOS = ("Kd", "Ki", "IC50", "EC50")
REINTENTAR = 7              # días tras un error del servidor
ESPERA = 30                 # s por petición
R_KCAL = 0.0019872036       # kcal/(mol K)
FUERA_DE_RANGO = "Outside typical range"
CAMPOS = ("activity_id", "assay_chembl_id", "assay_type", "assay_description", "standard_type", "standard_relation",
          "standard_value", "standard_units", "pchembl_value", "target_chembl_id", "target_pref_name",
          "target_organism", "assay_variant_mutation", "document_chembl_id", "document_year", "data_validity_comment")


def inchikey(ruta_ccd):
    """La InChIKey del CCD (_pdbx_chem_comp_descriptor) o None"""
    try:
        with open(ruta_ccd, errors="replace") as f:
            for linea in f:
                m = re.search(r"\bInChIKey\s+\S+\s+\S+\s+\"?([A-Z]{14}-[A-Z]{10}-[A-Z])\"?", linea)
                if m:
                    return m.group(1)
    except OSError:
        pass
    return None


def ruta(carpeta_fuente, resn):
    return os.path.join(carpeta_fuente, CARPETA, f"{resn}.json")


def _json(url):
    with urllib.request.urlopen(urllib.request.Request(url, headers={"Accept": "application/json"}),
                                timeout=ESPERA) as r:
        return json.loads(r.read().decode("utf-8"))


def accesos_base(accesos):
    """Los accesos de UniProt sin la isoforma (P01116-2 -> P01116: ChEMBL usa el canónico), sin repetir"""
    return list(dict.fromkeys(a.split("-")[0] for a in accesos if a))


def buscar(resn, ruta_ccd, accesos):
    """Lo de ChEMBL de un ligando: {"version", "fecha", "resn", "inchikey", "molecula", "nombre", "como", "accesos",
    "dianas": [{"id", "nombre", "tipo", "organismo"}], "actividades": [...]}. "molecula" None si no está. OSError si
    no hay red o el servidor falla"""
    clave = inchikey(ruta_ccd)
    res = {"version": VERSION, "fecha": datetime.date.today().isoformat(), "resn": resn, "inchikey": clave,
           "molecula": None, "nombre": None, "como": None, "accesos": accesos_base(accesos), "dianas": [],
           "actividades": []}
    if not clave:
        return res
    moleculas = _json(URL_MOLECULA.format(clave)).get("molecules") or []
    como = "inchikey"
    if not moleculas:
        moleculas = _json(URL_CONECTIVIDAD.format(clave[:14])).get("molecules") or []
        como = "connectivity"
    if not moleculas:
        return res
    # la molécula padre (sin sales) si la hay entre las encontradas, si no la primera
    padres = [(m.get("molecule_hierarchy") or {}).get("parent_chembl_id") for m in moleculas]
    mol = next((m for m in moleculas if m.get("molecule_chembl_id") in padres), moleculas[0])
    res.update({"molecula": mol.get("molecule_chembl_id"), "nombre": mol.get("pref_name"), "como": como})
    for acceso in res["accesos"]:
        for t in _json(URL_DIANAS.format(urllib.parse.quote(acceso))).get("targets") or []:
            if not any(d["id"] == t.get("target_chembl_id") for d in res["dianas"]):
                res["dianas"].append({"id": t.get("target_chembl_id"), "nombre": t.get("pref_name"),
                                      "tipo": t.get("target_type"), "organismo": t.get("organism"),
                                      "acceso": acceso})
    if not res["dianas"]:  # ninguna diana de ChEMBL para la proteína: nada que medir sobre ella
        return res
    datos = _json(URL_ACTIVIDADES.format(res["molecula"], ",".join(d["id"] for d in res["dianas"])))
    res["actividades"] = [{k: a.get(k) for k in CAMPOS} for a in datos.get("activities") or []]
    res["total"] = (datos.get("page_meta") or {}).get("total_count")
    return res


def cargar(carpeta_fuente, resn):
    """Lo apuntado de un ligando (00_source/chembl/<ID>.json) o None"""
    try:
        with open(ruta(carpeta_fuente, resn)) as f:
            return json.load(f)
    except (OSError, ValueError):
        return None


def hace_falta(carpeta_fuente, resn):
    """¿Hay que buscarlo? (no está, es de otra VERSION o fue un error hace más de REINTENTAR días)"""
    d = cargar(carpeta_fuente, resn)
    if not d or d.get("version") != VERSION:
        return True
    if d.get("error"):
        try:
            return (datetime.date.today() - datetime.date.fromisoformat(d["fecha"])).days >= REINTENTAR
        except (KeyError, ValueError):
            return True
    return False


def asegurar(carpeta_fuente, ligandos, accesos):
    """Busca en ChEMBL los ligandos (con su CCD en 00_source/ccd/) que aún no están en 00_source/chembl/.
    -> (hechos, fallos): nombres. Sin red, para en el primero"""
    hechos, fallos = [], []
    for resn in ligandos:
        ccd = os.path.join(carpeta_fuente, "ccd", f"{resn}.cif")
        if not os.path.exists(ccd) or not hace_falta(carpeta_fuente, resn):
            continue
        try:
            d = buscar(resn, ccd, accesos)
        except urllib.error.HTTPError as e:  # el servidor: se apunta y se reintenta otro día
            d = {"version": VERSION, "fecha": datetime.date.today().isoformat(), "resn": resn, "error": str(e)}
            fallos.append(f"{resn} ({e})")
        except (OSError, ValueError, http.client.HTTPException) as e:  # sin red (o cortada a mitad): los demás tampoco
            fallos.append(f"{resn} ({getattr(e, 'reason', None) or e})")
            break
        os.makedirs(os.path.join(carpeta_fuente, CARPETA), exist_ok=True)
        escribir_json(ruta(carpeta_fuente, resn), d, indent=1)
        if not d.get("error"):
            hechos.append(resn)
    return hechos, fallos


def accesos_proyecto(carpeta_fuente):
    """Las UniProt de las cadenas del proyecto: las referencias de cada cadena en 00_source/source.json (el review) o,
    si no, los .json de 00_source/uniprot/ con el nombre de un acceso (no los de familias) que no son la homóloga
    revisada de identity.json"""
    from fuente import es_acceso  # aquí, como en variante_proyecto
    try:
        with open(os.path.join(carpeta_fuente, "source.json")) as f:
            cadenas = (json.load(f).get("analisis") or {}).get("cadenas") or {}
        accesos = [r.get("acceso") for c in cadenas.values() for r in c.get("referencias") or []
                   if r.get("base") in ("UNP", "UniProt") and es_acceso(r.get("acceso"))]
        if accesos:
            return accesos_base(accesos)
    except (OSError, ValueError, AttributeError):
        pass
    homologas = set()
    try:
        with open(os.path.join(carpeta_fuente, "identity.json")) as f:
            texto = f.read()
        homologas = set(re.findall(r'"homologa":\s*\{[^{}]*?"acceso":\s*"([^"]+)"', texto))
    except OSError:
        pass
    try:
        ficheros = sorted(os.listdir(os.path.join(carpeta_fuente, "uniprot")))
    except OSError:
        return []
    return accesos_base(f[:-5] for f in ficheros if f.endswith(".json") and es_acceso(f[:-5])
                        and f[:-5] not in homologas)


# ------------------------------------------------------------------------------------------------ lo que se enseña
def _nm(a):
    """El valor en nM o None"""
    try:
        v = float(a.get("standard_value"))
    except (TypeError, ValueError):
        return None
    return v if (a.get("standard_units") or "") == "nM" and v > 0 else None


def medidas(datos):
    """Las medidas sobre la proteína del proyecto (sus dianas de ChEMBL), ordenadas: unión (B) primero, las exactas
    antes que las censuradas (>, <), Kd > Ki > IC50 > EC50, de mejor a peor dato; sin repetidas (tipo, valor,
    mutación). [{"tipo", "relacion", "nM", "pk", "ensayo", "mutacion", "diana", "documento", "año", "descripcion"}]"""
    if not datos or not datos.get("actividades"):
        return []
    dianas = {d["id"]: d for d in datos.get("dianas") or []}
    vistas, res = set(), []
    for a in datos["actividades"]:
        if a.get("target_chembl_id") not in dianas or a.get("standard_type") not in TIPOS:
            continue
        # ChEMBL marca los dudosos: fuera los errores (de transcripción, del autor, unidades), no "Outside typical
        # range" (un fragmento de Kd mM lo es), que se enseña con su marca
        comentario = a.get("data_validity_comment")
        if comentario and comentario != FUERA_DE_RANGO:
            continue
        nm = _nm(a)
        if nm is None:
            continue
        rel = a.get("standard_relation") or "="
        clave = (a["standard_type"], round(nm, 3), a.get("assay_variant_mutation"), "=" if rel == "~" else rel)
        if clave in vistas:
            continue
        vistas.add(clave)
        res.append({"tipo": a["standard_type"], "relacion": rel, "nM": nm, "pk": round(9 - math.log10(nm), 2),
                    "ensayo": a.get("assay_type"), "mutacion": a.get("assay_variant_mutation"),
                    "diana": dianas[a["target_chembl_id"]].get("nombre"),
                    "diana_tipo": dianas[a["target_chembl_id"]].get("tipo"),
                    "documento": a.get("document_chembl_id"), "año": a.get("document_year"),
                    "descripcion": a.get("assay_description"), "rango_raro": comentario == FUERA_DE_RANGO})
    orden_tipo = {t: i for i, t in enumerate(TIPOS)}
    # un valor exacto antes que uno censurado (> 10 uM), sea del tipo que sea: antes por el tipo primero, y un
    # Kd > 10 uM pasaba por delante de un Ki = 50 nM
    res.sort(key=lambda m: (m["ensayo"] != "B", m["diana_tipo"] != "SINGLE PROTEIN", m["relacion"] not in ("=", "~"),
                            orden_tipo[m["tipo"]], -(m["año"] or 0)))
    return res


def dg(pk, temperatura=298.15):
    """ΔG (kcal/mol) de una constante pK: -RT ln(10) pK"""
    return -R_KCAL * temperatura * math.log(10) * pk


def texto_valor(m):
    """'Kd 750 nM' / 'Kd ~1.1 mM' / 'IC50 > 10 uM'"""
    v, unidad = m["nM"], "nM"
    for factor, u in ((1e6, "mM"), (1e3, "uM")):
        if v >= factor:
            v, unidad = v / factor, u
            break
    rel = "" if m["relacion"] == "=" else (m["relacion"] if m["relacion"] == "~" else m["relacion"] + " ")
    return f"{m['tipo']} {rel}{v:.3g} {unidad}"


def texto_medida(m, temperatura=298.15):
    """'Kd 750 nM (pKd 6.12, ΔG -8.4 kcal/mol, G12D, CHEMBL4673313 2020)'"""
    partes = [f"p{m['tipo']} {m['pk']:.2f}"]
    if m["tipo"] in ("Kd", "Ki") and m["relacion"] in ("=", "~"):
        partes.append(f"ΔG {dg(m['pk'], temperatura):.1f} kcal/mol")
    if m.get("mutacion"):
        partes.append(m["mutacion"])
    if m.get("rango_raro"):
        partes.append("outside the typical range for ChEMBL")
    partes.append(" ".join(str(x) for x in (m.get("documento"), m.get("año")) if x))
    return f"{texto_valor(m)} ({', '.join(p for p in partes if p)})"


# ------------------------------------------------------------------------------------------------ report y compare
def carpeta_fuente(carpeta="."):
    """El 00_source/ del proyecto de esta carpeta (ella o hasta 4 por encima), o None"""
    return buscar_arriba(carpeta, "00_source", 4)


_RESIDUOS_MODELO = {}


def residuos_modelo(ruta):
    """{clave: resn} de la estructura de partida del build (la lee una vez por fichero y fecha)"""
    import sistema_utils as su
    llave = (ruta, os.path.getmtime(ruta))
    if llave not in _RESIDUOS_MODELO:
        _RESIDUOS_MODELO[llave] = {r["clave"]: r["resn"] for r in su.residuos(su.leer_pdb(ruta))}
    return _RESIDUOS_MODELO[llave]


def estado_carpeta(fuente, carpeta):
    """El estado de system.conf al que pertenece una carpeta del proyecto de esa 00_source (01_build/N1H,
    02_min/N1H, N1H/r1/prod...), o None (la base). Como proyecto.estado_de, sin el portal"""
    import sistema_utils as su
    raiz = os.path.dirname(os.path.abspath(fuente))
    try:
        todos = su.estados(su.leer_conf(su.ruta_conf(os.path.join(raiz, "01_build"))))
    except Exception:  # noqa: BLE001 (sin system.conf: la base)
        return None
    partes = os.path.relpath(os.path.realpath(carpeta), os.path.realpath(raiz)).split(os.sep)
    if partes[0] in ("01_build", "02_min") and len(partes) > 1 and partes[1] in todos:
        return partes[1]
    return partes[0] if partes[0] in todos else None


def variante_proyecto(fuente, estado=None):
    """Las mutaciones frente a UniProt de lo que simula el proyecto de esa 00_source, o de uno de sus estados
    ({"G12D"}; set() = la proteína natural), o None si no se sabe: las del modelo (review.json del build,
    fuente.variante) con lo que cambia [mutations] de su system.conf (A:12 = GLY la revierte; otro residuo, otra
    mutación). Una de [mutations] en un residuo que no era una mutación del modelo: el residuo de la estructura de
    partida en el número del modelo + el desfase de su cadena con UniProt (fuente.desfase_uniprot); sin desfase (otra
    numeración, sin DBREF) o sin el residuo, None (no se elige por variante)"""
    import sistema_utils as su
    from fuente import UNA_LETRA
    build = os.path.join(os.path.dirname(os.path.abspath(fuente)), "01_build")
    try:
        revision = leer_review(build)  # o el revision.json de antes
        modelo = {x["clave"]: x for x in (revision.get("fuente") or {}).get("variante") or []}
        desfases = (revision.get("fuente") or {}).get("desfase_uniprot") or {}
        c = su.conf_estado(su.leer_conf(su.ruta_conf(build)), estado)
    except Exception:  # noqa: BLE001 (sin review, sin system.conf o sin el estado: no se sabe)
        return None
    res = {k: (x["ref_resn"], x["ref_num"], x["resn"]) for k, x in modelo.items()}
    residuos = None
    for clave, valor in (c.get("mutations") or {}).items():
        obj = su.objetivo_mutacion(valor)
        if not obj:
            return None
        if clave in modelo:
            res[clave] = res[clave][:2] + (obj[1],)
            continue
        cadena, _, numero = clave.partition(":")
        if cadena not in desfases or not re.fullmatch(r"-?\d+", numero):
            return None
        if residuos is None:
            try:
                residuos = residuos_modelo(os.path.join(build, revision.get("pdb") or ""))
            except Exception:  # noqa: BLE001 (sin la estructura de partida)
                return None
        if clave not in residuos:
            return None
        res[clave] = (residuos[clave], int(numero) + desfases[cadena], obj[1])
    return {f"{UNA_LETRA.get(ref, 'X')}{num}{UNA_LETRA.get(r, 'X')}" for ref, num, r in res.values()
            if UNA_LETRA.get(r, r) != UNA_LETRA.get(ref, ref)}


def de_la_variante(m, variante):
    """¿Es la medida m de esa variante? (assay_variant_mutation de ChEMBL: None la natural, "G12D", "G12D,Q61H"...)"""
    suya = {x.strip().upper() for x in (m.get("mutacion") or "").replace(";", ",").split(",") if x.strip()}
    return suya == {x.upper() for x in variante}


def principal(fuente, resn, carpeta=None):
    """La medida que se enseña de un ligando y sus datos: (medida o None, datos o None). La primera de medidas de la
    variante que se simula (variante_proyecto, la del estado de la carpeta si es de uno), si hay alguna; si no, la
    primera (en 4DST, G12D revertido a la natural: una medida de la natural antes que una de G12D más reciente)"""
    if not fuente:
        return None, None
    datos = cargar(fuente, resn.split("#")[0])
    ms = medidas(datos)
    variante = variante_proyecto(fuente, estado_carpeta(fuente, carpeta) if carpeta else None) if ms else None
    if variante is not None:
        ms = [m for m in ms if de_la_variante(m, variante)] + [m for m in ms if not de_la_variante(m, variante)]
    return (ms[0] if ms else None), datos


def buscar_en_report(carpeta, ligandos):
    """makep report / compare: busca los que falten (el portal tiene red). Los errores no paran el informe"""
    fuente = carpeta_fuente(carpeta)
    if not fuente:
        return
    try:
        hechos, fallos = asegurar(fuente, list(dict.fromkeys(l.split("#")[0] for l in ligandos)),
                                  accesos_proyecto(fuente))
    except Exception as e:  # noqa: BLE001 (el informe sale igual)
        print(f"ChEMBL: not searched ({e})")
        return
    if hechos:
        print(f"ChEMBL: measured affinities of {', '.join(hechos)} in {os.path.relpath(fuente)}/{CARPETA}/")
    if fallos:
        print(f"ChEMBL: could not search {', '.join(fallos)}")
