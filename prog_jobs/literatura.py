# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Artículos sobre lo que hay en el sistema: makep system review --papers (no se hace si no se pide). En el portal (el
job no tiene red), con lo que el review ya bajó a 00_source/ (la UniProt de cada cadena, su código del PDB, si es de
membrana):

- las referencias de la entrada de UniProt (con lo que dice UniProt de cada una: estructura, función, mutagénesis...)
- búsquedas en Europe PMC (www.ebi.ac.uk/europepmc, sin clave): los artículos que citan la UniProt o el código del
  PDB (minería de textos de Europe PMC), y por sus nombres (los de UniProt y su locus, Rv1854c) en su organismo, en
  cualquiera, con sus sustratos y cofactores, con estructuras, con mecanismo y con simulaciones, y si es de membrana
  la composición de lípidos de su género (la de las micobacterias tiene artículos que se contradicen)

Cada artículo, en el tipo que le toca por su título, su resumen y el tipo de publicación (`tipo`): reviews,
estructura, reactividad, simulación, de todo un poco (dos de esos tres), inhibidores, membrana u otros ->
00_source/papers/<tipo>.txt (los más nuevos primero, con DOI, PMID y el enlace de Europe PMC, para buscarlos) y
papers.json (todo, con las búsquedas). Nada de esto cambia la propuesta del review: solo lo cuenta en GOOD TO KNOW
"""

import html
import http.client
import json
import os
import re
import urllib.parse
import urllib.request

import fuente
from utils import escribir_atomico, escribir_json

URL_EUROPEPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
URL_ARTICULO = "https://europepmc.org/article/{}/{}"
CARPETA = "papers"            # en 00_source/
FICHERO = "papers.json"
POR_BUSQUEDA = 25             # los más relevantes de cada búsqueda (Europe PMC los ordena por relevancia)
MAX_PROTEINAS = 3             # UniProt distintas que se buscan (un complejo grande: las primeras)
MAX_CODIGOS = 8               # códigos del PDB (la estructura y las parecidas) cuyos artículos se buscan

# (tipo, fichero, título): en este orden en el resumen
TIPOS = [("review", "reviews.txt", "Reviews"),
         ("structure", "structure.txt", "Structure (crystal, cryo-EM, NMR)"),
         ("mechanism", "reactivity.txt", "Reactivity and mechanism (catalysis, kinetics, electron and hydride "
                                         "transfer)"),
         ("simulation", "simulation.txt", "Simulation (MD, QM/MM, docking, DFT)"),
         ("mixed", "mixed.txt", "A bit of everything (two or more of structure, reactivity and simulation)"),
         ("inhibitors", "inhibitors.txt", "Inhibitors and drugs"),
         ("membrane", "membrane.txt", "Membrane and lipids"),
         ("other", "other.txt", "Other (genetics, physiology, omics...)")]
PATRONES = {   # un artículo es de un tipo si uno sale en su título o dos distintos en su resumen ("mechanism" o
    # "resolution" solos salen en cualquier resumen). '^' = al principio del título ("Structure of the NDH-2 - HQNO
    # inhibited complex")
    "structure": r"crystal structures?|cryo-?em|cryo-electron|x-ray (?:crystal|structure|diffraction)|crystallograph|"
                 r"structural (?:and functional )?(?:basis|insights?|characteri[sz]ation)|nmr structure|"
                 r"solution structure|^(?:the )?structures? of\b|"
                 r"structures? of [^.]{0,80}?(?:bound|in complex|complexed)|\d(?:\.\d+)? ?(?:å|angstrom)",
    "mechanism": r"catalytic (?:mechanism|cycle|oxidation|reduction)|reaction mechanism|enzym\w* mechanism|"
                 r"mechanism of (?:catalysis|quinone|electron|hydride|nadh|flavin|reduction)|catalysis|kinetics?\b|"
                 r"steady-state|hydride|electron transfer|proton transfer|isotope effect|stopped-flow|turnover|"
                 r"rate-limiting|transition state|redox potential|midpoint potential|ping-pong|ternary complex|"
                 r"quinone reduction|flavin reduction|enzymatic activity|substrate specificity|michaelis",
    "simulation": r"molecular dynamics|\bmd simulations?|simulations?\b|qm/mm|quantum mechanic|\bdft\b|"
                  r"density functional|docking|in silico|computational|free energy|force field",
    "inhibitors": r"inhibitors?\b|inhibition|\bdrugs?\b|antitubercular|antimycobacterial|antibacterial|"
                  r"antimicrobial|antibiotics?\b|\bic50\b|screening|lead compounds?|bactericidal",
    "membrane": r"membranes?\b|lipids?\b|bilayers?\b|phospholipid|cardiolipin|liposome|lipidom",
}
NUCLEO = ("structure", "mechanism", "simulation")
# Lo que dice UniProt de cada referencia (referencePositions) -> tipo
POSICIONES = [(r"X-RAY|ELECTRON MICROSCOPY|STRUCTURE BY NMR", "structure"),
              (r"CATALYTIC ACTIVITY|BIOPHYSICOCHEMICAL|MUTAGENESIS|ACTIVITY REGULATION|COFACTOR", "mechanism")]
TEMA_MEMBRANA = "membrane lipids of "   # la búsqueda de la composición de la membrana (busquedas)
_RE_ETIQUETA = re.compile(r"<[^>]+>")


def _limpio(texto):
    """Sin etiquetas HTML (<i>), entidades (&lt;) ni espacios de más"""
    t = html.unescape(_RE_ETIQUETA.sub("", html.unescape(texto or "")))
    return re.sub(r"\s+", " ", t).strip()


def _o(campo, terminos):
    """'(TITLE_ABS:"a" OR TITLE_ABS:"b")'"""
    return "(" + " OR ".join(f'{campo}:"{t}"' for t in terminos) + ")"


# ------------------------------------------------------------------------------------------------ qué se busca
def nombres_proteina(entrada):
    """Los nombres de una entrada de UniProt para buscarla: el recomendado y los alternativos (sin el nombre del gen
    al final: 'Type II NADH:quinone oxidoreductase Ndh' -> '... oxidoreductase'), los cortos y los locus (Rv1854c)"""
    desc = entrada.get("proteinDescription") or {}
    genes = [g for x in entrada.get("genes") or [] for g in [((x.get("geneName") or {}).get("value") or "")] if g]
    locus = [y.get("value") for x in entrada.get("genes") or []
             for y in (x.get("orderedLocusNames") or []) + (x.get("orfNames") or []) if y.get("value")]
    nombres = []
    for x in [desc.get("recommendedName")] + list(desc.get("alternativeNames") or []) + list(
            desc.get("submissionNames") or []):
        if not x:
            continue
        for n in [(x.get("fullName") or {}).get("value")] + [s.get("value") for s in x.get("shortNames") or []]:
            if not n:
                continue
            palabras = n.split()
            if len(palabras) > 1 and palabras[-1].lower() in {g.lower() for g in genes}:
                n = " ".join(palabras[:-1])
            if len(n) >= 4 and not n.lower().startswith(("uncharacterized", "putative uncharacterized")):
                nombres.append(n)
    nombres += [x for x in locus if re.fullmatch(r"[A-Za-z]+_?\d+[A-Za-z]?", x)]
    return list(dict.fromkeys(nombres))


def moleculas(entrada):
    """Sustratos de sus reacciones (sin H+, agua...) y cofactores de UniProt: ['menaquinone', 'NADH', 'FAD']"""
    res = []
    for c in entrada.get("comments") or []:
        if c.get("commentType") == "CATALYTIC ACTIVITY":
            for x in re.split(r"\s[+=]\s", (c.get("reaction") or {}).get("name") or ""):
                x = re.sub(r"^(an?|n|\d+)\s+", "", x.strip())
                if len(x) >= 4 and not re.fullmatch(r"H\(\+\)|H2O|O2|CO2|NAD\(P?\)\+?|NAD\(\+\)|NADP\(\+\)", x):
                    res.append(x)
        elif c.get("commentType") == "COFACTOR":
            res += [x.get("name") for x in c.get("cofactors") or [] if x.get("name")]
    # los productos (menaquinol, quinol) ya salen con su sustrato
    return [x for x in dict.fromkeys(res) if not re.search(r"quinol$|^a quinone$|^quinone$", x)][:6]


def busquedas(entradas, codigos=(), membrana=False):
    """[(tema, consulta de Europe PMC)] de las UniProt de las cadenas ({acceso: entrada JSON}), los códigos del PDB
    de la estructura y si es de membrana"""
    res = []
    generos = []
    for acc, e in list(entradas.items())[:MAX_PROTEINAS]:
        nombres = nombres_proteina(e)
        especie = " ".join(((e.get("organism") or {}).get("scientificName") or "").split()[:2])
        if especie and especie.split()[0] not in generos:
            generos.append(especie.split()[0])
        if not nombres:
            res.append((f"{acc} (cited)", f"ACCESSION_ID:{acc} AND ACCESSION_TYPE:uniprot"))
            continue
        q = _o("TITLE_ABS", nombres)
        corto = nombres[0]
        res.append((f"{corto} in {especie}" if especie else corto,
                    f"(ACCESSION_ID:{acc} AND ACCESSION_TYPE:uniprot) OR ({q} AND TITLE_ABS:\"{especie}\")"
                    if especie else f"(ACCESSION_ID:{acc} AND ACCESSION_TYPE:uniprot) OR {q}"))
        res.append((f"{corto} (any organism)", q))
        mol = moleculas(e)
        if mol:
            res.append((f"{corto} with {', '.join(mol)}", f"{q} AND {_o('TITLE_ABS', mol)}"))
        res.append((f"{corto}: structure", f"{q} AND (TITLE_ABS:\"crystal structure\" OR TITLE_ABS:\"cryo-EM\" OR "
                                          "TITLE_ABS:\"structural basis\" OR TITLE_ABS:\"structure of\")"))
        res.append((f"{corto}: mechanism", f"{q} AND (TITLE_ABS:mechanism OR TITLE_ABS:kinetics OR "
                                          "TITLE_ABS:catalytic OR TITLE_ABS:\"electron transfer\")"))
        res.append((f"{corto}: simulation", f"{q} AND (TITLE_ABS:\"molecular dynamics\" OR TITLE_ABS:\"QM/MM\" OR "
                                           "TITLE_ABS:simulation OR TITLE_ABS:docking)"))
    if codigos:
        res.append((f"PDB {', '.join(codigos)} (cited)",
                    "(" + " OR ".join(f"ACCESSION_ID:{c}" for c in codigos) + ") AND ACCESSION_TYPE:pdb"))
    if membrana:
        for g in generos:
            # la composición de su membrana plasmática (en Mycobacterium, Brown 2023 y Kitzmiller 2024, que se
            # contradicen, entre 18)
            res.append((TEMA_MEMBRANA + g, f"TITLE_ABS:\"{g}\" AND (TITLE_ABS:\"plasma membrane\" OR "
                                                  "TITLE_ABS:\"inner membrane\" OR TITLE_ABS:\"cytoplasmic membrane\") "
                                                  "AND (TITLE_ABS:\"phospholipid\" OR TITLE_ABS:\"lipid composition\" "
                                                  "OR TITLE_ABS:\"lipidome\")"))
    return res


def referencias_uniprot(entradas):
    """{PMID: [lo que dice UniProt de él]} de las referencias de las entradas"""
    res = {}
    for e in entradas.values():
        for r in e.get("references") or []:
            c = r.get("citation") or {}
            if c.get("id") and (c.get("citationType") or "").startswith("journal"):
                res.setdefault(str(c["id"]), []).extend(r.get("referencePositions") or [])
    return res


# ------------------------------------------------------------------------------------------------ portal (red)
def europepmc(consulta, n=POR_BUSQUEDA, timeout=60):
    """(total, [resultados de Europe PMC con resumen]) de una consulta"""
    url = URL_EUROPEPMC + "?" + urllib.parse.urlencode({"query": consulta, "format": "json", "resultType": "core",
                                                         "pageSize": n})
    with urllib.request.urlopen(url, timeout=timeout) as r:
        datos = json.loads(r.read().decode("utf-8"))
    return datos.get("hitCount") or 0, (datos.get("resultList") or {}).get("result") or []


def articulo(x):
    """Lo que se guarda de un resultado de Europe PMC"""
    tipos_pub = [t.lower() for t in ((x.get("pubTypeList") or {}).get("pubType") or [])]
    revista = ((x.get("journalInfo") or {}).get("journal") or {}).get("medlineAbbreviation") or \
        ((x.get("journalInfo") or {}).get("journal") or {}).get("title") or x.get("bookOrReportDetails", {}).get(
            "publisher") or ("preprint" if x.get("source") == "PPR" else "")
    return {"titulo": _limpio(x.get("title")).rstrip("."), "autores": _limpio(x.get("authorString")).rstrip("."),
            "revista": _limpio(revista),
            "año": x.get("pubYear"), "pmid": x.get("pmid"), "doi": x.get("doi"), "fuente": x.get("source"),
            "id": x.get("id"), "citas": x.get("citedByCount") or 0, "abierto": x.get("isOpenAccess") == "Y",
            "tipos_pub": tipos_pub, "resumen": _limpio(x.get("abstractText"))[:3000], "por": [], "uniprot": []}


def buscar(entradas, codigos=(), membrana=False, pedir=europepmc):
    """Todas las búsquedas y las referencias de UniProt -> {"busquedas": [...], "articulos": [...], "fallos": [...]}.
    Los repetidos (la misma PMID, DOI o título: un preprint y su artículo) van juntos, con todas sus búsquedas"""
    por_clave, articulos, hechas, fallos = {}, [], [], []

    def anadir(x, tema):
        a = articulo(x)
        claves = [k for k in (a["pmid"] and f"pmid:{a['pmid']}", a["doi"] and f"doi:{a['doi'].lower()}",
                              a["titulo"] and "t:" + re.sub(r"\W+", "", a["titulo"].lower())) if k]
        previo = next((por_clave[k] for k in claves if k in por_clave), None)
        if previo is None:
            articulos.append(a)
            previo = a
        elif previo["fuente"] == "PPR" and a["fuente"] != "PPR":  # el artículo publicado antes que su preprint
            por = previo["por"]
            previo.clear()
            previo.update(a, por=por)
        for k in claves:
            por_clave[k] = previo
        if tema not in previo["por"]:
            previo["por"].append(tema)
        return previo

    refs = referencias_uniprot(entradas)
    for tema, consulta in busquedas(entradas, codigos, membrana) + (
            [("UniProt references", "(" + " OR ".join(f"EXT_ID:{p}" for p in list(refs)[:50]) + ") AND SRC:MED")]
            if refs else []):
        try:
            total, resultados = pedir(consulta)
        except (OSError, ValueError, http.client.HTTPException) as e:
            fallos.append(f"{tema} ({getattr(e, 'reason', None) or e})")
            if not isinstance(e, ValueError) and not hechas:
                break  # sin red: las demás tampoco
            continue
        hechas.append({"tema": tema, "consulta": consulta, "total": total, "traidos": len(resultados)})
        for x in resultados:
            a = anadir(x, tema)
            if tema == "UniProt references" and a.get("pmid") in refs:
                a["uniprot"] = list(dict.fromkeys(a["uniprot"] + refs[a["pmid"]]))
    for a in articulos:
        a["tipos"], a["tipo"] = clasificar(a)
    return {"busquedas": hechas, "articulos": articulos, "fallos": fallos}


# ------------------------------------------------------------------------------------------------ clasificar
def clasificar(a):
    """(etiquetas, tipo) de un artículo: las de PATRONES que salen en su título o su resumen (y lo que dice UniProt
    de él), y el tipo de su fichero: review; membrana si solo lo encontró la búsqueda de los lípidos; si no, lo que
    diga el título, luego UniProt y luego el resumen: de todo un poco con dos o más de estructura, reactividad y
    simulación, la que tenga, o inhibidores o membrana; si no, otros. Primero el título: un artículo de inhibidores
    habla de su mecanismo en el resumen, y uno de estructura de su catálisis"""
    titulo, resumen_ = a["titulo"].lower(), a["resumen"].lower()
    en_titulo = [t for t, p in PATRONES.items() if re.search(p, titulo)]
    en_resumen = [t for t, p in PATRONES.items() if len({m.group(0) for m in re.finditer(p, resumen_)}) >= 2]
    de_uniprot = [t for p, t in POSICIONES if any(re.search(p, x) for x in a.get("uniprot") or [])]
    etiquetas = [t for t in PATRONES if t in en_titulo + en_resumen + de_uniprot]
    if any("review" in t for t in a["tipos_pub"]) or re.search(r"\breview\b|\bperspective\b|\boverview\b", titulo):
        return etiquetas, "review"
    if a.get("por") and all(p.startswith(TEMA_MEMBRANA) for p in a["por"]):
        return etiquetas, "membrane"
    for grupo in (en_titulo, de_uniprot, en_resumen):
        nucleo = [t for t in NUCLEO if t in grupo]
        if len(nucleo) >= 2:
            return etiquetas, "mixed"
        if nucleo:
            return etiquetas, nucleo[0]
        for t in ("inhibitors", "membrane"):
            if t in grupo:
                return etiquetas, t
    return etiquetas, "other"


# ------------------------------------------------------------------------------------------------ ficheros
def escribir(res, carpeta, fecha):
    """00_source/papers/<tipo>.txt y papers.json -> {tipo: cuántos}"""
    destino = os.path.join(carpeta, CARPETA)
    os.makedirs(destino, exist_ok=True)
    for _, fichero, _ in TIPOS:  # los de una búsqueda anterior que ahora no tienen nada
        if os.path.exists(os.path.join(destino, fichero)):
            os.remove(os.path.join(destino, fichero))
    cuenta = {}
    for tipo, fichero, titulo in TIPOS:
        lista = sorted([a for a in res["articulos"] if a["tipo"] == tipo],
                       key=lambda a: (-(int(a["año"]) if str(a["año"] or "").isdigit() else 0), -a["citas"]))
        if not lista:
            continue
        cuenta[tipo] = len(lista)
        lin = [f"{titulo}: {len(lista)} paper{'s' if len(lista) != 1 else ''} about the system (makep system review "
               f"--papers, {fecha}. Europe PMC and UniProt)",
               "Newest first. 'found by' = the search that found it (papers.json has every search). makep does not "
               "read them: they are for you to look up", "=" * 120]
        for a in lista:
            ids = " · ".join(x for x in (f"doi:{a['doi']}" if a["doi"] else "",
                                         f"PMID {a['pmid']}" if a["pmid"] else "", f"cited {a['citas']}",
                                         "open access" if a["abierto"] else "") if x)
            lin += ["", f"{a['año'] or '?'}  {a['titulo']}",
                    f"      {a['autores']}{'. ' + a['revista'] if a['revista'] else ''}",
                    f"      {ids}",
                    f"      {URL_ARTICULO.format(a['fuente'] or 'MED', a['id'])}" if a.get("id") else None,
                    f"      found by: {', '.join(a['por'])}"
                    + (f" · also: {', '.join(t for t in a['tipos'] if t != tipo)}"
                       if [t for t in a["tipos"] if t != tipo] else "")
                    + (f" · UniProt: {', '.join(a['uniprot'])}" if a["uniprot"] else "")]
        # en ASCII: se leen con vi en el cluster
        escribir_atomico(os.path.join(destino, fichero), fuente.a_ascii("\n".join(x for x in lin if x is not None)
                                                                        + "\n"))
    escribir_json(os.path.join(destino, FICHERO), dict(res, fecha=fecha, cuenta=cuenta), indent=1, ensure_ascii=False)
    return cuenta


def leer(carpeta):
    """papers.json de 00_source/papers/ (o None)"""
    try:
        with open(os.path.join(carpeta, CARPETA, FICHERO)) as f:
            return json.load(f)
    except (OSError, ValueError):
        return None


def resumen(cuenta):
    """'5 reviews, 8 structure, 12 reactivity...'"""
    nombres = {"review": "reviews", "mechanism": "reactivity", "mixed": "a bit of everything"}
    return ", ".join(f"{cuenta[t]} {nombres.get(t, t)}" for t, _, _ in TIPOS if cuenta.get(t))


def texto_nota(datos, carpeta_rel="00_source"):
    """La nota de review.txt (GOOD TO KNOW) de una búsqueda hecha (papers.json) o None"""
    if not datos or not datos.get("cuenta"):
        return None
    n = sum(datos["cuenta"].values())
    return (f"papers about the system (makep system review --papers, {datos.get('fecha') or '?'}): {n} in "
            f"{carpeta_rel}/{CARPETA}/ ({resumen(datos['cuenta'])}), one txt per type, newest first, with DOI and "
            "link. makep does not use them: they are for you to read")
