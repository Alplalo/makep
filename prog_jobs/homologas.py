# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Metales, clusters y cofactores que le faltan al modelo según estructuras homólogas del PDB (el método de AlphaFill,
Hekkelman et al. 2023, Nature Methods: lo que tienen las homólogas, llevado al modelo superponiendo su sitio). No se
añade nada: el review lo propone con su evidencia y el comando de makep system review --transplant que lo copia.

Portal (red, Python 3.7, sin numpy), en el review:
- Búsqueda por secuencia del RCSB de cada cadena del modelo (estructuras experimentales con IDENTIDAD_BUSQUEDA o
  más), qué es cada una y qué ligandos tiene (data.rcsb.org).
- Qué ligandos cuentan: los metales y clusters inorgánicos (un metal y nada de carbono en su fórmula del CCD) y los
  cofactores orgánicos de la lista de PDBe (CoFactor database: FAD, NAD, SAM, hemo, PLP... y sus análogos). Los
  demás (sustratos, inhibidores, aditivos) no: son una elección del que simula, no algo que le falta a la proteína.
- Por cada tramo de la cadena que se parece a otras y cada ligando, las POR_LIGANDO estructuras más parecidas (y de
  mejor resolución): de cada una, solo su cadena (ModelServer del RCSB) -> 00_source/homologs/<código>_<cadena>.cif,
  y 00_source/homologs.json con lo que se buscó y se bajó. De cada cadena bajada cuentan todos sus ligandos, no solo
  el que la eligió. Si en todas las de un cluster alguno de sus metales no tiene ligando (un cryo-EM con el cluster
  girado respecto a sus Cys), hasta RESERVA más, una por grupo de secuencias, hasta una que los tenga todos.

Job (el review, sin red): para cada copia de esos ligandos en cada homóloga:
- su sitio (residuos de su cadena a menos de CORTE_SITIO) en el modelo, por un alineamiento local de las secuencias;
- la cadena principal de esos residuos superpuesta sobre la del modelo: RMSD local;
- lo que lo une en la homóloga (los dadores de un metal) o lo toca (un cofactor), y si es el mismo aminoácido en el
  modelo;
- choques con la cadena principal del modelo (un sitio cerrado o que no es el mismo) y si el modelo ya tiene algo ahí.
Las que pasan los umbrales (calibrados con modelos de AlphaFold de proteínas cuyo cofactor se conoce: tests/
benchmark_homologs.py) se juntan por sitio del modelo: cada sitio vacío es una propuesta, con cuántas estructuras lo
dicen y la mejor para copiarlo.
"""

import json
import os
import re

import fuente
import sistema_utils as su
import trasplante

FICHERO = "homologs.json"     # en 00_source/: lo que se buscó y se bajó (búsqueda, plantillas, ligandos)
CARPETA = "homologs"          # en 00_source/: <código>_<cadena>.cif, la cadena de cada homóloga con sus ligandos
VERSION = 4                   # homologs.json de otra versión: se vuelve a buscar (2: todos los ligandos de cada
#                               cadena bajada y la reserva de los clusters. 3: la fórmula de cada ligando. 4: las
#                               quinonas que no están en la lista de PDBe, MQ8 y MQ9, y el tipo de cada quinona)
URL_CADENA = ("https://models.rcsb.org/v1/{}/atoms?auth_asym_id={}&encoding=cif&copy_all_categories=false"
              "&model_nums=1")
URL_COFACTORES = "https://www.ebi.ac.uk/pdbe/api/pdb/compound/cofactors"
FICHERO_COFACTORES = "pdbe_cofactors.json"   # en 00_source/homologs/: las clases de cofactores de PDBe

IDENTIDAD_BUSQUEDA = 0.25     # identidad mínima de la búsqueda (la de AlphaFill)
EVALUE = 0.1
GRUPOS = 100                  # grupos de secuencias (95 %) de la búsqueda
MIEMBROS = 15                 # entidades de cada grupo que se miran (sus ligandos)
POR_LIGANDO = 3               # estructuras por tramo de la cadena y ligando
MAX_PLANTILLAS = 24           # cadenas que se bajan por cadena del modelo, como mucho
RESERVA = 4                   # cadenas más que se bajan para un cluster si las elegidas tienen algún metal sin ligando

CORTE_SITIO = trasplante.CORTE_SITIO   # Å: residuos del sitio de un ligando
CONTACTO = 3.5                # Å: residuos que tocan un cofactor (ponía 4,0, pero otro CONTACTO = 3,5 más abajo
#                               lo pisaba al cargar el módulo: el benchmark se midió con 3,5)
ALINEADOS_SITIO = 0.7         # fracción del sitio que tiene que estar en el alineamiento
MIN_SITIO = 4                 # residuos del sitio alineados, como mínimo
RMSD_LOCAL = 2.0              # Å: cadena principal del sitio superpuesta (su núcleo)
NUCLEO = 0.6                  # fracción del sitio que tiene que quedar en el núcleo de la superposición
DADORES_MIN = 3               # átomos de la proteína que unen un metal en la homóloga (un sitio de verdad, no un ion
#                               de la disolución pegado a la superficie)
CONTACTOS_IGUALES = 0.4       # fracción de los residuos que tocan un cofactor que son el mismo aminoácido
CHOQUES_MAX = 2               # átomos del ligando a menos de trasplante.CHOQUE de la cadena principal del modelo
MISMO_SITIO = 4.0             # Å entre centros (de los metales, o del ligando) para ser el mismo sitio
OCUPADO = 2.5                 # Å: un metal del modelo así de cerca de un metal colocado -> ya está
ENCIMA = 2.0                  # Å: un átomo del modelo así de cerca de uno de un cofactor colocado lo ocupa
SOLAPE = 0.25                 # fracción de los átomos del cofactor colocado con algo del modelo encima


# ------------------------------------------------------------------------------------------------ portal
def consulta_busqueda(seq):
    """Cuerpo de la búsqueda por secuencia del RCSB: estructuras experimentales parecidas (desde IDENTIDAD_BUSQUEDA),
    en grupos de secuencias iguales al 95 % (una proteína con 1000 estructuras es un grupo: las demás no se pierden
    detrás de ella)"""
    cuerpo = fuente.consulta_secuencia(seq, "experimental", GRUPOS)
    cuerpo["query"]["parameters"].update({"identity_cutoff": IDENTIDAD_BUSQUEDA, "evalue_cutoff": EVALUE})
    cuerpo["request_options"].update({"group_by": {"aggregation_method": "sequence_identity",
                                                   "similarity_cutoff": 95},
                                      "group_by_return_type": "groups"})
    return cuerpo


def aciertos_agrupados(datos):
    """Los aciertos de consulta_busqueda (fuente.aciertos_rcsb), MIEMBROS de cada grupo como mucho, con su grupo"""
    res = []
    for g in (datos or {}).get("group_set") or []:
        for h in fuente.aciertos_rcsb({"result_set": (g.get("result_set") or [])[:MIEMBROS]}, sin_huecos=False):
            h["grupo"] = g.get("identifier")
            res.append(h)
    return res


def consulta_detalles(ids):
    """Cuerpo de la consulta a data.rcsb.org/graphql de cada entidad: sus cadenas, su entrada (método, resolución,
    átomos) y los ligandos de la entrada con sus cadenas y su fórmula"""
    return {"query": '{ polymer_entities(entity_ids: [%s]) { rcsb_id rcsb_polymer_entity { pdbx_description } '
                     'rcsb_entity_source_organism { ncbi_scientific_name } '
                     'rcsb_polymer_entity_container_identifiers { auth_asym_ids } '
                     'entry { rcsb_id exptl { method } rcsb_entry_info { resolution_combined deposited_atom_count } '
                     'nonpolymer_entities { pdbx_entity_nonpoly { comp_id name } '
                     'rcsb_nonpolymer_entity_container_identifiers { auth_asym_ids } '
                     'nonpolymer_comp { chem_comp { formula } } } } } }'
                     % ", ".join(json.dumps(i) for i in ids)}


def detalles(datos):
    """{entidad: {"entrada", "cadenas", "descripcion", "organismo", "metodo", "resolucion", "atomos", "ligandos":
    [{"codigo", "nombre", "cadenas", "formula"}]}} de la respuesta de consulta_detalles"""
    res = {}
    for e in ((datos or {}).get("data") or {}).get("polymer_entities") or []:
        if not e:
            continue
        entrada = e.get("entry") or {}
        info = entrada.get("rcsb_entry_info") or {}
        ligandos = []
        for x in entrada.get("nonpolymer_entities") or []:
            nonpoly = x.get("pdbx_entity_nonpoly") or {}
            if not nonpoly.get("comp_id"):
                continue
            ligandos.append({"codigo": nonpoly["comp_id"], "nombre": nonpoly.get("name"),
                             "cadenas": (x.get("rcsb_nonpolymer_entity_container_identifiers") or {}).get(
                                 "auth_asym_ids") or [],
                             "formula": (((x.get("nonpolymer_comp") or {}).get("chem_comp") or {}).get("formula")
                                         or "")})
        res[e.get("rcsb_id")] = {
            "entrada": entrada.get("rcsb_id"),
            "cadenas": (e.get("rcsb_polymer_entity_container_identifiers") or {}).get("auth_asym_ids") or [],
            "descripcion": (e.get("rcsb_polymer_entity") or {}).get("pdbx_description"),
            "organismo": next((o.get("ncbi_scientific_name") for o in e.get("rcsb_entity_source_organism") or []
                               if o.get("ncbi_scientific_name")), None),
            "metodo": next((x.get("method") for x in entrada.get("exptl") or [] if x.get("method")), None),
            "resolucion": (info.get("resolution_combined") or [None])[0],
            "atomos": info.get("deposited_atom_count"), "ligandos": ligandos}
    return res


_RE_ELEMENTO = re.compile(r"([A-Z][a-z]?)(\d*)")


def elementos(formula):
    """{elemento en mayúsculas: número} de una fórmula del CCD ('C10 H16 N5 O13 P3', 'Fe4 S4', 'Zn 2')"""
    res = {}
    for parte in (formula or "").split():
        m = _RE_ELEMENTO.fullmatch(parte)
        if m:
            res[m.group(1).upper()] = res.get(m.group(1).upper(), 0) + int(m.group(2) or 1)
    return res


def leer_cofactores(datos):
    """{código del CCD: clase} de la lista de cofactores de PDBe (compound/cofactors: cada clase con el cofactor y
    sus análogos)"""
    res = {}
    for clase, grupos in (datos or {}).items():
        for g in grupos or []:
            for codigo in g.get("cofactors") or []:
                res.setdefault(codigo, clase)
    return res


def tipo_quinona(ligando, cofactores):
    """'menaquinone', 'ubiquinone' o 'plastoquinone' (fuente.QUINONAS) por su clase de PDBe o por su nombre del CCD
    (la lista de PDBe solo tiene MQ7 de las menaquinonas: MQ8 y MQ9 por el nombre), o None"""
    texto = f"{cofactores.get(ligando['codigo']) or ''} {ligando.get('nombre') or ''}".lower()
    return next((q for q in fuente.QUINONAS if q in texto), None)


def categoria(ligando, cofactores):
    """"metal" (un metal y sin carbono: iones y clusters como el [4Fe-4S]), "quinona" (menaquinona, ubiquinona,
    plastoquinona: el sustrato de una quinona oxidorreductasa, que no se propone pero se dice dónde va), "cofactor"
    (de la lista de PDBe) o None (sustratos, inhibidores, aditivos, aguas: no se buscan. Ni Na+ y K+: en la dinámica se
    cambian por los de la disolución, que makep pone)"""
    codigo = ligando["codigo"]
    if codigo in su.AGUAS_CCD or codigo in su.ADITIVOS:
        return None
    el = elementos(ligando.get("formula"))
    if el and set(el) & (su.ELEMENTOS_METAL - su.ALCALINOS) and "C" not in el:
        return "metal"
    if tipo_quinona(ligando, cofactores):
        return "quinona"
    if codigo in cofactores:
        return "cofactor"
    return None


def _tramos(aciertos):
    """Agrupa los aciertos por el tramo de la cadena del modelo al que se parecen (un dominio): cada uno va con el
    primer tramo con el que comparte la mitad del más largo (una ferredoxina de 50 residuos dentro de una enzima de
    300 es otro tramo). -> [índice del tramo de cada acierto]"""
    tramos, de = [], []
    for h in aciertos:
        a, b = h["q_ini"] or 0, h["q_fin"] or 0
        for i, (x, y) in enumerate(tramos):
            comun = min(b, y) - max(a, x) + 1
            if comun >= 0.5 * max(b - a + 1, y - x + 1):
                tramos[i] = (min(a, x), max(b, y))
                de.append(i)
                break
        else:
            tramos.append((a, b))
            de.append(len(tramos) - 1)
    return de


def es_cluster(ligando):
    """Un ligando con más de un metal en su fórmula del CCD ([4Fe-4S], [2Fe-2S]...): cada metal tiene su ligando"""
    return sum(n for el, n in elementos(ligando.get("formula")).items() if el in su.ELEMENTOS_METAL) > 1


def elegir(aciertos, dets, cofactores, reserva=None):
    """Las cadenas de estructuras homólogas que se bajan para una cadena del modelo: por cada tramo de la cadena y
    cada ligando que cuenta (categoria), las POR_LIGANDO más parecidas (y de mejor resolución), hasta MAX_PLANTILLAS.
    Cada una con todos los ligandos de su cadena que cuentan (9MQX B, elegida por su FES, tiene los dos [4Fe-4S] de
    una ferredoxina bien unidos, que en las elegidas por el [4Fe-4S], 8A6T B y 8BEW B, tienen Fe sin Cys).
    reserva: un dict que se llena con {(tramo, código): {"elegidas": [(entrada, cadena)], "mas": [plantilla]}} de los
    clusters (es_cluster): las siguientes, una por grupo de secuencias, por si las elegidas tienen algún metal sin
    ligando. -> [{"entrada", "cadena", "entidad", "identidad", "q", "grupo", "ligandos": {código: categoría},
    "frecuencia": {código: [estructuras de su grupo que lo tienen, estructuras de su grupo]}, ...}]"""
    aciertos = sorted(aciertos, key=lambda h: (-h["identidad"], (dets.get(h["entidad"]) or {}).get("resolucion")
                                               or 99))
    de = _tramos(aciertos)
    # Cuántas estructuras de cada grupo (secuencias al 95 %) tienen cada ligando: un cofactor lo tienen casi todas, un
    # metal de la cristalización o un inhibidor, una
    del_grupo = {}
    for h in aciertos:
        d = dets.get(h["entidad"])
        if d and d["cadenas"]:
            del_grupo.setdefault(h.get("grupo"), []).append(
                {lig["codigo"] for lig in d["ligandos"] if set(lig["cadenas"]) & set(d["cadenas"])})

    def plantilla(h, d, cadena):
        """La cadena de una homóloga con todos sus ligandos que cuentan"""
        p = {"entrada": d["entrada"], "cadena": cadena, "entidad": h["entidad"], "identidad": h["identidad"],
             "q": [h["q_ini"], h["q_fin"]], "s": [h.get("s_ini"), h.get("s_fin")], "descripcion": d["descripcion"],
             "organismo": d["organismo"],
             "metodo": d["metodo"], "resolucion": d["resolucion"], "grupo": h.get("grupo"), "ligandos": {},
             "nombres": {}, "frecuencia": {}, "formulas": {}, "quinonas": {}}
        grupo = del_grupo.get(h.get("grupo")) or []
        for lig in d["ligandos"]:
            cat = categoria(lig, cofactores)
            if cat and cadena in lig["cadenas"]:
                p["ligandos"][lig["codigo"]] = cat
                p["nombres"][lig["codigo"]] = lig["nombre"]
                p["formulas"][lig["codigo"]] = lig["formula"]
                p["frecuencia"][lig["codigo"]] = [sum(1 for x in grupo if lig["codigo"] in x), len(grupo)]
                if tipo_quinona(lig, cofactores):
                    p["quinonas"][lig["codigo"]] = tipo_quinona(lig, cofactores)
        return p

    por_clave, plantillas = {}, {}
    for h, tramo in zip(aciertos, de):
        d = dets.get(h["entidad"])
        if not d or not d["cadenas"] or (d["metodo"] or "").upper().startswith("SOLUTION"):
            continue  # RMN: sin metales ni cofactores colocados con la precisión de un cristal (y varios modelos)
        for lig in d["ligandos"]:
            cat = categoria(lig, cofactores)
            if not cat or not set(lig["cadenas"]) & set(d["cadenas"]):
                continue
            cadena = next(c for c in d["cadenas"] if c in lig["cadenas"])
            lista = por_clave.setdefault((tramo, lig["codigo"]), [])
            if any(x[0] == d["entrada"] for x in lista):
                continue
            if len(lista) >= POR_LIGANDO:
                if reserva is not None and es_cluster(lig):
                    r = reserva.setdefault((tramo, lig["codigo"]), {"elegidas": lista, "mas": []})
                    grupos = {plantillas[x]["grupo"] for x in lista if x in plantillas} | {
                        x["grupo"] for x in r["mas"]}
                    if h.get("grupo") not in grupos and len(r["mas"]) < RESERVA:
                        r["mas"].append(plantilla(h, d, cadena))
                continue
            lista.append((d["entrada"], cadena))
            if (d["entrada"], cadena) not in plantillas:
                plantillas[(d["entrada"], cadena)] = plantilla(h, d, cadena)
    orden = sorted(plantillas.values(), key=lambda p: (-p["identidad"], p["resolucion"] or 99))
    return orden[:MAX_PLANTILLAS]


def por_formula(datos, pesados):
    """Los cofactores de las estructuras homólogas (homologs.json) con esos átomos pesados ({elemento: n}): para
    decir qué es un ligando con un nombre que no es el suyo (MOL con los pesados del FAD). -> [(código, nombre)]"""
    res = {}
    for p in (datos or {}).get("plantillas") or []:
        for codigo, f in (p.get("formulas") or {}).items():
            el = {e: n for e, n in elementos(f).items() if e not in ("H", "D")}
            if el == pesados:
                res.setdefault(codigo, (p.get("nombres") or {}).get(codigo))
    return sorted(res.items())


def cluster_completo(ruta, codigo, tramo=None):
    """Si en la cadena bajada (ruta) cada metal de cada copia del cluster tiene un ligando (coordinacion). tramo:
    [inicio, fin] de la secuencia de la homóloga que se alinea con la cadena del modelo (s de la plantilla): solo
    cuentan las copias que toca (9SW6 G tiene 11 [4Fe-4S] bien unidos, y con el modelo solo se alinea uno de sus
    dominios). None si no se puede leer o no hay ninguna copia que cuente"""
    try:
        lista = su.residuos(su.leer_pdb(ruta))
    except (OSError, ValueError):
        return None
    ini, fin = tramo if tramo and None not in tramo else (None, None)
    copias = []
    for r in lista:
        if r["resn"] != codigo:
            continue
        if ini is not None:
            suya = su.esfera(_pesados(r))  # cada residuo por su esfera, no por su primer átomo
            cerca = [x for x in lista if x["tipo"] == "proteina" and x["atomos"][0].get("seq")
                     and not su.lejanas(suya, su.esfera(x["atomos"]), CONTACTO)
                     and any(su.distancia(a, b) < CONTACTO for a in x["atomos"] for b in _pesados(r))]
            if not any(ini <= x["atomos"][0]["seq"] <= fin for x in cerca):
                continue
        copias.append(r)
    if not copias:
        return None
    return all(x[0] == x[1] for x in (coordinacion(r, lista) for r in copias))


def fichero_cadena(entrada, cadena):
    """Nombre del fichero de la cadena de una homóloga en 00_source/homologs/ (las cadenas de mmCIF distinguen
    mayúsculas: a y A son dos)"""
    return f"{entrada.lower()}_{cadena}{'_' if cadena.islower() else ''}.cif"


def leer(carpeta):
    """homologs.json de 00_source/ (o None)"""
    try:
        with open(os.path.join(carpeta, FICHERO)) as f:
            datos = json.load(f)
    except (OSError, ValueError):
        return None
    return datos if datos.get("version") == VERSION else None


# ------------------------------------------------------------------------------------------------ job
def _letra(r):
    return fuente.una_letra(r["resn"])


def _mismo(a, b):
    return fuente.MISMO.get(a["resn"], a["resn"]) == fuente.MISMO.get(b["resn"], b["resn"])


def _centro(atomos):
    return [sum(a[e] for a in atomos) / len(atomos) for e in ("x", "y", "z")]


def _pesados(r):
    return [a for a in r["atomos"] if a.get("elemento") not in ("H", "D")]


def coordinacion(copia, lista_t):
    """[metales de la copia con algún N, O o S de otro residuo (la proteína, la SAM del Fe único de un radical SAM, un
    agua) a menos de su.CORTE_METAL, metales]: en 8A6T B, dos Fe de un [4Fe-4S] sin nada y otro con dos Cys (un
    cryo-EM con el cluster girado respecto a sus Cys) = [2, 4]. Una copia sin metales (un cofactor): [0, 0]"""
    metales = [a for a in _pesados(copia) if a.get("elemento", "").upper() in su.ELEMENTOS_METAL]
    if not metales:
        return [0, 0]
    suya = su.esfera(metales)
    cerca = [b for r in lista_t if r is not copia and r["atomos"]
             and not su.lejanas(suya, su.esfera(r["atomos"]), su.CORTE_METAL)
             for b in r["atomos"] if b.get("elemento", "").upper() in ("N", "O", "S")]
    return [sum(1 for m in metales if any(su.distancia(m, b) <= su.CORTE_METAL for b in cerca)), len(metales)]


def dadores(copia, prot_t):
    """[(residuo de la homóloga, átomo, distancia)] de los N, O y S de la proteína a menos de su.CORTE_METAL de un
    metal de la copia (los que lo unen)"""
    metales = [a for a in _pesados(copia) if a.get("elemento", "").upper() in su.ELEMENTOS_METAL]
    if not metales:
        return []
    suya = su.esfera(metales)
    res = []
    for r in prot_t:
        if not r["atomos"] or su.lejanas(suya, su.esfera(r["atomos"]), su.CORTE_METAL):
            continue
        for b in r["atomos"]:
            if b.get("elemento", "").upper() not in ("N", "O", "S"):
                continue
            d = min(su.distancia(m, b) for m in metales)
            if d <= su.CORTE_METAL:
                res.append((r, b["nombre"], round(d, 2)))
    return res


def ocupante(atomos, metales, otros_m):
    """Lo que el modelo ya tiene donde iría el colocado ("SF4 B:1108"), o None. Un metal: otro metal a menos de OCUPADO
    de los suyos (la SAM unida al Fe único de un [4Fe-4S] no lo ocupa). Un cofactor: algo con átomos encima de al
    menos SOLAPE de los suyos (un análogo también lo ocupa)"""
    for o in otros_m:
        suyos = _pesados(o)
        if metales:
            if any(su.distancia(a, b) < OCUPADO for a in metales for b in suyos
                   if b.get("elemento", "").upper() in su.ELEMENTOS_METAL):
                return f"{o['resn']} {o['clave']}"
        elif sum(1 for a in atomos if any(su.distancia(a, b) < ENCIMA for b in suyos)) >= SOLAPE * len(atomos):
            return f"{o['resn']} {o['clave']}"
    return None


def evaluar(copia, cat, rs_t, pares, por_clave_m, fijos, otros_m):
    """
    Una copia de un ligando de una homóloga sobre el modelo. rs_t: residuos de su cadena. pares:
    trasplante.alinear_local_cadenas.
    fijos: átomos pesados de la proteína del modelo. otros_m: ligandos e iones del modelo.
    -> {"acepta", "motivo", "rmsd", "sitio", "alineados_sitio", "dadores", "contactos", "choques", "ocupado",
    "centro", "atomos", "residuos" (del modelo: los que lo unen o lo tocan)}
    """
    prot_t = {"_": rs_t}
    claves = trasplante.sitio(copia, prot_t)
    res = {"acepta": False, "sitio": len(claves)}
    if not claves:
        res["motivo"] = "no protein near it"
        return res
    por_clave_t = {r["clave"]: r for r in rs_t}
    emparejados = [k for k in claves if k in pares]
    res["alineados_sitio"] = len(emparejados)
    if len(emparejados) < max(MIN_SITIO, ALINEADOS_SITIO * len(claves)):
        res["motivo"] = f"site not in the alignment ({len(emparejados)} of {len(claves)} residues)"
        return res
    por_residuo = {}
    for k in emparejados:
        rt, rm = por_clave_t[k], por_clave_m[pares[k]]
        for nombre in trasplante.ATOMOS_SITIO:
            a, b = su.atomo(rt, nombre), su.atomo(rm, nombre)
            if a and b:
                por_residuo.setdefault(k, []).append(((a["x"], a["y"], a["z"]), (b["x"], b["y"], b["z"])))
    rr, tt, rmsd, nucleo = trasplante.superponer_nucleo(por_residuo, RMSD_LOCAL, NUCLEO, MIN_SITIO)
    res["rmsd"] = round(rmsd, 2)
    res["nucleo"] = len(nucleo)
    res["rmsd_todos"] = round(fuente.superponer([a for k in por_residuo for a, _ in por_residuo[k]],
                                                [b for k in por_residuo for _, b in por_residuo[k]])[2], 2)
    atomos = []
    for a in _pesados(copia):
        x, y, z = fuente.aplicar({"R": rr, "t": tt}, a["x"], a["y"], a["z"])
        atomos.append(dict(a, x=x, y=y, z=z))
    res["atomos"] = [(a["nombre"], a["elemento"], round(a["x"], 3), round(a["y"], 3), round(a["z"], 3))
                     for a in atomos]
    metales = [a for a in atomos if a.get("elemento", "").upper() in su.ELEMENTOS_METAL]
    res["centro"] = [round(v, 2) for v in _centro(metales or atomos)]
    # Lo que lo une (metal) o lo toca (cofactor), en la homóloga y en el modelo
    lista_d = dadores(copia, rs_t)
    por_res = {}
    for r, nombre, d in lista_d:
        por_res.setdefault(r["clave"], (r, []))[1].append(nombre)
    res["dadores"] = [{"t": k, "resn_t": r["resn"], "atomos": ns, "m": pares.get(k),
                       "resn_m": por_clave_m[pares[k]]["resn"] if k in pares else None,
                       "igual": k in pares and _mismo(r, por_clave_m[pares[k]]),
                       "lateral": any(n not in trasplante.CADENA_PRINCIPAL for n in ns)}
                      for k, (r, ns) in por_res.items()]
    toca = []
    if cat != "metal":
        suyos = _pesados(copia)
        suya = su.esfera(suyos)
        toca = [r for r in rs_t if r["atomos"] and not su.lejanas(suya, su.esfera(r["atomos"]), CONTACTO)
                and any(su.distancia(a, b) < CONTACTO for a in suyos for b in _pesados(r))]
    res["contactos"] = len(toca)
    res["contactos_iguales"] = sum(1 for r in toca if r["clave"] in pares and _mismo(r, por_clave_m[pares[r["clave"]]]))
    res["residuos"] = list(dict.fromkeys(
        [x["m"] for x in res["dadores"] if x["m"]] + [pares[r["clave"]] for r in toca if r["clave"] in pares]))
    # Choques con la cadena principal del modelo (las cadenas laterales se pueden mover: trasplante copia las que
    # unen el metal y las que chocan)
    principal = [b for b in fijos if b["nombre"] in ("N", "CA", "C", "O")]
    malos = trasplante.choques(atomos, principal)
    res["choques"] = len({id(a) for _, a, _ in malos})
    res["peor"] = round(min(d for d, _, _ in malos), 2) if malos else None
    # ¿Ya está en el modelo? (un ligando o un ion donde iría)
    res["ocupado"] = ocupante(atomos, metales, otros_m)
    # Umbrales
    laterales = [x for x in res["dadores"] if x["lateral"]]
    n_dadores = sum(len(x["atomos"]) for x in res["dadores"])
    if rmsd > RMSD_LOCAL:
        res["motivo"] = f"site backbone RMSD {rmsd:.1f} Å"
    elif cat == "metal" and n_dadores < DADORES_MIN:
        res["motivo"] = f"bound by {n_dadores} protein atom{'s' if n_dadores != 1 else ''} in the template"
    elif cat == "metal" and [x for x in res["dadores"] if x["t"] not in nucleo]:
        res["motivo"] = "the residues that bind it are not where they are in the template (" + ", ".join(
            f"{x['resn_t']} {x['t']}" for x in res["dadores"] if x["t"] not in nucleo) + ")"
    elif cat == "metal" and not all(x["igual"] for x in laterales):
        res["motivo"] = "not the same residues bind it in the model (" + ", ".join(
            f"{x['resn_t']} {x['t']} -> {x['resn_m'] or 'gap'}" for x in laterales if not x["igual"]) + ")"
    elif cat == "cofactor" and toca and res["contactos_iguales"] < CONTACTOS_IGUALES * len(toca):
        # (una quinona no: su bolsillo es hidrofóbico y cambia mucho entre especies. En el Ndh de Mtb, la MQ8 de 9PXK
        # y la UQ5 de 4G73, en el sitio de los inhibidores de 12KE y 9MQZ, tocan 2 de 7 y 2 de 6 residuos iguales)
        res["motivo"] = f"{res['contactos_iguales']} of {len(toca)} contact residues the same"
    elif res["choques"] > CHOQUES_MAX:
        res["motivo"] = f"{res['choques']} atoms clash with the backbone of the model"
    else:
        res["acepta"] = True
        res["motivo"] = ""
    return res


def analizar(lista_m, carpeta_fuente):
    """
    Lo que las homólogas de 00_source/homologs.json tienen y al modelo le falta.
    -> {"sitios": [sitio], "evaluadas": [cada copia evaluada], "plantillas": n, "fallos": [...]} o None si no se
    buscó. sitio: {"cadena", "categoria", "codigos": {código: n}, "nombre", "residuos", "dadores": [...], "apoyos":
    [evaluadas que lo dicen, la mejor primero], "entradas": n, "ocupado": None}
    """
    datos = leer(carpeta_fuente)
    if not datos:
        return None
    prot_m = trasplante._proteina(lista_m)
    por_clave_m = {r["clave"]: r for r in lista_m}
    fijos = [a for rs in prot_m.values() for r in rs for a in _pesados(r)]
    otros_m = [r for r in lista_m if r["tipo"] not in ("proteina", "agua")]
    # cada cadena buscada con las del modelo que tienen su secuencia (sus copias: un homodímero, una copia nueva)
    por_secuencia = {}
    for c, rs in prot_m.items():
        por_secuencia.setdefault("".join(_letra(r) for r in rs), []).append(c)
    buscadas = datos.get("secuencias") or {}
    evaluadas, fallos, alineados = [], [], {}
    for p in datos.get("plantillas") or []:
        ruta = os.path.join(carpeta_fuente, CARPETA, fichero_cadena(p["entrada"], p["cadena"]))
        try:
            lista_t = su.residuos(su.leer_pdb(ruta))
        except (OSError, ValueError) as e:
            fallos.append(f"{p['entrada']}:{p['cadena']} ({e})")
            continue
        rs_t = [r for r in lista_t if r["tipo"] == "proteina" and r["cadena"] == p["cadena"]]
        if not rs_t:
            fallos.append(f"{p['entrada']}:{p['cadena']} (no protein)")
            continue
        copias = [r for r in lista_t if r["resn"] in p["ligandos"] and r["tipo"] != "proteina"]
        for cm in p["de"]:
            for c in por_secuencia.get(buscadas.get(cm), []):
                # las copias de un homo-oligómero tienen la misma secuencia: un alineamiento
                clave = (p["entrada"], p["cadena"], buscadas.get(cm))
                if clave not in alineados:
                    alineados[clave] = fuente.alinear_local(trasplante._secuencia(rs_t),
                                                            trasplante._secuencia(prot_m[c]))[0]
                pares = {rs_t[i]["clave"]: prot_m[c][j]["clave"] for i, j in alineados[clave]}
                n = len(alineados[clave])
                iguales = sum(1 for i, j in alineados[clave] if _mismo(rs_t[i], prot_m[c][j]))
                for copia in copias:
                    ev = evaluar(copia, p["ligandos"][copia["resn"]], rs_t, pares, por_clave_m, fijos, otros_m)
                    ev.update({"plantilla": p["entrada"], "cadena_t": p["cadena"], "copia": copia["clave"],
                               "coordinacion": coordinacion(copia, lista_t),
                               "resn": copia["resn"], "categoria": p["ligandos"][copia["resn"]],
                               "nombre": (p.get("nombres") or {}).get(copia["resn"]), "cadena": c,
                               "identidad": round(iguales / max(1, n), 3), "alineados": n,
                               "resolucion": p.get("resolucion"), "metodo": p.get("metodo"),
                               "descripcion": p.get("descripcion"), "grupo": p.get("grupo"),
                               "frecuencia": (p.get("frecuencia") or {}).get(copia["resn"])})
                    evaluadas.append(ev)
    return {"sitios": agrupar(evaluadas), "evaluadas": evaluadas, "plantillas": len(datos.get("plantillas") or []),
            "grupos": len({p.get("grupo") for p in datos.get("plantillas") or []}), "fallos": fallos,
            "quinonas": {k: v for p in datos.get("plantillas") or [] for k, v in (p.get("quinonas") or {}).items()},
            "formulas": {k: v for p in datos.get("plantillas") or [] for k, v in (p.get("formulas") or {}).items()}}


def _calidad(ev):
    """Orden de las que dicen lo mismo: primero las que tienen todos sus metales con un ligando (8BEW, con las cuatro
    Cys de cada [4Fe-4S] a 2,26 Å, antes que 8A6T con 53 % de identidad y dos Fe sin nada: copiar el de 8A6T dejaba
    dos Fe sin ligando), luego identidad, RMSD local y resolución. El Fe único de un radical SAM cuenta si su SAM
    está"""
    ligados, total = ev.get("coordinacion") or [0, 0]
    return (-(ligados / total if total else 1.0), -ev["identidad"], ev["rmsd"], ev.get("resolucion") or 99)


def agrupar(evaluadas):
    """Las aceptadas, por sitio del modelo (misma cadena, misma categoría, centros a < MISMO_SITIO): un sitio con lo
    que lo ocupa en cada homóloga. Los que el modelo ya tiene llevan "ocupado" (no faltan)"""
    sitios = []
    for ev in sorted([e for e in evaluadas if e["acepta"]], key=_calidad):
        for s in sitios:
            if s["cadena"] == ev["cadena"] and s["categoria"] == ev["categoria"] and \
                    fuente.distancia_atomo(dict(zip("xyz", ev["centro"])), s["centro"]) < MISMO_SITIO:
                s["apoyos"].append(ev)
                break
        else:
            sitios.append({"cadena": ev["cadena"], "categoria": ev["categoria"], "apoyos": [ev],
                           "centro": ev["centro"]})
    for s in sitios:
        s["codigos"] = {}
        for ev in s["apoyos"]:
            s["codigos"][ev["resn"]] = s["codigos"].get(ev["resn"], 0) + 1
        s["entradas"] = len({ev["plantilla"] for ev in s["apoyos"]})
        s["grupos"] = len({ev.get("grupo") for ev in s["apoyos"]})
        fr = [ev["frecuencia"][0] / ev["frecuencia"][1] for ev in s["apoyos"] if ev.get("frecuencia")
              and ev["frecuencia"][1]]
        s["frecuencia"] = round(max(fr), 2) if fr else None
        s["con"] = max([ev["frecuencia"][0] for ev in s["apoyos"] if ev.get("frecuencia")] or [0])
        mejor = s["apoyos"][0]
        s["codigo"] = max(s["codigos"], key=lambda c: (s["codigos"][c], c == mejor["resn"]))
        s["mejor"] = next(ev for ev in s["apoyos"] if ev["resn"] == s["codigo"])
        s["residuos"] = list(dict.fromkeys(k for ev in s["apoyos"] for k in ev["residuos"]))
        ocupados = [ev["ocupado"] for ev in s["apoyos"] if ev["ocupado"]]
        s["ocupado"] = max(set(ocupados), key=ocupados.count) if len(ocupados) * 2 >= len(s["apoyos"]) else None
        del s["centro"]
    unificar(sitios)
    return sitios


CONTACTO_SITIOS = 3.5  # Å: dos sitios cuyos ligandos se tocan (la SAM unida al Fe único del [4Fe-4S] de un radical
#                        SAM)


def _toca(ev1, ev2, corte=CONTACTO_SITIOS):
    """¿Algún átomo de una copia colocada a menos de corte de alguno de la otra?"""
    c2 = corte * corte
    return any((a[2] - b[2]) ** 2 + (a[3] - b[3]) ** 2 + (a[4] - b[4]) ** 2 < c2
               for a in ev1.get("atomos") or [] for b in ev2.get("atomos") or [])


def unificar(sitios):
    """
    Dos sitios de la misma cadena cuyos ligandos se tocan se copian de la misma cadena de la misma estructura, si
    alguna los tiene los dos: el --transplant los pone entonces con una superposición y guardan su geometría. Cada uno
    de la suya (el [4Fe-4S] de 8FO0 y la SAM de 8FOL en un CutD) podía dejar la SAM lejos del Fe que la une. Entre las
    comunes, la de mejores puestos en los dos (los apoyos están por calidad)
    """
    def por_plantilla(s):
        res = {}
        for k, ev in enumerate(e for e in s["apoyos"] if e["resn"] == s["codigo"]):
            res.setdefault((ev["plantilla"], ev["cadena_t"]), (k, ev))
        return res
    for i, s1 in enumerate(sitios):
        for s2 in sitios[i + 1:]:
            if s1["cadena"] != s2["cadena"] or not _toca(s1["mejor"], s2["mejor"]):
                continue
            p1, p2 = por_plantilla(s1), por_plantilla(s2)
            comunes = set(p1) & set(p2)
            if not comunes or (s1["mejor"]["plantilla"], s1["mejor"]["cadena_t"]) == (
                    s2["mejor"]["plantilla"], s2["mejor"]["cadena_t"]):
                continue
            clave = min(comunes, key=lambda c: (p1[c][0] + p2[c][0], c))
            s1["mejor"], s2["mejor"] = p1[clave][1], p2[clave][1]


def pedido(s):
    """El --transplant que copia la copia mejor de un sitio (RES=CÓDIGO:CADENA:NÚMERO)"""
    m = s["mejor"]
    return f"{m['resn']}={m['plantilla']}:{m['cadena_t']}:{m['copia'].split(':', 1)[1]}"


# ------------------------------------------------------------------------------------------------ review
# Cuándo se propone un sitio vacío (calibrado con tests/benchmark_homologs.py, 38 modelos de AlphaFold: sin las
# estructuras de la propia proteína, 50 de 68 sitios encontrados y 50 de 55 propuestas en un sitio de verdad; con
# ellas, 52 de 68 y 52 de 54): lo tienen al menos FRECUENCIA y MIN_ESTRUCTURAS de las estructuras de su grupo, o lo
# dicen dos grupos (dos familias de secuencias distintas). Un cofactor lo tienen casi todas; un ion de la
# cristalización o el ligando de un experimento, una
FRECUENCIA = 0.5
MIN_ESTRUCTURAS = 2


def clasificar(res, elegidas=None):
    """El estado de cada sitio: "falta" (vacío en el modelo, y lo tienen la mayoría de las estructuras de su grupo, al
    menos MIN_ESTRUCTURAS, o dos grupos: se propone), "presente" (el modelo ya lo tiene ahí), "raro" (vacío, pero en
    pocas estructuras: un ion de la cristalización, el ligando de un experimento) o "quinona" (una quinona: el
    sustrato, que no se propone). elegidas: las cadenas que se montan (chains)"""
    for s in res["sitios"]:
        if s["categoria"] == "quinona":
            s["estado"] = "quinona"  # el sustrato: no se propone, se dice dónde va (texto_quinonas)
        elif s["ocupado"]:
            s["estado"] = "presente"
        elif ((s["frecuencia"] or 0) >= FRECUENCIA and s["con"] >= MIN_ESTRUCTURAS) or s["grupos"] >= 2:
            s["estado"] = "falta"
        else:
            s["estado"] = "raro"
        s["fuera"] = elegidas is not None and s["cadena"] not in elegidas
    return res


# El nombre de UniProt de un código del CCD ('[4Fe-4S] cluster' para SF4): el que usan los puntos de los sitios de
# UniProt, para que el mismo cluster no salga como "[4Fe-4S] cluster" en uno y "SF4" en otro
_NOMBRE_UNIPROT = {}
for _n, _c in fuente.CCD_UNIPROT.items():
    _NOMBRE_UNIPROT.setdefault(_c, _n)


def nombre(codigo, mas=None):
    """'[4Fe-4S] cluster (SF4)' / '[4Fe-4S] cluster (SF4, homologous structures)', o el código si no tiene nombre de
    UniProt ('ZN', 'ZN (homologous structures)')"""
    n = _NOMBRE_UNIPROT.get(codigo)
    entre = ", ".join(x for x in ((codigo if n else None), mas) if x)
    return f"{n or codigo}" + (f" ({entre})" if entre else "")


def _nombre(s):
    """'[4Fe-4S] cluster (SF4)' o 'ZN (zinc ion)' (el nombre del CCD de la mejor copia)"""
    if s["codigo"] in _NOMBRE_UNIPROT:
        return nombre(s["codigo"])
    n = (s["mejor"].get("nombre") or "").lower()
    return f"{s['codigo']} ({n})" if n and n != s["codigo"].lower() else s["codigo"]


def dadores_sitio(s):
    """{clave del modelo} de lo que une el metal de un sitio (las cadenas laterales que lo unen en las homólogas)"""
    return {x["m"] for ev in s.get("apoyos") or [] for x in ev.get("dadores") or [] if x["lateral"] and x["m"]}


def _dadores_modelo(ev):
    """'CYS B:852, CYS B:855' de lo que une el metal (en el modelo)"""
    return ", ".join(f"{x['resn_m']} {x['m']}" for x in ev.get("dadores") or [] if x["lateral"] and x["m"])


def texto_apoyo(ev):
    """Una estructura que lo dice: '8A6T B (electron bifurcating hydrogenase subunit, cryo-EM 3.1 Å): 53% identity
    over 45 residues, site RMSD 0.8 Å over 17 of 21 residues, in 2 of 2 structures of its group'"""
    metodo = fuente.METODOS.get((ev.get("metodo") or "").upper(), (ev.get("metodo") or "").lower())
    datos = ", ".join(x for x in ((ev.get("descripcion") or "").lower(), " ".join(
        x for x in (metodo, f"{ev['resolucion']:g} Å" if ev.get("resolucion") else "") if x)) if x)
    texto = (f"{ev['plantilla']} {ev['cadena_t']}" + (f" ({datos})" if datos else "")
             + f": {100 * ev['identidad']:.0f}% identity over {ev['alineados']} residues, site RMSD {ev['rmsd']:.1f} Å"
             + (f" over {ev['nucleo']} of {ev['alineados_sitio']} residues" if ev.get("nucleo") and
                ev["nucleo"] < ev["alineados_sitio"] else ""))
    ligados, total = ev.get("coordinacion") or [0, 0]
    if total and ligados < total:
        texto += f", {total - ligados} of its {total} metal atoms without a ligand there"
    if ev.get("frecuencia") and ev["frecuencia"][1]:
        texto += f", in {ev['frecuencia'][0]} of {ev['frecuencia'][1]} structures of its group"
    return texto


def texto_falta(s):
    """El aviso entero de un sitio que falta (HOMOLOGS)"""
    m = s["mejor"]
    une = _dadores_modelo(m)
    return (f"{_nombre(s)} is not in the model, and homologous structures have it at "
            f"{fuente.tramos_claves(s['residuos'], 8)}"
            + (f" (bound by the same residues: {une})" if une else "")
            + f". Best fit: {texto_apoyo(m)}. To copy it from {m['plantilla']}: review again with --transplant "
            + pedido(s))


def texto_punto(s):
    """El punto de NOT IN THE MODEL (corto)"""
    m = s["mejor"]
    une = [x for x in m.get("dadores") or [] if x["lateral"]]
    return (f"{nombre(s['codigo'])} at {fuente.tramos_claves(s['residuos'], 4)}: in {s['entradas']} homologous "
            f"structure{'s' if s['entradas'] != 1 else ''} (best {m['plantilla']} {m['cadena_t']}, "
            f"{100 * m['identidad']:.0f}% identity, site RMSD {m['rmsd']:.1f} Å"
            + (f", the {len(une)} residues that bind it conserved" if une else "")
            + f"). To add it: --transplant {pedido(s)}")


def texto_quinonas(res, quinona):
    """La nota de las quinonas de las homólogas (GOOD TO KNOW, y entera en HOMOLOGS): dónde las tienen, cuál usa el
    organismo (fuente.quinona_de: (quinona, por qué) o None) y el --transplant de las de su tipo (en el Ndh de Mtb,
    la MQ8 de 9PXK, no las ubiquinonas de la Ndi1 de levadura, que solo dicen dónde está el sitio). None si no hay"""
    sitios = [s for s in res["sitios"] if s["estado"] == "quinona" and not s.get("fuera")]
    if not sitios:
        return None
    tipos = res.get("quinonas") or {}
    q, por_que = quinona or (None, None)
    suyas = [s for s in sitios if tipos.get(s["codigo"]) == q]
    otras = [s for s in sitios if s not in suyas]

    def de(lista):
        """'MQ8 of 9PXK, UQ5 of 4G73 and 4G74'"""
        por_codigo = {}
        for s in lista:
            for ev in s["apoyos"]:
                por_codigo.setdefault(ev["resn"], []).append(ev["plantilla"])
        return ", ".join(f"{c} of {' and '.join(dict.fromkeys(p))}" for c, p in por_codigo.items())
    residuos = list(dict.fromkeys(k for s in (suyas or sitios) for k in s["residuos"]))
    texto = "homologous structures have a quinone (the substrate of a quinone oxidoreductase)" + (
        f" at {fuente.tramos_claves(residuos, 6)}" if residuos else "")
    nombres_otras = " and ".join(f"{t}s" for t in sorted({tipos.get(s["codigo"]) or "quinone" for s in otras}))
    if q is None:
        texto += (f": {de(sitios)}. Which quinone this organism uses is not known (its UniProt lineage does not say): "
                  "these show where quinones bind")
    elif suyas and all(s["ocupado"] and tipos.get(s["ocupado"].split()[0]) == q for s in suyas):
        texto += (f". This organism uses {q} ({por_que}), and the model has it there: "
                  + ", ".join(dict.fromkeys(s["ocupado"] for s in suyas)))
    elif suyas:
        pedidos = list(dict.fromkeys(pedido(s) for s in suyas))
        texto += (f". This organism uses {q} ({por_que}), and {de(suyas)} {'is' if len(pedidos) == 1 else 'are'} "
                  f"{q}: to place it, --transplant {' '.join(pedidos)}")
        m = suyas[0]["mejor"]
        pesados = sum(n for el, n in elementos((res.get("formulas") or {}).get(m["resn"])).items()
                      if el not in ("H", "D"))
        if pesados and len(m.get("atomos") or []) < pesados:  # MQ8 de 9PXK: 35 de 53, sin el final de la cola
            texto += (f" ({len(m['atomos'])} of its {pesados} heavy atoms in {m['plantilla']}: complete it, or "
                      "give it parameters for what is there)")
        if otras:
            texto += f". The {nombres_otras} ({de(otras)}) are not its quinone: they only show where quinones bind"
    else:
        texto += (f". This organism uses {q} ({por_que}), and no homologous structure has one there: the "
                  f"{nombres_otras} ({de(otras)}) only show where quinones bind ({q} has to be placed by hand)")
    return texto + ". Not proposed: the substrate is a choice of who simulates"


def con_uniprot(res, sitios_uniprot):
    """Junta cada sitio vacío de UniProt (fuente: res["sitios"] de analizar) con el de las homólogas que tiene sus
    residuos (el mismo metal o el mismo cofactor ahí): {id del sitio de UniProt: sitio de las homólogas}. Los de las
    homólogas que se juntan no son un punto aparte (lo dice el de UniProt, con dónde copiarlo)"""
    res_u = {}
    for su_ in sitios_uniprot or []:
        if su_["ocupantes"]:
            continue
        metal = fuente.ligando_metalico(su_["ligando"])
        for s in res["sitios"]:
            if s["estado"] != "falta" or s["cadena"] != su_["cadena"] or (s["categoria"] == "metal") != metal:
                continue
            comunes = set(s["residuos"]) & set(su_["residuos"])
            if len(comunes) >= max(1, 0.5 * min(len(s["residuos"]), len(su_["residuos"]))):
                res_u[id(su_)] = s
                s["uniprot"], s["uniprot_frase"] = fuente.nombre_sitio(su_), fuente.nombre_sitio(su_, frase=True)
                break
    return res_u


def lineas_seccion(res, numero_de, plegar, quinona=None):
    """El cuerpo de la sección HOMOLOGS de review.txt: qué se buscó, lo que falta (con cada estructura que lo dice),
    lo que el modelo ya tiene donde lo tienen las homólogas, lo que solo tienen algunas y las quinonas (quinona: la
    del organismo, fuente.quinona_de). plegar(texto, sangría)"""
    lin = plegar(f"Structures of the PDB with at least {100 * IDENTIDAD_BUSQUEDA:.0f}% identity to each chain (RCSB, "
                 "in groups of 95% identical sequences), their metals and inorganic clusters and the cofactors of the "
                 "PDBe list (not substrates, inhibitors or additives, nor Na+ and K+). Each one is placed on the model "
                 "by superposing the backbone of its site, and counts if the site fits (RMSD under "
                 f"{RMSD_LOCAL:g} Å over at least {100 * NUCLEO:.0f}% of it), the residues that bind a metal are the "
                 f"same and it does not clash with the backbone of the model. {res['plantillas']} chains of "
                 f"{res['grupos']} groups looked at ({CARPETA}/ in 00_source/)", 2)
    faltan = [s for s in res["sitios"] if s["estado"] == "falta"]
    presentes = [s for s in res["sitios"] if s["estado"] == "presente"]
    raros = [s for s in res["sitios"] if s["estado"] == "raro"]
    if faltan:
        lin += ["", "  Not in the model (where homologous structures have them)"]
        for s in faltan:
            texto = texto_falta(s)
            if s.get("uniprot"):
                lin += plegar(f"{_nombre(s)} at {fuente.tramos_claves(s['residuos'], 8)}: the empty "
                              f"{s.get('uniprot_frase') or s['uniprot'] + ' site'} of UniProt (SOURCE). Best fit: "
                              f"{texto_apoyo(s['mejor'])}", 4)
            elif s.get("fuera"):
                lin += plegar(f"{texto} (chain {s['cadena']} is not built: chains)", 4)
            else:
                lin += fuente.linea_aviso(texto, numero_de.get(texto), opcional=True)
            for ev in s["apoyos"][1:4]:
                lin += plegar(texto_apoyo(ev), 6)
            if len(s["apoyos"]) > 4:
                lin += plegar(f"and {len(s['apoyos']) - 4} more", 6)
    if presentes:
        lin += ["", "  Already in the model, where homologous structures have them"]
        lin += plegar(", ".join(f"{s['ocupado']} ({s['codigo']} in {s['entradas']} structure"
                                f"{'s' if s['entradas'] != 1 else ''})" for s in presentes), 4)
    if raros:
        lin += [""] + plegar(f"In few structures of their group (under {100 * FRECUENCIA:.0f}% or only one: ions of "
                             "the crystallization, the ligand of one experiment): not proposed", 2)
        lin += plegar(", ".join(f"{s['codigo']} " + (f"at {fuente.tramos_claves(s['residuos'], 3)}" if s["residuos"]
                                                      else f"by chain {s['cadena']}")
                                + f" ({s['mejor']['plantilla']}"
                                + (f", {s['mejor']['frecuencia'][0]} of {s['mejor']['frecuencia'][1]}"
                                   if s["mejor"].get("frecuencia") else "") + ")"
                                for s in raros), 4)
    quinonas = [s for s in res["sitios"] if s["estado"] == "quinona"]
    if quinonas:
        nota = texto_quinonas(res, quinona)
        lin += ["", "  Quinones (the substrate: not proposed)"]
        if nota:
            lin += fuente.linea_aviso(nota, numero_de.get(nota), nota=True)
        tipos = res.get("quinonas") or {}
        q = (quinona or [None])[0]
        otras = [s for s in quinonas if q and tipos.get(s["codigo"]) != q]  # las de otro tipo: en una línea
        for s in [s for s in quinonas if s not in otras]:
            mas = len(s["apoyos"]) - 1
            lin += plegar(f"{s['codigo']} ({tipos.get(s['codigo'], 'quinone')}) "
                          + (f"at {fuente.tramos_claves(s['residuos'], 6)}" if s["residuos"]
                             else f"by chain {s['cadena']}")
                          + (f", where the model has {s['ocupado']}" if s["ocupado"] else "")
                          + (f" (chain {s['cadena']} is not built: chains)" if s.get("fuera") else "")
                          + f": {texto_apoyo(s['mejor'])}"
                          + (f", and {mas} more cop{'y' if mas == 1 else 'ies'}" if mas else "")
                          + f". --transplant {pedido(s)}", 4)
        if otras:
            lin += plegar(f"Not {q} (where quinones bind in those): " + ", ".join(
                f"{s['codigo']} " + (f"at {fuente.tramos_claves(s['residuos'], 3)}" if s["residuos"]
                                     else f"by chain {s['cadena']}")
                + (f" where the model has {s['ocupado']}" if s["ocupado"] else "")
                + f" ({s['mejor']['plantilla']})" for s in otras), 4)
    if not faltan and not presentes and not raros and not quinonas:
        lin += plegar("None of their metals or cofactors fits a site of the model", 4)
    return lin


def resumen(res):
    """Lo de las homólogas para review.json (sin coordenadas)"""
    return {"plantillas": res["plantillas"],
            "sitios": [{"estado": s["estado"], "cadena": s["cadena"], "codigo": s["codigo"],
                        "residuos": s["residuos"], "entradas": s["entradas"], "grupos": s["grupos"],
                        "frecuencia": s["frecuencia"], "con": s.get("con"), "ocupado": s["ocupado"],
                        "uniprot": s.get("uniprot"), "fuera": s.get("fuera"),
                        "pedido": pedido(s), "mejor": {k: s["mejor"].get(k) for k in (
                            "plantilla", "cadena_t", "copia", "identidad", "alineados", "rmsd", "nucleo",
                            "alineados_sitio")}}
                       for s in res["sitios"]]}
