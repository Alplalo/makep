# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
De dónde sale la estructura (makep system review): lo que dice la cabecera del PDB o del mmCIF y no se ve en las
coordenadas, comparado con lo que hay en el fichero. Python 3.7 y solo biblioteca estándar: lo usan el portal
(core_37/sistema.py) y el job (sistema_job.py).

- metadatos(ruta): método, resolución, R-free y pH de cristalización; de qué entrada de UniProt sale cada cadena
  (DBREF / _struct_ref_seq) y en qué se diferencia (SEQADV / _struct_ref_seq_dif: mutaciones de ingeniería, colas
  de expresión, conflictos...); la secuencia del constructo (SEQRES / _entity_poly_seq); los ensamblajes biológicos
  (REMARK 350 / _pdbx_struct_assembly) y el nombre de los HETATM (HETNAM / _chem_comp)
- analizar(meta, lista, faltan, ph): lo que importa para la dinámica: mutaciones y colas que están en el modelo,
  qué parte de la proteína es, si el fichero es el ensamblaje biológico (y qué `chains` proponer si no), calidad
- fasta(meta, lista, faltan): la secuencia de cada cadena, la del constructo y la del modelo ("-" = no se ve)
- en_linea(carpeta): lo que el portal bajó a 00_source/ (uniprot/<acceso>.json de rest.uniprot.org y ccd/<ID>.cif de
  files.rcsb.org): extremos naturales de la proteína (péptido señal, propéptido, cadena madura, longitud) y carga
  formal, SMILES y átomos de cada ligando. El job no tiene red: sin esos ficheros, el análisis es el de la cabecera

Las secciones, en este orden (sus cabeceras "# ---- <nombre>"). Cada una usa solo lo suyo y lo de las de antes
(tests/capas.py, en check.sh): lo nuevo va en la de su tema o, si lo usa una de antes, en la primera que lo usa.
- (arriba): constantes, las URLs y los ficheros de 00_source/, vacio(), codigo(), los lectores de números
- maquetación: review.txt a 120 columnas y en ASCII (parrafo, campo, tabla, item, plural; a_ascii y superponer
  están en utils, y se siguen nombrando fuente.a_ascii y fuente.superponer)
- RMN: las condiciones de la muestra (REMARK 210, _pdbx_nmr_*) y el conjunto de modelos (conjunto_nmr)
- PDB, mmCIF: la cabecera de cada formato, y de los dos metadatos(ruta) y conjunto_de(ruta)
- UniProt y CCD: los accesos, la membrana y la familia de UniProt, misma_proteina, los candidatos de OPM y sus
  ficheros, alinear
- por secuencia: sin cabecera, cada cadena por su secuencia (identity.json, isoformas, cobertura, péptidos), y la
  numeración de UniProt de una cadena (orden_cadena, diferencias_dbref)
- modelos predichos: pLDDT y QMEAN, orientar un modelo sobre OPM
- ¿vale la orientación?: validar_orientacion, residuos_opm, orientacion_membrana, orientacion_build y en_linea
- review.txt: los textos del review (lineas_review, lineas_sitios, lineas_membrana) y fasta
- análisis: analizar y sus fases, composicion, membrana
"""

import hashlib
import itertools
import json
import math
import os
import re
import textwrap
import urllib.parse
from types import SimpleNamespace

from utils import MODIFICADOS, SIN_LETRA_PADRE, leer_review, ruta_compat, sha256_fichero
from utils import a_ascii, superponer  # noqa: E402 (y fuente.a_ascii, fuente.superponer para los demás)

# Residuo -> letra (los modificados más comunes, como su residuo de partida). Lo demás, X
UNA_LETRA = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G",
             "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S",
             "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V", "MSE": "M", "SEC": "U", "PYL": "O", "HID": "H",
             "HIE": "H", "HIP": "H", "CYX": "C", "CYM": "C", "ASH": "D", "GLH": "E", "LYN": "K", "SEP": "S",
             "TPO": "T", "PTR": "Y", "CSO": "C", "MLY": "K", "HYP": "P", "KCX": "K", "HSD": "H", "HSE": "H",
             "HSP": "H", "ARN": "R", "TYM": "Y", "LYH": "K"}
# Tipos de SEQADV / _struct_ref_seq_dif: residuos que no son de la proteína (no están en UniProt)
EXTRA = ("EXPRESSION TAG", "CLONING ARTIFACT", "LINKER", "INITIATING METHIONINE", "INSERTION", "LEADER SEQUENCE",
         "ACETYLATION", "AMIDATION", "CHROMOPHORE")
# Variantes del mismo residuo que no son una mutación (protonación, selenometionina)
# (las mismas que sistema_utils.BASE, aquí sin cargar sistema_utils al importar fuente: HSD/HSE/HSP de CHARMM, ARN y
# TYM de Amber)
MISMO = {"MSE": "MET", "HID": "HIS", "HIE": "HIS", "HIP": "HIS", "CYX": "CYS", "CYM": "CYS", "ASH": "ASP",
         "GLH": "GLU", "LYN": "LYS", "HSD": "HIS", "HSE": "HIS", "HSP": "HIS", "ARN": "ARG", "TYM": "TYR",
         "LYH": "LYS"}
# y los aminoácidos modificados de la cadena (SEP, TPO, KCX...: utils.MODIFICADOS), que son el mismo residuo
MISMO.update({k: v for k, v in MODIFICADOS.items() if k not in MISMO and k not in SIN_LETRA_PADRE})
for _k, _v in MODIFICADOS.items():
    if _k not in SIN_LETRA_PADRE:  # la Sec es U, la Pyl O y UNK no se sabe (no A)
        UNA_LETRA.setdefault(_k, UNA_LETRA[_v])


def una_letra(resn, defecto="X"):
    """La letra de un residuo, o defecto. UNA_LETRA ya tiene las variantes de MISMO (HID, CYX, los modificados): el
    UNA_LETRA.get(MISMO.get(r, r)) que se escribía en doce sitios da lo mismo (comprobado con todas las claves de
    MISMO)"""
    return UNA_LETRA.get(resn, defecto)


def y(lista):
    """'a, b and c' ('a' con uno, '' sin ninguno)"""
    lista = list(lista)
    return ", ".join(lista[:-1]) + " and " + lista[-1] if len(lista) > 1 else "".join(lista)


def mutacion_corta(ref_resn, num, resn):
    """'T877A': el residuo de UniProt, su número y el del modelo, en una letra ('X' si no la tiene). Sin el número de
    UniProt (un mmCIF con '?'), 'T?A': tres sitios escribían "TNoneA" en el aviso, en review.txt y en system.conf"""
    return f"{UNA_LETRA.get(ref_resn, 'X')}{'?' if num is None else num}{UNA_LETRA.get(resn, 'X')}"
RESOLUCION_BAJA = 3.0      # Å: por encima, las cadenas laterales (y las aguas) son poco fiables
DIFERENCIA_PH = 1.0        # unidades entre el pH de cristalización y el de la protonación para avisar
TEMPERATURA_MD = 300.0     # K: la de la dinámica si no se dice otra (makep replicas --temperature)
DIFERENCIA_T = 15.0        # K entre la de la RMN y esa para decirlo
# (el corte de "toca el ligando" del sitio, como ligand.CONTACTO; el de la partida, 4,0 Å)
CORTE_SITIO = 4.5   # Å: un ligando o ion a menos de esto de un residuo del sitio de UniProt lo ocupa
# Un código del PDB y un acceso de UniProt (el formato de uniprot.org, con la isoforma si la lleva: P01116-2). Los de la
# cabecera de un fichero que no lo son no se usan (metadatos, accesos_uniprot): con ellos se arman rutas y direcciones
_RE_CODIGO = re.compile(r"[0-9][A-Za-z0-9]{3}")
RE_ACCESO_UNIPROT = re.compile(r"^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})(-\d+)?$")
# Un valor de mmCIF: entre comillas (que solo cierran si les sigue un espacio: 'O5'' vale) o sin espacios
_RE_CIF = re.compile(r"""'(?:[^']|'(?!\s))*'|"(?:[^"]|"(?!\s))*"|\S+""")
# REMARK 375: el residuo, la cadena (en blanco en un PDB de antes), el número y su código de inserción
_RE_ESPECIAL = re.compile(r"(\S{1,3}) (.)\s*(-?\d+)([A-Za-z]?)\s+LIES ON A SPECIAL POSITION")
_RE_PH = re.compile(r"\bPH\s*[=:]?\s*(\d+(?:\.\d+)?)", re.IGNORECASE)
# Los metales que nombran las condiciones de cristalización (REMARK 280, _exptl_crystal_grow): por su nombre o por la
# fórmula de su sal (ZNCL2, CDSO4, HG(OAC)2). Un ion de la cristalización o de un derivado para las fases (el Hg de un
# acetato de mercurio) no es del sitio activo
METALES_CRISTAL = {"ZINC": "ZN", "MERCURY": "HG", "MERCURIC": "HG", "THIMEROSAL": "HG", "THIOMERSAL": "HG",
                   "CHLOROMERCURIBENZOATE": "HG", "PCMBS": "HG", "CADMIUM": "CD", "NICKEL": "NI", "COBALT": "CO",
                   "COBALTOUS": "CO", "COPPER": "CU", "CUPRIC": "CU", "MANGANESE": "MN", "PLATINUM": "PT",
                   "GOLD": "AU", "LEAD": "PB", "SAMARIUM": "SM", "GADOLINIUM": "GD", "YTTERBIUM": "YB",
                   "HOLMIUM": "HO", "LUTETIUM": "LU", "EUROPIUM": "EU", "OSMIUM": "OS", "IRIDIUM": "IR",
                   "URANYL": "U", "THALLIUM": "TL", "BARIUM": "BA", "STRONTIUM": "SR", "CALCIUM": "CA",
                   "MAGNESIUM": "MG", "IRON": "FE", "FERRIC": "FE", "FERROUS": "FE"}
_RE_SAL = re.compile(r"\b(ZN|CD|NI|CO|CU|MN|HG|MG|CA|SR|BA|PB|PT|FE)(?:CL2|CL3|SO4|BR2|I2|\(OAC\)2|\(NO3\)2|"
                     r"\(CH3COO\)2|\(CH3CO2\)2)\b")


def metales_cristalizacion(texto):
    """Los elementos (ZN, HG...) de los metales que nombran las condiciones de cristalización"""
    t = (texto or "").upper()
    res = {el for nombre, el in METALES_CRISTAL.items() if re.search(r"\b" + nombre + r"\b", t)}
    return res | {m.group(1) for m in _RE_SAL.finditer(t)}
# Lo que baja el portal (modulos/sistema_red.py) a 00_source/, en subcarpetas para no confundirlo con las
# cabeceras <código>*
URL_UNIPROT = "https://rest.uniprot.org/uniprotkb/{}.json"
URL_CCD = "https://files.rcsb.org/ligands/download/{}.cif"
# Proteínas revisadas (Swiss-Prot) de la misma familia de PANTHER, de cualquier especie: lo que se sabe de su membrana
URL_FAMILIA = ("https://rest.uniprot.org/uniprotkb/search?query=xref:panther-{}%20AND%20reviewed:true&fields=accession,"
               "protein_name,organism_name,cc_subcellular_location,ft_transmem,ft_intramem,ft_lipid,xref_pdb"
               "&format=json&size=100")
# Segmentos de membrana de esta estructura (PDBTM, integrado en el RCSB), con la numeración del autor de cada cadena
URL_RCSB_GRAPHQL = "https://data.rcsb.org/graphql"
# OPM (Orientations of Proteins in Membranes): tipo, profundidad o grosor, inclinación y coordenadas orientadas
# (membrana en z, núcleo hidrofóbico entre -mitad y +mitad), de esta estructura o de una de la misma familia
URL_OPM = "https://opm-back.cc.lehigh.edu/opm-backend/"
URL_OPM_PDB = "https://opm-assets.storage.googleapis.com/pdb/{}.pdb"
URL_OPM_INDICE = URL_OPM + "primary_structures?pageSize=100000"  # todas las entradas principales (8915 en 2026)
CARPETA_UNIPROT = "uniprot"
CARPETA_CCD = "ccd"
FICHERO_FAMILIA = "family_{}.json"   # en 00_source/uniprot/
FICHERO_RCSB = "rcsb_{}.json"        # en 00_source/
FICHERO_OPM = "opm.json"             # en 00_source/: {"version", "buscadas", "entradas": [lo que se encontró]}
FICHERO_OPM_PDB = "opm_{}.pdb"       # en 00_source/: las coordenadas orientadas de OPM
FICHERO_IDENTIDAD = "identity.json"   # en 00_source/
OPM_VERSION = 3                      # las de antes (una entrada, o sin el índice de OPM): se vuelve a buscar
OPM_PROPIAS = 8                      # estructuras de la misma proteína fuera del índice de OPM que se buscan
OPM_HOMOLOGAS = 8                    # estructuras de la familia que se buscan en OPM como mucho
OPM_DESCARGAS = 4                    # entradas de OPM distintas que se bajan como mucho (el review las evalúa todas)
_TIPO_OPM = {1: "transmembrane", 2: "peripheral", 3: "peripheral"}  # Transmembrane, Monotopic/peripheral, Peptides
# Códigos de evidencia de UniProt (ECO) -> lo que vale lo que dicen
_EXPERIMENTO = {"ECO:0000269", "ECO:0000314", "ECO:0000303", "ECO:0000315", "ECO:0000316", "ECO:0000353",
                "ECO:0007744"}
_SIMILITUD = {"ECO:0000250", "ECO:0000305", "ECO:0000312"}


def vacio():
    return {"codigo": None, "titulo": None, "metodo": None, "resolucion": None, "r_free": None, "ph": None,
            "referencias": [], "diferencias": [], "secuencias": {}, "ensamblajes": [], "nombres": {}, "modelo": None,
            "disulfuros": [], "nmr": None, "especiales": []}


def _especial(m, resn, cadena, numero, icode):
    """Apunta en m["especiales"] un residuo en una posición especial del cristal (REMARK 375 /
    _pdbx_struct_special_symmetry), una vez aunque lo estén varios de sus átomos: {"resn", "clave": 'B:101'}"""
    n = _entero(numero)
    if n is None:
        return
    x = {"resn": (resn or "").strip(), "clave": f"{(cadena or '').strip() or '_'}:{n}{(icode or '').strip()}"}
    if x not in m["especiales"]:
        m["especiales"].append(x)


def _disulfuro(c1, n1, i1, c2, n2, i2, s1, s2, d):
    """Un disulfuro de la cabecera (SSBOND / _struct_conn disulf): sus dos residuos ('A:449'), si es con una copia
    por simetría del cristal (operadores distintos: no está en la unidad asimétrica) y la distancia que dice"""
    n1, n2 = _entero(n1), _entero(n2)
    if n1 is None or n2 is None:
        return None
    s1, s2 = (s1 or "").replace("_", "").strip(), (s2 or "").replace("_", "").strip()
    return {"a": f"{c1.strip() or '_'}:{n1}{(i1 or '').strip()}", "b": f"{c2.strip() or '_'}:{n2}{(i2 or '').strip()}",
            "simetria": bool(s1 and s2 and s1 != s2), "d": _numero(d)}


def _modelo(programa, version=None):
    """Lo que dice la cabecera de un modelo predicho o por homología (meta["modelo"])"""
    return {"programa": programa, "version": version, "plantillas": [], "calidad": {}, "oligomero": None}


def tiene_cabecera(meta):
    """¿Dice algo de dónde sale la estructura? (los PDB preparados a mano suelen venir sin cabecera)"""
    return bool(meta and (meta["referencias"] or meta["ensamblajes"] or meta["secuencias"] or meta["metodo"]))


def codigo(ruta, meta=None):
    """Código del PDB: el de la cabecera o, si el fichero se llama así (9mqy.pdb), el del nombre. None si no"""
    if meta and meta.get("codigo") and _RE_CODIGO.fullmatch(meta["codigo"]):
        return meta["codigo"].upper()
    base = os.path.basename(ruta).split(".")[0]
    return base.upper() if _RE_CODIGO.fullmatch(base) else None


def _numero(texto):
    try:
        return float(texto)
    except (TypeError, ValueError):
        return None


def _entero(texto):
    try:
        return int(str(texto).strip())
    except (TypeError, ValueError):
        return None


# ------------------------------------------------------------------------------------------------ maquetación
# Maquetación de review.txt (sistema_job.revisar): texto plano a 120 columnas, reglas entre secciones, campos con la
# etiqueta a la izquierda y el valor ajustado debajo de sí mismo, y una marca en la columna 0 (! aviso, ? protonación
# dudosa, + algo que se puede añadir) para que grep '^[!?+]' review.txt los saque todos
ANCHO = 120
SIGUE = 2       # una línea partida empieza 2 columnas a la derecha del texto de la primera
_NB = "\x00"    # un espacio que no se parte (se vuelve a poner al ajustar)
# lo que no se parte: 'clave = valor', '2.02 Å', 'B:858 - B:892'
_JUNTOS = re.compile(r"(?<=\S) (?== )|(?<==) (?=\S)|(?<=\d) (?=Å)|(?<=\d) (?=- [A-Z0-9]+:)|(?<=\d -) (?=[A-Z0-9]+:)")
# la letra de una cadena en una clave (A:12, A:N): para juntar las copias iguales de una proteína
PLANTILLA = "\x01"


def junto(texto):
    """Que no se parta al ajustar las líneas: 'A:91 ASH 7.8'"""
    return texto.replace(" ", _NB)


def _ajustar(texto, pre, cont, ancho=ANCHO):
    """Las líneas de texto a ancho columnas: la primera tras pre, las demás tras cont. Una palabra más larga que el
    sitio que queda (un SMILES) va entera en su línea (el nombre de un ligando no: campo_nombre)"""
    w = textwrap.TextWrapper(width=ancho, initial_indent=pre, subsequent_indent=cont, break_long_words=False,
                             break_on_hyphens=False)
    texto = texto.replace("; ", ", ")  # los textos de UniProt (funciones, segmentos) los traen: aquí nunca ';'
    # en ASCII antes de partir (" deg" ocupa más que "°"), y después de juntar lo que no se parte ("12 Å")
    return [x.replace(_NB, " ").rstrip() for x in w.wrap(a_ascii(_JUNTOS.sub(_NB, texto)))] or [pre.rstrip()]


def marca(lineas, m):
    """La marca (! ? +) en la columna 0 de la primera línea"""
    if m and m != " " and lineas:
        lineas[0] = m + lineas[0][1:]
    return lineas


def parrafo(texto, sangria=2, m=" "):
    """Texto libre en la columna sangria (las líneas siguientes, SIGUE más a la derecha)"""
    return marca(_ajustar(texto, " " * sangria, " " * (sangria + SIGUE)), m)


def celda(texto, ancho):
    """texto con ancho columnas (y al menos dos espacios detrás si no cabe)"""
    return texto.ljust(ancho) if len(texto) < ancho else texto + "  "


def campo(etiqueta, texto, sangria=4, ancho=12, m=" "):
    """'    etiqueta    valor ...' (el valor partido debajo de sí mismo, SIGUE más a la derecha)"""
    pre = " " * sangria + celda(etiqueta, ancho)
    return marca(_ajustar(texto, pre, " " * (len(pre) + SIGUE)), m)


CORTA_NOMBRE = "-,)]"   # detrás de estos caracteres se puede partir el nombre de una molécula


def campo_nombre(etiqueta, antes, nombre, despues, sangria=4, ancho=12):
    """campo con el nombre de una molécula entre antes y despues. Si no cabe en la línea, el nombre (a menudo sin
    ningún espacio: el del CCD) se parte tras el último '-', ',', ')' o ']' que cabe. Un trozo sin ninguno, por su
    último espacio y, si tampoco tiene, por el ancho"""
    entero = campo(etiqueta, antes + nombre + despues, sangria, ancho)
    if len(entero) == 1 and len(entero[0]) <= ANCHO:
        return entero
    pre = " " * sangria + celda(etiqueta, ancho)
    cont = " " * (len(pre) + SIGUE)
    lin = []
    if antes:  # el nombre empieza en la última línea de lo que va delante
        *lin, pre = _ajustar(antes, pre, cont)
        pre += " "
    nombre = " ".join(a_ascii(nombre.replace("; ", ", ")).split())
    while len(pre + nombre + despues) > ANCHO:
        # con algo detrás, el último carácter del nombre no se separa de él
        cabe = max(min(ANCHO - len(pre), len(nombre) - 1), 0)
        corte = max(nombre.rfind(x, 0, cabe) for x in CORTA_NOMBRE) + 1 or nombre.rfind(" ", 0, cabe + 1)
        if corte <= 0 and len(pre) > len(cont):  # ni un trozo en lo que queda de la línea: en la siguiente
            lin.append(pre.rstrip())
        else:
            corte = corte if corte > 0 else cabe
            lin.append((pre + nombre[:corte]).rstrip())
            nombre = nombre[corte:].lstrip()
        pre = cont
    return lin + [pre + nombre + despues]


def regla(nombre, refs=None):
    """'----- NOMBRE ------...------ items 3, 5 -----' (120 columnas)"""
    izq = f"----- {nombre} "
    der = f" {refs} -----" if refs else "-----"
    return izq + "-" * max(ANCHO - len(izq) - len(der), 3) + der


def doble(texto=None):
    """'=====...' o '===== TEXTO =====...' (120 columnas)"""
    if not texto:
        return "=" * ANCHO
    t = f"===== {texto} "
    return t + "=" * max(ANCHO - len(t), 3)


def a_los_lados(izq, der):
    """izq a la izquierda y der pegado a la columna 120"""
    return izq + " " * max(ANCHO - len(izq) - len(der), 2) + der


def item(n, m, tag, texto, ver=None):
    """Un punto de la portada: '!  3  [bonds]        texto ...                see DISULFIDES'. n None: sin número"""
    pre = f"{m or ' '}{'' if n is None else n:>3}  {tag:<15}"
    cont = " " * (len(pre) + SIGUE)
    if not ver:
        return _ajustar(texto, pre, cont)
    ver = f"see {ver}"
    protegido = a_ascii(_JUNTOS.sub(_NB, texto.replace("; ", ", ")))
    w = textwrap.TextWrapper(width=ANCHO - len(ver) - 3, initial_indent=pre, break_long_words=False,
                             break_on_hyphens=False)
    l1 = w.wrap(protegido)[0]
    usadas = len(l1[len(pre):].split())
    resto = " ".join(protegido.split()[usadas:])
    lin = [l1.replace(_NB, " ").rstrip().ljust(ANCHO - len(ver)) + ver]
    if resto:
        lin += _ajustar(resto, cont, cont)
    return lin


def tabla(filas, sangria=4, marcas=None, cabecera=None, minimos=()):
    """Columnas alineadas (cada una con el ancho de la más ancha de sus celdas, o minimos) y la última partida debajo
    de sí misma. cabecera: una fila de títulos. marcas: la marca de cada fila"""
    todas = [[a_ascii(c) for c in f] for f in ([cabecera] if cabecera else []) + filas]  # anchos en ASCII
    marcas = ([" "] if cabecera else []) + list(marcas or [" "] * len(filas))
    if not todas:
        return []
    n = max(len(f) for f in todas)
    anchos = [max([len(f[i]) for f in todas if len(f) > i + 1] + [minimos[i] if i < len(minimos) else 0])
              for i in range(n - 1)]
    lin = []
    for m, f in zip(marcas, todas):
        pre = " " * sangria + "".join(c.ljust(a + 2) for c, a in zip(f[:-1], anchos))
        lin += marca(_ajustar(f[-1], pre, " " * len(pre)) if f[-1] else [pre.rstrip()], m)
    return lin


def anchos_tabla(filas):
    """El ancho de cada columna (menos la última) de varias tablas que se quieren alinear (minimos de tabla)"""
    n = max([len(f) for f in filas] + [0])
    return tuple(max([len(f[i]) for f in filas if len(f) > i + 1] + [0]) for i in range(n - 1))


def plural(n, palabra):
    """'1 residue' / '3 residues'"""
    return f"{n} {palabra}{'' if n == 1 else 's'}"


def _rango(x, y):
    return f"{x}" if x == y else f"{x}-{y}"


# ------------------------------------------------------------------------------------------------ RMN
# Las condiciones de una estructura de RMN (REMARK 210 del PDB, _pdbx_nmr_* del mmCIF): la muestra, el pH y la
# temperatura, y el conjunto de modelos (cuántos y cuál es el representativo). meta["nmr"]
def _nmr_vacio(metodo):
    return {"tipo": "solid-state" if "SOLID" in (metodo or "").upper() else "solution", "temperatura": None,
            "ph": None, "fuerza_ionica": None, "muestra": None, "tipo_muestra": None, "representativo": None,
            "calculados": None, "enviados": None, "criterio": None}


def _nulo(texto):
    """None si el campo está vacío o es NULL, NONE, N/A, . o ? (lo que no se sabe en el PDB y el mmCIF)"""
    t = re.sub(r"\s+", " ", texto or "").strip()
    return None if t.upper() in ("", "NULL", "NONE", "N/A", ".", "?") else t


def _remark210(lineas, metodo):
    """Los campos de REMARK 210 ("TEMPERATURE (KELVIN) : 300", "SAMPLE CONTENTS : ...", con las líneas de
    continuación sangradas) -> meta["nmr"]"""
    campos, actual = {}, None
    for t in lineas:
        if " :" in t and not t.startswith(" " * 20):
            k, _, v = t.partition(" :")
            actual = re.sub(r"\s+", " ", k).strip().upper()
            campos[actual] = v.strip()
        elif actual and t.startswith(" " * 20) and t.strip():
            campos[actual] += " " + t.strip()
        else:
            actual = None
    n = _nmr_vacio(metodo)

    def campo(*claves):
        return next((_nulo(v) for k, v in campos.items() if any(k.startswith(c) for c in claves) and _nulo(v)), None)
    n["temperatura"] = _numero((campo("TEMPERATURE") or "").split(";")[0].split()[0] if campo("TEMPERATURE") else None)
    ph = campo("PH")
    n["ph"] = _numero(re.split(r"[;,\s]", ph)[0]) if ph else None
    n["fuerza_ionica"] = campo("IONIC STRENGTH")
    n["muestra"] = campo("SAMPLE CONTENTS")
    n["representativo"] = _entero(campo("BEST REPRESENTATIVE CONFORMER"))
    n["calculados"] = _entero(campo("CONFORMERS, NUMBER CALCULATED"))
    n["enviados"] = _entero(campo("CONFORMERS, NUMBER SUBMITTED"))
    n["criterio"] = campo("CONFORMERS, SELECTION CRITERIA")
    return n


def _nmr_cif(d, metodo):
    """meta["nmr"] de las categorías _pdbx_nmr_* de un mmCIF (d = leer_cif), o None si no es de RMN"""
    cats = ("_pdbx_nmr_exptl_sample_conditions", "_pdbx_nmr_sample_details", "_pdbx_nmr_exptl_sample",
            "_pdbx_nmr_representative", "_pdbx_nmr_ensemble")
    if not any(d.get(c) for c in cats) and "NMR" not in (metodo or "").upper():
        return None
    n = _nmr_vacio(metodo)

    def primero(cat, *campos):
        return next((_nulo(f.get(c)) for f in d.get(cat, []) for c in campos if _nulo(f.get(c))), None)
    t = primero("_pdbx_nmr_exptl_sample_conditions", "temperature")
    unidad = (primero("_pdbx_nmr_exptl_sample_conditions", "temperature_units") or "K").upper()
    n["temperatura"] = _numero(t)
    if n["temperatura"] is not None and unidad.startswith("C"):
        n["temperatura"] += 273.15
    n["ph"] = _numero(primero("_pdbx_nmr_exptl_sample_conditions", "pH"))
    fi = primero("_pdbx_nmr_exptl_sample_conditions", "ionic_strength")
    n["fuerza_ionica"] = " ".join(x for x in (fi, primero("_pdbx_nmr_exptl_sample_conditions",
                                                            "ionic_strength_units") if fi else None) if x) or None
    trozos = []
    for f in d.get("_pdbx_nmr_sample_details", []):
        trozos += [x for x in (_nulo(f.get("contents")), _nulo(f.get("solvent_system"))) if x]
    for f in d.get("_pdbx_nmr_exptl_sample", []):  # una fila por componente: "80 % HFIP"
        c = _nulo(f.get("component"))
        if c:
            trozos.append(" ".join(x for x in (_nulo(f.get("concentration")), _nulo(f.get("concentration_units")), c)
                                   if x))
    n["muestra"] = ", ".join(dict.fromkeys(trozos)) or None
    n["tipo_muestra"] = primero("_pdbx_nmr_sample_details", "type")
    n["representativo"] = _entero(primero("_pdbx_nmr_representative", "conformer_id")
                                  or primero("_pdbx_nmr_ensemble", "representative_conformer"))
    n["calculados"] = _entero(primero("_pdbx_nmr_ensemble", "conformers_calculated_total_number"))
    n["enviados"] = _entero(primero("_pdbx_nmr_ensemble", "conformers_submitted_total_number"))
    n["criterio"] = (primero("_pdbx_nmr_ensemble", "conformer_selection_criteria")
                     or primero("_pdbx_nmr_representative", "selection_criteria"))
    return n


# Lo que puede tener la muestra que no es agua: disolventes orgánicos (HFIP y TFE hacen más estables las hélices que en
# agua: Aβ42 en 80 % HFIP, 1IYT, es casi todo hélice y en agua está desordenado) y medios de membrana (micelas,
# bicelas, nanodiscos). (nombre, patrón en la muestra en mayúsculas, efecto)
COSOLVENTES = [
    ("hexafluoroisopropanol (HFIP)", r"HEXAFLUORO-?\s?(?:2-)?(?:ISO)?PROPAN(?:-2-)?OL|\bHFIP\b", "helices"),
    ("trifluoroethanol (TFE)", r"TRIFLUORO-?\s?ETHANOL|\bTFE\b", "helices"),
    ("methanol", r"\bMETHANOL|\bCD3OH\b|\bCD3OD\b|\bMEOH\b", None),
    ("ethanol", r"\bETHANOL\b", None),
    ("dimethyl sulfoxide (DMSO)", r"DIMETHYL\s?SULF?PH?OXIDE|\bDMSO\b", None),
    ("acetonitrile", r"ACETONITRILE|\bCD3CN\b", None),
    ("chloroform", r"CHLOROFORM|\bCDCL3\b", None),
]
MIMETICOS = [
    ("SDS micelles", r"\bSDS\b|DODECYL\s?SULF"),
    ("DPC micelles", r"\bDPC\b|DODECYL\s?PHOSPHO\s?CHOLINE|FOS-?CHOLINE"),
    ("LMPG micelles", r"\bLMPG\b|LYSO-?\s?MYRISTOYL"),
    ("LPPG micelles", r"\bLPPG\b|LYSO-?\s?PALMITOYL"),
    ("LMPC micelles", r"\bLMPC\b"),
    ("DHPC", r"\bDHPC\b|DIHEXANOYL"),
    ("DMPC", r"\bDMPC\b|DIMYRISTOYL"),
    ("bicelles", r"BICELLE"),
    ("nanodiscs", r"NANODISC|\bMSP1"),
    ("LDAO micelles", r"\bLDAO\b|DIMETHYLAMINE\s?N-?OXIDE|LAURYLDIMETHYLAMINE"),
    ("DDM micelles", r"\bDDM\b|MALTOSIDE"),
    ("octyl glucoside micelles", r"OCTYL\s?(?:BETA-?)?(?:D-?)?GLUCO"),
    ("detergent", r"TRITON|\bCHAPS\b|\bC12E8\b|DETERGENT"),
    ("lipid vesicles", r"VESICLE|LIPOSOME"),
    ("micelles", r"MICELLE"),
]


def condiciones_nmr(nmr):
    """Lo que tiene la muestra de una estructura de RMN que no es agua: {"cosolventes": [{"nombre", "porcentaje",
    "efecto"}], "mimeticos": [nombre]}"""
    texto = " ".join(x for x in ((nmr or {}).get("muestra"), (nmr or {}).get("tipo_muestra")) if x).upper()
    cos, mim = [], []
    for nombre, patron, efecto in COSOLVENTES:
        trozos = [t for t in re.split(r"[;,]", texto) if re.search(patron, t)]
        if not trozos:
            continue
        pc = [float(x) for t in trozos for x in re.findall(r"(\d+(?:\.\d+)?)\s*%", t)]
        cos.append({"nombre": nombre, "porcentaje": max(pc) if pc else None, "efecto": efecto})
    for nombre, patron in MIMETICOS:
        if re.search(patron, texto) and not (nombre == "micelles" and mim):
            mim.append(nombre)
    return {"cosolventes": cos, "mimeticos": mim}


def resumen_nmr(nmr):
    """Lo de la RMN que va a review.json (y de ahí a methods.txt): {"tipo", "temperatura", "ph", "muestra" (lo que no
    es agua: '80 % hexafluoroisopropanol (HFIP)'), "mimetico"} o None"""
    if not nmr:
        return None
    return {"tipo": nmr.get("tipo"), "temperatura": nmr.get("temperatura"), "ph": nmr.get("ph"),
            "muestra": texto_muestra_nmr({"cosolventes": nmr.get("cosolventes") or [],
                                          "mimeticos": nmr.get("mimeticos") or []}) or None,
            "mimetico": bool(nmr.get("mimeticos")) and not nmr.get("cosolventes")}


def texto_muestra_nmr(cond):
    """'80 % hexafluoroisopropanol (HFIP), SDS micelles' ('' si es agua)"""
    partes = [(f"{x['porcentaje']:g} % " if x["porcentaje"] is not None else "") + x["nombre"]
              for x in cond["cosolventes"]]
    return ", ".join(partes + cond["mimeticos"])


# El conjunto de modelos de una estructura de RMN: cuál se usa (model = N de system.conf, el representativo que dice la
# entrada o, si no dice ninguno, el más cercano a la media del conjunto) y qué tramos están mal definidos (sus CA se
# apartan entre modelos: el conjunto dice que ahí no se sabe dónde están)
DISPERSION_NUCLEO = 1.0    # Å: los residuos que se apartan menos de la media son el núcleo, el que se superpone
DISPERSION_MAL = 2.0       # Å: más, mal definido
TRAMO_MAL = 3              # residuos seguidos (o en un extremo) para decir que un tramo está mal definido


def _sobre(x, y, puntos):
    """Los puntos de x llevados sobre y con la superposición de los índices puntos"""
    r, t, _ = superponer([x[i] for i in puntos], [y[i] for i in puntos])
    return [tuple(r[i][0] * p[0] + r[i][1] * p[1] + r[i][2] * p[2] + t[i] for i in range(3)) for p in x]


def _media(conjunto):
    n = len(conjunto)
    return [tuple(sum(c[i][k] for c in conjunto) / n for k in range(3)) for i in range(len(conjunto[0]))]


def _d2(a, b):
    return sum((a[k] - b[k]) ** 2 for k in range(3))


def conjunto_nmr(orden, coords, pedido=None, representativo=None):
    """
    El modelo que se usa de un conjunto de RMN y lo que se aparta cada residuo (orden, coords = ca_modelos). pedido:
    model = N de system.conf (o --set model=N); representativo: el de la entrada (REMARK 210 BEST REPRESENTATIVE
    CONFORMER, _pdbx_nmr_representative). Si no hay ninguno de los dos, el más cercano a la media del conjunto (los CA
    del núcleo, superpuestos sobre la media). {"modelos": n, "numeros", "usado", "como": "conf" / "representative" /
    "closest" / "first", "rmsd_media" (Å, el usado frente a la media), "rmsd_medio" (de todos), "mas_cercano" (el
    modelo más cercano a la media), "nucleo": nº de residuos, "dispersion": {(cadena, número, código): Å}, "mal":
    [(cadena, número, código)]} o None con un modelo
    """
    if len(orden) < 2:
        return None
    claves = [k for k in coords[orden[0]] if all(k in coords[m] for m in orden)]
    res = {"modelos": len(orden), "numeros": list(orden), "usado": orden[0], "como": "first", "rmsd_media": None,
           "rmsd_medio": None, "nucleo": 0, "dispersion": {}, "mal": [], "mas_cercano": None}
    if pedido in orden:
        res["usado"], res["como"] = pedido, "conf"
    elif representativo in orden:
        res["usado"], res["como"] = representativo, "representative"
    if len(claves) < 3:
        return res
    x = {m: [coords[m][k] for k in claves] for m in orden}
    n = len(claves)
    nucleo, media = list(range(n)), x[orden[0]]
    for _ in range(6):  # superponer sobre la media por el núcleo, rehacer la media y el núcleo, hasta que no cambie
        sobre = {m: _sobre(x[m], media, nucleo) for m in orden}
        media = _media([sobre[m] for m in orden])
        sobre = {m: _sobre(x[m], media, nucleo) for m in orden}
        disp = [math.sqrt(sum(_d2(sobre[m][i], media[i]) for m in orden) / len(orden)) for i in range(n)]
        nuevo = [i for i in range(n) if disp[i] <= DISPERSION_NUCLEO]
        if len(nuevo) < max(3, n // 4):  # muy flexible: los que menos se apartan
            nuevo = sorted(sorted(range(n), key=lambda i: disp[i])[:max(3, n // 4)])
        if nuevo == nucleo:
            break
        nucleo = nuevo
    rmsd = {m: math.sqrt(sum(_d2(sobre[m][i], media[i]) for i in nucleo) / len(nucleo)) for m in orden}
    res["mas_cercano"] = min(orden, key=lambda m: (rmsd[m], orden.index(m)))
    if res["como"] == "first":
        res["usado"], res["como"] = res["mas_cercano"], "closest"
    res.update(rmsd_media=round(rmsd[res["usado"]], 2), rmsd_medio=round(sum(rmsd.values()) / len(rmsd), 2),
               nucleo=len(nucleo), dispersion={k: round(disp[i], 2) for i, k in enumerate(claves)},
               mal=[k for i, k in enumerate(claves) if disp[i] > DISPERSION_MAL])
    return res


def tramos_mal_definidos(conjunto, claves_review=None):
    """Los tramos mal definidos de un conjunto: [(clave del primero, clave del último, residuos, dispersión máxima)],
    de TRAMO_MAL residuos seguidos o más, o en un extremo de la cadena. claves_review: {(cadena del fichero, número,
    código): clave del review ('A:12')}"""
    if not conjunto or not conjunto.get("mal"):
        return []
    claves = list(conjunto["dispersion"])
    mal = set(conjunto["mal"])
    nombre = (lambda k: (claves_review or {}).get(k) or f"{k[0] or '_'}:{k[1]}{k[2]}")
    res, actual = [], []
    for i, k in enumerate(claves + [None]):
        if k in mal and (not actual or (k[0] == actual[-1][0] and i == claves.index(actual[-1]) + 1)):
            actual.append(k)
            continue
        if actual:
            i0, i1 = claves.index(actual[0]), claves.index(actual[-1])
            extremo = i0 == 0 or claves[i0 - 1][0] != actual[0][0] or i1 == len(claves) - 1 \
                or claves[i1 + 1][0] != actual[-1][0]
            if len(actual) >= TRAMO_MAL or extremo:
                res.append((nombre(actual[0]), nombre(actual[-1]), len(actual),
                            max(conjunto["dispersion"][x] for x in actual)))
        actual = [k] if k in mal else []
    return res


def texto_tramos(tramos):
    """'A:1-7, A:39-42' de tramos_mal_definidos"""
    return ", ".join(a if a == b else f"{a}-{b.split(':', 1)[-1]}" for a, b, _, _ in tramos)


def texto_modelo_nmr(nmr, conjunto):
    """La nota de una estructura de RMN: qué modelo del conjunto se usa y por qué"""
    if not conjunto:
        return "NMR structure with one model in the file: that one is used"
    k, como = conjunto["usado"], conjunto["como"]
    lejos = (f" (CA RMSD {conjunto['rmsd_media']:.2f} Å from the average of the ensemble over its "
             f"{conjunto['nucleo']} well-defined residues" + (
                 f", the closest to it is model {conjunto['mas_cercano']}" if conjunto.get("mas_cercano") not in
                 (None, k) else "") + ")" if conjunto.get("rmsd_media") is not None else "")
    por = {"conf": f"the one asked for (model = {k}){lejos}",
           "representative": f"the representative conformer of the entry{lejos}",
           "closest": "the one closest to the average of the ensemble" + (
               f": CA RMSD {conjunto['rmsd_media']:.2f} Å from it over the {conjunto['nucleo']} well-defined "
               f"residues, {conjunto['rmsd_medio']:.2f} Å for the models on average" if conjunto.get("rmsd_media")
               is not None else ""),
           "first": "the first"}[como]
    sin = ("the entry does not name a representative conformer, so " if como == "closest" and nmr
           and nmr.get("representativo") is None else "")
    return (f"NMR ensemble of {conjunto['modelos']} models: {sin}model {k} is used, {por}. For another one: "
            "makep system review --model N (system.conf, model = N)")


def texto_dispersion_nmr(conjunto):
    """La nota de los tramos mal definidos de un conjunto de RMN (conjunto_de)"""
    tramos = conjunto.get("tramos") if conjunto else None
    if not tramos:
        return ""
    uno = len(tramos) == 1 and tramos[0][2] == 1
    es, su_ = ("is", "its") if uno else ("are", "their")
    return (f"{texto_tramos(tramos)} {es} poorly defined in the NMR ensemble: with the {conjunto['nucleo']} "
            f"well-defined residues superposed, {su_} CA {es} more than {DISPERSION_MAL:g} Å from the average, up to "
            f"{max(x[3] for x in tramos):.1f} Å. The model used has one of {su_} many conformations: the dynamics "
            "explores them, and replicas can start from other models (model = N)")


# ------------------------------------------------------------------------------------------------ PDB
def _meta_pdb(ruta):
    m = vacio()
    titulo, nombres, r280, ph200, r210 = [], {}, [], None, []
    ens, actual = [], None
    dbref1 = {}
    sm, sm_bloque = None, None  # REMARK 3 de SWISS-MODEL: MODEL INFORMATION y TEMPLATE n
    with open(ruta, errors="replace") as f:
        for linea in f:
            reg = linea[:6]
            if reg in ("ATOM  ", "HETATM", "MODEL "):  # la cabecera va antes de las coordenadas
                break
            if reg == "HEADER":
                m["codigo"] = linea[62:66].strip() or None
            elif reg == "TITLE ":
                titulo.append(linea[10:80].strip())
            elif reg == "EXPDTA":
                m["metodo"] = linea[10:79].strip() or None
            elif reg == "DBREF ":
                m["referencias"].append({
                    "cadena": linea[12].strip() or "_", "pdb": [_entero(linea[14:18]), _entero(linea[20:24])],
                    "base": linea[26:32].strip(), "acceso": linea[33:41].strip(), "id": linea[42:54].strip(),
                    "ref": [_entero(linea[55:60]), _entero(linea[62:67])]})
            elif reg == "DBREF1":  # accesos largos: en dos líneas
                dbref1[linea[12]] = {"cadena": linea[12].strip() or "_",
                                     "pdb": [_entero(linea[14:18]), _entero(linea[20:24])],
                                     "base": linea[26:32].strip(), "id": linea[47:67].strip()}
            elif reg == "DBREF2" and linea[12] in dbref1:
                d = dbref1.pop(linea[12])
                d.update({"acceso": linea[18:40].strip(), "ref": [_entero(linea[45:55]), _entero(linea[57:67])]})
                m["referencias"].append(d)
            elif reg == "SEQADV":
                m["diferencias"].append({
                    "cadena": linea[16].strip() or "_", "resn": linea[12:15].strip(), "resi": _entero(linea[18:22]),
                    "icode": linea[22].strip(), "acceso": linea[29:38].strip(), "ref_resn": linea[39:42].strip(),
                    "ref_num": _entero(linea[43:48]), "tipo": linea[49:70].strip().upper()})
            elif reg == "SEQRES":
                m["secuencias"].setdefault(linea[11].strip() or "_", []).extend(linea[19:70].split())
            elif reg == "SSBOND":
                x = _disulfuro(linea[15], linea[17:21], linea[21], linea[29], linea[31:35], linea[35], linea[59:65],
                               linea[66:72], linea[73:78])
                if x:
                    m["disulfuros"].append(x)
            elif reg == "HETNAM":
                res, trozo = linea[11:14].strip(), linea[15:70].strip()
                if linea[8:10].strip() and res in nombres:  # continuación (sin espacio tras un guion)
                    nombres[res] += ("" if nombres[res].endswith("-") else " ") + trozo
                else:
                    nombres[res] = trozo
            elif reg == "REMARK":
                num, texto = linea[7:10].strip(), linea[11:80].rstrip()
                if num == "2" and m["resolucion"] is None:
                    r = re.search(r"RESOLUTION\.\s+(\d+(?:\.\d+)?)\s+ANGSTROM", texto)
                    m["resolucion"] = float(r.group(1)) if r else None
                elif num == "3" and (texto.strip() == "MODEL INFORMATION" or sm is not None):
                    sm, sm_bloque = _remark3_swissmodel(texto, sm, sm_bloque)
                elif num == "3" and m["r_free"] is None:
                    r = re.match(r"\s*FREE R VALUE\s*:\s*(\d*\.\d+)", texto)
                    m["r_free"] = float(r.group(1)) if r else None
                elif num == "6" and "MODELLER" in texto.upper():
                    m["modelo"] = m["modelo"] or _modelo("MODELLER")
                    r = re.search(r"BEST TEMPLATE % SEQ ID:\s*([\d.]+)", texto.upper())
                    if r:
                        m["modelo"]["calidad"]["template identity"] = float(r.group(1))
                elif num == "200":
                    r = re.match(r"\s*PH\s*:\s*(\d+(?:\.\d+)?)", texto)
                    ph200 = float(r.group(1)) if r and ph200 is None else ph200
                elif num == "280":
                    r280.append(texto)
                elif num == "210":
                    r210.append(texto)
                elif num == "375":
                    r = _RE_ESPECIAL.search(texto)
                    if r:
                        _especial(m, *r.groups())
                elif num == "350":
                    t = texto.strip()
                    if t.startswith("BIOMOLECULE:"):
                        actual = {"id": t.split(":")[1].strip(), "cadenas": [], "autor": None, "software": None,
                                  "programa": None, "operadores": [], "bloques": []}
                        ens.append(actual)
                    elif actual is None:
                        continue
                    elif t.startswith("AUTHOR DETERMINED BIOLOGICAL UNIT:"):
                        actual["autor"] = t.split(":", 1)[1].strip().lower()
                    elif t.startswith("SOFTWARE DETERMINED QUATERNARY STRUCTURE:"):
                        actual["software"] = t.split(":", 1)[1].strip().lower()
                    elif t.startswith("SOFTWARE USED:"):
                        actual["programa"] = t.split(":", 1)[1].strip()
                    elif "CHAINS:" in t:
                        if t.startswith("APPLY") or not actual["bloques"]:  # AND CHAINS: sigue el mismo bloque
                            actual["bloques"].append({"cadenas": [], "operadores": []})
                        for c in t.split("CHAINS:", 1)[1].replace(" AND", ",").split(","):
                            if c.strip() and c.strip() not in actual["cadenas"]:
                                actual["cadenas"].append(c.strip())
                            if c.strip() and c.strip() not in actual["bloques"][-1]["cadenas"]:
                                actual["bloques"][-1]["cadenas"].append(c.strip())
                    elif t.startswith("BIOMT"):
                        p = t.split()
                        if len(p) >= 6:
                            fila = int(p[0][-1])
                            if fila == 1:
                                actual["operadores"].append([])
                                if actual["bloques"]:
                                    actual["bloques"][-1]["operadores"].append(actual["operadores"][-1])
                            if actual["operadores"]:
                                actual["operadores"][-1].append([float(x) for x in p[2:6]])
    m["titulo"] = " ".join(titulo) or None
    m["titulo"] = re.sub(r"\s+", " ", m["titulo"]) if m["titulo"] else None
    if sm is not None:
        m["modelo"] = sm
    elif m["titulo"] and "ALPHAFOLD" in m["titulo"].upper():  # AlphaFold DB: TITLE ALPHAFOLD MONOMER V2.0 PREDICTION...
        v = re.search(r"ALPHAFOLD\s+(.*?)\s*PREDICTION", m["titulo"].upper())
        m["modelo"] = _modelo("AlphaFold", v.group(1).lower() if v else None)
    elif (m["metodo"] or "").upper().startswith("THEORETICAL MODEL") and not m["modelo"]:
        resto = m["metodo"][len("THEORETICAL MODEL"):].strip(" ,()")
        m["modelo"] = _modelo(resto.split()[0] if resto else None, " ".join(resto.split()[1:2]) or None)
    ph = _RE_PH.search(" ".join(r280))
    m["ph"] = float(ph.group(1)) if ph else ph200
    # las condiciones de cristalización enteras: los metales que nombran (metales_cristalizacion)
    m["cristalizacion"] = " ".join(" ".join(r280).split()) or None
    m["nmr"] = _remark210(r210, m["metodo"]) if r210 or "NMR" in (m["metodo"] or "").upper() else None
    for e in ens:  # identidad = la copia que ya está en el fichero
        e["copias"] = len(e["operadores"]) or 1
        e["simetria"] = any(not _identidad(op) for op in e.pop("operadores"))
        # cada APPLY: sus cadenas, cuántas copias hace y cuántas con simetría (5A0U: A con la identidad y G con un
        # operador del cristal = 2 cadenas, 1 movida; no 2 cadenas x 2 operadores)
        e["bloques"] = [{"cadenas": b["cadenas"], "copias": len(b["operadores"]) or 1,
                         "simetria": sum(1 for op in b["operadores"] if not _identidad(op))} for b in e["bloques"]]
        e["como"] = "author_and_software" if e["autor"] and e["software"] else ("author" if e["autor"] else
                                                                                 "software")
        e["oligomero"] = e["autor"] or e["software"]
    m["ensamblajes"] = ens
    m["nombres"] = nombres
    return m


def _remark3_swissmodel(texto, sm, bloque):
    """Una línea de REMARK 3 de un modelo de SWISS-MODEL: MODEL INFORMATION (GMQE, QMEANDisCo global, OSTAT) y cada
    TEMPLATE n (PDBID, CHAIN, MTHD, SID = identidad, OSTAT, LIGND = ligandos de la plantilla). -> (sm, bloque)"""
    t = texto.strip()
    if sm is None:
        sm = _modelo("SWISS-MODEL")
    if t == "MODEL INFORMATION" or t.startswith("MODEL LIGAND"):
        return sm, t.split()[1].lower()
    if t.startswith("TEMPLATE"):
        sm["plantillas"].append({"pdb": None, "cadena": None, "metodo": None, "identidad": None, "oligomero": None,
                                 "ligandos": []})
        return sm, "plantilla"
    p = t.split(None, 1)
    if len(p) < 2:
        return sm, bloque
    clave, valor = p[0], p[1].strip()
    if re.match(r"\d+ ", valor):  # continuación: LIGND 2 SAM
        valor = valor.split(None, 1)[1] if len(valor.split()) > 1 else ""
    if bloque == "information":
        if clave == "ENGIN":
            sm["version"] = valor
        elif clave == "VERSN":
            sm["version"] = f"{sm['version'] or ''} {valor}".strip()
        elif clave in ("GMQE", "QMNDG", "QMN4"):
            sm["calidad"][{"GMQE": "GMQE", "QMNDG": "QMEANDisCo", "QMN4": "QMEAN4"}[clave]] = _numero(valor)
        elif clave == "OSTAT":
            sm["oligomero"] = valor
    elif bloque == "plantilla" and sm["plantillas"]:
        x = sm["plantillas"][-1]
        if clave == "PDBID":
            x["pdb"] = valor.upper()
        elif clave == "CHAIN":
            x["cadena"] = valor
        elif clave == "MTHD":
            x["metodo"] = valor
        elif clave == "SID":
            x["identidad"] = _numero(valor)
        elif clave == "OSTAT":
            x["oligomero"] = valor
        elif clave == "LIGND" and valor:
            x["ligandos"].append(valor)
    return sm, bloque


def _identidad(op):
    """BIOMT (3 filas de 4) o matriz 3x3 + vector: ¿es la identidad?"""
    if len(op) != 3:
        return False
    return all(abs(op[i][j] - (1.0 if i == j else 0.0)) < 1e-4 for i in range(3) for j in range(3)) and \
        all(abs(op[i][3]) < 1e-3 for i in range(3))


# ------------------------------------------------------------------------------------------------ mmCIF
class _LectorCif:
    """Lee las categorías pedidas de un mmCIF (pares _cat.campo valor y bucles loop_, con valores entre comillas o
    en bloques ;...;). Los bucles que no se piden (sobre todo _atom_site) se saltan línea a línea, sin trocearlos.
    De _atom_site solo se guardan los pares (label_asym_id, auth_asym_id) distintos"""

    def __init__(self, categorias):
        self.quiero = set(categorias)
        self.datos = {}
        self.modo = None        # "campos": cabecera de un loop_; "valores": sus filas
        self.cat = None
        self.campos = []
        self.valores = []
        self.guardar = False
        self.pendiente = None   # (cat, campo) de un par cuyo valor aún no ha llegado
        self.asym = set()

    def cerrar(self):
        self.modo, self.cat, self.campos, self.valores, self.guardar = None, None, [], [], False

    def valor(self, v):
        if self.modo == "campos":
            self.modo = "valores"
        if self.modo == "valores":
            if self.guardar:
                self.valores.append(v)
                if len(self.valores) == len(self.campos):
                    fila = dict(zip(self.campos, self.valores))
                    if self.cat == "_atom_site":
                        self.asym.add((fila.get("label_asym_id"), fila.get("auth_asym_id")))
                    else:
                        self.datos.setdefault(self.cat, []).append(fila)
                    self.valores = []
            return
        if self.pendiente:
            cat, campo = self.pendiente
            self.pendiente = None
            if cat in self.quiero:
                self.datos.setdefault(cat, [{}])[0][campo] = v

    def token(self, t):
        if t == "loop_":
            self.cerrar()
            self.modo = "campos"
            return
        if t.startswith(("data_", "save_")) or t == "global_":
            self.cerrar()
            return
        if t.startswith("_"):
            cat, _, campo = t.partition(".")
            if self.modo == "campos":
                self.cat = cat
                self.campos.append(campo)
                self.guardar = cat in self.quiero
                return
            if self.modo == "valores":
                self.cerrar()
            self.pendiente = (cat, campo)
            return
        if len(t) >= 2 and t[0] == t[-1] and t[0] in "'\"":
            t = t[1:-1]
        self.valor("" if t in (".", "?") else t)

    def leer(self, ruta):
        texto = None
        with open(ruta, errors="replace") as f:
            for linea in f:
                if texto is not None:  # dentro de un bloque ;...;
                    if linea.startswith(";"):
                        self.valor("\n".join(texto).strip())
                        texto = None
                        linea = linea[1:]
                        if not linea.strip():
                            continue
                    else:
                        texto.append(linea.rstrip("\n"))
                        continue
                if linea.startswith(";"):
                    texto = [linea[1:].rstrip("\n")]
                    continue
                s = linea.strip()
                if not s or s[0] == "#":
                    continue
                if self.modo == "valores" and not self.guardar and not s.startswith(("_", "loop_", "data_")):
                    continue  # filas de un bucle que no se pide
                for t in _RE_CIF.findall(s):
                    if t[0] == "#":  # comentario hasta el final de la línea
                        break
                    self.token(t)
        return self.datos


def leer_cif(ruta, categorias):
    """{categoría: [filas]} de las categorías pedidas (con el _: "_struct_ref"); "_atom_site" da [(label, auth)]"""
    lector = _LectorCif(categorias)
    datos = lector.leer(ruta)
    if "_atom_site" in categorias:
        datos["_atom_site"] = sorted(lector.asym, key=str)
    return datos


def asym_atom_site(ruta):
    """{label_asym_id: auth_asym_id} de _atom_site, deprisa (split por línea; con comillas, el troceo de mmCIF):
    para los mmCIF sin _pdbx_poly_seq_scheme (los convertidos con otros programas). Las filas, de n en n valores
    (sistema_utils.filas_bucle): antes una por línea, y con cada átomo en dos líneas no salía ninguna"""
    import sistema_utils
    campos, pares = [], {}
    with open(ruta, errors="replace") as f:
        lineas = enumerate(f, 1)
        for n, linea in lineas:
            if linea.startswith("_atom_site."):
                campos.append(linea.split()[0][len("_atom_site."):])
                continue
            if not campos or not linea.strip() or linea.lstrip().startswith("#"):
                continue
            filas = sistema_utils.filas_bucle(itertools.chain([(n, linea)], lineas), len(campos))
            for tipo, _, valores in filas:
                if tipo == "fila":
                    fila = dict(zip(campos, (v[1:-1] if v[:1] in "'\"" and v[-1:] == v[:1] else v for v in valores)))
                    pares.setdefault(fila.get("label_asym_id"), fila.get("auth_asym_id"))
            break
    return pares


def ensamblaje_trasplante(meta, copias):
    """Las copias que hizo --transplant oligomer=<esta entrada>:<n> con la simetría del cristal (5VWV:2, el dímero de
    BAK con los dominios intercambiados, y sus dos BIM): ese ensamblaje es ahora el fichero (sus cadenas y las copias
    nuevas, sin simetría) y es el que vale (no se propone chains con el del autor, que quitaría las copias). copias:
    las del .json del trasplante"""
    codigo = (meta.get("codigo") or "").upper()
    suyas = [x for x in copias if codigo and (x.get("plantilla") or "").upper() == codigo and x.get("ensamblaje")]
    if not suyas:
        return
    ident = str(suyas[0]["ensamblaje"])
    for e in meta.get("ensamblajes") or []:
        if str(e.get("id")) == ident:
            nuevas = [x["cadena"] for x in suyas if str(x["ensamblaje"]) == ident]
            cadenas = e["cadenas"] + [c for c in nuevas if c not in e["cadenas"]]
            e.update(cadenas=cadenas, copias=1, simetria=False, elegido=True, trasplante=nuevas,
                     bloques=[{"cadenas": cadenas, "copias": 1, "simetria": 0}])


def operadores_ensamblaje(expresion):
    """'1' / '1,2' / '1-4' / '(1-4)' / '(1,2)(3-5)' -> [[ids de cada grupo]] (las copias son el producto)"""
    grupos = re.findall(r"\(([^)]*)\)", expresion) or [expresion]
    res = []
    for g in grupos:
        ids = []
        for parte in g.split(","):
            parte = parte.strip()
            if "-" in parte and all(x.strip().isdigit() for x in parte.split("-", 1)):
                a, b = (int(x) for x in parte.split("-", 1))
                ids += [str(i) for i in range(a, b + 1)]
            elif parte:
                ids.append(parte)
        res.append(ids)
    return res


def _meta_cif(ruta):
    m = vacio()
    cats = ["_entry", "_struct", "_exptl", "_refine", "_reflns", "_em_3d_reconstruction", "_exptl_crystal_grow",
            "_struct_ref", "_struct_ref_seq", "_struct_ref_seq_dif", "_entity_poly", "_entity_poly_seq",
            "_pdbx_struct_assembly", "_pdbx_struct_assembly_gen", "_pdbx_struct_oper_list", "_chem_comp",
            "_pdbx_poly_seq_scheme", "_pdbx_nonpoly_scheme", "_pdbx_branch_scheme", "_software", "_ma_model_list",
            "_ma_qa_metric", "_ma_qa_metric_global", "_ma_template_ref_db_details", "_struct_conn",
            "_pdbx_nmr_exptl_sample_conditions", "_pdbx_nmr_sample_details", "_pdbx_nmr_exptl_sample",
            "_pdbx_nmr_representative", "_pdbx_nmr_ensemble", "_pdbx_struct_special_symmetry"]
    d = leer_cif(ruta, cats)

    def primero(cat, campo):
        return next((f.get(campo) for f in d.get(cat, []) if f.get(campo)), None)

    m["codigo"] = primero("_entry", "id")
    m["titulo"] = re.sub(r"\s+", " ", primero("_struct", "title") or "").strip() or None
    m["metodo"] = ", ".join(f["method"] for f in d.get("_exptl", []) if f.get("method")) or None
    m["resolucion"] = _numero(primero("_refine", "ls_d_res_high") or primero("_reflns", "d_resolution_high")
                              or primero("_em_3d_reconstruction", "resolution"))
    m["r_free"] = _numero(primero("_refine", "ls_R_factor_R_free"))
    m["ph"] = _numero(primero("_exptl_crystal_grow", "pH"))
    m["cristalizacion"] = " ".join((primero("_exptl_crystal_grow", "pdbx_details") or "").split()) or None
    if m["ph"] is None:
        ph = _RE_PH.search(primero("_exptl_crystal_grow", "pdbx_details") or "")
        m["ph"] = float(ph.group(1)) if ph else None
    m["nmr"] = _nmr_cif(d, m["metodo"])

    refs = {f.get("id"): f for f in d.get("_struct_ref", [])}
    for f in d.get("_struct_ref_seq", []):
        r = refs.get(f.get("ref_id"), {})
        m["referencias"].append({
            "cadena": f.get("pdbx_strand_id") or "_", "base": r.get("db_name", ""),
            "acceso": f.get("pdbx_db_accession") or r.get("pdbx_db_accession", ""), "id": r.get("db_code", ""),
            "pdb": [_entero(f.get("pdbx_auth_seq_align_beg")), _entero(f.get("pdbx_auth_seq_align_end"))],
            "ref": [_entero(f.get("db_align_beg")), _entero(f.get("db_align_end"))]})
    for f in d.get("_struct_ref_seq_dif", []):
        m["diferencias"].append({
            "cadena": f.get("pdbx_pdb_strand_id") or "_", "resn": f.get("mon_id", ""),
            "resi": _entero(f.get("pdbx_auth_seq_num")), "icode": f.get("pdbx_pdb_ins_code", ""),
            "acceso": f.get("pdbx_seq_db_accession_code", ""), "ref_resn": f.get("db_mon_id", ""),
            "ref_num": _entero(f.get("pdbx_seq_db_seq_num")), "tipo": (f.get("details") or "").upper()})

    # Secuencia del constructo de cada cadena (del autor): la de su entidad
    por_entidad = {}
    for f in d.get("_entity_poly_seq", []):
        lista = por_entidad.setdefault(f.get("entity_id"), {})
        lista.setdefault(_entero(f.get("num")), f.get("mon_id"))  # hetero: la primera
    for f in d.get("_entity_poly", []):
        seq = [r for _, r in sorted(por_entidad.get(f.get("entity_id"), {}).items(), key=lambda x: x[0] or 0)]
        for c in (f.get("pdbx_strand_id") or "").split(","):
            if c.strip() and seq:
                m["secuencias"][c.strip()] = seq

    # Ensamblajes: las cadenas del autor de cada asym_id (de los *_scheme o, si no están, de _atom_site)
    asym = {}
    for cat, campo in (("_pdbx_poly_seq_scheme", "pdb_strand_id"), ("_pdbx_nonpoly_scheme", "pdb_strand_id"),
                       ("_pdbx_branch_scheme", "pdb_asym_id")):
        for f in d.get(cat, []):
            asym.setdefault(f.get("asym_id"), f.get(campo))
    if not asym and d.get("_pdbx_struct_assembly_gen"):
        asym = asym_atom_site(ruta)
    oper = {}
    for f in d.get("_pdbx_struct_oper_list", []):
        try:
            mat = [[float(f[f"matrix[{i}][{j}]"]) for j in (1, 2, 3)] + [float(f[f"vector[{i}]"])] for i in (1, 2, 3)]
        except (KeyError, ValueError):
            mat = None
        oper[f.get("id")] = "identity" in (f.get("type") or "") or (mat is not None and _identidad(mat))
    for a in d.get("_pdbx_struct_assembly", []):
        cadenas, copias, simetria, bloques = [], 0, False, []
        for g in (x for x in d.get("_pdbx_struct_assembly_gen", []) if x.get("assembly_id") == a.get("id")):
            suyas = []
            for x in (g.get("asym_id_list") or "").split(","):
                c = asym.get(x.strip(), x.strip())
                if c and c not in cadenas:
                    cadenas.append(c)
                if c and c not in suyas:
                    suyas.append(c)
            grupos = operadores_ensamblaje(g.get("oper_expression") or "1")
            copias += _producto(grupos)
            simetria = simetria or any(not oper.get(i, True) for x in grupos for i in x)
            identidades = _producto([[i for i in x if oper.get(i, True)] for x in grupos])
            bloques.append({"cadenas": suyas, "copias": _producto(grupos), "simetria": _producto(grupos) - identidades})
        detalles = a.get("details") or ""
        olig = (a.get("oligomeric_details") or "").lower() or None
        m["ensamblajes"].append({
            "id": a.get("id"), "cadenas": cadenas, "copias": copias or 1, "simetria": simetria, "bloques": bloques,
            "autor": olig if "author" in detalles else None, "software": olig if "software" in detalles else None,
            "programa": a.get("method_details") or None, "oligomero": olig,
            "como": "author_and_software" if "author" in detalles and "software" in detalles else
                    ("author" if "author" in detalles else "software")})
    m["nombres"] = {f.get("id"): f.get("name") for f in d.get("_chem_comp", []) if f.get("id") and f.get("name")}
    for f in d.get("_struct_conn", []):
        if (f.get("conn_type_id") or "").lower() == "disulf":
            x = _disulfuro(f.get("ptnr1_auth_asym_id") or f.get("ptnr1_label_asym_id") or "",
                           f.get("ptnr1_auth_seq_id") or f.get("ptnr1_label_seq_id"), f.get("pdbx_ptnr1_PDB_ins_code"),
                           f.get("ptnr2_auth_asym_id") or f.get("ptnr2_label_asym_id") or "",
                           f.get("ptnr2_auth_seq_id") or f.get("ptnr2_label_seq_id"), f.get("pdbx_ptnr2_PDB_ins_code"),
                           f.get("ptnr1_symmetry"), f.get("ptnr2_symmetry"), f.get("pdbx_dist_value"))
            if x:
                m["disulfuros"].append(x)
    for f in d.get("_pdbx_struct_special_symmetry", []):
        _especial(m, f.get("auth_comp_id") or f.get("label_comp_id"), f.get("auth_asym_id") or f.get("label_asym_id"),
                  f.get("auth_seq_id") or f.get("label_seq_id"), f.get("PDB_ins_code"))
    # Modelo predicho (ModelCIF: categorías _ma_; o el programa en _software)
    programa = next((f.get("name") for f in d.get("_software", []) if (f.get("name") or "").upper().replace(
        "-", "").startswith(PROGRAMAS_PREDICCION)), None)
    if programa or d.get("_ma_model_list") or d.get("_ma_qa_metric"):
        grupo = primero("_ma_model_list", "model_group_name") or ""
        m["modelo"] = _modelo(programa or (grupo.split()[0] if grupo else None),
                              next((f.get("version") for f in d.get("_software", []) if f.get("name") == programa),
                                   None) if programa else None)
        for met in d.get("_ma_qa_metric", []):
            if met.get("mode") == "global":
                valor = next((f.get("metric_value") for f in d.get("_ma_qa_metric_global", [])
                              if f.get("metric_id") == met.get("id")), None)
                if valor is not None:
                    m["modelo"]["calidad"][met.get("name") or met.get("type") or "?"] = _numero(valor)
        m["modelo"]["plantillas"] = [{"pdb": f.get("db_accession_code").upper(), "cadena": None, "metodo": None,
                                      "identidad": None, "oligomero": None, "ligandos": []}
                                     for f in d.get("_ma_template_ref_db_details", [])
                                     if f.get("db_name") == "PDB" and f.get("db_accession_code")]
    return m


# Programas de predicción que escriben el pLDDT en la columna del factor B (sin guion, en mayúsculas)
PROGRAMAS_PREDICCION = ("ALPHAFOLD", "COLABFOLD", "ESMFOLD", "ROSETTAFOLD", "OPENFOLD", "BOLTZ", "CHAI", "PROTENIX",
                        "HELIXFOLD", "OMEGAFOLD")


def _producto(grupos):
    n = 1
    for g in grupos:
        n *= len(g)
    return n


def _solo_codigos(m):
    """La cabecera m sin los códigos (el suyo y los de las plantillas del modelo) que no son del PDB (_RE_CODIGO):
    AF-P0A9N4-F1 de un modelo de AlphaFold, o ../../X"""
    for x, k in [(m, "codigo")] + [(t, "pdb") for t in (m["modelo"] or {}).get("plantillas") or []]:
        if x[k] and not _RE_CODIGO.fullmatch(x[k]):
            x[k] = None
    return m


def metadatos(ruta):
    """Lo que dice la cabecera del PDB o mmCIF (vacio() si no hay nada o no se puede leer)"""
    try:
        with open(ruta, errors="replace") as f:
            for linea in f:
                if linea.strip():
                    cif = linea.startswith("data_") or ruta.lower().endswith((".cif", ".mmcif"))
                    break
            else:
                return vacio()
        return _solo_codigos(_meta_cif(ruta) if cif else _meta_pdb(ruta))
    except (OSError, ValueError):
        return vacio()


def conjunto_de(ruta, pedido=None, meta=None):
    """El conjunto de RMN de un fichero (conjunto_nmr) con el modelo que se usa: pedido (model = N de system.conf), el
    representativo de su cabecera (meta, o la del propio fichero) o el más cercano a la media. None si tiene un
    modelo. SystemExit si se pide uno que no está"""
    import sistema_utils  # aquí, como en residuos_opm
    orden, coords = sistema_utils.ca_modelos(ruta)
    if len(orden) < 2:
        return None
    n = sistema_utils.numero_modelo(pedido)
    if str(pedido or "").strip() and n not in orden:
        raise SystemExit(f"ERROR: model = {pedido}: {os.path.basename(ruta)} has no such model (it has {len(orden)}: "
                         f"{orden[0]}-{orden[-1]})")
    nmr = (meta if meta is not None else metadatos(ruta)).get("nmr") or {}
    res = conjunto_nmr(orden, coords, n, nmr.get("representativo"))
    # los tramos mal definidos con las claves del review ('A:12': las cadenas que pone leer_pdb), por las coordenadas
    # de los CA del modelo usado; se queda lo que va a review.json
    claves = {}
    if res.get("mal"):
        por_xyz = {tuple(round(v, 3) for v in coords[res["usado"]][k]): k for k in coords[res["usado"]]}
        for r in sistema_utils.residuos(sistema_utils.leer_pdb(ruta, res["usado"])):
            ca = next((a for a in r["atomos"] if a["nombre"] == "CA"), None)
            k = por_xyz.get((round(ca["x"], 3), round(ca["y"], 3), round(ca["z"], 3))) if ca else None
            if k:
                claves[k] = r["clave"]
    res["tramos"] = [list(x) for x in tramos_mal_definidos(res, claves)]
    res["dispersion_max"] = max(res["dispersion"].values()) if res["dispersion"] else None
    del res["dispersion"], res["mal"]
    return res


def cadena_sin_letra(meta, mapa):
    """Las líneas de la cabecera de un PDB sin letras de cadena (DBREF, SEQADV, SEQRES con la columna en blanco: '_')
    con la letra que les da sistema_utils.leer_pdb (mapa: sistema_utils.letras_sin_cadena)"""
    if not mapa:
        return meta
    for r in meta.get("referencias", []) + meta.get("diferencias", []):
        if r.get("cadena") == "_":
            r["cadena"] = mapa.get(r.get("resi"), mapa["primera"])
    secuencias = meta.get("secuencias") or {}
    if "_" in secuencias and mapa["primera"] not in secuencias:
        secuencias[mapa["primera"]] = secuencias.pop("_")
    for x in meta.get("disulfuros") or []:
        for k in ("a", "b"):
            if x[k].startswith("_:"):
                n = _entero(re.match(r"-?\d+", x[k][2:]).group(0))
                x[k] = f"{mapa.get(n, mapa['primera'])}:{x[k][2:]}"
    for x in meta.get("especiales") or []:
        if x["clave"].startswith("_:"):
            n = _entero(re.match(r"-?\d+", x["clave"][2:]).group(0))
            x["clave"] = f"{mapa.get(n, mapa['primera'])}:{x['clave'][2:]}"
    return meta


def cabecera_partidas(meta, partidas):
    """La cabecera de una cadena que leer_pdb partió en varias (un trímero escrito todo como cadena A:
    sistema_utils.cadenas_partidas): sus DBREF, SEQADV y SEQRES valen también para las copias nuevas (B, C...), y las
    copias nuevas están en los ensamblajes de la de antes (los de la cabecera son de las letras del fichero: sin ellas,
    chains = las del ensamblaje dejaba fuera la parte nueva, el receptor beta2 con su agonista de 3SN6)"""
    for orig, partes in (partidas or {}).items():
        nuevas = [p[0] for p in partes if p[0] != orig]
        for e in meta.get("ensamblajes") or []:
            for x in [e] + list(e.get("bloques") or []):
                if orig in x.get("cadenas", []):
                    i = x["cadenas"].index(orig) + 1
                    x["cadenas"] = x["cadenas"][:i] + [c for c in nuevas if c not in x["cadenas"]] + x["cadenas"][i:]
        for letra in nuevas:
            for clave in ("referencias", "diferencias"):
                meta[clave] = meta.get(clave, []) + [dict(r, cadena=letra) for r in meta.get(clave, [])
                                                     if r.get("cadena") == orig]
            secuencias = meta.get("secuencias") or {}
            if orig in secuencias and letra not in secuencias:
                secuencias[letra] = list(secuencias[orig])
            # los disulfuros dentro de la cadena, también en cada copia (los de entre copias no se saben)
            meta["disulfuros"] = (meta.get("disulfuros") or []) + [
                dict(x, a=letra + x["a"][len(orig):], b=letra + x["b"][len(orig):]) for x in meta.get("disulfuros") or []
                if x["a"].split(":")[0] == orig and x["b"].split(":")[0] == orig]
            # y lo que está en una posición especial (con el nombre del residuo: marcar_especiales)
            meta["especiales"] = (meta.get("especiales") or []) + [
                dict(x, clave=letra + x["clave"][len(orig):]) for x in meta.get("especiales") or []
                if x["clave"].split(":")[0] == orig]
    return meta


def marcar_especiales(meta, lista):
    """Los residuos de la lista que la cabecera pone en una posición especial del cristal (un eje de simetría: los Zn
    de la insulina 4INS, que se reparten las tres copias del hexámero), con r["especial"] = True. Las aguas no: de
    ellas no se dice nada. Con la cabecera ya con las letras de la lista (cadena_sin_letra, cabecera_partidas)"""
    claves = {(x["resn"], x["clave"]) for x in meta.get("especiales") or []}
    for r in lista:
        if r["tipo"] != "agua" and (r["resn"], r["clave"]) in claves:
            r["especial"] = True
    return lista


def cabecera(ruta, carpetas=()):
    """(metadatos, fichero de donde salen): los del propio fichero o, si no tiene cabecera (un PDB preparado a
    mano), los de otro fichero del mismo código en esas carpetas (00_source/: el original o <código>_header.cif
    que baja el portal)"""
    meta = metadatos(ruta)
    if tiene_cabecera(meta):
        return meta, ruta
    cod = codigo(ruta, meta)
    if cod:
        for carpeta in carpetas:
            if not os.path.isdir(carpeta):
                continue
            for f in sorted(os.listdir(carpeta)):
                otro = os.path.join(carpeta, f)
                if f.upper().startswith(cod) and os.path.isfile(otro) and \
                        os.path.realpath(otro) != os.path.realpath(ruta):
                    m = metadatos(otro)
                    if tiene_cabecera(m):
                        return m, otro
    return meta, ruta


# ------------------------------------------------------------------------------------------------ UniProt y CCD
def es_acceso(texto):
    """¿Es un acceso de UniProt (RE_ACCESO_UNIPROT)?"""
    return bool(RE_ACCESO_UNIPROT.fullmatch(texto or ""))


def _es_uniprot(ref):
    """¿Es una referencia (DBREF / _struct_ref_seq) a UniProt?"""
    return (ref.get("base") or "").upper() in ("UNP", "UNIPROT")


def _cadenas_acceso(meta):
    """{acceso: [sus cadenas]} de la cabecera (DBREF / _struct_ref_seq con base UNP), en orden, como los escribe ('' si
    falta: '?' o '.' en el mmCIF)"""
    res = {}
    for r in meta.get("referencias", []):
        if _es_uniprot(r):
            res.setdefault(r.get("acceso") or "", []).append(r.get("cadena"))
    return res


def accesos_uniprot(meta):
    """Los accesos de UniProt de las cadenas (DBREF / _struct_ref_seq con base UNP), en orden. Los que no lo son no:
    su cadena queda como una sin DBREF (accesos_malos)"""
    return [a for a in _cadenas_acceso(meta) if es_acceso(a)]


def accesos_malos(meta):
    """{texto: [cadenas]} de lo que la cabecera da como acceso de UniProt y no lo es ('' si no da ninguno)"""
    return {a: list(dict.fromkeys(cs)) for a, cs in _cadenas_acceso(meta).items() if not es_acceso(a)}


def sin_accesos_malos(meta):
    """La cabecera sin las referencias a UniProt cuyo acceso no lo es o falta: su cadena queda como una sin DBREF (las
    referencias a otras bases se quedan). Las diferencias (SEQADV) se quedan todas, y la que da un acceso que no lo es,
    sin él, también en una cadena con sus referencias buenas: la mutación la dice la cabecera, y de qué entrada es no se
    sabe"""
    refs = [r for r in meta.get("referencias", []) if not _es_uniprot(r) or es_acceso(r.get("acceso"))]
    difs = []
    for x in meta.get("diferencias") or []:
        acceso = x.get("acceso") or ""
        # el de una referencia de la cadena vale (el PDB lo corta a 9 columnas en el SEQADV)
        if not es_acceso(acceso) and not any(
                r["cadena"] == x["cadena"] and (r.get("acceso") or "").startswith(acceso) for r in refs):
            x = dict(x, acceso="")
        difs.append(x)
    return dict(meta, referencias=refs, diferencias=difs)


def de_uniprot(acceso):
    """'UniProt P01116', o 'UniProt' de una diferencia sin acceso (sin_accesos_malos)"""
    return f"UniProt {acceso}" if acceso else "UniProt"


def _posicion(loc, lado):
    try:
        v = loc[lado]["value"]
        return int(v) if v is not None else None
    except (KeyError, TypeError, ValueError):
        return None


def consulta_rcsb(codigo):
    """Cuerpo de la consulta a data.rcsb.org/graphql: de cada cadena, su numeración del autor y sus segmentos"""
    return {"query": '{ entry(entry_id:"%s") { polymer_entities { polymer_entity_instances { '
                     'rcsb_polymer_entity_instance_container_identifiers { auth_asym_id auth_to_entity_poly_seq_mapping }'
                     ' rcsb_polymer_instance_feature { type provenance_source feature_positions { beg_seq_id end_seq_id'
                     ' } } } } } }' % codigo.upper()}


def _evidencia(evidencias):
    """'experiment' / 'similarity' / 'prediction' (análisis de secuencia, anotación automática) / '' (sin código:
    en Swiss-Prot, lo puso un curador)"""
    codigos = {e.get("evidenceCode") for e in evidencias or [] if isinstance(e, dict)}
    if codigos & _EXPERIMENTO:
        return "experiment"
    if codigos & _SIMILITUD:
        return "similarity"
    return "prediction" if codigos else ""


# Los términos del vocabulario de lugares subcelulares de UniProt (rest.uniprot.org/locations) que llevan "membrane"
# en el nombre sin ser una bicapa: la membrana basal (una matriz extracelular) y los espacios intermembrana (el agua
# entre dos membranas). Por el id que da UniProt con cada lugar (el de su término más concreto): {id: nombre}
NO_BICAPA = {"SL-0025": "Basement membrane", "SL-0052": "Chloroplast intermembrane space",
             "SL-0121": "Forespore intermembrane space", "SL-0169": "Mitochondrion intermembrane space",
             "SL-0184": "Nucleus intermembrane space", "SL-0212": "Plastid intermembrane space",
             "SL-0360": "Organellar chromatophore intermembrane space", "SL-0440": "Mitosome intermembrane space",
             "SL-0481": "Cyanelle intermembrane space"}


def en_bicapa(lugar):
    """Si un lugar de UniProt (una entrada de "lugares" de membrana_uniprot) está en una bicapa: con topología
    (Single-pass, Multi-pass, Peripheral, Lipid-anchor, GPI-anchor...), o con "membrane" en su valor (en cualquier
    parte de la ruta: "Membrane, clathrin-coated pit" y "Endomembrane system" lo son) y un término que no es de
    NO_BICAPA (el citocromo c, "Mitochondrion intermembrane space", no lo es). Sin id (datos de antes, o escrito a
    mano), el término es lo último de la ruta (tras la última ", "), sin mayúsculas"""
    if lugar.get("topologia"):
        return True
    valor = (lugar.get("lugar") or "").lower()
    if "membrane" not in valor:
        return False
    if lugar.get("id"):
        return lugar["id"] not in NO_BICAPA
    return valor.split(", ")[-1] not in {x.lower() for x in NO_BICAPA.values()}


def membrana_uniprot(datos):
    """Lo que dice de la membrana una entrada de UniProt (la de rest.uniprot.org o una de la búsqueda de la familia):
    {"lugares": [{"lugar", "id" (el de su término en UniProt, SL-0169), "topologia", "lado", "evidencia"}],
    "segmentos": [{"tipo", "desde", "hasta", "nota", "evidencia"}], "dominios": [{"desde", "hasta", "lado",
    "evidencia"}] (Topological domain: de qué lado de la membrana está cada tramo, Cytoplasmic, Extracellular...),
    "lipidos": [texto], "tipo": "transmembrane" /
    "peripheral" / "lipid anchor" / "membrane" / None, "evidencia": la del tipo}"""
    lugares, segmentos, lipidos, dominios = [], [], [], []
    for c in datos.get("comments") or []:
        if c.get("commentType") != "SUBCELLULAR LOCATION":
            continue
        for x in c.get("subcellularLocations") or []:
            loc, top, ori = x.get("location") or {}, x.get("topology") or {}, x.get("orientation") or {}
            lugar = {"lugar": loc.get("value"), "id": loc.get("id"), "topologia": top.get("value"),
                     "lado": ori.get("value"),
                     "evidencia": _evidencia(top.get("evidences") if top else loc.get("evidences"))}
            if lugar not in lugares:  # uno por isoforma: BIM (O43521) tiene "Mitochondrion" cuatro veces
                lugares.append(lugar)
    for f in datos.get("features") or []:
        loc = f.get("location") or {}
        if f.get("type") in ("Transmembrane", "Intramembrane"):
            segmentos.append({"tipo": f["type"].lower(), "desde": _posicion(loc, "start"), "hasta": _posicion(loc, "end"),
                              "nota": f.get("description") or "", "evidencia": _evidencia(f.get("evidences"))})
        elif f.get("type") == "Lipidation":
            lipidos.append({"nota": f.get("description") or "lipid", "pos": _posicion(loc, "start")})
        elif f.get("type") == "Topological domain" and f.get("description"):
            dominios.append({"desde": _posicion(loc, "start"), "hasta": _posicion(loc, "end"),
                             "lado": f["description"], "evidencia": _evidencia(f.get("evidences"))})
    tipo, evidencia = None, ""
    orden = {"experiment": 0, "": 1, "similarity": 2, "prediction": 3}
    for l in sorted(lugares, key=lambda x: orden[x["evidencia"]]):
        t = (l["topologia"] or "").lower()
        if "pass" in t or "transmembrane" in t:
            tipo, evidencia = "transmembrane", l["evidencia"]
        elif "peripheral" in t:
            tipo, evidencia = "peripheral", l["evidencia"]
        elif "anchor" in t:
            tipo, evidencia = "lipid anchor", l["evidencia"]
        if tipo:
            break
    if not tipo and segmentos:
        mejor = min(segmentos, key=lambda x: orden[x["evidencia"]])
        tipo, evidencia = "transmembrane", mejor["evidencia"]
    if not tipo and any(en_bicapa(l) for l in lugares):
        tipo = "membrane"
        evidencia = min((l["evidencia"] for l in lugares if en_bicapa(l)), key=lambda e: orden[e])
    return {"lugares": lugares, "segmentos": segmentos, "dominios": dominios, "lipidos": lipidos, "tipo": tipo,
            "evidencia": evidencia}


def estructuras_uniprot(datos):
    """Las estructuras del PDB de una entrada de UniProt (sus referencias cruzadas): [{"pdb", "metodo", "resolucion",
    "rangos": [[desde, hasta]]}], con los tramos de UniProt que tiene cada una ("Chains": "A/C=68-146, B=1-30"; lo
    que dice SIFTS de la secuencia depositada: no todo tiene por qué tener coordenadas)"""
    res = []
    for x in datos.get("uniProtKBCrossReferences") or []:
        if x.get("database") != "PDB" or not x.get("id"):
            continue
        p = {y.get("key"): y.get("value") for y in x.get("properties") or []}
        rangos = []
        for parte in (p.get("Chains") or "").split(","):
            m = re.search(r"=\s*(\d+)\s*-\s*(\d+)", parte)
            if m and [int(m.group(1)), int(m.group(2))] not in rangos:
                rangos.append([int(m.group(1)), int(m.group(2))])
        res.append({"pdb": x["id"].lower(), "metodo": p.get("Method") or "", "resolucion": p.get("Resolution") or "",
                    "rangos": rangos})
    return res


def familia_panther(datos):
    """El id de la familia de PANTHER de una entrada de UniProt (PTHR43706, sin la subfamilia) o None"""
    for x in datos.get("uniProtKBCrossReferences") or []:
        if x.get("database") == "PANTHER" and x.get("id") and ":" not in x["id"]:
            return x["id"]
    return None


def resumen_familia(datos):
    """Las proteínas revisadas de una familia (búsqueda de UniProt, URL_FAMILIA): {"proteinas": [{"acceso",
    "nombre", "organismo", "pdb", "membrana"}], "completa": False si la búsqueda llegó al máximo (size=100)}"""
    res = []
    resultados = (datos or {}).get("results") or []
    for e in resultados:
        desc = e.get("proteinDescription") or {}
        try:
            nombre = desc["recommendedName"]["fullName"]["value"]
        except (KeyError, TypeError):
            nombre = None
        res.append({"acceso": e.get("primaryAccession"), "nombre": nombre,
                    "organismo": re.sub(r"\s*\(.*\)$", "", (e.get("organism") or {}).get("scientificName") or ""),
                    "pdb": [x.get("id") for x in e.get("uniProtKBCrossReferences") or [] if x.get("database") == "PDB"],
                    "membrana": membrana_uniprot(e)})
    return {"proteinas": res, "completa": len(resultados) < 100}


def texto_homologa(h):
    """De dónde es la estructura de OPM que se usa: 'this structure', 'same protein: ...' (otra estructura de la
    misma proteína, por su secuencia) o 'same family: ...'"""
    if not h:
        return "this structure"
    return f"{'same protein' if h.get('misma') else 'same family'}: {h['organismo']}, UniProt {h['acceso']}"


MISMA_PROTEINA = 0.95                 # identidad (y cobertura de la cadena) de una del RCSB para tomar su UniProt


def misma_proteina(h, info):
    """¿Es el acierto h del RCSB (de identity.json) una estructura experimental de la misma proteína que la cadena
    (info)? Con la UniProt de la cadena, las que la tienen (o la canónica de su isoforma, u otro acceso con la misma
    secuencia en UniParc): la HRAS está al 96 % de la KRAS y no es ella. Sin UniProt (o una entidad sin ella), las de
    >= MISMA_PROTEINA de identidad"""
    return not h.get("computado") and _misma(h, info)


def _misma(h, info):
    """misma_proteina, sea una estructura o un modelo de AlphaFold DB"""
    propias = {a.split("-")[0] for a in [info.get("uniprot"), info.get("canonica")]
               + list((info.get("uniparc") or {}).get("activos") or []) if a}
    if propias and h.get("uniprot"):
        return bool(propias & {u.split("-")[0] for u in h["uniprot"]})
    return h["identidad"] >= MISMA_PROTEINA


def _propias_opm(carpeta, vistas, indice=None):
    """Las estructuras de las propias UniProt del modelo (las de 00_source/uniprot/ que no son de una familia ni la
    homóloga revisada de identity.json) que dicen membrana, para buscarlas en OPM: [(pdbid, homóloga, en OPM)].
    Con el índice de OPM (indice_opm: {pdbid: {"id", "uniprot": nombres de entrada de UniProt}}), primero las entradas
    de OPM de la proteína, por su nombre de entrada (OPRM_HUMAN), y las que UniProt da como suyas y OPM tiene con otros
    nombres: todas están en OPM. Luego (y sin índice, solo) sus estructuras del PDB que no están en el índice (otras
    representaciones de una entrada). En cada grupo, primero las que tienen más de sus segmentos de membrana y luego
    las que tienen más de la proteína (la hélice transmembrana de BAK solo está en 7OFO y 7OFM, por RMN: con las 55
    estructuras de Q16611 en el orden de UniProt no salía. Las 8 más largas del receptor mu-opioide son de 2025 y 2026,
    que OPM aún no tiene: 8EF5, que sí, iba la 17)"""
    sub = os.path.join(carpeta or ".", CARPETA_UNIPROT)
    try:
        with open(os.path.join(carpeta or ".", FICHERO_IDENTIDAD)) as fh:
            identidad = json.load(fh)
    except (OSError, ValueError):
        identidad = {}
    ajenas = {(x.get("homologa") or {}).get("acceso") for x in (identidad.get("cadenas") or {}).values()}
    res = []
    for f in sorted(os.listdir(sub)) if os.path.isdir(sub) else []:
        if not f.endswith(".json") or f.startswith("family_") or "-" in f or f[:-5] in ajenas:
            continue
        try:
            with open(os.path.join(sub, f)) as fh:
                entrada = json.load(fh)
        except (OSError, ValueError):
            continue
        acc = entrada.get("primaryAccession") or f[:-5]
        mem = membrana_uniprot(entrada)
        if not mem["tipo"]:  # si UniProt no dice membrana, como con las de la familia (una soluble: nada que buscar)
            continue
        segmentos = [(x["desde"], x["hasta"]) for x in mem["segmentos"] if x["desde"] and x["hasta"]]
        organismo = (entrada.get("organism") or {}).get("scientificName") or "?"
        del_pdb = {x["pdb"]: x for x in estructuras_uniprot(entrada)}
        nombre = entrada.get("uniProtkbId")
        por_nombre = {p for p, v in (indice or {}).items() if nombre and nombre in (v.get("uniprot") or [])}
        for p in sorted(por_nombre | set(del_pdb)):
            x = del_pdb.get(p) or {"rangos": None, "metodo": None}
            if p in vistas or (not x["rangos"] and p not in por_nombre):
                continue
            rangos = x["rangos"] or []
            en_membrana = sum(max(0, min(b, d) - max(a, c) + 1) for a, b in segmentos for c, d in rangos)
            largo = sum(d - c + 1 for c, d in rangos)
            # primero las de OPM por su nombre, luego las que OPM tiene con otros nombres y luego las que no tiene
            grupo = 0 if p in por_nombre else 1 if p in (indice or {}) else 2
            res.append(((grupo, -en_membrana, -largo, p),
                        (p, {"acceso": acc, "organismo": organismo, "misma": True, "rangos": x["rangos"],
                             "metodo": x["metodo"]}, grupo < 2 and indice is not None)))
    vistos, unicos = set(), []
    # solo por la clave: con dos UniProt que dan la misma estructura con el mismo largo (UBB y UBC con 2KHW, en el
    # review de 1D3Z) sorted comparaba sus diccionarios y el review se caía (TypeError)
    for _, x in sorted(res, key=lambda t: t[0]):
        if x[0] not in vistos:
            vistos.add(x[0])
            unicos.append(x)
    return unicos


def candidatos_opm(codigo, carpeta, indice=None):
    """[(pdbid, homóloga o None)] que buscar en OPM, por este orden: esta estructura; las de la misma proteína (las de
    sus UniProt, _propias_opm: todas las que tiene el índice de OPM, y de las demás como mucho OPM_PROPIAS; y las de la
    búsqueda por secuencia de un modelo sin cabecera); y, si UniProt dice membrana, las estructuras de las revisadas de
    su familia de las que se sabe la membrana (primero las de más evidencia, y con el índice las que OPM tiene), como
    mucho OPM_HOMOLOGAS. homóloga: {"acceso", "organismo", "misma": la misma proteína, "rangos": sus tramos de UniProt,
    "metodo"}. Con lo que ya hay en carpeta (00_source/uniprot). indice: el de indice_opm, o None"""
    res = [(codigo.lower(), None)] if codigo else []
    sub = os.path.join(carpeta or ".", CARPETA_UNIPROT)
    vistas = {codigo.lower()} if codigo else set()
    propias, otras = [], 0
    for p, h, en_opm in _propias_opm(carpeta, vistas, indice):
        if p not in vistas and (en_opm or otras < OPM_PROPIAS):
            vistas.add(p)
            propias.append((p, h))
            otras += not en_opm
    try:  # sin cabecera: las estructuras de la misma proteína que encontró la búsqueda por secuencia
        with open(os.path.join(carpeta or ".", FICHERO_IDENTIDAD)) as fh:
            identidad = json.load(fh)
    except (OSError, ValueError):
        identidad = {}
    for x in (identidad.get("cadenas") or {}).values():
        for h in x.get("rcsb") or []:
            p = (h.get("entrada") or "").lower()
            if x.get("uniprot") and misma_proteina(h, x) and p \
                    and p not in vistas and otras < OPM_PROPIAS and (indice is None or p in indice):
                vistas.add(p)
                propias.append((p, {"acceso": x["uniprot"], "organismo": h.get("organismo") or "?", "misma": True}))
                otras += 1
    res += propias
    if not os.path.isdir(sub):
        return res
    homologas = []
    for f in sorted(os.listdir(sub)):
        if not f.endswith(".json") or f.startswith("family_"):
            continue
        try:
            with open(os.path.join(sub, f)) as fh:
                entrada = json.load(fh)
        except (OSError, ValueError):
            continue
        familia = familia_panther(entrada)
        if not familia or not membrana_uniprot(entrada)["tipo"]:
            continue
        try:
            with open(os.path.join(sub, FICHERO_FAMILIA.format(familia))) as fh:
                proteinas = resumen_familia(json.load(fh))["proteinas"]
        except (OSError, ValueError):
            continue
        orden = {"experiment": 0, "": 1, "similarity": 2, "prediction": 3}
        for x in sorted(proteinas, key=lambda x: orden[x["membrana"]["evidencia"]]):
            if x["membrana"]["tipo"] and x["acceso"] != entrada.get("primaryAccession"):
                homologas += [(p.lower(), {"acceso": x["acceso"], "organismo": x["organismo"]}) for p in x["pdb"]]
    if indice is not None:  # primero las que OPM tiene (el orden de antes en cada grupo)
        homologas = [x for x in homologas if x[0] in indice] + [x for x in homologas if x[0] not in indice]
    n = 0
    for p, h in homologas:
        if p not in vistas and n < OPM_HOMOLOGAS:
            vistas.add(p)
            res.append((p, h))
            n += 1
    return res


def indice_opm(datos):
    """{pdbid: {"id", "uniprot": [nombres de entrada de UniProt]}} de la lista de todas las entradas principales de OPM
    (URL_OPM_INDICE: un JSON de ~6 MB, 4 s), o None si no es eso. Con ella se encuentran las entradas de OPM de una
    proteína por su nombre de entrada de UniProt (la búsqueda de OPM solo mira el nombre de la entrada)"""
    objetos = (datos or {}).get("objects") if isinstance(datos, dict) else None
    if not objetos:
        return None
    return {o["pdbid"].lower(): {"id": o.get("id"), "uniprot": list(o.get("uniprotcodes") or [])}
            for o in objetos if o.get("pdbid")}


# BLOSUM62 (las 20 de siempre; lo demás, -1) para alinear la secuencia de una homóloga de OPM con la del modelo
_AA = "ARNDCQEGHILKMFPSTWYV"
_B62 = [int(x) for x in """
4 -1 -2 -2 0 -1 -1 0 -2 -1 -1 -1 -1 -2 -1 1 0 -3 -2 0 -1 5 0 -2 -3 1 0 -2 0 -3 -2 2 -1 -3 -2 -1 -1 -3 -2 -3
-2 0 6 1 -3 0 0 0 1 -3 -3 0 -2 -3 -2 1 0 -4 -2 -3 -2 -2 1 6 -3 0 2 -1 -1 -3 -4 -1 -3 -3 -1 0 -1 -4 -3 -3
0 -3 -3 -3 9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1 -1 1 0 0 -3 5 2 -2 0 -3 -2 1 0 -3 -1 0 -1 -2 -1 -2
-1 0 0 2 -4 2 5 -2 0 -3 -3 1 -2 -3 -1 0 -1 -3 -2 -2 0 -2 0 -1 -3 -2 -2 6 -2 -4 -4 -2 -3 -3 -2 0 -2 -2 -3 -3
-2 0 1 -1 -3 0 0 -2 8 -3 -3 -1 -2 -1 -2 -1 -2 -2 2 -3 -1 -3 -3 -3 -1 -3 -3 -4 -3 4 2 -3 1 0 -3 -2 -1 -3 -1 3
-1 -2 -3 -4 -1 -2 -3 -4 -3 2 4 -2 2 0 -3 -2 -1 -2 -1 1 -1 2 0 -1 -3 1 1 -2 -1 -3 -2 5 -1 -3 -1 0 -1 -3 -2 -2
-1 -1 -2 -3 -1 0 -2 -3 -2 1 2 -1 5 0 -2 -1 -1 -1 -1 1 -2 -3 -3 -3 -2 -3 -3 -3 -1 0 0 -3 0 6 -4 -2 -2 1 3 -1
-1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4 7 -1 -1 -4 -3 -2 1 -1 1 0 -1 0 0 0 -1 -2 -2 0 -1 -2 -1 4 1 -3 -2 -2
0 -1 0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1 1 5 -2 -2 0 -3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1 1 -4 -3 -2 11 2 -3
-2 -2 -2 -3 -2 -1 -2 -3 2 -1 -1 -2 -1 3 -3 -2 -2 2 7 -1 0 -3 -3 -3 -1 -2 -2 -3 -3 3 1 -2 1 -1 -2 -2 0 -3 -1 4
""".split()]
_PUNTOS = {(a, b): _B62[i * 20 + j] for i, a in enumerate(_AA) for j, b in enumerate(_AA)}


_ALINEADOS = {}   # (x, y, abrir, seguir) -> pares: el review, el portal y el build alinean las mismas secuencias


def alinear(x, y, abrir=-10, seguir=-1):
    """alinear_global, con lo ya alineado guardado (la orientación de cada referencia de OPM alinea cada cadena del
    modelo con cada una suya, y el review lo hace dos veces: con todas las cadenas y con las que se montan)"""
    clave = (x, y, abrir, seguir)
    if clave not in _ALINEADOS:
        _ALINEADOS[clave] = alinear_global(x, y, abrir, seguir)
    return list(_ALINEADOS[clave])


def _gotoh(x, y, abrir, seguir, local):
    """Gotoh con huecos afines y BLOSUM62, global sin penalizar los extremos o local (Smith-Waterman): (pares, la
    puntuación local). De las puntuaciones solo la fila de antes y la de ahora; del camino de vuelta un byte por celda
    (bits 0-1: de dónde sale H, 0 diagonal, 1 de E, 2 de F, 3 empieza; bit 2: E sigue su hueco; bit 3: F sigue el
    suyo). Antes seis matrices de listas (n+1) x (m+1): 266 MB con 1500 x 1540 residuos, ahora 21. Los
    mismos desempates: abrir un hueco ante un empate, la diagonal antes que E y E antes que F, el primer máximo local
    por filas, y en el global el máximo de (puntuación, i, j) de la última fila y la última columna"""
    n, m = len(x), len(y)
    menos = -10 ** 9
    hp, fp = [0] * (m + 1), [menos] * (m + 1)
    camino = [bytearray(m + 1) for _ in range(n + 1)]
    puntos = {a: [_PUNTOS.get((a, b), -1) for b in y] for a in set(x)}  # la fila de BLOSUM62 de cada letra de x
    mejor, bi, bj = 0, 0, 0
    borde = (0, 0, m)  # (h[i][m], i, m) mayor de la última columna
    for i in range(1, n + 1):
        hi, fi, ci = [0] * (m + 1), [menos] * (m + 1), camino[i]
        e = menos
        for j, s in enumerate(puntos[x[i - 1]], 1):
            sigue, abre = e + seguir, hi[j - 1] + abrir
            sigue_e = sigue > abre
            e = sigue if sigue_e else abre
            sigue, abre = fp[j] + seguir, hp[j] + abrir
            sigue_f = sigue > abre
            b = fi[j] = sigue if sigue_f else abre
            d = hp[j - 1] + s
            if d >= e and d >= b and (not local or d > 0):
                hi[j], t = d, 0
            elif e >= b and (not local or e > 0):
                hi[j], t = e, 1
            elif not local or b > 0:
                hi[j], t = b, 2
            else:
                t = 3
            ci[j] = t | (4 if sigue_e else 0) | (8 if sigue_f else 0)
            if local and hi[j] > mejor:
                mejor, bi, bj = hi[j], i, j
        borde = max(borde, (hi[m], i, m))
        hp, fp = hi, fi
    if local:
        i, j = bi, bj
    else:
        _, i, j = max([borde] + [(hp[k], n, k) for k in range(m + 1)])
    pares, estado = [], 0
    while i > 0 and j > 0:
        t = camino[i][j]
        if estado == 0:
            if t & 3 == 3:  # empieza aquí (local)
                break
            if t & 3 == 0:
                pares.append((i - 1, j - 1))
                i, j = i - 1, j - 1
            else:
                estado = t & 3
        elif estado == 1:  # hueco en x: avanza j
            estado = 1 if t & 4 else 0
            j -= 1
        else:  # hueco en y: avanza i
            estado = 2 if t & 8 else 0
            i -= 1
    return pares[::-1], mejor


def alinear_global(x, y, abrir=-10, seguir=-1):
    """Alineamiento global sin penalizar los extremos (las construcciones tienen distintas colas), con huecos afines
    y BLOSUM62: [(i, j)] de las posiciones emparejadas de x e y. El camino de vuelta lleva un puntero por matriz
    (Gotoh): con uno solo, el camino podía no ser el de la puntuación y, junto a una inserción larga, las tres Cys del
    radical SAM de PflA (3CB8) caían en las de la ferredoxina del CutD"""
    return _gotoh(x, y, abrir, seguir, False)[0]


def alinear_local(x, y, abrir=-10, seguir=-1):
    """Alineamiento local (Smith-Waterman, huecos afines, BLOSUM62): ([(i, j)] de las posiciones emparejadas de x e y,
    puntuación). Para una homóloga lejana o con otros dominios (una ferredoxina dentro de una enzima): solo el tramo
    que se parece, sin forzar el resto"""
    return _gotoh(x, y, abrir, seguir, True)


def leer_opms(carpeta):
    """{"version", "buscadas": [pdbid], "entradas": [{"pdbid", "archivo", "homologa", "entrada", "tambien", "pdb":
    ruta de las coordenadas orientadas o None}]} de 00_source/opm.json, o None si no se buscó. El opm.json de antes
    (una sola entrada: {"buscadas", "pdbid", "archivo", "homologa", "entrada"}) se lee como la versión 1 con ella"""
    try:
        with open(os.path.join(carpeta or ".", FICHERO_OPM)) as fh:
            d = json.load(fh)
    except (OSError, ValueError):
        return None
    if "entradas" not in d:
        d = {"version": 1, "buscadas": d.get("buscadas", []),
             "entradas": [{k: d.get(k) for k in ("pdbid", "archivo", "homologa", "entrada")}]
             if d.get("entrada") else []}
    for x in d["entradas"]:
        ruta = os.path.join(carpeta or ".", FICHERO_OPM_PDB.format(x.get("archivo") or x["pdbid"]))
        x["pdb"] = ruta if os.path.exists(ruta) else None
    return d


def _pesados_opm(r):
    return [a for a in r["atomos"] if (a.get("elemento") or a["nombre"][:1]) != "H"]


def topologia_opm(e):
    """Lo que dice la entrada de OPM e de su topología: {"n": "in" / "out" o None, "subunidad", "lado": el
    compartimento de ese lado ('cytoplasmic side'...), "dentro", "fuera"}. En sus coordenadas el lado "in" está en
    z < 0 y el "out" en z > 0 (comprobado con 1AFO y 2RH1: el N-terminal extracelular de la glicoforina y del
    receptor beta2 está en z > 0)"""
    m = e.get("membrane") or {}
    dentro, fuera = (m.get("topology_in") or "").strip(), (m.get("topology_out") or "").strip()
    n = None if e.get("topology_show_in") is None else ("in" if e["topology_show_in"] else "out")
    return {"n": n, "subunidad": (e.get("topology_subunit") or "").strip(), "dentro": dentro, "fuera": fuera,
            "lado": dentro if n == "in" else fuera if n == "out" else None}


PLANO = 0.5          # Å: los DUM de una membrana plana de OPM están en z = -mitad (N) y +mitad (O)
PLANO_OTRA = 3.0     # Å: lo que se separan los DUM de cada plano de una segunda membrana plana (la de 5O66, 1,3)


def planos_opm(mitad, mitades, dum):
    """Cómo es la membrana de unas coordenadas de OPM, por sus átomos DUM (los planos de las cabezas: N en el lado
    "in", O en el "out") y sus líneas "1/2 of bilayer thickness" (una por membrana): {"forma": "plana" / "dos" (otra
    membrana plana además de la de z = 0: AcrAB-TolC, 5O66, con la externa a z = 271) / "curva" (OPM 3: Piezo1, 6B3R,
    con los DUM de z = -136 a -3) / None (sin DUM: no se sabe), "otra": {"centro", "mitad"} de la segunda}"""
    if not dum:
        return {"forma": None, "otra": None}
    en_plano = [(n, z) for n, z in dum if z is not None and abs(abs(z) - mitad) <= PLANO]
    resto = [(n, z) for n, z in dum if z is not None and abs(abs(z) - mitad) > PLANO]
    if not en_plano:
        return {"forma": "curva", "otra": None}
    if not resto:
        return {"forma": "plana", "otra": None}
    lados = {}
    for n, z in resto:
        lados.setdefault(n, []).append(z)
    if len(mitades) > 1 and all(max(v) - min(v) <= PLANO_OTRA for v in lados.values()):
        medias = [sum(v) / len(v) for v in lados.values()]
        centro = sum(medias) / len(medias)
        return {"forma": "dos", "otra": {"centro": round(centro, 1),
                                         "mitad": round(max(abs(m - centro) for m in medias) or mitades[1], 1)}}
    return {"forma": "curva", "otra": None}


# ------------------------------------------------------------------------------------------------ por secuencia
# Sin cabecera (un modelo de otro, AlphaFold, un sistema ya montado): cada cadena se identifica por su secuencia. El
# portal busca la secuencia exacta en UniParc (todas las de UniProt, también las que ya no están en UniProtKB) y las
# parecidas en el RCSB (estructuras y modelos de AlphaFold DB) y lo deja en 00_source/identity.json. Con la UniProt
# de una cadena, el review la alinea con su secuencia y saca de ahí lo que da el DBREF de un PDB
URL_RCSB_SECUENCIA = "https://search.rcsb.org/rcsbsearch/v2/query"
URL_UNIPARC = ("https://rest.uniprot.org/uniparc/search?query=checksum:{}&fields=upi,accession,organism,protein,"
               "length&format=json&size=1")
URL_REVISADAS = "https://rest.uniprot.org/uniprotkb/search?query=reviewed:true+AND+({})&fields=accession&format=json"
URL_ISOFORMAS = ("https://rest.uniprot.org/uniprotkb/search?query=accession:{}&includeIsoform=true&"
                 "fields=accession,sequence&format=json&size=50")
URL_UNIPARC_BASES = "https://rest.uniprot.org/uniparc/{}/databases?format=json&size=100"
# Con DBREF a la canónica de UniProt, el modelo puede ser de otra isoforma (4DST: KRAS4B, el DBREF dice P01116, que es
# KRAS4A: 16 residuos distintos en 151-180 que no se decían, y el anclaje "S-palmitoyl Cys 180" caía en una Lys). Con
# al menos ISOFORMA_DIFERENCIAS residuos distintos de la canónica que el SEQADV no explica, el portal mira sus
# isoformas y apunta la que más se parece en 00_source/isoforms.json (y la baja): el review la usa para esa cadena
FICHERO_ISOFORMAS = "isoforms.json"
ISOFORMA_DIFERENCIAS = 3
BASE_UNIPARC = "UniParc"              # referencia de una cadena que solo está en UniParc (como base de DBREF)
EXTREMO_FUERA = "NOT IN UNIPROT"      # tipo (como en SEQADV) de los residuos de los extremos que no están en UniProt
TRAMO_IGUALES = 3                     # iguales seguidos en un extremo del alineamiento: ahí empieza la proteína
MET_FUERA = set("GASCPTV")            # tras estos, la Met inicial se quita (excisión de la Met N-terminal)
SECUENCIA_MINIMA = 20                 # residuos: una cadena más corta (un péptido) no se busca
ACIERTOS = 10                         # grupos de estructuras del RCSB (secuencias al 95 %) más parecidos por cadena
MIEMBROS_MISMA = 10                   # estructuras que se guardan de un grupo de la misma proteína (>= MISMA_PROTEINA)
MIEMBROS_PARECIDA = 2                 # y de un grupo de otra (las "closest" son proteínas distintas, no 3 de la misma)
ACIERTOS_AFDB = 10                    # y modelos de AlphaFold DB (entre ellos, las homólogas anotadas)
VERSION_IDENTIDAD = 4                 # identity.json de antes (3: la UniProt de un empate, la primera): se rehace
BASES_UNIPARC = ("RefSeq", "PDB", "EMBL", "EMBLWGS", "Ensembl", "TrEMBLVSP")  # de dónde viene una secuencia que
#                                       solo está en UniParc, por este orden
TRES = {v: k for k, v in UNA_LETRA.items() if k in ("ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS",
                                                       "ILE", "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP",
                                                       "TYR", "VAL")}


def secuencias_cadenas(lista):
    """{cadena: secuencia de una letra del modelo} de las cadenas de proteína (sin los caps ACE/NME), las de al menos
    SECUENCIA_MINIMA residuos"""
    res = {}
    for r in lista:
        if r["tipo"] == "proteina" and r["resn"] not in ("ACE", "NME", "NHE"):
            res.setdefault(r["cadena"], []).append(una_letra(r["resn"]))
    return {c: "".join(v) for c, v in res.items() if len(v) >= SECUENCIA_MINIMA}


def md5_secuencia(seq):
    """El checksum de UniParc (MD5 en mayúsculas)"""
    return hashlib.md5(seq.encode()).hexdigest().upper()


def consulta_secuencia(seq, tipo="experimental", filas=ACIERTOS, agrupar=False):
    """Cuerpo de la búsqueda por secuencia del RCSB (MMseqs2), con el alineamiento de cada una: estructuras
    (experimental) o modelos de AlphaFold DB (computational), por separado para que muchos modelos con la misma
    secuencia no dejen fuera las estructuras. agrupar: en grupos de secuencias al 95 % (filas = grupos; las 160
    estructuras de KRAS son unos pocos grupos y las parecidas no se quedan fuera detrás de ellas)"""
    cuerpo = {"query": {"type": "terminal", "service": "sequence",
                        "parameters": {"evalue_cutoff": 0.1, "identity_cutoff": 0.3, "sequence_type": "protein",
                                       "value": seq}},
              "return_type": "polymer_entity",
              "request_options": {"results_content_type": [tipo], "results_verbosity": "verbose",
                                  "scoring_strategy": "sequence", "paginate": {"start": 0, "rows": filas}}}
    if agrupar:
        cuerpo["request_options"].update({"group_by": {"aggregation_method": "sequence_identity",
                                                       "similarity_cutoff": 95},
                                          "group_by_return_type": "groups"})
    return cuerpo


def consulta_revisadas(accesos):
    """URL de la búsqueda de UniProt de las revisadas (Swiss-Prot) entre esos accesos"""
    return URL_REVISADAS.format(urllib.parse.quote(" OR ".join(f"accession:{a}" for a in accesos[:50])))


def identidad_alineamiento(q, s):
    """(identidad, residuos distintos, residuos de la otra que no están en el modelo) del alineamiento del RCSB
    (query_aligned_seq, subject_aligned_seq, con '-'), sobre los residuos del modelo: lo que le falta al modelo (un
    lazo que no se ve) no cuenta. La del RCSB cuenta los huecos: 5TWA A, idéntica a su entidad salvo 24 residuos que
    no se ven, salía al 87 % y no se identificaba. None si no hay alineamiento"""
    if not q or not s or len(q) != len(s):
        return None
    modelo = sum(1 for a in q if a != "-")
    iguales = sum(1 for a, b in zip(q, s) if a == b and a != "-")
    faltan = sum(1 for a, b in zip(q, s) if a == "-" and b != "-")
    return (round(iguales / modelo, 3) if modelo else 0.0), modelo - iguales, faltan


def aciertos_rcsb(datos, sin_huecos=True):
    """[{"entidad", "identidad", "evalue", "q_ini", "q_fin", "q_long", "s_ini", "s_fin", "s_long", "computado"}] de la
    respuesta de la búsqueda por secuencia (vacía si no hay nada). sin_huecos: la identidad sobre los residuos del
    modelo (identidad_alineamiento, con "diferentes" y "faltan"; la del RCSB queda en "identidad_rcsb"). Las
    homólogas (homologas.py) siguen con la del RCSB: con ella se midió su benchmark"""
    res = []
    for x in (datos or {}).get("result_set") or []:
        try:
            m = x["services"][0]["nodes"][0]["match_context"][0]
        except (KeyError, IndexError, TypeError):
            continue
        h = {"entidad": x.get("identifier"), "identidad": round(float(m.get("sequence_identity") or 0), 3),
             "evalue": m.get("evalue"), "q_ini": m.get("query_beg"), "q_fin": m.get("query_end"),
             "q_long": m.get("query_length"), "s_ini": m.get("subject_beg"), "s_fin": m.get("subject_end"),
             "s_long": m.get("subject_length"), "computado": not re.fullmatch(r"\d\w{3}_\d+", x.get("identifier")
                                                                             or "")}
        propia = identidad_alineamiento(m.get("query_aligned_seq"), m.get("subject_aligned_seq")) \
            if sin_huecos else None
        if propia:
            h["identidad_rcsb"] = h["identidad"]
            h["identidad"], h["diferentes"], h["faltan"] = propia
        res.append(h)
    return res


def aciertos_por_grupo(datos):
    """Los aciertos de la búsqueda agrupada (consulta_secuencia(agrupar=True)): de cada grupo de secuencias al 95 %,
    los MIEMBROS_MISMA más parecidos si alguno es de la misma proteína (>= MISMA_PROTEINA) y MIEMBROS_PARECIDA si no,
    cada uno con su grupo y cuántas entidades tiene el grupo ("grupo_n")"""
    res = []
    for g in (datos or {}).get("group_set") or []:
        hs = sorted(aciertos_rcsb({"result_set": g.get("result_set") or []}), key=lambda h: -h["identidad"])
        if not hs:
            continue
        for h in hs[:MIEMBROS_MISMA if hs[0]["identidad"] >= MISMA_PROTEINA else MIEMBROS_PARECIDA]:
            h.update(grupo=g.get("identifier"), grupo_n=g.get("count") or len(hs))
            res.append(h)
    return res


def cobertura(h):
    """Fracción de la cadena del modelo alineada con la del acierto h del RCSB"""
    return ((h.get("q_fin") or 0) - (h.get("q_ini") or 0) + 1) / (h.get("q_long") or 1)


def _parecido(h):
    """Identidad por la fracción de la cadena alineada: 46 % sobre toda la cadena antes que 38 % sobre 69 residuos"""
    return h["identidad"] * cobertura(h)


def mas_en_grupos(info):
    """Cuántas estructuras de la misma proteína hay en el PDB según los grupos de secuencias al 95 % de la búsqueda
    (se guardan MIEMBROS_MISMA de cada uno), o 0 si no se sabe (un identity.json sin grupos)"""
    grupos = {h["grupo"]: h.get("grupo_n") or 0 for h in info.get("rcsb") or []
              if h.get("grupo") and misma_proteina(h, info)}
    return sum(grupos.values())


def mas_parecidas(info, cuantas=3):
    """Los aciertos del RCSB más parecidos (identidad × cobertura) que no son la misma proteína, uno por proteína
    (por su UniProt, o su grupo de secuencias al 95 %, o su descripción)"""
    res, vistas = [], set()
    for h in sorted(info.get("rcsb") or [], key=lambda h: -_parecido(h)):
        if _misma(h, info):
            continue
        claves = {("u", u.split("-")[0]) for u in h.get("uniprot") or []} | \
            ({("g", h["grupo"])} if h.get("grupo") else set()) | \
            ({("d", h["descripcion"].lower())} if h.get("descripcion") and not h.get("uniprot") else set())
        if claves & vistas:
            continue
        vistas |= claves
        res.append(h)
        if len(res) >= cuantas:
            break
    return res


def resumen_bases(datos):
    """{base: [ids]} de las referencias activas de una entrada de UniParc que no son de UniProtKB (de dónde viene una
    secuencia que solo está en UniParc: RefSeq, PDB, EMBL...), en el orden de BASES_UNIPARC"""
    res = {}
    for x in (datos or {}).get("results") or []:
        b = x.get("database") or ""
        if x.get("active") and x.get("id") and not b.startswith("UniProtKB"):
            i = f"{x['id'].upper()}:{x['chain']}" if b == "PDB" and x.get("chain") else x["id"]
            if i not in res.get(b, []):
                res.setdefault(b, []).append(i)
    orden = list(BASES_UNIPARC)
    return {b: res[b] for b in sorted(res, key=lambda b: (orden.index(b) if b in orden else len(orden), b))}


def consulta_entidades(ids):
    """Cuerpo de la consulta a data.rcsb.org/graphql de lo que es cada entidad del RCSB (nombre, organismo, UniProt,
    entrada, método y resolución)"""
    return {"query": '{ polymer_entities(entity_ids: [%s]) { rcsb_id rcsb_polymer_entity { pdbx_description '
                     'pdbx_mutation } '
                     'rcsb_entity_source_organism { ncbi_scientific_name } rcsb_polymer_entity_container_identifiers '
                     '{ uniprot_ids } entry { rcsb_id exptl { method } rcsb_entry_info { resolution_combined } '
                     'nonpolymer_entities { pdbx_entity_nonpoly { comp_id } } '
                     'assemblies { rcsb_struct_symmetry { oligomeric_state } } } } }'
                     % ", ".join(json.dumps(i) for i in ids)}


_RE_MUTACION = re.compile(r"\b([ACDEFGHIKLMNPQRSTVWY])(\d+)([ACDEFGHIKLMNPQRSTVWY])\b")  # G12D en pdbx_mutation


MUTACION_CERCA = 3  # números de distancia con que una mutación del RCSB es la del modelo (otra numeración)


def mutacion_cercana(m, de_entradas):
    """La entrada de {mutación: entrada} (pdbx_mutation de las estructuras de la misma proteína) que es la mutación m
    ('T878A', con el número de UniProt) con otro número a MUTACION_CERCA o menos, si solo hay una: el receptor de
    andrógenos tiene repeticiones polimórficas y la literatura llama T877A a la Thr878 de P10275. None si no"""
    x = _RE_MUTACION.fullmatch(m or "")
    if not x:
        return None
    cerca = [k for k in de_entradas for y in [_RE_MUTACION.fullmatch(k)]
             if y and y.group(1) == x.group(1) and y.group(3) == x.group(3)
             and 0 < abs(int(y.group(2)) - int(x.group(2))) <= MUTACION_CERCA]
    return de_entradas[cerca[0]] if len(cerca) == 1 else None


def detalles_entidades(datos):
    """{entidad: {"descripcion", "organismo", "uniprot": [...], "entrada", "metodo", "resolucion"}} de la respuesta de
    consulta_entidades"""
    res = {}
    for e in ((datos or {}).get("data") or {}).get("polymer_entities") or []:
        if not e:
            continue
        entrada = e.get("entry") or {}
        info = entrada.get("rcsb_entry_info") or {}
        res[e.get("rcsb_id")] = {
            "descripcion": (e.get("rcsb_polymer_entity") or {}).get("pdbx_description"),
            "organismo": next((o.get("ncbi_scientific_name") for o in e.get("rcsb_entity_source_organism") or []
                               if o.get("ncbi_scientific_name")), None),
            "uniprot": (e.get("rcsb_polymer_entity_container_identifiers") or {}).get("uniprot_ids") or [],
            "entrada": entrada.get("rcsb_id"),
            "metodo": next((x.get("method") for x in entrada.get("exptl") or [] if x.get("method")), None),
            "resolucion": (info.get("resolution_combined") or [None])[0],
            "mutaciones": ["".join(m) for m in _RE_MUTACION.findall(
                ((e.get("rcsb_polymer_entity") or {}).get("pdbx_mutation") or "").upper())],
            # ligandos de la entrada (para los cofactores que le faltan a un modelo) y su primer ensamblaje
            # en orden alfabético: el RCSB no los da siempre en el mismo (review.txt cambiaba de una búsqueda a otra)
            "ligandos": sorted(x["pdbx_entity_nonpoly"]["comp_id"] for x in entrada.get("nonpolymer_entities") or []
                               if (x.get("pdbx_entity_nonpoly") or {}).get("comp_id")),
            "oligomero": next((y.get("oligomeric_state") for a in entrada.get("assemblies") or []
                               for y in a.get("rcsb_struct_symmetry") or [] if y.get("oligomeric_state")), None)}
    return res


def resumen_uniparc(datos):
    """{"upi", "activos": [accesos de UniProtKB], "retirados": [...], "nombres", "organismos", "longitud"} de la
    búsqueda de UniParc por checksum (la secuencia exacta), o None si no está. Los accesos con versión (V3RX61.1)
    son de entradas que ya no están en UniProtKB (proteomas redundantes)"""
    r = ((datos or {}).get("results") or [None])[0]
    if not r:
        return None
    accesos = r.get("uniProtKBAccessions") or []
    nombres = [n for n in r.get("proteinNames") or [] if n and not n.startswith("[") and "ncharacterized" not in n]
    return {"upi": r.get("uniParcId"), "activos": [a for a in accesos if "." not in a],
            "retirados": [a.split(".")[0] for a in accesos if "." in a], "nombres": nombres[:3],
            "organismos": [o.get("scientificName") for o in r.get("organisms") or [] if o.get("scientificName")],
            "longitud": (r.get("sequence") or {}).get("length")}


# Varias UniProt que la secuencia no distingue (el dominio de unión del receptor de andrógenos es el mismo en el
# humano, la rata y el chimpancé): la de más estructuras en el PDB (el portal las cuenta en el RCSB, URL_RCSB_SECUENCIA
# con consulta_por_uniprot -> "estructuras_uniprot" de identity.json; si no, las de los aciertos), luego la de mejor
# resolución. Antes, la primera de los aciertos, y el RCSB no los da siempre en el mismo orden: el mismo PDB sin
# cabecera salía humano o rata, y de ella salen la numeración, los sitios y las estructuras de la proteína
def candidatas_uniprot(info):
    """[acceso] de las UniProt entre las que la secuencia de la cadena no decide, en el orden de los aciertos: las de
    la secuencia exacta (UniParc) con estructuras en el RCSB o, sin ella, las de los aciertos del RCSB con la identidad
    más alta (>= MISMA_PROTEINA, sobre casi toda la cadena; las estructuras antes que los modelos de AlphaFold DB)"""
    hits = info.get("rcsb") or []
    activos = (info.get("uniparc") or {}).get("activos") or []
    if activos:
        return [a for a in dict.fromkeys(u for h in hits if not h.get("computado") for u in h.get("uniprot") or [])
                if a in activos]
    mismas = [h for h in hits if h.get("uniprot") and h["identidad"] >= MISMA_PROTEINA
              and cobertura(h) >= MISMA_PROTEINA]
    if not mismas:
        return []
    top = max(h["identidad"] for h in mismas)
    empatados = [h for h in mismas if h["identidad"] >= top - 1e-9]
    empatados = [h for h in empatados if not h.get("computado")] or empatados
    return list(dict.fromkeys(h["uniprot"][0] for h in empatados))


def estructuras_de(info, acceso):
    """(estructuras en el PDB, de las que el portal contó, o de los aciertos; mejor resolución de los aciertos)"""
    hits = [h for h in info.get("rcsb") or [] if acceso in (h.get("uniprot") or []) and not h.get("computado")]
    n = (info.get("estructuras_uniprot") or {}).get(acceso)
    if n is None:
        n = len({h.get("entrada") or h.get("entidad") for h in hits})
    return n, min((h["resolucion"] for h in hits if h.get("resolucion")), default=None)


def _orden_candidatas(info, candidatas):
    """Las candidatas, la de más estructuras en el PDB primero y, con las mismas, la de mejor resolución"""
    def clave(a):
        n, res = estructuras_de(info, a)
        return (-n, res if res is not None else 99.0)
    return sorted(candidatas, key=clave)


def empate_uniprot(info):
    """[{"acceso", "organismo", "estructuras"}] de las otras UniProt que la secuencia de la cadena no distingue de la
    elegida (la primera de la lista es la elegida), o [] si no hay empate"""
    cands = candidatas_uniprot(info)
    elegida = info.get("canonica") or info.get("uniprot")
    if elegida not in cands or len(cands) < 2:
        return []
    res = []
    for a in [elegida] + [x for x in _orden_candidatas(info, cands) if x != elegida]:
        org = next((h.get("organismo") for h in info.get("rcsb") or [] if a in (h.get("uniprot") or [])
                    and h.get("organismo")), None)
        res.append({"acceso": a, "organismo": org, "estructuras": estructuras_de(info, a)[0]})
    return res


def texto_empate(emp, a_mano=False):
    """'its sequence does not tell UniProt P10275 (Homo sapiens) from O97775 (Pan troglodytes) and P15207 (Rattus
    norvegicus): P10275 has the most structures in the PDB (95, 8 and 8)'. a_mano: la eligió el usuario (--uniprot)"""
    def una(x):
        return x["acceso"] + (f" ({x['organismo']})" if x.get("organismo") else "")
    otras = [una(x) for x in emp[1:]]
    mas = emp[0]["estructuras"] >= max(x["estructuras"] for x in emp[1:])  # un identity.json de antes: la primera
    return (f"its sequence does not tell UniProt {una(emp[0])} from "
            f"{', '.join(otras[:-1]) + ' and ' if len(otras) > 1 else ''}{otras[-1]}"
            + (" (structures in the PDB: " if a_mano else f": {emp[0]['acceso']} " + (
                "has the most structures in the PDB (" if mas else "was taken by an identity.json of before, delete "
                "it to choose by the structures in the PDB ("))
            + ", ".join(str(x["estructuras"]) for x in emp[:-1]) + f" and {emp[-1]['estructuras']})")


def consulta_por_uniprot(acceso):
    """Cuerpo de la búsqueda del RCSB que cuenta las entradas con esa UniProt (total_count)"""
    return {"query": {"type": "terminal", "service": "text", "parameters": {
        "attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession",
        "operator": "exact_match", "value": acceso}}, "return_type": "entry",
        "request_options": {"return_counts": True}}


def elegir_uniprot(info):
    """(acceso de UniProt de la cadena o None, cómo): la de la secuencia exacta en UniParc (si una está entre las de
    las estructuras del RCSB, esa), la de una estructura (o un modelo de AlphaFold DB) del RCSB con >= MISMA_PROTEINA
    de identidad sobre casi toda la cadena o, si no, la de la búsqueda de sus péptidos en UniProtKB (peptidos). Entre
    varias que la secuencia no distingue, la de más estructuras en el PDB (candidatas_uniprot)"""
    uniparc = info.get("uniparc") or {}
    del_rcsb = [u for h in info.get("rcsb") or [] for u in h.get("uniprot") or []]
    activos = uniparc.get("activos") or []
    cands = _orden_candidatas(info, candidatas_uniprot(info))
    if activos:  # la misma secuencia en varias (cepas, especies): la de las estructuras, la revisada, la de AFDB
        return next((a for grupo in (cands, uniparc.get("revisadas") or [], del_rcsb) for a in grupo
                     if a in activos), activos[0]), "uniparc"
    # Sin la secuencia exacta (un modelo al que le falta un lazo, un mutante): la más idéntica de las que pasan, no la
    # primera (la HRAS al 96 % puede ir delante de la KRAS al 99 %)
    if cands:
        return cands[0], "rcsb"
    p = (info.get("peptidos") or {}).get("mejor")
    if p and p["identidad"] >= MISMA_PROTEINA and p["cobertura"] >= MISMA_PROTEINA:
        return p["acceso"], "peptidos"
    return None, None


A_MANO = "a_mano"  # el "como" de una cadena cuya UniProt eligió el usuario (makep system review --uniprot A=P15207)


def uniprot_a_mano(cadenas, a_mano):
    """Pone en las cadenas de identity.json la UniProt que eligió el usuario ({cadena: acceso}: un empate que la
    secuencia no distingue, el receptor de andrógenos de 2AMA). Las copias de una cadena (igual_que) la heredan salvo si
    tienen la suya. (cambiado, [cadenas que no están])"""
    cambiado = False
    for c, x in cadenas.items():
        acc = a_mano.get(c) or a_mano.get(x.get("igual_que"))
        if acc and (x.get("uniprot"), x.get("como")) != (acc, A_MANO):
            x["uniprot"], x["como"] = acc, A_MANO
            x.pop("canonica", None)  # la isoforma de la elegida por las estructuras: no es la elegida a mano
            cambiado = True
    return cambiado, [c for c in a_mano if c not in cadenas]


def identidad_declarada(info, con_dbref):
    """¿Dice la propia entrada qué proteína es la cadena? Sí con un DBREF a UniProt (con_dbref: el fichero lo tiene y
    la cadena no se identifica por su secuencia) o con su secuencia exacta en UniParc para ese acceso ("uniparc", o la
    elegida a mano si está entre los activos de UniParc). Por parecido, no: la de una estructura del RCSB ("rcsb"), la
    de sus péptidos en UniProtKB ("peptidos") y la elegida a mano que no es la exacta. info: la entrada de la cadena en
    identity.json. Por parecido, los residuos de los extremos que no se alinean no se proponen fuera (_por_parecido):
    el Trp-cage de 1L2Y, un diseño, se parece a la exendina-4 y perdía sus residuos 1-5 como una cola"""
    if con_dbref:
        return True
    info = info or {}
    if info.get("como") == "uniparc":
        return True
    return info.get("como") == A_MANO and info.get("uniprot") in ((info.get("uniparc") or {}).get("activos") or [])


# Cómo se identificó por parecido una cadena (el "como" de identity.json), para los textos de sus extremos
PARECIDO = {"rcsb": "an RCSB structure of the same protein", "peptidos": "its peptides found in UniProtKB",
            A_MANO: "the UniProt chosen with --uniprot, not its exact sequence"}


# Una UniProt más larga de la misma proteína: la CutC de Klebsiella es A0A486V7R5 (1128 residuos, con su dominio
# N-terminal) y A0A0M3KL45 (792) es la misma secuencia desde su Met337 (el mismo gen con otro inicio). Los cristales
# solo tienen 337-1128 (5A0U, y 9F3W con la proteína entera y su primer dominio sin verse), la secuencia exacta del
# modelo es la de la corta, y con ella la Met337 salía como el principio de la proteína (sin cap). Una estructura de
# la misma secuencia (sin ninguna diferencia en lo que tiene el modelo) cuyo constructo sigue más allá de un extremo
# del modelo y cuya UniProt es otra: el portal baja esa UniProt y el review mira los extremos con ella
MAS_LARGA_MINIMO = 5   # residuos de más del constructo de la estructura en un extremo (una cola de His no basta)
MAS_LARGAS = 2         # UniProt más largas que se bajan por cadena, como mucho


def mas_largas(info):
    """[{"acceso", "entradas", "antes", "despues"}] de los aciertos del RCSB de una cadena (de identity.json):
    estructuras experimentales con la misma secuencia que el modelo (sin diferencias, casi toda la cadena) y una sola
    UniProt, otra que la de la cadena, cuyo constructo tiene al menos MAS_LARGA_MINIMO residuos más que el modelo
    antes o después (antes/despues: cuántos más, como mucho). Primero la que más sigue. Si esa UniProt sigue de
    verdad (no es una cola de expresión) lo dice el review con su secuencia (_mas_larga_cadena)"""
    propias = {a.split("-")[0] for a in [info.get("uniprot"), info.get("canonica")]
               + list((info.get("uniparc") or {}).get("activos") or []) if a}
    res = {}
    for h in info.get("rcsb") or []:
        diferentes = h.get("diferentes")
        if diferentes is None:
            diferentes = 0 if h.get("identidad", 0) >= 0.999 else 1
        if h.get("computado") or diferentes or cobertura(h) < MISMA_PROTEINA or len(h.get("uniprot") or []) != 1:
            continue
        acc = h["uniprot"][0]
        if acc.split("-")[0] in propias:
            continue
        antes = ((h.get("s_ini") or 1) - 1) - ((h.get("q_ini") or 1) - 1)
        despues = ((h.get("s_long") or 0) - (h.get("s_fin") or 0)) - ((h.get("q_long") or 0) - (h.get("q_fin") or 0))
        if max(antes, despues) < MAS_LARGA_MINIMO:
            continue
        x = res.setdefault(acc, {"acceso": acc, "entradas": [], "antes": 0, "despues": 0})
        if h.get("entrada") and h["entrada"] not in x["entradas"]:
            x["entradas"].append(h["entrada"])
        x["antes"], x["despues"] = max(x["antes"], antes), max(x["despues"], despues)
    return sorted(res.values(), key=lambda x: (-max(x["antes"], x["despues"]), x["acceso"]))[:MAS_LARGAS]


# Otras estructuras de la misma proteína con más de ella resuelto (más residuos con coordenadas, no más constructo):
# una nota (GOOD TO KNOW), por si se quiere simular eso en vez del trozo del modelo. Lo que tiene cada una: la lista de
# PDBe de las cadenas de esa UniProt (best_structures, por el constructo), y de las primeras, el RCSB con los
# residuos sin coordenadas de cada cadena (UNOBSERVED_RESIDUE_XYZ) y su alineamiento con UniProt. El portal lo baja
# a 00_source/pdb_coverage.json; el review lo compara con lo que tiene el modelo
FICHERO_COBERTURA = "pdb_coverage.json"   # en 00_source/
VERSION_COBERTURA = 1
URL_MEJORES = "https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/{}"
COBERTURA_ENTRADAS = 100      # entradas de cada UniProt que se miran (las de más constructo y mejor resolución)
COBERTURA_LOTE = 50           # entradas por consulta al RCSB
METODOS_COBERTURA = ("X-RAY DIFFRACTION", "ELECTRON MICROSCOPY", "NEUTRON DIFFRACTION", "ELECTRON CRYSTALLOGRAPHY")
RESOLUCION_COBERTURA = 3.5    # Å: de peor resolución no se proponen (una RMN tiene todo con coordenadas: tampoco)
MAS_COMPLETA = 10             # residuos de la proteína de más (en los extremos o en los huecos del modelo)
# lo que tiene que tener la candidata de lo que ya tiene el modelo: otro dominio de la misma UniProt no es "más
# completa" (para 2AMA, el LBD del receptor de andrógenos 672-920, se proponía 8RM6, el dominio de unión al ADN 557-629,
# por tener "73 residuos más")
CONTIENE_MODELO = 0.9


# Proteínas que se funden a la que se quiere cristalizar (en un bucle de un GPCR, en un extremo para expresarla o
# para cristalizarla): no son la proteína. Por su UniProt
FUSIONES = {"P00720": "T4 lysozyme", "P0ABE7": "BRIL (soluble cytochrome b562)", "P0AEX9": "maltose-binding protein",
            "P00268": "rubredoxin", "Q9V2J8": "PGS (glycogen synthase of Pyrococcus abyssi)",
            "G8ZFR0": "PGS (glycogen synthase of Pyrococcus abyssi)", "P42212": "GFP", "P0AA25": "thioredoxin",
            "P08515": "glutathione S-transferase", "P06654": "protein G (GB1)", "Q12306": "SUMO",
            "P00323": "flavodoxin"}


def accesos_cobertura(meta, identidad=None):
    """Las UniProt de las cadenas del modelo (DBREF, o las de identity.json y sus más largas), en orden, sin las de
    las proteínas que se funden para cristalizar (FUSIONES)"""
    res = [a for a in accesos_uniprot(meta) if a not in FUSIONES]
    for x in ((identidad or {}).get("cadenas") or {}).values():
        for a in [x.get("uniprot"), x.get("canonica")] + [m["acceso"] for m in mas_largas(x)]:
            if a and a not in res and a not in FUSIONES:
                res.append(a)
    return res


def entradas_mejores(datos, propia=None, maximo=COBERTURA_ENTRADAS):
    """Los códigos del PDB (en mayúsculas, en el orden de PDBe: más constructo y mejor resolución) de la respuesta de
    best_structures, sin la entrada del modelo"""
    res = []
    for lista in (datos or {}).values() if isinstance(datos, dict) else []:
        for x in lista if isinstance(lista, list) else []:
            e = (x.get("pdb_id") or "").upper()
            if e and e != (propia or "").upper() and e not in res:
                res.append(e)
    return res[:maximo]


def consulta_observados(entradas):
    """La consulta de GraphQL del RCSB: de cada entrada, su método y resolución y, de cada entidad, su alineamiento con
    UniProt y los residuos sin coordenadas de cada cadena"""
    lista = ", ".join(json.dumps(e) for e in entradas)
    return {"query": "{ entries(entry_ids: [" + lista + "]) { rcsb_id exptl { method } rcsb_entry_info { "
                     "resolution_combined } polymer_entities { rcsb_polymer_entity_align { reference_database_name "
                     "reference_database_accession aligned_regions { entity_beg_seq_id ref_beg_seq_id length } } "
                     "polymer_entity_instances { rcsb_polymer_entity_instance_container_identifiers { auth_asym_id } "
                     "rcsb_polymer_instance_feature { type feature_positions { beg_seq_id end_seq_id } } } } } }"}


def observados(datos, acceso):
    """[{"entrada", "cadena", "metodo", "resolucion", "observados": [[a, b], ...] (números de UniProt con
    coordenadas)}] de la respuesta de consulta_observados: de cada entrada, la cadena de esa UniProt con más"""
    res = []
    for e in ((datos or {}).get("data") or {}).get("entries") or []:
        if not e:
            continue
        metodo = ((e.get("exptl") or [{}])[0] or {}).get("method")
        resol = ((e.get("rcsb_entry_info") or {}).get("resolution_combined") or [None])[0]
        mejor = None
        for p in e.get("polymer_entities") or []:
            regiones = [r for a in p.get("rcsb_polymer_entity_align") or []
                        if a.get("reference_database_accession") == acceso for r in a.get("aligned_regions") or []]
            if not regiones:
                continue
            for i in p.get("polymer_entity_instances") or []:
                sin = set()
                for f in i.get("rcsb_polymer_instance_feature") or []:
                    if f.get("type") == "UNOBSERVED_RESIDUE_XYZ":
                        for x in f.get("feature_positions") or []:
                            if x.get("beg_seq_id") is not None:
                                sin.update(range(x["beg_seq_id"], (x.get("end_seq_id") or x["beg_seq_id"]) + 1))
                hay = sorted({r["ref_beg_seq_id"] + k for r in regiones for k in range(r["length"])
                              if r["entity_beg_seq_id"] + k not in sin})
                if hay and (mejor is None or len(hay) > mejor[0]):
                    cadena = (i.get("rcsb_polymer_entity_instance_container_identifiers") or {}).get("auth_asym_id")
                    mejor = (len(hay), cadena, hay)
        if mejor:
            res.append({"entrada": e.get("rcsb_id"), "cadena": mejor[1], "metodo": metodo, "resolucion": resol,
                        "observados": rangos(mejor[2])})
    return res


def rangos(numeros):
    """[1, 2, 3, 7, 8] -> [[1, 3], [7, 8]]"""
    res = []
    for n in sorted(numeros):
        if res and n == res[-1][1] + 1:
            res[-1][1] = n
        else:
            res.append([n, n])
    return res


def texto_rangos(rs, maximo=4):
    """[[1, 3], [7, 7]] -> '1-3, 7' (como mucho maximo tramos y ' ...'; None: todos)"""
    partes = [_rango(a, b) for a, b in rs]
    if maximo is None or len(partes) <= maximo:
        return ", ".join(partes)
    return ", ".join(partes[:maximo]) + " ..."


def _tramos(numeros):
    """[1, 2, 3, 7, 8] -> '1-3, 7-8'"""
    return texto_rangos(rangos(numeros), maximo=None)


def mas_completas(cobertura, modelo, propia=None):
    """{acceso: {"modelo": [[a, b]], "mejor": candidata de cobertura (observados) con "mas": [[a, b]] (lo que tiene de
    más) y "n"}} de las UniProt del modelo (modelo: {acceso: set de números de UniProt con coordenadas en el modelo})
    con una estructura de rayos X o crio-EM (de RESOLUCION_COBERTURA o mejor) que tiene al menos MAS_COMPLETA residuos
    más y al menos CONTIENE_MODELO de lo que tiene el modelo: la que más, y con la misma, la de mejor resolución"""
    res = {}
    for acc, hay in modelo.items():
        mejor = None
        for x in ((cobertura or {}).get("accesos") or {}).get(acc) or []:
            if (x.get("entrada") or "").upper() == (propia or "").upper() or \
                    (x.get("metodo") or "").upper() not in METODOS_COBERTURA or \
                    x.get("resolucion") is None or x["resolucion"] > RESOLUCION_COBERTURA:
                continue
            observados = {n for a, b in x.get("observados") or [] for n in range(a, b + 1)}
            mas = observados - hay
            if len(observados & hay) < CONTIENE_MODELO * len(hay):
                continue
            if len(mas) >= MAS_COMPLETA and (mejor is None or (len(mas), -x["resolucion"]) >
                                             (mejor["n"], -mejor["resolucion"])):
                mejor = dict(x, mas=rangos(mas), n=len(mas))
        if mejor:
            res[acc] = {"modelo": rangos(hay), "mejor": mejor}
    return res


# Último recurso, si ni UniParc (la secuencia exacta) ni el RCSB (estructuras y los modelos de AlphaFold DB que tiene,
# los de los organismos modelo y Swiss-Prot) la identifican: un mutante de una proteína sin estructura, de una cepa
# (el CutD de Klebsiella con 3 mutaciones: en el RCSB lo más parecido está al 45 %). Los péptidos del modelo en toda
# UniProtKB (UniProt peptide search: sin registro ni email, unos segundos), las entradas que tienen más de ellos, y de
# esas la más idéntica. Una mutación estropea un péptido como mucho: con 3, el CutD de K. variicola al 98 %, con los
# sitios de unión de sus clusters y de la SAM. phmmer de la EBI (HMMER) hace lo mismo con todo, pero se quedó en cola
# más de 15 min, y el BLAST de la EBI pide un email
URL_PEPTIDOS = "https://peptidesearch.uniprot.org/asyncrest"
URL_ACCESOS = ("https://rest.uniprot.org/uniprotkb/accessions?accessions={}&fields=accession,sequence,"
               "organism_name,protein_name,reviewed&format=json&size=100")
PEPTIDOS = 8              # péptidos repartidos por la cadena
LARGO_PEPTIDO = 12        # residuos: casi únicos en UniProtKB, salvo en la misma proteína de especies cercanas
MAX_PEPTIDO = 1000        # entradas: un péptido en más no dice nada (una región muy conservada)
CANDIDATAS_PEPTIDOS = 20  # entradas (las que tienen más péptidos) que se bajan y se alinean
ESPERA_PEPTIDOS = 120     # s como mucho esperando a la búsqueda


def peptidos(seq, n=PEPTIDOS, largo=LARGO_PEPTIDO):
    """Los péptidos de la secuencia que se buscan en UniProtKB: n ventanas repartidas por la cadena, sin X ni de baja
    complejidad (menos de 6 residuos distintos: una cola de His, un conector GGGGS)"""
    res = []
    if len(seq) < largo:
        return res
    for k in range(n):
        i = round(k * (len(seq) - largo) / max(1, n - 1))
        for j in range(i, min(len(seq) - largo, i + largo) + 1):  # si no vale, la siguiente ventana que valga
            p = seq[j:j + largo]
            if "X" not in p and len(set(p)) >= 6:
                if p not in res:
                    res.append(p)
                break
    return res


def candidatas_peptidos(resultados):
    """[(acceso, péptidos que tiene)] de {péptido: [accesos]} (una búsqueda por péptido): las CANDIDATAS_PEPTIDOS que
    tienen más, sin contar los péptidos que están en demasiadas (MAX_PEPTIDO)"""
    cuenta = {}
    for accesos in resultados.values():
        if len(accesos) <= MAX_PEPTIDO:
            for a in accesos:
                cuenta[a] = cuenta.get(a, 0) + 1
    return sorted(cuenta.items(), key=lambda x: (-x[1], x[0]))[:CANDIDATAS_PEPTIDOS]


def mejor_por_peptidos(seq, datos, coincidencias):
    """La entrada de UniProtKB más idéntica a la secuencia del modelo de las bajadas (URL_ACCESOS; coincidencias:
    {acceso: péptidos que tiene}): {"acceso", "identidad" (sobre los residuos del modelo alineados, como
    identidad_alineamiento), "cobertura", "diferentes", "peptidos", "nombre", "organismo", "revisada"}, o None"""
    mejor = None
    for r in (datos or {}).get("results") or []:
        s = (r.get("sequence") or {}).get("value") or ""
        if not s or len(s) * len(seq) > 9 * 10 ** 6:  # alinear en Python: como mucho unos segundos
            continue
        pares = alinear(seq, s)
        if not pares:
            continue
        tramo = pares[-1][0] - pares[0][0] + 1  # residuos del modelo del primero al último alineado
        iguales_ = sum(1 for i, j in pares if seq[i] == s[j])
        x = {"acceso": r.get("primaryAccession"), "identidad": round(iguales_ / tramo, 3),
             "cobertura": round(tramo / len(seq), 3), "diferentes": tramo - iguales_,
             "peptidos": coincidencias.get(r.get("primaryAccession"), 0), "nombre": _nombre_uniprotkb(r),
             "organismo": (r.get("organism") or {}).get("scientificName"),
             "revisada": "unreviewed" not in (r.get("entryType") or "")}
        if mejor is None or (x["identidad"] * x["cobertura"], x["revisada"]) > \
                (mejor["identidad"] * mejor["cobertura"], mejor["revisada"]):
            mejor = x
    return mejor


def _nombre_uniprotkb(r):
    """El nombre de una entrada de UniProtKB (el recomendado o, en TrEMBL, el que vino con la secuencia)"""
    d = r.get("proteinDescription") or {}
    n = d.get("recommendedName") or next(iter(d.get("submissionNames") or []), None) or {}
    return (n.get("fullName") or {}).get("value")


HOMOLOGA_MINIMA = 0.30       # identidad mínima de una homóloga revisada para pasar sus anotaciones al modelo
COBERTURA_HOMOLOGA = 0.5     # y fracción de la cadena alineada


def candidatas_homologas(info):
    """[(acceso, acierto)] de las proteínas parecidas a la cadena (RCSB y AlphaFold DB, de identity.json) que no son
    ella, por identidad × cobertura: entre ellas se busca una revisada (Swiss-Prot) cuando la UniProt de la cadena
    no lo está o no hay (sus sitios de unión, residuos catalíticos y cofactores dicen lo que el modelo no)"""
    propia = (info.get("uniprot") or "").split("-")[0]
    res, vistos = [], {propia}
    for h in sorted(info.get("rcsb") or [], key=lambda h: -_parecido(h)):
        if h["identidad"] < HOMOLOGA_MINIMA or cobertura(h) < COBERTURA_HOMOLOGA:
            continue
        for acc in h.get("uniprot") or []:
            if acc.split("-")[0] not in vistos:
                vistos.add(acc.split("-")[0])
                res.append((acc, h))
    return res


def isoformas(datos):
    """[(acceso, secuencia)] de la búsqueda de UniProt con includeIsoform (la canónica y sus isoformas)"""
    return [(r.get("primaryAccession"), (r.get("sequence") or {}).get("value") or "")
            for r in (datos or {}).get("results") or [] if r.get("primaryAccession")]


def _rango_icode(icode):
    return ord(icode.upper()) - 64 if icode else 0


def orden_cadena(rs, faltan_c):
    """La cadena en el orden de la secuencia: [(número, código de inserción, clave o None si no hay modelo)], con los
    residuos de REMARK 465 (faltan_c: [(resn, número, código)]) entre los del modelo. Los códigos de un número van
    hacia delante (52, 52A, 52B) o hacia atrás (1C, 1B, 1A, 1 en la trombina, con la numeración de la quimotripsina):
    el sentido sale del orden de los del modelo con ese número y, si no hay dos, del de REMARK 465"""
    sentido = {}
    for lista in ([(r["resi"], r.get("icode") or "") for r in rs], [(n, ic) for _, n, ic in faltan_c]):
        primero = {}
        for n, ic in lista:
            if n in sentido:
                continue
            if n in primero and primero[n] != ic:
                sentido[n] = _rango_icode(ic) < _rango_icode(primero[n])
            primero.setdefault(n, ic)

    def clave(n, ic):
        return n, (-1 if sentido.get(n) else 1) * _rango_icode(ic)
    modelo = [(r["resi"], r.get("icode") or "", r["clave"]) for r in rs]
    ks = [clave(n, ic) for n, ic, _ in modelo]
    # Cada residuo que falta, en el hueco del modelo que lo encierra (el de antes <= él < el de después) o, si la
    # numeración vuelve atrás (una proteína fusionada con otra numeración: la lisozima T4 1002-1161 dentro del
    # receptor A2A de 3EML), detrás del final de un tramo o delante del principio de otro: el más cercano por número.
    # Antes se ponían por orden de número delante del primer residuo del modelo mayor, y los del C-terminal del
    # receptor (317...) caían delante de la lisozima
    huecos = {}
    for n, ic in ((n, ic) for _, n, ic in faltan_c):
        k = clave(n, ic)
        opciones = []  # (distancia, hueco, lado): hueco i = delante del residuo i del modelo; lado 0 detrás del de
        if not ks or k < ks[0]:  # antes, 1 delante del de después (en un hueco donde la numeración vuelve atrás)
            opciones.append((ks[0][0] - n if ks else 0, 0, 0))
        if ks and k >= ks[-1]:
            opciones.append((n - ks[-1][0], len(ks), 0))
        for i in range(1, len(ks)):
            a, b = ks[i - 1], ks[i]
            if a <= k < b:
                opciones.append((min(n - a[0], b[0] - n), i, 0))
            elif b < a and k >= a:  # a acaba un tramo: detrás de él
                opciones.append((n - a[0], i, 0))
            elif b < a and k < b:  # b empieza otro: delante de él
                opciones.append((b[0] - n, i, 1))
        _, i, lado = min(opciones)
        huecos.setdefault(i, []).append((lado, k, (n, ic)))
    orden = []
    for i in range(len(modelo) + 1):
        orden += [x[2] + (None,) for x in sorted(huecos.get(i, []))]
        if i < len(modelo):
            orden.append(modelo[i])
    return orden


def _mapa_uniprot(refs, rs, faltan_c):
    """{clave del residuo, o ("falta", número, código de inserción) para los de REMARK 465: (tramo de DBREF, número en
    UniProt)}. Por posición en la cadena (orden_cadena: modelo y residuos que faltan, en orden, del residuo con el
    número del inicio del tramo al del final) cuando hay tantos residuos como en el tramo de UniProt: así vale la
    numeración de otra proteína (1VSN numera la catepsina K como la papaína: 1-211 con 1078, 1127, 4168... y sin 104
    ni 195-197, 215 residuos). Si no cuadra, por el número del autor"""
    orden = [(n, k or ("falta", n, ic)) for n, ic, k in orden_cadena(rs, faltan_c)]
    mapa = {}
    for ref in refs:
        if ref.get("mapa"):  # de referencias_por_secuencia: el número de UniProt de cada residuo
            for clave, u in ref["mapa"].items():
                mapa.setdefault(clave, (ref, u))
            continue
        (a, b), (u0, u1) = ref["pdb"], ref["ref"]
        if a is None or b is None or u0 is None:
            continue
        ini = next((k for k, (n, _) in enumerate(orden) if n == a), None)
        fin = next((k for k in range(len(orden) - 1, -1, -1) if orden[k][0] == b), None)
        if ini is not None and fin is not None and u1 is not None and fin - ini == u1 - u0:
            dentro = [(k, u0 + k - ini) for k in range(ini, fin + 1)]
        else:
            dentro = [(k, u0 + (orden[k][0] - a)) for k in range(len(orden)) if a <= orden[k][0] <= b]
        for k, u in dentro:
            mapa.setdefault(orden[k][1], (ref, u))
    return mapa


def diferencias_dbref(meta, lista, secuencias, faltan=None):
    """{cadena: {"acceso", "distintos": [claves], "secuencia"}} de las cadenas con DBREF a UniProt cuyo modelo tiene
    al menos ISOFORMA_DIFERENCIAS residuos distintos de esa entrada en los números del DBREF, sin los que dice el
    SEQADV (mutaciones de ingeniería, colas). secuencias = {acceso: secuencia de UniProt}; faltan = faltan_465. El
    número de UniProt de cada residuo, el de _mapa_uniprot (antes el del desfase del DBREF: con la numeración de la
    quimotripsina, 1DWC daba 251 diferencias y se bajaba una isoforma)"""
    seqadv = {(d["cadena"], d["resi"], d.get("icode", "")) for d in meta.get("diferencias") or []}
    faltan = faltan or {}
    res = {}
    for ref in meta.get("referencias") or []:
        seq = secuencias.get(ref.get("acceso"))
        if ref.get("base") != "UNP" or not seq or None in ref.get("pdb", [None]) or None in ref.get("ref", [None]):
            continue
        c = ref["cadena"]
        rs = [r for r in lista if r["tipo"] == "proteina" and r["cadena"] == c]
        mapa = _mapa_uniprot([ref], rs, faltan.get(c, []))
        distintos = []
        for r in rs:
            if r["clave"] not in mapa or (c, r["resi"], r.get("icode", "")) in seqadv:
                continue
            n = mapa[r["clave"]][1]
            letra = una_letra(r["resn"])
            if 1 <= n <= len(seq) and letra != "X" and letra != seq[n - 1]:
                distintos.append(r["clave"])
        if len(distintos) >= ISOFORMA_DIFERENCIAS:
            res[c] = {"acceso": ref["acceso"], "distintos": distintos,
                      "secuencia": "".join(una_letra(r["resn"]) for r in rs
                                           if r["resn"] not in ("ACE", "NME", "NHE"))}
    return res


def iguales(x, y):
    """Residuos idénticos del alineamiento de x con y"""
    return sum(1 for i, j in alinear(x, y) if x[i] == y[j])


def elegir_isoforma(secuencia, lista, maximo=4 * 10 ** 6):
    """El acceso de la isoforma que más se parece a la secuencia del modelo (la canónica si empatan), de
    isoformas(); None si no hay más de una o si alinear sería muy largo"""
    lista = [(a, s) for a, s in lista if s]
    if len(lista) < 2 or any(len(secuencia) * len(s) > maximo for _, s in lista):
        return None
    return max(lista, key=lambda x: (iguales(secuencia, x[1]), "-" not in x[0]))[0]


def recortar_extremos(pares, a, b):
    """Los pares del alineamiento de a con b del primer tramo de TRAMO_IGUALES iguales seguidos al último, con lo que
    sigue pegado a ellos hacia fuera: iguales seguidos, o uno distinto con dos iguales seguidos detrás (o con iguales
    hasta el final de la cadena: una mutación en el residuo 2). Cuando la proteína sigue en UniProt más allá del
    constructo, la cola de expresión se alinea con ella como residuos distintos, y antes se cortaba en el primer igual:
    en p53 94-292 con la cola de pET-28 (MGSSHHHHHHSSGLVPRGSH), la P de PRGSH caía en la P89 y PRGSH salían como 4
    diferencias, no como cola. Sin un tramo así, del primer igual al último, como antes"""
    def igual(k):
        return a[pares[k][0]] == b[pares[k][1]]

    def pegado(k, m):  # pares[k] y pares[m] seguidos en las dos secuencias
        return 0 <= min(k, m) and max(k, m) < len(pares) and abs(k - m) == 1 \
            and pares[max(k, m)][0] - pares[min(k, m)][0] == 1 and pares[max(k, m)][1] - pares[min(k, m)][1] == 1
    tramos, k = [], 0
    while k < len(pares):
        m = k
        while igual(m) and m + 1 < len(pares) and igual(m + 1) and pegado(m, m + 1):
            m += 1
        if igual(k) and m - k + 1 >= TRAMO_IGUALES:
            tramos.append((k, m))
        k = m + 1
    if not tramos:
        iguales_ = [k for k in range(len(pares)) if igual(k)]
        return pares[iguales_[0]:iguales_[-1] + 1] if iguales_ else []

    def extender(k, d):  # d = -1 hacia el N-terminal, +1 hacia el C-terminal
        while pegado(k, k + d):
            if igual(k + d):
                k += d
                continue
            fuera = range(k + 2 * d, -1 if d < 0 else len(pares), d)
            seguidos = 0
            for m in fuera:  # iguales seguidos detrás del distinto
                if not (igual(m) and pegado(m - d, m)):
                    break
                seguidos += 1
            hasta_el_final = seguidos and seguidos == len(fuera) and (
                pares[0][0] == 0 if d < 0 else pares[-1][0] == len(a) - 1)
            if seguidos >= 2 or hasta_el_final:
                k += d
                continue
            break
        return k
    return pares[extender(tramos[0][0], -1):extender(tramos[-1][1], 1) + 1]


def referencias_por_secuencia(c, rs, acceso, id_uniprot, secuencia):
    """Lo que daría el DBREF/SEQADV de una cadena identificada por su secuencia (rs = sus residuos de proteína, en
    orden): ([referencias], [diferencias]) del alineamiento con la secuencia de UniProt. Una referencia con el
    número de UniProt de cada residuo ("mapa", que _mapa_uniprot usa tal cual: sirve con cualquier numeración, con
    códigos de inserción y con huecos), y cada residuo distinto, una diferencia. Los residuos de los extremos que no
    se alinean, o que no coinciden antes del primero que sí (la Ser de una cola GS en el sitio de la Met 1), son
    EXTREMO_FUERA (como una cola de expresión en el SEQADV), y los de en medio que no se alinean, INSERTION"""
    rs = [r for r in rs if r["resn"] not in ("ACE", "NME", "NHE")]
    seq = "".join(una_letra(r["resn"]) for r in rs)
    pares = recortar_extremos(alinear(seq, secuencia), seq, secuencia)
    if not pares:
        return [], []
    de = dict(pares)
    difs = []
    for i, r in enumerate(rs):
        j = de.get(i)
        if j is None:
            tipo, ref_resn, ref_num = (EXTREMO_FUERA if i < pares[0][0] or i > pares[-1][0] else "INSERTION"), None, None
        elif seq[i] != secuencia[j] and seq[i] != "X" and secuencia[j] in TRES:
            tipo, ref_resn, ref_num = "SEQUENCE DIFFERENCE", TRES[secuencia[j]], j + 1
        else:
            continue
        difs.append({"cadena": c, "resn": r["resn"], "resi": r["resi"], "icode": r["icode"], "acceso": acceso,
                     "ref_resn": ref_resn, "ref_num": ref_num, "tipo": tipo})
    (i_a, j_a), (i_b, j_b) = pares[0], pares[-1]
    ref = {"cadena": c, "pdb": [rs[i_a]["resi"], rs[i_b]["resi"]], "base": "UNP", "acceso": acceso,
           "id": id_uniprot or acceso, "ref": [j_a + 1, j_b + 1], "mapa": {rs[i]["clave"]: j + 1 for i, j in pares}}
    return [ref], difs


# ------------------------------------------------------------------------------------------------ modelos predichos
# Sin cristal: AlphaFold (DB, ColabFold, AF3...), SWISS-MODEL, MODELLER. El factor B de cada residuo es su confianza:
# pLDDT (0-100, AlphaFold y los parecidos) o la calidad local de QMEANDisCo (0-1, SWISS-MODEL)
PLDDT_BAJO = 70           # por debajo, la posición de la cadena principal no es fiable
PLDDT_DESORDEN = 50       # por debajo, desordenado en la predicción (suele ser una región flexible de verdad)
QMEAN_BAJO = 60           # calidad local de SWISS-MODEL (x 100) por debajo de la que la región es dudosa
EXTREMO_DESORDENADO = 5   # residuos seguidos desordenados en un extremo para proponer quitarlos


def modelo_predicho(meta, lista):
    """Si la estructura es un modelo predicho o por homología: {"programa", "version", "de": "header" / "b-factors",
    "escala": "plddt" / "qmean" / None, "confianza": {clave: 0-100}, "media": {cadena: x}, "baja": [claves],
    "desordenados": [claves], "extremos": [{"cadena", "lado", "claves"}], "plantillas", "calidad", "oligomero"}.
    Sin cabecera, por los factores B: uno por residuo (todos sus átomos igual), de 0 a 100 (o 0-1) y sin aguas, como
    escriben ColabFold o ESMFold. None si no lo parece"""
    m = dict(meta.get("modelo") or {}, de="header") if meta.get("modelo") else None
    prot = [r for r in lista if r["tipo"] == "proteina"]
    valores = {r["clave"]: [a["b"] for a in r["atomos"] if a.get("b") is not None] for r in prot}
    por_res = {k: sum(v) / len(v) for k, v in valores.items() if v}
    if m is None:
        # un experimento (X-ray, cryo-EM, RMN) no es un modelo aunque tenga un B por residuo: un cryo-EM sin aguas como
        # 8BEW salía "predicted model, pLDDT 38" y proponía quitar 989 residuos, los mejor definidos
        metodo = (meta.get("metodo") or "").upper()
        if metodo and not metodo.startswith(("THEORETICAL", "PREDICTED", "COMPUTED")):
            return None
        if len(por_res) < SECUENCIA_MINIMA or any(r["tipo"] == "agua" for r in lista):
            return None
        iguales_ = sum(1 for v in valores.values() if v and max(v) - min(v) < 0.01)
        if iguales_ < 0.9 * len(por_res) or len({round(x, 2) for x in por_res.values()}) < 5 \
                or min(por_res.values()) < 0 or max(por_res.values()) > 100:
            return None
        m = dict(_modelo(None), de="b-factors")
    prog = (m.get("programa") or "").upper().replace("-", "")
    escala = "plddt" if m["de"] == "b-factors" or prog.startswith(PROGRAMAS_PREDICCION) else (
        "qmean" if prog.startswith("SWISSMODEL") else None)
    m.update(escala=escala, confianza={}, media={}, baja=[], desordenados=[], extremos=[])
    if not escala or not por_res:
        return m
    factor = 100.0 if max(por_res.values()) <= 1.0 else 1.0
    m["confianza"] = {k: round(v * factor, 1) for k, v in por_res.items()}
    bajo = PLDDT_BAJO if escala == "plddt" else QMEAN_BAJO
    for c in dict.fromkeys(r["cadena"] for r in prot):
        claves = [r["clave"] for r in prot if r["cadena"] == c and r["clave"] in m["confianza"]]
        if not claves:
            continue
        m["media"][c] = round(sum(m["confianza"][k] for k in claves) / len(claves), 1)
        m["baja"] += [k for k in claves if m["confianza"][k] < bajo]
        if escala != "plddt":
            continue
        m["desordenados"] += [k for k in claves if m["confianza"][k] < PLDDT_DESORDEN]
        for lado, orden in (("N", claves), ("C", claves[::-1])):
            # Desde el extremo, mientras la confianza es baja (< 70), si al menos la mitad está desordenada (< 50):
            # en las colas desordenadas el pLDDT sube y baja (p53: 356-393)
            tramo = []
            for k in orden:
                if m["confianza"][k] >= PLDDT_BAJO:
                    break
                tramo.append(k)
            while tramo and m["confianza"][tramo[-1]] >= PLDDT_DESORDEN:  # acaba en uno desordenado
                tramo.pop()
            desorden = sum(1 for k in tramo if m["confianza"][k] < PLDDT_DESORDEN)
            if len(tramo) >= EXTREMO_DESORDENADO and 2 * desorden >= len(tramo) and len(tramo) < len(claves):
                m["extremos"].append({"cadena": c, "lado": lado, "claves": tramo if lado == "N" else tramo[::-1]})
    return m


def tramos_claves(claves, maximo=None):
    """['A:1', 'A:2', 'A:3', 'A:7'] -> 'A:1-3, A:7' (por cadena, con los números seguidos juntos; como mucho maximo
    tramos y ' ...')"""
    por_cadena = {}
    for k in claves:
        c, n = k.split(":", 1)
        try:
            por_cadena.setdefault(c, []).append(int(n))
        except ValueError:  # con código de inserción: tal cual
            por_cadena.setdefault(c, []).append(n)
    partes = []
    for c, nums in por_cadena.items():
        enteros = [n for n in nums if isinstance(n, int)]
        partes += [f"{c}:{t}" for t in _tramos(enteros).split(", ") if t] if enteros else []
        partes += [f"{c}:{n}" for n in nums if not isinstance(n, int)]
    if maximo and len(partes) > maximo:
        return ", ".join(partes[:maximo]) + " ..."
    return ", ".join(partes)


FICHERO_POSICION = "membrane_position.pdb"   # el modelo orientado como en OPM y los planos de la membrana (DUM)


def pdb_membrana(lista, orientacion, mitad, ruta, notas=(), paso=3.0, margen=10.0):
    """Escribe el modelo (sin aguas) orientado como en OPM y dos planos de átomos DUM en z = -mitad (N) y +mitad (O),
    las caras del núcleo hidrofóbico, como los ficheros de OPM: para ver dónde iría la membrana aunque se monte en
    agua"""
    lineas = ["REMARK   1 " + a_ascii(x) for x in notas]  # un PDB es ASCII: algunos visores no leen lo demás
    lineas.append(f"REMARK   1 membrane normal = z, center at z = 0, hydrophobic core from z = -{mitad:g} (DUM N) to "
                  f"+{mitad:g} (DUM O)")
    xs, ys, n = [], [], 0
    for r in lista:
        if r["tipo"] == "agua":
            continue
        for a in r["atomos"]:
            x, y, z = aplicar(orientacion, a["x"], a["y"], a["z"])
            n += 1
            if r["tipo"] == "proteina":
                xs.append(x)
                ys.append(y)
            nombre = a["nombre"] if len(a["nombre"]) == 4 else f" {a['nombre']:<3}"
            lineas.append(f"{'ATOM  ' if r['tipo'] == 'proteina' else 'HETATM'}{n % 100000:>5} {nombre}"
                          f"{a.get('alt') or ' '}{r['resn']:>3} {(a.get('cadena_pdb') or r['cadena'] or ' ')[:1]}"
                          f"{r['resi'] % 10000:>4}{r.get('icode') or ' '}   {x:8.3f}{y:8.3f}{z:8.3f}"
                          f"{1.0:6.2f}{0.0:6.2f}          {(a.get('elemento') or a['nombre'][:1]):>2}")
    lineas.append("TER")
    if xs:
        k = 0
        x0, x1 = min(xs) - margen, max(xs) + margen
        y0, y1 = min(ys) - margen, max(ys) + margen
        for z, nombre in ((-mitad, "N"), (mitad, "O")):
            x = x0
            while x <= x1:
                y = y0
                while y <= y1:
                    k += 1
                    lineas.append(f"HETATM{(n + k) % 100000:>5}  {nombre}   DUM  {k % 10000:>4}    {x:8.3f}{y:8.3f}"
                                  f"{z:8.3f}{1.0:6.2f}{0.0:6.2f}           {nombre}")
                    y += paso
                x += paso
    lineas.append("END")
    with open(ruta, "w") as f:
        f.write("\n".join(lineas) + "\n")


IDENTIDAD_MINIMA = 20   # %: por debajo, el alineamiento con la de OPM no vale
MISMA_CADENA = 90       # %: con una entrada de la misma proteína que otra cadena, lo que hace falta para emparejarla
# Å: por encima, el modelo no se superpone con la de OPM y la orientación no vale (el modelo de AlphaFold del Ndh de
# Mtb sobre 4G6G de levadura, al 31 %: 5,4 Å. 5VWV, la cadena de BAK de un dímero con los dominios intercambiados,
# sobre la BCL-W de 1MK3: 21 Å; 5TWA sobre 1MK3: 7,7 Å)
RMSD_OPM = 6.0
# Con pocos CA en común, menos: 5 Å sobre 21 CA no es parecerse (el péptido Abeta42 de 1IYT, en HFIP, sobre el fragmento
# de APP de la gamma-secretasa de 6IYC: 4,94 Å, y se aceptaba). Hasta PARES_POCOS, RMSD_POCOS, y de ahí sube en línea a
# RMSD_OPM en PARES_MUCHOS. En los 30 casos de benchmark_orientations.py, los de pocos pares superponen bien (BAK de
# AlphaFold sobre 7OFO, 30 a 2,74 Å; la glicoforina A, 28 a 0,78) o se rechazan por otra cosa (BCL-xL, 32 a 5,44)
RMSD_POCOS = 3.0
PARES_POCOS, PARES_MUCHOS = 30, 75
PARES_MINIMOS = 10      # CA en común con la referencia para superponer


def rmsd_maximo(pares):
    """El RMSD (Å) por encima del cual el modelo no se superpone con la referencia de OPM, por los CA en común"""
    if pares <= PARES_POCOS:
        return RMSD_POCOS
    if pares >= PARES_MUCHOS:
        return RMSD_OPM
    return round(RMSD_POCOS + (RMSD_OPM - RMSD_POCOS) * (pares - PARES_POCOS) / (PARES_MUCHOS - PARES_POCOS), 1)


def _ca(r):
    a = next((a for a in r["atomos"] if a["nombre"] == "CA"), None)
    return (a["x"], a["y"], a["z"]) if a else None


def _centro(puntos):
    return tuple(sum(p[k] for p in puntos) / len(puntos) for k in range(3))


def asignaciones_cadenas(parejas, cadenas, cadenas_opm):
    """Las asignaciones de cadenas del modelo a cadenas de OPM (distintas) que prueba orientar: todas con hasta 4
    cadenas. Con más (un pentámero, un heptámero), por la geometría: cada pareja de una cadena del modelo superpuesta
    sola, y las demás cadenas con la de OPM libre más cercana (los centros de sus CA alineados); además la de más
    identidad y la de las mismas letras. Con cadenas iguales, la de más identidad es el orden de los ficheros: el
    heptámero de MscS (2OAU) sobre su propia entrada de OPM, con sus cadenas en el orden A, B, F, G, C, D, E, quedaba a
    31 Å (con A-A, B-B..., a 0,001), y un pentámero con las cadenas en el otro sentido (un modelo de AlphaFold-Multimer
    la mitad de las veces) igual"""
    import itertools
    if len(cadenas) <= 4 and len(cadenas_opm) <= 4:
        return [dict(zip(sub, perm))
                for perm in itertools.permutations(cadenas_opm, min(len(cadenas), len(cadenas_opm)))
                for sub in itertools.combinations(cadenas, len(perm))]
    res = []
    libres, a = set(cadenas_opm), {}
    for (c, c2), v in sorted(parejas.items(), key=lambda x: (-x[1]["iguales"], x[0])):
        if c not in a and c2 in libres:
            a[c] = c2
            libres.discard(c2)
    res.append(a)
    res.append({c: c for c in cadenas if (c, c) in parejas})
    centros = {k: (_centro([m for m, _, _ in v["ca"]]), _centro([o for _, o, _ in v["ca"]]))
               for k, v in parejas.items() if v["ca"]}
    semilla = next((c for c in cadenas if any(k[0] == c and len(v["ca"]) >= PARES_MINIMOS
                                              for k, v in parejas.items())), None)
    for (c0, c2), v in sorted(parejas.items()):
        if c0 != semilla or len(v["ca"]) < PARES_MINIMOS:
            continue
        r, t, _ = superponer([m for m, _, _ in v["ca"]], [o for _, o, _ in v["ca"]])
        o = {"R": r, "t": t}
        cerca = sorted((sum((p - q) ** 2 for p, q in zip(aplicar(o, *centros[k][0]), centros[k][1])), k)
                       for k in centros if k[0] != c0 and k[1] != c2)
        a, usadas = {c0: c2}, {c2}
        for _, (c, d) in cerca:
            if c not in a and d not in usadas:
                a[c] = d
                usadas.add(d)
        res.append(a)
    vistas, unicas = set(), []
    for a in res:
        clave = tuple(sorted(a.items()))
        if a and clave not in vistas:
            vistas.add(clave)
            unicas.append(a)
    return unicas


def orientar(parejas, cadenas, cadenas_opm, baja=()):
    """La transformación que lleva el modelo a las coordenadas de OPM (membrana en z, centro en 0): superposición
    de los CA alineados, con cada cadena del modelo en una de OPM distinta. Se prueban las asignaciones de
    asignaciones_cadenas y se queda la de menor RMSD: en un homodímero, A con A y B con B o al revés. baja: las claves
    de los residuos de baja confianza de un modelo predicho (pLDDT < 70): si quedan al menos PARES_MINIMOS sin ellos,
    se superpone sin ellos (su posición no es fiable: el modelo de AlphaFold del receptor beta2, con el tercer bucle y
    las colas desordenadas, daba 6,7 Å sobre 2RH1 con todos y 4,1 sin ellos). {"R", "t", "rmsd", "pares" (los de la
    superposición), "total", "fiables", "ajuste": "fiables" / "todos", "cadenas": {del modelo: de OPM}} o None"""
    mejor = None
    for a in asignaciones_cadenas(parejas, cadenas, cadenas_opm):
        ca = [p for c, c2 in a.items() for p in parejas.get((c, c2), {}).get("ca", [])]
        if len(ca) < PARES_MINIMOS:
            continue
        fiables = [p for p in ca if p[2] not in baja]
        usados = fiables if len(fiables) >= PARES_MINIMOS else ca
        r, t, rmsd = superponer([m for m, _, _ in usados], [o for _, o, _ in usados])
        if mejor is None or len(ca) > mejor["total"] * 1.5 or (rmsd < mejor["rmsd"]
                                                               and len(ca) * 1.5 >= mejor["total"]):
            mejor = {"R": r, "t": t, "rmsd": round(rmsd, 2), "pares": len(usados), "total": len(ca),
                     "fiables": len(fiables), "ajuste": "fiables" if usados is fiables else "todos",
                     "cadenas": {c: c2 for c, c2 in a.items() if (c, c2) in parejas}}
    return mejor


def aplicar(orientacion, x, y, z):
    """Un punto del modelo en las coordenadas de OPM"""
    r, t = orientacion["R"], orientacion["t"]
    return tuple(r[i][0] * x + r[i][1] * y + r[i][2] * z + t[i] for i in range(3))


# ------------------------------------------------------------------------------------------------ ¿vale la orientación?
# Una referencia de OPM orienta lo que tiene en común con el modelo. Lo demás queda donde lo pone el modelo, y un modelo
# predicho puede estar seguro de cada dominio y no de dónde va uno respecto al otro: BAK de AlphaFold (Q16611) sobre la
# hélice transmembrana de 7OFO (97 % de identidad, 2,7 Å) deja 137 residuos de su dominio soluble en el núcleo
# hidrofóbico, porque AlphaFold pone esa hélice en el surco del dominio (el PAE entre los dos es de 20 Å). Lo que se
# mira, con los residuos que se montan (validar_orientacion):
# - Lo profundo sin aval: residuos con algún pesado a menos de mitad/2 del centro de la bicapa (donde solo llegan los
#   segmentos que la cruzan o se meten en ella) que no tienen pareja en el núcleo de la referencia ni son un segmento de
#   membrana de UniProt. Con PROFUNDOS de ellos de confianza (pLDDT >= 70 en un modelo predicho, todos en uno
#   experimental) en una cadena, se rechaza; con PROFUNDOS entre los de confianza y los que no, dudosa. Contrastado en
#   20 casos (tests/benchmark_orientations.py): las orientaciones buenas tienen como mucho 6 por cadena (la cola
#   N-terminal de la RMN de 1AFO, que OPM deja fuera, 3; la del receptor beta1 de AlphaFold, de baja confianza, 6), y
#   las malas 16 o más (el péptido señal de la glicoforina A de AlphaFold, 9 de confianza y 7 no: dudosa; 37 de la
#   sinaptotagmina sobre su dominio C2A, 64 de BCL-xL y 82 de BAK sobre su hélice transmembrana: rechazadas)
#   Un tramo de ellos de al menos HIDROFOBICO_N seguidos, casi sin cargas y con HIDROFOBICO de hidrofóbicos, es
#   probablemente un segmento de membrana que UniProt no anota (la cola C-terminal YAVLFLLGLFVL de SEC11A de AlphaFold
#   sobre 7P2P, que no la tiene): si sin él no llegan a PROFUNDOS, dudosa (los dominios de verdad, el 16-37 % D/E/K/R)
# - Un tramo sin aval que cruza la bicapa de un lado al otro (sus CA de z < -mitad a z > +mitad): una cola o un lazo
#   desordenado a través de la membrana (la cola N-terminal de SERT de AlphaFold, pLDDT 20-31, cruzando con 6 residuos
#   profundos, que no llegan a PROFUNDOS): dudosa
# - Ningún residuo del modelo con pareja en el núcleo de una referencia transmembrana: lo que tiene en la membrana no
#   está en el modelo (TolC de 5O66, cuya membrana está a 271 Å de la de z = 0): rechazada
# - Los segmentos de membrana de UniProt que quedan fuera del núcleo: aviso; si son más de la mitad de los que tiene el
#   modelo (al menos 2), dudosa
# - La membrana de la referencia: con otra además de la de z = 0 (OPM pone 5O66 en las dos de una bacteria
#   gramnegativa), dudosa si el modelo tiene residuos en la otra (se monta una bicapa); curva (OPM 3), dudosa
# - La topología, si UniProt la dice (dominios topológicos con su lado, o el tipo I/II/III/IV de una proteína de un
#   paso), con la mediana de los residuos de confianza de cada tramo: un lado al revés, dudosa. Sin pruebas, y con una
#   referencia que tiene menos de FRAGMENTO de la cadena (de qué lado va lo demás solo lo dice el modelo), dudosa
NUMERACION = 0.9        # parte de los residuos alineados con una de la misma proteína que tiene que caer en sus tramos
PROFUNDOS = 10          # residuos profundos sin aval (de confianza) en una cadena: un trozo plegado dentro de la bicapa
FRAGMENTO = 0.5         # parte de la cadena con pareja en la referencia por debajo de la que la referencia es un trozo
HIDROFOBICO_N = 8       # residuos profundos seguidos de un tramo que parece un segmento de membrana sin anotar
HIDROFOBICO = 0.6       # y la parte de ellos que son hidrofóbicos (AILMFVWC), con como mucho una carga (DEKR)
ESTADOS = {"aceptada": "accepted", "dudosa": "doubtful (not accepted)", "rechazada": "rejected",
           "ninguna": "no reference"}
# Compartimentos, por las palabras de UniProt (Topological domain) y de OPM (topology_in / topology_out)
# Las etiquetas de los lados de OPM (sus 24 membranas, 2026): el tilacoide "stroma" / "thylakoid space", la membrana
# viral "intravirion side" / "virion surface" (por dentro, del citoplasma de la célula de la que sale) y la nuclear
# interna "nucleus matrix side" (el núcleo: antes salía la matriz, de la mitocondria) / "intermembrane space", que
# UniProt llama "Perinuclear space" (antes salía núcleo, el lado contrario)
_COMPARTIMENTOS = (("cytoplasm", ("cytopl", "cytosol", "intravir")),
                   ("extracellular", ("extracell", "exoplasm", "virion surface")),
                   ("periplasm", ("peripl",)), ("intermembrane", ("intermembrane", "perinuclear")),
                   ("nucleus", ("nucleus matrix",)), ("matrix", ("matrix",)),
                   ("lumen", ("lumen", "thylakoid space")), ("stroma", ("stroma",)), ("vacuole", ("vacuol",)),
                   ("vesicle", ("vesic",)), ("peroxisome", ("peroxisom",)), ("nucleus", ("nucle",)))
# Tipo de topología de UniProt de una proteína de un paso -> dónde está su N-terminal
_TIPO_UN_PASO = {"type i ": "noncytoplasmic", "type ii ": "cytoplasm", "type iii ": "noncytoplasmic",
                 "type iv ": "cytoplasm"}
_EVIDENCIA_TEXTO = {"experiment": "with experiments", "": "curated", "similarity": "by similarity",
                    "prediction": "predicted", "type": "by its topology type"}


def compartimento(texto):
    """'Cytoplasmic' / 'cytoplasmic side' -> 'cytoplasm', 'Mitochondrial intermembrane' -> 'intermembrane'... o None"""
    t = (texto or "").lower()
    return next((k for k, palabras in _COMPARTIMENTOS if any(p in t for p in palabras)), None)


def _signo_esperado(lado, top_opm):
    """De qué lado de la membrana de la referencia (-1: el "in", z < 0; +1: el "out") tiene que estar un tramo del
    compartimento lado ('cytoplasm', 'noncytoplasmic'...), o 0 si no se sabe. Un compartimento que no es el citoplasma
    va del lado contrario al del citoplasma (el lumen de una vesícula o del retículo es topológicamente el exterior)"""
    dentro, fuera = compartimento(top_opm["dentro"]), compartimento(top_opm["fuera"])
    if lado and lado == dentro:
        return -1
    if lado and lado == fuera:
        return 1
    if lado and lado != "cytoplasm" and "cytoplasm" in (dentro, fuera):
        return 1 if dentro == "cytoplasm" else -1
    return 0


def _numeros_de(por_acceso, acceso):
    """Los números de UniProt de los residuos de una cadena ({clave: n}) para ese acceso (o su canónica o una
    isoforma suya: la misma proteína), o None"""
    if not por_acceso or not acceso:
        return None
    base = acceso.split("-")[0]
    return por_acceso.get(acceso) or next((v for a, v in sorted(por_acceso.items()) if a.split("-")[0] == base), None)


def _mediana(xs):
    xs = sorted(xs)
    n = len(xs)
    return (xs[n // 2] if n % 2 else (xs[n // 2 - 1] + xs[n // 2]) / 2) if xs else None


def _lados(c, numeros, prots, filas, mitad, top_opm, baja=()):
    """La topología de una cadena con lo que dice UniProt: [{"tramo", "lado", "evidencia", "esperado", "z", "bien"}]
    de cada dominio topológico (o del N-terminal, por el tipo de topología de una de un paso) con residuos fuera del
    núcleo, y el lado que les toca en la referencia. La z de cada tramo es la mediana de sus residuos de confianza (los
    de baja, si no tiene otros): la cola desordenada de un modelo predicho puede estar en cualquier lado"""
    def zs_de(claves):
        zs = [(filas[k][1], k in baja) for k in claves
              if k in filas and filas[k][0] >= mitad and filas[k][1] is not None]
        fiables = [z for z, b in zs if not b]
        return fiables or [z for z, _ in zs]

    pruebas = []
    for acc, mios in sorted((numeros or {}).items()):
        info = prots.get(acc) or {}
        for a, b, lado, ev in info.get("dominios") or []:
            esperado = _signo_esperado(compartimento(lado), top_opm)
            zs = zs_de(k for k, n in mios.items() if a <= n <= b)
            if esperado and zs:
                z = _mediana(zs)
                pruebas.append({"tramo": f"{a}-{b}", "lado": lado, "evidencia": ev, "esperado": esperado,
                                "z": round(z, 1), "bien": esperado * z > 0})
        if not info.get("dominios") and info.get("segmentos"):  # sin dominios: el tipo de una proteína de un paso
            tipo = next((t.lower() + " " for t in info.get("topologias") or [] if "single-pass type" in t.lower()), "")
            lado = next((v for k, v in _TIPO_UN_PASO.items() if k in tipo), None)
            primero = min(x[0] for x in info["segmentos"])
            zs = zs_de(k for k, n in mios.items() if n < primero)
            esperado = _signo_esperado(lado, top_opm)
            if lado and esperado and zs:
                z = _mediana(zs)
                pruebas.append({"tramo": f"N-terminus (1-{primero - 1})",
                                "lado": "cytoplasmic" if lado == "cytoplasm" else "not cytoplasmic",
                                "evidencia": "type", "esperado": esperado, "z": round(z, 1), "bien": esperado * z > 0})
    return pruebas


def _hidrofobicos(claves, por_clave):
    """Los tramos (residuos seguidos) de al menos HIDROFOBICO_N de claves que parecen un segmento de membrana: como
    mucho una carga y HIDROFOBICO de hidrofóbicos. [(claves, secuencia)]"""
    res, tramo = [], []
    for k in list(claves) + [None]:
        r = por_clave.get(k) if k else None
        if r is not None and tramo and 0 <= r["resi"] - tramo[-1]["resi"] <= 1:
            tramo.append(r)
            continue
        if len(tramo) >= HIDROFOBICO_N:
            sec = "".join(UNA_LETRA.get(x["resn"], "X") for x in tramo)
            cargas, hidro = (sum(sec.count(a) for a in x) for x in ("DEKR", "AILMFVWC"))
            if cargas <= 1 and hidro >= HIDROFOBICO * len(sec):
                res.append(([x["clave"] for x in tramo], sec))
        tramo = [r] if r is not None else []
    return res


def _cruces(rs, filas, libre, mitad):
    """Los tramos de residuos seguidos de una cadena (rs, en orden) sin aval (libre(clave)) cuyos CA van de un lado de
    la bicapa al otro (de z < -mitad a z > +mitad): [[residuos]]"""
    res, tramo = [], []
    for r in list(rs) + [None]:
        k = r["clave"] if r is not None else None
        vale = r is not None and libre(k) and k in filas and filas[k][1] is not None
        if vale and (not tramo or 0 <= r["resi"] - tramo[-1]["resi"] <= 1):
            tramo.append(r)
            continue
        if tramo:
            zs = [filas[x["clave"]][1] for x in tramo]
            if min(zs) < -mitad and max(zs) > mitad:
                res.append(tramo)
        tramo = [r] if vale else []
    return res


def validar_orientacion(res, o, prot, parejas, evidencia):
    """Si la orientación o (de residuos_opm) vale para los residuos prot: lo que cae dentro de la bicapa sin que lo
    diga la referencia ni UniProt (también lo que la cruza), lo que la referencia tiene en el núcleo, los segmentos de
    membrana que quedan fuera, la forma de la membrana de la referencia y la topología. Pone en res "estado" (aceptada /
    dudosa / rechazada), "motivos" (por qué no se acepta), "avisos", "metricas" y "topologia" (por cadena:
    "consistente", "invertida", "mezclada" o "sin pruebas", con las pruebas)"""
    mitad, pdbid = res["mitad"], res["pdbid"].upper()
    top_opm = res["opm_topologia"]
    avala = {}  # clave -> ¿su pareja en la referencia está en el núcleo?
    for c, c2 in o["cadenas"].items():
        avala.update(parejas[(c, c2)]["en_nucleo"])
    baja = set(evidencia.get("baja") or [])
    escala = evidencia.get("escala")
    numeros = evidencia.get("cadenas") or {}
    prots = evidencia.get("proteinas") or {}
    anotados, segmentos = set(), []
    for c, por_acc in sorted(numeros.items()):
        for acc, mios in sorted(por_acc.items()):
            for a, b, tipo, ev in (prots.get(acc) or {}).get("segmentos") or []:
                claves = [k for k, n in mios.items() if a <= n <= b]
                anotados.update(claves)
                segmentos.append((c, acc, a, b, tipo, ev, claves))
    filas, por_cadena, por_clave = {}, {}, {}
    for r in prot:
        pes = _pesados_opm(r)
        if not pes:
            continue
        ca = next((a for a in pes if a["nombre"] == "CA"), None)
        filas[r["clave"]] = (min(abs(aplicar(o, a["x"], a["y"], a["z"])[2]) for a in pes),
                             aplicar(o, ca["x"], ca["y"], ca["z"])[2] if ca else None)
        por_cadena.setdefault(r["cadena"], []).append(r["clave"])
        por_clave[r["clave"]] = r

    def libre(k):  # sin aval: ni pareja en el núcleo de la referencia ni segmento de membrana de UniProt
        return k not in anotados and avala.get(k) is not True

    motivos, avisos, dudas = res["motivos"], res["avisos"], []
    profundos, cobertura, cruces = {}, {}, {}
    for c, claves in por_cadena.items():
        cobertura[c] = round(sum(1 for k in claves if k in avala) / len(claves), 2)
        for tramo in _cruces([por_clave[k] for k in claves], filas, libre, mitad):
            n_baja = sum(1 for r in tramo if r["clave"] in baja)
            cruces.setdefault(c, []).append(tramos_claves([r["clave"] for r in tramo]))
            quitar = f"{c}:{tramo[0]['resi']}-{tramo[-1]['resi']}"
            dudas.append(f"{tramos_claves([r['clave'] for r in tramo])}: {plural(len(tramo), 'residue')} of chain {c}"
                         + (f" ({n_baja} with low confidence in the prediction)" if n_baja else "")
                         + f" cross the bilayer from one side to the other, and neither {pdbid} nor UniProt has a "
                         "membrane segment there (a disordered tail or loop through the membrane): if it is not "
                         f"ordered there, remove it (remove = {quitar}, or the part of it that is not), or use a model "
                         "that has it elsewhere")
        xs = [k for k in claves if filas[k][0] < mitad / 2 and libre(k)]
        if not xs:
            continue
        fiables = [k for k in xs if k not in baja]
        profundos[c] = {"fiables": len(fiables), "baja": len(xs) - len(fiables), "tramos": tramos_claves(xs, 6)}
        sin_pareja = sum(1 for k in xs if k not in avala)
        de_que = ((f"{pdbid} does not have them" if sin_pareja == len(xs) else
                   f"{pdbid} has {len(xs) - sin_pareja} of them, outside its core" if not sin_pareja else
                   f"{pdbid} does not have {sin_pareja} and has the other {len(xs) - sin_pareja} outside its core")
                  + " and UniProt does not give them as a membrane segment")
        texto = (f"{tramos_claves(xs, 6)}: {plural(len(xs), 'residue')} of chain {c} within {mitad / 2:.1f} Å of the "
                 f"center of the bilayer ({de_que}")
        hidro = _hidrofobicos(fiables, por_clave)
        resto = len(fiables) - sum(len(h) for h, _ in hidro)
        if len(fiables) >= PROFUNDOS and resto < PROFUNDOS and hidro:
            profundos[c]["hidrofobicos"] = [sec for _, sec in hidro]
            dudas.append(texto + "): " + ", ".join(f"{tramos_claves(h)} ({sec})" for h, sec in hidro)
                         + f" looks like a membrane segment that UniProt does not give and {pdbid} does not have: if "
                         "it is one, the orientation may be right, but nothing here says so")
        elif len(fiables) >= PROFUNDOS:
            motivos.append(texto + (f", {len(fiables)} with pLDDT >= {PLDDT_BAJO}" if escala == "plddt" and baja
                                    else "")
                           + "): a folded part of the model would be inside the membrane. The model does not place it "
                           f"the way {pdbid} does (a predicted model can be sure of each domain and not of where one "
                           "goes relative to the other)")
        elif len(xs) >= PROFUNDOS:  # entre los de confianza y los que no, un trozo: que lo decida quien lo monta
            dudas.append(texto + (f", {len(xs) - len(fiables)} of them with low confidence in the prediction"
                                  if len(xs) > len(fiables) else "") + "): if they are not part of the protein there "
                         "(a signal peptide, a tag, a disordered stretch) remove them (remove = ...), or use a model "
                         "that has them elsewhere")
        elif not cruces.get(c):
            avisos.append(texto + ")")
    en_membrana = sum(1 for v in avala.values() if v)
    if not en_membrana and res.get("tipo") == "transmembrane":
        motivos.append(f"no residue of the model pairs with one in the hydrophobic core of {pdbid}: what that "
                       "structure has in the membrane is not in the model")
    fuera_seg = []
    for c, acc, a, b, tipo, ev, claves in segmentos:
        hay = [k for k in claves if k in filas]
        if hay and not any(filas[k][0] < mitad for k in hay):
            fuera_seg.append((c, acc, a, b, tipo, ev))
    con_seg = sum(1 for x in segmentos if any(k in filas for k in x[6]))
    if len(fuera_seg) >= 2 and 2 * len(fuera_seg) > con_seg:
        por_cad = {}
        for c, acc, a, b, _, _ in fuera_seg:
            por_cad.setdefault((c, acc), []).append(f"{a}-{b}")
        dudas.append(f"{len(fuera_seg)} of the {con_seg} membrane segments of UniProt in the model are outside the "
                     "hydrophobic core with this orientation (" + ", ".join(
                         f"chain {c}: {acc} " + ", ".join(v[:4]) + (" ..." if len(v) > 4 else "")
                         for (c, acc), v in list(por_cad.items())[:3]) + (", ..." if len(por_cad) > 3 else "") + ")")
    else:
        for c, acc, a, b, tipo, ev in fuera_seg:
            avisos.append(f"the {tipo} segment {a}-{b} of {acc} ({_EVIDENCIA_TEXTO.get(ev, ev)} in UniProt) is outside "
                          f"the hydrophobic core with this orientation (chain {c})")
    planos = res.get("planos") or {}
    if planos.get("forma") == "curva":
        dudas.append(f"the membrane of OPM {pdbid} is not flat (its planes are not at z = ±{mitad:g} Å): makep builds "
                     "a flat bilayer")
    elif planos.get("forma") == "dos":
        otra = planos["otra"]
        en_otra = sum(1 for r in prot if any(abs(aplicar(o, a["x"], a["y"], a["z"])[2] - otra["centro"]) < otra["mitad"]
                                             for a in _pesados_opm(r)))
        texto = (f"OPM puts {pdbid} in two membranes, the second one at z = {otra['centro']:g} Å")
        if en_otra:
            dudas.append(texto + f", and {plural(en_otra, 'residue')} of the model are in it: makep builds one "
                         "bilayer, the one at z = 0")
        else:
            avisos.append(texto + ": the model is not in it, and makep builds the one at z = 0")
    topologia = {}
    for c in sorted(por_cadena):
        pruebas = _lados(c, numeros.get(c), prots, filas, mitad, top_opm, baja)
        bien = sum(1 for x in pruebas if x["bien"])
        estado = ("sin pruebas" if not pruebas else "consistente" if bien == len(pruebas) else
                  "invertida" if not bien else "mezclada")
        topologia[c] = {"estado": estado, "pruebas": pruebas}
        if estado in ("invertida", "mezclada"):
            malos = [x for x in pruebas if not x["bien"]]
            texto = (f"chain {c}: " + ", ".join(f"{x['tramo']} ({x['lado']} in UniProt)" for x in malos)
                     + f" would be on the {'in' if malos[0]['esperado'] > 0 else 'out'} side of {pdbid} ("
                     + (top_opm["dentro"] if malos[0]["esperado"] > 0 else top_opm["fuera"]).strip()
                     + "): the topology is " + ("inverted" if estado == "invertida" else "mixed"))
            # invertida entera: la bicapa de makep es simétrica (los mismos lípidos en las dos hojas, su.leer_membrana)
            # y la proteína girada 180° da el mismo sistema. Un aviso, no una duda (con una bicapa
            # asimétrica volvería a ser duda: makep no las monta). Mezclada sí lo es: unas partes están mal
            if estado == "invertida":
                avisos.append(texto + ". The bilayer makep builds has the same lipids on both sides, so turned over "
                              "it is the same system: only the labels of the sides change")
            else:
                dudas.append(texto)
        elif estado == "sin pruebas" and c in o["cadenas"] and cobertura[c] < FRAGMENTO:
            dudas.append(f"{pdbid} has {round(100 * cobertura[c])}% of chain {c}, and UniProt does not say on which "
                         "side of the membrane each part goes: where the rest goes, and on which side, comes only from "
                         "the model")
        elif estado == "sin pruebas" and c not in o["cadenas"]:
            avisos.append(f"chain {c} has no counterpart in {pdbid}: it stays where the model puts it")
    if not numeros:
        avisos.append("without the UniProt numbering of the review (review.json), the membrane segments and the sides "
                      "were not checked")
    res["metricas"].update({"cobertura": cobertura, "profundos": profundos, "cruces": cruces,
                            "en_membrana": en_membrana, "segmentos_fuera": [len(fuera_seg), con_seg],
                            "identidad": {c: parejas[(c, c2)]["identidad"] for c, c2 in o["cadenas"].items()}})
    res["topologia"] = topologia
    res["estado"] = "rechazada" if motivos else "dudosa" if dudas else "aceptada"
    if dudas and not motivos:
        motivos.extend(dudas)
    elif dudas:
        avisos.extend(dudas)


def _orden_orientacion(x):
    """Cuál de las referencias evaluadas se usa: la que vale (aceptada, luego dudosa), la que más residuos del modelo
    tiene en su núcleo (así un péptido transmembrana no desplaza a una estructura entera que también vale, y una
    estructura sin nada en la membrana no orienta), la que superpone, esta estructura antes que otra de la misma
    proteína y que una de la familia, la de más residuos en común y la de menor RMSD"""
    h = x.get("homologa")
    m = x.get("metricas") or {}
    valida = x["estado"] != "rechazada"
    # entre las rechazadas, la que dice algo más que "no se parece" (BAK de AlphaFold: 7OFO, con el dominio dentro de
    # la bicapa, antes que el dímero 7K02 a 19,6 Å)
    superpone = m.get("rmsd") is not None and m["rmsd"] <= rmsd_maximo(m.get("pares") or 0)
    return ({"aceptada": 0, "dudosa": 1}.get(x["estado"], 2), -m.get("en_membrana", 0) if valida else 0,
            0 if superpone else 1, 0 if not h else 1 if h.get("misma") else 2, -m.get("pares_total", 0),
            m.get("rmsd", 99.0), x["pdbid"])


def residuos_opm(opm, prot, cadenas, evidencia=None):
    """Lo que dice OPM para este modelo y si su orientación vale para él: {"pdbid", "homologa", "tipo", "detalle",
    "mitad", "dentro": {cadena del modelo: [números]}, "identidad": {cadena: %}, "orientacion" (la transformación,
    None si no vale), "estado": "aceptada" / "dudosa" / "rechazada", "motivos", "avisos", "metricas", "topologia",
    "opm_topologia"}. dentro = los residuos con algún átomo pesado en el núcleo hidrofóbico (|z| < mitad en las
    coordenadas de OPM), llevados a este modelo alineando las secuencias (también si es esta estructura: así no importa
    que OPM tenga otra de la misma proteína). Con una estructura de la misma proteína (homologa["rangos"], sus tramos
    de UniProt) y la numeración de UniProt de cada residuo (evidencia, de evidencia_orientacion), los residuos
    alineados tienen que ser los de esos tramos: un péptido de 30 residuos puede alinearse con otra hélice de la
    proteína. evidencia: lo que el review sabe de UniProt (segmentos de membrana, lados) y la confianza de un modelo
    predicho. prot: los residuos que se montan (sistema_utils.proteina_montada)"""
    import sistema_utils  # aquí: va antes que fuente (tests/capas.py), y así fuente se puede usar sin él
    e = opm["entrada"]
    tipo = _TIPO_OPM.get(e.get("type_id"))
    membrana = (e.get("membrane") or {}).get("name") or e.get("membrane_name_cache")
    grosor = e.get("thickness")
    detalle = ", ".join(x for x in (
        (f"{grosor:g} Å {'hydrophobic thickness' if tipo == 'transmembrane' else 'into the membrane'}"
         if isinstance(grosor, (int, float)) else ""),
        f"tilt {e['tilt']}°" if e.get("tilt") is not None else "",
        f"ΔG {e['gibbs']:g} kcal/mol" if isinstance(e.get("gibbs"), (int, float)) else "",
        membrana or "") if x)
    h = opm.get("homologa")
    res = {"pdbid": opm["pdbid"], "homologa": h, "tipo": tipo, "detalle": detalle, "mitad": None,
           "dentro": {}, "identidad": {}, "nombre": e.get("name"), "archivo": opm.get("archivo"),
           "orientacion": None, "estado": "rechazada", "motivos": [], "avisos": [], "metricas": {}, "topologia": {},
           "opm_topologia": topologia_opm(e)}
    if not opm.get("pdb"):
        res["motivos"].append(f"OPM has no oriented coordinates of {opm['pdbid'].upper()}")
        return res
    mitades, dum = [], []
    with open(opm["pdb"]) as fh:
        for linea in fh:
            if "1/2 of bilayer thickness" in linea:
                mitades.append(_numero(linea.split(":")[-1]))
            elif linea.startswith(("ATOM", "HETATM")) and linea[17:20] == "DUM":
                dum.append((linea[12:16].strip(), _numero(linea[46:54])))
    mitad = mitades[0] if mitades else None
    if mitad:
        res["planos"] = planos_opm(mitad, mitades, dum)
    if not mitad:
        res["motivos"].append(f"the OPM file of {opm['pdbid'].upper()} does not give the thickness of the hydrophobic "
                              "core")
        return res
    res["mitad"] = mitad
    evidencia = evidencia or {}
    numeros = evidencia.get("cadenas") or {}
    try:
        suyos = [r for r in sistema_utils.residuos(sistema_utils.leer_pdb(opm["pdb"])) if r["tipo"] == "proteina"]
    except sistema_utils.NombreMal as e:  # esa entrada no vale, el review sigue
        res["motivos"].append(f"the OPM file of {opm['pdbid'].upper()} cannot be read ({e})")
        return res
    por_cadena = {}
    for r in suyos:
        por_cadena.setdefault(r["cadena"], []).append(r)
    # cada cadena del modelo con cada una de OPM: alineamiento, identidad y los residuos del núcleo
    parejas, fuera_de_tramo = {}, []
    for c in cadenas:
        rs = [r for r in prot if r["cadena"] == c]
        sq = "".join(UNA_LETRA.get(r["resn"], "X") for r in rs)
        for c2, hs in por_cadena.items():
            hq = "".join(UNA_LETRA.get(r["resn"], "X") for r in hs)
            pares = alinear(sq, hq)
            iguales = sum(sq[i] == hq[j] for i, j in pares)
            if not pares or 100 * iguales / len(pares) < IDENTIDAD_MINIMA:
                continue
            mios = _numeros_de(numeros.get(c), (h or {}).get("acceso")) if (h or {}).get("misma") else None
            if (h or {}).get("misma") and numeros and not mios and 100 * iguales / len(pares) < MISMA_CADENA:
                # una entrada de la misma proteína que otra cadena del modelo: esta cadena solo con la suya (5VWV, BAK y
                # un péptido de BIM: 4A1U, BCL-xL con un péptido de BIM, emparejaba BAK con BCL-xL al 28 %)
                continue
            if mios and h.get("rangos"):  # la misma proteína: el alineamiento tiene que caer en sus tramos de UniProt
                # (un péptido de 30 residuos puede alinearse con otra hélice). Los pares de fuera no cuentan, los demás
                # sí: en una quimera (los receptores muscarínicos con la lisozima T4 en el tercer bucle, 3UON), el
                # bucle del modelo alineado con la lisozima (117 de 397 pares) dejaba la cadena entera sin pareja
                fuera = {i for i, _ in pares if rs[i]["clave"] in mios
                         and not any(a - 2 <= mios[rs[i]["clave"]] <= b + 2 for a, b in h["rangos"])}
                con = sum(1 for i, _ in pares if rs[i]["clave"] in mios)
                if fuera and len(fuera) > (1 - NUMERACION) * con:
                    numeros_fuera = sorted(mios[rs[i]["clave"]] for i in fuera)
                    fuera_de_tramo.append(f"{c}->{c2} ({len(fuera)} of {con} residues, UniProt "
                                          f"{_tramos(numeros_fuera)}, the structure has "
                                          + ", ".join(f"{a}-{b}" for a, b in h["rangos"]) + ")")
                    pares = [(i, j) for i, j in pares if i not in fuera]
                    iguales = sum(sq[i] == hq[j] for i, j in pares)
                    if not pares or 100 * iguales / len(pares) < IDENTIDAD_MINIMA:
                        continue
            en_nucleo = {rs[i]["clave"]: any(abs(a["z"]) < mitad for a in _pesados_opm(hs[j])) for i, j in pares}
            mapa = {j: i for i, j in pares}
            dentro = [k for k, r in enumerate(hs) if any(abs(a["z"]) < mitad for a in _pesados_opm(r))]
            parejas[(c, c2)] = {"iguales": iguales, "identidad": round(100 * iguales / len(pares)),
                                "dentro": sorted({rs[mapa[k]]["resi"] for k in dentro if k in mapa}),
                                "en_nucleo": en_nucleo,
                                "ca": [(_ca(rs[i]), _ca(hs[j]), rs[i]["clave"]) for i, j in pares
                                       if _ca(rs[i]) and _ca(hs[j])]}
    for c in cadenas:  # residuos en el núcleo: los de la cadena de OPM más parecida que tenga alguno
        opciones = [v for (a, _), v in parejas.items() if a == c and v["dentro"]]
        if opciones:
            mejor = max(opciones, key=lambda v: v["iguales"])
            res["dentro"][c] = mejor["dentro"]
            res["identidad"][c] = mejor["identidad"]
    if fuera_de_tramo:
        res["avisos"].append("the alignment with " + opm["pdbid"].upper() + " falls outside the part of the protein "
                             "that structure has, and those residues are not paired (another protein fused there, or "
                             "another part of the protein): " + ", ".join(fuera_de_tramo))
    o = orientar(parejas, cadenas, sorted(por_cadena), set(evidencia.get("baja") or []))
    if not o:
        res["motivos"].append(f"the model has fewer than {PARES_MINIMOS} residues in common with {opm['pdbid'].upper()}"
                              + (" where the alignment falls in its part of the protein" if fuera_de_tramo else ""))
        return res
    res["metricas"] = {"rmsd": o["rmsd"], "pares": o["pares"], "pares_total": o["total"], "ajuste": o["ajuste"],
                       "cadenas": dict(o["cadenas"])}
    if o["rmsd"] > rmsd_maximo(o["pares"]):  # no se parecen: ni membrane_position.pdb ni bicapa
        res["sin_orientar"] = {k: o[k] for k in ("rmsd", "pares", "cadenas")}
        res["motivos"].append(f"the model does not superpose on {opm['pdbid'].upper()} (RMSD {o['rmsd']:g} Å over "
                              f"{o['pares']} CA, more than {rmsd_maximo(o['pares']):g} Å)")
        return res
    if o["ajuste"] == "todos" and o["total"] > o["fiables"]:
        res["avisos"].append(f"the residues the model shares with {opm['pdbid'].upper()} have low confidence in the "
                             f"prediction ({o['total'] - o['fiables']} of {o['total']}): the superposition uses them "
                             "all")
    # el modelo orientado: qué residuos suyos caen en el núcleo (también los de cadenas sin pareja en OPM)
    dentro = {}
    for r in prot:
        if any(abs(aplicar(o, a["x"], a["y"], a["z"])[2]) < mitad for a in _pesados_opm(r)):
            dentro.setdefault(r["cadena"], []).append(r["resi"])
    o["dentro"] = dentro
    res["orientacion"] = o
    validar_orientacion(res, o, prot, parejas, evidencia)
    if res["estado"] == "rechazada":
        res["orientacion"] = None
    return res


def orientacion_membrana(opms, prot, evidencia=None):
    """La orientación en la membrana de los residuos prot (los que se montan) con lo que bajó el portal de OPM
    (leer_opms): {"estado": "aceptada" / "dudosa" / "rechazada" / "ninguna", "elegida": la referencia que se usa
    (residuos_opm) o None, "candidatas": todas las evaluadas, la elegida primero, "buscadas"}. La usan el review,
    el portal (antes de enviar el build) y el job del build, con las mismas entradas: la misma decisión"""
    cadenas = list(dict.fromkeys(r["cadena"] for r in prot))
    evidencia = _expandida(evidencia)
    evaluadas = [residuos_opm(x, prot, cadenas, evidencia) for x in (opms or {}).get("entradas") or []
                 if x.get("entrada")]
    evaluadas.sort(key=_orden_orientacion)
    elegida = evaluadas[0] if evaluadas else None
    return {"estado": elegida["estado"] if elegida else "ninguna", "elegida": elegida, "candidatas": evaluadas,
            "buscadas": (opms or {}).get("buscadas") or []}


def resumen_orientacion(d):
    """Lo que se apunta de una decisión de orientacion_membrana (review.json, system.json): el estado, la referencia
    con su procedencia y sus métricas, los motivos y avisos, y las demás candidatas en corto"""
    if not d:
        return None

    def corto(x):
        h = x.get("homologa") or {}
        return {"pdbid": x["pdbid"], "archivo": x.get("archivo"), "estado": x["estado"],
                "fuente": "this structure" if not x.get("homologa") else "same protein" if h.get("misma")
                else "same family", "acceso": h.get("acceso"), "rangos": h.get("rangos"), "metodo": h.get("metodo"),
                "mitad": x.get("mitad"), "metricas": x.get("metricas"), "motivos": x.get("motivos"),
                "avisos": x.get("avisos"), "topologia": {c: v["estado"] for c, v in (x.get("topologia") or {}).items()},
                "opm_topologia": x.get("opm_topologia")}
    e = d.get("elegida")
    return {"estado": d["estado"], "elegida": corto(e) if e else None,
            "candidatas": [corto(x) for x in d["candidatas"][1:]], "buscadas": d.get("buscadas")}


def orientacion_build(c, lista, carpeta="."):
    """La decisión de orientacion_membrana para un estado de system.conf (c, de sistema_utils.conf_estado) con su
    estructura (lista): los residuos que monta (chains, remove), lo que bajó el portal de OPM (00_source/ del proyecto
    o la carpeta) y lo que el review supo de UniProt (review.json de la carpeta, si es del mismo PDB). La misma en el
    portal, antes de enviar el build, y en el job, antes de montar la bicapa. Sin ese review.json (o si es de otro PDB,
    o de antes de que el review lo apuntara), no se acepta: sin la evidencia, el modelo de AlphaFold del receptor beta1
    sobre 2RH1 pasaba de aceptado a rechazado y el de PBP1b sobre 3FWL de dudoso a aceptado"""
    import sistema_utils
    opms = None
    for d in (os.path.join(carpeta, "..", "00_source"), carpeta):
        opms = leer_opms(d)
        if opms and opms["entradas"]:
            break
    pdb = (c.get("general") or {}).get("pdb") or "the structure"
    evidencia, falta = None, None
    rev = leer_review(carpeta)  # o el revision.json de antes
    if rev is None:
        falta = ("review.json cannot be read" if os.path.isfile(ruta_compat(os.path.join(carpeta, "review.json")))
                 else "there is no review.json")
    else:
        try:
            huella = sha256_fichero(os.path.join(carpeta, pdb))
        except OSError:
            huella = None
        if "evidencia_orientacion" not in rev:
            falta = "review.json is from an earlier version of makep"
        elif rev.get("sha256_pdb") != huella:
            falta = f"review.json is of another {pdb}"
        else:
            evidencia = rev["evidencia_orientacion"] or {}
    d = orientacion_membrana(opms, sistema_utils.proteina_montada(c, lista), evidencia)
    e = d["elegida"]
    if falta and e:  # sin lo que el review sabe de UniProt (la numeración, los segmentos, los lados, la confianza de
        # un modelo predicho) la decisión cambia en los dos sentidos: no se decide
        e["motivos"].insert(0, f"{falta}: run makep system review {pdb} again (the orientation is checked with the "
                               "UniProt data and the confidence of the prediction that the review writes there. An "
                               "edited system.conf is kept)")
        if e["estado"] == "aceptada":
            e["estado"] = d["estado"] = "dudosa"
    return d


def texto_sin_orientacion(d):
    """Por qué no hay orientación para montar la bicapa (d de orientacion_build): lo dicen igual el portal y el job"""
    e = d.get("elegida")
    if not e:
        return ("OPM has no entry of this structure, of the same protein or of its family with oriented coordinates "
                "(review.txt, MEMBRANE)")
    otras = len(d["candidatas"]) - 1
    return (f"the orientation of OPM {e['pdbid'].upper()} ({texto_homologa(e['homologa'])}) is {ESTADOS[e['estado']]}: "
            + ". ".join(e["motivos"]) + (f" (and {otras} other OPM entr{'y' if otras == 1 else 'ies'}, not better: "
                                         "review.txt, MEMBRANE)" if otras else ""))


_RE_TRAMO_NUMEROS = re.compile(r"(.+):(-?\d+)-(-?\d+)>(-?\d+)$")


def comprimir_numeros(numeros):
    """{clave: número de UniProt} -> ['A:23-186>23', 'A:52A>53']: tramos de residuos seguidos (sin código de inserción)
    con el mismo desfase, y los demás uno a uno (review.json: una línea por tramo, no por residuo)"""
    tramos, sueltos = [], []
    for k, n in numeros.items():
        c, _, r = k.rpartition(":")
        if re.fullmatch(r"-?\d+", r):
            tramos.append((c, int(r), n))
        else:
            sueltos.append(f"{k}>{n}")
    res = []
    for c, r, n in sorted(tramos, key=lambda x: (x[0], x[1])):
        if res and res[-1][0] == c and r == res[-1][2] + 1 and n - r == res[-1][3] - res[-1][1]:
            res[-1][2] = r
        else:
            res.append([c, r, r, n])
    return [f"{c}:{a}-{b}>{n}" for c, a, b, n in res] + sueltos


def expandir_numeros(tramos):
    """La vuelta de comprimir_numeros (un dict ya expandido, tal cual)"""
    if isinstance(tramos, dict):
        return tramos
    res = {}
    for x in tramos:
        m = _RE_TRAMO_NUMEROS.match(x)
        if m:
            c, a, b, n = m.group(1), int(m.group(2)), int(m.group(3)), int(m.group(4))
            res.update({f"{c}:{r}": n + r - a for r in range(a, b + 1)})
        else:
            k, _, n = x.rpartition(">")
            res[k] = int(n)
    return res


def _expandida(evidencia):
    """La evidencia de evidencia_orientacion (de review.json) con los números y los de baja confianza expandidos"""
    if not evidencia:
        return {}
    return dict(evidencia, cadenas={c: {a: expandir_numeros(v) for a, v in x.items()}
                                    for c, x in (evidencia.get("cadenas") or {}).items()},
                baja=sorted(expandir_numeros([k if ">" in k else f"{k}>0" for k in evidencia.get("baja") or []])))


def evidencia_orientacion(meta, prot, faltan, datos, cadenas, modelo=None):
    """Lo que la orientación necesita y solo sabe el review (por la cabecera o por la secuencia): el número de UniProt
    de cada residuo de cada cadena ({cadena: {acceso: {clave: n}}}), lo que dice UniProt de cada proteína (segmentos de
    membrana, dominios topológicos con su lado, tipo de topología) y los residuos de baja confianza de un modelo
    predicho. Va a review.json, de donde lo leen el portal y el job (orientacion_build)"""
    uniprot = datos.get("uniprot") or {}
    refs = meta.get("referencias", [])
    modelo = modelo or {}
    # los de baja confianza, en tramos ('A:1-22>1': el número de cada uno es el suyo)
    baja = {k: int(k.rpartition(":")[2]) if re.fullmatch(r"-?\d+", k.rpartition(":")[2]) else 0
            for k in modelo.get("baja") or []}
    res = {"version": 1, "cadenas": {}, "proteinas": {}, "escala": modelo.get("escala"),
           "baja": comprimir_numeros(baja)}
    for c in cadenas:
        rs = [r for r in prot if r["cadena"] == c]
        for acc in dict.fromkeys(r.get("acceso") for r in refs if r["cadena"] == c and r.get("acceso")):
            if acc not in uniprot:
                continue
            mapa = _mapa_uniprot([r for r in refs if r["cadena"] == c and r.get("acceso") == acc], rs,
                                 faltan.get(c, []))
            nums = {k: u for k, (_, u) in mapa.items() if isinstance(k, str) and u is not None}
            if nums:
                res["cadenas"].setdefault(c, {})[acc] = comprimir_numeros(nums)
    for acc in sorted({a for x in res["cadenas"].values() for a in x}):
        m = uniprot[acc].get("membrana") or {}
        res["proteinas"][acc] = {
            "segmentos": [[x["desde"], x["hasta"], x["tipo"], x["evidencia"]] for x in m.get("segmentos") or []
                          if x["desde"] and x["hasta"]],
            "dominios": [[x["desde"], x["hasta"], x["lado"], x["evidencia"]] for x in m.get("dominios") or []
                         if x["desde"] and x["hasta"]],
            "topologias": [x["topologia"] for x in m.get("lugares") or [] if x.get("topologia")]}
    return res


def segmentos_rcsb(datos):
    """{cadena del autor: [(desde, hasta)]} de los segmentos de membrana (PDBTM) de la consulta consulta_rcsb, con la
    numeración del autor. {} si la estructura no tiene (no es transmembrana o PDBTM no la tiene)"""
    res = {}
    try:
        entidades = datos["data"]["entry"]["polymer_entities"] or []
    except (KeyError, TypeError):
        return res
    for ent in entidades:
        for inst in ent.get("polymer_entity_instances") or []:
            ids = inst.get("rcsb_polymer_entity_instance_container_identifiers") or {}
            mapa = ids.get("auth_to_entity_poly_seq_mapping") or []
            for f in inst.get("rcsb_polymer_instance_feature") or []:
                if f.get("type") != "MEMBRANE_SEGMENT":
                    continue
                for p in f.get("feature_positions") or []:
                    a, b = p.get("beg_seq_id"), p.get("end_seq_id")
                    if a and b and 0 < a <= len(mapa) and 0 < b <= len(mapa):
                        res.setdefault(ids.get("auth_asym_id"), []).append((mapa[a - 1], mapa[b - 1]))
    return res


def _sin_citas(texto):
    """Sin las citas de UniProt: '(PubMed:24854437)', '(By similarity)', '(Probable)'"""
    return re.sub(r"\s*\((?:PubMed|By similarity|Probable|ECO)[^)]*\)", "", texto or "").strip()


# Las quinonas de las cadenas respiratorias (el sustrato de una quinona oxidorreductasa, como la NDH-2) y cuál usa
# cada linaje (organism.lineage de UniProt, nombres de ahora y de antes): las actinobacterias (micobacterias), los
# firmicutes, los bacteroidetes, las ε-proteobacterias y los clorobios solo tienen menaquinona, y las mitocondrias
# ubiquinona. Las proteobacterias α, β y γ tienen las dos (E. coli: ubiquinona con oxígeno, menaquinona sin él) y las
# plantas plastoquinona en el cloroplasto y ubiquinona en la mitocondria: ahí no se dice
QUINONAS = ("menaquinone", "ubiquinone", "plastoquinone")
QUINONA_LINAJE = (("Actinomycetota", "menaquinone"), ("Actinobacteria", "menaquinone"), ("Bacillota", "menaquinone"),
                  ("Firmicutes", "menaquinone"), ("Bacteroidota", "menaquinone"), ("Bacteroidetes", "menaquinone"),
                  ("Campylobacterota", "menaquinone"), ("Epsilonproteobacteria", "menaquinone"),
                  ("Chlorobiota", "menaquinone"), ("Chlorobi", "menaquinone"), ("Viridiplantae", None),
                  ("Eukaryota", "ubiquinone"))


def quinona_de(r):
    """La quinona que usa el organismo de una entrada de UniProt (resumen_uniprot): (quinona, por qué) o None. Por su
    linaje y, si no lo dice, por sus reacciones si solo nombran una (la de P95160 nombra menaquinona y, de los ensayos
    in vitro, ubiquinona: la dice el linaje, Actinomycetota)"""
    if not r:
        return None
    organismo = re.sub(r"\s*\(.*\)$", "", r.get("organismo") or "?")  # sin '(strain ATCC 25618 / H37Rv)'
    for grupo, q in QUINONA_LINAJE:
        if grupo in (r.get("linaje") or []):
            return (q, f"{organismo} is in {grupo}") if q else None
    if len(r.get("quinonas") or []) == 1:
        return r["quinonas"][0], f"the reaction of UniProt {r.get('acceso')}"
    return None


def inactiva(datos):
    """Las entradas de UniProt en que se dividió o con las que se juntó una entrada inactiva ([] si no lo dice), o None
    si está activa"""
    if not isinstance(datos, dict) or not str(datos.get("entryType") or "").lower().startswith("inactive"):
        return None
    return list((datos.get("inactiveReason") or {}).get("mergeDemergeTo") or [])


def resumen_uniprot(datos):
    """Lo que importa de una entrada de UniProt (JSON de rest.uniprot.org/uniprotkb/<acceso>.json): longitud,
    nombre y dónde empieza y acaba la proteína de verdad: inicios = 1, tras la Met inicial, tras el péptido señal
    o de tránsito, y el inicio de cada cadena, péptido o propéptido; finales = la longitud y el final de cada
    cadena, péptido o propéptido. None si no se entiende o si la entrada ya no está (inactiva: se dividió o se juntó
    con otras, como P62988 de la ubiquitina de 1D3Z: sin secuencia ni nombre, el review decía "the protein goes on to
    None" y proponía caps)"""
    if not isinstance(datos, dict) or inactiva(datos) is not None:
        return None
    secuencia = datos.get("sequence") or {}
    longitud = secuencia.get("length") or (len(secuencia["value"]) if secuencia.get("value") else None)
    nombre = None
    desc = datos.get("proteinDescription") or {}
    for x in [desc.get("recommendedName")] + list(desc.get("submissionNames") or []):  # TrEMBL: submissionNames
        try:
            nombre = x["fullName"]["value"]
            break
        except (KeyError, TypeError):
            continue
    tramos, productos = {}, []
    for f in datos.get("features") or []:
        tipo = (f.get("type") or "").lower()
        a, b = _posicion(f.get("location") or {}, "start"), _posicion(f.get("location") or {}, "end")
        if tipo in ("signal", "signal peptide", "transit peptide", "initiator methionine", "chain", "peptide",
                    "propeptide"):
            tramos.setdefault(tipo, []).append([a, b])
        # lo que sale de la proteína al procesarla, con su nombre (APP: Soluble APP-alpha, C99, Amyloid-beta protein
        # 42...): un modelo puede ser uno de ellos, no la proteína entera
        if tipo in ("chain", "peptide", "propeptide") and a is not None and b is not None:
            productos.append({"tipo": tipo, "desde": a, "hasta": b, "nombre": f.get("description") or None})
    inicios, finales = {1}, set()
    if longitud:
        finales.add(int(longitud))
    valor = secuencia.get("value") or ""
    met_fuera = valor[:1] == "M" and valor[1:2] in MET_FUERA and "initiator methionine" not in tramos
    for tipo, lista in tramos.items():
        for a, b in lista:
            if tipo in ("signal", "signal peptide", "transit peptide", "initiator methionine"):
                if b is not None:
                    inicios.add(b + 1)
            else:
                if a is not None:
                    inicios.add(a)
                if b is not None:
                    finales.add(b)
    if met_fuera:  # sin anotar en UniProt (las isoformas no tienen features): la Met se quita antes de uno pequeño
        inicios.add(2)
    # Sitios de unión (ligando, ChEBI, posiciones), cofactores y subunidad (homodímero...)
    sitios = {}
    for f in datos.get("features") or []:
        lig = f.get("ligand") or {}
        if (f.get("type") or "").lower() != "binding site" or not lig.get("name"):
            continue
        a, b = _posicion(f.get("location") or {}, "start"), _posicion(f.get("location") or {}, "end")
        clave = lig["name"] + (f" {lig['label']}" if lig.get("label") else "")
        x = sitios.setdefault(clave, {"ligando": lig["name"], "copia": lig.get("label"), "chebi": lig.get("id"),
                                      "nota": lig.get("note"), "posiciones": []})
        if a is not None:
            x["posiciones"] += list(range(a, (b if b is not None else a) + 1))
    # El mismo sitio por dos reglas (TrEMBL: PROSITE-ProRule sin etiqueta y HAMAP como "[4Fe-4S] cluster 1"): el que no
    # tiene etiqueta y cuyas posiciones están todas en uno con etiqueta del mismo ligando, fuera
    for clave, x in list(sitios.items()):
        if not x["copia"] and any(y["copia"] and y["ligando"] == x["ligando"]
                                  and set(x["posiciones"]) <= set(y["posiciones"]) for y in sitios.values()):
            del sitios[clave]
    # Los disulfuros de la cadena (Disulfide bond con sus dos Cys: los "Interchain" tienen una sola posición)
    disulfuros = []
    for f in datos.get("features") or []:
        a, b = _posicion(f.get("location") or {}, "start"), _posicion(f.get("location") or {}, "end")
        if (f.get("type") or "").lower() == "disulfide bond" and a is not None and b is not None and a != b:
            disulfuros.append([a, b])
    # Residuos catalíticos (Active site) y radicales (Modified residue: Glycine radical de las GRE)
    activos = []
    for f in datos.get("features") or []:
        tipo, desc = (f.get("type") or "").lower(), f.get("description") or ""
        a = _posicion(f.get("location") or {}, "start")
        if a is not None and (tipo == "active site" or (tipo == "modified residue" and "radical" in desc.lower())):
            activos.append({"posicion": a, "descripcion": desc or "active site"})
    cofactores, subunidad, cofactor_nota, funcion, quinonas = [], [], [], None, []
    for c in datos.get("comments") or []:
        if c.get("commentType") == "CATALYTIC ACTIVITY":  # 'a menaquinone + NADH + H(+) = a menaquinol + NAD(+)'
            reaccion = ((c.get("reaction") or {}).get("name") or "").lower()
            quinonas += [q for q in QUINONAS if q in reaccion and q not in quinonas]
        if c.get("commentType") == "COFACTOR":
            cofactores += [x.get("name") for x in c.get("cofactors") or [] if x.get("name")]
            cofactor_nota += [_sin_citas(t.get("value")) for t in (c.get("note") or {}).get("texts") or []
                              if t.get("value")]
        elif c.get("commentType") == "SUBUNIT":
            subunidad += [t.get("value") for t in c.get("texts") or [] if t.get("value")]
        elif c.get("commentType") == "FUNCTION" and funcion is None:
            texto = next((t.get("value") for t in c.get("texts") or [] if t.get("value")), None)
            funcion = re.split(r"(?<=[a-z0-9)])\. ", _sin_citas(texto))[0].rstrip(".") if texto else None
    return {"acceso": datos.get("primaryAccession"), "id": datos.get("uniProtkbId"), "nombre": nombre,
            "met_fuera": met_fuera, "sitios": list(sitios.values()), "cofactores": list(dict.fromkeys(cofactores)),
            "subunidad": subunidad, "activos": activos, "cofactor_nota": cofactor_nota, "funcion": funcion,
            "longitud": int(longitud) if longitud else None, "tramos": tramos, "secuencia": secuencia.get("value"),
            "organismo": (datos.get("organism") or {}).get("scientificName"),
            "linaje": (datos.get("organism") or {}).get("lineage") or [], "quinonas": quinonas,
            "inicios": sorted(inicios), "finales": sorted(finales), "productos": productos,
            "disulfuros": disulfuros, "membrana": membrana_uniprot(datos),
            "familia": familia_panther(datos), "estructuras": estructuras_uniprot(datos),
            "revisada": "reviewed" in (datos.get("entryType") or "").lower()
                        and "unreviewed" not in (datos.get("entryType") or "").lower()}


def resumen_ccd(ruta):
    """Lo que importa de un componente del PDB (CCD: files.rcsb.org/ligands/download/<ID>.cif): nombre, fórmula,
    carga formal (la del CCD, que suele estar con todos sus H: a pH 7 puede ser otra), SMILES y los átomos pesados
    (los que salen al enlazarse, aparte). None si no se puede leer"""
    try:
        d = leer_cif(ruta, ["_chem_comp", "_chem_comp_atom", "_pdbx_chem_comp_descriptor"])
    except OSError:
        return None
    cc = (d.get("_chem_comp") or [{}])[0]
    if not cc.get("id"):
        return None
    try:
        carga = int(cc.get("pdbx_formal_charge"))
    except (TypeError, ValueError):
        carga = None
    smiles = None
    descriptores = d.get("_pdbx_chem_comp_descriptor") or []
    for tipo, programa in (("SMILES_CANONICAL", "CACTVS"), ("SMILES_CANONICAL", "OPENEYE"), ("SMILES_CANONICAL", ""),
                           ("SMILES", "")):
        smiles = next((x.get("descriptor") for x in descriptores if (x.get("type") or "").upper() == tipo
                       and programa in (x.get("program") or "").upper() and x.get("descriptor")), None)
        if smiles:
            break
    pesados, salientes = [], []
    for a in d.get("_chem_comp_atom") or []:
        if (a.get("type_symbol") or "").upper() in ("H", "D"):
            continue
        (salientes if a.get("pdbx_leaving_atom_flag") == "Y" else pesados).append(a.get("atom_id"))
    return {"id": cc["id"].upper(), "nombre": cc.get("name"), "formula": cc.get("formula"), "carga": carga,
            "smiles": smiles, "pesados": pesados, "salientes": salientes}


def en_linea(carpeta):
    """{"uniprot": {acceso: resumen}, "ccd": {ID: resumen}, "familias": {PANTHER: [proteínas]}, "rcsb": {código:
    {cadena: segmentos}}} de lo que hay en carpeta/uniprot, carpeta/ccd y carpeta/rcsb_<código>.json"""
    res = {"uniprot": {}, "ccd": {}, "familias": {}, "rcsb": {}, "opm": leer_opms(carpeta), "identidad": None,
           "isoformas": None, "cobertura": None}
    for clave, fichero in (("identidad", FICHERO_IDENTIDAD), ("isoformas", FICHERO_ISOFORMAS),
                           ("cobertura", FICHERO_COBERTURA)):
        try:
            with open(os.path.join(carpeta or ".", fichero)) as fh:
                res[clave] = json.load(fh)
        except (OSError, ValueError):
            pass
    sub = os.path.join(carpeta or ".", CARPETA_UNIPROT)
    crudos = {}
    if os.path.isdir(sub):
        for f in sorted(os.listdir(sub)):
            if f.startswith("family_") and f.endswith(".json"):
                try:
                    with open(os.path.join(sub, f)) as fh:
                        res["familias"][f[len("family_"):-5]] = resumen_familia(json.load(fh))
                except (OSError, ValueError):
                    pass
            elif f.endswith(".json"):
                try:
                    with open(os.path.join(sub, f)) as fh:
                        crudo = json.load(fh)
                    r = resumen_uniprot(crudo)
                except (OSError, ValueError):
                    r = None
                if r:
                    res["uniprot"][r["acceso"] or f[:-5]] = r
                    crudos[r["acceso"] or f[:-5]] = crudo
    for acc, r in res["uniprot"].items():
        canonica = crudos.get(acc.split("-")[0]) if "-" in acc else None
        if canonica:  # una isoforma: dónde está y la familia, de la canónica (sus features son de otra secuencia)
            lugar = [x for x in canonica.get("comments") or [] if x.get("commentType") == "SUBCELLULAR LOCATION"]
            if lugar:
                r["membrana"] = membrana_uniprot(dict(crudos[acc], comments=lugar + [
                    x for x in crudos[acc].get("comments") or [] if x.get("commentType") != "SUBCELLULAR LOCATION"]))
            r["familia"] = r["familia"] or familia_panther(canonica)
            r["estructuras"] = r.get("estructuras") or estructuras_uniprot(canonica)
            rc = resumen_uniprot(canonica)
            if rc and rc.get("secuencia") and r.get("secuencia"):  # sitios, cofactores y subunidad de la canónica
                pos = {i + 1: j + 1 for i, j in alinear(rc["secuencia"], r["secuencia"])
                       if rc["secuencia"][i] == r["secuencia"][j]}
                r["sitios"] = r["sitios"] or [dict(st, posiciones=[pos[p] for p in st["posiciones"] if p in pos])
                                              for st in rc["sitios"]]
                r["cofactores"] = r["cofactores"] or rc["cofactores"]
                r["subunidad"] = r["subunidad"] or rc["subunidad"]
                # y sus residuos catalíticos y anclajes de lípidos (el farnesilo de la Cys186 de KRAS4A es el de la
                # Cys185 de KRAS4B), donde el residuo es el mismo
                # con al menos la mitad de los 3 de cada lado iguales y alineados (la palmitoil-Lys185 de 4A no)
                def vecindad(p):
                    return p in pos and sum(1 for k in range(-3, 4) if k and pos.get(p + k) == pos[p] + k) >= 3
                r["activos"] = r.get("activos") or [dict(x, posicion=pos[x["posicion"]]) for x in rc.get("activos") or []
                                                    if vecindad(x["posicion"])]
                r["disulfuros"] = r.get("disulfuros") or [[pos[x], pos[y]] for x, y in rc.get("disulfuros") or []
                                                          if vecindad(x) and vecindad(y)]
                if r.get("membrana") is not None and not r["membrana"].get("lipidos"):
                    r["membrana"]["lipidos"] = [dict(x, pos=pos[x["pos"]]) for x in membrana_uniprot(canonica)["lipidos"]
                                                if vecindad(x.get("pos"))]
    sub = os.path.join(carpeta or ".", CARPETA_CCD)
    if os.path.isdir(sub):
        for f in sorted(os.listdir(sub)):
            if f.lower().endswith(".cif"):
                r = resumen_ccd(os.path.join(sub, f))
                if r:
                    res["ccd"][r["id"]] = r
    if os.path.isdir(carpeta or "."):
        for f in sorted(os.listdir(carpeta or ".")):
            if f.startswith("rcsb_") and f.endswith(".json"):
                try:
                    with open(os.path.join(carpeta or ".", f)) as fh:
                        res["rcsb"][f[len("rcsb_"):-5].upper()] = segmentos_rcsb(json.load(fh))
                except (OSError, ValueError):
                    pass
    return res


# ------------------------------------------------------------------------------------------------ review.txt
def estados(por_estado, sangria=4):
    """'HIE  A:14, A:52, ...' por estado (las claves partidas debajo de las claves)"""
    lin = []
    for est, claves in por_estado:
        pre = " " * sangria + est.ljust(5)
        lin += _ajustar(", ".join(junto(k) for k in claves), pre, " " * len(pre))
    return lin


def fila_cadenas(etiqueta, cadenas, texto):
    """Una fila de Chains en la portada: etiqueta, las cadenas y el texto"""
    pre = "  " + etiqueta.ljust(10) + celda(cadenas, 6)
    return _ajustar(texto, pre, " " * (len(pre) + SIGUE))


def tramo_cadenas(cadenas, orden):
    """'A-H', 'A-E,H', 'B,C': las cadenas en el orden del fichero (tres o más seguidas, con '-')"""
    pos = sorted(orden.index(c) for c in cadenas if c in orden)

    def sigue(a, b):  # en el fichero y en el alfabeto (con A, B, D, C en el fichero, A-D se leería A, B, C, D)
        return b == a + 1 and len(orden[a]) == len(orden[b]) == 1 and ord(orden[b]) == ord(orden[a]) + 1
    partes, ini = [], 0
    for i in range(1, len(pos) + 1):
        if i == len(pos) or not sigue(pos[i - 1], pos[i]):
            seguidas = pos[ini:i]
            partes.append(f"{orden[seguidas[0]]}-{orden[seguidas[-1]]}" if len(seguidas) >= 3
                          else ",".join(orden[k] for k in seguidas))
            ini = i
    return ",".join(partes)


def con_plantilla(texto, cadena):
    """Las claves de esa cadena (A:12, A:N, A:C) con la letra cambiada por PLANTILLA: dos copias de la misma
    proteína que dicen lo mismo dan el mismo texto"""
    return re.sub(rf"(?<![A-Za-z0-9]){re.escape(cadena)}:(?=-?\d|[NC]\b)", PLANTILLA + ":", texto)


def linea_aviso(texto, n=None, nota=False, opcional=False, sangria=4):
    """'WARNING (item 3): ...' (marca !), 'note (item 7): ...' u 'optional (item 5): ...' (marca +): el texto de un
    aviso donde están sus datos, con el número de su punto en la portada"""
    ref = f" (item {n})" if n else ""
    if opcional:
        return parrafo(f"optional{ref}: {texto}", sangria, "+")
    return parrafo(f"{'note' if nota else 'WARNING'}{ref}: {texto}", sangria, " " if nota else "!")


def sitio_que_falta(x):
    """¿Es un aviso de sitio vacío (empty_site) de un metal o un cluster que importa (un modelo predicho o un cofactor:
    el aviso no es una nota)? El Zn estructural de p53 en un modelo de AlphaFold: un ! en CHECK IN, no un opcional, y
    sus residuos no hacen estados del fork. En un cristal, un sitio vacío que no es de un cofactor es una nota.
    Tampoco importa así (sigue opcional, con su motivo en el texto): un Na+ o un K+ (alcalino: no es un metal de
    sitio), un sitio que UniProt da como compartido entre las copias del oligómero (compartido: el Zn de BAK, Q16611,
    "ligand shared between dimeric partners", con dos dadores de cada copia y que inhibe: sin la otra copia lo que
    hay es apo) y un ion con menos de DADORES_SITIO residuos de la proteína en un sitio de nucleótido o sustrato que
    también está vacío (con_sustrato: el Mg2+ de un modelo de KRAS sin GTP, que lo sujeta por sus fosfatos: el metal
    sin él no es un modelo)"""
    return (x["tipo"] == "empty_site" and bool(x.get("metal")) and not x["nota"]
            and not (x.get("alcalino") or x.get("compartido") or x.get("con_sustrato")))


def oligomero_obligado(x):
    """¿Es un aviso de ensamblaje con copias por simetría (assembly_symmetry) que dan los autores? La unidad biológica
    de la entrada (el dímero de la Mpro de 6LU7): lo dice el punto de CHECK IN. Las copias que faltan, de los
    autores o no, y las del oligómero de UniProt son un ! en CHECK IN, como las que sobran"""
    return x["tipo"] == "assembly_symmetry" and bool(x.get("obligado"))


def ref_item(n):
    """' (item 4)' o ''"""
    return f" (item {n})" if n else ""


def _con_etiqueta(lineas, etiqueta, sangria):
    """La etiqueta en la primera línea de una tabla que empieza en la columna de los valores de los campos"""
    if lineas:
        lineas[0] = " " * sangria + etiqueta + lineas[0][sangria + len(etiqueta):]
    return lineas


def texto_estructuras(sg, maximo=4):
    """': in 7OFO (NMR, 183-211, in OPM), 7OFM (NMR, 183-211)' de las estructuras de la proteína que tienen un segmento
    que no está en el modelo (sg["estructuras"]), o ''"""
    xs = sg.get("estructuras") or []
    if not xs:
        return ""
    def metodo(x):
        return ", ".join(y for y in (x["metodo"], x["resolucion"] if x["resolucion"] != "-" else "") if y)
    partes = [f"{x['pdb'].upper()} ({metodo(x)}, " + ", ".join(f"{a}-{b}" for a, b in x["rangos"])
              + {True: ", in OPM", False: ", not in OPM", None: ""}[x["opm"]] + ")" for x in xs[:maximo]]
    return (". The PDB has it in " + ", ".join(partes) + (f" and {len(xs) - maximo} more" if len(xs) > maximo else "")
            + " (the range of the deposited sequence)")


def texto_topologia(t, o):
    """De qué lado queda cada dominio de una cadena con la orientación de o (validar_orientacion), para review.txt"""
    pruebas = t.get("pruebas") or []
    nombres = {"consistente": "as UniProt says", "invertida": "INVERTED with respect to UniProt",
               "mezclada": "MIXED: some parts on the side UniProt says, others not"}
    if not pruebas:
        return "not checked: UniProt does not say on which side of the membrane each part goes"
    return (nombres[t["estado"]] + ": " + ", ".join(
        f"{x['tramo']} {x['lado']} ({_EVIDENCIA_TEXTO.get(x['evidencia'], x['evidencia'])}) at z "
        f"{x['z']:+.0f} Å{'' if x['bien'] else ' (wrong side)'}" for x in pruebas[:6])
        + (" ..." if len(pruebas) > 6 else ""))


def lineas_membrana(m, codigo, avisos=()):
    """El cuerpo de la sección MEMBRANE de review.txt (sin su regla): las conclusiones primero (=>), lo que dice
    UniProt de cada proteína (dónde vive, segmentos, anclajes de lípidos, su familia), PDBTM y OPM, y el aviso.
    avisos: [(texto, número de su punto en la portada)]"""
    lin = parrafo("What the data say, to decide (membrane = no builds it in water, membrane = POPC in a bilayer)")
    nombres = {"transmembrane": "transmembrane", "peripheral": "peripheral", "lipid anchor": "lipid anchor",
               "membrane": "membrane without topology", "None": "without membrane in UniProt"}
    varias = len(m["proteinas"]) > 1
    for p in m["proteinas"]:
        lin += parrafo(f"=> {p['acceso']}: {p['conclusion']}")
        if p["zona"]:
            cual = {"OPM": "in the hydrophobic core of the membrane (OPM" + (", by alignment)" if m.get("opm") and
                                                                              m["opm"]["homologa"] else ")"),
                    "PDBTM": "in the membrane (PDBTM)"}.get(p.get("fuente_zona"), "candidate for the part in the membrane")
            lin += parrafo(f"=> {p['acceso'] + ': ' if varias else ''}{cual}: {' · '.join(p['zona'])}")
    valor = 4 + 14   # columna de los valores de los campos
    for p in m["proteinas"]:
        lin += ["", f"  UniProt {p['acceso']} (chain{'s' if len(p['cadenas']) > 1 else ''} {', '.join(p['cadenas'])})"]
        lugares = [", ".join(x for x in (l["lugar"], l["topologia"], l["lado"]) if x)
                   + f" ({_EVIDENCIA_TEXTO[l['evidencia']]})" for l in p["lugares"]]
        lin += campo("location", " · ".join(lugares) if lugares else "no subcellular location", 4, 14)
        for sg in p["segmentos"]:
            donde = ", ".join(f"{c}:{_tramos(v)}" for c, v in sg["modelo"].items())
            lin += campo(sg["tipo"], f"{sg['desde']}-{sg['hasta']}{' ' + sg['nota'] if sg['nota'] else ''} "
                                     f"({_EVIDENCIA_TEXTO[sg['evidencia']]}): "
                         + (donde + " in the model" if donde else "not in the model" + texto_estructuras(sg)), 4, 14)
        if any(not sg["modelo"] for sg in p["segmentos"] if sg["desde"] and sg["hasta"]):
            lin += campo("predicted", "a predicted model of the whole protein (AlphaFold DB "
                         f"AF-{p['acceso'].split('-')[0]}-F1, if there is one) has them, but where it puts them "
                         "relative to the rest is predicted too (its PAE between them, not only its pLDDT). makep "
                         "checks it against OPM before placing a bilayer", 4, 14)
        if p["lipidos"]:
            filas = []
            for x in p["lipidos"]:
                donde = ", ".join(f"{c}:{_tramos(v)}" for c, v in x["modelo"].items())
                filas.append([f"{x['nota']} at {x['pos']}", donde + " in the model" if donde else "not in the model"])
            lin += _con_etiqueta(tabla(filas, valor), "lipid anchor", 4)
        f = p["familia"]
        if f["id"]:
            tipos = ", ".join(f"{n} {nombres.get(t, t)}" + ("" if t == "None" else f" ({k} known)" if k else " (predicted)")
                              for t, (n, k) in sorted(f["tipos"].items(), key=lambda x: -x[1][0]))
            lin += campo("family", f"reviewed proteins of the same family in UniProt (PANTHER {f['id']}, other species): "
                         + ((f"{f['total']}{'' if f['completa'] else '+'}: {tipos}" if f["total"] else "none")
                            if f.get("bajada", True) else "not downloaded (no network in the portal?)" if f["pedida"]
                            else "not fetched: the portal fetches it only when UniProt places the protein in a "
                                 "membrane"), 4, 14)
            lin += tabla([[x["acceso"], x["organismo"], x["tipo"] + (f", {x['lado'].lower()}" if x["lado"] else "")
                           + (f", PDB {' '.join(x['pdb'])}" if x["pdb"] else "")] for x in f["conocidas"]], valor)
    campos = []
    for c, v in m["sin_uniprot"].items():
        campos.append((f"chain {c}", f"no UniProt: PDBTM membrane segments {', '.join(f'{a}-{b}' for a, b in v)}"))
    if m["pdbtm"] and not any(p["pdbtm"] for p in m["proteinas"]) and not m["sin_uniprot"]:
        campos.append(("PDBTM", f"no transmembrane segments in {codigo}"))
    elif m["pdbtm"]:
        con = [f"{p['acceso']} " + ", ".join(f"{c}:{', '.join(f'{a}-{b}' for a, b in v)}" for c, v in p["pdbtm"].items())
               for p in m["proteinas"] if p["pdbtm"]]
        if con:
            campos.append(("PDBTM", f"membrane segments in {codigo}: " + " · ".join(con)))
    o = m.get("opm")
    if o:
        h = o["homologa"]
        campos.append(("OPM", f"{o['pdbid'].upper()}: {o['nombre'] or '?'} (" + texto_homologa(h) + ") · "
                       + {"transmembrane": "transmembrane", "peripheral": "monotopic (peripheral)"}.get(o["tipo"], "?")
                       + f" · {o['detalle']}" + ("" if o["mitad"] else " (no oriented coordinates)")))
    elif m.get("opm_buscadas"):
        campos.append(("OPM", f"none of {', '.join(x.upper() for x in m['opm_buscadas'])} (this structure and the "
                              "same family) is in OPM"))
    else:
        campos.append(("OPM", "Depth and tilt in the membrane: OPM (opm.phar.umich.edu), if it has this structure or "
                              "one of the same family (the portal looks for them in the review)"))
    if o and o.get("orientacion"):
        x = o["orientacion"]
        dentro = " · ".join(f"{c}:{_tramos(v)}" for c, v in sorted(x["dentro"].items()))
        texto = (f"like OPM {o['pdbid'].upper()} (RMSD {x['rmsd']:g} Å over {x['pares']} CA, chains "
                 + ", ".join(f"{a}->{b}" for a, b in x["cadenas"].items()) + f"): {FICHERO_POSICION} shows it "
                 "with the membrane planes (DUM)" + (f". There, in the core: {dentro}" if dentro else
                                                     ". There, nothing is in the core"))
        if o.get("estado") == "dudosa":
            texto = ("only a candidate, not accepted (makep system build does not place a bilayer with it): "
                     + ". ".join(o["motivos"]) + ". " + texto[0].upper() + texto[1:])
        campos.append(("oriented", texto))
    elif o and o.get("sin_orientar"):
        x = o["sin_orientar"]
        campos.append(("oriented", f"no: the model does not superpose on OPM {o['pdbid'].upper()} (RMSD {x['rmsd']:g} Å "
                       f"over {x['pares']} CA, more than {rmsd_maximo(x['pares']):g} Å), so there is no "
                       f"{FICHERO_POSICION} and no "
                       "bilayer can be placed"))
    elif o and o.get("motivos"):
        campos.append(("oriented", f"no, with OPM {o['pdbid'].upper()}: " + ". ".join(o["motivos"])
                       + f". So there is no {FICHERO_POSICION} and no bilayer can be placed"))
    validada = bool(o and o.get("topologia"))  # la orientación se calculó y se miró (aceptada, dudosa o rechazada)
    for c, t in sorted((o or {}).get("topologia", {}).items()):
        campos.append((f"sides {c}", texto_topologia(t, o)))
    top = (o or {}).get("opm_topologia") or {}
    if validada and top.get("n"):
        campos.append(("OPM sides", f"{o['pdbid'].upper()} puts the N-terminus of "
                       + (f"its chain {top['subunidad']}" if top["subunidad"] else "its first chain")
                       + f" on the {top['n']} side ({top['lado']}). In its coordinates z < 0 is the "
                       f"{top['dentro'] or 'in side'} and z > 0 the {top['fuera'] or 'out side'}"))
    for x in (o or {}).get("avisos") or []:
        campos.append(("check", x))
    otras = ((m.get("orientacion") or {}).get("candidatas") or [])[1:]
    if otras:
        campos.append(("also", "OPM entries also evaluated: " + " · ".join(
            f"{x['pdbid'].upper()} ({texto_homologa(x['homologa'])}): {ESTADOS[x['estado']]}"
            + (f", {x['motivos'][0]}" if x["motivos"] else "") for x in otras)))
    lin += ["", "  PDBTM and OPM"]
    for etiqueta, texto in campos:
        lin += campo(etiqueta, texto, 4, 14)
    for texto, n in avisos:
        lin += linea_aviso(texto, n)
    return lin


# residuos: lo que pueden diferir los extremos de un modelo de los de una cadena o un péptido de UniProt para que
# sea ese producto (una Met inicial, un residuo de más o de menos en la construcción)
PRODUCTO_HOLGURA = 2


def producto_de(info, u0, u1):
    """La cadena o el péptido de UniProt que es el modelo (sus extremos a PRODUCTO_HOLGURA de los del modelo), si no es
    la cadena principal (la más larga): el péptido Abeta42 (672-713) de APP en 1IYT, la cadena A de la insulina. None
    si es la proteína entera o un trozo"""
    if u0 is None or u1 is None:
        return None
    cerca = [x for x in _procesados(info) if abs(x["desde"] - u0) <= PRODUCTO_HOLGURA
             and abs(x["hasta"] - u1) <= PRODUCTO_HOLGURA]
    return min(cerca, key=lambda x: (abs(x["desde"] - u0) + abs(x["hasta"] - u1), x["desde"]), default=None)


def _procesados(info):
    """Las cadenas y péptidos de UniProt con nombre que no son la cadena principal (la más larga, la proteína)"""
    productos = (info or {}).get("productos") or []
    principal = max((x for x in productos if x["tipo"] == "chain"), key=lambda x: x["hasta"] - x["desde"],
                    default=None)
    return [x for x in productos if x.get("nombre") and not (
        principal and (x["desde"], x["hasta"]) == (principal["desde"], principal["hasta"]))]


def texto_producto(x):
    """'the chain Amyloid-beta protein 42 (672-713)'"""
    return f"the {x['tipo']} {x['nombre']} ({x['desde']}-{x['hasta']})"


def texto_productos(lista):
    """'the chain C99 (672-770)' o 'the chains C99 (672-770), Amyloid-beta protein 42 (672-713) and ...' (hasta 3)"""
    if len(lista) == 1:
        return texto_producto(lista[0])
    tipos = {x["tipo"] for x in lista}
    partes = [f"{x['nombre']} ({x['desde']}-{x['hasta']})" for x in lista[:3]]
    texto = ", ".join(partes[:-1]) + " and " + partes[-1] + (" ..." if len(lista) > 3 else "")
    return f"the {tipos.pop() + 's' if len(tipos) == 1 else 'chains and peptides'} {texto}"


PEPTIDO_MAX = 30   # residuos de una cadena con DBREF a la propia entrada hasta los que es un péptido (caps)


def _extremo(cadena, lado, r, u, ref, faltan_proteina, uniprot, producto=None):
    """¿Es artificial el extremo N o C de una cadena (sin las colas)? {"artificial": True/False/None (no se sabe),
    "motivo", "clave", "uniprot": número de UniProt del residuo}. Artificial: el constructo sigue y no se ve, o
    UniProt dice que la proteína sigue. Natural: UniProt empieza / acaba ahí (o, sin UniProt, empieza en el 1 o 2), y
    si es el de una cadena o un péptido de UniProt, se dice cuál (el producto de la cadena, si es uno de ellos)"""
    e = {"artificial": None, "motivo": "", "clave": r["clave"], "uniprot": u}
    if u is None:
        return e
    if faltan_proteina:
        e["artificial"] = True
        e["motivo"] = (f"{plural(faltan_proteina, 'residue')} of the protein {'before' if lado == 'N' else 'after'} "
                       f"{r['clave']} {'is' if faltan_proteina == 1 else 'are'} in the construct but not in the model")
        return e
    info = uniprot.get(ref["acceso"]) if ref else None
    if info:
        naturales = info["inicios"] if lado == "N" else info["finales"]
        base = _base(ref)
        if u in naturales:
            e["artificial"] = False
            verbo = "starts" if lado == "N" else "ends"
            suyos = [x for x in _procesados(info) if (x["desde"] if lado == "N" else x["hasta"]) == u]
            # el de la proteína entera (su cadena principal, tras el péptido señal o la Met inicial, o su final) antes
            # que el de una de las que salen al procesarla, salvo que el modelo sea una de ellas
            cadenas = [x for x in info.get("productos") or [] if x["tipo"] == "chain"]
            principal = max(cadenas, key=lambda x: x["hasta"] - x["desde"], default=None)
            de_la_proteina = (u in (1, info.get("longitud"))
                              or (principal and u == (principal["desde"] if lado == "N" else principal["hasta"]))
                              or any(b is not None and b + 1 == u for t in ("signal", "signal peptide",
                                                                             "transit peptide", "initiator methionine")
                                     for _, b in (info.get("tramos") or {}).get(t, [])))
            if producto in suyos:
                e["motivo"] = f"in {base} {ref['acceso']} {texto_producto(producto)} {verbo} at {u}"
            elif suyos and not de_la_proteina:
                e["motivo"] = (f"in {base} {ref['acceso']} {texto_productos(suyos)} "
                               f"{verbo[:-1] if len(suyos) > 1 else verbo} at {u}")
            else:
                e["motivo"] = f"in {base} {ref['acceso']} the protein {verbo} at {u}"
            if lado == "N" and u == 2 and info.get("met_fuera"):
                e["motivo"] += " (the initiator Met is removed when the next residue is small)"
        else:
            e["artificial"] = True
            if lado == "N":
                cerca = max([x for x in naturales if x < u], default=1)
                e["motivo"] = (f"{r['clave']} is residue {u} of {base} {ref['acceso']} and the protein starts at "
                               f"{cerca}")
            else:
                cerca = min([x for x in naturales if x > u], default=info["longitud"])
                e["motivo"] = f"{r['clave']} is residue {u} of {base} {ref['acceso']} and the protein goes on to {cerca}"
        return e
    if lado == "N" and u <= 2 and _base(ref) != "PDB":  # un DBREF a la propia entrada no es la numeración de nada
        e["artificial"] = False
        e["motivo"] = f"starts at residue {u} of UniProt (the initiator Met is often removed)"
    return e


def _lista_corta(xs, n=3):
    """'9F3W, 9F3X, 9F3Y' / '9F3W, 9F3X, 9F3Y and 2 more'"""
    xs = list(xs)
    return ", ".join(xs[:n]) + (f" and {len(xs) - n} more" if len(xs) > n else "")


def texto_de_mas(x):
    """'336 more residues before' / '12 more residues after' / '3 more residues before and 12 after'"""
    antes, despues = x.get("antes") or 0, x.get("despues") or 0
    return " and ".join(([f"{antes} more residues before"] if antes > 0 else [])
                        + ([f"{despues} {'after' if antes > 0 else 'more residues after'}"] if despues > 0 else []))


def texto_mas_larga(x, base="UniProt"):
    """Lo que dice SOURCE de la UniProt más larga de una cadena (res["mas_larga"][c])"""
    texto = (f"UniProt {x['acceso']} ({x.get('nombre') or '?'}, {x.get('longitud') or '?'} residues) has the same "
             f"sequence, with {texto_de_mas(x)} {base} {x['de']}"
             + (f" ({x['de']} starts at its Met{x['inicio']}: another start of the same gene)" if x.get("met") else "")
             + f". It is the protein in {_lista_corta(x['entradas'])}")
    if x.get("extremos"):
        texto += (f". The {' and '.join({'N': 'N-terminal', 'C': 'C-terminal'}[k] for k in x['extremos'])} "
                  f"end{'s' if len(x['extremos']) > 1 else ''} of the chain {'are' if len(x['extremos']) > 1 else 'is'}"
                  f" taken from it")
    return texto


def _mas_larga_cadena(c, rs, primero, ultimo, faltan_n, faltan_c, info, uniprot):
    """La UniProt más larga de la misma proteína de una cadena (mas_largas, bajada por el portal) con la que el modelo
    alinea sin ninguna diferencia: {"acceso", "entradas", "ref", "N": número, "C": número, "extremos": {"N", "C"}
    como _extremo con ella}, o None"""
    for x in mas_largas(info or {}):
        v = uniprot.get(x["acceso"])
        if not v or not v.get("secuencia"):
            continue
        refs, difs = referencias_por_secuencia(c, rs, x["acceso"], v.get("id"), v["secuencia"])
        if not refs or any(d["tipo"] in ("SEQUENCE DIFFERENCE", "INSERTION") for d in difs):
            continue
        ref = refs[0]
        n, m = ref["mapa"].get(primero["clave"]), ref["mapa"].get(ultimo["clave"])
        if n is None or m is None:
            continue
        return dict(x, ref=ref, N=n, C=m, extremos={"N": _extremo(c, "N", primero, n, ref, faltan_n, uniprot),
                                                    "C": _extremo(c, "C", ultimo, m, ref, faltan_c, uniprot)})
    return None


def _base(ref):
    """'UniProt', 'UniParc' (una cadena identificada por su secuencia que solo está en UniParc) o 'PDB' (un DBREF a la
    propia entrada del PDB: antes salía 'UniProt', 3CB8 B y 1H8D)"""
    base = (ref or {}).get("base")
    return BASE_UNIPARC if base == BASE_UNIPARC else "PDB" if base == "PDB" else "UniProt"


_NOMBRE_TRAMO = {"signal": "signal peptide", "initiator methionine": "initiator Met"}
# Dónde va el texto entero de cada aviso de la fuente en review.txt: SOURCE pone los suyos en su sitio (la entrada,
# cada cadena, los sitios, el oligómero) y los de tipo desconocido en Notes; estos van en otra sección
TIPOS_ENTRADA = ("domain_swap", "predicted", "disordered_ends", "low_resolution", "nmr", "nmr_spread", "nmr_sample",
                 "nmr_conditions", "crystal_ph",
                 "assembly_authors", "assembly_subset", "assembly_symmetry", "assembly_other")
TIPOS_SOURCE = set(TIPOS_ENTRADA) | {"mutation", "tag", "fusion", "empty_site", "oligomer", "ends_unknown"}
TIPOS_OTRA_SECCION = {"ligand_incomplete": "HETATM", "ligand_covalent": "HETATM", "ligand_names": "HETATM",
                      "ligand_stereo": "HETATM", "ligand_other": "HETATM", "membrane": "MEMBRANE",
                      "lipids_no_membrane": "HETATM",
                      "disulfide_metal": "DISULFIDES", "disulfide_far": "DISULFIDES", "disulfide_symmetry": "DISULFIDES",
                      "disulfide_shared": "DISULFIDES",
                      "homolog_site": "HOMOLOGS", "quinone_site": "HOMOLOGS"}
# Los de SOURCE sin un sitio propio en ella: su texto entero va en sus Notes (ends_unknown también tiene su línea en
# la cadena). Antes no estaban registrados y caían ahí por defecto, así que una errata en un tipo no se veía
TIPOS_NOTAS = {"no_backbone", "protonation_model", "residue_names", "nucleic_acid", "papers", "lines_skipped",
               "microheterogeneity", "dbref_shift", "isoform", "ligand_overlap",
               "longer_uniprot", "more_complete", "uniprot_tie",
               "crystallization_ions", "ends_unknown"}
# Todos los tipos de aviso con su sección de review.txt: avisar no acepta otro (unit.py mira que cada tipo de avisar,
# de textos y de por_tipo.get en prog_jobs/ esté aquí, y que cada uno de aquí se produzca)
TIPOS_AVISO = dict({t: "SOURCE" for t in TIPOS_SOURCE | TIPOS_NOTAS}, **TIPOS_OTRA_SECCION)


def seccion_de_aviso(tipo):
    """La sección de review.txt donde está el texto entero de un aviso (por su tipo; uno de un review.json de antes
    que ya no está registrado, SOURCE)"""
    return TIPOS_AVISO.get(tipo, "SOURCE")


def titulo_entrada(fuente):
    """El título de la entrada (None si no hay o es el de SWISS-MODEL, que no dice nada)"""
    titulo = fuente.get("titulo")
    if fuente.get("modelo") and titulo and ("TARGET_SEQUENCE" in titulo
                                            or titulo.upper().startswith("SWISS-MODEL SERVER")):
        return None
    return titulo


def datos_metodo(fuente):
    """['X-ray diffraction', '2.3 Å', 'R-free 0.209', 'crystallized at pH 8.5'] (lo que haya)"""
    datos = []
    if fuente.get("metodo") and not (fuente.get("modelo") and fuente["metodo"].upper().startswith("THEORETICAL MODEL")):
        datos.append(re.sub(r"\bnmr\b", "NMR", fuente["metodo"].capitalize()))
    if fuente.get("resolucion"):
        datos.append(f"{fuente['resolucion']:g} Å")
    if fuente.get("r_free"):
        datos.append(f"R-free {fuente['r_free']:g}")
    if fuente.get("ph_cristal") is not None:
        datos.append(f"crystallized at pH {fuente['ph_cristal']:g}")
    datos += datos_nmr(fuente.get("nmr"))
    return datos


def datos_nmr(nmr):
    """['300 K', 'pH 6.5', 'in 80 % hexafluoroisopropanol (HFIP)', '10 models (model 6 used)'] de una estructura de
    RMN (analizar: res["nmr"])"""
    if not nmr:
        return []
    datos = []
    if nmr.get("temperatura") is not None:
        datos.append(f"{nmr['temperatura']:g} K")
    if nmr.get("ph") is not None:
        datos.append(f"pH {nmr['ph']:g}")
    muestra = texto_muestra_nmr({"cosolventes": nmr.get("cosolventes") or [], "mimeticos": nmr.get("mimeticos") or []})
    if muestra:
        datos.append(f"in {muestra}")
    cj = nmr.get("conjunto")
    if cj:
        datos.append(f"{cj['modelos']} models (model {cj['usado']} used)")
    return datos


def texto_ensamblaje(e):
    """'biological assembly 1: monomeric (authors and PISA), chains A: the file is the assembly'"""
    return (f"biological assembly {e['id']}: {e.get('oligomero') or '?'} ({e['quien']}), "
            f"chains {', '.join(e['cadenas']) or 'none of the file'}"
            + (f" (+{e['movidas']} {'copy' if e['movidas'] == 1 else 'copies'} made with crystal symmetry)"
               if e.get("movidas") else "")
            + (f", {', '.join(e['fuera_fichero'])} not in the file" if e.get("fuera_fichero") else "")
            + (f" ({', '.join(e['trasplante'])} made with --transplant from its crystal symmetry)"
               if e.get("trasplante") else "")
            + (": the file is the assembly" if e.get("es_el_fichero") else ""))


def tipo_modelo(m):
    """'homology' o 'predicted'"""
    return "homology" if m["plantillas"] and m["escala"] != "plddt" else "predicted"


def campos_modelo(m):
    """[(etiqueta, texto)] de un modelo predicho o por homología en SOURCE: programa, plantillas y confianza"""
    if not m:
        return []
    texto = f"{tipo_modelo(m)} model: {m['programa'] or 'program unknown'}" + (f" {m['version']}" if m.get("version")
                                                                               else "")
    if m["calidad"]:
        texto += " (" + ", ".join(f"{k} {v:g}" for k, v in m["calidad"].items() if v is not None) + ")"
    if m["de"] == "b-factors":
        texto += (", recognised by its B-factors (one value per residue, 0-100, like the pLDDT of AlphaFold, "
                  "ColabFold or ESMFold)")
    res = [("model", texto + ". No experimental structure: no crystal waters or ions, and its ligands are only the "
                             "ones the program put")]
    for t in m["plantillas"][:3]:
        res.append(("template", (t["pdb"] or "(no PDB code)") + (f" {t['cadena']}" if t.get("cadena") else "")
                    + "".join(f", {x}" for x in (_metodo_corto(t.get("metodo")),
                                                 f"{t['identidad']:g}% identity" if t.get("identidad") else None,
                                                 t.get("oligomero"),
                                                 "ligands " + " ".join(t["ligandos"]) if t.get("ligandos") else None)
                              if x)))
    if len(m["plantillas"]) > 3:
        res.append(("", f"and {len(m['plantillas']) - 3} more templates"))
    if not m["escala"]:
        res.append(("confidence", "its B-factor column is not a confidence score: no confidence per residue"))
        return res
    plddt = m["escala"] == "plddt"
    res.append(("pLDDT" if plddt else "quality", ("" if plddt else "local quality (QMEANDisCo x 100) ")
                + "per residue (B-factor column), mean: " + ", ".join(f"{c} {v:g}" for c, v in m["media"].items())))
    bajo = PLDDT_BAJO if plddt else QMEAN_BAJO
    res.append((f"below {bajo}", "backbone not reliable: "
                + (f"{tramos_claves(m['baja'], 15)} ({plural(len(m['baja']), 'residue')})" if m["baja"] else "none")))
    if plddt:
        res.append((f"below {PLDDT_DESORDEN}", "disordered in the prediction: "
                    + (f"{tramos_claves(m['desordenados'], 15)} ({plural(len(m['desordenados']), 'residue')})"
                       if m["desordenados"] else "none")))
    return res


def texto_identidad(info, uniprot):
    """Lo que es una cadena identificada por su secuencia: 'UniProt X, nombre (organismo): the same sequence ...'"""
    u = uniprot.get(info.get("uniprot")) if info.get("uniprot") else None
    parcial = info.get("uniparc") or {}
    hits = info.get("rcsb") or []
    if info.get("uniprot"):
        del_rcsb = info.get("canonica") or info["uniprot"]
        if info.get("como") == A_MANO:
            como = "chosen with --uniprot"
        elif info.get("como") == "uniparc":
            como = "the same sequence (UniParc " + parcial.get("upi", "?") + ")"
        elif info.get("como") == "peptidos":  # en UniProtKB por sus péptidos
            p, b = info["peptidos"]["mejor"], info["peptidos"]
            sin = b.get("sin_respuesta") or 0
            como = (f"{p['identidad'] * 100:.0f}% identity, found in UniProtKB by its peptides (UniProt peptide "
                    f"search: it has {p['peptidos']} of the {b['buscados']} searched"
                    + (f", {sin} without an answer" if sin else "") + ")")
            if p.get("diferentes"):
                n = round(p["cobertura"] * len(info.get("secuencia") or ""))
                como += (f". {plural(p['diferentes'], 'different residue')} in {plural(n, 'residue')}: a mutant of it, or "
                         "the same protein of a close species or strain")
            if parcial.get("upi"):
                como += f". The exact sequence is only in UniParc {parcial['upi']}"
        else:  # la más idéntica de las de esa UniProt (la que la eligió)
            h = max((h for h in hits if del_rcsb in (h.get("uniprot") or [])),
                    key=lambda h: (h["identidad"], cobertura(h)), default=None)
            como = f"{h['identidad'] * 100:.0f}% identity with {nombre_entidad(h)}" if h else "by its sequence"
            if h and h.get("diferentes"):
                como += (f" ({plural(h['diferentes'], 'different residue')} in {plural(h['q_fin'] - h['q_ini'] + 1, 'residue')}"
                         ": a mutant of either, or the same protein of a close species or strain)")
        if info.get("canonica"):
            como += f" (of the isoforms of {info['canonica']}, the closest to the model)"
        emp = empate_uniprot(info)
        if emp:
            te = texto_empate(emp, a_mano=info.get("como") == A_MANO)
            como += f". {te[0].upper()}{te[1:]}"
        texto = (f"UniProt {info['uniprot']}" + (f", {u['nombre']}" if u and u.get("nombre") else "")
                 + (f" ({u['organismo']})" if u and u.get("organismo") else "") + f": {como}")
    elif parcial:
        bases = parcial.get("bases") or {}
        de = ", ".join(f"{b} {ids[0]}" + (f" and {len(ids) - 1} more" if len(ids) > 1 else "")
                       for b, ids in list(bases.items())[:3])
        retirados = parcial.get("retirados") or []
        texto = (f"not in UniProtKB. The same sequence is in UniParc {parcial.get('upi')} ("
                 + (" / ".join(parcial.get("nombres") or []) or "no name")
                 + (f", {_especies(parcial['organismos'])}" if parcial.get("organismos") else "") + ")"
                 + (f", from {de}" if de else "")
                 + (f". Its UniProtKB entries are no longer there ({', '.join(retirados[:3])}"
                    f"{' ...' if len(retirados) > 3 else ''})" if retirados else
                    "" if bases else ", from other databases (never in UniProtKB)"))
    else:
        texto = "not found with this exact sequence"
    if (info.get("peptidos") or {}).get("error") and not info.get("uniprot"):
        texto += (f". Its peptides could not be searched in UniProtKB ({info['peptidos']['error']}): the next review "
                  "tries again")
    p = (info.get("peptidos") or {}).get("mejor")
    if p and not info.get("uniprot"):  # por debajo de MISMA_PROTEINA: otra proteína, la más parecida con sus péptidos
        texto += (f". Closest in UniProtKB by its peptides: {p['acceso']}"
                  + (f", {p['nombre']}" if p.get("nombre") else "")
                  + (f" ({p['organismo']})" if p.get("organismo") else "")
                  + f", {p['identidad'] * 100:.0f}% identity over {p['cobertura'] * 100:.0f}% of the chain")
    if info.get("igual_que"):
        texto += f" (same sequence as {info['igual_que']})"
    return texto


def campos_estructuras(info):
    """[(etiqueta, texto)]: las estructuras de la misma proteína del RCSB (con su oligómero y sus ligandos) y, si no
    se sabe qué proteína es, las más parecidas"""
    res, hits = [], info.get("rcsb") or []
    vistas, mismas = set(), []  # una vez por entrada (8T71_1 y 8T71_2 son la misma estructura)
    for h in sorted(hits, key=lambda h: -h["identidad"]):
        if misma_proteina(h, info) and (h.get("entrada") or h["entidad"]) not in vistas:
            vistas.add(h.get("entrada") or h["entidad"])
            mismas.append(h)
    if mismas:
        total = max(mas_en_grupos(info), len(mismas))
        res.append(("in the PDB", "same protein: " + ", ".join(
            f"{nombre_entidad(h)} {h['identidad'] * 100:.0f}%" + (f" with {' '.join(sorted(h['ligandos'])[:4])}"
                                                                   if h.get("ligandos") else "")
            for h in mismas[:5]) + (f" and {total - 5} more" if total > 5 else "")))
    parecidas = mas_parecidas(info)
    if parecidas and not info.get("uniprot"):
        res.append(("closest", ", ".join(
            f"{nombre_entidad(h)} {h['identidad'] * 100:.0f}% over {(h['q_fin'] or 0) - (h['q_ini'] or 0) + 1}"
            f" residues" + (f" ({h['descripcion']}" + (f", {h['organismo']}" if h.get("organismo") else "") + ")"
                            if h.get("descripcion") else "") for h in parecidas)))
    if not hits and info.get("buscada"):
        res.append(("closest", "nothing similar in the RCSB (structures and AlphaFold DB, >= 30% identity)"))
    return res


def _texto_referencia(d):
    """'UNP P01116 (RASK_HUMAN) 2-188. Model: 2-180 (same numbering as UniProt). Construct not in the model: ...'"""
    partes = []
    for r in d["referencias"]:
        partes.append(f"{r['base'] or 'ref'} {r['acceso']}" + (f" ({r['id']})" if r["id"] and r["id"] != r["acceso"]
                                                              else "")
                      + (f" {r['ref'][0]}-{r['ref'][1]}" if r["ref"][0] is not None else ""))
    texto = ", ".join(partes) if partes else "no reference (DBREF)"
    if d["uniprot"][0] is not None:
        base = _base(d["referencias"][0] if d["referencias"] else None)
        texto += f". Model: {d['uniprot'][0]}-{d['uniprot'][1]}"
        if d.get("desfase"):
            texto += f" ({base} number = PDB number {'+' if d['desfase'] > 0 else '-'} {abs(d['desfase'])})"
        elif d.get("otra_numeracion"):
            texto += f" (the PDB numbering is not {base}'s: insertions and skipped numbers, see sequence.fasta)"
        elif d.get("desfase") == 0:
            texto += f" (same numbering as {base})"
    if d["sin_modelo_n"] or d["sin_modelo_c"]:
        texto += ". Construct not in the model: " + ", ".join(
            f"{plural(k, 'residue')} at the {lado}" for k, lado in ((d["sin_modelo_n"], "N-terminus"),
                                                                (d["sin_modelo_c"], "C-terminus")) if k)
    return texto


def _bloque_cadena(fuente, c, vistos, estructuras_de, info_por_tipo, numero_de, caps=None, construidas=None):
    """Los campos [(etiqueta, texto)] y los avisos [(texto, número, nota)] de una cadena en SOURCE. vistos: las
    proteínas ya dichas {acceso: cadena}; estructuras_de: {estructuras: cadena} (las copias dicen 'as chain B')"""
    campos, avisos = [], []
    d = fuente["cadenas"][c]
    ident = fuente.get("identificacion") or {}
    uniprot = fuente.get("uniprot") or {}
    por_secuencia = fuente.get("por_secuencia", not fuente.get("hay_cabecera", True) and ident)
    if por_secuencia and c in ident:
        campos.append(("identity", texto_identidad(ident[c], uniprot)))
    if d["referencias"] or not (ident or not fuente.get("hay_cabecera", True)):
        campos.append(("reference", _texto_referencia(d)))
    for r in d["referencias"]:
        info = uniprot.get(r["acceso"])
        if not info:
            continue
        if r["acceso"] in vistos:
            campos.append(("protein", f"{_base(r)} {r['acceso']}, as chain {vistos[r['acceso']]}"))
            continue
        vistos[r["acceso"]] = c
        tramos = [f"{_NOMBRE_TRAMO.get(t, t)} " + (f"{a}" if a == b else f"{a if a is not None else '?'}-"
                                                      f"{b if b is not None else '?'}")
                  for t, lista in info["tramos"].items() for a, b in lista]
        campos.append(("protein", f"{_base(r)} {r['acceso']}: {info['nombre'] or '?'}, {info['longitud'] or '?'} "
                                  "residues" + (f" ({', '.join(tramos)})" if tramos else "")))
        producto = (fuente.get("productos") or {}).get(c)
        if producto and producto["acceso"] == r["acceso"]:
            campos.append(("product", f"the model is {texto_producto(producto)}, made from {r['acceso']} by "
                                      f"processing: what UniProt says of the rest of {r['acceso']} is about the "
                                      "precursor"))
    larga = (fuente.get("mas_larga") or {}).get(c)
    if larga:
        campos.append(("longer", texto_mas_larga(larga, larga.get("base_de", "UniProt"))))
    for lado in ("N", "C"):
        e = (fuente.get("extremos") or {}).get(c, {}).get(lado)
        if e and e["artificial"] is not None:
            if not e["artificial"]:
                que = "is an end of the protein: "
            elif caps is None:  # sin lo que se monta (el análisis de la fuente): la propuesta
                que = f"is not an end of the protein: cap proposed{ref_item(numero_de.get('caps:ends'))}. "
            else:
                # lo que se monta en el lado de ese residuo, de la vista (sistema_job.caps_de_textos): el suyo si es un
                # corte (el extremo de la cadena o un lado de un hueco) o si remove lo quita, dónde va el cap; si no, el
                # del extremo de su cadena
                que = caps.get((e["clave"], lado)) or caps.get(f"{c}:{lado}")
                if not que or (construidas is not None and c not in construidas):
                    que = "is not an end of the protein, but no cap: its chain is not built. "
            campos.append((f"end {c}:{lado}", f"{e['clave']} {que}{e['motivo']}"))
    for a in fuente.get("activos") or []:
        if a["cadena"] == c:
            campos.append(("catalytic", ", ".join(
                f"{x['resn']} {x['clave'].split(':', 1)[1]} ({x['descripcion'].lower()}"
                + ("" if x["conservado"] else f", not conserved: {x['posicion']} in {a['acceso']}") + ")"
                for x in a["residuos"]) + f", from {'homolog' if a['homologa'] else 'UniProt'} {a['acceso']}"))
    if c in ident:
        estr = tuple(campos_estructuras(ident[c]))
        if estr and estr in estructuras_de:
            campos.append(("in the PDB", f"same structures as {estructuras_de[estr]}"))
        else:
            estructuras_de.setdefault(estr, c)
            campos += list(estr)
    for h in fuente.get("homologas") or []:
        if h["cadena"] != c:
            continue
        campos.append(("homolog", f"no annotated UniProt entry. Closest reviewed one: {h['acceso']}, "
                                  f"{h['nombre'] or '?'} ({h['organismo'] or '?'}), {h['identidad'] * 100:.0f}% "
                                  "identity. Its annotations, mapped onto the model by the alignment:"))
        if h["funcion"]:
            campos.append(("function", h["funcion"]))
        if h["cofactores"] or h["nota"]:
            campos.append(("cofactors", ", ".join(h["cofactores"]) + (". " if h["cofactores"] and h["nota"] else "")
                           + " ".join(h["nota"])))
    for x in info_por_tipo.get("mutation", []):
        if x.get("cadena") == c:
            avisos.append((x["texto"], numero_de.get(x["texto"]), x["nota"]))
    for x in info_por_tipo.get("tag", []) + info_por_tipo.get("fusion", []):
        if (x.get("cadenas") or [None])[0] == c:
            avisos.append((x["texto"], numero_de.get(x["texto"]), x["nota"]))
    return campos, avisos


def nombre_sitio(x, frase=False):
    """El ligando de un sitio de UniProt, con los otros que se unen ahí y el número del sitio en UniProt (no cuántos
    hay): 'Cu(2+) or Zn(2+) (site 2)', '[4Fe-4S] cluster (site 1)'. frase: para ir detrás de 'the' ('the [4Fe-4S]
    cluster site 1', 'the S-adenosyl-L-methionine site')"""
    nombre = " or ".join([x["ligando"]] + list(x.get("tambien") or []))
    if frase:
        return nombre + (f" site {x['copia']}" if x.get("copia") else " site")
    return nombre + (f" (site {x['copia']})" if x.get("copia") else "")


def lineas_sitios(sitios, info_por_tipo, numero_de, modelo=None):
    """Los sitios de unión de UniProt (o de la homóloga) en SOURCE: lo que hay en cada uno o EMPTY, y debajo de un
    sitio vacío su línea de 'optional' (lo que se podría añadir). Las copias de la misma proteína, en una línea"""
    if not sitios:
        return []
    lin = ["", f"  Binding sites in UniProt (a ligand or ion within {CORTE_SITIO:g} Å of the site residues occupies "
               "it, an analogue too)"]
    nombre_confianza = "pLDDT" if (modelo or {}).get("escala") == "plddt" else "local quality"
    vacios = info_por_tipo.get("empty_site", [])
    grupos = {}
    for x in sitios:
        if x["ocupantes"]:
            hay = ", ".join(f"{o['resn']} {o['clave']}" for o in x["ocupantes"][:3])
        else:
            hay = "EMPTY" + (f" (only {', '.join(x['aditivos'])}, additives)" if x["aditivos"] else "")
        sin_cadena = [k.split(":", 1)[1] for k in x["residuos"]]
        texto = (nombre_sitio(x) + (" (cofactor)" if x["cofactor"] else "")
                 + (f" [from {x['acceso']}: {x['conservados']}/{len(x['residuos']) + x['fuera']} conserved]"
                    if x.get("homologa") else ""))
        resto = ((f" · {nombre_confianza} of the site {x['confianza']:g}" if x.get("confianza") is not None else "")
                 + (f" · {plural(x['fuera'], 'residue')} of the site not in the model" if x["fuera"] else ""))
        clave = (texto, tuple(sin_cadena), "EMPTY" if not x["ocupantes"] else tuple(
            o["resn"] for o in x["ocupantes"][:3]), resto)
        grupos.setdefault(clave, []).append((x, hay))
    dichos = set()
    for (texto, _, _, resto), cs in grupos.items():
        # los avisos de sitio vacío de este grupo (uno por ligando, con todas sus cadenas)
        suyos = [v for v in vacios if any(s is x or (s["cadena"], s["ligando"], s.get("copia"), s["acceso"]) ==
                                          (x["cadena"], x["ligando"], x.get("copia"), x["acceso"])
                                          for s in v.get("sitios") or [] for x, _ in cs)]
        nums = [numero_de.get(v["texto"]) for v in suyos if numero_de.get(v["texto"])]
        vacio = not cs[0][0]["ocupantes"]
        marca_vacio = "EMPTY" + (f" (item{'s' if len(nums) > 1 else ''} {', '.join(map(str, nums))})" if nums
                                 else "")
        if len(cs) == 1:
            x, hay = cs[0]
            linea = f"{texto} at {tramos_claves(x['residuos'], 8)}: " + (
                hay.replace("EMPTY", marca_vacio, 1) if vacio else hay) + resto
        else:  # las copias: los residuos sin la cadena
            x = cs[0][0]
            linea = (f"{texto} at {tramos_claves(x['residuos'], 8).replace(x['cadena'] + ':', '')} in chains "
                     f"{', '.join(y['cadena'] for y, _ in cs)}: "
                     + (marca_vacio if vacio else " / ".join(h for _, h in cs)) + resto)
        lin += parrafo(linea, 4)
        for v in suyos:
            if v["texto"] not in dichos:
                dichos.add(v["texto"])
                lin += linea_aviso(v["texto"], numero_de.get(v["texto"]), opcional=not sitio_que_falta(v))
    return lin


def lineas_review(fuente, nombre_fichero, numero_de=None, grupos=None, caps=None, construidas=None):
    """El cuerpo de la sección SOURCE de review.txt (sin su regla): de dónde sale (Entry), cada cadena (las copias
    que dicen lo mismo, juntas), el oligómero, los sitios de unión de UniProt y las notas. numero_de: {texto de un
    aviso (o clave como 'caps:ends'): número de su punto en la portada}. grupos: {cadena: grupo} de las copias de la
    misma proteína (sistema_utils.grupos_de_cadenas): solo se juntan cadenas del mismo grupo. caps: lo que se monta en
    el lado de cada extremo, como datos ({(clave, "N") o "A:N": lo que sigue a su clave}, sistema_job.caps_de_textos;
    None: no se sabe, la propuesta) y construidas: las cadenas que se montan (None: no se sabe)"""
    numero_de = numero_de or {}
    info_por_tipo = {}
    for x in fuente.get("avisos_info") or []:
        info_por_tipo.setdefault(x["tipo"], []).append(x)
    ident = fuente.get("identificacion") or {}
    por_secuencia = fuente.get("por_secuencia", not fuente.get("hay_cabecera", True) and ident)
    intro = (f"From the header of {nombre_fichero}" if fuente.get("hay_cabecera", True)
             else f"{nombre_fichero} has no header")
    if por_secuencia:
        intro += (f". Each chain identified by its sequence ({FICHERO_IDENTIDAD} in 00_source/: the exact sequence "
                  "in UniParc, similar ones in the RCSB, structures and AlphaFold DB)")
    elif not fuente.get("hay_cabecera", True) and not ident:
        intro += (f". No DBREF, SEQADV, SEQRES, REMARK 350... and no {FICHERO_IDENTIDAD} in 00_source/ (the portal "
                  "identifies each chain by its sequence when it has network): nothing to compare with. If it "
                  "comes from a PDB entry, put that entry (or its header, files.rcsb.org/header/<code>.cif) in "
                  "00_source/ with the code in the name and review again")
    lin = parrafo(intro)

    # ---- la entrada: título, método, modelo predicho, ensamblaje, y sus avisos
    campos = []
    titulo = titulo_entrada(fuente)
    if fuente.get("codigo") or titulo:
        campos.append(("title", ": ".join(x for x in (fuente.get("codigo"), titulo) if x)))
    if datos_metodo(fuente):
        campos.append(("method", ", ".join(datos_metodo(fuente))))
    campos += campos_modelo(fuente.get("modelo"))
    if fuente.get("ensamblaje"):
        campos.append(("assembly", texto_ensamblaje(fuente["ensamblaje"])))
    avisos = [x for t in TIPOS_ENTRADA for x in info_por_tipo.get(t, [])]
    if campos or avisos:
        lin += ["", "  Entry"]
        for etiqueta, texto in campos:
            lin += campo(etiqueta, texto)
        for x in avisos:
            lin += linea_aviso(x["texto"], numero_de.get(x["texto"]), nota=x["nota"])

    # ---- cada cadena (las copias de la misma proteína que dicen lo mismo, juntas: 'Chains B-G')
    cadenas = list(fuente["cadenas"])
    vistos, estructuras_de, bloques = {}, {}, {}
    extra_fuera = fuente.get("extra_fuera")
    for c in cadenas:
        campos, avisos = _bloque_cadena(fuente, c, vistos, estructuras_de, info_por_tipo, numero_de, caps,
                                        construidas)
        if not campos and not avisos:
            continue
        clave = ((grupos or {}).get(c, c), fuente["cadenas"][c]["residuos"],
                 tuple((con_plantilla(e, c), con_plantilla(t, c)) for e, t in campos),
                 tuple((con_plantilla(t, c), n, nota) for t, n, nota in avisos))
        bloques.setdefault(clave, []).append(c)
    for (_, n_res, campos, avisos), cs in bloques.items():
        nombre = tramo_cadenas(cs, cadenas)
        lin += ["", f"  Chain {cs[0]} ({n_res} residues)" if len(cs) == 1 else
                f"  Chains {', '.join(cs)} ({n_res} residues each)"]
        for etiqueta, texto in campos:
            lin += campo(etiqueta.replace(PLANTILLA, nombre), texto.replace(PLANTILLA, nombre))
        for texto, n, nota in avisos:
            lin += linea_aviso(texto.replace(PLANTILLA, nombre), n, nota=nota)
        if extra_fuera and len(cadenas) == 1:
            lin += parrafo(f"note: {plural(extra_fuera, 'residue')} of tags or cloning artifacts in the construct but "
                           "not in the model (nothing to do)", 4)
            extra_fuera = 0

    # ---- oligómero: lo que dice UniProt (o las estructuras de la misma proteína) frente a las copias del modelo
    oligomeros = fuente.get("oligomeros") or ([fuente["oligomero"]] if fuente.get("oligomero") else [])
    if oligomeros:
        lin += ["", "  Oligomer"]
        for olig in oligomeros:  # cada proteína: su aviso (si le faltan copias) o lo que dice
            suyos = [x for x in info_por_tipo.get("oligomer", []) if x.get("acceso", olig["acceso"]) == olig["acceso"]]
            for x in suyos:
                lin += linea_aviso(x["texto"], numero_de.get(x["texto"]))
            if not suyos:
                lin += parrafo(f"{olig['uniprot']}, the model has {olig['copias']} "
                               f"cop{'y' if olig['copias'] == 1 else 'ies'}", 4)
    lin += lineas_sitios(fuente.get("sitios") or [], info_por_tipo, numero_de, fuente.get("modelo"))

    # ---- lo demás: otras diferencias con UniProt, lo que no cuadra con la cabecera y los avisos de otros tipos
    notas = []
    if fuente["otras_diferencias"]:
        notas += linea_aviso(f"other differences with UniProt in the model ({len(fuente['otras_diferencias'])}): "
                             + ", ".join(f"{x['clave'] or ''} {x['resn'] or '-'} (UniProt {x['ref_resn']} "
                                         f"{x['ref_num']}, {x['tipo']})".strip()
                                         for x in fuente["otras_diferencias"][:10])
                             + (" ..." if len(fuente["otras_diferencias"]) > 10 else ""),
                             numero_de.get("otras_diferencias"), nota=True)
    if extra_fuera:
        notas += parrafo(f"note: {plural(extra_fuera, 'residue')} of tags or cloning artifacts in the construct but not "
                         "in the model (nothing to do)", 4)
    for n in fuente["no_coincide"]:
        texto = f"the header does not match the file: {n}"
        notas += linea_aviso(texto, numero_de.get(texto), nota=True)
    for x in fuente.get("avisos_info") or []:
        if x["tipo"] in TIPOS_NOTAS or x["tipo"] not in TIPOS_AVISO:
            notas += linea_aviso(x["texto"], numero_de.get(x["texto"]), nota=x["nota"])
    if notas:
        lin += ["", "  Notes"] + notas
    return lin


BARRA = 80          # caracteres de la barra de cada proteína en PROTEIN IN THE MODEL
DIFERENCIAS_FILAS = 4  # más diferencias de un tipo con UniProt (conflictos) van en una fila
_SIMBOLO = {"modelo": "#", "falta": "-", "fuera": ".", "sin": "."}
_NOMBRE_CORTE = {"initiator methionine": "initiator Met", "signal": "signal peptide", "signal peptide": "signal peptide",
                 "transit peptide": "transit peptide", "propeptide": "propeptide"}
_TIPO_EXTRA = {"expression tag": "expression tag", "cloning artifact": "cloning artifact", "linker": "linker",
               "initiating methionine": "Met added to start the construct", "insertion": "insertion",
               "leader sequence": "leader sequence", "not in uniprot": "end residues not in UniProt (a tag or a cloning "
                                                                        "artifact)"}


def _verbos(fte):
    """Cómo se dice cada estado según el método: resuelto en el cristal, en el mapa, en el modelo predicho..."""
    m = fte.get("modelo")
    if m:
        predicho = tipo_modelo(m) == "predicted"
        return {"modelo": "predicted" if predicho else "modelled",
                "en": "in the predicted model" if predicho else "in the homology model",
                "falta": "in the construct, not in the model", "fuera": "not in the model"}
    metodo = (fte.get("metodo") or "").upper()
    if "DIFFRACTION" in metodo or "X-RAY" in metodo:
        return {"modelo": "resolved", "en": "in the crystal", "falta": "crystallized but not resolved (disordered or "
                "flexible): not in the model", "fuera": "not in the construct that was crystallized"}
    if "MICROSCOPY" in metodo or "CRYO" in metodo:
        return {"modelo": "resolved", "en": "in the cryo-EM map", "falta": "in the sample but not resolved in the map: "
                "not in the model", "fuera": "not in the construct of the sample"}
    if "NMR" in metodo:
        return {"modelo": "resolved", "en": "in the NMR model", "falta": "in the sample but not in the model",
                "fuera": "not in the construct of the sample"}
    return {"modelo": "present", "en": "in the model", "falta": "in the construct, not in the model",
            "fuera": "not in the construct"}


def barra(g, c, ancho=BARRA):
    """La barra de la cadena c a lo largo de su proteína (g, un grupo de composicion): '#' en el modelo, '-' en el
    constructo sin resolver, '.' no está. Cada carácter, unos residuos: el estado que más importa de ellos (en el
    modelo antes que sin resolver, y eso antes que no estar)"""
    a, b = g["marco"]
    n = b - a + 1
    ancho = min(ancho, n)
    estado = {}
    for sg in g["segmentos"]:
        for u in range(sg["desde"], sg["hasta"] + 1):
            estado[u] = sg["estados"][c]
    orden = {"modelo": 0, "falta": 1, "fuera": 2, "sin": 2}
    return "".join(_SIMBOLO[min((estado.get(u, "sin") for u in range(a + i * n // ancho,
                                                                    max(a + (i + 1) * n // ancho, a + i * n // ancho + 1))),
                                key=lambda e: orden[e])] for i in range(ancho))


def _numeros(k0, k1):
    """'2-180' de las claves 'A:2' y 'A:180'"""
    a, b = k0.split(":", 1)[1], k1.split(":", 1)[1]
    return a if a == b else f"{a}-{b}"


def _por_cadenas(textos, orden):
    """{cadena: texto} -> 'A,B:29-317, C:30-317' (las cadenas con el mismo texto, juntas)"""
    juntos = {}
    for c, t in textos.items():
        juntos.setdefault(t, []).append(c)
    return ", ".join(f"{tramo_cadenas(cs, orden)}:{t}" for t, cs in juntos.items())


def _junto_cadenas(texto, cs, orden):
    """El texto de la primera cadena de cs (con sus claves) para todas: 'A:180 gets a cap' -> 'A,B:180 gets a cap'"""
    return re.sub(rf"(?<![A-Za-z0-9]){re.escape(cs[0])}:(?=-?\d|[NC]\b)", tramo_cadenas(cs, orden) + ":", texto)


def _filas_proteina(g, fte, orden, numero_de, caps, verbo):
    """Las filas de una proteína a lo largo de UniProt: [(etiqueta, dónde, texto)], un tramo por cada cambio de lo que
    tiene cada cadena o de un tramo que la célula corta"""
    cs = g["cadenas"]
    copias = len(g.get("partes") or [cs]) == 1  # si no, partes distintas de la proteína (las cadenas de la trombina)

    # el primer y el último residuo del modelo de esta proteína en cada cadena: si no son los extremos de la cadena,
    # sigue otra proteína (la lisozima T4 delante del receptor en 3SN6) y no hay cap
    del_modelo = {c: [sg["claves"][c] for sg in g["segmentos"] if c in sg["claves"]] for c in cs}

    def cap(c, lado):
        e = ((fte.get("extremos") or {}).get(c) or {}).get(lado)
        if not e or not e.get("artificial") or not del_modelo[c] or e["clave"] != (
                del_modelo[c][0][0] if lado == "N" else del_modelo[c][-1][1]):
            return ""
        # lo que se monta en el lado de ese residuo, de la vista (sistema_job.caps_de_textos): nada si no se monta
        texto = caps.get((e["clave"], lado)) or caps.get(f"{c}:{lado}")
        return f". {texto}" if texto else ""

    def contexto(c, sg):
        lugar = sg["lugar"].get(c)
        if not lugar:
            return ""
        if lugar[0] in ("N", "C"):
            return cap(c, lugar[0])
        if lugar[0] == "entre":
            return f". The chain goes from {lugar[1]} to {lugar[2]} through other residues instead (no gap)"
        # (el hueco, evidencia del PDB; lo que se monta en él, de la fila del inventario: caps_de_textos)
        return f". A gap between {lugar[1]} and {lugar[2]}" + caps.get((lugar[1], lugar[2]), "")

    def de_uniprot(x, y):
        """Las cadenas y péptidos con nombre de UniProt dentro del tramo (lo que se corta de un precursor)"""
        dentro = [p for p in g.get("productos") or [] if x <= p["desde"] and p["hasta"] <= y]
        return f" ({texto_productos(dentro)} of UniProt)" if dentro else ""
    filas = []
    for sg in g["segmentos"]:
        x, y = sg["desde"], sg["hasta"]
        donde = f"UniProt {_rango(x, y)}"
        corte = None
        if sg["corte"]:
            t, tx, ty = sg["corte"]
            corte = f"the {_NOMBRE_CORTE.get(t, t)}" + (f" ({_rango(tx, ty)})" if (tx, ty) != (x, y) else "")
        estados = dict(sg["estados"])
        if not copias:  # de partes distintas, lo que no tiene una no se dice
            estados = {c: e for c, e in estados.items() if e in ("modelo", "falta")} or estados
        quien = [c for c in cs if c in estados]
        ests = [estados[c] for c in quien]
        if len(set(ests)) > 1:  # las copias no tienen lo mismo
            corto = {"modelo": verbo["modelo"], "falta": "unresolved", "fuera": "absent", "sin": "absent"}
            partes = []
            for est in ("modelo", "falta", "fuera", "sin"):
                unas = [c for c in quien if estados[c] == est]
                if unas:
                    partes.append(f"{corto[est]} in {tramo_cadenas(unas, orden)}" + (
                        " (" + _por_cadenas({c: _numeros(*sg["claves"][c]) for c in unas}, orden) + ")"
                        if est == "modelo" else ""))
            filas.append(("varies", donde, ", ".join(partes) + (f". It is {corte} of UniProt, cut off in the mature "
                                                             "protein" if corte else "")))
            continue
        est = ests[0]
        if est == "modelo":
            texto = f"{verbo['en']}: " + _por_cadenas({c: _numeros(*sg["claves"][c]) for c in quien}, orden)
            if corte:
                texto += f". It is {corte} of UniProt, which the cell cuts off from the mature protein"
            filas.append((verbo["modelo"], donde, texto))
            continue
        ctxs = {con_plantilla(contexto(c, sg), c) for c in quien}
        ctx = _junto_cadenas(contexto(quien[0], sg), quien, orden) if len(ctxs) == 1 else ""
        en = f"{tramo_cadenas(quien, orden)}: " if not copias else ""
        if est == "falta":
            filas.append(("unresolved", donde, en + verbo["falta"] + de_uniprot(x, y) + ctx
                          + (f". It is {corte} of UniProt, cut off in the mature protein" if corte else "")))
        elif corte:
            filas.append(("cut off", donde, f"{corte}, cut off from the mature protein in the cell: "
                          + (verbo["fuera"] if est == "fuera" else "not in the model") + ctx))
        else:
            texto = (verbo["fuera"] if est == "fuera" else "not in the model") + de_uniprot(x, y)
            if est == "fuera" and any((sg["lugar"].get(c) or [None])[0] in ("hueco", "entre") for c in quien):
                texto += " (a deletion in the construct, or a numbering of the chain that does not follow UniProt)"
            if g.get("larga") and all(y <= g["desfase"][c] for c in quien):
                texto += ": " + _inicios_cortas(g, quien, orden)
            filas.append(("absent", donde, texto + ctx))
    return filas


def _inicios_cortas(g, cs, orden):
    """Dónde empieza en la UniProt más larga (la del bloque) la UniProt de cada cadena: 'the UniProt of the chains,
    A0A0M3KL45 (A) starts at residue 337 of A0A486V7R5 (its Met337: another start of the same gene) and A0A0M3KL44
    (B-H) at 334'"""
    de = {}
    for c in cs:
        de.setdefault((g["de"][c], g["desfase"][c] + 1), []).append(c)
    seq = g.get("secuencia") or ""
    partes = []
    for i, ((x, inicio), q) in enumerate(de.items()):
        met = seq[inicio - 1:inicio] == "M"
        partes.append(f"{x}" + (f" ({tramo_cadenas(q, orden)})" if len(de) > 1 else "")
                      + (f" starts at residue {inicio} of {g['acceso']}" if i == 0 else f" at {inicio}")
                      + (f" (its Met{inicio}: another start of the same gene)" if met else ""))
    return (f"the UniProt of the chain{'s' if len(cs) > 1 else ''}, " + " and ".join(partes))


def _filas_ajenas(g, fte, orden, numero_de, verbo):
    """Lo que hay en las cadenas de una proteína y no es de ella (colas, proteínas fusionadas) o no es como en ella
    (mutaciones, otras diferencias): [(etiqueta, dónde, texto)], las copias que dicen lo mismo en una fila"""
    cs = g["cadenas"]
    filas = {}

    def fila(c, etiqueta, donde, texto, n=None):
        clave = (etiqueta, con_plantilla(donde, c), con_plantilla(texto, c))
        x = filas.setdefault(clave, [[], []])
        x[0].append(c)
        if n and n not in x[1]:
            x[1].append(n)
    # colas y artefactos de clonación del modelo (con la primera proteína de su cadena)
    quitar = {k: f"{x['cadena']}:{_rango(x['desde'], x['hasta'])}" for x in fte.get("remove") or []
              for k in x["claves"]}
    aviso_tag = next((x["texto"] for x in fte.get("avisos_info") or [] if x["tipo"] == "tag"), None)
    # los de los extremos de una cadena identificada por parecido: se quedan (_analizar_extremos, texto_sin_uniprot)
    guardados = {k: x for x in fte.get("sin_uniprot") or [] for k in x["claves"]}
    for t in g.get("anadidos") or []:
        c = t["cadena"]
        tipos = list(dict.fromkeys(_TIPO_EXTRA.get(x, x) for x in t["tipos"]))
        donde = (f"{t['claves'][0]} {t['resn'][0]}" if len(t["claves"]) == 1 else
                 f"{t['claves'][0]}-{t['claves'][-1].split(':', 1)[1]}")
        n_res = f" ({len(t['claves'])} residues)" if len(t["claves"]) > 1 else ""
        if all(k in guardados for k in t["claves"]):
            # (fuera, sin_linea: los pone sistema_job._propuesta si el remove de system.conf los deja fuera o se dio)
            xs = [guardados[k] for k in t["claves"]]
            como = PARECIDO.get(xs[0].get("como"), "its sequence")
            pueden = "They may be part of the protein (a designed protein, a construct) or they may be a tag"
            if all(x.get("fuera") for x in xs):
                texto = (f"end residues not in UniProt{n_res}: left out (remove in system.conf). The chain was "
                         f"matched to UniProt by similarity ({como}). {pueden}")
            else:
                texto = (f"end residues not in UniProt{n_res}: kept, because the chain was matched to UniProt by "
                         f"similarity ({como}). {pueden}. To leave them out, "
                         + ("add them to remove in system.conf" if any(x.get("sin_linea") for x in xs) else
                            "uncomment the commented remove line in system.conf, in place of the active one"))
                fuera_t = [k for k in t["claves"] if guardados[k].get("fuera")]
                texto += f". {tramos_claves(fuera_t)}: left out (remove in system.conf)" if fuera_t else ""
            fila(c, "ADDED", donde, texto, numero_de.get(aviso_tag))
            continue
        texto = (" and ".join(tipos) + n_res + ": not the protein, not in UniProt. "
                 + (f"Proposed out: remove = {', '.join(dict.fromkeys(quitar[k] for k in t['claves']))}"
                    if all(k in quitar for k in t["claves"]) else "It stays in the run (it is inside the chain)"))
        fila(c, "ADDED", donde, texto, numero_de.get(aviso_tag) if all(k in quitar for k in t["claves"]) else None)
    # una proteína fusionada para cristalizar (la lisozima T4 en un bucle de un GPCR), con sus mutaciones
    for f in g.get("fusiones") or []:
        muts = [mutacion_corta(x["ref_resn"], x["ref_num"], x["resn"])
                for x in fte.get("mutaciones") or [] if x["cadena"] == f["cadena"] and x["acceso"] == f["acceso"]]
        aviso_f = next((x["texto"] for x in fte.get("avisos_info") or [] if x["tipo"] == "fusion"
                        and x.get("claves") == f["claves"]), None)
        fila(f["cadena"], "ADDED", f"{f['claves'][0]}-{f['claves'][1].split(':', 1)[1]}",
             f"{f['nombre']}, UniProt {f['acceso']} {_rango(*f['ref'])} ({f['n']} residues"
             + (f", with the engineered mutations {', '.join(muts)}" if muts else "") + "): another protein fused into "
             "the chain to crystallize it, not the protein. It stays in the run"
             + (", and it holds the protein around it" if aviso_f else ""), numero_de.get(aviso_f))
    for c, otras in (g.get("otras") or {}).items():
        for x in otras:
            fila(c, "fused", c, f"chain {c} also has {x['nombre'] or '?'} (UniProt {x['acceso']}): see its own block")
    # mutaciones de ingeniería y otras diferencias con UniProt, con el número de la proteína del bloque
    for x in fte.get("mutaciones") or []:
        c = x["cadena"]
        if c not in cs or g["de"][c] != x["acceso"]:
            continue
        num = x["ref_num"] + g["desfase"][c] if x.get("ref_num") is not None else None  # mmCIF con '?'
        corta = mutacion_corta(x["ref_resn"], num, x["resn"])
        aviso = next((y["texto"] for y in fte.get("avisos_info") or [] if y["tipo"] == "mutation"
                      and y.get("clave") == x["clave"]), None)
        fila(c, "MUTATED", f"{x['clave']} {x['resn']}",
             f"{corta}, an engineered mutation: the protein has {x['ref_resn']}{'' if num is None else f' {num}'}. The run is "
             "of the mutant (for the "
             "wild type, uncomment its line in [mutations])", numero_de.get(aviso))
    # otras diferencias con UniProt: una fila cada una o, si son más de DIFERENCIAS_FILAS de un tipo, una con todas
    por_tipo = {}
    for x in fte.get("otras_diferencias") or []:
        if x["cadena"] in cs and g["de"][x["cadena"]] == x["acceso"]:
            por_tipo.setdefault((x.get("tipo") or "").lower(), []).append(x)
    for tipo, xs in por_tipo.items():
        # CONFLICT de SEQADV: el PDB no dice por qué difiere de UniProt (no es el "sequence conflict" de UniProt, otros
        # informes de la secuencia: en 1VSN son 7 K/R -> A, mutaciones que no se marcaron como de ingeniería)
        porque = {"conflict": "conflicts, differences that the entry does not explain (engineered mutations it does not "
                              "label as such, or another clone or strain)",
                  "variant": "natural variants", "microheterogeneity": "two residues in the sample",
                  "sequence difference": "a mutation, a natural variant or another strain: not known which",
                  "deletion": "deleted in the construct"}.get(tipo, tipo)
        uno = {"conflict": "a conflict, a difference that the entry does not explain",
               "variant": "a natural variant"}.get(tipo, porque)
        n = numero_de.get("otras_diferencias")
        textos = []
        for x in xs:
            c = x["cadena"]
            num = x["ref_num"] + g["desfase"][c] if x.get("ref_num") is not None else None
            if not x.get("clave"):
                textos.append((c, f"UniProt {num}", f"{x['ref_resn']} {num} is not in the construct ({uno})"))
            else:
                textos.append((c, f"{x['clave']} {x['resn']}", f"the protein has {x['ref_resn']} {num} ({uno})"))
        juntas = {}
        for c, donde, texto in textos:
            juntas.setdefault((con_plantilla(donde, c), con_plantilla(texto, c)), []).append(c)
        if len(juntas) <= DIFERENCIAS_FILAS:
            for c, donde, texto in textos:
                fila(c, "differs", donde, texto, n)
            continue
        lista_ = [f"{d.replace(PLANTILLA, tramo_cadenas(q, orden))} for {t.split(' has ', 1)[-1].split(' (')[0]}"
                  for (d, t), q in juntas.items()]
        fila(cs[0], "differs", f"{len(juntas)} residues", f"{porque}: " + ", ".join(lista_), n)
    res = []
    for (etiqueta, donde, texto), (quien, nums) in filas.items():
        nombre = tramo_cadenas(quien, orden)
        res.append((etiqueta, donde.replace(PLANTILLA, nombre), texto.replace(PLANTILLA, nombre)
                    + (f" (item{'s' if len(nums) > 1 else ''} {', '.join(map(str, sorted(nums)))})" if nums else "")))
    return res


def lineas_composicion(fte, orden, numero_de=None, caps=None, construidas=None, aditivos=None):
    """PROTEIN IN THE MODEL (portada de review.txt): de cada proteína, sus copias juntas, qué de ella está en el modelo
    (con una barra a lo largo de su secuencia), qué no está, y lo que no es de ella (colas, proteínas fusionadas) o no
    es como en ella (mutaciones). aditivos: [(nombre, cuántos, motivo)] de lo que no es del sistema (motivo None:
    de la cristalización; si no, por qué está, sistema_utils.MOTIVO_ADITIVO)"""
    comp = fte.get("composicion") or {}
    grupos, sin = comp.get("grupos") or [], comp.get("sin") or []
    if not grupos and not sin:
        return []
    # caps: lo que se monta en los extremos y los huecos, como datos (sistema_job.caps_de_textos, V5b.3); sin ellos
    # (None, o el conjunto de antes), nada de los caps
    numero_de, caps = numero_de or {}, caps if isinstance(caps, dict) else {}
    verbo = _verbos(fte)
    lin = [""] + parrafo("PROTEIN IN THE MODEL (what of each chain is the real protein, what of the protein is not in "
                         "the model, and what in the model is not the protein)", 0)
    lin += parrafo(f"Each bar is the whole protein, in its UniProt numbering: # {verbo['en']}, - in the construct but "
                   "not resolved, . not in the construct (or cut off in the cell). The construct is the sequence that "
                   "was made for the experiment (SEQRES of the PDB)", 2)
    for g in grupos:
        cs = g["cadenas"]
        quien = f"{g['base']} {g['acceso']}"
        cabeza = ((f"{g['nombre']}, {quien}" if g["nombre"] else quien) + " ("
                  + (f"{g['longitud']} residues" if g["longitud"] else
                     "its entry is not in 00_source/: only what the DBREF says, review with network for more")
                  + (f", {g['organismo']}" if g.get("organismo") else "") + ")")
        if g.get("producto"):
            p = g["producto"]
            cabeza += (f". The model is {texto_producto(p)}, cut from the precursor in the cell: the bar is of "
                       f"{p['desde']}-{p['hasta']}")
        if g.get("larga"):
            de = {}
            for c in cs:
                de.setdefault(g["de"][c], []).append(c)
            cabeza += (f". It is the whole protein (the protein in {_lista_corta(g['larga']['entradas'])}): "
                       + (f"the chain{'s' if len(cs) > 1 else ''} {'are' if len(cs) > 1 else 'is'} of " if len(de) == 1
                          else "")
                       + " and ".join((f"{tramo_cadenas(q, orden)} of " if len(de) > 1 else "")
                                      + f"{x} ({g['longitud_de'][q[0]] or '?'} residues)" for x, q in de.items())
                       + ", the same sequence with fewer residues")
        lin += [""] + parrafo(cabeza, 2)
        bloques = {}
        for c in cs:
            bloques.setdefault(barra(g, c), []).append(c)
        mismas = all(len(set(sg["estados"].values())) == 1 for sg in g["segmentos"])
        partes = g.get("partes") or [cs]
        if len(cs) == 1:
            texto_cs = f"Chain {cs[0]}"
        elif len(partes) == 1:
            texto_cs = (f"Chains {tramo_cadenas(cs, orden)}: {len(cs)} copies, "
                        + ("the same residues in the model" if mismas else "not all with the same residues (below)"))
        else:  # partes distintas de la proteína, cada una con su nombre en UniProt si lo tiene
            def nombre_parte(p):
                tiene = {u for sg in g["segmentos"] if sg["estados"][p[0]] in ("modelo", "falta")
                         for u in range(sg["desde"], sg["hasta"] + 1)}
                mejor = max(g.get("productos") or [], default=None,
                            key=lambda x: len(tiene & set(range(x["desde"], x["hasta"] + 1))))
                texto = f"{tramo_cadenas(p, orden)} has {min(tiene)}-{max(tiene)}"
                if mejor and 2 * len(tiene & set(range(mejor["desde"], mejor["hasta"] + 1))) >= len(tiene):
                    texto += f" ({texto_producto(mejor)} of UniProt)"
                return texto
            nombres = [nombre_parte(p) for p in partes]
            texto_cs = (f"Chains {tramo_cadenas(cs, orden)}: different parts of the protein. "
                        + ", ".join(nombres[:-1]) + " and " + nombres[-1])
        fuera = [c for c in cs if construidas is not None and c not in construidas]
        if fuera:
            # (el valor, todas las cadenas que se montan: las de proteína en su orden y después las demás, como la E de
            # solo azúcares de 1F88 con chains = B,E. Antes solo las de proteína: 'chains = B', V5A-R4)
            texto_cs += (f". {tramo_cadenas(fuera, orden)} {'is' if len(fuera) == 1 else 'are'} not built (chains = "
                         + ",".join([c for c in orden if c in construidas]
                                    + sorted(c for c in construidas if c not in orden)) + ")")
        a, b = g["marco"]
        mad = set(range(a, b + 1)) - {u for x, y, _ in g["cortes"] for u in range(x, y + 1)}
        en_modelo = {c: sum(1 for sg in g["segmentos"] if sg["estados"][c] == "modelo"
                            for u in range(sg["desde"], sg["hasta"] + 1) if u in mad) for c in cs}
        cuantos = {}
        for c in cs:
            cuantos.setdefault(en_modelo[c], []).append(c)
        texto_cs += (". In the model: " + ", ".join(f"{n}" + (f" ({tramo_cadenas(q, orden)})" if len(cuantos) > 1
                                                             else "") for n, q in cuantos.items()))
        texto_cs += (" residues (without its UniProt entry the rest of the protein is not known)" if g["sin_datos"]
                     else f" of the {len(mad)} residues of the " + ("mature protein" if g["cortes"] else "protein"))
        lin += parrafo(texto_cs, 4)
        ancho_n = len(str(b))
        etiquetas = {bar: tramo_cadenas(quien, orden) for bar, quien in bloques.items()}
        ancho_e = max([6] + [len(e) + 1 for e in etiquetas.values()])
        for bar, etiqueta in etiquetas.items():
            lin.append(f"    {etiqueta:<{ancho_e}} {a:>{ancho_n}} {bar} {b}")
        filas = _filas_proteina(g, fte, orden, numero_de, caps, verbo) + _filas_ajenas(g, fte, orden, numero_de,
                                                                                        verbo)
        lin += tabla([list(f) for f in filas], 4)
    for s in sin:
        lin += [""] + parrafo(f"Chain {s['cadena']} ({s['residuos']} residues): not in UniProt"
                              + (f" (the DBREF says {', '.join(s['referencias'])})" if s["referencias"] else "")
                              + ": what of it is the real protein is not known"
                              + ("" if not (s["falta_n"] or s["falta_c"]) else ". The construct has "
                                 + " and ".join(f"{plural(k, 'residue')} {lado}" for k, lado in
                                                ((s["falta_n"], "before the model"), (s["falta_c"], "after it")) if k)
                                 + ", not resolved"), 2)
    final = []
    if fte.get("extra_fuera"):
        final.append(f"the constructs also have {plural(fte['extra_fuera'], 'residue')} of tags or cloning artifacts "
                     "that are not in the model (nothing to do)")
    de_cristal = [(k, n) for k, n, motivo in aditivos or [] if not motivo]
    otros = [f"{k}" + (f" x{n}" if n > 1 else "") + f" ({motivo.split(',')[0]})" for k, n, motivo in aditivos or []
             if motivo]
    if de_cristal or otros:
        final.append("not the protein either: " + " and ".join(
            ([f"{plural(sum(n for _, n in de_cristal), 'crystallization additive')} ("
              + ", ".join(f"{k}" + (f" x{n}" if n > 1 else "") for k, n in de_cristal) + ")"] if de_cristal else [])
            + otros) + ", left out of the system (see HETATM)")
    final.append("the whole sequence of each protein with the model under it: sequence.fasta in 00_source/")
    lin.append("")
    for x in final:
        lin += parrafo(x[0].upper() + x[1:], 2)
    return lin

def modelo_corto(m):
    """'predicted model (AlphaFold, pLDDT 96)' / 'homology model (SWISS-MODEL, local quality 90)' (makep system,
    report) o None"""
    if not m:
        return None
    texto = m.get("programa") or "program unknown"
    if m.get("media"):
        valores = list(m["media"].values())
        texto += (", pLDDT " if m["escala"] == "plddt" else ", local quality ") + f"{sum(valores) / len(valores):.0f}"
    return f"{'homology' if m['plantillas'] and m['escala'] != 'plddt' else 'predicted'} model ({texto})"


METODOS = {"X-RAY DIFFRACTION": "X-ray", "ELECTRON MICROSCOPY": "cryo-EM", "SOLUTION NMR": "NMR"}


def _metodo_corto(texto):
    """'X-RAY DIFFRACTION 1.69 A' -> 'X-ray 1.69 Å' (el MTHD de una plantilla de SWISS-MODEL)"""
    if not texto:
        return None
    for largo, corto in METODOS.items():
        if texto.upper().startswith(largo):
            resto = texto[len(largo):].strip()
            resto = re.sub(r"\s*A$", " Å", resto)
            return f"{corto} {resto}".strip() if resto else corto
    return texto.lower()


def nombre_entidad(h):
    """'5A0U (X-ray, 2.4 Å)' / 'AlphaFold Q30W71' de un acierto del RCSB con sus detalles"""
    if h.get("computado"):
        return f"AlphaFold {(h.get('uniprot') or [h['entidad']])[0]}" if (h["entidad"] or "").startswith("AF_") \
            else f"model {h['entidad']}"
    metodo = METODOS.get((h.get("metodo") or "").upper(), (h.get("metodo") or "").lower())
    return (f"{h.get('entrada') or h['entidad'].split('_')[0]} ("
            + ", ".join(x for x in (metodo, f"{h['resolucion']:g} Å" if h.get("resolucion") else "",
                                    (h.get("oligomero") or "").lower()) if x) + ")")


def identificacion_corta(ident, con_homologa=None):
    """['A = UniProt P01116-2', 'B = UniParc UPI000282F691 (not in UniProtKB)', 'C = unknown'] de las cadenas
    identificadas por su secuencia (la línea "source:" de makep system). con_homologa: las cadenas cuyos sitios salen
    de la homóloga (las demás la tienen, pero su entrada ya tiene los suyos). None: no se sabe (el portal, antes del
    review)"""
    res = []
    for c, x in (ident or {}).items():
        if x.get("uniprot"):
            texto = f"{c} = UniProt {x['uniprot']}"
        elif x.get("uniparc"):
            texto = f"{c} = UniParc {x['uniparc'].get('upi')} (not in UniProtKB)"
        elif mas_parecidas(x, 1):
            texto = (f"{c} = unknown (closest {mas_parecidas(x, 1)[0]['entidad']} "
                     f"{mas_parecidas(x, 1)[0]['identidad'] * 100:.0f}%)")
        else:
            texto = f"{c} = unknown"
        h = x.get("homologa")
        if h:
            usada = con_homologa is not None and c in con_homologa
            texto += (f", {'annotations of' if usada else 'closest reviewed'} {h['acceso']} "
                      f"({h['identidad'] * 100:.0f}%)")
        res.append(texto)
    return res


def _especies(organismos, cuantas=2):
    """'Klebsiella pneumoniae, Klebsiella sp. and 1 more' de una lista de organismos (cepas juntas por especie)"""
    cuenta = {}
    for o in organismos:
        p = o.split()
        e = " ".join(p[:2]) if len(p) > 1 else o
        cuenta[e] = cuenta.get(e, 0) + 1
    orden = sorted(cuenta, key=lambda e: -cuenta[e])
    texto = ", ".join(orden[:cuantas])
    if len(orden) > cuantas:
        texto += f" and {len(orden) - cuantas} more"
    return texto


def fasta(meta, lista, faltan=None, nombre="structure", composicion=None):
    """Secuencia de cada cadena de proteína: la del constructo (SEQRES) y la del modelo con '-' en lo que no se ve
    (los residuos que faltan según REMARK 465 / _pdbx_unobs_or_zero_occ_residues). Y, de cada proteína de
    PROTEIN IN THE MODEL (composicion, de analizar), su secuencia entera de UniProt con sus cadenas debajo, alineadas
    en su numeración (las copias iguales, en una)"""
    faltan = faltan or {}
    prot = [r for r in lista if r["tipo"] == "proteina"]
    texto = []
    for c in dict.fromkeys(r["cadena"] for r in prot):
        seq = meta.get("secuencias", {}).get(c)
        if seq:
            texto.append(f">{nombre}_{c} construct (SEQRES), {len(seq)} residues")
            texto += _partir("".join(UNA_LETRA.get(x, "X") for x in seq))
        rs = [r for r in prot if r["cadena"] == c]
        resn = {r["clave"]: r["resn"] for r in rs}
        # en el orden de la secuencia (antes ordenados por número y código: la cadena ligera de 1DWC al revés)
        modelo = "".join(UNA_LETRA.get(resn[k], "X") if k else "-" for _, _, k in orden_cadena(rs, faltan.get(c, [])))
        texto.append(f">{nombre}_{c} model ('-' = not observed), {len(rs)} residues")
        texto += _partir(modelo)
    for g in (composicion or {}).get("grupos") or []:
        seq = g.get("secuencia")
        if not seq or not g.get("alineadas"):
            continue
        a, b = g["marco"]
        texto.append(f">{g['acceso']} {g['base']}: {g['nombre'] or '?'}" + (f" ({g['organismo']})" if g.get("organismo")
                                                                            else "")
                     + (f", the whole protein, {len(seq)} residues" if (a, b) == (1, len(seq)) else
                        f", {a}-{b} of its {len(seq)} residues" + (" ('X' = a number outside it)"
                                                                     if a < 1 or b > len(seq) else "")))
        texto += _partir("".join(seq[u - 1] if 1 <= u <= len(seq) else "X" for u in range(a, b + 1)))
        iguales = {}
        for c in g["cadenas"]:
            iguales.setdefault(g["alineadas"][c], []).append(c)
        for alineada, cs in iguales.items():
            texto.append(f">{nombre}_{','.join(cs)} on {g['acceso']} {a}-{b}: capital = in the model, lower case = not "
                         "as in UniProt, '-' = in the construct but not resolved, '.' = not in the construct or not in "
                         "the model (tags are not shown)")
            texto += _partir(alineada)
    return "\n".join(texto) + "\n" if texto else ""


def _partir(s, ancho=60):
    return [s[i:i + ancho] for i in range(0, len(s), ancho)] or [""]


# ------------------------------------------------------------------------------------------------ análisis
_HOMO = {"di": 2, "tri": 3, "tetra": 4, "penta": 5, "hexa": 6, "hepta": 7, "octa": 8, "nona": 9, "deca": 10,
         "dodeca": 12}
_RE_HOMO = re.compile(r"\bhomo(" + "|".join(sorted(_HOMO, key=len, reverse=True)) + r")mer", re.I)
_RE_COMO = re.compile(r"\bas an? homo(" + "|".join(sorted(_HOMO, key=len, reverse=True)) + r")mer", re.I)


def oligomero_uniprot(textos):
    """El homo-oligómero que dice SUBUNIT de UniProt -> (n, nombre, otros nombres que dice) o None. Si dice varios, el
    de "as a homoXmer" (p53: "Forms homodimers and homotetramers. Binds DNA as a homotetramer": el tetrámero; antes el
    primero que salía, el dímero); si no, el primero"""
    todos = [m.group(1).lower() for t in textos or [] for m in _RE_HOMO.finditer(t)]
    if not todos:
        return None
    como = [m.group(1).lower() for t in textos or [] for m in _RE_COMO.finditer(t)]
    elegido = como[0] if como else todos[0]
    otros = [x for x in dict.fromkeys(todos) if x != elegido]
    return _HOMO[elegido], f"homo{elegido}mer", [f"homo{x}mer" for x in otros]


def avisar(res, tipo, texto, nota=False, **datos):
    """Un aviso (o una nota) de la fuente: a res["avisos"] / res["notas"] tal cual (system.conf, review.json, report)
    y a res["avisos_info"] con su tipo y sus datos, para colocarlo en review.txt (sistema_job: portada y secciones).
    tipo: uno de TIPOS_AVISO (ValueError si no: una errata lo mandaba a las Notes de SOURCE sin decir nada)"""
    if tipo not in TIPOS_AVISO:
        raise ValueError(f"makep: warning type {tipo!r} is not in fuente.TIPOS_AVISO")
    (res["notas"] if nota else res["avisos"]).append(texto)
    res.setdefault("avisos_info", []).append(dict(datos, tipo=tipo, texto=texto, nota=nota))


def _analizar_modelo(res, meta, lista):
    """Modelo predicho (AlphaFold...) o por homología (SWISS-MODEL...): res["modelo"], avisos de confianza y los
    extremos desordenados (pLDDT < 50) que se pueden quitar (res["remove_desordenados"], comentado en system.conf)"""
    m = modelo_predicho(meta, lista)
    if not m:
        return
    res["modelo"] = m
    nombre = m["programa"] or "program unknown, recognised by its pLDDT-like B-factors"
    avisar(res, "predicted", f"{'homology' if m['plantillas'] and m['escala'] != 'plddt' else 'predicted'} model "
                         f"({nombre}), not an experimental structure: check its confidence and what it lacks "
                         "(ligands, metals, partners) in review.txt SOURCE")
    if m["extremos"]:
        texto = ", ".join(tramos_claves(e["claves"]) for e in m["extremos"])
        res["remove_desordenados"] = [{"cadena": e["cadena"], "lado": e["lado"], "claves": e["claves"]}
                                      for e in m["extremos"]]
        avisar(res, "disordered_ends", f"chain ends with pLDDT < {PLDDT_DESORDEN} (disordered in the prediction): "
                f"{texto}. In MD they wander and make the box bigger: to leave them out, see the commented remove in "
                "system.conf", cadenas=list(dict.fromkeys(e["cadena"] for e in m["extremos"])))


def _analizar_sitios(res, meta, lista, prot, cadenas, faltan, uniprot, identificacion):
    """res["sitios"]: cada sitio de unión de UniProt (ligando, residuos del modelo) con lo que lo ocupa (cualquier
    ligando o ion a < CORTE_SITIO: un análogo también vale) o vacío. Vacío y cofactor, o en un modelo predicho:
    aviso, con las estructuras de la misma proteína que tienen ligandos. Y el oligómero de UniProt (homodímero...)
    frente a las copias del modelo"""
    import sistema_utils
    por_clave = {r["clave"]: r for r in prot}
    candidatos = [r for r in lista if r["tipo"] not in ("proteina", "agua", "cap")]
    refs_todas = meta.get("referencias", [])
    modelo = res.get("modelo")
    res["activos"], res["homologas"] = [], []
    for acc, info, c, inv, hom in _fuentes_sitios(prot, cadenas, faltan, uniprot, identificacion, refs_todas):
        if hom:  # lo que dice la homóloga revisada: función y cofactores
            res["homologas"].append({"cadena": c, "acceso": acc, "identidad": hom["identidad"],
                                     "nombre": info.get("nombre"), "organismo": info.get("organismo"),
                                     "funcion": info.get("funcion"), "cofactores": info.get("cofactores") or [],
                                     "nota": info.get("cofactor_nota") or []})
        seq_ref = info.get("secuencia") or ""
        activos = [{"clave": inv[x["posicion"]], "resn": por_clave[inv[x["posicion"]]]["resn"],
                    "descripcion": x["descripcion"], "posicion": x["posicion"],
                    "conservado": _conservado(por_clave[inv[x["posicion"]]], seq_ref, x["posicion"])}
                   for x in info.get("activos") or [] if x["posicion"] in inv]
        if activos:
            res["activos"].append({"cadena": c, "acceso": acc, "homologa": hom, "residuos": activos})
        for st in info.get("sitios") or []:
            claves = list(dict.fromkeys(inv[p] for p in st["posiciones"] if p in inv))
            if not claves:
                continue
            suyos = [a for k in claves for a in por_clave[k]["atomos"] if a.get("elemento") != "H"]
            centro = [sum(a[e] for a in suyos) / len(suyos) for e in ("x", "y", "z")]
            radio = max(distancia_atomo(a, centro) for a in suyos) + CORTE_SITIO
            ocupantes = {}
            for r in candidatos:
                cerca = [a for a in r["atomos"] if a.get("elemento") != "H" and distancia_atomo(a, centro) < radio]
                n = sum(1 for k in claves if any(sistema_utils.distancia(a, b) < CORTE_SITIO for a in cerca
                                                 for b in por_clave[k]["atomos"] if b.get("elemento") != "H"))
                if n:
                    ocupantes[r["clave"]] = (r["resn"], n, r["tipo"])
            conf = [modelo["confianza"][k] for k in claves if modelo and k in modelo.get("confianza", {})]
            res["sitios"].append({
                "cadena": c, "acceso": acc, "ligando": st["ligando"], "copia": st.get("copia"),
                "cofactor": st["ligando"] in (info.get("cofactores") or []), "residuos": claves,
                "nota": st.get("nota"),
                "fuera": len(set(st["posiciones"]) - set(inv)), "homologa": hom,
                "conservados": sum(1 for p in st["posiciones"] if p in inv
                                   and _conservado(por_clave[inv[p]], seq_ref, p)),
                "ocupantes": [{"clave": k, "resn": v[0], "contactos": v[1]} for k, v in
                              sorted(ocupantes.items(), key=lambda x: -x[1][1]) if v[2] != "aditivo"],
                "aditivos": [f"{v[0]} {k}" for k, v in ocupantes.items() if v[2] == "aditivo"],
                "confianza": round(sum(conf) / len(conf), 1) if conf else None})
    # El mismo sitio con otro ligando (APP: Cu(2+) y Zn(2+) en las His 6, 13, 14 y la Tyr 10 de Abeta, el sitio 2 de
    # los dos): uno, con los dos ligandos (antes, dos puntos para los mismos residuos)
    juntos = {}
    for x in res["sitios"]:
        k = (x["cadena"], x["acceso"], x.get("copia"), tuple(x["residuos"]), bool(x["ocupantes"]))
        if k in juntos and x["ligando"] != juntos[k]["ligando"]:
            juntos[k].setdefault("tambien", []).append(x["ligando"])
            juntos[k]["cofactor"] = juntos[k]["cofactor"] or x["cofactor"]
            x["junto"] = True
        else:
            juntos.setdefault(k, x)
    res["sitios"] = [x for x in res["sitios"] if not x.pop("junto", False)]
    # Vacíos: un aviso por ligando (con las cadenas), si es cofactor o el modelo es predicho
    vacios = {}
    for x in res["sitios"]:
        if not x["ocupantes"]:
            vacios.setdefault((x["ligando"], x["copia"], x["acceso"]), []).append(x)
    # De dónde copiarlos (makep system review --transplant): la estructura de la misma proteína con más de ellos
    infos = [identificacion.get(c) or {} for c in cadenas]
    plantillas = plantillas_trasplante([codigo_ligando(lig) for lig, _, _ in vacios], infos)
    res["trasplante"] = [f"{c}={e}" for c, e in plantillas.items()]
    for (lig, copia, acc), lista_x in vacios.items():
        donde = ", ".join(tramos_claves(x["residuos"]) for x in lista_x)
        con = _estructuras_con(lig, [identificacion.get(x["cadena"]) or {} for x in lista_x])
        hom = lista_x[0]["homologa"]
        de = (f"in {acc} (reviewed homolog, {hom['identidad'] * 100:.0f}% identity: "
              f"{lista_x[0]['conservados']} of {len(lista_x[0]['residuos']) + lista_x[0]['fuera']} site residues "
              "conserved)" if hom else f"in UniProt {acc}")
        # lo que hace que un metal vacío no sea un aviso (sitio_que_falta): compartido entre las copias según la nota
        # de UniProt, o de un sitio de nucleótido o sustrato (no metálico) también vacío con el que comparte residuos
        es_metal = ligando_metalico(lig)
        compartido = es_metal and any(re.search(r"\bshared\b", x.get("nota") or "") for x in lista_x)
        # (un ion con menos de DADORES_SITIO residuos de la proteína: lo sujeta el sustrato, los fosfatos del GTP al
        # Mg2+ de KRAS. Un cluster o un ion con su sitio en la proteína no: el [4Fe-4S] de una radical SAM comparte
        # residuos con el sitio de la SAM, también vacío en un modelo, y es el cofactor que importa)
        suelto = bool(_RE_ION_UNIPROT.match(lig or "")) and all(
            len(x["residuos"]) + x["fuera"] < sistema_utils.DADORES_SITIO for x in lista_x)
        con_sustrato = [nombre_sitio(v[0]) for (l2, _, _), v in vacios.items() if suelto and not ligando_metalico(l2)
                        and any(set(x["residuos"]) & set(z["residuos"]) for x in lista_x for z in v)]
        texto = (f"{nombre_sitio(lista_x[0])} is not in the model: its binding site {de} ({donde}) is empty"
                 + (" (a predicted model has no ligands)" if modelo and not any(
                     x["aditivos"] for x in lista_x) else "")
                 + (f". UniProt says of it: {next(x['nota'] for x in lista_x if x.get('nota'))}. One copy alone does "
                    "not hold it" if compartido else "")
                 + (f". Its site shares residues with that of {', '.join(con_sustrato)}, also empty: the metal "
                    "without it is not a model, add both or none" if con_sustrato else "")
                 + (f". Structures of the same protein with {'it' if con[0] else 'ligands'}: "
                    + ", ".join(f"{e} ({' '.join(l)})" for e, l in con[1][:3]) if con[1] else ""))
        codigo_ = codigo_ligando(lig)
        pedido = f"{codigo_}={plantillas[codigo_]}" if codigo_ in plantillas else None
        if pedido:
            texto += f". To copy it from {plantillas[codigo_]}: review again with --transplant {pedido}"
        # metal: un sitio de un metal o un cluster (sitio_que_falta: con el aviso, un ! en CHECK IN)
        avisar(res, "empty_site", texto, nota=not (modelo or any(x["cofactor"] for x in lista_x)),
                sitios=lista_x, estructuras=con[1] if con[0] else [], trasplante=pedido, metal=es_metal,
                alcalino=bool(re.match(r"(Li|Na|K|Rb|Cs)\(", lig or "")), compartido=compartido,
                con_sustrato=con_sustrato)
    # Oligómero: lo que dice UniProt (SUBUNIT) o, si no dice nada, las estructuras de la misma proteína (la mayoría),
    # frente a las copias del modelo
    def entradas(c):  # las estructuras de la misma proteína de una cadena (las copias comparten alguna)
        info_c = identificacion.get(c) or {}
        return {h.get("entrada") for h in info_c.get("rcsb") or [] if misma_proteina(h, info_c)}
    hechos = set()
    for acc, info in uniprot.items():
        cadenas_acc = sorted({r["cadena"] for r in refs_todas if r.get("acceso") == acc})
        if not cadenas_acc or acc in hechos:
            continue
        suyas = set().union(*[entradas(c) for c in cadenas_acc])
        copias_de = sorted(set(cadenas_acc) | {c for c in cadenas if entradas(c) & suyas})
        hechos |= {r.get("acceso") for r in refs_todas if r["cadena"] in copias_de}
        m = oligomero_uniprot(info.get("subunidad"))
        if m:
            n, dice = m[0], f"UniProt {acc} says {m[1]}" + (f" (it also mentions {', '.join(m[2])})" if m[2] else "")
        else:
            estados = [int(x.group(1)) for c in cadenas_acc for h in (identificacion.get(c) or {}).get("rcsb") or []
                       if misma_proteina(h, identificacion.get(c) or {})
                       for x in [re.match(r"Homo (\d+)-mer", h.get("oligomero") or "")] if x]
            n = max(set(estados), key=estados.count) if estados else None
            if not n or estados.count(n) * 2 < len(estados) or n == 1:
                continue
            dice = (f"the structures of {acc} in the PDB are homo {n}-mers "
                    f"({estados.count(n)} of {len(estados)})")
        copias = len(copias_de)
        if not modelo and res.get("ensamblaje"):  # un cristal con su ensamblaje: ya lo dice la cabecera
            continue
        res["oligomero"] = {"acceso": acc, "uniprot": dice, "n": n, "copias": copias}
        res.setdefault("oligomeros", []).append(res["oligomero"])  # uno por proteína (oligomero: el último)
        if copias < n:
            entrada = plantilla_oligomero(n, [identificacion.get(c) or {} for c in cadenas_acc])
            pedido = f"oligomer={entrada}" if entrada else None
            if pedido:
                res["trasplante"] = [pedido] + [x for x in res.get("trasplante") or [] if x != pedido]
            avisar(res, "oligomer", f"{dice} and the model has {copias} cop{'y' if copias == 1 else 'ies'}: the other "
                                 f"{'copy is' if n - copias == 1 else 'copies are'} not simulated (interfaces and "
                                 "sites between copies)"
                    + (f". To build {'it' if n - copias == 1 else 'them'} from {entrada}: review again with "
                       f"--transplant {pedido}" if pedido else ""),
                    acceso=acc, uniprot=dice, n=n, copias=copias, cadenas=copias_de, trasplante=pedido)


_RE_ION_UNIPROT = re.compile(r"^([A-Z][a-z]?)\(\d?[+-]\)$")   # Zn(2+), Na(+): el nombre de un ion en UniProt
CCD_UNIPROT = {"[4Fe-4S] cluster": "SF4", "[2Fe-2S] cluster": "FES", "[3Fe-4S] cluster": "F3S", "heme": "HEM",
                "heme b": "HEM", "FAD": "FAD", "FMN": "FMN", "NAD(+)": "NAD", "NADP(+)": "NAP", "NADPH": "NDP",
                "S-adenosyl-L-methionine": "SAM", "GTP": "GTP", "GDP": "GDP", "ATP": "ATP", "ADP": "ADP",
                "pyridoxal 5'-phosphate": "PLP", "thiamine diphosphate": "TPP", "Mo-molybdopterin": "MTE"}
# Análogos que ocupan el mismo sitio en los cristales (GTP: GppNHp, GppCp, GTPγS...)
_ANALOGOS = {"GTP": {"GTP", "GNP", "GCP", "GSP", "GDP"}, "ATP": {"ATP", "ANP", "ACP", "AGS", "ADP"},
             "SAM": {"SAM", "SAH", "5AD", "MET"}, "NAD": {"NAD", "NAI"}, "NAP": {"NAP", "NDP"}, "FE": {"FE", "FE2"},
             "CU": {"CU", "CU1"}}


def ligando_metalico(nombre):
    """¿Es un metal o un cluster el ligando de UniProt? (Zn(2+), [4Fe-4S] cluster, heme...): las Cys de su sitio no
    forman disulfuros"""
    n = (nombre or "").lower()
    return bool(_RE_ION_UNIPROT.match(nombre or "")) or "cluster" in n or "heme" in n or n.startswith(("fe", "cu"))


def cisteinas_de_metales(fte):
    """{clave: ligando} de los residuos de los sitios de UniProt (o de la homóloga) de un metal o cluster"""
    return {k: nombre_sitio(x) + (f" ({x['acceso']})" if x.get("homologa") else "")
            for x in fte.get("sitios") or [] if ligando_metalico(x["ligando"]) for k in x["residuos"]}


def codigo_ligando(ligando):
    """El código del CCD de un ligando de UniProt ('[4Fe-4S] cluster' -> SF4, 'Zn(2+)' -> ZN) o None"""
    m = _RE_ION_UNIPROT.match(ligando or "")
    return m.group(1).upper() if m else CCD_UNIPROT.get(ligando)


def plantillas_trasplante(codigos, infos):
    """{código del CCD: entrada del PDB} de dónde copiar los ligandos que faltan (makep system review --transplant):
    la estructura experimental de la misma proteína (identity.json) que tiene más de ellos, con el código exacto
    (no un análogo), y entre esas la de mejor resolución. Los que no tiene, de la siguiente"""
    pendientes = {c for c in codigos if c}
    candidatas = [h for info in infos for h in info.get("rcsb") or []
                  if misma_proteina(h, info) and h.get("ligandos")]
    res = {}
    while pendientes and candidatas:
        mejor = max(candidatas, key=lambda h: (len(pendientes & set(h["ligandos"])), -(h.get("resolucion") or 99)))
        tiene = pendientes & set(mejor["ligandos"])
        if not tiene:
            break
        for c in sorted(tiene, key=codigos.index):
            res[c] = mejor["entrada"]
        pendientes -= tiene
    return {c: res[c] for c in codigos if c in res}


def plantilla_oligomero(n, infos):
    """La estructura experimental de la misma proteína (identity.json) que es un homo n-mero, la de mejor resolución:
    de ella se construyen las copias que le faltan al modelo (makep system review --transplant oligomer=...). None si
    no hay"""
    candidatas = [h for info in infos for h in info.get("rcsb") or []
                  if misma_proteina(h, info) and h.get("oligomero") == f"Homo {n}-mer"]
    if not candidatas:
        return None
    return min(candidatas, key=lambda h: h.get("resolucion") or 99)["entrada"]


def _estructuras_con(ligando, infos):
    """(¿con ese ligando?, [(entrada, ligandos)]): las estructuras de la misma proteína (de identity.json) que tienen
    el ligando de UniProt (o un análogo; un ion por su elemento) o, si no se sabe cuál es o ninguna lo tiene, las
    que tienen algún ligando (sin aditivos, aguas ni iones)"""
    import sistema_utils
    m = _RE_ION_UNIPROT.match(ligando)
    codigo_ = m.group(1).upper() if m else CCD_UNIPROT.get(ligando)
    buscados = _ANALOGOS.get(codigo_, {codigo_}) if codigo_ else set()
    con, otras = [], []
    for info in infos:
        for h in info.get("rcsb") or []:
            if not misma_proteina(h, info) or not h.get("ligandos"):
                continue
            if h["entrada"] in [e for e, _ in con + otras]:
                continue
            if buscados & set(h["ligandos"]):
                con.append((h["entrada"], sorted(h["ligandos"])))
            elif [l for l in h["ligandos"] if l not in sistema_utils.ADITIVOS and l not in sistema_utils.AGUAS_CCD
                  and l not in sistema_utils.IONES]:
                otras.append((h["entrada"], sorted(h["ligandos"])))
    return (True, con) if con else (False, otras)


def _fuentes_sitios(prot, cadenas, faltan, uniprot, identificacion, refs_todas):
    """(acceso, resumen de UniProt, cadena, {posición de UniProt: clave del modelo}, homóloga o None) de cada cadena:
    su UniProt (por las referencias) si tiene sitios o residuos catalíticos y, si no, los de la homóloga revisada de
    identity.json (portal: candidatas_homologas), alineando el modelo con su secuencia"""
    res = []
    for c in cadenas:
        rs = [r for r in prot if r["cadena"] == c]
        anotada = False
        for acc, info in uniprot.items():
            refs_c = [r for r in refs_todas if r["cadena"] == c and r.get("acceso") == acc]
            if not refs_c or not (info.get("sitios") or info.get("activos")):
                continue
            inv = {}
            for k, (_, u) in _mapa_uniprot(refs_c, rs, faltan.get(c, [])).items():
                if isinstance(k, str):
                    inv.setdefault(u, k)
            res.append((acc, info, c, inv, None))
            anotada = True
        hom = (identificacion.get(c) or {}).get("homologa")
        info = uniprot.get((hom or {}).get("acceso"))
        if anotada or not hom or not info or not info.get("secuencia"):
            continue
        seq = "".join(una_letra(r["resn"]) for r in rs)
        inv = {j + 1: rs[i]["clave"] for i, j in alinear(seq, info["secuencia"])}
        res.append((hom["acceso"], info, c, inv, hom))
    return res


def _disulfuros_uniprot(res, meta, prot, cadenas, faltan, uniprot):
    """res["disulfuros_uniprot"]: los disulfuros de UniProt de cada cadena (Disulfide bond, de su propia entrada por
    las referencias, no de una homóloga) con las claves del modelo, [{"a", "b"}], para el review: una tercera fuente,
    con la cabecera (SSBOND) y las otras copias, de los que se proponen hasta su.SS_DECLARADO Å. Un modelo predicho o
    un PDB sin cabecera no tienen SSBOND (consejo del 10/11/2026)"""
    res["disulfuros_uniprot"] = []
    for c in cadenas:
        rs = [r for r in prot if r["cadena"] == c]
        for acc, info in uniprot.items():
            refs_c = [r for r in meta.get("referencias", []) if r["cadena"] == c and r.get("acceso") == acc]
            if not refs_c or not info.get("disulfuros"):
                continue
            inv = {}
            for k, (_, u) in _mapa_uniprot(refs_c, rs, faltan.get(c, [])).items():
                if isinstance(k, str):
                    inv.setdefault(u, k)
            res["disulfuros_uniprot"] += [{"a": inv[x], "b": inv[y]} for x, y in info["disulfuros"]
                                          if x in inv and y in inv]


def _conservado(r, secuencia, posicion):
    """¿El residuo del modelo es el mismo aminoácido que el de UniProt (o la homóloga) en esa posición?"""
    return 0 < posicion <= len(secuencia) and \
        una_letra(r["resn"]) == secuencia[posicion - 1]


def distancia_atomo(a, p):
    return ((a["x"] - p[0]) ** 2 + (a["y"] - p[1]) ** 2 + (a["z"] - p[2]) ** 2) ** 0.5


def _clave(cadena, resi, icode=""):
    return f"{cadena or '_'}:{resi}{icode or ''}"


def sin_modelo_extremos(orden, primera=None, ultima=None):
    """Los residuos sin modelo de orden_cadena antes del primero del modelo (o de la clave primera) y después del
    último (o de ultima) -> ([(número, código)], [(número, código)])"""
    claves = [k for _, _, k in orden]
    i = claves.index(primera) if primera and primera in claves else next((j for j, k in enumerate(claves) if k),
                                                                         len(claves))
    j = claves.index(ultima) if ultima and ultima in claves else max((j for j, k in enumerate(claves) if k),
                                                                     default=-1)
    return ([(n, ic) for n, ic, k in orden[:i] if k is None], [(n, ic) for n, ic, k in orden[j + 1:] if k is None])


def numero_seqadv(x, r, mapa, uniprot):
    """El número de UniProt del residuo de un SEQADV (x; r = el residuo del modelo): el que dice si la secuencia de su
    UniProt tiene ahí ese residuo y, si no, el del alineamiento de la cadena (mapa de _mapa_uniprot, con el DBREF ya
    corregido) si ahí sí lo tiene. El receptor de andrógenos tiene repeticiones polimórficas (poli-Gln, poli-Gly) y
    cada entrada numera como la secuencia de su artículo: la Thr de T877A es la 878 de P10275, 2OZ7 dice THR 877 y
    2AX6 THR 876, y la misma mutación salía T877A en un proyecto y T876A en otro. Si no se puede comprobar, el suyo"""
    num = x.get("ref_num")
    seq = (uniprot.get(x.get("acceso")) or {}).get("secuencia")
    letra = una_letra(x.get("ref_resn"), None)
    if not seq or not letra or num is None or (0 < num <= len(seq) and seq[num - 1] == letra):
        return num
    ref_, u = (mapa or {}).get(r["clave"], (None, None))
    if ref_ and ref_.get("acceso") == x.get("acceso") and u is not None and 0 < u <= len(seq) and seq[u - 1] == letra:
        return u
    return num


def _residuo_en(uniprot, acceso, num):
    """'PHE' (el residuo de UniProt en esa posición) o '?'"""
    seq = (uniprot.get(acceso) or {}).get("secuencia") or ""
    letra = seq[num - 1] if num and 0 < num <= len(seq) else None
    return next((k for k, v in UNA_LETRA.items() if v == letra), "?") if letra else "?"  # los 20 van primero


def _corregir_dbref(refs, prot, faltan, uniprot):
    """Los DBREF desplazados (1CA2: PDB 2-261 = UniProt 1-259, y el 2 del PDB es la Ser 2 de UniProt): si con los
    números de UniProt que dan, los residuos del modelo no son los de su secuencia y con un desplazamiento pequeño
    (hasta 3) sí, se corrige. Devuelve (refs, [(cadena, acceso, desplazamiento, acierto antes, acierto después)])"""
    res, cambios = [], []
    for ref in refs:
        seq = (uniprot.get(ref.get("acceso")) or {}).get("secuencia")
        if not seq or ref.get("mapa") or ref["ref"][0] is None or ref["ref"][1] is None:
            res.append(ref)
            continue
        rs = [r for r in prot if r["cadena"] == ref["cadena"]]
        por_clave = {r["clave"]: r for r in rs}

        def acierto(d):
            r2 = dict(ref, ref=[ref["ref"][0] + d, ref["ref"][1] + d])
            pares = [(por_clave[k], u) for k, (_, u) in _mapa_uniprot([r2], rs, faltan.get(ref["cadena"], [])).items()
                     if isinstance(k, str)]
            return (sum(1 for r, u in pares if _conservado(r, seq, u)) / len(pares), len(pares)) if pares else (0, 0)
        antes, n = acierto(0)
        if n < 10 or antes >= 0.8:
            res.append(ref)
            continue
        mejor = max((d for d in range(-3, 4) if d), key=lambda d: acierto(d)[0])
        despues = acierto(mejor)[0]
        if despues >= 0.9 and despues - antes >= 0.3:
            res.append(dict(ref, ref=[ref["ref"][0] + mejor, ref["ref"][1] + mejor]))
            cambios.append((ref["cadena"], ref["acceso"], mejor, antes, despues))
        else:
            res.append(ref)
    return res, cambios


def _analizar_cadenas(an):
    """Las cadenas de proteína, sus referencias (DBREF, o por secuencia sin cabecera) y la isoforma"""
    datos, faltan, lista, meta, sin_cadena = an.datos, an.faltan, an.lista, an.meta, an.sin_cadena
    faltan = dict(faltan or {})
    datos = datos or {}
    uniprot = datos.get("uniprot") or {}
    prot = [r for r in lista if r["tipo"] == "proteina" and r["clave"] not in sin_cadena]
    for r in lista:  # los sin cadena principal, como los que no se ven (REMARK 465): su sitio en la secuencia
        if r["tipo"] == "proteina" and r["clave"] in sin_cadena:
            faltan[r["cadena"]] = list(faltan.get(r["cadena"], [])) + [(r["resn"], r["resi"], r.get("icode") or "")]
    cadenas = []
    for r in prot:
        if r["cadena"] not in cadenas:
            cadenas.append(r["cadena"])
    por_clave = {r["clave"]: r for r in prot}  # las diferencias son de la cadena: las aguas pueden tener esos números
    # Sin DBREF (un modelo sin cabecera): las referencias de cada cadena, de su secuencia (identity.json del portal)
    cabecera_propia = tiene_cabecera(meta)
    meta = sin_accesos_malos(meta)  # con un acceso que no lo es, la cadena queda como una sin DBREF (lo dice el portal)
    identidad = (datos.get("identidad") or {}).get("cadenas") or {}
    identificacion = {c: identidad[c] for c in cadenas if c in identidad}
    por_secuencia = bool(identificacion) and not accesos_uniprot(meta)  # sin DBREF a UniProt (5A0U: a sí misma)
    if por_secuencia:  # con DBREF (un modelo de AlphaFold DB) solo se usan sus estructuras parecidas
        refs, difs = [], []
        uniprot = dict(uniprot)
        for c in cadenas:
            info = identidad.get(c)
            if not info:
                continue
            u = uniprot.get(info.get("uniprot")) if info.get("uniprot") else None
            parcial = info.get("uniparc") or {}
            if u and u.get("secuencia"):
                r_, d_ = referencias_por_secuencia(c, [r for r in prot if r["cadena"] == c], info["uniprot"],
                                                   u.get("id"), u["secuencia"])
                # Una diferencia que es una mutación de ingeniería de la misma construcción en el PDB (G12D de 4DST)
                ingenieria = {}
                for h in info.get("rcsb") or []:  # la primera (la más parecida) que la tiene
                    if misma_proteina(h, info):
                        for m in h.get("mutaciones") or []:
                            ingenieria.setdefault(m, h.get("entrada"))
                for x in d_:
                    m = (f"{UNA_LETRA.get(x['ref_resn'], 'X')}{x['ref_num']}"
                         f"{una_letra(x['resn'])}") if x["ref_resn"] else None
                    entrada = ingenieria.get(m) or mutacion_cercana(m, ingenieria) if m else None
                    if entrada:
                        x["tipo"], x["como_en"] = "ENGINEERED MUTATION", entrada
                refs += r_
                difs += d_
            elif parcial.get("upi") and info.get("secuencia"):
                # Solo en UniParc (entradas que ya no están en UniProtKB): la misma secuencia entera, así que sus
                # extremos son los de la proteína
                upi, n = parcial["upi"], len(info["secuencia"])
                r_, _ = referencias_por_secuencia(c, [r for r in prot if r["cadena"] == c], upi, upi, info["secuencia"])
                refs += [dict(r, base=BASE_UNIPARC) for r in r_]
                uniprot.setdefault(upi, {"nombre": (parcial.get("nombres") or [None])[-1], "longitud": n,
                                         "tramos": {}, "inicios": [1], "finales": [n],
                                         "organismo": _especies(parcial.get("organismos") or [], 1)})
        meta = dict(meta, referencias=refs, diferencias=difs)
    # DBREF desplazados (1CA2): se corrigen con la secuencia de UniProt
    refs_ok, desplazados = _corregir_dbref(meta.get("referencias", []), prot, faltan, uniprot)
    if desplazados:
        meta = dict(meta, referencias=refs_ok)
    # DBREF a la canónica y el modelo es otra isoforma (isoforms.json del portal): esa cadena, por su secuencia con la
    # isoforma, con lo que dice el SEQADV (mutaciones de ingeniería, colas de expresión)
    de_isoforma = []
    for c, x in sorted(((datos.get("isoformas") or {}).get("cadenas") or {}).items()):
        u = uniprot.get(x.get("isoforma") or "")
        if c not in cadenas or not (u and u.get("secuencia")) or por_secuencia:
            continue
        r_, d_ = referencias_por_secuencia(c, [r for r in prot if r["cadena"] == c], x["isoforma"], u.get("id"),
                                           u["secuencia"])
        if not r_:
            continue
        seqadv = {(d["resi"], d.get("icode", "")): d for d in meta.get("diferencias") or [] if d["cadena"] == c}
        for d in d_:
            antes = seqadv.get((d["resi"], d.get("icode", "")))
            if antes and antes["tipo"] in EXTRA + ("ENGINEERED MUTATION",):
                d["tipo"] = antes["tipo"]
        meta = dict(meta, referencias=[r for r in meta.get("referencias", []) if r["cadena"] != c] + r_,
                    diferencias=[d for d in meta.get("diferencias", []) if d["cadena"] != c] + d_)
        de_isoforma.append((c, x))
    res = {"codigo": meta.get("codigo"), "titulo": meta.get("titulo"), "metodo": meta.get("metodo"),
           "resolucion": meta.get("resolucion"), "r_free": meta.get("r_free"), "ph_cristal": meta.get("ph"),
           "cristalizacion": meta.get("cristalizacion"),
           "avisos": [], "notas": [], "cadenas": {}, "mutaciones": [], "otras_diferencias": [], "extra": [],
           "extra_fuera": 0, "ensamblaje": None, "chains": None, "motivo_chains": None, "no_coincide": [],
           "nombres": {r["resn"]: meta["nombres"][r["resn"]] for r in lista
                       if r["tipo"] != "proteina" and r["resn"] in meta.get("nombres", {})},
           "hay_cabecera": cabecera_propia, "identificacion": identificacion, "por_secuencia": por_secuencia,
           "modelo": None, "sitios": [], "activos": [], "homologas": [], "oligomero": None, "remove_desordenados": [],
           "remove": [], "sin_uniprot": [], "extremos": {},
           "ligandos": {},
           "uniprot": {k: {"nombre": v["nombre"], "longitud": v["longitud"], "tramos": v["tramos"],
                           "organismo": v.get("organismo")} for k, v in uniprot.items()}, "productos": {}}
    an.cadenas, an.datos, an.de_isoforma, an.desplazados, an.faltan = cadenas, datos, de_isoforma, desplazados, faltan
    an.identificacion, an.meta, an.por_clave, an.por_secuencia = identificacion, meta, por_clave, por_secuencia
    an.prot, an.res, an.uniprot = prot, res, uniprot


def _notas_por_cadena(filas, cadenas):
    """[(texto, sus cadenas)]: la nota de cada cadena, y las que solo cambian en la cadena, en una que las nombra a
    todas (las cuatro de 1E9I daban cuatro iguales). filas: [(cadena, lo que va delante de 'chain A', el verbo con una,
    con varias, el resto)]"""
    juntas = {}
    for c, *partes in filas:
        cs = juntas.setdefault(tuple(partes), [])
        if c not in cs:
            cs.append(c)
    notas = []
    for (antes, una, varias, resto), cs in juntas.items():
        quien = f"chains {tramo_cadenas(cs, cadenas)} {varias}" if len(cs) > 1 else f"chain {cs[0]} {una}"
        notas.append((f"{antes}{quien} {resto}", cs))
    return notas


def _analizar_metodo(an):
    """Cómo se resolvió (RMN, resolución, pH de la cristalización), la isoforma y los DBREF corregidos"""
    cadenas, conjunto, de_isoforma, desplazados = an.cadenas, an.conjunto, an.de_isoforma, an.desplazados
    identificacion, meta, ph, por_secuencia, res = an.identificacion, an.meta, an.ph, an.por_secuencia, an.res
    # ---- cómo se resolvió
    metodo = (meta.get("metodo") or "").upper()
    res["nmr"] = None
    if "NMR" in metodo:
        nmr = meta.get("nmr") or _nmr_vacio(metodo)
        cond = condiciones_nmr(nmr)
        res["nmr"] = dict(nmr, cosolventes=cond["cosolventes"], mimeticos=cond["mimeticos"], conjunto=conjunto)
        avisar(res, "nmr", nota=True, texto=texto_modelo_nmr(nmr, conjunto))
        if conjunto and conjunto.get("tramos"):
            avisar(res, "nmr_spread", nota=True, texto=texto_dispersion_nmr(conjunto), tramos=conjunto["tramos"])
        otro = texto_muestra_nmr(cond)
        if cond["cosolventes"]:
            hel = [x["nombre"].split(" (")[-1].rstrip(")") for x in cond["cosolventes"] if x["efecto"] == "helices"]
            avisar(res, "nmr_sample", f"the NMR structure was solved in {otro}, not in water"
                   + (f" ({' and '.join(hel)} {'make' if len(hel) > 1 else 'makes'} helices more stable than they "
                      "are in water)" if hel else "")
                   + ". Simulated in water it starts from the conformation of another solvent, and it may unfold or "
                   "change (fine if that is what you want to see)", muestra=otro)
        elif cond["mimeticos"]:
            avisar(res, "nmr_sample", f"the NMR structure was solved in {otro} (a membrane mimetic): its "
                   "conformation is the one it has on or in a micelle or bilayer, and it may change in water "
                   "(membrane = no). See MEMBRANE", muestra=otro)
        partes = []
        if nmr.get("ph") is not None and ph is not None and abs(nmr["ph"] - ph) >= DIFERENCIA_PH:
            partes.append(f"the NMR sample was at pH {nmr['ph']:g} and it is protonated for pH {ph:g}: some states "
                          "can differ from those of the structure (fine if you want that pH)")
        if nmr.get("temperatura") is not None and abs(nmr["temperatura"] - TEMPERATURA_MD) >= DIFERENCIA_T:
            partes.append(f"the NMR data were recorded at {nmr['temperatura']:g} K and makep simulates at "
                          f"{TEMPERATURA_MD:g} K unless told otherwise (makep replicas --temperature)")
        if partes:
            avisar(res, "nmr_conditions", nota=True, texto=". ".join(x[0].upper() + x[1:] for x in partes))
    if meta.get("resolucion") and meta["resolucion"] > RESOLUCION_BAJA:
        avisar(res, "low_resolution", f"low resolution ({meta['resolucion']:g} Å): side chains, waters and ligand "
                "poses are less reliable")
    if meta.get("ph") is not None and ph is not None and abs(meta["ph"] - ph) >= DIFERENCIA_PH:
        avisar(res, "crystal_ph", f"crystallized at pH {meta['ph']:g} and protonated for pH {ph:g}: some states can "
                "differ from the crystal (fine if you want that pH)", nota=True)

    filas = []
    for c, x in de_isoforma:
        if x.get("inactiva") is not None:
            filas.append((c, "the DBREF of ", "names", "names", f"UniProt {x['canonica']}, which UniProt no longer has"
                          + (f" (it was split into or merged with {', '.join(x['inactiva'])})" if x["inactiva"] else "")
                          + f": {x['isoforma']} is used, the one closest to the sequence of the model"
                          + (f" ({x['distintos']} residues differ)" if x.get("distintos") else "")))
            continue
        filas.append((c, "", "is", "are", f"the isoform {x['isoforma']} of {x['canonica']}, not the canonical sequence "
                      f"of the DBREF ({x['distintos']} residues of the model differ from it): {x['isoforma']} is used"))
    for texto, cs in _notas_por_cadena(filas, cadenas):
        avisar(res, "isoform", texto, nota=True, cadenas=cs)
    # Varias UniProt que la secuencia de una cadena sin cabecera no distingue: se elige una (la de más estructuras) y
    # de ella salen la numeración, los sitios y las estructuras de la proteína
    empates = {}
    for c in cadenas:
        emp = empate_uniprot(identificacion[c]) if por_secuencia and c in identificacion else []
        if emp:
            empates.setdefault(tuple(x["acceso"] for x in emp), (emp, []))[1].append(c)
    for emp, cs in empates.values():
        avisar(res, "uniprot_tie", nota=True, cadenas=cs, texto=(
            f"chain{'s' if len(cs) > 1 else ''} {tramo_cadenas(cs, cadenas)} without a header: {texto_empate(emp)}, "
            f"so {emp[0]['acceso']} is used. Its numbering, binding sites and structures are the ones in this review. "
            "If the model is of another of them, review the entry it comes from, with its header (makep system "
            "review <code>)"))
    filas = [(c, "the DBREF of ", "is", "is", f"off by {abs(d)} (with its numbers, {antes * 100:.0f}% of the residues "
              f"of the model are the ones of {acc}, and {despues * 100:.0f}% with its UniProt numbers "
              f"{'+' if d > 0 else '-'} {abs(d)}): corrected") for c, acc, d, antes, despues in desplazados]
    for texto, cs in _notas_por_cadena(filas, cadenas):
        avisar(res, "dbref_shift", texto, nota=True, cadenas=cs)


def _analizar_referencias(an):
    """De qué parte de qué proteína es cada cadena (el mapa de números de UniProt)"""
    cadenas, faltan, meta, prot, res = an.cadenas, an.faltan, an.meta, an.prot, an.res
    # ---- cada cadena: de qué parte de qué proteína es
    mapas = {}
    for c in cadenas:
        rs = [r for r in prot if r["cadena"] == c]
        refs = [r for r in meta.get("referencias", []) if r["cadena"] == c]
        d = {"residuos": len(rs), "referencias": [{"base": r["base"], "acceso": r["acceso"], "id": r["id"],
                                                   "pdb": r["pdb"], "ref": r["ref"]} for r in refs]}
        antes, despues = sin_modelo_extremos(orden_cadena(rs, faltan.get(c, [])))
        d["sin_modelo_n"], d["sin_modelo_c"] = len(antes), len(despues)
        # primer y último residuo del modelo que son de la proteína (las colas no tienen número de UniProt)
        mapa = mapas[c] = _mapa_uniprot(refs, rs, faltan.get(c, []))
        mapeados = [mapa[r["clave"]][1] for r in rs if r["clave"] in mapa]
        d["uniprot"] = [mapeados[0], mapeados[-1]] if mapeados else [None, None]
        desfases = {r["ref"][0] - r["pdb"][0] for r in refs if r["ref"][0] is not None and r["pdb"][0] is not None}
        d["desfase"] = desfases.pop() if len(desfases) == 1 else None
        # Numeración de otra proteína (1VSN, como la papaína): el desfase de DBREF no vale para todos
        d["otra_numeracion"] = any(u - r["resi"] != d["desfase"] for r in rs if r["clave"] in mapa
                                   for u in [mapa[r["clave"]][1]]) if d["desfase"] is not None else False
        if d["otra_numeracion"]:
            d["desfase"] = None
        res["cadenas"][c] = d
    an.mapas, = mapas,


def _mismo(resn):
    """El residuo sin su variante (MISMO: MSE -> MET, HID -> HIS...)"""
    return MISMO.get(resn, resn)


def _microheterogeneidad(r):
    """Los nombres de residuo de las posiciones alternativas de r ("alternos", de su.residuos) si hay más de uno: la
    muestra tiene los dos (1EJG A:22, Pro y Ser) y se monta el de r["resn"]. Si no, []"""
    nombres = r.get("alternos") or []
    return nombres if len(nombres) > 1 else []


def _filas_microhet(r, filas):
    """De las filas de la cabecera (SEQADV) de la posición de r, con microheterogeneidad, las que valen para el residuo
    que se monta. Las suyas, con un solo nombre: el del fichero o, si no está, uno de MISMO (CYS y CSO, cada uno con su
    fila, daban dos diferencias). Sin ninguna suya, las del primero de los otros, y solo con residuo de UniProt: que
    otro sea un artefacto de clonación no dice que lo sea el que se monta (se proponía quitarlo, remove)"""
    nombres = [_mismo(n) for n in _microheterogeneidad(r)]
    suyas = [x for x in filas if not x["resn"] or _mismo(x["resn"]) == _mismo(r["resn"])]
    grupos = [[x for x in suyas if x["ref_resn"]], [x for x in suyas if not x["ref_resn"]]]
    if not suyas:
        grupos = [[x for x in filas if x["ref_resn"] and _mismo(x["resn"]) in nombres]]
    res = []
    for grupo in grupos:
        de_filas = [x["resn"] for x in grupo]
        res += [x for x in grupo if x["resn"] == (r["resn"] if r["resn"] in de_filas else de_filas[0])]
    return res


def texto_microheterogeneidad(clave, nombres, resn, fuera=None):
    """La nota de un residuo con microheterogeneidad (nombres: los de la muestra; resn: el de la posición alternativa
    de más ocupación). fuera: por qué no se monta ('chains', 'remove'), o None si se monta o aún no se sabe: entonces
    dice cuál se monta. Con fuera, que no se monta (antes 'is built' de un residuo en remove)"""
    cuantos = {2: "two", 3: "three"}.get(len(nombres), len(nombres))
    return (f"{clave} has {cuantos} residues in the sample (microheterogeneity): {y(nombres)}, and "
            + (f"{resn} is built (the alternate location with the highest occupancy)" if fuera is None else
               f"it is not built ({fuera})"))


def _analizar_diferencias(an):
    """Las diferencias con UniProt que están en el modelo (mutaciones, colas, conflictos) y la microheterogeneidad"""
    mapas, meta, por_clave, res, uniprot = an.mapas, an.meta, an.por_clave, an.res, an.uniprot
    # ---- diferencias con UniProt que están en el modelo
    de_posicion = {}  # las filas de cada residuo: con microheterogeneidad puede haber una por nombre
    for x in meta.get("diferencias", []):
        if x["resi"] is not None:
            de_posicion.setdefault(_clave(x["cadena"], x["resi"], x["icode"]), []).append(x)
    for x in meta.get("diferencias", []):
        if x["resi"] is None:  # deleción: residuo de UniProt que no está en el constructo
            if x["ref_resn"]:
                res["otras_diferencias"].append({"clave": None, "cadena": x["cadena"], "resn": "",
                                                 "ref_resn": x["ref_resn"], "ref_num": x["ref_num"],
                                                 "acceso": x["acceso"], "tipo": x["tipo"].lower() or "deletion"})
            continue
        clave = _clave(x["cadena"], x["resi"], x["icode"])
        r = por_clave.get(clave)
        if r is None:
            if not x["ref_resn"]:
                res["extra_fuera"] += 1
            continue
        en_fichero = [r["resn"]] + _microheterogeneidad(r)
        if x["resn"] and _mismo(x["resn"]) not in [_mismo(n) for n in en_fichero]:
            res["no_coincide"].append(f"{clave} is {r['resn']} in the file and {x['resn']} in the header")
            continue
        resn = x["resn"]
        if len(en_fichero) > 1:
            if x not in _filas_microhet(r, de_posicion[clave]):
                continue
            resn = r["resn"]
        if not x["ref_resn"]:  # cola de expresión, artefacto de clonación...
            res["extra"].append({"clave": clave, "resn": r["resn"], "tipo": x["tipo"].lower()})
            continue
        if _mismo(resn) == _mismo(x["ref_resn"]):
            continue  # MSE por MET y parecidos, o se monta el residuo de UniProt: no cambia la proteína
        dif = {"clave": clave, "cadena": x["cadena"], "resn": r["resn"], "ref_resn": x["ref_resn"],
               "ref_num": numero_seqadv(x, r, mapas.get(x["cadena"]), uniprot), "acceso": x["acceso"],
               "tipo": x["tipo"].lower(), "como_en": x.get("como_en")}
        if dif["ref_num"] != x["ref_num"]:
            dif["ref_num_seqadv"] = x["ref_num"]
        (res["mutaciones"] if "ENGINEERED" in x["tipo"] else res["otras_diferencias"]).append(dif)
    for r in an.prot:
        nombres = _microheterogeneidad(r)
        if nombres:
            # el hecho, como datos (clave, nombres, resn): sistema_job rehace la frase cuando sabe si se monta
            avisar(res, "microheterogeneity", texto_microheterogeneidad(r["clave"], nombres, r["resn"]), nota=True,
                   cadena=r["cadena"], clave=r["clave"], nombres=nombres, resn=r["resn"])
    for x in res["mutaciones"]:
        corta = mutacion_corta(x["ref_resn"], x["ref_num"], x["resn"])
        avisar(res, "mutation", f"engineered mutation {corta}: {x['clave']} is {x['resn']} and "
                f"{de_uniprot(x['acceso'])} has {x['ref_resn']}" + ("" if x["ref_num"] is None else f" {x['ref_num']}")
                + ": the run is of the mutant"
                + (f" (the SEQADV of the entry says {x['ref_resn']} {x['ref_num_seqadv']}, "
                   f"{mutacion_corta(x['ref_resn'], x['ref_num_seqadv'], x['resn'])}: it "
                   f"numbers another sequence of the protein, and {x['acceso']} has "
                   f"{_residuo_en(uniprot, x['acceso'], x['ref_num_seqadv'])} there)"
                   if x.get("ref_num_seqadv") is not None else "")
                + (f" (the model has no header: engineered in {x['como_en']}, the same construct in the PDB)"
                   if x.get("como_en") else ""), cadena=x["cadena"], clave=x["clave"], corta=corta)
    if res["extra"]:
        # las de los extremos se proponen fuera (remove, _analizar_extremos) y las de dentro de la cadena se simulan:
        # decía "simulated with it" también de las de remove. Las de los extremos
        # de una cadena identificada por parecido se quedan, y se dice por qué y cómo quitarlas (texto_sin_uniprot)
        colas = {r["clave"] for rs, i, j in _colas_extremos(an).values() for r in rs[:i] + rs[j:]}
        en_extremos = {r["clave"] for rs, i, j in _colas_extremos(an, todas=True).values() for r in rs[:i] + rs[j:]}
        guardados = [x for x in res["extra"] if x["clave"] in en_extremos - colas]
        resto = [x for x in res["extra"] if x["clave"] not in en_extremos - colas]
        partes = []
        if resto:
            tipos = sorted({"end residues not in UniProt (a tag or a cloning artifact)"
                            if x["tipo"] == EXTREMO_FUERA.lower() else x["tipo"] for x in resto})
            dentro = [x for x in resto if x["clave"] not in colas]
            destino = ("but simulated with it" if len(dentro) == len(resto) else
                       "proposed out (remove in system.conf)" if not dentro else
                       "the ones at the chain ends are proposed out (remove in system.conf), "
                       + ", ".join(f"{x['clave']} {x['resn']}" for x in dentro[:8])
                       + (" ..." if len(dentro) > 8 else "")
                       + f" {'is' if len(dentro) == 1 else 'are'} simulated with it (inside the chain)")
            partes.append(f"{', '.join(tipos)} in the model ({plural(len(resto), 'residue')}: "
                          + ", ".join(f"{x['clave']} {x['resn']}" for x in resto[:8])
                          + (" ..." if len(resto) > 8 else "") + f"): not part of the protein, {destino}")
        # (sin_uniprot: con qué rehacerlo si el remove de system.conf los deja fuera, sistema_job._propuesta)
        sin_uniprot = None
        if guardados:
            cs = list(dict.fromkeys(x["clave"].split(":")[0] for x in guardados))
            sin_uniprot = {"resto": partes[0] if partes else "", "orden": list(an.cadenas),
                           "guardados": [{"clave": x["clave"], "resn": x["resn"]} for x in guardados],
                           "comos": {c: (an.identificacion.get(c) or {}).get("como") for c in cs}}
            partes.append(texto_sin_uniprot(sin_uniprot["guardados"], sin_uniprot["comos"], an.cadenas))
        avisar(res, "tag", texto=". ".join(partes),
               cadenas=list(dict.fromkeys(x["clave"].split(":")[0] for x in res["extra"])), sin_uniprot=sin_uniprot)


def texto_parecido(comos, orden):
    """'an RCSB structure of the same protein' / 'A: an RCSB structure of the same protein, B: its peptides found in
    UniProtKB': cómo se identificaron por parecido esas cadenas ({cadena: como}), por cadenas si no es igual en todas"""
    por_como = {}
    for c, como in comos.items():
        por_como.setdefault(PARECIDO.get(como, "its sequence"), []).append(c)
    if len(por_como) == 1:
        return next(iter(por_como))
    return ", ".join(f"{tramo_cadenas(cs, orden)}: {t}" for t, cs in por_como.items())


def texto_sin_uniprot(guardados, comos, orden, fuera=None, caps=()):
    """El aviso de los residuos de los extremos que no se alinean de las cadenas identificadas por parecido (comos:
    {cadena: como}): se quedan, y por qué, que pueden ser de la proteína o una etiqueta, y cómo quitarlos. fuera: con
    un remove dado (--set remove: system.conf no lleva la línea comentada), las claves que ese remove deja fuera, y
    caps: los que pediría quitar los que se quedan (sistema_job._propuesta)"""
    cs = list(comos)
    quien = f"chain {cs[0]} was" if len(cs) == 1 else f"chains {tramo_cadenas(cs, orden)} were"
    lista = (f"end residues not in UniProt in the model ({plural(len(guardados), 'residue')}: "
             + ", ".join(f"{x['clave']} {x['resn']}" for x in guardados[:8]) + (" ..." if len(guardados) > 8 else "")
             + ")")
    porque = (f"{quien} matched to UniProt by similarity ({texto_parecido(comos, orden)}), not by "
              f"{'its' if len(cs) == 1 else 'their'} exact sequence")
    pueden = "They may be part of the protein (a designed protein, a construct) or they may be a tag"
    if fuera is None:
        return f"{lista}: kept, because {porque}. {pueden}. To leave them out, see the commented remove in system.conf"
    quedan = [x["clave"] for x in guardados if x["clave"] not in fuera]
    if not quedan:
        return f"{lista}: left out (remove in system.conf). {porque[0].upper()}{porque[1:]}. {pueden}"
    quitados = [x["clave"] for x in guardados if x["clave"] in fuera]
    return (f"{lista}: {tramos_claves(quedan)} kept, because {porque}. {pueden}. To leave them out, add them to remove "
            "in system.conf" + (f" and {', '.join(caps)} to caps" if caps else "")
            + (f". {tramos_claves(quitados)}: left out (remove in system.conf)" if quitados else ""))


def _analizar_ensamblaje(an):
    """El ensamblaje biológico (chains, copias por simetría)"""
    cadenas, lista, meta, res = an.cadenas, an.lista, an.meta, an.res
    # ---- ensamblaje biológico
    ens = meta.get("ensamblajes") or []
    if ens:
        e = next((x for x in ens if x.get("elegido")), None) or next((x for x in ens if x.get("autor")), ens[0])
        en_modelo = [c for c in e["cadenas"] if c in cadenas]
        bloques = e.get("bloques") or [{"cadenas": e["cadenas"], "copias": e["copias"],
                                        "simetria": e["copias"] - 1 if e["simetria"] else 0}]
        total = sum(len([c for c in b["cadenas"] if c in cadenas]) * b["copias"] for b in bloques)
        movidas = sum(len([c for c in b["cadenas"] if c in cadenas]) * b["simetria"] for b in bloques)
        de_simetria = [c for c in en_modelo if any(c in b["cadenas"] and b["simetria"] for b in bloques)]
        todas = {r["cadena"] for r in lista}
        fuera_fichero = [c for c in e["cadenas"] if c not in todas]  # 5A0U con solo la cadena A: G no está
        total += sum(len([c for c in b["cadenas"] if c in fuera_fichero]) * b["copias"] for b in bloques)
        quien = {"author": "authors", "software": e.get("programa") or "software",
                 "author_and_software": f"authors and {e.get('programa') or 'software'}"}[e["como"]]
        texto = f"biological assembly {e['id']}: {e.get('oligomero') or '?'} ({quien})"
        res["ensamblaje"] = {"id": e["id"], "oligomero": e.get("oligomero"), "cadenas": en_modelo,
                             "copias": e["copias"], "simetria": e["simetria"], "quien": quien, "total": total,
                             "movidas": movidas, "de_simetria": de_simetria, "fuera_fichero": fuera_fichero,
                             "otros": [{"id": x["id"], "cadenas": [c for c in x["cadenas"] if c in cadenas]}
                                       for x in ens if x is not e]}
        if e.get("trasplante"):  # las copias que hizo --transplant con su simetría
            res["ensamblaje"]["trasplante"] = e["trasplante"]
        if e.get("autor") and e.get("software") and e["autor"] != e["software"]:
            avisar(res, "assembly_authors", f"for the biological assembly the authors say {e['autor']} and "
                    f"{e.get('programa') or 'the software'} says {e['software']}", nota=True)
        if not en_modelo:
            if not any(c in todas for c in e["cadenas"]):  # están, pero no son proteína (el ADN de 1BNA): nada que decir
                res["no_coincide"].append(f"the chains of assembly {e['id']} ({', '.join(e['cadenas'])}) are not in "
                                          "the file")
        elif movidas or fuera_fichero:
            # obligado: el de los autores (con PISA o sin él), la unidad biológica de la entrada (el dímero de la Mpro
            # de 6LU7): un ! en CHECK IN, no opcional. El de un programa solo sigue opcional
            avisar(res, "assembly_symmetry", f"{texto} is made of {total} chains"
                    + (f", {movidas} of them {'a copy' if movidas == 1 else 'copies'} made with crystal symmetry (of "
                       f"{', '.join(de_simetria)})" if movidas else "")
                    + (f", and {', '.join(fuera_fichero)} {'is' if len(fuera_fichero) == 1 else 'are'} not in the file"
                       if fuera_fichero else "")
                    + f": the file has {', '.join(en_modelo)} as in the crystal"
                    + (f". --transplant oligomer={meta['codigo'].upper()}:{e['id']} builds the copies made with "
                       "crystal symmetry (review again with it)" if movidas and meta.get("codigo") else
                       " and makep does not build the rest") + ". The run would not be the whole assembly",
                    trasplante=f"oligomer={meta['codigo'].upper()}:{e['id']}" if movidas and meta.get("codigo")
                    else None, obligado=e["como"] != "software")
        elif set(en_modelo) < set(cadenas):
            # otras copias: ensamblajes con otras cadenas del fichero y ninguna de este
            otras = [x for x in ens if x is not e and set(x["cadenas"]) & set(cadenas)
                     and not set(x["cadenas"]) & set(e["cadenas"])]
            res["chains"] = ",".join(en_modelo)
            res["motivo_chains"] = (f"{texto}: {', '.join(en_modelo)}. The file has {', '.join(cadenas)}"
                                    + (" (other copies of it)" if otras else ""))
            avisar(res, "assembly_subset", f"{texto} is {', '.join(en_modelo)}, and the file has {', '.join(cadenas)}"
                                 + (f" (other copies: assembl{'y' if len(otras) == 1 else 'ies'} "
                                    f"{', '.join(x['id'] for x in otras)})" if otras else "")
                                 + f": chains = {res['chains']} proposed")
        else:
            res["ensamblaje"]["es_el_fichero"] = True
        for x in ens:  # los que proponen otra cosa (p.ej. el programa ve un tetrámero y los autores un dímero)
            if x is not e and set(x["cadenas"]) & set(en_modelo) and (set(x["cadenas"]) != set(e["cadenas"])
                                                                         or x.get("oligomero") != e.get("oligomero")):
                otro = {"author": "authors", "software": f"{x.get('programa') or 'software'} only",
                        "author_and_software": f"authors and {x.get('programa') or 'software'}"}[x["como"]]
                sim_x = sum(len([c for c in b["cadenas"] if c in cadenas]) * b["simetria"]
                            for b in x.get("bloques") or [])
                avisar(res, "assembly_other", f"assembly {x['id']} ({x.get('oligomero') or '?'}, {otro}) would be "
                        f"{', '.join(c for c in x['cadenas'] if c in cadenas)}"
                        + (f" and {'a copy' if sim_x == 1 else f'{sim_x} copies'} made with crystal symmetry"
                           + (f" (--transplant oligomer={meta['codigo'].upper()}:{x['id']} builds "
                              f"{'it' if sim_x == 1 else 'them'})" if meta.get("codigo") else "") if sim_x else ""),
                        nota=True)


def _por_parecido(an):
    """Las cadenas identificadas por parecido con UniProt (identidad_declarada, no): los residuos de sus extremos que
    no se alinean se quedan en el modelo (res["sin_uniprot"]), no son colas"""
    ident = getattr(an, "identificacion", None) or {}
    con_dbref = not getattr(an, "por_secuencia", False)
    return {c for c, x in ident.items() if not identidad_declarada(x, con_dbref)}


def _colas_extremos(an, todas=False):
    """Las colas de los extremos de cada cadena: los residuos de res["extra"] (etiquetas, artefactos de clonación)
    seguidos desde su principio o su final, los que se proponen fuera (remove). {cadena: (rs, i, j)}: rs, los residuos
    de la proteína de la cadena, y rs[:i] y rs[j:], sus dos colas. Una cadena identificada por parecido no tiene
    (_por_parecido), salvo con todas: los residuos de sus extremos que no se alinean, que se quedan"""
    extra = {x["clave"] for x in an.res["extra"]}
    parecido = set() if todas else _por_parecido(an)
    colas = {}
    for c in an.cadenas:
        rs = [r for r in an.prot if r["cadena"] == c]
        i, j = 0, len(rs)
        if c in parecido:
            colas[c] = (rs, i, j)
            continue
        while i < j and rs[i]["clave"] in extra:
            i += 1
        while j > i and rs[j - 1]["clave"] in extra:
            j -= 1
        colas[c] = (rs, i, j)
    return colas


def _analizar_extremos(an):
    """Las colas de los extremos (remove), los extremos (caps), lo más largo y lo más completo"""
    cadenas, datos, faltan, identificacion, meta = an.cadenas, an.datos, an.faltan, an.identificacion, an.meta
    res, uniprot = an.res, an.uniprot
    # ---- colas en los extremos (se proponen fuera) y extremos de cada cadena: ¿son los de la proteína?
    # En una cadena identificada por parecido, los residuos de los extremos que no se alinean se quedan
    # (res["sin_uniprot"], su remove comentado en system.conf) y el extremo de la cadena es el del modelo. Lo demás
    # (los extremos que se alinean, lo más largo) se mira como si no estuvieran
    colas, parecido = _colas_extremos(an, todas=True), _por_parecido(an)
    sin_decidir, cadenas_sin_decidir = [], []
    del_modelo, cadenas_de = {}, {}  # {acceso de UniProt: {número: la primera cadena que lo tiene}}, sus cadenas
    for c in cadenas:
        rs, i, j = colas[c]
        refs = [r for r in meta.get("referencias", []) if r["cadena"] == c]
        guardados = []
        for lado, tramo in (("N", rs[:i]), ("C", rs[j:])):
            if tramo:
                x = {"cadena": c, "desde": tramo[0]["resi"], "hasta": tramo[-1]["resi"],
                     "claves": [r["clave"] for r in tramo], "residuos": [f"{r['clave']} {r['resn']}" for r in tramo]}
                if c in parecido:
                    guardados.append(dict(x, lado=lado, como=(identificacion.get(c) or {}).get("como")))
                else:
                    res["remove"].append(x)
        res["sin_uniprot"] += guardados
        if i >= j:
            continue
        primero, ultimo = rs[i], rs[j - 1]
        mapa = _mapa_uniprot(refs, rs, faltan.get(c, []))
        for r in rs[i:j]:  # lo que tiene el modelo de cada UniProt (para las estructuras con más de ella)
            ref_, u_ = mapa.get(r["clave"], (None, None))
            if ref_ and u_ is not None:
                del_modelo.setdefault(ref_["acceso"], {}).setdefault(u_, c)
                cadenas_de.setdefault(ref_["acceso"], [])
                if c not in cadenas_de[ref_["acceso"]]:
                    cadenas_de[ref_["acceso"]].append(c)
        ref0, u0 = mapa.get(primero["clave"], (None, None))
        ref1, u1 = mapa.get(ultimo["clave"], (None, None))
        # Residuos de la proteína (con número de UniProt) del constructo que no se ven antes / después del modelo
        antes, despues = sin_modelo_extremos(orden_cadena(rs, faltan.get(c, [])), primero["clave"], ultimo["clave"])
        antes = [x for x in antes if ("falta",) + x in mapa]
        despues = [x for x in despues if ("falta",) + x in mapa]
        info0 = uniprot.get(ref0["acceso"]) if ref0 and ref0 is ref1 else None
        producto = producto_de(info0, u0, u1) if info0 and not (antes or despues) else None
        if producto:
            res["productos"][c] = dict(producto, acceso=ref0["acceso"])
        ext = {"N": _extremo(c, "N", primero, u0, ref0, len(antes), uniprot, producto),
               "C": _extremo(c, "C", ultimo, u1, ref1, len(despues), uniprot, producto)}
        # Una UniProt más larga con la misma secuencia, la de una estructura de la misma proteína (la CutC de 1128 de
        # la de 792): donde ella sigue, el extremo no es el de la proteína
        larga = _mas_larga_cadena(c, rs, primero, ultimo, len(antes), len(despues), identificacion.get(c), uniprot)
        if larga:
            v = uniprot[larga["acceso"]]
            u_n = uniprot.get(ref0["acceso"]) if ref0 else None
            u_c = uniprot.get(ref1["acceso"]) if ref1 else None
            mas = {"N": larga["N"] - u0 if u0 is not None and u_n else None,
                   "C": (v["longitud"] - larga["C"]) - (u_c["longitud"] - u1)
                   if u1 is not None and u_c and u_c.get("longitud") and v.get("longitud") else None}
            if any((k or 0) > 0 for k in mas.values()):
                cambiados = []
                for lado, ref_ in (("N", ref0), ("C", ref1)):
                    ev = larga["extremos"][lado]
                    if ev["artificial"] and not ext[lado]["artificial"] and (mas[lado] or 0) > 0:
                        ext[lado] = dict(ev, mas_larga=larga["acceso"], motivo=(
                            f"{ev['motivo']}: {larga['acceso']} is {ref_['acceso']} with {mas[lado]} more residues "
                            f"{'before' if lado == 'N' else 'after'}, the protein in "
                            f"{_lista_corta(larga['entradas'])}"))
                        cambiados.append(lado)
                inicio = (mas["N"] or 0) + 1  # dónde empieza en la larga la UniProt de la cadena
                res.setdefault("mas_larga", {})[c] = {
                    "acceso": larga["acceso"], "nombre": v.get("nombre"), "longitud": v.get("longitud"),
                    "entradas": larga["entradas"], "desde": larga["N"], "hasta": larga["C"],
                    "de": (ref0 or ref1 or {}).get("acceso"), "base_de": _base(ref0 or ref1),
                    "antes": mas["N"], "despues": mas["C"],
                    "met": bool((mas["N"] or 0) > 0 and (v.get("secuencia") or "")[inicio - 1:inicio] == "M"),
                    "inicio": inicio, "extremos": cambiados}
        # Un péptido corto que no está en UniProt (su DBREF es la propia entrada del PDB: el coactivador de 1XJ7, el
        # sustrato de 3CB8, la parte peptídica del N3 de 6LU7): uno sintético, casi siempre un trozo de una proteína
        # más larga, donde sus extremos no están cargados. Antes quedaban sin decidir y el build los montaba cargados
        n_cadena = len(rs[i:j])
        if ref0 and ref1 and _base(ref0) == _base(ref1) == "PDB" and n_cadena <= PEPTIDO_MAX:
            for lado in ("N", "C"):
                if ext[lado]["artificial"] is None:
                    ext[lado] = dict(ext[lado], artificial=True, peptido=n_cadena, motivo=(
                        f"{ext[lado]['clave']} is in chain {c}, a peptide of {plural(n_cadena, 'residue')} that is not "
                        f"in UniProt (its DBREF names the PDB entry itself): a synthetic one, as a rule a piece of a "
                        f"longer protein where its ends are not charged"))
        # Los extremos con residuos que no se alinean y se quedan: el del modelo, sin número de UniProt (sin cap). Si
        # el de después de ellos es artificial, quitarlos pide su cap (cap: lo dice la línea comentada de remove). tras:
        # ese extremo, el de la cadena si el remove de system.conf los deja fuera (sistema_job._propuesta)
        for x in guardados:
            lado = x["lado"]
            x["cap"], x["tras"] = bool(ext[lado]["artificial"]), ext[lado]
            r_ = rs[0] if lado == "N" else rs[-1]
            ref_, u_ = mapa.get(r_["clave"], (None, None))
            ext[lado] = _extremo(c, lado, r_, u_, ref_, 0, uniprot)
            if lado in ((res.get("mas_larga") or {}).get(c) or {}).get("extremos", []):
                res["mas_larga"][c]["extremos"].remove(lado)
        res["extremos"][c] = ext
        for lado, e in ext.items():
            if e["artificial"] is None and e["uniprot"] is not None:
                ref_ = ref0 if lado == "N" else ref1
                sin_decidir.append(f"{c}:{lado} ({_base(ref_)} {e['uniprot']})")
                cadenas_sin_decidir.append(c)
    # Otra estructura de la misma proteína con bastante más de ella resuelto: por si se quiere simular eso
    for acc, x in mas_completas(datos.get("cobertura"), {a: set(v) for a, v in del_modelo.items() if a not in FUSIONES},
                                meta.get("codigo")).items():
        m = x["mejor"]
        cs = cadenas_de[acc]
        res.setdefault("mas_completas", {})[acc] = x
        # si lo que tiene de más es sobre todo un péptido señal, de tránsito o un propéptido (un zimógeno), se dice
        mas_n = {n for a, b in m["mas"] for n in range(a, b + 1)}
        que = [f"the {_NOMBRE_TRAMO.get(t, t)} of UniProt" if mas_n == set(range(a, b + 1)) else
               f"mostly the {_NOMBRE_TRAMO.get(t, t)} {a}-{b} of UniProt"
               for t in ("signal", "transit peptide", "propeptide")
               for a, b in ((uniprot.get(acc) or {}).get("tramos") or {}).get(t, [])
               if a is not None and b is not None and 2 * len(mas_n & set(range(a, b + 1))) >= len(mas_n)]
        avisar(res, "more_complete", f"{m['entrada']} (chain {m['cadena']}, {_metodo_corto(m['metodo'])}, "
               f"{m['resolucion']:g} Å) has {m['n']} more residues of UniProt {acc} resolved than the model: "
               f"{texto_rangos(m['mas'])}" + (f", {que[0]}" if que else "")
               + f" (the model has {texto_rangos(x['modelo'])}, chain"
               f"{'s' if len(cs) > 1 else ''} {tramo_cadenas(cs, cadenas)}). To run that instead: makep system review "
               f"{m['entrada']}. The model is built as it is", nota=True, cadenas=cs)
    # Una nota por cada UniProt más larga: de qué cadenas, y los extremos que con ella dejan de ser los de la proteína
    for acc in dict.fromkeys(x["acceso"] for x in (res.get("mas_larga") or {}).values()):
        cs = [c for c, x in res["mas_larga"].items() if x["acceso"] == acc]
        x = res["mas_larga"][cs[0]]
        por_de = {}
        for c in cs:
            por_de.setdefault(res["mas_larga"][c]["de"], []).append(c)
        cortas = []
        for de, cs_de in por_de.items():
            y = res["mas_larga"][cs_de[0]]
            cortas.append(f"{y.get('base_de', 'UniProt')} {de} (chain{'s' if len(cs_de) > 1 else ''} "
                          f"{tramo_cadenas(cs_de, cadenas)}) with {texto_de_mas(y)}"
                          + (f" ({de} starts at its Met{y['inicio']}: another start of the same gene)" if y.get("met")
                             else ""))
        extremos = [f"{c}:{lado}" for c in cs for lado in res["mas_larga"][c]["extremos"]]
        avisar(res, "longer_uniprot", f"UniProt {acc} ({x.get('nombre') or '?'}, {x.get('longitud') or '?'} residues), "
               f"the protein in {_lista_corta(x['entradas'])}, has the same sequence as " + "; ".join(cortas).replace(
                   "; ", ", and as ") + (f": {', '.join(extremos)} {'are' if len(extremos) > 1 else 'is'} not "
                                         f"{'ends' if len(extremos) > 1 else 'an end'} of the protein (caps proposed)"
                                         if extremos else ""), nota=True, cadenas=cs)
    if sin_decidir:
        avisar(res, "ends_unknown", "not known whether these chain ends are the ones of the protein (no UniProt "
                "data in 00_source/" + (", or the DBREF names the PDB entry itself" if " (PDB " in
                                        ", ".join(sin_decidir) else "") + "): " + ", ".join(sin_decidir)
               + ". If the protein goes on (or a signal peptide or propeptide is not the reason), add them to caps",
               nota=True,
                cadenas=list(dict.fromkeys(cadenas_sin_decidir)))


def _analizar_predicho(an):
    """El modelo predicho o por homología y los sitios de unión de UniProt"""
    cadenas, faltan, identificacion, lista, meta = an.cadenas, an.faltan, an.identificacion, an.lista, an.meta
    prot, res, uniprot = an.prot, an.res, an.uniprot
    # ---- modelo predicho o por homología: lo que no es de un cristal y la confianza por residuo
    _analizar_modelo(res, meta, lista)
    # ---- sitios de unión de UniProt: ¿está su ligando (u otro) en el modelo? y el oligómero
    _analizar_sitios(res, meta, lista, prot, cadenas, faltan, uniprot, identificacion)
    # ---- los disulfuros de UniProt, con las claves del modelo (el review los propone como los de la cabecera)
    _disulfuros_uniprot(res, meta, prot, cadenas, faltan, uniprot)


def _analizar_ligandos(an):
    """Los ligandos (lo que dice el CCD) y la quinona del organismo"""
    cadenas, datos, lista, res, uniprot = an.cadenas, an.datos, an.lista, an.res, an.uniprot
    # ---- ligandos: lo que dice el diccionario de componentes (CCD), si el portal lo bajó
    ccd = datos.get("ccd") or {}
    for r in lista:
        if r["tipo"] not in ("ligando", "aditivo") or r["resn"] not in ccd:
            continue
        info = ccd[r["resn"]]
        d = res["ligandos"].setdefault(r["resn"], {"formula": info["formula"], "carga": info["carga"],
                                                   "smiles": info["smiles"], "nombre": info["nombre"],
                                                   "incompletos": [], "otra": False})
        hay = {a["nombre"] for a in r["atomos"]}
        pesados_r = {a["nombre"] for a in r["atomos"] if a.get("elemento") not in ("H", "D")}
        # una pose de docking con los nombres de otro programa, que su.nombres_ccd emparejó con el CCD por sus enlaces,
        # y los centros quirales con la otra configuración (ligandos.nombres_ccd)
        if r.get("renombrado"):
            avisar(res, "ligand_names", f"ligand {r['resn']} {r['clave']}: {r['renombrado']} (a docking pose?): matched "
                   f"to {r['resn']} of the CCD by its bonds, and built with the names of the CCD", nota=True,
                   resn=r["resn"], clave=r["clave"])
        if r.get("invertidos"):
            import ligandos  # aquí: va antes que fuente (tests/capas.py), pero solo lo usa esta función
            avisar(res, "ligand_stereo", f"ligand {r['resn']} {r['clave']} has {ligandos.texto_estereo(r)}: another "
                   f"molecule than {r['resn']} (a docking pose made from a SMILES without its stereochemistry?). Fix "
                   f"the pose, or give it the code of that stereoisomer. As it is, makep system build makes it and "
                   "makep min stops until you decide (--ignore-stereo-check)", resn=r["resn"], clave=r["clave"])
        # otra molécula con los mismos pesados (la testosterona con el código de la DHT): ligandos.otra_molecula
        if r.get("otra_molecula"):
            avisar(res, "ligand_other", f"ligand {r['resn']} {r['clave']} has the heavy atoms and bonds of {r['resn']} "
                   f"of the CCD, but it is another molecule: {', '.join(r['otra_molecula'])} (another double bond, an "
                   f"analogue with the code of {r['resn']}). Give it its own code (that of the CCD, if it has one) or "
                   "its parameters in [parameters]", resn=r["resn"], clave=r["clave"])
        if pesados_r and len(pesados_r & set(info["pesados"] + info["salientes"])) < 0.5 * len(pesados_r):
            d["otra"] = True  # otra molécula con ese nombre (MOL, LIG...) u otros nombres: no le faltan átomos
            continue
        faltan_at = [a for a in info["pesados"] if a not in hay]
        if faltan_at and info["pesados"]:
            d["incompletos"].append({"clave": r["clave"], "faltan": faltan_at, "total": len(info["pesados"])})
    for resn, d in res["ligandos"].items():
        for x in d["incompletos"][:4]:
            lista = f"{' '.join(x['faltan'][:8])}{' ...' if len(x['faltan']) > 8 else ''}"
            if len(x["faltan"]) > 0.5 * x["total"]:
                # más de la mitad: un trozo de otra molécula con su código, no una copia a la que le faltan átomos
                # (2AMA)
                avisar(res, "ligand_incomplete", f"ligand {resn} {x['clave']} has only "
                       f"{x['total'] - len(x['faltan'])} of the {x['total']} heavy atoms of {resn} in the CCD (it "
                       f"lacks {lista}): a copy mostly unresolved in the structure, or a fragment of another molecule "
                       f"with the code {resn} (then give it its own code). Its parameters have to match the atoms "
                       "that are there, or complete it first", resn=resn, clave=x["clave"])
                continue
            avisar(res, "ligand_incomplete", f"ligand {resn} {x['clave']} lacks {plural(len(x['faltan']), 'heavy atom')}"
                    f" of the CCD ({lista}): its "
                    "parameters have to match the atoms that are there, or complete it first", resn=resn,
                    clave=x["clave"])

    # ---- la quinona del organismo (menaquinona en Mtb): para las quinonas de las estructuras homólogas (HOMOLOGS)
    res["quinona"] = next((q for c in cadenas for ref in (res["cadenas"].get(c) or {}).get("referencias") or []
                           if ref.get("base") == "UNP" for q in [quinona_de(uniprot.get(ref.get("acceso")))] if q),
                          None)


# Lípidos, esteroles de membrana y detergentes del CCD: en una estructura sin datos de su membrana (sin UniProt, OPM ni
# PDBTM: 2RH1 sin red, con CLR y PLM), dicen que puede ser de membrana (auditoría del 05/11/2026). No UNL: es el
# "unknown ligand" del CCD (una densidad sin asignar, también en las solubles)
LIPIDOS_CRISTAL = {"CLR", "Y01", "PLM", "OLA", "OLB", "OLC", "MYR", "STE", "LDA", "BOG", "LMT", "DMU", "UND", "D10",
                   "C8E", "SDS", "CPS", "MPG", "1WV", "PCW", "PEE", "PEF", "PGW", "LHG", "3PE", "PC1", "CDL", "POV",
                   "PLC", "LPP", "9PE", "P5S", "PSC", "D12", "HTG",
                   "LI1", "SQU"}  # los de las arqueas: el lípido de éter y el escualeno de la bacteriorrodopsina (1C3W)


def es_lipido_cristal(r):
    """¿Es un lípido o un detergente del cristal (LIPIDOS_CRISTAL)? No el lípido del medio que en esta entrada es un
    ligando (sistema_utils.aplicar_medio): el OLC de una lipasa soluble no dice que sea de membrana"""
    import sistema_utils  # aquí, como en el resto de fuente
    return r["tipo"] in ("ligando", "aditivo") and r["resn"] in LIPIDOS_CRISTAL and not (
        r["tipo"] == "ligando" and r["resn"] in sistema_utils.RE_MEDIO)


def lipidos_cristal(lista):
    """{resn: copias} de los lípidos y detergentes (es_lipido_cristal) entre los ligandos y aditivos de la estructura"""
    lipidos = {}
    for r in lista:
        if es_lipido_cristal(r):
            lipidos[r["resn"]] = lipidos.get(r["resn"], 0) + 1
    return lipidos


def _analizar_membrana(an):
    """La membrana (orientación de OPM) y la composición: qué es la proteína de verdad en cada cadena"""
    cadenas, datos, faltan, lista, meta, prot, res = an.cadenas, an.datos, an.faltan, an.lista, an.meta, an.prot, an.res
    uniprot, = an.uniprot,
    # ---- membrana: UniProt (esta proteína y las revisadas de su familia, de otras especies) y PDBTM (esta estructura),
    # y OPM: la orientación se decide con los residuos que monta la propuesta (sus chains y las colas de remove), como
    # la decidirán el portal y el job (orientacion_build)
    res["evidencia_orientacion"] = evidencia_orientacion(meta, prot, faltan, datos, cadenas, res.get("modelo"))
    import sistema_utils
    quitar = [x for x in res["remove"] if not res["chains"] or x["cadena"] in res["chains"].split(",")]
    montados = sistema_utils.proteina_montada({"general": {"chains": res["chains"] or "all", "remove": ", ".join(
        f"{x['cadena']}:{x['desde']}-{x['hasta']}" for x in quitar)}}, lista)
    res["membrana"] = membrana(meta, prot, faltan, datos, cadenas, res["evidencia_orientacion"], montados)
    if res["membrana"] and res["membrana"]["aviso"]:
        avisar(res, "membrane", f"membrane protein ({res['membrana']['resumen']}): with membrane = no it is built in "
                             "water, without a membrane. review.txt, MEMBRANE")
    lipidos = lipidos_cristal(lista)
    if not res["membrana"] and lipidos:  # nada dice de su membrana, pero el cristal tiene lípidos o detergentes
        avisar(res, "lipids_no_membrane", "lipids or detergents in the structure ("
               + ", ".join(f"{k} x{v}" if v > 1 else k for k, v in sorted(lipidos.items())) + ") and no data on a "
               "membrane for it (UniProt, OPM, PDBTM): it may be a membrane protein, and it is built in water. "
               "Check it (a review with network brings that data)", nota=True)
    # ---- qué es la proteína de verdad en cada cadena, qué de ella no está y qué no es de ella (PROTEIN IN THE MODEL)
    res["composicion"] = composicion(meta, prot, faltan, uniprot, res, cadenas)
    avisar_fusiones(res, prot)
    return res


def analizar(meta, lista, faltan=None, ph=None, datos=None, conjunto=None, sin_cadena=()):
    """
    Lo que importa para la dinámica, comparado con lo que hay en el fichero (lista = sistema_utils.residuos; faltan
    = sistema_utils.faltan_465; datos = en_linea(00_source), si el portal los bajó; conjunto = conjunto_nmr, el
    modelo usado de una estructura de RMN y lo que se aparta cada residuo entre modelos; sin_cadena = las claves de
    los residuos sin cadena principal, que el review propone en remove: no cuentan como modelo, y el extremo de su
    cadena es el residuo de antes, el que lleva el cap). {"avisos": [texto], "notas":
    [texto], "cadenas": {c: {...}}, "mutaciones": [...], "extra": [...], "ensamblaje": {...} o None, "chains":
    propuesta o None, "motivo_chains": texto, "remove": [...], "extremos": {c: {"N": {...}, "C": {...}}},
    "ligandos": {resn: CCD}, ...}
    """
    an = SimpleNamespace(meta=meta, lista=lista, faltan=faltan, ph=ph, datos=datos, conjunto=conjunto,
                         sin_cadena=sin_cadena)
    _analizar_cadenas(an)
    _analizar_metodo(an)
    _analizar_referencias(an)
    _analizar_diferencias(an)
    _analizar_ensamblaje(an)
    _analizar_extremos(an)
    _analizar_predicho(an)
    _analizar_ligandos(an)
    return _analizar_membrana(an)


# Los tramos de UniProt que no son de la proteína madura: se cortan en la célula
CORTADOS = ("initiator methionine", "signal", "signal peptide", "transit peptide", "propeptide")
COPIA = 0.5           # dos cadenas de la misma proteína son copias si comparten la mitad de lo que tiene la menor
BASES_UNIPROT = ("UNP", "UNIPROT", BASE_UNIPARC)


def _estados_cadena(rs, refs, faltan_c, uniprot):
    """{acceso: {número de UniProt: ("modelo", clave) o ("falta", None)}} de una cadena: sus residuos del modelo y los
    del constructo que no se ven (REMARK 465). Los que no se ven y no numera el DBREF (una cadena numerada por su
    secuencia, la de una isoforma: 181-188 de 4DST) se numeran desde el vecino numerado si son el residuo de la
    secuencia de UniProt en ese número (una cola no lo es)"""
    orden = orden_cadena(rs, faltan_c)
    resn_falta = {(n, ic): resn for resn, n, ic in faltan_c}
    mapa = _mapa_uniprot(refs, rs, faltan_c)
    nums = []
    for n, ic, k in orden:
        x = mapa.get(k) if k else mapa.get(("falta", n, ic))
        nums.append((x[0]["acceso"], x[1]) if x and x[1] is not None else None)

    def encaja(acceso, u, n, ic):
        seq = (uniprot.get(acceso) or {}).get("secuencia") or ""
        resn = resn_falta.get((n, ic))
        return 1 <= u <= len(seq) and bool(resn) and una_letra(resn, None) == seq[u - 1]
    for paso, indices in ((1, range(len(orden))), (-1, range(len(orden) - 1, -1, -1))):
        for i in indices:
            n, ic, k = orden[i]
            j = i - paso
            if k or nums[i] or not 0 <= j < len(orden) or not nums[j]:
                continue
            if encaja(nums[j][0], nums[j][1] + paso, n, ic):
                nums[i] = (nums[j][0], nums[j][1] + paso)
    res = {}
    for (n, ic, k), x in zip(orden, nums):
        if x:
            res.setdefault(x[0], {}).setdefault(x[1], ("modelo", k) if k else ("falta", None))
    return res


def composicion(meta, prot, faltan, uniprot, res, cadenas):
    """Lo que es cada cadena a lo largo de su proteína (la de UniProt, o la más larga de la misma secuencia), con las
    copias de la misma proteína juntas: {"grupos": [{"acceso", "nombre", "longitud", "organismo", "base", "marco": [a,
    b], "sin_datos", "producto", "larga", "cortes": [[a, b, tipo]], "cadenas", "de": {c: acceso de la cadena},
    "desfase": {c: n}, "tramos": {c: [[a, b, estado, clave, clave]]}, "fusiones", "otras", "secuencia"}], "sin":
    [{"cadena", ...}]}. Estados: modelo, falta (en el constructo y sin coordenadas), fuera (no está en el constructo)
    y sin (no está en el modelo y no se sabe el constructo: un modelo predicho, un PDB sin cabecera)"""
    grupos, sin = {}, []
    indice = {r["clave"]: i for i, r in enumerate(prot)}  # el orden en el fichero: dos seguidos están unidos
    for c in cadenas:
        rs = [r for r in prot if r["cadena"] == c]
        refs = [r for r in meta.get("referencias", []) if r["cadena"] == c]
        fc = faltan.get(c, [])
        estados = _estados_cadena(rs, refs, fc, uniprot)
        accesos = [a for a in dict.fromkeys(r["acceso"] for r in refs if (r.get("base") or "").upper()
                                            in [b.upper() for b in BASES_UNIPROT]) if a in estados]
        propios = [a for a in accesos if a not in FUSIONES] or accesos
        if not propios:
            d = res["cadenas"].get(c) or {}
            sin.append({"cadena": c, "residuos": len(rs), "referencias": [f"{r['base'] or 'ref'} {r['acceso']}"
                                                                          for r in refs if r.get("acceso")],
                        "falta_n": d.get("sin_modelo_n", 0), "falta_c": d.get("sin_modelo_c", 0)})
            continue
        seq = (meta.get("secuencias") or {}).get(c)
        conocido = bool(seq) and len(seq) == len(rs) + len(fc)  # el constructo entero: modelo + REMARK 465
        larga = (res.get("mas_larga") or {}).get(c)
        for k, a in enumerate(propios):
            marco = larga["acceso"] if larga and larga.get("de") == a and larga.get("inicio", 1) >= 1 else a
            desfase = (larga["inicio"] - 1) if marco != a else 0
            g = grupos.setdefault(marco, {"acceso": marco, "cadenas": [], "de": {}, "desfase": {}, "estados": {},
                                          "conocido": {}, "fusiones": [], "otras": {}, "refs": {}})
            g["cadenas"].append(c)
            g["de"][c], g["desfase"][c], g["conocido"][c] = a, desfase, conocido
            g["estados"][c] = {u + desfase: e for u, e in estados[a].items()}
            g["refs"][c] = [r["ref"] for r in refs if r["acceso"] == a and r["ref"][0] is not None]
            if len(propios) > 1:  # una quimera de dos proteínas que no son de las que se funden para cristalizar
                g["otras"][c] = [x for x in propios if x != a]
            if k == 0:  # las colas del modelo, en tramos seguidos, van con la primera proteína de la cadena
                g.setdefault("principal", []).append(c)
                extra = {x["clave"]: x for x in res.get("extra") or []}
                tramo, previo = None, None
                for i, r in enumerate(rs):
                    if r["clave"] not in extra:
                        continue
                    if tramo is None or previo != i - 1:
                        tramo = {"cadena": c, "claves": [], "resn": [], "tipos": []}
                        g.setdefault("anadidos", []).append(tramo)
                    tramo["claves"].append(r["clave"])
                    tramo["resn"].append(r["resn"])
                    if extra[r["clave"]]["tipo"] not in tramo["tipos"]:
                        tramo["tipos"].append(extra[r["clave"]]["tipo"])
                    previo = i
                for f in accesos:
                    if f not in propios:
                        us = sorted(u for u, e in estados[f].items() if e[0] == "modelo")
                        ks = [estados[f][u][1] for u in us]
                        if ks:
                            g["fusiones"].append({"cadena": c, "acceso": f, "nombre": FUSIONES[f], "claves": [ks[0],
                                                  ks[-1]], "ref": [us[0], us[-1]], "n": len(us)})
    lista = []
    for marco, g in grupos.items():
        info = uniprot.get(marco) or {}
        larga = next((x for c in g["cadenas"] for x in [(res.get("mas_larga") or {}).get(c)]
                      if x and x["acceso"] == marco), None)
        productos = {c: (res.get("productos") or {}).get(c) for c in g["cadenas"]}
        producto = productos[g["cadenas"][0]]
        if not (producto and producto.get("acceso") == marco
                and all(p and (p["desde"], p["hasta"]) == (producto["desde"], producto["hasta"])
                        for p in productos.values())):
            producto = None
        hay = [u for e in g["estados"].values() for u in e]
        longitud = info.get("longitud")
        if producto:
            a, b = min([producto["desde"]] + hay), max([producto["hasta"]] + hay)
        elif longitud:
            a, b = 1, max([longitud] + hay)
        else:  # sin datos de UniProt (sin red): lo que dice el DBREF
            extremos = hay + [u + g["desfase"][c] for c in g["cadenas"] for r in g["refs"][c] for u in r
                              if u is not None]
            a, b = min(extremos), max(extremos)
        cs = g["cadenas"]
        estado = {c: {u: g["estados"][c].get(u, ("fuera" if g["conocido"][c] else "sin", None))
                      for u in range(a, b + 1)} for c in cs}
        cortes = sorted([x, y, t] for t in CORTADOS for x, y in (info.get("tramos") or {}).get(t, [])
                        if x is not None and y is not None and y >= a and x <= b)
        if info.get("met_fuera") and a == 1 and not any(x <= 1 <= y for x, y, _ in cortes):
            cortes.insert(0, [1, 1, "initiator methionine"])
        corte = {}
        for x, y, t in cortes:
            for u in range(max(x, a), min(y, b) + 1):
                corte.setdefault(u, [t, x, y])
        # Los tramos de la proteína: uno por cada cambio de lo que tiene alguna cadena (o de un tramo que se corta)
        modelo = {c: [u for u in range(a, b + 1) if estado[c][u][0] == "modelo"] for c in cs}
        segmentos = []
        for u in range(a, b + 1):
            clave = (tuple(estado[c][u][0] for c in cs), tuple(corte.get(u) or ()))
            if segmentos and segmentos[-1]["_clave"] == clave:
                segmentos[-1]["hasta"] = u
            else:
                segmentos.append({"_clave": clave, "desde": u, "hasta": u, "corte": corte.get(u)})
        for sg in segmentos:
            ests = sg.pop("_clave")[0]
            x, y = sg["desde"], sg["hasta"]
            sg["estados"] = dict(zip(cs, ests))
            sg["claves"] = {c: [estado[c][x][1], estado[c][y][1]] for c, e in zip(cs, ests) if e == "modelo"}
            # dónde está en la cadena lo que no está en el modelo: delante del primero, detrás del último o un hueco
            sg["lugar"] = {}
            for c, e in zip(cs, ests):
                if e == "modelo" or not modelo[c]:
                    continue
                if y < modelo[c][0]:  # el extremo del modelo: solo el tramo que lo toca
                    if y == modelo[c][0] - 1:
                        sg["lugar"][c] = ["N"]
                elif x > modelo[c][-1]:
                    if x == modelo[c][-1] + 1:
                        sg["lugar"][c] = ["C"]
                else:
                    antes = max(u for u in modelo[c] if u < x)
                    despues = min(u for u in modelo[c] if u > y)
                    ka, kb = estado[c][antes][1], estado[c][despues][1]
                    # seguidos en la cadena: un hueco. Si no, la cadena sigue por otros residuos (la lisozima T4 que
                    # sustituye 209-221 del receptor A2A en 3EML: A:208 va unida a A:1002 y A:1161 a A:222)
                    sg["lugar"][c] = ["hueco" if indice.get(kb) == indice.get(ka, -2) + 1 else "entre", ka, kb]
        # Cada cadena alineada con la secuencia entera (sequence.fasta): la letra del modelo (en minúscula si no es la
        # de UniProt), '-' en el constructo sin resolver y '.' lo que no está
        seq_marco = info.get("secuencia") or ""
        por_clave = {r["clave"]: r for r in prot}
        alineadas = {}
        for c in cs:
            letras = []
            for u in range(a, b + 1):
                est, k = estado[c][u]
                if est != "modelo":
                    letras.append("-" if est == "falta" else ".")
                    continue
                resn = por_clave[k]["resn"]
                letra = una_letra(resn)
                letras.append(letra.lower() if seq_marco and 1 <= u <= len(seq_marco) and seq_marco[u - 1] != letra
                              else letra)
            alineadas[c] = "".join(letras)
        # Las cadenas que tienen la misma parte de la proteína son copias, las que no (la cadena ligera y la pesada de
        # la trombina, del mismo precursor), partes distintas
        partes = []
        for c in cs:
            suyo = set(modelo[c])
            for p in partes:
                otro = set(modelo[p[0]])
                if suyo and otro and len(suyo & otro) >= COPIA * min(len(suyo), len(otro)):
                    p.append(c)
                    break
            else:
                partes.append([c])
        lista.append({"acceso": marco, "nombre": info.get("nombre"), "longitud": longitud,
                      "organismo": info.get("organismo"),
                      "base": BASE_UNIPARC if any(r.get("base") == BASE_UNIPARC for r in meta.get("referencias", [])
                                                  if r.get("acceso") == marco) else "UniProt",
                      "marco": [a, b], "sin_datos": not longitud, "producto": producto,
                      "larga": {k: larga.get(k) for k in ("de", "inicio", "met", "entradas", "base_de")} if larga
                      else None,
                      "longitud_de": {c: (uniprot.get(g["de"][c]) or {}).get("longitud") for c in cs},
                      "cortes": cortes, "cadenas": cs, "de": g["de"], "desfase": g["desfase"],
                      "segmentos": segmentos, "fusiones": g["fusiones"], "principal": g.get("principal") or [],
                      "partes": partes, "productos": _procesados(info),
                      "anadidos": g.get("anadidos") or [],
                      "otras": {c: [{"acceso": x, "nombre": (uniprot.get(x) or {}).get("nombre")} for x in xs]
                                for c, xs in g["otras"].items()},
                      "secuencia": info.get("secuencia"), "alineadas": alineadas})
    return {"grupos": lista, "sin": sin}


def avisar_fusiones(res, prot):
    """Una proteína fusionada para cristalizar (la lisozima T4 en el bucle entre TM5 y TM6 de un GPCR): un aviso, y
    quitarla como opción (avisar siempre y quitarla solo si se quiere). Con "quitar" (A:1002-1161) y
    "caps" (gaps, o el extremo de la cadena que queda: A:N)"""
    for g in (res.get("composicion") or {}).get("grupos") or []:
        for f in g.get("fusiones") or []:
            c, (k1, k2) = f["cadena"], f["claves"]
            claves = [r["clave"] for r in prot if r["cadena"] == c]
            if k1 not in claves or k2 not in claves:
                continue
            i, j = claves.index(k1), claves.index(k2)
            antes, despues = (claves[i - 1] if i > 0 else None), (claves[j + 1] if j + 1 < len(claves) else None)
            donde = (f"between {antes} and {despues}" if antes and despues else f"at the N end of chain {c}, before "
                     f"{despues}" if despues else f"at the C end of chain {c}, after {antes}")
            caps = "gaps" if antes and despues else f"{c}:N" if despues else f"{c}:C"
            avisar(res, "fusion", f"{f['nombre']} {k1}-{k2.split(':', 1)[1]} is fused into the chain {donde} to "
                   "crystallize it: in the crystal it holds the protein around it (in a GPCR, the cytoplasmic ends of "
                   "TM5 and TM6, and with them the state of the receptor), and in the run it does too. It stays in "
                   f"the run. To leave it out, uncomment the remove line with it in system.conf, with {caps} in caps "
                   "(the chain is cut there and the loop is not modelled)",
                   cadenas=[c], claves=[k1, k2], quitar=f"{k1}-{k2.split(':', 1)[1]}", caps=caps, nombre=f["nombre"])


_SEGURA = ("experiment", "")   # lo que vale como evidencia de la topología de una proteína
CRUZA_MEMBRANA = 17            # residuos: una hélice más corta (< 25 Å) no cruza el núcleo hidrofóbico (~30 Å)
# Un segmento transmembrana solo predicho que en el modelo está dentro del plegamiento (la hélice alfa5 de un dominio
# de la familia de Bcl-2 de 5TWA, 133-150, que los programas de predicción toman por transmembrana): cada residuo con
# al menos ENTERRADO_MIN CA en la media esfera de 13 Å hacia su CB (half-sphere exposure, Hamelryck 2005), y como
# mucho ENTERRADO_FUERA de ellos con menos de ENTERRADO_HSE. En los 30 casos de la orientación en la membrana, ningún
# segmento transmembrana pasa (los más tapados, la M2 del poro de GLIC: mínimo 11, 12 % por debajo de 20; la hélice 1
# de GLUT1: mínimo 2); la alfa5 de 5TWA: mínimo 19, 3 % por debajo de 20
ENTERRADO_HSE = 20
ENTERRADO_MIN = 15
ENTERRADO_FUERA = 0.1
RADIO_HSE = 13.0


def _cb_virtual(r):
    """El CB de un residuo (o donde estaría, de su N, CA y C: la Gly) -> (x, y, z) o None"""
    at = {a["nombre"]: (a["x"], a["y"], a["z"]) for a in r["atomos"]}
    if "CB" in at:
        return at["CB"]
    if not all(k in at for k in ("N", "CA", "C")):
        return None
    n, ca, c = at["N"], at["CA"], at["C"]
    b = [ca[i] - n[i] for i in range(3)]
    cc = [c[i] - ca[i] for i in range(3)]
    a = [b[1] * cc[2] - b[2] * cc[1], b[2] * cc[0] - b[0] * cc[2], b[0] * cc[1] - b[1] * cc[0]]
    return tuple(-0.58273431 * a[i] + 0.56802827 * b[i] - 0.54067466 * cc[i] + ca[i] for i in range(3))


def media_esfera(prot, claves, radio=RADIO_HSE):
    """{clave: CA de prot a menos de radio en la media esfera hacia su CB} de los residuos de claves (half-sphere
    exposure 'up', Hamelryck 2005: alto = la cadena lateral mira hacia la proteína)"""
    cas = [(r["clave"], a["x"], a["y"], a["z"]) for r in prot for a in r["atomos"] if a["nombre"] == "CA"]
    res = {}
    for r in prot:
        if r["clave"] not in claves:
            continue
        ca = next(((a["x"], a["y"], a["z"]) for a in r["atomos"] if a["nombre"] == "CA"), None)
        cb = _cb_virtual(r)
        if ca is None or cb is None:
            continue
        u = (cb[0] - ca[0], cb[1] - ca[1], cb[2] - ca[2])
        n = 0
        for k, x, y, z in cas:
            d = (x - ca[0], y - ca[1], z - ca[2])
            if k != r["clave"] and d[0] ** 2 + d[1] ** 2 + d[2] ** 2 < radio * radio and \
                    d[0] * u[0] + d[1] * u[1] + d[2] * u[2] > 0:
                n += 1
        res[r["clave"]] = n
    return res


def segmento_enterrado(prot, claves):
    """¿Están los residuos de claves (un segmento transmembrana del modelo) dentro del plegamiento? (ENTERRADO_*)"""
    v = list(media_esfera(prot, set(claves)).values())
    return bool(v) and min(v) >= ENTERRADO_MIN and sum(x < ENTERRADO_HSE for x in v) <= ENTERRADO_FUERA * len(v)


def _numero_autor(texto):
    try:
        return int(re.match(r"-?\d+", str(texto)).group())
    except (AttributeError, ValueError):
        return None


def estructuras_con_tramo(estructuras, desde, hasta, en_opm=(), buscadas=()):
    """Las estructuras del PDB de la proteína (estructuras_uniprot) que tienen todo el tramo desde-hasta de UniProt
    (un segmento de membrana que el modelo no tiene: la hélice 188-205 de BAK, en 7OFO y 7OFM), las de más tramo
    primero: [{"pdb", "metodo", "rangos", "opm": True (OPM la tiene) / False (se buscó y no) / None}]"""
    res = []
    for x in estructuras:
        if any(a <= desde and hasta <= b for a, b in x["rangos"]):
            res.append(dict(x, opm=True if x["pdb"] in en_opm else False if x["pdb"] in buscadas else None))
    return sorted(res, key=lambda x: (-max(b - a for a, b in x["rangos"]), x["pdb"]))


def membrana(meta, prot, faltan, datos, cadenas, evidencia=None, montados=None):
    """¿Va en una membrana y qué parte? None si nada lo dice. {"proteinas": [{acceso, cadenas, tipo, evidencia,
    lugares, segmentos y lípidos (con dónde caen en el modelo), familia, pdbtm, conclusion, zona, principal}],
    "pdbtm": hay datos de PDBTM, "sin_uniprot": {cadena: segmentos de PDBTM}, "aviso": la membrana es lo principal
    (todos sus sitios son membranas o cruza la membrana), "resumen": texto corto, "opm": la referencia de OPM elegida
    (residuos_opm), "orientacion": la decisión de orientacion_membrana}. evidencia: evidencia_orientacion; montados:
    los residuos de proteína que se montan con la propuesta (chains, remove), con los que se decide la orientación"""
    uniprot = datos.get("uniprot") or {}
    codigo = (meta.get("codigo") or "").upper()
    hay_pdbtm = codigo in (datos.get("rcsb") or {})
    pdbtm = {c: v for c, v in ((datos.get("rcsb") or {}).get(codigo) or {}).items() if c in cadenas}
    refs = meta.get("referencias", [])
    resi = {r["clave"]: r["resi"] for r in prot}
    opm = datos.get("opm") or {}
    decision = orientacion_membrana(opm, montados if montados is not None else prot, evidencia) \
        if opm.get("entradas") else None
    info_opm = decision["elegida"] if decision else None
    en_opm = {p for x in opm.get("entradas") or [] for p in [x["pdbid"]] + list(x.get("tambien") or [])}
    propia = bool(info_opm) and not info_opm["homologa"]
    proteinas, usados = [], set()
    for acc, info in uniprot.items():
        suyas = [c for c in cadenas if any(r["cadena"] == c and r.get("acceso") == acc for r in refs)]
        if not suyas:
            continue
        # número de UniProt -> residuo del modelo, por cadena (en una quimera, solo los de esta proteína)
        mapas = {}
        for c in suyas:
            rs = [r for r in prot if r["cadena"] == c]
            mapas[c] = {u: k for k, (ref, u) in _mapa_uniprot([r for r in refs if r["cadena"] == c
                                                               and r.get("acceso") == acc], rs,
                                                              faltan.get(c, [])).items() if isinstance(k, str)}
        en_pdbtm = {}
        for c in suyas:
            mios = {resi[k] for k in mapas[c].values()}
            tramos = [(a, b) for a, b in pdbtm.get(c, []) if any(_numero_autor(a) is not None and
                                                                  _numero_autor(a) <= n <= _numero_autor(b)
                                                                  for n in mios)]
            if tramos:
                en_pdbtm[c] = tramos
                usados.update((c, a, b) for a, b in tramos)
        opm_suyo = {}
        for c in suyas:
            mios = {resi[k] for k in mapas[c].values()}
            v = [n for n in (info_opm or {}).get("dentro", {}).get(c, []) if n in mios]
            if v:
                opm_suyo[c] = v
        m = info.get("membrana") or {}
        if not m.get("tipo") and not en_pdbtm and not (propia and opm_suyo):
            continue

        def en_modelo(desde, hasta):
            return {c: sorted(resi[k] for u, k in mapas[c].items() if desde <= u <= hasta) for c in suyas
                    if any(desde <= u <= hasta for u in mapas[c])}
        segmentos = [dict(sg, modelo=en_modelo(sg["desde"], sg["hasta"]) if sg["desde"] and sg["hasta"] else {})
                     for sg in m.get("segmentos", [])]
        for sg in segmentos:  # los que no están en el modelo: qué estructuras de la proteína los tienen
            if not sg["modelo"] and sg["desde"] and sg["hasta"]:
                sg["estructuras"] = estructuras_con_tramo(info.get("estructuras") or [], sg["desde"], sg["hasta"],
                                                          en_opm, opm.get("buscadas") or [])
        lipidos = [dict(x, modelo=en_modelo(x["pos"], x["pos"]) if x["pos"] else {}) for x in m.get("lipidos", [])]
        # las revisadas de la misma familia (otras especies), por tipo
        fam = (datos.get("familias") or {}).get(info.get("familia") or "")
        bajada = fam is not None
        fam = fam or {"proteinas": [], "completa": True}
        familia = [x for x in fam["proteinas"] if x["acceso"] != acc]
        por_tipo, seguras = {}, {}
        for x in familia:
            por_tipo.setdefault(x["membrana"]["tipo"], []).append(x)
            if x["membrana"]["evidencia"] in _SEGURA:
                seguras.setdefault(x["membrana"]["tipo"], []).append(x)
        tipo, ev = m.get("tipo"), m.get("evidencia", "")
        largos = [sg["hasta"] - sg["desde"] + 1 for sg in segmentos if sg["desde"] and sg["hasta"]]
        cortos = bool(largos) and max(largos) < CRUZA_MEMBRANA
        familia_periferica = bool(seguras.get("peripheral")) and not seguras.get("transmembrane")
        nota_familia = (f"the proteins of the same family where it is known are peripheral "
                        f"({len(seguras.get('peripheral', []))})")
        # conclusión: la evidencia más fuerte que haya
        zona = segmentos
        texto_opm = ""
        if info_opm and opm_suyo:
            texto_opm = {"transmembrane": "transmembrane", "peripheral": "monotopic (peripheral)"}.get(
                info_opm["tipo"], info_opm["tipo"] or "in the membrane")
        if propia and opm_suyo:
            final, corto = info_opm["tipo"] or "membrane", texto_opm.split(" (")[0]
            conclusion = f"{texto_opm}: OPM has this structure"
        elif en_pdbtm:
            final, conclusion = "transmembrane", "transmembrane: PDBTM finds membrane segments in this structure"
            corto = "transmembrane"
        elif info_opm and opm_suyo:
            final, corto = info_opm["tipo"] or "membrane", "probably " + texto_opm.split(" (")[0]
            h = info_opm["homologa"]
            ident = max(info_opm["identidad"][c] for c in opm_suyo)
            conclusion = (f"probably {texto_opm}: {info_opm['pdbid'].upper()} of the same "
                          f"{'protein' if (h or {}).get('misma') else 'family'} ({ident}% identity) "
                          f"is in OPM as {texto_opm.split(' (')[0]}, and the residues it puts in the membrane align with "
                          "these")
        elif tipo == "transmembrane" and cortos:
            final, corto = "peripheral", "probably monotopic"
            conclusion = (f"probably monotopic (peripheral): UniProt says transmembrane ({_EVIDENCIA_TEXTO[ev]}), "
                          f"but its segments ({min(largos)}-{max(largos)} residues) are too short to cross the "
                          "membrane: helices in its surface" + (f", and {nota_familia}" if familia_periferica else ""))
        elif tipo == "transmembrane" and ev != "prediction":
            final, conclusion = "transmembrane", f"transmembrane ({_EVIDENCIA_TEXTO[ev]} in UniProt)"
            corto = "transmembrane" + (" or monotopic" if familia_periferica else "")
            if familia_periferica:
                conclusion += f", although {nota_familia}: check it"
        elif tipo in ("peripheral", "lipid anchor") and ev != "prediction":
            final, conclusion = tipo, f"{tipo} ({_EVIDENCIA_TEXTO[ev]} in UniProt)"
            corto = tipo
            zona = [sg for sg in segmentos if sg["tipo"] == "intramembrane"]
        elif familia_periferica:
            final, corto = "peripheral", "probably monotopic"
            conclusion = ("probably peripheral (monotopic): " + ("the transmembrane segment of UniProt is only "
                                                                 "predicted" if tipo == "transmembrane" else
                                                                 "UniProt has no topology for it")
                          + f", and {nota_familia}")
        elif len(seguras.get("transmembrane", [])) >= 2 and \
                2 * len(seguras["transmembrane"]) >= sum(len(v) for v in seguras.values()):
            # la mayoría de las de la familia de las que se sabe (en la de la anhidrasa carbónica II, 1 de 80: no)
            final, corto = "transmembrane", "probably transmembrane"
            conclusion = (f"probably transmembrane: {len(seguras['transmembrane'])} proteins of the same family are, "
                          "where it is known")
        else:
            final = corto = tipo or "membrane"
            corto += " (predicted)" if ev == "prediction" else ""
            conclusion = f"{tipo or 'membrane'} ({_EVIDENCIA_TEXTO[ev]} in UniProt, nothing stronger)"
        # los segmentos de membrana de UniProt, todos fuera del modelo (el constructo soluble de una proteína anclada
        # por una hélice, BAK 23-186 de 5VWV sin la 188-205): la parte modelada es la soluble, como con un anclaje
        con_sitio = [sg for sg in segmentos if sg["desde"] and sg["hasta"]]
        soluble = (bool(con_sitio) and not any(sg["modelo"] for sg in con_sitio) and not en_pdbtm
                   and not (propia and opm_suyo))
        if soluble:
            conclusion += (f": its membrane segment{'s' if len(con_sitio) > 1 else ''} ("
                           + ", ".join(f"{sg['desde']}-{sg['hasta']}" for sg in con_sitio)
                           + f") {'are' if len(con_sitio) > 1 else 'is'} not in the model, so the modelled part is the "
                           "soluble one")
            con = list(dict.fromkeys(x["pdb"].upper() for sg in con_sitio for x in sg.get("estructuras") or []))
            if con:
                conclusion += (f". The PDB has {'it' if len(con_sitio) == 1 else 'them'} in "
                               + ", ".join(con[:4]) + (" ..." if len(con) > 4 else ""))
            corto += " with only its soluble part in the model"
        # Un segmento transmembrana del que el modelo solo tiene un trozo, demasiado corto para cruzar la bicapa (el
        # péptido Abeta42 de 1IYT, 672-713 de APP, tiene 12 de los 21 residuos de 702-722): lo que se sabe de la
        # proteína entera no es del modelo. Antes se avisaba de una proteína de membrana. Solo lo de esta estructura
        # (PDBTM, OPM) dice otra cosa: los residuos que otra de OPM pone en el núcleo, por alineamiento, son los de esa
        # (7B3J, APP 672-726 en una bicapa, pone 20 de 1IYT, con los de la interfase), no dicen si el modelo la cruza
        def en_el_modelo(sg):
            return max((len(v) for v in sg["modelo"].values()), default=0)
        tms = [sg for sg in con_sitio if sg["tipo"] == "transmembrane" and sg["modelo"]]
        parcial = (bool(tms) and all(en_el_modelo(sg) < min(CRUZA_MEMBRANA, sg["hasta"] - sg["desde"] + 1)
                                     for sg in tms)
                   and not en_pdbtm and not (propia and opm_suyo))
        # Los segmentos transmembrana del modelo, todos solo predichos, y esta estructura sin membrana: PDBTM no ve
        # ningún segmento en ella, o cada uno está dentro del plegamiento (la alfa5 de la familia de Bcl-2 en 5TWA,
        # 133-150 de Q967D2, predicha como transmembrana). Antes: "membrane protein" con aviso
        predichos = [sg for sg in tms if sg.get("evidencia") == "prediction"]
        plegado, por_pdbtm = False, False
        if not parcial and predichos and len(predichos) == len(tms) and not en_pdbtm and not (propia and opm_suyo):
            por_pdbtm = hay_pdbtm
            plegado = por_pdbtm or all(
                segmento_enterrado(prot, [mapas[c][u] for u in range(sg["desde"], sg["hasta"] + 1) if u in mapas[c]])
                for sg in predichos for c in sg["modelo"])
        if plegado:
            varios = len(predichos) > 1
            tramos_ = ", ".join(f"{sg['desde']}-{sg['hasta']} ("
                                + ", ".join(f"{c}:{_tramos(v)}" for c, v in sg["modelo"].items()) + ")"
                                for sg in predichos)
            conclusion += (". But " + ("PDBTM finds no membrane segment in this structure, which has its predicted "
                                       f"segment{'s' if varios else ''} {tramos_}" if por_pdbtm else
                                       f"in the model its predicted segment{'s' if varios else ''} {tramos_} "
                                       f"{'are' if varios else 'is'} inside the fold (every residue with its side "
                                       "chain towards the protein)")
                           + ": a helix of the soluble fold that the prediction takes for a transmembrane one. As "
                             "modelled, it is soluble")
            corto += ", soluble in the model"
        if parcial:
            sg = max(tms, key=en_el_modelo)
            c, nums = max(sg["modelo"].items(), key=lambda x: len(x[1]))
            conclusion += (f". But the model has only {len(nums)} residues of its transmembrane segment "
                           f"{sg['desde']}-{sg['hasta']} ({c}:{_tramos(nums)}): too few to cross a bilayer (it takes "
                           f"{CRUZA_MEMBRANA} or more), so as modelled it is not a transmembrane protein (it may lie "
                           "on a membrane or partly in it)")
            corto += ", with only part of its membrane segment in the model"
        if final == "lipid anchor":
            fuera = [x for x in lipidos if not x["modelo"]]
            if fuera:
                conclusion += (f": the anchor ({', '.join(str(x['pos']) for x in fuera)}) is not in the model"
                               + (", so the modelled part is the soluble one" if len(fuera) == len(lipidos) else ""))
        por_cadena = {}
        if info_opm and opm_suyo and (propia or not en_pdbtm):
            por_cadena = {c: _tramos(v) for c, v in opm_suyo.items()}
        elif en_pdbtm:
            for c, v in en_pdbtm.items():
                por_cadena[c] = ", ".join(f"{a}-{b}" for a, b in v)
        else:
            for sg in zona:
                for c, nums in sg["modelo"].items():
                    por_cadena.setdefault(c, []).extend(nums)
            por_cadena = {c: _tramos(v) for c, v in por_cadena.items()}
        # ¿es la membrana lo principal? (si también está en el citoplasma, el lisosoma... en agua es lo normal)
        # (membrana por el término de UniProt, en_bicapa: el espacio intermembrana del citocromo c no lo es)
        sitios = [l for l in m.get("lugares", []) if l["lugar"]]
        principal = not soluble and not parcial and not plegado and (final == "transmembrane"
                                     or (bool(sitios) and all(en_bicapa(l) for l in sitios))
                                     or (propia and bool(opm_suyo) and not sitios))  # OPM la tiene y UniProt no dice
        otros = sorted({l["lugar"] for l in sitios if not en_bicapa(l)})
        if otros and final != "transmembrane":
            conclusion += f". It is also in {', '.join(otros)}: in water is the usual"
        if otros and final == "membrane" and corto == "membrane" and not segmentos and not lipidos:
            # "membrane" a secas (sin topología, segmentos ni anclaje) y también en el citoplasma: la anhidrasa
            # carbónica II de 1CA2 salía "P00918 membrane: built in water", y es citosólica
            corto = "soluble, also reported at a membrane"
        orden_tipo = {final: 0}
        conocidas = sorted([x for xs in seguras.values() for x in xs if x["membrana"]["tipo"]],
                           key=lambda x: (orden_tipo.get(x["membrana"]["tipo"], 1), not x["pdb"]))
        proteinas.append({"acceso": acc, "nombre": info.get("nombre"), "cadenas": suyas, "tipo": final, "corto": corto,
                          "opm": bool(opm_suyo), "fuente_zona": ("OPM" if opm_suyo and (propia or not en_pdbtm)
                                                                 else "PDBTM" if en_pdbtm else ""),
                          "evidencia": ev, "lugares": m.get("lugares", []), "segmentos": segmentos,
                          "lipidos": lipidos, "pdbtm": en_pdbtm, "conclusion": conclusion, "principal": principal,
                          "parcial": parcial, "plegado": plegado,
                          "zona": [f"{c}:{v}" for c, v in por_cadena.items() if v],
                          "familia": {"id": info.get("familia"), "total": len(familia), "completa": fam["completa"],
                                      # pedida: si el portal la pide (sistema_red.bajar_datos, con la misma prueba).
                                      # Una proteína que está aquí solo por OPM o PDBTM, no
                                      "bajada": bajada, "pedida": bool(m.get("tipo")),
                                      "tipos": {str(t): [len(xs), len(seguras.get(t, []))]
                                                for t, xs in por_tipo.items()},
                                      "conocidas": [{"acceso": x["acceso"], "organismo": x["organismo"],
                                                     "tipo": x["membrana"]["tipo"], "pdb": x["pdb"][:3],
                                                     "lado": next((l["lado"] for l in x["membrana"]["lugares"]
                                                                   if l["lado"]), None)} for x in conocidas[:6]]}})
    sin_uniprot = {}
    for c, v in pdbtm.items():
        resto = [(a, b) for a, b in v if (c, a, b) not in usados]
        if resto and not any(c in p["cadenas"] for p in proteinas):
            sin_uniprot[c] = resto
    if not proteinas and not sin_uniprot:
        return None
    resumen = ", ".join(f"{p['acceso']} {p['corto']}" for p in proteinas) or "PDBTM finds membrane segments"
    return {"proteinas": proteinas, "pdbtm": hay_pdbtm, "sin_uniprot": sin_uniprot, "resumen": resumen,
            "aviso": bool(sin_uniprot) or any(p["principal"] for p in proteinas),
            "opm": info_opm, "opm_buscadas": (opm or {}).get("buscadas") if opm else None, "orientacion": decision}
