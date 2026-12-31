# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Lo que se lee de una producción de Amber en disco, sin enviar nada: la serie de bloques de una carpeta
(serie_estandar, detectar_serie, bloques_hechos, restart_de), el sub_prod.sh (leer_sub), el mdin (tol_mdin, dt_mdin,
cambios_mdin, el eco de una salida), la huella de un top y de una salida (huella_top, huella_salida,
coincide_huella), los tops cercanos y el tiempo de un bloque (segundos_salida). Lo usan makep prod, replicas, status y
el menú. Estaba en prod.py, el comando: los comandos lo importan de aquí, hacia abajo.
"""

import datetime
import glob
import os
import re
import sys

if __package__ in (None, ""):
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    from modulos.config import JOBS_PATH
else:
    from .config import JOBS_PATH

if JOBS_PATH not in sys.path:
    sys.path.insert(0, JOBS_PATH)
from utils import (CLAVES_PROTOCOLO, filtrar_chunks, ficheros, es_top_stripeado, _seccion_top,  # noqa: E402
                   EXT_TOP, EXT_RESTART, EXT_TRAYECTORIA, valor_namelist)


SUB_PROD = "sub_prod.sh"
JOBS_FILE = "prod_jobs.txt"   # IDs de la última cadena enviada (para makep status)
REGISTRO = "prod_blocks.txt"  # una línea por bloque: job, nodo, top, sha256 de top/mdin/partida, semilla, programa, GPU
REGISTRO_ANTIGUO = "prod_bloques.txt"  # el nombre de antes: en una carpeta que ya lo tiene se sigue usando


def registro_de(carpeta="."):
    """Ruta del registro de bloques de esa carpeta: prod_bloques.txt si es el que hay (dinámicas de antes)"""
    nuevo, viejo = os.path.join(carpeta, REGISTRO), os.path.join(carpeta, REGISTRO_ANTIGUO)
    return viejo if os.path.exists(viejo) and not os.path.exists(nuevo) else nuevo


def tol_mdin(texto):
    """tol de SHAKE de un mdin (Å), o None si no la pone (la de Amber, 0,00001)"""
    return valor_namelist(texto, "tol")


def dt_mdin(texto):
    """dt de un mdin (ps) o None (como lo lee Fortran: DT=2.0d-3 también, valor_namelist)"""
    return valor_namelist(texto, "dt")


def temperatura_mdin(texto):
    """temp0 de un mdin (K) o None"""
    return valor_namelist(texto, "temp0")


def serie_estandar(nombre):
    """Nombres de los bloques de makep prod: <nombre>_md1.x, <nombre>_md1.rst, <nombre>_md1.o"""
    return {"prefijo": f"{nombre}_md", "ancho": 1, "ext_x": ".x", "ext_rst": ".rst", "ext_out": ".o"}


def nombre_bloque(serie, n, ext):
    """block_ + 41 -> block_041<ext> (con el relleno de ceros de la serie)"""
    return f"{serie['prefijo']}{n:0{serie['ancho']}d}{ext}"


def numero_bloque(serie, fichero):
    """Número de bloque de un fichero de trayectoria de la serie, o None"""
    m = re.fullmatch(rf"{re.escape(serie['prefijo'])}(\d+){re.escape(serie['ext_x'])}", fichero)
    return int(m.group(1)) if m else None


def bloques_hechos(serie):
    """Números de bloque con trayectoria no vacía (lo que concatena fulltraj)"""
    hechos = []
    for f in glob.glob(f"{glob.escape(serie['prefijo'])}*{serie['ext_x']}"):
        n = numero_bloque(serie, f)
        if n is not None and os.path.getsize(f) > 0:
            hechos.append(n)
    return sorted(hechos)


def candidatos_restart(serie, n):
    """Restart de un bloque ya hecho: se prueban estos nombres (el primero que exista)"""
    bases = [nombre_bloque(serie, n, "")]
    if serie["ancho"] > 1:
        bases.append(f"{serie['prefijo']}{n}")
    if serie["prefijo"].endswith("_md"):
        bases.append(f"md{n}")
    return [f"{base}{ext}" for base in bases for ext in EXT_RESTART]


def restart_de(serie, n):
    """Restart del bloque n (para seguir desde él), o None"""
    for f in candidatos_restart(serie, n):
        if os.path.isfile(f) and os.path.getsize(f) > 0:
            return f
    return None


def salida_de(serie, n):
    """Salida de Amber (mdout) del bloque n, o None"""
    base = nombre_bloque(serie, n, "")
    for ext in (".out", ".o", ".mdout", ".log"):
        if os.path.isfile(base + ext) and os.path.getsize(base + ext) > 0:
            return base + ext
    return None


def trozos():
    """Trayectorias de dinámica de la carpeta (lo que concatenaría fulltraj; sin las de la equilibración, que
    filtrar_chunks quita: con <x>_eq_heat.x en la carpeta y ningún bloque aún, no son otra serie)"""
    return sorted(filtrar_chunks(ficheros(EXT_TRAYECTORIA)))


def detectar_serie(nombre):
    """
    Cómo se llaman los bloques de la carpeta, para seguir con los mismos nombres:
    - vacía o con <nombre>_mdN.x (hechos por makep prod) -> la serie estándar
    - todos los trozos con el mismo <prefijo><número><ext> (block_001.nc, block_002.nc...) -> esa serie
      (la de otro protocolo, que makep prod alarga con los mismos nombres)
    - otra cosa (nombres mezclados) -> (None, trozos que no encajan)
    """
    estandar = serie_estandar(nombre)
    todos = trozos()
    if all(numero_bloque(estandar, f) is not None for f in todos):
        return estandar, []
    partes = [re.fullmatch(r"(.*?)(\d+)(\.[^.]+)", f) for f in todos]
    if not all(partes) or len({(m.group(1), m.group(3)) for m in partes}) != 1:
        prefijos = {}
        for f, m in zip(todos, partes):
            prefijos.setdefault((m.group(1), m.group(3)) if m else f, []).append(f)
        mayor = max(prefijos.values(), key=len)
        return None, [f for f in todos if f not in mayor]
    numeros = [m.group(2) for m in partes]
    # relleno de ceros (block_001) solo si todos los números tienen la misma longitud y alguno empieza por 0
    ancho = len(numeros[0]) if len(set(map(len, numeros))) == 1 and any(x.startswith("0") for x in numeros) else 1
    serie = {"prefijo": partes[0].group(1), "ancho": ancho, "ext_x": partes[0].group(3), "ext_rst": ".rst",
             "ext_out": ".out"}
    ultimo = max(int(x) for x in numeros)
    rst = restart_de(serie, ultimo)
    if rst:
        serie["ext_rst"] = os.path.splitext(rst)[1]
    out = salida_de(serie, ultimo)
    if out:
        serie["ext_out"] = os.path.splitext(out)[1]
    return serie, []


def cambios_mdin(previo, ahora):
    """[(clave, antes, ahora)] de CLAVES_PROTOCOLO con otro valor en el mdin de ahora que en el de los bloques hechos
    (el eco de su salida, mdin_de_salida). Una clave que falta vale None (el valor por defecto de Amber, que no se
    supone)"""
    def texto(v):
        return None if v is None else str(int(v)) if v == int(v) else f"{v:g}"  # 2500000, no 2.5e+06
    res = []
    for clave in CLAVES_PROTOCOLO:
        a, b = valor_namelist(previo, clave), valor_namelist(ahora, clave)
        if a != b:
            res.append((clave, texto(a), texto(b)))
    return res


def mdin_de_salida(salida):
    """
    El mdin con el que se hizo un bloque, sacado de su salida de Amber (el eco "Here is the input file:"),
    y el top que usó (línea PARM). (None, None) si no se puede.
    """
    try:
        with open(salida, errors="replace") as f:
            lineas = f.read().splitlines()
    except OSError:
        return None, None
    top = None
    for linea in lineas[:80]:
        m = re.match(r"\|\s*PARM:\s*(\S+)", linea)
        if m:
            top = m.group(1)
            break
    try:
        i = next(k for k, l in enumerate(lineas) if l.strip() == "Here is the input file:")
    except StopIteration:
        return None, top
    eco = []
    for linea in lineas[i + 1:]:
        if linea.startswith(("-----", "|", "Note:")) or "RESOURCE   USE" in linea:
            break
        eco.append(linea.rstrip())
    while eco and not eco[0].strip():
        eco.pop(0)
    while eco and not eco[-1].strip():
        eco.pop()
    texto = "\n".join(eco) + "\n"
    if not eco or "&cntrl" not in texto.lower():
        return None, top
    return texto, top


# Punteros del top que Amber repite en cada salida (NATOM = ..., NBONH = ...): con la fecha del %VERSION, la
# huella de la topología con la que se hizo un bloque, aunque el fichero se llamase de otra forma
PUNTEROS = ["NATOM", "NTYPES", "NBONH", "MBONA", "NTHETH", "MTHETA", "NPHIH", "MPHIA", "NHPARM", "NPARM", "NNB",
            "NRES", "NBONA", "NTHETA", "NPHIA", "NUMBND", "NUMANG", "NPTRA", "NATYP", "NPHB"]
PUNTEROS_HUELLA = ["NATOM", "NTYPES", "NBONH", "MBONA", "NTHETH", "MTHETA", "NPHIH", "MPHIA", "NRES", "NBONA",
                   "NTHETA", "NPHIA", "NUMBND", "NUMANG", "NPTRA", "NATYP"]


def huella_top(top):
    """{"fecha": "09/30/26 14:09:57" o None, "punteros": {...}} de un top de Amber (None si no se lee)"""
    try:
        with open(top, errors="replace") as f:
            primera = f.readline()
        valores = [int(v) for v in _seccion_top(top, "POINTERS", 8)]
    except (OSError, ValueError):
        return None
    if not valores:
        return None
    m = re.search(r"DATE\s*=\s*(\S+)\s+(\S+)", primera)
    return {"fecha": f"{m.group(1)} {m.group(2)}" if m else None,
            "punteros": {k: v for k, v in zip(PUNTEROS, valores) if k in PUNTEROS_HUELLA}}


LINEAS_HUELLA = 20000  # como mucho, si no aparece NATOM


def huella_salida(salida):
    """La misma huella, de la salida de Amber de un bloque (lo que imprime al leer el top), o None. Se lee hasta los
    punteros (NATOM y las 20 líneas siguientes): un paso de la equilibración con la entrada de grupos de restricciones
    repite antes cientos de líneas ATOM (con 300 líneas, los de 4DST no tenían huella)"""
    cabecera = []
    try:
        with open(salida, errors="replace") as f:
            fin = LINEAS_HUELLA
            for k, linea in enumerate(f):
                cabecera.append(linea)
                if fin == LINEAS_HUELLA and "NATOM" in linea:
                    fin = k + 20
                if k >= fin:
                    break
    except OSError:
        return None
    texto = "".join(cabecera)
    punteros = {}
    for clave, valor in re.findall(r"\b([A-Z]+)\s*=\s*(-?\d+)\b", texto):
        if clave in PUNTEROS_HUELLA and clave not in punteros:
            punteros[clave] = int(valor)
    if "NATOM" not in punteros:
        return None
    m = re.search(r"Date\s*=\s*(\S+)\s+Time\s*=\s*(\S+)", texto)
    return {"fecha": f"{m.group(1)} {m.group(2)}" if m else None, "punteros": punteros}


def asignaciones(salida):
    """{"INPCRD": ..., "PARM": ..., "RESTRT": ..., ...} de "File Assignments" de una salida de Amber ({} si no lo es).
    Los nombres son los de la carpeta donde corrió (el scratch: sin ruta, normalmente)"""
    try:
        with open(salida, errors="replace") as f:
            cabecera = [next(f, "") for _ in range(60)]
    except OSError:
        return {}
    if not any("File Assignments" in l for l in cabecera):
        return {}
    return {m.group(1): m.group(2) for m in (re.match(r"\|\s*([A-Z]+):\s*(\S+)", l) for l in cabecera) if m}


def coincide_huella(h_top, h_salida):
    """True si el top puede ser el de la salida: los mismos punteros y, si las dos la tienen, la misma fecha"""
    if not h_top or not h_salida:
        return False
    comunes = set(h_top["punteros"]) & set(h_salida["punteros"])
    if "NATOM" not in comunes or any(h_top["punteros"][k] != h_salida["punteros"][k] for k in comunes):
        return False
    return not (h_top["fecha"] and h_salida["fecha"]) or h_top["fecha"] == h_salida["fecha"]


NIVELES_ARRIBA = 4      # carpetas por encima en las que se busca el top de los bloques
NIVELES_ABAJO = 3       # y dentro de cada una (hermanas, primas: 01_system/N1H/...)
MAX_CARPETAS = 3000     # tope de carpetas recorridas (por si se sube a una carpeta enorme)


def carpetas_cercanas():
    """
    Esta carpeta, las de encima (hasta NIVELES_ARRIBA) y sus subcarpetas hasta NIVELES_ABAJO, cada una una vez
    y las más cercanas primero (el sistema suele estar en una carpeta hermana: .../01_system/N1H frente a
    .../04_production/N1H). Rutas relativas a la carpeta actual
    """
    vistas = set()
    carpetas = []

    def anadir(carpeta):
        real = os.path.realpath(carpeta)
        if real in vistas:
            return False
        vistas.add(real)
        carpetas.append(os.path.normpath(carpeta))
        return True

    for nivel in range(NIVELES_ARRIBA + 1):
        base = os.path.join(*([".."] * nivel)) if nivel else "."
        if nivel and os.path.realpath(base) == os.path.realpath(os.path.join(base, "..")):
            break  # raíz
        anadir(base)
        capa = [base]
        for _ in range(NIVELES_ABAJO):
            siguiente = []
            for carpeta in capa:
                try:
                    hijas = sorted(e.path for e in os.scandir(carpeta)
                                   if e.is_dir(follow_symlinks=False) and not e.name.startswith("."))
                except OSError:
                    continue
                for h in hijas:
                    if len(vistas) >= MAX_CARPETAS:
                        break
                    if anadir(h):
                        siguiente.append(h)
            capa = siguiente
    return carpetas


def tops_candidatos(preferido=None):
    """
    Tops originales (rutas) donde puede estar el de los bloques (carpetas_cercanas). Los más cercanos primero;
    con el nombre `preferido` (el de la línea PARM de la salida), delante.
    """
    tops = []
    for carpeta in carpetas_cercanas():
        try:  # una carpeta que se borra mientras se busca (el scratch de otro job, cuatro niveles arriba) no para
            tops += [os.path.normpath(f) for f in ficheros(EXT_TOP, carpeta) if not es_top_stripeado(f)]
        except OSError:
            continue
    if preferido:
        tops.sort(key=lambda t: os.path.basename(t) != os.path.basename(preferido))
    return tops


def por_que_no(h_top, h_salida):
    """Motivo corto por el que un top no es el de la salida"""
    if not h_top:
        return "cannot be read"
    p_top, p_sal = h_top["punteros"], h_salida["punteros"]
    for k in PUNTEROS_HUELLA:
        if k in p_top and k in p_sal and p_top[k] != p_sal[k]:
            return f"{k} {p_top[k]} (the blocks: {p_sal[k]})"
    if h_top["fecha"] and h_salida["fecha"] and h_top["fecha"] != h_salida["fecha"]:
        return f"date {h_top['fecha']} (the blocks: {h_salida['fecha']}, same atoms: HMR or another version?)"
    return "?"


def ns_por_bloque(mdin="mdin"):
    """nstlim * dt del mdin (ns), o None"""
    try:
        with open(mdin) as f:
            texto = f.read()
    except OSError:
        return None
    nstlim, dt = valor_namelist(texto, "nstlim", entero=True), valor_namelist(texto, "dt")
    if not nstlim or not dt:
        return None
    return nstlim * dt / 1000


_RE_WALL = re.compile(r"Total wall time:\s+([0-9.]+)\s+seconds")
# el sander de AmberTools no escribe Total wall time: sí "Job began  at 13:49:23.940  on 12/12/2026" y "Run   done at"
_RE_RELOJ = re.compile(r"(Job began|Run +done) +at +([0-9:.]+) +on +([0-9/]+)")


def _instante(hora, fecha):
    """Un instante de la cabecera de tiempos de Amber: '13:49:23.940' y '12/12/2026' (mes/día/año)"""
    h, mi, s = hora.split(":")
    return datetime.datetime.strptime(fecha, "%m/%d/%Y") + datetime.timedelta(hours=int(h), minutes=int(mi),
                                                                             seconds=float(s))


def segundos_salida(salida):
    """Lo que tardó una salida de pmemd o sander (s), del final del fichero (sin leerlo entero), o None: su Total wall
    time o, sin él (el sander de AmberTools) o con 0 s, de Job began a Run done"""
    try:
        with open(salida, "rb") as f:
            f.seek(0, os.SEEK_END)
            f.seek(max(0, f.tell() - 8192))
            cola = f.read().decode("ascii", "replace")
    except OSError:
        return None
    m = _RE_WALL.findall(cola)
    if m and float(m[-1]) > 0:
        return float(m[-1])
    marcas = {clave.split()[0]: (hora, fecha) for clave, hora, fecha in _RE_RELOJ.findall(cola)}
    try:
        segundos = (_instante(*marcas["Run"]) - _instante(*marcas["Job"])).total_seconds()
    except (KeyError, ValueError):
        return None
    return segundos if segundos > 0 else None


def leer_sub(carpeta="."):
    """Lo que dice el sub_prod.sh de la carpeta: {"name", "total" (int), "inicial", "serie"} (None lo que no diga), o
    None sin sub_prod.sh (o si no se lee). El único lector de sub_prod.sh: antes lo leían con su regex prod, replicas,
    status y el menú. Lo escribe escribir_sub"""
    try:
        with open(os.path.join(carpeta, SUB_PROD)) as f:
            guion = f.read()
    except OSError:
        return None

    def campo(patron):
        m = re.search(patron, guion, re.M)
        return m.group(1) if m else None
    total = campo(r"^TOTAL=(\d+)")
    return {"name": campo(r"^name=(\S+)"), "total": int(total) if total is not None else None,
            "inicial": campo(r'^INICIAL="?([^"\n]+)"?$'), "serie": serie_de_sub(guion)}


def serie_de_sub(guion):
    """La serie de bloques de un sub_prod.sh (los anteriores a la serie configurable: la estándar)"""
    nombre = re.search(r"^name=(\S+)", guion, re.M)
    serie = serie_estandar(nombre.group(1) if nombre else "")
    for clave, var in (("prefijo", "PREFIJO"), ("ancho", "ANCHO"), ("ext_x", "EXT_X"), ("ext_rst", "EXT_RST"),
                       ("ext_out", "EXT_OUT")):
        m = re.search(rf'^{var}="?([^"\n]*)"?$', guion, re.M)
        if m:
            serie[clave] = int(m.group(1)) if clave == "ancho" else m.group(1)
    return serie
