# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later
"""
La velocidad medida de la dinámica en cada nodo y GPU del sitio. Cada bloque de makep prod que acaba deja en
prod_blocks.txt el nodo, la GPU y el programa (programa= y procesos=, el md_engine de su cola), y su salida lo que
tardó (Total wall time), los átomos, los pasos y el cut. makep prod y makep status apuntan cada bloque una vez en el
fichero de velocidades del sitio (ruta(): junto al registro de makep, o MAKEP_SPEEDS), y de ahí sale cuánto más
deprisa o más despacio que la regla de protocolo.ritmo_base van los nodos de una cola con cada tipo de sistema, agua
con el cut de makep o los demás (factor_cola): makep prod lo usa para los bloques por job sin ninguno medido en su
carpeta, y la equilibración para su --time. Sin bastantes bloques, gpu_speed de la cola del perfil (1 sin él), y en las
CPUs no se sabe. makep site speeds lo enseña por cola, nodo y GPU.

Un bloque que acabó y no tiene datos (su salida se borró, se comprimió o está cortada) se apunta también, una vez y
con segundos vacío, para no volver a abrirla: no es un bloque medido (relativa da None, y leer lo quita).

La clave de un bloque es <sha256 de su restart de partida>:<bloque>:<nodo>:<programa> (_clave): dos producciones del
mismo restart en dos nodos o con dos programas son dos filas. La de una fila sin datos lleva detrás :job=<job>: si el
bloque se rehace, es otro job y su velocidad se apunta. La clave de antes era solo <sha256>:<bloque>. Se reconoce
porque no lleva el nodo y el programa de su propia fila, y se completa con ellos al leerla (_claves): el bloque que la
escribió cuenta como apuntado, y la segunda producción que la compartía, en otra carpeta y con otro nodo o programa, se
apunta con la suya (con los dos iguales no se distinguen, y no). Si las dos están en la misma carpeta (el bloque se
rehízo), no: la fila de antes pudo salir de la salida de la segunda, y sería el mismo bloque dos veces.

Nada de esto para a makep: un fichero que no se puede leer o escribir es como si no estuviera, y el cerrojo del
fichero se pide sin esperar (_cerrojo): si otro lo tiene, no se apunta y lo hace el siguiente makep status. Lo que se
espera es por orden, no por réplica: makep prod en todas las réplicas recoge una vez para todas.
"""
import os
import re
import time

from modulos import config
from modulos.amber_md import registro_de, nombre_bloque, leer_sub, segundos_salida
from modulos.protocolo import es_agua, ritmo_base, tiene_membrana, CORTE_SOLUBLE

try:
    import fcntl  # Linux y macOS: el fichero lo escriben a la vez varios usuarios del grupo
except ImportError:  # pragma: no cover
    fcntl = None

NOMBRE = "makep_speeds.tsv"  # junto al registro de makep (config.ruta_log)
APAGADO = config.LOG_APAGADO
CAMPOS = ("fecha", "nodo", "gpu", "programa", "procesos", "natom", "nstlim", "cut", "membrana", "segundos", "clave")
CABECERA = ("# makep: the measured speed of each block of makep prod (makep site speeds). One line per block: "
            + " ".join(CAMPOS))
MIN_BLOQUES = 5  # de un tipo de sistema (de_agua). Con menos de los dos, gpu_speed del perfil
# Por lo que se multiplica la velocidad relativa de los bloques en agua para una membrana o un cut 10: la regla
# (ritmo_base) tiene margen en agua y casi ninguno en lo demás. Medido: 2,17 frente a 2,61 en la RTX 4090 (x 0,83) y
# 1,04 frente a 1,20 en la RTX 3080 (x 0,87). Por debajo de los dos: pasarse deja la cadena con bloques sin hacer
AGUA_A_LOS_DEMAS = 0.8
TIPOS = {True: "water with cut 8", False: "a membrane or cut 10"}  # el nombre de cada tipo (de_agua) para el usuario
PERCENTIL = 10  # el factor de una cola: los nodos más lentos mandan (pasarse deja la cadena con bloques sin hacer)
MAX_BYTES = 4 * 1024 * 1024  # al pasar, se queda la mitad más nueva
CABEZA = 65536  # lo que se lee del principio de una salida (la cabecera de pmemd o sander con el &cntrl)
INTENTOS = 5  # las veces que se pide el cerrojo del fichero, cada PAUSA s: menos de 1 s en total
PAUSA = 0.2
_esperas = 0  # las pausas que ya ha hecho este proceso (makep replicas recoge una vez por réplica nueva)
# cómo se abre el fichero: un byte que no es texto no es un error, y una carpeta con cualquier nombre vuelve igual
TEXTO = {"encoding": "utf-8", "errors": "surrogateescape"}


def ruta(entorno=None):
    """El fichero de velocidades: MAKEP_SPEEDS si está en el entorno (None si lo apaga), o NOMBRE junto al registro
    de makep (None sin registro)"""
    valor = (os.environ if entorno is None else entorno).get("MAKEP_SPEEDS")
    if valor is not None:
        return None if valor.strip().lower() in APAGADO else os.path.expanduser(valor.strip())
    log = config.ruta_log(entorno)
    return os.path.join(os.path.dirname(log), NOMBRE) if log else None


def nodos_cola(queue_config):
    """Los nodos de una cola, o None (cualquiera): en el modo local, este ordenador; en SLURM, nodes de su [queue]
    (sin ellos, cualquiera: un bloque de otra partición cuenta también)"""
    if config.PLANIFICADOR == "local":
        from modulos.cola_local import nodo
        return {nodo()}
    nodos = queue_config.get("group_nodes")
    return set(nodos) if nodos else None


def _cabeza_salida(salida):
    """El principio de una salida de pmemd o sander (CABEZA bytes), '' si no está, o None si no se puede leer (un error
    del disco, los permisos: no se sabe qué tiene)"""
    try:
        with open(salida, "rb") as f:
            return f.read(CABEZA).decode("ascii", "replace")
    except FileNotFoundError:
        return ""
    except OSError:
        return None


def _segundos(salida):
    """(lo que tardó una salida o None, si se pudo leer su final): segundos_salida da None también con un error del
    disco. Leído el final, se mira otra vez: el error pudo ser de un momento"""
    segundos = segundos_salida(salida)
    if segundos:
        return segundos, True
    try:
        with open(salida, "rb") as f:
            f.seek(0, os.SEEK_END)
            f.seek(max(0, f.tell() - CABEZA))
            f.read()
    except OSError:
        return None, False
    return segundos_salida(salida), True


def _numero(texto, clave, tipo=float):
    """El valor de 'clave = número' en la cabecera de una salida de Amber (NATOM, nstlim, cut), o None"""
    m = re.search(r"\b" + clave + r"\s*=\s*([0-9.]+)", texto)
    try:
        return tipo(float(m.group(1))) if m else None
    except ValueError:
        return None


def _filas(texto):
    """Las líneas de datos del texto del fichero de velocidades: [dict de CAMPOS]"""
    partes = [l.split("\t") for l in texto.split("\n") if not l.startswith("#")]
    return [dict(zip(CAMPOS, p)) for p in partes if len(p) == len(CAMPOS)]


def _leer_fichero(camino):
    """Las líneas de datos del fichero de velocidades: [dict de CAMPOS]"""
    try:
        with open(camino, **TEXTO) as f:
            return _filas(f.read())
    except OSError:
        return []


def _clave(carpeta, c):
    """La clave de un bloque, de los campos c de su línea de prod_blocks.txt"""
    return f"{c.get('sha256_partida') or os.path.realpath(carpeta)}:{c['bloque']}:{c['nodo']}:{c['programa']}"


def _claves(filas):
    """Las claves de las filas del fichero, las de antes (sin el nodo ni el programa) completadas con los de su fila:
    {clave: si es de las de antes}"""
    claves = {}
    for fila in filas:
        lugar = f":{fila['nodo']}:{fila['programa']}"
        de_antes = lugar not in fila["clave"]
        clave = fila["clave"] + lugar if de_antes else fila["clave"]
        claves[clave] = de_antes or claves.get(clave, False)
    return claves


def _membrana(top, cache):
    """Si el sistema de ese top tiene membrana (una vez por top)"""
    if top not in cache:
        try:
            cache[top] = bool(tiene_membrana(top))
        except Exception:  # un top que no se puede leer: sin saberlo, se apunta vacío
            cache[top] = None
    return cache[top]


def nuevos(carpetas, claves, membrana=None):
    """Los bloques de makep prod de esas carpetas que no están en claves (_claves): [dict de CAMPOS], con segundos vacío
    los que acabaron sin datos, y "claves", las dos que puede tener (con su velocidad y sin datos). membrana: si se
    sabe (si no, del top del bloque, y solo cuando importa: un cut de CORTE_SOLUBLE o menos).

    Un bloque sin datos acabó si su línea del registro tiene otra detrás o si su restart está en la carpeta:
    sub_prod.sh copia los bloques de uno en uno y en orden, la salida, el restart y la línea. Si no, no se sabe (puede
    estar copiándose, o el NFS no enseñar aún la salida) y se mira otra vez la próxima vez, como si la salida no se
    puede leer. Un bloque con varias líneas (se borró y se rehízo) tiene la salida de la última, y se apunta con esa:
    las de otro nodo o programa ya apuntadas son otras filas, salvo si su clave es de las de antes (del bloque
    entero)"""
    filas, cache = [], {}
    for carpeta in carpetas:
        try:
            with open(registro_de(carpeta), errors="replace") as f:
                lineas = [l for l in f if "nodo=" in l and "bloque=" in l]
        except OSError:
            continue
        leido = leer_sub(carpeta)
        serie = leido["serie"] if leido else None
        if not serie:
            continue
        bloques = {}  # bloque: los campos de sus líneas, en orden
        for i, linea in enumerate(lineas, 1):
            c = dict(p.split("=", 1) for p in linea.split() if "=" in p)
            programa = c.get("programa") or ("pmemd.cuda" if c.get("gpu") else "")
            if not c.get("bloque", "").isdigit() or not c.get("nodo") or not programa:
                continue
            c.update(programa=programa, fecha=linea.split()[0], detras=i < len(lineas))
            bloques.setdefault(c["bloque"], []).append(c)
        for bloque, veces in bloques.items():
            c = veces[-1]
            clave = _clave(carpeta, c)
            sin_datos = f"{clave}:job={c.get('job', '')}"
            iguales = [v for v in veces if v.get("sha256_partida") == c.get("sha256_partida")]
            if clave in claves or sin_datos in claves or any(claves.get(_clave(carpeta, v)) for v in iguales):
                continue
            # si acabó, antes de leer la salida: al revés, podría acabar entre las dos cosas
            acabado = c["detras"] or os.path.exists(
                os.path.join(carpeta, nombre_bloque(serie, int(bloque), serie["ext_rst"])))
            salida = os.path.join(carpeta, nombre_bloque(serie, int(bloque), serie["ext_out"]))
            cabeza = _cabeza_salida(salida)
            if cabeza is None:
                continue
            segundos, leida = _segundos(salida) if cabeza else (None, True)
            natom, nstlim = _numero(cabeza, "NATOM", int), _numero(cabeza, "nstlim", int)
            medido = bool(segundos and natom and nstlim)
            if not medido and not (acabado and leida):
                continue
            cut = _numero(cabeza, "cut")
            mem = membrana
            if medido and mem is None and cut is not None and cut <= CORTE_SOLUBLE and c.get("top"):
                mem = _membrana(os.path.join(carpeta, c["top"]), cache)
            claves[clave if medido else sin_datos] = False
            filas.append({"fecha": c["fecha"], "nodo": c["nodo"], "gpu": c.get("gpu", ""),
                          "programa": c["programa"], "procesos": c.get("procesos", "1"), "natom": str(natom or ""),
                          "nstlim": str(nstlim or ""), "cut": "" if cut is None else f"{cut:g}",
                          "membrana": "" if mem is None else str(int(mem)),
                          "segundos": f"{segundos:.1f}" if medido else "", "clave": clave if medido else sin_datos,
                          "claves": (clave, sin_datos)})
    return filas


def _cerrojo(f):
    """Toma el cerrojo del fichero f sin esperar a quien lo tenga: INTENTOS veces, cada PAUSA s. False si no se pudo
    (se suelta al cerrar f). Las pausas son de todo el proceso: cuando ya las ha hecho, lo pide una vez y ya"""
    global _esperas
    if not fcntl:
        return True
    while True:
        try:
            fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
            return True
        except (BlockingIOError, PermissionError):  # lo tiene otro (EACCES en algún NFS)
            if _esperas >= INTENTOS - 1:
                return False
        _esperas += 1
        time.sleep(PAUSA)


def recoger(carpetas, membrana=None, entorno=None):
    """Apunta en el fichero de velocidades los bloques de esas carpetas que no estaban (makep prod y makep status):
    cuántos. Las salidas se leen sin el cerrojo, que solo se toma para mirar otra vez qué hay y escribir. Nunca falla
    ni espera: sin fichero, sin poder escribirlo o con el cerrojo en manos de otro, no apunta nada"""
    camino = ruta(entorno)
    if not camino:
        return 0
    try:
        os.makedirs(os.path.dirname(camino) or ".", exist_ok=True)
        # antes de leer las salidas: si no se puede escribir, no hace falta. Uno nuevo se crea sin cabecera: va con los
        # primeros bloques, con el cerrojo
        with config.abrir_compartido(camino, "a+", **TEXTO) as f:
            filas = nuevos(carpetas, _claves(_leer_fichero(camino)), membrana)
            if not filas or not _cerrojo(f):
                return 0
            f.seek(0)
            texto = f.read()
            claves = _claves(_filas(texto))  # con las que otro apuntó mientras tanto, con su velocidad o sin datos
            filas = [fila for fila in filas if not any(k in claves for k in fila["claves"])]
            if not filas:
                return 0
            lineas = ["\t".join(fila[k] for k in CAMPOS) for fila in filas]
            if len(texto) + sum(len(l) + 1 for l in lineas) > MAX_BYTES:  # la mitad más nueva
                viejas = [l for l in texto.split("\n") if l and not l.startswith("#")]
                f.seek(0)
                f.truncate()
                f.write("\n".join([CABECERA] + viejas[len(viejas) // 2:] + lineas) + "\n")
            else:
                if not texto:
                    f.write(CABECERA + "\n")
                f.write("\n".join(lineas) + "\n")
            return len(filas)
    except (OSError, ValueError):  # ValueError: un sub_prod.sh o una salida con algo que no se entiende
        return 0


def relativa(fila):
    """La velocidad de un bloque frente a la regla de makep: átomos x pasos por segundo medidos entre ritmo_base
    (1 = la estimación sin medir), o None (una fila sin datos: segundos vacío)"""
    try:
        natom, nstlim, segundos = int(fila["natom"]), int(fila["nstlim"]), float(fila["segundos"])
        cut = float(fila["cut"]) if fila["cut"] else None
    except (KeyError, ValueError):
        return None
    if segundos <= 0:
        return None
    return natom * nstlim / segundos / ritmo_base(cut, fila.get("membrana") == "1", natom)


def percentil(valores, p):
    """El percentil p de valores (el del rango más cercano por abajo: con pocos, el más lento)"""
    v = sorted(valores)
    return v[int((len(v) - 1) * p / 100)] if v else None


def mediana(valores):
    """La mediana de valores, o None"""
    v = sorted(valores)
    n = len(v)
    return (v[n // 2] if n % 2 else (v[n // 2 - 1] + v[n // 2]) / 2) if v else None


def leer(entorno=None):
    """Los bloques medidos del fichero de velocidades (sin las filas sin datos) con su velocidad relativa ("rel"):
    [dict]"""
    camino = ruta(entorno)
    filas = _leer_fichero(camino) if camino else []
    for fila in filas:
        fila["rel"] = relativa(fila)
    return [f for f in filas if f["rel"]]


def de_la_cola(filas, queue_config):
    """Los bloques medidos en los nodos de una cola con su md_engine (y, en las CPUs, sus procesos), sin los nodos de
    gpu_exclude si va en GPU"""
    motor = config.motor_md(queue_config)
    nodos = nodos_cola(queue_config)
    fuera = set(queue_config.get("gpu_exclude", [])) if motor["gpu"] else set()
    return [f for f in filas if f["programa"] == motor["programa"]
            and (motor["gpu"] or f["procesos"] == str(motor["procesos"]))
            and (nodos is None or f["nodo"] in nodos) and f["nodo"] not in fuera]


def de_agua(fila):
    """El tipo de sistema de un bloque medido, por su cut y su membrana: True en agua con el cut de makep y False los
    demás (protocolo.es_agua: una membrana, o cut 10), o None si no cuenta para ninguno: una membrana con un cut de
    CORTE_SOLUBLE o menos (los proyectos de makep de noviembre de 2026) va más deprisa que las que makep corre ahora"""
    cut, membrana = float(fila["cut"]) if fila["cut"] else None, fila["membrana"] == "1"
    if membrana and es_agua(cut, False):
        return None
    return es_agua(cut, membrana)


def factor_cola(queue_config, agua, filas=None, entorno=None):
    """(factor, de dónde sale) de la velocidad de una cola frente a ritmo_base para un tipo de sistema (agua: el de
    protocolo.es_agua): el percentil PERCENTIL de sus bloques medidos de ese tipo (con MIN_BLOQUES o más). Sin ellos,
    el de los del otro tipo sin pasarse: los de agua, para los demás, por AGUA_A_LOS_DEMAS, y al revés tal cual (se
    queda corto: solo cuesta jobs más cortos). Si tampoco, gpu_speed de la cola en el perfil (1 sin él) si va en GPU,
    o (None, None) en las CPUs"""
    suyos = de_la_cola(leer(entorno) if filas is None else filas, queue_config)
    iguales, otros = [[f["rel"] for f in suyos if de_agua(f) is tipo] for tipo in (agua, not agua)]
    if len(iguales) >= MIN_BLOQUES:
        return percentil(iguales, PERCENTIL), f"{len(iguales)} blocks measured on its nodes"
    if len(otros) >= MIN_BLOQUES:
        por = 1.0 if agua else AGUA_A_LOS_DEMAS
        return percentil(otros, PERCENTIL) * por, (
            f"{len(otros)} blocks of the other kind of system measured on its nodes, {TIPOS[not agua]}"
            + ("" if agua else f", times {por:g}"))
    if config.motor_md(queue_config)["gpu"]:
        if "gpu_speed" in queue_config:
            return queue_config["gpu_speed"], "gpu_speed of the queue in the site profile"
        return 1.0, None
    return None, None
