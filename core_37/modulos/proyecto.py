# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Estructura de un proyecto de makep (la carpeta donde está el PDB de partida):

    proyecto/
      9mqy.pdb            el original: no se toca
      01_build/           makep system review / build (system.conf; con estados, 01_build/N1H, 01_build/O2H)
      02_min/             makep min (con estados: 02_min/N1H...)
      r1/eq  r1/prod      makep replicas: equilibración y producción de cada réplica (con estados: N1H/r1/eq...)

Lo que se hizo antes con otra estructura (todo en una carpeta, réplicas rN con eq y producción juntas) se sigue
entendiendo: estas funciones solo dicen dónde está cada paso cuando el proyecto tiene 01_build/.
"""

import contextlib
import errno
import json
import os
import re
import shutil
import socket
import subprocess
import sys
import time

if __package__ in (None, ""):
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    from modulos.config import JOBS_PATH, POSIBLES_NOMBRES
    from modulos import flujo, planificador
else:
    from .config import JOBS_PATH, POSIBLES_NOMBRES
    from . import flujo, planificador

if JOBS_PATH not in sys.path:
    sys.path.insert(0, JOBS_PATH)
import sistema_utils as su  # noqa: E402
from utils import leer_json, migrar  # noqa: E402

SOURCE = "00_source"
BUILD = "01_build"
MIN = "02_min"
EQ = "eq"
PROD = "prod"
RE_REPLICA = re.compile(r"r(\d+)")
NIVELES = 4  # carpetas por encima en las que se busca la del proyecto


def raiz(desde="."):
    """Carpeta del proyecto (la que tiene 01_build/): esta o hasta NIVELES por encima. Ruta real o None"""
    actual = os.path.realpath(desde)
    for _ in range(NIVELES + 1):
        if os.path.isdir(os.path.join(actual, BUILD)):
            return actual
        padre = os.path.dirname(actual)
        if padre == actual:
            break
        actual = padre
    return None


def es_raiz(carpeta="."):
    return os.path.isdir(os.path.join(carpeta, BUILD))


# Lo que dice proyectos_debajo si pasa de su límite de carpetas sin acabar: no se sabe si hay proyectos más abajo, y
# quien pregunta se niega igual (antes daba [] y la guarda se abría: 5200 carpetas en a/ tapaban b/proyecto)
NO_MIRADO = "more folders below than makep looks at, not all checked"


def _de_replicas(entradas):
    """True si entre esas entradas de una carpeta (os.scandir) hay réplicas de una simulación: rN/ con eq/ o prod/"""
    return any(RE_REPLICA.fullmatch(x.name) and x.is_dir() and (os.path.isdir(os.path.join(x.path, EQ))
                                                                  or os.path.isdir(os.path.join(x.path, PROD)))
               for x in entradas)


def proyectos_debajo(carpeta=".", niveles=NIVELES, maximo=3, limite=5000):
    """Las carpetas de debajo de esta (hasta `niveles` por debajo) que son proyectos, relativas a ella: con 01_build/,
    o de antes (sin él, con sus réplicas rN/ con eq/ o prod/, salvo los estados de esta), las `maximo` primeras, por
    niveles. Un proyecto empezado aquí las tendría dentro y, para todo lo de hasta NIVELES por debajo que no está en
    uno de ellos, raiz() daría esta carpeta (un 01_build/ suelto en ~/sims: makep cancel --yes desde allí llegaba a
    jobs de otros). No pasa de `limite` carpetas miradas (el NFS): si llega sin acabar, añade NO_MIRADO"""
    base = os.path.realpath(carpeta)
    propios = {os.path.realpath(carpeta_replicas(base, e)) for e in estados(base)} if es_raiz(base) else set()
    hallados, nivel, vistas = [], [base], 0
    for _ in range(niveles):
        siguiente = []
        for d in nivel:
            try:
                entradas = sorted(os.scandir(d), key=lambda x: x.name)
            except OSError:
                continue
            if d != base and d not in propios and _de_replicas(entradas):  # un proyecto de antes, sin 01_build/
                hallados.append(os.path.relpath(d, base))
                if len(hallados) >= maximo:
                    return hallados
                continue
            for x in entradas:
                if x.name.startswith(".") or x.name == BUILD or not x.is_dir(follow_symlinks=False):
                    continue
                vistas += 1
                if os.path.isdir(os.path.join(x.path, BUILD)):
                    hallados.append(os.path.relpath(x.path, base))
                    if len(hallados) >= maximo:
                        return hallados
                else:
                    siguiente.append(x.path)
                if vistas >= limite:
                    return hallados + [NO_MIRADO]
        nivel = siguiente
    return hallados


def conf(r):
    """system.conf del proyecto (o el sistema.conf de antes), o None si no hay"""
    ruta = su.ruta_conf(os.path.join(r, BUILD))
    return ruta if os.path.exists(ruta) else None


def leer(r):
    """ConfigParser del system.conf del proyecto, o None"""
    ruta = conf(r)
    return su.leer_conf(ruta) if ruta else None


def estados(r):
    """Estados del system.conf ([state X]) o [] si no hay"""
    p = leer(r)
    return su.estados(p) if p else []


def nombre(r, estado=None):
    """Nombre de los ficheros del sistema (name de system.conf: system.parm7...)"""
    p = leer(r)
    return su.conf_estado(p, estado)["general"]["name"] if p else su.DEFECTOS["name"]


def carpeta_build(r, estado=None):
    return os.path.join(r, BUILD, estado) if estado else os.path.join(r, BUILD)


def carpeta_min(r, estado=None):
    return os.path.join(r, MIN, estado) if estado else os.path.join(r, MIN)


def carpeta_replicas(r, estado=None):
    """Donde van r1, r2...: la raíz del proyecto, o la carpeta del estado (N1H/)"""
    return os.path.join(r, estado) if estado else r


def replicas_en(sitio):
    """Los nombres (r1, r2...) de las réplicas de una carpeta (flujo.es_replica: una rN vacía no cuenta), en orden.
    La misma expresión estaba en proyecto, status, informe_montaje, report y replicas.
    Una que solo tiene un cerrojo (solo_cerrojos) tampoco cuenta"""
    return sorted((d for d in (os.listdir(sitio) if os.path.isdir(sitio) else [])
                   if RE_REPLICA.fullmatch(d) and flujo.es_replica(os.path.join(sitio, d))
                   and not solo_cerrojos(os.path.join(sitio, d))), key=lambda d: int(d[1:]))


def replicas_estado(r, estado=None):
    """Los nombres (r1, r2...) de las réplicas que hay de un estado (o del proyecto sin estados), en orden"""
    return replicas_en(carpeta_replicas(r, estado))


REGISTRO_REPLICAS = "replicas.json"


def registro_replicas(carpeta="."):
    """replicas.json de esa carpeta (la de las réplicas), en la forma de ahora (utils.migrar), o {} si no está o no es
    un dict. Lo leían a mano replicas, status y derivar"""
    return migrar(REGISTRO_REPLICAS, leer_json(os.path.join(carpeta, REGISTRO_REPLICAS), {}, dict))


def texto(ruta):
    """El texto de un fichero, o '' si no se lee"""
    try:
        with open(ruta, errors="replace") as f:
            return f.read()
    except OSError:
        return ""


def min2_apartada(mdir, nombre, extensiones):
    """El <nombre>_min2 de la minimización apartada más reciente (previous_min_<fecha>/, de makep min --continue u
    --overwrite), o None: de él parte un makep min --continue cuyo job falló (en la carpeta ya no hay min2)"""
    try:
        carpetas = sorted((d for d in os.listdir(mdir) if d.startswith("previous_min_")), reverse=True)
    except OSError:
        return None
    for d in carpetas:
        for ext in extensiones:
            ruta = os.path.join(mdir, d, f"{nombre}_min2{ext}")
            if os.path.isfile(ruta) and os.path.getsize(ruta):
                return ruta
    return None


def estado_de(carpeta, r):
    """El estado al que pertenece una carpeta del proyecto (01_build/N1H, 02_min/N1H, N1H/r1/prod...), o None"""
    partes = os.path.relpath(os.path.realpath(carpeta), r).split(os.sep)
    todos = estados(r)
    if partes and partes[0] in (BUILD, MIN) and len(partes) > 1 and partes[1] in todos:
        return partes[1]
    if partes and partes[0] in todos:
        return partes[0]
    return None


def replica_de(carpeta="."):
    """(rN, paso) de una carpeta: r2 -> ("r2", None), r2/prod -> ("r2", "prod"); (None, None) si no es de una réplica"""
    real = os.path.realpath(carpeta)
    base, padre = os.path.basename(real), os.path.basename(os.path.dirname(real))
    if RE_REPLICA.fullmatch(base):
        return base, None
    if base in (EQ, PROD) and RE_REPLICA.fullmatch(padre):
        return padre, base
    return None, None


def etiqueta_analisis(carpeta="."):
    """La carpeta en el nombre de los jobs de análisis (jobs.py: <inicial><sufijo>_<esto>[_LIG]): su nombre, o
    <padre>_rN en una réplica (rN o rN/prod: N1H_r2, no solo r2), sin caracteres raros"""
    real = os.path.realpath(carpeta)
    nombre, arriba = os.path.basename(real), os.path.dirname(real)
    if nombre in ("prod", "eq") and re.fullmatch(r"r\d+", os.path.basename(arriba)):  # rN/prod: como rN
        nombre, arriba = os.path.basename(arriba), os.path.dirname(arriba)
    if re.fullmatch(r"r\d+", nombre):
        nombre = f"{os.path.basename(arriba)}_{nombre}"
    return re.sub(r"[^A-Za-z0-9_.-]", "_", nombre)


def etiqueta_replica(carpeta="."):
    """'r2' o, si la réplica es de un estado, 'N1H_r2': para los nombres de sus jobs en squeue (eq, prod), como los
    análisis (jobs.py). Antes las eq y prod de cuatro estados se llamaban igual (g_2lzm_r1_eq). None fuera de una
    réplica"""
    rep, paso = replica_de(carpeta)
    if not rep:
        return None
    real = os.path.realpath(carpeta)
    c_rep = os.path.dirname(real) if paso else real
    r = raiz(c_rep)
    estado = estado_de(c_rep, r) if r else None
    return f"{estado}_{rep}" if estado else rep


def partes_replica(carpeta):
    """(carpeta de la equilibración, carpeta de la producción) de la réplica rN: rN/eq y rN/prod, o rN y rN (antes)"""
    eq, prod = os.path.join(carpeta, EQ), os.path.join(carpeta, PROD)
    if os.path.isdir(eq) or os.path.isdir(prod):
        return eq, prod
    return carpeta, carpeta


# ------------------------------------------------------------------------------------------------ uno a la vez
# Dos makep a la vez en una carpeta: los dos miraban la cola, la veían vacía y enviaban. En el portal, el
# cerrojo CERROJO alrededor de "mirar la cola, escribir, enviar"; en el nodo, sub_prod.sh hace EN_MARCHA mientras corre
# (prod.RESERVA_SH). Son carpetas porque mkdir es atómico también en NFS, donde flock depende del montaje
CERROJO = ".makep.lock"
EN_MARCHA = "prod.running"
CADUCA_S = 600  # s: un cerrojo más viejo es de un makep que murió
# El fichero de dentro de CERROJO dice quién lo tiene {"user", "host", "pid", "since", "time"}, y su nombre lleva el id
# de quien lo puso: owner.<id>.json, o stale.<id>.json mientras <id> toma uno caducado o renueva el suyo. Tomarlo,
# renovarlo y soltarlo es siempre renombrar ese fichero, y eso solo le sale a uno. Con un nombre igual para todos, uno
# que había leído el caducado se podía llevar después el del que ya lo había tomado
RE_DUENO = re.compile(r"(?:owner|stale)\..+\.json")
_CERROJOS = {}  # {id: ruta} de los que tiene este proceso (cerrojo_perdido, soltar_cerrojo)


class SinCerrojo(Exception):
    """No se tiene el cerrojo de la carpeta (otro makep, o no se pudo hacer): el texto es lo que se dice al usuario"""


def es_cerrojo(nombre):
    """¿Es el nombre de un cerrojo (CERROJO, también el <CERROJO>.<id> de _tomar_vacio, o EN_MARCHA)? No es un
    resultado: ni se exporta ni hace de una carpeta una réplica"""
    return nombre == EN_MARCHA or nombre.startswith(CERROJO)


def solo_cerrojos(carpeta):
    """¿Lo único que hay dentro (también en sus subcarpetas) son cerrojos? Un makep prod en una rN/prod vacía"""
    hay = False
    for d, subcarpetas, nombres in os.walk(carpeta):
        if nombres or any(os.path.islink(os.path.join(d, x)) for x in subcarpetas):
            return False
        hay = hay or any(es_cerrojo(x) for x in subcarpetas)
        subcarpetas[:] = [x for x in subcarpetas if not es_cerrojo(x)]
    return hay


def _ficheros_dueno(ruta):
    """Los nombres RE_DUENO de un cerrojo ([] si no está o no tiene)"""
    try:
        return sorted(x for x in os.listdir(ruta) if RE_DUENO.fullmatch(x))
    except OSError:
        return []


def _leer_dueno(fichero):
    """Lo que dice el fichero de un cerrojo, siempre con "time" (epoch): el de su fecha si no se entiende (y sin
    "user"). La fecha y el texto, del mismo fichero abierto: si no está, FileNotFoundError, y no uno vacío"""
    with open(fichero, encoding="utf-8", errors="replace") as f:
        fecha = os.fstat(f.fileno()).st_mtime
        try:
            d = json.load(f)
        except ValueError:
            d = {}
    if not isinstance(d, dict) or not isinstance(d.get("time"), (int, float)):
        d = {"time": fecha}
    return d


def _dueno(ruta):
    """_leer_dueno de un cerrojo, con "fichero" (su nombre) y "desde" (el epoch desde el que cuenta CADUCA_S). Mientras
    alguien lo toma (stale.<id>.json) cuenta la fecha de la carpeta, que es cuando lo renombró. También sin fichero (se
    acaba de hacer, o quien lo hizo murió antes de escribirlo). None si ya no está"""
    for _ in range(5):
        fichero = next(iter(_ficheros_dueno(ruta)), None)
        try:
            fecha = os.stat(ruta).st_mtime
            d = _leer_dueno(os.path.join(ruta, fichero)) if fichero else {"time": fecha}
        except OSError:  # ya no está, u otro ha renombrado el fichero tras listar la carpeta
            if not os.path.isdir(ruta):
                return None
            continue
        desde = d["time"] if fichero and fichero.startswith("owner.") else max(fecha, d["time"])
        return dict(d, fichero=fichero, desde=desde)
    return None


def _datos_dueno():
    """Lo que dice el fichero del cerrojo de este proceso"""
    ahora = time.time()
    usuario = os.environ.get("USER") or "unknown"
    # la cuenta puede ser de varios: el nombre, como en el registro de makep (logger.apuntar_envio)
    nombre = POSIBLES_NOMBRES.get(usuario, usuario)
    return {"user": usuario if nombre == usuario else f"{nombre} ({usuario})", "host": socket.gethostname(),
            "pid": os.getpid(), "since": time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(ahora)), "time": ahora}


def _escribir_dueno(fichero, datos, crear=False):
    """El fichero de un cerrojo, escrito en su sitio. Sin crear tiene que estar (FileNotFoundError: otro se lo ha
    llevado). Con un temporal y un rename, como escribir_json, volvería a aparecer el que otro ya ha tomado"""
    texto = (json.dumps(datos) + "\n").encode("utf-8")
    fd = os.open(fichero, os.O_WRONLY | (os.O_CREAT | os.O_EXCL if crear else 0), 0o666)
    try:
        os.write(fd, texto)
        os.ftruncate(fd, len(texto))
    finally:
        os.close(fd)


def _tomar_vacio(ruta, ident):
    """Uno caducado sin fichero: una carpeta con el de este proceso ya dentro se renombra encima. El sistema solo lo
    deja si la que hay sigue vacía, así que de varios a la vez lo toma uno"""
    propia = f"{ruta}.{ident}"
    try:
        os.mkdir(propia)
        _escribir_dueno(os.path.join(propia, f"owner.{ident}.json"), _datos_dueno(), crear=True)
        os.rename(propia, ruta)
        return True
    except OSError as e:
        if e.errno not in (errno.EEXIST, errno.ENOTEMPTY):
            raise
        return False
    finally:
        shutil.rmtree(propia, ignore_errors=True)


def _tomar_caducado(ruta, viejo, ident):
    """Pone este proceso de dueño de un cerrojo caducado (viejo: su _dueno). True solo para uno de los que lo intentan a
    la vez: el que renombra su fichero a un nombre único. El nombre de antes lleva el id de su dueño, así que nadie
    puede llevarse el del siguiente. La carpeta no se mueve: el sitio no queda libre para el mkdir de otro. Tras
    renombrar se mira la hora: si el dueño seguía vivo y lo acaba de renovar, vuelve"""
    if not viejo["fichero"]:
        return _tomar_vacio(ruta, ident)
    suyo, mio = os.path.join(ruta, viejo["fichero"]), os.path.join(ruta, f"stale.{ident}.json")
    try:
        os.rename(suyo, mio)
    except FileNotFoundError:
        return False
    devolver = True
    try:
        if _leer_dueno(mio)["time"] != viejo["time"]:
            return False
        devolver = False
        _escribir_dueno(mio, _datos_dueno())
        os.rename(mio, os.path.join(ruta, f"owner.{ident}.json"))
        return True
    except FileNotFoundError:  # este proceso, parado más de CADUCA_S aquí: otro lo ha tomado
        return False
    finally:
        if devolver:
            with contextlib.suppress(OSError):
                os.rename(mio, suyo)


def _hacer_cerrojo(ruta, ident):
    """El mkdir y su fichero. False si ya hay uno, o si al escribirlo ya hay otro dentro (este proceso, parado más de
    CADUCA_S entre los dos, y otro la tomó por la de un makep muerto). Si algo corta entre los dos, no queda"""
    propio = f"owner.{ident}.json"
    hecho = solo = False
    try:
        os.mkdir(ruta)
        hecho = True
        _escribir_dueno(os.path.join(ruta, propio), _datos_dueno(), crear=True)
        solo = _ficheros_dueno(ruta) == [propio]
    except FileExistsError:
        return False
    except FileNotFoundError:
        if not hecho:  # no está la carpeta donde se envía
            raise
    finally:
        if hecho and not solo:
            with contextlib.suppress(OSError):
                os.remove(os.path.join(ruta, propio))
            with contextlib.suppress(OSError):  # (con el de otro dentro, se queda)
                os.rmdir(ruta)
    return solo


def _tomar_cerrojo(ruta, ident):
    """Pone el cerrojo o SinCerrojo. No espera a otro makep: los intentos son para el que lo suelta o lo aparta en este
    momento (décimas de segundo)"""
    d = None
    for _ in range(5):
        if _hacer_cerrojo(ruta, ident):
            _CERROJOS[ident] = ruta
            return
        d = _dueno(ruta) or d
        if d and time.time() - d["desde"] > CADUCA_S:
            if _tomar_caducado(ruta, d, ident):
                _CERROJOS[ident] = ruta
                print(f"Taking over the lock of another makep in this folder ({_quien(d)}): it is more than "
                      f"{CADUCA_S // 60} minutes old, so that makep died")
                return
        elif d and "user" in d and d["fichero"].startswith("owner.") and os.path.isdir(ruta):
            break
        time.sleep(0.1)
    raise SinCerrojo(
        f"Another makep is submitting in this folder ({os.path.dirname(ruta)}): {_quien(d or {})}. Nothing was "
        "submitted here.\nWait for it to end and run this again (makep status shows what it submitted). If that makep "
        f"died, its lock is taken over {CADUCA_S // 60} minutes after it was made, or delete the folder {CERROJO} to "
        "go on now")


def _quien(d):
    """'user on login01, pid 123, since 2026-12-22 10:00:00' de un _dueno"""
    if "user" not in d:
        return "it does not say who"
    return f"{d['user']} on {d.get('host', '?')}, pid {d.get('pid', '?')}, since {d.get('since', '?')}"


def _coger(ruta, ident):
    """Renombra el fichero de ese dueño a su stale.<id>.json: True si seguía siendo suyo. Mientras está así nadie lo
    toma. Otro makep que lo creyó caducado puede tenerlo un instante para mirar su hora: se espera a que lo devuelva"""
    suyo, mio = os.path.join(ruta, f"owner.{ident}.json"), os.path.join(ruta, f"stale.{ident}.json")
    for _ in range(20):
        with contextlib.suppress(OSError):
            os.rename(suyo, mio)
        if os.path.exists(mio):
            return True
        if not any(x.startswith("stale.") or x == os.path.basename(suyo) for x in _ficheros_dueno(ruta)):
            return False
        time.sleep(0.05)
    return False


def soltar_cerrojo(carpeta, ident=None):
    """Quita el cerrojo de esa carpeta si es de este proceso (con ident, si es ese): nunca el de otro makep que tomó
    uno caducado. También lo usan --redo, cuando el cerrojo se va con la carpeta que aparta, y build --here"""
    ruta = os.path.join(carpeta, CERROJO)
    for i in [ident] if ident else list(_CERROJOS):
        if not _coger(ruta, i):
            continue
        with contextlib.suppress(OSError):
            os.remove(os.path.join(ruta, f"stale.{i}.json"))
        for _ in range(20):  # (en NFS, un fichero que otro proceso está leyendo tarda en irse: .nfs...)
            with contextlib.suppress(OSError):
                os.rmdir(ruta)
            if not os.path.isdir(ruta) or _ficheros_dueno(ruta):
                break
            time.sleep(0.05)
        _CERROJOS.pop(i, None)
    _CERROJOS.pop(ident, None)


def cerrojo_perdido():
    """None si este proceso sigue teniendo sus cerrojos, y les pone la hora de ahora: un makep replicas que envía
    durante más de CADUCA_S con el SLURM lento no está muerto. Si no, el texto: un makep parado más de CADUCA_S (un
    Ctrl-Z) vuelve cuando otro ya ha tomado su cerrojo, y lo que miró en la cola ya no vale"""
    for ident, ruta in list(_CERROJOS.items()):
        suyo, mio = os.path.join(ruta, f"owner.{ident}.json"), os.path.join(ruta, f"stale.{ident}.json")
        sigue = _coger(ruta, ident)
        if sigue:
            with contextlib.suppress(OSError):
                _escribir_dueno(mio, dict(_leer_dueno(mio), time=time.time()))
            try:
                os.rename(mio, suyo)
            except OSError:
                sigue = False
        if not sigue:
            return (f"This makep does not have the lock of the folder any more ({os.path.dirname(ruta)}): another one "
                    f"took it over after {CADUCA_S // 60} minutes without news of this one, or it was deleted. Nothing "
                    "else is submitted here. See what the other one did (makep status) before you run this again")
    return None


def comprobar_cerrojos():
    """SinCerrojo si cerrojo_perdido: antes de escribir o mover lo que puede ser ya del otro makep"""
    perdido = cerrojo_perdido()
    if perdido:
        raise SinCerrojo(perdido)


@contextlib.contextmanager
def cerrojo(carpeta=".", crear=False):
    """
    El cerrojo de una carpeta alrededor de "mirar la cola, escribir los ficheros, enviar": SinCerrojo si otro makep lo
    tiene (no se espera) o si no se puede hacer. Se quita siempre al salir (también con un error, sys.exit o Ctrl-C).
    crear: la carpeta, si no está, y se quita al salir si sigue vacía.

    Cada nivel tiene el de la carpeta donde envía, y no el de otro: makep prod, el de su rN/prod; makep replicas, el de
    la carpeta de r1, r2..., y el de rN/prod lo pone el makep prod que llama en ella (--redo pone antes el de la
    producción que aparta); makep min, 02_min/; makep system build, 01_build/. Así replicas no se para a sí mismo. Con
    --dry-run nadie lo pone. Nadie pregunta nada al usuario con él puesto
    """
    ident = f"{os.getpid()}-{os.urandom(8).hex()}"
    hecha = False
    try:
        try:
            carpeta = os.path.abspath(carpeta)
            if crear and not os.path.isdir(carpeta):
                os.makedirs(carpeta, exist_ok=True)
                hecha = True
            _tomar_cerrojo(os.path.join(carpeta, CERROJO), ident)
        except OSError as e:
            raise SinCerrojo(f"Cannot make the lock of this folder ({os.path.join(carpeta, CERROJO)}): "
                             f"{e.strerror or e}. Nothing was submitted here. makep needs to write in the folder: "
                             "check its permissions and the free space (quota)")
        yield
    finally:
        soltar_cerrojo(carpeta, ident)
        if hecha:
            with contextlib.suppress(OSError):  # con algo dentro, se queda
                os.rmdir(carpeta)


def con_cerrojo(carpeta, hacer, crear=False):
    """hacer() (que da el código de salida de un comando) con el cerrojo de la carpeta, o 1 y por qué no"""
    try:
        with cerrojo(carpeta, crear):
            return hacer()
    except SinCerrojo as e:
        print(e)
        return 1


SIN_SQUEUE = ("squeue did not answer, so the jobs already in the queue cannot be checked. Nothing is submitted "
              "(so that nothing runs twice): try again in a moment")
_AVISADO = []


def sbatch(guion, despues=None, apuntar=True):
    """Envía un guion (planificador.enviar); con despues (un id de job o una lista), afterok de ellos. -> (id del
    job, None) o, si no se pudo enviar, (None, el motivo). Con apuntar, una línea en el registro de makep
    (logger.apuntar_envio): solo se apuntaban los jobs de jobs.py, que lo hace él con el usuario del menú
    (apuntar=False). Lo hacían a mano seis sitios. Si otro makep ha tomado
    el cerrojo de este (cerrojo_perdido), no se envía"""
    perdido = cerrojo_perdido()
    if perdido:
        return None, perdido
    job, error = planificador.enviar(guion, despues)
    if apuntar:
        if __package__ in (None, ""):
            from modulos.logger import apuntar_envio
        else:
            from .logger import apuntar_envio
        apuntar_envio(guion, job, error, despues)
    return job, error


def squeue(campos="%i|%j|%T|%Z", estricto=False):
    """
    Las filas de squeue de los jobs del usuario: [tupla con esos campos], el %Z (la carpeta) como ruta real. Si
    squeue no responde (no está, tarda más de 10 s o acaba con error): con estricto, RuntimeError(SIN_SQUEUE), para
    lo que impide enviar dos veces lo mismo (una segunda cadena de prod, un análisis que ya está en cola); si no,
    [] con un aviso (una vez). Antes las siete copias de esta consulta daban "nada en cola" sin haber mirado
    """
    salida = planificador.consultar(campos, os.environ.get("USER", ""))
    if salida is None:
        if estricto:
            raise RuntimeError(SIN_SQUEUE)
        if not _AVISADO:
            print("Warning: squeue did not answer: the jobs in the queue are not shown")
            _AVISADO.append(True)
        return []
    n = campos.count("|") + 1
    filas = []
    for linea in salida.splitlines():
        p = linea.split("|")
        if len(p) == n:
            if campos.endswith("%Z"):
                p[-1] = os.path.realpath(p[-1])
            filas.append(tuple(p))
    return filas


def jobs_squeue(estricto=False):
    """[(id, nombre, estado, carpeta real)] de los jobs del usuario en cola o corriendo"""
    return squeue("%i|%j|%T|%Z", estricto)


def jobs_de(carpeta, patron=None, jobs=None):
    """Jobs de squeue enviados desde esa carpeta (y cuyo nombre case con la regex `patron`)"""
    real = os.path.realpath(carpeta)
    return [j for j in (jobs_squeue() if jobs is None else jobs)
            if j[3] == real and (patron is None or re.search(patron, j[1]))]


def jobs_build(r, jobs=None):
    """Los jobs de makep system build del proyecto en cola o corriendo (con estados puede haber varios: --state)"""
    return jobs_de(os.path.join(r, BUILD), r"_(system_build|sistema_montar)_", jobs)


def job_build(r, jobs=None):
    """Job de makep system build del proyecto en cola o corriendo, o None"""
    return next(iter(jobs_build(r, jobs)), None)


def job_min(r, estado=None, jobs=None):
    """Job de makep min de ese estado en cola o corriendo, o None"""
    j = jobs_de(carpeta_min(r, estado), r"_min$", jobs)
    return j[0] if j else None


def replicas_desde(carpeta="."):
    """
    Réplicas que cuelgan de esta carpeta, por estado: [(estado o None, [(carpeta rN, carpeta de su producción)])]
    (rutas reales). En la raíz del proyecto, las de todos los estados; en la carpeta de un estado, las suyas; en otra
    carpeta con r1, r2... (makep replicas fuera de un proyecto), esas. [] dentro de una réplica o si no hay ninguna.
    """
    if replica_de(carpeta)[0]:
        return []
    real = os.path.realpath(carpeta)
    r = raiz(carpeta)
    sitios = [(None, real)]
    if r:
        if real == r:
            sitios = [(e, carpeta_replicas(r, e)) for e in (estados(r) or [None])]
        else:
            e = estado_de(real, r)
            if e and real == os.path.realpath(carpeta_replicas(r, e)):
                sitios = [(e, real)]
    grupos = []
    for estado, sitio in sitios:
        reps = replicas_en(sitio)
        if reps:
            grupos.append((estado, [(os.path.join(sitio, d), partes_replica(os.path.join(sitio, d))[1])
                                    for d in reps]))
    return grupos


def lugar(carpeta="."):
    """
    Qué es una carpeta en un proyecto (o en una carpeta con réplicas r1, r2... de antes):
    {"tipo", "raiz", "estado", "replica"}, tipo = "raiz", "estado" (la de las réplicas de un estado, o la que tiene
    r1, r2... fuera de un proyecto), "build" (01_build y sus estados), "min" (02_min...), "replica" (rN con eq/ y
    prod/), "eq" (rN/eq), "prod" (rN/prod, o una rN de antes con todo junto) o None (otra cosa). replica = la rN
    """
    real = os.path.realpath(carpeta)
    r = raiz(carpeta)
    d = {"tipo": None, "raiz": r, "estado": estado_de(real, r) if r else None, "replica": None}
    rep, paso = replica_de(carpeta)
    if rep:
        d["replica"] = real if paso is None else os.path.dirname(real)
        if paso:
            d["tipo"] = "eq" if paso == EQ else "prod"
        else:
            d["tipo"] = "replica" if partes_replica(real)[0] != real else "prod"
        return d
    if r:
        partes = os.path.relpath(real, r).split(os.sep)
        if real == r:
            d["tipo"] = "raiz"
        elif partes[0] == BUILD:
            d["tipo"] = "build"
        elif partes[0] == MIN:
            d["tipo"] = "min"
        elif d["estado"] and real == os.path.realpath(carpeta_replicas(r, d["estado"])):
            d["tipo"] = "estado"
    elif replicas_desde(carpeta):
        d["tipo"] = "estado"
    return d


def carpeta_de_replicas(d):
    """De un lugar(): la carpeta donde están las réplicas que le tocan (la del estado o la raíz; fuera de un proyecto,
    la que tiene las rN), o None"""
    if d["replica"]:
        return os.path.dirname(d["replica"])
    if d["raiz"]:
        return carpeta_replicas(d["raiz"], d["estado"]) if d["estado"] else d["raiz"]
    return None


class Fallo(str):
    """El motivo de preparar() para no hacer una réplica que es un error (squeue no contesta), no algo previsto (ya
    está en cola, aún no tiene trayectoria): en_cada_replica lo da como ERROR y acaba con 1"""


def en_cada_replica(script, argv, args, comando, preparar=None):
    """
    Desde la carpeta del proyecto (o la de un estado, o una con r1, r2...): `script argv` en la producción de cada
    réplica (rN/prod), cada una con su makep.conf. args: con .replicas y .state (las elegidas). preparar(c_prod) ->
    (motivo para saltarla o None, argumentos de más); un Fallo es un error, y el código de salida es 1 aunque las demás
    vayan bien (antes un squeue que fallaba al preparar r1 la saltaba y el comando acababa con 0). Devuelve
    el código de salida, o None si aquí no hay réplicas
    """
    if os.environ.get("MAKEP_REPLICA"):
        return None
    grupos = replicas_desde(".")
    if not grupos:
        return None
    estados = [e for e, _ in grupos]
    if getattr(args, "state", None):
        malos = [e for e in args.state if e not in estados]
        if malos:
            print(f"No replicas of {', '.join(malos)} here (states with replicas: "
                  f"{', '.join(e for e in estados if e) or 'none'})")
            return 1
        grupos = [g for g in grupos if g[0] in args.state]
    if getattr(args, "replicas", None):
        pedidas = {x if x.startswith("r") else f"r{x}" for x in args.replicas}
        hay = {os.path.basename(c) for _, reps in grupos for c, _ in reps}
        malas = sorted(pedidas - hay, key=lambda x: (len(x), x))
        if malas:
            print(f"There is no {', '.join(malas)} here (there are: {', '.join(sorted(hay, key=lambda x: (len(x), x)))})")
            return 1
        grupos = [(e, [(c, p) for c, p in reps if os.path.basename(c) in pedidas]) for e, reps in grupos]
    hijo = quitar_opcion(argv, ("--replicas", "--state"))
    total = sum(len(reps) for _, reps in grupos)
    print(f"In every replica ({total}): makep {comando} in its production folder\n")
    hechos = []
    for _, reps in grupos:
        for _, c_prod in reps:
            nombre = os.path.relpath(c_prod)
            print(f"===== {nombre} =====")
            if not os.path.isdir(c_prod):
                print("No production folder yet: skipped\n")
                hechos.append((nombre, "skipped (no production)"))
                continue
            motivo, extra = preparar(c_prod) if preparar else (None, [])
            if isinstance(motivo, Fallo):
                print(f"ERROR: {motivo}\n")
                corto = motivo.split(",")[0].split(" (")[0].split(":")[0]
                hechos.append((nombre, f"\033[31mERROR\033[0m ({corto})"))
                continue
            if motivo:
                print(f"{motivo}: skipped\n")
                hechos.append((nombre, f"skipped ({motivo.split(' (')[0].split(':')[0].lower()})"))
                continue
            rc = subprocess.run([sys.executable, script] + hijo + extra, cwd=c_prod,
                                env=dict(os.environ, MAKEP_REPLICA="1", PWD=c_prod)).returncode
            hechos.append((nombre, "ok" if rc == 0 else "\033[31mERROR\033[0m"))
            print()
    print("Replicas: " + ", ".join(f"{n} {t}" for n, t in hechos))
    return 0 if all(not t.startswith("\033") for _, t in hechos) else 1


def en_su_produccion(script, argv, d, comando):
    """En una réplica rN (con eq/ y prod/): `script argv` en rN/prod, que es donde está la dinámica"""
    c_prod = partes_replica(d["replica"])[1]
    if not os.path.isdir(c_prod):
        print(f"{os.path.basename(d['replica'])} has no prod/ folder yet")
        return 1
    print(f"(makep {comando} in {os.path.basename(d['replica'])}/{PROD}/)")
    return subprocess.run([sys.executable, script] + argv, cwd=c_prod,
                          env=dict(os.environ, MAKEP_REPLICA="1", PWD=os.path.realpath(c_prod))).returncode


def aqui_no(d, comando):
    """Mensaje para un comando de la dinámica (análisis, producción) lanzado en 01_build, 02_min o rN/eq. comando:
    'prod' (makep prod) o una frase ('the analyses')"""
    que, verbo = (comando, "go") if " " in comando else (f"makep {comando}", "goes")
    if d["tipo"] == "eq":
        return (f"This is the equilibration of {os.path.basename(d['replica'])}: {que} {verbo} in its production "
                f"folder (cd ../{PROD}), or from the project folder for every replica")
    carpeta = BUILD if d["tipo"] == "build" else MIN
    return (f"{carpeta}/ is the {'build' if d['tipo'] == 'build' else 'minimization'} of the project: {que} {verbo} "
            f"in the replicas: from the project folder ({os.path.relpath(d['raiz'])}) for every replica, or in "
            f"rN/{PROD} for one")


def quitar_opcion(argv, nombres):
    """argv sin esas opciones ni sus valores (--x a b, --x=a)"""
    fuera, saltando = [], False
    for a in argv:
        if a.split("=")[0] in nombres:
            saltando = "=" not in a
            continue
        if saltando and not a.startswith("-"):
            continue
        saltando = False
        fuera.append(a)
    return fuera
