# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
makep.conf: valores por defecto de una simulación (en su carpeta).

    # general: vale para todos los jobs que tengan esa opción
    queue = cpu
    remove_membrane = yes
    super_ref = ../cristal.pdb

    [rmsd]              # solo para ese job (sobrescribe lo general)
    stride = 10

Prioridad: lo indicado en el comando > makep.conf > valor por defecto.
Casi todas las claves se llaman como las opciones de submit_job.py (sin "--" y con "_"). Las que no (
pdb_frames...: una sola lista de claves para todos los jobs) las dice la plantilla (makep conf).

Ejecutado como script (makep conf): crea una plantilla o muestra lo que se aplica.
"""

import argparse
import configparser
import os
import sys

if __package__ in (None, ""):
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    from modulos.config import (STRIP_MASK, MAX_JOB_CPUS, JOBS_CONFIG, CLUSTERING_CONFIG, JOBS_PATH, segundos_tiempo,
                                TRAMO_JOBS, STRIP_KEY, FRAMES_KEY, SUPER_REF_JOBS, JOBS_POR_SCRIPT, leer_mem,
                                ALIAS_JOBS, QOS_DEFECTO, NIVELES_QOS, QUEUES, nombre_corto)
else:
    from .config import (STRIP_MASK, MAX_JOB_CPUS, JOBS_CONFIG, CLUSTERING_CONFIG, JOBS_PATH, segundos_tiempo,
                         TRAMO_JOBS, STRIP_KEY, FRAMES_KEY, SUPER_REF_JOBS, JOBS_POR_SCRIPT, leer_mem,
                         ALIAS_JOBS, QOS_DEFECTO, NIVELES_QOS, QUEUES, nombre_corto)

# validar_tramo de prog_jobs/utils.py: la misma sintaxis en el portal (CLI, makep.conf, menú) y en el job
if JOBS_PATH not in sys.path:
    sys.path.insert(0, JOBS_PATH)
import utils as _job_utils  # noqa: E402
import sitio_comun  # noqa: E402
import umbrales as _umbrales  # noqa: E402  (los umbrales de las interacciones: prog_jobs/umbrales.py, sin numpy)
# Las opciones propias de los jobs (su conversor, si llevan un fichero, si van en makep.conf), y los conversores de
# las claves de aquí: prog_jobs/opciones_jobs.py
import opciones_jobs as _oj  # noqa: E402
from opciones_jobs import (  # noqa: E402
    SI, NO, _bool, _int_positivo, _entero_no_negativo, _float_positivo, _ph, _fraccion, _bloques, _porcentaje,
    _real_entre, _opcion, _texto, _sitios, _sitios_puntos, mascara)
validar_tramo = _job_utils.validar_tramo
AYUDA_TRAMO = _job_utils.AYUDA_TRAMO
AYUDA_SITIO = sitio_comun.AYUDA_SITIO
leer_sitio = sitio_comun.leer_sitio
AYUDA_SITIO_PUNTOS = sitio_comun.AYUDA_SITIO_PUNTOS
AYUDA_SITIO_DESDE = sitio_comun.AYUDA_SITIO_DESDE
leer_sitio_puntos = sitio_comun.leer_sitio_puntos
# TRAMO_JOBS, STRIP_KEY, FRAMES_KEY, SUPER_REF_JOBS (qué parámetros acepta cada job): de JOBS_CONFIG en config.py

CONF_FILE = "makep.conf"


def _cpus(valor):
    n = _int_positivo(valor)
    if n > MAX_JOB_CPUS:
        raise ValueError(f"maximum {MAX_JOB_CPUS}")
    return n


def _opcion_entera(*validas):
    """Un entero de los de validas: el igb de MM-GBSA es un número (en la CLI, type=int con sus choices). Con _opcion
    era texto ("8"), y la CLI, que valida con este conversor, rechazaba --igb 1, 2, 5 y 8"""
    elegir = _opcion(*(str(v) for v in validas))

    def conv(valor):
        return int(elegir(str(valor).strip()))
    return conv


def _tiempo(valor):
    segundos_tiempo(valor)  # ValueError si no es válido
    return valor


def _cola(valor):
    try:
        from modulos.config import resolver_cola, colas_validas
    except ImportError:
        from .config import resolver_cola, colas_validas
    if resolver_cola(valor) is None:
        raise ValueError(f"unknown queue (valid: {colas_validas()})")
    return valor


def absoluta_sitio_puntos(valor):
    """Los ficheros de unos --site-points ('bolsillo=pocket.pdb'), con su ruta absoluta desde aquí"""
    if isinstance(valor, (list, tuple)):
        return [absoluta_sitio_puntos(x) for x in valor]
    nombre, igual, ruta = str(valor).rpartition("=")
    return nombre + igual + os.path.abspath(ruta)


def _jobs(valor):
    jobs = [ALIAS_JOBS.get(j, j) for j in valor.split()]
    validos = [c["script"] for c in JOBS_CONFIG.values()]
    malos = [j for j in jobs if j not in validos]
    if malos:
        raise ValueError(f"unknown jobs: {', '.join(malos)}")
    return jobs


# clave -> conversor. Mismos nombres que los "dest" de argparse en submit_job.py
CLAVES = {
    "queue": _cola,
    "qos": _opcion(*NIVELES_QOS) if NIVELES_QOS else _texto,  # los niveles del perfil (sin ninguno, no se usa)
    "cpus": _cpus,
    "time": _tiempo,           # --time de SLURM (8h, 6:00:00...); máximo, el límite de la cola
    "remove_membrane": _bool,
    "strip_mask": mascara,
    "super_ref": _texto,
    "super_top": _texto,
    "super_mask": mascara,
    "super_ref_mask": mascara,
    "start": _int_positivo,
    "stop": _int_positivo,
    "stride": _int_positivo,
    "method": _opcion("hieragglo", "dbscan", "kmeans", "dpeaks"),
    "target": _opcion("all", "protein", "ligands"),
    "mem": leer_mem,
    "percent": _porcentaje,    # sasa/mmgbsa: % final de la trayectoria
    "jobs": _jobs,  # solo para makep pipeline
    "name": _texto,  # solo para makep report: nombre del informe (report_<name>.html)
    "blocks": _int_positivo,   # makep prod: número total de bloques
    "per_job": _int_positivo,  # makep prod: bloques por job
    "rst": _texto,             # makep prod: estructura de partida del bloque 1
    "analysis": _jobs,         # makep prod: pipeline a enviar cuando acabe la cadena
    "temperature": _float_positivo,  # makep replicas / prod: temperatura (K) de la equilibración y la producción
    "barostat": _opcion("berendsen", "montecarlo"),  # makep replicas: el barostato de la eq en agua
    "frames": _int_positivo,   # mmgbsa: número de frames a calcular
    "igb": _opcion_entera(1, 2, 5, 8),  # mmgbsa: modelo GB
    "saltcon": _float_positivo,  # mmgbsa: concentración de sal (M)
    "ligand": _texto,          # mmgbsa (y ligand, interactions): solo estos ligandos (nombres de residuo, con comas)
    "decomp": _bool,           # mmgbsa: descomposición por residuo
    "range": validar_tramo,    # análisis: "50%", "500-1100ns", "20000-40000" (frames), "all"
}
# Las opciones propias de los jobs con "params" (ring_width, site...): las de la tabla de
# opciones_jobs.py que van en makep.conf, con su conversor. stride y ligand, que usan también los jobs de antes,
# tienen que llevar el mismo (comprobar_claves)
CLAVES_TABLA = _oj.claves_conf()
DISTINTAS_TABLA = sorted(k for k, conv in CLAVES_TABLA.items() if CLAVES.get(k, conv) is not conv)
CLAVES.update(CLAVES_TABLA)
# Los umbrales de las interacciones (hbond_da_max, salt_d_max...: umbrales.CLAVES_CONF), cada uno con su intervalo
# razonable (umbrales.LIMITES): un valor de fuera es un error, no un criterio
CLAVES_INTERACCIONES = tuple(_umbrales.CLAVES_CONF)
CLAVES.update({clave: _umbrales.conversor(clave) for clave in CLAVES_INTERACCIONES})
# Claves que son un fichero: una ruta relativa es desde la carpeta del makep.conf que la dice (antes, desde la carpeta
# donde se usaba: la del makep.conf del proyecto no existía en cada rN/prod)
def tipo_argparse(clave):
    """El conversor de makep.conf de clave como type de argparse: la línea de órdenes y makep.conf aceptan lo mismo
    (antes `--min-occupancy 150` o `--cutoff -1` pasaban por la CLI y makep.conf los rechazaba)"""
    return _oj.tipo_argparse(CLAVES[clave], clave)


CLAVES_FICHERO = ("super_ref", "super_top", "rst") + tuple(_oj.claves_fichero())  # las de los jobs, de su tabla
# Opciones de JOBS_CONFIG que no van en makep.conf a propósito (las de conf=None en opciones_jobs.py): --full de
# fulltraj (con "full = yes" se rehacía la completa entera cada vez, y --outdated no la repite), y lo que se pide para
# una vez (los frames y los restarts de rst2pdb)
SOLO_CLI = _oj.solo_cli()
# Claves de makep.conf que en la sección de un job no son su opción: "frames" es el número de frames de MM-GBSA, y en
# [rst2pdb] se aceptaba y no hacía nada (sus frames, --frames, solo van en la línea de comandos)
OTRA_COSA_EN = {("rst2pdb", "frames"): "the frames of rst2pdb go on the command line (makep submit-rst2pdb --frames "
                                       "150ns,last), not in makep.conf"}


def comprobar_claves():
    """Las "opciones" de cada job de JOBS_CONFIG que makep.conf no aceptaría (falta su conversor en CLAVES): antes
    'waters' y 'pocket' de ligand/metals salían en la plantilla y, descomentadas, todos los comandos acababan con
    'unknown key'. Lista vacía = bien"""
    return ([f"{c['script']}: option '{o}' is not a makep.conf key (add it to CLAVES in sim_config.py)"
             for c in JOBS_CONFIG.values() for o in c.get("opciones", []) if o not in CLAVES and o not in SOLO_CLI]
            + [f"makep.conf key '{k}': another converter in prog_jobs/opciones_jobs.py than in CLAVES of sim_config.py"
               for k in DISTINTAS_TABLA])
# Nombres que tenían antes las claves (en castellano): siguen valiendo
CLAVES_ANTIGUAS = {"porcentaje": "percent", "nombre": "name", "bloques": "blocks", "por_job": "per_job",
                   "analisis": "analysis", "ligando": "ligand", "tramo": "range", "angulo": "angle",
                   "min_ocupacion": "min_occupancy"}
SECCIONES = ["pipeline", "report", "prod", "replicas", "landscape", "min", "system"]  # además de los jobs
# Los comandos que de su sección solo leen la cola y el QOS (cola_desde_conf): [min] y [system] los prometía la
# documentación, y daban "unknown section"
SOLO_COLA = {"min": "makep min", "system": "makep system"}
# Las claves que usa la sección de cualquier job: las del envío
CLAVES_ENVIO = {"queue", "qos", "cpus", "mem", "time"}
# Las claves propias de los jobs de antes, que no van por "opciones" (sus grupos de MAKEP_PARAMS: job_params_desde)
CLAVES_JOBS_ANTES = {"cluster": {"method", "target"}, "sasa": {"percent", "stride"},
                     "mmgbsa": {"decomp", "frames", "igb", "ligand", "percent", "saltcon"},
                     "measures": {"fel", "file", "init", "measure", "stride"}}


def claves_de_job(job):
    """Las claves que usa un job de JOBS_CONFIG en su sección de makep.conf, que son también las opciones que llegan a
    su script: las del envío, su "opciones", las de sus canales (la máscara de strip, super_ref, los frames, el tramo)
    y, en los jobs de antes, sus claves propias. Una clave de otro job en su sección no hacía nada y no se decía
    ([rmsd] igb = 8)"""
    c = JOBS_POR_SCRIPT[job]
    claves = CLAVES_ENVIO | set(c.get("opciones") or []) | CLAVES_JOBS_ANTES.get(job, set())
    if job in STRIP_KEY:
        claves |= {"remove_membrane", "strip_mask"}
    if job in SUPER_REF_JOBS:
        claves |= {"super_ref", "super_top", "super_mask", "super_ref_mask"}
    if job in FRAMES_KEY:
        claves |= {"start", "stop", "stride"}
    if job in TRAMO_JOBS:
        claves |= {"range"}
    return claves


_AVISADOS = set()  # (fichero, aviso) ya dichos: makep.conf se lee varias veces en un mismo comando


def cadena_conf(carpeta="."):
    """
    makep.conf que aplican en esa carpeta, de lo general a lo particular: en un proyecto, el de su carpeta, el del
    estado, el de la réplica... hasta el de aquí (fuera de un proyecto, desde la carpeta que tiene las réplicas r1,
    r2...). Así uno en la carpeta del proyecto vale para todas las réplicas y uno en rN/prod solo cambia lo suyo
    """
    if __package__ in (None, ""):
        from modulos import proyecto
    else:
        from . import proyecto
    real = os.path.realpath(carpeta)
    d = proyecto.lugar(carpeta)
    tope = d["raiz"] or proyecto.carpeta_de_replicas(d)
    carpetas = [real]
    if tope and (real + os.sep).startswith(os.path.realpath(tope) + os.sep):
        while carpetas[-1] != os.path.realpath(tope):
            carpetas.append(os.path.dirname(carpetas[-1]))
    return [os.path.join(c, CONF_FILE) for c in reversed(carpetas) if os.path.isfile(os.path.join(c, CONF_FILE))]


def cargar(ruta=CONF_FILE):
    """
    makep.conf -> {"DEFAULT": {...}, "<job>": {...}} con valores ya convertidos: los de cadena_conf() de su carpeta
    juntos (el más cercano manda). Si no hay ninguno devuelve {}. Si hay errores los imprime y sale (mejor que
    enviar un job con una opción que no es la que el usuario cree).
    """
    rutas = cadena_conf(os.path.dirname(ruta) or ".") if os.path.basename(ruta) == CONF_FILE else \
        [ruta] if os.path.exists(ruta) else []
    conf = {}
    for r in rutas:
        datos = leer(r)
        # lo general de uno más cercano pasa por delante de lo de un job de uno más lejano: stride = 5 en
        # [general] de r2/prod gana al [rmsd] stride = 10 del proyecto (antes ganaba el del proyecto)
        for clave in datos.get("DEFAULT", {}):
            for seccion, valores in conf.items():
                if seccion != "DEFAULT":
                    valores.pop(clave, None)
        for seccion, valores in datos.items():
            conf.setdefault(seccion, {}).update(valores)
    return conf


def leer(ruta):
    """Un makep.conf -> {"DEFAULT": {...}, "<job>": {...}} (sale con los errores, si los hay)"""
    parser = configparser.ConfigParser(inline_comment_prefixes=("#", ";"), interpolation=None)
    parser.optionxform = str  # respetar mayúsculas de las claves
    with open(ruta) as f:
        contenido = f.read()
    try:
        parser.read_string("[DEFAULT]\n" + contenido)
    except configparser.Error as e:
        print(f"Error in {ruta}: {e}")
        sys.exit(1)

    jobs_validos = {c["script"] for c in JOBS_CONFIG.values()} | set(SECCIONES)
    errores, avisos = [], []
    conf = {}
    secciones = [("DEFAULT", parser.defaults())] + [
        (s, {k: v for k, v in parser.items(s) if k not in parser.defaults() or parser.get(s, k, raw=True) != parser.defaults()[k]})
        for s in parser.sections()
    ]
    for seccion, valores in secciones:
        seccion = ALIAS_JOBS.get(seccion, seccion)
        if seccion != "DEFAULT" and seccion not in jobs_validos:
            errores.append(f"[{seccion}]: unknown section (valid: {', '.join(sorted(jobs_validos))})")
            continue
        conf.setdefault(seccion, {})
        for clave, valor in valores.items():
            clave = CLAVES_ANTIGUAS.get(clave, clave)
            if (seccion, clave) in OTRA_COSA_EN:
                errores.append(f"[{seccion}] {clave}: {OTRA_COSA_EN[(seccion, clave)]}")
                continue
            if clave not in CLAVES:
                errores.append(f"{clave}: unknown key")
                continue
            try:
                conf[seccion][clave] = CLAVES[clave](valor.strip())
            except ValueError as e:
                valor = valor.replace("\n", "\\n")  # un valor que sigue en la línea de abajo, en una línea
                errores.append(f"{clave} = {valor}: {e}")
                continue
            if seccion in SOLO_COLA and clave not in CLAVES_ENVIO - {"cpus", "mem", "time"}:
                avisos.append(f"[{seccion}] {clave}: {SOLO_COLA[seccion]} only reads queue and qos from makep.conf, "
                              "so it does nothing there")
            if seccion in JOBS_POR_SCRIPT and clave not in claves_de_job(seccion):
                usan = sorted(j for j in JOBS_POR_SCRIPT if clave in claves_de_job(j))
                avisos.append(f"[{seccion}] {clave}: {seccion} does not use it, so it does nothing there"
                              + (f" (an option of {', '.join(usan)})" if usan else ""))
            if clave in CLAVES_FICHERO:
                aqui = os.path.dirname(os.path.abspath(ruta))
                conf[seccion][clave] = desde_carpeta(conf[seccion][clave], aqui)

    # los umbrales de las interacciones, entre sí (el corte no puede pasar de hasta donde se guarda...): los de cada
    # sección con los generales de este fichero
    for seccion, valores in conf.items():
        juntos = dict(conf.get("DEFAULT", {}), **valores)
        if any(k in valores for k in CLAVES_INTERACCIONES):
            errores += incoherencias_umbrales(juntos)
    if errores:
        print(f"Errors in {os.path.abspath(ruta)}:")
        for e in errores:
            print(f"  - {e}")
        sys.exit(1)
    nuevos = [a for a in avisos if (os.path.abspath(ruta), a) not in _AVISADOS]
    if nuevos:
        print(f"Warnings in {os.path.abspath(ruta)}:")
        for a in nuevos:
            print(f"  - {a}")
            _AVISADOS.add((os.path.abspath(ruta), a))
    return conf


def desde_carpeta(valor, carpeta):
    """Un fichero de makep.conf (o varios: matrices) con ruta relativa -> desde la carpeta de ese makep.conf, si
    existe ahí. Si no existe ahí, como estaba (relativa a donde se use)"""
    if isinstance(valor, (list, tuple)):
        return [desde_carpeta(x, carpeta) for x in valor]
    if not os.path.isabs(valor) and os.path.exists(os.path.join(carpeta, valor)):
        return os.path.join(carpeta, valor)
    return valor


def absoluta(valor):
    """La ruta absoluta de un fichero (o de varios) desde la carpeta de ahora: lo que va al job"""
    if isinstance(valor, (list, tuple)):
        return [absoluta(x) for x in valor]
    return os.path.abspath(valor)


def incoherencias_umbrales(valores):
    """Lo que no cuadra entre los umbrales de las interacciones de unos valores de makep.conf o de la línea de órdenes
    (umbrales.incoherencias, sobre los de la tabla con esos cambios). Lista vacía = bien"""
    c = _umbrales.defecto()
    c.update({_umbrales.CLAVES_CONF[k]: v for k, v in valores.items() if k in CLAVES_INTERACCIONES and v is not None})
    return _umbrales.incoherencias(c)


def valores_job(conf, job):
    """Valores que aplican a un job: generales + los de su sección"""
    valores = dict(conf.get("DEFAULT", {}))
    valores.update(conf.get(job, {}))
    return valores


def valores_replicas(conf):
    """Los valores de makep replicas: los generales, encima los de [prod] y encima los de [replicas]. Antes [prod] y
    encima valores_job de [replicas], que trae otra vez los generales: qos = normal general pisaba el qos = low de
    [prod]"""
    valores = valores_job(conf, "prod")
    valores.update(conf.get("replicas", {}))
    return valores


def cola_y_qos(comando, conf=None):
    """(queue, qos) de makep.conf para un comando (min, system, landscape, prod, replicas, pipeline) o un job, o None
    en lo que no diga: los generales con los de su sección encima, y en replicas los de [prod] con los de [replicas]
    encima (como replicas.py). landscape, solo los de [landscape]: sin cola, makep landscape dice lo que hay y cómo
    enviarlo, y la general lo convertiría en un envío que nadie ha pedido. conf: el de cargar() si no se da"""
    conf = cargar() if conf is None else conf
    if comando == "landscape":
        valores = conf.get("landscape", {})
    elif comando == "replicas":
        valores = valores_replicas(conf)
    else:
        valores = valores_job(conf, comando)
    return valores.get("queue"), valores.get("qos")


def cola_desde_conf(args, comando, conf=None):
    """args.queue y args.qos que no se dieron en la línea de órdenes -> los de makep.conf del comando (cola_y_qos), y
    el qos, si tampoco está ahí, QOS_DEFECTO. Dice lo que sale de makep.conf como makep submit-<job> ("(from
    makep.conf: queue=cpu)"): -q y --qos mandan. Para min, system y landscape, que solo leían -q y daban "Missing
    queue" aunque makep.conf la dijera"""
    cola, qos = cola_y_qos(comando, conf)
    usados = {}
    if not args.queue and cola:
        args.queue = usados["queue"] = cola
    if not args.qos and qos:
        usados["qos"] = qos
    args.qos = args.qos or qos or QOS_DEFECTO
    if usados:
        print(f"(from {CONF_FILE}: " + ", ".join(f"{k}={v}" for k, v in usados.items()) + ")")


def job_params_desde(job, v):
    """
    Traduce valores (de makep.conf o de la CLI) a los parámetros de JobManager.envia_job.
    Solo añade un grupo de parámetros si alguno de sus valores está en `v`.
    """
    p = {}
    if job in STRIP_KEY and ("remove_membrane" in v or "strip_mask" in v):
        mascara = v.get("strip_mask")
        p[STRIP_KEY[job]] = {
            "remove_membrane": bool(v.get("remove_membrane")),
            "strip_mask": STRIP_MASK if mascara is None else mascara,
        }
    if job in SUPER_REF_JOBS and v.get("super_ref"):
        p["SUPER_REF"] = {"ref": v["super_ref"], "top": v.get("super_top"),
                          "mask": v.get("super_mask"), "ref_mask": v.get("super_ref_mask")}
    if job in FRAMES_KEY and any(k in v for k in ("start", "stop", "stride")):
        p[FRAMES_KEY[job]] = {"start": v.get("start") or 1, "stop": v.get("stop"),
                              "stride": v.get("stride") or 1}
    if v.get("time"):
        p["TIME"] = v["time"]
    if v.get("mem"):
        p["MEM_GB"] = v["mem"]
    if v.get("gpu") is not None:  # --gpu / --cpu (config.con_gpu)
        p["GPU"] = bool(v["gpu"])
    if job == "cluster":
        if v.get("method"):
            p["CLUSTERING_METHOD"] = v["method"]
        if v.get("target"):
            p["CLUSTERING_TARGET"] = v["target"]
    if job == "sasa":
        if v.get("percent") is not None:
            p["SASA_PORCENTAJE"] = v["percent"]
        if v.get("stride") is not None:
            p["SASA_STRIDE"] = v["stride"]
    # Las claves internas de MMGBSA y MEDIDAS siguen siendo las de antes (están en los metadatos de los análisis
    # hechos, que --outdated reutiliza)
    if job == "mmgbsa":
        claves = {"percent": "porcentaje", "frames": "frames", "igb": "igb", "saltcon": "saltcon",
                  "ligand": "ligando", "decomp": "decomp"}
        mm = {interna: v[k] for k, interna in claves.items() if v.get(k) is not None}
        if mm:
            p["MMGBSA"] = mm
    if job == "measures":
        claves = {"file": "fichero", "measure": "medida", "stride": "stride", "fel": "fel"}
        mp = {interna: v[k] for k, interna in claves.items() if v.get(k)}
        if mp:
            p["MEDIDAS"] = mp
    c = JOBS_POR_SCRIPT.get(job, {})
    if c.get("params"):  # jobs con opciones propias declaradas en JOBS_CONFIG (membrane, ligand...)
        # los ficheros, con su ruta absoluta desde aquí
        propias = {k: absoluta(v[k]) if k in CLAVES_FICHERO else absoluta_sitio_puntos(v[k]) if k == "site_points"
                   else v[k] for k in c.get("opciones", []) if v.get(k) is not None}
        if propias:
            p[c["params"]] = propias
    if job in TRAMO_JOBS and v.get("range"):
        p["TRAMO"] = v["range"]
    return p


def _lineas_cola_plantilla():
    """Las líneas de "queue =" de la plantilla, con las colas del perfil de sitio (nombre corto y partición) y lo que
    dice de ellas, partido detrás de la columna de los comentarios"""
    import textwrap
    colas = list(QUEUES.values())
    ids = [str(i) for i in range(1, len(colas) + 1)]
    ids = " and ".join([", ".join(ids[:-1]), ids[-1]]) if len(ids) > 1 else ids[0]
    texto = (" / ".join(f"{nombre_corto(c)} ({c['name']})" for c in colas) + f". {ids} also work"
             + ("s" if len(colas) == 1 else "") + ". For every command that submits (system, min, replicas, prod, "
             "pipeline, submit-<job>) but makep landscape (only its [landscape]). The menu asks with the load of each "
             "queue")
    cabeza = f"# queue = {nombre_corto(colas[0]):<20} "
    cabeza = cabeza.ljust(31)
    trozos = textwrap.wrap(texto, width=83)  # como el resto de la plantilla, que acaba antes de la columna 118
    return "\n".join([cabeza + "# " + trozos[0]] + ["#".ljust(31) + "# " + x for x in trozos[1:]])


_COLA_PRIMERA = nombre_corto(next(iter(QUEUES.values())))
_COLA_ULTIMA = nombre_corto(list(QUEUES.values())[-1])

PLANTILLA = f"""# makep.conf: default values for THIS simulation (menu, makep submit-* and makep pipeline)
# Priority: what you give on the command line (-q, --stride...) > this file > built-in default.
# In a project, the makep.conf of the project folder applies to every replica, and one in a folder of the project
# (r2/prod, a state folder...) changes only what it says, there.
# Remove the "#" from what you want to use. "makep conf" shows what applies to each job.

# --- General (applies to every job that has that option) ---
{_lineas_cola_plantilla()}
# qos = low                    # low (default: free resources, lower priority) / normal (group quota). In the menu,
#                              # what Enter gives
# time = 8h                    # time limit of each job (8h, 90m, 6:00:00...). Better in each job's section.
#                              # Without it, each job's own (fulltraj 8h, sasa 12h...: makep submit-<job> -h). Max. 1 day
# mem = 16                     # memory of each job in GB (16, 16G, 500M). Better in each job's section. Without
#                              # it, each job's own (rmsd 8, cluster 16...: makep submit-<job> -h)
# remove_membrane = no         # yes / no
# strip_mask = {STRIP_MASK}
# super_ref = ../crystal.pdb   # align to an external reference (PDB, or rst + super_top)
# super_top = ../wt/wt.top
# range = 50%                  # part of the run analysed by rmsd, sasa, cluster, pca, pockets, mmgbsa,
#                              # measures, membrane, secstruct, ligand, bridges, metals, interactions,
#                              # protonation:
#                              # "50%" (the last 50 %), "500-1100ns", "500ns-", "20000-40000" (frames), "all"

# --- Per job: [fulltraj] [rst2pdb] [rmsd] [sasa] [cluster] [pca] [pockets] [mmgbsa] [measures]
# [membrane] [secstruct] [ligand] [bridges] [metals] [interactions] [protonation] [hydration] [pipeline]
# [report] [prod] [replicas] [landscape] [min] [system]
# [rmsd]
# stride = 10
# start = 1
# stop = 5000

# [cluster]
# range = 50%                  # default: the last 50 % (above 10 000 frames the stride goes up by itself)
# method = {CLUSTERING_CONFIG.get("method", "hieragglo")}   # hieragglo / dbscan / kmeans / dpeaks
# target = all                 # all / protein / ligands
# max_frames = 10000           # above it the stride goes up (0 = no limit: hieragglo needs frames^2 of memory)
# protein_mask = :1-120@CA,C,N,O   # atoms of the protein clustering (default: the backbone of the protein residues)
# mem = 32                     # GB

# [pca]
# modes = 2                    # principal components exported as a PDB each (the motion between its extremes)

# [rst2pdb]
# membrane_view = yes          # with a membrane: nothing fitted, the protein in the centre of the box plane and the
#                              # bilayer flat at mid-height (to see the protein turn, tilt or anchor)

# [sasa]
# percent = 20                 # last % of the trajectory that is analysed (or range = 500-1100ns...)
# stride = 10                  # one frame out of N

# [pockets]                    # pockets with mdpocket or the makep engine (without water and ions)
# max_frames = 1000            # above it the stride goes up (0 = no limit)
# frequency = 50               # % of the frames a grid point has to be in a pocket
# pockets = 3                  # the largest pockets (and that of each ligand) followed frame by frame. With mdpocket
#                              # the default is 0, none (only the map and the sites): following is the slow step
# ligands = keep               # keep (part of the structure) / remove (their sites become pockets too)
# site = quinone=A:120,A:318,A:380 FAD   # sites followed frame by frame (separated by spaces, as --site)
# site_points = mypocket=pocket.pdb      # a site given by the points of a PDB (as a pocket chosen from mdpocket)
# site_from = frame0.pdb       # the structure on which those points were chosen (superposed by the common CA)
# engine = mdpocket            # mdpocket / makep (the grid engine of makep: probe volumes, every pocket followed)
# lipids = content             # content (removed: the report says how much they fill) / wall (part of the structure)
# With engine = makep, its values (these are the defaults):
# grid_step = 0.5              # Å between grid points (0.25: about 8 times slower)
# probe = 1.4                  # Å: the probe (a water)
# large_probe = 3              # Å: the probe that defines the outside
# trim = 1                     # Å: closer than this to the outside is not a pocket
# min_frame_volume = 10        # Å³: a pocket region of one frame, at least
# min_pocket_volume = 30       # Å³: a region of the map, to be a pocket
# expanded_frequency = 10      # %: the points of lower frequency joined to each pocket for its volume per frame
# open_volume = 30             # Å³ of pocket in its region: it opens (default: min_pocket_volume)
# close_volume = 10            # Å³: it closes below this (default: min_frame_volume)

# [hydration]                  # the water of the protein: its density, sites, residence and channels
# stride = 1                   # one frame out of N of the chunks of the production (1: every frame)

# [mmgbsa]
# percent = 50                 # last % of the trajectory
# frames = 200                 # frames to compute (spread over that part)
# igb = 5                      # 5 (OBC, mbondi2 radii) / 8 (GBn2, mbondi3)
# ligand = LIG                 # only these ligands (default: all)
# decomp = yes                 # per-residue decomposition

# [measures]                   # distances/angles/dihedrals of measures.txt (see makep submit-measures -h)
# range = all
# stride = 1

# [membrane]                   # thickness, area per lipid, order of the tails and the radial profile around the
#                              # protein (it reads the chunks)
# range = 50%
# stride = 10                  # one frame out of N of the chunks
# ring_width = 5               # Å: the rings of the radial profile (each leaflet and the thickness by distance from
#                              # the protein axis)

# [secstruct]                  # secondary structure (DSSP) and radius of gyration
# stride = 10                  # one frame out of N

# [ligand]                     # ligand card, is it still bound and where: pose, time in the site, native
#                              # contacts (reads the chunks)
# max_frames = 2000            # frames analysed at most (the stride goes up)
# cutoff = 4.0                 # A, native contacts: heavy atoms of the ligand and the protein in the start
# waters = 50                  # closest waters to the ligand kept in each frame (for the poses)
# pocket = 10                  # A around the ligand in the starting structure: the pocket and its CA for the fit

# [bridges]                    # salt bridges and H bonds of the protein (makep compare: gained and lost)
# cutoff = 4.0                 # A, between the charged groups of the acid and the base

# [metals]                     # metal sites: donors, distances and coordination number (reads the chunks)
# waters = 10                  # closest waters kept in each frame per metal site

# [protonation]                # protonation along the dynamics: PROPKA on frames of the production against the
#                              # states that were built (reads the chunks)
# max_frames = 50              # frames analysed at most, spread over the range (the stride goes up)
# ph = 7.0                     # default: the pH of the review of the project (makep system review)
# pka_margin = 1.0             # a median pKa closer than this to the pH is doubtful (default: the one of the review)

# [interactions]               # with what each ligand interacts, frame by frame (H bonds, salt bridges,
#                              # hydrophobic, pi, metal, water bridges; reads the chunks)
# max_frames = 2000            # frames analysed at most (the stride goes up)
# ligand = LIG                 # only these ligands (default: all)
#                              # The thresholds, each with its default, its unit and what it measures. A value
#                              # outside its sensible range is an error. An analysis made with other thresholds
#                              # shows as outdated in makep status (makep pipeline --outdated redoes it)
{chr(10).join(_umbrales.lineas_plantilla())}

# [pipeline]
# jobs = fulltraj rmsd sasa

# [report]
# name = WT_R1                 # report_WT_R1.html (default: system + distinctive folder)

# [prod]                       # makep prod: production in chained blocks (1 GPU)
# blocks = 200                 # total number of mdin blocks (200 x 5 ns = 1 us)
# per_job = 30                 # blocks per job (default: the ones that fit in about 20 h)
# rst = ../system_eq_press.rst  # starting structure of block 1 (default *eq_press.rst / *eq_6.rst)
# analysis = fulltraj rmsd sasa  # pipeline submitted to run when the chain finishes
# temperature = 300            # K, also for makep replicas (equilibration and production)
# barostat = berendsen         # makep replicas, the NPT steps of the equilibration in water: berendsen or montecarlo

# [landscape]                  # makep landscape: without a queue it only says what there is and how to submit it.
# queue = {_COLA_PRIMERA:<20} # with this one it submits (the general queue does not apply here)

# [min]                        # makep min: its queue and QOS (otherwise the general ones)
# queue = {_COLA_ULTIMA}
# [system]                     # makep system (review, build, params): its queue and QOS
# qos = normal
"""


def main():
    """makep conf: crea la plantilla si no hay ninguno (en un proyecto, en su carpeta: vale para todas las réplicas);
    si hay, muestra lo que aplica aquí a cada job y de qué ficheros sale"""
    rutas = cadena_conf()
    if not rutas:
        if __package__ in (None, ""):
            from modulos import proyecto
        else:
            from . import proyecto
        d = proyecto.lugar(".")
        destino = os.path.join(d["raiz"] or proyecto.carpeta_de_replicas(d) or ".", CONF_FILE)
        with open(destino, "w") as f:
            f.write(PLANTILLA)
        print(f"Created {os.path.abspath(destino)} (all commented out).")
        if os.path.dirname(os.path.abspath(destino)) != os.path.realpath("."):
            print("It is the one of the project: it applies to every replica (a makep.conf in a folder of the project "
                  "overrides it only there).")
        print("Edit it and run 'makep conf' again to see what applies to each job.")
        return 0

    conf = cargar()
    print("Files (the last one, the closest, wins: also its general values over a job section of the ones before): "
          + ", ".join(os.path.relpath(r) for r in rutas) + "\n")
    if not any(conf.values()):
        print("No active value (all commented out).")
        return 0
    general = conf.get("DEFAULT", {})
    if general:
        print("General: " + ", ".join(f"{k}={v}" for k, v in general.items()))
    for job in [c["script"] for c in JOBS_CONFIG.values()] + SECCIONES:
        propios = conf.get(job, {})
        if propios:
            print(f"[{job}] " + ", ".join(f"{k}={v}" for k, v in propios.items()))
    return 0


if __name__ == "__main__":
    # Aquí y no en main(): quien la llame desde otro programa no le pasa sus argumentos
    argparse.ArgumentParser(prog="makep conf", description="Creates makep.conf (the default values of this simulation "
                            "or project), or shows what applies here if there is one.").parse_args()
    sys.exit(main())
