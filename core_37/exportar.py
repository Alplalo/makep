# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later
"""
makep system diff y makep system export (en el portal, Python 3.7, sin cola).

    makep system diff [--state X]       lo que system.conf cambia de la propuesta del review (lo decidido a mano), lo
                                        que ha cambiado desde el build y lo que dio la protonación sobre el modelo
    makep system export [--output F]    un .tar.gz del proyecto para reproducirlo o entregarlo: la estructura, la
                                        configuración, los parámetros, las topologías, las entradas de la minimización,
                                        la equilibración y la producción (con sus semillas) y MANIFEST.txt con las
                                        versiones y el sha256 de cada fichero. Sin las trayectorias ni las salidas de
                                        la dinámica, ni lo que se vuelve a bajar (00_source/templates/, papers/)
"""

import datetime
import glob
import io
import json
import os
import re
import sys
import tarfile
import textwrap

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from modulos.config import JOBS_PATH  # noqa: E402
from modulos import proyecto  # noqa: E402

sys.path.insert(0, JOBS_PATH)
import sistema_utils as su  # noqa: E402
from utils import (EXT_RESTART, EXT_TOP, es_top_stripeado, es_copia_job, leer_json, leer_sistema,  # noqa: E402
                   sha256_fichero)

RAIZ_CODIGO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CARPETA_PADRE = os.path.join(proyecto.SOURCE, "parent")  # lo del padre de un hijo (derivacion.CARPETA_PADRE)
FICHERO_DERIVE = "derive.json"  # en 01_build/ de un hijo (derivacion.FICHERO)
FICHERO_PROTONACION = su.FICHERO_PROTONACION


# ------------------------------------------------------------------------------------------------ diff

def texto_decision(d):
    """'[protonation] A:95: HID -> HIP' de una entrada de su.decisiones"""
    antes = d["propuesta"] if d["propuesta"] is not None else "(none)"
    ahora = d["montado"] if d["montado"] is not None else "(removed)"
    return f"[{d['seccion']}] {d['clave']}: {antes} -> {ahora}"


def lineas_diff(p, estado, destino, carpeta="."):
    """Las líneas de makep system diff de un estado (destino: su carpeta del build)"""
    c = su.conf_estado(p, estado)
    nombre = estado or "system"
    r = proyecto.raiz(carpeta)

    def ruta(x):  # desde la raíz del proyecto (01_build/WT/...), o desde aquí fuera de un proyecto
        return os.path.normpath(os.path.relpath(os.path.abspath(x), r) if r else x)
    lin = []
    m = leer_sistema(destino)  # o el sistema.json de antes
    lin.append(f"{nombre} ({ruta(destino)}/): " + (
        f"built {m['fecha'][:16].replace('T', ' ')}" if m else "not built"))
    revision, de_conf = su.review_del_build(carpeta, c["general"].get("pdb"))
    if not revision:
        lin.append(f"  There is no review of {c['general'].get('pdb')} here: nothing to compare {su.FICHERO_CONF} with")
    elif not revision.get("propuesta"):
        lin.append("  The review of this PDB is from a version of makep that did not keep its proposal: makep system "
                   "review again to compare with it")
    else:
        dec = su.decisiones(su.propuesta_estado(revision, estado), c) or []
        lin.append(f"  Decided by hand (what {su.FICHERO_CONF} changes from the proposal of the review of "
                   f"{revision.get('fecha', '?')[:16].replace('T', ' ')}): "
                   + (f"{len(dec)}" if dec else "nothing"))
        lin += [f"    {texto_decision(d)}" for d in dec]
        if not de_conf:
            lin.append(f"  note: that review wrote its proposal to {su.FICHERO_PROPUESTA} ({su.FICHERO_CONF} was edited "
                       "before it)")
    if m:
        antes = m.get("conf_leida") or m.get("configuracion")
        cambios = su.cambios_conf(antes, c, m) if antes else []
        lin.append(f"  Changed since the build: {len(cambios) if cambios else 'nothing'}"
                   + (" (rebuild it: makep system build -q <queue> --overwrite"
                      + (f" --state {estado}" if estado else "") + ")" if cambios else ""))
        lin += [f"    {x}" for x in cambios]
        cambiados = [os.path.basename(os.path.dirname(f)) or f for f, sha in (m.get("parametros") or {}).items()
                     if not os.path.isfile(os.path.join(carpeta, f)) or sha256_fichero(os.path.join(carpeta, f)) != sha]
        if cambiados:
            lin.append(f"  Parameters changed since the build: {', '.join(dict.fromkeys(cambiados))}")
        pm = m.get("protonacion_modelo")
        if pm is None:
            lin.append("  Protonation on the built model: not checked (a build of before)")
        elif not pm.get("hecho"):
            lin.append(f"  Protonation on the built model: not checked ({pm.get('motivo')})")
        else:
            otros = pm.get("otro_estado") or []
            lin.append("  Protonation on the built model: " + (
                f"another charge state for {len(otros)}" if otros else "the same charge states")
                + (f", {len(pm.get('a_mano') or [])} set by hand kept" if pm.get("a_mano") else "")
                + (f", {len(pm.get('con_ligandos') or [])} would change with the built ligands"
                   if pm.get("con_ligandos") else "")
                + f" ({ruta(os.path.join(destino, FICHERO_PROTONACION))})")
            lin += [f"    {x['clave']} {x['montado']} -> {x['modelo']} ({su.pka_del_estado(x)[0]}"
                    + (f", {su.pka_del_estado(x)[1]:.1f} in the review" if su.pka_del_estado(x)[1] is not None
                       else "") + ")" for x in otros]
    return lin


def diff(args):
    """makep system diff: en la carpeta del build (01_build/)"""
    try:
        p = su.leer_conf()
    except OSError:
        print(f"There is no {su.FICHERO_CONF} here: first makep system review <pdb> -q <queue>")
        return 1
    todos = su.estados(p)
    pedidos = args.state or todos or [None]
    for e in pedidos:
        if e and e not in todos:
            print(f"There is no [state {e}] in {su.FICHERO_CONF} (there are: {', '.join(todos) or 'none'})")
            return 1
    bloques = [lineas_diff(p, e, e or ".") for e in pedidos]
    print("\n\n".join("\n".join(b) for b in bloques))
    return 0


# ------------------------------------------------------------------------------------------------ export

# Lo que no va: lo que se vuelve a bajar o es grande y sale de lo demás, las salidas y trayectorias de la dinámica
CARPETAS_FUERA = {"templates", "papers", "work", su.BUILD_ANTERIOR, "failed"}
RE_FUERA = re.compile(r"(^previous_min_|^failed_|^fallo_|_tleap\.pdb$|\.(nc|x|ncrst|mdcrd|crd|out|o|mdout|log|inf|"
                      r"info|err|tar\.gz|part|html|png|pdf)$|^mdinfo$|^system_jobs\.json$)")
# lo que sí, aunque sea una salida: los logs del build y de los parámetros (lo que dijo tleap)
RE_LOG_BUILD = re.compile(r"^(system_(build|params|review)_.*\.out|leap\.(log|out))$")


def _con_restart(nombre, sufijos):
    """¿Es nombre un restart (EXT_RESTART) que acaba en uno de esos sufijos (min2, eq_press)?"""
    base, ext = os.path.splitext(nombre)
    return ext in EXT_RESTART and any(base.endswith(s) for s in sufijos)


def _carpeta(r, rel, entra, recursivo=True, tambien=()):
    """Los ficheros de r/rel (relativos a r) que entra(nombre) acepta, sin CARPETAS_FUERA. Los de `tambien` (nombres)
    van aunque parezcan una topología sin agua (la del padre de un hijo de derive con dry en el nombre)"""
    res = []
    base = os.path.join(r, rel)
    if not os.path.isdir(base):
        return res
    for raiz_d, dirs, fich in os.walk(base):
        dirs[:] = sorted(d for d in dirs if d not in CARPETAS_FUERA and not RE_FUERA.search(d)
                         and not proyecto.es_cerrojo(d) and not es_copia_job(d)) if recursivo else []
        for f in sorted(fich):
            ruta = os.path.join(raiz_d, f)
            # ni un enlace roto, ni las topologías sin agua ni los guiones (envia_<job>.sh) de los análisis. Un enlace
            # (un top enlazado desde 01_build/) va con su contenido: el paquete no tiene a dónde apunta
            if entra(f) and os.path.exists(ruta) and not f.startswith("envia_") and (f in tambien or not (
                    os.path.splitext(f)[1] in EXT_TOP and es_top_stripeado(f))):
                res.append(os.path.relpath(ruta, r))
    return res


def ficheros_proyecto(r):
    """Los ficheros del proyecto r que van en el paquete (relativos a r), en orden"""
    res = [f for f in ("makep.conf", "measures.txt", "replicas.json") if os.path.isfile(os.path.join(r, f))]
    res += sorted(os.path.basename(f) for f in glob.glob(os.path.join(r, "methods*.txt")))
    # 00_source/: la estructura original y lo que leyó el review (sin las plantillas ni los artículos: se bajan)
    res += _carpeta(r, proyecto.SOURCE, lambda f: not RE_FUERA.search(f))
    # y en un hijo (makep system derive), lo del padre: su topología y el restart del que parte cada réplica, también
    # un .ncrst (RE_FUERA lo deja fuera como salida de la dinámica). De los restarts, los que cita derive.json: los de
    # un derive de antes (--overwrite con otro --frame) se quedan en 00_source/parent/ y no son de ninguna réplica
    citados = citados_padre(r)
    res += _carpeta(r, CARPETA_PADRE, lambda f: citados is None or os.path.splitext(f)[1] not in EXT_RESTART
                    or f in citados["restarts"], tambien=citados["top"] if citados else ())
    # 01_build/ y los estados: system.conf, review, el build (topologías, system.json, numbering...) y sus logs
    res += _carpeta(r, proyecto.BUILD, lambda f: RE_LOG_BUILD.match(f) or not RE_FUERA.search(f))
    # parameters/: los mol2, frcmod, params.json, site.json... sin work/ (Gaussian, sqm)
    res += _carpeta(r, "parameters", lambda f: not RE_FUERA.search(f))
    # 02_min/: las entradas, el guion, la comprobación y la última minimización (de la que salen las réplicas)
    res += _carpeta(r, proyecto.MIN, lambda f: (f.endswith((".in", ".rest", ".json", ".sh", ".list"))
                                                 or _con_restart(f, ("min2",)) or os.path.splitext(f)[1] in EXT_TOP))
    # y la estructura de la que parte el sub_min.sh de un makep min --continue (la minimizada de antes, apartada en
    # previous_min_<fecha>/, que lo demás deja fuera): sin ella ese guion no se puede correr
    for sub in [f for f in res if os.path.basename(f) == "sub_min.sh"]:
        # (sin comillas en $WORK_DIR, los guiones escritos por un makep de antes)
        m = re.search(r'cp -p "?\$WORK_DIR"?/(previous_min_[^\s"]+)', proyecto.texto(os.path.join(r, sub)))
        partida = os.path.join(os.path.dirname(sub), m.group(1)) if m else None
        if partida and os.path.isfile(os.path.join(r, partida)):
            res.append(partida)
    # réplicas: las entradas de la equilibración (sus semillas), su comprobación y su último restart, y las de la
    # producción (mdin, sub_prod.sh, el registro de los bloques), sin trayectorias ni salidas
    for _, reps in proyecto.replicas_desde(r):
        for rep, prod in reps:
            eq = proyecto.partes_replica(rep)[0]
            for d, fin in ((eq, ("eq_press",)), (prod, ())):
                if not os.path.isdir(d):
                    continue
                rel = os.path.relpath(d, r)
                res += _carpeta(r, rel, lambda f, fin=fin: (
                    f in ("mdin", "makep.conf", "measures.txt", "prod_blocks.txt", "prod_bloques.txt", "prod_jobs.txt",
                          "eq_check.json", "replicas.json")
                    or f.endswith((".in", ".rest", ".list", ".sh")) or os.path.splitext(f)[1] in EXT_TOP
                    or _con_restart(f, fin)), recursivo=False)
    for e in proyecto.estados(r):  # lo de la carpeta de un estado (al lado de sus rN)
        for f in ("replicas.json", "makep.conf", "measures.txt"):
            if os.path.isfile(os.path.join(r, e, f)):
                res.append(os.path.join(e, f))
    # del empaquetado de la membrana, solo cómo se hizo (los PDB de packmol salen de nuevo con pack.json)
    res = [f for f in res if f"{os.sep}membrane_pack{os.sep}" not in f"{os.sep}{f}"
           or os.path.basename(f) in ("pack.json", "packmol.inp")]
    return list(dict.fromkeys(res))


# Lo que lee una entrada de Amber con DISANG= (las restricciones de nmropt=1), relativo a su carpeta
_RE_DISANG = re.compile(r"^\s*DISANG\s*=\s*['\"]?([^\s,'\"]+)", re.MULTILINE | re.IGNORECASE)


def restricciones(r, ficheros):
    """Los ficheros de restricciones que leen las entradas de Amber del paquete (DISANG=, relativo a la carpeta de la
    entrada, donde corre su guion): ([(entrada, fichero)], avisos), rutas relativas a r. Antes no iban (de rN/prod
    solo iban los de la carpeta, sin subcarpetas) y la producción del paquete no corría (DISANG=restraints/
    k10.list). Uno que no está y lo escribe el guion de su carpeta (min.rest, <paso>.rest de restricciones.py) no
    hace falta. Uno fuera del proyecto o con su ruta absoluta, un aviso"""
    pares, avisos = [], []
    for f in ficheros:
        if not (f.endswith(".in") or os.path.basename(f) == "mdin"):
            continue
        carpeta = os.path.dirname(f)
        for d in dict.fromkeys(_RE_DISANG.findall(proyecto.texto(os.path.join(r, f)))):
            ruta = os.path.normpath(d if os.path.isabs(d) else os.path.join(r, carpeta, d))
            rel = os.path.relpath(ruta, r)
            if rel.startswith(".."):
                avisos.append(f"{f} reads {d} (DISANG), outside the project: not in the package")
                continue
            if not os.path.isfile(ruta):
                guiones = [g for g in glob.glob(os.path.join(r, carpeta, "*.sh")) if os.path.basename(d) in
                           proyecto.texto(g)]
                if not guiones:
                    avisos.append(f"{f} reads {d} (DISANG), which is not there")
                continue
            if os.path.isabs(d):
                avisos.append(f"{f} reads {d} (DISANG) by its absolute path: it is in the package as {rel}, write "
                              "a relative path in the input to run it from there")
            pares.append((f, rel))
    return pares, avisos


def huella_makep():
    """La huella del código de makep de aquí (utils.huella_makep: la misma que review.json, system.json, los metadatos
    de los análisis y methods.txt)"""
    import utils
    return utils.huella_makep(RAIZ_CODIGO)


def _json(ruta):
    return leer_json(ruta)


def versiones_proyecto(r, ficheros):
    """[(de dónde, {programa: versión})]: el review, el build de cada estado, los parámetros de cada ligando y sitio"""
    res = []
    for f in ficheros:
        nombre = os.path.basename(f)
        if nombre not in ("review.json", "system.json", "params.json", "site.json"):
            continue
        d = _json(os.path.join(r, f)) or {}
        v = dict(d.get("versiones") or {})
        if nombre == "site.json" and d.get("qm"):
            v.setdefault("qm", d["qm"] if isinstance(d["qm"], str) else json.dumps(d["qm"]))
        if v:
            res.append((f, v))
    return res


def semillas_proyecto(r, ficheros):
    """[(réplica, texto)]: las semillas (ig) de las entradas de la equilibración y de la producción de cada réplica"""
    res = []
    por_carpeta = {}
    for f in ficheros:
        if f.endswith(".in") or os.path.basename(f) == "mdin":
            por_carpeta.setdefault(os.path.dirname(f), []).append(f)
    for d, fs in sorted(por_carpeta.items()):
        partes = []
        for f in sorted(fs):
            try:
                with open(os.path.join(r, f), errors="replace") as g:
                    texto = g.read()
            except OSError:
                continue
            ig = re.findall(r"(?i)\big\s*=\s*(-?\d+)", texto)
            if ig:
                partes.append(f"{os.path.basename(f)} ig={ig[-1]}" + (" (random each time)" if ig[-1] == "-1" else ""))
        if partes:
            res.append((d, ", ".join(partes)))
    return res


def citados_padre(r):
    """{"restarts": nombres, "top": nombres} de 00_source/parent/ que cita 01_build/derive.json de un hijo de makep
    system derive (el restart de cada réplica y la topología del padre). None si no es un hijo"""
    d = _json(os.path.join(r, proyecto.BUILD, FICHERO_DERIVE))
    if not isinstance(d, dict) or not isinstance(d.get("padre"), dict):
        return None
    reps = [v for v in (d.get("replicas") or {}).values() if isinstance(v, dict) and v.get("restart")]
    return {"restarts": {os.path.basename(v["restart"]) for v in reps},
            "top": {os.path.basename(d["padre"]["top"])} if d["padre"].get("top") else set()}


def sobrantes_padre(r):
    """Los restarts de 00_source/parent/ que no cita derive.json (de un derive de antes): el aviso de que no van"""
    citados = citados_padre(r)
    carpeta = os.path.join(r, CARPETA_PADRE)
    if citados is None or not os.path.isdir(carpeta):
        return []
    return [f"{CARPETA_PADRE}/{f} is not the restart of any replica in derive.json (from a derive of before?): not "
            "in the package" for f in sorted(os.listdir(carpeta))
            if os.path.splitext(f)[1] in EXT_RESTART and f not in citados["restarts"]]


def derivado(r, ficheros):
    """Lo que dice el paquete de un hijo de makep system derive (01_build/derive.json): de qué padre viene y de qué
    restart parte cada réplica, con su sha256 frente al de derive.json; None si no es un hijo"""
    d = _json(os.path.join(r, proyecto.BUILD, FICHERO_DERIVE))
    if not isinstance(d, dict) or not isinstance(d.get("padre"), dict):
        return None
    sha = {f: sha256_fichero(os.path.join(r, f)) for f in ficheros if f.startswith(CARPETA_PADRE + os.sep)}
    padre = d["padre"]
    res = {"padre": padre.get("ruta"), "top": padre.get("top"),
           "top_igual": padre.get("top") in sha and sha[padre.get("top")] == padre.get("sha256_top"), "replicas": []}
    for rep, v in sorted((d.get("replicas") or {}).items(), key=lambda x: (len(x[0]), x[0])):  # r2 antes que r10
        if isinstance(v, dict):
            res["replicas"].append({"replica": rep, "restart": v.get("restart"), "bloque": v.get("bloque"),
                                    "ns": v.get("ns"), "igual": v.get("restart") in sha
                                    and sha[v.get("restart")] == v.get("sha256")})
    return res


def manifiesto(r, ficheros, fecha, copias, disang=(), avisos=()):
    """MANIFEST.txt (texto) y manifest.json (dict) del paquete: versiones, semillas, sha256 de cada fichero, las
    restricciones que lee cada entrada (disang: [(entrada, fichero)]) y lo que no va (avisos)"""
    datos = {"proyecto": os.path.basename(r), "ruta": r, "fecha": fecha, "makep": huella_makep(),
             "versiones": versiones_proyecto(r, ficheros), "semillas": semillas_proyecto(r, ficheros),
             "ficheros": [], "copias": copias, "restricciones": [], "fuera": list(avisos),
             "derivado": derivado(r, ficheros)}
    for f in ficheros:
        ruta = os.path.join(r, f)
        datos["ficheros"].append({"ruta": f, "bytes": os.path.getsize(ruta), "sha256": sha256_fichero(ruta)})
    sha = {x["ruta"]: x["sha256"] for x in datos["ficheros"]}
    datos["restricciones"] = [{"entrada": e, "fichero": x, "sha256": sha.get(x)} for e, x in disang]
    lin = [f"makep system export of {datos['proyecto']} ({r}), {fecha.replace('T', ' ')}",
           f"makep code of this export: {datos['makep']} (the first 12 digits of the sha256 of core_37, prog_jobs and "
           "prog_bash)", "The makep of each file under Versions is that of makep system when it was made", ""]
    lin += textwrap.wrap(
        "What it has: the structure (00_source), system.conf and the review, the build of each state (topology, "
        "coordinates, system.json, methods.txt, numbering.txt, protonation_check.txt), the parameters (parameters/), "
        "the inputs of the minimization, the equilibration and the production of each replica with their seeds, and "
        "the restarts they start from. Left out: the trajectories and outputs of the dynamics, the analyses, the "
        "reports, 00_source/templates/ and papers/ (downloaded again by the review), the work/ folders of the "
        "parameters (Gaussian, sqm), the job scripts of the analyses and the builds and replicas of before", 120)
    der = datos["derivado"]
    if der:
        lin += [""] + textwrap.wrap(
            f"Derived from {der['padre']} (makep system derive): {CARPETA_PADRE}/ has the topology of the parent "
            f"({der['top']}, {'the one in derive.json' if der['top_igual'] else 'NOT the one in derive.json'}) and "
            "the restart each replica starts from:", 120)
        lin += [f"  {x['replica']}: {x['restart']} (block {x['bloque']}"
                + (f", {x['ns']} ns of production" if x["ns"] is not None else "")
                + (")" if x["igual"] else ", NOT the one in derive.json)") for x in der["replicas"]]
    lin += ["", "Versions:"]
    for de, v in datos["versiones"]:
        lin.append(f"  {de}: " + ", ".join(f"{k} {x}" for k, x in sorted(v.items())))
    lin += ["", "Seeds (ig of the Amber inputs):"] + [f"  {d}: {t}" for d, t in datos["semillas"]]
    if datos["restricciones"]:
        lin += ["", "Restraint files read by the inputs (DISANG, at their path in the package):"]
        lin += [f"  {x['entrada']}: {x['fichero']} ({x['sha256']})" for x in datos["restricciones"]]
    if datos["fuera"]:
        lin += ["", "Warnings:"] + [f"  {a}" for a in datos["fuera"]]
    lin += ["", f"Files ({len(ficheros)}: bytes, sha256, path):"]
    lin += [f"  {x['bytes']:>12}  {x['sha256']}  {x['ruta']}" for x in datos["ficheros"]]
    if copias:
        lin += ["", "Copies (the same file: in the package, a hard link to the first one):"]
        lin += [f"  {a} = {b}" for a, b in copias]
    return "\n".join(lin) + "\n", datos


def exportar(args):
    """makep system export: desde cualquier carpeta del proyecto. -> 0 o 1"""
    r = proyecto.raiz()
    if not r:
        print(f"Not in a project (no {proyecto.BUILD}/ here or above): makep system export works from a project")
        return 1
    ficheros = ficheros_proyecto(r)
    # las restricciones que leen las entradas (DISANG=restraints/k10.list), en su sitio
    disang, avisos = restricciones(r, ficheros)
    avisos += sobrantes_padre(r)
    ficheros = list(dict.fromkeys(ficheros + [x for _, x in disang]))
    for aviso in avisos:
        print(f"Warning: {aviso}")
    # las copias del mismo fichero (el top en 02_min/, rN/eq y rN/prod): una vez, y el manifiesto dice dónde estaban
    vistos, unicos, copias = {}, [], []
    for f in ficheros:
        sha = sha256_fichero(os.path.join(r, f))
        if sha in vistos and os.path.getsize(os.path.join(r, f)) > 0:
            copias.append((f, vistos[sha]))
        else:
            vistos[sha] = f
            unicos.append(f)
    fecha = datetime.datetime.now().isoformat(timespec="seconds")
    nombre = re.sub(r"[^A-Za-z0-9_.-]", "_", os.path.basename(r))
    salida = os.path.abspath(args.output) if getattr(args, "output", None) else os.path.join(
        r, f"{nombre}_export_{fecha[:16].replace('-', '').replace(':', '').replace('T', '_')}.tar.gz")
    texto, datos = manifiesto(r, ficheros, fecha, copias, disang, avisos)
    prefijo = f"{nombre}_export"
    temporal = salida + ".part"
    with tarfile.open(temporal, "w:gz", dereference=True) as tar:
        for f in unicos:
            tar.add(os.path.join(r, f), arcname=f"{prefijo}/{f}", recursive=False)
        for f, de in copias:  # cada copia en su sitio, como un enlace duro al primero (su contenido, una vez)
            info = tar.gettarinfo(os.path.join(r, f), arcname=f"{prefijo}/{f}")
            info.type, info.linkname, info.size = tarfile.LNKTYPE, f"{prefijo}/{de}", 0
            tar.addfile(info)
        for arc, contenido in (("MANIFEST.txt", texto), ("manifest.json", json.dumps(datos, indent=1) + "\n")):
            b = contenido.encode("ascii", "replace")
            info = tarfile.TarInfo(f"{prefijo}/{arc}")
            info.size, info.mtime = len(b), int(datetime.datetime.now().timestamp())
            tar.addfile(info, io.BytesIO(b))
    os.replace(temporal, salida)
    total = sum(x["bytes"] for x in datos["ficheros"] if x["ruta"] in set(unicos))
    print(f"{os.path.relpath(salida)}: {len(ficheros)} files ({total / 1e6:.1f} MB before compressing, "
          f"{os.path.getsize(salida) / 1e6:.1f} MB) with MANIFEST.txt (versions, seeds and the sha256 of each file)"
          + (f". {len(copias)} copies of the same file stored once" if copias else ""))
    return 0
