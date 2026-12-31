# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Montaje del sistema (makep system): lo que comparten el portal (core_37/sistema.py y modulos/sistema_*.py, Python
3.7) y el job (prog_jobs/sistema_job.py): leer el PDB, clasificar sus residuos y leer/escribir system.conf.

system.conf (lo escribe "review", lo editas tú, lo usa "build"):

    [general]           pdb, name, force field, water, box, salt, chains, crystal waters/ions, hmr...
    [ligands]           RES = yes/no           (los HETATM que no son agua ni iones)
    [parameters]        RES = ficheros          (mol2/lib/off/prep + frcmod; "missing" si no se encontraron; bcc / resp:
                                                 los hace makep system params en parameters/RES/)
    [protonation]       A:45 = HID              (cadena:número -> nombre de Amber; lo que no está, el estándar)
    [bonds]             A:23@SG = A:87@SG       (disulfuros detectados y los que añadas)
    [metals]            A:500 = mcpb            (metales y clusters: modelo enlazado de MCPB.py o nonbonded)
    [state N1H]         lo que cambia en ese estado (claves de [general]); y sus propias secciones
    [state N1H: parameters] / [state N1H: protonation] / [state N1H: ligands] / [state N1H: bonds]

Con estados, "build" hace una carpeta por estado (01_system/N1H, 01_system/O2H) con el mismo protocolo.
Los sistema.conf de antes (secciones, claves y valores en castellano: [ligandos], campo_fuerzas, si...) se siguen
leyendo: leer_conf() los traduce (ANTIGUOS).
"""

import configparser
import difflib
import glob
import hashlib
import itertools
import json
import math
import os
import re
import shutil
import subprocess
import sys

from utils import sha256_fichero, escribir_atomico, AGUAS as AGUAS_TOP, CON_631GS, MODIFICADOS, MODIFICADOS_AMBER
from utils import leer_review, leer_sistema, residuos_pdb, ruta_compat, a_ascii, superponer
from lj1264 import AGUAS as AGUAS_1264

FICHERO_CONF = "system.conf"
FICHERO_CONF_ANTIGUO = "sistema.conf"
FICHERO_PROPUESTA = "system_proposal.conf"
# El build de antes mientras se hace otro (sistema_job.montar_con_respaldo): vuelve si el nuevo falla, y se queda aquí
# si SLURM lo mata a medias
BUILD_ANTERIOR = "previous_build"


def review_del_build(carpeta, pdb):
    """(review.json de carpeta, de_conf): {} si no es del PDB del build (por su sha256: antes se miraba solo el nombre,
    y el review de otro fichero con el mismo nombre ponía su fuente en methods.txt). de_conf = además escribió
    system.conf (o system.conf es su propuesta): solo entonces su pH, su protonación y su propuesta son las de
    system.conf. Un review de prueba (--ph 5) con system.conf ya editado deja la suya en system_proposal.conf, y
    methods.txt decía "at pH 5" y "Set by hand instead of the prediction" de lo que había propuesto el de antes"""
    r = leer_review(carpeta)
    ruta = os.path.join(carpeta, pdb or "")
    if r is None or not r.get("sha256_pdb") or not os.path.isfile(ruta) or r["sha256_pdb"] != sha256_fichero(ruta):
        return {}, False
    return r, review_es_de_conf(r, carpeta)


def review_es_de_conf(r, carpeta):
    """¿Es de este review (r: review.json) el system.conf de la carpeta? Si lo escribió él (su "conf" es
    system.conf, o no lo dice) o si system.conf es su propuesta (su sha256_conf es el de ahora). La regla de
    review_del_build y de montaje_cambiado, que la llevaban escrita cada una"""
    conf = ruta_conf(carpeta)
    return r.get("conf") in (None, FICHERO_CONF) or (
        bool(r.get("sha256_conf")) and os.path.isfile(conf) and r["sha256_conf"] == sha256_fichero(conf))


def build_terminado(destino, top):
    """None si top (el .parm7 de un build, en destino) es el de un build terminado: su system.json existe y apunta su
    sha256 (makep system build solo lo escribe si la verificación pasa). Si no, por qué no. Sin system.json ni logs de
    un build, una topología que no hizo makep system: None (se usa como está). Lo mira makep min: antes partía de lo
    que dejara un build que falló, o del .parm7 nuevo de un --overwrite que falló con el system.json de antes. Un
    build de antes (sistema.json) también: antes se usaba como estaba, sin mirar su sha256"""
    if not os.path.isfile(ruta_compat(os.path.join(destino, "system.json"))):
        if os.path.isfile(os.path.join(destino, BUILD_ANTERIOR, "system.json")):
            return (f"is from a build that did not finish (the one of before is in {BUILD_ANTERIOR}/): makep system "
                    "build -q <queue> again")
        if any(glob.glob(os.path.join(d, "system_build_*.out")) for d in (destino, os.path.dirname(destino) or ".")):
            return "is what a build that failed left (no system.json): makep system says why"
        return None
    m = leer_sistema(destino)
    if m is None:
        return "has a system.json that cannot be read"
    if m.get("top") == os.path.basename(top) and m.get("sha256_top") and sha256_fichero(top) != m["sha256_top"]:
        return ("is not the one that was built (its sha256 is not the one of system.json): makep system verify, or "
                "makep system build -q <queue> --overwrite")
    return None


def parametros_cambiados(meta, carpeta="."):
    """Los parámetros (de ligandos y de sitios metálicos) que han cambiado o ya no están desde el build de este
    system.json, por su carpeta en parameters/ (SAM, metal_A262): el .parm7 se montó con los de antes. Las rutas de
    system.json son desde la carpeta de system.conf (01_build)"""
    return list(dict.fromkeys(os.path.basename(os.path.dirname(f)) or f
                              for f, sha in (meta.get("parametros") or {}).items()
                              if not os.path.isfile(os.path.join(carpeta, f))
                              or sha256_fichero(os.path.join(carpeta, f)) != sha))


def build_desfasado(destino, carpeta=None, estado=None):
    """Lo que ha cambiado desde el build de destino (su system.json): ['system.conf (mcpb_opt: hydrogens -> all, qm:
    orca -> mixed)', 'the parameters of metal_A500'], para "... changed since the build". [] si está al día, si no hay
    system.json o si system.conf no se lee (eso lo dice quien lo lee). carpeta = la de system.conf
    (01_build; con estados, la de encima de destino). En la ronda 5 del cluster, con el finish del sitio fallido y el
    build cancelado, makep system y makep status decían "Next: makep min" sobre la topología de la ronda anterior"""
    if carpeta is None:
        carpeta = os.path.dirname(os.path.normpath(destino)) if estado else destino
    m = leer_sistema(destino)
    if m is None:
        return []
    motivos = []
    antes = m.get("conf_leida") or m.get("configuracion")
    conf = ruta_conf(carpeta)
    if antes and os.path.isfile(conf):
        try:
            cambios = cambios_conf(antes, conf_estado(leer_conf(conf), estado), m)
        except (configparser.Error, ConfMal, OSError, KeyError, ValueError):
            cambios = []
        if cambios:
            motivos.append(f"{os.path.basename(conf)} (" + ", ".join(cambios[:3])
                           + (" ..." if len(cambios) > 3 else "") + ")")
    cambiados = parametros_cambiados(m, carpeta)
    if cambiados:
        motivos.append(f"the parameters of {', '.join(cambiados)}")
    return motivos


# La protonación sobre el modelo del build (system.json "protonacion_modelo", de sistema_job.protonacion_modelo): makep
# min y makep replicas no siguen si da otra carga que no es dudosa a un residuo, salvo --ignore-protonation-check, que
# lo apunta aquí para ese build (su sha256_top): un build nuevo lo vuelve a preguntar
FICHERO_PROTONACION = "protonation_check.txt"
FICHERO_PROTONACION_ACEPTADA = "protonation_accepted.json"
# El build que paró antes de tleap por la protonación sobre el modelo: lo que paró y la
# configuración que leyó (con otra, ya no vale). makep system build --apply-protonation-check o --keep-protonation
FICHERO_PARADA_PROTONACION = "protonation_stop.json"


def pendientes_protonacion(pm):
    """Lo que para el build (y makep min con un build de antes) de una protonación sobre el modelo (system.json
    "protonacion_modelo"): otra carga que no es dudosa (a menos de pka_margin del pH) ni de un mutado (pdb2pqr pone su
    cadena lateral: su pKa es una suposición), una His mutada sin su estado escrito (nadie decidió su tautómero) y lo
    puesto a mano en la base que un estado hereda cerca de lo que cambia, con otra carga. Los demás puestos a mano van
    aparte (se respetan)"""
    if not (pm or {}).get("hecho"):
        return []
    return [x for x in pm.get("otro_estado") or [] if not x.get("dudoso") and not x.get("mutado")] + \
        list(pm.get("mutados_sin_estado") or []) + \
        [x for x in pm.get("heredados_cerca") or [] if not x.get("dudoso") and not x.get("mutado")]


def aceptados_protonacion(destino, sha256_top=None):
    """{(clave, montado, modelo)} de lo decidido en destino (FICHERO_PROTONACION_ACEPTADA): las decisiones de makep
    system build --keep-protonation valen para cualquier build con esos estados; lo aceptado con makep min
    --ignore-protonation-check, solo para el build de ese sha256_top"""
    try:
        with open(os.path.join(destino, FICHERO_PROTONACION_ACEPTADA)) as f:
            a = json.load(f)
        return {(x.get("clave"), x.get("montado"), x.get("modelo")) for x in a.get("residuos") or []
                if (x.get("sha256_top", a.get("sha256_top")) is None
                    or x.get("sha256_top", a.get("sha256_top")) == sha256_top)}
    except (OSError, ValueError, AttributeError, TypeError):
        return set()


def protonacion_pendiente(destino):
    """Lo que para makep min y makep replicas en el build de destino (su system.json): pendientes_protonacion sin lo
    ya decidido o aceptado para este build. [] sin la comprobación (un build de antes, o sin pdb2pqr). Un build de
    ahora ya paró antes de tleap: solo queda lo que se decidió mantener"""
    m = leer_sistema(destino)
    if m is None:
        return []
    aceptados = aceptados_protonacion(destino, m.get("sha256_top"))
    return [x for x in pendientes_protonacion(m.get("protonacion_modelo"))
            if (x["clave"], x.get("montado"), x["modelo"]) not in aceptados]


def aceptar_protonacion(destino, pendientes, por, decision=False):
    """Lo que se mantiene como está montado, con quién lo decidió (se junta con lo de antes). decision (makep system
    build --keep-protonation): vale para cualquier build con esos estados. Si no (makep min --ignore-protonation-check),
    solo para este build (su sha256_top)"""
    sha = None
    if not decision:
        sha = (leer_sistema(destino) or {}).get("sha256_top")
    ruta = os.path.join(destino, FICHERO_PROTONACION_ACEPTADA)
    try:
        with open(ruta) as f:
            antes = json.load(f)
        viejos = [dict(x, sha256_top=x.get("sha256_top", antes.get("sha256_top"))) for x in antes.get("residuos") or []]
    except (OSError, ValueError, AttributeError):
        viejos = []
    import datetime
    fecha = datetime.datetime.now().isoformat(timespec="seconds")
    nuevos = [dict({k: x.get(k) for k in ("clave", "montado", "modelo", "pka", "pka_review")}, sha256_top=sha,
                   por=por, fecha=fecha) for x in pendientes]
    claves = {x["clave"] for x in nuevos}
    escribir_atomico(ruta, json.dumps({"residuos": [x for x in viejos if x.get("clave") not in claves] + nuevos},
                                      indent=1) + "\n")


def protonacion_parada(destino, leida):
    """Los residuos por los que paró el último build de destino antes de tleap (FICHERO_PARADA_PROTONACION), si la
    configuración de ese estado es la que leyó (leida: conf_estado de ahora). [] si no paró o si ya es otra"""
    try:
        with open(os.path.join(destino, FICHERO_PARADA_PROTONACION)) as f:
            d = json.load(f)
    except (OSError, ValueError):
        return []
    if not isinstance(d, dict) or cambios_conf(d.get("conf_leida") or {}, leida):
        return []
    return d.get("pendientes") or []


def parada_protonacion_actual(carpeta_build, estado=None):
    """protonacion_parada del estado con el system.conf de carpeta_build (01_build/) tal como está ([] si no se lee)"""
    try:
        leida = conf_estado(leer_conf(ruta_conf(carpeta_build)), estado)
    except (OSError, configparser.Error, ValueError, KeyError):
        return []
    return protonacion_parada(os.path.join(carpeta_build, estado) if estado else carpeta_build, leida)


def escribir_protonacion(ruta, seccion, valores, comentarios=None):
    """Pone en system.conf las líneas 'clave = valor' (valores) en la sección activa [seccion] (cambia la línea de
    una clave que ya está; si la sección no está, al final). El resto del fichero, tal cual. comentarios: {clave:
    texto} para su comentario"""
    with open(ruta) as f:
        lineas = f.read().split("\n")

    def linea(k):  # las nuevas, en ASCII (lo demás del fichero no se toca)
        return a_ascii(f"{k} = {valores[k]}".ljust(19) + (f" # {comentarios[k]}" if (comentarios or {}).get(k)
                                                          else ""))
    sitio = _seccion(lineas, seccion)
    if sitio is None:
        _insertar(lineas, len(lineas), [f"[{seccion}]"] + [linea(k) for k in valores])
    else:
        ini, fin = sitio
        hechas = set()
        for i in range(ini + 1, fin):
            k = lineas[i].partition("=")[0].strip()
            if not lineas[i].lstrip().startswith("#") and "=" in lineas[i] and k in valores:
                lineas[i] = linea(k)
                hechas.add(k)
        lineas[fin:fin] = [linea(k) for k in valores if k not in hechas]
    escribir_atomico(ruta, "\n".join(lineas))


def pka_dudoso(pka, pka_lig, ph, margen, de_lig=False):
    """¿Es dudoso el estado de un titulable? El pKa del que sale (el de con ligandos si de_lig: el bolsillo de un
    ligando que se monta; si no, el de sin ellos) a menos del margen del pH, o los dos pKa a cada lado del pH. La
    regla del review, la de la protonación sobre el modelo del build (comparar_protonacion) y la de la protonación a
    lo largo de la dinámica (makep submit-protonation)"""
    return abs((pka_lig if de_lig else pka) - ph) < margen or (pka_lig is not None and (pka > ph) != (pka_lig > ph))


def pka_del_estado(x):
    """(texto del pKa del que sale el estado de una fila de la protonación sobre el modelo, el del review o None): el
    de con ligandos si el residuo toma su estado de él ("por_ligandos": el bolsillo de un ligando que se monta), con
    el de sin ligandos detrás. Antes los mensajes del build daban el de sin ligandos: "LYS with pKa 6.8" a pH 7"""
    if x.get("por_ligandos") and x.get("pka_ligandos") is not None:
        rev = x.get("pka_ligandos_review") if x.get("pka_ligandos_review") is not None else x.get("pka_review")
        return f"pKa {x['pka_ligandos']:.1f} with ligands ({x['pka']:.1f} without)", rev
    return f"pKa {x['pka']:.1f}", x.get("pka_review")


def lineas_protonacion_pendiente(pendientes, destino, estado, orden):
    """Lo que dicen makep min y makep replicas cuando paran por la protonación sobre el modelo (destino: la carpeta del
    build del estado, relativa a donde se está; orden: el comando, sin --ignore-protonation-check)"""
    def pka(x):
        if x.get("sin_estado") or x.get("pka") is None:  # una His mutada sin su estado
            return "a mutated His without its state"
        texto, rev = pka_del_estado(x)
        return texto + (f", {rev:.1f} in the review" if rev is not None else "")
    seccion = f"[state {estado}: protonation]" if estado else "[protonation]"
    lin = [f"{estado or 'system'}: on the built model the pKa gives another charge state to "
           + ", ".join(f"{x['clave']} ({x['montado']} built, {x['modelo']} with {pka(x)})" for x in pendientes)
           + f". See {os.path.normpath(os.path.join(destino, FICHERO_PROTONACION))}",
           f"  To build it: in {seccion} of {os.path.normpath(os.path.join(destino, '..') if estado else destino)}/"
           f"{FICHERO_CONF}"]
    lin += [f"    {x['clave']} = {x['modelo']}" for x in pendientes]
    lin += [f"  then makep system build -q <queue> --overwrite{f' --state {estado}' if estado else ''} and {orden} "
            "again. To keep the states as they are built: " + orden + " --ignore-protonation-check"]
    return lin


# Los ligandos con centros quirales con la otra configuración que en su CCD (ligandos.nombres_ccd: un docking que dio
# otro estereoisómero con el código de este). El review lo avisaba, pero el build montaba el enantiómero de la DHT con
# el nombre DHT sin decir nada, makep system daba el siguiente paso y methods.txt no lo decía (otra sesión con 2AMA).
# Ahora el build lo apunta en system.json "estereo" (y en su log y en methods.txt), y makep min y makep
# replicas no siguen hasta decidirlo, como con la protonación, salvo --ignore-stereo-check (FICHERO_ESTEREO_ACEPTADO,
# para ese build)
FICHERO_ESTEREO_ACEPTADO = "stereo_accepted.json"


def estereo_ligandos(c, lista):
    """Los ligandos que entran en el sistema con algún centro quiral con la otra configuración que en su CCD:
    [{"resn", "clave", "invertidos", "quirales" (los que se pudieron mirar), "quirales_ccd" (los del CCD)}]"""
    return [{"resn": r["resn"], "clave": r["clave"], "invertidos": list(r["invertidos"]), "quirales": r.get("quirales"),
             "quirales_ccd": r.get("quirales_ccd")}
            for r in lista if r.get("tipo") == "ligando" and r.get("invertidos") and en_sistema(c, r)]


def texto_estereo(x):
    """ligandos.texto_estereo"""
    import ligandos  # aquí: ligandos va después de sistema_utils (tests/capas.py, HACIA_ATRAS)
    return ligandos.texto_estereo(x)


def estereo_pendiente(destino):
    """Los ligandos del build de destino (su system.json "estereo") con centros quirales con la otra configuración que
    en su CCD, sin los ya aceptados para este build (FICHERO_ESTEREO_ACEPTADO). [] si no hay (o un build de antes)"""
    m = leer_sistema(destino)
    if m is None:
        return []
    pendientes = list(m.get("estereo") or [])
    try:
        with open(os.path.join(destino, FICHERO_ESTEREO_ACEPTADO)) as f:
            a = json.load(f)
        if a.get("sha256_top") and a["sha256_top"] == m.get("sha256_top"):
            aceptados = {(x.get("clave"), tuple(x.get("invertidos") or ())) for x in a.get("ligandos") or []}
            pendientes = [x for x in pendientes if (x["clave"], tuple(x["invertidos"])) not in aceptados]
    except (OSError, ValueError, AttributeError):
        pass
    return pendientes


def aceptar_estereo(destino, pendientes, por):
    """--ignore-stereo-check: los ligandos aceptados para este build (con su sha256_top), y quién"""
    m = leer_sistema(destino) or {}
    import datetime
    escribir_atomico(os.path.join(destino, FICHERO_ESTEREO_ACEPTADO), json.dumps({
        "sha256_top": m.get("sha256_top"), "fecha": datetime.datetime.now().isoformat(timespec="seconds"), "por": por,
        "ligandos": [{k: x.get(k) for k in ("resn", "clave", "invertidos")} for x in pendientes]}, indent=1) + "\n")


def lineas_estereo_pendiente(pendientes, estado, orden):
    """Lo que dicen makep min y makep replicas cuando paran por los centros quirales de un ligando (orden: el comando,
    sin --ignore-stereo-check)"""
    lin = [f"{estado or 'system'}: {x['resn']} {x['clave']} is built with {texto_estereo(x)}: another molecule with "
           f"the name {x['resn']}" for x in pendientes]
    lin += ["  If it is not the molecule you want: fix it in the structure (a docking pose made from a SMILES without "
            "its stereochemistry?) or give it the code of that stereoisomer, then makep system build -q <queue> "
            f"--overwrite{f' --state {estado}' if estado else ''} and {orden} again. To simulate it as it is: {orden} "
            "--ignore-stereo-check"]
    return lin


def comprobar_protonacion(destino, estado, orden, ignorar, dry_run, por):
    """makep min y makep replicas: True si se sigue (la protonación sobre el modelo del build no da otra carga, o
    --ignore-protonation-check, que lo apunta para este build y ya no se pregunta). Estaba dos veces, en minimizacion
    y en replicas"""
    pendientes = protonacion_pendiente(destino)
    if not pendientes:
        return True
    for linea in lineas_protonacion_pendiente(pendientes, os.path.relpath(destino), estado, orden):
        print(linea)
    if not ignorar:
        return False
    if not dry_run:
        aceptar_protonacion(destino, pendientes, por)
    print(f"{estado or 'system'}: (--ignore-protonation-check: built as it is, written in "
          f"{os.path.relpath(os.path.join(destino, FICHERO_PROTONACION_ACEPTADA))})")
    return True


def comprobar_estereo(destino, estado, orden, ignorar, dry_run, por):
    """makep min y makep replicas: True si se sigue (ningún ligando con otra configuración, o --ignore-stereo-check,
    que lo apunta para este build y ya no se pregunta)"""
    pendientes = estereo_pendiente(destino)
    if not pendientes:
        return True
    for linea in lineas_estereo_pendiente(pendientes, estado, orden):
        print(linea)
    if not ignorar:
        return False
    if not dry_run:
        aceptar_estereo(destino, pendientes, por)
    print(f"{estado or 'system'}: (--ignore-stereo-check: built as it is, written in "
          f"{os.path.relpath(os.path.join(destino, FICHERO_ESTEREO_ACEPTADO))})")
    return True


def ruta_conf(carpeta="."):
    """system.conf de la carpeta, o el sistema.conf de antes si solo hay ese (si no hay ninguno, system.conf)"""
    nuevo = os.path.join(carpeta, FICHERO_CONF)
    viejo = os.path.join(carpeta, FICHERO_CONF_ANTIGUO)
    return viejo if not os.path.exists(nuevo) and os.path.exists(viejo) else nuevo


def conf_sin_tocar(carpeta="."):
    """¿system.conf es la propuesta del último review tal cual la escribió? (review.json apunta su sha256): entonces no
    tiene nada decidido por el usuario y un review nuevo (el del _transplant.pdb, con otro PDB) la reemplaza"""
    r = leer_review(carpeta) or {}
    try:
        return r.get("conf") == FICHERO_CONF and r.get("sha256_conf") == sha256_fichero(
            os.path.join(carpeta, FICHERO_CONF))
    except OSError:
        return False


def avisos_review(carpeta="."):
    """Los puntos con ! de la portada de review.txt ([{"n", "tag", "texto"}]) si system.conf es la propuesta del review
    tal cual (conf_sin_tocar): se va a montar sin que nadie haya decidido nada. Si se ha editado, [] (se ha mirado)"""
    if not conf_sin_tocar(carpeta):
        return []
    return (leer_review(carpeta) or {}).get("puntos_aviso") or []


def texto_avisos_review(avisos, ancho=110):
    """Las líneas con los ! del review que se repiten al montar: '  ! 1 [general] chains = A: biological assembly...'"""
    return [f"  ! {x['n']:>2} {x['tag']:<13} " + (x["texto"] if len(x["texto"]) <= ancho else x["texto"][:ancho - 3]
                                                 + "...") for x in avisos]


def ph_o_muestra(texto):
    """El pH de makep system review --ph: un número, o "sample" (el de la muestra de RMN o de la cristalización, que
    sabe el review con la cabecera: sistema_job.ph_de). ValueError si no es ninguno"""
    if str(texto).strip().lower() == "sample":
        return "sample"
    return float(texto)


def destino_propuesta(carpeta="."):
    """Dónde deja el review su propuesta: system.conf si no hay (ni un sistema.conf de antes) o si es la del review
    anterior sin tocar. Si no, system_proposal.conf: no se pisa lo que se ha editado"""
    return FICHERO_CONF if not os.path.exists(ruta_conf(carpeta)) or conf_sin_tocar(carpeta) else FICHERO_PROPUESTA


def propuesta_pendiente(carpeta="."):
    """Un system_proposal.conf más nuevo que system.conf que monta otro PDB (el review de un _transplant.pdb tras el
    del modelo, con system.conf ya editado): (pdb de system.conf, pdb de la propuesta) o None. Con system.conf editado
    después (se copió lo que se quería), ya no"""
    conf, prop = ruta_conf(carpeta), os.path.join(carpeta, FICHERO_PROPUESTA)
    if not (os.path.exists(conf) and os.path.exists(prop)) or os.path.getmtime(prop) <= os.path.getmtime(conf):
        return None
    try:
        a, b = (leer_conf(r)["general"].get("pdb") for r in (conf, prop))
    except (configparser.Error, KeyError, OSError):
        return None
    return (a, b) if a != b else None

AMINOACIDOS = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU", "LYS", "MET", "PHE",
               "PRO", "SER", "THR", "TRP", "TYR", "VAL",
               # variantes de Amber (protonación, disulfuros) y las de otros programas
               "HID", "HIE", "HIP", "HSD", "HSE", "HSP", "CYX", "CYM", "ASH", "GLH", "LYN", "ARN", "TYM", "MSE",
               "LYH"}
# Agua en un PDB: los nombres de agua de los tops menos los que en el CCD son otra molécula, un ligando en un cristal
# (T3P es la timidina 3'-fosfato, OPC un lípido, SPC y TP3 inhibidores)
OTRA_MOLECULA_CCD = {"SPC", "OPC", "T3P", "TP3"}
AGUAS = set(AGUAS_TOP) - OTRA_MOLECULA_CCD
# SOL: agua en GROMACS y la L-sorbosa en el CCD. En un residuo de un PDB, agua solo sin carbonos (es_agua); en los
# códigos del CCD (los ligandos de las estructuras del RCSB, donde el agua es HOH), nunca
AGUA_O_MOLECULA = {"SOL"}
AGUAS_CCD = AGUAS - AGUA_O_MOLECULA


def es_agua(resn, atomos=()):
    """¿Un residuo de agua? Por su nombre (AGUAS) y, si ese nombre es también una molécula del CCD (SOL), sin carbonos
    (antes una L-sorbosa de un cristal se quitaba como agua)"""
    if resn not in AGUAS:
        return False
    return resn not in AGUA_O_MOLECULA or not any(
        (a.get("elemento") or a.get("el") or re.sub(r"[^A-Za-z]", "", a.get("nombre", ""))[:1]).upper() == "C"
        for a in atomos)

# Iones de un átomo: nombre en el PDB -> nombre del residuo en las librerías de iones de Amber. FE es Fe3+ en el CCD y en
# atomic_ions.lib (antes se montaba como FE2, Fe2+: la carga cambiaba sin aviso). Las unidades de atomic_ions.lib: BR,
# IOD, LI, RB, CS (antes Br-, I-, Li+, Rb+ y Cs+, que tleap no tiene: un yoduro de SAD paraba el build en la 1ª pasada)
IONES = {"NA": "Na+", "K": "K+", "CL": "Cl-", "BR": "BR", "IOD": "IOD", "LI": "LI", "RB": "RB", "CS": "CS",
         "MG": "MG", "CA": "CA", "ZN": "ZN", "MN": "MN", "FE": "FE", "FE2": "FE2", "CU": "CU", "CO": "CO",
         "NI": "NI", "CD": "CD", "SR": "SR", "BA": "BA", "HG": "HG",
         # los de CARGA_ION que tienen residuo en atomic_ions.lib de Amber (antes CU1, el Cu+, salía como ligando)
         "CU1": "CU1", "AL": "AL", "AG": "AG", "CR": "CR", "PD": "PD", "PT": "PT",
         # los de 3+ del CCD que no tienen ion de Lennard-Jones en Amber: COMO_DOS_MAS
         "MN3": "MN", "3CO": "CO", "3NI": "NI"}
# Mn3+, Co3+ y Ni3+ (antes salían como ligandos sin parámetros): nonbonded, con el ion 2+ de atomic_ions.lib (con su
# carga, +2), y con mcpb con la suya (CARGA_ION: 3)
COMO_DOS_MAS = {"MN3": "Mn3+", "3CO": "Co3+", "3NI": "Ni3+"}
# El átomo de las unidades de atomic_ions.lib que no se llama como ella (las demás: Na+ es Na+, MG es MG)
ATOMO_ION = {"IOD": "I", "CU1": "CU"}
METALES = {"MG", "CA", "ZN", "MN", "FE", "FE2", "CU", "CO", "NI", "CD", "SR", "BA", "HG", "CU1", "AL", "AG", "CR",
           "PD", "PT", "MN3", "3CO", "3NI"}
# Aditivos de cristalización habituales: se proponen fuera
ADITIVOS = {"GOL", "EDO", "PEG", "PGE", "PG4", "1PE", "P6G", "SO4", "PO4", "ACT", "ACY", "DMS", "MPD", "BME",
            "FMT", "IMD", "TRS", "EPE", "MES", "CIT", "NO3", "SCN", "IPA", "EOH", "MOH", "BU3", "CL3", "DIO", "ETF",
            "PE4", "PE8", "2PE", "12P", "15P", "HEZ", "MRD", "TAR", "MLI", "NHE", "CXS",
            # tampones (5TWA: bis-tris propano), crioprotectores, detergentes y reductores
            "B3P", "BTB", "CAC", "FLC", "MLA", "SIN", "TLA", "BCN", "MPO", "PIN", "AZI", "NH4", "BCT", "CO3",
            "PGO", "PG0", "PG5", "PE5", "7PE", "P33", "BU1", "CPS", "BOG", "LDA", "DTT", "DTU", "DTV", "TCE",
            "SGM", "MG8", "XPE",
            # el medio en que crece el cristal: la monooleína de la fase cúbica lipídica (LCP) de una proteína de
            # membrana (7BW1: salía "OLC = yes" y "OLC = bcc" sin más contexto que su nombre químico, y en el foco)
            "OLC",
            # de la síntesis o la purificación, no del cristal
            "TFA",
            # de identidad desconocida (el CCD los da sin elemento ni química: UNX un átomo o ion, UNL un ligando).
            # Como ligandos el review proponía UNX = yes y UNX = bcc con carga 0 (5PTI, su UNX A:324, quizá un K+)
            "UNX", "UNL"}
# Los aditivos que no son de la cristalización: por qué están (review.txt, system.conf)
MOTIVO_ADITIVO = {"TFA": "trifluoroacetate, the counterion of a synthetic peptide (from its HPLC purification)",
                  "UNX": "an atom or ion of unknown identity, which can not be parametrized",
                  "UNL": "a ligand of unknown identity, which can not be parametrized",
                  "OLC": "monoolein, as a rule the lipid of the lipidic cubic phase (LCP) in which a membrane protein "
                         "is crystallized"}
# Un aditivo que alguna vez sí es del sistema (un lípido resuelto puede ser funcional): cómo dejarlo (HETATM y
# [ligands])
ADITIVO_OPCIONAL = {"OLC": "A resolved lipid can be functional: OLC = yes keeps it, with OLC = bcc in [parameters]",
                    "UNX": "to keep it, give it in the PDB the name of what it is, which the REMARK 600 of the entry "
                           "may say, and review again",
                    "UNL": "to keep it, give it in the PDB the name of what it is, which the REMARK 600 of the entry "
                           "may say, and review again"}
# Lo que dicen de ese medio las condiciones de cristalización de la entrada (REMARK 280, _exptl_crystal_grow)
RE_MEDIO = {"OLC": r"LIPIDIC\s+CUBIC(?:\s+PHASE)?|\bLCP\b|MESOPHASE|MONOOLEIN"}
# Lo que es cuando las condiciones lo nombran (RE_MEDIO casa): solo entonces se dice que es el medio del cristal. En
# 7Q4H (una lipasa soluble, por difusión de vapor) el OLC está en el sitio activo y se decía "the lipid of the lipidic
# cubic phase in which the crystal grew"
MEDIO_DICHO = {"OLC": "monoolein, the lipid of the lipidic cubic phase (LCP) in which the crystal grew"}
# Detergentes y lípidos de la purificación o de la cristalización que se quedan como ligandos (a veces son
# funcionales): el review dice qué son, no decide (HETATM). Los nombres, del CCD
MEDIO_CRISTAL = {"OLB": "monoolein (the 2S isomer), the lipid of the lipidic cubic phase (LCP)",
                 "OLA": "oleic acid, a lipid of the membrane or of the crystallization",
                 "78M": "7.8 monoacylglycerol, a lipid of the lipidic cubic phase (LCP)",
                 "78N": "7.8 monoacylglycerol, a lipid of the lipidic cubic phase (LCP)",
                 "LMT": "dodecyl maltoside (DDM), a detergent", "DMU": "decyl maltoside (DM), a detergent",
                 "LMN": "lauryl maltose neopentyl glycol (LMNG), a detergent",
                 "HTG": "heptyl thioglucoside, a detergent", "C8E": "C8E4, a detergent",
                 "SDS": "dodecyl sulfate (SDS), a detergent", "LFA": "eicosane, a fragment of a lipid or a detergent"}


def motivo_aditivo(resn, cristalizacion=None):
    """Por qué está un aditivo (HETATM y [ligands]): el de MOTIVO_ADITIVO o "crystallization additive". Uno que es el
    medio de cristalización (RE_MEDIO): si las condiciones de la entrada lo nombran, que es ese medio y que lo dicen
    (MEDIO_DICHO); si se conocen y no lo nombran, que puede estar unido a la proteína; sin condiciones (ni REMARK
    280 ni _exptl_crystal_grow, o NULL), lo que suele ser"""
    texto = MOTIVO_ADITIVO.get(resn, "crystallization additive")
    if resn not in RE_MEDIO:
        return texto
    m = re.search(RE_MEDIO[resn], cristalizacion or "", re.I)
    if m:
        return (f"{MEDIO_DICHO[resn]} (the crystallization conditions of the entry say "
                f"{' '.join(m.group(0).split()).lower()})")
    if condiciones_conocidas(cristalizacion):  # se conocen y no lo nombran: puede no ser el medio
        return (f"{texto}, but the crystallization conditions of the entry do not name one: it may be bound to the "
                "protein, check it")
    return texto


def condiciones_conocidas(cristalizacion):
    """¿Da la entrada sus condiciones de cristalización? (el final del REMARK 280, tras "CRYSTALLIZATION CONDITIONS:",
    o _exptl_crystal_grow.pdbx_details de un mmCIF, y no NULL)"""
    dadas = re.search(r"CRYSTALLIZATION CONDITIONS:\s*(.*)", cristalizacion or "", re.I)
    dadas = dadas.group(1) if dadas else (cristalizacion or "")
    return bool(dadas.strip()) and dadas.strip().upper() != "NULL"


def medio_como_ligando(cristalizacion):
    """Los nombres de RE_MEDIO (OLC) que en esta entrada son un ligando y no el medio de cristalización: sus
    condiciones se conocen y no nombran ese medio (el OLC de 7Q4H, una lipasa
    soluble por difusión de vapor, está a 3,5 Å de su Ser113 catalítica). Con el medio nombrado, o sin condiciones,
    ninguno: siguen siendo aditivos"""
    if not condiciones_conocidas(cristalizacion):
        return set()
    return {n for n, patron in RE_MEDIO.items() if not re.search(patron, cristalizacion, re.I)}


def aplicar_medio(cristalizacion):
    """Saca de ADITIVOS (en este proceso, que revisa una sola estructura) los de medio_como_ligando: se leen como
    ligandos (tipo_residuo) y cuentan como tales en todo el review (el foco, los bolsillos, PROPKA con ligandos, el
    estado del pKa con ligandos, los tautómeros, [ligands] X = yes y sus parámetros). Lo llaman el job del review y el
    portal antes de leer los residuos. -> los nombres que saca"""
    nombres = medio_como_ligando(cristalizacion) & ADITIVOS
    ADITIVOS.difference_update(nombres)
    return nombres

# Átomos pesados de cada aminoácido (para avisar de los que faltan; tleap los reconstruye mal)
CADENA = {"ALA": "CB", "ARG": "CB CG CD NE CZ NH1 NH2", "ASN": "CB CG OD1 ND2", "ASP": "CB CG OD1 OD2",
          "CYS": "CB SG", "GLN": "CB CG CD OE1 NE2", "GLU": "CB CG CD OE1 OE2", "GLY": "",
          "HIS": "CB CG ND1 CD2 CE1 NE2", "ILE": "CB CG1 CG2 CD1", "LEU": "CB CG CD1 CD2", "LYS": "CB CG CD CE NZ",
          "MET": "CB CG SD CE", "PHE": "CB CG CD1 CD2 CE1 CE2 CZ", "PRO": "CB CG CD", "SER": "CB OG",
          "THR": "CB OG1 CG2", "TRP": "CB CG CD1 CD2 NE1 CE2 CE3 CZ2 CZ3 CH2",
          "TYR": "CB CG CD1 CD2 CE1 CE2 CZ OH", "VAL": "CB CG1 CG2"}
BASE = {"HID": "HIS", "HIE": "HIS", "HIP": "HIS", "HSD": "HIS", "HSE": "HIS", "HSP": "HIS", "CYX": "CYS",
        "CYM": "CYS", "ASH": "ASP", "GLH": "GLU", "LYN": "LYS", "ARN": "ARG", "TYM": "TYR", "MSE": "MET",
        "S1P": "SEP", "T1P": "TPO", "Y1P": "PTR", "LYH": "LYS"}
# Estados de protonación de Amber por residuo base (el primero es el estándar a pH neutro). Los fosforilados de
# phosaa: el dianión (-2) y el monoanión (-1)
# Sin TYM ni ARN: ff14SB y ff19SB no las tienen (amino12.lib, amino19.lib), y un [protonation] A:x = ARN pasaba
# comprobar_conf y tleap paraba en el nodo
ESTADOS = {"HIS": ["HIE", "HID", "HIP"], "ASP": ["ASP", "ASH"], "GLU": ["GLU", "GLH"], "LYS": ["LYS", "LYN"],
           "CYS": ["CYS", "CYM", "CYX"], "TYR": ["TYR"], "ARG": ["ARG"],
           "SEP": ["SEP", "S1P"], "TPO": ["TPO", "T1P"], "PTR": ["PTR", "Y1P"]}

# Partes de nombre que los programas leen como otra cosa (filtrar_chunks y RE_EQUILIBRACION de utils.py, la
# minimización de replicas.py): un sistema que se llamara así perdería sus trozos o su partida
_NOMBRE_PROHIBIDO = re.compile(r"full|traj|dry|gamd|eq_|eq\d|equil|heat|press|min", re.IGNORECASE)


def faltan_programas(accion):
    """Los programas de esa acción (PROGRAMAS) que no están en el PATH"""
    return [x for x in PROGRAMAS.get(accion, ()) if not shutil.which(x)]


def _nombre_pdb(pdb):
    """El nombre del PDB como nombre de ficheros y jobs: sin extensión, sin lo que makep le añade y solo con letras,
    cifras, _ y -"""
    nombre = re.sub(r"[^A-Za-z0-9_-]+", "_", os.path.splitext(os.path.basename(pdb or ""))[0]).strip("_-")
    for sufijo in (SUFIJO_TRASPLANTE, SUFIJO_INICIO):
        nombre = nombre[:-len(sufijo)] if nombre.endswith(sufijo) and nombre != sufijo else nombre
    return nombre


def nombre_sistema(pdb):
    """Nombre del sistema que propone review: el del PDB (2reg.pdb -> 2reg, test3_start.pdb -> test3,
    af_pfla_transplant.pdb -> af_pfla), para que los ficheros y los jobs de cada proyecto se distingan (2reg_md1.x,
    g_2reg_r1_prod). 'system' si tiene algo que se leería como otra cosa (motivo_nombre dice qué)"""
    nombre = _nombre_pdb(pdb)
    return nombre if nombre and not _NOMBRE_PROHIBIDO.search(nombre) else "system"


def motivo_nombre(pdb):
    """Por qué nombre_sistema no propone el nombre del PDB, para el comentario de name en system.conf, o ''"""
    nombre = _nombre_pdb(pdb)
    m = _NOMBRE_PROHIBIDO.search(nombre)
    return (f"the name of the PDB file ({nombre}) has '{m.group(0)}', which reads like a file of makep (trajectory, "
            "equilibration...): system") if m else ""


# Opciones de [general] con su valor por defecto y lo que se puede poner (None = libre)
OPCIONES = [
    ("pdb", None, None, "starting PDB"),
    ("model", "", None, "model of an NMR ensemble that is built (the number of its MODEL). The review proposes the "
                        "representative conformer of the entry or, if it names none, the one closest to the average"),
    ("name", "system", None, "name of the files (<name>.parm7, <name>_md1.x...) and of the jobs in squeue"),
    ("ph", "7.0", None, "pH of the protonation"),
    ("protonation", "pdb2pqr", ("pdb2pqr", "propka", "none"),
     "pdb2pqr (PROPKA + H-bond network: it also picks the His tautomer), propka (pKa only), none"),
    ("pka_margin", "1.0", None, "residues with the pKa closer than this to the pH are flagged as doubtful (1: the "
                                "other state is at least 9 %)"),
    ("force_field", "ff19SB", ("ff19SB", "ff14SB", "ff14SBonlysc", "ff15ipq"), "leaprc.protein.<this>"),
    ("water", "opc", ("opc", "tip3p", "spce", "spceb", "tip4pew", "opc3", "fb3", "fb4"),
     "leaprc.water.<this> (ff19SB goes with opc, ff14SB with tip3p, ff15ipq with spceb)"),
    ("gaff", "gaff2", ("gaff2", "gaff", "no"), "leaprc.<this> for the ligands in mol2 (GAFF atom types)"),
    ("resp_opt", "hydrogens", ("hydrogens", "all", "none"),
     "ligands with resp: geometry for the HF/6-31G* ESP (hydrogens: B3LYP/6-31G* of the H only, the heavy atoms as "
     "in the crystal. all: everything. none: as placed)"),
    ("mcpb_opt", "hydrogens", ("hydrogens", "all"),
     "metal sites with mcpb: geometry of the small model for the force constants (hydrogens: B3LYP/6-31G* of the H "
     "only, the bonds and angles as in the structure, or as relax left them. all: everything, so the Hessian is that "
     "of a minimum, with the equilibrium values still those of the structure (xstru 1 of MCPB.py): much longer)"),
    ("mcpb_angles", "negative", ("negative", "floor"),
     "metal sites with mcpb: angles with a metal whose Seminario average is negative (MCPB.py leaves them at 0 and "
     "nothing holds them in the MD) take the empirical value of MCPB.py (35 kcal/mol/rad2 with the metal at the "
     "vertex, 70 through S, 50 through N or O). floor: also those below it"),
    ("mcpb_14", "exclude", ("exclude", "keep"),
     "metal sites with mcpb and more than one metal (a Fe-S cluster): the 1-4 interactions between atoms of the site "
     "(its metals and the atoms bonded to them). exclude: left out, so the bonds of the site stay at the equilibrium "
     "values MCPB.py takes from the structure (with them, every bond of the [4Fe-4S] of 3CB8 0.04-0.27 Å below its "
     "r0, and those of the [2Fe-2S] of 1CZP 0.04 Å). keep: computed, as MCPB.py does"),
    ("qm", "gaussian", ("gaussian", "orca", "mixed"),
     "metal sites with mcpb: program for the QM models (gaussian: g16, B3LYP/6-31G*. orca: ORCA 6, B3LYP/G 6-31G* with "
     "RIJCOSX, its d functions are spherical while those of Gaussian are Cartesian. mixed: the optimization of the "
     "small model and the large model with ORCA, the frequencies with Gaussian at that geometry with 5D, the faster "
     "of each in 3CB8)"),
    ("box", "octahedron", ("octahedron", "box"), "truncated octahedron (solvateOct) or box (solvateBox)"),
    ("buffer", "12.0", None, "Å of water between the solute and the edge of the box"),
    ("cation", "Na+", ("Na+", "K+"), "cation to neutralize and for the salt"),
    ("anion", "Cl-", ("Cl-",), "anion"),
    ("salt", "0.15", None, "salt in M away from the solute (SLTCAP: the ions neutralize and leave this). 0 = only "
     "neutralize"),
    ("chains", "all", None, "chains to include: all or A,B"),
    ("remove", "", None, "residues to leave out (expression tags, an incomplete copy of a ligand...): chain:number "
                         "or chain:first-last, comma-separated (A:0-1, B:325)"),
    ("caps", "no", None, "neutral caps (ACE/NME) instead of charged ends: no, gaps (both sides of each gap), "
                         "termini (every chain end) or A:N / A:C (one end), comma-separated"),
    ("ligand_order", "chain", ("chain", "end"),
     "a ligand covalently bound to the protein ([bonds]): chain, right after the chain segment it is bonded to (one "
     "molecule, its atoms together in the topology) or end, after all the protein"),
    ("crystal_waters", "no", None, "no / all / buried (those with at most 5 % of their surface open to the solvent) / "
                                   "a distance in Å (those closer than that to a ligand or a metal ion)"),
    ("metal_waters", "yes", ("yes", "no"), "crystal waters that bind a metal of the system (within 2.8 Å, not Na+ or "
                                           "K+): kept even with crystal_waters = no (a Mg2+ exchanges its inner-sphere "
                                           "waters in microseconds: without them its site collapses)"),
    ("crystal_ions", "yes", ("yes", "no"), "ions of the PDB (active-site metals, etc.)"),
    ("mse_to_met", "yes", ("yes", "no"), "selenomethionine (MSE) -> MET"),
    ("hmr", "no", ("yes", "no"), "hydrogen mass repartitioning in <name>.parm7 (production at 4 fs)"),
    ("membrane", "no", None, "lipid bilayer around the protein, placed as OPM says (review.txt, MEMBRANE): no, a "
                             "lipid of packmol-memgen (Lipid21: POPC, POPE, POPG, CHL1... Lipid_ext: cardiolipin "
                             "POPOCL, POPI...) or a mix and its ratio (POPE:POPOCL:POPI 33:36:31). packmol-memgen, "
                             "box instead of box/buffer in z"),
    ("library", "", None, "extra folders to look for ligand parameters (comma-separated)"),
    ("focus", "", None, "what you study: ligand codes, chain:number or chain:first-last (DHT, A:25, A:20-30). The "
                        "review puts first what is near it. Empty: the ligands and the metals, or the UniProt sites "
                        "of the model"),
]
# Lo que el comentario de una opción añade en el system.conf de una proteína de membrana (el review la avisa, o
# membrane no es no): con membrana la caja es la del empaquetado y box no se lee, y antes nada lo decía (7BW1)
AYUDA_MEMBRANA = {
    "box": "Not used with a membrane: the box is the rectangular one of the packing",
    "buffer": "With a membrane: Å between the protein and the edge of the box in the plane of the bilayer, and the "
              "water over it is at least 17.5 Å thick"}
DEFECTOS = {k: v for k, v, _, _ in OPCIONES}


def ayuda_opcion(clave, membrana=False):
    """El comentario de ayuda de una opción de [general] tal como lo escribe la propuesta (sin un motivo suyo): su
    ayuda, sus valores si no los dice, y con membrana lo de AYUDA_MEMBRANA. --again no lo rehace: no dice nada de lo
    que se monta"""
    _, _, validos, ayuda = next(x for x in OPCIONES if x[0] == clave)
    return (ayuda + (f" ({' / '.join(validos)})" if validos and " / " not in ayuda else "")
            + (f". {AYUDA_MEMBRANA[clave]}" if clave in AYUDA_MEMBRANA and membrana else ""))


# Opciones de [general] que valen pero no tienen valor por defecto ni las escribe la propuesta del review: solo están
# si el usuario las pone (así no salen en system.conf, en review.json ni en lo que cambia desde el build). Con su ayuda
SOLO_MIN = ("min_free",)  # las que solo lee makep min: cambiarlas no es un cambio del build (cambios_conf)
OPCIONALES = {
    # las cadenas laterales contra las que choca un ligando modificado o un análogo colocado por superposición, que
    # makep no puede adivinar (7BW1): makep min las lee del system.conf de ahora
    "min_free": "side chains that also move in the first step of makep min (with the protein hydrogens and the side "
                "chains rebuilt by tleap), for the ones that clash with a modified or superposed ligand: "
                "chain:number or chain:first-last, comma-separated (A:20, A:23)"}
# Lo que hacía el build cuando el valor por defecto era otro, para un build que no apuntaba la opción (cambios_conf):
# mcpb_14 era keep hasta el 01/11/2026 (y antes de la opción, el build los dejaba siempre)
# ligand_order: hasta el 01/12/2026 los ligandos unidos covalentemente iban tras toda la proteína
DEFECTOS_ANTES = {"mcpb_14": "keep", "ligand_order": "end"}
# Solo las usa el review para hacer su propuesta ([protonation], [parameters]): el build no las lee, así que no se
# escriben en system.conf (se cambian con makep system review --ph ...). En un system.conf de antes valen y no hacen nada
SOLO_REVIEW = ("ph", "protonation", "pka_margin", "library", "focus")
VALIDOS = {k: c for k, _, c, _ in OPCIONES if c}
SECCIONES_LISTA = ("ligands", "parameters", "protonation", "flips", "bonds", "mutations", "metals")
# Secciones que no son de lo que se monta desde el PDB (conf_estado no las lleva): [derive], de dónde sale un proyecto
# derivado de otro y los números de su derivación (derivacion.py)
SECCIONES_APARTE = ("derive",)
# Los átomos que se intercambian al girar 180° la cadena lateral ([flips] de system.conf, tautomeros.py): en rayos X
# no se distingue un C de un N en el anillo de una His, ni un O de un N en la amida de una Asn o una Gln
GIROS = {"HIS": (("ND1", "CD2"), ("CE1", "NE2")), "ASN": (("OD1", "ND2"),), "GLN": (("OE1", "NE2"),)}


# El O que lleva el H de un ASH/GLH (Amber lo pone en OD2/OE2): con [flips] los dos O del carboxilo cambian de nombre y
# el H queda en el otro. Aparte de GIROS: solo vale con ASH/GLH (una Asp o Glu cargada no tiene nada que girar)
GIROS_CARBOXILO = {"ASP": (("OD1", "OD2"),), "GLU": (("OE1", "OE2"),)}


def girar_atomo(base, nombre):
    """El nombre que toma un átomo al girar 180° la cadena lateral (ND1 <-> CD2 en una His...; OD1 <-> OD2 en un ASH,
    OE1 <-> OE2 en un GLH), o el mismo"""
    for a, b in GIROS.get(base) or GIROS_CARBOXILO.get(base, ()):
        if nombre == a:
            return b
        if nombre == b:
            return a
    return nombre


# El estado protonado y el desprotonado de cada titulable que titula pdb2pqr: las copias de una proteína toman el que
# dice su pKa medio (estado_carga)
CARGA_ESTADOS = {"HIS": ("HIP", "HIE"), "ASP": ("ASH", "ASP"), "GLU": ("GLH", "GLU"), "LYS": ("LYS", "LYN"),
                 "CYS": ("CYS", "CYM")}


def estado_carga(base, protonado, actual):
    """El estado de Amber con esa carga: el protonado o el desprotonado. Una His neutra conserva su tautómero"""
    con, sin = CARGA_ESTADOS[base]
    if protonado:
        return con
    return actual if base == "HIS" and actual in ("HID", "HIE") else sin
# sistema.conf de antes (en castellano): secciones, claves de [general] y valores que se traducen al leerlo
ANTIGUOS = {
    "secciones": {"ligandos": "ligands", "parametros": "parameters", "protonacion": "protonation",
                  "enlaces": "bonds"},
    "claves": {"nombre": "name", "protonacion": "protonation", "margen_pka": "pka_margin",
               "campo_fuerzas": "force_field", "agua": "water", "caja": "box", "margen": "buffer", "sal": "salt",
               "cadenas": "chains", "aguas_cristal": "crystal_waters", "iones_cristal": "crystal_ions",
               "mse_a_met": "mse_to_met", "biblioteca": "library", "foco": "focus"},
    "valores": {"si": "yes", "sí": "yes", "ninguna": "none", "octaedro": "octahedron", "caja": "box",
                "todas": "all"},
}
# Programas de fuera de cada acción: en el nodo los pone el módulo amber de la cola (sub_system.sh). Con --here, los
# del PATH de esta máquina (en el portal no hay Amber: build y params solo como job)
PROGRAMAS = {"build": ("tleap",), "params": ("antechamber", "sqm", "parmchk2")}
EXT_PARAMETROS = (".lib", ".off", ".mol2", ".prep", ".prepi", ".prepin", ".frcmod")
# [parameters] RES = bcc / resp: los hace makep system params en parameters/RES/ (AM1-BCC o RESP con Gaussian)
METODOS_PARAMETROS = ("bcc", "resp")
FICHERO_PARAMS = "params.json"


def metodo_parametros(valor):
    """'bcc' / 'resp' si [parameters] pide que los haga makep (con charge=N detrás si se da), None si son ficheros (o
    missing)"""
    v = ((valor or "").strip().lower().split() or [""])[0]
    return v if v in METODOS_PARAMETROS else None


def marca_parametros(valor):
    """¿Es un valor de [parameters] de los que escribe el review (missing, mcpb, bcc o resp, sin nada detrás)? Unos
    ficheros no, ni una carga elegida (bcc charge=-3): son del usuario"""
    return (valor or "").strip().lower() in METODOS_PARAMETROS + ("missing", "mcpb")


def carga_parametros(valor):
    """La carga de [parameters] X = bcc charge=-3 (la de un ligando con sus H, si no es la que dicen sus enlaces), o
    None. ValueError si charge= no es un entero"""
    for parte in (valor or "").split()[1:]:
        clave, _, v = parte.partition("=")
        if clave.lower() == "charge":
            try:
                return int(v)
            except ValueError:
                raise ValueError(f"[parameters] {valor}: charge={v} is not a whole number")
    return None


def carpeta_parametros(carpeta="."):
    """Dónde deja makep system params los de cada ligando: parameters/ de la carpeta del proyecto (la de arriba de
    01_build) o, fuera de un proyecto, parameters/ de aquí"""
    real = os.path.realpath(carpeta)
    base = os.path.dirname(real) if os.path.basename(real) == "01_build" else real
    return os.path.join(base, "parameters")


def metodo_hecho(resn, carpeta="."):
    """'bcc' / 'resp' si los parámetros de parameters/RES/ los hizo makep system params (su params.json), o None"""
    import json
    try:
        with open(ficheros_auto(resn, carpeta)[2]) as f:
            return metodo_parametros(json.load(f).get("metodo"))
    except (OSError, ValueError, AttributeError):
        return None


def ph_review(carpeta="."):
    """El pH del review de esa carpeta (el "ph" de review.json), al que se hacen los ligandos de makep (el mismo
    en el portal, el review, params y el build), o None sin review.json (como antes: a pH 7, ligandos.PH)"""
    ph = (leer_review(carpeta) or {}).get("ph")
    try:
        return float(ph) if ph is not None else None
    except (ValueError, TypeError):
        return None


def ruta_ccd(resn, carpeta="."):
    """El CIF del CCD de un ligando que bajó el review: 00_source/ccd/ del proyecto, o ccd/ de aquí (sin proyecto).
    None si no hay"""
    raiz = os.path.dirname(carpeta_parametros(carpeta))
    for d in (os.path.join(raiz, "00_source", "ccd"), os.path.join(carpeta, "ccd")):
        ruta = os.path.join(d, f"{resn}.cif")
        if os.path.isfile(ruta):
            return ruta
    return None


def copias_ligando(c, lista, resn):
    """Los residuos de ese ligando que entran en el sistema (cadenas de chains, sin los de remove)"""
    g = c["general"]
    cadenas = None if g.get("chains", "all") == "all" else {x.strip() for x in g["chains"].split(",")}
    try:
        rangos = leer_remove(g.get("remove"))
    except ValueError:
        rangos = []
    return [r for r in lista if r["resn"] == resn and r["tipo"] in ("ligando", "aditivo")
            and (cadenas is None or r["cadena"] in cadenas) and not quitado(r, rangos)]


def copias_en_remove(c, lista, resn):
    """('all its copies are in remove', sus claves) de un ligando del que no entra nada porque remove deja fuera todas
    sus copias (las de las cadenas que se montan: si tiene más en otras, el texto lo dice), o None. Sin ninguna copia en
    esas cadenas, None: lo deja fuera chains, no remove"""
    if copias_ligando(c, lista, resn):
        return None
    claves = [r["clave"] for r in copias_ligando({"general": dict(c["general"], remove="")}, lista, resn)]
    if not claves:
        return None
    todas = copias_ligando({"general": {}}, lista, resn)
    return ("all its copies " + ("" if len(todas) == len(claves) else "in the chains that are built ")
            + "are in remove"), claves


def ligandos_en_remove(c, carpeta=".", lista=None):
    """{RES: copias_en_remove, el texto y sus claves} de los [ligands] RES = yes de los que no se monta nada.
    lista: los residuos del PDB. Sin ella se leen, solo si puede haber alguno ({} si el PDB no se puede leer)"""
    g, quiere = c["general"], [k for k, v in (c.get("ligands") or {}).items() if v == "yes"]
    if not quiere or not str(g.get("remove") or "").strip():
        return {}
    if lista is None:
        try:
            lista = residuos(leer_pdb(os.path.join(carpeta, g.get("pdb") or ""), g.get("model")))
        except (OSError, ValueError, SystemExit):  # que el PDB no está o no se lee lo dice comprobar_conf
            return {}
    res = {k: copias_en_remove(c, lista, k) for k in quiere}
    return {k: x for k, x in res.items() if x}


def enlaces_de_claves(c, claves):
    """[(a, b)] de [bonds] con algún lado en esos residuos"""
    return [(a, b) for a, b in (c.get("bonds") or {}).items() if {x.split("@")[0] for x in (a, b)} & set(claves)]


def en_remove(g, r):
    """¿Deja el remove de [general] (g) fuera ese residuo? Uno mal escrito no quita nada (lo dice comprobar_conf)"""
    try:
        return quitado(r, leer_remove(g.get("remove")))
    except ValueError:
        return False


def metales_en_remove(c, lista=None):
    """Las claves de [metals] cuyo metal (un ion o una copia de un cluster) deja fuera remove: ese sitio no se monta.
    lista: los residuos del PDB, para no contar las que no son un metal (un error de comprobar_metales). Sin ella, por
    la clave"""
    con_metal = None if lista is None else {r["clave"] for r in lista if metales_de(r)}
    res = []
    for clave in c.get("metals") or {}:
        m = _RE_RANGO.fullmatch(clave)
        if m and m.group(4) is None and (con_metal is None or clave in con_metal) and en_remove(
                c["general"], {"cadena": m.group(1), "resi": int(m.group(2)), "icode": m.group(3)}):
            res.append(clave)
    return res


APARTADO = "fuera_remove"  # dónde deja sin_ligandos_en_remove lo que quita de la configuración que se monta


def apartados(c):
    """Lo que sin_ligandos_en_remove quitó de la configuración que se monta: {sección: {clave: valor}}"""
    return c.get(APARTADO) or {}


def con_apartados(c):
    """La configuración con lo que se apartó en su sitio, para decir lo que no se monta (avisos_conf): nadie la monta"""
    return dict(c, **{s: {**(c.get(s) or {}), **x} for s, x in apartados(c).items()})


def sin_apartados(c):
    """La configuración sin lo que se apartó, para escribirla (system.json): es solo para los avisos"""
    return {k: v for k, v in c.items() if k != APARTADO}


def sin_ligandos_en_remove(c, lista):
    """Quita de c (cambiado aquí, la configuración que se monta: la escrita se lee otra vez de system.conf) lo de los
    ligandos = yes con todas sus copias en remove (ligandos_en_remove): sus [parameters], que nadie usa, y sus enlaces
    de [bonds]. Con el enlace, la Cys de 1VSN se montaba como CYX sin su pareja. Y los sitios de [metals] con su metal
    en remove (metales_en_remove): el SF4 de 3CB8 con remove = A:500 y A:500 = mcpb paraba el build. Lo quitado queda
    aparte (APARTADO, fuera de las secciones: nadie lo monta) para que avisos_conf lo siga diciendo, que en el portal
    se llama con la configuración ya filtrada (build --dry-run no decía lo del metal en remove)"""
    def apartar(seccion, clave):
        c.setdefault(APARTADO, {}).setdefault(seccion, {})[clave] = c[seccion].pop(clave)
    for clave in metales_en_remove(c, lista):
        apartar("metals", clave)
    for res, (_, claves) in ligandos_en_remove(c, lista=lista).items():
        c["parameters"][res] = ""
        for a, b in enlaces_de_claves(c, claves):
            apartar("bonds", a)
            for k in (x.split("@")[0] for x in (a, b)):  # un CYX escrito para ese enlace: la Cys, libre
                if (c.get("protonation") or {}).get(k) == "CYX" and not enlaces_de_claves(c, [k]):
                    del c["protonation"][k]


def ficheros_auto(resn, carpeta="."):
    """(mol2, frcmod, params.json) que hace makep system params para un ligando"""
    d = os.path.join(carpeta_parametros(carpeta), resn)
    return os.path.join(d, f"{resn}.mol2"), os.path.join(d, f"{resn}.frcmod"), os.path.join(d, FICHERO_PARAMS)


# ------------------------------------------------------------------------------------------------ PDB / mmCIF
EXT_ESTRUCTURA = (".pdb", ".ent", ".cif", ".mmcif")
# Un valor de mmCIF: entre comillas (que solo cierran si les sigue un espacio: 'O5'' vale) o sin espacios
_RE_CIF_VALOR = re.compile(r"""'(?:[^']|'(?!\s))*'|"(?:[^"]|"(?!\s))*"|\S+""")
# Los nombres de residuo que admite makep: van tal cual en rutas (parameters/<RES>/, 00_source/ccd/<RES>.cif),
# direcciones y guiones de SLURM. Una sola regla para los del fichero (leer_pdb) y los de system.conf (errores_resn).
# Los de los átomos no se miran: C1', O5' o C1* son los de siempre de un nucleótido o un azúcar
_RE_RESN = re.compile(r"[A-Za-z0-9+_-]{1,5}")
ADMITE_RESN = "1 to 5 characters: letters, digits, +, - and _"


class NombreMal(ValueError):
    """Un residuo del fichero con un nombre que makep no admite (_RE_RESN): el mensaje dice el fichero, la línea del PDB
    (o la fila de _atom_site), el nombre y lo que se admite. Es un ValueError: quien sigue sin una estructura que no se
    lee (report, una homóloga) sigue. Si no lo recoge nadie, sale como 'ERROR: ...' sin la traza (_gancho)"""


def resn_valido(resn):
    """¿Admite makep ese nombre de residuo?"""
    return bool(_RE_RESN.fullmatch(resn))


def comprobar_resn(resn, ruta, donde):
    """NombreMal si el nombre de un residuo del fichero no se admite. Uno vacío pasa, como si no estuviera la regla.
    El nombre, con ascii(): la salida de un job es ASCII, y "Cl" con un menos tipográfico salía como 'Cl-', que es un
    nombre bueno"""
    if resn and not resn_valido(resn):
        raise NombreMal(f"{os.path.basename(ruta)}, {donde}: {resn!a} is not a residue name that makep accepts "
                        f"({ADMITE_RESN}, as in HIE, Na+ or A1ABC). Rename that residue in the file")


def errores_resn(c):
    """Los nombres de [ligands] y [parameters] de una configuración que no son de un residuo: con ellos se arma la ruta
    de sus parámetros antes de saber si están en el PDB"""
    return [f"[{s}] {res}: it is not a residue name ({ADMITE_RESN})" for s in ("ligands", "parameters")
            for res in c.get(s) or {} if not resn_valido(res)]


def es_cif(ruta):
    """mmCIF por la extensión o porque empieza por data_"""
    if ruta.lower().endswith((".cif", ".mmcif")):
        return True
    try:
        with open(ruta, errors="replace") as f:
            for linea in f:
                if linea.strip():
                    return linea.startswith("data_")
    except OSError:
        pass
    return False


def _cif_valor(v):
    if len(v) >= 2 and v[0] == v[-1] and v[0] in "'\"":
        v = v[1:-1]
    return "" if v in (".", "?") else v


class Atomos(list):
    """Los átomos que da leer_pdb, con las líneas que no ha podido leer (saltadas: [(línea, motivo)]): antes se
    saltaban sin decir nada y un átomo con un número que no se entendía desaparecía del sistema"""
    saltadas = ()


def numero_pdb(texto):
    """El número de una columna del PDB: entero o hybrid-36 (el de los residuos y átomos que no caben, que escriben
    CCTBX/Phenix y otros: 'A000' = 10000 con 4 columnas, 'a000' sigue a 'ZZZZ'). ValueError si no es ninguno"""
    t = texto.strip()
    try:
        return int(t)
    except ValueError:
        pass
    ancho = len(texto)
    if len(t) == ancho and re.fullmatch(r"[A-Z][0-9A-Z]*", t):
        return int(t, 36) - 10 * 36 ** (ancho - 1) + 10 ** ancho
    if len(t) == ancho and re.fullmatch(r"[a-z][0-9a-z]*", t):
        return int(t, 36) + 16 * 36 ** (ancho - 1) + 10 ** ancho
    raise ValueError(f"not a number: {texto!r}")


def texto_pdb(n, ancho=4):
    """Lo contrario de numero_pdb: n en ancho columnas, en hybrid-36 si no cabe (10000 = 'A000'). El trasplante y el
    _start.pdb escribían el 10004 con 5 cifras: las columnas de detrás se movían y leer_pdb perdía esas líneas.
    ValueError si no cabe ni así"""
    if -10 ** (ancho - 1) < n < 10 ** ancho:
        return f"{n:>{ancho}}"
    digitos = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
    m = n - 10 ** ancho + 10 * 36 ** (ancho - 1)
    if m >= 36 ** ancho:  # pasado 'ZZZZ', las minúsculas
        m, digitos = n - 10 ** ancho - 16 * 36 ** (ancho - 1), digitos.lower()
    if n < 0 or m >= 36 ** ancho:
        raise ValueError(f"{n} does not fit in {ancho} columns of a PDB")
    texto = ""
    for _ in range(ancho):
        texto, m = digitos[m % 36] + texto, m // 36
    return texto


_FIN_BUCLE = ("_", "loop_", "data_", "save_", "global_")


def _cif_tokens(texto):
    """Los valores de una línea de un mmCIF, sin el comentario del final (un # al principio de un valor)"""
    if "'" not in texto and '"' not in texto and "#" not in texto:
        return texto.split()
    valores = []
    for v in _RE_CIF_VALOR.findall(texto):
        if v[0] == "#":
            break
        valores.append(v)
    return valores


def filas_bucle(lineas, n):
    """Las filas de un bucle de n columnas de un mmCIF, de lo que queda de lineas (un iterador de (número, línea),
    ya pasados sus campos) hasta lo siguiente del fichero (un _campo, loop_, data_): ("fila", línea, [valores]) o
    ("saltada", línea, motivo). Los valores se agrupan de n en n, no por líneas: una fila puede ir en varias líneas
    (un mmCIF válido: antes '10 values for 21 columns' en cada línea y ningún átomo) o varias filas en una,
    con los campos de texto entre ';' y comentarios. Una fila acaba al final de una línea: lo que no se completa antes
    de una línea con filas enteras, o una línea con más valores que una fila que no son filas enteras, va a saltadas
    (una línea rota no corre las columnas de las demás)"""
    pend, inicio, texto = [], None, None
    for num, linea in lineas:
        if texto is not None:  # dentro de un campo ;...;
            if not linea.startswith(";"):
                texto.append(linea.rstrip("\n"))
                continue
            pend.append("\n".join(texto).strip())
            texto, linea = None, linea[1:]
            vals = _cif_tokens(linea)
        elif linea.startswith(";"):
            inicio = num if not pend else inicio
            texto = [linea[1:].rstrip("\n")]
            continue
        else:
            s = linea.strip()
            if s.startswith(_FIN_BUCLE):
                break
            if not s or s[0] == "#":
                continue
            vals = _cif_tokens(s)
            if pend and len(pend) + len(vals) > n:  # lo de antes no era una fila entera
                yield ("saltada", inicio, f"{len(pend)} values for {n} columns")
                pend = []
            if not pend:
                if len(vals) == n:  # lo de siempre: una fila por línea
                    yield ("fila", num, vals)
                    continue
                inicio = num
                if len(vals) > n and len(vals) % n:
                    yield ("saltada", num, f"{len(vals)} values for {n} columns")
                    continue
        pend.extend(vals)
        while len(pend) >= n:
            yield ("fila", inicio, pend[:n])
            pend, inicio = pend[n:], num
    if pend or texto is not None:
        yield ("saltada", inicio, f"{len(pend)} values for {n} columns")


def _cif_par_unico(lineas, prefijo):
    """La fila de una categoría de una sola fila de un mmCIF, escrita como pares `_categoria.campo valor` (sin loop_):
    {campo: valor}. El valor puede ir en la misma línea, en la siguiente o en un bloque ;...;. lineas: (número, línea)
    desde el primer campo"""
    fila, clave, texto = {}, None, None
    for _, linea in lineas:
        if texto is not None:  # dentro de un campo ;...;
            if not linea.startswith(";"):
                texto.append(linea.rstrip("\n"))
                continue
            if clave is not None:
                fila[clave], clave = "\n".join(texto).strip(), None
            texto, linea = None, linea[1:]
            if not linea.strip():  # el ; de cierre solo
                continue
        elif linea.startswith(";"):
            texto = [linea[1:].rstrip("\n")]
            continue
        s = linea.strip()
        if not s or s[0] == "#":
            if fila or clave is not None:
                break
            continue
        if s.startswith(("loop_", "data_", "save_", "global_")) or (s.startswith("_") and not s.startswith(prefijo)):
            break
        for v in _cif_tokens(s):
            if clave is None and v.startswith(prefijo):
                clave = v[len(prefijo):]
            elif clave is not None:
                fila[clave], clave = v, None
    return fila


def _cif_bucle(ruta, prefijo, saltadas=None):
    """Filas ({campo: valor}) del bucle loop_ cuyas columnas empiezan por prefijo (p.ej. "_atom_site."), con
    filas_bucle. Las filas con otro número de valores que de columnas van a saltadas (si se da una lista). Una categoría
    de una sola fila va sin loop_, en pares `_categoria.campo valor` (_cif_par_unico): una fila. Antes se perdía, y un
    mmCIF con un solo residuo sin observar daba otro review que su PDB (lo que no está en el modelo, los extremos)"""
    filas, campos, en_bucle = [], [], False  # en_bucle: en la cabecera (los _campos) de un loop_
    with open(ruta, errors="replace") as f:
        lineas = enumerate(f, 1)
        for n, linea in lineas:
            l = linea.strip()
            if l == "loop_":
                en_bucle, campos = True, []
                continue
            if en_bucle and l.startswith("_"):
                if l.startswith(prefijo):
                    campos.append(l[len(prefijo):].split()[0])
                continue
            if campos:  # la primera línea de las filas: esta y las que siguen
                for tipo, num, x in filas_bucle(itertools.chain([(n, linea)], lineas), len(campos)):
                    if tipo == "fila":
                        filas.append(dict(zip(campos, (_cif_valor(v) for v in x))))
                    elif saltadas is not None:
                        saltadas.append((num, x))
                break
            if en_bucle and l and l[0] != "#":
                en_bucle = False  # las filas de otro bucle
                continue
            if not en_bucle and l.startswith(prefijo):
                fila = _cif_par_unico(itertools.chain([(n, linea)], lineas), prefijo)
                if fila:
                    filas.append({k: _cif_valor(v) for k, v in fila.items()})
                break
    return filas


def _leer_cif(ruta, saltadas=None, modelo=None):
    """Átomos de un mmCIF (_atom_site) con la numeración del autor (auth_*, la del PDB), del primer modelo o del que
    se pida (pdbx_PDB_model_num). "seq": la posición en la secuencia de la entidad (label_seq_id, la de la búsqueda
    por secuencia del RCSB), o None. Las filas que no se pueden leer, a saltadas"""
    atomos, visto = [], False
    saltadas = [] if saltadas is None else saltadas
    for k, fila in enumerate(_cif_bucle(ruta, "_atom_site.", saltadas), 1):
        m = numero_modelo(fila.get("pdbx_PDB_model_num"))
        if modelo is None:
            modelo = m
        if m != modelo:
            if visto:
                break
            continue
        visto = True
        try:
            resi = fila.get("auth_seq_id") or fila.get("label_seq_id")
            atomos.append({
                "registro": fila.get("group_PDB", "ATOM"),
                "nombre": fila.get("auth_atom_id") or fila.get("label_atom_id", ""),
                "alt": fila.get("label_alt_id", ""),
                "resn": fila.get("auth_comp_id") or fila.get("label_comp_id", ""),
                "cadena": fila.get("auth_asym_id") or fila.get("label_asym_id") or "_0",
                "resi": int(resi), "icode": fila.get("pdbx_PDB_ins_code", ""),
                "x": float(fila["Cartn_x"]), "y": float(fila["Cartn_y"]), "z": float(fila["Cartn_z"]),
                "occ": float(fila.get("occupancy") or 1.0), "b": _flotante(fila.get("B_iso_or_equiv")),
                "elemento": (fila.get("type_symbol") or fila.get("label_atom_id", "X")[:1]).upper(),
                "seq": int(fila["label_seq_id"]) if fila.get("label_seq_id", "").isdigit() else None,
            })
        except (KeyError, ValueError, TypeError) as e:
            saltadas.append((f"row {k}", f"{type(e).__name__}: {e}"))
            continue
        comprobar_resn(atomos[-1]["resn"], ruta, f"row {k} of _atom_site")
    return atomos


def numero_modelo(texto):
    """El número de un modelo (MODEL del PDB, pdbx_PDB_model_num del mmCIF, model = de system.conf) como entero, o
    None si no lo hay o no se lee"""
    try:
        return int(str(texto).strip())
    except (TypeError, ValueError):
        return None


def modelos(ruta):
    """Los números de los modelos de un PDB (los MODEL) o un mmCIF (pdbx_PDB_model_num), en su orden. [1] si tiene uno
    sin MODEL"""
    res = []
    if es_cif(ruta):
        for fila in _cif_bucle(ruta, "_atom_site."):
            m = numero_modelo(fila.get("pdbx_PDB_model_num"))
            if m is not None and (not res or res[-1] != m) and m not in res:
                res.append(m)
        return res or [1]
    with open(ruta, errors="replace") as f:
        for linea in f:
            if linea.startswith("MODEL "):
                m = numero_modelo(linea[6:].split()[0] if linea[6:].split() else None)
                if m is not None and m not in res:
                    res.append(m)
    return res or [1]


def modelo_pedido(ruta, modelo):
    """El modelo que se lee de ruta: None (el primero) si no se pide ninguno o el fichero tiene uno solo (el
    _transplant.pdb de un modelo de RMN). SystemExit si se pide uno que no está"""
    m = numero_modelo(modelo)
    if m is None:
        if str(modelo or "").strip():
            raise SystemExit(f"ERROR: model = {modelo}: the number of a model of {os.path.basename(ruta)}")
        return None
    hay = modelos(ruta)
    if len(hay) == 1:
        return None
    if m not in hay:
        raise SystemExit(f"ERROR: {os.path.basename(ruta)} has no model {m} (it has {len(hay)}: {hay[0]}-{hay[-1]})")
    return m


def ca_modelos(ruta):
    """Los CA de los aminoácidos de cada modelo, en una pasada: ([números de los modelos], {modelo: {(cadena del
    fichero, número, código de inserción): (x, y, z)}}). Para el conjunto de una estructura de RMN"""
    orden, res = [], {}
    if es_cif(ruta):
        for fila in _cif_bucle(ruta, "_atom_site."):
            if (fila.get("auth_atom_id") or fila.get("label_atom_id")) != "CA":
                continue
            if (fila.get("auth_comp_id") or fila.get("label_comp_id")) not in AMINOACIDOS:
                continue
            m = numero_modelo(fila.get("pdbx_PDB_model_num")) or 1
            if m not in res:
                orden.append(m)
                res[m] = {}
            try:
                k = (fila.get("auth_asym_id") or fila.get("label_asym_id") or "",
                     int(fila.get("auth_seq_id") or fila.get("label_seq_id")), fila.get("pdbx_PDB_ins_code") or "")
                res[m].setdefault(k, (float(fila["Cartn_x"]), float(fila["Cartn_y"]), float(fila["Cartn_z"])))
            except (KeyError, TypeError, ValueError):
                continue
        return orden, res
    m = 1
    with open(ruta, errors="replace") as f:
        for linea in f:
            if linea.startswith("MODEL "):
                m = numero_modelo(linea[6:].split()[0] if linea[6:].split() else None) or len(orden) + 1
                continue
            if not linea.startswith(("ATOM", "HETATM")) or linea[12:16].strip() != "CA":
                continue
            if linea[17:21].strip() not in AMINOACIDOS:
                continue
            if m not in res:
                orden.append(m)
                res[m] = {}
            try:
                k = (linea[21].strip(), numero_pdb(linea[22:26]), linea[26].strip())
                res[m].setdefault(k, (float(linea[30:38]), float(linea[38:46]), float(linea[46:54])))
            except ValueError:
                continue
    return orden, res


def leer_pdb(ruta, modelo=None):
    """
    Átomos del primer modelo de un PDB o un mmCIF, o del que se pida (modelo: el número de su MODEL o de su
    pdbx_PDB_model_num, el model = de system.conf: un modelo de un conjunto de RMN): [{"registro", "nombre", "resn",
    "cadena", "resi", "icode", "x", "y", "z", "occ", "b", "elemento", "cadena_pdb"}]. De cada residuo con posiciones
    alternativas se queda la de más ocupación (y avisa en "altloc", con los nombres de residuo de todas en "alternos").
    "cadena_pdb": una letra para escribir PDB (en mmCIF las cadenas pueden tener varias: AA, AB... se cambian por
    letras libres; "cadena" sigue siendo la original, la de sistema.conf). NombreMal si un residuo del modelo que se lee
    tiene un nombre que makep no admite (comprobar_resn)
    """
    atomos, saltadas = [], []
    segmentos = segmentos_dbref(ruta)
    modelo = modelo_pedido(ruta, modelo) if str(modelo or "").strip() else None
    if es_cif(ruta):
        atomos = _leer_cif(ruta, saltadas, modelo)
        res = Atomos(_altlocs(_cadenas_pdb(_sin_cadena(_partir_copias(atomos, segmentos)))))
        res.saltadas = saltadas
        return res
    tramo, con_proteina = 0, False  # sin letra de cadena: un tramo por cada TER que acaba proteína
    ters = 0  # TER vistos (para _partir_copias)
    dentro = modelo is None  # con un modelo pedido, solo lo que va entre su MODEL y su ENDMDL
    with open(ruta, errors="replace") as f:
        for n, linea in enumerate(f, 1):
            if modelo is not None and linea.startswith("MODEL "):
                dentro = numero_modelo(linea[6:].split()[0] if linea[6:].split() else None) == modelo
                continue
            if linea.startswith("ENDMDL"):
                if dentro:
                    break
                continue
            if not dentro:
                continue
            if linea.startswith("TER"):
                tramo, con_proteina = (tramo + 1, False) if con_proteina else (tramo, False)
                ters += 1
                continue
            if not linea.startswith(("ATOM", "HETATM")):
                continue
            if not linea[21].strip() and linea[17:21].strip() in AMINOACIDOS:
                con_proteina = True
            try:
                atomos.append({
                    "registro": linea[:6].strip(), "nombre": linea[12:16].strip(), "alt": linea[16].strip(),
                    "resn": linea[17:21].strip(), "cadena": linea[21].strip() or f"_{tramo}",
                    "resi": numero_pdb(linea[22:26]), "icode": linea[26].strip(),
                    "x": float(linea[30:38]), "y": float(linea[38:46]), "z": float(linea[46:54]),
                    "occ": float(linea[54:60] or 1.0) if linea[54:60].strip() else 1.0,
                    "b": _flotante(linea[60:66]),
                    "elemento": (linea[76:78].strip() or _elemento_sin_columna(linea)).upper(),
                    "ter": ters,
                })
            except (ValueError, IndexError) as e:
                saltadas.append((n, f"{linea[:27].rstrip()}: {e}"))
                continue
            comprobar_resn(atomos[-1]["resn"], ruta, f"line {n}")
    res = Atomos(_altlocs(_cadenas_pdb(_sin_cadena(_partir_copias(atomos, segmentos)))))
    res.saltadas = saltadas
    return res


def residuos_conf(g, carpeta="."):
    """Los residuos del PDB de [general] de system.conf (pdb y, en un conjunto de RMN, su model), con los ligandos con
    los nombres de su CCD (nombres_ccd): el build, params, los sitios de MCPB.py y el portal ven lo mismo que el review.
    En un proyecto derivado, el ligando nuevo marcado (marcar_pose)"""
    return marcar_pose(nombres_ccd(residuos(leer_pdb(os.path.join(carpeta, g["pdb"]), g.get("model"))), carpeta),
                       carpeta)


def marcar_pose(lista, carpeta="."):
    """El ligando nuevo de un proyecto derivado (makep system derive; su derive.json o el "derivado" de system.json en
    carpeta) con r["pose"] = True. En el PDB del hijo es la pose hecha en un frame del padre, puesta sobre el cristal por
    los átomos del bolsillo: sus distancias a la proteína del cristal no son las del frame y no dicen enlaces (el NDX de
    7BW1, a 2,9-3,3 Å de la proteína en el frame, quedaba a 1,5-1,7 Å y el portal no enviaba el build por tres enlaces
    covalentes que no hay: enlaces_covalentes no lo mira). Lo que choca de verdad lo mira el build, en cada frame.
    lista, cambiada"""
    import derivacion  # aquí: derivacion no importa este módulo
    datos = derivacion.leer_derivado(carpeta) or {}  # el último derive (derive.json) o lo que montó el build
    lig = datos.get("ligando") if isinstance(datos.get("ligando"), dict) else None
    for r in lista if lig else ():
        if r["clave"] == lig.get("clave") and r["resn"] == lig.get("nuevo"):
            r["pose"] = True
    return lista


def nombres_ccd(lista, carpeta="."):
    """Los ligandos con los nombres de su CCD (una pose de docking con los de otro programa: ligandos.nombres_ccd) y
    sus centros quirales mirados. lista, cambiada"""
    import ligandos  # aquí: ligandos va después de sistema_utils (tests/capas.py, HACIA_ATRAS)
    return ligandos.nombres_ccd(lista, lambda resn: ruta_ccd(resn, carpeta))


def _distancia_cn(a, b):
    """Distancia del C del residuo a (sus átomos) al N del b, o None si falta alguno"""
    c = next((x for x in a if x["nombre"] == "C"), None)
    n = next((x for x in b if x["nombre"] == "N"), None)
    return distancia(c, n) if c and n else None


def _enlace_peptidico(a, b, falta=1):
    """(enlazados, hueco imposible) entre el residuo a y el b (sus átomos), con falta = los residuos que faltan entre
    ellos según la numeración. Por el C-N (< 2 Å); si falta alguno de los dos, por los CA (< 4,3 Å: 3,8 en un enlace
    trans). Antes un N que no está (la Cys L:1 de 1H8D, REMARK 470) se tomaba por "sin enlace" y partía la cadena.
    Hueco imposible: más lejos de lo que llegan los residuos que faltan. (None, False) si no se sabe (sin CA)"""
    d = _distancia_cn(a, b)
    if d is not None:
        return d < 2.0, d > 3.8 * max(1, falta) + 0.5
    ca1 = next((x for x in a if x["nombre"] == "CA"), None)
    ca2 = next((x for x in b if x["nombre"] == "CA"), None)
    if not (ca1 and ca2):
        return None, False
    d = distancia(ca1, ca2)
    return d < 4.3, d > 3.8 * (max(1, falta) + 1) + 0.5


def segmentos_dbref(ruta):
    """{cadena: [(inicio, fin)]}: los tramos de cada cadena que son de una referencia de la cabecera (DBREF/DBREF1 de un
    PDB, _struct_ref_seq de un mmCIF, numeración del autor). Una cadena con dos es una fusión (la cadena R de 3SN6: la
    lisozima T4, 1002-1161, y el receptor beta2, 29-365): su numeración vuelve atrás y no es otra cadena"""
    res = {}
    try:
        if es_cif(ruta):
            for f in _cif_bucle(ruta, "_struct_ref_seq."):
                try:
                    a, b = int(f.get("pdbx_auth_seq_align_beg")), int(f.get("pdbx_auth_seq_align_end"))
                except (TypeError, ValueError):
                    continue
                res.setdefault(f.get("pdbx_strand_id") or "", []).append((min(a, b), max(a, b)))
            return res
        with open(ruta, errors="replace") as fh:
            for linea in fh:
                if linea.startswith(("ATOM", "HETATM")):
                    break
                if linea.startswith(("DBREF ", "DBREF1")):
                    try:
                        a, b = numero_pdb(linea[14:18]), numero_pdb(linea[20:24])
                    except ValueError:
                        continue
                    res.setdefault(linea[12].strip(), []).append((min(a, b), max(a, b)))
    except OSError:
        pass
    return res


def _fusion(segmentos, p, r):
    """¿Están el residuo p y el r (números del autor) en tramos distintos de la cabecera de su cadena, y en ninguno
    los dos? (una fusión: la numeración puede volver atrás)"""
    if len(segmentos or ()) < 2:
        return False
    en = [any(a <= x <= b for a, b in segmentos) for x in (p, r)]
    return all(en) and not any(a <= p <= b and a <= r <= b for a, b in segmentos)


def _empieza_igual(nueva, primera, k=6, hasta=30):
    """¿Empieza la secuencia nueva (nombres de residuo) como la primera, con unos residuos de más o de menos delante
    (una copia en la que se ven desde otro residuo)? Los primeros k de una dentro de los primeros 'hasta' de la otra,
    y >= la mitad de sus k-meros en la otra"""
    if len(nueva) < 2 * k or len(primera) < 2 * k:
        return False
    def dentro(a, b):
        cab = tuple(a[:k])
        return any(tuple(b[i:i + k]) == cab for i in range(min(hasta, len(b) - k + 1)))
    if not (dentro(nueva, primera) or dentro(primera, nueva)):
        return False
    kmeros = {tuple(primera[i:i + k]) for i in range(len(primera) - k + 1)}
    suyos = [tuple(nueva[i:i + k]) for i in range(len(nueva) - k + 1)]
    return sum(1 for x in suyos if x in kmeros) >= 0.5 * len(suyos)


def _partir_copias(atomos, segmentos=None):
    """
    Una letra de cadena con varias cadenas dentro (un trímero escrito todo como cadena A): sin esto, residuos() junta
    los de las tres copias con el mismo número en uno (A:6 con los átomos de los tres A:6), y con la numeración seguida
    sale una cadena con "huecos" de 15 Å entre copias. Se parte donde:
      - la numeración vuelve atrás sin enlace peptídico (52 tras 157: otra cadena; un permutante circular numerado como
        la nativa sí lo tiene y no se parte)
      - tras un OXT (el C-terminal de verdad) con proteína detrás
      - tras un TER o un hueco que no puede serlo (C-N más lejos de lo que llegan los residuos que faltan según la
        numeración: 15 Å entre 157 y 158), si la secuencia empieza otra vez como la primera parte (_empieza_igual: otra
        copia de la misma proteína). Un TER en un hueco de la misma cadena no se parte, ni una proteína de repeticiones
        con un hueco de verdad entre dos iguales
    La primera parte se queda la letra; las demás, las letras libres siguientes. Lo que no es proteína (ligandos,
    iones, aguas) va con la parte que más toca (pesados a < 4,5 Å) o, si no toca ninguna, con la de antes en el
    fichero. Los átomos llevan "cadena_fichero" (la letra del fichero) y el primero de cada parte nueva "corte" (por
    qué). Las cadenas sin letra (_N) no: las parte _sin_cadena por los TER. Sin saber si hay enlace (faltan el C o el N
    y los CA) no se parte; "vuelve atrás" es el número, no el código de inserción (la trombina numera 1H, 1G... 1A, 1, y
    el IMGT 112B, 112A, 112); y no en una fusión (segmentos: segmentos_dbref)
    """
    segmentos = segmentos or {}
    for a in atomos:
        a.setdefault("ter", 0)
    # residuos en el orden del fichero, sin juntar los que repiten número
    grupos, previo = [], None
    for a in atomos:
        k = (a["cadena"], a["resi"], a["icode"], a["resn"], a["ter"])
        if k != previo:
            grupos.append({"cadena": a["cadena"], "resi": a["resi"], "icode": a["icode"], "resn": a["resn"],
                           "ter": a["ter"], "atomos": []})
            previo = k
        grupos[-1]["atomos"].append(a)
    libres = letras_libres({g["cadena"] for g in grupos})
    for letra in [c for c in dict.fromkeys(g["cadena"] for g in grupos) if not c.startswith("_")]:
        prot = [g for g in grupos if g["cadena"] == letra and g["resn"] in AMINOACIDOS]
        if len(prot) < 2:
            continue
        partes, motivos = [[prot[0]]], [None]
        for p, r in zip(prot, prot[1:]):
            enlace, imposible = _enlace_peptidico(p["atomos"], r["atomos"], r["resi"] - p["resi"])
            corte = None
            if enlace is False:  # sin enlace peptídico (si no se sabe, no se parte)
                atras = r["resi"] < p["resi"] and not _fusion(segmentos.get(letra), p["resi"], r["resi"])
                if atras:
                    corte = f"its numbering starts again at {r['resi']}{r['icode']} after {p['resi']}{p['icode']}"
                elif any(x["nombre"] == "OXT" for x in p["atomos"]):
                    corte = f"a C-terminus with OXT at {p['resi']}{p['icode']}"
                elif r["ter"] != p["ter"] or imposible:
                    corte = "copia?"  # un TER, o un hueco imposible: se decide con la secuencia, abajo
            if corte:
                partes.append([r])
                motivos.append(corte)
            else:
                partes[-1].append(r)
        if len(partes) == 1:
            continue
        # un TER o un hueco en medio de la cadena: se vuelve a juntar salvo que empiece otra copia
        juntas, por_que = [partes[0]], [None]
        for parte, motivo in zip(partes[1:], motivos[1:]):
            if motivo == "copia?":
                primera = [BASE.get(g["resn"], g["resn"]) for g in juntas[0]]
                nueva = [BASE.get(g["resn"], g["resn"]) for g in parte]
                if not _empieza_igual(nueva, primera):
                    juntas[-1].extend(parte)
                    continue
                motivo = f"its sequence starts again after {juntas[-1][-1]['resi']}{juntas[-1][-1]['icode']}"
            juntas.append(parte)
            por_que.append(motivo)
        if len(juntas) == 1:
            continue
        if len(juntas) - 1 > len(libres):
            raise MasCadenas(len(LETRAS_LIBRES))
        letras = [letra] + [libres.pop(0) for _ in juntas[1:]]
        de_grupo = {}
        for i, parte in enumerate(juntas):
            for g in parte:
                de_grupo[id(g)] = i
            parte[0]["atomos"][0]["corte"] = por_que[i]
        # lo que no es proteína de esa letra: con la parte que más toca (pares de pesados a < 4,5 Å: antes contaba
        # todo lo de las 27 celdas de alrededor, hasta 13 Å), o con la de antes en el fichero
        rejilla = Rejilla(4.5)
        for i, parte in enumerate(juntas):
            for g in parte:
                for a in g["atomos"]:
                    if a.get("elemento") not in ("H", "D"):
                        rejilla.meter(xyz(a), (i, a))
        actual = 0
        for g in grupos:
            if g["cadena"] != letra:
                continue
            if id(g) in de_grupo:
                actual = de_grupo[id(g)]
                continue
            cuenta = {}
            for a in g["atomos"]:
                if a.get("elemento") in ("H", "D"):
                    continue
                for i, b in rejilla.cerca(xyz(a)):
                    if distancia(a, b) < 4.5:
                        cuenta[i] = cuenta.get(i, 0) + 1
            de_grupo[id(g)] = max(cuenta, key=lambda i: (cuenta[i], i == actual)) if cuenta else actual
        for g in grupos:
            if g["cadena"] == letra:
                for a in g["atomos"]:
                    a["cadena_fichero"] = letra
                    a["cadena"] = letras[de_grupo[id(g)]]
    for a in atomos:
        a.pop("ter", None)
    return atomos


def cadenas_partidas(lista):
    """{letra del fichero: [(letra nueva, primer residuo, último, por qué)]} de las cadenas que _partir_copias partió
    (de leer_pdb o de residuos), en el orden del fichero. Solo la proteína: lo demás va con la parte que toca"""
    res = {}
    for x in lista:
        for a in (x["atomos"] if "atomos" in x else [x]):
            if not a.get("cadena_fichero") or a["resn"] not in AMINOACIDOS:
                continue
            p = res.setdefault(a["cadena_fichero"], {}).setdefault(a["cadena"], [a["resi"], a["resi"], None])
            p[1] = a["resi"]
            if a.get("corte"):
                p[2] = a["corte"]
    return {k: [(c,) + tuple(v) for c, v in partes.items()] for k, partes in res.items()}


LETRAS_CADENA = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
# Las letras de cadena que puede llevar un PDB (la columna 22): las que se dan a una cadena sin letra o a una de un
# mmCIF con un nombre de más de una. Eran 26 en unos sitios y 62 en otros
LETRAS_LIBRES = LETRAS_CADENA + LETRAS_CADENA.lower() + "0123456789"


def letras_libres(usadas):
    """Las LETRAS_LIBRES que no están en usadas, en su orden"""
    return [c for c in LETRAS_LIBRES if c not in usadas]


class MasCadenas(ValueError):
    """Más cadenas que letras libres: una cadena del PDB es una letra, y dos con la misma serían una (sus claves en
    [metals], [protonation]... se pisarían). Antes la cadena 27 volvía a ser la A (limpiar_montado) o se repetía la
    última"""

    def __init__(self, letras):
        super().__init__(f"more than {letras} chains: a chain of a PDB is one letter, and makep cannot give each one "
                         "its own. Split the structure, or give it fewer chains")


def _sin_cadena(atomos):
    """
    Las cadenas sin letra del PDB (un modelo, un frame de una dinámica): la primera letra libre (A si no hay ninguna),
    una por tramo entre TER con proteína, y lo de un tramo sin proteína (los ligandos o aguas de detrás) con la del
    tramo anterior, salvo un ligando, que va con la cadena que más toca. "sin_cadena": True en esos átomos. Antes eran
    '_' ('_:151' en system.conf: leer_conf lo traduce)
    """
    tramos, proteina = [], set()
    for a in atomos:
        if a["cadena"].startswith("_"):
            if a["cadena"] not in tramos:
                tramos.append(a["cadena"])
            if a["resn"] in AMINOACIDOS:
                proteina.add(a["cadena"])
    if not tramos:
        return atomos
    libres = letras_libres({a["cadena"] for a in atomos})
    mapa, ultima = {}, None
    for t in tramos:
        if t in proteina or ultima is None:
            if not libres:
                raise MasCadenas(len(LETRAS_LIBRES))
            ultima = libres.pop(0)
        mapa[t] = ultima
    # Un ligando (no agua ni ion) de lo que no es proteína va con la cadena que más toca, no con la de antes: en un
    # frame de 9MQY los dos FAD y los dos NAD van detrás de la cadena B (un tramo: los TER que no cierran proteína no
    # cuentan) y uno de cada es de la A
    ligandos = {t for t in tramos if t not in proteina}
    de_residuo = {}
    if ligandos and len(proteina) > 1:
        rejilla = Rejilla(4.5)
        for a in atomos:
            if a["cadena"] in proteina and a.get("elemento", "") not in ("H", "D"):
                rejilla.meter(xyz(a), a)
        cuentas = {}
        for a in atomos:
            if a["cadena"] in ligandos and not es_agua(a["resn"], (a,)) and a["resn"] not in IONES \
                    and a.get("elemento", "") not in ("H", "D"):
                cuenta = cuentas.setdefault((a["cadena"], a["resi"], a["icode"], a["resn"]), {})
                for b in rejilla.cerca(xyz(a)):
                    if distancia(a, b) < 4.5:
                        cuenta[b["cadena"]] = cuenta.get(b["cadena"], 0) + 1
        de_residuo = {k: mapa[max(c, key=lambda t: (c[t], -tramos.index(t)))] for k, c in cuentas.items() if c}
    for a in atomos:
        if a["cadena"] in mapa:
            letra = de_residuo.get((a["cadena"], a["resi"], a["icode"], a["resn"])) or mapa[a["cadena"]]
            a["cadena"], a["sin_cadena"] = letra, True
    return atomos


def letras_sin_cadena(lista):
    """{número de residuo: letra} de lo que no tenía cadena en el fichero (de leer_pdb o residuos), el primero de cada
    número, y la letra del primer tramo ("primera")"""
    mapa = {}
    for x in lista:
        a = x["atomos"][0] if "atomos" in x else x
        if a.get("sin_cadena"):
            mapa.setdefault("primera", a["cadena"])
            mapa.setdefault(a["resi"], a["cadena"])
    return mapa


def _flotante(texto):
    """El factor B (en un modelo predicho, la confianza: pLDDT...) o None si no hay"""
    try:
        return float(texto)
    except (TypeError, ValueError):
        return None


def _elemento_sin_columna(linea):
    """El elemento de un átomo sin columna 77-78 (PDB de tleap o hechos a mano): la primera letra del nombre, salvo un
    metal cuyo residuo empieza igual (FE2/FE2, ZN/ZN, el Fe de MCPB.py FE/FE1: si no, salía flúor). El CA de un
    aminoácido sigue siendo C"""
    letras = re.sub(r"[^A-Za-z]", "", linea[12:16]).upper()
    if letras[:2] in ELEMENTOS_METAL and linea[17:21].strip().upper().startswith(letras[:2]):
        return letras[:2]
    return letras[:1]


def _cadenas_pdb(atomos):
    """Una letra por cadena para escribir PDB (la misma si ya es de una letra; si no, la primera libre)"""
    originales = []
    for a in atomos:
        if a["cadena"] not in originales:
            originales.append(a["cadena"])
    libres = letras_libres({c for c in originales if len(c) == 1})
    mapa = {}
    for c in originales:
        if len(c) != 1 and not libres:
            raise MasCadenas(len(LETRAS_LIBRES))
        mapa[c] = c if len(c) == 1 else libres.pop(0)
    for a in atomos:
        a["cadena_pdb"] = mapa[a["cadena"]]
    return atomos


def _altlocs(atomos):
    # Posiciones alternativas: por residuo, la letra con más ocupación media (antes la suma, que va con el número de
    # átomos: en 3U7T la posición 22 es Ser 0,53 / Pro 0,47, y con sus H salía la Pro, 14 x 0,47 frente a 11 x 0,53)
    # "alternos": los nombres de residuo de todas las posiciones, en el orden de sus letras (con microheterogeneidad,
    # los residuos que hay en la muestra: en 1EJG la posición 22 es Pro y Ser)
    ocupacion, nombres = {}, {}
    for a in atomos:
        if a["alt"]:
            clave = (a["cadena"], a["resi"], a["icode"])
            ocupacion.setdefault(clave, {}).setdefault(a["alt"], []).append(a["occ"])
            nombres.setdefault(clave, {}).setdefault(a["alt"], a["resn"])
    elegida = {k: max(v, key=lambda letra: (round(sum(v[letra]) / len(v[letra]), 3), -ord(letra)))
               for k, v in ocupacion.items()}
    res = [a for a in atomos if not a["alt"] or elegida[(a["cadena"], a["resi"], a["icode"])] == a["alt"]]
    for a in res:
        clave = (a["cadena"], a["resi"], a["icode"])
        a["altloc"] = clave in elegida
        if a["altloc"]:
            a["alternos"] = list(dict.fromkeys(nombres[clave][letra] for letra in sorted(nombres[clave])))
    return res


def clave_res(cadena, resi, icode=""):
    """'A:45' / 'A:45B' (con código de inserción); sin cadena, '_:45'"""
    return f"{cadena or '_'}:{resi}{icode}"


def tipo_residuo(resn, n_atomos, atomos=()):
    if resn in AMINOACIDOS:
        return "proteina"
    # un aminoácido modificado de la cadena (con su cadena principal): proteína, no un ligando unido por los dos lados
    if resn in MODIFICADOS and {"N", "CA", "C"} <= {a.get("nombre") for a in atomos}:
        return "proteina"
    if es_agua(resn, atomos):
        return "agua"
    if resn in IONES and n_atomos == 1:
        return "ion"
    if resn in ADITIVOS:
        return "aditivo"
    return "ligando"


# Caps de una cadena que ya vienen en el PDB (un sistema montado, un frame de una dinámica, un N-terminal acetilado):
# nombre -> (su átomo, el del residuo al que va unido, lado de la cadena). NHE no: en el CCD es el tampón CHES
CAPS_PDB = {"ACE": ("C", "N", "N"), "NME": ("N", "C", "C")}


# Los fosforilados dianiónicos con el nombre de otras bases de parámetros (S2P, T2P, Y2P: no están en AmberTools) son
# el SEP, TPO y PTR de phosaa (la misma química, carga -2): se leen como ellos, con los O del fosfato con los nombres
# de phosaa. Nunca como su padre (SER): eso quitaría el fosfato. Los átomos pesados que tiene que tener cada uno
ALIAS_FOSFORILADOS = {"S2P": "SEP", "T2P": "TPO", "Y2P": "PTR"}
O_FOSFATO = ("O1P", "O2P", "O3P")
_PESADOS_FOSFORILADO = {"SEP": "N CA C O CB OG P", "TPO": "N CA C O CB CG2 OG1 P",
                        "PTR": "N CA C O CB CG CD1 CD2 CE1 CE2 CZ OH P"}


def alias_fosforilado(resn, atomos):
    """Un residuo S2P, T2P o Y2P (sus átomos) como el SEP, TPO o PTR de phosaa: (nombre de phosaa, {nombre de átomo
    del fichero: el de phosaa} de los O del fosfato que cambian), o (None, por qué no) si no es seguro leerlo así: sus
    átomos pesados no son los de la plantilla, el fosfato no tiene sus tres O libres o alguno lleva un H (un
    monoanión, que es otro residuo: S1P, T1P, Y1P)"""
    nuevo = ALIAS_FOSFORILADOS[resn]
    pesados = [a for a in atomos if (a.get("elemento") or a["nombre"][:1]).upper() not in ("H", "D")]
    nombres = [a["nombre"] for a in pesados]
    fijos = set(_PESADOS_FOSFORILADO[nuevo].split())
    falta = sorted(fijos - set(nombres))
    if falta:
        return None, f"it lacks {', '.join(falta)} of {nuevo}"
    p = next(a for a in pesados if a["nombre"] == "P")
    libres = [a for a in pesados if a["nombre"] not in fijos and a["nombre"] != "OXT"]
    oxigenos = [a for a in libres if (a.get("elemento") or a["nombre"][:1]).upper() == "O" and distancia(a, p) < 1.9]
    if len(oxigenos) != 3 or len(libres) != 3 or len(set(nombres)) != len(nombres):
        otros = [a["nombre"] for a in libres if a not in oxigenos]
        return None, ("its phosphate does not have three free oxygens bonded to P"
                      + (f" and it has other atoms ({', '.join(otros)})" if otros else ""))
    for a in atomos:
        if (a.get("elemento") or a["nombre"][:1]).upper() in ("H", "D") and any(distancia(a, o) < 1.25
                                                                                 for o in oxigenos):
            return None, (f"its phosphate has a hydrogen ({a['nombre']}): it is not the dianion (the monoanion is "
                          f"{ESTADOS[nuevo][1]} in Amber)")
    quedan = [n for n in O_FOSFATO if n not in {a["nombre"] for a in oxigenos}]
    return nuevo, {a["nombre"]: quedan.pop(0) for a in oxigenos if a["nombre"] not in O_FOSFATO}


def renombrar_fosforilados(atomos):
    """Los residuos S2P, T2P y Y2P de unos átomos (leer_pdb), como SEP, TPO y PTR (alias_fosforilado): les cambia el
    nombre del residuo y el de los O del fosfato, y apunta en cada átomo "resn_fichero" (el nombre que traía) y en los
    que cambian "nombre_fichero". Los que no es seguro leer así se quedan como están (un ligando dentro de la cadena,
    que el build no monta sin que se decida), con el motivo en "alias_no" """
    grupos = {}
    for a in atomos:
        if a["resn"] in ALIAS_FOSFORILADOS:
            grupos.setdefault((a["cadena"], a["resi"], a["icode"], a["resn"]), []).append(a)
    for (_, _, _, resn), ats in grupos.items():
        nuevo, cambios = alias_fosforilado(resn, ats)
        for a in ats:
            if nuevo is None:
                a["alias_no"] = cambios
                continue
            a.update(resn=nuevo, resn_fichero=resn)
            if a["nombre"] in cambios:
                a.update(nombre_fichero=a["nombre"], nombre=cambios[a["nombre"]])


# Nombres de un aminoácido que no son de Amber ni de CHARMM: el lector los lee con el de Amber y apunta en cada átomo
# "resn_fichero" (el que traía), y review.txt lo dice. LYH es una Lys: no está claro de qué convención sale (en Amber
# la neutra es LYN), así que su estado lo propone el review como el de cualquier Lys. Antes LYH salía como un ligando
# sin parámetros dentro de la cadena
OTROS_NOMBRES = {"LYH": "LYS"}


def renombrar_otros(atomos):
    """Los residuos de OTROS_NOMBRES, con el nombre de Amber y "resn_fichero" (el que traían)"""
    for a in atomos:
        if a["resn"] in OTROS_NOMBRES:
            a.update(resn=OTROS_NOMBRES[a["resn"]], resn_fichero=a["resn"])


def residuos(atomos):
    """Residuos en orden: [{"clave", "resn", "cadena", "resi", "icode", "tipo", "atomos": [...]}]. Un ACE o NME unido
    a la cadena (CAPS_PDB) es tipo "cap", con "cap_de" (la clave del residuo al que cierra) y "lado" (N o C). Un
    S2P, T2P o Y2P, como el SEP, TPO o PTR de phosaa (renombrar_fosforilados), con "resn_fichero". Uno con posiciones
    alternativas, con "alternos": los nombres de todas (_altlocs), el suyo y los de OTROS_NOMBRES como se leen"""
    renombrar_fosforilados(atomos)
    renombrar_otros(atomos)
    lista, indice = [], {}
    for a in atomos:
        k = (a["cadena"], a["resi"], a["icode"], a["resn"])
        if k not in indice:
            indice[k] = len(lista)
            lista.append({"clave": clave_res(a["cadena"], a["resi"], a["icode"]), "resn": a["resn"],
                          "cadena": a["cadena"], "resi": a["resi"], "icode": a["icode"], "atomos": []})
            for campo in ("resn_fichero", "alias_no"):
                if a.get(campo):
                    lista[indice[k]][campo] = a[campo]
            if a.get("alternos"):
                lista[indice[k]]["alternos"] = list(dict.fromkeys(
                    a["resn"] if n == a.get("resn_fichero") else OTROS_NOMBRES.get(n, n) for n in a["alternos"]))
        lista[indice[k]]["atomos"].append(a)
    for r in lista:
        r["tipo"] = tipo_residuo(r["resn"], len(r["atomos"]), r["atomos"])
    for i, r in enumerate(lista):
        if r["resn"] not in CAPS_PDB or r["tipo"] == "proteina":
            continue
        mio, suyo, lado = CAPS_PDB[r["resn"]]
        a = atomo(r, mio)
        if a is None:
            continue
        otro = lista[i + 1] if lado == "N" and i + 1 < len(lista) else (lista[i - 1] if lado == "C" and i else None)
        b = atomo(otro, suyo) if otro and otro["tipo"] == "proteina" and otro["cadena"] == r["cadena"] else None
        if not (b and distancia(a, b) < 2.0):
            # Fuera de su sitio (los caps de un sistema montado al final de la cadena, un ACE escrito detrás de su
            # cadena): el residuo de proteína unido por el enlace peptídico, de la misma cadena antes. Antes solo el
            # de al lado, y el ACE A:1 de un frame de 2AMA salía como un ligando unido a la Pro A:2 que no se monta
            unidos = [x for x in lista if x["tipo"] == "proteina" and atomo(x, suyo) is not None
                      and distancia(a, atomo(x, suyo)) < 2.0]
            otro = min(unidos, key=lambda x: (x["cadena"] != r["cadena"], distancia(a, atomo(x, suyo))), default=None)
            b = atomo(otro, suyo) if otro else None
        if b and distancia(a, b) < 2.0:  # unido por el enlace peptídico
            r.update(tipo="cap", cap_de=otro["clave"], lado=lado)
    return lista


class Rejilla:
    """Una rejilla de celdas cúbicas de lado `lado` para buscar vecinos sin mirar todos los pares: meter(p, dato)
    guarda un dato en la celda de un punto (x, y, z) y cerca(p) da los de las 27 celdas alrededor de la de p, en el
    orden de siempre (dx, dy, dz de -1 a 1 y, en cada celda, en el que entraron). Con un corte <= lado están todos los
    que quedan a menos del corte; la comparación y lo que se cuenta, en cada sitio. piso: la celda con
    math.floor(x / lado) (aguas_enterradas); si no, int(x // lado). Eran siete búsquedas escritas a mano"""

    def __init__(self, lado, piso=False):
        self.lado, self.piso, self.celdas = lado, piso, {}

    def celda(self, p):
        if self.piso:
            return tuple(int(math.floor(x / self.lado)) for x in p[:3])
        return (int(p[0] // self.lado), int(p[1] // self.lado), int(p[2] // self.lado))

    def meter(self, p, dato):
        self.celdas.setdefault(self.celda(p), []).append(dato)

    def cerca(self, p):
        i, j, k = self.celda(p)
        return [d for di in (-1, 0, 1) for dj in (-1, 0, 1) for dk in (-1, 0, 1)
                for d in self.celdas.get((i + di, j + dj, k + dk), ())]


def xyz(a):
    """(x, y, z) de un átomo (un dict con x, y, z)"""
    return (a["x"], a["y"], a["z"])


def distancia(a, b):
    return math.sqrt((a["x"] - b["x"]) ** 2 + (a["y"] - b["y"]) ** 2 + (a["z"] - b["z"]) ** 2)


def esfera(atomos):
    """((x, y, z), radio) de unos átomos: su media y lo más lejos que está alguno de ella. Para descartar un residuo
    entero sin mirar sus átomos con una cota que no depende de su orden: antes, con el primer átomo y un margen fijo
    (12 Å), el GDP de 4JVS con su N2 delante perdía el O2B a 2,05 Å del Mg"""
    n = len(atomos)
    c = (sum(a["x"] for a in atomos) / n, sum(a["y"] for a in atomos) / n, sum(a["z"] for a in atomos) / n)
    return c, max(math.sqrt((a["x"] - c[0]) ** 2 + (a["y"] - c[1]) ** 2 + (a["z"] - c[2]) ** 2) for a in atomos)


def lejanas(e1, e2, corte):
    """¿Ningún átomo de una esfera (de esfera()) puede estar a menos de corte de uno de la otra?"""
    (c1, r1), (c2, r2) = e1, e2
    return math.sqrt(sum((c1[k] - c2[k]) ** 2 for k in range(3))) > r1 + r2 + corte


# Dos residuos en el mismo sitio, de cualquier nombre: otra posición del mismo ligando o ion con otro número de
# residuo y ocupación parcial, un ion sobre un eje de simetría de un ensamblaje (el Zn de la insulina), o dos ligandos
# distintos modelados en el mismo sitio (el PFB y el BRB de 1HLD, los dos con ocupación 1). Antes salían como un
# enlace covalente (dos ligandos "unidos entre sí", un glicano) o como un sitio de MCPB.py con dos Zn a 0 Å. Se queda
# el de más ocupación, como con las aguas (aguas_que_chocan); con la misma, el de más átomos pesados, y con los mismos,
# el primero. SOLAPE es también la cota inferior de un enlace covalente (distancia_enlace): nada está enlazado tan cerca
SOLAPE = 1.0          # Å entre un átomo pesado de una copia y el del mismo elemento de la otra
SOLAPE_FRACCION = 0.5  # de los pesados de la copia más pequeña


def _ocupacion(r):
    occ = [a.get("occ") for a in r["atomos"] if a.get("occ") is not None]
    return sum(occ) / len(occ) if occ else 1.0


def misma_ocupacion(oa, ob):
    """Dos ocupaciones medias iguales: sin redondear, solo sin el error de la coma flotante (la media de 13 átomos a
    0.33 no es 0.33 exacto). Una de 0.4969 (un átomo a 0.46) no es la misma que 0.50"""
    return math.isclose(oa, ob, rel_tol=1e-9, abs_tol=1e-12)


def copias_superpuestas(lista, todos=False):
    """Los pares de residuos de cualquier nombre (ni proteína ni agua ni caps) que ocupan el mismo sitio: [{"queda",
    "sobra", "d": distancia media de los átomos que coinciden, "occ": (la de queda, la de sobra), "pesados": (los de
    queda, los de sobra), "menor": el residuo con menos pesados (a igualdad, el primero), "coinciden": cuántos de sus
    pesados están a SOLAPE o menos de uno del mismo elemento del otro}], cada sobra una vez (lo que va a remove).
    Con todos, cada par de residuos que ocupan el mismo sitio, aunque uno ya sobre de otro par: con tres posiciones en
    un sitio, las dos que no se comparan para remove tampoco están enlazadas ni se montan juntas"""
    cand = [r for r in lista if r["tipo"] not in ("proteina", "agua", "cap") and r["atomos"]]
    pesados = {id(r): [a for a in r["atomos"] if (a.get("elemento") or "").upper() not in ("H", "D")] or r["atomos"]
               for r in cand}
    esferas = {id(r): esfera(pesados[id(r)]) for r in cand}
    res, sobran = [], set()
    for i, a in enumerate(cand):
        for b in cand[i + 1:]:
            if not todos and (id(b) in sobran or id(a) in sobran):
                continue
            if lejanas(esferas[id(a)], esferas[id(b)], SOLAPE):
                continue
            pa, pb = pesados[id(a)], pesados[id(b)]
            menor, mayor = (pa, pb) if len(pa) <= len(pb) else (pb, pa)
            ds = []
            for x in menor:
                d = min((distancia(x, y) for y in mayor
                         if (y.get("elemento") or "").upper() == (x.get("elemento") or "").upper()), default=None)
                if d is not None and d <= SOLAPE:
                    ds.append(d)
            if len(ds) < SOLAPE_FRACCION * len(menor):
                continue
            oa, ob = _ocupacion(a), _ocupacion(b)
            if misma_ocupacion(oa, ob):  # la misma ocupación: el de más pesados (y si no, el primero)
                queda, sobra = (a, b) if len(pa) >= len(pb) else (b, a)
            else:
                queda, sobra = (a, b) if oa > ob else (b, a)
            sobran.add(id(sobra))
            res.append({"queda": queda, "sobra": sobra, "d": sum(ds) / len(ds),
                        "occ": (_ocupacion(queda), _ocupacion(sobra)),
                        "pesados": (len(pesados[id(queda)]), len(pesados[id(sobra)])),
                        "menor": a if menor is pa else b, "coinciden": len(ds)})
    return res


# Un ion que nombran las condiciones de cristalización (fuente.metales_cristalizacion), fuera de los sitios de unión de
# UniProt y con menos de estos dadores que no son agua (de la proteína o de un ligando), es de la cristalización o del
# derivado para las fases: en 1F88, cinco Cys salían CYM por los Hg de un acetato de mercurio (-5 de carga inventada) y
# el Zn de un acetato de zinc, unido a una Glu y una Gln, era un sitio de MCPB.py con relax (xTB y horas de Gaussian)
DADORES_SITIO = 3


def iones_de_cristalizacion(lista, elementos, ocupantes=()):
    """Los sitios de sitios_metal de iones sueltos de esos elementos que no ocupan un sitio de UniProt (ocupantes:
    claves) y que unen menos de DADORES_SITIO residuos que no son agua"""
    if not elementos:
        return []
    res = []
    for st in sitios_metal(lista):
        if st["tipo"] != "ion" or st["clave"] in ocupantes:
            continue
        if not {a["elemento"].upper() for a in st["residuo"]["atomos"]} & set(elementos):
            continue
        if len({e[1] for e in st["enlaces"] if e[5] != "agua"}) < DADORES_SITIO:
            res.append(st)
    return res


def texto_copia(x):
    """Un par de copias_superpuestas. Del mismo nombre: 'ZN A:903 is another position of ZN A:902 (0.10 A apart,
    occupancy 0.50 and 0.50)'. De dos nombres: 'PFB A:1001 and BRB A:1003 occupy the same place (7 of the 9 heavy
    atoms of BRB within 1 Å): two ligands modelled in the same site, only one can be built'"""
    q, s = x["queda"], x["sobra"]
    if q["resn"] == s["resn"]:
        return (f"{s['resn']} {s['clave']} is another position of {q['resn']} {q['clave']} ({x['d']:.2f} Å apart, "
                f"occupancy {x['occ'][1]:.2f} and {x['occ'][0]:.2f})")
    que = "ions" if q["tipo"] == s["tipo"] == "ion" else "ligands"
    return (f"{q['resn']} {q['clave']} and {s['resn']} {s['clave']} occupy the same place ({x['coinciden']} of the "
            f"{min(x['pesados'])} heavy atoms of {x['menor']['resn']} within {SOLAPE:g} Å): two {que} modelled in the "
            "same site, only one can be built")


def porque_queda(x):
    """Por qué se propone queda en un par de copias_superpuestas: 'higher occupancy (1.00 and 0.50)', 'the same
    occupancy (1.00) and more heavy atoms (13 and 9)' o 'the same occupancy (1.00) and the same number of heavy atoms:
    the first one in the file'. Con dos medias distintas que a dos cifras son iguales, tres (0.500 and 0.497)"""
    oq, os_ = x["occ"]
    if not misma_ocupacion(oq, os_):
        cifras = 2 if f"{oq:.2f}" != f"{os_:.2f}" else 3
        return f"higher occupancy ({oq:.{cifras}f} and {os_:.{cifras}f})"
    if x["pesados"][0] != x["pesados"][1]:
        return f"the same occupancy ({oq:.2f}) and more heavy atoms ({x['pesados'][0]} and {x['pesados'][1]})"
    return f"the same occupancy ({oq:.2f}) and the same number of heavy atoms: the first one in the file"


def texto_construir_otro(x):
    """Cómo montar sobra en lugar de queda (dos nombres): 'To build BRB A:1003 instead: remove = A:1001 in place of
    A:1003, and BRB = yes in [ligands]' (un ion no tiene línea en [ligands])"""
    s = x["sobra"]
    return (f"To build {s['resn']} {s['clave']} instead: remove = {x['queda']['clave']} in place of {s['clave']}"
            + (f", and {s['resn']} = yes in [ligands]" if s["tipo"] != "ion" else ""))


# Enlaces covalentes por distancia: radios covalentes (Å, los de grafo_mol.RADIO) + este margen
RADIO_COVALENTE = {"C": 0.76, "N": 0.71, "O": 0.66, "S": 1.05, "P": 1.07, "F": 0.57, "CL": 1.02, "BR": 1.20,
                   "I": 1.39, "B": 0.84, "SE": 1.20}
MARGEN_COVALENTE = 0.4
ALCANCE_COVALENTE = 2 * max(RADIO_COVALENTE.values()) + MARGEN_COVALENTE  # el enlace más largo que se mira
# ADN y ARN (sin tipo propio: salen como ligandos), unidos entre ellos por sus fosfatos: no son ligandos covalentes
NUCLEOTIDOS = {"DA", "DC", "DG", "DT", "DU", "DI", "A", "C", "G", "U", "I", "DA5", "DA3", "DC5", "DC3", "DG5", "DG3",
               "DT5", "DT3", "RA", "RC", "RG", "RU", "A5", "A3", "C5", "C3", "G5", "G3", "U5", "U3"}


def distancia_enlace(a, b):
    """La distancia entre dos átomos si es la de un enlace covalente (más de SOLAPE y hasta sus RADIO_COVALENTE +
    MARGEN_COVALENTE), o None (también con un elemento sin radio: un metal, un H). A SOLAPE o menos no hay enlace: son
    dos átomos en el mismo sitio (los C del PFB y del BRB de 1HLD, a 0,21-0,96 Å, salían como nueve enlaces)"""
    ra, rb = (RADIO_COVALENTE.get(x["elemento"].upper()) for x in (a, b))
    if ra is None or rb is None:
        return None
    d = distancia(a, b)
    return d if SOLAPE < d <= ra + rb + MARGEN_COVALENTE else None


def enlaces_covalentes(lista, ligandos=None):
    """
    Los enlaces covalentes por distancia de los ligandos y aditivos (o de esos residuos) con otro residuo que no es
    agua ni un ion, ni inorgánicos sin carbono (pesados sin metales: lo de los metales y los clusters Fe-S es
    sitios_metal; con la plantilla mal coordinada de 8A6T, un S del cluster quedaba a 2,4 Å del SG de una Cys y salía
    como enlace): [{"ligando": residuo, "atomo", "otro": residuo, "atomo_otro", "d"}], cada par una vez. Un inhibidor
    covalente (el nitrilo de 1VSN con el SG de la Cys25 a 1,73 Å), un glicano, un PLP unido a su Lys, el hemo de un
    citocromo c. Antes no se miraba: el build los montaba sin el enlace y la minimización los separaba
    """
    res, vistos, esferas = [], set(), {}
    # dos residuos en el mismo sitio (copias_superpuestas: dos copias del mismo ligando, o dos ligandos modelados en
    # el mismo sitio): no están unidos, solo uno se monta. Todos los pares, también los de tres posiciones en un sitio
    superpuestas = {frozenset((id(x["queda"]), id(x["sobra"]))) for x in copias_superpuestas(lista, todos=True)}

    def inorganico(x):  # un cluster Fe-S, un sulfato: lo suyo es coordinación (sitios_metal), no enlaces covalentes
        return not any(a["elemento"].upper() == "C" for a in x["atomos"])
    for r in ligandos if ligandos is not None else lista:
        if r["tipo"] not in ("ligando", "aditivo") or r["resn"] in NUCLEOTIDOS or inorganico(r) or r.get("pose"):
            continue
        pes = [a for a in r["atomos"] if a["elemento"].upper() in RADIO_COVALENTE]
        if not pes:
            continue
        suya = esfera(pes)
        for o in lista:
            if (o is r or o["tipo"] in ("agua", "ion") or o["resn"] in NUCLEOTIDOS or (id(o), id(r)) in vistos
                    or frozenset((id(o), id(r))) in superpuestas or o.get("pose")
                    or (o["tipo"] != "proteina" and inorganico(o)) or not o["atomos"]):
                continue
            if id(o) not in esferas:
                esferas[id(o)] = esfera(o["atomos"])
            if lejanas(suya, esferas[id(o)], ALCANCE_COVALENTE):
                continue
            for b in o["atomos"]:
                if b["elemento"].upper() not in RADIO_COVALENTE:
                    continue
                for a in pes:
                    d = distancia_enlace(a, b)
                    if d is not None:
                        res.append({"ligando": r, "atomo": a["nombre"], "otro": o, "atomo_otro": b["nombre"],
                                    "d": round(d, 2)})
            vistos.add((id(r), id(o)))
    # un enlace por átomo del otro residuo, el más corto: el C1 y el O2 del palmitato de 2RH1 quedan los dos a
    # distancia de enlace del SG de la Cys341, y salían dos líneas de [bonds] con la misma clave (system.conf no se
    # podía leer: el review acababa sin review.json)
    mejor = {}
    for e in res:
        k = (id(e["ligando"]), id(e["otro"]), e["atomo_otro"])
        if k not in mejor or e["d"] < mejor[k]["d"]:
            mejor[k] = e
    return [e for e in res if mejor[(id(e["ligando"]), id(e["otro"]), e["atomo_otro"])] is e]


def covalentes_de(lista, copias):
    """Los enlaces covalentes de esas copias de un ligando, en texto (para ligandos.plan)"""
    return [texto_enlace(e) for e in enlaces_covalentes(lista, copias)]


def texto_enlace(e, desde=None):
    """'CYS A:25 (C44-SG 1.73 Å)'. desde: el nombre del residuo desde el que se mira; si es el otro extremo (el 010 de
    6LU7, unido al PJE), el texto es el del ligando (antes "010 = no # covalently bound to 010 C:6")"""
    if desde is not None and e["otro"]["resn"] == desde != e["ligando"]["resn"]:
        return f"{e['ligando']['resn']} {e['ligando']['clave']} ({e['atomo_otro']}-{e['atomo']} {e['d']:.2f} Å)"
    return f"{e['otro']['resn']} {e['otro']['clave']} ({e['atomo']}-{e['atomo_otro']} {e['d']:.2f} Å)"


def errores_covalentes(c, lista):
    """Errores del build con los ligandos unidos covalentemente que entran en el sistema: el enlace tiene que estar en
    [bonds] (si no, se montaba sin él y la minimización los separaba: el nitrilo de 1VSN) y ser a una Cys por su SG
    (CYX). Lo que no entra (chains, remove, [ligands] X = no) no cuenta"""
    errores = []
    entran = [r for res, v in c["ligands"].items() if v == "yes" for r in copias_ligando(c, lista, res)]
    g = c["general"]
    cadenas = None if g.get("chains", "all") == "all" else {x.strip() for x in g["chains"].split(",")}
    try:
        rangos = leer_remove(g.get("remove"))
    except ValueError:
        rangos = []
    en_bonds = {frozenset(par) for par in c["bonds"].items()}
    vistos = set()
    for e in enlaces_covalentes(lista, entran):
        otro = e["otro"]
        if otro["tipo"] in ("ligando", "aditivo") and not any(o is otro for o in entran):
            continue
        if otro["tipo"] != "ligando" and ((cadenas is not None and otro["cadena"] not in cadenas)
                                          or quitado(otro, rangos)):
            continue
        lig = e["ligando"]
        lado_o, lado_l = f"{otro['clave']}@{e['atomo_otro']}", f"{lig['clave']}@{e['atomo']}"
        if frozenset((lado_o, lado_l)) in vistos:
            continue
        vistos.add(frozenset((lado_o, lado_l)))
        que = f"{lig['resn']} {lig['clave']} is covalently bound to {texto_enlace(e)}"
        if otro["tipo"] == "proteina" and not enlace_construible(e):
            errores.append(f"{que}: makep cannot build it ({otro['resn']} bonded by its {e['atomo_otro']} needs a "
                           f"modified residue with its own parameters). {lig['resn']} = no in [ligands] builds the "
                           "system without it")
        elif frozenset((lado_o, lado_l)) not in en_bonds:
            errores.append(f"{que} and the bond is not in [bonds]: built without it, the minimization pulls them "
                           f"apart. Add {linea_enlace(e)} to [bonds] (with the parameters of "
                           + ("its bonded form" if otro["tipo"] == "proteina" else "the whole molecule")
                           + f" in [parameters]), or {lig['resn']} = no in [ligands]")
    return errores


def linea_enlace(e):
    """El enlace como en [bonds]: 'A:25@SG = A:301@C44' (el otro residuo primero)"""
    return f"{e['otro']['clave']}@{e['atomo_otro']} = {e['ligando']['clave']}@{e['atomo']}"


def enlace_construible(e):
    """¿Lo puede montar el build con los residuos de la proteína? Solo el SG de una Cys (que pasa a CYX con [bonds]):
    una Ser por su OG, una Lys por su NZ o un Asn por su ND2 (glicano) necesitan un residuo modificado. Dos ligandos
    unidos necesitan los parámetros de la molécula entera (y su enlace en [bonds])"""
    return e["otro"]["tipo"] == "proteina" and BASE.get(e["otro"]["resn"], e["otro"]["resn"]) == "CYS" \
        and e["atomo_otro"] == "SG"


def dentro_de_cadena(enlaces):
    """Los ligandos que son parte de una cadena de proteína: unidos al C del residuo de antes y al N del de después de
    su misma cadena (el cromóforo CRO de la GFP de 1EMA, hecho con sus residuos 65-67). enlaces: los de
    enlaces_covalentes. -> {clave: {"C": el enlace con el de antes, "N": el enlace con el de después}}"""
    res = {}
    for e in enlaces:
        if e["otro"]["tipo"] == "proteina" and e["otro"]["cadena"] == e["ligando"]["cadena"] and \
                e["atomo_otro"] in ("C", "N"):
            res.setdefault(e["ligando"]["clave"], {})[e["atomo_otro"]] = e
    return {k: v for k, v in res.items() if len(v) == 2}


def grupos_sin_montar(enlaces):
    """Los ligandos unidos covalentemente a la proteína de un modo que el build no puede montar (por algo que no es el
    SG de una Cys: el NZ de una Lys, el ND2 de un Asn, el N o el C de la cadena principal), cada uno con los ligandos
    unidos a él (una molécula en varios residuos: el PJE y el 010 del N3 de 6LU7). enlaces: los de enlaces_covalentes.
    -> [{"ligandos": [residuos], "enlaces": [los suyos con la proteína que no se montan]}]"""
    por_clave, vecinos, orden = {}, {}, []
    for e in enlaces:
        for r in (e["ligando"], e["otro"]):
            if r["tipo"] in ("ligando", "aditivo") and r["clave"] not in por_clave:
                por_clave[r["clave"]] = r
                orden.append(r["clave"])
        if e["otro"]["tipo"] in ("ligando", "aditivo"):
            vecinos.setdefault(e["ligando"]["clave"], set()).add(e["otro"]["clave"])
            vecinos.setdefault(e["otro"]["clave"], set()).add(e["ligando"]["clave"])
    grupos, vistos = [], set()
    for k0 in orden:
        if k0 in vistos:
            continue
        juntos, pila = {k0}, [k0]
        while pila:
            for k in vecinos.get(pila.pop(), ()):
                if k not in juntos:
                    juntos.add(k)
                    pila.append(k)
        vistos |= juntos
        malos = [e for e in enlaces if e["ligando"]["clave"] in juntos and e["otro"]["tipo"] == "proteina"
                 and not enlace_construible(e)]
        if malos:
            grupos.append({"ligandos": [por_clave[k] for k in orden if k in juntos], "enlaces": malos})
    return grupos


def grupo_quitado(c, grupo):
    """¿Deja remove fuera todos los ligandos del grupo (grupos_sin_montar)? Quitarlos así ya es decidirlo. chains no
    cuenta: un péptido que se propone fuera con sus ligandos (la cadena C de 6LU7) se los lleva, y si son el foco
    alguien tiene que decidirlo"""
    try:
        rangos = leer_remove(c["general"].get("remove"))
    except ValueError:
        rangos = []
    return all(quitado(r, rangos) for r in grupo["ligandos"])


# Lo que dice el build de un grupo unido covalentemente sin línea en [ligands] (errores_sin_decidir)
SIN_DECIDIR = "Without a line for it in [ligands] the build does not go on"


def grupos_que_deciden(c, enlaces, grupos):
    """[(grupo, [sus ligandos sin línea en [ligands]])] de los grupos (grupos_sin_montar de enlaces) por los que el
    build pide decidir: no los que remove deja fuera enteros (grupo_quitado), ni una copia en lo que no se monta si sus
    ligandos tienen otra copia unida a lo que se monta (errores_sin_decidir). Con el mismo criterio el review deja su
    línea comentada (sistema_job.covalentes_esenciales)"""
    def toca(gr):  # unido a proteína que se monta
        claves = {r["clave"] for r in gr["ligandos"]}
        return any(e["ligando"]["clave"] in claves and e["otro"]["tipo"] == "proteina" and en_sistema(c, e["otro"])
                   for e in enlaces)
    tocan = {r["resn"] for gr in grupos if toca(gr) for r in gr["ligandos"]}
    res, dichos = [], set()
    for gr in grupos:
        sin = [n for n in dict.fromkeys(r["resn"] for r in gr["ligandos"]) if n not in c["ligands"] and n not in dichos]
        if not sin or grupo_quitado(c, gr) or (not toca(gr) and all(n in tocan for n in sin)):
            continue
        dichos.update(sin)
        res.append((gr, sin))
    return res


def errores_sin_decidir(c, lista):
    """Los grupos unidos covalentemente que el build no puede montar (grupos_sin_montar) sin línea en [ligands] (y que
    remove no deja fuera enteros: grupo_quitado): nadie ha decidido montarlo sin ellos. El review deja así (comentada)
    la línea de los esenciales, el foco o parte de la cadena (el retinal de 1F88, el cromóforo de la GFP de 1EMA, el N3
    de 6LU7), y el build no sigue hasta que se decida (antes se proponían = no y el build seguía sin ellos). Los
    demás los escribe el review (= no). Sin línea un ligando no entra (lo que se monta es lo mismo que con = no):
    escribirla no pide review --again.
    Una copia en lo que no se monta (unida a proteína que chains o remove dejan fuera) no cuenta si sus ligandos
    tienen otra copia unida a lo que se monta: esa es la que se decide (1F88 con chains = A y remove = A:977 paraba por
    el RET B:978 de la cadena B). Si ninguna copia toca lo que se monta sigue contando: chains no lo decide (el N3 de
    6LU7 con su péptido fuera)"""
    errores = []
    enlaces = enlaces_covalentes(lista)
    en_cadena = dentro_de_cadena(enlaces)
    for gr, sin in grupos_que_deciden(c, enlaces, grupos_sin_montar(enlaces)):
        e = gr["enlaces"][0]
        uno = len(sin) == 1
        ec = en_cadena.get(e["ligando"]["clave"])
        if ec:  # antes "bound to PHE A:64 ... PHE bonded by its C": el cromóforo de la GFP es parte de la cadena
            que = (f"{e['ligando']['resn']} {e['ligando']['clave']} is part of the chain (peptide bonds to "
                   f"{ec['C']['otro']['resn']} {ec['C']['otro']['clave']} and {ec['N']['otro']['resn']} "
                   f"{ec['N']['otro']['clave']}) and makep cannot build a residue of its own inside a chain")
        else:
            que = (f"{e['ligando']['resn']} {e['ligando']['clave']} is covalently bound to {texto_enlace(e)} and "
                   f"makep cannot build it ({e['otro']['resn']} bonded by its {e['atomo_otro']} needs a modified "
                   "residue)")
        errores.append(f"{que}, and [ligands] has no line for {', '.join(sin)}: nobody decided to build the system "
                       f"without {'it' if uno else 'them'}. "
                       + (SIN_DECIDIR if uno else SIN_DECIDIR.replace(" it ", " them ")) + ": "
                       + ", ".join(f"{n} = no" for n in sin) + f" build{'s' if uno else ''} the system without "
                       + ("it" if uno else "them") + (" (the chain capped where it is cut)" if ec else "")
                       + " (review.txt says why it may matter)")
    return errores


def atomo(res, nombre):
    return next((a for a in res["atomos"] if a["nombre"] == nombre), None)


def huecos(lista):
    """Cortes dentro de una cadena de proteína: [(clave antes, clave después, distancia C-N o None)]"""
    cortes = []
    prot = [r for r in lista if r["tipo"] == "proteina"]
    for r1, r2 in zip(prot, prot[1:]):
        if r1["cadena"] != r2["cadena"]:
            continue
        c, n = atomo(r1, "C"), atomo(r2, "N")
        d = distancia(c, n) if c and n else None
        if d is None or d > 2.0:
            cortes.append((r1["clave"], r2["clave"], d))
    return cortes


def grupos_de_cadenas(lista):
    """{cadena: grupo}: las cadenas que son copias de la misma proteína (>= 90 % del mismo residuo en los números que
    comparten, y que compartan al menos 10 o la mitad de la más corta) van al mismo grupo. Para comparar el estado de
    protonación entre copias: en 5TWA la cadena A (BHP2) y la D (un péptido de BAK-2) tienen residuos con los mismos
    números y no son la misma proteína"""
    seq = {}
    for r in lista:
        if r["tipo"] == "proteina":
            seq.setdefault(r["cadena"], {})[(r["resi"], r["icode"])] = BASE.get(r["resn"], r["resn"])
    grupo = {c: c for c in seq}

    def raiz(c):
        while grupo[c] != c:
            c = grupo[c]
        return c

    cadenas = list(seq)
    for i, a in enumerate(cadenas):
        for b in cadenas[i + 1:]:
            comunes = set(seq[a]) & set(seq[b])
            if len(comunes) < max(10, min(len(seq[a]), len(seq[b])) // 2):
                continue
            if sum(1 for k in comunes if seq[a][k] == seq[b][k]) >= 0.9 * len(comunes):
                grupo[raiz(b)] = raiz(a)
    return {c: raiz(c) for c in seq}


MIN_TRAMO_COPIA = 4  # residuos seguidos iguales para que un tramo cuente al emparejar copias con otra numeración


def _alinear_copias(sx, sy):
    """{número de x: número de y} si sx y sy (las secuencias de dos grupos de copias: [(resi, icode, número, base)])
    son la misma proteína, o None. Solo cuentan los tramos iguales de MIN_TRAMO_COPIA o más con la numeración seguida
    en las dos (en una cadena larga difflib encuentra muchos residuos sueltos iguales: en 1WCM se promediaban Glu de
    Rpb1 y de Rpb8), y una sustitución de uno a uno solo entre dos de esos tramos con la misma diferencia de numeración
    (dos huecos desplazados de la misma longitud emparejaban residuos distintos). Como en grupos_de_cadenas: al menos
    10 iguales o la mitad de la más corta, y >= 90 % iguales"""
    tramos = []  # [(tipo, [(i, j)], diferencia de numeración o None)]
    bx, by = [t[3] for t in sx], [t[3] for t in sy]
    for op, i1, i2, j1, j2 in difflib.SequenceMatcher(None, bx, by, autojunk=False).get_opcodes():
        pares = list(zip(range(i1, i2), range(j1, j2)))
        if op == "equal":
            for i, j in pares:
                dif = sy[j][0] - sx[i][0]
                if tramos and tramos[-1][0] == "equal" and tramos[-1][2] == dif:
                    tramos[-1][1].append((i, j))
                else:
                    tramos.append(("equal", [(i, j)], dif))
        elif op == "replace" and i2 - i1 == j2 - j1:
            difs = {sy[j][0] - sx[i][0] for i, j in pares}
            tramos.append(("replace", pares, difs.pop() if len(difs) == 1 else None))
        else:
            tramos.append((op, [], None))
    largo = [op == "equal" and len(pares) >= MIN_TRAMO_COPIA for op, pares, _ in tramos]
    mapa, iguales, distintos = {}, 0, 0
    for k, (op, pares, dif) in enumerate(tramos):
        if largo[k]:
            iguales += len(pares)
        elif (op == "replace" and dif is not None and 0 < k < len(tramos) - 1 and largo[k - 1] and largo[k + 1]
              and tramos[k - 1][2] == dif == tramos[k + 1][2]):
            distintos += len(pares)
        else:
            continue
        mapa.update((sx[i][2], sy[j][2]) for i, j in pares)
    if iguales < max(10, min(len(sx), len(sy)) // 2) or iguales < 0.9 * (iguales + distintos):
        return None
    return mapa


def copias_por_secuencia(lista, grupos=None):
    """{clave: (grupo, número)} de los residuos de proteína: el mismo par es el mismo residuo en las copias de la misma
    proteína. Las cadenas que junta grupos_de_cadenas (por sus números), con su número. Y los grupos de la misma
    proteína con otra numeración (un frame de una dinámica numera las cadenas seguidas: el dímero de Ndh, A 2-432 y B
    435-865, no eran copias y salía con estados distintos en A:79 y B:512), con el número del otro por el alineamiento
    de sus secuencias (_alinear_copias). La secuencia de un grupo es la unión de sus cadenas por número: un hueco en
    una no deja sin pareja a las demás. Lo que no se alinea conserva (su grupo, su número)"""
    grupos = grupos if grupos is not None else grupos_de_cadenas(lista)
    comun, por_grupo = {}, {}
    for r in lista:
        if r["tipo"] != "proteina":
            continue
        g, numero = grupos.get(r["cadena"], r["cadena"]), r["clave"].split(":", 1)[1]
        comun[r["clave"]] = (g, numero)
        por_grupo.setdefault(g, {}).setdefault(numero, (r["resi"], r["icode"], BASE.get(r["resn"], r["resn"])))
    secuencias = {g: sorted((v[0], v[1], n, v[2]) for n, v in pos.items()) for g, pos in por_grupo.items()}

    def cuatro(sec):
        return {tuple(t[3] for t in sec[i:i + 4]) for i in range(len(sec) - 3)}
    finales, destino = [], {}  # [(grupo, su secuencia, sus 4-meros)]; {grupo: (el de su proteína, mapa de números)}
    for x, sx in secuencias.items():
        kx = cuatro(sx)
        for y, sy, ky in finales:
            mapa = _alinear_copias(sx, sy) if kx & ky else None  # sin un tramo de 4 iguales no son la misma
            if mapa is not None:
                destino[x] = (y, mapa)
                break
        else:
            finales.append((x, sx, kx))
    for clave, (g, numero) in list(comun.items()):
        if g in destino and numero in destino[g][1]:
            comun[clave] = (destino[g][0], destino[g][1][numero])
    return comun


def faltan_pesados(res):
    """Átomos pesados que faltan en un aminoácido (sin contar OXT)"""
    base = BASE.get(res["resn"], res["resn"])
    if base not in CADENA:
        return []
    nombres = {a["nombre"] for a in res["atomos"]}
    if res["resn"] == "MSE":
        nombres = {"SD" if n == "SE" else n for n in nombres}
    esperados = ["N", "CA", "C", "O"] + CADENA[base].split()
    return [n for n in esperados if n not in nombres]


# Å: dos SG a esto o menos son un disulfuro. <=, como el corte de coordinación
SS_CORTE = 2.5


def disulfuros(lista, corte=SS_CORTE):
    """Pares de CYS con SG-SG <= corte Å: [(clave1, clave2, d)]"""
    sg = [(r, atomo(r, "SG")) for r in lista if BASE.get(r["resn"], r["resn"]) == "CYS"]
    sg = [(r, a) for r, a in sg if a]
    pares = []
    for i, (r1, a1) in enumerate(sg):
        for r2, a2 in sg[i + 1:]:
            d = distancia(a1, a2)
            if d <= corte:
                pares.append((r1["clave"], r2["clave"], d))
    return pares


SS_DECLARADO = 3.0   # Å: un disulfuro que dice la cabecera o las otras copias se propone con los SG hasta aquí
ENLACE_LEJOS = 4.0   # Å: los dos átomos de una línea de [bonds] más lejos en el PDB no están enlazados


def consejo_disulfuro_lejos(d):
    """Qué hacer con un disulfuro de la cabecera, de UniProt o de las otras copias que no se propone por estar a d Å:
    añadirlo a [bonds] si el build lo acepta (ENLACE_LEJOS, comprobar_contra_pdb), y si no, que en esta estructura no
    es un disulfuro. Antes se aconsejaba [bonds] a cualquier distancia, y a más de 4 Å el build no lo dejaba montar"""
    if d <= ENLACE_LEJOS:
        return "Add it to [bonds] to build it"
    return (f"At more than {ENLACE_LEJOS:g} Å the two SG are not bonded in this structure, and the build does not "
            "accept it in [bonds]: look at the model, or use another structure")


def un_disulfuro_por_cys(ss):
    """Cada Cys en un solo disulfuro, el más corto: con tres Cys a menos de 2,5 Å (H:42, H:58 y H:259 de 1H8D, y su
    SSBOND con los tres pares) el review proponía dos para la misma y system.conf no se podía leer (una clave repetida
    en [bonds]). -> (los que quedan, en el orden de ss; [(a, b, d, (a2, b2, d2) el que se queda)] los que no)"""
    usados, quedan, fuera = {}, set(), []
    for x in sorted(ss, key=lambda x: (x[2], x[0], x[1])):
        a, b, d = x
        if a in usados or b in usados:
            fuera.append((a, b, d, usados.get(a) or usados.get(b)))
            continue
        usados[a] = usados[b] = x
        quedan.add(x)
    return [x for x in ss if x in quedan], fuera


def disulfuros_declarados(lista, ss, declarados, grupos):
    """Los disulfuros por distancia (ss) más los que dice la cabecera (SSBOND / _struct_conn: declarados, sin los de
    una copia por simetría del cristal) y los de las otras copias de la misma proteína (grupos: grupos_de_cadenas), si
    sus SG están a <= SS_DECLARADO Å (1GK8 E:449-E:459 a 2,58 Å: libre en E con el corte de 2,5 y CYX en A, C, G).
    Y los de UniProt (declarados con "origen": "uniprot", fuente._disulfuros_uniprot). -> (ss ampliado y en el orden
    del fichero, {(a, b): "header" / "uniprot" / "copies"} de los añadidos, [(a, b, d, de dónde)] los que están más
    lejos, [(a, b)] los de una copia por simetría)"""
    sg = {}
    for r in lista:
        if r["tipo"] == "proteina" and BASE.get(r["resn"], r["resn"]) == "CYS" and atomo(r, "SG"):
            sg[r["clave"]] = atomo(r, "SG")
    vistos = {frozenset((a, b)) for a, b, _ in ss}
    nuevos, origen, lejos = [], {}, []

    def probar(a, b, como):
        par = frozenset((a, b))
        if a == b or par in vistos or a not in sg or b not in sg:
            return
        vistos.add(par)
        d = distancia(sg[a], sg[b])
        if d <= SS_DECLARADO:
            nuevos.append((a, b, d))
            origen[(a, b)] = como
        else:
            lejos.append((a, b, d, como))
    simetria = []
    for x in declarados:
        if not x.get("simetria"):
            probar(x["a"], x["b"], x.get("origen", "header"))  # "uniprot": los de UniProt (fuente)
        elif x["a"] in sg and x["b"] in sg:
            # con una copia por simetría: puede estar en el fichero (--transplant oligomer=<esta entrada>, 1GK8:1: el
            # A:247 - A:247 de la cabecera es ahora A:247 - B:247, a 2,57 Å)
            ca, cb = x["a"].split(":")[0], x["b"].split(":")[0]
            otra = next((k for k in sg if k.split(":")[0] != ca and k[len(k.split(":")[0]):] == x["b"][len(cb):]
                         and distancia(sg[x["a"]], sg[k]) <= SS_DECLARADO), None)
            if otra:
                probar(x["a"], otra, "header")
            else:
                simetria.append((x["a"], x["b"]))
    for a, b, _ in list(ss) + list(nuevos):  # uno dentro de una cadena, en las demás copias de la misma proteína
        ca, cb = a.split(":")[0], b.split(":")[0]
        if ca == cb and ca in grupos:
            for c in [c for c in grupos if grupos[c] == grupos[ca] and c != ca]:
                probar(c + a[len(ca):], c + b[len(cb):], "copies")
    orden = {k: i for i, k in enumerate(sg)}
    todos = sorted(list(ss) + nuevos, key=lambda x: (orden[x[0]], orden[x[1]]))
    return todos, origen, lejos, simetria


# Aguas del cristal enterradas (crystal_waters = buried): las que tienen como mucho esta parte de su superficie
# accesible al disolvente con la proteína, los ligandos y los iones que se montan (Shrake-Rupley, sonda de 1,4 Å; las
# otras aguas no tapan). Con 5 %: 14 de 167 en 1CA2, 9 de 90 en 4DST, 38 de 269 en 2REG
ENTERRADA = 0.05
RADIO_VDW = {"C": 1.7, "N": 1.55, "O": 1.52, "S": 1.8, "P": 1.8, "H": 1.1}
SONDA = 1.4
CHOQUE_AGUA = 2.4   # Å: un agua de ocupación parcial a menos de esto de un átomo pesado choca con el altloc elegido


def _puntos_esfera(n=96):
    """n puntos repartidos por una esfera de radio 1 (espiral de Fibonacci)"""
    inc, pts = math.pi * (3 - math.sqrt(5)), []
    for k in range(n):
        y = 1 - 2 * (k + 0.5) / n
        r = math.sqrt(1 - y * y)
        pts.append((math.cos(inc * k) * r, y, math.sin(inc * k) * r))
    return pts


def aguas_enterradas(aguas, entorno, corte=ENTERRADA):
    """{clave: parte de su superficie accesible} de las aguas (residuos de tipo agua) que tienen como mucho `corte` de
    su superficie accesible al disolvente con los residuos de entorno (proteína, ligandos, iones que se montan)"""
    celdas = Rejilla(6.0, piso=True)
    for r in entorno:
        for a in r["atomos"]:
            if a.get("elemento") in ("H", "D"):
                continue
            p = (a["x"], a["y"], a["z"])
            rad = RADIO_VDW.get((a.get("elemento") or "C").upper(), 1.8) + SONDA
            celdas.meter(p, (p, rad * rad))
    pts, res = _puntos_esfera(), {}
    radio = RADIO_VDW["O"] + SONDA
    for r in aguas:
        o = next((a for a in r["atomos"] if a.get("elemento") == "O"), None)
        if o is None:
            continue
        c = (o["x"], o["y"], o["z"])
        # Solo los que pueden tapar algún punto de la esfera (a menos de radio + el suyo del centro): lo mismo, más
        # deprisa (en un cristal grande era lo más lento del review después de PROPKA)
        cerca = [(p, r2) for p, r2 in celdas.cerca(c)
                 if (c[0] - p[0]) ** 2 + (c[1] - p[1]) ** 2 + (c[2] - p[2]) ** 2 < (radio + math.sqrt(r2) + 0.01) ** 2]
        libres = 0
        for u in pts:
            q = (c[0] + u[0] * radio, c[1] + u[1] * radio, c[2] + u[2] * radio)
            if not any((q[0] - p[0]) ** 2 + (q[1] - p[1]) ** 2 + (q[2] - p[2]) ** 2 < r2 for p, r2 in cerca):
                libres += 1
        if libres / len(pts) <= corte:
            res[r["clave"]] = libres / len(pts)
    return res


CHOQUE_AGUAS = 2.2  # Å: dos aguas más cerca son dos sitios de la misma (un puente de H entre aguas son 2,7-2,9)


def aguas_que_chocan(aguas, entorno):
    """Las aguas de ocupación parcial a menos de CHOQUE_AGUA Å de un átomo pesado de entorno (de otro altloc que el
    elegido: 1A6M, 4INS), y de dos aguas a menos de CHOQUE_AGUAS, alguna de ocupación parcial, la de menos ocupación
    (son dos sitios de la misma: 3LZT A:2002 y A:2339, a 0,78 Å, entraban las dos con buried; 4INS tiene 69 pares con
    all). Esas no se montan. entorno: lo que se monta (sistema_job.aguas_que_monta, con en_sistema): un residuo en
    remove no está en el sitio del agua y no la echa"""
    res = set()
    pesados =[(a["x"], a["y"], a["z"]) for r in entorno for a in r["atomos"] if a.get("elemento") not in ("H", "D")]

    def occ(a):
        return a.get("occ") if a.get("occ") is not None else 1.0
    oxigenos = []
    for r in aguas:
        o = next((a for a in r["atomos"] if a.get("elemento") == "O"), None)
        if o is None:
            continue
        oxigenos.append((r, o))
        if occ(o) >= 1.0:
            continue
        if any((o["x"] - p[0]) ** 2 + (o["y"] - p[1]) ** 2 + (o["z"] - p[2]) ** 2 < CHOQUE_AGUA ** 2 for p in pesados):
            res.add(r["clave"])
    # entre aguas: de más a menos ocupación (y en el orden del fichero), cada una fuera si choca con una que se queda
    celdas = Rejilla(CHOQUE_AGUAS)  # va metiendo las que se quedan mientras busca
    for i, (r, o) in sorted(enumerate(oxigenos), key=lambda x: (-occ(x[1][1]), x[0])):
        if r["clave"] in res:
            continue
        cerca = celdas.cerca(xyz(o))
        if occ(o) < 1.0 and any(distancia(o, b) < CHOQUE_AGUAS for b in cerca):
            res.add(r["clave"])
            continue
        celdas.meter(xyz(o), o)
    return res


def cercanos(lista, centro, corte, tipos=("proteina",)):
    """Residuos (de esos tipos) con algún átomo pesado a menos de `corte` Å de algún átomo pesado de `centro`"""
    pesados = [a for a in centro["atomos"] if a["elemento"] != "H"] or centro["atomos"]
    suya = esfera(pesados)
    res = []
    for r in lista:
        if r is centro or r["tipo"] not in tipos or not r["atomos"]:
            continue
        if lejanas(suya, esfera(r["atomos"]), corte):
            continue
        if any(distancia(a, b) < corte for a in r["atomos"] if a["elemento"] != "H" for b in pesados):
            res.append(r)
    return res


def es_salida_tleap(ruta):
    """¿Es un PDB escrito por tleap (savepdb: aguas WAT y sin cadenas) y no una estructura de partida? Con name igual
    al nombre del PDB, el build de antes escribía <name>.pdb encima del PDB de partida de 01_build"""
    if es_cif(ruta):
        return False
    try:
        with open(ruta, errors="replace") as f:
            for linea in f:
                if linea.startswith(("ATOM", "HETATM")) and linea[17:20] == "WAT" and not linea[21].strip():
                    return True
    except OSError:
        pass
    return False


def faltan_465(ruta):
    """Residuos que el PDB dice que faltan (REMARK 465; en mmCIF, _pdbx_unobs_or_zero_occ_residues), en el orden del
    fichero (el de la secuencia): {cadena: [(resn, resi, código de inserción)]}. Con el código: la cadena ligera de la
    trombina (1DWC) empieza por 1H-1D sin modelo, y sin él eran cinco '1' detrás del 1 del modelo"""
    faltan = {}
    if es_cif(ruta):
        for f in _cif_bucle(ruta, "_pdbx_unobs_or_zero_occ_residues."):
            if f.get("occupancy_flag", "1") == "1" and f.get("polymer_flag", "Y") == "Y":
                ic = f.get("PDB_ins_code") or f.get("pdb_ins_code") or ""
                try:
                    faltan.setdefault(f.get("auth_asym_id") or f.get("label_asym_id"), []).append(
                        (f.get("auth_comp_id") or f.get("label_comp_id"), int(f.get("auth_seq_id") or f.get("label_seq_id")),
                         "" if ic in ("?", ".") else ic.strip()))
                except (TypeError, ValueError):
                    pass
        return _sin_repetidos(faltan)
    try:
        with open(ruta, errors="replace") as f:
            for linea in f:
                m = re.match(r"REMARK 465\s+(?:\d+\s+)?([A-Z0-9]{1,3})\s+(\S)\s+(-?\d+)([A-Za-z]?)(?:\s|$)", linea)
                if m and m.group(1) != "RES":
                    faltan.setdefault(m.group(2), []).append((m.group(1), int(m.group(3)), m.group(4)))
    except OSError:
        pass
    return _sin_repetidos(faltan)


def _sin_repetidos(faltan):
    """Cada residuo una vez, en su orden: en una estructura de RMN se dicen una vez por modelo (2K21: 90 en vez de 9)"""
    res = {}
    for cadena, lista in faltan.items():
        vistos = set()
        res[cadena] = [x for x in lista if not (x in vistos or vistos.add(x))]
    return res


# Opciones de [general] que se pueden dar también con flags (makep system review/build --water tip3p ...)
GENERALES = ["name", "model", "force_field", "water", "gaff", "box", "buffer", "cation", "anion", "salt", "chains",
             "remove", "caps", "crystal_waters", "metal_waters", "crystal_ions", "mse_to_met", "hmr", "membrane"]


def leer_membrana(valor):
    """membrane de system.conf -> None (no) o (lípidos, proporciones): 'POPC' -> (['POPC'], ['1']), 'POPC:CHL1 3:1'
    -> (['POPC', 'CHL1'], ['3', '1']). ValueError si no se entiende"""
    partes = (valor or "no").split()
    if not partes or partes[0].lower() == "no":
        return None
    lipidos = partes[0].split(":")
    proporcion = partes[1].split(":") if len(partes) > 1 else ["1"] * len(lipidos)
    # (con '-': algunos PIPs de Lipid_ext, POPI45-)
    if len(partes) > 2 or len(proporcion) != len(lipidos) or not all(re.fullmatch(r"[A-Za-z0-9-]+", x) for x in lipidos) \
            or not all(re.fullmatch(r"\d+(\.\d+)?", x) and float(x) > 0 for x in proporcion):
        raise ValueError(f"membrane = {valor}: no, a lipid (POPC) or lipids and their ratio (POPC:CHL1 3:1)")
    return lipidos, proporcion


# Los lípidos aniónicos por su cabeza (los nombres de Lipid21 y Lipid_ext: POPS, POPG, POPA, POPI y sus PIPs POPI45-,
# las cardiolipinas): con ellos, K+ suele ser más realista que el Na+ de makep (se une menos a las cabezas), y el build
# lo avisa (un aviso, no K+ por defecto)
RE_LIPIDO_ANIONICO = re.compile(r"(P[SGAI]\d*-?|CL\w*|\w*CL)$")


def lipidos_anionicos(lipidos):
    """Los lípidos aniónicos de una lista de nombres de membrane (POPS, POPG, POPA, POPI45-, cardiolipinas)"""
    return [x for x in lipidos if RE_LIPIDO_ANIONICO.search(x.upper()) and x.upper() not in ("CHL1",)]


# Los lípidos que sabe empaquetar packmol-memgen (AmberTools) están en su memgen.parm: primero los de Lipid21, luego
# los de SIRAH (grano grueso: no valen aquí) y, desde "#EXTENDED LIPIDS", los de Lipid_ext, la extensión beta de sus
# autores que va con él (leaprc.lipid_ext: cardiolipinas, PI y PIPs, lisolípidos, ergosterol y otros esteroles)
FF_LIPIDOS = {"lipid21": "Lipid21", "lipid_ext": "Lipid_ext", "sirah": "SIRAH (coarse-grained)"}
_DATOS_MEMGEN = "packmol_memgen/data"


def datos_memgen():
    """La carpeta data/ de packmol_memgen (memgen.parm, leaprc.lipid_ext...) del Amber del PATH, o None (en el portal
    no hay Amber). Donde la dejan AmberTools de conda y Amber compilado ($AMBERHOME/lib o miniconda/lib) y, si no, la
    que dice el Python de packmol-memgen (su #!)"""
    raices = [os.environ.get("AMBERHOME")] + [os.path.dirname(os.path.dirname(os.path.realpath(p)))
                                              for p in (shutil.which("packmol-memgen"), shutil.which("tleap")) if p]
    for r in [x for x in raices if x]:
        for patron in ("lib/python*/site-packages", "miniconda/lib/python*/site-packages", "lib/python*/dist-packages"):
            for d in sorted(glob.glob(os.path.join(r, patron, _DATOS_MEMGEN)), reverse=True):
                if os.path.exists(os.path.join(d, "memgen.parm")):
                    return d
    programa = shutil.which("packmol-memgen")
    try:
        with open(programa or "", errors="replace") as f:
            primera = f.readline()
        python = primera[2:].split()[0] if primera.startswith("#!") and "python" in primera else None
        r = subprocess.run([python, "-c", "import os, packmol_memgen; print(os.path.dirname(packmol_memgen.__file__))"],
                           capture_output=True, text=True, timeout=120) if python else None
    except (OSError, IndexError, subprocess.SubprocessError):
        r = None
    d = os.path.join(r.stdout.strip(), "data") if r and r.returncode == 0 and r.stdout.strip() else None
    return d if d and os.path.exists(os.path.join(d, "memgen.parm")) else None


def catalogo_lipidos(carpeta=None):
    """{lípido: {"ff": "lipid21" / "sirah" / "lipid_ext", "carga": n, "nombre": nombre}} de memgen.parm de
    packmol-memgen (carpeta: datos_memgen()), o None si no se encuentra"""
    carpeta = carpeta or datos_memgen()
    if not carpeta:
        return None
    ff, res = "lipid21", {}
    try:
        with open(os.path.join(carpeta, "memgen.parm"), errors="replace") as f:
            for linea in f:
                if linea.startswith("#"):
                    if linea.startswith("#SIRAH"):
                        ff = "sirah"
                    elif linea.startswith("#EXTENDED LIPIDS"):
                        ff = "lipid_ext"
                    continue
                p = linea.split()
                if len(p) >= 13:
                    res[p[0]] = {"ff": ff, "carga": int(p[6]) if re.fullmatch(r"-?\d+", p[6]) else None,
                                 "nombre": " ".join(p[12:])}
    except OSError:
        return None
    return res


# ------------------------------------------------------------------------------------------------ system.conf
def _seccion_nueva(nombre):
    """Nombre de sección de antes -> el de ahora: 'estado N1H: parametros' -> 'state N1H: parameters'"""
    m = re.fullmatch(r"(?:estado|state)\s+([^:\s]+)\s*(?::\s*(\S+))?", nombre.strip())
    if m:
        sub = m.group(2)
        return f"state {m.group(1)}" + (f": {ANTIGUOS['secciones'].get(sub, sub)}" if sub else "")
    return ANTIGUOS["secciones"].get(nombre.strip(), nombre.strip())


def _valor_nuevo(clave, valor):
    """Valores de antes de las opciones de [general] (si, todas, octaedro...) -> los de ahora"""
    if clave in VALIDOS or clave in ("chains", "crystal_waters"):
        return ANTIGUOS["valores"].get(valor, valor)
    return valor


def cambiar_general(ruta, cambios):
    """Cambia (o añade) claves de [general] en system.conf sin tocar lo demás (comentarios incluidos). Una clave
    con el nombre de antes (agua = opc) se reescribe con el de ahora (water = tip3p)"""
    with open(ruta) as f:
        lineas = f.read().split("\n")
    seccion, fin_general, hechos = None, None, set()
    for i, linea in enumerate(lineas):
        m = re.match(r"\s*\[(.+)\]", linea)
        if m:
            if seccion == "general" and fin_general is None:
                fin_general = i
            seccion = m.group(1).strip()
            continue
        m = re.match(r"(\s*)([A-Za-z_]+)(\s*=\s*)([^#]*?)(\s*)(#.*)?$", linea)
        clave = ANTIGUOS["claves"].get(m.group(2), m.group(2)) if m else None
        if seccion == "general" and m and clave in cambios:
            valor = str(cambios[clave])
            nueva = f"{m.group(1)}{clave}{m.group(3)}{valor}"
            if m.group(6):
                nueva = nueva.ljust(34) + m.group(6)
            lineas[i] = nueva
            hechos.add(clave)
    if seccion == "general" and fin_general is None:
        fin_general = len(lineas)
    faltan = [f"{k} = {v}" for k, v in cambios.items() if k not in hechos]
    if faltan:
        if fin_general is None:
            raise ValueError("there is no [general] section")
        while fin_general > 0 and not lineas[fin_general - 1].strip():
            fin_general -= 1
        lineas[fin_general:fin_general] = faltan
    escribir_atomico(ruta, "\n".join(lineas))


class ConfMal(configparser.Error):
    """Un system.conf que no se puede leer (una clave o una sección repetida, una línea que no es 'clave = valor'):
    el mensaje dice el fichero, la línea y qué hacer. Es un configparser.Error, así que lo recoge lo que ya recogía
    esos; si no lo recoge nadie, sale como 'ERROR: ...' sin la traza de Python (_gancho). Antes una clave repetida
    tumbaba makep system, verify, status y min con un DuplicateOptionError"""


def _gancho(tipo, valor, traza, _antes=sys.excepthook):
    if issubclass(tipo, (ConfMal, NombreMal)):
        sys.stderr.write(f"ERROR: {valor}\n")
        return
    _antes(tipo, valor, traza)


sys.excepthook = _gancho


def _linea_clave(lineas, seccion, clave, hasta):
    """La primera línea (desde 1) de clave en [seccion] antes de la línea hasta, o None"""
    actual = None
    for n, linea in enumerate(lineas[:hasta - 1], 1):
        m = re.match(r"\s*\[([^\]]+)\]", linea)
        if m:
            actual = m.group(1).strip()
        elif actual == seccion and re.match(rf"\s*{re.escape(clave)}\s*=", linea):
            return n
    return None


def error_conf(e, texto, nombre):
    """El ConfMal de un error de configparser al leer texto (el fichero nombre)"""
    lineas = texto.splitlines()
    if isinstance(e, configparser.DuplicateOptionError):
        antes = _linea_clave(lineas, e.section, e.option, e.lineno)
        return ConfMal(f"{nombre}, line {e.lineno}: {e.option} is already in [{e.section}]"
                       + (f" (line {antes})" if antes else "") + ". Leave only one of the two lines")
    if isinstance(e, configparser.DuplicateSectionError):
        antes = next((n for n, l in enumerate(lineas[:(e.lineno or 1) - 1], 1)
                      if re.match(rf"\s*\[\s*{re.escape(e.section)}\s*\]", l)), None)
        return ConfMal(f"{nombre}, line {e.lineno}: [{e.section}] is already"
                       + (f" at line {antes}" if antes else " in the file") + ". Put all its lines under one header")
    if isinstance(e, configparser.MissingSectionHeaderError):
        return ConfMal(f"{nombre}, line {e.lineno} comes before any [section]: {e.line.strip()}")
    if isinstance(e, configparser.ParsingError):
        n = e.errors[0][0]  # (número, repr de la línea)
        mas = len(e.errors) - 1
        return ConfMal(f"{nombre}, line {n} is not 'key = value': {lineas[n - 1].strip() if n <= len(lineas) else ''}"
                       + (f" ({mas} more lines like it)" if mas else ""))
    return ConfMal(f"{nombre}: {e}")


def nuevo_parser():
    p = configparser.ConfigParser(delimiters=("=",), comment_prefixes=("#",), inline_comment_prefixes=("#",),
                                  interpolation=None)
    p.optionxform = str  # A:45 y FAD tal cual (no en minúsculas)
    return p


_RE_SIN_CADENA = re.compile(r"(?<![A-Za-z0-9_])_:(-?\d+|[NC]\b)")


def _con_letra(texto, mapa):
    """'_:151' -> 'A:151' con la letra que leer_pdb le da ahora a la cadena sin letra (mapa de letras_sin_cadena)"""
    def letra(m):
        v = m.group(1)
        return f"{mapa.get(int(v), mapa['primera']) if v not in ('N', 'C') else mapa['primera']}:{v}"
    return _RE_SIN_CADENA.sub(letra, texto)


def leer_conf(ruta=None):
    """system.conf (o el sistema.conf de antes) ya con los nombres de ahora: secciones, claves y valores. Las claves
    '_:151' de un PDB sin letras de cadena (las de antes) con la letra que tiene ahora (_sin_cadena)"""
    original = nuevo_parser()
    with open(ruta or ruta_conf()) as f:
        texto = f.read()
    if _RE_SIN_CADENA.search(texto) or re.search(r"(?m)^chains\s*=.*(?<![A-Za-z0-9])_(?![A-Za-z0-9])", texto):
        pdb = re.search(r"(?m)^pdb\s*=\s*(\S+)", texto)
        try:
            mapa = letras_sin_cadena(leer_pdb(os.path.join(os.path.dirname(ruta or ruta_conf()), pdb.group(1))))
        except (AttributeError, OSError, NombreMal):  # lo dice quien lea la estructura
            mapa = {}
        if mapa:
            texto = _con_letra(texto, mapa)
            texto = re.sub(r"(?m)^(chains\s*=.*?)(?<![A-Za-z0-9])_(?![A-Za-z0-9])", lambda m: m.group(1)
                           + ", ".join(sorted({v for k, v in mapa.items() if k != "primera"})), texto)
    try:
        original.read_string(texto)
    except configparser.Error as e:
        raise error_conf(e, texto, os.path.basename(ruta or ruta_conf())) from None
    p = nuevo_parser()
    for seccion in original.sections():
        nueva = _seccion_nueva(seccion)
        if not p.has_section(nueva):
            p.add_section(nueva)
        general = nueva == "general" or re.fullmatch(r"state \S+", nueva)
        for clave, valor in original.items(seccion):
            if general:
                clave = ANTIGUOS["claves"].get(clave, clave)
                valor = _valor_nuevo(clave, valor)
            elif nueva.split(": ")[-1] == "ligands":
                valor = ANTIGUOS["valores"].get(valor, valor)
            elif nueva.split(": ")[-1] == "parameters":
                valor = " ".join("missing" if v == "falta" else v for v in valor.split())
            p.set(nueva, clave, valor)
    return p


def huella_conf(ruta=None):
    """Lo que dice system.conf, sin sus comentarios ni el orden (makep system review --again mira además que el fichero
    sea byte a byte el que leyó, _escribir_again): 16 cifras del sha256 de sus secciones y claves tal como
    las lee leer_conf (los nombres de antes ya traducidos). La llevan los jobs de build y params (--conf-hash): si al
    empezar no es la misma, system.conf cambió después de enviarlos (y el portal no comprobó lo que harían)"""
    p = leer_conf(ruta)
    datos = {s: sorted(p.items(s, raw=True)) for s in p.sections()}
    return hashlib.sha256(json.dumps(datos, sort_keys=True).encode()).hexdigest()[:16]


def estados(p):
    """Nombres de los estados ([state X]) en orden"""
    return [m.group(1) for m in (re.fullmatch(r"state\s+([^:\s]+)", s) for s in p.sections()) if m]


def errores_secciones(p):
    """Secciones que no se leerían: [state X: mutations] sin su [state X] (el estado no existe y el build montaba los
    demás sin decir nada) o nombres que no son de system.conf ([mutation], [state X: mutation]...)"""
    errores, hay = [], set(estados(p))
    for s in p.sections():
        m = re.fullmatch(r"state\s+([^:\s]+)\s*:\s*(\S+)", s)
        if m and m.group(2) not in SECCIONES_LISTA:
            errores.append(f"[{s}]: {m.group(2)} is not a section ({', '.join(SECCIONES_LISTA)})")
        elif m and m.group(1) not in hay:
            errores.append(f"[{s}] without [state {m.group(1)}]: add a [state {m.group(1)}] section (it can be empty), "
                           f"or it is not built")
        elif not m and s != "general" and s not in SECCIONES_LISTA + SECCIONES_APARTE \
                and not re.fullmatch(r"state\s+[^:\s]+", s):
            errores.append(f"[{s}] is not a section of {FICHERO_CONF} (general, {', '.join(SECCIONES_LISTA)}, "
                           "state X, state X: <section>)")
    return errores


def conf_estado(p, estado=None):
    """
    La configuración efectiva de un estado (o la base): {"general": {...}, "ligands": {...}, "parameters": {...},
    "protonation": {...}, "bonds": {...}}. Lo del estado pisa lo común
    """
    c = {"general": dict(DEFECTOS)}
    c["general"].update(dict(p.items("general")) if p.has_section("general") else {})
    for s in SECCIONES_LISTA:
        c[s] = dict(p.items(s)) if p.has_section(s) else {}
    if estado:
        if not p.has_section(f"state {estado}"):
            raise ValueError(f"there is no [state {estado}] in {FICHERO_CONF} "
                             f"(there are: {', '.join(estados(p)) or 'none'})")
        c["general"].update(dict(p.items(f"state {estado}")))
        base_mut = dict(c["mutations"])
        propias = {}
        for s in SECCIONES_LISTA:
            sec = f"state {estado}: {s}"
            if p.has_section(sec):
                propias[s] = dict(p.items(sec))
                c[s].update(propias[s])
        # una mutación del estado manda sobre el estado de protonación de la base para ese residuo (era el del residuo
        # de antes): sin esto, H396P no se podía escribir como estado con la His en el [protonation] de la base
        for clave, valor in (propias.get("mutations") or {}).items():
            if valor != base_mut.get(clave) and clave not in (propias.get("protonation") or {}):
                c["protonation"].pop(clave, None)
    return c


def catorce_aplica(sistema):
    """True si mcpb_14 cambia algo en el build de system.json: un sitio de MCPB.py con 1-4 entre sus átomos (catorce
    con pares) o, en un build de antes de mcpb_14 (sin catorce), con varios metales (un cluster, o más de un residuo
    con metal en el sitio)"""
    for st in (sistema or {}).get("metales") or []:
        if not isinstance(st, dict):
            continue
        if "catorce" in st:
            if (st.get("catorce") or {}).get("pares"):
                return True
        elif len(st.get("metales") or []) > 1 or any(str(x).split()[0] in CLUSTERS for x in st.get("metales") or []):
            return True
    return False


def parametros_sin_uso(resn, *confs):
    """¿Es la línea de [parameters] de un ligando que ninguna de esas configuraciones monta ([ligands] X = no)? El build
    no la lee: que esté o no, o lo que diga, no cambia nada. Un aminoácido modificado no cuenta (sus parámetros se
    cargan sin [ligands])"""
    return resn not in MODIFICADOS and all((c.get("ligands") or {}).get(resn) == "no" for c in confs)


def cambios_conf(antes, ahora, sistema=None):
    """
    Lo que ha cambiado en la configuración efectiva de un estado desde su build: ['water: opc -> tip3p',
    '[mutations] A:12 = GLY', ...]. antes = la que leyó el build (system.json "conf_leida") o, en uno de antes,
    "configuracion", que lleva lo que el build puso: los ficheros de los parámetros que hace makep (bcc/resp ->
    parameters/RES/...) y las protonaciones de los sitios de MCPB.py. Antes se comparaba el sha256 de system.conf
    entero, y al añadir un estado todos los demás salían cambiados. No cuentan las opciones que solo lee el review,
    ni una opción nueva de makep que el build no apuntaba si tiene su valor por defecto (o el de antes,
    DEFECTOS_ANTES), ni mcpb_14 en un build sin sitios con varios metales (sistema = su system.json: catorce_aplica),
    ni ligand_order sin un enlace de [bonds] que no sea un disulfuro (sin ligando unido, el orden es el mismo), ni los
    [parameters] de un ligando que no se monta (parametros_sin_uso)
    """
    res = []
    ga, gb = antes.get("general") or {}, ahora.get("general") or {}
    for k, v in gb.items():
        previo = ga.get(k, DEFECTOS_ANTES.get(k, DEFECTOS.get(k)))
        # (ni las que no son del build: SOLO_MIN, que makep min lee del system.conf de ahora)
        if k not in SOLO_REVIEW and k not in SOLO_MIN and previo != v:
            if k == "mcpb_14" and sistema is not None and not catorce_aplica(sistema):
                continue
            if k == "ligand_order" and not any(not (a.endswith("@SG") and b.endswith("@SG"))
                                               for c in (antes, ahora) for a, b in (c.get("bonds") or {}).items()):
                continue
            res.append(f"{k}: {previo} -> {v}")
    for s in SECCIONES_LISTA:
        a, b = antes.get(s) or {}, ahora.get(s) or {}
        for k in list(b) + [x for x in a if x not in b]:
            va, vb = a.get(k), b.get(k)
            if va == vb:
                continue
            if s == "parameters" and va and metodo_parametros(vb) and f"parameters/{k}/" in va.replace(os.sep, "/"):
                continue  # los que hace makep: el build de antes apuntaba sus ficheros
            if s == "parameters" and parametros_sin_uso(k, antes, ahora):
                continue  # un review de antes escribía SO4 = missing con SO4 = no, y el de ahora la deja comentada
            if s == "protonation" and vb is None and "conf_leida" not in antes:
                continue  # el estado de un residuo de un sitio de MCPB.py, puesto por el build de antes
            res.append(f"[{s}] {k} = {vb}" if vb is not None else f"[{s}] {k} removed")
    return res


def flips_alternativa(alt):
    """El [state X: flips] que el review escribió para una alternativa del fork (review.json "alternativas"): {clave:
    yes / no}. La lista de los que van con yes de un review de antes del 15/11/2026 la pasa a esto utils.migrar"""
    return dict((alt or {}).get("flips") or {})


def propuesta_estado(revision, estado=None):
    """La propuesta del review para un estado (review.json "propuesta", la de la base): la de un estado del fork
    ("alternativas": el otro estado de un dudoso de cerca del foco) lleva además su protonación, que también la propuso
    el review. Antes esas líneas contaban como puestas a mano: la protonación sobre el modelo no las comprobaba y
    makep system diff se las atribuía al usuario (la cruzaína, estudio de usuarios del 04/11/2026). None sin
    propuesta"""
    propuesta = (revision or {}).get("propuesta")
    if not propuesta:
        return None
    alt = next((a for a in revision.get("alternativas") or [] if a.get("estado") == estado), None) if estado else None
    if not alt:
        return propuesta
    res = dict(propuesta)
    res["protonation"] = dict(propuesta.get("protonation") or {}, **(alt.get("protonacion") or {}))
    # y su [state X: flips] (el O del H de su ASH/GLH, o el "no" de uno que la base gira): también es del review
    if flips_alternativa(alt):
        res["flips"] = dict(propuesta.get("flips") or {}, **flips_alternativa(alt))
    return res


def protonacion_a_mano(revision, estado, leida):
    """Los residuos cuyo estado de protonación puso el usuario (lo que la configuración leída de ese estado cambia en
    [protonation] de la propuesta del review para él, propuesta_estado); sin propuesta, todos los de [protonation]"""
    prop = propuesta_estado(revision, estado)
    if not prop:
        return set(leida["protonation"])
    return {d["clave"] for d in decisiones(prop, leida) if d["seccion"] == "protonation"}


def decisiones(propuesta, leida):
    """Lo que el system.conf con el que se montó cambia de la propuesta del review (review.json "propuesta"): [{"seccion":
    "general" / "protonation"..., "clave", "propuesta", "montado"}] (None: no estaba). Sin propuesta (un review de
    antes), None. Para system.json y methods.txt (los estados puestos a mano). En [parameters], de un ligando que no se
    monta no cuenta una línea de la propuesta que ya no está (la comentó --again, también la de unos ficheros que
    encontró el review: la decisión es su [ligands]) ni una marca del review (missing, bcc, resp o mcpb) que no está en
    la propuesta (la escribía un review de antes). Unos ficheros o una carga que escribió el usuario sí"""
    if not propuesta:
        return None
    res = []
    ga, gb = propuesta.get("general") or {}, leida.get("general") or {}
    for k in DEFECTOS:
        va, vb = ga.get(k, DEFECTOS[k]), gb.get(k, DEFECTOS[k])
        if k not in SOLO_REVIEW and va != vb:
            res.append({"seccion": "general", "clave": k, "propuesta": va, "montado": vb})
    for s in SECCIONES_LISTA:
        a, b = propuesta.get(s) or {}, leida.get(s) or {}
        for k in list(a) + [x for x in b if x not in a]:
            if a.get(k) != b.get(k):
                if s == "parameters" and parametros_sin_uso(k, leida) and (
                        k not in b or (k not in a and marca_parametros(b[k]))):
                    continue
                res.append({"seccion": s, "clave": k, "propuesta": a.get(k), "montado": b.get(k)})
    return res


# Lo que se monta y cambia lo que calcula el review ([protonation], los tautómeros, los giros y los estados del
# fork): si se cambia tras el review, makep system review --again lo rehace y el build no envía sin --as-is.
# crystal_waters no: el review decide los tautómeros con todas las aguas de las cadenas que se montan (también --again),
# y metal_waters, caps o membrane no los ve PROPKA. Un [flips] puesto a mano tampoco: el review no lo usa (decide los
# giros junto con los tautómeros) y --again lo conserva
MONTAJE_GENERAL = ("pdb", "model", "chains", "remove", "crystal_ions")
MONTAJE_SECCIONES = ("ligands", "mutations")


def montaje(c):
    """Lo que se monta de una configuración (o de la propuesta de review.json), con lo que cambia lo que calcula el
    review: {"general": {pdb, model, chains, remove, crystal_ions}, "ligands": {RES: yes/no}, "mutations": {...}},
    normalizado (chains = B,A es A,B, remove sin espacios, un ligando sin línea es no)"""
    g = c.get("general") or {}
    gen = {}
    for k in MONTAJE_GENERAL:
        v = str(g.get(k, DEFECTOS[k]) or "").strip()
        if k in ("chains", "remove"):
            partes = [x.strip() for x in v.split(",") if x.strip()]
            v = ",".join(sorted(partes) if k == "chains" else partes)
        gen[k] = v
    return {"general": gen,
            "ligands": {k: "yes" for k, v in (c.get("ligands") or {}).items() if str(v).strip() == "yes"},
            "mutations": {k: str(v).strip().upper() for k, v in (c.get("mutations") or {}).items()}}


def cambios_montaje(revision, leida):
    """Lo que la configuración leída (la base de system.conf) monta distinto de lo que vio el último cálculo del review
    (review.json "montaje", que deja makep system review --again, o si no su "propuesta"): ['chains: all -> A',
    '[ligands] RET: yes -> no', ...]. None si review.json no tiene propuesta"""
    antes = (revision or {}).get("montaje") or (revision or {}).get("propuesta")
    if not antes:
        return None
    a, b = montaje(antes), montaje(leida)
    res = [f"{k}: {a['general'][k] or '(empty)'} -> {b['general'][k] or '(empty)'}"
           for k in MONTAJE_GENERAL if a["general"][k] != b["general"][k]]
    for s in MONTAJE_SECCIONES:
        for k in list(a[s]) + [x for x in b[s] if x not in a[s]]:
            va, vb = a[s].get(k), b[s].get(k)
            if va != vb:
                no = "no" if s == "ligands" else "(no line)"
                res.append(f"[{s}] {k}: {va or no} -> {vb or no}")
    return res


def montaje_cambiado(carpeta=".", p=None):
    """cambios_montaje de la base de system.conf de la carpeta (p: ya leída) con su review.json: [] si no hay review,
    no tiene propuesta, algo no se lee (lo dice quien lo lea) o el review no escribió system.conf (un review de prueba
    con system.conf ya editado deja su propuesta en system_proposal.conf: el [protonation] de system.conf es de otro
    review, el mismo criterio que review_del_build)"""
    r = leer_review(carpeta)
    if r is None or not review_es_de_conf(r, carpeta):
        return []
    try:
        return cambios_montaje(r, conf_estado(p or leer_conf(ruta_conf(carpeta)))) or []
    except (OSError, ValueError, configparser.Error, KeyError):
        return []


def texto_montaje(cambios, maximo=4):
    """Lo que dicen makep system y el build de lo que se monta cambiado desde el review (cambios_montaje)"""
    return (f"{FICHERO_CONF} builds something else than what the review computed [protonation], [flips] and the states "
            "of the fork on (" + ", ".join(cambios[:maximo]) + (", ..." if len(cambios) > maximo else "")
            + "): makep system review --again -q <queue> recomputes them on what is built now")


# makep system review --again: rehace en system.conf solo [protonation], [flips] y el bloque de los estados del fork; el
# resto del fichero queda como estaba, byte a byte (comentarios incluidos)
COPIA_AGAIN = FICHERO_CONF + ".before_again"
PARRAFO_FORK = "# Doubtful protonations near the focus"
# con un comentario detrás también ([protonation]   # mis notas): configparser la acepta, y si aquí no se veía,
# --again y --apply-protonation-check añadían otro [protonation] y system.conf dejaba de leerse
_RE_CABECERA_CONF = re.compile(r"^(#\s*)?\[([^\]]+)\]\s*(#.*)?$")
_RE_ESTADO_SECCION = re.compile(r"state\s+([^:\s]+)(?:\s*:.*)?")


def valores_bloque(lineas):
    """{clave: valor} de las líneas 'clave = valor  # comentario' de un bloque de system.conf (sin las comentadas)"""
    res = {}
    for linea in lineas:
        if linea.lstrip().startswith(("#", "[")) or "=" not in linea:
            continue
        k, _, v = linea.partition("=")
        res[k.strip()] = v.split(" #")[0].split("\t#")[0].strip()
    return res


def fusionar_a_mano(bloque, a_mano, invalido=None, que="protonation"):
    """Las líneas de [protonation] o [flips] de makep system review --again: las que acaba de calcular (bloque: la
    cabecera, sus comentarios y una línea por residuo) con lo que el usuario había puesto a mano (a_mano: {clave: valor,
    None si quitó la línea que proponía el review}). invalido(clave, valor): por qué esa línea ya no vale (el residuo
    es otro tras [mutations]) o None. -> (líneas, [(clave, valor, motivo)] de lo puesto a mano que se quita)"""
    res, quitados, vistos = [], [], set()
    for linea in bloque:
        if linea.lstrip().startswith(("#", "[")) or "=" not in linea:
            res.append(linea)
            continue
        k, _, resto = linea.partition("=")
        k = k.strip()
        v_calc, _, comentario = resto.partition(" #")
        v_calc, comentario = v_calc.strip(), comentario.strip()
        vistos.add(k)
        if k not in a_mano or a_mano[k] == v_calc:
            res.append(linea)
        elif a_mano[k] is None:
            res.append(f"# {k} = {v_calc}".ljust(19) + " # proposed again (you had removed this line)"
                       + (f": {comentario}" if comentario else ""))
        elif invalido and invalido(k, a_mano[k]):
            quitados.append((k, a_mano[k], invalido(k, a_mano[k])))
            res.append(linea)
        else:
            res.append(f"{k} = {a_mano[k]}".ljust(19) + f" # set by you (the review proposes {v_calc}"
                       + (f": {comentario})" if comentario else ")"))
    for k, v in a_mano.items():
        if k in vistos or v is None:
            continue
        motivo = invalido(k, v) if invalido else None
        if motivo:
            quitados.append((k, v, motivo))
        else:
            res.append(f"{k} = {v}".ljust(19) + " # set by you (the review proposes "
                       + ("the standard state here)" if que == "protonation" else "no flip here)"))
    return res, quitados


# Las líneas de comentario de cabecera que makep escribe en [protonation] y [flips] (no son del usuario aunque cambien
# de un review a otro: el pH, el programa)
CABECERAS_MAKEP = ("# Proposal of ", "# In an ASH or GLH", "# chain:number")


def comentarios_propios(texto, seccion, nuevas):
    """Las líneas de comentario que el usuario escribió en [seccion] de system.conf (texto): {clave de la línea que
    tienen debajo (None: ninguna, al final): [líneas]}. No son suyas las de makep (las de nuevas, el bloque que se va
    a escribir, y CABECERAS_MAKEP) ni una clave comentada ('# A:12 = ASH': es una línea que quitó, y eso ya lo lleva
    el bloque). makep system review --again las vuelve a poner (con_comentarios): antes se perdían"""
    lineas = texto.split("\n")
    sitio = _seccion(lineas, seccion)
    if not sitio:
        return {}
    de_makep = {x.strip() for x in nuevas if x.lstrip().startswith("#")}
    res, pendientes = {}, []
    for linea in lineas[sitio[0] + 1:sitio[1]]:
        s = linea.strip()
        if s.startswith("#"):
            if s not in de_makep and not s.startswith(CABECERAS_MAKEP) and not re.match(r"#\s*[^\s=#]+\s*=", s):
                pendientes.append(linea.rstrip())
        elif "=" in s and pendientes:
            res.setdefault(s.partition("=")[0].strip(), []).extend(pendientes)
            pendientes = []
    if pendientes:
        res.setdefault(None, []).extend(pendientes)
    return res


def con_comentarios(nuevas, propios):
    """Las líneas de un bloque de system.conf con los comentarios del usuario (comentarios_propios) encima de la línea
    de su clave; los de una clave que ya no está, y los que iban al final, al final"""
    res, puestos = [], set()
    for linea in nuevas:
        s = linea.strip()
        if s and not s.startswith(("#", "[")) and "=" in s:
            k = s.partition("=")[0].strip()
            if k in propios and k not in puestos:
                res += propios[k]
                puestos.add(k)
        res.append(linea)
    return res + [x for k, xs in propios.items() if k not in puestos for x in xs]


def _cabeceras(lineas):
    """[(índice, nombre, comentada)] de las cabeceras de sección de system.conf: activas ([general]) o comentadas
    (# [state X])"""
    res = []
    for i, linea in enumerate(lineas):
        m = _RE_CABECERA_CONF.match(linea)
        if m:
            res.append((i, m.group(2).strip(), bool(m.group(1))))
    return res


def _fin_seccion(lineas, i, siguiente):
    """Dónde acaba (excluido) el contenido de la sección que empieza en la línea i, con la siguiente cabecera en
    siguiente: sin las líneas en blanco del final ni el párrafo de comentarios que va justo antes de la siguiente
    cabecera tras una línea en blanco (ese es de ella: '# States (e.g. ...' antes de '# [state N1H]')"""
    j = k = siguiente
    while k > i + 1 and lineas[k - 1].lstrip().startswith("#"):
        k -= 1
    if k < j and k > i + 1 and not lineas[k - 1].strip():
        j = k
    while j > i + 1 and not lineas[j - 1].strip():
        j -= 1
    return j


def _seccion(lineas, nombre):
    """(inicio, fin del contenido) de la sección activa [nombre], o None"""
    cabs = _cabeceras(lineas)
    for n, (i, nom, comentada) in enumerate(cabs):
        if nom == nombre and not comentada:
            return i, _fin_seccion(lineas, i, cabs[n + 1][0] if n + 1 < len(cabs) else len(lineas))
    return None


def _insertar(lineas, donde, nuevas):
    """Las nuevas líneas, tras una en blanco, en la posición donde (al final: antes del salto de línea final)"""
    if donde >= len(lineas) and lineas and lineas[-1] == "":
        donde = len(lineas) - 1
    lineas[donde:donde] = [""] + list(nuevas)


def _quitar(lineas, ini, fin):
    """Quita las líneas [ini, fin) y la línea en blanco de antes"""
    if ini > 0 and not lineas[ini - 1].strip():
        ini -= 1
    del lineas[ini:fin]


def region_fork(lineas, nombres):
    """(inicio, fin) del bloque de los estados del fork (nombres: proposal y las alternativas): el párrafo que lo
    explica y sus secciones [state N] y [state N: ...], activas o comentadas, seguidas. None si no está. ValueError si sus
    secciones no van seguidas (se ha editado: no se toca)"""
    cabs = _cabeceras(lineas)

    def del_fork(nombre):
        m = _RE_ESTADO_SECCION.fullmatch(nombre)
        return bool(m) and m.group(1) in nombres
    pos = [n for n, (_, nom, _) in enumerate(cabs) if del_fork(nom)]
    if not pos:
        return None
    if pos != list(range(pos[0], pos[-1] + 1)):
        raise ValueError("the states of the fork are not one after another")
    ini = cabs[pos[0]][0]
    k = ini
    while k > 0 and lineas[k - 1].lstrip().startswith("#") and not _RE_CABECERA_CONF.match(lineas[k - 1]):
        k -= 1
    parrafo = next((x for x in range(k, ini) if lineas[x].startswith(PARRAFO_FORK)), None)
    if parrafo is not None:
        ini = parrafo
    ultimo = pos[-1]
    fin = _fin_seccion(lineas, cabs[ultimo][0], cabs[ultimo + 1][0] if ultimo + 1 < len(cabs) else len(lineas))
    return ini, fin


def sustituir_bloques(texto, protonacion, giros, fork=None):
    """El texto de system.conf con [protonation] y [flips] cambiados por esas líneas (con su cabecera; [] quita la
    sección) y, con fork = (nombres de los estados del fork de antes, líneas nuevas o []), su bloque. Lo que no se
    inserta donde estaba va tras la sección de antes en el orden del review ([flips] tras [protonation], el fork tras
    [mutations]) o al final. El resto, tal cual"""
    lineas = texto.split("\n")
    for nombre, nuevas, tras in (("protonation", protonacion, ("ligands", "parameters", "general")),
                                 ("flips", giros, ("protonation",))):
        sitio = _seccion(lineas, nombre)
        if sitio and nuevas:
            lineas[sitio[0]:sitio[1]] = list(nuevas)
        elif sitio:
            _quitar(lineas, *sitio)
        elif nuevas:
            antes = next((x for x in (_seccion(lineas, t) for t in tras) if x), None)
            _insertar(lineas, antes[1] if antes else len(lineas), nuevas)
    if fork is not None:
        nombres, nuevas = fork
        sitio = region_fork(lineas, set(nombres) | {"proposal"})
        if sitio and nuevas:
            lineas[sitio[0]:sitio[1]] = list(nuevas)
        elif sitio:
            _quitar(lineas, *sitio)
        elif nuevas:
            antes = _seccion(lineas, "mutations")
            _insertar(lineas, antes[1] if antes else len(lineas), nuevas)
    return "\n".join(lineas)


def parametros_comentados(n, linea, propio=True):
    """La línea de [parameters] de un ligando que [ligands] deja fuera (X = no): comentada, con el valor que tendría y
    cuándo hace falta ('# SO4 = missing  # only if [ligands] SO4 = yes'). Antes iba activa: pedía los parámetros de algo
    que no se monta. propio: el comentario de la línea es de makep (el del review, o el del registro en --again). Si
    no (una nota del usuario, o una carpeta sin registro), va tal cual tras la marca, byte a byte: lo de detrás de su
    '#' sigue a 'yes.', y vuelve igual al activar la línea (parametros_again)"""
    c = None if propio else _RE_COMENTARIO_CONF.match(linea)
    if c and not c.group(1):
        return f"# {linea[:c.end(3) - 1].rstrip()}".ljust(33) + f" # only if [ligands] {n} = yes." + c.group(4)
    valor, _, nota = linea.partition(" # ")
    nota = nota.strip()
    if nota and not nota.startswith("makep"):
        nota = nota[0].upper() + nota[1:]
    return f"# {valor.rstrip()}".ljust(33) + f" # only if [ligands] {n} = yes" + (f". {nota}" if nota else "")


def parametros_again(texto, p, propuesta, esenciales=(), fuera_lig=(), comentarios=None, registro=None):
    """[parameters] de system.conf (texto, y p, ya leído) en makep system review --again, como en un review nuevo: la
    línea que escribió el review (marca_parametros, o el mismo valor que en su propuesta) de un ligando que no se monta,
    comentada (parametros_comentados), y la que estaba comentada así de uno que ahora es = yes, o de un esencial que
    vuelve a esperar a que se decida (RET en 1F88: sin línea en [ligands], tampoco en la propuesta, o en esenciales, los
    de este review: uno de antes los proponía = no), activa. De cada ligando se activa una sola línea, y las demás
    quedan comentadas: con dos del mismo ligando activas, system.conf ya no se podía leer. Lo que escribió el usuario
    (unos ficheros, una carga) no se toca, ni la línea de un ligando que monta algún [state X].
    fuera_lig: los ligandos de los que no se monta nada (sistema_job, rv.ligandos_no: sin línea en [ligands] tampoco
    entra nada, en_sistema). comentarios: {RES: (método, su comentario de carga ahora)}, que se rehace si la carga ya
    no es la que anunciaba la propuesta (un metal que remove deja fuera: la SAM de 3CB8), y solo si el de la línea es
    el que apunta registro ({RES: comentario} de [parameters], comentarios_conf), byte a byte. Lo mismo decide de quién
    es el comentario de la línea que se comenta o se activa: el de makep sigue siendo suyo, una nota ajena va tal cual.
    -> (texto, {RES: valor} que se comentan, {RES: valor} que se activan, {RES: comentario} de las cargas que se
    rehacen, [parameters] de la propuesta, {RES: comentario} que makep escribe ahora en la línea que transforma, tal
    cual: el registro nuevo, registro_again)"""
    lineas = texto.split("\n")
    confs = [conf_estado(p)] + [conf_estado(p, e) for e in estados(p)]
    propuestos, fuera, dentro, cargas, suyos = propuesta.get("parameters") or {}, {}, {}, {}, {}

    def escrito(linea):
        """Lo de detrás del '#' de la línea que makep acaba de escribir (o None)"""
        c = _RE_COMENTARIO_CONF.match(linea)
        return c.group(4) if c else None

    def sin_linea(n):
        """Sin línea en [ligands] en ninguna configuración: no se monta nada de él (en_sistema)"""
        return all(n not in c["ligands"] for c in confs)

    def sin_uso(n):
        """¿No monta nada de ese ligando lo que hay, y ya no espera a que se decida? Entonces sus parámetros no los
        lee nadie: su línea va comentada, con lo que haría falta si se monta"""
        return n not in esenciales and (parametros_sin_uso(n, *confs) or (n in fuera_lig and sin_linea(n)))

    sitio = _seccion(lineas, "parameters")
    for i in range(sitio[0] + 1, sitio[1]) if sitio else ():
        m = re.match(r"(#\s*)?([^\s=#]+)\s*=(.*)$", lineas[i])
        if not m or re.match(r"\s+[^\s#]", (lineas + [""])[i + 1]):  # (ni un valor que sigue en la línea de abajo)
            continue
        n, valor = m.group(2), confs[0]["parameters"].get(m.group(2))
        # de makep, solo si el comentario de esta línea es el que apunta el registro, byte a byte. Una nota del
        # usuario con el mismo método (o la de otra línea del mismo ligando) no
        c = _RE_COMENTARIO_CONF.match(lineas[i])
        propio = c is not None and c.group(4) == (registro or {}).get(n)
        if not m.group(1):
            ahora = (comentarios or {}).get(n)
            # el método que propuso el review, con su carga de ahora
            if propio and ahora and (valor or "").strip() == ahora[0]:
                if c.group(4) != " " + ahora[1]:
                    lineas[i], cargas[n] = lineas[i][:c.start(4)] + " " + ahora[1], ahora[1]
                    suyos[n] = escrito(lineas[i])
            if sin_uso(n) and (marca_parametros(valor) or valor == propuestos.get(n)):
                lineas[i], fuera[n] = parametros_comentados(n, lineas[i], propio), valor
                cargas.pop(n, None)  # (comentada: la carga de su comentario no es lo que se monta)
                suyos.pop(n, None)
                if propio:
                    suyos[n] = escrito(lineas[i])
            continue
        suyo, del_review, nota = m.group(3).partition(f" # only if [ligands] {n} = yes")
        sin_decidir = n in esenciales or (n not in (propuesta.get("ligands") or {}) and n not in fuera_lig)
        if del_review and n not in dentro \
                and any(x["ligands"].get(n, "yes" if sin_decidir else "no") == "yes"  # (sin línea, y lo pide)
                        and n not in x["parameters"] for x in confs):
            dentro[n] = suyo.strip()
            # lo de tras 'yes. ' (la forma de makep) vuelve tal cual tras el '#' ('. Charge...' -> ' # Charge...'). Otra
            # nota detrás de la marca (una del usuario: '  # use BCC', ' (control)', '... check') sigue byte a byte,
            # tras un '#' si no lo lleva
            if nota.startswith(". "):
                nota = " #" + nota[1:]
            elif nota.lstrip().startswith("#"):
                nota = nota if nota[0].isspace() else " " + nota
            elif nota.strip():
                nota = " #" + nota
            lineas[i] = f"{n} = {dentro[n]}".ljust(33) + (nota if nota.strip() else "")
            if propio:
                suyos[n] = escrito(lineas[i])
    nuevo = "\n".join(lineas)
    try:  # red de seguridad: lo que se escribe se tiene que poder leer, o [parameters] queda como estaba
        nuevo_parser().read_string(nuevo)
    except configparser.Error:
        nuevo, fuera, dentro, cargas, suyos = texto, {}, {}, {}, {}
    # la propuesta sigue siendo la del review: si no lo dejaba fuera, pide sus parámetros, y el = no es del usuario. La
    # de uno sin línea en [ligands] que ya no se decide se va con su línea (nadie decidió nada que apuntar)
    quedan = {n: v for n, v in propuestos.items()
              if not parametros_sin_uso(n, propuesta, *confs) and not (sin_uso(n) and sin_linea(n))}
    return nuevo, fuera, dentro, cargas, dict(quedan, **dentro), suyos


# Una línea con un comentario detrás: '#' si está comentada, la clave, lo de hasta el '#' de detrás del valor y el
# comentario, todo lo de detrás de ese '#' tal cual, con su espacio (comentarios_conf, rehacer_comentarios y
# parametros_again). Solo parte la línea: de quién es el comentario lo dice el registro, no lo que dice
_RE_COMENTARIO_CONF = re.compile(r"(#\s*)?([^\s=#]+)(\s*=[^#]*#)(.*)$")


def _comentarios_lineas(texto):
    """(sección, clave, comentada, comentario) de cada línea de system.conf (texto) con un comentario detrás del valor,
    en orden. La sección, con su nombre entero ('state X: protonation'), también la de una cabecera comentada"""
    lineas = texto.split("\n")
    cabeceras = {i: nombre for i, nombre, _ in _cabeceras(lineas)}
    seccion = None
    for i, linea in enumerate(lineas):
        if i in cabeceras:
            seccion = cabeceras[i]
            continue
        m = _RE_COMENTARIO_CONF.match(linea)
        if seccion is not None and m:
            yield seccion, m.group(2), bool(m.group(1)), m.group(4)


def comentarios_conf(texto):
    """Los comentarios que hay en un system.conf (texto) detrás de los valores: {sección: {clave: comentario}}, cada
    uno tal cual, sin strip (todo lo de tras el '#', con su espacio). La sección, con su nombre entero ('state X:
    protonation'), también la de una cabecera comentada (el fork sin activar). De una línea comentada ('# clave = valor
    # ...'), solo si no hay una activa de esa clave en su sección: el usuario la activa con él.
    El registro que hace makep de lo que escribe (review.json, sistema_job._escribir_conf y _escribir_again): makep
    system review --again rehace un comentario solo si es el apuntado para su clave, byte a byte"""
    res = {}
    for seccion, clave, comentada, comentario in _comentarios_lineas(texto):
        if comentada:
            res.setdefault(seccion, {}).setdefault(clave, comentario)
        else:
            res.setdefault(seccion, {})[clave] = comentario
    return res


def registro_again(viejo, texto, escritos, bloques=()):
    """El registro de comentarios (comentarios_conf) del system.conf que escribe makep system review --again (texto):
    solo los comentarios cuya autoría sigue. Los que makep escribe ahora (escritos: {sección: {clave: comentario}}, tal
    cual en la línea que transformó, y las secciones de bloques, las líneas que rehace enteras: [protonation], [flips]
    y el fork) y los del registro de antes (viejo) que siguen byte a byte en alguna línea de su clave. Uno editado,
    borrado o que nunca se apuntó es del usuario desde entonces, aunque --again lo deje como está: no entra por seguir
    ahí, ni por ser el de otra línea de la misma clave"""
    de_bloques = {nombre for _, nombre, _ in _cabeceras(list(bloques))}
    hay = {}
    for s, k, _, c in _comentarios_lineas(texto):
        hay.setdefault((s, k), []).append(c)
    res = {}
    for s, cs in comentarios_conf(texto).items():
        for k, c in cs.items():
            suyo = (escritos.get(s) or {}).get(k)
            antes = (viejo.get(s) or {}).get(k)
            if s in de_bloques:
                res.setdefault(s, {})[k] = c
            elif suyo is not None and suyo in hay[(s, k)]:
                res.setdefault(s, {})[k] = suyo
            elif antes is not None and antes in hay[(s, k)]:
                res.setdefault(s, {})[k] = antes
    return res


def rehacer_comentarios(texto, nuevos, registro, seccion="general", ayudas=None):
    """[seccion] de system.conf (texto) con el comentario de detrás del valor de cada clave de nuevos ({clave: el
    comentario de ahora}) rehecho, en makep system review --again: solo si es el que escribió makep, el que apunta
    registro para esa clave ({clave: comentario}, de comentarios_conf), byte a byte. Uno que el usuario escribió o
    cambió, o que no está apuntado, es suyo y no se toca. Ni uno de makep que no dice nada de lo que se monta (ayudas:
    {clave: la ayuda de la opción, ayuda_opcion}). El nuevo va tras '# '. El valor y lo de antes del '#' quedan, y las
    líneas comentadas o con el valor en la de abajo, como estaban. Red de seguridad: si lo que se lee de system.conf
    cambia, o no se puede leer, no se rehace nada.
    -> (texto, [claves con el comentario rehecho], [claves con un comentario que no es de makep])"""
    lineas = texto.split("\n")
    rehechas, ajenas = [], []
    sitio = _seccion(lineas, seccion)
    for i in range(sitio[0] + 1, sitio[1]) if sitio else ():
        m = _RE_COMENTARIO_CONF.match(lineas[i])
        if not m or m.group(1) or m.group(2) not in nuevos or re.match(r"\s+[^\s#]", (lineas + [""])[i + 1]):
            continue
        k, viejo = m.group(2), m.group(4)  # (con su espacio: '# x' y '#x' son dos comentarios)
        if registro.get(k) != viejo:
            ajenas.append(k)
        elif viejo not in (" " + nuevos[k], " " + (ayudas or {}).get(k, nuevos[k])):
            lineas[i] = lineas[i][:m.start(4)] + " " + nuevos[k]
            rehechas.append(k)
    nuevo = "\n".join(lineas)
    try:
        antes, despues = nuevo_parser(), nuevo_parser()
        antes.read_string(texto)
        despues.read_string(nuevo)
        iguales = {s: dict(antes.items(s)) for s in antes.sections()} == \
            {s: dict(despues.items(s)) for s in despues.sections()}
    except configparser.Error:
        iguales = False
    return (nuevo, rehechas, ajenas) if iguales else (texto, [], ajenas)


def fork_tocado(p, alternativas, carpeta="."):
    """Por qué el bloque del fork de system.conf (p, ya leído) no se puede rehacer: un estado suyo ya montado (su
    system.json) o editado (otra protonación u otros [flips] que los que propuso el review, u otra sección suya). None
    si se puede. alternativas: las de review.json ([{"estado", "protonacion", "flips"}])"""
    nombres = ["proposal"] + [a["estado"] for a in alternativas or []]
    montados = [n for n in nombres if os.path.isfile(os.path.join(carpeta, n, "system.json"))]
    if montados:
        return f"state{'s' if len(montados) > 1 else ''} {', '.join(montados)} already built"
    propias = {a["estado"]: a.get("protonacion") or {} for a in alternativas or []}
    propias["proposal"] = {}
    # (el [state X: flips] que escribió el review no es una edición: antes un --again sin cambios lo tomaba por una)
    giros = {a["estado"]: flips_alternativa(a) for a in alternativas or []}
    for sec in p.sections():
        m = _RE_ESTADO_SECCION.fullmatch(sec)
        if not m or m.group(1) not in propias:
            continue
        n, sub = m.group(1), sec.partition(":")[2].strip()
        datos = dict(p.items(sec))
        if (sub == "protonation" and datos != propias[n]) or (sub == "flips" and datos != giros.get(n, {})) or \
                (sub not in ("", "protonation", "flips") and datos) or (not sub and datos):
            return f"[{sec}] edited"
    return None


def comprobar_conf(c, carpeta="."):
    """Errores (lista de textos) de una configuración efectiva: opciones con valores no válidos, ficheros de
    parámetros que no existen, protonaciones que no son nombres de Amber... Los parámetros de un ligando con todas sus
    copias en remove no se piden y salen de c (no se monta nada de él: lo dice avisos_conf y el build sigue)"""
    errores = errores_resn(c)
    g = c["general"]
    for k, v in g.items():
        if k not in DEFECTOS and k not in OPCIONALES:
            errores.append(f"[general] {k}: unknown option (valid: {', '.join(list(DEFECTOS) + list(OPCIONALES))})")
        elif k in VALIDOS and v not in VALIDOS[k]:
            errores.append(f"{k} = {v}: it has to be {' / '.join(VALIDOS[k])}")
    for k in ("ph", "buffer", "salt", "pka_margin"):
        try:
            float(g[k])
        except (ValueError, KeyError):
            errores.append(f"{k} = {g.get(k)}: it has to be a number")
    try:
        leer_membrana(g.get("membrane"))
    except ValueError as e:
        errores.append(str(e))
    if g.get("crystal_waters") not in ("no", "all", "buried"):
        try:
            float(g.get("crystal_waters"))
        except (TypeError, ValueError):
            errores.append(f"crystal_waters = {g.get('crystal_waters')}: no / all / buried / a distance in Å")
    if not g.get("pdb"):
        errores.append("pdb = ... is missing in [general]")
    elif not os.path.isfile(os.path.join(carpeta, g["pdb"])):
        errores.append(f"the PDB {g['pdb']} does not exist")
    elif str(g.get("model") or "").strip():
        try:
            modelo_pedido(os.path.join(carpeta, g["pdb"]), g["model"])
        except SystemExit as e:
            errores.append(str(e).replace("ERROR: ", "", 1))
    # De un ligando con todas sus copias en remove no se monta nada: sus parámetros no los usa nadie y se quitan de la
    # configuración que se monta, como hace sin_ligandos_en_remove con el PDB ya leído. Aquí los ve además quien no lo
    # lee (makep system params y el estado del proyecto, que paraban con "GCP is not in the PDB")
    en_remove = ligandos_en_remove(c, carpeta)
    for res in en_remove:
        c["parameters"][res] = ""
    for res, incluir in c["ligands"].items():
        previos = len(errores)
        if incluir not in ("yes", "no"):
            errores.append(f"[ligands] {res} = {incluir}: yes / no")
        elif incluir == "yes" and (c["parameters"].get(res) or "").strip().lower() == "mcpb":
            pass  # un cluster de [metals] X = mcpb: sus parámetros salen de MCPB.py (comprobar_contra_pdb)
        elif incluir == "yes" and metodo_parametros(c["parameters"].get(res)):
            if g.get("gaff") == "no":  # los hace makep system params (lo demás se comprueba con ligandos.plan)
                errores.append(f"[parameters] {res} = {c['parameters'][res]} needs GAFF atom types: gaff = gaff2 or gaff")
            try:
                carga_parametros(c["parameters"][res])
            except ValueError as e:
                errores.append(str(e))
            otros = [x for x in c["parameters"][res].split()[1:] if not x.lower().startswith("charge=")]
            if otros:
                errores.append(f"[parameters] {res} = {c['parameters'][res]}: {' '.join(otros)} is not charge=<n>")
        elif incluir == "yes":
            ficheros = c["parameters"].get(res, "missing").split()
            if not ficheros or ficheros == ["missing"]:
                errores.append(f"[parameters] {res}: its parameters are missing (mol2/lib/prep + frcmod, or bcc / "
                               f"resp to make them with makep system params), or set {res} = no in [ligands]"
                               # un ACE/NME que es un cap: = no tampoco (entra siempre: errores_caps_ligando)
                               + (f". If {res} is a cap of the chain, not a ligand, remove its lines from [ligands] "
                                  "and [parameters] (makep builds the caps with the parameters of Amber)"
                                  if res in CAPS_PDB else ""))
            for f in ficheros:
                if f != "missing" and not os.path.isfile(os.path.join(carpeta, f)):
                    errores.append(f"[parameters] {res}: {f} does not exist")
                elif f != "missing" and not f.lower().endswith(EXT_PARAMETROS):
                    errores.append(f"[parameters] {res}: {f} is not .mol2/.lib/.off/.prep/.frcmod")
        if incluir == "yes" and len(errores) > previos and res in en_remove:
            del errores[previos:]
    validos = {e for v in ESTADOS.values() for e in v}
    for res, nombre in c["protonation"].items():
        if not re.fullmatch(r"[A-Za-z0-9_]{1,4}:-?\d+[A-Z]?", res):
            errores.append(f"[protonation] {res}: it has to be chain:number (A:45)")
        if nombre not in validos:
            errores.append(f"[protonation] {res} = {nombre}: not an Amber residue state ({' '.join(sorted(validos))})")
    for a, b in c["bonds"].items():
        for lado in (a, b):
            if not re.fullmatch(r"[A-Za-z0-9_]{1,4}:-?\d+[A-Z]?@\S+", lado):
                errores.append(f"[bonds] {a} = {b}: each side is chain:number@atom (A:23@SG)")
    for k, leer in (("remove", leer_remove), ("caps", leer_caps),
                    ("min_free", lambda t: leer_remove(t, "min_free"))):
        try:
            leer(g.get(k))
        except ValueError as e:
            errores.append(str(e))
    for res, valor in c.get("metals", {}).items():
        if not re.fullmatch(r"[A-Za-z0-9_]{1,4}:-?\d+[A-Z]?", res):
            errores.append(f"[metals] {res}: it has to be chain:number of the metal or cluster (A:500)")
        try:
            leer_metal(valor)
        except ValueError as e:
            errores.append(str(e))
    for res, nombre in c.get("mutations", {}).items():
        if not re.fullmatch(r"[A-Za-z0-9_]{1,4}:-?\d+[A-Z]?", res):
            errores.append(f"[mutations] {res}: it has to be chain:number (A:12)")
        if objetivo_mutacion(nombre) is None:
            errores.append(f"[mutations] {res} = {nombre}: not an amino acid (ALA, ARG... or an Amber state as HID)")
    return errores


# ------------------------------------------------------------------------------------------------ remove, caps, mutations
_RE_RANGO = re.compile(r"([A-Za-z0-9_]{1,4}):(-?\d+)([A-Za-z]?)(?:-(-?\d+)([A-Za-z]?))?")


class Rango(tuple):
    """Un tramo de remove: (cadena, primero, último), con icode = el código de inserción de un residuo suelto ("" si no
    tiene: A:60 no quita el 60A de una numeración como la de la trombina, 60A-60I) o None en un tramo (todos los de
    esos números, con sus códigos)"""
    def __new__(cls, cadena, primero, ultimo, icode=None):
        t = tuple.__new__(cls, (cadena, primero, ultimo))
        t.icode = icode
        return t


def leer_remove(texto, clave="remove"):
    """remove = 'A:0-1, B:325, L:14L' -> [Rango (cadena, primero, último)]. ValueError si algo no se entiende. clave:
    la opción que se lee así (min_free), para el error"""
    rangos = []
    for parte in (texto or "").split(","):
        parte = parte.strip()
        if not parte:
            continue
        m = _RE_RANGO.fullmatch(parte)
        if not m:
            raise ValueError(f"{clave} = {texto}: '{parte}' is not chain:number or chain:first-last (A:0-1)")
        a = int(m.group(2))
        if m.group(4) is None:
            rangos.append(Rango(m.group(1), a, a, m.group(3)))
            continue
        if m.group(3) or m.group(5):
            raise ValueError(f"{clave} = {texto}: '{parte}': insertion codes only for one residue (L:14L), a range "
                             "goes by numbers (L:1-14 takes L:1A-1H too)")
        b = int(m.group(4))
        rangos.append(Rango(m.group(1), min(a, b), max(a, b)))
    return rangos


def quitado(r, rangos):
    """¿Está el residuo en alguno de los rangos de remove?"""
    return any(r["cadena"] == x[0] and x[1] <= r["resi"] <= x[2]
               and (getattr(x, "icode", None) is None or r.get("icode", "") == x.icode) for x in rangos)


def proteina_montada(c, lista):
    """Los residuos de proteína de lista que monta el build con la configuración c (chains y remove, como
    preparar_pdb), en el orden del fichero: con ellos se decide la orientación en la membrana (fuente.orientacion_
    membrana), la misma en el review (con su propuesta), el portal y el job"""
    g = c["general"]
    cadenas = None if g.get("chains", "all") == "all" else {x.strip() for x in g["chains"].split(",")}
    rangos = leer_remove(g.get("remove"))
    return [r for r in lista if r["tipo"] == "proteina" and (cadenas is None or r["cadena"] in cadenas)
            and not (rangos and quitado(r, rangos))]


def leer_caps(texto):
    """caps = 'gaps, A:N, B:C' -> {"gaps", "A:N", "B:C"} (no o vacío -> vacío). ValueError si algo no se entiende"""
    res = set()
    for parte in (texto or "no").split(","):
        parte = parte.strip()
        if not parte or parte == "no":
            continue
        if parte in ("gaps", "termini") or re.fullmatch(r"[A-Za-z0-9_]{1,4}:[NC]", parte):
            res.add(parte)
        else:
            raise ValueError(f"caps = {texto}: '{parte}' is not no, gaps, termini or chain:N / chain:C (A:N)")
    return res


def objetivo_mutacion(nombre):
    """[mutations] A:12 = GLY -> (nombre para tleap, residuo base) o None si no es un aminoácido. Vale un estado de
    Amber (HID, ASH...): ese mismo nombre"""
    nombre = (nombre or "").strip().upper()
    base = BASE.get(nombre, nombre)
    if base not in CADENA or base == "MSE":
        return None
    return nombre, base


# De qué átomo pesado cuelga cada uno de la cadena lateral (en el orden de la cadena: el padre antes que el hijo)
PADRE = {"ALA": "CB:CA", "ARG": "CB:CA CG:CB CD:CG NE:CD CZ:NE NH1:CZ NH2:CZ", "ASN": "CB:CA CG:CB OD1:CG ND2:CG",
         "ASP": "CB:CA CG:CB OD1:CG OD2:CG", "CYS": "CB:CA SG:CB", "GLN": "CB:CA CG:CB CD:CG OE1:CD NE2:CD",
         "GLU": "CB:CA CG:CB CD:CG OE1:CD OE2:CD", "GLY": "",
         "HIS": "CB:CA CG:CB ND1:CG CD2:CG CE1:ND1 NE2:CD2", "ILE": "CB:CA CG1:CB CG2:CB CD1:CG1",
         "LEU": "CB:CA CG:CB CD1:CG CD2:CG", "LYS": "CB:CA CG:CB CD:CG CE:CD NZ:CE", "MET": "CB:CA CG:CB SD:CG CE:SD",
         "PHE": "CB:CA CG:CB CD1:CG CD2:CG CE1:CD1 CE2:CD2 CZ:CE1", "PRO": "CB:CA CG:CB CD:CG", "SER": "CB:CA OG:CB",
         "THR": "CB:CA OG1:CB CG2:CB",
         "TRP": "CB:CA CG:CB CD1:CG CD2:CG NE1:CD1 CE2:CD2 CE3:CD2 CZ2:CE2 CZ3:CE3 CH2:CZ2",
         "TYR": "CB:CA CG:CB CD1:CG CD2:CG CE1:CD1 CE2:CD2 CZ:CE1 OH:CZ", "VAL": "CB:CA CG1:CB CG2:CB"}
PADRE = {k: dict(x.split(":") for x in v.split()) for k, v in PADRE.items()}


def atomos_mutados(res, base_nueva):
    """Los átomos que se quedan al cambiar un residuo por otro: la cadena principal y los de la cadena lateral que
    tienen el mismo nombre y cuelgan del mismo átomo en los dos (ASP -> ASN: CB, CG, OD1), si su padre también se queda.
    tleap pone el resto con su geometría de plantilla. Antes bastaba el nombre: en I -> L el CD1 de la Ile (del CG1)
    quedaba a 3,1 Å del CG de la Leu, y en P -> R el CD de la Pro (unido al N) a 1,47 Å del N, con el H nuevo encima.
    Una Pro nueva, solo con el CB (con el CG de otro chi1, el anillo cerraba a 3,9 Å); de una Pro, como mucho CB y CG"""
    antes, nuevo = PADRE.get(BASE.get(res["resn"], res["resn"]), {}), PADRE.get(base_nueva, {})
    quedan = {"N", "CA", "C", "O", "OXT"}
    for nombre, padre in nuevo.items():
        if antes.get(nombre) == padre and padre in quedan:
            quedan.add(nombre)
    if base_nueva == "PRO":
        quedan -= set(nuevo) - {"CB"}
    if BASE.get(res["resn"], res["resn"]) == "PRO":
        quedan -= set(antes) - {"CB", "CG"}
    anillos = [ANILLO.get(BASE.get(res["resn"], res["resn"])), ANILLO.get(base_nueva)]
    if all(anillos) and anillos[0] != anillos[1]:  # His <-> Phe: los ángulos del anillo no son los mismos
        quedan -= set(nuevo) - {"CB", "CG"}
    return [a for a in res["atomos"] if a["nombre"] in quedan]


ANILLO = {"HIS": 5, "PHE": 6, "TYR": 6, "TRP": 9}  # el anillo de cada aromático (Trp, los dos)


# Geometría de los caps (Engh & Huber): enlaces en Å, ángulos en grados
_C_N, _C_O, _CA_C, _N_CA = 1.335, 1.229, 1.522, 1.449
_ANG_CA_C_N, _ANG_C_N_CA, _ANG_O_C_N = 116.2, 121.7, 122.7


def colocar(a, b, c, enlace, angulo, diedro):
    """Posición de d con |cd| = enlace, ángulo b-c-d y diedro a-b-c-d (grados) a partir de a, b, c (NeRF)"""
    def resta(u, v):
        return [u[0] - v[0], u[1] - v[1], u[2] - v[2]]

    def unitario(u):
        n = math.sqrt(u[0] ** 2 + u[1] ** 2 + u[2] ** 2) or 1.0
        return [u[0] / n, u[1] / n, u[2] / n]

    def cruz(u, v):
        return [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]

    bc = unitario(resta(c, b))
    n = unitario(cruz(resta(b, a), bc))
    m = cruz(n, bc)
    ang, die = math.radians(angulo), math.radians(diedro)
    d2 = [-enlace * math.cos(ang), enlace * math.sin(ang) * math.cos(die), enlace * math.sin(ang) * math.sin(die)]
    return [c[i] + d2[0] * bc[i] + d2[1] * m[i] + d2[2] * n[i] for i in range(3)]


def _xyz(a):
    return [a["x"], a["y"], a["z"]]


def _holgura(puntos, otros):
    """Distancia mínima (Å) entre esos puntos y los átomos de otros (inf si no hay otros)"""
    return min((math.sqrt((p[0] - o[0]) ** 2 + (p[1] - o[1]) ** 2 + (p[2] - o[2]) ** 2) for p in puntos for o in otros),
               default=float("inf"))


# phi del ACE que se prueban: primero los habituales (beta, alfa) y luego el resto, cada 30°
_PHI_ACE = (-120.0, -60.0, -150.0, -90.0, 180.0, -30.0, 0.0, 30.0, 60.0, 90.0, 120.0, 150.0)


def _diedro(p1, p2, p3, p4):
    """Diedro p1-p2-p3-p4 en grados (-180, 180], con el signo de colocar"""
    b1 = [p2[i] - p1[i] for i in range(3)]
    b2 = [p3[i] - p2[i] for i in range(3)]
    b3 = [p4[i] - p3[i] for i in range(3)]

    def cruz(u, v):
        return [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]
    n1, n2 = cruz(b1, b2), cruz(b2, b3)
    norma = math.sqrt(sum(x * x for x in b2)) or 1.0
    m1 = cruz(n1, [x / norma for x in b2])
    return -math.degrees(math.atan2(sum(m1[i] * n2[i] for i in range(3)), sum(n1[i] * n2[i] for i in range(3))))


# La regla de átomos de los caps nuevos, una vez: cap_ace y cap_nme, la nota de preparar_pdb ("no ACE before L:1: N,
# CA or C missing") y la vista del montaje efectivo (sistema_job.caps_que_pone) dicen lo mismo con las mismas palabras
FALTA_ACE = "N, CA or C missing"
FALTA_NME = "CA, C or O missing"


def sin_ace(res):
    """Por qué no se puede poner un ACE nuevo delante del residuo (FALTA_ACE: le falta N, CA o C), o None si se puede"""
    return None if atomo(res, "N") and atomo(res, "CA") and atomo(res, "C") else FALTA_ACE


def sin_nme(res):
    """Por qué no se puede poner un NME nuevo detrás del residuo (FALTA_NME: le falta CA, C u O; el OXT sirve de O), o
    None si se puede"""
    return None if atomo(res, "CA") and atomo(res, "C") and (atomo(res, "O") or atomo(res, "OXT")) else FALTA_NME


def cap_ace(res, otros=()):
    """ACE delante del residuo: {"CH3", "C", "O": [x, y, z]} (C a 1.335 Å del N, enlace peptídico trans) o None si al
    residuo le falta N, CA o C (sin_ace). otros = átomos pesados de lo que se monta: se queda con el primer phi de
    _PHI_ACE que no se acerca a menos de 3 Å de ninguno (sin contar los del propio residuo) o, si todos chocan, el que
    más se aleja (la minimización lo arregla: en 1N7G D:319 una Arg ocupa el sitio del residuo que falta)"""
    if sin_ace(res):
        return None
    n, ca, c = atomo(res, "N"), atomo(res, "CA"), atomo(res, "C")
    # sin contar la cadena principal y el CB del residuo, pero sí el resto de su cadena lateral (antes tampoco: en una
    # Pro tras un hueco el C del ACE quedaba a 0,5 Å de su CD)
    propios = {(a["x"], a["y"], a["z"]) for a in res["atomos"] if a["nombre"] in ("N", "CA", "C", "O", "OXT", "CB")
               or a["elemento"] in ("H", "D")}
    centro = _xyz(n)
    cerca = [o for o in otros if tuple(o) not in propios
             and (o[0] - centro[0]) ** 2 + (o[1] - centro[1]) ** 2 + (o[2] - centro[2]) ** 2 < 64.0]
    cerca += [_xyz(a) for a in res["atomos"] if (a["x"], a["y"], a["z"]) not in propios]
    angulos = _PHI_ACE
    cd = atomo(res, "CD") if BASE.get(res["resn"], res["resn"]) == "PRO" else None
    if cd:  # el N de la Pro tiene tres vecinos en un plano: el C del ACE, enfrente del CD (phi = CD-N-CA-C - 180)
        angulos = (_diedro(_xyz(cd), centro, _xyz(ca), _xyz(c)) - 180.0,)
    mejor = None
    for phi in angulos:
        c_ace = colocar(_xyz(c), _xyz(ca), centro, _C_N, _ANG_C_N_CA, phi)
        pos = {"CH3": colocar(_xyz(ca), centro, c_ace, _CA_C, _ANG_CA_C_N, 180.0), "C": c_ace,
               "O": colocar(_xyz(ca), centro, c_ace, _C_O, _ANG_O_C_N, 0.0)}
        holgura = _holgura(list(pos.values()), cerca)
        if holgura >= 3.0:
            return pos
        if mejor is None or holgura > mejor[0]:
            mejor = (holgura, pos)
    return mejor[1]


def cap_nme(res):
    """NME detrás del residuo: {"N", "C": [x, y, z]} (N en el plano del carbonilo, enfrente del O; el metilo en trans)
    o None si al residuo le falta CA, C u O (si tiene OXT, sirve de O: sin_nme)"""
    if sin_nme(res):
        return None
    ca, c = atomo(res, "CA"), atomo(res, "C")
    o = atomo(res, "O") or atomo(res, "OXT")
    n_nme = colocar(_xyz(o), _xyz(ca), _xyz(c), _C_N, _ANG_CA_C_N, 180.0)
    return {"N": n_nme, "C": colocar(_xyz(ca), _xyz(c), n_nme, _N_CA, _ANG_C_N_CA, 180.0)}


def buscar_parametros(resn, carpetas):
    """Ficheros de parámetros de un residuo en esas carpetas: <RES>.mol2/.lib/.off/.prep + <RES>*.frcmod, o en
    una subcarpeta <RES>/. Rutas tal cual se pasan las carpetas. [] si no hay"""
    for carpeta in carpetas:
        for base in (carpeta, os.path.join(carpeta, resn), os.path.join(carpeta, resn.lower())):
            try:
                nombres = sorted(os.listdir(base))
            except OSError:
                continue
            propios = [n for n in nombres if n.lower().endswith(EXT_PARAMETROS)
                       and (base != carpeta or os.path.splitext(n)[0].upper().split("_")[0] == resn.upper())]
            unidad = [n for n in propios if not n.lower().endswith(".frcmod")]
            if unidad:
                return [os.path.normpath(os.path.join(base, n)) for n in propios]
    return []


# ------------------------------------------- los nombres de los ficheros de [parameters] que no son los del PDB
# Un mol2 o un lib dados en [parameters] con otros nombres de átomo que el ligando del PDB (los de antechamber sobre
# otra pose, los de otro programa): tleap no casaba ninguno ("Atom .R<9LI 181>.A<C1 29> does not have a type", tras
# todo el tleap) o, con los mismos nombres en otros átomos, montaba cada átomo con el tipo y la carga de otro sin decir
# nada. Ahora el build empareja los pesados del ligando con los del fichero por sus enlaces (grafo_mol.emparejar: entre
# las simetrías, por la quiralidad y el RMSD) y le pone los nombres del fichero. Si no es la misma molécula o dos
# emparejamientos que no son equivalentes no se distinguen, un error antes de enviar nada (7BW1, punto 11)
# Los símbolos de los elementos por su número atómico (el de la tabla de átomos de un .lib), y los tipos de GAFF y
# GAFF2 (en minúsculas: su primera letra es el elemento, salvo cl y br). "cu" es un carbono de GAFF, no el cobre
SIMBOLOS = ("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr "
            "Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W "
            "Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn").split()
ELEMENTO_Z = {z + 1: x.upper() for z, x in enumerate(SIMBOLOS)}
TIPOS_GAFF = set(
    "c c1 c2 c3 c5 c6 ca cc cd ce cf cg ch cp cq cs cu cv cx cy cz h1 h2 h3 h4 h5 ha hc hn ho hp hs hw hx f cl br i "
    "n n1 n2 n3 n4 n5 n6 n7 n8 n9 na nb nc nd ne nf nh ni nj nk nl nm nn no np nq ns nt nu nv nx ny nz n+ "
    "o oh op oq os ow p2 p3 p4 p5 pb pc pd pe pf px py s s2 s4 s6 sh sp sq ss sx sy".split())


def _elemento_tipo(nombre, tipo):
    """El elemento (en mayúsculas) de un átomo de un mol2 por su tipo, o None si no se sabe con seguridad: un tipo
    de GAFF (c3, cl, br: TIPOS_GAFF), uno de Sybyl (C.3, N.am, Cl, Fe: el símbolo del elemento con su mayúscula) o
    una sola letra (C, N, H: lo mismo en Amber y en Sybyl). Un tipo de Amber de dos letras en mayúsculas (CA es un
    carbono aromático y también el calcio, FE el hierro, HO el H de un hidroxilo) o uno de MCPB.py (Y1, M1) no dice
    el elemento: None, y con él no se comprueba nada. Antes se tomaba la primera letra: Pt era P, FE era F, Zn era
    Z y Hg era un H"""
    t = (tipo or "").strip()
    if t in TIPOS_GAFF:
        return t.upper() if t in ("cl", "br") else t[0].upper()
    base = t.split(".")[0]
    if base and base[0].isupper() and (len(base) == 1 or (len(base) == 2 and base[1].islower())) \
            and base.upper() in ELEMENTO_Z.values():
        return base.upper()
    return None


def leer_plantilla(ruta, resn=None):
    """Los átomos y enlaces de la unidad de un .mol2 o de la unidad resn de un .lib/.off (sin resn, la única):
    {"atomos": [{"nombre", "elemento" (None si no se sabe: _elemento_tipo, o un número atómico que no es de un
    elemento), "x", "y", "z", "tipo", "carga"}], "enlaces": [(i, j)]}. None si no es de esos (un .prep no tiene
    coordenadas cartesianas), si no se lee o si el lib no tiene esa unidad (tleap carga cada unidad con su nombre:
    la de otro residuo no es la plantilla de este)"""
    ext = os.path.splitext(ruta)[1].lower()
    try:
        with open(ruta, errors="replace") as f:
            lineas = f.read().split("\n")
    except OSError:
        return None
    atomos, enlaces = [], []
    try:
        if ext == ".mol2":
            sec = None
            for linea in lineas:
                if linea.startswith("@<TRIPOS>"):
                    sec = linea.strip()[9:]
                    continue
                p = linea.split()
                if sec == "ATOM" and len(p) >= 6:
                    atomos.append({"nombre": p[1], "elemento": _elemento_tipo(p[1], p[5]), "x": float(p[2]),
                                   "y": float(p[3]), "z": float(p[4]), "tipo": p[5],
                                   "carga": float(p[8]) if len(p) >= 9 else 0.0})
                elif sec == "BOND" and len(p) >= 3:
                    enlaces.append((int(p[1]) - 1, int(p[2]) - 1))
        elif ext in (".lib", ".off"):
            unidades, tabla = {}, None
            for linea in lineas:
                m = re.match(r"!entry\.(\S+?)\.unit\.(\w+)", linea)
                if m:
                    tabla = unidades.setdefault(m.group(1), {}).setdefault(m.group(2), [])
                elif linea.startswith("!"):
                    tabla = None
                elif tabla is not None and linea.strip():
                    tabla.append(linea.split())
            u = unidades.get(resn) if resn else (list(unidades.values())[0] if len(unidades) == 1 else None)
            if not u or len(u.get("atoms", [])) != len(u.get("positions", [])):
                return None
            for a, xyz in zip(u["atoms"], u["positions"]):
                atomos.append({"nombre": a[0].strip('"'), "tipo": a[1].strip('"'), "carga": float(a[7]),
                               "elemento": ELEMENTO_Z.get(int(a[6])),
                               "x": float(xyz[0]), "y": float(xyz[1]), "z": float(xyz[2])})
            enlaces = [(int(x[0]) - 1, int(x[1]) - 1) for x in u.get("connectivity", [])]
        else:
            return None
    except (ValueError, IndexError):
        return None
    n = len(atomos)
    if not n or any(not (0 <= i < n and 0 <= j < n) for i, j in enlaces):
        return None
    return {"atomos": atomos, "enlaces": enlaces}


def _es_h(a):
    return (a.get("elemento") or a["nombre"][:1]).upper() in ("H", "D")


def _elementos_pdb(pes, cambiados=False):
    """Los pesados de un ligando del PDB con su elemento para emparejarlos. cambiados: los que se llaman CL... o
    BR... y son C o B (un PDB sin la columna del elemento, que se toma de la primera letra) como Cl y Br"""
    res = []
    for a in pes:
        el = (a.get("elemento") or a["nombre"][:1]).upper()
        letras = re.sub(r"[^A-Za-z]", "", a["nombre"]).upper()
        if cambiados and (el, letras[:2]) in (("C", "CL"), ("B", "BR")):
            el = letras[:2]
        res.append(dict(a, elemento=el))
    return res


def _nombres_h(r, pes, hs, at_p, vec_p, de_pesado, xyz=None):
    """El nombre del fichero para cada H del ligando (hs): uno de los H del fichero unidos a la pareja (de_pesado:
    {id del pesado: índice en at_p}) del pesado en el que está. Los que ya llevan el nombre de un H de ese átomo se
    lo quedan. Los demás, el H libre del fichero más cercano con el ligando superpuesto sobre el fichero (xyz:
    {id del H: su posición ya movida}; sin ella, en el orden del fichero). -> {id del H: nombre}. ValueError si un
    pesado trae más H que su pareja del fichero"""
    libres = {j: [k for k in sorted(vec_p[j]) if _es_h(at_p[k])] for j in set(de_pesado.values())}
    padre_de = {id(h): min(pes, key=lambda a: distancia(a, h)) for h in hs}
    res = {}
    for h in hs:  # los que ya están bien
        j = de_pesado[id(padre_de[id(h)])]
        k = next((k for k in libres[j] if at_p[k]["nombre"] == h["nombre"]), None)
        if k is not None:
            libres[j].remove(k)
            res[id(h)] = h["nombre"]
    for h in hs:
        if id(h) in res:
            continue
        padre = padre_de[id(h)]
        j = de_pesado[id(padre)]
        if not libres[j]:
            raise ValueError(f"it has more H on {padre['nombre']} in the structure than {at_p[j]['nombre']} has in "
                             "the file (another protonation)")
        if xyz and id(h) in xyz:
            k = min(libres[j], key=lambda k: sum((xyz[id(h)][i] - at_p[k]["xyz"[i]]) ** 2 for i in range(3)))
        else:
            k = libres[j][0]
        libres[j].remove(k)
        res[id(h)] = at_p[k]["nombre"]
    return res


def renombre_plantilla(r, plantilla):
    """Lo que hay que hacer con los nombres del ligando r (un residuo del PDB) para montarlo con esa plantilla
    (leer_plantilla): None si se deja como está, o {"nuevos": [el nombre de cada átomo de r], "mapa": {nombre del
    PDB: nombre del fichero} de los que cambian, "rmsd", "simetrias", "invertidos": [los centros, por su nombre del
    PDB, con la otra mano que en el fichero]}. ValueError (el texto, en inglés) si no se puede.

    Lo que tleap montaba antes no para ahora: con los nombres del fichero (todos los del ligando están en él y no
    se repiten) solo se toca el caso malo, los mismos nombres en otros átomos, y solo si se ve con seguridad (los
    elementos del fichero se saben, y los átomos se emparejan por sus enlaces de otra forma que por sus nombres, o
    un H está en otro pesado que el de su nombre). Si no se puede saber (un tipo que no dice el elemento, enlaces
    por distancia que no cuadran), se deja como está. Con otros nombres (tleap no los casaba) hay que emparejar:
    error si no es la misma molécula, le faltan pesados, trae más H en un átomo que el fichero (los H cuentan al
    elegir entre las simetrías: el O con H de un ácido es el OH del fichero), es ambiguo o no se saben los elementos"""
    import grafo_mol
    at_p = plantilla["atomos"]
    nombres_p = {a["nombre"] for a in at_p}
    pes = [a for a in r["atomos"] if not _es_h(a)]
    hs = [a for a in r["atomos"] if _es_h(a)]
    nombres = [a["nombre"] for a in r["atomos"]]
    suyos = len(set(nombres)) == len(nombres) and all(n in nombres_p for n in nombres)
    seguros = all(a["elemento"] for a in at_p)  # los elementos del fichero se saben
    if not seguros:
        if suyos:
            return None
        dudosos = sorted({a["tipo"] for a in at_p if not a["elemento"]})
        raise ValueError("makep cannot tell the element of the atoms of the file with type "
                         f"{', '.join(dudosos[:6])}{' ...' if len(dudosos) > 6 else ''}")
    vec_p = {i: set() for i in range(len(at_p))}
    for i, j in plantilla["enlaces"]:
        vec_p[i].add(j)
        vec_p[j].add(i)
    n_p = sum(1 for a in at_p if not _es_h(a))
    if suyos:
        # los mismos nombres en los mismos átomos: los enlaces por distancia entre sus pesados son los del fichero
        # entre ellos, y cada H está en el pesado al que lo une el fichero. Entonces, nada (ni se empareja: con
        # simetrías podría dar otro reparto igual de bueno de los mismos nombres)
        _, vec = grafo_mol.enlazados_por_distancia(pes)
        en_pdb = {frozenset((pes[i]["nombre"], pes[j]["nombre"])) for i in range(len(pes)) for j in vec[i]}
        presentes = {a["nombre"] for a in pes}
        en_fichero = {frozenset((at_p[i]["nombre"], at_p[j]["nombre"])) for i, j in plantilla["enlaces"]
                      if at_p[i]["nombre"] in presentes and at_p[j]["nombre"] in presentes}
        unidos_a = {a["nombre"]: {at_p[k]["nombre"] for k in vec_p[i]} for i, a in enumerate(at_p)}
        h_en_su_sitio = not pes or all(
            min(pes, key=lambda a: distancia(a, h))["nombre"] in unidos_a[h["nombre"]] for h in hs)
        if en_pdb == en_fichero and h_en_su_sitio:
            return None
    # cuántos H trae cada pesado, y cuántos tiene cada átomo del fichero: un emparejamiento vale si cada pesado cae
    # en un átomo con al menos sus H
    h_de = {}
    for h in hs:
        padre = min(pes, key=lambda a: distancia(a, h)) if pes else None
        h_de[id(padre)] = h_de.get(id(padre), 0) + 1
    h_p = {i: sum(1 for k in vec_p[i] if _es_h(at_p[k])) for i in range(len(at_p))}

    def emparejar(con_h=True):
        ultimo = None
        for cambiados in (False, True):  # (la segunda, con los CL... y BR... de un PDB sin columna de elemento)
            con_el = _elementos_pdb(pes, cambiados)
            if cambiados and con_el == _elementos_pdb(pes):
                break
            try:
                return grafo_mol.emparejar(
                    con_el, at_p, enlaces_b=plantilla["enlaces"],
                    clase_b=[(a["tipo"], round(a["carga"], 6)) for a in at_p],
                    filtro=(lambda m: all(h_de.get(id(pes[i]), 0) <= h_p[j] for i, j in m.items()))
                    if con_h and hs else None)
            except grafo_mol.SinEmparejar as ex:
                ultimo = ultimo if ultimo is not None and ex.motivo == "distinta" else ex
        raise ultimo
    try:
        if len(pes) != n_p:
            raise grafo_mol.SinEmparejar("distinta", f"it has {len(pes)} heavy atoms in the structure and {n_p} in "
                                         "the file (makep renames only a complete copy)")
        e = emparejar()
    except grafo_mol.SinEmparejar as ex:
        if suyos:
            return None  # sus nombres son los del fichero y no se ve otra cosa con seguridad: como antes
        if ex.motivo == "filtro":  # sin los H sí se emparejan: qué átomo trae más H que su pareja
            e = emparejar(con_h=False)
            for i, j in e["mapa"].items():
                if h_de.get(id(pes[i]), 0) > h_p[j]:
                    raise ValueError(f"it has more H on {pes[i]['nombre']} in the structure than "
                                     f"{at_p[j]['nombre']} has in the file (another protonation)")
        raise ValueError(str(ex))
    de_pesado = {id(pes[i]): j for i, j in e["mapa"].items()}
    # los H, con el ligando superpuesto sobre el fichero (los pesados): cada uno, el H del fichero de su sitio
    xyz_h = None
    if hs and len(pes) >= 3:
        rot, t, _ = superponer([[a["x"], a["y"], a["z"]] for a in pes],
                               [[at_p[de_pesado[id(a)]][k] for k in "xyz"] for a in pes])
        xyz_h = {id(h): [sum(rot[i][j] * h["xyz"[j]] for j in range(3)) + t[i] for i in range(3)] for h in hs}
    try:
        mapa_h = _nombres_h(r, pes, hs, at_p, vec_p, de_pesado, xyz_h)
    except ValueError:
        if suyos:
            return None
        raise
    nuevo_de = {id(a): at_p[j]["nombre"] for a in pes for j in [de_pesado[id(a)]]}  # (por átomo, no por nombre)
    nuevos = [mapa_h[id(a)] if _es_h(a) else nuevo_de[id(a)] for a in r["atomos"]]
    if nuevos == nombres:
        return None
    return {"nuevos": nuevos, "rmsd": e["rmsd"], "simetrias": e["simetrias"],
            "invertidos": [pes[i]["nombre"] for i in e["invertidos"]],
            "mapa": {a["nombre"]: n for a, n in zip(r["atomos"], nuevos) if a["nombre"] != n}}


def renombres_parametros(c, lista, carpeta=".", solo=None):
    """Los ligandos que se montan con un mol2 o un lib de [parameters] (ficheros dados, no bcc / resp / mcpb) cuyos
    nombres de átomo no son los del fichero, con el nombre del fichero para cada átomo: ([{"resn", "clave",
    "fichero", "nuevos": [el nombre de cada átomo de r, en su orden], "mapa": {nombre del PDB: nombre nuevo} de los
    que cambian, "rmsd", "simetrias", "invertidos"}], [errores, en inglés]). solo: los ligandos (resn) que se
    miran, None todos. El portal lo mira antes de enviar el build (los errores) y el build los renombra
    (aplicar_renombres): los dos ven lo mismo"""
    res, errores, plantillas = [], [], {}
    try:  # los de un sitio de MCPB.py: su site.json y sus plantillas llevan los nombres del PDB
        en_mcpb = {k for gr in grupos_mcpb(c, lista) for k in gr["residuos"]}
    except (ValueError, KeyError):
        en_mcpb = set()
    for r in lista:
        if r["tipo"] not in ("ligando", "aditivo") or not en_sistema(c, r) or (solo and r["resn"] not in solo):
            continue
        valor = (c.get("parameters") or {}).get(r["resn"], "")
        if metodo_parametros(valor) or valor.strip().lower() in ("", "mcpb", "missing"):
            continue
        if r["resn"] not in plantillas:
            plantillas[r["resn"]] = (None, None)
            for f in valor.split():
                pl = leer_plantilla(os.path.join(carpeta, f), r["resn"])
                if pl:
                    plantillas[r["resn"]] = (f, pl)
                    break
        fichero, pl = plantillas[r["resn"]]
        if not pl:
            continue
        try:
            x = renombre_plantilla(r, pl)
        except ValueError as e:
            errores.append(f"[parameters] {r['resn']}: the atom names of {r['resn']} {r['clave']} are not those of "
                           f"{fichero}, and makep cannot match its atoms with those of the file: {e}. Give the "
                           "ligand the atom names of the file (or the file those of the ligand)")
            continue
        if x and r["clave"] in en_mcpb:
            errores.append(f"[parameters] {r['resn']}: the atom names of {r['resn']} {r['clave']} are not those of "
                           f"{fichero}, and it is in a metal site of MCPB.py, where makep does not rename it. Give "
                           "the ligand the atom names of the file (or the file those of the ligand)")
        elif x:
            res.append(dict(x, resn=r["resn"], clave=r["clave"], fichero=fichero))
    return res, errores


def aplicar_renombres(c, lista, renombres):
    """Pone a los ligandos de lista los nombres de su fichero de [parameters] (renombres_parametros) y los lleva a
    los átomos de [bonds] de c (los dos, cambiados aquí). Cada átomo guarda el suyo en "nombre_pdb" """
    por_clave = {x["clave"]: x for x in renombres}
    for r in lista:
        x = por_clave.get(r["clave"])
        if x and len(x["nuevos"]) == len(r["atomos"]):
            for a, n in zip(r["atomos"], x["nuevos"]):
                if a["nombre"] != n:
                    a["nombre_pdb"], a["nombre"] = a["nombre"], n

    def lado(texto):
        clave, _, at = texto.partition("@")
        return f"{clave}@{por_clave[clave]['mapa'].get(at, at)}" if clave in por_clave else texto
    c["bonds"] = {lado(a): lado(b) for a, b in (c.get("bonds") or {}).items()}


def texto_renombre(x, maximo=4):
    """'9LI A:201: 15 atoms take the names of mine.mol2 (C1 -> C41, CL1 -> CL41, C2 -> C42, CL2 -> CL42 ...)'"""
    pares = list(x["mapa"].items())
    return (f"{x['resn']} {x['clave']}: {len(pares)} atom{'s' if len(pares) != 1 else ''} take"
            f"{'s' if len(pares) == 1 else ''} the name{'s' if len(pares) != 1 else ''} of {x['fichero']} ("
            + ", ".join(f"{a} -> {b}" for a, b in pares[:maximo]) + (" ..." if len(pares) > maximo else "") + ")"
            # un centro con la otra mano que en el fichero: se monta como está en la estructura, y se dice
            + (f". WARNING: {', '.join(x['invertidos'][:6])}{' ...' if len(x['invertidos']) > 6 else ''} "
               f"{'has' if len(x['invertidos']) == 1 else 'have'} the other hand in the structure than in the file "
               "(another stereoisomer?)" if x.get("invertidos") else ""))


# El leaprc de los modificados que monta Amber, por campo de fuerzas (MODIFICADOS_AMBER)
LEAPRC_MODIFICADOS = {("phosaa", "ff19SB"): "leaprc.phosaa19SB", ("phosaa", "ff14SB"): "leaprc.phosaa14SB",
                      ("phosaa", "ff14SBonlysc"): "leaprc.phosaa14SB", ("modAA", "ff19SB"): "leaprc.protein.ff19SB_modAA",
                      ("modAA", "ff14SB"): "leaprc.protein.ff14SB_modAA"}


def leaprc_modificados(nombres, ff):
    """Los leaprc que necesitan los aminoácidos modificados de nombres con ese campo de fuerzas, y los que ese campo no
    tiene: ([leaprc], [nombres sin leaprc])"""
    leaprc, sin = [], []
    for n in sorted(set(nombres)):
        fam = MODIFICADOS_AMBER.get(n, (None,))[0]
        if fam is None:
            continue
        f = LEAPRC_MODIFICADOS.get((fam, ff))
        if f is None:
            sin.append(n)
        elif f not in leaprc:
            leaprc.append(f)
    return leaprc, sin


# Revisión de campos de fuerzas: combinaciones que se montan pero no se ajustaron juntas
AGUA_DEL_CAMPO = {"ff19SB": ("opc", "ff19SB was fitted and tested with OPC water (Tian et al. 2020)"),
                  "ff15ipq": ("spceb", "ff15ipq was fitted with SPC/Eb water (water = spceb)")}
# Los leaprc.water.<agua> sin frcmod.ions1lm (los monovalentes de Li y Merz): sin Lennard-Jones para Cu+ y Ag+
SIN_CU1_AG = ("spce", "spceb", "tip4pew")


# La temperatura de transición de fase (gel - fluido, K) de los lípidos de Lipid21 que la tienen cerca de la de las
# dinámicas (makep replicas, 300 K por defecto): por debajo de Tm + 10 K la bicapa puede pasar a gel (Marsh, Handbook of
# Lipid Bilayers). Los insaturados de siempre (POPC 271 K, DOPC 256 K) quedan lejos
TM_LIPIDOS = {"DPPC": 314, "DMPC": 297, "DSPC": 328, "POPE": 298, "DPPE": 337, "DMPE": 323, "PSM": 314, "DPPG": 314,
              "DMPG": 296, "DPPS": 327, "DMPS": 308}
T_DINAMICA = 300  # K: la de makep replicas si no se da otra (--temperature)


def avisos_conf(c, carpeta="."):
    """Avisos (no errores) de una configuración efectiva: el campo de fuerzas con un agua con la que no se ajustó,
    ff14SBonlysc (el de disolvente implícito) en agua, otro modelo de un conjunto de RMN que el del review (su
    propuesta de [protonation], [flips] y [bonds] es de ese), un ligando = yes con todas sus copias en remove o un
    sitio de [metals] con su metal en remove (también de una configuración de la que sin_ligandos_en_remove ya lo
    quitó: con_apartados)"""
    g = c["general"]
    ff, agua = g.get("force_field"), g.get("water")
    res = []
    c = con_apartados(c)
    for k, (donde, claves) in ligandos_en_remove(c, carpeta).items():
        res.append(f"{k} = yes but {donde}: nothing of {k} is built")
        res += [f"[bonds] {a} = {b} is not built either, without {k}" for a, b in enlaces_de_claves(c, claves)]
    res += [f"[metals] {k} = {c['metals'][k]} "
            f"but {k} is in remove: the site is not built" for k in metales_en_remove(c)]
    if ff in AGUA_DEL_CAMPO and agua != AGUA_DEL_CAMPO[ff][0]:
        res.append(f"force_field = {ff} with water = {agua}: {AGUA_DEL_CAMPO[ff][1]}")
    if ff == "ff14SBonlysc":
        res.append("force_field = ff14SBonlysc is ff14SB with only its side-chain changes, meant for implicit solvent "
                   "(GB). makep builds the system in water: ff14SB or ff19SB")
    try:
        mem = leer_membrana(g.get("membrane"))
    except ValueError:
        mem = None
    if mem and agua and agua != "tip3p":
        # Lipid21 se ajustó con TIP3P; ff19SB, con OPC: con membrana, uno de los dos va con un agua que no es la suya
        res.append(f"membrane = {g['membrane']} with water = {agua}: Lipid21 was fitted with TIP3P, and with {agua} its "
                   "area per lipid, thickness and order parameters have not been checked yet (makep submit-membrane "
                   "gives them: compare them with experiment). water = tip3p is the water of Lipid21 (and not the one "
                   "ff19SB was fitted with)")
    if mem:
        total = sum(float(x) for x in mem[1])
        for lip, prop in zip(*mem):
            tm = TM_LIPIDOS.get(lip.upper())
            if tm and float(prop) / total >= 0.5 and T_DINAMICA < tm + 10:
                res.append(f"membrane = {g['membrane']}: {lip} has its gel-fluid transition at ~{tm} K, and the runs "
                           f"go at {T_DINAMICA} K by default (makep replicas --temperature): below Tm + 10 K the bilayer "
                           f"can turn to gel. A temperature of {tm + 10} K or more, or a mixture with a lower Tm")
    fte = review_del_build(carpeta, g.get("pdb"))[0].get("fuente") or {}
    modelo = str(g.get("model") or "").strip() or "1"
    if fte.get("modelo_nmr") is not None and modelo != str(fte["modelo_nmr"]) \
            and len(modelos(os.path.join(carpeta, g.get("pdb") or ""))) > 1:  # no el _transplant.pdb (uno)
        res.append(f"model = {modelo} is built, and the review was of model {fte['modelo_nmr']}: its proposal "
                   f"([protonation], [flips], [bonds]) is of that model. To review this one: makep system review "
                   f"{g.get('pdb')} --model {modelo}")
    return res


def leer_caps_seguro(valor):
    """leer_caps sin el error de un valor mal escrito (lo dice comprobar_conf): [] si no se lee"""
    try:
        return leer_caps(valor)
    except ValueError:
        return []


def caps_de_conf(valor, resn):
    """¿Pone el build caps con ese nombre por caps = ...? ACE en los N (A:N, termini, gaps), NME en los C"""
    caps = leer_caps_seguro(valor)
    lado = {"ACE": ":N", "NME": ":C"}.get(resn)
    return bool(lado) and any(x in ("gaps", "termini") or x.endswith(lado) for x in caps)


def errores_caps_ligando(c, lista):
    """
    [ligands] ACE (o NME) de un sistema cuyos ACE son caps de la cadena (los que ya trae el PDB, tipo "cap", o los de
    caps =): los caps entran siempre, así que [ligands] ACE = no acababa en verify, tras el tleap entero ("[ligands]
    ACE = no, and it is in the topology"), y ACE = yes cargaba sus parámetros sobre los de Amber. Lo escribía el review
    de antes en un frame de una dinámica (el ACE de makep como ligando covalente, con [parameters] ACE = missing).
    Con un ligando de verdad con ese nombre y = yes, nada (entra con sus parámetros, y los caps con los de Amber)
    """
    errores = []
    caps_valor = c["general"].get("caps")
    for res, valor in c["ligands"].items():
        if res not in CAPS_PDB:
            continue
        del_pdb = [r["clave"] for r in lista if r["resn"] == res and r["tipo"] == "cap" and en_sistema(c, r)]
        de_conf = caps_de_conf(caps_valor, res)
        if not del_pdb and not de_conf:
            continue
        if valor == "yes" and any(r["resn"] == res and r["tipo"] in ("ligando", "aditivo") for r in lista):
            continue
        donde = []
        if del_pdb:
            donde.append(f"{', '.join(del_pdb[:3])}" + (f" and {len(del_pdb) - 3} more" if len(del_pdb) > 3 else "")
                         + " of the PDB")
        if de_conf:
            donde.append(f"the caps of caps = {caps_valor}")
        lineas = f"[ligands] {res} = {valor}"
        if c["parameters"].get(res):
            lineas += f" and [parameters] {res} = {c['parameters'][res]}"
        errores.append(f"{lineas}: {res} is a cap of the chain here ({' and '.join(donde)}), not a ligand, and "
                       f"the caps are always built with the parameters of Amber: remove "
                       f"{'those lines' if c['parameters'].get(res) else 'that line'} (a review of before wrote "
                       "them, makep system review does not now)")
    return errores


# Los estados que Amber no tiene en un extremo de cadena sin cap: ni aminont12/aminoct12 (las de ff19SB, ff14SB y
# ff14SBonlysc) ni phosaa19SB traen un NASH, NGLH, NLYN, NCYM, NHYP o un fosfoaminoácido de extremo (aminont15ipq y
# aminoct15ipq, las de ff15ipq, sí los neutros). tleap montaba el residuo de dentro de la cadena junto al extremo
# cargado, y solo lo veía verify tras el tleap entero, como una carga que no es la suya
FOSFATADOS = {"SEP", "TPO", "PTR", "S1P", "T1P", "Y1P"}
SIN_EXTREMO = {"N": {"ASH", "GLH", "LYN", "CYM", "HYP"} | FOSFATADOS, "C": {"ASH", "GLH", "LYN", "CYM"} | FOSFATADOS}
SIN_EXTREMO_15IPQ = {"N": {"LYN", "HYP"} | FOSFATADOS, "C": {"HYP"} | FOSFATADOS}
ESTANDAR_EXTREMO = {"ASH": "ASP", "GLH": "GLU", "LYN": "LYS", "CYM": "CYS"}


def extremos_sin_cap(c, lista):
    """Los extremos de los tramos de proteína que monta el build sin un cap: [(residuo, lado N o C, hueco)] (hueco: da
    a un hueco de la cadena, no al final). Los caps de caps = (termini, gaps, A:N) y los que ya trae el PDB (tipo cap)
    cierran el suyo"""
    prot = proteina_montada(c, lista)
    caps = leer_caps_seguro(c["general"].get("caps"))
    del_pdb = {(r["cap_de"], r["lado"]) for r in lista if r["tipo"] == "cap" and en_sistema(c, r)}
    cortes = {(a, b) for a, b, _ in huecos(prot)}
    res = []
    for i, r in enumerate(prot):
        for lado, vecino in (("N", prot[i - 1] if i else None), ("C", prot[i + 1] if i + 1 < len(prot) else None)):
            hueco = vecino is not None and vecino["cadena"] == r["cadena"]
            if hueco and ((vecino["clave"], r["clave"]) if lado == "N" else (r["clave"], vecino["clave"])) not in cortes:
                continue  # sigue la cadena
            if (r["clave"], lado) in del_pdb or ("gaps" in caps if hueco else
                                                 "termini" in caps or f"{r['cadena']}:{lado}" in caps):
                continue
            res.append((r, lado, hueco))
    return res


def estados_sin_extremo(c, lista):
    """Los residuos de un extremo sin cap con un estado que Amber no tiene ahí (SIN_EXTREMO): [{"clave", "lado",
    "hueco", "estado", "de": protonation / mutations / pdb, "cadena"}]"""
    sin = SIN_EXTREMO_15IPQ if c["general"].get("force_field") == "ff15ipq" else SIN_EXTREMO
    res = []
    for r, lado, hueco in extremos_sin_cap(c, lista):
        mut = objetivo_mutacion(c.get("mutations", {}).get(r["clave"], ""))
        prot = c.get("protonation", {}).get(r["clave"])
        estado, de = ((prot, "protonation") if prot else (mut[0], "mutations") if mut else (r["resn"], "pdb"))
        if estado in sin[lado]:
            res.append({"clave": r["clave"], "lado": lado, "hueco": hueco, "estado": estado, "de": de,
                        "cadena": r["cadena"]})
    return res


def texto_sin_extremo(x, ff):
    """El error de un estado que Amber no tiene en un extremo sin cap (estados_sin_extremo)"""
    fuente = {"protonation": f"[protonation] {x['clave']} = {x['estado']}",
              "mutations": f"[mutations] {x['clave']} = {x['estado']}"}.get(x["de"], f"{x['clave']} {x['estado']} "
                                                                                  "in the PDB")
    donde = (f"the {'N' if x['lado'] == 'N' else 'C'}-terminal end of a gap of chain {x['cadena']}" if x["hueco"] else
             f"the {'N' if x['lado'] == 'N' else 'C'}-terminal end of chain {x['cadena']}")
    std = ESTANDAR_EXTREMO.get(x["estado"])
    cap = "caps = gaps" if x["hueco"] else f"caps = {x['cadena']}:{x['lado']}"
    return (f"{fuente}: {x['clave']} is {donde}, without a cap, and {ff} has no {x['lado']}-terminal {x['estado']} "
            "(tleap would build the residue of the middle of a chain next to a charged end)."
            + (f" Use {std} there, or a cap ({cap})" if std else f" Put a cap there ({cap})"))


def residuos_min_free(c, lista):
    """(los residuos de proteína de lista que nombra [general] min_free y entran en el sistema, errores): cada parte
    de min_free tiene que dar algún aminoácido que se monta (ni un ligando, ni uno que quita remove o chains)"""
    try:
        rangos = leer_remove(c["general"].get("min_free"), "min_free")
    except ValueError:
        return [], []  # ya lo dice comprobar_conf
    res, errores = [], []
    for x in rangos:
        suyos = [r for r in lista if quitado(r, [x])]
        nombre = f"{x[0]}:{x[1]}" + (f"-{x[2]}" if x[2] != x[1] else getattr(x, "icode", None) or "")
        if not suyos:
            errores.append(f"min_free = {nombre}: there is no such residue in the PDB")
        elif not any(r["tipo"] == "proteina" for r in suyos):
            errores.append(f"min_free = {nombre}: {suyos[0]['resn']} is not an amino acid (min_free frees side "
                           "chains of the protein)")
        elif not any(r["tipo"] == "proteina" and en_sistema(c, r) for r in suyos):
            errores.append(f"min_free = {nombre}: it is not built (chains or remove leave it out)")
        res += [r for r in suyos if r["tipo"] == "proteina" and en_sistema(c, r) and r not in res]
    return res, errores


def min_free_top(c, lista, numeracion):
    """Los números en el top de los residuos de min_free (residuos_min_free), con la numeración del build
    (numbering.txt, utils.leer_numeracion: {número: (clave, nombre)}): [(número, clave, nombre)]. Los que el build no tiene, fuera"""
    de_clave = {clave: (n, resn) for n, (clave, resn) in numeracion.items()}
    return [(de_clave[r["clave"]][0], r["clave"], de_clave[r["clave"]][1])
            for r in residuos_min_free(c, lista)[0] if r["clave"] in de_clave]


def comprobar_contra_pdb(c, lista, estado=None):
    """Errores de la configuración que solo se ven con el PDB: residuos de [protonation]/[bonds] que no existen o
    no son de ese tipo, ligandos de [ligands] que no están, cadenas que no hay, residuos de min_free que no son
    aminoácidos que se montan. estado: el de c (los errores dicen cómo arreglarlo en él). Un ligando = yes con todas
    sus copias en remove no es un error (avisos_conf lo dice): se queda en c sin sus [parameters] ni sus [bonds]
    (sin_ligandos_en_remove). Con ellos, el build paraba al no encontrar ninguna copia. Ni un sitio de [metals] con su
    metal en remove: se quita de c"""
    sin_ligandos_en_remove(c, lista)
    errores = residuos_min_free(c, lista)[1]
    por_clave = {r["clave"]: r for r in lista}
    mutados = {}
    for clave, nombre in c.get("mutations", {}).items():
        r, obj = por_clave.get(clave), objetivo_mutacion(nombre)
        if r is None:
            errores.append(f"[mutations] {clave}: there is no such residue in the PDB")
        elif r["tipo"] != "proteina":
            errores.append(f"[mutations] {clave}: {r['resn']} is not an amino acid")
        elif obj and obj[1] == BASE.get(r["resn"], r["resn"]):  # antes se aceptaba (y methods.txt decía ASP -> ASP)
            errores.append(f"[mutations] {clave} = {nombre}: {clave} is already {r['resn']}, remove the line"
                           + (f" (its protonation state goes in [protonation]: {clave} = {obj[0]})"
                              if obj[0] != obj[1] else ""))
        elif obj:
            mutados[clave] = obj[1]
            prot = c["protonation"].get(clave)
            if obj[0] != obj[1] and prot and prot != obj[0]:
                errores.append(f"[mutations] {clave} = {obj[0]} and [protonation] {clave} = {prot}: keep only one")
    for clave, nombre in c["protonation"].items():
        r = por_clave.get(clave)
        base = mutados.get(clave) or (BASE.get(r["resn"], r["resn"]) if r else None)
        if r is None:
            errores.append(f"[protonation] {clave}: there is no such residue in the PDB")
        elif nombre not in ESTADOS.get(base, []):
            errores.append(f"[protonation] {clave} = {nombre}, but that residue is "
                           + (f"{base} ([mutations])" if clave in mutados else r["resn"]))
    ff = c["general"].get("force_field", "ff19SB")
    errores += [texto_sin_extremo(x, ff) for x in estados_sin_extremo(c, lista)]
    for x in copias_superpuestas(lista, todos=True):  # cada par de los que ocupan un sitio, no solo los de remove
        if not (en_sistema(c, x["queda"]) and en_sistema(c, x["sobra"])):
            continue
        if x["queda"]["resn"] == x["sobra"]["resn"]:
            errores.append(f"{texto_copia(x)}: the two would be built on top of each other. Keep one: remove = "
                           f"{x['sobra']['clave']}")
        else:
            errores.append(f"{texto_copia(x)}, and both are in the system (on top of each other). Keep one: remove "
                           f"= {x['sobra']['clave']}, or {x['queda']['clave']} to build {x['sobra']['resn']} "
                           f"{x['sobra']['clave']}")
    for clave, valor in c.get("flips", {}).items():  # cadenas laterales giradas 180° (tautomeros.py)
        r = por_clave.get(clave)
        base = BASE.get(r["resn"], r["resn"]) if r else None
        if valor not in ("yes", "no"):
            errores.append(f"[flips] {clave} = {valor}: yes / no")
        elif r is None:
            errores.append(f"[flips] {clave}: there is no such residue in the PDB")
        elif base in GIROS_CARBOXILO and valor == "yes" and c["protonation"].get(clave) not in ("ASH", "GLH"):
            # (cómo arreglarlo: un [flips] de la base vale en un estado con ASH/GLH y no en otro con ASP/GLU, y el
            # del estado se quita con su propio [state X: flips], que acepta "no")
            cargado = "ASH" if base == "ASP" else "GLH"
            errores.append(f"[flips] {clave}: the two O of {r['resn']} are swapped only to choose which one carries "
                           f"the H of an ASH or GLH, and [protonation] does not say {clave} = {cargado}. Set "
                           f"{clave} = {cargado}, or {clave} = no in [flips]"
                           + (f", or, if that flip is for the states with {cargado}, add [state {estado}: flips] with "
                              f"{clave} = no" if estado else ""))
        elif base not in GIROS and base not in GIROS_CARBOXILO:
            errores.append(f"[flips] {clave}: {r['resn']} cannot be flipped (only HIS, ASN, GLN, and ASH or GLH)")
        elif valor == "yes" and clave in mutados:
            errores.append(f"[flips] {clave}: it is in [mutations]: remove one of the two")
        elif valor == "yes" and not all(x in {a["nombre"] for a in r["atomos"]}
                                        for p in GIROS.get(base) or GIROS_CARBOXILO[base] for x in p):
            errores.append(f"[flips] {clave}: {r['resn']} lacks atoms of its side chain (tleap rebuilds them): "
                           "nothing to flip")
    for a, b in c["bonds"].items():
        for lado in (a, b):
            clave, at = lado.split("@") if "@" in lado else (lado, "")
            r = por_clave.get(clave)
            if r is None:
                errores.append(f"[bonds] {lado}: there is no such residue in the PDB")
            elif at and at not in {x["nombre"] for x in r["atomos"]}:
                errores.append(f"[bonds] {lado}: {r['resn']} {clave} has no atom {at}")
            elif r["tipo"] in ("ligando", "aditivo") and c["ligands"].get(r["resn"]) != "yes":
                errores.append(f"[bonds] {a} = {b}: {r['resn']} {clave} is not built ([ligands] {r['resn']} = "
                               f"{c['ligands'].get(r['resn'], 'not listed')}): remove this line")
        # los dos átomos lejos en el PDB (otro residuo, otro átomo): tleap los enlazaba igual y la minimización los
        # juntaba arrastrando lo de alrededor (consejo del 10/11/2026)
        atomos = [atomo(por_clave[x.split("@")[0]], x.split("@")[1]) if "@" in x and x.split("@")[0] in por_clave
                  else None for x in (a, b)]
        if all(atomos) and distancia(*atomos) > ENLACE_LEJOS:
            errores.append(f"[bonds] {a} = {b}: the two atoms are {distancia(*atomos):.1f} A apart in the PDB (a "
                           "bond is about 2 A). Another residue or atom? tleap would bond them anyway and the "
                           "minimization would pull them together: fix the line or remove it")
        # un lado que chains o remove dejan fuera y el otro no: antes la línea se saltaba y la otra Cys quedaba como CYX
        # sin su pareja (1PPB con chains = H: el SG de la H:122 solo con su CB). Con los dos fuera no hace nada (la
        # cadena B de 2REG con chains = A)
        extremos = [por_clave.get(x.split("@")[0]) for x in (a, b)]
        fuera = [r for r in extremos if r and r["tipo"] not in ("ligando", "aditivo") and not en_sistema(c, r)]
        if len(fuera) == 1 and all(extremos):
            errores.append(f"[bonds] {a} = {b}: {fuera[0]['resn']} {fuera[0]['clave']} is not built (chains or remove "
                           "leave it out) and the other one is: remove this line, or build that residue")
    errores += errores_covalentes(c, lista)
    errores += errores_sin_decidir(c, lista)
    # Aminoácidos modificados que Amber no monta (KCX, CSO...): como su padre ([mutations]) o con sus parámetros
    for r in lista:
        if (r["tipo"] == "proteina" and r["resn"] in MODIFICADOS and r["resn"] not in MODIFICADOS_AMBER
                and r["clave"] not in mutados and not c["parameters"].get(r["resn"]) and en_sistema(c, r)):
            errores.append(f"{r['clave']} {r['resn']} is a modified amino acid that Amber cannot build: [mutations] "
                           f"{r['clave']} = {MODIFICADOS[r['resn']]} builds it as its parent amino acid (the "
                           f"modification is lost), or give its parameters in [parameters] {r['resn']} = ...")
    _, sin = leaprc_modificados([r["resn"] for r in lista if r["tipo"] == "proteina" and r["clave"] not in mutados
                                 and not (r["resn"] == "MSE" and c["general"].get("mse_to_met", "yes") == "yes")
                                 and en_sistema(c, r)],
                                c["general"].get("force_field", "ff19SB"))
    if sin:
        errores.append(f"{', '.join(sin)}: modified amino acids that Amber has for ff19SB and ff14SB, not for "
                       f"{c['general'].get('force_field')}")
    nombres = {r["resn"] for r in lista}
    for res in c["ligands"]:
        if res not in nombres:
            errores.append(f"[ligands] {res}: not in the PDB")
    errores += errores_caps_ligando(c, lista)
    # [parameters] X = missing de algo que entra sin ser un ligando de [ligands] (un cap, un aminoácido modificado, un
    # ion): el build lo cargaría como fichero. Los de [ligands] X = yes ya los dice comprobar_conf
    con_caps = bool(leer_caps_seguro(c["general"].get("caps")))
    for res, valor in c["parameters"].items():
        if "missing" not in valor.lower().split() or c["ligands"].get(res) in ("yes", "no"):
            continue
        dentro = [r for r in lista if r["resn"] == res and r["tipo"] not in ("agua",) and en_sistema(c, r)]
        if dentro or (res in CAPS_PDB and con_caps):
            errores.append(f"[parameters] {res} = {valor}: {res} is built"
                           + (f" ({dentro[0]['clave']}" + (f" and {len(dentro) - 1} more" if len(dentro) > 1 else "")
                              + ")" if dentro else " (the caps of caps =)")
                           + " and 'missing' is not a file: remove the line" + (" (Amber has it)" if res in CAPS_PDB
                                                                                 else "") + ", or give its files")
    for clave in mutados:
        if any(lado.split("@")[0] == clave for par in c["bonds"].items() for lado in par):
            errores.append(f"[mutations] {clave}: it is in [bonds] (a disulfide?): remove that bond first")
    hay_cadenas = {r["cadena"] for r in lista}
    try:
        for x in leer_remove(c["general"].get("remove")):
            cad, a, b = x
            if not any(quitado(r, [x]) and r["tipo"] != "agua" for r in lista):
                errores.append(f"remove: there is no residue {cad}:{a}{x.icode or ''}" + (f"-{b}" if b != a else "")
                               + " in the PDB")
        for cap in leer_caps(c["general"].get("caps")):
            if ":" in cap and cap.split(":")[0] not in hay_cadenas:
                errores.append(f"caps: there is no chain {cap.split(':')[0]} in the PDB")
    except ValueError:
        pass  # ya lo dice comprobar_conf
    errores += comprobar_metales(c, lista)
    if c["general"].get("chains", "all") != "all":
        hay = {r["cadena"] for r in lista}
        for x in c["general"]["chains"].split(","):
            if x.strip() not in hay:
                errores.append(f"chains: there is no chain {x.strip()} in the PDB (there are {', '.join(sorted(hay))})")
    agua = c["general"].get("water")
    if agua in SIN_CU1_AG:  # antes tleap paraba en el nodo: "could not find vdW (Cu+)"
        for r in lista:
            enlazado = (c.get("metals") or {}).get(r["clave"], "").split()[:1] == ["mcpb"]
            if r["tipo"] == "ion" and r["resn"] in ("CU1", "AG") and not enlazado and en_sistema(c, r):
                errores.append(f"{r['resn']} {r['clave']}: leaprc.water.{agua} has no Lennard-Jones parameters for "
                               f"{'Cu+' if r['resn'] == 'CU1' else 'Ag+'} (tleap would stop). water = tip3p or opc, "
                               f"or [metals] {r['clave']} = mcpb, or crystal_ions = no")
    return errores


# ------------------------------------------------------------------------------------------------ metales
# Elementos metálicos (los átomos que forman sitios con la proteína). Los alcalinos solo como iones (nonbonded)
ELEMENTOS_METAL = {"LI", "NA", "K", "RB", "CS", "MG", "CA", "SR", "BA", "AL", "GA", "TI", "V", "CR", "MN", "FE", "CO",
                   "NI", "CU", "ZN", "MO", "W", "CD", "HG", "PD", "PT", "AG", "AU"}
ALCALINOS = {"LI", "NA", "K", "RB", "CS"}
# Clusters de hierro y azufre que makep sabe partir para MCPB.py, con su carga por defecto (la de reposo, oxidada):
# [4Fe-4S]2+, [2Fe-2S]2+, [3Fe-4S]+
CLUSTERS = {"SF4": 2, "FES": 2, "F3S": 1}
CORTE_METAL = 2.8    # Å: un N, O o S de otro residuo a esto o menos de un metal lo coordina (el cut_off de MCPB.py,
#                      que compara con <=: gene_model_files.py; antes unos sitios con < y otros con <=)
# Å: un dador entre CORTE_METAL y esto no se une, y review.txt lo dice (una His a 2,85 Å quedaba fuera sin
# decirlo). No en un sitio alcalino ni lo que ya une el metal por otro átomo
CASI_METAL = 3.2
# Un metal de un cluster sin nada a CORTE_METAL: las cadenas laterales que podrían unirlo y a menos de cuánto están
# (un dador mal colocado: un trasplante desde una plantilla mal coordinada, un modelo hecho sin el cluster)
CERCA_SIN_LIGANDO = 5.0
DADORES_CLUSTER = {("CYS", "SG"), ("HIS", "ND1"), ("HIS", "NE2"), ("ASP", "OD1"), ("ASP", "OD2"), ("GLU", "OE1"),
                   ("GLU", "OE2"), ("SER", "OG")}
# Estado de oxidación de cada ion del PDB (FE es Fe3+ en el CCD y FE2 Fe2+, CU Cu2+ y CU1 Cu+)
CARGA_ION = {"FE": 3, "FE2": 2, "ZN": 2, "CU": 2, "CU1": 1, "MN": 2, "MN3": 3, "CO": 2, "3CO": 3, "NI": 2, "3NI": 3,
             "MG": 2, "CA": 2, "CD": 2, "HG": 2, "SR": 2, "BA": 2, "NA": 1, "K": 1, "LI": 1, "AL": 3, "PD": 2,
             "PT": 2, "AG": 1, "AU": 1, "V": 3, "CR": 3,
             # la carga formal de su código del CCD (salían +2, lo de por defecto)
             "PT4": 4, "AU3": 3, "GA": 3, "4MO": 4, "6MO": 6, "W": 6}
# Electrones de valencia (grupo) de los metales de transición: d = grupo - carga, y los desapareados en alto espín
GRUPO_D = {"TI": 4, "V": 5, "CR": 6, "MN": 7, "FE": 8, "CO": 9, "NI": 10, "CU": 11, "ZN": 12, "MO": 6, "W": 6,
           "CD": 12, "HG": 12, "PD": 10, "PT": 10, "AG": 11, "AU": 11, "RU": 8, "RH": 9, "OS": 8, "IR": 9}
# Los 4d y 5d van en bajo espín (Pt2+ y Pd2+ salían en triplete, alto espín como los
# 3d): electrones desapareados por número de electrones d en un octaedro de bajo espín
BAJO_ESPIN = {"MO", "RU", "RH", "PD", "AG", "CD", "W", "OS", "IR", "PT", "AU", "HG"}
BAJO_ESPIN_OCTAEDRO = {0: 0, 1: 1, 2: 2, 3: 3, 4: 2, 5: 1, 6: 0, 7: 1, 8: 2, 9: 1, 10: 0}
# Los 3d que en las proteínas son de bajo espín, por elemento y carga: el Co(III) d6 (nitrilo hidratasa de Co, 3CO
# en el CCD) y el Ni(III) d7 (la Ni-SOD oxidada, el [NiFe] Ni-A/B/C, 3NI), también con charge=3 en un CO o un NI; el
# Ni2+ plano cuadrado (4 dadores con dos ángulos de >= 150°: la Ni-SOD reducida, el [NiFe]) es d8 de bajo espín (0),
# el octaédrico (ureasa, glioxalasa) no
BAJO_ESPIN_ION = {("CO", 3), ("NI", 3)}
MODELOS_METAL = ("mcpb", "nonbonded")
# Distancias metal-átomo dador típicas en proteínas (Å, medias del CSD y del PDB: Harding 2006): una que se aparta
# más de TOLERANCIA_METAL es rara (estructura mal colocada): el review propone relax en [metals] (GFN2-xTB antes de
# MCPB.py), si no, con mcpb_opt = hydrogens sería la de equilibrio
DISTANCIA_METAL = {("FE", "S"): 2.30, ("FE", "N"): 2.15, ("FE", "O"): 2.05, ("ZN", "S"): 2.33, ("ZN", "N"): 2.09,
                   ("ZN", "O"): 2.07, ("CU", "S"): 2.20, ("CU", "N"): 2.02, ("CU", "O"): 2.00, ("MN", "N"): 2.19,
                   ("MN", "O"): 2.17, ("CO", "N"): 2.14, ("CO", "O"): 2.10, ("NI", "N"): 2.08, ("NI", "O"): 2.07,
                   ("NI", "S"): 2.20, ("MG", "O"): 2.07, ("MG", "N"): 2.20, ("CA", "O"): 2.40, ("MO", "S"): 2.40,
                   ("MO", "O"): 2.00}
TOLERANCIA_METAL = 0.3
# La típica de un par cuando depende del residuo del dador: el S de tioéter de una Met coordina el Cu 0,3 Å más lejos
# que el tiolato de una Cys (el Cu de tipo 1 de la plastocianina o la azurina: 2,49 Å de mediana en 198 cristales de
# 1,2 Å o mejor). Con el 2,20 de la Cys, una Met bien puesta salía como rara
DISTANCIA_METAL_RESIDUO = {("CU", "S", "MET"): 2.50}


def distancia_tipica(metal, donador, residuo=None):
    """La distancia típica metal-dador (por elemento) o None si no se sabe. residuo: el nombre del residuo del dador,
    si se conoce: la suya si la tiene (DISTANCIA_METAL_RESIDUO: el S de una Met con un Cu)"""
    par = (metal.upper(), donador.upper())
    if residuo:
        propia = DISTANCIA_METAL_RESIDUO.get(par + (BASE.get(residuo, residuo).upper(),))
        if propia is not None:
            return propia
    return DISTANCIA_METAL.get(par)


def distancia_rara(metal, donador, d, residuo=None):
    """La distancia típica de ese par (metal y dador por elemento, y por el residuo del dador si se da:
    distancia_tipica) si d se aparta más de TOLERANCIA_METAL, o None"""
    ref = distancia_tipica(metal, donador, residuo)
    return ref if ref is not None and abs(d - ref) > TOLERANCIA_METAL else None


def metales_de(r):
    """Los átomos metálicos de un residuo"""
    return [a for a in r["atomos"] if a["elemento"].upper() in ELEMENTOS_METAL]


def espin_ion(el, carga):
    """(desapareados en alto espín, si tiene otro estado de bajo espín) de un metal de transición con esa carga, o
    (0, False). Solo d4-d8 tienen los dos (en un octaedro d4-d7, y el d8 plano cuadrado): d1-d3 y d9 (Cu2+) son uno"""
    if el not in GRUPO_D:
        return 0, False
    d = GRUPO_D[el] - int(round(carga))
    if not 0 <= d <= 10:
        return 0, False
    return (d if d <= 5 else 10 - d), 4 <= d <= 8


def etiqueta_espin(el, carga, desapareados):
    """'low spin' si van menos e- desapareados que en alto espín, 'high spin' si van todos y hay otro estado, '' si
    no (methods.txt decía "high spin" de un Fe3+ con multiplicity=2)"""
    alto, dos = espin_ion(el, carga)
    if desapareados < alto:
        return "low spin"
    return "high spin" if dos and desapareados == alto else ""


def _unitario(v):
    n = math.sqrt(sum(x * x for x in v)) or 1.0
    return [x / n for x in v]


def colgados_de_un_dador(unidos):
    """De los átomos de un residuo que están a CORTE_METAL de un mismo metal ([(átomo, distancia)]), los que solo están
    ahí porque cuelgan de otro más cercano: los enlazados entre sí (distancia_enlace) son un grupo y un dador, el más
    cercano (el O1 del O2 de una oximioglobina, 1A6M: el O2 va unido a él). {nombre: (el más cercano de su grupo, el
    átomo por el que se une a él, o None si va unido a él)}"""
    res, quedan = {}, sorted(unidos, key=lambda x: x[1])
    while quedan:
        cabeza = quedan.pop(0)[0]
        por_ver = [cabeza]
        while por_ver:
            a = por_ver.pop(0)
            suyos = [x for x in quedan if distancia_enlace(a, x[0]) is not None]
            quedan = [x for x in quedan if not any(x is s for s in suyos)]
            for b, _ in suyos:
                res[b["nombre"]] = (cabeza["nombre"], None if a is cabeza else a["nombre"])
                por_ver.append(b)
    return res


def sitios_metal(lista, corte=CORTE_METAL):
    """
    Los residuos con metales (iones, clusters, cofactores con un metal) y lo que los coordina:
    [{"clave", "resn", "residuo", "tipo": "ion" / "cluster" (CLUSTERS) / "cofactor" (hemo...), "alcalino": bool,
    "metales": [nombres], "enlaces": [(metal, clave, resn, átomo, distancia, tipo del residuo)] (N, O o S de otros
    residuos a menos de corte), "residuos": [claves de lo que lo coordina, sin aguas], "aguas": [claves], "raras":
    [(metal, clave, resn, átomo, distancia, típica)] (distancia_rara), "agrupados": {(metal, clave, átomo): (el dador
    del que cuelga, por qué átomo o None)} (colgados_de_un_dador: siguen en "enlaces" y en "raras", y solo los mira el
    texto), "sin_ligando": [{"metal", "cerca": [(clave, resn, átomo, distancia, metal del cluster que ya une o
    None)]}] (los metales de un cluster sin nada a corte, con las cadenas laterales que podrían unirlo a menos de
    CERCA_SIN_LIGANDO)}], "casi": [(metal, clave, resn, átomo, distancia)] (los N, O o S de otros residuos, no aguas,
    entre corte y CASI_METAL que no unen ya ese metal por otro átomo; en un sitio alcalino, ninguno)}]
    """
    res, esferas = [], {}
    # la copia de un ion en el mismo sitio que otro, del mismo nombre o no (copias_superpuestas): no es un segundo
    # metal a 0 Å del primero. Ni el ligando en el sitio de otro es un segundo dador (el O1 del BRB de 1HLD, sobre el
    # del PFB)
    sobran = {id(x["sobra"]) for x in copias_superpuestas(lista)}
    lista = [r for r in lista if id(r) not in sobran]
    for r in lista:
        mets = metales_de(r)
        if not mets or r["tipo"] == "proteina":
            continue
        tipo = "cluster" if r["resn"] in CLUSTERS else ("ion" if len(r["atomos"]) == 1 else "cofactor")
        suya = esfera(mets)
        alcance = max(corte, CASI_METAL, CERCA_SIN_LIGANDO if tipo == "cluster" else 0.0)
        enlaces, raras, cerca, dadores, casi, agrupados = [], [], {}, [], [], {}
        for o in lista:
            if o is r or not o["atomos"]:
                continue
            if id(o) not in esferas:
                esferas[id(o)] = esfera(o["atomos"])
            if lejanas(suya, esferas[id(o)], alcance):
                continue
            unidos = []  # (metal, átomo, distancia) de este residuo, sin redondear
            for b in o["atomos"]:
                if b["elemento"].upper() not in ("N", "O", "S"):
                    continue
                for m in mets:
                    d = distancia(m, b)
                    if (tipo == "cluster" and o["tipo"] == "proteina" and d <= CERCA_SIN_LIGANDO
                            and (BASE.get(o["resn"], o["resn"]), b["nombre"]) in DADORES_CLUSTER):
                        cerca.setdefault(m["nombre"], []).append((o["clave"], o["resn"], b["nombre"], round(d, 2)))
                    if d <= corte:
                        enlaces.append((m["nombre"], o["clave"], o["resn"], b["nombre"], round(d, 2), o["tipo"]))
                        dadores.append(b)
                        unidos.append((m, b, d))
                        if distancia_rara(m["elemento"], b["elemento"], d, o["resn"]) and o["tipo"] != "agua":
                            raras.append((m["nombre"], o["clave"], o["resn"], b["nombre"], round(d, 2),
                                          distancia_rara(m["elemento"], b["elemento"], d, o["resn"])))
                    elif d <= CASI_METAL and o["tipo"] != "agua":
                        casi.append((m["nombre"], o["clave"], o["resn"], b["nombre"], round(d, 2)))
            for m in mets:  # solo para el texto: raras, con lo que se decide, las tiene todas
                for atomo, de in colgados_de_un_dador([(b, d) for n, b, d in unidos if n is m]).items():
                    agrupados[(m["nombre"], o["clave"], atomo)] = de
        vistos = []
        for e in enlaces:
            if e[5] != "agua" and e[1] not in vistos:
                vistos.append(e[1])
        # cada metal de un cluster tiene su dador (salvo un sitio abierto: el Fe único de un radical SAM une la SAM)
        une = {(e[1], e[3]): e[0] for e in enlaces}
        sin_ligando = [{"metal": m["nombre"], "cerca": [x + (une.get((x[0], x[2])),) for x in
                                                        sorted(cerca.get(m["nombre"], []), key=lambda x: x[3])]}
                       for m in mets if tipo == "cluster" and m["nombre"] not in {e[0] for e in enlaces}]
        # el N de la cadena principal de un aminoácido (el amino N-terminal, o una amida: un amidato sin su H). Amber
        # los tiene con sus H (NH3+, el H de la amida) y MCPB.py los haría así (el Ni de la Ni-SOD, 1T6U)
        n_cadena = []
        for _, clave, resn, atomo, _, t_o in enlaces:
            if atomo == "N" and t_o == "proteina" and clave not in [x[0] for x in n_cadena]:
                o = next(x for x in lista if x["clave"] == clave)
                n = next(a for a in o["atomos"] if a["nombre"] == "N")
                previo = any(a["nombre"] == "C" and distancia(a, n) < 2.0 for x in lista
                             if x is not o and x["tipo"] == "proteina" for a in x["atomos"])
                n_cadena.append((clave, resn, not previo))
        plano = False
        if tipo == "ion" and len(dadores) == 4:  # 4 dadores con dos ángulos de >= 150° entre ellos: plano cuadrado
            m = mets[0]
            u = [_unitario([b["x"] - m["x"], b["y"] - m["y"], b["z"] - m["z"]]) for b in dadores]
            trans = sum(1 for i in range(4) for j in range(i + 1, 4)
                        if sum(u[i][k] * u[j][k] for k in range(3)) <= math.cos(math.radians(150)))
            plano = trans >= 2
        alcalino = all(a["elemento"].upper() in ALCALINOS for a in mets)
        unen = {(e[0], e[1]) for e in enlaces}
        casi = [] if alcalino else sorted((x for x in casi if (x[0], x[1]) not in unen), key=lambda x: x[4])
        res.append({"clave": r["clave"], "resn": r["resn"], "residuo": r, "tipo": tipo, "plano_cuadrado": plano,
                    "alcalino": alcalino, "casi": casi,
                    "metales": [a["nombre"] for a in mets], "enlaces": enlaces, "residuos": vistos, "raras": raras,
                    "aguas": sorted({e[1] for e in enlaces if e[5] == "agua"}), "sin_ligando": sin_ligando,
                    "n_cadena": n_cadena, "agrupados": agrupados})
    return res


def texto_n_cadena(st):
    """El porqué de un sitio unido por el N de la cadena principal (sitios_metal, "n_cadena"), o '' si no lo está"""
    if not st.get("n_cadena"):
        return ""
    partes = [f"{resn} {clave} by its {'N-terminal amine' if terminal else 'backbone amide N'}"
              for clave, resn, terminal in st["n_cadena"]]
    sin = " and ".join(dict.fromkeys("an NH2 instead of NH3+" if t else "an amidate, without the amide H"
                                     for _, _, t in st["n_cadena"]))
    return (f"{st['resn']} {st['clave']} is bound by {', '.join(partes)}: bound to a metal they have lost an H ({sin}), "
            "and the Amber residues have it, so MCPB.py would model the site with those H. makep cannot build this "
            "site: residues of your own (prepi/lib) with their parameters, or another model")


def decision_n_cadena(st):
    """Lo que se tiene que decidir de un sitio unido por el N de la cadena principal para montarlo (sin línea en
    [metals], el build no sigue: antes lo montaba como un ion libre con esos H a 1 Å del metal)"""
    return (f"Without a line for it in [metals] the build does not go on: {st['clave']} = nonbonded builds it as a "
            f"free ion anyway (those H about 1 Å from the metal), remove = {st['clave']} leaves it out")


def aguas_de_metales(c, lista, sitios=None):
    """{clave del agua: ['MG A:202' de cada metal]}: las aguas del cristal que coordinan (a CORTE_METAL) un metal que
    entra en el sistema (en_sistema) y no es alcalino. metal_waters = yes las monta aunque crystal_waters = no: las de
    la esfera interna de un Mg2+ se cambian en microsegundos (las dos del Mg2+ de KRAS) y, sin ellas, al minimizar un
    carboxilato o un fosfato ocupa su sitio. Las de un sitio de MCPB.py se quedan fuera de su modelo (pdb_mcpb)"""
    res = {}
    for s in sitios_metal(lista) if sitios is None else sitios:
        if s["alcalino"] or not en_sistema(c, s["residuo"]):
            continue
        for a in s["aguas"]:
            res.setdefault(a, []).append(f"{s['resn']} {s['clave']}")
    return res


def dadores_fuera(c, lista, sitios=None):
    """Los metales que entran en el sistema (no alcalinos) y pierden algo que los coordina en la estructura (no un agua)
    porque no se monta ([ligands] X = no, remove, chains): ['MG A:203 loses GCP A:202 (O1G, O2B, [ligands] GCP = no)
    ...']. KRAS con GCP = no: el Mg2+ sin sus fosfatos, y en la minimización otros grupos ocupan su sitio (auditoría del
    05/11/2026). Los sitios de MCPB.py ya lo comprueba metales.planes"""
    por_clave = {r["clave"]: r for r in lista}
    g = c["general"]
    try:
        rangos = leer_remove(g.get("remove"))
    except ValueError:
        rangos = []
    cadenas = None if g.get("chains", "all") == "all" else {x.strip() for x in g["chains"].split(",")}
    res = []
    for s in sitios_metal(lista) if sitios is None else sitios:
        if s["alcalino"] or not en_sistema(c, s["residuo"]):
            continue
        fuera, total = {}, set()
        for _, clave, resn, atomo, _, tipo in s["enlaces"]:
            total.add((clave, atomo))
            r = por_clave.get(clave)
            if tipo == "agua" or r is None or en_sistema(c, r):
                continue
            motivo = ("chains" if cadenas is not None and r["cadena"] not in cadenas else "remove"
                      if quitado(r, rangos) else f"[ligands] {resn} = {c['ligands'].get(resn, 'no')}")
            fuera.setdefault((resn, clave, motivo), []).append(atomo)
        if fuera:
            perdidos = sum(len(v) for v in fuera.values())
            res.append(f"{s['resn']} {s['clave']} loses " + ", ".join(
                f"{resn} {clave} ({', '.join(ats)}, {motivo})" for (resn, clave, motivo), ats in fuera.items())
                + f": it keeps {len(total) - perdidos} of its {len(total)} donors (crystal waters included). A metal "
                "without what binds it pulls other groups to it in the minimization: build what binds it, or leave "
                "the metal out (remove)")
    return res


# (el corte de "toca el ligando" de la partida, 4,0 Å; el del sitio en la dinámica, 4,5 Å)
CORTE_SITIO_VACIO = 4.0  # Å: los residuos de proteína que tocan un ligando del cristal que no se monta


def ligandos_no_montados(build):
    """Los ligandos del cristal (no los aditivos) que el build de esa carpeta no monta ([ligands] X = no, remove,
    chains) y los residuos de proteína a menos de CORTE_SITIO_VACIO Å de ellos: [{"ligando": "GCP A:202", "motivo",
    "residuos": ["A:12", ...]}]. Para decir que un bolsillo de la dinámica es el sitio vacío de uno (auditoría del
    05/11/2026: el bolsillo mayor de KRAS sin el GCP era su sitio, sin que nada lo dijera). Con estados, el build es
    01_build/<estado> y system.conf el de 01_build. [] si algo no se lee o falla, con un aviso si es otra cosa: es una
    nota de pockets, que la pide al final, tras todo el cálculo (un error ahí tiraba el job)"""
    try:
        return _ligandos_no_montados(build)
    except Exception as ex:  # noqa: BLE001 (una nota: nunca tira el job)
        print(f"WARNING: the empty sites of the ligands that are not built could not be checked ({type(ex).__name__}: "
              f"{ex})")
        return []


def _ligandos_no_montados(build):
    """ligandos_no_montados, sin la red de los errores que no son de leer"""
    try:
        carpeta, estado = build, None
        if not os.path.isfile(ruta_conf(build)):
            carpeta, estado = os.path.dirname(build), os.path.basename(build)
        c = conf_estado(leer_conf(ruta_conf(carpeta)), estado)
        lista = residuos_conf(c["general"], carpeta)
    except (OSError, ValueError, KeyError, configparser.Error, SystemExit):
        return []
    g = c["general"]
    try:
        rangos = leer_remove(g.get("remove"))
    except ValueError:
        rangos = []
    cadenas = None if g.get("chains", "all") == "all" else {x.strip() for x in g["chains"].split(",")}
    prot = [r for r in lista if r["tipo"] == "proteina" and en_sistema(c, r)]
    res = []
    for r in lista:
        if r["tipo"] != "ligando" or en_sistema(c, r):
            continue
        motivo = ("chains" if cadenas is not None and r["cadena"] not in cadenas else "remove"
                  if quitado(r, rangos) else f"[ligands] {r['resn']} = {c['ligands'].get(r['resn'], 'no')}")
        if motivo == "chains":  # de otra copia que no se monta: su sitio no está en el sistema
            continue
        cerca = [x["clave"] for x in cercanos(prot, r, CORTE_SITIO_VACIO)]
        if cerca:
            res.append({"ligando": f"{r['resn']} {r['clave']}", "motivo": motivo, "residuos": cerca})
    return res


def unidos_a_metal(lista, corte=CORTE_METAL, c=None):
    """{clave: {nombre de átomo: elemento del metal}} de los residuos (no metálicos) unidos a un metal que no es
    alcalino: para la protonación (Cys -> CYM, la amina de un ligando neutra; un fenol en un Mg2+ no es un fenolato,
    en un Fe3+ sí). Con la configuración c, solo los metales que entran en el sistema (en_sistema): con crystal_ions =
    no, la acetazolamida de 3HS4 se hacía como unida al Zn (-1) y el Zn no se montaba"""
    res = {}
    for s in sitios_metal(lista, corte):
        if s["alcalino"] or (c is not None and not en_sistema(c, s["residuo"])):
            continue
        elementos = {a["nombre"]: (a.get("elemento") or a["nombre"][:2]).upper() for a in s["residuo"]["atomos"]}
        for metal, clave, _, atomo, _, _ in s["enlaces"]:
            res.setdefault(clave, {})[atomo] = elementos.get(metal, metal)
    return res


def estado_coordinado(resn, atomos):
    """El estado de Amber de un aminoácido que coordina un metal por esos átomos (o None si no cambia): la Cys pierde
    el H del SG (CYM), la His lo tiene en el otro N (por ND1 -> HIE, por NE2 -> HID), la Lys lo pierde (LYN). La Tyr
    se queda TYR: ff14SB y ff19SB no tienen TYM (en 4DST una Tyr toca el Mg2+ y tleap no conocía el residuo)"""
    base = BASE.get(resn, resn)
    atomos = set(atomos)
    if base == "CYS" and "SG" in atomos:
        return "CYM"
    if base == "HIS" and "ND1" in atomos and "NE2" not in atomos:
        return "HIE"
    if base == "HIS" and "NE2" in atomos and "ND1" not in atomos:
        return "HID"
    if base == "LYS" and "NZ" in atomos:
        return "LYN"
    if base in ("ASP", "GLU") and atomos & {"OD1", "OD2", "OE1", "OE2"}:
        return base
    return None


def leer_metal(valor):
    """[metals] -> {"modelo": "mcpb" / "nonbonded", "carga": número o None, "multiplicidad": entero o None,
    "relax": bool, "lj1264": bool}: 'mcpb', 'mcpb charge=+1', 'mcpb charge=+1 multiplicity=18', 'mcpb relax',
    'nonbonded', 'nonbonded 1264'. relax = antes de MCPB.py, los residuos que unen el metal se optimizan con GFN2-xTB
    (metales.py); 1264 = el ion con el 12-6-4 de Li y Merz (lj1264.py). ValueError si algo no se entiende"""
    partes = (valor or "").replace(",", " ").split()
    if not partes or partes[0].lower() not in MODELOS_METAL:
        raise ValueError(f"[metals] {valor}: it has to start with {' or '.join(MODELOS_METAL)}")
    res = {"modelo": partes[0].lower(), "carga": None, "multiplicidad": None, "relax": False, "lj1264": False}
    for p in partes[1:]:
        clave, _, v = p.partition("=")
        if clave == "relax" and not v and res["modelo"] == "mcpb":
            res["relax"] = True
            continue
        if clave == "1264" and not v and res["modelo"] == "nonbonded":
            res["lj1264"] = True
            continue
        try:
            if clave == "charge" and res["modelo"] == "mcpb":
                res["carga"] = float(v)
            elif clave == "multiplicity" and res["modelo"] == "mcpb":
                res["multiplicidad"] = int(v)
                if res["multiplicidad"] < 1:
                    raise ValueError
            else:
                raise ValueError
        except ValueError:
            raise ValueError(f"[metals] {valor}: '{p}' is not charge=<oxidation state>, multiplicity=<2S+1> or "
                             "relax (only with mcpb), or 1264 (only with nonbonded)")
    return res


def iones_sltcap(carga, aguas, sal):
    """Cuántos cationes y aniones monovalentes poner con SLTCAP (Schmit et al. JCTC 2018, 14, 1823): N0 =
    sal·aguas/55,5 pares (los de la concentración en el seno) y N± = N0·(raíz(1 + (Q/2N0)²) -/+ Q/2N0), que neutraliza
    la carga Q del soluto (con la de los lípidos) y deja la sal que pide system.conf en el agua lejos de él. Antes se
    neutralizaba y se añadían N0 pares encima: con mucha carga, más sal de la pedida (1AFO en POPE:POPOCL:POPI, -116
    con 6969 aguas: 135 Na+ y 19 Cl-; con SLTCAP 119 y 3). -> (cationes, aniones)"""
    q = int(round(carga))
    n0 = sal * aguas / 55.5 if sal > 0 and aguas else 0.0
    if n0 <= 0:
        return max(-q, 0), max(q, 0), 0.0
    y = q / (2 * n0)
    aniones = max(int(round(n0 * (math.sqrt(1 + y * y) + y))), max(q, 0))
    return aniones - q, aniones, n0


def carga_metal(sitio, valor=None):
    """Carga del ion o del cluster (la de [metals] o la de por defecto) y cuántos e- desapareados tiene en alto
    espín (ferromagnético en un cluster: 5 por Fe3+ y 4 por Fe2+). -> (carga, desapareados, carga de cada metal)"""
    r = sitio["residuo"]
    if sitio["tipo"] == "cluster":
        n_fe = sum(1 for a in r["atomos"] if a["elemento"].upper() == "FE")
        n_s = sum(1 for a in r["atomos"] if a["elemento"].upper() == "S")
        carga = CLUSTERS[r["resn"]] if valor is None else valor
        suma = carga + 2 * n_s
        fe3 = suma - 2 * n_fe
        if abs(fe3 - round(fe3)) > 1e-6 or not 0 <= fe3 <= n_fe:
            raise ValueError(f"{r['resn']} {r['clave']}: a charge of {carga:+g} is not possible with {n_fe} Fe "
                             f"(Fe2+/Fe3+) and {n_s} S2-")
        fe3 = int(round(fe3))
        return carga, 5 * fe3 + 4 * (n_fe - fe3), suma / n_fe
    el = sitio["residuo"]["atomos"][0]["elemento"].upper() if sitio["tipo"] == "ion" else None
    carga = CARGA_ION.get(r["resn"], 2) if valor is None else valor
    if el in GRUPO_D:
        d = GRUPO_D[el] - int(round(carga))
        if not 0 <= d <= 10:
            return carga, 0, carga
        if el in BAJO_ESPIN:  # d8 plano cuadrado (Pt2+, Pd2+, Au3+) 0; si no, octaédrico de bajo espín
            return carga, 0 if d == 8 else BAJO_ESPIN_OCTAEDRO[d], carga
        if (el, int(round(carga))) in BAJO_ESPIN_ION:
            return carga, BAJO_ESPIN_OCTAEDRO[d], carga
        if d == 8 and sitio.get("plano_cuadrado"):
            return carga, 0, carga
        return carga, (d if d <= 5 else 10 - d), carga
    return carga, 0, carga


def en_sistema(c, r):
    """¿Entra el residuo en el sistema con esta configuración? (cadenas, remove, ligandos y iones elegidos)"""
    g = c["general"]
    if g.get("chains", "all") != "all" and r["cadena"] not in {x.strip() for x in g["chains"].split(",")}:
        return False
    try:
        if r["tipo"] != "agua" and quitado(r, leer_remove(g.get("remove"))):
            return False
    except ValueError:
        pass
    if r["tipo"] in ("ligando", "aditivo"):
        return c["ligands"].get(r["resn"]) == "yes"
    if r["tipo"] == "ion":
        return g.get("crystal_ions", "yes") == "yes"
    return r["tipo"] != "agua"


def dadores_mcpb(c, lista):
    """
    {clave del metal: lo que lo une, sin los otros metales} de cada sitio que [metals] pide con mcpb, sin las
    comprobaciones de grupos_mcpb: con qué compara metales.planes lo que un estado deja fuera. Un sitio de la base que
    no se puede hacer (y que el estado arregla con nonbonded) no deja sin referencia a los demás
    """
    pedidos = []
    for clave, valor in (c.get("metals") or {}).items():
        try:
            if leer_metal(valor)["modelo"] == "mcpb":
                pedidos.append(clave)
        except ValueError:
            continue
    if not pedidos:
        return {}
    sitios = {s["clave"]: s for s in sitios_metal([r for r in lista if r["tipo"] == "agua" or en_sistema(c, r)])}
    metales = {k for k in pedidos if k in sitios}
    return {k: [x for x in sitios[k]["residuos"] if x not in metales] for k in metales}


def grupos_mcpb(c, lista):
    """
    Los sitios con [metals] X = mcpb, juntos los que comparten algo que los coordina (un mismo cálculo de MCPB.py):
    [{"clave": la del primero, "nombre": "A500", "sitios": [sitio de sitios_metal con "conf" (leer_metal)],
    "residuos": [claves de lo que los coordina y entra en el sistema], "carga": de los metales, "desapareados",
    "multiplicidad"}]. ValueError si [metals] pide algo que no se puede (un cofactor, un metal que no está...). Uno con
    su metal en remove no es un sitio (metales_en_remove: avisos_conf lo dice), también para quien lee c de system.conf
    sin pasar por comprobar_contra_pdb (metales.planes)
    """
    pedidos, quitados = {}, metales_en_remove(c, lista)
    for clave, valor in c.get("metals", {}).items():
        if clave in quitados:
            continue
        v = leer_metal(valor)
        if v["modelo"] == "mcpb":
            pedidos[clave] = v
    if not pedidos:
        return []
    sitios = {s["clave"]: s for s in sitios_metal([r for r in lista if r["tipo"] == "agua" or en_sistema(c, r)])}
    elegidos = []
    for clave, v in pedidos.items():
        s = sitios.get(clave)
        if s is None:
            raise ValueError(f"[metals] {clave}: there is no metal there (or it is left out of the system)")
        if s["tipo"] == "cofactor":
            raise ValueError(f"[metals] {clave}: {s['resn']} is a cofactor with a metal (heme...), and makep only "
                             "splits ions and Fe-S clusters for MCPB.py. Give its parameters in [parameters]")
        if not s["residuos"]:
            raise ValueError(f"[metals] {clave}: nothing binds {s['resn']} within {CORTE_METAL} Å (no bonded model "
                             "to make): nonbonded")
        elegidos.append(dict(s, conf=v))
    # Juntos los que comparten un residuo que los coordina (o están a menos de 3,5 Å: un metal puente)
    grupos = []
    for s in elegidos:
        unidos = [g for g in grupos if set(s["residuos"]) & set(x for t in g for x in t["residuos"])
                  or any(distancia(a, b) < 3.5 for t in g for a in metales_de(t["residuo"])
                         for b in metales_de(s["residuo"]))]
        nuevo = [s] + [t for g in unidos for t in g]
        grupos = [g for g in grupos if g not in unidos] + [nuevo]
    res = []
    for g in grupos:
        g.sort(key=lambda t: [x["clave"] for x in lista].index(t["clave"]))
        carga, desap, residuos, alto, abiertos = 0.0, 0, [], 0, 0
        for t in g:
            if t["conf"]["carga"] is None and t["tipo"] == "ion" and t["resn"] not in CARGA_ION:
                raise ValueError(f"[metals] {t['clave']}: makep does not know the charge of {t['resn']} (its CCD "
                                 f"code): {t['clave']} = mcpb charge=<n>")
            # B3LYP/6-31G* de MCPB.py: la base llega al Kr, y con Pd, Pt, Cd o Hg Gaussian y ORCA paraban al montarla,
            # ya en la cola. Una base con ECP no está hecha
            fuera = sorted({a["elemento"].upper() for a in metales_de(t["residuo"])} - CON_631GS)
            if fuera:
                raise ValueError(f"[metals] {t['clave']}: the QM models of MCPB.py are B3LYP/6-31G*, and 6-31G* has no "
                                 f"basis for {', '.join(e[0] + e[1:].lower() for e in fuera)} (it stops at Kr). makep "
                                 "does not do basis sets with an ECP yet: nonbonded, or the parameters of the site in "
                                 "[parameters]")
            q, d, _ = carga_metal(t, t["conf"]["carga"])
            carga += q
            alto += d
            abiertos += (sum(1 for a in t["residuo"]["atomos"] if a["elemento"].upper() == "FE")
                         if t["tipo"] == "cluster" else 1 if d else 0)
            desap += d if t["conf"]["multiplicidad"] is None else t["conf"]["multiplicidad"] - 1
            residuos += [x for x in t["residuos"] if x not in residuos and x not in [u["clave"] for u in g]]
        # un residuo que une el metal y que [mutations] cambia: el build pone otra cadena lateral y los parámetros del
        # sitio serían los del de antes (1CA2 con A:94 = ALA mandaba un día de QM con la His94)
        mutados = [x for x in residuos if (c.get("mutations") or {}).get(x)]
        if mutados:
            raise ValueError(f"[metals] {g[0]['clave']}: " + ", ".join(
                f"{x} binds the metal and [mutations] makes it {c['mutations'][x]}" for x in mutados)
                + ": the parameters of the site would be those of the residue of the structure. Leave it as it is, "
                "or make the site nonbonded")
        if abiertos >= 2 and str((c.get("general") or {}).get("mcpb_opt", "hydrogens")).lower() == "all":
            # Ronda 5 del cluster (3CB8 con qm = mixed): el mínimo del modelo pequeño de un sitio con varios metales de
            # capa abierta es el del alto espín ferromagnético, que no es el estado de verdad (antiferromagnético): el
            # cubo se abrió (FE2-S1 de 2,31 a 3,60 Å), una constante salió negativa, el finish paró y fueron 16 h de
            # QM para nada. Antes solo un aviso, y solo con los clusters Fe-S (dos Fe o dos Cu2+ pasaban sin nada)
            raise ValueError(f"[metals] {g[0]['clave']}: mcpb_opt = all optimizes the small model of a site with "
                             f"{abiertos} open-shell metals in high spin (ferromagnetic), and that minimum is not the "
                             "real (antiferromagnetic) state: in the [4Fe-4S] of 3CB8 it opened the cube (FE2-S1 from "
                             "2.31 to 3.60 Å) and a force constant came out negative. Use mcpb_opt = hydrogens (the "
                             "default) in [general]: with one open-shell metal, all is still allowed")
        if abiertos >= 2 and desap < alto:
            # MCPB.py pone B3LYP (RB3LYP con multiplicidad 1) y el puente de ORCA RKS: un estado de capa cerrada muy por
            # encima del de verdad, sin aviso. La simetría rota no se hace
            raise ValueError(f"[metals] {g[0]['clave']}: a multiplicity below high spin ({alto + 1}) for a site with "
                             f"{abiertos} open-shell metals: multiplicity 1 gives a closed-shell wavefunction far above "
                             "the real (antiferromagnetic, broken-symmetry) state, and one in between an uncontrolled "
                             "spin state. makep does not do broken symmetry: leave multiplicity= out (high spin)")
        res.append({"clave": g[0]["clave"], "nombre": "_".join(t["clave"].replace(":", "") for t in g),
                    "sitios": g, "residuos": residuos, "carga": carga, "desapareados": desap,
                    "multiplicidad": desap + 1, "relax": any(t["conf"].get("relax") for t in g)})
    return res


def carpeta_metal(nombre, carpeta=".", estado=None):
    """parameters/metal_<sitio>/ (de makep system params, junto a los de los ligandos). Con un estado que cambia
    el sitio ([state X: metals], su protonación...), parameters/metal_<sitio>_<estado>/"""
    return os.path.join(carpeta_parametros(carpeta), f"metal_{nombre}" + (f"_{estado}" if estado else ""))


def errores_1264(c, por_clave):
    """[metals] X = nonbonded 1264 (el 12-6-4 de Li y Merz, lj1264.py): el agua tiene que tener su set; el término va
    con el tipo de Lennard-Jones del ion (Mg2+), no con el sitio, así que los de un mismo residuo (MG) que entran van
    todos igual; y sin sitios de MCPB.py (sus tipos no tienen polarizabilidad: lj1264.ccoef pararía en el nodo)"""
    con, sin, mcpb = {}, {}, []
    for clave, valor in c.get("metals", {}).items():
        try:
            v = leer_metal(valor)
        except ValueError:
            continue
        r = por_clave.get(clave)
        if r is None or not en_sistema(c, r):
            continue
        if v["modelo"] == "mcpb":
            mcpb.append(clave)
        else:
            (con if v["lj1264"] else sin).setdefault(r["resn"], []).append(clave)
    if not con:
        return []
    errores = []
    todos = ", ".join(k for ks in con.values() for k in ks)
    agua = c["general"].get("water")
    if agua not in AGUAS_1264:
        errores.append(f"[metals] {todos} = nonbonded 1264: water = {agua} has no 12-6-4 set of Li and Merz (it has "
                       f"{', '.join(AGUAS_1264)})")
    for resn, claves in con.items():
        if resn in COMO_DOS_MAS:  # el build lo monta con el ion 2+: el 12-6-4 de ese ion no lo describe
            errores.append(f"[metals] {', '.join(claves)} = nonbonded 1264: {resn} is built as the 2+ ion (Amber has "
                           f"no Lennard-Jones for {COMO_DOS_MAS[resn]}), and the 12-6-4 of the 2+ ion does not "
                           "describe it. nonbonded without 1264, or its own parameters")
        if resn in sin:
            errores.append(f"[metals] {', '.join(claves)} = nonbonded 1264 and {', '.join(sin[resn])} = nonbonded: "
                           "the 12-6-4 goes with the Lennard-Jones type of the ion, the same for every "
                           f"{resn}. 1264 in all of them or in none")
    if mcpb:
        errores.append(f"[metals] {todos} = nonbonded 1264 with a site of MCPB.py ({', '.join(mcpb)}): the 12-6-4 "
                       "needs the polarizability of every atom type and those of MCPB.py have none. One of the two")
    return errores


def comprobar_metales(c, lista):
    """Errores de [metals] que solo se ven con el PDB: un metal que no está, un cluster sin mcpb, un ligando con
    [parameters] X = mcpb que no es un sitio de [metals], un residuo que coordina un metal de mcpb con un estado que
    no puede ser (Cys con su H en el SG) y una His con el H en el N que une un metal (también no enlazante)"""
    errores = []
    por_clave = {r["clave"]: r for r in lista}
    for clave, valor in c.get("metals", {}).items():
        r = por_clave.get(clave)
        try:
            v = leer_metal(valor)
        except ValueError:
            continue  # ya lo dice comprobar_conf
        if r is None or not metales_de(r):
            errores.append(f"[metals] {clave}: there is no metal or cluster there in the PDB")
        elif r["resn"] in CLUSTERS and v["modelo"] != "mcpb":
            errores.append(f"[metals] {clave} = {valor}: {r['resn']} is an Fe-S cluster, it only works bonded (mcpb)")
    errores += errores_1264(c, por_clave)
    # Un metal unido por el N de la cadena principal que entra sin una línea en [metals] (crystal_ions = yes): el build
    # lo montaba como un ion libre con los H de ese N a 1 Å (la Ni-SOD de 1T6U con la propuesta del review)
    for st in sitios_metal(lista):
        r = por_clave.get(st["clave"])
        if st.get("n_cadena") and st["clave"] not in c.get("metals", {}) and r is not None and en_sistema(c, r):
            errores.append(f"{texto_n_cadena(st)}. {decision_n_cadena(st)}")
    mcpb = {k for k, v in c.get("metals", {}).items() if v.strip().lower().startswith("mcpb")}
    for res, valor in c["parameters"].items():
        if (valor or "").strip().lower() == "mcpb" and c["ligands"].get(res) == "yes":
            fuera = [r["clave"] for r in lista if r["resn"] == res and en_sistema(c, r) and r["clave"] not in mcpb]
            if fuera:
                errores.append(f"[parameters] {res} = mcpb, but {', '.join(fuera)} is not in [metals] as mcpb")
    # Una His que une un metal no enlazante (que entra, no Na+ ni K+) con el H en el N que lo une: el H quedaría encima
    # del metal. Antes solo se miraba con mcpb. Sin línea en [protonation] se monta
    # HIE: con el metal en NE2 también. Una His puente de dos metales (los dos N) o mutada, no
    mutados = set(c.get("mutations") or {})
    for st in sitios_metal(lista):
        r_metal = por_clave.get(st["clave"])
        if st["alcalino"] or st["clave"] in mcpb or r_metal is None or not en_sistema(c, r_metal):
            continue
        his = {}
        for _, clave, resn, atomo, d, tipo in st["enlaces"]:
            if tipo == "proteina" and BASE.get(resn, resn) == "HIS" and atomo in ("ND1", "NE2"):
                his.setdefault(clave, {})[atomo] = d
        for clave, ats in his.items():
            r = por_clave.get(clave)
            if len(ats) != 1 or clave in mutados or r is None or not en_sistema(c, r):
                continue
            atomo, d = next(iter(ats.items()))
            puesto = c["protonation"].get(clave)
            estado = puesto or "HIE"
            if estado == "HIP" or estado == {"ND1": "HID", "NE2": "HIE"}[atomo]:
                debe = estado_coordinado("HIS", {atomo})
                errores.append((f"[protonation] {clave} = {puesto}" if puesto else
                                f"{clave} HIS has no line in [protonation] (built as HIE)")
                               + f", but its {atomo} binds {st['resn']} {st['clave']} ({d:.2f} A, nonbonded): its H "
                               f"would be on top of the metal. {clave} = {debe}")
    try:
        grupos = grupos_mcpb(c, lista)
    except ValueError as e:
        return errores + [str(e)]
    for g in grupos:
        for t in g["sitios"]:
            if t.get("n_cadena"):  # el N de la cadena principal sin su H: MCPB.py lo haría con él
                errores.append(f"[metals] {t['clave']} = mcpb: {texto_n_cadena(t)}")
            por_res = {}
            for _, clave, _, atomo, _, tipo in t["enlaces"]:
                if tipo == "proteina":
                    por_res.setdefault(clave, set()).add(atomo)
            for clave, atomos in por_res.items():
                r = por_clave[clave]
                debe = estado_coordinado(r["resn"], atomos)
                puesto = c["protonation"].get(clave)
                if debe and puesto and puesto != debe:
                    errores.append(f"[protonation] {clave} = {puesto}, but it binds {t['resn']} {t['clave']} by "
                                   f"{' '.join(sorted(atomos))} (mcpb): it has to be {debe}")
    return errores


# ------------------------------------------------------------------------------------------------ sistemas montados
# Un sistema ya montado como estructura de partida (la salida de tleap de otro, p.ej. con MCPB.py): agua y contraiones
# de tleap, sin cadenas ni columna de elemento y, con MCPB.py, residuos renombrados (primera y tercera letra + un
# número: CM1 = una CYM, SM1 = la SAM, FE1 = un Fe, S1 = un S2- del cluster partido)
CONTRAIONES = {"Na+", "Cl-", "K+", "Li+", "Rb+", "Cs+", "Br-", "I-", "F-"}
SUFIJO_INICIO = "_start"  # test3.pdb (montado) -> test3_start.pdb (la estructura de partida que usa el review)
SUFIJO_TRASPLANTE = "_transplant"  # modelo.pdb + ligandos de otras estructuras (trasplante.py, review --transplant)
# Ligandos que se prueban para un nombre de MCPB.py (SM1 -> S?M -> SAM): los cofactores de los sitios metálicos
CANDIDATOS_MCPB = ("SAM", "SAH", "5AD", "MET", "ATP", "ADP", "AMP", "ANP", "GTP", "GDP", "GCP", "GNP", "FAD", "FMN",
                   "NAD", "NAI", "NAP", "NDP", "HEM", "HEC", "PLP", "TPP", "COA", "ACO", "CIT", "AKG", "OGA", "PYR",
                   "MOO", "MGD", "B12", "CNC", "F43", "CLA", "BCL")
_RE_MCPB = re.compile(r"^[A-Z0-9]{2}\d$")


def sistema_montado(ruta):
    """¿Es un sistema ya montado (agua WAT sin cadena o contraiones de tleap: Na+, Cl-) en vez de una estructura de
    partida?"""
    if es_cif(ruta):
        return False
    try:
        with open(ruta, errors="replace") as f:
            for linea in f:
                if linea.startswith(("ATOM", "HETATM")) and (
                        (linea[17:20] == "WAT" and not linea[21].strip()) or linea[17:21].strip() in CONTRAIONES):
                    return True
    except OSError:
        pass
    return False


def renombrados_mcpb(ruta):
    """Los nombres de residuo de MCPB.py (dos letras o cifras y un número: CM1, HD1) con los átomos de un aminoácido. Un
    PDB sacado de un sistema hecho con MCPB.py aunque ya no tenga agua ni contraiones (sistema_montado no lo ve: le
    quitaron el cluster, la SAM y el agua): sin traducirlos, las Cys del sitio salían como ligandos y su sitio no se
    evaluaba. Los D-aminoácidos del CCD (DAL, DCY...) no acaban en número"""
    if es_cif(ruta):
        return []
    por_res = {}
    try:
        with open(ruta, errors="replace") as f:
            for linea in f:
                if linea.startswith(("ATOM", "HETATM")):
                    resn = linea[17:21].strip()
                    if _RE_MCPB.match(resn) and resn not in AMINOACIDOS:
                        por_res.setdefault((linea[21], linea[22:27], resn), set()).add(linea[12:16].strip())
    except OSError:
        return []
    return sorted({k[2] for k, nombres in por_res.items() if aminoacido_por_atomos(nombres)})


REMARK_ORIGEN = "REMARK 999 makep-source-sha256: "  # en el _start.pdb: de qué fichero se rehízo (no va a review.txt)


def origen_inicio(ruta):
    """El sha256 del fichero del que se rehízo un _start.pdb (REMARK_ORIGEN) o None (uno de antes)"""
    try:
        with open(ruta, errors="replace") as f:
            for linea in f:
                if linea.startswith(REMARK_ORIGEN):
                    return linea[len(REMARK_ORIGEN):].strip()
                if linea.startswith(("ATOM", "HETATM")):
                    break
    except OSError:
        pass
    return None


def aminoacido_por_atomos(nombres):
    """El aminoácido (con su estado de Amber por los H) de un residuo con nombre raro: los átomos de su cadena
    lateral (CADENA). CM1 de MCPB.py con N CA C O CB SG y sin HG -> CYM. None si no es un aminoácido"""
    nombres = set(nombres)
    pesados = {n for n in nombres if not n.startswith("H")}
    if not {"N", "CA", "C", "O"} <= pesados:
        return None
    lateral = pesados - {"N", "CA", "C", "O", "OXT"}
    base = next((aa for aa, cad in CADENA.items() if set(cad.split()) == lateral), None)
    hs = nombres - pesados
    if base == "CYS":
        return "CYS" if "HG" in hs else "CYM"
    if base == "HIS":
        return {(True, True): "HIP", (True, False): "HID"}.get(("HD1" in hs, "HE2" in hs), "HIE")
    if base == "ASP" and "HD2" in hs:
        return "ASH"
    if base == "GLU" and "HE2" in hs:
        return "GLH"
    if base == "LYS" and hs and len({h for h in hs if h.startswith("HZ")}) == 2:  # LYN de Amber: HZ2 y HZ3
        return "LYN"
    return base


def linea_atomo(registro, serial, nombre, resn, cadena, resi, icode, x, y, z, elemento, occ=1.0, b=0.0, alt=" ",
                hybrid36=True, columna_13=True, resn_izquierda=False):
    """Una línea ATOM/HETATM del PDB en columnas fijas, con una opción por cada regla de los que las escriben (cada uno
    da sus bytes de siempre). hybrid36: el número del residuo en hybrid-36 si no cabe en 4
    columnas (texto_pdb: _start.pdb y _transplant.pdb); si no, módulo 10000 (el PDB para tleap: verify lo
    lee por orden). columna_13: el nombre de un átomo de un elemento de dos letras desde la columna 13 (FE1); si no,
    siempre desde la 14 salvo los de 4 letras. resn_izquierda: el resn alineado a la izquierda en 4 columnas; si no,
    uno de 3 letras a la derecha (y uno de 4, tal cual). La cadena y el código de inserción vacíos, un espacio"""
    campo = f"{nombre:<4}" if len(nombre) == 4 or (columna_13 and len(elemento) == 2) else f" {nombre:<3}"
    resn_c = f"{resn:<4}" if resn_izquierda else (resn if len(resn) == 4 else f"{resn:>3} ")
    numero = texto_pdb(resi) if hybrid36 else f"{resi % 10000:>4}"
    return (f"{registro:<6}{serial % 100000:>5} {campo}{alt or ' ':1}{resn_c}{cadena or ' ':1}{numero}{icode or ' ':1}"
            f"   {x:8.3f}{y:8.3f}{z:8.3f}{occ:6.2f}{b:6.2f}          {elemento:>2}\n")


def _linea_limpia(registro, serial, nombre, resn, cadena, resi, x, y, z, el, icode=""):
    """Línea PDB con elemento: nombre en la columna 14 (elementos de una letra) o en la 13 (dos letras: FE1), con el
    código de inserción y el número en hybrid-36 si no cabe (antes sin el código: A:10 y A:10A eran uno)"""
    return linea_atomo(registro, serial, nombre, resn, cadena, resi, icode, x, y, z, el)


# Principio de dos líneas de REMARK 999 makep del _start.pdb (sistema_job las coloca en review.txt por él)
CYX_ANTIGUOS = ("CYX in the old system with no SG within 2.5 Å (no disulfide in this geometry, built as CYS unless "
                "you add the bond in [bonds]): ")
NO_RECONOCIDO = "not recognized (left as they are): "


def limpiar_montado(ruta, salida, buscar_ccd=None):
    """
    De un sistema montado (sistema_montado), una estructura de partida para el review en salida: sin agua, contraiones
    ni H, con cadenas (si no las tiene: A, B... cortando en cada TER que acaba proteína), elementos y los nombres de
    siempre: un residuo con los átomos de un aminoácido -> ese aminoácido (CM1 -> CYM), los Fe y S sueltos enlazados
    entre sí -> su cluster (SF4, FES, F3S), un metal suelto -> su ion (FE, ZN) y un ligando con nombre de MCPB.py -> el
    de CANDIDATOS_MCPB cuyo CCD tiene sus mismos átomos pesados (buscar_ccd(código) -> CIF o None).
    -> {"quitados": {resn: n}, "renombrados": {(viejo, nuevo): n}, "clusters": [texto], "cadenas": [(cadena,
    primero, último)], "sin_resolver": [resn], "lineas": [texto para review.txt]}
    """
    residuos_ = []
    with open(ruta, errors="replace") as f:
        grupos = residuos_pdb(f, ter_al_principio=False)
    for corte, lineas in grupos:
        linea = lineas[0]
        # el código de inserción, con el residuo (antes solo en la clave: A:10 y A:10A salían los dos como A:10 y el
        # build los juntaba en uno), y el número en hybrid-36 (antes int(): una traza)
        residuos_.append({"k": (linea[21], linea[22:27], linea[17:21].strip()), "resn": linea[17:21].strip(),
                          "cadena": linea[21].strip(), "icode": linea[26].strip(), "resi": numero_pdb(linea[22:26]),
                          "tras_ter": corte,
                          "atomos": [{"nombre": l[12:16].strip(), "el": l[76:78].strip().upper(), "x": float(l[30:38]),
                                      "y": float(l[38:46]), "z": float(l[46:54])} for l in lineas]})
    res = {"quitados": {}, "renombrados": {}, "clusters": [], "cadenas": [], "sin_resolver": [], "lineas": []}
    quedan = []
    for r in residuos_:
        if es_agua(r["resn"], r["atomos"]) or r["resn"] in CONTRAIONES:
            res["quitados"][r["resn"]] = res["quitados"].get(r["resn"], 0) + 1
            continue
        if len(r["atomos"]) == 1:  # un átomo: el elemento por su nombre (FE de MCPB.py, sin columna de elemento)
            a = r["atomos"][0]
            letras = re.sub(r"[^A-Za-z]", "", a["nombre"]).upper()
            if not a["el"]:
                a["el"] = letras[:2] if letras[:2] in ELEMENTOS_METAL else letras[:1]
            r["tipo"] = "metal" if a["el"] in ELEMENTOS_METAL else ("s" if a["el"] == "S" else "otro")
        else:
            for a in r["atomos"]:
                a["el"] = a["el"] or re.sub(r"[^A-Za-z]", "", a["nombre"])[:1].upper()
            r["tipo"] = "proteina" if r["resn"] in AMINOACIDOS else "otro"
            if r["tipo"] == "otro":
                aa = aminoacido_por_atomos(a["nombre"] for a in r["atomos"])
                if aa:
                    r.update(resn=aa, tipo="proteina", viejo=r["resn"])
        quedan.append(r)
    # Cadenas: las que tenga; si no, una nueva en cada TER (o OXT) tras proteína. El TER de delante de lo que no es
    # proteína cuenta para la proteína que sigue: tras el TER de una cadena con caps viene el ACE de la siguiente (antes
    # el corte se perdía en el ACE y el dímero de Ndh de un frame salía todo como A, partido luego con un aviso)
    if not any(r["cadena"] for r in quedan if r["tipo"] == "proteina"):
        letras, i, previo, corte = LETRAS_LIBRES, -1, None, False
        for r in quedan:
            # también tras un NME y antes de un ACE: un frame sin TER (VMD, MDAnalysis) salía todo como una cadena
            corte = corte or r["tras_ter"] or r["resn"] in CAPS_PDB
            if r["tipo"] != "proteina":
                continue
            if previo is None or corte or any(a["nombre"] == "OXT" for a in previo["atomos"]):
                i += 1
            if i >= len(letras):
                raise MasCadenas(len(letras))
            r["cadena"] = letras[i]
            previo, corte = r, False
    for cad in dict.fromkeys(r["cadena"] for r in quedan if r["tipo"] == "proteina"):
        rs = [r for r in quedan if r["tipo"] == "proteina" and r["cadena"] == cad]
        res["cadenas"].append((cad, f"{rs[0]['resi']}{rs[0].get('icode', '')}",
                               f"{rs[-1]['resi']}{rs[-1].get('icode', '')}"))
    # Fe y S sueltos enlazados entre sí -> el cluster (los S2-: S_k es el que no toca al FE_k, como en el CCD de SF4)
    sueltos = [r for r in quedan if r["tipo"] in ("metal", "s")]
    vistos, grupos = set(), []
    for r in sueltos:
        if id(r) in vistos or r["tipo"] != "metal":
            continue
        grupo, pendientes = [], [r]
        while pendientes:
            x = pendientes.pop()
            if id(x) in vistos:
                continue
            vistos.add(id(x))
            grupo.append(x)
            for y in sueltos:
                if id(y) not in vistos and (x["tipo"] == "metal") != (y["tipo"] == "metal") \
                        and distancia(x["atomos"][0], y["atomos"][0]) < 2.6:
                    pendientes.append(y)
        grupos.append(grupo)
    tipo_cluster = {(4, 4): "SF4", (2, 2): "FES", (3, 4): "F3S"}
    for grupo in grupos:
        fes = sorted((x for x in grupo if x["tipo"] == "metal" and x["atomos"][0]["el"] == "FE"),
                     key=lambda x: x["resi"])
        ss = sorted((x for x in grupo if x["tipo"] == "s"), key=lambda x: x["resi"])
        resn = tipo_cluster.get((len(fes), len(ss))) if len(fes) + len(ss) == len(grupo) else None
        if not resn:
            continue
        atomos = []
        for k, x in enumerate(fes, start=1):
            atomos.append(dict(x["atomos"][0], nombre=f"FE{k}", el="FE"))
        libres = list(range(1, len(ss) + 1))
        for x in ss:
            lejos = [k for k, f in enumerate(fes, start=1) if distancia(f["atomos"][0], x["atomos"][0]) >= 2.6]
            k = lejos[0] if resn == "SF4" and len(lejos) == 1 and lejos[0] in libres else libres[0]
            libres.remove(k)
            atomos.append(dict(x["atomos"][0], nombre=f"S{k}", el="S"))
        atomos.sort(key=lambda a: (a["el"] != "FE", a["nombre"]))
        nuevo = {"k": None, "resn": resn, "cadena": "", "resi": fes[0]["resi"], "tras_ter": True, "atomos": atomos,
                 "tipo": "otro"}
        quedan = [r for r in quedan if not any(r is x for x in grupo)]
        quedan.append(nuevo)
        res["clusters"].append(f"{' '.join(x['resn'] for x in fes)} + {' '.join(x['resn'] for x in ss)} -> {resn}")
    # Un metal suelto: su ion (FE1 de MCPB.py -> FE). Un código de ion conocido (FE2 = Fe2+, CU1 = Cu+, el de
    # atomic_ions.lib o el del CCD) se queda, salvo con nombres de MCPB.py en el fichero (CM1, FE1...), donde FE2 puede
    # ser su segundo Fe: antes pasaba siempre a FE, Fe3+, y un sistema de tleap con Fe2+ se montaba con +3
    mcpb = any(_RE_MCPB.match(r.get("viejo") or "") for r in quedan) or any(
        r["tipo"] == "metal" and r["resn"] not in IONES and _RE_MCPB.match(r["resn"]) for r in quedan)
    for r in quedan:
        if r["tipo"] == "metal":
            el = r["atomos"][0]["el"]
            if r["resn"] in IONES and not mcpb:
                continue
            if r["resn"] != el:
                res["renombrados"][(r["resn"], el)] = res["renombrados"].get((r["resn"], el), 0) + 1
                if r["resn"] in CARGA_ION and CARGA_ION[r["resn"]] != CARGA_ION.get(el):
                    res.setdefault("oxidacion", {})[r["resn"]] = el
            r["resn"] = el
            r["atomos"][0]["nombre"] = el
    # Ligandos con nombre de MCPB.py: el candidato cuyo CCD tiene sus mismos átomos pesados
    import ligandos as lig_mod  # aquí: ligandos va después (tests/capas.py, HACIA_ATRAS)
    por_nombre = {}
    for r in quedan:
        if r["tipo"] == "otro" and r["k"] is not None and _RE_MCPB.match(r["resn"]) and r["resn"] not in AMINOACIDOS:
            por_nombre.setdefault(r["resn"], []).append(r)
    for viejo, rs in por_nombre.items():
        pesados_r = {a["nombre"] for a in rs[0]["atomos"] if a["el"] not in ("H", "D")}
        validos = []
        for cand in (c for c in CANDIDATOS_MCPB if c[0] == viejo[0] and c[2] == viejo[1]):
            cif = buscar_ccd(cand) if buscar_ccd else None
            mol = lig_mod.molecula(cif) if cif and os.path.isfile(cif) else None
            if mol is None:
                continue
            todos = {n for n in mol["orden"] if not lig_mod._es_h(mol, n)}
            if pesados_r <= todos and set(lig_mod.pesados(mol)) <= pesados_r:
                validos.append(cand)
        if len(validos) == 1:
            res["renombrados"][(viejo, validos[0])] = len(rs)
            for r in rs:
                r["resn"] = validos[0]
        else:
            res["sin_resolver"].append(viejo)
    # Los renombrados: una Cys sin HG es CYM si un metal la une aquí. Sin metal (quitaron el cluster del sistema de
    # antes) es una Cys libre, y el review propone su estado como el de las demás
    metales = [a for r in quedan if r["tipo"] != "proteina" for a in r["atomos"] if a["el"] in ELEMENTOS_METAL]
    for r in quedan:
        if not r.get("viejo"):
            continue
        sg = next((a for a in r["atomos"] if a["nombre"] == "SG"), None)
        if r["resn"] == "CYM" and sg and not any(distancia(sg, m) <= CORTE_METAL for m in metales):
            r["resn"] = "CYS"
        res["renombrados"][(r["viejo"], r["resn"])] = res["renombrados"].get((r["viejo"], r["resn"]), 0) + 1
    # Los caps (ACE, NME) que puso el build de antes, junto al residuo que rematan y en su cadena. Antes iban detrás de
    # toda la proteína como HETATM, cada uno tras un TER, y el review los tomaba por ligandos unidos a una Pro que no se
    # pueden montar (un frame de 2AMA: ACE A:1 con la PRO A:2), con caps = gaps que los volvía a poner
    caps_de = {}
    for r in quedan:
        if r["tipo"] != "otro" or r["resn"] not in CAPS_PDB:
            continue
        mio, suyo, lado = CAPS_PDB[r["resn"]]
        a = next((x for x in r["atomos"] if x["nombre"] == mio), None)
        unidos = [p for p in quedan if p["tipo"] == "proteina" and a is not None and lado not in caps_de.get(id(p), {})
                  and any(x["nombre"] == suyo and distancia(a, x) < 2.0 for x in p["atomos"])]
        if unidos:
            r.update(tipo="cap", cadena=unidos[0]["cadena"])
            caps_de.setdefault(id(unidos[0]), {})[lado] = r
    # Cadena de lo que no es proteína: la de la proteína más cercana
    cas = [(r["cadena"], a) for r in quedan if r["tipo"] == "proteina" for a in r["atomos"] if a["nombre"] == "CA"]
    for r in quedan:
        if r["tipo"] != "proteina" and not r["cadena"] and cas:
            r["cadena"] = min(cas, key=lambda ca: min(distancia(ca[1], a) for a in r["atomos"]))[0]
    # CYX del sistema viejo sin otro SG cerca (un disulfuro que no está en esta geometría): se monta como CYS
    sgs = [(r, a) for r in quedan if r["resn"] == "CYX" for a in r["atomos"] if a["nombre"] == "SG"]
    sueltas, vistas = [], set()
    for r, a in sgs:
        otros = [(distancia(a, b), x) for x, b in sgs if x is not r]
        d, x = min(otros, key=lambda t: t[0]) if otros else (None, None)
        if (d is None or d > SS_CORTE) and id(r) not in vistas:
            vistas |= {id(r), id(x)}
            sueltas.append(f"{r['cadena']}:{r['resi']}{r.get('icode', '')}"
                           + (f" and {x['cadena']}:{x['resi']}{x.get('icode', '')} ({d:.1f} Å)" if x else ""))
    res["cyx_sueltas"] = sueltas
    # Escribir: proteína por cadenas y después lo demás, sin H
    montado = any(k in AGUAS or k in CONTRAIONES for k in res["quitados"])
    lineas = [f"REMARK 999 makep: starting structure rebuilt from {'the built system ' if montado else ''}"
              f"{os.path.basename(ruta)}{'' if montado else ' (residues renamed by MCPB.py)'}\n",
              f"{REMARK_ORIGEN}{sha256_fichero(ruta)}\n"]
    serial = 0
    orden = []
    for r in quedan:
        if r["tipo"] == "proteina":
            c = caps_de.get(id(r), {})
            orden += [c[k] for k in ("N",) if k in c] + [r] + [c[k] for k in ("C",) if k in c]
    orden += [r for r in quedan if r["tipo"] not in ("proteina", "cap")]
    previo = None
    cadena_de = ("proteina", "cap")
    for r in orden:
        if previo is not None and (previo["cadena"] != r["cadena"] or previo["tipo"] not in cadena_de
                                   or r["tipo"] not in cadena_de):
            lineas.append("TER\n")
        for a in r["atomos"]:
            if a["el"] in ("H", "D") or (len(r["atomos"]) > 1 and a["nombre"].startswith("H")):
                continue
            serial += 1
            lineas.append(_linea_limpia("ATOM" if r["tipo"] == "proteina" else "HETATM", serial, a["nombre"],
                                        r["resn"], r["cadena"] or "A", r["resi"], a["x"], a["y"], a["z"], a["el"],
                                        r.get("icode", "")))
        previo = r
    lineas.append("TER\nEND\n")
    quitados = ", ".join(f"{n} {k}" for k, n in res["quitados"].items())
    texto = [f"removed: {quitados + ' and ' if quitados else ''}the hydrogens"]
    if res["cadenas"]:
        texto.append("chains: " + ", ".join(f"{c} {a}-{b}" for c, a, b in res["cadenas"]))
    if res["renombrados"]:
        juntos = {}
        for (v, n), k in res["renombrados"].items():
            juntos.setdefault(n, []).append(v)
        texto.append("renamed (names of MCPB.py): " + ", ".join(f"{' '.join(v)} -> {n}" for n, v in juntos.items())
                     + (". No metal binds the CYS here (CYM in the old system, bound to the metal or cluster that is "
                        "not in this file): free Cys, CYM again if the metal is added" if "CYS" in juntos else ""))
    for v, n in sorted((res.get("oxidacion") or {}).items()):
        texto.append(f"{v} -> {n} changes the charge of the ion ({v} is {CARGA_ION[v]:+d} and {n} "
                     f"{CARGA_ION[n]:+d}): with the names of MCPB.py, {v} can be the name of a site and not of an "
                     f"oxidation state. Check it (charge= in [metals], or {v} back in the PDB)")
    texto += [f"cluster rebuilt: {x}" for x in res["clusters"]]
    if sueltas:
        texto.append(CYX_ANTIGUOS + ", ".join(sueltas))
    if res["sin_resolver"]:
        texto.append(f"{NO_RECONOCIDO}{', '.join(res['sin_resolver'])}. If they are ligands "
                     "renamed by MCPB.py, put their CCD code as residue name in the PDB")
    res["lineas"] = texto
    lineas[2:2] = [f"REMARK 999 makep: {a_ascii(t)}\n" for t in texto]  # en ASCII, como review.txt
    with open(salida, "w") as f:
        f.writelines(lineas)
    return res
