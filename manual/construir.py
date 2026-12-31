#!/usr/bin/env python3
# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later
r"""construir.py: el manual de usuario de makep (manual/makep_manual.html y manual/makep_manual.pdf) desde los
capítulos de manual/fuentes/*.md, en el orden de sus nombres.

Lo que puede cambiar con el código no se escribe a mano: unas directivas, cada una sola en su línea, lo sacan del
código al construir (las opciones de cada comando de sus create_parser, los análisis de JOBS_CONFIG, las colas de
config.QUEUES, la plantilla de makep.conf, la ayuda de makep help, las citas de metodos.REFERENCIAS):

    @options submit-rmsd        la tabla de opciones de un comando (submit-<job>, pipeline, prod, replicas, min,
                                system, derive, landscape, compare, cancel)
    @common_options             las opciones de todos los análisis con la misma ayuda (la cola, la QOS...)
    @analyses                   la tabla de los análisis (JOBS_CONFIG)
    @queues                     la tabla de las colas
    @makep_conf_template        la plantilla de makep.conf (makep conf)
    @makep_help                 lo que escribe makep help
    @references                 las citas de methods.txt

El Markdown es uno reducido, sin dependencias (el portal no tiene pandoc): # capítulo, ## sección, ### subsección
(numeradas), #### sin número; {#id} al final de un título le da su ancla; párrafos; listas con - o 1. (anidadas con
dos espacios); bloques de código con ```; tablas con | (una fila larga sigue en las líneas de debajo, con dos
espacios delante); notas con "> "; en línea, `código`, **negrita**, *cursiva* y
[texto](url) ([](#id): el número y el título de esa sección). Un fichero de fuentes que empieza por "A" es un
apéndice (A, B...).

Fórmulas: $...$ en línea (pegado a lo de dentro: "$5 y $10" no es una fórmula) y, en bloque, $$ al empezar una
línea hasta la que acaba en $$, en LaTeX (el de MathJax). Salen en SVG de MathJax, como las escribe LaTeX: ver
FORMULAS (manual/formulas.json guarda las que ya salieron; las nuevas necesitan node con MathJax, INSTALAR_MATHJAX).

Uso:
    python3 manual/construir.py              escribe el HTML (y las fórmulas nuevas en manual/formulas.json)
    python3 manual/construir.py --pdf        y el PDF (con el Chromium de Playwright, node)
    python3 manual/construir.py --comprobar  rc 1 si el HTML no es el que sale ahora, o el PDF no es el de ese HTML
    python3 manual/construir.py --probar     solo construye, sin escribir nada (un capítulo nuevo: sus errores)
Biblioteca estándar (Python 3.7 o más).
"""

import argparse
import hashlib
import html
import json
import os
import re
import subprocess
import sys
import tempfile

AQUI = os.path.dirname(os.path.abspath(__file__))
RAIZ = os.path.dirname(AQUI)
FUENTES = os.path.join(AQUI, "fuentes")
SALIDA_HTML = os.path.join(AQUI, "makep_manual.html")
SALIDA_PDF = os.path.join(AQUI, "makep_manual.pdf")
HUELLA_PDF = os.path.join(AQUI, "makep_manual.pdf.sha256")  # el sha256 del HTML del que salió el PDF
TITULO = "makep User Manual"
# El perfil de sitio de las tablas (las colas, la ayuda de -q, --qos y makep help) y de los ejemplos del manual: el
# mismo en cualquier máquina, también en una copia nueva de makep sin sites/default. Antes, el de sin MAKEP_SITE (el
# del clúster de origen), que en otro sitio no existe
PERFIL = os.path.join(RAIZ, "sites", "example.conf")


# ---------------------------------------------------------------------------------------------------- lo del código
def _portal():
    """Los módulos del portal (core_37) y de los jobs (prog_jobs), importables"""
    for d in (os.path.join(RAIZ, "core_37"), os.path.join(RAIZ, "prog_jobs")):
        if d not in sys.path:
            sys.path.insert(0, d)


def _parser(comando):
    """El ArgumentParser de un comando de makep, de su create_parser"""
    _portal()
    import importlib
    if comando.startswith("submit-") or comando == "pipeline":
        return _subcomandos()[comando[len("submit-"):] if comando.startswith("submit-") else comando]
    modulo = {"prod": "prod", "replicas": "replicas", "min": "minimizacion", "system": "sistema",
              "derive": "derivar", "landscape": "landscape", "site": "perfil_sitio"}.get(comando)
    if modulo:
        return importlib.import_module(modulo).create_parser()
    if comando in ("compare", "cancel", "doctor"):  # su parser está dentro de main: se captura al pedir -h
        return _capturar({"compare": "compare", "cancel": "cancelar", "doctor": "doctor"}[comando])
    raise ValueError(f"@options: unknown command {comando!r}")


_SUBCOMANDOS = {}


def _subcomandos():
    """{job: subparser} de submit_job.create_parser (uno solo para todo el manual)"""
    if not _SUBCOMANDOS:
        import argparse as ap
        import submit_job
        p = submit_job.create_parser()
        _SUBCOMANDOS.update(next(a for a in p._actions if isinstance(a, ap._SubParsersAction)).choices)
    return _SUBCOMANDOS


class _Capturado(Exception):
    pass


def _capturar(modulo):
    """El parser que crea main() de un módulo (se para en su parse_args, sin hacer nada más)"""
    import argparse as ap
    import importlib
    m = importlib.import_module(modulo)
    visto = []
    original = ap.ArgumentParser.parse_args

    def parar(self, args=None, namespace=None):
        visto.append(self)
        raise _Capturado()
    ap.ArgumentParser.parse_args = parar
    try:
        try:
            m.main(["-h"]) if m.main.__code__.co_argcount else m.main()
        except _Capturado:
            pass
    finally:
        ap.ArgumentParser.parse_args = original
    if not visto:
        raise ValueError(f"@options: {modulo}.main() creates no parser")
    return visto[0]


def _texto_ayuda(accion):
    """La ayuda de una opción como la escribe argparse (%(default)s, %%)"""
    texto = accion.help or ""
    if "%" in texto:
        try:
            texto = texto % dict(vars(accion), prog="makep")
        except (KeyError, TypeError, ValueError):
            texto = texto.replace("%%", "%")
    return texto


def _valor(accion):
    """Lo que toma una opción: su metavar, sus choices o nada (una que no lleva valor)"""
    import argparse as ap
    if isinstance(accion, (ap._StoreTrueAction, ap._StoreFalseAction, ap._StoreConstAction, ap._HelpAction,
                           ap._CountAction)) or accion.nargs == 0:
        return ""
    if accion.metavar:
        m = accion.metavar
        texto = " ".join(m) if isinstance(m, tuple) else m
    elif accion.choices:
        texto = "{" + ",".join(str(c) for c in accion.choices) + "}"
    else:
        texto = accion.dest.upper()
    if accion.nargs in ("+", "*"):
        texto += " ..."
    return texto


def _var(valor):
    """El valor de una opción en <var>, que se puede partir tras cada coma: la lista de jobs de --jobs, sin espacios
    y en una columna que no se parte, ensanchaba la tabla y el Chromium encogía todo el PDF para que cupiera"""
    return "<var>" + html.escape(valor).replace(",", ",<wbr>") + "</var>"


# Las opciones de todos los análisis con la misma ayuda en todos (la cola, la QOS, --after, las réplicas): en la
# tabla de cada uno no se repiten, salen una vez con @common_options. --cpus, --time y --mem sí, que su valor por
# defecto es el de cada job
COMUNES = ("queue", "qos", "after", "replicas", "state")


def _ayuda_comun(dest):
    """La ayuda de una opción común si es la misma en todos los análisis (si no, None: va en la tabla de cada uno)"""
    _portal()
    from modulos.config import JOBS_CONFIG
    ayudas = set()
    for c in JOBS_CONFIG.values():
        a = next((x for x in _parser("submit-" + c["script"])._actions if x.dest == dest), None)
        ayudas.add(_texto_ayuda(a) if a else None)
    return ayudas.pop() if len(ayudas) == 1 else None


def tabla_comunes():
    """HTML: las opciones que tienen todos los análisis, con la misma ayuda"""
    _portal()
    from modulos.cli import OCULTAS
    filas = []
    for a in _parser("submit-rmsd")._actions:
        if a.dest in COMUNES and _ayuda_comun(a.dest) is not None:
            nombres = [o for o in a.option_strings if o not in OCULTAS]
            valor = _valor(a)
            filas.append("<tr><td><code>" + html.escape(", ".join(nombres)) + "</code>"
                         + (" " + _var(valor) if valor else "")
                         + "</td><td>" + _en_linea(_texto_ayuda(a), escapar=True) + "</td></tr>")
    return '<table class="opciones"><tbody>' + "".join(filas) + "</tbody></table>"


def tabla_opciones(comando):
    """HTML: una tabla por grupo de argumentos del comando (posicionales, opciones, y los grupos con título). En un
    análisis (submit-<job>), sin las opciones comunes (@common_options)"""
    _portal()
    from modulos.cli import OCULTAS
    p = _parser(comando)
    quitar = {d for d in COMUNES if _ayuda_comun(d) is not None} if comando.startswith("submit-") else set()
    partes = []
    for grupo in p._action_groups:
        filas = []
        for a in grupo._group_actions:
            if a.help == "==SUPPRESS==" or a.dest == "help" or a.dest in quitar:
                continue
            nombres = [o for o in a.option_strings if o not in OCULTAS] or [a.dest]
            valor = _valor(a)
            filas.append("<tr><td><code>" + html.escape(", ".join(nombres)) + "</code>"
                         + (" " + _var(valor) if valor and a.option_strings else "")
                         + "</td><td>" + _en_linea(_texto_ayuda(a), escapar=True) + "</td></tr>")
        if not filas:
            continue
        titulo = grupo.title or ""
        cabecera = "" if titulo in ("options", "optional arguments", "positional arguments") else (
            '<p class="grupo">' + html.escape(titulo[:1].upper() + titulo[1:]) + "</p>")
        if titulo == "positional arguments":
            cabecera = '<p class="grupo">Arguments</p>'
        partes.append(cabecera + '<table class="opciones"><tbody>' + "".join(filas) + "</tbody></table>")
    uso = "makep " + ("system derive" if comando == "derive" else comando)
    nota = (' <a href="#common-options">and the common options</a>' if quitar else "")
    return f'<p class="uso"><code>{html.escape(uso)} [options]</code>{nota}</p>' + "".join(partes)


def tabla_analisis():
    """HTML: los análisis (los jobs del submenú 4 y los de antes) de JOBS_CONFIG"""
    _portal()
    from modulos.config import JOBS_CONFIG, mem_job
    filas = []
    for k, c in JOBS_CONFIG.items():
        recursos = f"{c['n_cpus']} CPU" + {"siempre": ", 1 GPU",
                                            "opcional": " (1 GPU with --gpu)"}.get(c.get("gpu"), "")
        dep = c.get("depende_de") or ""
        filas.append(f"<tr><td><code>{html.escape(c['script'])}</code></td><td>{html.escape(str(k))}</td>"
                     f"<td>{_en_linea(c.get('ayuda', ''), escapar=True)}</td><td>{html.escape(recursos)}</td>"
                     f"<td>{html.escape(str(c.get('time') or ''))}</td><td>{mem_job(c)} GB</td>"
                     f"<td>{html.escape(dep)}</td></tr>")
    return ('<table class="datos"><thead><tr><th>Job</th><th>Menu</th><th>What it does</th><th>Resources</th>'
            "<th>Time limit</th><th>Memory</th><th>Waits for</th></tr></thead><tbody>" + "".join(filas)
            + "</tbody></table>")


def tabla_colas():
    """HTML: las colas de config.QUEUES"""
    _portal()
    from modulos.config import QUEUES, nombre_corto
    filas = []
    for qid, q in QUEUES.items():
        filas.append(f"<tr><td><code>{html.escape(nombre_corto(q))}</code> ({html.escape(str(qid))})</td>"
                     f"<td><code>{html.escape(q['name'])}</code></td><td>{_en_linea(q.get('description', ''), True)}"
                     "</td></tr>")
    return ('<table class="datos"><thead><tr><th>Queue (-q)</th><th>Partition</th><th>Nodes</th></tr></thead>'
            "<tbody>" + "".join(filas) + "</tbody></table>")


def plantilla_conf():
    _portal()
    from modulos import sim_config
    return "<pre><code>" + html.escape(sim_config.PLANTILLA.rstrip("\n")) + "</code></pre>"


def ayuda_makep():
    """Lo que escribe makep help: los echo de la regla help del Makefile, y las líneas de las colas, que escribe
    prog_bash/perfil.sh con PERFIL (el manual es el mismo en cualquier máquina)"""
    texto = open(os.path.join(RAIZ, "Makefile"), encoding="utf-8").read()
    dentro, lineas = False, []
    for linea in texto.splitlines():
        if linea.startswith("help:"):
            dentro = True
            continue
        if dentro and not linea.startswith("\t"):
            break
        if dentro and "_makep_ayuda_colas" in linea:
            entorno = {k: v for k, v in os.environ.items() if k != "_MAKEP_ROOT"}
            entorno["MAKEP_SITE"] = PERFIL
            lineas += subprocess.run(["bash", "-c", f'source "{RAIZ}/prog_bash/perfil.sh" && _makep_ayuda_colas'],
                                     capture_output=True, text=True, check=True, env=entorno).stdout.splitlines()
            continue
        m = re.match(r'\t@echo "(.*)"\s*$', linea) if dentro else None
        if m:
            t = m.group(1).replace('\\"', '"').replace("\\\\", "\\").replace("$(PROG_ROOT)", "<makep folder>")
            lineas.append(t)
    while lineas and lineas[0].strip() == "":
        lineas.pop(0)
    # el rótulo de letras grandes de arriba no aporta nada en el papel
    while lineas and not lineas[0].startswith("="):
        lineas.pop(0)
    return "<pre><code>" + html.escape("\n".join(lineas[1:])) + "</code></pre>"


def citas():
    _portal()
    import metodos
    return ("<ol class=\"citas\">" + "".join(f"<li><b>{html.escape(k)}</b>. {html.escape(v)}</li>"
                                              for k, v in metodos.REFERENCIAS.items()) + "</ol>")


DIRECTIVAS = {
    "@options": tabla_opciones,
    "@common_options": tabla_comunes,
    "@analyses": tabla_analisis,
    "@queues": tabla_colas,
    "@makep_conf_template": plantilla_conf,
    "@makep_help": ayuda_makep,
    "@references": citas,
}


# ---------------------------------------------------------------------------------------------------- fórmulas
# Las fórmulas, en LaTeX, salen como las escribe LaTeX: en SVG de MathJax (mathjax-full, la versión de MATHJAX), las
# mismas en cualquier navegador y en el PDF, sin letras que cargar. MathJax corre con node solo al escribir el manual y
# solo para las fórmulas nuevas: lo que ya salió está en manual/formulas.json (el SVG de cada fórmula y el trazo de
# cada letra que usan), que va a git, y con él construir no necesita node (--comprobar, check.sh). Una fórmula que no
# está ahí sin MathJax a mano, o que MathJax no entiende, es un error al construir
FORMULAS = os.path.join(AQUI, "formulas.json")
MATHJAX = "3.2.2"
DIR_MATHJAX = os.path.join(os.path.expanduser("~"), ".cache", "makep_mathjax")  # su node_modules
INSTALAR_MATHJAX = f"npm install --prefix {DIR_MATHJAX} mathjax-full@{MATHJAX}"
ESCALA_FORMULAS = 1.08  # la altura de la x de MathJax (0,442 em) a la de la letra del texto (Charter, Georgia: 0,48)
_EX_POR_EM = 2  # MathJax mide en ex, con em = 16 px y ex = 8 px (NODE_MATHJAX)
_TABLA = None  # manual/formulas.json, leído una vez
_RECOGIDAS = None  # mientras recoger_formulas: las claves de las fórmulas, en orden

NODE_MATHJAX = r"""
const fs = require('fs');
let paquete;
try { paquete = require('mathjax-full/package.json'); } catch (e) { console.error('NO_MATHJAX'); process.exit(3); }
if (paquete.version !== process.argv[2]) { console.error('MATHJAX ' + paquete.version); process.exit(3); }
const {mathjax} = require('mathjax-full/js/mathjax.js');
const {TeX} = require('mathjax-full/js/input/tex.js');
const {SVG} = require('mathjax-full/js/output/svg.js');
const {liteAdaptor} = require('mathjax-full/js/adaptors/liteAdaptor.js');
const {RegisterHTMLHandler} = require('mathjax-full/js/handlers/html.js');
const {AllPackages} = require('mathjax-full/js/input/tex/AllPackages.js');
const adaptor = liteAdaptor();
RegisterHTMLHandler(adaptor);
const tex = new TeX({packages: AllPackages, formatError: (jax, err) => { throw err; }});
const svg = new SVG({fontCache: 'global'});
const doc = mathjax.document('', {InputJax: tex, OutputJax: svg});
const salida = {formulas: {}, glifos: {}, errores: {}};
for (const [clave, texto, bloque] of JSON.parse(fs.readFileSync(0, 'utf8'))) {
  try {
    const nodo = doc.convert(texto, {display: bloque, em: 16, ex: 8, containerWidth: 16000});
    salida.formulas[clave] = adaptor.innerHTML(nodo);
  } catch (e) { salida.errores[clave] = e.message; }
}
for (const p of adaptor.childNodes(svg.fontCache.getCache())) {
  salida.glifos[adaptor.getAttribute(p, 'id')] = adaptor.getAttribute(p, 'd');
}
process.stdout.write(JSON.stringify(salida));
"""


def _clave(texto, bloque):
    """La clave de una fórmula en manual/formulas.json: $ o $$ y su LaTeX, con los espacios juntos"""
    return ("$$ " if bloque else "$ ") + " ".join(texto.split())


def tabla_formulas():
    """manual/formulas.json: {"mathjax": versión, "formulas": {clave: SVG}, "glifos": {id: trazo}}"""
    global _TABLA
    if _TABLA is None:
        _TABLA = {"mathjax": MATHJAX, "formulas": {}, "glifos": {}}
        if os.path.exists(FORMULAS):
            with open(FORMULAS, encoding="utf-8") as f:
                _TABLA = json.load(f)
    return _TABLA


def _limpiar_svg(svg):
    """El SVG de MathJax sin lo que no hace falta para dibujarlo (data-*, los xmlns que el HTML no lee, xlink:)"""
    svg = re.sub(r' (data-[\w-]+|xmlns(:xlink)?)="[^"]*"', "", svg)
    return svg.replace("xlink:href=", "href=")


def _en_em(svg):
    """Las medidas del SVG (en ex de MathJax) en em del texto, con ESCALA_FORMULAS"""
    def em(m):
        return f"{m.group(1)}{float(m.group(2)) / _EX_POR_EM * ESCALA_FORMULAS:.3f}em"
    return re.sub(r'((?:width|height)="|vertical-align: )(-?[\d.]+)ex', em, svg)


def formula(texto, bloque=False):
    """Una fórmula en LaTeX -> su SVG (el de manual/formulas.json), con su LaTeX para los lectores de pantalla"""
    clave = _clave(texto, bloque)
    if _RECOGIDAS is not None:
        _RECOGIDAS.append(clave)
        return ""
    svg = tabla_formulas()["formulas"].get(clave)
    if svg is None:
        raise ValueError(f"formula {clave[clave.index(' ') + 1:]!r} is not in manual/formulas.json: python3 "
                         f"manual/construir.py makes it (it needs node with MathJax: {INSTALAR_MATHJAX})")
    return _en_em(svg).replace("<svg ", f'<svg aria-label="{html.escape(" ".join(texto.split()))}" ', 1)


def glifos(cuerpo):
    """El <svg> escondido con el trazo de cada letra que usan las fórmulas del manual (las fórmulas lo nombran)"""
    usados = sorted(set(re.findall(r'<use href="#([^"]+)"', cuerpo)))
    faltan = [g for g in usados if g not in tabla_formulas()["glifos"]]
    if faltan:
        raise ValueError(f"manual/formulas.json does not have the glyphs {', '.join(faltan)}: "
                         "python3 manual/construir.py")
    return ('<svg class="glifos" aria-hidden="true"><defs>'
            + "".join(f'<path id="{g}" d="{tabla_formulas()["glifos"][g]}"></path>' for g in usados)
            + "</defs></svg>") if usados else ""


def recoger_formulas():
    """Las claves de las fórmulas de manual/fuentes, en orden y sin repetir"""
    global _RECOGIDAS
    _RECOGIDAS = []
    try:
        construir()
        return list(dict.fromkeys(_RECOGIDAS))
    finally:
        _RECOGIDAS = None


def con_mathjax(claves):
    """Las fórmulas (sus claves) con MathJax (node): {"formulas": {clave: SVG}, "glifos": {...}, "errores": {...}}"""
    entrada = json.dumps([[c, c[c.index(" ") + 1:], c.startswith("$$")] for c in claves])
    with tempfile.NamedTemporaryFile("w", suffix=".js", delete=False) as f:
        f.write(NODE_MATHJAX)
        script = f.name
    entorno = dict(os.environ, NODE_PATH=os.pathsep.join(
        x for x in (os.path.join(DIR_MATHJAX, "node_modules"), os.environ.get("NODE_PATH")) if x))
    try:
        r = subprocess.run(["node", script, MATHJAX], input=entrada, capture_output=True, text=True, env=entorno)
    except FileNotFoundError:
        raise RuntimeError(f"{len(claves)} new formulas need node with MathJax: {INSTALAR_MATHJAX}")
    finally:
        os.unlink(script)
    if r.returncode != 0:
        raise RuntimeError(f"{len(claves)} new formulas need node with MathJax {MATHJAX}: {INSTALAR_MATHJAX} "
                           f"({r.stderr.strip()[-300:]})")
    return json.loads(r.stdout)


def preparar_formulas(escribir=True):
    """Las fórmulas nuevas de manual/fuentes, con MathJax, a manual/formulas.json (con escribir=False, solo en
    memoria), y fuera las que ya no están. Las que MathJax no entiende, un error con su porqué"""
    global _TABLA
    claves = recoger_formulas()
    tabla = tabla_formulas()
    if tabla.get("mathjax") != MATHJAX:  # otra versión de MathJax: todas de nuevo
        tabla = {"mathjax": MATHJAX, "formulas": {}, "glifos": {}}
    # copias: la tabla cargada (_TABLA) es con la que se compara al final si hay que escribir el fichero
    todas, trazos = dict(tabla["formulas"]), dict(tabla["glifos"])
    nuevas = [c for c in claves if c not in todas]
    if nuevas:
        hechas = con_mathjax(nuevas)
        if hechas["errores"]:
            raise ValueError("MathJax does not understand: " + "; ".join(
                f"{c[c.index(' ') + 1:]!r}: {e}" for c, e in hechas["errores"].items()))
        todas.update({c: _limpiar_svg(s) for c, s in hechas["formulas"].items()})
        trazos.update(hechas["glifos"])
    formulas = {c: todas[c] for c in sorted(claves)}
    usados = sorted(set(re.findall(r'<use href="#([^"]+)"', "".join(formulas.values()))))
    nueva = {"mathjax": MATHJAX, "formulas": formulas, "glifos": {g: trazos[g] for g in usados}}
    if escribir and (nueva != _TABLA or not os.path.exists(FORMULAS)):
        with open(FORMULAS, "w", encoding="utf-8") as f:
            json.dump(nueva, f, ensure_ascii=False, indent=0, sort_keys=True)
            f.write("\n")
        print("written:", os.path.relpath(FORMULAS, RAIZ), f"({len(nuevas)} new formulas)")
    _TABLA = nueva
    return nuevas


# ---------------------------------------------------------------------------------------------------- Markdown
def _sin_corte(antes, svg, despues):
    """Una fórmula en línea con el paréntesis que la abre y la puntuación que la sigue ("$n$-turns,", "($R - 1$)."),
    sin cortar la línea entre ellos: el navegador corta tras un SVG, LaTeX nunca deja ")." solo al principio"""
    return f'<span class="nw">{antes}{svg}{despues}</span>' if antes or despues else svg


def _en_linea(texto, escapar=True):
    """`código`, $fórmula$, **negrita**, *cursiva* y [texto](url) de una línea, en HTML"""
    guardado = []

    def guardar(h):
        guardado.append(h)
        return f"\x00{len(guardado) - 1}\x00"
    # una ruta se puede partir tras cada / (en una tabla, sin eso la columna no cabe en el ancho del A4)
    t = re.sub(r"`([^`]+)`", lambda m: guardar("<code>" + html.escape(m.group(1)).replace("/", "/<wbr>") + "</code>"),
               texto)
    t = re.sub(r"(?<![\\\w$])(\(?)\$(?=\S)([^$]+?)(?<=\S)\$((?:-[A-Za-z]+)?[).,:!?]*)(?![\w$])",
               lambda m: guardar(_sin_corte(m.group(1), formula(m.group(2)), m.group(3))), t)
    # un número con los miles separados por espacios ("53 888 atoms") no se parte al final de una línea
    t = re.sub(r"(?<![\d.,])\d{1,3}(?: \d{3})+(?![\d.,]?\d)", lambda m: m.group(0).replace(" ", "\u00a0"), t)
    if escapar:
        t = html.escape(t, quote=False)
    t = re.sub(r"\[([^\]]*)\]\(([^)\s]+)\)",
               lambda m: guardar(f'<a href="{html.escape(m.group(2))}">{m.group(1) or chr(1) + m.group(2)}</a>'), t)
    t = re.sub(r"\*\*(.+?)\*\*", r"<strong>\1</strong>", t)
    t = re.sub(r"(?<![\w*])\*(?!\s)(.+?)(?<!\s)\*(?![\w*])", r"<em>\1</em>", t)
    while "\x00" in t:
        t = re.sub(r"\x00(\d+)\x00", lambda m: guardado[int(m.group(1))], t)
    return t


def _slug(texto):
    return re.sub(r"[^a-z0-9]+", "-", texto.lower()).strip("-")


class Documento:
    """Los capítulos convertidos, con su numeración, sus anclas y el índice"""

    def __init__(self):
        self.titulos = []  # (nivel, número, id, texto)
        self.ids = set()
        self.partes = []

    def _numero(self, nivel, contadores, apendice):
        contadores[nivel - 1] += 1
        for i in range(nivel, len(contadores)):
            contadores[i] = 0
        primero = chr(ord("A") + contadores[0] - 1) if apendice else str(contadores[0])
        return ".".join([primero] + [str(n) for n in contadores[1:nivel]])

    def capitulo(self, texto, contadores, apendice):
        lineas = texto.splitlines()
        salida = []
        i = 0
        while i < len(lineas):
            linea = lineas[i]
            if not linea.strip():
                i += 1
                continue
            m = re.match(r"^(#{1,4}) (.+?)(?:\s+\{#([a-z0-9-]+)\})?\s*$", linea)
            if m:
                nivel, titulo, ancla = len(m.group(1)), m.group(2), m.group(3)
                numero = self._numero(nivel, contadores, apendice) if nivel <= 3 else ""
                ancla = ancla or _slug(titulo)
                base, n = ancla, 2
                while ancla in self.ids:
                    ancla, n = f"{base}-{n}", n + 1
                self.ids.add(ancla)
                self.titulos.append((nivel, numero, ancla, titulo))
                prefijo = ("Appendix " if apendice and nivel == 1 else "") + (numero + " " if numero else "")
                salida.append(f'<h{nivel} id="{ancla}"><span class="num">{html.escape(prefijo)}</span>'
                              f"{_en_linea(titulo)}</h{nivel}>")
                i += 1
                continue
            if linea.startswith("```"):
                j = i + 1
                while j < len(lineas) and not lineas[j].startswith("```"):
                    j += 1
                salida.append("<pre><code>" + html.escape("\n".join(lineas[i + 1:j])) + "</code></pre>")
                i = j + 1
                continue
            if linea.startswith("$$"):  # una fórmula en bloque, de $$ a $$ (en una línea o en varias)
                j = i
                while not (lineas[j].rstrip().endswith("$$") and (j > i or len(lineas[j].strip()) > 2)):
                    j += 1
                    if j >= len(lineas):
                        raise ValueError(f"a $$ formula is not closed: {linea!r}")
                texto = "\n".join(lineas[i:j + 1]).strip()[2:-2]
                salida.append('<div class="formula">' + formula(texto, bloque=True) + "</div>")
                i = j + 1
                continue
            if linea.startswith("@"):
                nombre, _, args = linea.strip().partition(" ")
                if nombre not in DIRECTIVAS:
                    raise ValueError(f"unknown directive {nombre!r}")
                salida.append(DIRECTIVAS[nombre](*args.split()) if args else DIRECTIVAS[nombre]())
                i += 1
                continue
            if linea.startswith("|"):
                j = i + 1  # las filas, y las líneas con dos espacios delante: lo que sigue de la fila de arriba
                while j < len(lineas) and (lineas[j].startswith("|") or lineas[j].startswith("  ")):
                    j += 1
                filas = []
                for x in lineas[i:j]:
                    if x.startswith("|"):
                        filas.append(x.strip())
                    else:
                        filas[-1] += " " + x.strip()
                salida.append(self._tabla(filas))
                i = j
                continue
            if linea.startswith("> "):
                j = i
                while j < len(lineas) and lineas[j].startswith(">"):
                    j += 1
                cuerpo = " ".join(x[1:].strip() for x in lineas[i:j])
                salida.append('<div class="nota"><p>' + _en_linea(cuerpo) + "</p></div>")
                i = j
                continue
            if re.match(r"^(\s*)(-|\d+\.) ", linea):
                j = i
                while j < len(lineas) and lineas[j].strip() and (
                        re.match(r"^(\s*)(-|\d+\.) ", lineas[j]) or lineas[j].startswith("  ")):
                    j += 1
                salida.append(self._lista(lineas[i:j]))
                i = j
                continue
            j = i
            while j < len(lineas) and lineas[j].strip() and not re.match(
                    r"^(#{1,4} |```|@|\||> |\$\$|\s*(-|\d+\.) )", lineas[j]):
                j += 1
            salida.append("<p>" + _en_linea(" ".join(x.strip() for x in lineas[i:j])) + "</p>")
            i = j
        self.partes.append("\n".join(salida))

    def _tabla(self, lineas):
        filas = [[c.strip() for c in re.split(r"(?<!\\)\|", x.strip())[1:-1]] for x in lineas]
        cabecera, cuerpo = filas[0], filas[1:]
        if cuerpo and set("".join(cuerpo[0])) <= set("-: "):  # la línea |---|---| de debajo de la cabecera
            cuerpo = cuerpo[1:]
        celda = lambda c: _en_linea(c.replace("\\|", "|"))  # noqa: E731
        return ('<table class="datos"><thead><tr>' + "".join(f"<th>{celda(c)}</th>" for c in cabecera)
                + "</tr></thead><tbody>" + "".join("<tr>" + "".join(f"<td>{celda(c)}</td>" for c in f) + "</tr>"
                                                   for f in cuerpo) + "</tbody></table>")

    def _lista(self, lineas):
        """Una lista con sus sublistas (por la sangría) y los párrafos de continuación de cada punto"""
        def nivel_de(linea):
            return len(linea) - len(linea.lstrip(" "))
        base = nivel_de(lineas[0])
        ordenada = bool(re.match(r"^\s*\d+\. ", lineas[0]))
        items, actual = [], None
        for linea in lineas:
            m = re.match(r"^(\s*)(-|\d+\.) (.*)$", linea)
            if m and len(m.group(1)) == base:
                actual = [m.group(3)]
                items.append(actual)
            else:
                actual.append(linea)
        partes = []
        for it in items:
            texto, resto = [it[0]], []
            for x in it[1:]:
                if resto or re.match(r"^\s*(-|\d+\.) ", x):
                    resto.append(x)
                else:
                    texto.append(x.strip())
            sub = self._lista(resto) if resto else ""
            partes.append("<li>" + _en_linea(" ".join(texto)) + sub + "</li>")
        etiqueta = "ol" if ordenada else "ul"
        return f"<{etiqueta}>" + "".join(partes) + f"</{etiqueta}>"

    def indice(self):
        lineas = ['<nav class="indice"><h2 class="sin">Contents</h2><ul>']
        for nivel, numero, ancla, titulo in self.titulos:
            if nivel > 2:
                continue
            clase = "cap" if nivel == 1 else "sec"
            lineas.append(f'<li class="{clase}"><a href="#{ancla}"><span class="num">{html.escape(numero)}</span>'
                          f"{_en_linea(titulo)}</a></li>")
        lineas.append("</ul></nav>")
        return "\n".join(lineas)

    def resolver_referencias(self, texto):
        """[](#id) -> el número y el título de esa sección"""
        por_id = {a: (n, t) for _, n, a, t in self.titulos}

        def poner(m):
            ancla = m.group(1)
            if ancla not in por_id:
                return f'<a href="#{ancla}">#{ancla}</a>'  # lo dice enlaces_rotos
            n, t = por_id[ancla]
            return f'<a href="#{ancla}">' + (f"{n} " if n else "") + _en_linea(t) + "</a>"
        return re.sub(r'<a href="#([a-z0-9-]+)">\x01#[a-z0-9-]+</a>', poner, texto)

    def enlaces_rotos(self, texto):
        """Las anclas a las que apunta algún enlace (#id) y que no tiene ningún título"""
        return sorted(set(re.findall(r'<a href="#([^"]+)"', texto)) - self.ids)


CSS = """
:root { --texto: #1d2125; --suave: #5b6570; --linea: #d5dbe1; --fondo-codigo: #f4f6f8; --acento: #0b5cad; }
html { background: #ffffff; font-size: 18px; }
body { font-family: "Charter", "Georgia", "Times New Roman", serif; color: var(--texto); background: #ffffff;
       max-width: 42rem; margin: 0 auto; padding: 2rem 1rem 4rem; line-height: 1.65; font-size: 1rem; }
h1, h2, h3, h4, nav, .portada, table, .uso, .grupo { font-family: "Helvetica Neue", "Arial", sans-serif; }
h1 { font-size: 1.9rem; margin: 3rem 0 1rem; padding-bottom: .3rem; border-bottom: 2px solid var(--texto); }
h2 { font-size: 1.35rem; margin: 2.2rem 0 .6rem; }
h3 { font-size: 1.1rem; margin: 1.6rem 0 .4rem; }
h4 { font-size: 1rem; margin: 1.2rem 0 .3rem; }
h1 .num, h2 .num, h3 .num { color: var(--suave); margin-right: .5rem; }
a { color: var(--acento); text-decoration: none; }
code { font-family: "DejaVu Sans Mono", "Menlo", monospace; font-size: .86em; background: var(--fondo-codigo);
       padding: 0 .2em; border-radius: 3px; }
pre { background: var(--fondo-codigo); padding: .7rem .9rem; border-radius: 4px; overflow-x: auto;
      font-size: .82rem; line-height: 1.4; white-space: pre-wrap; word-break: break-word; }
pre code { background: none; padding: 0; font-size: 1em; }
table { border-collapse: collapse; width: 100%; margin: .6rem 0 1rem; font-size: .86rem; line-height: 1.45; }
th, td { border-bottom: 1px solid var(--linea); padding: .35rem .5rem; text-align: left; vertical-align: top; }
th { border-bottom: 2px solid var(--texto); }
table.opciones td:first-child { width: 34%; white-space: nowrap; }
table.opciones td:first-child code { background: none; padding: 0; }
var { font-family: "DejaVu Sans Mono", monospace; font-size: .8em; color: var(--suave); font-style: normal; }
.uso { margin-bottom: .2rem; } .grupo { font-weight: bold; margin: 1rem 0 .2rem; font-size: .9rem; }
.nota { border-left: 3px solid var(--acento); background: #f1f6fc; padding: .1rem .9rem; margin: 1rem 0; }
.portada { text-align: center; padding: 6rem 0 3rem; }
.portada h1 { border: none; font-size: 2.6rem; margin: 0; }
.portada p { color: var(--suave); }
nav.indice ul { list-style: none; padding: 0; }
nav.indice li.cap { font-weight: bold; margin-top: .5rem; }
nav.indice li.sec { margin-left: 1.6rem; font-size: .93rem; }
nav.indice .num { display: inline-block; min-width: 2.6rem; color: var(--suave); }
h2.sin { border: none; }
ol.citas li { margin-bottom: .3rem; font-size: .9rem; }
svg.glifos { position: absolute; width: 0; height: 0; overflow: hidden; }
.nw { white-space: nowrap; }
.formula { margin: 1rem 0; text-align: center; overflow-x: auto; overflow-y: hidden; }
@media (max-width: 40rem) { table.opciones td:first-child { white-space: normal; width: auto; } }
@page { size: A4; margin: 18mm 20mm 20mm; }
@media print {
  html { font-size: 11pt; }
  body { max-width: none; padding: 0; line-height: 1.5; }
  h1 { break-before: page; margin-top: 0; }
  .portada h1 { break-before: auto; }
  nav.indice { break-before: page; }
  h1, h2, h3, h4 { break-after: avoid; }
  pre, tr, .nota { break-inside: avoid; }
  a { color: var(--texto); }
}
"""


def construir(errores=None):
    """El HTML del manual (un solo fichero). Con una lista en errores, cada error (de un fichero, o un enlace a una
    sección que no existe) se apunta en ella y se sigue; sin ella, el primero para (ValueError)"""
    doc = Documento()
    contadores = [0, 0, 0]
    ficheros = sorted(f for f in os.listdir(FUENTES) if f.endswith(".md"))
    capitulos = [f for f in ficheros if not f.startswith("A")]
    apendices = [f for f in ficheros if f.startswith("A")]
    for f in capitulos + apendices:
        if f == (apendices or [None])[0]:
            contadores = [0, 0, 0]  # los apéndices: A, B...
        try:
            doc.capitulo(open(os.path.join(FUENTES, f), encoding="utf-8").read(), contadores, f in apendices)
        except Exception as e:  # noqa: BLE001  (el fichero y el error, sea cual sea)
            if errores is None:
                raise ValueError(f"manual/fuentes/{f}: {e}")
            errores.append(f"manual/fuentes/{f}: {type(e).__name__}: {e}")
    cuerpo = doc.resolver_referencias("\n".join(doc.partes))
    rotos = doc.enlaces_rotos(cuerpo)
    if rotos:
        texto = "links to sections that do not exist: " + ", ".join("#" + r for r in rotos)
        if errores is None:
            raise ValueError(texto)
        errores.append(texto)
    return f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{TITULO}</title>
<style>{CSS}</style>
</head>
<body>
{glifos(doc.indice() + cuerpo)}
<div class="portada">
<h1>makep</h1>
<p>User manual: molecular dynamics with Amber on a SLURM cluster, from a PDB to the analyses</p>
<p>Albert Plazas López</p>
</div>
{doc.indice()}
{cuerpo}
</body>
</html>
"""


def sha256(texto):
    return hashlib.sha256(texto.encode("utf-8")).hexdigest()


def pdf_al_dia():
    """¿Es el PDF el del HTML que hay (el sha256 que apuntó --pdf al escribirlo)?"""
    if not (os.path.exists(SALIDA_PDF) and os.path.exists(SALIDA_HTML) and os.path.exists(HUELLA_PDF)):
        return False
    return open(HUELLA_PDF).read().strip() == sha256(open(SALIDA_HTML, encoding="utf-8").read())


NODE_PDF = r"""
const { chromium } = require('playwright');
(async () => {
  const [html, pdf] = process.argv.slice(2);
  const browser = await chromium.launch();
  const page = await browser.newPage();
  await page.goto('file://' + html, { waitUntil: 'load' });
  await page.pdf({ path: pdf, format: 'A4', printBackground: true, displayHeaderFooter: true,
    headerTemplate: '<span></span>',
    footerTemplate: '<div style="font-size:8px;width:100%;text-align:center;color:#5b6570">makep User Manual' +
                    ' &middot; <span class="pageNumber"></span> / <span class="totalPages"></span></div>',
    margin: { top: '18mm', bottom: '20mm', left: '20mm', right: '20mm' } });
  await browser.close();
})().catch(e => { console.error(e); process.exit(1); });
"""


def escribir_pdf(ruta_html, ruta_pdf):
    """El PDF del HTML con el Chromium de Playwright (node). Lo que no salga, un error con el porqué"""
    with tempfile.NamedTemporaryFile("w", suffix=".js", delete=False) as f:
        f.write(NODE_PDF)
        script = f.name
    try:
        r = subprocess.run(["node", script, os.path.abspath(ruta_html), os.path.abspath(ruta_pdf)],
                           capture_output=True, text=True)
    finally:
        os.unlink(script)
    if r.returncode != 0:
        raise RuntimeError("the PDF needs node with Playwright and its Chromium: " + (r.stderr or r.stdout)[-800:])


def main(argv=None):
    p = argparse.ArgumentParser(description="Build the makep user manual (HTML, and PDF with --pdf)")
    p.add_argument("--pdf", action="store_true", help="Also the PDF (node with Playwright and Chromium)")
    p.add_argument("--comprobar", "--check", dest="comprobar", action="store_true",
                   help="Only check that the HTML and the PDF are up to date (rc 1 if not)")
    p.add_argument("--probar", "--try", dest="probar", action="store_true",
                   help="Only build it in memory and say what is wrong, without writing anything")
    args = p.parse_args(argv)
    # la ayuda de argparse y las tablas, iguales en cualquier terminal, y con el perfil de los ejemplos (config.py lo
    # lee al importarse, en _portal)
    os.environ["COLUMNS"] = "120"
    os.environ["MAKEP_SITE"] = PERFIL
    if args.probar:
        errores = []
        try:
            preparar_formulas(escribir=False)  # las nuevas, con MathJax si lo hay: que las entienda
        except Exception as e:  # noqa: BLE001  (sin MathJax, o una que no entiende: se dice y se sigue)
            errores.append(f"{type(e).__name__}: {e}")
        texto = construir(errores)
        for e in errores:
            print("ERROR:", e)
        if not errores:
            print(f"ok: the manual builds ({len(texto) // 1024} KB of HTML)")
        return 1 if errores else 0
    if not args.comprobar:
        preparar_formulas()
    texto = construir()
    if args.comprobar:
        # el HTML, un error (sale solo de las fuentes y del código: cualquiera lo rehace). El PDF, un aviso: hace falta
        # node con Playwright, que no hay en todas partes (tests/despliegue.py no deja desplegar con uno viejo)
        actual = open(SALIDA_HTML, encoding="utf-8").read() if os.path.exists(SALIDA_HTML) else ""
        if actual != texto:
            print("ERROR: manual/makep_manual.html is not the one the sources and the code give now: "
                  "python3 manual/construir.py --pdf")
            return 1
        if not pdf_al_dia():
            print("WARNING: manual/makep_manual.pdf is not the one of the HTML: python3 manual/construir.py --pdf "
                  "(it needs node with Playwright) before deploying")
        else:
            print("ok: the user manual (manual/makep_manual.html and .pdf) is up to date")
        return 0
    with open(SALIDA_HTML, "w", encoding="utf-8") as f:
        f.write(texto)
    print("written:", os.path.relpath(SALIDA_HTML, RAIZ))
    if args.pdf:
        escribir_pdf(SALIDA_HTML, SALIDA_PDF)
        with open(HUELLA_PDF, "w") as f:
            f.write(sha256(texto) + "\n")
        print("written:", os.path.relpath(SALIDA_PDF, RAIZ))
    return 0


if __name__ == "__main__":
    sys.exit(main())
