# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
La tarjeta de interacciones de makep report y lo que cambia entre réplicas o estados en makep compare, de lo que
deja el job interactions (interactions_results/summary.json). Portal: Python 3.7, sin numpy.

La tarjeta de cada ligando: la frase de cabecera (la respuesta en diez segundos), el umbral con su deslizador y los
tipos, el frame representativo en 3D (3Dmol.js, dentro del HTML: funciona sin red) y la huella con línea de tiempo
(una fila por interacción: su barra de ocupación con el error por bloques, la marca de la partida y la tira de cuándo
está), hecha aquí con los datos de summary.json. El guion de PyMOL y el CSV del job van dentro, para bajarlos.
"""

import glob
import math
import os
import statistics
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "prog_jobs"))
import dibujo2d  # noqa: E402
import umbrales  # noqa: E402
from utils import (_MISMO_AA, intervalo_welch, t_975, error_media_bloques, numeracion_proyecto,  # noqa: E402
                   ventanas_rle, resumen_job)

RESULTADOS = "interactions_results"
# El visor (3Dmol.js tal cual se publica, core_37/vendor) y las ayudas de Python de los visores 3D, en visor3d (lo
# común de los visores); aquí, reexportadas
from visor3d import (VENDOR, FICHERO_3DMOL, LICENCIA_3DMOL, VERSION_3DMOL, SHA256_3DMOL, ESQUELETO,  # noqa: E402,F401
                     con_esqueleto, esqueleto_de, libreria, aviso_licencia)
# El orden en que salen los tipos (en los botones y, a igual ocupación, en la huella), su nombre y su color: el de
# estilo.COLORES (Okabe-Ito), el mismo que en la figura del job y en PyMOL. Halógeno y metal, en gris oscuro
TIPOS = (("salt_bridge", "Salt bridge", "#D55E00"), ("salt_bridge_water", "Salt bridge (water-mediated)", "#D55E00"),
         ("hbond", "H-bond", "#0072B2"), ("water_bridge", "Water bridge", "#56B4E9"),
         ("water_bridge2", "Water bridge (2 waters)", "#56B4E9"), ("metal", "Metal", "#555555"),
         ("halogen", "Halogen bond (geometric)", "#555555"), ("cation_pi", "Cation-π", "#E69F00"),
         ("pi_stacking", "π-stacking", "#CC79A7"), ("pi_t", "π-stacking (T-shaped)", "#CC79A7"),
         ("hydrophobic", "Hydrophobic", "#009E73"))
NOMBRE_TIPO = {t: n for t, n, _ in TIPOS}
COLOR_TIPO = {t: c for t, _, c in TIPOS}
ORDEN_TIPO = {t: k for k, (t, _, _) in enumerate(TIPOS)}
# Lo que la tarjeta no enseña si no se pide: los puentes por dos aguas (más débiles y muchos más: en el CSV). Lo
# mismo que huella.APARTE, lo que el job deja aparte en su log y en su figura
APARTE = ("water_bridge2",)
UMBRAL = 30.0         # % desde el que se enseña una interacción, si summary.json no lo dice
CONSERVADA = 50.0     # % desde el que una de la partida se da por conservada
CELDAS = 240          # celdas de la tira del tiempo, como mucho
DELTA = 30.0          # puntos de ocupación: lo que cambia entre dos estados (como los puentes de la proteína)
MAX_CAMBIOS = 20      # filas por grupo en compare
PASO = 5              # el paso del deslizador del umbral, si summary.json no lo dice (huella.PASO)
MIN_ESTRICTOS = 10.0  # % desde el que un residuo sale en la tabla de los puentes de H con el criterio estricto


from tema import e, clave_residuo, json_en_html, nombre_residuo  # noqa: E402,F401  (json_en_html: informe_agua...)
import piezas  # noqa: E402
from piezas import cifra, error_celda  # noqa: E402
from metodos import _y  # noqa: E402
from metodos_proyecto import _opcion, _sobre  # noqa: E402


def cargar(carpeta="."):
    """El summary.json de interactions_results/ de esa carpeta, o None"""
    return resumen_job(carpeta, RESULTADOS, "ligandos")


def fichas(carpeta="."):
    """Las fichas de los ligandos con tarjeta en esa carpeta (la ficha de los demás dice cómo hacerla)"""
    datos = cargar(carpeta)
    return {x.get("ficha") for x in datos["ligandos"]} if datos else set()


def tiempo(ns):
    """'40 fs', '12 ps', '3.4 ns', '250 ns'"""
    if ns is None:
        return "-"
    if 0 < ns < 0.0001:
        return f"{ns * 1e6:.0f} fs"
    if ns < 1:
        return f"{ns * 1000:.{1 if ns < 0.01 else 0}f} ps"
    return f"{ns:.{1 if ns < 10 else 0}f} ns"


# ------------------------------------------------------------------------------------------------- la frase
def cuentas(lig, umbral=UMBRAL, conservada=CONSERVADA):
    """Las cuentas de la frase de cabecera: {"total", "arriba" (>= umbral), "mitad" (>= 50 %), "partida" (las de la
    estructura de partida, sin las "possible"), "conservadas" y "perdidas" (de esas, las de >= conservada y las
    demás), "nuevas" (>= conservada y no en la partida), "posibles"}. Sin lo de APARTE"""
    filas = [x for x in lig.get("interacciones") or [] if x["tipo"] not in APARTE]
    partida = [x for x in filas if x.get("partida") == "yes"]
    con_partida = any(x.get("partida") is not None for x in filas)
    return {"total": len(filas), "arriba": sum(1 for x in filas if x["ocupacion"] >= umbral),
            "mitad": sum(1 for x in filas if x["ocupacion"] >= 50.0),
            "partida": len(partida) if con_partida else None,
            "conservadas": sum(1 for x in partida if x["ocupacion"] >= conservada),
            "perdidas": [x for x in partida if x["ocupacion"] < conservada],
            "nuevas": sum(1 for x in filas if x.get("partida") == "no" and x["ocupacion"] >= conservada),
            "posibles": sum(1 for x in filas if x.get("partida") == "possible")}


def perdida_texto(x, filas, conservada=CONSERVADA):
    """Una interacción de la partida que se pierde, para "Lost from the start": su tipo, su residuo con sus átomos y su
    ocupación y, si otra fila del mismo tipo y residuo se conserva (otros átomos), cuál. Sin los átomos, "H-bond GLH
    A:57 (22 %)" parecía contradecir su fila al 95 %, la de otro oxígeno (7BW1). Con los
    átomos del ligando si otra de las perdidas tiene los mismos del residuo, y con su papel ("as donor") si también
    tiene los del ligando (los dos sentidos de un puente de H): se leían igual"""
    def atomos(f):
        return "/".join(f.get("atomos_res") or [])
    texto = f"{NOMBRE_TIPO.get(x['tipo'], x['tipo'])} {x['residuo']}"
    texto += f" {atomos(x)}" if atomos(x) else ""
    iguales = [f for f in filas if f is not x
               and (f["tipo"], f["residuo"], atomos(f)) == (x["tipo"], x["residuo"], atomos(x))
               and f.get("partida") == "yes" and f["ocupacion"] < conservada]
    if x.get("atomos_lig") and iguales:
        texto += f" with {'/'.join(x['atomos_lig'])}"
        if x.get("sentido") and any(f.get("atomos_lig") == x["atomos_lig"] for f in iguales):
            texto += f" as {x['sentido'].split('-')[0]}"  # el sentido da primero el papel del ligando
    otra = max((f for f in filas if f is not x and f["tipo"] == x["tipo"] and f["residuo"] == x["residuo"]
                and f["ocupacion"] >= conservada), key=lambda f: f["ocupacion"], default=None)
    if otra is not None:
        return (f"{texto} ({x['ocupacion']:.0f} %, kept by {atomos(otra) or 'other atoms'} at "
                f"{otra['ocupacion']:.0f} %)")
    return f"{texto} ({x['ocupacion']:.0f} %)"


def _n(n, uno, varios=None):
    return f"<b>{n}</b> {uno if n == 1 else (varios or uno + 's')}"


def frase(lig, umbral=UMBRAL, conservada=CONSERVADA):
    """La frase de cabecera (HTML): cuántas interacciones aguantan y qué pasa con las de la estructura de partida"""
    c = cuentas(lig, umbral, conservada)
    quien = e(lig.get("etiqueta") or lig.get("ficha"))
    if not c["total"]:
        return f"No interaction of {quien} with its surroundings was found in the analysed frames."
    texto = (f"{_n(c['arriba'], 'interaction')} of {quien} {'is' if c['arriba'] == 1 else 'are'} present in at least "
             f"{umbral:g} % of the frames ({_n(c['mitad'], 'of them', 'of them')} in more than half).")
    if c["partida"] is None:
        return texto + " There is no starting structure to compare with."
    if not c["partida"]:
        texto += " None of them was in the starting structure"
    else:
        perdidas = len(c["perdidas"])
        texto += (f" Of the {_n(c['partida'], 'interaction')} of the starting structure, "
                  f"<b>{c['conservadas']}</b> {'is' if c['conservadas'] == 1 else 'are'} kept and "
                  f"<b>{perdidas}</b> lost")
    texto += (f", and {_n(c['nuevas'], 'new one')} appear{'s' if c['nuevas'] == 1 else ''}."
              if c["nuevas"] else ".")
    if c["posibles"]:
        mas = _n(c['posibles'], 'more', 'more')
        texto += (f" {mas} {'was' if c['posibles'] == 1 else 'were'} possible in the start "
                  "(by distance: the H of a donor that rotates were placed by the build).")
    return texto


# ---------------------------------------------------------------------------------------------- la huella
def celdas_tira(tramos, n, maximo=CELDAS):
    """La tira de cuándo está, en `maximo` celdas como mucho: [(celda, fracción de sus frames con la interacción)] de
    las que no están vacías, y cuántas celdas hay. tramos: [[inicio, largo]] (frames)"""
    if n <= 0:
        return [], 0
    celdas = min(n, maximo)
    suma = [0.0] * celdas
    for a, largo in tramos:
        for f in range(a, min(n, a + largo)):
            suma[f * celdas // n] += 1.0
    por_celda = [0] * celdas
    for f in range(n):
        por_celda[f * celdas // n] += 1
    return [(k, s / por_celda[k]) for k, s in enumerate(suma) if s], celdas


def _svg_barra(x, color):
    oc, err = x["ocupacion"], x.get("error")
    s = (f'<svg class="ibarra" viewBox="0 0 100 10" preserveAspectRatio="none" role="img">'
         f'<rect x="0" y="0" width="100" height="10" class="ifondo"/>'
         f'<rect x="0" y="1.5" width="{max(0.6, oc):.1f}" height="7" fill="{color}"/>')
    if err:
        s += (f'<line x1="{max(0.0, oc - err):.1f}" x2="{min(100.0, oc + err):.1f}" y1="5" y2="5" class="ierror" '
              'vector-effect="non-scaling-stroke"/>')
    return s + "</svg>"


def _svg_tira(x, n, color, compacta=False):
    """La tira del tiempo de una fila de la huella. compacta (una fila escondida al abrir): sus rectángulos como
    texto (data-c: x,ancho,opacidad en %), que la tarjeta dibuja la primera vez que la fila se ve. En 7BW1 las tiras
    de 708 filas eran 1,8 MB del report y medio DOM, y al abrir se veían 41"""
    celdas, cuantas = celdas_tira(x.get("tramos") or [], n)
    rects = []
    # las celdas seguidas con la misma fracción, en un solo rectángulo (sin costuras entre ellas)
    k = 0
    while k < len(celdas):
        j = k
        while j + 1 < len(celdas) and celdas[j + 1][0] == celdas[j][0] + 1 \
                and round(celdas[j + 1][1], 2) == round(celdas[k][1], 2):
            j += 1
        rects.append((celdas[k][0], celdas[j][0] - celdas[k][0] + 1, 0.25 + 0.75 * celdas[k][1]))
        k = j + 1
    s = (f'<svg class="itira" viewBox="0 0 {max(1, cuantas)} 10" preserveAspectRatio="none" role="img"'
         + (' data-c="' + " ".join(f"{a},{w},{round(100 * o)}" for a, w, o in rects) + '"' if compacta else "")
         + f'><rect x="0" y="0" width="{max(1, cuantas)}" height="10" class="ifondo"/>')
    if not compacta:
        s += "".join(f'<rect x="{a}" y="0" width="{w}" height="10" fill="{color}" opacity="{o:.2f}"/>'
                     for a, w, o in rects)
    return s + "</svg>"


def _valor(v):
    """'3.0', '3.25', '135': un umbral como se escribe en la tarjeta (una distancia redonda, con su decimal)"""
    return f"{v:.1f}" if round(v, 1) == v and v < 20 else f"{v:g}"


MAX_CLASES = 3  # clases de átomos del ligando que se nombran de una fila de los lípidos


def ventanas(x, n):
    """La ocupación de una fila por cuartos de la dinámica: la suya (summary.json) o, en uno de antes, de sus tramos"""
    return x.get("ventanas") or ventanas_rle(x.get("tramos") or [], n)


def texto_ventanas(vs):
    """'by quarters 25 > 40 > 70 > 82 %' ('' sin partes)"""
    return f"by quarters {' > '.join(f'{v:.0f}' for v in vs)} %" if vs else ""


def detalle(x, ns_paso=None, c=None, n=0):
    """Lo que se dice de una interacción bajo su residuo: los átomos, lo propio de su tipo y cuánto dura (con su
    ocupación por cuartos: la forma, que la media y su meseta no dicen). c: los criterios con que se hizo el análisis
    (summary.json: por defecto, los de makep): el puente de H "strong" y el corte de PLIP se dicen con sus umbrales,
    que son claves de makep.conf, no con los de por defecto escritos a mano. n: los frames de la dinámica"""
    tipo = x["tipo"]
    c = dict(umbrales.defecto(), **(c or {}))
    partes = []
    atomos = "/".join(x.get("atomos_lig") or []), "/".join(x.get("atomos_res") or [])
    if atomos[0] and atomos[1]:
        partes.append(f"{atomos[0]} ··· {atomos[1]}" + (" (backbone)" if x.get("principal") else ""))
    elif x.get("pares"):
        partes.append(f"closest {x['pares'][0]['lig']} ··· {x['pares'][0]['res']}")
    # una fila de los lípidos: cada clase de átomos del ligando y cada sentido, con su % (los lípidos se reparten
    # varias interacciones: el par más frecuente no decía cuál de sus partes, y "/" no decía cuánto de cada sentido)
    clases = x.get("por_atomos_lig") or []
    if clases:
        partes.append("ligand atoms " + ", ".join(f"{'/'.join(c['atomos'])} {c['ocupacion']:.0f} %"
                                                  for c in clases[:MAX_CLASES])
                      + (f" and {len(clases) - MAX_CLASES} more" if len(clases) > MAX_CLASES else ""))
    sentidos = x.get("sentidos") or {}
    if len(sentidos) > 1:
        partes.append("both ways (the ligand first): " + ", ".join(f"{k} {v:.0f} %" for k, v in sentidos.items()))
    if tipo == "hbond" and x.get("strong") is not None:
        partes.append(f"strong ({_valor(c['HBOND_STRONG_DA_MAX'])} Å, {c['HBOND_STRONG_DHA_MIN']:g}°) "
                      f"{x['strong']:.0f} %")
    if tipo == "salt_bridge":
        if x.get("con_hbond") is not None:
            partes.append(f"with an H-bond in {x['con_hbond']:.0f} % of its frames")
        modos = x.get("modos") or {}
        bi = sum(v for m, v in modos.items() if m not in ("1:1", "0:0", "1:0", "0:1"))
        if bi >= 50:
            partes.append("bidentate")
        if x.get("por_agua"):
            partes.append(f"through a water {x['por_agua']:.0f} % more")
    if x.get("aguas"):
        nombres = ", ".join(f"{a['agua']} ({a['ocupacion']:.0f} %)" for a in x["aguas"])
        mas = x.get("n_aguas", 0) - len(x["aguas"])
        partes.append(f"through {nombres}" + (f" and {mas} more water{'s' if mas != 1 else ''}" if mas > 0 else ""))
    lip = x.get("lipidos")
    # una fila de los lípidos de la membrana (huella.LIPIDOS): cuántos distintos y los que más (n = 0: solo en la
    # partida, nada que decir)
    if lip and lip.get("n"):
        nombres = ", ".join(f"{a['lipido']} ({a['ocupacion']:.0f} %)" for a in lip.get("lista") or [])
        partes.append(f"with {lip['n']} different lipid{'s' if lip['n'] != 1 else ''}"
                      + (f" ({', '.join(lip.get('tipos') or [])})" if lip.get("tipos") else "")
                      + (f", the most {nombres}" if nombres else ""))
    if tipo == "metal":
        # sin enlazar: un ion 12-6 o 12-6-4 (summary.json no dice cuál)
        partes.append("bonded in the topology (always there)" if x.get("enlazado")
                      else "not bonded in the topology (a nonbonded ion model)")
    if tipo == "halogen":
        partes.append("geometry only: the force field has no σ hole")
    if tipo == "hydrophobic" and x.get("partida") == "yes" and x.get("partida_plip") is not None:
        # solo de las que estaban en la partida: si lo están también con el corte de PLIP (para comparar con él)
        plip = _valor(c["HYD_PLIP_D_MAX"])
        partes.append(f"in the start also at the {plip} Å of PLIP" if x["partida_plip"] == "yes"
                      else f"in the start only beyond the {plip} Å of PLIP")
    if x.get("n_tramos") and x["ocupacion"] < 99.95:
        vida = (f"mean life {tiempo(x['vida_media'])}" if ns_paso else f"mean life {x['vida_media']:.0f} frames")
        partes.append(f"{x['n_tramos']} stretch{'es' if x['n_tramos'] != 1 else ''}, {vida}")
        if texto_ventanas(ventanas(x, n)):
            partes.append(texto_ventanas(ventanas(x, n)))
    return " · ".join(partes)


MARCA_PARTIDA = {"yes": ('<span class="ipartida" title="In the starting structure">◆</span>', "in the start"),
                 "possible": ('<span class="ipartida" title="Possible in the starting structure (by distance: its H '
                              'were placed by the build)">◇</span>', "possible in the start"),
                 "no": ("", "not in the start"), None: ("", "")}


def orden_filas(filas):
    """Las filas en el orden de la huella: de la más a la menos ocupada y, a igual ocupación, por tipo y residuo"""
    return sorted(range(len(filas)), key=lambda k: (-filas[k]["ocupacion"], ORDEN_TIPO.get(filas[k]["tipo"], 99),
                                                     filas[k].get("res") or 0, k))


def eje_tiempo(lig, ns_paso=None):
    """De cuándo a cuándo va la tira del tiempo, en el tiempo de la dinámica (como el frame representativo y la
    figura del job): '0 to 100 ns' o, con un tramo (--range 50%), '50 ns to 100 ns'. Antes contaba desde el
    principio del tramo. Sin tiempos, '500 frames'"""
    t = lig.get("tiempo_ns")
    if not (t and ns_paso):
        return f"{lig.get('frames') or 0} frames"
    desde = t[0] - ns_paso          # el primer frame analizado cubre el paso que acaba en él
    return f"{'0' if desde <= 1e-9 else tiempo(desde)} to {tiempo(t[1])}"


def huella_html(lig, umbral=UMBRAL, ns_paso=None, c=None):
    """La huella con línea de tiempo: una fila por interacción (todas: las de menos del umbral, escondidas, las
    enseña el deslizador). c: los criterios del análisis (detalle)"""
    filas = lig.get("interacciones") or []
    n = lig.get("frames") or 0
    eje = eje_tiempo(lig, ns_paso)
    cab = ('<div class="ifila icab"><span>Interaction</span><span>Type</span><span>% of the frames</span><span></span>'
           f'<span>Over time ({e(eje)}. Darker = more of the cell)</span></div>')
    cuerpo = []
    for k in orden_filas(filas):
        x = filas[k]
        color = COLOR_TIPO.get(x["tipo"], "#555555")
        marca, texto_partida = MARCA_PARTIDA.get(x.get("partida"), ("", ""))
        err = x.get("error") or None  # una serie constante (siempre o nunca) no tiene error
        pct = cifra(x["ocupacion"], err, x.get("meseta"), 0, " %")
        titulo = (f"{x['residuo']}: {NOMBRE_TIPO.get(x['tipo'], x['tipo'])}, "
                  f"{cifra(x['ocupacion'], err, x.get('meseta'), 1, ' %')} of the frames"
                  + (f", {texto_partida}" if texto_partida else "")
                  + (f", mean distance {x['distancia']:.2f} Å" if x.get("distancia") is not None else ""))
        escondida = x["ocupacion"] < umbral or x["tipo"] in APARTE
        cuerpo.append(
            f'<div class="ifila" data-i="{k}" data-o="{x["ocupacion"]:.2f}" data-t="{e(x["tipo"])}" '
            f'title="{e(titulo)}"{" hidden" if escondida else ""}>'
            f'<span class="ires"><i style="background:{color}"></i><b>{e(x["residuo"])}</b>'
            f'<small>{e(detalle(x, ns_paso, c, n))}</small></span>'
            f'<span class="itipo">{e(NOMBRE_TIPO.get(x["tipo"], x["tipo"]))}</span>'
            f'{_svg_barra(x, color)}<span class="ipct">{e(pct)}{marca}</span>'
            f'{_svg_tira(x, n, color, compacta=escondida)}</div>')
    vacio = '<p class="nota ivacio" hidden>No interaction above the threshold.</p>'
    return f'<div class="ihuella">{cab}{"".join(cuerpo)}{vacio}</div>'


# -------------------------------------------------------------------------------------------- la tarjeta
ESTILO = """
.itarjeta { margin:10px 0 28px; }
.ifrase { font-size:16px; margin:10px 0 10px; }
.ibarra_ctl { display:flex; flex-wrap:wrap; align-items:center; gap:10px 14px; margin:10px 0; font-size:13px;
              color:var(--suave); }
.ibarra_ctl input[type=range] { width:150px; vertical-align:middle; }
.ichip { display:inline-flex; align-items:center; gap:5px; border:1px solid var(--borde); border-radius:999px;
         padding:1px 9px; cursor:pointer; user-select:none; color:var(--texto); background:var(--fondo);
         font-size:13px; }
.ichip.off { opacity:.35; }
.ichip i { width:16px; height:0; border-top:3px dashed; display:inline-block; }
.ibtn { font:inherit; font-size:12.5px; color:var(--info); background:var(--fondo); border:1px solid var(--borde);
        border-radius:6px; padding:2px 10px; cursor:pointer; }
.icaja { background:var(--tarjeta); border:1px solid var(--borde); border-radius:8px; padding:10px; margin:0 0 14px; }
.icaja > p { font-size:12.5px; color:var(--suave); margin:6px 0 0; }
.icaja > p b { color:var(--texto); font-weight:600; }
.ivisor { width:100%; height:420px; position:relative; background:#fff; border-radius:4px; overflow:hidden; }
.ivisor .isin { position:absolute; inset:0; display:flex; align-items:center; justify-content:center; color:#59636e;
                font-size:13px; padding:20px; text-align:center; }
.iduo { display:grid; grid-template-columns:minmax(0, 3fr) minmax(0, 2fr); gap:10px; }
.iduo.isolo { grid-template-columns:1fr; }
@media (max-width:900px) { .iduo { grid-template-columns:1fr; } }
.i2d { background:#fff; border-radius:4px; height:420px; overflow:hidden; }
.i2d svg { display:block; width:100%; height:100%; font-family:Arial, Helvetica, sans-serif; }
.i2d text { text-anchor:middle; dominant-baseline:central; }
.i2enl { stroke:#1f2328; stroke-width:0.1; stroke-linecap:round; }
.i2at { font-size:0.95px; font-weight:600; }
.i2pct { font-size:0.62px; font-weight:600; paint-order:stroke; stroke:#fff; stroke-width:0.28px; }
.i2res text { font-size:0.78px; fill:#1f2328; }
.i2hit { stroke:transparent; stroke-width:0.7; stroke-linecap:round; cursor:pointer; pointer-events:stroke; }
.i2res, .i2pct { cursor:pointer; }
.ifila.ifoco { background:var(--tarjeta); box-shadow:inset 3px 0 0 var(--info); }
.i2tip { position:fixed; z-index:20; pointer-events:none; background:#fff; color:#1f2328; border:1px solid #d0d7de;
         border-radius:4px; padding:4px 8px; font-size:12px; line-height:1.35; max-width:340px;
         box-shadow:0 2px 6px rgba(0,0,0,.15); }
.i2tip[hidden] { display:none; }
.ihuella { background:var(--fondo); border-radius:4px; padding:6px 10px; overflow-x:auto; }
.ifila { display:grid; grid-template-columns:minmax(210px, 1.5fr) 150px 150px 92px minmax(220px, 2.6fr); gap:0 12px;
         align-items:center; min-width:860px; padding:3px 0; border-bottom:1px solid var(--borde); cursor:pointer; }
.ifila[hidden] { display:none; }
.ifila:hover, .ifila.sel { background:var(--tarjeta); }
.ifila.icab { color:var(--suave); font-size:12px; cursor:default; border-bottom:1px solid var(--borde); }
.ifila.icab:hover { background:none; }
.ires { display:grid; grid-template-columns:5px 1fr; gap:0 8px; align-items:center; }
.ires i { grid-row:1 / span 2; width:5px; height:100%; min-height:20px; border-radius:2px; }
.ires b { font-weight:600; font-size:13.5px; }
.ires small { color:var(--suave); font-size:11.5px; line-height:1.3; }
.itipo { color:var(--suave); font-size:12.5px; }
.ipct { font-size:13px; font-variant-numeric:tabular-nums; white-space:nowrap; }
.ipartida { margin-left:5px; color:var(--texto); }
.iaus { color:var(--aviso); font-style:normal; font-weight:600; }
.iaus[hidden] { display:none; }
svg.ibarra, svg.itira { display:block; width:100%; height:14px; shape-rendering:crispEdges; }
svg.itira { height:16px; }
.ifondo { fill:var(--borde); opacity:.45; }
.ierror { stroke:var(--texto); stroke-width:1.4; }
.iaviso { border-left:3px solid var(--aviso); background:var(--tarjeta); padding:6px 12px; font-size:13px;
          margin:8px 0; }
"""

# El código de la tarjeta: el umbral y los tipos esconden filas de la huella y líneas del visor, y un clic en una
# fila centra el visor en su residuo. Pasar el ratón por una interacción del diagrama 2D (su línea o su %), por un
# residuo del 2D o por una fila la resalta en las tres vistas (el 2D, el visor y la fila) con un recuadro de lo que es,
# y un clic en el 2D la deja seleccionada como el de la fila. Sin WebGL (o sin 3Dmol), la huella sigue ahí y el
# visor lo dice
SCRIPT = r"""
(function () {
  var CPK = {C: '#b9c0c8', N: '#3050F8', O: '#E8322D', S: '#c9a500', H: '#ffffff', P: '#FF8000', Cl: '#1FA01F',
             CL: '#1FA01F', Br: '#8b4513', BR: '#8b4513', F: '#1FA01F', I: '#940094'};
  var ELEM = {prop: 'elem', map: CPK};
  function sel(p) { return p ? {chain: p[0], resi: p[1]} : null; }
  function pt(a) { return {x: a[0], y: a[1], z: a[2]}; }
  function tarjeta(el, d) {
    var estado = {umbral: d.umbral, off: {}, sel: null, hover: null, clave: null};
    // lo resaltado: lo que esta bajo el raton (hover: [indices de fila]) o, si nada, lo seleccionado con un clic
    function enFoco() { return estado.hover || (estado.sel !== null ? [estado.sel] : null); }
    function destaca(x) { var f = enFoco(); return f !== null && f.indexOf(x.i) >= 0; }
    function apaga(x) { var f = enFoco(); return f !== null && f.indexOf(x.i) < 0; }
    d.aparte.forEach(function (t) { estado.off[t] = true; });
    var filas = Array.prototype.slice.call(el.querySelectorAll('.ifila[data-i]'));
    function visible(x) { return x.o >= estado.umbral && !estado.off[x.t]; }
    var visor = null, formas = [], rotulos = [], puesto = -1;
    // el snapshot del umbral: el que lo tiene entre sus escalones o, si ninguno, el del frame representativo
    var base = 0;
    d.snaps.forEach(function (s, k) { if (!s.r) base = k; });
    function cual() {
      for (var k = 0; k < d.snaps.length; k++) if (d.snaps[k].u.indexOf(estado.umbral) >= 0) return k;
      return base;
    }
    // el residuo de una fila en un snapshot: el suyo (el de los lipidos cambia de un snapshot a otro) o el de la fila
    function suyo(x, snap) { return (snap && snap.p && snap.p[x.i]) || x.p; }
    function f8(v) { var s = (v / 100).toFixed(3); while (s.length < 8) s = ' ' + s; return s; }
    function n5(n) { var s = String(n % 100000); while (s.length < 5) s = ' ' + s; return s; }
    // el PDB de un snapshot: sus residuos (enteros, de su frame) en el sitio de los del frame representativo, de
    // los demas residuos de la proteina solo el esqueleto (la cinta), y sin lo demas de ese frame (sus aguas)
    function pdbDe(s) {
      if (!s.r) return d.pdb;
      var mios = {}, orden = [], n = 0, j = 0;
      s.r.forEach(function (id) {
        var res = d.res[id], lineas = [];
        res[1].forEach(function (at) {
          n++;
          lineas.push((res[0] + '      ').substring(0, 6) + n5(n) + ' ' + at[0] + '   ' + f8(s.x[j]) + f8(s.x[j + 1])
                      + f8(s.x[j + 2]) + '  1.00  0.00          ' + ('  ' + at[1]).slice(-2));
          j += 3;
        });
        var clave = res[1][0][0].substring(9, 15);
        mios[clave] = lineas; orden.push(clave);
      });
      var sale = [], hechos = {};
      d.pdb.split('\n').forEach(function (l) {
        var reg = l.substring(0, 6);
        if (reg !== 'ATOM  ' && reg !== 'HETATM') return;
        var clave = l.substring(21, 27);
        if (mios[clave]) {
          if (!hechos[clave]) { hechos[clave] = true; sale = sale.concat(mios[clave]); }
        } else if (reg === 'ATOM  ' && ['N', 'CA', 'C', 'O'].indexOf(l.substring(12, 16).trim()) >= 0) sale.push(l);
      });
      orden.forEach(function (clave) { if (!hechos[clave]) sale = sale.concat(mios[clave]); });
      return sale.join('\n') + '\nEND\n';
    }
    function dibuja() {
      if (!visor) return;
      var k = cual(), snap = d.snaps[k];
      if (k !== puesto) {
        visor.removeAllModels();
        visor.addModel(pdbDe(snap), 'pdb');
        puesto = k;
      }
      formas.forEach(function (s) { visor.removeShape(s); });
      rotulos.forEach(function (l) { visor.removeLabel(l); });
      formas = []; rotulos = [];
      visor.setStyle({}, {});
      visor.setStyle({hetflag: false}, {cartoon: {color: '#cfd5dc', opacity: 0.7}});
      var carbono = {prop: 'elem', map: Object.assign({}, CPK, {C: '#f2c14e'})};
      d.lig.forEach(function (p) { visor.addStyle(sel(p), {stick: {radius: 0.2, colorscheme: carbono}}); });
      visor.addStyle({elem: ['Mg', 'MG', 'Zn', 'ZN', 'Ca', 'CA', 'Fe', 'FE', 'Mn', 'MN', 'Cu', 'CU', 'Ni', 'NI',
                             'Co', 'CO', 'Na', 'NA', 'K'], hetflag: true}, {sphere: {radius: 0.55}});
      var vis = d.filas.filter(visible), hechos = {}, grupos = {};
      // una forma por color y opacidad (antes una por esfera y por cilindro: cada forma reserva memoria al crearse
      // y la tarjeta rehacía 77 en cada resalte; ahora 9)
      function grupo(clave, estilo) {
        if (!grupos[clave]) { grupos[clave] = visor.addShape(estilo); formas.push(grupos[clave]); }
        return grupos[clave];
      }
      vis.forEach(function (x) {
        var puntos = snap.d[x.i];   // sin puntos: en este snapshot no esta, y no se dibuja
        var p = suyo(x, snap);
        if (!p) return;
        var clave = p.join(':');
        if (!hechos[clave]) {
          hechos[clave] = true;
          var s = sel(p);
          visor.addStyle(Object.assign({not: {atom: ['N', 'C', 'O', 'H']}}, s),
                         {stick: {radius: 0.14, colorscheme: ELEM}});
          if (vis.length <= 12 || destaca(x)) {
            var ca = visor.selectedAtoms(Object.assign({atom: 'CA'}, s))[0];
            var q = ca || (puntos ? pt(puntos[puntos.length - 1]) : null);
            if (q) rotulos.push(visor.addLabel(x.r, {position: {x: q.x, y: q.y, z: q.z}, fontSize: 12,
              fontColor: '#1f2328', backgroundColor: 'white', backgroundOpacity: 0.8, borderThickness: 0,
              inFront: true, alignment: 'center'}));
          }
        }
        if (!puntos) return;
        if (x.bb) visor.addStyle(Object.assign({atom: ['N', 'CA', 'C', 'O', 'H']}, sel(p)),
                                 {stick: {radius: 0.14, colorscheme: ELEM}});
        for (var a = 1; a + 1 < puntos.length; a++)
          grupo('agua', {color: '#56B4E9'}).addSphere({center: pt(puntos[a]), radius: 0.32, color: '#56B4E9'});
        var tenue = apaga(x);
        for (var j = 0; j + 1 < puntos.length; j++) {
          grupo(x.c + (tenue ? 't' : ''), {color: x.c, opacity: tenue ? 0.3 : 1}).addDashedCylinder({
            start: pt(puntos[j]), end: pt(puntos[j + 1]), radius: (0.04 + 0.11 * x.o / 100) * (destaca(x) ? 1.6 : 1),
            color: x.c, dashLength: 0.28, gapLength: 0.16, fromCap: 1, toCap: 1});
        }
      });
      visor.render();
    }
    var caja2 = el.querySelector('.i2d');
    var CPK2 = {N: '#3050F8', O: '#E8322D', S: '#B8960A', P: '#FF8000', F: '#1FA01F', CL: '#1FA01F', BR: '#8B4513',
                I: '#940094'};
    function esc(t) { return String(t).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;'); }
    // el diagrama 2D: el ligando y, de las interacciones que se ven con el umbral, una linea de su atomo a la
    // etiqueta de su residuo con su % encima. Donde va cada etiqueta lo trae calculado (d.d2.lay)
    function g2idx() { return d.d2.de[estado.umbral]; }
    function dibuja2d() {
      if (!caja2 || !d.d2 || g2idx() === undefined) return;
      var cual2 = g2idx(), g = d.d2, lay = g.lay[cual2] || {}, pct = g.pct[cual2] || {}, c = g.cajas[cual2];
      function X(x) { return (x - c[0]).toFixed(2); }
      function Y(y) { return (c[3] - y).toFixed(2); }
      var s = '<svg viewBox="0 0 ' + (c[2] - c[0]).toFixed(2) + ' ' + (c[3] - c[1]).toFixed(2) +
              '" role="img" aria-label="The ligand in 2D with its interactions">';
      g.bo.forEach(function (b) {
        var p = g.at[b[0]], q = g.at[b[1]], dx = q[1] - p[1], dy = q[2] - p[2], l = Math.sqrt(dx * dx + dy * dy) || 1;
        var nx = -dy / l, ny = dx / l;
        [[0], [-0.13, 0.13], [-0.22, 0, 0.22]][Math.min(b[2], 3) - 1].forEach(function (k) {
          s += '<line class="i2enl" x1="' + X(p[1] + k * nx) + '" y1="' + Y(p[2] + k * ny) + '" x2="' +
               X(q[1] + k * nx) + '" y2="' + Y(q[2] + k * ny) + '"/>';
        });
      });
      var vis = d.filas.filter(function (x) { return visible(x) && g.an[x.i] && lay[x.r]; });
      var cajas = {}, textos = '', golpes = '';
      vis.forEach(function (x) {
        var a = g.an[x.i], p = lay[x.r], tenue = apaga(x);
        if (!cajas[x.r]) cajas[x.r] = x.c;      // el color de su interaccion mas frecuente
        var linea = 'x1="' + X(a[0]) + '" y1="' + Y(a[1]) + '" x2="' + X(p[0]) + '" y2="' + Y(p[1]) + '"';
        s += '<line ' + linea + ' stroke="' + x.c + '" stroke-width="' +
             ((0.07 + 0.16 * x.o / 100) * (destaca(x) ? 1.5 : 1)).toFixed(3) +
             '" stroke-dasharray="0.32 0.22" opacity="' + (tenue ? 0.3 : 1) + '"/>';
        golpes += '<line class="i2hit" data-i="' + x.i + '" ' + linea + '/>';   // la zona del raton, invisible
        var q = pct[x.i] || [a[0] + 0.5 * (p[0] - a[0]), a[1] + 0.5 * (p[1] - a[1])];
        textos += '<text class="i2pct" data-i="' + x.i + '" x="' + X(q[0]) + '" y="' + Y(q[1]) + '" fill="' + x.c +
                  '" opacity="' + (tenue ? 0.3 : 1) + '">' + a[2] + ' %</text>';
      });
      g.at.forEach(function (a) {
        if (a[0].toUpperCase() === 'C') return;
        s += '<circle cx="' + X(a[1]) + '" cy="' + Y(a[2]) + '" r="0.5" fill="#fff"/><text class="i2at" x="' +
             X(a[1]) + '" y="' + Y(a[2]) + '" fill="' + (CPK2[a[0].toUpperCase()] || '#1f2328') + '">' + esc(a[0]) +
             '</text>';
      });
      s += golpes;   // encima de los atomos, debajo de las cajas de los residuos y de los %
      Object.keys(cajas).forEach(function (r) {
        var p = lay[r], w = g.letra * r.length + 0.7;
        s += '<g class="i2res" data-r="' + esc(r) + '"><rect x="' + X(p[0] - w / 2) + '" y="' + Y(p[1] + g.alto / 2) +
             '" width="' +
             w.toFixed(2) + '" height="' + g.alto + '" rx="0.3" fill="#fff" stroke="' + cajas[r] +
             '" stroke-width="0.09"/><text x="' + X(p[0]) + '" y="' + Y(p[1]) + '">' + esc(r) + '</text></g>';
      });
      caja2.innerHTML = s + textos + '</svg>';   // los % encima de todo: ninguna caja los tapa
    }
    function pinta() {
      var hay = 0, fuera = 0, snap = d.snaps[cual()];
      filas.forEach(function (f) {
        var x = d.filas[+f.dataset.i], v = visible(x), no = v && !snap.d[x.i];
        f.hidden = !v; hay += v ? 1 : 0; fuera += no ? 1 : 0;
        if (v && !f.__tira) {   // la tira de una fila escondida al abrir, cuando se ve por primera vez
          f.__tira = true;
          var sv = f.querySelector('svg.itira[data-c]'), h = '';
          if (sv) {
            sv.getAttribute('data-c').split(' ').forEach(function (c) {
              if (!c) return;
              c = c.split(',');
              h += '<rect x="' + c[0] + '" y="0" width="' + c[1] + '" height="10" fill="' + x.c + '" opacity="'
                + (c[2] / 100) + '"/>';
            });
            sv.insertAdjacentHTML('beforeend', h);
          }
        }
        f.classList.toggle('sel', estado.sel === x.i);
        f.classList.toggle('ifoco', estado.hover !== null && estado.hover.indexOf(x.i) >= 0);
        var aus = f.querySelector('.iaus');
        if (no && !aus) {   // la marca se crea cuando hace falta: no va en el HTML de cada fila
          aus = document.createElement('em'); aus.className = 'iaus';
          aus.textContent = ' \u00b7 not in this snapshot'; f.querySelector('.ires small').appendChild(aus);
        }
        if (aus) aus.hidden = !no;
      });
      var vacio = el.querySelector('.ivacio'); if (vacio) vacio.hidden = hay > 0;
      var cuenta = el.querySelector('.icuenta'); if (cuenta) cuenta.textContent = hay;
      var cuando = el.querySelector('.icuando'); if (cuando) cuando.textContent = snap.f;
      var nota = el.querySelector('.ifuera');
      if (nota) { nota.hidden = fuera === 0;
        nota.textContent = ' ' + fuera + ' of the ' + hay + ' shown ' + (fuera === 1 ? 'is' : 'are') +
          ' not in this snapshot (marked in the rows below) and ' + (fuera === 1 ? 'is' : 'are') + ' not drawn.'; }
      dibuja2d();
      // el 3D, una vez por fotograma: pasar el ratón por diez filas eran diez reconstrucciones
      if (!pide3d) { pide3d = true; requestAnimationFrame(function () { pide3d = false; dibuja(); }); }
    }
    var pide3d = false;
    var caja = el.querySelector('.ivisor');
    // el visor, cuando se ve su caja (V3D.cuando_se_vea): el 2D, la tabla y los botones van ya
    function tres_d() {
      try {
        if (typeof $3Dmol === 'undefined' || typeof V3D === 'undefined') throw new Error('no 3Dmol');
        visor = V3D.crea(caja);
        var aviso = caja.querySelector('.isin'); if (aviso) aviso.remove();
      } catch (err) { visor = null; }
      el.__visor = visor;   // para la prueba del navegador (tests/navegador_tarjeta.js)
      if (!visor) { caja.setAttribute('data-v3d', 'none'); return; }
      // en grande, con el umbral, los tipos y la cámara (amplia)
      V3D.amplia(caja, visor, [el.querySelector('.ibarra_ctl'), el.querySelector('[data-camara="todo"]'),
                               el.querySelector('[data-camara="sitio"]')]);
      dibuja(); alSitio();
      V3D.botones(caja, visor, 'interactions_3d', true);  // PNG (la cámara tiene sus botones: Back to the site)
      caja.setAttribute('data-v3d', 'ready');
    }
    var deslizador = el.querySelector('input[type=range]');
    if (deslizador) deslizador.oninput = function (ev) {
      estado.umbral = +ev.target.value; el.querySelector('.iu').textContent = estado.umbral; pinta(); };
    Array.prototype.forEach.call(el.querySelectorAll('.ichip'), function (c) {
      c.onclick = function () { var t = c.dataset.tipo; estado.off[t] = !estado.off[t];
        c.classList.toggle('off', !!estado.off[t]); pinta(); };
    });
    // seleccionar una interaccion (un clic en su fila o en el 2D; otro clic la suelta): el visor se acerca a ella
    function elige(i) {
      var x = d.filas[i];
      estado.sel = estado.sel === x.i ? null : x.i; pinta();
      var p = suyo(x, d.snaps[cual()]);
      if (visor && p) visor.zoomTo(estado.sel === null ? {or: d.lig.map(sel)}
                                                       : {or: d.lig.map(sel).concat([sel(p)])}, 500);
    }
    // resaltar al pasar el raton (clave: lo que hay debajo, para no repintar si no cambia)
    function resalta(clave, indices) {
      if (clave === estado.clave) return;
      estado.clave = clave; estado.hover = indices && indices.length ? indices : null; pinta();
    }
    var porFila = {};
    filas.forEach(function (f) {
      porFila[f.dataset.i] = f;
      f.onclick = function () { elige(+f.dataset.i); };
      f.onmouseenter = function () { resalta('f' + f.dataset.i, [+f.dataset.i]); };
      f.onmouseleave = function () { resalta(null, null); };
    });
    if (caja2) {
      var tip = document.createElement('div');
      tip.className = 'i2tip'; tip.hidden = true; document.body.appendChild(tip);
      // lo del 2D bajo el raton: una interaccion (data-i: su linea o su %) o la caja de un residuo (data-r)
      var bajo = function (ev) {
        for (var n = ev.target; n && n !== caja2; n = n.parentNode) {
          if (n.getAttribute && n.getAttribute('data-i') !== null) return {i: +n.getAttribute('data-i')};
          if (n.getAttribute && n.getAttribute('data-r') !== null) return {r: n.getAttribute('data-r')};
        }
        return null;
      };
      var deResiduo = function (r) {
        return d.filas.filter(function (x) { return x.r === r && visible(x) && d.d2 && d.d2.an[x.i]; })
          .sort(function (a, b) { return b.o - a.o; }).map(function (x) { return x.i; });
      };
      caja2.addEventListener('mousemove', function (ev) {
        var b = bajo(ev);
        if (!b) { tip.hidden = true; resalta(null, null); return; }
        var indices = b.i !== undefined ? [b.i] : deResiduo(b.r);
        tip.innerHTML = indices.map(function (i) {
          var f = porFila[i]; return esc(f ? f.getAttribute('title') : d.filas[i].r); }).join('<br>');
        tip.style.left = Math.min(ev.clientX + 14, window.innerWidth - 350) + 'px';
        tip.style.top = (ev.clientY + 14) + 'px'; tip.hidden = false;
        resalta(b.i !== undefined ? 'i' + b.i : 'r' + b.r, indices);
      });
      caja2.addEventListener('mouseleave', function () { tip.hidden = true; resalta(null, null); });
      caja2.addEventListener('click', function (ev) {
        var b = bajo(ev);
        if (!b) return;
        var i = b.i !== undefined ? b.i : deResiduo(b.r)[0];
        if (i !== undefined) elige(i);
      });
    }
    Array.prototype.forEach.call(el.querySelectorAll('[data-baja]'), function (b) {
      b.onclick = function () { V3D.descarga(b.dataset.nombre, d[b.dataset.baja]); };
    });
    pinta();
    // el sitio: el ligando y los residuos de lo que se ve (así abre)
    function alSitio() {
      var cerca = d.filas.filter(visible).map(function (x) { return suyo(x, d.snaps[cual()]); })
        .filter(function (p) { return p; }).map(sel);
      visor.zoomTo({or: d.lig.map(sel).concat(cerca)}); visor.zoom(0.95); visor.render();
    }
    if (caja && d.pdb) {
      if (typeof V3D !== 'undefined') V3D.cuando_se_vea(caja, tres_d); else tres_d();
    }
    // abre en el sitio, y la proteína entera no se veía: un botón para verla y otro para volver
    Array.prototype.forEach.call(el.querySelectorAll('[data-camara]'), function (b) {
      b.onclick = function () {
        if (!visor) return;
        if (b.dataset.camara === 'todo') { visor.zoomTo({hetflag: false}); visor.zoom(0.95); visor.render(); }
        else alSitio();
      };
    });
  }
  // cuando se ha leído la página: 3Dmol.js y V3D van una vez al final del HTML (report.libreria_3d), detrás de
  // las secciones (antes los ponía aquí la tarjeta)
  function arranca() {
    Array.prototype.forEach.call(document.querySelectorAll('.itarjeta[data-datos]'), function (el) {
      var d = JSON.parse(document.getElementById(el.dataset.datos).textContent);
      if (d.pml) {  // el PDB del frame representativo va dentro del guion de PyMOL, entre tres comillas
        var q = '"' + '"' + '"', ini = d.pml.indexOf('read_pdbstr(' + q), fin = d.pml.indexOf(q + ', "complex")');
        d.pdb = (ini >= 0 && fin > ini) ? d.pml.substring(ini + 15, fin) : null;
      }
      tarjeta(el, d);
    });
  }
  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', arranca); else arranca();
})();
"""


def _leer(ruta):
    try:
        with open(ruta, encoding="utf-8") as f:
            return f.read()
    except OSError:
        return None


def _puntos(rep):
    """Los puntos entre los que se dibuja una interacción en un frame (su "rep" o su dibujo en un snapshot): el del
    ligando, el O de cada agua del puente y el del residuo. None si en ese frame no está"""
    if not rep or not rep.get("presente", True) or not rep.get("a") or not rep.get("b"):
        return None
    return [rep["a"]] + [rep[k] for k in ("agua", "agua2") if rep.get(k)] + [rep["b"]]


def modelos_pdb(texto):
    """[[líneas ATOM y HETATM]] de cada MODEL de un PDB (el de los snapshots del job)"""
    modelos = []
    for linea in (texto or "").splitlines():
        if linea.startswith("MODEL"):
            modelos.append([])
        elif modelos and linea[:6] in ("ATOM  ", "HETATM") and len(linea) >= 54:
            modelos[-1].append(linea)
    return modelos


def compactar(modelos):
    """(residuos, [(ids de residuo, coordenadas)]) de los modelos de modelos_pdb, para el HTML: cada residuo una vez
    ([registro, [[columnas 13-27 de su línea: átomo, residuo, cadena y número, elemento]]]), y de cada snapshot sus
    residuos y las coordenadas de sus átomos en centésimas de Å, seguidas (x, y, z de cada uno). Unos 20 bytes por
    átomo en vez de los 79 de una línea de PDB: el código de la tarjeta vuelve a escribir las líneas"""
    residuos, de_clave, snaps = [], {}, []
    for lineas in modelos:
        grupos = []
        for linea in lineas:
            if not grupos or grupos[-1][0] != linea[17:27]:
                grupos.append((linea[17:27], []))
            grupos[-1][1].append(linea)
        ids, coords = [], []
        for _, suyas in grupos:
            clave = (suyas[0][:6],) + tuple((x[12:27], x[76:78].strip()) for x in suyas)
            if clave not in de_clave:
                de_clave[clave] = len(residuos)
                residuos.append([clave[0].strip(), [list(par) for par in clave[1:]]])
            ids.append(de_clave[clave])
            for x in suyas:
                coords += [int(round(100.0 * float(x[30 + 8 * k:38 + 8 * k]))) for k in range(3)]
        snaps.append((ids, coords))
    return residuos, snaps


def dibujo_de(lig, carpeta="."):
    """El dibujo 2D del ligando (summary.json, "dibujo2d"), o None en un análisis de antes. Si el job no tuvo las
    coordenadas de PDBe (una proyección) y ahora están en 00_source/depiction/, con ellas"""
    dib = lig.get("dibujo2d")
    if not dib or not dib.get("atomos"):
        return None
    if dib.get("origen") != "pdbe":
        for dep in dibujo2d.leer_de(dibujo2d.carpeta_source(carpeta), lig.get("nombre")):
            nuevo = dibujo2d.del_ligando([a[0] for a in dib["atomos"]], [a[1] for a in dib["atomos"]],
                                         [(a, b) for a, b, _ in dib.get("enlaces") or []], dep)
            if nuevo:
                return dict(nuevo, de_h=dib.get("de_h") or {})
    return dib


def datos_2d(lig, paso=PASO, carpeta=".", umbral=UMBRAL):
    """El diagrama 2D para el código de la tarjeta: los átomos ("at": [elemento, x, y]) y los enlaces del ligando, el
    punto del ligando de cada interacción con su % ya redondeado ("an", por su posición en la lista: [x, y, %], el
    mismo entero que su fila) y, de cada escalón del deslizador, dónde va la etiqueta de cada residuo con las
    interacciones de ese umbral ("lay": las disposiciones distintas, "de": la de cada umbral), dónde va el % de cada
    línea ("pct") y su caja ("cajas"). Así el diagrama sigue al deslizador sin más cálculo que el de aquí
    (dibujo2d.del_umbral, la misma regla que la figura del job). La caja es la de cada disposición, no una para
    todas: con muchas interacciones raras, la de 0 % dejaba el ligando diminuto con el umbral por defecto. Desde el
    umbral por defecto hacia arriba es una sola (el dibujo no salta al subir) y solo crece por debajo. None sin
    dibujo"""
    dib = dibujo_de(lig, carpeta)
    if not dib:
        return None
    filas = lig.get("interacciones") or []
    lay, pct, de, hechos = [], [], {}, {}
    for u in range(0, 100, paso):
        vis, pos = dibujo2d.del_umbral(dib, filas, u, APARTE)
        clave = tuple(k for k, _, _ in vis)
        if clave not in hechos:
            hechos[clave] = len(lay)
            lay.append(pos)
            pct.append({str(k): v for k, v in dibujo2d.puntos_pct(vis, pos).items()})
        de[str(u)] = hechos[clave]
    cajas = [dibujo2d.caja(dib, [p]) for p in lay]
    arriba = sorted({i for u, i in de.items() if int(u) >= umbral})
    for i in arriba:
        cajas[i] = dibujo2d.caja(dib, [lay[j] for j in arriba])
    return {"o": dib.get("origen"), "at": [a[1:] for a in dib["atomos"]], "bo": dib.get("enlaces") or [],
            "an": {str(k): v + [int(f"{filas[k]['ocupacion']:.0f}")] for k, v in dibujo2d.anclas(dib, filas).items()},
            "lay": lay, "pct": pct, "de": de, "cajas": cajas, "alto": dibujo2d.ALTO, "letra": dibujo2d.ANCHO_LETRA}


def datos_js(lig, umbral, carpeta=".", paso=PASO):
    """Lo que el código de la tarjeta necesita de un ligando: de cada fila, su ocupación, su tipo y su residuo; el
    guion de PyMOL (lleva dentro el PDB del frame representativo: el visor lo saca de ahí) y el CSV del job, para
    bajarlos; el diagrama 2D ("d2", datos_2d); y los snapshots del deslizador ("snaps": de cada uno sus umbrales, su
    frame, dónde se dibuja cada interacción que está en él y, si no es el representativo, sus residuos y sus
    coordenadas, compactar). Un análisis de antes (sin snapshots) tiene uno solo, el de su frame representativo, y
    solo dibuja las que están"""
    interacciones = lig.get("interacciones") or []
    filas = []
    for k, x in enumerate(interacciones):
        filas.append({"i": k, "o": x["ocupacion"], "t": x["tipo"], "c": COLOR_TIPO.get(x["tipo"], "#555555"),
                      "r": x["residuo"], "p": x.get("pdb"), "bb": bool(x.get("principal"))})
    ficheros = lig.get("ficheros") or {}

    def leer(clave):
        return _leer(os.path.join(carpeta, RESULTADOS, ficheros.get(clave) or "")) if ficheros.get(clave) else None

    def cuando(s):
        if s.get("frame") is None:
            return ""
        return f"frame {s['frame']}" + (f", {tiempo(s['ns'])}" if s.get("ns") is not None else "")
    propio = {str(k): _puntos(x.get("rep")) for k, x in enumerate(interacciones)}
    propio = {k: v for k, v in propio.items() if v}
    residuos, compactos = compactar(modelos_pdb(leer("snapshots")))
    snaps = []
    for s in lig.get("snapshots") or []:
        if s.get("representativo"):
            snaps.append({"u": s.get("umbrales") or [], "f": cuando(s), "d": propio})
            continue
        modelo = s.get("modelo")
        if not modelo or modelo > len(compactos):      # sin su PDB (un fichero que falta): ese escalón, sin snapshot
            continue
        dibujo = {k: _puntos(v) for k, v in (s.get("dibujo") or {}).items()}
        snaps.append({"u": s.get("umbrales") or [], "f": cuando(s), "d": {k: v for k, v in dibujo.items() if v},
                      "r": compactos[modelo - 1][0], "x": compactos[modelo - 1][1]})
        # el residuo de una fila de los lípidos en ese snapshot (el que la hace en él, no el del representativo)
        otro = {k: v["pdb_b"] for k, v in (s.get("dibujo") or {}).items() if v and v.get("pdb_b")}
        if otro:
            snaps[-1]["p"] = otro
    if not any("r" not in s for s in snaps):
        snaps.insert(0, {"u": [], "f": cuando(lig.get("representativo") or {}), "d": propio})
    return {"umbral": umbral, "aparte": list(APARTE), "filas": filas, "lig": lig.get("pdb_ligando") or [],
            "snaps": snaps, "res": residuos if any("r" in s for s in snaps) else [],
            "d2": datos_2d(lig, paso, carpeta, umbral), "pml": leer("pml"), "csv": leer("csv")}


def texto_criterios(datos):
    """Los criterios con que se hizo (de su summary.json, de la misma tabla que usa el cálculo), y los que no son los
    de por defecto de makep"""
    c = dict(umbrales.defecto(), **(datos.get("criterios") or {}))
    texto = (f"Criteria. H-bond: D···A ≤ {c['HBOND_DA_MAX']:g} Å, D-H···A ≥ {c['HBOND_DHA_MIN']:g}° and, at a lone "
             f"acceptor, H···A-X ≥ {c['HBOND_HAX_MIN']:g}° (for a carboxylate, phosphate or sulfate, the O closest to "
             f"the H). Salt bridge: closest charged atoms ≤ {c['SALT_D_MAX']:g} Å (its H-bond is part of it, not "
             f"another row). Hydrophobic: apolar carbons (bound only to C or H) ≤ {c['HYD_D_MAX']:g} Å. π-stacking: "
             f"centres ≤ {c['PI_D_MAX']:g} Å, planes ≤ {c['PI_PAR_ANG_MAX']:g}°, offset ≤ {c['PI_PAR_OFFSET_MAX']:g} Å "
             f"(T-shaped: ≤ {c['PI_T_D_MAX']:g} Å, ≥ {c['PI_T_ANG_MIN']:g}°, offset ≤ {c['PI_T_OFFSET_MAX']:g} Å). "
             f"Cation-π: ≤ {c['CATPI_D_MAX']:g} Å and ≤ {c['CATPI_THETA_MAX']:g}° from the ring normal. Halogen bond: "
             f"X···A ≤ sum of van der Waals radii + {c['XB_D_EXTRA']:g} Å and C-X···A ≥ {c['XB_CXA_MIN']:g}°. Metal: "
             f"≤ {c['METAL_D_MAX']:g} Å (Ca ≤ {c['METAL_D_MAX_CA']:g}, Sr ≤ {c['METAL_D_MAX_SR']:g}, Ba ≤ "
             f"{c['METAL_D_MAX_BA']:g} Å). Water bridge: each link an H-bond, "
             f"up to {c['WATER_ORDER_MAX']} water{'s' if c['WATER_ORDER_MAX'] != 1 else ''}, each water followed by "
             "its identity. Equivalent atoms (the two O of a carboxylate) count as one interaction.")
    cambiados = umbrales.cambiados(c)
    if cambiados:
        texto += (" Not the default thresholds of makep: "
                  + ", ".join(f"{k.lower()} = {umbrales.texto_valor(k, v)} (default "
                              f"{umbrales.texto_valor(k, umbrales.UMBRALES[k][0])})" for k, v in cambiados.items())
                  + ".")
    return texto


NOTAS_TIPO = (
    (("salt_bridge", "salt_bridge_water"), "Fixed-charge force fields overstabilize salt bridges: the occupancy of one "
     "exposed to the water is an upper bound."),
    (("cation_pi",), "Cation-π is underestimated without polarization: one that holds is credible, one that is lost "
     "may be the model."),
    (("halogen",), "Halogen bonds are given from geometry only: the force field has no σ hole, so what is seen is a "
     "van der Waals contact."),
    (("water_bridge", "water_bridge2", "salt_bridge_water"), "The lifetimes of the water bridges depend on the water "
     "model (TIP3P diffuses about 2.4 times faster than real water, OPC close to it) and on how often the frames are "
     "saved."),
)


def tarjeta(lig, datos, k, carpeta="."):
    """La tarjeta de un ligando (HTML)"""
    umbral = float(datos.get("umbral") or UMBRAL)
    conservada = float(datos.get("conservada") or CONSERVADA)
    paso = int(datos.get("paso") or PASO)
    ns_paso = datos.get("ns_por_paso")
    filas = lig.get("interacciones") or []
    tipos = [t for t, _, _ in TIPOS if any(x["tipo"] == t for x in filas)]
    ident = f"itarjeta_{k}"
    partes = [f'<div class="itarjeta" data-datos="{ident}"><h3>{e(lig.get("etiqueta") or lig["ficha"])}</h3>',
              f'<p class="ifrase">{frase(lig, umbral, conservada)}</p>']
    for r in lig.get("repulsiones") or []:
        partes.append(
            f'<p class="iaviso">⚠ Repulsion: a group of charge {e(r["carga"])} of the ligand '
            f'({e("/".join(r["atomos_lig"]))}) is within {(datos.get("criterios") or {}).get("SALT_D_MAX", 4.0):g} Å '
            f'of {e(r["residuo"])} ({e("/".join(r["atomos_res"]))}), of the same charge, in {r["ocupacion"]:.0f} % of '
            'the frames. It costs energy even with other interactions around.</p>')
    c = cuentas(lig, umbral, conservada)
    if c["perdidas"]:
        partes.append('<p class="nota">Lost from the start (below '
                      f'{conservada:g} %): ' + e(", ".join(perdida_texto(x, filas, conservada)
                                                            for x in c["perdidas"])) + ".</p>")
    chips = "".join(f'<span class="ichip{" off" if t in APARTE else ""}" data-tipo="{t}">'
                    f'<i style="border-color:{COLOR_TIPO[t]}"></i>{e(NOMBRE_TIPO[t])}</span>' for t in tipos)
    partes.append(
        f'<div class="ibarra_ctl"><label>Show the interactions present in at least <b><span class="iu">{umbral:g}'
        f'</span> %</b> of the frames <input type="range" min="0" max="{100 - paso}" step="{paso}" value="{umbral:g}">'
        '</label>'
        f'{chips}<span><span class="icuenta">{c["arriba"]}</span> shown · thicker line = present more of the time'
        '</span></div>')
    rep = lig.get("representativo") or {}
    cuando = (f"frame {rep.get('frame')}" + (f", {tiempo(rep['ns'])}" if rep.get("ns") is not None else "")) \
        if rep else ""
    ficheros = lig.get("ficheros") or {}
    botones = ""
    if ficheros.get("pml"):  # la cámara del visor: la proteína entera y, otra vez, el sitio (abre en él)
        botones += ('<button class="ibtn" data-camara="todo">Whole protein</button> '
                    '<button class="ibtn" data-camara="sitio">Back to the site</button> ')
        botones += (f'<button class="ibtn" data-baja="pml" data-nombre="{e(ficheros["pml"])}">PyMOL script</button> ')
    if ficheros.get("csv"):
        botones += f'<button class="ibtn" data-baja="csv" data-nombre="{e(ficheros["csv"])}">CSV</button>'
    if ficheros.get("pml"):
        dib = dibujo_de(lig, carpeta)
        de_donde = "" if not dib else (
            "the 2D coordinates are those of PDBe" if dib.get("origen") == "pdbe"
            else "a projection of its 3D structure, there are no 2D coordinates of PDBe for it")
        partes.append(
            f'<div class="icaja"><div class="iduo{"" if dib else " isolo"}"><div class="ivisor"><div class="isin">The '
            f'3D view needs WebGL and JavaScript. If graphics acceleration is off in the browser, turn it on (in '
            f'Chrome: chrome://settings/system) and reload. The structure is in {RESULTADOS}/'
            f'{e(rep.get("pdb", ""))}.</div>'
            '</div>' + ('<div class="i2d"></div>' if dib else "") + '</div>'
            + (f'<p><b>Snapshot for this threshold</b> (<span class="icuando">{e(cuando)}</span>): the frame where '
               'the interactions shown are together (the frequent ones first), so what is drawn exists in it. It '
               'changes with the threshold.' if lig.get("snapshots") else
               # un análisis de la versión 1: un solo frame, el más parecido a las ocupaciones de todas
               f'<p><b>Representative frame</b> (<span class="icuando">{e(cuando)}</span>): the one closest to the '
               'occupancies of the whole run, which may have none of the interactions shown. It does not change '
               'with the threshold: this analysis was made with an earlier method, and makep pipeline --outdated '
               'redoes it with a snapshot for each threshold.')
            + '<span class="ifuera" hidden></span> Drag to rotate, wheel to zoom, click a row below '
            f'to centre on it. <span style="float:right">{botones}</span></p>'
            + ('<p><b>The ligand in 2D</b>: the interactions shown with this threshold, each one a line from its atom '
               f'of the ligand to its residue with its % of the frames ({de_donde}).'
               + (f' The figure for articles, with the ones in {umbral:g} % or more: plots_interactions/'
                  f'{e(ficheros["figura_2d"])} and .pdf.' if ficheros.get("figura_2d") else "") + '</p>'
               if dib else "") + '</div>')
    partes.append(
        f'<div class="icaja">{huella_html(lig, umbral, ns_paso, datos.get("criterios"))}'
        '<p><b>Every interaction over the simulation</b>, one row per interaction. The thin line on the bar is the '
        'block error (*: no plateau, a lower bound). ◆ in the starting structure, ◇ possible there (by distance). A '
        'solid strip is a stable interaction, a broken one comes and goes.</p></div>')
    notas = [texto for tipos_nota, texto in NOTAS_TIPO if any(x["tipo"] in tipos_nota for x in filas)]
    partes.append("<details class='graficas'><summary>Criteria and what the model does not describe</summary>"
                  f"<p class='nota'>{e(texto_criterios(datos))}</p>"
                  + "".join(f"<p class='nota'>{e(t)}</p>" for t in notas)
                  + f"<p class='nota'>Files in {RESULTADOS}/: every event frame by frame with what was measured "
                    f"({e(ficheros.get('sucesos', ''))}: another criterion without reading the trajectory again), the "
                    "representative frame, the PyMOL script and the CSV with all the interactions, also the ones "
                    "below the threshold and the bridges through two waters.</p></details>")
    partes.append(f'<script type="application/json" id="{ident}">{json_en_html(datos_js(lig, umbral, carpeta, paso))}'
                  "</script></div>")
    return "".join(partes)


def puentes_estrictos(datos):
    """Los puentes de H con el criterio estricto de cada ligando (hbonds_strong de summary.json, de
    huella.puentes_estrictos): {"criterio": {"dist", "angulo"}, "ligandos": [{"ficha", "n_medio", "n_sd", "n_error",
    "meseta", "frames_con_puente", "residuos": [{"residuo", "ocupacion", "error", "meseta"}]}]}, o None si ningún
    ligando los tiene. El criterio, el del primero que lo dice"""
    ligandos = [dict(lig["hbonds_strong"], ficha=lig.get("ficha")) for lig in (datos or {}).get("ligandos") or []
                if lig.get("hbonds_strong")]
    if not ligandos:
        return None
    return {"criterio": ligandos[0].get("criterio") or {}, "ligandos": ligandos}


def tabla_estrictos(datos, tabla, minimo=MIN_ESTRICTOS):
    """La tabla del report de los puentes de H con el criterio estricto (el de hbond de cpptraj): por ligando,
    cuántos por frame con su error por bloques, en qué parte de los frames hay alguno y los residuos desde minimo %.
    '' si el análisis no los tiene"""
    hb = puentes_estrictos(datos)
    if not hb:
        return ""
    filas = []
    for lig in hb["ligandos"]:
        err = error_celda(lig.get("n_error"), lig.get("meseta"))
        residuos = ", ".join(
            f"{r['residuo']} " + cifra(r["ocupacion"], r.get("error") or None, r.get("meseta"), 0, " %")
            for r in lig.get("residuos") or [] if r["ocupacion"] >= minimo) or "-"
        filas.append((f"<b>{e(lig['ficha'])}</b>", e(f"{lig['n_medio']:.2f} ± {lig['n_sd']:.2f}"), err,
                      e(f"{lig['frames_con_puente']:.0f} %"), e(residuos)))
    c = hb["criterio"]
    return ("<h3>H bonds with the strict criterion, per residue</h3>"
            + tabla(["Ligand", "Bonds per frame", "Error of the mean", "Frames with any", "Residues (occupancy)"],
                    filas, numericas=(1, 2, 3))
            + f"<p class='nota'>Donor–acceptor ≤ {c.get('dist', 3.0):g} Å and angle D–H···A ≥ "
              f"{c.get('angulo', 135):g}° (the strong column of the cards, the criterion of cpptraj hbond), with the "
              "protein and the other ligands, those inside a salt bridge too. Per residue: % of the frames with any "
              f"such bond with it ± its block error (*: no plateau, a lower bound). Shown: the residues in {minimo:g} "
              "% or more. makep compare compares them between replicas and states.</p>")


def seccion(galeria=piezas.galeria_plegada, carpeta=".", tabla=piezas.tabla):
    """La sección "Interactions" de makep report ("" sin interactions_results/): una tarjeta por ligando, y detrás el
    visor (una vez) y el código. galeria: f(imágenes) -> las figuras del job, plegadas. tabla: la de report
    (compare.tabla), para la tabla de los puentes de H con el criterio estricto"""
    datos = cargar(carpeta)
    if not datos:
        return ""
    partes = ["<h2 id='interactions'>Interactions</h2>"]
    # las coordenadas 2D de PDBe de los ligandos que el job dibujó como proyección (un proyecto de antes, enviado
    # sin red): se bajan ahora si se puede, y la tarjeta las usa
    source = dibujo2d.carpeta_source(carpeta)
    if source:
        dibujo2d.bajar(source, [c for lig in datos["ligandos"]
                                if (lig.get("dibujo2d") or {}).get("origen") == "projection"
                                for c in dibujo2d.codigos(lig.get("nombre"))], timeout=6)
    for aviso in datos.get("avisos_carga") or []:
        partes.append(f'<p class="iaviso">⚠ {e(aviso)}. Its charged groups may be missing in the salt bridges.</p>')
    for k, lig in enumerate(datos["ligandos"]):
        partes.append(tarjeta(lig, datos, k, carpeta))
    if tabla:
        partes.append(tabla_estrictos(datos, tabla))
    # la figura del diagrama 2D no va dentro del HTML (unos 75 KB por ligando en base64 de lo que la tarjeta ya
    # dibuja): la tarjeta dice dónde está
    figuras = [f for f in sorted(glob.glob(os.path.join(carpeta, "plots_interactions", "*.png")))
               if not f.endswith("_2d.png")]
    if figuras and galeria:  # (la huella repite la de la tarjeta: por su ruta, sin incrustarla)
        import tema
        partes.append(tema.rutas_png(figuras, "Figures for articles"))
    partes.append(f"<script>{SCRIPT}</script>")  # 3Dmol.js y V3D, una vez al final del report (report.libreria_3d)
    return "".join(partes)


# ------------------------------------------------------------------------------------------------ compare
# Lo que junta por_interaccion, dicho bajo sus tablas (la tarjeta de una réplica da una fila por grupo del ligando)
NOTA_UNION = ("A row can join the groups of the ligand that the same residue binds: its % is that of the frames with "
              "any of them.")
# Los átomos de la cadena principal, los mismos en todos los estados de un aminoácido (y los de un extremo)
PRINCIPAL = frozenset(("N", "H", "HN", "H1", "H2", "H3", "CA", "HA", "HA2", "HA3", "C", "O", "OXT", "OT1", "OT2"))
LATERAL = "side chain"


def nombres_residuos(datos, carpeta):
    """{residuo por su número del PDB: su nombre (GLU, GLH...)} en una réplica: el de las filas de sus interacciones
    (datos, su summary.json) y, de los que no tienen ninguna, el del numbering.txt de su build (salvo HIS, que en la
    topología es otro nombre)"""
    res = {clave: nombre for clave, nombre in numeracion_proyecto(carpeta).values() if nombre != "HIS"}
    for lig in datos["ligandos"]:
        res.update((clave_residuo(x["residuo"]), nombre_residuo(x["residuo"])) for x in lig.get("interacciones") or [])
    return res


def estados_residuos(nombres):
    """{residuo: {aminoácido: [los nombres de sus estados]}} de los residuos que tienen más de un estado del mismo
    aminoácido (GLU y GLH, HID y HIE: utils._MISMO_AA) entre las réplicas que se comparan (nombres: el
    nombres_residuos de cada una), en su orden. Uno mutado (GLY y ASP) no está: son dos aminoácidos"""
    vistos = {}
    for de_una in nombres:
        for clave, nombre in de_una.items():
            suyos = vistos.setdefault(clave, {}).setdefault(_MISMO_AA.get(nombre, nombre), [])
            if nombre not in suyos:
                suyos.append(nombre)
    varios = {clave: {aa: ns for aa, ns in por_aa.items() if len(ns) > 1} for clave, por_aa in vistos.items()}
    return {clave: por_aa for clave, por_aa in varios.items() if por_aa}


def etiqueta_estados(clave, nombres):
    """'GLU/GLH A:10' (o 'GLU/GLH36' con el número del top): un residuo con los nombres de sus estados"""
    return "/".join(nombres) + (" " if ":" in clave else "") + clave


def nota_estados(claves, estados):
    """Lo que dice la nota de una tabla de compare si en sus filas (claves, las de por_interaccion) hay un residuo con
    más de un estado (estados, de estados_residuos), o ''"""
    con = [etiqueta_estados(r, ns) for r in dict.fromkeys(k[1] for k in claves) for ns in estados.get(r, {}).values()]
    if not con:
        return ""
    return e(f" Not in the same state in all the replicas: {', '.join(con)}. The side chain of such a residue is "
             "compared as a whole, and a salt bridge or a cation-π needs its charged form, so look at its H bonds too.")


def _aminoacido(residuo):
    """'GLH A:10' -> 'GLU': el aminoácido de la etiqueta de un residuo, sea cual sea su estado (utils._MISMO_AA)"""
    nombre = nombre_residuo(residuo)
    return _MISMO_AA.get(nombre, nombre)


def por_interaccion(lig, estados=None):
    """{(tipo, residuo por su número del PDB, átomos del residuo): {"etiqueta", "ocupacion", "error", "meseta"}} de
    un ligando. Las filas que solo cambian en los átomos del ligando (otro O del ligando con el mismo grupo del
    residuo) se juntan: la unión de sus tramos, y su error por bloques el de la serie de esa unión (los tramos son
    la serie entera: utils.error_media_bloques, como el job). Antes, el mayor de los errores de las filas, que no es
    el de la unión, y sin su meseta.
    estados (estados_residuos): de un residuo con otro estado en alguna réplica se juntan igual las filas de su cadena
    lateral, con (LATERAL, aminoácido) en vez de sus átomos: los dos O de un GLU son un grupo y los de un GLH dos, y
    la misma interacción salía perdida en uno y ganada en el otro"""
    n = lig.get("frames") or 0
    grupos = {}
    for x in lig.get("interacciones") or []:
        if x["tipo"] in APARTE:
            continue
        residuo, atomos = clave_residuo(x["residuo"]), tuple(sorted(x.get("atomos_res") or []))
        aa = _aminoacido(x["residuo"])
        if aa in (estados or {}).get(residuo, {}) and not PRINCIPAL.issuperset(atomos):
            atomos = (LATERAL, aa)
        grupos.setdefault((x["tipo"], residuo, atomos), []).append(x)
    res = {}
    for clave, xs in grupos.items():
        atomos = "/".join(xs[0].get("atomos_res") or [])
        etiqueta = f"{xs[0]['residuo']}" + (f" ({atomos})" if atomos else "")
        # una hidrofóbica no tiene átomos (es por residuo) y ya es una fila en todos los estados, con la misma clave.
        # Sus C apolares, unidos solo a C o H, son de la cadena lateral
        suyos = (estados or {}).get(clave[1], {}).get(_aminoacido(xs[0]["residuo"]))
        if suyos and (clave[2][:1] == (LATERAL,) or clave[0] == "hydrophobic"):
            etiqueta = f"{etiqueta_estados(clave[1], suyos)} ({LATERAL})"
        if len(xs) == 1 or not n:
            oc, err, meseta = max(x["ocupacion"] for x in xs), xs[0].get("error"), xs[0].get("meseta")
            vs = ventanas(xs[0], n) if len(xs) == 1 else []
        else:
            esta = set()
            for x in xs:
                for a, largo in x.get("tramos") or []:
                    esta.update(range(a, a + largo))
            oc = 100.0 * len(esta) / n
            err, meseta = error_union(esta, n)
            vs = ventanas_rle([[f, 1] for f in sorted(esta)], n)
        res[clave] = {"etiqueta": etiqueta, "ocupacion": oc, "error": err, "meseta": meseta, "ventanas": vs}
    return res


def error_union(esta, n):
    """(error por bloques en puntos de ocupación, meseta) de la serie de n frames que está en los frames de esta,
    como interacciones.ocupacion en el job: (None, None) con una serie constante o de menos de 2 frames"""
    if n < 2:
        return None, None
    serie = [1.0 if f in esta else 0.0 for f in range(n)]
    r = error_media_bloques(serie)
    if not r or r["sd"] <= 0:
        return None, None
    return 100.0 * r["sem"], r["meseta"]


def sin_meseta(*valores):
    """True si el error por bloques de alguno no llega a meseta (es una cota baja)"""
    return any(v.get("meseta") is False and v.get("error") for v in valores)


def aviso_criterios(datos, nombres):
    """El aviso de compare si las réplicas o estados no se analizaron con los mismos umbrales, o ''. datos: el
    summary.json de cada una (None sin él)"""
    con = [(n, d) for n, d in zip(nombres, datos) if d]
    if len(con) < 2:
        return ""
    juegos = []
    for nombre, d in con:
        c = dict(umbrales.defecto(), **(d.get("criterios") or {}))
        for j in juegos:
            if j[0] == c:
                j[1].append(nombre)
                break
        else:
            juegos.append((c, [nombre]))
    if len(juegos) < 2:
        return ""
    # de cada juego, quiénes lo usaron y sus valores de los umbrales en que no coinciden todos (antes, todos los
    # nombres en una lista, la referencia con los demás: "against MUT/r1, MUT/r2, WT/r1, WT/r2: ...")
    claves = [k for k in umbrales.UMBRALES if len({c[k] for c, _ in juegos}) > 1]
    cada = ". ".join(f"{', '.join(ns)}: " + ", ".join(f"{k.lower()} {umbrales.texto_valor(k, c[k])}"
                                                      for k in claves[:6])
                     + (f" and {len(claves) - 6} more" if len(claves) > 6 else "") for c, ns in juegos)
    return ("Warning: the interactions were not analysed with the same thresholds in all of them, so their "
            f"occupancies are not comparable ({cada}). Put the same ones in the makep.conf of each and run makep "
            "pipeline --outdated")


def _estad(v):
    return statistics.mean(v), (statistics.variance(v) if len(v) > 1 else None), len(v)


def diferencia(vg, vr, eg=None, er=None):
    """(Δ, semiancho del intervalo del 95 % o None, de dónde sale el intervalo) de la ocupación de una interacción
    entre dos grupos de réplicas (vg - vr, las ocupaciones de cada réplica). Con 2 o más réplicas en los dos, el de
    la t de Welch sobre las réplicas ("replicas"). Con una en cada uno, el de sus errores por bloques (1,96 por la
    raíz de la suma de sus cuadrados: "blocks"), si los dos lo tienen: una interacción que está siempre o nunca no
    tiene error, y cuenta como 0. Con una réplica en un grupo y 2 o más en el otro ("mixed"), el error de la media
    de las réplicas de uno con el error por bloques de la otra, y la t de las réplicas (n - 1 grados de libertad):
    antes esa diferencia salía sin intervalo, y bastaba que pasara de 30 puntos"""
    delta = statistics.mean(vg) - statistics.mean(vr)
    ic = intervalo_welch(_estad(vg), _estad(vr))
    if ic is not None:
        return delta, ic, "replicas"
    if len(vg) == 1 and len(vr) == 1 and eg is not None and er is not None:
        return delta, 1.96 * math.sqrt((eg[0] or 0.0) ** 2 + (er[0] or 0.0) ** 2), "blocks"
    for varias, una, error in ((vg, vr, er), (vr, vg, eg)):
        if len(varias) >= 2 and len(una) == 1 and error is not None:
            se = math.sqrt(statistics.variance(varias) / len(varias) + (error[0] or 0.0) ** 2)
            return delta, t_975(len(varias) - 1) * se, "mixed"
    return delta, None, None


def tabla_compare(cmp, tabla=piezas.tabla):
    """La sección de compare (cmp: su Comparacion): el aviso si no tienen los mismos umbrales y, por ligando común, lo
    que cambia la ocupación de cada interacción. Con estados o proyectos (el grupo de cada carpeta y el de
    referencia), Δ de cada grupo frente a la referencia con su intervalo, las que cambian cmp.cambio puntos o más (el
    --min-change de makep compare, por defecto 30). Sin grupos, la ocupación de cada réplica y, con dos, su
    diferencia con el intervalo de sus errores por bloques. '' sin datos"""
    carpetas, nombres, alias = cmp.carpetas, cmp.nombres, cmp.etiqueta_ligando
    grupos, referencia, cambio = (cmp.grupos["grupo"] if cmp.grupos["varios"] else None), cmp.referencia, cmp.cambio
    datos = [cargar(c) for c in carpetas]
    con = [i for i, d in enumerate(datos) if d]
    if not con:
        return ""
    partes = ["<h2>Interactions of the ligands</h2>"]
    aviso = aviso_criterios(datos, nombres)
    if aviso:
        partes.append(f"<p class='nota'><b>{e(aviso)}</b></p>")
    sin_analisis = [nombres[i] for i in range(len(datos)) if i not in con]
    if sin_analisis and len(con) >= 2:     # sus columnas no tienen su valor: se dice
        partes.append(f"<p class='nota'>Without the interactions analysis (left out): {e(', '.join(sin_analisis))}"
                      "</p>")
    por_lig = {}
    for i in con:
        for lig in datos[i]["ligandos"]:
            por_lig.setdefault(alias(lig["ficha"]), {})[i] = lig
    nombres_res = {i: nombres_residuos(datos[i], carpetas[i]) for i in con}
    hay = False
    # un ligando que solo está en un grupo (WT con 9LI y MUT con F0K, sin --ligand 9LI=F0K): no hay con qué
    # compararlo, y se dice (antes, "No interaction changes" del de la referencia)
    solos = {}
    if grupos:
        for nombre_lig in sorted(por_lig):
            suyos = list(dict.fromkeys(grupos[i] for i in con if i in por_lig[nombre_lig]))
            if len(suyos) == 1 and len({grupos[i] for i in con}) > 1:
                solos.setdefault(suyos[0], []).append(nombre_lig)
    if solos:
        cada = " and ".join(f"{', '.join(ligs)} only in {os.path.basename(str(g))}" for g, ligs in solos.items())
        texto = f"{cada[0].upper()}{cada[1:]}: nothing to compare".replace(" only in ", " is only in ", 1)
        if len(solos) >= 2 and all(len(ligs) == 1 for ligs in solos.values()):
            texto += (". If they are the ligands of a series (the same site), pair them: makep compare ... --ligand "
                      + "=".join(ligs[0] for ligs in solos.values()))
        partes.append(f"<p class='nota'>{e(texto)}</p>")
        hay = True
    for nombre_lig in sorted(por_lig):
        idx = [i for i in con if i in por_lig[nombre_lig]]
        if len(idx) < 2 or any(nombre_lig in ligs for ligs in solos.values()):
            continue
        estados = estados_residuos([nombres_res[i] for i in idx])
        de = {i: por_interaccion(por_lig[nombre_lig][i], estados) for i in idx}
        claves = sorted({k for i in idx for k in de[i]})

        def valor(i, k):
            return de[i].get(k, {"ocupacion": 0.0, "error": None})

        def etiqueta(k):
            return next(de[i][k]["etiqueta"] for i in idx if k in de[i])

        def celda(i, k):
            v = valor(i, k)
            texto = e(cifra(v["ocupacion"], v.get("error") or None, v.get("meseta"), 0))
            # la forma: por cuartos de la dinámica (una deriva, un salto, una que llega tarde dan el mismo *)
            return f'<span title="{e(texto_ventanas(v.get("ventanas")))}">{texto}</span>' if v.get("ventanas") \
                else texto
        ref = referencia if grupos and referencia in {grupos[i] for i in idx} else None
        if grupos and ref is not None:
            filas, sin_ic, de_donde_sale, cota, salen = [], False, set(), False, []
            for grupo in dict.fromkeys(grupos[i] for i in idx):
                if grupo == ref:
                    continue
                mios, suyos = [i for i in idx if grupos[i] == grupo], [i for i in idx if grupos[i] == ref]
                cambios = []
                for k in claves:
                    vg, vr = [valor(i, k)["ocupacion"] for i in mios], [valor(i, k)["ocupacion"] for i in suyos]
                    delta, ic, de_donde = diferencia(vg, vr, [valor(i, k)["error"] for i in mios],
                                                     [valor(i, k)["error"] for i in suyos])
                    if abs(delta) < cambio or (ic is not None and abs(delta) <= ic):
                        continue
                    # el intervalo de los errores por bloques (sin réplicas en un grupo) de un error sin meseta es
                    # una cota baja: el Δ lleva *, como en la tarjeta (antes se perdía)
                    marca = de_donde in ("blocks", "mixed") and sin_meseta(*[valor(i, k) for i in mios + suyos])
                    cambios.append((-abs(delta), k, delta, ic, de_donde, vr, vg, marca))
                for _, k, delta, ic, de_donde, vr, vg, marca in sorted(cambios)[:MAX_CAMBIOS]:
                    sin_ic |= ic is None
                    cota |= marca
                    salen.append(k)
                    de_donde_sale.add(de_donde)
                    filas.append([e(os.path.basename(str(grupo))), e("gained" if delta > 0 else "lost"),
                                  e(NOMBRE_TIPO.get(k[0], k[0])), e(etiqueta(k)),
                                  e(" · ".join(f"{v:.0f}" for v in vr)), e(" · ".join(f"{v:.0f}" for v in vg)),
                                  e(cifra(delta, ic, not marca, 0, signo=True))])
            nombre_ref = os.path.basename(str(ref))
            partes.append(f"<h3>{e(nombre_lig)} against {e(nombre_ref)}</h3>")
            if filas:
                partes.append(tabla(["Group", "", "Type", "Interaction", f"% in {nombre_ref} (each replica)",
                                     "% in the group", "Δ (95 % CI)"], filas))
            notas = (f"From makep submit-interactions. Interactions of the ligand (by the PDB number of the residue "
                     f"and its atoms) whose mean occupancy changes {cambio:g} points or more against {e(nombre_ref)} "
                     "and more than the 95 % interval of the difference")
            # de dónde sale el intervalo de las filas que hay, y nada más
            origen = [texto for clave, texto in (
                ("replicas", "Welch's t over the replicas"),
                ("mixed", "with one replica in a group, from the replicas of the other group and the block error of "
                          "that one"),
                ("blocks", "with one replica in each group, from their block errors, which says nothing of the "
                           "difference between replicas")) if clave in de_donde_sale]
            notas += (f" ({'. '.join(origen)})." if origen else ".")
            if sin_ic:
                notas += " Δ without ±: no interval could be computed (no replicas nor block errors to take it from)."
            if cota:
                notas += (" *: a block error without a plateau (the run is short for that interaction), so the "
                          "interval is a lower bound.")
            if filas:
                notas += f" {NOTA_UNION}"
                notas += nota_estados(salen, estados)
            else:
                notas = "No interaction changes: " + notas[0].lower() + notas[1:]
            partes.append(f"<p class='nota'>{notas}</p>")
            hay = True
            continue
        # sin grupos: la ocupación en cada réplica, las de >= UMBRAL en alguna
        arriba = [k for k in claves if any(valor(i, k)["ocupacion"] >= UMBRAL for i in idx)]
        arriba.sort(key=lambda k: (-statistics.mean(valor(i, k)["ocupacion"] for i in idx), k))
        if not arriba:
            continue
        cabecera = ["Type", "Interaction"] + [nombres[i] for i in idx]
        filas = []
        for k in arriba[:40]:
            fila = [e(NOMBRE_TIPO.get(k[0], k[0])), e(etiqueta(k))] + [cmp.muestra(i) + celda(i, k)
                                                                        for i in idx]
            if len(idx) == 2:
                a, b = valor(idx[0], k), valor(idx[1], k)
                delta, ic, _ = diferencia([b["ocupacion"]], [a["ocupacion"]], [b["error"]], [a["error"]])
                texto = e(cifra(delta, ic, not sin_meseta(a, b), 0, signo=True))
                fila.append(f"<b>{texto}</b>" if ic is not None and abs(delta) > ic and abs(delta) >= cambio
                            else texto)
            else:
                vs = [valor(i, k)["ocupacion"] for i in idx]
                fila.append(e(f"{statistics.mean(vs):.0f} ± {statistics.stdev(vs):.0f}"))
            filas.append(fila)
        cabecera.append(f"Δ {nombres[idx[1]]} − {nombres[idx[0]]} (95 % CI)" if len(idx) == 2
                        else f"Mean ± SD (n = {len(idx)})")
        partes.append(f"<h3>{e(nombre_lig)}</h3>")
        partes.append(tabla(cabecera, filas, numericas=range(2, len(cabecera))))
        partes.append(
            f"<p class='nota'>From makep submit-interactions: % of the frames ± block error, the interactions in "
            f"{UMBRAL:g} % or more in some replica (by the PDB number of the residue and its atoms). {NOTA_UNION}"
            + nota_estados(arriba[:40], estados)
            + (" Δ with the 95 % interval from the two block errors, in bold if it is "
               f"{cambio:g} points or more and beyond the interval. It is the noise inside each run, not the "
               "difference between replicas: with more replicas per state the interval comes from them."
               if len(idx) == 2 else "")
            + (" *: a block error without a plateau (the run is short for that interaction), a lower bound."
               if any(sin_meseta(valor(i, k)) for k in arriba[:40] for i in idx) else "")
            + " Hover a value for its occupancy by quarters of the run (a drift, a jump or a late start look the "
              "same in the mean).</p>")
        hay = True
    return "".join(partes) if hay or aviso else ""


def texto_interacciones(ms, n, cita=lambda clave: ""):
    """El párrafo de las interacciones (el job interactions) con sus criterios: los de sus metadatos (opciones
    "criterios", el juego con que se hizo), de la misma tabla que usa el cálculo (umbrales.py). Dice los umbrales
    que no son los de por defecto de makep y, si las réplicas no se hicieron con los mismos, cuáles cambian"""
    juegos = []
    for nombre, m in ms:
        c = dict(umbrales.defecto(), **((m.get("opciones") or {}).get("criterios") or {}))
        for j in juegos:
            if j[0] == c:
                j[1].append(nombre)
                break
        else:
            juegos.append((c, [nombre]))
    c = juegos[0][0]
    ligs = sorted({x for y in _opcion(ms, "ligandos") for x in (y or [])})
    pasos = sorted({round(m["ns_por_frame"] * (m.get("stride") or 1) * 1000, 6) for _, m in ms
                    if m.get("ns_por_frame")})
    cada = (f" (a frame every {pasos[0]:g} ps)" if len(pasos) == 1 else "")
    aguas = c["WATER_ORDER_MAX"]
    texto = (
        f"The interactions of {_y(ligs) if ligs else 'each ligand'} with their surroundings were identified from "
        f"geometry in every analysed frame{_sobre(ms, n)}{cada}, with the chemistry (donors, acceptors, charged "
        "groups, apolar carbons, aromatic rings) perceived from the bonds of the topology and each water followed by "
        f"its identity. Hydrogen bonds: donor-acceptor distance of {c['HBOND_DA_MAX']:g} Å or less, donor-H-acceptor "
        f"angle of {c['HBOND_DHA_MIN']:g} degrees or more and, at a lone acceptor, H-acceptor-antecedent angle of "
        f"{c['HBOND_HAX_MIN']:g} degrees or more{cita('mcdonald')} (for a carboxylate, phosphate or sulfate, the "
        f"oxygen closest to the H). Salt bridges: a charged atom of each of two groups of opposite charge within "
        f"{c['SALT_D_MAX']:g} Å{cita('barlow')} (a hydrogen bond between the two groups is part of the salt bridge "
        f"and is not counted apart). Hydrophobic contacts: apolar carbons (bound only to C or H) of the two residues "
        f"within {c['HYD_D_MAX']:g} Å. Parallel π stacking: ring centres within {c['PI_D_MAX']:g} Å, planes within "
        f"{c['PI_PAR_ANG_MAX']:g} degrees and offset up to {c['PI_PAR_OFFSET_MAX']:g} Å. T-shaped: centres within "
        f"{c['PI_T_D_MAX']:g} Å, planes from {c['PI_T_ANG_MIN']:g} degrees and offset up to "
        f"{c['PI_T_OFFSET_MAX']:g} Å. Cation-π: the centre of charge within {c['CATPI_D_MAX']:g} Å of the ring "
        f"centre and within {c['CATPI_THETA_MAX']:g} degrees of its normal{cita('gallivan')}. Halogen bonds: "
        f"X...acceptor up to the sum of their van der Waals radii plus {c['XB_D_EXTRA']:g} Å and C-X...acceptor of "
        f"{c['XB_CXA_MIN']:g} degrees or more{cita('auffinger')}, from geometry only (the force field has no sigma "
        f"hole). Metal coordination: a N, O or S within {c['METAL_D_MAX']:g} Å ({c['METAL_D_MAX_CA']:g} Å for Ca, "
        f"{c['METAL_D_MAX_SR']:g} Å for Sr and {c['METAL_D_MAX_BA']:g} Å for Ba). "
        + (f"Water bridges: up to {aguas} water{'s' if aguas != 1 else ''}, each link a hydrogen bond with the same "
           "criterion. " if aguas else "Water bridges were not searched. ")
        + f"The hydrogen bonds within {c['HBOND_STRONG_DA_MAX']:g} Å and from {c['HBOND_STRONG_DHA_MIN']:g} degrees "
        "(the default criterion of the hbond command of cpptraj) are also counted apart, per residue. "
        + "Atoms that the topology cannot tell apart (the two oxygens of a carboxylate) count as one. Occupancies are "
        "the % of the frames, and lifetimes those of the stretches with the interaction after closing gaps of up to "
        f"{c['LIFE_TOL_FRAMES']} frame{'s' if c['LIFE_TOL_FRAMES'] != 1 else ''}. The starting structure is not a "
        "frame of the dynamics: there, the hydrogen bonds of donors that rotate (OH, NH3+, SH) and of waters count by "
        "distance only. These are geometric criteria on a fixed-charge force field, which overstabilizes salt "
        f"bridges{cita('debiec')} and underestimates cation-π interactions.")
    cambiados = umbrales.cambiados(c)
    if cambiados:
        texto += (" Thresholds that are not the default ones of makep: "
                  + ", ".join(f"{k.lower()} = {umbrales.texto_valor(k, v)} (default "
                              f"{umbrales.texto_valor(k, umbrales.UMBRALES[k][0])})" for k, v in cambiados.items())
                  + ".")
    if len(juegos) > 1:
        texto += (" WARNING: the replicas were not analysed with the same thresholds (the ones above are those of "
                  f"{_y(juegos[0][1])}): "
                  + ". ".join(f"{_y(nombres)} with {umbrales.texto_distintos(umbrales.distintos(otro, c), 6, 'not')}"
                              for otro, nombres in juegos[1:])
                  + ". Redo them with the same ones (makep pipeline --outdated) before comparing.")
    return texto


def parrafo_metodos(ms, n, cita):
    """Las frases de methods.txt de interactions (metodos_proyecto.texto_analisis las junta en el orden de
    ORDEN_PARRAFOS): ms, sus [(réplica, metadatos)]; n, las réplicas del proyecto; cita(clave), su referencia"""
    frases = []
    frases.append(texto_interacciones(ms, n, cita))
    return frases
