# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Estilo común de las figuras de los jobs, pensado para publicar (en inglés):

- Tamaños de revista: una columna 3.35 in (85 mm) y dos columnas 7.0 in (178 mm); letra de 8 pt, que es lo que
  piden las revistas a tamaño final (6-9 pt). Así la figura se pega en el artículo sin reescalarla.
- Fuente sin serifa (Arial/Helvetica si están; si no, DejaVu Sans), ejes limpios (sin marco arriba ni a la
  derecha), marcas hacia fuera, sin títulos dentro de la figura (eso va en el pie) y sin rejilla.
- Paleta Okabe-Ito (apta para daltónicos; comprobada con el validador de paletas: separación CVD >= 9.6 ΔE entre
  colores vecinos en este orden). Un dato = un color siempre en el mismo orden.
- Series temporales: el dato crudo en tono claro y la media móvil en el color de la serie, por encima.
- Cada figura se guarda en PNG (300 dpi, para el report y para mirar) y en PDF vectorial con el texto editable
  (TrueType, Type 42), que es lo que se manda a la revista o se retoca en Illustrator/Inkscape.
- En una réplica, debajo de cada figura, una línea gris con el estado, la réplica y el tramo (linea_origen).

Uso:  import estilo; estilo.aplicar(); fig, ax = estilo.figura(); ...; estilo.guardar(fig, "plots_x/nombre")
"""

import re
import os
from functools import lru_cache

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.transforms import Bbox  # noqa: E402

# Okabe & Ito (2008), orden validado: azul, bermellón, verde, naranja, púrpura, celeste
COLORES = ["#0072B2", "#D55E00", "#009E73", "#E69F00", "#CC79A7", "#56B4E9"]
GRIS = "#7A7A7A"        # referencias: umbrales, medias, líneas de corte
GRIS_CLARO = "#BDBDBD"
NEGRO = "#1A1A1A"

UNA_COLUMNA = 3.35      # in (85 mm)
DOS_COLUMNAS = 7.0      # in (178 mm)
ALTO = 2.3              # in: alto habitual de un panel de serie temporal


def aplicar():
    """rcParams de publicación (llamar una vez al principio del job)"""
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
        "font.size": 8,
        "axes.labelsize": 8.5,
        "axes.titlesize": 8.5,
        "xtick.labelsize": 7.5,
        "ytick.labelsize": 7.5,
        "legend.fontsize": 7,
        "legend.frameon": False,
        "legend.handlelength": 1.6,
        "axes.linewidth": 0.7,
        "axes.edgecolor": NEGRO,
        "axes.labelcolor": NEGRO,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.prop_cycle": matplotlib.cycler(color=COLORES),
        "axes.grid": False,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "xtick.major.size": 3,
        "ytick.major.size": 3,
        "xtick.major.width": 0.7,
        "ytick.major.width": 0.7,
        "xtick.color": NEGRO,
        "ytick.color": NEGRO,
        "lines.linewidth": 1.0,
        "lines.solid_capstyle": "round",
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.03,
        "pdf.fonttype": 42,     # texto editable en el PDF
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "mathtext.default": "regular",
        "figure.constrained_layout.use": True,
    })


def color(i):
    """Color de la serie i (0, 1, ...); a partir de la 7ª se repite: mejor separar en paneles"""
    return COLORES[i % len(COLORES)]


def figura(ancho=UNA_COLUMNA, alto=ALTO, **kw):
    return plt.subplots(figsize=(ancho, alto), **kw)


# Una lista al lado del gráfico (los picos del RMSF: "1  LYS A:45"), en monoespaciada
FUENTE_LISTA = 6.5      # pt
INTERLINEA_LISTA = 1.35
MARGEN_LISTA = 0.6      # in del alto de la figura que no son de los ejes (marcas y etiqueta del eje x, las cadenas)


def filas_lista(alto):
    """Cuántas líneas de la lista caben a lo alto de los ejes de una figura de alto pulgadas"""
    return max(1, int((alto - MARGEN_LISTA) * 72 / (FUENTE_LISTA * INTERLINEA_LISTA)))


ANCHO_LETRA = 0.62      # em: lo que ocupa una letra de la monoespaciada (DejaVu Sans Mono, 0,602)
MARGEN_IZQUIERDO = 0.6  # in: las marcas y la etiqueta del eje y del gráfico


def ancho_columna(lineas):
    """Pulgadas de una columna de la lista: la línea más larga y dos letras de separación"""
    return (max(len(x) for x in lineas) + 2) * FUENTE_LISTA * ANCHO_LETRA / 72


def figura_con_lista(lineas, ancho=DOS_COLUMNAS, alto=2.6):
    """(fig, ax): el gráfico a la izquierda y, a la derecha, las líneas en columnas de filas_lista(alto), de arriba
    abajo y luego a la derecha, cada una del ancho de la línea más larga. Con savefig.bbox = "tight", una lista más
    alta que la figura agrandaba la imagen al guardarla y el gráfico se quedaba arriba, encogido (el RMSF con 40
    picos salía de 5,9 x 4,9 in en vez de 7 x 2,6)"""
    filas = filas_lista(alto)
    columnas = max(1, -(-len(lineas) // filas))
    w_lista = columnas * ancho_columna(lineas)
    fig = plt.figure(figsize=(ancho, alto))
    rejilla = fig.add_gridspec(1, 2, width_ratios=[max(ancho - MARGEN_IZQUIERDO - w_lista, 1.0), w_lista],
                               wspace=0.02)
    ax, lista = fig.add_subplot(rejilla[0, 0]), fig.add_subplot(rejilla[0, 1])
    lista.axis("off")
    for c in range(columnas):
        lista.text(c / columnas, 1.0, "\n".join(lineas[c * filas:(c + 1) * filas]), transform=lista.transAxes,
                   ha="left", va="top", fontsize=FUENTE_LISTA, family="monospace", color=NEGRO,
                   linespacing=INTERLINEA_LISTA)
    return fig, ax


def _titulos(ax):
    """Los títulos de unos ejes (un panel, una barra de color) que se dibujan: los de arriba (izquierda, centro y
    derecha) y los de los ejes x e y. Las marcas no: las de fuera de los límites del eje tienen su texto y no se ven"""
    if not ax.get_visible():
        return []
    titulos = [ax.title, ax._left_title, ax._right_title]
    if ax.axison:
        titulos += [eje.label for eje in (ax.xaxis, ax.yaxis) if eje.get_visible()]
    return [t for t in titulos if t.get_visible() and t.get_text().strip()]


FUERA = 1e-6  # in: lo que un título sale de la caja para que cuente (menos es el redondeo)


def _con_titulos(fig, ajustada):
    """El get_tightbbox de fig para guardarla: la caja de siempre (ajustada, la de matplotlib) y, si algún título se
    sale, unida a la suya. matplotlib 3.10 deja fuera lo que el título de un eje mide de más que sus ejes y lo corta
    (3.11, no). Si caben todos, la misma caja: la figura no cambia"""
    def caja(renderer=None, **kw):
        c = ajustada(renderer, **kw)
        pulgadas = fig.dpi_scale_trans.inverted()
        titulos = [t.get_window_extent(renderer).transformed(pulgadas) for ax in fig.axes for t in _titulos(ax)]
        salen = [t for t in titulos if min(t.x0 - c.x0, t.y0 - c.y0, c.x1 - t.x1, c.y1 - t.y1) < -FUERA]
        return Bbox.union([c] + salen) if salen else c
    return caja


@lru_cache(maxsize=None)
def _estado_y_replica():
    """'WT, r2' de la carpeta de envío del job (utils.replica_y_condicion), '' fuera de una réplica. Se pregunta una
    vez"""
    from utils import replica_y_condicion
    replica, condicion = replica_y_condicion(os.getenv("SLURM_SUBMIT_DIR") or os.getcwd())
    return ", ".join(x for x in (condicion, replica) if x) if replica else ""


def linea_origen():
    """'WT, r2, 250–500 ns': de qué estado, réplica y parte de la dinámica (utils.apuntar_tramo) es una figura de este
    job. Sin el tramo si no se sabe, y '' fuera de una réplica"""
    from utils import tramo_usado
    quien = _estado_y_replica()
    return ", ".join(x for x in (quien, tramo_usado()) if x) if quien else ""


FUENTE_ORIGEN = FUENTE_LISTA  # pt: la letra menor del estilo
SEPARA_ORIGEN = 0.04          # in: entre lo de más abajo de la figura y la línea de linea_origen


def _con_linea(fig, ajustada, linea):
    """El get_tightbbox de fig para guardarla con la línea (un texto de fig que no cuenta en su caja): la pone justo
    debajo de la caja (ajustada), a la izquierda, y une la suya a mano, con cualquier matplotlib. Los ejes no se tocan:
    crece lo que se guarda"""
    def caja(renderer=None, **kw):
        c = ajustada(renderer, **kw)
        # en fracción de la figura: savefig mueve esas coordenadas al recortar, y las de pulgadas no
        linea.set_position((fig.dpi_scale_trans - fig.transFigure).transform((c.x0, c.y0 - SEPARA_ORIGEN)))
        return Bbox.union([c, linea.get_window_extent(renderer).transformed(fig.dpi_scale_trans.inverted())])
    return caja


def guardar(fig, ruta_sin_extension):
    """PNG (300 dpi) + PDF vectorial con el mismo nombre, con todos los títulos enteros (_con_titulos) y, en una
    réplica, una línea debajo con el estado, la réplica y el tramo (linea_origen)"""
    carpeta = os.path.dirname(ruta_sin_extension)
    if carpeta:
        os.makedirs(carpeta, exist_ok=True)
    # savefig pide la caja a la figura con el dpi y el renderer de cada formato: se amplía ahí, no antes
    ajustada = fig.get_tightbbox
    fig.get_tightbbox = _con_titulos(fig, ajustada)
    origen = linea_origen()
    if origen:  # (parse_math: el nombre de una carpeta con dos "$" no es una fórmula)
        linea = fig.text(0, 0, origen, fontsize=FUENTE_ORIGEN, color=GRIS, ha="left", va="top", in_layout=False,
                         parse_math=False)
        fig.get_tightbbox = _con_linea(fig, fig.get_tightbbox, linea)
    try:
        for ext in (".png", ".pdf"):
            fig.savefig(ruta_sin_extension + ext)
    finally:
        fig.get_tightbbox = ajustada
    plt.close(fig)


LARGA = 100000  # puntos: desde aquí, la media móvil por defecto con scipy (media_movil)


def media_movil(y, ventana=None):
    """Media móvil centrada (ventana por defecto: ~2 % de los puntos, impar y >= 1), misma longitud que y"""
    y = np.asarray(y, dtype=float)
    n = len(y)
    if n < 5:
        return y
    w = ventana or max(1, n // 50)
    w = w + 1 if w % 2 == 0 else w
    if w <= 1:
        return y
    if ventana is None and n >= LARGA and np.isfinite(y).all() and np.ptp(y) > 1e-6 * np.abs(y).max():
        # la convolución cuesta n·w = n²/50: 0,2 s con 200 000 puntos y más de 5 s con 500 000 por serie. La media de
        # caja de scipy (los mismos bordes) es lineal; sobre y - y[0] (sin el desplazamiento) queda a unas decenas de
        # ulp del dato de la convolución, muy por debajo de un píxel si el rango no es una millonésima del valor.
        # Una serie corta, una ventana dada, un NaN o un rango así, como antes (isfinite delante: con un
        # infinito, ptp avisaría de inf - inf en el log del job)
        try:
            from scipy.ndimage import uniform_filter1d
        except ImportError:
            pass
        else:
            return uniform_filter1d(y - y[0], w, mode="nearest") + y[0]
    rellenado = np.pad(y, (w // 2, w // 2), mode="edge")
    return np.convolve(rellenado, np.ones(w) / w, mode="valid")


def serie_temporal(ax, x, y, i=0, etiqueta=None, suavizar=True, alfa=0.25):
    """Dato crudo claro + media móvil en el color de la serie (la etiqueta va en la media). Con varias
    series en el mismo panel, alfa más bajo (0.15) para que el crudo no tape las medias"""
    c = color(i)
    if suavizar and len(y) >= 20:
        # el crudo, rasterizado dentro del PDF (con 10^5 puntos pesaría y se arrastraría al abrirlo);
        # la media, los ejes y el texto siguen siendo vectoriales
        ax.plot(x, y, color=c, alpha=alfa, linewidth=0.5, zorder=1, rasterized=True)
        ax.plot(x, media_movil(y), color=c, linewidth=1.2, label=etiqueta, zorder=2)
    else:
        ax.plot(x, y, color=c, linewidth=1.0, label=etiqueta, zorder=2)


def eje_tiempo(ax, etiqueta="Time (ns)"):
    ax.set_xlabel(etiqueta)
    ax.margins(x=0)


def linea_referencia(ax, y, etiqueta=None):
    """Umbral / corte: discontinua gris, por debajo de los datos"""
    ax.axhline(y, color=GRIS, linestyle=(0, (4, 3)), linewidth=0.8, zorder=0, label=etiqueta)


def leyenda_arriba(ax):
    """Leyenda encima del panel, a la derecha (fuera de los datos; el rótulo va a la izquierda)"""
    ax.legend(loc="lower right", bbox_to_anchor=(1.0, 1.0), borderaxespad=0.2, ncol=2)


def con_unidad(valor, unidad):
    """'3.5 Å' pero '90°' (el grado va pegado)"""
    return f"{valor}{unidad}" if unidad == "°" else f"{valor} {unidad}"


def leyenda(ax, **kw):
    """Leyenda solo si hay más de una serie con nombre (con una, el eje ya dice qué es)"""
    siempre = kw.pop("siempre", False)
    handles, labels = ax.get_legend_handles_labels()
    if len(labels) > 1 or (siempre and labels):
        ax.legend(**kw)


def rotulo(ax, texto):
    """Qué es el panel (ligando, medida...): pequeño, arriba a la izquierda y fuera del área de datos (no pisa
    curvas ni umbrales), en lugar de un título"""
    ax.set_title(texto, loc="left", fontsize=7.5, pad=3, color=NEGRO)


def parte_dibujada(dibujadas, total, cuales, de=""):
    """' (25 of 40, the least kept)' para el título de una figura que solo dibuja una parte de sus filas: cuántas, de
    cuántas (de: cuáles son esas) y cuáles. '' si las dibuja todas"""
    return f" ({dibujadas} of {total}{de}, {cuales})" if dibujadas < total else ""


def enteros(ax, eje="y"):
    """Marcas solo en enteros (recuentos, números de residuo)"""
    from matplotlib.ticker import MaxNLocator
    (ax.yaxis if eje == "y" else ax.xaxis).set_major_locator(MaxNLocator(integer=True))


def eje_residuo_pdb(ax, eje, nombres, numeracion=None, de_posicion=None):
    """Las marcas de un eje de residuos con su número del PDB (numbering.txt del build: '37', o 'A:37' con varias
    cadenas) y su título "Residue (PDB number)"; sin numbering.txt, el del top ("Residue (topology index)"). El eje va
    en números del top (o en posiciones: de_posicion, {posición: residuo del top}); nombres: {residuo del top: nombre}
    (un cap o un nombre que no coincide, sin marca). Antes el eje decía "Residue number" y era el número del top: el
    A:46 de las tablas salía en el 40 (7BW1)"""
    from matplotlib.ticker import FuncFormatter
    from utils import clave_pdb, numeracion_proyecto
    numeracion = numeracion_proyecto() if numeracion is None else numeracion
    poner = ax.set_xlabel if eje == "x" else ax.set_ylabel
    if not numeracion:
        poner("Residue (topology index)")
        return
    claves = {r: clave_pdb(r, n, numeracion) for r, n in nombres.items()}
    varias = len({c.split(":")[0] for c in claves.values() if c}) > 1

    def texto(v, _):
        r = int(round(v))
        c = claves.get(de_posicion.get(r) if de_posicion is not None else r)
        return "" if not c else (c if varias else c.split(":", 1)[1])
    (ax.xaxis if eje == "x" else ax.yaxis).set_major_formatter(FuncFormatter(texto))
    poner("Residue (PDB number)")


def ancho_barras(n, minimo=UNA_COLUMNA, por_barra=0.13):
    """Ancho de figura para n barras: de una a dos columnas (barras finas y legibles con 1 o con 60 residuos)"""
    return max(minimo, min(DOS_COLUMNAS, 0.8 + por_barra * n))


def etiqueta_residuo(texto):
    """'LYS(45)' / 'LYS_45' / 'LYS:45' -> 'LYS45' (como se escribe en los artículos). 'LYS A:45' (con la cadena y el
    número del PDB, utils.etiqueta_pdb) se queda así"""
    if re.fullmatch(r"\S+ [A-Za-z0-9]{1,4}:-?\d+[A-Za-z]?", str(texto)):
        return str(texto)
    return "".join(c for c in str(texto) if c not in "()_: ")
