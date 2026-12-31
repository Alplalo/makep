# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
piezas.py: las piezas de los HTML de makep (report, compare, el Overview): la tabla (tabla; la de compare con sus filas
de medias, cuerpo_tabla y envoltura_tabla), el bloque plegable, las figuras de un job (galeria_plegada, figuras_job) y
las cifras con su error (media_sd, _pm de un par).

Un valor con su error por bloques se escribe solo aquí: cifra (con el "*" de un
error sin meseta, que explica NOTA_SIN_MESETA, o con "(no plateau)"), texto_error y error_celda (el error solo, la
columna "Error of the mean"), y cifra_error y media_error, las de un resumen {media, sd, error, meseta}. Al lado, lo
que el Overview cuenta de esas marcas (MARCAS_SIN_MESETA): quien las escribe y quien las lee, en el mismo sitio.

Una hoja: solo usa tema y la biblioteca estándar (lo comprueba unit.py). Antes
vivían en compare y en report. Python 3.7 (el portal).
"""

import os
import re
import statistics

import tema
from tema import e


def media_sd(valores, decimales=2, sufijo=""):
    """'1.23 ± 0.45' de los valores que no son None (con uno solo, sin ±), '-' si no hay"""
    v = [x for x in valores if x is not None]
    if not v:
        return "-"
    if len(v) == 1:
        return f"{v[0]:.{decimales}f}{sufijo}"
    return f"{statistics.mean(v):.{decimales}f} ± {statistics.stdev(v):.{decimales}f}{sufijo}"


# La marca de un error por bloques sin meseta (utils.error_media_bloques: "meseta" False), la misma "*" que la tabla
# de MM-GBSA: el error es una cota baja. Antes las tablas de medidas, membrana y estructura secundaria lo daban como
# un error más, y el report de la réplica sí decía "(no plateau)" (consejo del 10/11/2026)
NOTA_SIN_MESETA = ("* The block error found no plateau: it is a lower bound of the error of the mean (the series is "
                   "correlated over longer times than the blocks that fit). A longer run, or more replicas, would say "
                   "more.")


# La otra marca, en palabras: la del report de una réplica ("(no plateau)" tras la cifra o el error)
TEXTO_SIN_MESETA = " (no plateau)"

# Lo que cuenta el Overview ("Before you use these numbers", informe_resumen.marcas_sin_meseta) en el HTML de cada
# sección, en lo que se ve (sin scripts ni atributos): las dos marcas de cifra y de texto_error
MARCAS_SIN_MESETA = re.compile(r"\(no plateau\)|±\s*[0-9][0-9.]*\*")
_SCRIPTS = re.compile(r"<script.*?</script>", re.S)
# las etiquetas con sus atributos: el title de una fila repite su cifra con la marca, y se contaba dos veces (en 7BW1,
# 432 en vez de 235). Cada estimación cuenta una vez, la que se ve
_ETIQUETAS = re.compile(r"<[^>]*>")


def sin_guiones(html):
    """El HTML sin sus <script> (lo que se lee: las cuentas y los nombres no miran dentro de los datos de un visor)"""
    return _SCRIPTS.sub("", html)


class Bloque(str):
    """Una sección de un informe: su HTML (se une como texto: el report del proyecto pone las de compare seguidas) con
    su sitio en el índice (ident, etiqueta, grupo de tema.py) y lo que el índice y el Overview dicen de ella: avisos
    (los párrafos y las marcas de tema.aviso y tema.marca_aviso, el ⚠ de su
    entrada) y sin_meseta (las cifras con la marca de un error sin meseta de cifra, texto_error y error_celda). Cada
    cuenta la hace la regla del que escribe, al lado de él: antes las hacían el índice y el Overview con su copia"""
    def __new__(cls, html, ident="", etiqueta="", grupo=""):
        b = str.__new__(cls, html or "")
        b.ident, b.etiqueta, b.grupo = ident, etiqueta, grupo
        return b

    @property
    def avisos(self):
        return tema.avisos_seccion(self)

    @property
    def sin_meseta(self):
        return len(MARCAS_SIN_MESETA.findall(_ETIQUETAS.sub(" ", sin_guiones(self))))


def cifra(valor, error=None, meseta=None, decimales=2, unidad="", marca="*", signo=False):
    """Un valor con su error por bloques y la marca de un error que no llegó a meseta (meseta False: el error es una
    cota baja), la única manera de escribirlo: '38.83 ± 0.05*' con marca '*' (la de las tablas, con NOTA_SIN_MESETA o
    su nota) o '38.83 ± 0.05 Å (no plateau)' con marca 'texto'. La unidad va detrás de la marca '*' ('45 ± 8* %').
    Sin error (None), el valor y su unidad. signo: con '+' (una diferencia). Texto, sin escapar"""
    v = f"{valor:{'+' if signo else ''}.{decimales}f}"
    if error is None:
        return v + unidad
    sin = meseta is False
    if marca == "texto":
        return f"{v} ± {error:.{decimales}f}{unidad}" + (TEXTO_SIN_MESETA if sin else "")
    return f"{v} ± {error:.{decimales}f}" + ("*" if sin else "") + unidad


def texto_error(error, meseta=None, decimales=2, unidad=""):
    """El error por bloques solo, '± 0.05 Å', con ' (no plateau)' si no llegó a meseta (texto, sin escapar)"""
    return f"± {error:.{decimales}f}{unidad}" + (TEXTO_SIN_MESETA if meseta is False else "")


def error_celda(error, meseta=None, decimales=2):
    """La celda de la columna 'Error of the mean': '± 0.05', en aviso si no llegó a meseta. HTML; '-' sin error"""
    if error is None:
        return "-"
    texto = texto_error(error, meseta, decimales)
    return f'<span class="aviso">{texto}</span>' if meseta is False else texto


def cifra_error(d, decimales=2):
    """'38.83 ± 0.05' de un resumen {media, sd, error, meseta}: con '*' si el error por bloques no llegó a meseta; sin
    error por bloques, la SD por frame, dicha ('(SD)'); '-' sin resumen"""
    if not d:
        return "-"
    if d.get("error") is not None:
        return cifra(d["media"], d["error"], d.get("meseta"), decimales)
    return cifra(d["media"], d.get("sd") or 0, None, decimales) + " (SD)"


def nota_sin_meseta(filas):
    """[NOTA_SIN_MESETA] si una cifra de esas filas (las de las réplicas, sin su nombre) lleva el '*' de cifra_error,
    [] si no: solo lo que sale en la tabla (una cadena sin meseta que no tiene columna no cuenta)"""
    return [NOTA_SIN_MESETA] if any("*" in c for f in filas for c in f[1:]) else []


def cuerpo_tabla(filas, n_rep):
    """Las filas <tr> de una tabla de compare: las n_rep primeras, una por réplica, y las de detrás (las medias de cada
    grupo y sus diferencias) con la clase media. Las celdas ya vienen escapadas o con HTML propio"""
    return "".join(("<tr class='media'>" if k >= n_rep else "<tr>") + "".join(f"<td>{c}</td>" for c in f) + "</tr>"
                   for k, f in enumerate(filas))


def envoltura_tabla(cabecera, cuerpo, numericas=()):
    """La tabla HTML con su fila de títulos (escapados, las columnas numericas a la derecha) alrededor de un cuerpo
    ya hecho (las filas <tr>). cabecera=None: sin fila de títulos (clave / valor)"""
    th = "" if cabecera is None else "".join(f'<th class="num">{e(c)}</th>' if i in numericas else f"<th>{e(c)}</th>"
                                             for i, c in enumerate(cabecera))
    thead = f"<thead><tr>{th}</tr></thead>" if th else ""
    return f'<div class="tabla"><table>{thead}<tbody>{cuerpo}</tbody></table></div>'


def tabla(cabecera, filas, numericas=()):
    """Tabla HTML de report y compare: las celdas ya vienen escapadas o con HTML propio"""
    cuerpo = "".join("<tr>" + "".join(f'<td class="num">{c}</td>' if i in numericas else f"<td>{c}</td>"
                                      for i, c in enumerate(fila)) + "</tr>" for fila in filas)
    return envoltura_tabla(cabecera, cuerpo, numericas)


def _pm(par, decimales=1):
    return f"{par[0]:.{decimales}f} ± {par[1]:.{decimales}f}" if par else "-"


def plegable(resumen, contenido, abierto=False):
    """Bloque que se abre con un clic (las gráficas: así el informe no es un muro de figuras)"""
    if not contenido:
        return ""
    return f"<details class='graficas'{' open' if abierto else ''}><summary>{e(resumen)}</summary>{contenido}</details>"


def galeria_plegada(imagenes, titulo="Plots"):
    """Las PNG de un job en miniatura (tema.galeria), en un bloque plegado con cuántas son. '' sin ninguna"""
    return plegable(f"{titulo} ({len(imagenes)})", tema.galeria(imagenes)) if imagenes else ""


def figuras_job(imagenes, dibujadas, titulo="Job plots (PNG)"):
    """Las PNG de un job: las que repiten una gráfica que el report dibuja desde los .dat (dibujadas: sus nombres sin
    extensión, o un prefijo acabado en '_'), por su ruta, como figuras para artículos; las demás, en la galería
    plegada (las figuras del report, dibujadas en el portal: un report con jobs de antes y de después
    no mezcla colores)"""
    def dibujada(r):
        b = os.path.splitext(os.path.basename(r))[0]
        return any(b == d or (d.endswith("_") and b.startswith(d)) for d in dibujadas)
    return (galeria_plegada([r for r in imagenes if not dibujada(r)], titulo)
            + tema.rutas_png([r for r in imagenes if dibujada(r)]))


def media_error(d, decimales=2, unidad=""):
    """'38.83 ± 0.05 Å' de un resumen {media, sd, error, meseta} (el error de la media por bloques; sin él, la sd)"""
    if not d:
        return "-"
    if "error" in d and d["error"] is None:  # utils.resumen_serie de un solo valor: sin error (antes "± 0.00", la sd)
        return f"{d['media']:.{decimales}f}{unidad} (1 frame)"
    err = d.get("error") if d.get("error") is not None else d.get("sd")
    return cifra(d["media"], err, d.get("meseta"), decimales, unidad, marca="texto")


def texto_fel(temperatura=None):
    """La nota de las superficies de energía libre, con la T de -kT ln P si el job la apuntó (fel.dibujar): la de
    measures y la de pca"""
    return ("<p class='nota'>ΔG = −kT ln P of the analysed frames"
            + (f" at T = {temperatura:g} K" if temperatura else "")
            + ". Minimum = 0, × = global minimum, contours every "
            "1 kcal/mol. Blank areas were never visited. It is an estimate: with a short run or highly "
            "correlated frames, the rarely visited minima and the barriers have a large error. Above "
            "~4–5 kcal/mol there are hardly any frames.</p>")
