# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
graficos.py: las gráficas interactivas de los HTML de makep (report, compare, el Overview): grafico_lineas (un SVG con
su leyenda, el cartel del cursor y el clic en la leyenda que deja una serie sola), sus ejes, el CSS de las figuras y de
las tablas (ESTILO_GRAFICOS) y el script del cartel y del botón CSV de las tablas (SCRIPT).

Una hoja: solo usa tema y la biblioteca estándar (lo comprueba unit.py), así que
la importa quien la necesite sin ciclos. Antes vivía en compare. Python 3.7 (el portal).
"""

import math

from tema import e, json_en_html

MAX_PUNTOS = 800  # puntos por curva en el SVG (las trayectorias largas se promedian por bloques)
RAYAS = {0: "", 1: "7 4", 2: "2 3", 3: "9 3 2 3"}  # stroke-dasharray de cada réplica dentro de su grupo


def media(v):
    """Media de una serie larga (RMSD de 2·10⁵ frames): statistics.mean hace la suma exacta con fracciones y es
    unas 10 veces más lenta. fsum da la suma bien redondeada"""
    return math.fsum(v) / len(v)


def promediar(xs, ys, n=MAX_PUNTOS):
    """Media por bloques para no meter 200 000 puntos en el SVG"""
    if len(ys) <= n:
        return xs, ys
    tam = len(ys) / n
    bx, by = [], []
    for i in range(n):
        a, b = int(i * tam), max(int((i + 1) * tam), int(i * tam) + 1)
        bx.append(media(xs[a:b]))
        by.append(media(ys[a:b]))
    return bx, by


def ticks(minimo, maximo, n=5):
    if maximo <= minimo:
        maximo = minimo + 1
    paso_bruto = (maximo - minimo) / n
    magnitud = 10 ** int(f"{paso_bruto:e}".split("e")[1])
    paso = min((m * magnitud for m in (1, 2, 2.5, 5, 10) if m * magnitud >= paso_bruto), default=magnitud * 10)
    inicio = int(minimo / paso) * paso
    valores = []
    v = inicio
    while v <= maximo + 1e-9:
        if v >= minimo - 1e-9:
            valores.append(round(v, 10))
        v += paso
    return valores


def fmt_eje(v, paso):
    """Número de un eje con los decimales que pide el paso entre marcas (0.5 -> 1, 0.0025 -> 4)"""
    decimales = 0
    while decimales < 6 and abs(round(paso, decimales) - paso) > abs(paso) * 1e-6:
        decimales += 1
    return f"{v:.{decimales}f}"


def _paso(marcas):
    return (marcas[1] - marcas[0]) if len(marcas) > 1 else 1


def grafico_lineas(id_grafico, titulo, eje_x, eje_y, series, y_desde_cero=True, ancho=760, alto=300,
                   rotulos=None, unidad="", marcas_x=None, puntos=MAX_PUNTOS, bandas=None, referencias=None,
                   enteros=False):
    """
    series: [(nombre, slot_color, xs, ys[, notas])] -> figura con SVG, leyenda y datos para el tooltip. slot_color
    puede ser (color, raya): las réplicas de un mismo grupo (estado) con su color y una raya distinta (RAYAS).
    y_desde_cero=False: el eje Y se ajusta a los datos (temperatura, energías negativas...)
    Una curva en el tiempo se promedia por bloques si es muy larga, y el cartel dice "no data" de una serie fuera de su
    tramo (antes daba su último valor: una réplica de 2 ns, a 4 ns). Con rotulos ({x: texto}, los puntos que valen:
    residuos, niveles), no se promedia (un pico de 7 Å junto a uno de 1 Å salía de 4) y el cursor va al punto más
    cercano con su rótulo ("TYR 42A · chain A") y, de cada serie, su valor en ese punto (con su unidad) y su nota
    (antes "residue 2.2" con el valor más cercano de cada una, y al 67 % el volumen del 65 %). marcas_x ({x: texto}):
    las marcas del eje X con su texto, en el punto más cercano a cada una (el RMSF: el número del PDB de su residuo,
    no su posición en la serie: la marca 100 era A:109). puntos: los bloques de una curva larga (menos, más suave:
    el volumen de seis regiones en 1000 frames era una maraña). Con más de una serie, un clic en su nombre de la
    leyenda la deja sola (las otras, tenues, y el cartel solo con ella) y otro clic las vuelve a dar todas.
    bandas ([(y_a, y_b)]): franjas grises detrás de las curvas (la banda dudosa del pKa, la distancia típica de un
    dador). referencias ([(y, texto)]): líneas discontinuas con su texto (el pH). Las dos entran en el eje Y.
    enteros: el eje Y solo con marcas enteras (un número de coordinación no tiene 4,25)
    """
    discreto = rotulos is not None
    entrada = [(s[0], s[1], list(s[2]), list(s[3]), list(s[4]) if len(s) > 4 and s[4] else None)
               for s in series if s[3]]
    tramo = {n: (xs[0], xs[-1], (xs[-1] - xs[0]) / (len(xs) - 1) if len(xs) > 1 else 0) for n, _, xs, _, _ in entrada}
    series = [(n, c, xs, ys) if discreto else (n, c, *promediar(xs, ys, puntos)) for n, c, xs, ys, _ in entrada]
    notas = {n: t for n, _, _, _, t in entrada if discreto and t}
    rayas = {n: (c[1] if isinstance(c, tuple) else 0) for n, c, _, _ in series}
    series = [(n, c[0] if isinstance(c, tuple) else c, xs, ys) for n, c, xs, ys in series]
    if not series:
        return ""
    # una sola serie: sin leyenda ni etiqueta directa (el título la nombra)
    # las etiquetas directas (2 a 4 series) a la derecha: el sitio de la más larga (un dador "GLU A:3 OE1 (near)"
    # se cortaba con 110), como poco 110 y como mucho 220
    der = max(110, min(220, int(10 + 7.5 * max(len(s[0]) for s in series)))) if 1 < len(series) <= 4 else 16
    arr, aba = 12, 48
    todos_x = [v for s in series for v in s[2]]
    bandas, referencias = list(bandas or ()), list(referencias or ())
    todos_y = ([v for s in series for v in s[3]] + [v for b in bandas for v in b[:2]]
               + [r[0] for r in referencias])
    x0, x1 = min(todos_x), max(todos_x)
    if y_desde_cero:
        y0, y1 = 0.0 if min(todos_y) >= 0 else min(todos_y), max(todos_y) * 1.05 or 1
    else:
        margen = (max(todos_y) - min(todos_y)) * 0.08 or abs(max(todos_y)) * 0.01 or 1
        y0, y1 = min(todos_y) - margen, max(todos_y) + margen
    tx, ty = ticks(x0, x1), ticks(y0, y1)
    if enteros:
        ty = [t for t in ty if float(t).is_integer()] or ty
    y1 = max(y1, ty[-1]) if ty else y1
    y0 = min(y0, ty[0]) if ty else y0
    # sitio para los números del eje Y (también con la letra mayor del móvil, tema.CSS) y su título
    izq = 44 + 9 * max((len(fmt_eje(t, _paso(ty))) for t in ty), default=3)

    def px(x):
        return izq + (x - x0) / ((x1 - x0) or 1) * (ancho - izq - der)

    def py(y):
        return alto - aba - (y - y0) / ((y1 - y0) or 1) * (alto - arr - aba)

    partes = [f'<svg viewBox="0 0 {ancho} {alto}" role="img" aria-label="{e(titulo)}" class="grafico">']
    for a, b in bandas:  # detrás de todo
        arriba_b, abajo_b = py(max(a, b)), py(min(a, b))
        partes.append(f'<rect class="banda" x="{izq}" y="{arriba_b:.1f}" width="{ancho - izq - der}" '
                      f'height="{abajo_b - arriba_b:.1f}"/>')
    for t in ty:  # rejilla horizontal recesiva
        partes.append(f'<line class="rejilla" x1="{izq}" x2="{ancho - der}" y1="{py(t):.1f}" y2="{py(t):.1f}"/>'
                      f'<text class="eje" x="{izq - 8}" y="{py(t) + 4:.1f}" text-anchor="end">{fmt_eje(t, _paso(ty))}</text>')
    if marcas_x:  # cada marca en el punto con texto más cercano, una vez
        claves = sorted(marcas_x)
        marcas = sorted({min(claves, key=lambda c: abs(c - t)) for t in tx if x0 <= t <= x1})
        marcas = [(c, str(marcas_x[c])) for c in marcas]
    else:
        marcas = [(t, fmt_eje(t, _paso(tx))) for t in tx]
    for k, (t, texto) in enumerate(marcas):  # en el móvil, una de cada dos (la letra es mayor)
        partes.append(f'<text class="eje{" impar" if k % 2 else ""}" x="{px(t):.1f}" y="{alto - aba + 20}" '
                      f'text-anchor="middle">{e(texto)}</text>')
    partes.append(f'<line class="base" x1="{izq}" x2="{ancho - der}" y1="{alto - aba}" y2="{alto - aba}"/>')
    for y, texto in referencias:
        partes.append(f'<line class="referencia" x1="{izq}" x2="{ancho - der}" y1="{py(y):.1f}" y2="{py(y):.1f}"/>'
                      f'<text class="eje" x="{izq + 4}" y="{py(y) - 4:.1f}">{e(texto)}</text>')
    partes.append(f'<text class="eje" x="{(izq + ancho - der) / 2}" y="{alto - 4}" text-anchor="middle">{e(eje_x)}</text>')
    partes.append(f'<text class="eje" transform="translate(14 {(arr + alto - aba) / 2}) rotate(-90)" '
                  f'text-anchor="middle">{e(eje_y)}</text>')
    for k, (nombre, slot, xs, ys) in enumerate(series):  # data-k: su nombre en la leyenda (el clic la deja sola)
        linea = " ".join(f"{px(x):.1f},{py(y):.1f}" for x, y in zip(xs, ys))
        raya = f";stroke-dasharray:{RAYAS[rayas[nombre]]}" if rayas[nombre] else ""
        partes.append(f'<polyline class="serie" data-k="{k}" style="stroke:var(--serie-{slot}){raya}" '
                      f'points="{linea}"/>')
    if 1 < len(series) <= 4:  # etiquetas directas al final de cada línea, separadas si se pisan
        etiquetas_y = sorted(((py(ys[-1]) + 4, px(xs[-1]) + 6, nombre, k) for k, (nombre, _, xs, ys)
                             in enumerate(series)))
        separacion, anterior = 14, None
        for y, x, nombre, k in etiquetas_y:
            if anterior is not None and y - anterior < separacion:
                y = anterior + separacion
            anterior = y
            partes.append(f'<text class="etiqueta" data-k="{k}" x="{x:.1f}" y="{y:.1f}">{e(nombre)}</text>')
    partes.append(f'<line class="cursor" x1="0" x2="0" y1="{arr}" y2="{alto - aba}" visibility="hidden"/>')
    partes.append(f'<rect class="zona" x="{izq}" y="{arr}" width="{ancho - izq - der}" height="{alto - arr - aba}"/>')
    partes.append("</svg>")

    leyenda = "".join(
        f'<span data-k="{k}"><i style="background:var(--serie-{slot})"></i>{e(n)}</span>' if not rayas[n] else
        f'<span data-k="{k}"><i class="raya-{rayas[n]}" style="border-color:var(--serie-{slot})"></i>{e(n)}</span>'
        for k, (n, slot, _, _) in enumerate(series)) if len(series) > 1 else ""
    datos = {"x0": x0, "x1": x1, "izq": izq, "ancho_util": ancho - izq - der, "ancho": ancho, "ejeX": eje_x,
             "unidad": unidad,
             "series": [dict({"n": n, "slot": slot, "x": [cifras(v) for v in xs], "y": [round(v, 3) for v in ys]},
                             **({"t": notas[n]} if n in notas else {}),
                             **({} if discreto else {"ini": cifras(tramo[n][0]), "fin": cifras(tramo[n][1]),
                                                     "paso": cifras(tramo[n][2])}))
                        for n, slot, xs, ys in series]}
    if discreto:
        pos = sorted({v for _, _, xs, _ in series for v in xs})
        datos["pos"] = [cifras(v) for v in pos]
        datos["cab"] = [str(rotulos.get(v, f"{eje_x} {v:g}")) for v in pos]
    return (f'<figure class="fig" id="{id_grafico}"><figcaption>{e(titulo)}</figcaption>'
            f'<div class="leyenda">{leyenda}</div><div class="lienzo">{"".join(partes)}'
            f'<div class="tooltip" hidden></div></div>'
            f"<script type=\"application/json\" class=\"datos\">{json_en_html(datos)}</script></figure>")


def cifras(v, n=6):
    """v con n cifras significativas: la x de las gráficas para el cartel. Con 4 decimales, los frames de una
    dinámica de 20 fs por frame (0.00002 ns) eran todos 0 y el cartel daba el valor de otro punto"""
    return float(f"{v:.{n}g}")


# CSS de las figuras SVG (también lo usa makep report): marcas y tooltip. La paleta categórica (--serie-1..8, claro y
# oscuro) es la de tema.CSS: vale también en las tablas (.muestra: el color de cada serie junto a su fila)
ESTILO_GRAFICOS = """
.fig, .tabla { --rejilla:#ecebe7; }
@media (prefers-color-scheme: dark) {
  :root:where(:not([data-theme="light"])) :is(.fig, .tabla) { --rejilla:#2c2c2a; }
}
:root[data-theme="dark"] :is(.fig, .tabla) { --rejilla:#2c2c2a; }
.muestra { display:inline-block; width:10px; height:10px; border-radius:2px; margin-right:6px; vertical-align:baseline; }
.fig { margin:0 0 24px; background:var(--tarjeta); border:1px solid var(--borde); border-radius:8px; padding:12px; }
.fig figcaption { font-weight:600; margin-bottom:4px; }
.leyenda { display:flex; flex-wrap:wrap; gap:4px 16px; font-size:13px; color:var(--suave); margin-bottom:6px; }
.leyenda i { display:inline-block; width:14px; height:3px; border-radius:2px; margin-right:6px; vertical-align:middle; }
.leyenda i[class^="raya-"] { width:20px; height:0; background:none; border-radius:0; border-top:3px dashed; }
.leyenda i.raya-2 { border-top-style:dotted; }
.lienzo { position:relative; }
.grafico { width:100%; height:auto; display:block; }
.rejilla { stroke:var(--rejilla); stroke-width:1; } .base { stroke:var(--borde); stroke-width:1; }
.banda { fill:var(--rejilla); } .referencia { stroke:var(--suave); stroke-width:1; stroke-dasharray:5 4; }
.eje { fill:var(--suave); font-size:11px; } .etiqueta { fill:var(--texto); font-size:12px; }
.serie { fill:none; stroke-width:2; stroke-linejoin:round; stroke-linecap:round; }
.serie.tenue, .etiqueta.tenue { opacity:.12; }
.leyenda span[data-k] { cursor:pointer; }
.leyenda span.tenue { opacity:.45; }
.cursor { stroke:var(--suave); stroke-width:1; stroke-dasharray:3 3; }
.zona { fill:transparent; cursor:crosshair; }
.tooltip { position:absolute; top:8px; pointer-events:none; background:var(--tarjeta); color:var(--texto);
           border:1px solid var(--borde); border-radius:6px; padding:6px 8px; font-size:12px;
           box-shadow:0 2px 8px rgba(0,0,0,.15); white-space:nowrap; }
.tooltip b { display:block; color:var(--suave); font-weight:600; margin-bottom:2px; }
button.csv { float:right; font:inherit; font-size:11px; line-height:1.4; padding:0 6px; margin:2px 0 2px 8px;
             color:var(--suave); background:none; border:1px solid var(--borde); border-radius:4px; cursor:pointer; }
button.csv:hover { color:var(--texto); }
"""


SCRIPT = """
document.querySelectorAll('.fig').forEach(function (fig) {
  var nodo = fig.querySelector('.datos');
  if (!nodo) return;  // figuras sin tooltip de líneas (barras del MM-GBSA)
  var d = JSON.parse(nodo.textContent);
  var svg = fig.querySelector('svg'), zona = fig.querySelector('.zona'), cursor = fig.querySelector('.cursor');
  var tip = fig.querySelector('.tooltip');
  // un clic en un nombre de la leyenda deja su serie sola (las otras, tenues, y el cartel solo con ella) y otro clic
  // en el mismo las vuelve a dar todas: seis regiones de 1000 frames eran una maraña
  var solo = null, nombres = fig.querySelectorAll('.leyenda [data-k]');
  function enfoca(k) {
    solo = solo === k ? null : k;
    fig.querySelectorAll('[data-k]').forEach(function (el) {
      el.classList.toggle('tenue', solo !== null && el.getAttribute('data-k') !== solo); });
    nombres.forEach(function (el) { el.setAttribute('aria-pressed', String(solo === el.getAttribute('data-k'))); });
    // la que se deja sola, encima de las otras (debajo del cursor y de la zona del ratón)
    var linea = solo === null ? null : svg.querySelector('polyline.serie[data-k="' + solo + '"]');
    if (linea) svg.insertBefore(linea, cursor);
  }
  nombres.forEach(function (el) {
    el.setAttribute('role', 'button'); el.tabIndex = 0; el.setAttribute('aria-pressed', 'false');
    el.title = 'Click to show only this one, again to show all';
    el.addEventListener('click', function () { enfoca(el.getAttribute('data-k')); });
    el.addEventListener('keydown', function (ev) {
      if (ev.key === 'Enter' || ev.key === ' ') { ev.preventDefault(); enfoca(el.getAttribute('data-k')); } });
  });
  function cercano(xs, x) { var lo = 0, hi = xs.length - 1;
    while (hi - lo > 1) { var m = (lo + hi) >> 1; if (xs[m] < x) lo = m; else hi = m; }
    return Math.abs(xs[lo] - x) < Math.abs(xs[hi] - x) ? lo : hi; }
  // la unidad del eje X ('time (ns)' -> 'ns'), para decir dónde acaba una serie
  var unidadX = (/\\(([^)]+)\\)\\s*$/.exec(d.ejeX) || [])[1] || '';
  // al escribirlo: dos decimales, o tres cifras si es más pequeño (0.00002 ns no es 0)
  function num(v) { return Math.abs(v) >= 0.01 || !v ? Math.round(v * 100) / 100 : +v.toPrecision(3); }
  zona.addEventListener('mousemove', function (ev) {
    var r = svg.getBoundingClientRect(), escala = d.ancho / r.width;
    var ss = solo === null ? d.series : [d.series[+solo]];  // las que se ven (con una sola, esa)
    var sx = (ev.clientX - r.left) * escala, x = d.x0 + (sx - d.izq) / d.ancho_util * (d.x1 - d.x0);
    // los nombres (de carpetas) escapados: van como HTML
    function esc(s) { return String(s).replace(/[&<>"]/g, function (c) {
      return {'&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;'}[c]; }); }
    function fila(s, texto) {
      return '<div><span class="muestra" style="background:var(--serie-' + s.slot + ')"></span>' + esc(s.n) + ': ' +
             texto + '</div>'; }
    var cabecera, filas;
    if (d.pos) {
      // por puntos (residuos, niveles): el cursor va al más cercano, con su rótulo, y cada serie da su valor en él
      // con más puntos que píxeles (1600 residuos), de los que caen a 3 px del cursor el de mayor |valor|: el pico que
      // se señala (antes la curva los promediaba y el de 7 Å junto a uno de 1 Å salía de 4)
      var k0 = cercano(d.pos, x), k = k0, mejor = -1, ventana = 3 / d.ancho_util * (d.x1 - d.x0);
      function alto(p) { var m = 0; ss.forEach(function (s) { var i = cercano(s.x, p);
        if (Math.abs(s.x[i] - p) <= 1e-6) m = Math.max(m, Math.abs(s.y[i])); }); return m; }
      function mira(j) { var a = alto(d.pos[j]); if (a > mejor) { mejor = a; k = j; } }
      mira(k0);
      for (var j = k0 - 1; j >= 0 && Math.abs(d.pos[j] - x) <= ventana; j--) mira(j);
      for (var j2 = k0 + 1; j2 < d.pos.length && Math.abs(d.pos[j2] - x) <= ventana; j2++) mira(j2);
      var px = d.pos[k];
      sx = d.izq + (px - d.x0) / ((d.x1 - d.x0) || 1) * d.ancho_util;
      cabecera = d.cab[k];
      filas = ss.map(function (s) { var i = cercano(s.x, px);
        if (Math.abs(s.x[i] - px) > 1e-6) return fila(s, '<i>not in it</i>');
        return fila(s, '<b style="display:inline;color:inherit">' + (+s.y[i]).toFixed(2) +
                    (d.unidad ? ' ' + esc(d.unidad) : '') + '</b>' + (s.t && s.t[i] ? ' · ' + esc(s.t[i]) : '')); });
    } else {
      // el punto más cercano de alguna serie: el cartel dice su x y el cursor va a él (no la x del ratón)
      var cerca = x, dist = Infinity;
      ss.forEach(function (s) { var i = cercano(s.x, x);
        if (Math.abs(s.x[i] - x) < dist) { dist = Math.abs(s.x[i] - x); cerca = s.x[i]; } });
      x = cerca; sx = d.izq + (x - d.x0) / ((d.x1 - d.x0) || 1) * d.ancho_util;
      cabecera = esc(d.ejeX) + ' ' + num(x);
      filas = ss.map(function (s) {
        // fuera de su tramo (una réplica más corta): sin datos, no su último valor
        if (s.fin !== undefined && x > s.fin + s.paso / 2)
          return fila(s, '<i>no data · it ends at ' + num(s.fin) + (unidadX ? ' ' + esc(unidadX) : '') + '</i>');
        if (s.ini !== undefined && x < s.ini - s.paso / 2)
          return fila(s, '<i>no data · it starts at ' + num(s.ini) + (unidadX ? ' ' + esc(unidadX) : '') + '</i>');
        var i = cercano(s.x, x);
        return fila(s, '<b style="display:inline;color:inherit">' + s.y[i] + '</b>'); });
    }
    cursor.setAttribute('x1', sx); cursor.setAttribute('x2', sx); cursor.setAttribute('visibility', 'visible');
    if (d.pos && ss.length === 1) {  // una serie: en una línea, 'TYR 35 · chain A · 1.24 Å'
      var s0 = ss[0], i0 = cercano(s0.x, d.pos[k]);
      tip.innerHTML = '<b style="color:inherit;margin:0">' + esc(cabecera) + (Math.abs(s0.x[i0] - d.pos[k]) > 1e-6 ? ''
        : ' · ' + (+s0.y[i0]).toFixed(2) + (d.unidad ? ' ' + esc(d.unidad) : '')
          + (s0.t && s0.t[i0] ? ' · ' + esc(s0.t[i0]) : '')) + '</b>';
    } else
    tip.innerHTML = '<b>' + (d.pos ? esc(cabecera) : cabecera) + '</b>' + filas.join('');
    tip.hidden = false;
    // a la derecha del cursor si cabe en lo que se ve del lienzo (en un móvil la gráfica se desplaza en él)
    var izquierda = ev.clientX - r.left + 14, lienzo = tip.parentNode;
    var derecha = Math.min(r.width, lienzo.scrollLeft + lienzo.clientWidth);
    tip.style.left = (izquierda + tip.offsetWidth > derecha
                      ? Math.max(lienzo.scrollLeft, izquierda - tip.offsetWidth - 28) : izquierda) + 'px';
  });
  zona.addEventListener('mouseleave', function () { tip.hidden = true; cursor.setAttribute('visibility', 'hidden'); });
});
// En el móvil la curva se ve entera (la letra, mayor; la mitad de las marcas del eje X) y un botón la amplía: se
// desplaza en su tarjeta para ver el detalle, y otro la vuelve a ver entera
document.querySelectorAll('.fig').forEach(function (fig) {
  var cab = fig.querySelector('figcaption');
  if (!fig.querySelector('svg.grafico') || !cab) return;
  var b = document.createElement('button');
  b.type = 'button'; b.className = 'ampliar'; b.textContent = 'Zoom in';
  b.addEventListener('click', function () {
    var si = fig.classList.toggle('ampliada');
    b.textContent = si ? 'Whole curve' : 'Zoom in';
  });
  cab.appendChild(b);
});
// Cada tabla con un botón CSV: sus celdas como se leen (con el ± y las unidades), con el nombre del título de encima,
// para llevarla a una hoja de cálculo sin copiar a mano
var titulos = document.querySelectorAll('h2, h3');
document.querySelectorAll('.tabla').forEach(function (div, n) {
  var tabla = div.querySelector('table');
  if (!tabla) return;
  var boton = document.createElement('button');
  boton.type = 'button'; boton.className = 'csv'; boton.textContent = 'CSV';
  boton.title = 'Download this table as CSV';
  boton.addEventListener('click', function () {
    var lineas = Array.prototype.map.call(tabla.rows, function (tr) {
      return Array.prototype.map.call(tr.cells, function (c) {
        var t = c.textContent.replace(/\\s+/g, ' ').trim();
        return /[",;]/.test(t) ? '"' + t.replace(/"/g, '""') + '"' : t;
      }).join(',');
    });
    var titulo = 'table';
    titulos.forEach(function (h) {
      if (h.compareDocumentPosition(div) & Node.DOCUMENT_POSITION_FOLLOWING) titulo = h.textContent; });
    var a = document.createElement('a');
    a.href = URL.createObjectURL(new Blob(['\\ufeff' + lineas.join('\\r\\n') + '\\r\\n'], {type: 'text/csv'}));
    a.download = (titulo.replace(/[^A-Za-z0-9._-]+/g, '_').replace(/^_+|_+$/g, '').slice(0, 60) || 'table')
      + '_' + (n + 1) + '.csv';
    document.body.appendChild(a); a.click(); a.remove();
  });
  div.insertBefore(boton, tabla);
});
"""


def cabecera_dat(ruta):
    """La última línea de comentario de un .dat (la de las columnas), o '': de ella sale el eje de una curva
    (time (ns) o frame) en membrane y secstruct"""
    try:
        with open(ruta) as f:
            cab = [l for l in (next(f, "") for _ in range(3)) if l.startswith("#")]
    except OSError:
        return ""
    return cab[-1].lstrip("#").strip() if cab else ""
