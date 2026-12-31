# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
El tema de los HTML de makep: el informe de una dinámica y el del proyecto (makep report) y el de makep compare. Un
solo sitio para los tres: los colores (papel, tinta y lacre, y su versión oscura), la tipografía (serif en los
títulos, sans en el texto y las tablas, monoespaciada en rutas y metadatos: las fuentes del sistema, que el informe se
lee sin red), la cabecera, el índice (lateral y agrupado en escritorio, un selector en móvil, hecho de las secciones
que hay), las tablas y las figuras.

Las imágenes estáticas (PNG de los jobs) salen como miniaturas de 384 × 240 px como mucho, con su pie, y se amplían
con un clic, Intro o espacio en un visor con Zoom in, Fit to screen y Close (Escape cierra y el foco vuelve a la
miniatura). Las gráficas interactivas (SVG de graficos.grafico_lineas) ocupan el ancho de la columna.

Portal: Python 3.7, solo biblioteca estándar.
"""

import base64
import html
import json
import math
import os
import re


def e(texto):
    return html.escape(str(texto))


def clave_residuo(etiqueta):
    """'GLU A:37' -> 'A:37', 'GLU36' -> '36': para emparejar residuos entre estados (el mutado cambia de nombre)"""
    etiqueta = str(etiqueta).strip()
    if " " in etiqueta:
        return etiqueta.split()[-1]
    return re.sub(r"^[A-Za-z+-]+", "", etiqueta) or etiqueta


def nombre_residuo(etiqueta):
    """'GLU A:37' y 'GLU36' -> 'GLU': lo que clave_residuo quita de la etiqueta ('' si no quita nada)"""
    etiqueta, clave = str(etiqueta).strip(), clave_residuo(etiqueta)
    return etiqueta[:-len(clave)].strip() if clave != etiqueta else ""


def json_en_html(datos):
    """JSON para un <script type="application/json">: sin '</' ni '<!--' que cierren o abran nada. e, clave_residuo
    y json_en_html estaban copiadas en compare, tarjeta_interacciones, informe_montaje e informe_resumen"""
    return json.dumps(datos, separators=(",", ":"), ensure_ascii=False).replace("<", "\\u003c")


# Los grupos del índice de una dinámica (y de compare), en el orden de la página
ESTRUCTURA = "Structure and motion"
LIGANDO = "Ligand and binding"
ENTORNO = "Residues and sites"
REGISTRO = "Run record"

MINIATURA = (384, 240)  # px CSS: lo más que ocupa una imagen estática en la página (ancho, alto)

CSS = """
:root { color-scheme: light;
  --papel:#F7F1E4; --superficie:#FFFCF6; --tinta:#2E1A10; --tinta-2:#65574B; --lacre:#8C2A1E; --linea:#DCD1BE;
  --linea-2:#EAE1D0; --ok:#2F6B35; --mal:#A3261A; --aviso:#8A5A00; --firma:#6E1D12; --peso-rotulo:700;
  --cabeza:#F1E9DA;
  --serif: Georgia, "Iowan Old Style", "Palatino Linotype", "Book Antiqua", "Times New Roman", serif;
  --sans: system-ui, -apple-system, "Segoe UI", Roboto, "Helvetica Neue", Arial, "Noto Sans", sans-serif;
  --mono: ui-monospace, SFMono-Regular, Menlo, Consolas, "Liberation Mono", "DejaVu Sans Mono", monospace;
  --fondo:var(--papel); --texto:var(--tinta); --suave:var(--tinta-2); --borde:var(--linea); --tarjeta:var(--superficie);
  --info:var(--lacre); --rejilla:var(--linea-2);
  --serie-1:#2a78d6; --serie-2:#eb6834; --serie-3:#1baf7a; --serie-4:#eda100;
  --serie-5:#e87ba4; --serie-6:#008300; --serie-7:#4a3aa7; --serie-8:#e34948; }
@media (prefers-color-scheme: dark) {
  :root:not([data-theme="light"]) { color-scheme: dark;
    --papel:#1E1915; --superficie:#28211B; --tinta:#EFE6D6; --tinta-2:#B9AC99; --lacre:#E0907A; --linea:#4A4035;
    --linea-2:#362E26; --ok:#86C08A; --mal:#F08A78; --aviso:#E2B45A; --firma:#E39A82; --peso-rotulo:600;
    --cabeza:#342B23;
    --serie-1:#3987e5; --serie-2:#d95926; --serie-3:#199e70; --serie-4:#c98500;
    --serie-5:#d55181; --serie-6:#008300; --serie-7:#9085e9; --serie-8:#e66767; }
}
:root[data-theme="dark"] { color-scheme: dark;
  --papel:#1E1915; --superficie:#28211B; --tinta:#EFE6D6; --tinta-2:#B9AC99; --lacre:#E0907A; --linea:#4A4035;
  --linea-2:#362E26; --ok:#86C08A; --mal:#F08A78; --aviso:#E2B45A; --firma:#E39A82; --peso-rotulo:600;
  --cabeza:#342B23;
  --serie-1:#3987e5; --serie-2:#d95926; --serie-3:#199e70; --serie-4:#c98500;
  --serie-5:#d55181; --serie-6:#008300; --serie-7:#9085e9; --serie-8:#e66767; }
* { box-sizing:border-box; }
html { scroll-behavior:smooth; }
body { margin:0; background:var(--papel); color:var(--tinta); font:15px/1.55 var(--sans);
       -webkit-text-size-adjust:100%; }
a { color:var(--lacre); text-underline-offset:2px; }
.pagina { display:grid; grid-template-columns:220px minmax(0, 1fr); column-gap:44px; max-width:1260px;
          margin:0 auto; padding:0 28px 80px; }
.pagina.sin-indice { grid-template-columns:minmax(0, 1fr); max-width:1000px; }

/* cabecera: la firma (makep a pluma, y report o compare), qué se lee (4DST · r1) y sus datos */
.cabecera { grid-column:1 / -1; padding:26px 0 18px; border-bottom:1px solid var(--linea); margin-bottom:6px; }
.firma { margin:0; font:400 36px/1 var(--serif); color:var(--tinta); white-space:nowrap; }
.firma svg { font-size:62px; height:1em; width:auto; vertical-align:-.351em; color:var(--firma); margin-right:.18em; }
/* lo que se lee, siempre a la vista: arriba del índice fijo y en la barra del selector del móvil */
.identidad { margin:0 0 14px; font:400 13px/1.35 var(--serif); color:var(--tinta-2); }
.identidad b { color:var(--firma); font-weight:600; font-style:italic; }
.cabecera h1 { font:400 28px/1.2 var(--serif); margin:14px 0 10px; letter-spacing:-.005em; }
.sello { margin:2px 0 0; font:12px/1.4 var(--sans); color:var(--tinta-2); }
.datos-cab { display:flex; flex-wrap:wrap; gap:6px 30px; margin:0 0 10px; }
.datos-cab div { min-width:0; }
.datos-cab dt { font:600 11px/1.3 var(--sans); letter-spacing:.08em; text-transform:uppercase; color:var(--tinta-2); }
.datos-cab dd { margin:2px 0 0; font-size:15px; }
.ruta, code { font:12.5px/1.45 var(--mono); color:var(--tinta-2); overflow-wrap:anywhere; }
.cabecera .lema { margin:-4px 0 14px; color:var(--tinta-2); font:400 15px/1.4 var(--serif);
                  text-transform:lowercase; font-variant:small-caps; letter-spacing:.02em; }
.cabecera .lema b { font-weight:600; }
.rotulo-pie { font:700 10.5px/1.2 var(--sans); letter-spacing:.14em; text-transform:uppercase; margin-right:6px; }
.cabecera ul.comparadas { list-style:none; padding:0; margin:4px 0 10px; display:flex; flex-wrap:wrap; gap:4px 22px; }

/* índice: lateral en escritorio, un selector en móvil. Cada grupo, su rótulo (h3) en tinta plena con un filete
   encima desde el segundo, y su lista; las entradas, sangradas bajo él, con su filete dentro de la caja (con un
   margen negativo el overflow lo recortaba y el de la activa no se veía). La familia del capítulo abierto (.actual,
   la pone el JS), en lacre como encima de su título: el lacre es lo que se lee (la reunión del 20/11/2026) */
.indice { position:sticky; top:0; align-self:start; max-height:100vh; overflow:auto; padding:26px 0 24px;
          font-size:14px; scrollbar-width:thin; }
.indice ul { list-style:none; margin:0; padding:0; }
.indice .grupo { font:var(--peso-rotulo) 12px/1.3 var(--sans); letter-spacing:.12em; text-transform:uppercase;
                 color:var(--tinta); margin:14px 0 3px; padding-top:12px; border-top:1px solid var(--linea); }
.indice .grupo:first-of-type { margin-top:0; padding-top:0; border-top:0; }
.indice .grupo.actual { color:var(--lacre); }
.indice .subgrupo { font:italic 400 13px/1.3 var(--serif); color:var(--tinta-2); margin:8px 0 1px 14px; }
.indice a { display:block; padding:3px 10px 3px 12px; margin-left:0; border-left:2px solid transparent;
            color:var(--tinta-2); text-decoration:none; line-height:1.35; }
.indice a:hover { color:var(--tinta); border-left-color:var(--linea); }
.indice a.activa { color:var(--lacre); border-left-color:var(--lacre); font-weight:600; }
.indice a:focus-visible { outline:2px solid var(--lacre); outline-offset:-2px; }
/* un capítulo con avisos o desactualizado: su ⚠ (el lector de pantalla oye "(2 warnings)") */
.indice a .marca { margin-left:.4em; color:var(--aviso); font-size:.85em; font-weight:400; }
/* alto contraste: el sistema pinta todos los bordes (también los transparentes); la activa, una banda */
@media (forced-colors: active) {
  .indice a, .indice a:hover { border-left-color:Canvas; }
  .indice a.activa { forced-color-adjust:none; border-left-color:Highlight; background:Highlight; color:HighlightText; }
}
.selector { display:none; }
.oculto { position:absolute; width:1px; height:1px; overflow:hidden; clip:rect(0 0 0 0); white-space:nowrap; }
.contenido { min-width:0; }
/* la familia encima del título del capítulo: la misma letra que su rótulo del índice */
.grupo-cab { font:var(--peso-rotulo) 12px/1.3 var(--sans); letter-spacing:.12em; text-transform:uppercase;
             color:var(--lacre); margin:26px 0 8px; }
/* el título del capítulo, debajo de su familia (y de su subfamilia, en la comparación de la portada) */
.bloque > .grupo-cab + h2, .bloque > .grupo-cab + .comparacion > h2:first-child,
.bloque > .grupo-sub + h2, .bloque > .grupo-sub + .comparacion > h2:first-child { margin-top:0; }
.bloque h2[tabindex="-1"]:focus { outline:none; }
.con-capitulos .bloque > h2:first-child, .con-capitulos .bloque > .comparacion:first-child > h2:first-child {
  margin-top:26px; }
/* la subfamilia (Structure and motion, bajo Replica comparison), con la voz de su subrótulo del índice */
.grupo-sub { font:italic 400 14px/1.3 var(--serif); color:var(--tinta-2); margin:-2px 0 8px; }
/* los capítulos: el activo en la zona de lectura; los demás fuera de la vista, con su tamaño (sus visores 3D y lo
   que se eligió en ellos siguen ahí); al imprimir, todos */
.con-capitulos .contenido { position:relative; }
.con-capitulos section.bloque:not(.activo) { position:absolute; left:0; right:0; top:0; height:0; overflow:hidden;
                                             visibility:hidden; pointer-events:none; }
@media print { .con-capitulos section.bloque { position:static; height:auto; overflow:visible; visibility:visible; } }
section.bloque { scroll-margin-top:14px; }
@media (max-width: 900px) {
  .pagina, .pagina.sin-indice { grid-template-columns:minmax(0, 1fr); padding:0 16px 64px; column-gap:0; }
  .indice { display:none; }
  .selector { display:block; position:sticky; top:0; z-index:20; background:var(--papel); padding:10px 0;
              border-bottom:1px solid var(--linea); }
  .selector select { width:100%; font:15px var(--sans); color:var(--tinta); background:var(--superficie);
                     border:1px solid var(--linea); border-radius:6px; padding:8px 10px; }
  section.bloque { scroll-margin-top:70px; }
  .cabecera h1 { font-size:23px; }
  .firma { font-size:28px; } .firma svg { font-size:46px; }
  .selector .identidad { margin:0 0 6px; }
  /* una tabla ancha se desplaza en su caja: las columnas no se estrechan hasta una palabra por línea */
  .tabla th, .tabla td { min-width:5.5em; }
  .tabla td .lista { display:inline-block; min-width:15em; }
  /* las gráficas interactivas, enteras y con la letra mayor (en las unidades del SVG, que se encoge); "Zoom in" las
     amplía y se desplazan en su tarjeta */
  .grafico .eje { font-size:20px; } .grafico .etiqueta { font-size:21px; }
  .grafico text.eje.impar { display:none; }
  .fig figcaption .ampliar { display:inline-block; }
  .fig.ampliada .lienzo { overflow-x:auto; overflow-y:hidden; }
  .fig.ampliada .lienzo > svg.grafico { min-width:900px; }
  .fig.ampliada .grafico .eje, .fig.ampliada .grafico .etiqueta { font-size:12px; }
  .fig.ampliada .grafico text.eje.impar { display:inline; }
}

/* texto */
h2 { font:400 25px/1.25 var(--serif); margin:46px 0 10px; padding-bottom:8px; border-bottom:1px solid var(--linea); }
h3 { font:600 15.5px/1.4 var(--sans); margin:26px 0 8px; color:var(--tinta); }
h4 { font:600 14px/1.4 var(--sans); margin:18px 0 6px; color:var(--tinta-2); }
p { margin:8px 0; }
.sub { color:var(--tinta-2); margin:0 0 16px; overflow-wrap:anywhere; }
.nota { color:var(--tinta-2); font-size:13.5px; }
.meta { color:var(--tinta-2); font:12px/1.5 var(--mono); margin:-2px 0 12px; overflow-wrap:anywhere; }
.aviso { color:var(--aviso); }
p.aviso { border-left:3px solid var(--aviso); padding:4px 0 4px 12px; color:var(--tinta); }
.error { color:var(--mal); font-size:13px; }
.COMPLETED { color:var(--ok); font-weight:600; }
.FAILED, .TIMEOUT, .OUT_OF_MEMORY { color:var(--mal); font-weight:600; }
.CANCELLED { color:var(--aviso); font-weight:600; } .RUNNING, .PENDING { color:var(--lacre); font-weight:600; }

/* tablas: en su contenedor (una ancha se desplaza dentro, no la página), números a la derecha y en cifras iguales.
   La cabecera (la franja del botón CSV y la fila de los títulos) en su fondo, --cabeza; los datos, en la superficie */
.tabla { overflow-x:auto; margin:10px 0 16px; background:var(--cabeza); border:1px solid var(--linea);
         border-radius:4px; }
.tabla td { background:var(--superficie); }
table { border-collapse:collapse; width:100%; font-size:14px; font-variant-numeric:tabular-nums; }
th, td { text-align:left; padding:7px 12px; border-bottom:1px solid var(--linea-2); vertical-align:top; }
th { font:600 12.5px/1.35 var(--sans); color:var(--tinta-2); border-bottom:1px solid var(--linea);
     background:var(--cabeza); }
tbody tr:last-child td { border-bottom:none; }
td.num, th.num { text-align:right; white-space:nowrap; }
.nw { white-space:nowrap; }
td:first-child { white-space:nowrap; }
.tabla button.csv { float:right; margin:6px 8px 0 8px; }

/* plegables: las gráficas y el detalle, a un clic */
details.graficas { border-top:1px solid var(--linea); border-bottom:1px solid var(--linea); padding:8px 0;
                   margin:12px 0 18px; }
details.graficas > summary { cursor:pointer; color:var(--lacre); font-weight:600; font-size:14px; }
details.graficas[open] > summary { margin-bottom:12px; }

/* gráficas interactivas (SVG): todo el ancho de la columna */
.fig { background:var(--superficie); border:1px solid var(--linea); border-radius:4px; }
.fig figcaption { font:600 14px/1.4 var(--sans); }
.par { display:grid; grid-template-columns:repeat(auto-fit, minmax(min(420px, 100%), 1fr)); gap:16px; }
.par > .fig { margin:0; }
.fig .ampliar { display:none; float:right; font:600 12px/1 var(--sans); color:var(--lacre); background:var(--papel);
                border:1px solid var(--linea); border-radius:4px; padding:5px 9px; margin-left:8px; cursor:pointer; }

/* imágenes estáticas: miniaturas de 384 x 240 px como mucho, enteras, con su pie; se amplían en el visor */
.galeria { display:flex; flex-wrap:wrap; gap:14px; align-items:flex-start; margin:10px 0 16px; }
figure.png { margin:0; width:min-content; max-width:100%; background:var(--superficie);
             border:1px solid var(--linea); border-radius:4px; padding:8px; }
button.miniatura { display:block; position:relative; padding:0; margin:0; border:0; background:#fff;
                   cursor:zoom-in; max-width:100%; border-radius:2px; }
button.miniatura img { display:block; max-width:min(384px, calc(100vw - 66px)); max-height:240px; }
figure.png .titulo-fig { display:flex; justify-content:space-between; gap:8px; font:600 13px/1.35 var(--sans);
                         color:var(--tinta); }
figure.png .lupa { font:400 14px/1 var(--sans); color:var(--lacre); opacity:.7; }
figure.png .meta-fig { display:block; margin-top:3px; font:11px/1.4 var(--mono); color:var(--tinta-2);
                       opacity:.8; overflow-wrap:anywhere; }
button.miniatura:focus-visible { outline:3px solid var(--lacre); outline-offset:3px; }
figure.png figcaption { margin-top:6px; min-width:200px; }

/* el visor de una imagen: la original, ajustada a la ventana, con zoom y desplazamiento */
.visor { position:fixed; inset:0; z-index:100; display:flex; flex-direction:column; background:rgba(28,20,14,.94); }
.visor .barra { display:flex; flex-wrap:wrap; align-items:center; gap:8px; padding:10px 14px; color:#F7F1E4;
                border-bottom:1px solid rgba(247,241,228,.18); }
.visor .barra .nombre { flex:1 1 200px; font:12.5px/1.4 var(--mono); overflow-wrap:anywhere; opacity:.9; }
.visor button { font:600 13px/1 var(--sans); color:#2E1A10; background:#F7F1E4; border:1px solid #DCD1BE;
                border-radius:4px; padding:7px 12px; cursor:pointer; }
.visor button:hover { background:#FFFCF6; }
.visor button:focus-visible { outline:3px solid #E0907A; outline-offset:2px; }
.visor .lienzo-visor { flex:1; overflow:auto; display:flex; align-items:center; justify-content:center; padding:14px; }
.visor .lienzo-visor img { display:block; max-width:100%; max-height:100%; background:#fff; }
.visor.zoom .lienzo-visor { display:block; }
.visor.zoom .lienzo-visor img { max-width:none; max-height:none; margin:0 auto; cursor:grab; }

/* el pie del documento */
.pie { grid-column:1 / -1; margin-top:56px; padding-top:14px; border-top:1px solid var(--linea); color:var(--tinta-2);
       font-size:12.5px; }
@media print { .indice, .selector { display:none; } .pagina { display:block; } }
/* copiar un texto (el resumen del Overview, el borrador de métodos): el botón dice el id de lo que copia */
.boton-copiar { font:13px var(--sans); padding:4px 12px; border:1px solid var(--linea); border-radius:6px;
                background:var(--superficie); color:var(--tinta); cursor:pointer; }
.boton-copiar:hover { border-color:var(--lacre); }
.boton-copiar:focus-visible { outline:2px solid var(--lacre); outline-offset:2px; }
"""

JS = r"""
(function () {
  // Los capítulos: cada sección (un análisis) es un capítulo y se lee uno cada vez. El índice (o el selector del
  // móvil) elige cuál ocupa la zona de lectura, cada uno tiene su enlace (#s-pockets) y Atrás y Adelante recuperan el
  // de antes. Los demás siguen en la página, ocultos y con su tamaño: lo que se hizo en ellos (el isocontorno de los
  // bolsillos, una tabla abierta) sigue ahí al volver, y los visores 3D se dibujan bien. Al imprimir, todos en orden
  var enlaces = Array.prototype.slice.call(document.querySelectorAll('.indice a[href^="#"]'));
  var porId = {};
  enlaces.forEach(function (a) { porId[a.getAttribute('href').slice(1)] = a; });
  var selector = document.querySelector('.selector select');
  var capitulos = Array.prototype.slice.call(document.querySelectorAll('section.bloque'));
  var contenido = document.querySelector('.contenido');
  var actual = null, alturas = {};
  var familias = Array.prototype.slice.call(document.querySelectorAll('.indice .grupo'));
  function familiaDe(a) {  // el rótulo (h3) de la familia de una entrada del índice
    var el = a && a.closest ? a.closest('ul') : null;
    while (el && el.tagName !== 'H3') el = el.previousElementSibling;
    return el;
  }
  function marca(id) {
    enlaces.forEach(function (a) { a.classList.remove('activa'); a.removeAttribute('aria-current'); });
    if (porId[id]) { porId[id].classList.add('activa'); porId[id].setAttribute('aria-current', 'page'); }
    var g = familiaDe(porId[id]);  // su familia, en lacre como encima del título
    familias.forEach(function (f) { f.classList.toggle('actual', f === g); });
    if (selector && selector.value !== id) selector.value = id;
  }
  function capituloDe(id) {
    var el = id ? document.getElementById(id) : null;
    while (el && !(el.classList && el.classList.contains('bloque'))) el = el.parentNode;
    return el;
  }
  // id: la sección o algo dentro de ella. vuelve: Atrás o Adelante (a la altura en que se dejó)
  function capitulo(id, vuelve) {
    var cap = capituloDe(id) || capitulos[0];
    if (!cap) return;
    var cambia = cap !== actual;
    if (actual && cambia) alturas[actual.id] = window.pageYOffset;
    capitulos.forEach(function (c) {
      var si = c === cap;
      c.classList.toggle('activo', si);
      if (si) c.removeAttribute('aria-hidden'); else c.setAttribute('aria-hidden', 'true');
      if ('inert' in c) c.inert = !si;
    });
    actual = cap;
    marca(cap.id);
    if (!cambia) return;
    window.dispatchEvent(new Event('resize'));  // los visores 3D y las gráficas, a la medida del capítulo
    var dentro = id && id !== cap.id ? document.getElementById(id) : null;
    if (dentro) { dentro.scrollIntoView(); return; }
    var tope = contenido.getBoundingClientRect().top + window.pageYOffset - 12;
    window.scrollTo(0, vuelve && alturas[cap.id] != null ? alturas[cap.id] : Math.min(window.pageYOffset, tope));
  }
  function ve(id) {  // a un capítulo desde el índice, el selector o un enlace: una entrada del historial
    if (location.hash !== '#' + id) history.pushState(null, '', '#' + id);
    capitulo(id, false);
  }
  if (capitulos.length > 1) {
    document.documentElement.classList.add('con-capitulos');
    document.addEventListener('click', function (ev) {
      var a = ev.target.closest ? ev.target.closest('a[href^="#"]') : null;
      if (!a || ev.defaultPrevented || ev.button || ev.metaKey || ev.ctrlKey || ev.shiftKey) return;
      var id = decodeURIComponent(a.getAttribute('href').slice(1));
      if (!capituloDe(id)) return;
      ev.preventDefault();
      ve(id);
      // con el teclado (Intro en el índice: un clic sin ratón), el foco a su título: el Tab sigue en el capítulo
      if (ev.detail === 0 && a.closest('.indice')) {
        var h = capituloDe(id).querySelector('h2');
        if (h) { h.setAttribute('tabindex', '-1'); h.focus({preventScroll: true}); }
      }
    });
    window.addEventListener('popstate', function () { capitulo(decodeURIComponent(location.hash.slice(1)), true); });
    window.addEventListener('hashchange', function () { capitulo(decodeURIComponent(location.hash.slice(1)), true); });
    if (selector) selector.addEventListener('change', function () { ve(selector.value); });
    capitulo(decodeURIComponent(location.hash.slice(1)), false);
  } else if (capitulos.length) {
    marca(capitulos[0].id);
  }

  // El visor de las imágenes estáticas: la original ajustada a la ventana, Zoom in para leer lo pequeño (y moverse
  // por ella), Fit to screen para volver, Close o Escape para cerrar; el foco vuelve a la miniatura
  function abre(boton) {
    var img = boton.querySelector('img');
    var visor = document.createElement('div');
    visor.className = 'visor';
    visor.setAttribute('role', 'dialog'); visor.setAttribute('aria-modal', 'true');
    visor.setAttribute('aria-label', img.alt);
    var barra = document.createElement('div'); barra.className = 'barra';
    var nombre = document.createElement('span'); nombre.className = 'nombre'; nombre.textContent = img.alt;
    function boton_(texto, accion) {
      var b = document.createElement('button'); b.type = 'button'; b.textContent = texto;
      b.setAttribute('data-accion', accion); return b;
    }
    var bZoom = boton_('Zoom in', 'zoom'), bAjustar = boton_('Fit to screen', 'ajustar');
    var bCerrar = boton_('Close', 'cerrar');
    barra.appendChild(nombre); barra.appendChild(bZoom); barra.appendChild(bAjustar); barra.appendChild(bCerrar);
    var lienzo = document.createElement('div'); lienzo.className = 'lienzo-visor';
    var grande = document.createElement('img'); grande.src = img.src; grande.alt = img.alt;
    lienzo.appendChild(grande);
    visor.appendChild(barra); visor.appendChild(lienzo);
    var escala = 0;
    function ajusta() { escala = 0; visor.classList.remove('zoom'); grande.style.width = ''; }
    function zoom() {
      var base = grande.getBoundingClientRect().width || grande.naturalWidth;
      if (!escala) escala = Math.max(grande.naturalWidth, 2 * base);
      else escala = Math.min(escala * 1.6, 4 * Math.max(grande.naturalWidth, base));
      visor.classList.add('zoom'); grande.style.width = Math.round(escala) + 'px';
    }
    function cierra() {
      visor.remove(); document.removeEventListener('keydown', tecla, true);
      window.removeEventListener('mousemove', mueve); window.removeEventListener('mouseup', suelta);
      boton.focus();
    }
    var botones = [bZoom, bAjustar, bCerrar];
    function tecla(ev) {
      if (ev.key === 'Escape') { ev.preventDefault(); cierra(); }
      else if (ev.key === 'Tab') {  // el foco no sale del visor
        ev.preventDefault();
        var i = botones.indexOf(document.activeElement);
        botones[(i + (ev.shiftKey ? botones.length - 1 : 1)) % botones.length].focus();
      } else if (ev.key === '+' || ev.key === '=') { ev.preventDefault(); zoom(); }
      else if (ev.key === '0') { ev.preventDefault(); ajusta(); }
    }
    bZoom.addEventListener('click', zoom);
    bAjustar.addEventListener('click', ajusta);
    bCerrar.addEventListener('click', cierra);
    lienzo.addEventListener('click', function (ev) { if (ev.target === lienzo) cierra(); });
    // con zoom, arrastrar mueve la imagen (en móvil, el dedo ya desplaza el lienzo)
    var arrastre = null;
    grande.addEventListener('mousedown', function (ev) {
      if (!visor.classList.contains('zoom')) return;
      arrastre = { x: ev.clientX, y: ev.clientY, l: lienzo.scrollLeft, t: lienzo.scrollTop }; ev.preventDefault();
    });
    function mueve(ev) {
      if (!arrastre) return;
      lienzo.scrollLeft = arrastre.l - (ev.clientX - arrastre.x);
      lienzo.scrollTop = arrastre.t - (ev.clientY - arrastre.y);
    }
    function suelta() { arrastre = null; }
    window.addEventListener('mousemove', mueve);  // los quita cierra(): uno por imagen abierta, no uno por apertura
    window.addEventListener('mouseup', suelta);
    document.addEventListener('keydown', tecla, true);
    document.body.appendChild(visor);
    bCerrar.focus();
  }
  document.querySelectorAll('button.miniatura').forEach(function (b) {
    b.addEventListener('click', function () { abre(b); });
  });

  // Copiar: un botón con data-copia="<id>" copia el texto de ese elemento (Copy summary, Copy methods) y dice
  // "Copied". Sin la API del portapapeles (un file:// en algún navegador), con un textarea
  document.addEventListener('click', function (ev) {
    var b = ev.target.closest ? ev.target.closest('button[data-copia]') : null;
    var el = b ? document.getElementById(b.getAttribute('data-copia')) : null;
    if (!el) return;
    var texto = el.textContent.trim(), rotulo = b.textContent;
    function hecho() { b.textContent = 'Copied'; setTimeout(function () { b.textContent = rotulo; }, 1500); }
    if (navigator.clipboard && window.isSecureContext) {
      navigator.clipboard.writeText(texto).then(hecho, function () {});
      return;
    }
    var a = document.createElement('textarea');
    a.value = texto; a.style.position = 'fixed'; a.style.opacity = '0';
    document.body.appendChild(a); a.select();
    try { if (document.execCommand('copy')) hecho(); } catch (err) {}
    document.body.removeChild(a);
  });
})();
"""


def tamano_png(datos):
    """(ancho, alto) en píxeles de una PNG (su cabecera IHDR), o None si no lo es"""
    if len(datos) < 24 or datos[:8] != b"\x89PNG\r\n\x1a\n" or datos[12:16] != b"IHDR":
        return None
    return int.from_bytes(datos[16:20], "big"), int.from_bytes(datos[20:24], "big")


def tamano_miniatura(ancho, alto, caja=MINIATURA):
    """El tamaño en la página de una imagen de ancho x alto: entera, con su proporción y dentro de la caja (384 x
    240), sin agrandarla"""
    escala = min(caja[0] / ancho, caja[1] / alto, 1.0)
    return max(1, round(ancho * escala)), max(1, round(alto * escala))


# Lo que enseña cada figura de los jobs, por su nombre (sin la extensión): el pie dice qué es y la ruta queda
# debajo, más pequeña (antes el pie era "⤢ click to enlarge plots_landscape/density.png · vector PDF next to it").
# {0}, {1}: lo que captura el patrón (el ligando, la medida...). En orden: el primero que casa
TITULOS = [
    (r"density", "Density in the PC1–PC2 plane"),
    (r"populations", "Population of each cluster in each replica"),
    (r"pc_time", "Projection on PC1 and PC2 along the run"),
    (r"rmsd_prot", "Protein RMSD along the run"),
    (r"rmsf_prot", "RMSF per residue"),
    (r"rmsd_(.+)", "RMSD of {0} along the run"),
    (r"sasa_prot", "SASA of the protein along the run"),
    (r"sasa_buried", "Buried SASA of the ligands"),
    (r"sasa_interfaz_(.+)", "Interface area of {0} along the run"),
    (r"sasa_(.+)", "SASA of {0} in the complex along the run"),
    (r"ss_map", "Secondary structure of each residue along the run"),
    (r"ss_residues", "Secondary structure of each residue (% of frames)"),
    (r"ss_time", "Helix and strand content along the run"),
    (r"rg", "Radius of gyration along the run"),
    (r"saltbridges", "Occupancy of the salt bridges"),
    (r"ligand_(.+)_pose", "{0}: pose RMSD and native contacts along the run"),
    (r"ligand_(.+)_contacts", "{0}: native contacts kept"),
    (r"interactions_(.+)_fingerprint", "{0}: interactions along the run"),
    (r"interactions_(.+)_2d", "{0}: interaction diagram"),
    (r"curves", "Volume at each frequency level and frames with each volume"),
    (r"pocket_volume", "Volume of the followed pockets along the run"),
    (r"site_volume", "Volume of the sites along the run"),
    (r"pocket_residues", "Residues lining each pocket (% of frames)"),
    (r"pka_followed(?:_\d+)?", "pKa of the followed residues along the run"),
    (r"dccm", "Dynamic cross-correlation matrix"),
    (r"fel_pc1_pc2", "Free energy surface on PC1 and PC2"),
    (r"fel_(.+)", "Free energy surface of {0}"),
    (r"membrane_thickness", "Membrane thickness along the run"),
    (r"membrane_apl", "Area per lipid along the run"),
    (r"membrane_order", "Order parameter of the lipid tails"),
    (r"membrane_radial", "Leaflet heights and thickness in rings around the protein"),
]
# Por la carpeta: las de metals y measures llevan el nombre del sitio o de la medida
TITULOS_CARPETA = {"plots_metals": "Metal site {0}: distances and coordination",
                   "plots_measures": "{0} along the run"}


def titulo_figura(ruta):
    """Qué enseña la figura de esa ruta, por su nombre (TITULOS) o su carpeta; si no se conoce, su nombre"""
    base = os.path.splitext(os.path.basename(ruta))[0]
    carpeta = os.path.basename(os.path.dirname(ruta))
    if carpeta in TITULOS_CARPETA and not base.startswith("fel_"):
        nombre = base  # una medida, con el nombre que le dio el usuario
        if carpeta == "plots_metals":  # site_MG_A_203: el sitio MG A:203
            nombre = re.sub(r"_([A-Za-z0-9])_(-?\d+\w?)$", r" \1:\2", base[len("site_"):] if
                            base.startswith("site_") else base).replace("_", " ")
        return TITULOS_CARPETA[carpeta].format(nombre)
    for patron, titulo in TITULOS:
        m = re.fullmatch(patron, base)
        if m:
            return titulo.format(*(a_pdb_figura(g) for g in m.groups()))
    return base.replace("_", " ")


def a_pdb_figura(nombre):
    """El nombre de un residuo en el nombre de una figura (rmsd_NDX249: el número del top) con el del PDB del build
    (NDX A:602, utils.a_pdb), como en el resto del report; sin numbering.txt, tal cual"""
    try:
        from utils import a_pdb, numeracion_proyecto
    except ImportError:
        return nombre
    numeracion = numeracion_proyecto()
    return a_pdb(nombre, numeracion) if numeracion else nombre


def figura_png(ruta, pie=None, alt=None, titulo=None):
    """Una imagen estática (PNG) incrustada como miniatura que se amplía, con su pie: lo que enseña (titulo, por
    defecto titulo_figura) y debajo, pequeño, de dónde sale (pie: por defecto su ruta y si tiene el PDF vectorial
    al lado). '' si no se puede leer. El tamaño en la página sale de la cabecera de la PNG: así la miniatura mide lo
    que la imagen, también una ancha (con un max-width en % el navegador la medía a su tamaño natural y la caja
    quedaba más ancha que la figura)"""
    try:
        with open(ruta, "rb") as f:
            crudo = f.read()
    except OSError:
        return ""
    datos = base64.b64encode(crudo).decode("ascii")
    if pie is None:
        pdf = os.path.splitext(ruta)[0] + ".pdf"
        pie = e(ruta) + (" · PDF next to it" if os.path.exists(pdf) else "")
    titulo = titulo or titulo_figura(ruta)
    nombre = alt or f"{titulo} ({ruta})"
    tam = tamano_png(crudo)
    medida = ""
    if tam:
        w, h = tamano_miniatura(*tam)
        medida = f' width="{w}" height="{h}" style="width:{w}px;height:auto;aspect-ratio:{w} / {h}"'
    return (f'<figure class="png"><button type="button" class="miniatura" aria-label="Enlarge {e(nombre)}">'
            f'<img loading="lazy" alt="{e(nombre)}"{medida} src="data:image/png;base64,{datos}"></button>'
            f'<figcaption><span class="titulo-fig">{e(titulo)}<span class="lupa" aria-hidden="true" '
            f'title="Click to enlarge">⤢</span></span><span class="meta-fig">{pie}</span></figcaption></figure>')


def rutas_png(imagenes, que="Job plots for articles"):
    """Las PNG que repiten una gráfica interactiva del report (las de Pockets, Distances, la huella de las
    interacciones), por su ruta y sin incrustarlas (1,6 MB menos en 7BW1 sin tocar un píxel). '' sin
    ninguna"""
    imagenes = [r for r in imagenes if os.path.exists(r)]
    if not imagenes:
        return ""
    pdf = all(os.path.exists(os.path.splitext(r)[0] + ".pdf") for r in imagenes)
    return (f"<p class='nota'>{e(que)}, the same as the interactive charts above (PNG"
            + (", with the PDF next to each" if pdf else "") + "): "
            + ", ".join(f"<code>{e(r)}</code>" for r in imagenes) + "</p>")


def galeria(imagenes, pies=None, titulos=None):
    """Las imágenes en miniatura, en fila si caben (una sola, con el mismo límite). pies: {ruta: pie HTML} (la línea
    de debajo), titulos: {ruta: lo que enseña} (por defecto, titulo_figura)"""
    figuras = [figura_png(r, (pies or {}).get(r), titulo=(titulos or {}).get(r)) for r in imagenes]
    figuras = [f for f in figuras if f]
    return f'<div class="galeria">{"".join(figuras)}</div>' if figuras else ""


# La firma: "makep" escrito a pluma. Cada trazo, por sus puntos (base en y = 50, altura x de 28 a 50, ascendente
# hasta 8, descendente hasta 72), suavizado con Catmull-Rom, inclinado y escrito con una pluma de punta ancha (la
# misma curva repetida a lo largo de la punta: gruesa en los trazos que la cruzan, fina en los que la siguen). Entre
# la m y la a la pluma se levanta: el enlace en diagonal cruzaba el ojo de la a
TRAZOS_FIRMA = [
    [(0, 50), (3, 44), (7, 34), (9.5, 29)],
    [(9.5, 29), (9.5, 40), (9.5, 50)],
    [(9.5, 50), (10, 40), (12.5, 32), (16.5, 29), (20, 31), (21, 38), (21, 50)],
    [(21, 50), (21.5, 40), (24, 32), (28, 29), (31.5, 31), (32.5, 38), (32.5, 46), (34, 49.6), (36.6, 49)],
    [(50.5, 30.5), (46, 28.2), (40.5, 29.8), (37.2, 35.5), (37.2, 43.2), (40, 49.4), (45, 50), (48.8, 45.2), (51, 37),
     (51.8, 29)],
    [(51.8, 29), (51.5, 38), (51.7, 46), (54, 50), (57.5, 48.5)],
    [(57.5, 48.5), (61, 40), (64.5, 28), (67.5, 16), (68.5, 9), (66.5, 6.5), (63.8, 9.5), (62.8, 20), (62.4, 34),
     (62.2, 50)],
    [(62.2, 50), (62.8, 41), (65.5, 33.5), (69.5, 30), (72.3, 31.5), (71.5, 36), (67.5, 39.5), (64.5, 40)],
    [(64.5, 40), (68.5, 41), (70.5, 45.5), (72.5, 49.6), (76, 49.5)],
    [(76, 49.5), (80.5, 46.5), (85.5, 42.5), (88, 37), (86.8, 31.2), (82.6, 30), (78.8, 33.8), (77.8, 41.8),
     (80.4, 48.4), (85.6, 50.2), (90, 47)],
    [(90, 47), (92.5, 40), (95, 31), (96.2, 28.5)],
    [(96.2, 28.5), (95.8, 42), (94.8, 58), (93.6, 72)],
    [(93.6, 72), (94.4, 58), (95.6, 44), (98, 34.5), (102, 29.5), (106.5, 29.6), (108.6, 35), (107.6, 43),
     (103.5, 49), (99, 50.2), (96, 47.5)],
]


def firma_svg(inclinacion=13, punta=3.0, angulo=38, copias=9, grosor=1.0):
    """"makep" a pluma (SVG, color de su CSS: currentColor)"""
    t = math.tan(math.radians(inclinacion))
    d = []
    for trazo in TRAZOS_FIRMA:
        p = [(x + (50 - y) * t + 4, y) for x, y in trazo]
        p = [p[0]] + p + [p[-1]]
        d.append(f"M{p[1][0]:.1f} {p[1][1]:.1f}")
        for i in range(1, len(p) - 2):  # Catmull-Rom: de cada punto al siguiente, una Bezier cúbica
            p0, p1, p2, p3 = p[i - 1], p[i], p[i + 1], p[i + 2]
            d.append(f"C{p1[0] + (p2[0] - p0[0]) / 6:.1f} {p1[1] + (p2[1] - p0[1]) / 6:.1f} "
                     f"{p2[0] - (p3[0] - p1[0]) / 6:.1f} {p2[1] - (p3[1] - p1[1]) / 6:.1f} {p2[0]:.1f} {p2[1]:.1f}")
    dx, dy = math.cos(math.radians(angulo)), -math.sin(math.radians(angulo))
    usos = "".join(f'<use href="#firma-mk" x="{(k / (copias - 1) - .5) * punta * dx:.2f}" '
                   f'y="{(k / (copias - 1) - .5) * punta * dy:.2f}"/>' for k in range(copias))
    return ('<svg viewBox="-2 2 122 74" role="img" aria-label="makep" focusable="false">'
            f'<defs><path id="firma-mk" d="{"".join(d)}"/></defs><g fill="none" stroke="currentColor" '
            f'stroke-width="{grosor}" stroke-linecap="round" stroke-linejoin="round">{usos}</g></svg>')


def cabecera(marca, titulo, datos=(), extra="", lema=None, fecha=None):
    """La cabecera: la firma (makep a pluma y la marca en serif: report, compare), debajo lo que se lee (titulo: '4dst ·
    r1', el proyecto, lo que se compara), una línea con la estructura de partida (lema), sus datos [(etiqueta, valor
    HTML)], lo que se añada y, en segundo plano, la fecha. La carpeta va al pie (documento)"""
    filas = "".join(f"<div><dt>{e(k)}</dt><dd>{v}</dd></div>" for k, v in datos if v not in (None, ""))
    return (f"<header class='cabecera'><p class='firma'>{firma_svg()}{e(marca)}</p>"
            f"<h1>{e(titulo)}</h1>" + (f"<p class='lema'>{lema}</p>" if lema else "")
            + (f"<dl class='datos-cab'>{filas}</dl>" if filas else "") + extra
            + (f"<p class='sello'>Generated {e(fecha)}</p>" if fecha else "") + "</header>")


_CELDA = re.compile(r"(<td\b[^>]*>)(.*?)(</td>)", re.S)
_ENTRE = re.compile(r"(?<=\d) ([±–]) (?=[−+-]?\d)")  # 0.97 ± 0.03, 2.07 – 2.30 (no "A:7 – VAL A:9")
_UNIDAD = re.compile(r"(?<=\d) (%|Å|ns)(?=$|[\s<),.])")


def juntar_numeros(html):
    """En las celdas de las tablas, un valor no se parte de su error, su unidad o el otro extremo del rango ('0.97 ±
    0.03', '100 %', '2.07 – 2.30'): espacios que no se parten. Solo entre dos números (una arista 'VAL A:7 – VAL
    A:9' no es un rango). El CSV no cambia (lee los espacios como espacios)"""
    def celda(m):
        texto = _ENTRE.sub(lambda x: "&nbsp;" + x.group(1) + "&nbsp;", m.group(2))
        texto = _UNIDAD.sub(lambda x: "&nbsp;" + x.group(1), texto)
        return m.group(1) + texto + m.group(3)
    return _CELDA.sub(celda, html)


# los avisos de una sección que su entrada del índice dice (⚠): los párrafos de aviso (p.aviso, p.nota aviso) y lo
# que va marcado con ⚠ (desactualizado, un job que hay que rehacer); no las celdas en aviso de una tabla. Los escriben
# solo aviso y marca_aviso, aquí al lado: quien los escribe y quien los cuenta
# (el índice, el Overview, piezas.Bloque.avisos), en el mismo sitio. unit.py comprueba que nadie más los escribe
_AVISO = re.compile(r"<p class=['\"](?:nota )?aviso['\"]|class=['\"]aviso['\"][^>]*>⚠")


def aviso(html, nota=False):
    """Un párrafo de aviso (html ya escapado): <p class='aviso'>, o 'nota aviso' (con la letra de una nota). Cuenta en
    el índice (el ⚠ de la entrada de su sección) y en el Overview"""
    return f"<p class='{'nota ' if nota else ''}aviso'>{html}</p>"


def marca_aviso(html="", titulo=None):
    """Un aviso dentro de una línea, con su ⚠ delante de html (ya escapado): un análisis desactualizado, un job que
    hay que rehacer. titulo: lo que dice al pasar el ratón. Cuenta como un párrafo de aviso"""
    return '<span class="aviso"' + (f' title="{e(titulo)}"' if titulo else "") + f">⚠{html}</span>"


def avisos_seccion(h):
    """Cuántos avisos tiene el HTML de una sección (los que su entrada del índice marca con ⚠)"""
    return len(_AVISO.findall(h))


def _entrada(i, t, n):
    """Una entrada del índice: el enlace a su capítulo y, con avisos, su ⚠ (oído como "(2 warnings)")"""
    if not n:
        return f"<li><a href='#s-{e(i)}'>{e(t)}</a></li>"
    return (f"<li><a href='#s-{e(i)}'>{e(t)}<span class='marca' aria-hidden='true'>⚠</span>"
            f"<span class='oculto'> ({n} warning{'s' if n != 1 else ''})</span></a></li>")


def documento(titulo, cabecera_html, secciones, css="", js="", pie="", ruta=None, identidad=None, libreria="",
              adjuntos=""):
    """El HTML entero: la cabecera, el índice hecho de las secciones que hay y el contenido. secciones: [(ident,
    etiqueta del índice, grupo, HTML)] en el orden de la página; las vacías no salen (ni su entrada). El grupo es
    la familia ('' sin) o (familia, subfamilia): la comparación de la portada, "Replica comparison" y debajo
    "Structure and motion"... Cada sección es un capítulo (JS: se lee uno cada vez) que empieza por su familia (en
    el índice y encima del título, si hay más de una y más de cuatro secciones) y su título (la etiqueta, si el
    HTML no trae el suyo). En el índice, cada familia es un h3 con su lista (la reunión del 20/11/2026). libreria: lo
    de los visores 3D (report.libreria_3d: 3Dmol.js y V3D), una vez y al final, detrás del guion de la página (que
    no espera a sus 500 KB): los visores empiezan cuando se ha leído todo el documento. adjuntos: los informes que lleva
    dentro (report.informe_dentro), lo último"""
    secciones = [(i, t, (g or "", "") if isinstance(g or "", str) else (g[0] or "", g[1] or ""), h)
                 for i, t, g, h in secciones if h]
    familias = list(dict.fromkeys(f for _, _, (f, _), _ in secciones))
    con_grupos = len(familias) > 1 and len(secciones) > 4
    indice, opciones, cuerpo = [], [], []
    for n, f in enumerate(familias, 1):
        rotulo = con_grupos and f
        if rotulo:
            indice.append(f"<h3 class='grupo' id='indice-g{n}'>{e(f)}</h3>")
        tramos = []  # las entradas de cada subfamilia, en el orden de la página
        for i, t, (ff, sub), h in secciones:
            if ff == f:
                if not tramos or tramos[-1][0] != sub:
                    tramos.append((sub, []))
                tramos[-1][1].append((i, t, avisos_seccion(h)))
        for m, (sub, entradas) in enumerate(tramos, 1):
            ref = ""
            if rotulo and sub:
                ref = f"indice-g{n}-{m}"
                indice.append(f"<h4 class='subgrupo' id='{ref}'>{e(sub)}</h4>")
            elif rotulo:
                ref = f"indice-g{n}"
            indice.append((f"<ul aria-labelledby='{ref}'>" if ref else "<ul>")
                          + "".join(_entrada(i, t, k) for i, t, k in entradas) + "</ul>")
            if rotulo:  # en el móvil, un optgroup por familia y subfamilia (no se anidan)
                opciones.append(f"<optgroup label='{e(f + (' · ' + sub if sub else ''))}'>")
            opciones += [f"<option value='s-{e(i)}'>{e(t)}"
                         + (f" ({k} warning{'s' if k != 1 else ''})" if k else "") + "</option>"
                         for i, t, k in entradas]
            if rotulo:
                opciones.append("</optgroup>")
    for i, t, (f, sub), h in secciones:
        familia = (f"<p class='grupo-cab'>{e(f)}</p>" + (f"<p class='grupo-sub'>{e(sub)}</p>" if sub else "")
                   if con_grupos and f else "")
        titulo_cap = "" if "<h2" in h else f"<h2>{e(t)}</h2>"  # un capítulo empieza por su título
        cuerpo.append(f"<section class='bloque' id='s-{e(i)}' aria-label='{e(t)}'>{familia}{titulo_cap}"
                      f"{juntar_numeros(h)}</section>")
    con_indice = len(secciones) > 1
    # identidad: ('report', '4DST · r1'), lo que se lee, arriba del índice y del selector (la cabecera se va al bajar)
    ident = (f"<p class='identidad'><b>makep</b> {e(identidad[0])} · {e(identidad[1])}</p>" if identidad else "")
    nav = (f"<nav class='indice' aria-labelledby='indice-titulo'>{ident}"
           f"<h2 class='oculto' id='indice-titulo'>Contents</h2>{''.join(indice)}</nav>"
           f"<div class='selector'>{ident}<label class='oculto' for='ir'>Go to section</label>"
           f"<select id='ir'>{''.join(opciones)}</select></div>") if con_indice else ""
    return ("<!doctype html><html lang='en'><head><meta charset='utf-8'>"
            "<meta name='viewport' content='width=device-width, initial-scale=1'>"
            f"<title>{e(titulo)}</title><style>{CSS}{css}</style></head>"
            f"<body class='viz-root'><div class='pagina{'' if con_indice else ' sin-indice'}'>{cabecera_html}{nav}"
            f"<main class='contenido'>{''.join(cuerpo)}</main>"
            + (f"<footer class='pie'>{pie}" + (f"<p><span class='rotulo-pie'>Folder</span> <span class='ruta'>"
                                                f"{e(ruta)}</span></p>" if ruta else "") + "</footer>"
               if pie or ruta else "")
            + f"</div><script>{JS}{js}</script>" + (f"<script>{libreria}</script>" if libreria else "")
            + adjuntos + "</body></html>")
