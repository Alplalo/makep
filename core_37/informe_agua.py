# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
El agua de la proteína en makep report: lo del job hydration (hydration_results/summary.json; el método,
prog_jobs/hidratacion.py y prog_jobs/canales_agua.py). La línea de lo hecho, el visor 3D (la
densidad del agua al nivel de la barra, los sitios por la clase de su residencia, las cavidades con agua y los saltos
del agua entre sitios, cuatro vistas y el guion de PyMOL de lo que se ve; con lo común de visor3d.py), la tabla de los
sitios, la de los canales y la de los saltos. Solo biblioteca estándar (portal, Python 3.7).
"""

import base64
import json
import os
import statistics
import zlib

import tarjeta_interacciones  # el JSON dentro del HTML
import visor3d  # el PDB del visor en zlib (comprimido) y si lleva el esqueleto (la cinta)
from tema import e, aviso as aviso_html
from piezas import tabla
# (tarjeta_interacciones ya pone prog_jobs en el path)
from utils import leer_json
from agua_comun import (texto_residencia, pml_estilo_agua, COLOR_CLASE_AGUA, COLOR_SITIO_SIN_CLASE, COLOR_DENSIDAD_AGUA,
                        COLOR_CAVIDAD_AGUA, COLOR_SALTO_AGUA, RADIO_SITIO_AGUA)
from metodos_proyecto import _opcion, _sobre

RESULTADOS = "hydration_results"
RESUMEN = os.path.join(RESULTADOS, "summary.json")
RED = os.path.join(RESULTADOS, "water_network.json")
# el nivel de la densidad con que abre el visor: 1,3 veces la del agua de referencia (en BPTI, a 1,3 todos los sitios
# tienen su malla, a 1,5 quedan 57 de 60 y a 2, 20). Las paradas de la barra: las que el mapa alcanza (ninguna vacía;
# la superficie de cada una se guarda y volver a ella es un dibujo)
NIVEL_INICIAL = 1.3
PARADAS = (1.1, 1.2, 1.3, 1.4, 1.5, 1.75, 2.0, 2.5, 3.0, 4.0, 5.0)
# al abrir, los primeros sitios transitorios en el orden de la tabla (en BPTI son 54 de 60, en el de prueba los 1527),
# y los saltos de los pares con más y de los que tocan un sitio que no es transitorio
MAX_TRANSITORIOS = 150
MAX_SALTOS_VISTOS = 20
CLASES = ("structural", "stable", "intermediate", "transient")   # las de hidratacion.CLASES, en su orden
MIN_FOSFOROS = 20  # fósforos de lípidos desde los que hay una bicapa (sus dos planos) en reference.pdb


# El visor del agua (makep submit-hydration): lo que hace, en su primer comentario. Con V3D (visor3d.py): empieza
# cuando se ve y dibuja una vez por fotograma
SCRIPT_AGUA = r"""
(function () {
  // El visor del agua: la densidad (malla o superficie) al nivel de la barra, los sitios por la clase de su
  // residencia (con su rótulo al pasar el ratón), las cavidades y los saltos; las vistas; un clic en un sitio marca su
  // fila de la tabla y un clic en una fila lleva a su sitio; el guion de PyMOL de lo que se ve (también sin WebGL)
  var CLASE = ['structural', 'stable', 'intermediate', 'transient'];
  function inicia() {
    var caja = document.getElementById('hy3d'); if (!caja) return;
    var d = JSON.parse(document.getElementById('hy3d-datos').textContent), m = d.mapa, C = d.colores;
    function pdbDe() { return d.pdb || (d.pdb = V3D.texto64(d.pdbz)); }  // en zlib (visor3d.comprimido)
    function $(id) { return document.getElementById(id); }
    var barra = $('hy3d-barra'), texto = $('hy3d-nivel'), elegido = $('hy3d-elegido'), modo = $('hy3d-modo');
    function nivel() { return d.paradas[parseInt(barra.value, 10) - 1]; }
    // el valor de la superficie en el mapa: el nivel por su escala; un mapa de antes (sin escala) lleva a cuántos
    // niveles llega cada punto, y la superficie va entre dos
    function isoval() { return m.escala ? nivel() * m.escala : parseInt(barra.value, 10) - 0.5; }
    function malla() { return !modo || modo.value === 'mesh'; }
    function etiqueta() {
      var x = nivel();
      texto.textContent = 'Level ' + x + ': the ' + (malla() ? 'mesh' : 'surface') + ' wraps the points where the '
        + 'water' + (m.escala ? ' averaged over 1 Å around them' : '') + ' is at least ' + x
        + ' times the reference water.';
      if (elegido) elegido.textContent = x + '×';
    }
    var redibuja = null;
    barra.addEventListener('input', function () { etiqueta(); if (redibuja) redibuja(); });
    if (modo) modo.addEventListener('change', function () { etiqueta(); if (redibuja) redibuja(); });
    etiqueta();
    function indice(n) {
      for (var i = 0; i < d.sitios.length; i++) if (d.sitios[i][6] === n) return i;
      return -1;
    }
    // el guion de PyMOL de lo que se ve, con el nivel de la barra: no lleva otro fichero (el PDB, los sitios, los
    // saltos y los mapas van dentro) ni hace falta WebGL para descargarlo
    var bp = $('hy3d-pml');
    if (bp) bp.onclick = function () { if (typeof V3D !== 'undefined') V3D.descarga('hydration_view.pml', guion()); };
    function guion() {
      var q3 = '"' + '"' + '"', nv = m.escala ? nivel() : parseInt(barra.value, 10) - 0.5;
      var rgb = [1, 3, 5].map(function (k) { return Math.round(parseInt(C.salto.substr(k, 2), 16) / 2.55) / 100; });
      function trozos(t) { return q3 + '\n' + ((t || '').match(/.{1,100}/g) || []).join('\n') + '\n' + q3; }
      function filas(a) { return a.map(function (x) { return '    ' + JSON.stringify(x) + ','; }); }
      var L = ['# makep hydration: the water of the protein in 3D, as in the report (makep report)',
        '# Run: pymol hydration_view.pml   (no other file needed)',
        '# The density: the map of the report (the water averaged over 1 A around each point, on a 1 A grid) in',
        '# times the reference water, as a mesh at ' + nv + ' (the level of the bar when it was saved). The full map',
        '# (0.5 A): hydration_results/water_density.dx (hydration.pml). The protein and its ligands: the first frame.',
        '# The sites and the density: averages over the run.',
        'reinitialize', 'python', 'import base64, math, os, tempfile, zlib', 'from pymol import cmd',
        'from pymol.cgo import CYLINDER', 'PDB = ' + q3 + pdbDe() + q3,
        'MEMBRANE = ' + JSON.stringify(d.membrana || []),
        '# the sites: x, y, z, occupancy, class (0 structural to 3 transient, -1 none), next to the protein (1) or in',
        '# the water around (0), the number of the site, the residence in ps (0: none)', 'SITES = ['
      ].concat(filas(d.sitios.map(function (x) { return x.slice(0, 8); })), [']',
        '# the hops: two sites (their place in SITES) and how many hops of a water between them', 'HOPS = ['
      ], filas(d.saltos || []), [']',
        'SHAPE, ORIGIN, STEP, SCALE = ' + JSON.stringify(m.forma) + ', ' + JSON.stringify(m.origen) + ', '
          + JSON.stringify(m.paso) + ', ' + (m.escala || 1),
        'COLOR = ' + JSON.stringify(rgb), 'DENSITY = ' + trozos(m.z),
        'CHANNELS = ' + trozos(m.capas && m.capas.canales), 'CLASS = ["STR", "STB", "INT", "TRN"]', '',
        'def load_map(name, b64, scale):',
        '    v = zlib.decompress(base64.b64decode(b64))',
        '    v = v if isinstance(v[0], int) else [ord(x) for x in v]  # Python 2 (PyMOL 1)',
        '    dx = ("object 1 class gridpositions counts %d %d %d\\norigin %s %s %s\\n"',
        '          % (tuple(SHAPE) + tuple(ORIGIN))',
        '          + "delta %s 0 0\\ndelta 0 %s 0\\ndelta 0 0 %s\\n" % tuple(STEP)',
        '          + "object 2 class gridconnections counts %d %d %d\\n" % tuple(SHAPE)',
        '          + "object 3 class array type double rank 0 items %d data follows\\n" % len(v)',
        '          + "\\n".join(" ".join("%g" % (x / float(scale)) for x in v[i:i + 3]) for i in range(0, len(v), 3))',
        '          + "\\n")',
        '    try:',
        '        cmd.load_raw(dx, "dx", name, quiet=1)',
        '    except Exception:  # a PyMOL without load_raw for maps: through a temporary file',
        '        f = tempfile.NamedTemporaryFile(mode="w", suffix=".dx", delete=False)',
        '        f.write(dx)', '        f.close()', '        cmd.load(f.name, name, quiet=1)',
        '        os.remove(f.name)',
        '', 'cmd.read_pdbstr(PDB, "prot")', 'lines = []', 'for k, s in enumerate(SITES, 1):',
        '    lines.append("HETATM%5d  O   %3s %s%4d    %8.3f%8.3f%8.3f%6.2f%6.2f           O" % (',
        '        k % 100000, CLASS[s[4]] if 0 <= s[4] < 4 else "HOH", "W" if s[5] else "X", s[6] % 10000, s[0], s[1],',
        '        s[2], min(max(s[3], 0.0), 1.0), math.log10(s[7]) if s[7] > 0 else 0.0))',
        'if lines:', '    cmd.read_pdbstr("\\n".join(lines) + "\\nEND\\n", "sites")',
        'if MEMBRANE:  # the phosphorus atoms of the lipids: the planes of the membrane',
        '    cmd.read_pdbstr("".join("HETATM%5d  P   MEM M%4d    %8.3f%8.3f%8.3f  1.00  0.00           P\\n"',
        '                            % (k % 100000, k % 10000, x, y, z) for k, (x, y, z) in enumerate(MEMBRANE, 1)),',
        '                    "membrane")',
        'load_map("water", DENSITY, SCALE)', 'cmd.map_double("water")',
        'if CHANNELS.strip():', '    load_map("channels", CHANNELS, 1)', '    cmd.map_double("channels")',
        'if HOPS:', '    most = float(max(h[2] for h in HOPS))', '    obj = []', '    for i, j, n in HOPS:',
        '        obj += [CYLINDER] + SITES[i][:3] + SITES[j][:3] + [0.04 + 0.18 * math.sqrt(n / most)] + COLOR * 2',
        '    cmd.load_cgo(obj, "hops")', 'python end', '']);
      return L.join('\n') + d.pml.split('%NIVEL%').join(String(nv));
    }
    // la tabla de los sitios: un clic en una fila lleva a su sitio en el visor (si aún no está, cuando esté)
    var filas = {}, pendiente = null, elige = null;
    Array.prototype.forEach.call(document.querySelectorAll('#hy-sitios tr'), function (f) {
      var n = f.cells.length ? parseInt(f.cells[0].textContent, 10) : NaN;
      if (isNaN(n) || f.querySelector('th')) return;
      filas[n] = f; f.title = 'Click to show this site in the 3D view'; f.style.cursor = 'pointer';
      f.addEventListener('click', function () {
        var i = indice(n); if (i < 0) return;
        caja.scrollIntoView({block: 'nearest'});
        if (elige) elige(i, true); else pendiente = i;
      });
    });
    function tres_d() {
      try {
        if (typeof $3Dmol === 'undefined' || typeof V3D === 'undefined') throw new Error('no 3Dmol');
        var visor = V3D.crea(caja);
        visor.setHoverDuration(120);
        var modelo = visor.addModel(pdbDe(), 'pdb');
        visor.setStyle({model: modelo, hetflag: false}, {cartoon: d.cartoon ? {color: '#cfd5dc', opacity: 0.75}
          : {style: 'trace', color: '#cfd5dc', opacity: 0.75}});
        visor.setStyle({model: modelo, hetflag: true}, V3D.ligando(0.18));
        // la membrana: los fósforos de sus lípidos como puntos tenues (los planos de la bicapa), con su casilla; el
        // encuadre es el de la proteína
        var memb = $('hy3d-membrana'), m_memb = null;
        if (d.membrana && d.membrana.length) {
          m_memb = visor.addModel();
          m_memb.addAtoms(d.membrana.map(function (p, i) {
            return {elem: 'P', atom: 'P', resn: 'MEM', x: p[0], y: p[1], z: p[2], serial: i, hetflag: true,
                    bonds: [], bondOrder: [], properties: {}};
          }));
        }
        function pon_membrana() {
          if (!m_memb) return;
          m_memb.setStyle({}, (!memb || memb.checked) ? {sphere: {radius: 0.35, color: '#D9C7A3'}} : {});
          visor.render();
        }
        if (memb) memb.addEventListener('change', pon_membrana);
        // los mapas (zlib), en la rejilla de 0,5 Å interpolada (V3D.volumen): sin ella, un pico era una lasca
        function mapa(b64) { return V3D.volumen(V3D.infla(V3D.bytes64(b64)), m.forma, m.origen, m.paso, true); }
        var vol = mapa(m.z), vol_c = (m.capas && m.capas.canales) ? mapa(m.capas.canales) : null;
        var dens = $('hy3d-densidad'), todos = $('hy3d-todos'), trn = $('hy3d-transitorios');
        var canales = $('hy3d-canales'), saltos = $('hy3d-saltos'), todos_s = $('hy3d-todos-saltos');
        var ver = [true, true, true, true];   // las clases que se ven (la leyenda: un botón por clase)
        var chips = Array.prototype.slice.call(document.querySelectorAll('#hy3d-leyenda [data-clase]'));
        var vistas = Array.prototype.slice.call(document.querySelectorAll('#hy3d-controles [data-vista]'));
        function color(x) { return x[4] >= 0 ? C.clases[x[4]] : C.sin; }
        function radio(x) { return d.radio[0] + d.radio[1] * x[3]; }
        function rotulo_de(x) {
          return 'Site ' + x[6] + ' · ' + (x[4] >= 0 ? CLASE[x[4]] : 'no residence') + ' · a water '
            + Math.round(100 * x[3]) + ' % of the time' + (x[8] ? ' · ' + x[8] : '') + (x[9] ? ' · ' + x[9] : '');
        }
        // los sitios: un modelo de pseudoátomos, uno por sitio con su radio y su color en su estilo (1000 sitios en
        // 4 ms y una llamada de dibujo, frente a 540 ms y 1000 llamadas con una esfera cada uno)
        var m_sitios = null, visibles = {}, rotulo = null, marca = null;
        function pon_sitios() {
          if (m_sitios) visor.removeModel(m_sitios);
          if (rotulo) { visor.removeLabel(rotulo); rotulo = null; }
          var atomos = [], n_trn = 0;
          visibles = {};
          d.sitios.forEach(function (x, i) {
            if (!x[5] && !(todos && todos.checked)) return;
            if (x[4] >= 0 && !ver[x[4]]) return;
            if (x[4] === 3 && !(trn && trn.checked) && ++n_trn > d.max_trn) return;
            visibles[i] = true;
            atomos.push({elem: 'O', atom: 'O', resn: 'HOH', resi: x[6], x: x[0], y: x[1], z: x[2], serial: i,
                         hetflag: true, bonds: [], bondOrder: [], properties: {}});
          });
          m_sitios = visor.addModel();
          m_sitios.addAtoms(atomos);
          m_sitios.setStyle({}, {sphere: {}});
          m_sitios.selectedAtoms({}).forEach(function (a) {
            var x = d.sitios[a.serial];
            a.style = {sphere: {radius: radio(x), color: color(x)}};
          });
          m_sitios.setHoverable({}, true, function (a) {
            if (rotulo) visor.removeLabel(rotulo);
            rotulo = visor.addLabel(rotulo_de(d.sitios[a.serial]), {position: {x: a.x, y: a.y, z: a.z}, fontSize: 12,
              fontColor: '#1f2328', backgroundColor: 'white', backgroundOpacity: 0.92, borderColor: '#8c959f',
              borderThickness: 1, inFront: true, alignment: 'bottomLeft'});
          }, function () { if (rotulo) { visor.removeLabel(rotulo); rotulo = null; } });
          m_sitios.setClickable({}, true, function (a) { elige(a.serial, false); });
          caja.setAttribute('data-sitios', atomos.length);
          pon_saltos();
        }
        // los saltos, en una sola forma (un cilindro por par: 40 ms frente a 200), entre los sitios que se ven: los
        // d.max_saltos pares con más y los que tocan un sitio que no es transitorio (todos, con su casilla); el
        // grosor por la raíz de sus saltos (de 1 a miles)
        var f_saltos = null;
        function pon_saltos() {
          if (f_saltos) { visor.removeShape(f_saltos); f_saltos = null; }
          var n = 0;
          if (saltos && saltos.checked && d.saltos.length) {
            var mayor = 1;
            d.saltos.forEach(function (s) { mayor = Math.max(mayor, s[2]); });
            f_saltos = visor.addShape({color: C.salto});
            d.saltos.forEach(function (s, r) {
              if (!visibles[s[0]] || !visibles[s[1]]) return;
              var a = d.sitios[s[0]], b = d.sitios[s[1]];
              var fuerte = r < d.max_saltos || (a[4] >= 0 && a[4] < 3) || (b[4] >= 0 && b[4] < 3);
              if (!fuerte && !(todos_s && todos_s.checked)) return;
              f_saltos.addCylinder({start: {x: a[0], y: a[1], z: a[2]}, end: {x: b[0], y: b[1], z: b[2]},
                                    radius: 0.04 + 0.18 * Math.sqrt(s[2] / mayor), color: C.salto, fromCap: 1,
                                    toCap: 1});
              n++;
            });
          }
          caja.setAttribute('data-saltos', n);
          var ley = $('hy3d-ley-saltos'); if (ley) ley.hidden = !n;
          visor.render();
        }
        // las cavidades con agua (la capa del mapa) y su rótulo
        var forma_c = null, rotulos_c = [];
        function pon_canales() {
          if (forma_c) { visor.removeShape(forma_c); forma_c = null; }
          rotulos_c.forEach(function (l) { visor.removeLabel(l); }); rotulos_c = [];
          if (vol_c && canales && canales.checked) {
            forma_c = visor.addIsosurface(vol_c, {isoval: 0.5, color: C.cavidad, opacity: 0.5, smoothness: 2});
            // los rótulos, cortos (su fila de la tabla) y solo en la vista Cavities: en 7BW1 eran 27 rótulos
            // largos unos encima de otros y tapaban la proteína
            if (vista_actual === 'cavidades') d.cavidades.forEach(function (c) {
              rotulos_c.push(visor.addLabel(c.n || c.t, {position: {x: c.c[0], y: c.c[1], z: c.c[2]}, fontSize: 11,
                fontColor: '#1f2328', backgroundColor: 'white', backgroundOpacity: 0.8, inFront: true}, null, true));
            });
          }
          var ley = $('hy3d-ley-canales'); if (ley) ley.hidden = !forma_c;
          caja.setAttribute('data-canales', forma_c ? 1 : 0);
          visor.render();
        }
        // la densidad: la superficie de cada nivel y modo se guarda (las 6 últimas) y volver a ella es un dibujo
        var hechas = {}, orden = [], puesta = null;
        function dibuja() {
          if (puesta) { puesta.updateStyle({hidden: true}); puesta = null; }
          if (!dens || dens.checked) {
            var clave = barra.value + (malla() ? 'm' : 's');
            if (!hechas[clave]) {
              hechas[clave] = visor.addIsosurface(vol, malla()
                ? {isoval: isoval(), color: C.densidad, wireframe: true, smoothness: 2}
                : {isoval: isoval(), color: C.densidad, opacity: 0.55, smoothness: 2});
              orden.push(clave);
              if (orden.length > 6) {
                var vieja = orden.shift(); visor.removeShape(hechas[vieja]); delete hechas[vieja];
              }
            } else hechas[clave].updateStyle({hidden: false});
            puesta = hechas[clave];
          }
          caja.setAttribute('data-nivel', barra.value);
          var ley = $('hy3d-ley-densidad'); if (ley) ley.hidden = !puesta;
          visor.render();
        }
        var pedido = false;  // la barra, a un dibujo por fotograma
        redibuja = function () {
          if (pedido) return;
          pedido = true; requestAnimationFrame(function () { pedido = false; dibuja(); });
        };
        // las vistas: [densidad, las clases que se ven, cavidades, saltos]. Tocar una capa a mano no deja ninguna
        var VISTAS = {overview: [1, [1, 1, 1, 1], 0, 0], largos: [1, [1, 1, 0, 0], 0, 0],
                      cavidades: [0, [1, 1, 1, 1], 1, 0], caminos: [0, [1, 1, 1, 1], 0, 1]};
        var vista_actual = 'overview';
        function pinta_chips() {
          chips.forEach(function (c) { c.setAttribute('aria-pressed', ver[+c.dataset.clase] ? 'true' : 'false'); });
        }
        function sin_vista() {
          vista_actual = null; vistas.forEach(function (b) { b.setAttribute('aria-pressed', 'false'); }); }
        function vista(nombre) {
          var v = VISTAS[nombre];
          vista_actual = nombre;
          if (dens) dens.checked = !!v[0];
          ver = v[1].map(Boolean); pinta_chips();
          if (canales) canales.checked = !!v[2];
          if (saltos) saltos.checked = !!v[3];
          vistas.forEach(function (b) {
            b.setAttribute('aria-pressed', b.dataset.vista === nombre ? 'true' : 'false'); });
          pon_sitios(); dibuja(); pon_canales();
          caja.setAttribute('data-vista', nombre);
        }
        vistas.forEach(function (b) { b.onclick = function () { vista(b.dataset.vista); }; });
        chips.forEach(function (c) {
          c.onclick = function () {
            var k = +c.dataset.clase; ver[k] = !ver[k]; pinta_chips(); sin_vista(); pon_sitios(); };
        });
        [todos, trn].forEach(function (c) { if (c) c.addEventListener('change', pon_sitios); });
        if (dens) dens.addEventListener('change', function () { sin_vista(); dibuja(); });
        if (canales) canales.addEventListener('change', function () { sin_vista(); pon_canales(); });
        if (saltos) saltos.addEventListener('change', function () { sin_vista(); pon_saltos(); });
        if (todos_s) todos_s.addEventListener('change', pon_saltos);
        // un sitio elegido (un clic en él o en su fila): se ve (fuera lo que lo escondía), un círculo lo marca, su
        // fila se resalta y el texto de debajo lo dice; desde la tabla, el visor se centra en él
        elige = function (i, desde_tabla) {
          var x = d.sitios[i], fila = filas[x[6]];
          if (!visibles[i]) {
            if (x[4] >= 0) ver[x[4]] = true;
            if (!x[5] && todos) todos.checked = true;
            if (x[4] === 3 && trn) trn.checked = true;
            pinta_chips(); pon_sitios();
          }
          if (marca) visor.removeShape(marca);
          marca = visor.addSphere({center: {x: x[0], y: x[1], z: x[2]}, radius: radio(x) + 0.35, color: '#1f2328',
                                   wireframe: true});
          if (desde_tabla) visor.center({model: m_sitios, serial: i}, 400);
          Object.keys(filas).forEach(function (n) { filas[n].classList.toggle('sel', +n === x[6]); });
          var aviso = $('hy3d-sitio');
          if (aviso) {
            aviso.textContent = 'Site ' + x[6] + ' selected' + (fila ? ': its row is highlighted in the table '
              + 'Hydration sites. ' : ' (the table shows the first sites: hydration_results/summary.json has them '
              + 'all).');
            if (fila && !desde_tabla) {
              var ir = document.createElement('a');
              ir.href = '#hy-sitios'; ir.textContent = 'Go to the row';
              ir.onclick = function (ev) { ev.preventDefault(); fila.scrollIntoView({block: 'center'}); };
              aviso.appendChild(ir);
            }
          }
          visor.render();
        };
        pon_membrana(); dibuja(); pon_canales(); pon_sitios();
        // con membrana, de lado: su normal (z en packmol-memgen) en vertical, la bicapa como dos planos de puntos
        // (desde arriba, sus fósforos parecían sitios sueltos alrededor de la proteína)
        if (m_memb) visor.rotate(90, 'x');
        visor.zoomTo({model: modelo}); visor.render(); V3D.encuadra(visor, modelo); visor.render();
        V3D.amplia(caja, visor, [$('hy3d-controles'), $('hy3d-leyenda'), texto]);
        V3D.botones(caja, visor, 'hydration_3d');
        if (pendiente !== null) elige(pendiente, true);
        caja.setAttribute('data-v3d', 'ready');
      } catch (err) {
        redibuja = null;
        V3D.sin_webgl(caja, 'The button PyMOL script (above) or hydration_results/hydration.pml opens the water '
          + 'in PyMOL.');
      }
    }
    if (typeof V3D !== 'undefined') V3D.cuando_se_vea(caja, tres_d); else tres_d();
  }
  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', inicia); else inicia();
})();
"""


def leer_red(ruta=RED):
    """Los saltos del agua (water_network.json del job) por pares de sitios sin dirección: [{"a", "b" (a < b; 0, el
    agua de alrededor), "ab", "ba" (los saltos de a a b y de b a a), "por_ns"}] de más a menos saltos, o [] sin él
    (resultados de antes de los canales)"""
    red = leer_json(ruta, tipo=dict)
    if red is None:
        return []
    pares = {}
    for x in red.get("aristas") or []:
        a, b = sorted((int(x["de"]), int(x["a"])))
        p = pares.setdefault((a, b), {"a": a, "b": b, "ab": 0, "ba": 0, "por_ns": 0.0})
        p["ab" if int(x["de"]) == a else "ba"] += int(x["saltos"])
        p["por_ns"] += float(x.get("por_ns") or 0)
    return sorted(pares.values(), key=lambda p: (-(p["ab"] + p["ba"]), p["a"], p["b"]))


def pdb_visor(lineas):
    """(PDB, membrana) del visor del agua de las líneas de reference.pdb (el primer frame, sin agua ni iones): la
    proteína y los ligandos sin hidrógenos, los ligandos como HETATM (cpptraj escribe todo como ATOM y el visor los
    pintaba en cinta: no se veían), y de los lípidos solo sus fósforos ([[x, y, z]]: los planos de la membrana). Con los
    lípidos enteros, en 7BW1 eran 7800 de sus 9831 átomos (810 KB del visor) y el visor encuadraba la membrana, no la
    proteína"""
    from modulos.config import MEMBRANE_RESIDUES, AMINO_ACIDS
    lipidos, proteina = set(MEMBRANE_RESIDUES), set(AMINO_ACIDS)
    pdb, membrana = [], []
    for l in lineas:
        if not l.startswith(("ATOM", "HETATM", "TER")):
            continue
        resn, elemento = l[17:21].strip(), (l[76:78].strip() or l[12:16].strip()[:1]).upper()
        if resn in lipidos:
            if elemento == "P" and l.startswith(("ATOM", "HETATM")):
                membrana.append([round(float(l[30:38]), 2), round(float(l[38:46]), 2), round(float(l[46:54]), 2)])
            continue
        if elemento.startswith("H") and not l.startswith("TER"):
            continue
        if l.startswith("ATOM") and resn not in proteina:
            l = "HETATM" + l[6:]
        pdb.append(l)
    return "".join(pdb), membrana


def fosforos(ruta=os.path.join(RESULTADOS, "reference.pdb")):
    """Los fósforos de los lípidos de reference.pdb ([[x, y, z]], los de pdb_visor), [] sin él o sin membrana"""
    try:
        with open(ruta) as f:
            return pdb_visor(f)[1]
    except OSError:
        return []


def atrapados(datos):
    """Los sitios que guardan sus aguas sin ser estructurales: como mucho
    aguas_estructural aguas distintas en umbrales_ps["estructural"] o más de tiempo ocupado (los números de la clase
    structural), con una residencia más corta porque el agua que sale un frame de la esfera de su sitio cuenta como
    salida. En 7BW1 el sitio 1 (una sola agua en 500 ns) salía "stable" y el 5 y el 7 (las mismas dos) "intermediate".
    Una marca en la tabla: la clase no cambia (su regla la decide el usuario). [ids de los sitios]"""
    res = datos.get("residencia") or {}
    umbral = (res.get("umbrales_ps") or {}).get("estructural")
    maximo, duracion = res.get("aguas_estructural"), res.get("duracion_ps")
    if not umbral or maximo is None or not duracion:
        return []
    salida = []
    for x in datos.get("sitios") or []:
        r = x.get("residencia") or {}
        if (r.get("clase") not in (None, "structural") and r.get("aguas_distintas") is not None
                and r["aguas_distintas"] <= maximo and x.get("ocupacion", 0) * duracion >= umbral):
            salida.append(x["id"])
    return salida


def texto_atrapados(datos, ids):
    """La frase de los sitios atrapados ('' sin ellos)"""
    if not ids:
        return ""
    res = datos.get("residencia") or {}
    tiempo = texto_residencia({"tau_ps": (res.get("umbrales_ps") or {}).get("estructural", 10000)})
    n = len(ids)
    return (f"{n} site{'s' if n != 1 else ''} ({_lista_sitios(ids)}) kept at most {res.get('aguas_estructural', 3)} "
            f"different waters over {tiempo} or more occupied without being structural: the same waters stay there. "
            f"{'Their' if n != 1 else 'Its'} residence is shorter because a water that steps out of the "
            f"{res.get('radio', 2):g} Å around the centre of the site, even for one frame, counts as leaving. Marked "
            "trapped in the table.")


def tramo_seco(datos, membrana):
    """El tramo más largo de la normal de la membrana (z, en el primer frame) sin sitios de hidratación entre los
    planos de sus fósforos (membrana: [[x, y, z]] de pdb_visor): {"grosor", "tramo", "desde", "hasta"} en Å, desde y
    hasta medidos desde el plano de abajo. None sin bicapa (menos de MIN_FOSFOROS fósforos). En 7BW1 el agua llega a
    los dos extremos de la proteína y no a su centro"""
    if len(membrana) < MIN_FOSFOROS:
        return None
    zs = [p[2] for p in membrana]
    centro = statistics.mean(zs)
    abajo, arriba = statistics.median([z for z in zs if z <= centro]), statistics.median([z for z in zs if z > centro])
    dentro = sorted(x["centro"][2] for x in datos.get("sitios") or [] if abajo < x["centro"][2] < arriba)
    puntos = [abajo] + dentro + [arriba]
    a, b = max(zip(puntos, puntos[1:]), key=lambda p: p[1] - p[0])
    return {"grosor": arriba - abajo, "tramo": b - a, "desde": a - abajo, "hasta": b - abajo}


def texto_tramo_seco(t):
    """La frase del tramo seco de la bicapa ('' sin bicapa)"""
    if not t:
        return ""
    return (f"Inside the bilayer (its two planes of P {t['grosor']:.1f} Å apart in the first frame), the longest "
            f"stretch along its normal without a hydration site is {t['tramo']:.1f} Å, from {t['desde']:.1f} to "
            f"{t['hasta']:.1f} Å above the lower plane.")


def _estancia(r):
    """Lo que dura el agua de un sitio para su rótulo en el visor: "same water for 456 ps", "... more than 200 ns"
    (una cota), o '' sin residencia"""
    t = texto_residencia(r)
    if t == "-":
        return ""
    return "same water for " + t.replace("> ", "more than ").replace("< ", "less than ")


def _z(b64):
    """Un mapa uint8 en base64 recomprimido con zlib (el visor lo infla: V3D.infla): BPTI, de 365 a 38 KB"""
    return base64.b64encode(zlib.compress(base64.b64decode(b64), 9)).decode("ascii")


def visor_agua(datos, max_sitios=1000, max_saltos=300):
    """El agua en 3D ('' sin hydration_results/water_map.json o sin reference.pdb): la densidad al nivel de la barra
    (malla o superficie), los sitios por la clase de su residencia (su rótulo al pasar el ratón, un clic marca su fila
    de la tabla), las cavidades con su rótulo y, con su casilla, los saltos del agua entre sitios (de los `max_saltos`
    pares con más); cuatro vistas y el guion de PyMOL de lo que se ve (agua_comun.pml_estilo_agua, el de hydration.pml).
    3Dmol.js lo pone el report una vez al final (report.libreria_3d)"""
    try:
        with open(os.path.join(RESULTADOS, "water_map.json")) as f:
            mapa = json.load(f)
        with open(os.path.join(RESULTADOS, "reference.pdb")) as f:
            pdb, membrana = pdb_visor(f)
    except (OSError, ValueError):
        return ""
    if not all(mapa.get(k) for k in ("origen", "paso", "forma", "valores", "niveles")):
        return ""
    escala = mapa.get("escala") or 0
    if escala:  # las paradas que el mapa alcanza: algún punto por encima
        tope = max(bytearray(base64.b64decode(mapa["valores"])) or [0]) / escala
        paradas = [x for x in PARADAS if x < tope] or [PARADAS[0]]
    else:  # un mapa de antes: a cuántos de sus niveles llega cada punto
        paradas = [float(x) for x in mapa["niveles"]]
    inicial = 1 + min(range(len(paradas)), key=lambda k: abs(paradas[k] - NIVEL_INICIAL))
    m = {"origen": mapa["origen"], "paso": mapa["paso"], "forma": mapa["forma"], "escala": escala,
         "z": _z(mapa["valores"])}
    capas = {k: _z(v) for k, v in (mapa.get("capas") or {}).items() if v}
    if capas:
        m["capas"] = capas
    clase_k = {c: k for k, c in enumerate(CLASES)}
    # cada sitio: x, y, z, ocupación, clase (0 a 3, -1 sin residencia), junto a la proteína, su número, τ en ps (0 sin
    # ella) y, para su rótulo, lo que dura su agua y los residuos de alrededor
    sitios = []
    for k, x in enumerate((datos.get("sitios") or [])[:max_sitios], 1):
        r = x.get("residencia") or {}
        sitios.append([round(float(v), 2) for v in x["centro"]]
                      + [round(float(x["ocupacion"]), 3), clase_k.get(r.get("clase"), -1),
                         1 if x.get("residuos") else 0, int(x.get("id", k)), round(float(r.get("tau_ps") or 0), 1),
                         _estancia(r), _lista_residuos(x.get("residuos"), 3) if x.get("residuos") else ""])
    cuenta = [sum(1 for x in sitios if x[4] == k) for k in range(len(CLASES))]
    sin_clase = sum(1 for x in sitios if x[4] < 0)
    otros = sum(1 for x in sitios if not x[5])
    # el sitio k (su número) es sitios[k - 1]: summary.json los tiene en su orden
    saltos = [[p["a"] - 1, p["b"] - 1, p["ab"] + p["ba"]] for p in leer_red()
              if p["a"] and p["b"] <= len(sitios)][:max_saltos]
    hay_canales = bool(capas.get("canales"))
    canales = [c for c in datos.get("canales") or [] if c.get("centro")] if hay_canales else []

    def rotulo(c, sep):
        if c.get("aguas") is None:  # un resultado antiguo
            return f"C{c['id']}{sep}{c['volumen']:g} A3"
        aguas = f"{c['aguas']:g} water" + ("" if c["aguas"] == 1 else "s")
        return f"C{c['id']}{sep}{aguas}{sep}{estado_cavidad(c)}"
    d = {"mapa": m, "pdbz": visor3d.comprimido(pdb), "membrana": membrana, "cartoon": visor3d.con_esqueleto(pdb),
         "paradas": paradas,
         "sitios": sitios, "saltos": saltos, "max_trn": MAX_TRANSITORIOS, "max_saltos": MAX_SALTOS_VISTOS,
         "cavidades": [{"c": c["centro"], "n": f"C{c['id']}", "t": rotulo(c, " · ").replace(" A3", " Å³")}
                       for c in canales],
         "radio": list(RADIO_SITIO_AGUA),
         "colores": {"clases": [COLOR_CLASE_AGUA[c] for c in CLASES], "sin": COLOR_SITIO_SIN_CLASE,
                     "densidad": COLOR_DENSIDAD_AGUA, "cavidad": COLOR_CAVIDAD_AGUA, "salto": COLOR_SALTO_AGUA},
         "pml": pml_estilo_agua("%NIVEL%", cavidades=hay_canales, saltos=bool(saltos),
                                rotulos=[(*c["centro"], rotulo(c, " ")) for c in canales], membrana=bool(membrana))}

    def muestra(fondo, alto=10, ancho=14, borde=""):
        return (f"<i style='background:{fondo};width:{ancho}px;height:{alto}px;border-radius:{alto // 2}px{borde}'>"
                "</i>")
    vistas = [("overview", "Overview", "The density, the sites next to the protein and the cavities")]
    vistas += [("largos", "Long-lived waters", "Only the structural and stable sites, with the density")] \
        if cuenta[0] + cuenta[1] else []
    vistas += [("cavidades", "Cavities", "The cavities with water and the sites, without the density")] \
        if hay_canales else []
    vistas += [("caminos", "Water paths", "The hops of the water between sites, with the cavities")] if saltos else []
    botones = "".join(f"<button type='button' data-vista='{k}' aria-pressed='{'true' if k == 'overview' else 'false'}'"
                      f" title='{e(t)}'>{e(n)}</button>" for k, n, t in vistas)
    n_saltos_vistos = sum(1 for r, s in enumerate(saltos) if r < MAX_SALTOS_VISTOS
                          or any(0 <= sitios[i][4] < 3 for i in s[:2]))
    controles = (
        "<div class='controles-pk' id='hy3d-controles'>"
        f"<span class='hy3d-vistas' role='group' aria-label='Views of the water'>{botones}</span> "
        "<label for='hy3d-barra'>Density level</label> "
        f"<input type='range' id='hy3d-barra' min='1' max='{len(paradas)}' step='1' value='{inicial}'>"
        f"<output id='hy3d-elegido' for='hy3d-barra' class='nivel-pk'>{paradas[inicial - 1]:g}×</output>"
        "<label><input type='checkbox' id='hy3d-densidad' checked> the density as a</label> "
        "<select id='hy3d-modo' aria-label='The density as a mesh or as a surface'><option value='mesh' selected>"
        "mesh</option><option value='surface'>surface</option></select>"
        + (f"<label><input type='checkbox' id='hy3d-todos'> also the {otros} sites of the water around</label>"
           if otros else "")
        + (f"<label><input type='checkbox' id='hy3d-transitorios'> all the {cuenta[3]} transient sites (at first, "
           f"the {MAX_TRANSITORIOS} first of the table)</label>" if cuenta[3] > MAX_TRANSITORIOS else "")
        + (f"<label><input type='checkbox' id='hy3d-membrana' checked> the membrane (the phosphorus atoms of its "
           f"{len(membrana)} lipids)</label>" if membrana else "")
        + ("<label><input type='checkbox' id='hy3d-canales'> the cavities with water</label>"
           if hay_canales else "")
        + ("<label><input type='checkbox' id='hy3d-saltos'> the hops of the water between sites</label>" if saltos
           else "")
        + (f"<label><input type='checkbox' id='hy3d-todos-saltos'> all the {len(saltos)} pairs</label>"
           if len(saltos) > n_saltos_vistos else "")
        + "<button type='button' id='hy3d-pml' title='Download a PyMOL script with what the viewer shows, at the "
        "level of the bar (no other file needed)'>PyMOL script</button>"
        "<span class='nota'>The level: the density of the water averaged over 1 Å, relative to the reference water "
        "(1: as much as far from the protein).</span></div>")
    chips = "".join(
        f"<button type='button' data-clase='{k}' aria-pressed='true' title='Show or hide the {c} sites'>"
        f"{muestra(COLOR_CLASE_AGUA[c])}{c.capitalize()} {cuenta[k]}</button>"
        for k, c in enumerate(CLASES) if cuenta[k])
    leyenda = ("<div class='leyenda' id='hy3d-leyenda'>" + chips
               + (f"<span>{muestra(COLOR_SITIO_SIN_CLASE)}Sites without a residence {sin_clase}</span>"
                  if sin_clase else "")
               + "<span>The size of a sphere: how often there is a water</span>"
               + (f"<span>{muestra('#D9C7A3', 8, 8)}The membrane: the phosphorus atoms of its lipids</span>"
                  if membrana else "")
               + "<span id='hy3d-ley-densidad'>"
               + muestra("transparent", 10, 14, f";border:2px solid {COLOR_DENSIDAD_AGUA}")
               + "Water density at the level of the bar</span>"
               + (f"<span id='hy3d-ley-canales'>{muestra(COLOR_CAVIDAD_AGUA)}Cavities with water (regions of the "
                  "interior)</span>" if hay_canales else "")
               + (f"<span id='hy3d-ley-saltos' hidden>{muestra(COLOR_SALTO_AGUA, 4, 22)}Hops of the same water "
                  "between two sites from one frame to the next (thicker, more hops)</span>" if saltos else "")
               + "</div>")
    estilo = ("<style>#hy3d-controles button,#hy3d-leyenda button{font:12px/1.4 var(--sans,Arial,sans-serif);"
              "color:var(--texto,#1a1a1a);background:var(--fondo,#fff);border:1px solid var(--borde,#d0d7de);"
              "border-radius:6px;padding:2px 9px;margin:2px 4px 2px 0;cursor:pointer}"
              "#hy3d-controles button[aria-pressed=true]{background:var(--info,#0b5cad);color:#fff;"
              "border-color:var(--info,#0b5cad)}#hy3d-leyenda button[aria-pressed=false]{opacity:.45}"
              "#hy3d-leyenda button i{display:inline-block;margin-right:5px;vertical-align:-1px}"
              "#hy-sitios tr.sel td{background:#fff3c4}</style>")
    hay_mas = len(datos.get("sitios") or []) > max_sitios
    return (estilo + "<h3>The water in 3D</h3>" + controles + "<div id='hy3d' class='visor-3d'></div>" + leyenda
            + "<p class='nota' id='hy3d-nivel' aria-live='polite'></p>"
            "<p class='nota' id='hy3d-sitio' aria-live='polite'></p>"
            "<p class='nota'>The density of the water (averaged over 1 Å around each point, on a 1 Å grid drawn "
            "on one of 0.5 Å) at the level of the bar, and the hydration sites as spheres coloured by the class of "
            "their residence, their size their occupancy: at first those next to the protein"
            + (f", with the {MAX_TRANSITORIOS} first transient ones" if cuenta[3] > MAX_TRANSITORIOS else "")
            + (f" (the {max_sitios} first sites of the table)" if hay_mas else "") + "."
            + (" The cavities: the regions of the interior that hold water, with their number, their waters and if "
               "they are open to the water outside." if hay_canales else "")
            + (f" The hops: a line between two sites with a resolved residence for each pair between which a water "
               f"moved from one frame to the next, thicker with more hops (at first, the {MAX_SALTOS_VISTOS} pairs "
               "with the most and those that touch a site that is not transient)." if saltos else "")
            + " The protein (a cartoon) and its ligands (sticks) are those of the first frame, the sites and the "
            "density are averages over the run. Pass the mouse over a site to see what it is, click it to find its "
            "row in the table. Drag to rotate, wheel to zoom.</p>"
            f'<script type="application/json" id="hy3d-datos">{tarjeta_interacciones.json_en_html(d)}</script>'
            f"<script>{SCRIPT_AGUA}</script>")


def seccion(max_filas=15):
    """El agua de la proteína (hydration_results/summary.json de makep submit-hydration): la línea de lo hecho, la de
    la residencia con sus avisos, el visor y la tabla de los primeros sitios ('' sin resultados). 3Dmol.js para el
    visor y la línea de los metadatos (detrás del título) los pone el report"""
    datos = leer_json(RESUMEN, tipo=dict)
    if datos is None:
        return ""
    sitios = datos.get("sitios") or []
    ref = datos.get("referencia") or {}
    capa = ref.get("capa") or [10, 13]
    res = datos.get("residencia") or {}
    # la capa de referencia, lejos también de los ligandos y los lípidos
    otros = [{"ligandos": "ligands", "lipidos": "lipids"}.get(x, x) for x in ref.get("lejos_de") or []]
    lejos = f" and more than {capa[0]:g} Å from the " + " and the ".join(otros) if otros else ""
    partes = ["<h2 id='hydration'>Water</h2>",
              "<p>" + e(f"{len(sitios)} hydration sites (a {datos['parametros']['radio_sitio']:g} Å sphere with a "
                        f"water in at least {100 * datos['parametros']['ocupacion_sitio']:.0f} % of the frames, "
                        f"{datos['parametros']['separacion']:g} Å apart) in the water within {datos['region']:g} Å of "
                        f"the protein, over {datos.get('frames_con_agua', 0)} frames "
                        f"{datos.get('dt_ps', 0):g} ps apart. Reference water: {ref.get('densidad', 0):.4f} per Å³ "
                        + (f"(measured {capa[0]:g}-{capa[1]:g} Å from the protein{lejos})" if ref.get("medida")
                           else f"(that of pure water: too little water {capa[0]:g}-{capa[1]:g} Å from the "
                                f"protein{lejos} inside the periodic cell, {ref.get('oxigenos', 0)} oxygens)"))
              + ".</p>"]
    if res.get("clases"):
        partes.append("<p>" + e(
            f"Residence of the water: the same water within {res['radio']:g} Å of the centre of a site in consecutive "
            f"frames (τ = −Δt / ln p, resolved from {texto_residencia({'tau_ps': res['resuelve_ps'][0]})} to the "
            f"{texto_residencia({'tau_ps': res['resuelve_ps'][1]})} analysed): "
            + ", ".join(f"{res['clases'].get(c, 0)} {c}" for c in CLASES) + " sites") + ".</p>")
    atrapadas = atrapados(datos)
    if atrapadas:
        partes.append(f"<p>{e(texto_atrapados(datos, atrapadas))}</p>")
    seco = texto_tramo_seco(tramo_seco(datos, fosforos()))
    if seco:
        partes.append(f"<p>{e(seco)}</p>")
    for aviso in res.get("avisos") or []:
        partes.append(aviso_html(f"{e(aviso[:1].upper() + aviso[1:])}."))
    if datos.get("mapa_trozos") == "rebuilt":  # una completa hecha fuera de makep (agua_md.comprobar_mapa)
        partes.append("<p class='nota'>The full trajectory was not made by makep fulltraj (no .json of it): its frames "
                      "were matched to the chunks of the production in the order fulltraj joins them, and checked on "
                      "a few frames spread over the run (they fit, and it is aligned on the protein).</p>")
    if datos.get("sin_casar"):
        partes.append(aviso_html(f"{e(str(datos['sin_casar']))} frames without water: their chunk does not "
                                 "fit the full trajectory."))
    partes.append(visor_agua(datos))
    filas = []
    for x in sitios[:max_filas]:
        residuos = _lista_residuos(x.get("residuos"))
        r = x.get("residencia") or {}
        filas.append((e(str(x["id"])), e(f"{100 * x['ocupacion']:.0f}"), e(texto_residencia(r)),
                      e((r.get("clase") or "-") + (" · trapped" if x["id"] in atrapadas else "")),
                      e(str(r["aguas_distintas"])) if "aguas_distintas" in r else "-",
                      e(f"{x['b']:.0f}") if x.get("b") is not None else "-", e(f"{x['vecinas']:.1f}"),
                      e(f"{x['polares']:.1f}"), e(residuos)))
    if filas:
        u = res.get("umbrales_ps") or {}
        partes.append("<h3>Hydration sites</h3><div id='hy-sitios'>" + tabla(
            ["Site", "Occupancy (%)", "Residence", "Class", "Different waters", "B (Å²)", "Neighbour waters",
             "Polar atoms", "Residues around"], filas, numericas=(0, 1, 4, 5, 6, 7))
            + "</div><p class='nota'>" + e(
                f"The first {min(max_filas, len(sitios))} sites of {len(sitios)}: those next to the protein first "
                f"({datos.get('junto_a_la_proteina', '?')}, an atom of it within "
                f"{datos['parametros']['radio_contacto']:g} Å in {100 * datos['parametros']['min_contacto']:.0f} % of "
                "the frames or more), from the longest residence to the shortest and, with the same, by occupancy. "
                "Occupancy: the frames with a water in the sphere of the site. It says how often a water is there, "
                "not how long the same water stays: a site always full can change its water every few ps. "
                + (f"Residence: τ = −Δt / ln p, with p the fraction of the pairs of consecutive frames with the "
                   "site occupied in the first that keep the same water in the second (the water of the site: the "
                   f"nearest to its centre among those within {res.get('radio', 2):g} Å of it and nearer to it than "
                   "to any other site) (Impey 1983). With <, shorter than a third of the time between frames (not "
                   "resolved), with >, "
                   "the same water in all its frames (a lower bound: the time occupied). A short residence grows "
                   "with the time between frames (a water that leaves and comes back between two frames is not "
                   "seen): compare residences only at the same time between frames. Class: transient below "
                   f"{texto_residencia({'tau_ps': u.get('transitoria', 100)})}, intermediate up to "
                   f"{texto_residencia({'tau_ps': u.get('estable', 1000)})}, stable from there, structural if its "
                   f"water never left in {texto_residencia({'tau_ps': u.get('estable', 1000)})} or more occupied, "
                   # R1: sin sitios atrapados, la regla de las pocas aguas es la de la clase (los atrapados son de
                   # resultados hechos sin ella, y entonces la dice "Trapped")
                   + ("" if atrapadas else
                      f"if at most {res.get('aguas_estructural', 3)} different waters sat there over "
                      f"{texto_residencia({'tau_ps': u.get('estructural', 10000)})} or more occupied, ")
                   + f"or with τ of {texto_residencia({'tau_ps': u.get('estructural', 10000)})} or more and at most "
                   f"{res.get('aguas_estructural', 3)} different waters. Different waters: how many sat there. "
                   + (f"Trapped: at most {res.get('aguas_estructural', 3)} different waters over "
                      f"{texto_residencia({'tau_ps': u.get('estructural', 10000)})} or more occupied, without being "
                      "structural (see above). " if atrapadas else "")
                   if res else "")
                # el B sale de las aguas de la esfera del sitio: en 1 Å no pasa de unos 17 Å² (crece con su radio²)
                + f"B: from the spread of its waters within {datos['parametros'].get('radio_sitio', 1):g} Å of its "
                "centre (8π²/3 · RMSF², as the B factor of a crystal water, but cut by that sphere: it stays below "
                f"about {17 * datos['parametros'].get('radio_sitio', 1) ** 2:.0f} Å²). Neighbour waters: the other "
                "waters within "
                f"{datos['parametros']['radio_vecinas']:g} Å of it per frame (few: buried). Polar atoms: the N and O "
                f"of the protein and the ligands within {datos['parametros']['radio_contacto']:g} Å per frame "
                "(possible H bonds). Residues around: those with an atom within that distance in "
                f"{100 * datos['parametros']['min_contacto']:.0f} % of the frames or more. All the sites: "
                "hydration_results/water_sites.pdb (the occupancy in its column, log10 of the residence in ps in "
                "that of the B factor and the class in the residue name) and summary.json, the density: "
                "water_density.dx, hydration.pml opens them in PyMOL") + ".</p>")
    partes.append(seccion_canales(datos, max_filas))
    partes.append(seccion_saltos(datos, max_filas))
    return "".join(partes)


def estado_cavidad(c):
    """Cómo está una cavidad respecto al agua de fuera: "open" (conectada a la densidad de la definición), "narrow"
    (solo a una más baja: tiene cuello, y su agua entra y sale) o "isolated" (sin cuello). Antes "closed" en las dos
    últimas: en 7BW1 una con cuello 0,6 que cambió 564 aguas salía "closed"."""
    if c.get("abierto"):
        return "open"
    return "narrow" if c.get("cuello") is not None else "isolated"


def _contiguas(canales):
    """Los grupos de cavidades que se tocan por una arista o un vértice ("contiguas" de summary.json), cada uno
    ordenado y una vez -> [[id, id, ...]]"""
    grupos = []
    for c in canales:
        g = sorted({c["id"], *(c.get("contiguas") or [])})
        if len(g) > 1 and g not in grupos:
            grupos.append(g)
    return grupos


def _lista_residuos(residuos, maximo=6):
    """Los residuos de alrededor de un sitio o una cavidad para su celda: los primeros `maximo` y "and N more" si hay
    más (en BPTI la tabla cortaba a 6 sin decirlo), o "-" """
    nombres = [r["etiqueta"] for r in residuos or []]
    mas = f" and {len(nombres) - maximo} more" if len(nombres) > maximo else ""
    return (", ".join(nombres[:maximo]) + mas) or "-"


def _lista_sitios(sitios, maximo=6):
    """Los sitios de una cavidad para su celda: los primeros `maximo` y "and N more" si hay más (cortaba a 6 sin
    decirlo), o "-" """
    sitios = [str(s) for s in sitios or []]
    mas = f" and {len(sitios) - maximo} more" if len(sitios) > maximo else ""
    return (", ".join(sitios[:maximo]) + mas) or "-"


def _sitios_texto(pares):
    """[[sitio, veces], ...] de las entradas o salidas de un canal -> "3 (12), 5 (4)" (0: por ninguno)"""
    return ", ".join(f"{z} ({n})" if z else f"none ({n})" for z, n in pares) or "-"


def seccion_canales(datos, max_filas=15):
    """El interior y sus cavidades y canales con agua (la fase 3: summary.json "interior" y "canales"): su línea y la
    tabla ('' en resultados de antes). Con "min_aguas", las regiones del interior por el agua que guardan
    y las secas aparte; antes ("min_canal"), el espacio con agua de un mínimo de Å³"""
    interior = datos.get("interior")
    if not interior:
        return ""
    canales = datos.get("canales") or []
    abiertos = sum(1 for c in canales if c.get("abierto"))
    estrechas = sum(1 for c in canales if estado_cavidad(c) == "narrow")
    d45 = "min_aguas" in interior
    # el agua enterrada: la que la sonda de 3 Å no alcanza aunque no quepa la de 1,4 Å
    enterrada = (f", and {interior['agua_enterrada']:g} Å³ of buried water that the probe of "
                 f"{interior['sonda_grande']:g} Å does not reach, bound closer to the protein than the probe of "
                 f"{interior['sonda']:g} Å fits" if "agua_enterrada" in interior else "")
    linea = (f"Interior of the protein: {interior['volumen']:g} Å³ (a pocket for the engine of pockets, reached by a "
             f"probe of {interior['sonda']:g} Å and not by one of {interior['sonda_grande']:g} Å from outside, in "
             f"{100 * interior['frecuencia']:.0f} % of {interior['frames']} frames or more{enterrada}), "
             f"{interior['con_agua']:g} Å³ of it with water (a density of {interior['g_espacio']:g} or more over "
             "1 Å). ")
    if d45:
        n_secas = interior.get("n_secas", len(interior.get("secas") or []))
        vol_secas = sum(x["volumen"] for x in interior.get("secas") or [])
        linea += ((f"{len(canales)} cavities or channels with water (holding on average {interior['min_aguas']:g} "
                   f"waters or more), {abiertos} of them open to the water outside"
                   + (f" and {estrechas} through a narrow passage" if estrechas else "") + ", "
                   f"{sum(c.get('aguas', 0) for c in canales):.1f} waters in all. ") if canales
                  else f"No cavity or channel holding on average {interior['min_aguas']:g} waters or more. ")
        # las que se tocan por una arista o un vértice de la rejilla (la regla une por caras): pueden ser una
        for grupo in _contiguas(canales):
            linea += (f"Cavities {', '.join(str(k) for k in grupo[:-1])} and {grupo[-1]} touch by an edge or a "
                      f"corner of the grid of {datos.get('rejilla', [0.5])[0]:g} Å: they may be one. ")
        linea += (f"{n_secas} dry ones of {interior.get('min_seca', 10):g} Å³ or more ({vol_secas:g} Å³ in all"
                  + (f", the {len(interior.get('secas') or [])} largest" if n_secas > len(interior.get("secas") or [])
                     else "") + ")." if n_secas else f"No dry cavity of {interior.get('min_seca', 10):g} Å³ or more.")
    else:  # resultados antiguos
        linea += (f"{len(canales)} channels or cavities with water of {interior['min_canal']:g} Å³ or more, {abiertos} "
                  "of them open to the water outside." if canales
                  else f"No channel or cavity with water of {interior['min_canal']:g} Å³ or more.")
    partes = ["<h3>Cavities and channels with water</h3><p>" + e(linea) + "</p>"]
    filas = []
    for c in canales[:max_filas]:
        v = c.get("visitas") or {}
        filas.append((e(str(c["id"])), e(f"{c['volumen']:g}"),
                      e(f"{c['aguas']:g}") if c.get("aguas") is not None else "-",
                      e(estado_cavidad(c)),
                      e(f"{c['cuello']:g}") if c.get("cuello") is not None else "-",
                      e(_lista_sitios(c.get("sitios"))),
                      e(str(v.get("visitas", 0))), e(str(v.get("aguas_distintas", 0))),
                      e(texto_residencia({"tau_ps": v.get("mediana_ps")})),
                      e(texto_residencia({"tau_ps": v.get("max_ps")})),
                      e(f"{v['entradas_por_ns']:g}") if v.get("entradas_por_ns") is not None else "-",
                      e(_sitios_texto(v.get("entradas") or [])), e(_sitios_texto(v.get("salidas") or [])),
                      e(_lista_residuos(c.get("residuos")))))
    if filas:
        que = (f"a connected region of the interior that holds on average {interior['min_aguas']:g} waters or more "
               "(the density of the water integrated over it), its volume that of the region. Waters: how many on "
               "average. " if d45 else "a connected region of the interior with water. ")
        partes.append(tabla(
            ["Cavity", "Volume (Å³)", "Waters", "Water outside", "Neck", "Sites", "Visits", "Different waters",
             "Median stay", "Longest stay", "Visits per ns", "In by the site", "Out by the site", "Residues around"],
            filas, numericas=(0, 1, 2, 4, 6, 7, 10))
            + "<p class='nota'>" + e(
                f"The first {min(max_filas, len(canales))} of {len(canales)}, "
                + ("the most water first" if d45 else "the largest first") + ". A cavity or channel: " + que
                + "Water outside: open, its water connected to the water outside at that density, narrow, connected "
                "only at a lower one (a narrow or seldom wet passage: its waters still come and go), isolated, never. "
                "Neck: the highest density at which it is connected to the water outside (- : isolated). "
                "Sites: the hydration sites inside it. A visit: the frames in a row in which the same water is in "
                "the cavity. Median and longest stay: of the visits that start and end within the run (the others, "
                "cut, count in the visits). In and out by the site: the site in whose zone the water is in the first "
                "and the last frame of its visit (none: in no zone), the most frequent ones with their visits. "
                "Residues around: those with an atom within "
                f"{datos['parametros']['radio_contacto']:g} Å of the cavity in "
                f"{100 * datos['parametros']['min_contacto']:.0f} % of the frames of the interior or more. In 3D: "
                "their checkbox in the viewer above, and hydration_results/water_channels.dx (hydration.pml)")
            + ".</p>")
    return "".join(partes)


def seccion_saltos(datos, max_filas=15):
    """Los saltos del agua entre sitios (water_network.json): su línea y la tabla de los pares con más ('' en
    resultados de antes o sin saltos)"""
    red = datos.get("red")
    pares = leer_red()
    if not red or not pares:
        return ""
    ns = (datos.get("residencia") or {}).get("duracion_ps", 0) / 1000.0

    def nombre(k):
        return "water around" if not k else f"site {k}"
    filas = [(e(nombre(p["a"])), e(nombre(p["b"])), e(str(p["ab"])), e(str(p["ba"])),
              e(f"{(p['ab'] + p['ba']) / ns:.3g}") if ns else "-") for p in pares[:max_filas]]
    return ("<h3>Hops of the water between sites</h3><p>" + e(
        f"{red['entre_sitios']} hops of a water from one site to another in consecutive frames, "
        f"{red['desde_alrededor']} into a site from the water around and {red['hacia_alrededor']} out of one, "
        f"between {len(pares)} pairs.") + "</p>"
        + tabla(["From", "To", "Hops there", "Hops back", "Hops per ns"], filas, numericas=(2, 3, 4))
        + "<p class='nota'>" + e(
            f"The first {min(max_filas, len(pares))} pairs of {len(pares)}, the most hops first. A hop: a water in "
            "the zone of one site in a frame and in that of another in the next (or in none: the water around). Only "
            "the sites with a resolved residence, the others count as the water around. The whole network: "
            "hydration_results/water_network.json") + ".</p>")


def parrafo_metodos(ms, n, cita):
    """Las frases de methods.txt de hydration (metodos_proyecto.texto_analisis las junta en el orden de
    ORDEN_PARRAFOS): ms, sus [(réplica, metadatos)]; n, las réplicas del proyecto; cita(clave), su referencia"""
    frases = []
    # el agua de la proteína (makep submit-hydration): la densidad, los sitios y su residencia (hidratacion.py)
    frases.append("The water within 8 Å of the protein was mapped on a 0.5 Å grid from the chunks of the "
                  "production (each frame fitted to the full trajectory, with every periodic image of each "
                  "water near the protein), its density relative to the water of the same run 10-13 Å from the "
                  "protein and more than 10 Å from any other solute"
                  + (" (that of pure water, 0.0334 per Å³, where there was too little of it)"
                     if False in _opcion(ms, "referencia_medida") else "")
                  + ", and the hydration sites were found as 1 Å spheres with a water in at least 28 % of the "
                  f"frames (twice that of pure water), at least 2 Å apart{cita('young')}"
                  f"{_sobre(ms, n)}.")
    if any(_opcion(ms, "residencia")):
        # p, como la calcula hidratacion.Residencia: de los pares con el sitio ocupado en el primer frame
        frases.append("The residence time of the water in each site was τ = −Δt / ln p, with p the fraction of the "
                      "pairs of consecutive frames with the site occupied in the first that kept the same water "
                      "in the second (the water of a site: the one nearest to its centre among those within 2 Å "
                      f"of it and nearer to it than to any other site){cita('impey')}, and the sites were "
                      "classed as transient (τ below 100 ps or the "
                      "time between frames), intermediate (up to 1 ns), stable (1 ns or more) or structural (the "
                      "same water in at least 1 ns occupied, "
                      # R1 (versión 8 del método): las pocas aguas distintas en 10 ns ocupados
                      + ("at most 3 different waters in 10 ns or more of occupied time, "
                         if all((m.get("metodo") or 1) >= 8 for _, m in ms) else "")
                      + "or τ of 10 ns or more with at most 3 different waters).")
    # la fase 3 (canales_agua.py): el interior, sus cavidades y canales con agua y la red de saltos. "cavidades"
    # ahora (las regiones del interior por el agua que guardan); "canales", la definición de antes (el
    # espacio con agua, de un mínimo de Å³)
    cavidades = [x for x in _opcion(ms, "cavidades") if x]
    canales = [x for x in _opcion(ms, "canales") if x]
    if cavidades or canales:
        # la pared y los filtros del motor de esa corrida (los metadatos de antes no los llevan: los del motor)
        interior = next((x for x in _opcion(ms, "interior") if x), {})
        pared = [{"protein": "the protein", "ligands": "the ligands", "lipids": "the lipids"}.get(x, x)
                 for x in interior.get("pared") or ["the solute"]]
        pared = (", ".join(pared[:-1]) + " and " + pared[-1]) if len(pared) > 1 else pared[0]
        frecuencia = (cavidades or canales)[0][0]
        g_espacio = cavidades[0][2] if cavidades else canales[0][1]

        def veces(x):  # "the reference" con 1 ("1 times the reference" en BPTI)
            return "the reference" if x == 1 else f"{x:g} times the reference"
        texto = (f"The interior of the protein was taken as the pockets of the pocket engine (the points reached "
                 f"by a 1.4 Å probe and not by a 3 Å one from outside, more than {interior.get('recorte', 1.0):g} "
                 f"Å from that solvent, in pieces of at least {interior.get('min_vol_frame', 10.0):g} Å³ per "
                 f"frame, with {pared} as the wall) in at least {100 * frecuencia:.0f} % of up to 100 frames"
                 # el agua enterrada: donde no cabe la sonda de 1,4 Å, el agua dice que hay sitio
                 + (f", together with the points with water (its density averaged over 1 Å at least "
                    f"{veces(g_espacio)}) that the 3 Å probe did not reach, more than "
                    f"{interior.get('recorte', 1.0):g} Å from that solvent (buried waters, bound to the protein "
                    "closer than the 1.4 Å probe fits)" if interior.get("agua_enterrada") else "") + ", ")
        if cavidades:
            _, min_aguas, _ = cavidades[0]
            texto += (f"its cavities and channels as the connected regions of it, with water if they held on "
                      f"average at least {min_aguas:g} waters (the density of the water integrated over them), "
                      f"open if the water in them, at a density averaged over 1 Å of at least "
                      f"{veces(g_espacio)}, stayed connected to the water outside")
        else:
            _, _, minimo = canales[0]
            texto += (f"its channels and cavities with water as the connected regions of it where the density of "
                      f"the water averaged over 1 Å was at least {veces(g_espacio)}, of {minimo:g} Å³ or more, "
                      "open if connected to the water outside")
        frases.append(texto + ", and the network of the water as the hops of the same water between sites in "
                      "consecutive frames.")
    return frases
