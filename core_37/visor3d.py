# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Lo común de los visores 3D del report (la tarjeta de interacciones, el de los bolsillos y el del
agua): un solo bloque de JavaScript, V3D, que va una vez al final del HTML, detrás de 3Dmol.js (los pone el report:
report.libreria_3d), con el encuadre, la pantalla completa y la descarga de un fichero de texto, y cómo se crea y
cuándo empieza cada visor (V3D.crea, V3D.cuando_se_vea). Cada visor lo usa dentro de su try: sin 3Dmol.js el visor
dice que no hay 3D. Y las ayudas de Python de los visores (la biblioteca, su licencia y si un PDB lleva el
esqueleto). Solo biblioteca estándar (portal, Python 3.7)
"""

import os

# El bloque V3D: un objeto global con lo de abajo. Se puede repetir en un HTML (lo define igual)
COMUN = r"""
var V3D = (function () {
  // Crear un visor (el report de prueba tardaba 3,9 s en abrir, 3,4 de ellos
  // dibujando, y poner los rótulos eran 57 dibujos y 8 s). 3Dmol dibuja entero y en el acto en cada zoom,
  // zoomTo, addLabel, removeLabel, resize y movimiento del ratón (su show): aquí show pide el dibujo al siguiente
  // fotograma (uno por fotograma, el último estado) y no dibuja mientras la caja no se ve (lo hace al volver). Son
  // internos de 3Dmol 2.4.2 (show, setSlabAndFog, scene, camera): sin ellos el visor queda como lo da 3Dmol. El
  // suavizado de bordes (antialias) dobla los píxeles: solo en las pantallas con menos de 2 píxeles por píxel CSS
  // resize sin cambio de tamaño, nada: tema.JS lanza un resize de la ventana en cada cambio de capítulo y 3Dmol
  // redibujaba todos los visores, también el que se acaba de dejar (2 o 3 dibujos al
  // abrir un capítulo con 3D, ahora 1, y 0 al salir y al volver)
  function sin_resize_igual() {
    var GV = $3Dmol.GLViewer && $3Dmol.GLViewer.prototype;
    if (!GV || !GV.resize || GV.resize.__v3d) return;
    var rs = GV.resize;
    GV.resize = function () {
      if (this.renderer && this.renderer.isLost && !this.renderer.isLost() && this.WIDTH > 0
          && this.WIDTH === this.getWidth() && this.HEIGHT === this.getHeight()) return this;
      return rs.apply(this, arguments);
    };
    GV.resize.__v3d = true;
  }
  function crea(caja) {
    sin_resize_igual();
    // el contexto sin MSAA: 3Dmol dibuja en una textura, el MSAA del lienzo no se ve y costaba un 20 % de cada
    // dibujo; el suavizado de 3Dmol (el doble de píxeles por lado y FXAA) va por _antialias de su renderer
    var aa = (window.devicePixelRatio || 1) < 2;
    var visor = $3Dmol.createViewer(caja, {backgroundColor: 'white', antialias: false});
    caja.__visor = visor;  // para las pruebas del navegador
    aviso_lento(caja);
    if (!visor || typeof visor.show !== 'function') return visor;
    var r = visor.renderer;
    if (aa && r && '_antialias' in r && r.setSize) { r._antialias = true; r.setSize(visor.WIDTH, visor.HEIGHT); }
    var show = visor.show, pedido = false, visible = true, sucio = false;
    // un capítulo cerrado deja su caja con su tamaño (visibility: hidden): no se ve, aunque mida
    function oculta() { return getComputedStyle(caja).visibility === 'hidden'; }
    visor.show = function (nolink) {
      if (!visible || oculta()) { sucio = true; return; }
      if (pedido) return;
      pedido = true;
      requestAnimationFrame(function () {
        pedido = false;
        if (visible && !oculta()) show.call(visor, nolink); else sucio = true;
      });
    };
    visor.pinta_ya = function () { show.call(visor); };  // dibujar ya: el PNG, las pruebas
    // las matrices de la cámara al día sin dibujar: modelToScreen las lee, y solo se ponían al día al dibujar (sin
    // esto, encuadra se alejaba 30 veces y "Whole protein" de la tarjeta medía la vista de antes)
    visor.al_dia = function () {
      if (!visor.setSlabAndFog || !visor.scene || !visor.camera) { show.call(visor); return; }
      visor.setSlabAndFog(); visor.scene.updateMatrixWorld();
      var c = visor.camera;
      if (c.parent === undefined) c.updateMatrixWorld();
      c.matrixWorldInverse.getInverse(c.matrixWorld);
    };
    var a_pantalla = visor.modelToScreen;
    visor.modelToScreen = function (x) { visor.al_dia(); return a_pantalla.call(visor, x); };
    if ('IntersectionObserver' in window) new IntersectionObserver(function (es) {
      visible = es[es.length - 1].isIntersecting;
      if (visible && sucio) { sucio = false; visor.show(); }
    }).observe(caja);
    // al abrir su capítulo (tema.JS lanza un resize): el lienzo guarda su imagen, y solo si algo cambió mientras
    // estaba cerrado se dibuja
    window.addEventListener('resize', function () {
      if (sucio && visible && !oculta()) { sucio = false; visor.show(); }
    });
    return visor;
  }
  // Empezar un visor cuando su caja está a menos de 400 px de verse (los de los capítulos cerrados, al abrirlos), no
  // al abrir la página: f, una vez. Al imprimir, todos (todos(): también las pruebas del navegador)
  var pendientes = [];
  function cuando_se_vea(caja, f) {
    var hecho = false, io = null;
    function va() {
      if (hecho) return;
      hecho = true; if (io) io.disconnect();
      var k = pendientes.indexOf(va); if (k >= 0) pendientes.splice(k, 1);
      f();
    }
    if (!caja || !('IntersectionObserver' in window)) { va(); return; }
    pendientes.push(va);
    io = new IntersectionObserver(function (es) {
      if (es.some(function (x) { return x.isIntersecting; })) va(); }, {rootMargin: '400px'});
    io.observe(caja);
  }
  function todos() { pendientes.slice().forEach(function (f) { f(); }); }
  function esperan() { return pendientes.length; }
  window.addEventListener('beforeprint', todos);
  // El encuadre de un visor 3Dmol (el de los bolsillos y el del agua; la tarjeta encuadra el ligando a
  // propósito): zoomTo ajusta al lado más corto sin margen, y en una pantalla de 390 px un nodo quedaba a 3 px
  // del borde, cortado. Aleja la vista hasta que los átomos del modelo queden a un margen del borde: el 8 % del
  // lado más corto, 24 px como poco. modelo: el que se encuadra (sin él, el último: getModel)
  function encuadra(visor, modelo) {
    var m = modelo || visor.getModel(), c = visor.getCanvas(), w = c.clientWidth, h = c.clientHeight;
    var atomos = m ? m.selectedAtoms({}) : [];
    if (!atomos.length || !w || !h) return;
    var margen = Math.max(24, 0.08 * Math.min(w, h));
    for (var k = 0; k < 30; k++) {
      var o = visor.canvasOffset(), peor = Infinity;
      visor.modelToScreen(atomos).forEach(function (q) {
        peor = Math.min(peor, q.x - o.left, o.left + w - q.x, q.y - o.top, o.top + h - q.y);
      });
      if (peor >= margen) return;
      visor.zoom(0.9);
    }
  }
  // El botón de ver un visor 3D en grande (el usuario, 24/11/2026: en la página se ven pequeños), en los del report:
  // pantalla completa con la Fullscreen API o, si el navegador no la da (un iPhone, un iframe sin permiso), la ventana
  // entera; otra vez el botón, o Escape, lo deja como estaba. Los controles del visor (lleva: el umbral de la tarjeta,
  // los rótulos, la barra del nivel de los bolsillos) van con él mientras está en grande, en un panel encima,
  // y vuelven a su sitio al salir. 3Dmol sigue el tamaño de su caja (ResizeObserver): el resize de aquí es para un
  // navegador sin él
  // WebGL por software (sin la aceleración por hardware del navegador: SwiftShader, llvmpipe...), por el nombre del
  // renderizador de un contexto aparte que se suelta después. Una vez por página (el
  // usuario veía girar los visores a saltos con la aceleración apagada en Chrome)
  var por_software = null;
  function software() {
    if (por_software !== null) return por_software;
    por_software = false;
    try {
      var c = document.createElement('canvas'), gl = c.getContext('webgl') || c.getContext('experimental-webgl');
      var ext = gl && gl.getExtension('WEBGL_debug_renderer_info');
      var nombre = ext ? String(gl.getParameter(ext.UNMASKED_RENDERER_WEBGL)) : '';
      por_software = /swiftshader|llvmpipe|softpipe|software rasterizer|basic render driver/i.test(nombre);
      var suelta = gl && gl.getExtension('WEBGL_lose_context');
      if (suelta) suelta.loseContext();
    } catch (err) {}
    return por_software;
  }
  // la píldora "Slow 3D" abajo a la izquierda del lienzo (la barra va arriba a la derecha), un botón que abre por qué
  // y qué hacer (con el dedo y el teclado, no un title). No sale en el PNG (es HTML, no el lienzo)
  function aviso_lento(caja) {
    if (!software() || caja.querySelector('.v3d-lento')) return;
    estilo();
    var b = document.createElement('button'), p = document.createElement('div');
    b.type = 'button'; b.className = 'v3d-lento'; b.setAttribute('aria-expanded', 'false');
    b.textContent = 'Slow 3D: graphics acceleration is off';
    p.className = 'v3d-lento-por'; p.hidden = true;
    p.textContent = 'The browser draws this view without the graphics card (software WebGL), so it turns slowly. '
      + 'In Chrome, turn on "Use graphics acceleration when available" in chrome://settings/system and relaunch it. '
      + 'In Firefox, look for Performance in the settings.';
    b.addEventListener('click', function () {
      p.hidden = !p.hidden; b.setAttribute('aria-expanded', String(!p.hidden));
    });
    caja.appendChild(b); caja.appendChild(p);
  }
  // sin WebGL: un solo texto para todos los visores, con la pista de la aceleración, y detrás lo de cada uno (su .pml)
  var SIN_WEBGL = 'The 3D view needs WebGL. If graphics acceleration is off in the browser, turn it on (in Chrome: '
    + 'chrome://settings/system) and reload.';
  // sin 3Dmol.js (falta core_37/vendor en esta copia de makep) no es cosa del navegador: V3D va también sin él
  var SIN_3DMOL = 'The 3D view needs 3Dmol.js, and this copy of makep does not have it (core_37/vendor).';
  function sin_webgl(caja, salida) {
    caja.textContent = (typeof $3Dmol === 'undefined' ? SIN_3DMOL : SIN_WEBGL) + (salida ? ' ' + salida : '');
    caja.setAttribute('data-v3d', 'none');
  }
  // el ligando (los HETATM), en barras con los carbonos dorados como en la tarjeta de las interacciones
  // (tarjeta_interacciones.SCRIPT): el mismo ligando se ve igual en todos los visores (el del agua y el de los
  // bolsillos lo daban en verde)
  var CPK = {C: '#f2c14e', N: '#3050F8', O: '#E8322D', S: '#c9a500', H: '#ffffff', P: '#FF8000', Cl: '#1FA01F',
             CL: '#1FA01F', Br: '#8b4513', BR: '#8b4513', F: '#1FA01F', I: '#940094'};
  function ligando(radio) { return {stick: {radius: radio || 0.18, colorscheme: {prop: 'elem', map: CPK}}}; }
  function estilo() {
    if (document.getElementById('v3d-estilo')) return;
    var st = document.createElement('style'); st.id = 'v3d-estilo';
    st.textContent = '.v3d-barra{position:absolute;top:6px;right:6px;z-index:6;display:flex;flex-wrap:wrap;gap:4px;'
      + 'justify-content:flex-end;max-width:calc(100% - 12px)}'
      + '.v3d-boton,.v3d-accion{font:12px/1.4 var(--sans,Arial,sans-serif);color:var(--info,#0b5cad);'
      + 'background:var(--fondo,#fff);border:1px solid var(--borde,#d0d7de);border-radius:6px;padding:2px 9px;'
      + 'cursor:pointer}'
      + '.v3d-grande{background:#fff;border:0!important;border-radius:0!important}html.v3d-abierto{overflow:hidden}'
      + '.v3d-ventana{position:fixed!important;inset:0!important;width:auto!important;height:auto!important;'
      + 'max-width:none!important;max-height:none!important;margin:0!important;z-index:1000!important}'
      + '.v3d-panel{position:absolute;top:38px;left:6px;max-width:calc(100% - 12px);max-height:45%;overflow:auto;'
      + 'z-index:6;'
      + 'background:var(--tarjeta,#fff);color:var(--texto,#1a1a1a);border:1px solid var(--borde,#d0d7de);'
      + 'border-radius:6px;padding:2px 10px;font-size:13px}.v3d-panel>*{margin:4px 0}'
      + '.v3d-panel .controles-pk .nota{display:none}'
      + '.v3d-lento{position:absolute;left:6px;bottom:6px;z-index:6;font:12px/1.4 var(--sans,Arial,sans-serif);'
      + 'color:var(--aviso,#8A5A00);background:var(--fondo,#fff);border:1px solid var(--aviso,#8A5A00);'
      + 'border-radius:12px;padding:2px 10px;cursor:pointer}'
      + '.v3d-lento-por{position:absolute;left:6px;bottom:34px;z-index:6;max-width:min(380px,calc(100% - 12px));'
      + 'background:var(--tarjeta,#fff);color:var(--texto,#1a1a1a);border:1px solid var(--borde,#d0d7de);'
      + 'border-radius:6px;padding:6px 10px;font:12.5px/1.45 var(--sans,Arial,sans-serif)}';
    document.head.appendChild(st);
  }
  // la barra de botones de un visor, arriba a la derecha de su caja (va con él a pantalla completa)
  function barra(caja) {
    var b = caja.querySelector(':scope > .v3d-barra');
    if (!b) { estilo(); b = document.createElement('div'); b.className = 'v3d-barra'; caja.appendChild(b); }
    return b;
  }
  function amplia(caja, visor, lleva) {
    estilo();
    var b = document.createElement('button'), panel = null, sitio = [], ventana = false;
    b.type = 'button'; b.className = 'v3d-boton';
    function rotula(grande) {
      b.textContent = grande ? 'Exit full screen' : 'Full screen';
      b.title = grande ? 'Back to its size in the page (Esc)' : 'See the 3D view full screen';
      b.setAttribute('aria-pressed', grande ? 'true' : 'false');
    }
    function ajusta() { visor.resize(); visor.render(); }
    function pon(grande) {
      if (grande === caja.classList.contains('v3d-grande')) return;
      caja.classList.toggle('v3d-grande', grande);
      var cosas = (lleva || []).filter(function (x) { return x; });
      if (grande && cosas.length) {
        panel = document.createElement('div'); panel.className = 'v3d-panel';
        sitio = cosas.map(function (x) { return [x, x.parentNode, x.nextSibling]; });
        cosas.forEach(function (x) { panel.appendChild(x); });
        caja.appendChild(panel);
      } else if (!grande && panel) {
        sitio.slice().reverse().forEach(function (s) {
          s[1].insertBefore(s[0], s[2] && s[2].parentNode === s[1] ? s[2] : null); });
        caja.removeChild(panel); panel = null; sitio = [];
      }
      rotula(grande);
      requestAnimationFrame(ajusta); setTimeout(ajusta, 250);
    }
    function enVentana(si) {
      ventana = si; caja.classList.toggle('v3d-ventana', si);
      document.documentElement.classList.toggle('v3d-abierto', si); pon(si);
    }
    function completa() { return (document.fullscreenElement || document.webkitFullscreenElement) === caja; }
    ['fullscreenchange', 'webkitfullscreenchange'].forEach(function (n) {
      document.addEventListener(n, function () { if (!ventana) pon(completa()); });
    });
    document.addEventListener('keydown', function (ev) { if (ventana && ev.key === 'Escape') enVentana(false); });
    b.onclick = function () {
      if (ventana) { enVentana(false); return; }
      if (completa()) { (document.exitFullscreen || document.webkitExitFullscreen).call(document); return; }
      var pide = caja.requestFullscreen || caja.webkitRequestFullscreen, p = null;
      if (!pide) { enVentana(true); return; }
      try { p = pide.call(caja); } catch (err) { enVentana(true); return; }
      if (p && p.catch) p.catch(function () { enVentana(true); });
    };
    rotula(false); barra(caja).appendChild(b);
  }
  // Volver a la vista con que abre (la de ahora: tras el encuadre; sin_vuelta, no: la tarjeta tiene la suya) y
  // guardar lo que se ve como PNG (nombre.png), en su barra delante de Full screen. El PNG dibuja antes (el dibujo va
  // aplazado: sin eso, la imagen de antes)
  function botones(caja, visor, nombre, sin_vuelta) {
    var vista = visor.getView(), b = barra(caja);
    [sin_vuelta ? null : ['Reset view', 'Back to the view it opened with',
                          function () { visor.setView(vista); visor.render(); }],
     ['PNG', 'Save this view as an image (' + nombre + '.png)', function () { png(visor, nombre); }]
    ].filter(Boolean).forEach(function (x) {
      var e = document.createElement('button');
      e.type = 'button'; e.className = 'v3d-accion'; e.textContent = x[0]; e.title = x[1]; e.onclick = x[2];
      b.insertBefore(e, b.querySelector('.v3d-boton'));
    });
  }
  function png(visor, nombre) {
    if (visor.pinta_ya) visor.pinta_ya(); else visor.render();
    var a = document.createElement('a');
    a.href = visor.pngURI(); a.download = nombre + '.png';
    document.body.appendChild(a); a.click(); a.remove();
  }
  // Los mapas (el del agua, el de los bolsillos) van como uint8 en base64, en el orden del .dx (z el que más corre),
  // el del agua y su capa de cavidades además en zlib (visor_agua): bytes64 y infla (zlib, RFC 1950/1951, síncrono:
  // DecompressionStream es asíncrono y falta en Safari anterior a 16.4)
  // el texto de un PDB en zlib y base64 (visor3d.comprimido: los visores del agua y de los bolsillos; en
  // el report del smoke, de 232 a 66 KB)
  function texto64(z) { return new TextDecoder().decode(infla(bytes64(z))); }
  function bytes64(b64) {
    var bin = atob(b64), n = bin.length, v = new Uint8Array(n);
    for (var i = 0; i < n; i++) v[i] = bin.charCodeAt(i);
    return v;
  }
  function infla(s) {
    var p = 2, bb = 0, nb = 0, out = [], fin;
    function bits(n) {
      while (nb < n) { bb |= s[p++] << nb; nb += 8; }
      var v = bb & ((1 << n) - 1); bb >>>= n; nb -= n; return v;
    }
    function arbol(l) {  // longitudes de código -> cuántos códigos por longitud y los símbolos en orden
      var c = new Uint16Array(16), o = new Uint16Array(16), t = new Uint16Array(l.length), i;
      for (i = 0; i < l.length; i++) c[l[i]]++;
      c[0] = 0; for (i = 1; i < 16; i++) o[i] = o[i - 1] + c[i - 1];
      for (i = 0; i < l.length; i++) if (l[i]) t[o[l[i]]++] = i;
      return {c: c, t: t};
    }
    function sim(a) {
      var cod = 0, pri = 0, ind = 0;
      for (var n = 1; n < 16; n++) {
        cod |= bits(1); var k = a.c[n];
        if (cod - k < pri) return a.t[ind + (cod - pri)];
        ind += k; pri += k; pri <<= 1; cod <<= 1;
      }
      throw new Error('inflate');
    }
    var LB = [3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67, 83, 99, 115, 131, 163,
              195, 227, 258],
        LE = [0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0],
        DB = [1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193, 257, 385, 513, 769, 1025, 1537, 2049, 3073,
              4097, 6145, 8193, 12289, 16385, 24577],
        DE = [0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13],
        OR = [16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15];
    do {
      fin = bits(1); var tipo = bits(2), i, la, da;
      if (tipo === 0) {  // sin comprimir
        bb = 0; nb = 0; var n = s[p] | s[p + 1] << 8; p += 4;
        while (n--) out.push(s[p++]);
        continue;
      }
      if (tipo === 1) {  // los códigos fijos
        var l = new Uint8Array(288);
        for (i = 0; i < 288; i++) l[i] = i < 144 ? 8 : i < 256 ? 9 : i < 280 ? 7 : 8;
        la = arbol(l); da = arbol(new Uint8Array(30).fill(5));
      } else {  // los del bloque
        var hl = bits(5) + 257, hd = bits(5) + 1, hc = bits(4) + 4, cl = new Uint8Array(19);
        var ls = new Uint8Array(hl + hd);
        for (i = 0; i < hc; i++) cl[OR[i]] = bits(3);
        var ca = arbol(cl);
        for (i = 0; i < hl + hd;) {
          var x = sim(ca), r = 0, v = 0;
          if (x < 16) { ls[i++] = x; continue; }
          if (x === 16) { v = ls[i - 1]; r = 3 + bits(2); }
          else if (x === 17) r = 3 + bits(3);
          else r = 11 + bits(7);
          while (r--) ls[i++] = v;
        }
        la = arbol(ls.subarray(0, hl)); da = arbol(ls.subarray(hl));
      }
      for (;;) {
        var y = sim(la);
        if (y < 256) { out.push(y); continue; }
        if (y === 256) break;
        y -= 257;
        var len = LB[y] + bits(LE[y]), z = sim(da), dist = DB[z] + bits(DE[z]), q = out.length - dist;
        while (len--) out.push(out[q++]);
      }
    } while (!fin);
    return new Uint8Array(out);
  }
  // El VolumeData de 3Dmol de un mapa (v: sus valores en el orden del .dx; forma, origen, paso: los del mapa) sin
  // escribir y leer el texto de un .dx (1 ms frente a 20 a 30). fino: la rejilla a la mitad del paso, interpolada
  // (trilineal), si no pasa de 4 millones de puntos: addIsosurface de 3Dmol no interpola (marca cada punto dentro o
  // fuera y pone los vértices a mitad de arista), y con 1 Å el pico de un sitio salía como una lasca
  var MAX_FINO = 4e6;
  function volumen(v, forma, origen, paso, fino) {
    var n = forma.slice(), d = paso.slice();
    if (fino && (2 * n[0] - 1) * (2 * n[1] - 1) * (2 * n[2] - 1) <= MAX_FINO) {
      v = doble(v, n); n = n.map(function (x) { return 2 * x - 1; }); d = d.map(function (x) { return x / 2; });
    } else if (!(v instanceof Float32Array)) v = Float32Array.from(v);
    var vd = new $3Dmol.VolumeData('object 1 class gridpositions counts 1 1 1\norigin 0 0 0\ndelta 1 0 0\n'
      + 'delta 0 1 0\ndelta 0 0 1\nobject 3 class array type double rank 0 items 1 data follows\n0', 'dx');
    vd.size = {x: n[0], y: n[1], z: n[2]};
    vd.origin = new $3Dmol.Vector3(origen[0], origen[1], origen[2]);
    vd.unit = new $3Dmol.Vector3(d[0], d[1], d[2]);
    vd.data = v;
    return vd;
  }
  // la rejilla a la mitad del paso: los puntos de antes y la media de cada dos vecinos, eje a eje
  function doble(v, n) {
    var nx = n[0], ny = n[1], nz = n[2], mx = 2 * nx - 1, my = 2 * ny - 1, mz = 2 * nz - 1, p, i, j, k, q;
    var a = new Float32Array(nx * ny * mz), b = new Float32Array(nx * my * mz), c = new Float32Array(mx * my * mz);
    for (p = 0; p < nx * ny; p++) for (k = 0; k < nz; k++) {
      a[p * mz + 2 * k] = v[p * nz + k];
      if (k < nz - 1) a[p * mz + 2 * k + 1] = 0.5 * (v[p * nz + k] + v[p * nz + k + 1]);
    }
    for (i = 0; i < nx; i++) for (j = 0; j < ny; j++) {
      var o = (i * ny + j) * mz, e = (i * my + 2 * j) * mz;
      for (k = 0; k < mz; k++) {
        b[e + k] = a[o + k];
        if (j < ny - 1) b[e + mz + k] = 0.5 * (a[o + k] + a[o + mz + k]);
      }
    }
    var plano = my * mz;
    for (i = 0; i < nx; i++) {
      c.set(b.subarray(i * plano, (i + 1) * plano), 2 * i * plano);
      if (i < nx - 1) for (q = 0; q < plano; q++)
        c[(2 * i + 1) * plano + q] = 0.5 * (b[i * plano + q] + b[(i + 1) * plano + q]);
    }
    return c;
  }
  // un fichero de texto que se descarga (el guion de PyMOL, el CSV de la tarjeta)
  function descarga(nombre, texto) {
    var a = document.createElement('a');
    a.href = URL.createObjectURL(new Blob([texto], {type: 'text/plain'}));
    a.download = nombre; document.body.appendChild(a); a.click(); a.remove();
  }
  return {crea: crea, cuando_se_vea: cuando_se_vea, todos: todos, esperan: esperan, encuadra: encuadra,
          amplia: amplia, botones: botones, descarga: descarga, bytes64: bytes64, infla: infla, texto64: texto64,
          volumen: volumen,
          software: software, sin_webgl: sin_webgl, ligando: ligando};
})();
"""


def comprimido(texto):
    """Un texto (el PDB de un visor) en zlib y base64, el que el visor lee con V3D.texto64: los PDB de los visores del
    agua y de los bolsillos iban en texto dentro del report (232 KB en el del smoke; 66 KB así)."""
    import base64
    import zlib
    return base64.b64encode(zlib.compress(texto.encode("utf-8"), 9)).decode("ascii")


# Las ayudas de Python de los visores 3D (estaban en tarjeta_interacciones, que las reexporta). El visor: 3Dmol.js tal
# cual se publica (core_37/vendor/README.txt: versión, origen y licencia)
VENDOR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "vendor")
FICHERO_3DMOL = "3Dmol-min.js"
LICENCIA_3DMOL = "3Dmol-LICENSE.txt"
VERSION_3DMOL = "2.4.2"
SHA256_3DMOL = "06b6d2fc7d418e8bef62a32cca44373ff21b2b787bd377613dd4039394a4e9ff"


def _leer(ruta):
    try:
        with open(ruta, encoding="utf-8") as f:
            return f.read()
    except OSError:
        return None


ESQUELETO = ("N", "CA", "C", "O")


def con_esqueleto(pdb):
    """Si un PDB (texto) tiene el esqueleto de la proteína (N, C y O además de los CA: 3Dmol dibuja la cinta con sus
    hélices y láminas) o solo sus CA (una traza, con codos, en la que no se reconoce la proteína)"""
    nombres = {l[12:16].strip() for l in pdb.splitlines() if l.startswith("ATOM")}
    return {"N", "C", "O"} <= nombres


def esqueleto_de(pdb, referencia):
    """El PDB del visor (pdb: los CA de la proteína y los HETATM de los ligandos) con el esqueleto de sus residuos
    sacado de referencia (un PDB de la misma estructura: pockets_results/reference.pdb), o None si no se lee o sus CA
    no son los mismos (otra estructura: mejor la traza que una cinta en otro sitio)"""
    lineas = pdb.splitlines()
    ca = {l[17:27]: l[30:54] for l in lineas if l.startswith("ATOM") and l[12:16].strip() == "CA"}
    try:
        with open(referencia, errors="replace") as f:
            ref = [l.rstrip("\n") for l in f if l.startswith(("ATOM", "HETATM"))]
    except OSError:
        return None
    esqueleto = [l for l in ref if l[17:27] in ca and l[12:16].strip() in ESQUELETO]
    ca_ref = {l[17:27]: l[30:54] for l in esqueleto if l[12:16].strip() == "CA"}

    def xyz(t):
        try:
            return [float(t[0:8]), float(t[8:16]), float(t[16:24])]
        except ValueError:
            return None
    if not ca or set(ca_ref) != set(ca) or any(
            xyz(ca[k]) is None or xyz(ca_ref[k]) is None
            or max(abs(a - b) for a, b in zip(xyz(ca[k]), xyz(ca_ref[k]))) > 0.01 for k in ca):
        return None
    hetatm = [l for l in lineas if l.startswith("HETATM")]
    return "\n".join(["ATOM  " + l[6:] for l in esqueleto] + hetatm) + "\nEND\n"


def usa_v3d(html):
    """Si un trozo del informe tiene un visor 3D: su guion usa V3D (report.libreria_3d)"""
    return "V3D." in (html or "")


def libreria():
    """El texto de 3Dmol.js (core_37/vendor), o '' si falta (el report sale sin el visor)"""
    return _leer(os.path.join(VENDOR, FICHERO_3DMOL)) or ""


def aviso_licencia():
    """El aviso de copyright y la licencia de 3Dmol.js (BSD-3-Clause: quien la redistribuye tiene que reproducirlos),
    en un comentario de JavaScript que va delante de la biblioteca en el HTML. El minificado solo remite a un
    fichero de licencia que no viaja con el report. '' si falta el fichero"""
    texto = _leer(os.path.join(VENDOR, LICENCIA_3DMOL))
    if not texto:
        return ""
    texto = texto.replace("*/", "* /").replace("</", "<\\/")
    return f"/*! 3Dmol.js {VERSION_3DMOL} (https://3dmol.csb.pitt.edu), inside this report as published.\n{texto}\n*/\n"
