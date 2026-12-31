# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Los bolsillos (el job pockets: pockets_results/summary.json, de mdpocket o del motor de makep, motor_bolsillos.py) en
makep report y makep compare. El report: los sitios de --site con su volumen y su
apertura, los bolsillos seguidos (forma, agua, aperturas, pares que se abren juntos), el visor 3D del mapa de frecuencia
con su barra de nivel y las curvas. compare: los bolsillos emparejados entre réplicas por sus residuos, los
descriptores del motor, el parecido de los mapas (Tanimoto) y las curvas de cada sitio, una línea por réplica.

Antes vivía en report.py y compare.py: este módulo, como los demás del registro
(informes.INFORMES), tiene seccion() y tabla_compare(cmp). Solo biblioteca estándar (portal, Python 3.7).
"""

import base64
import glob
import json
import os
import re
import statistics
import zlib

import compare  # leer_resultados y tramos_meta (compare importa este módulo al hacer sus secciones, no al cargarse)
import graficos  # las gráficas SVG (el volumen por frame, las curvas por nivel)
import piezas
import tarjeta_interacciones  # el JSON dentro del HTML
import tema
import visor3d  # el PDB del visor en zlib (comprimido) y si lleva el esqueleto (la cinta)
from graficos import grafico_lineas
from piezas import tabla, plegable, media_error, media_sd, envoltura_tabla
from tema import e
from utils import leer_json, columnas_dat, texto_ns
from metodos_proyecto import _opcion, _sobre

# Bolsillos: el mapa 3D y la curva de volumen por nivel juntos, con el nivel elegido a la vista
ESTILO = """
.controles-pk { display:flex; flex-wrap:wrap; align-items:center; gap:6px 12px; margin:8px 0 12px; }
.controles-pk label { font-weight:600; }
.controles-pk input[type=range] { width:240px; max-width:55%; accent-color:var(--lacre); }
.controles-pk .nota { flex-basis:100%; margin:0; }
.nivel-pk { font:600 15px/1.3 var(--mono); color:var(--lacre); min-width:7.5em; }
.par-pk { display:grid; grid-template-columns:repeat(auto-fit, minmax(300px, 1fr)); gap:16px; align-items:start; }
.par-pk .fig { margin:0; }
.visor-3d { width:100%; height:400px; position:relative; border:1px solid var(--linea); border-radius:8px;
            background:#fff; overflow:hidden; }
.marca-nivel { stroke:var(--lacre); stroke-width:1.5; stroke-dasharray:4 3; }
@media (max-width: 900px) { .visor-3d { height:340px; } }
"""


# El visor 3D de los bolsillos: el mapa de frecuencia (pockets_results/freq_map.json, recortado, con a cuántos niveles
# de la curva llega cada punto) como superficie al nivel de la barra, la proteína (cinta por sus CA) y los ligandos
# del primer frame, y el volumen de cada región seguida a ese nivel (su curva de curves_level.csv). Los niveles son
# los de la curva, con el de --frequency: la superficie del nivel k, a k - 0,5, envuelve los mismos puntos que la
# curva. El texto sigue a la barra también sin WebGL. Una región sin nada a un nivel no lleva su rótulo.
# Sin WebGL o sin 3Dmol, dice dónde está el mapa
SCRIPT = r"""
(function () {
  function inicia() {
    var caja = document.getElementById('pk3d'); if (!caja) return;
    var barra = document.getElementById('pk3d-barra'), texto = document.getElementById('pk3d-nivel');
    var d = JSON.parse(document.getElementById('pk3d-datos').textContent), m = d.mapa;
    function nivel(k) {
      var x = d.niveles[k - 1], c = Math.round(10000 * x) / 100;
      return {f: Math.abs(c - Math.round(c)) < 1e-9 ? x.toFixed(2) : String(Math.round(10000 * x) / 10000), p: c};
    }
    // la curva de volumen por nivel (pk-curva): una línea vertical en el nivel de la barra
    var curva = document.querySelector('#pk-curva svg'), marca = null, dc = null;
    if (curva) {
      dc = JSON.parse(document.querySelector('#pk-curva script.datos').textContent);
      var cursor = curva.querySelector('line.cursor');
      marca = document.createElementNS('http://www.w3.org/2000/svg', 'line');
      marca.setAttribute('class', 'marca-nivel');
      marca.setAttribute('y1', cursor.getAttribute('y1')); marca.setAttribute('y2', cursor.getAttribute('y2'));
      curva.insertBefore(marca, cursor);
    }
    var elegido = document.getElementById('pk3d-elegido'), base = nivel(d.nivel).f;
    function etiqueta() {
      var k = parseInt(barra.value, 10), n = nivel(k);
      var partes = d.regiones.map(function (r) {
        var c = r.v[k - 1];
        return r.r + ': ' + (c ? c[0].toFixed(0) + ' Å³' + (c[1] > 1 ? ' in ' + c[1] + ' parts' : '') : '-');
      });
      texto.textContent = 'Level ' + n.f + ': the surface wraps the grid points in a pocket in at least ' + n.p
        + ' % of the frames.' + (partes.length ? ' Volume of each followed region at this level: '
        + partes.join(', ') + '.' : '');
      if (elegido) elegido.textContent = n.f === base ? base : base + ' → ' + n.f;
      if (marca) {
        var x = dc.izq + (d.niveles[k - 1] - dc.x0) / ((dc.x1 - dc.x0) || 1) * dc.ancho_util;
        marca.setAttribute('x1', x.toFixed(1)); marca.setAttribute('x2', x.toFixed(1));
      }
    }
    var redibuja = null;
    barra.oninput = function () { etiqueta(); if (redibuja) redibuja(); };
    etiqueta();
    // lo 3D, cuando se ve la caja (V3D.cuando_se_vea): la barra y su texto, ya
    function tres_d() {
      try {
        if (typeof $3Dmol === 'undefined' || typeof V3D === 'undefined') throw new Error('no 3Dmol');
        // el mapa en zlib (V3D.infla) y su VolumeData sin escribir y leer el texto de un .dx (V3D.volumen)
        var vol = V3D.volumen(m.z ? V3D.infla(V3D.bytes64(m.z)) : V3D.bytes64(m.valores), m.forma, m.origen, m.paso);
        var visor = V3D.crea(caja);
        var modelo = visor.addModel(V3D.texto64(m.pdbz), 'pdb');
        // la cinta con sus hélices y láminas (con el esqueleto) o, de un job de antes sin él, la traza de sus CA
        visor.setStyle({hetflag: false}, {cartoon: d.cartoon ? {color: '#cfd5dc', opacity: 0.75}
                                                           : {style: 'trace', color: '#cfd5dc', opacity: 0.75}});
        visor.setStyle({hetflag: true}, V3D.ligando(0.18));  // los carbonos dorados, como en la tarjeta
        var forma = null, espera = null;
        function dibuja() {
          var k = parseInt(barra.value, 10);
          if (forma) visor.removeShape(forma);
          forma = visor.addIsosurface(vol, {isoval: k - 0.5, color: '#56B4E9', opacity: 0.6});
          visor.removeAllLabels();  // los rótulos de las regiones que tienen algo a este nivel
          d.regiones.forEach(function (r) {
            var c = r.v[k - 1];
            if (c && !(c[0] > 0)) return;
            visor.addLabel(r.r, {position: {x: r.c[0], y: r.c[1], z: r.c[2]}, fontSize: 11, fontColor: '#1A1A1A',
                                 backgroundColor: 'white', backgroundOpacity: 0.7}, null, true);
          });
          caja.setAttribute('data-nivel', barra.value);
          visor.render();
        }
        redibuja = function () { clearTimeout(espera); espera = setTimeout(dibuja, 60); };
        // el encuadre, el de la proteína (sin selección entraría la caja de la superficie: todo el recorte)
        dibuja(); visor.zoomTo({model: modelo}); visor.render(); V3D.encuadra(visor, modelo); visor.render();
        V3D.amplia(caja, visor, [barra.parentNode, texto]);  // en grande, con la barra del nivel y su texto
        V3D.botones(caja, visor, 'pockets_3d');  // Reset view y PNG
        caja.setAttribute('data-v3d', 'ready');
      } catch (err) {
        redibuja = null;
        V3D.sin_webgl(caja, 'pockets_results/pockets.pml opens the map in PyMOL.');
      }
    }
    if (typeof V3D !== 'undefined') V3D.cuando_se_vea(caja, tres_d); else tres_d();
  }
  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', inicia); else inicia();
})();
"""


def datos_visor_bolsillos(datos, mapa):
    """Lo que dibuja el visor de los bolsillos: el mapa, sus niveles (los de la curva, con el de --frequency), las
    regiones seguidas (los sitios de --site con puntos y los bolsillos seguidos) con su centro y su volumen y partes
    en cada nivel, y el nivel del principio (el de --frequency, o el más cercano)"""
    niveles = [float(x) for x in mapa["niveles"]]
    regiones = []
    for nombre, b in ([(x["nombre"], x) for x in datos.get("sitios") or [] if x.get("puntos")]
                      + [(f"Pocket {b['id']}", b) for b in datos.get("bolsillos") or [] if b.get("seguido")]):
        if not (b.get("centro") and b.get("curva_niveles")):
            continue
        por_nivel = {round(x["nivel"], 4): [x["volumen"], len(x.get("partes") or [])] for x in b["curva_niveles"]}
        regiones.append({"r": nombre, "c": b["centro"], "v": [por_nivel.get(round(n, 4)) for n in niveles]})
    frecuencia = datos.get("frecuencia", 0.5)
    inicial = 1 + min(range(len(niveles)), key=lambda k: abs(niveles[k] - frecuencia))
    # la proteína en cinta: el esqueleto del mapa o, de un job de antes (solo los CA), el de reference.pdb (sus CA,
    # los mismos que los del mapa). Si no, la traza de sus CA
    pdb, cartoon = mapa["pdb"], visor3d.con_esqueleto(mapa["pdb"])
    if not cartoon:
        completo = visor3d.esqueleto_de(pdb, os.path.join("pockets_results", "reference.pdb"))
        pdb, cartoon = (completo, True) if completo else (pdb, False)
    # el mapa, recomprimido con zlib (7BW1: de 229 a unos 37 KB; el visor lo infla, V3D.infla)
    mapa = {k: v for k, v in mapa.items() if k != "pdb"}
    mapa["pdbz"] = visor3d.comprimido(pdb)  # el visor lo lee con V3D.texto64
    if mapa.get("valores"):
        mapa["z"] = base64.b64encode(zlib.compress(base64.b64decode(mapa["valores"]), 9)).decode()
        mapa.pop("valores")
    return {"mapa": mapa, "niveles": niveles, "regiones": regiones, "nivel": inicial,
            "cartoon": cartoon}


def curva_niveles(datos, max_regiones=6):
    """La curva de volumen por nivel de frecuencia de los sitios de --site y de los bolsillos seguidos (los de un
    ligando primero), junto al mapa: su volumen en un bolsillo en al menos esa fracción de los frames. '' sin curvas"""
    regiones = [(n, x) for n, x, _ in regiones_curvas(datos, len(datos.get("sitios") or [])
                                                     + len(datos.get("bolsillos") or [])) if x.get("curva_niveles")]
    regiones = regiones[:max_regiones]
    if not regiones:
        return ""
    niveles = {p["nivel"] for _, x in regiones for p in x["curva_niveles"]}
    return graficos.grafico_lineas(
        "pk-curva", "Volume in a pocket in at least that fraction of the frames", "Frequency level", "Volume (Å³)",
        [(nombre, k + 1, [p["nivel"] for p in x["curva_niveles"]], [p["volumen"] for p in x["curva_niveles"]],
          [f"in {len(p['partes'])} parts" if len(p.get("partes") or []) > 1 else "" for p in x["curva_niveles"]])
         for k, (nombre, x) in enumerate(regiones)],
        ancho=460, alto=340, rotulos={v: f"Level {v:.2f}" for v in niveles}, unidad="Å³")


def nota_region(datos, sitios):
    """La nota de la tabla principal de los bolsillos con el motor de makep: qué es Region y qué Volume per frame (en
    7BW1, "Region 386" junto a "Volume per frame 558" parecía un error: son dos medidas)"""
    if datos.get("motor") != "makep":
        return ""
    pct = 100 * float(datos.get("frecuencia") or 0.5)
    region = ("the volume of the grid points near its residues (of the ligand, for a site of a ligand)" if sitios
              else f"the volume of its grid points in a pocket in at least {pct:.0f} % of the frames")
    return ("<p class='nota'>Region: " + e(region) + ". Volume per frame: the mean over the frames of the space the "
            "small probe reaches in the region and in the points connected to it, so it can be larger than the "
            "region.</p>")


def visor_bolsillos(datos):
    """El mapa de frecuencia en 3D con la barra del nivel ('' sin pockets_results/freq_map.json o sin sus niveles,
    de un job de antes). 3Dmol.js lo pone el report una vez al final (libreria_3d)"""
    mapa = leer_json("pockets_results/freq_map.json", tipo=dict)
    if mapa is None:
        return ""
    if not all(mapa.get(k) for k in ("origen", "paso", "forma", "valores", "pdb", "niveles")):
        return ""
    d = datos_visor_bolsillos(datos, mapa)
    nivel_tablas = f"{d['niveles'][d['nivel'] - 1]:.2f}"
    motor = datos.get("motor") == "makep"
    return ("<h3>Map in 3D and volume at each level</h3>"
            "<div class='controles-pk'><label for='pk3d-barra'>Isocontour level</label> "
            f"<input type='range' id='pk3d-barra' min='1' max='{len(d['niveles'])}' step='1' value='{d['nivel']}'>"
            f"<output id='pk3d-elegido' for='pk3d-barra' class='nivel-pk'>{nivel_tablas}</output>"
            f"<span class='nota'>The pockets of the tables are their regions at {nivel_tablas}"
            + (" (a site is the region near its residues, at any level)" if any(
                x.get("puntos") for x in datos.get("sitios") or []) else "")
            + ". The level is a fraction of the frames for the "
            "grid points of the map. It is not the Open (%) of the tables (the frames in which "
            + ("part of the region of the pocket is a pocket" if motor else "the pocket has any alpha sphere")
            + ").</span></div>"
            "<div class='par-pk'><div id='pk3d' class='visor-3d'></div>"
            + curva_niveles(datos) + "</div>"
            "<p class='nota' id='pk3d-nivel' aria-live='polite'></p>"
            "<p class='nota'>The frequency map of " + ("the makep engine" if motor else "mdpocket")
            + " (the fraction of the frames in which each grid point is in a pocket) as a surface at the level of the bar, on the first frame ("
            + ("the protein as a cartoon" if d["cartoon"] else "the protein as the Cα trace: an earlier pockets job "
               "without pockets_results/reference.pdb")
            + ", the ligands in sticks), with the followed pockets and sites labelled (a region with nothing at the "
            "level "
            "has no label). The levels are those of the curves (curves_level.csv), with the one of the analysis. Low "
            "levels show where a pocket opens at times, high levels the part that is almost always there. Drag to "
            "rotate, wheel to zoom.</p>"
            f'<script type="application/json" id="pk3d-datos">{tarjeta_interacciones.json_en_html(d)}</script>'
            f"<script>{SCRIPT}</script>")


def tabla_forma_bolsillos(sitios, bolsillos):
    """La tabla de cómo es cada sitio y bolsillo seguido con el motor de makep (summary.json de pockets: la media por
    frame ± su error de cada descriptor de motor_bolsillos.COLUMNAS_FASE2). '' si no hay ninguno con ellos"""
    def v(x, clave, decimales=1, escala=1.0):
        d = x.get(clave)
        if not d:
            return "-"
        return e(media_error({k: (w * escala if k in ("media", "sd", "error") and w is not None else w)
                              for k, w in d.items()}, decimales))

    def prof(x):
        a, b = x.get("profundidad_max"), x.get("profundidad_media")
        return e(f"{a['media']:.1f} / {b['media']:.1f}") if a and b else "-"

    def hbond(x):
        d, a = x.get("donadores"), x.get("aceptores")
        ds, as_ = x.get("donadores_sin_pareja"), x.get("aceptores_sin_pareja")
        if not d or not a:
            return "-"
        return e(f"{d['media']:.1f} / {a['media']:.1f}"
                 + (f" ({ds['media']:.1f} / {as_['media']:.1f})" if ds and as_ else ""))
    regiones = [(f"Site {x['nombre']}", x) for x in sitios if x.get("seguido") and x.get("asa")] \
        + [(f"Pocket {x['id']}", x) for x in bolsillos if x.get("seguido") and x.get("asa")]
    if not regiones:
        return ""
    filas = [(e(nombre), v(x, "asa", 0), v(x, "fraccion_apolar", 0, 100), v(x, "hidropatia", 1), v(x, "carga", 1),
              prof(x), v(x, "bocas", 1), v(x, "encierro", 0, 100), v(x, "radio_giro", 1), v(x, "anisotropia", 2),
              v(x, "enterramiento", 0, 100), hbond(x)) for nombre, x in regiones]
    return ("<h3>Shape and chemistry of each region</h3>" + tabla(
        ["Region", "Area (Å²)", "Apolar (%)", "Hydropathy (KD)", "Charge", "Depth max / mean (Å)", "Mouths",
         "Enclosure (%)", "Rg (Å)", "Anisotropy", "Buried (%)", "Donors / acceptors (unpaired)"], filas,
        numericas=tuple(range(1, 12)))
        + "<p class='nota'>Mean per frame ± its error, of the frames in which the region has space (the makep engine). "
        "Area: the solvent accessible surface of the atoms that faces that space, and its apolar part (N, O, P and "
        "their hydrogens are polar). Hydropathy: Kyte and Doolittle of the side chains weighted by that area (to "
        "compare with the literature: the apolar % is the atom by atom measure). Charge: the net charge of the "
        "residues that face it, from the topology (their real protonation). Depth: from the outside (the space the "
        "large probe reaches). Mouths: its openings to the outside. Enclosure: the part of its border that is wall. "
        "Rg: radius of gyration. Anisotropy: 0 a sphere, 1 a line. Buried: the rays of 8 Å (30 directions) that "
        "hit the protein. Donors / acceptors: the hydrogen bond donors (N, O with H) and acceptors that face it, "
        "and in brackets those without a hydrogen bond to another atom the engine sees in that frame (only water "
        "or a ligand can pair them). Frame by frame: pockets_results/pocket_n.dat and site_name.dat.</p>")


def tabla_agua_bolsillos(agua, sitios, bolsillos):
    """La tabla del agua y los iones de cada sitio y bolsillo seguido con el motor de makep (fase 3), o la nota de
    por qué no hay agua; '' sin nada"""
    if agua.get("motivo"):
        return f"<p class='nota'>No water or ions in the pockets: {e(agua['motivo'])}.</p>"
    if not agua.get("frames"):
        return ""
    regiones = [(f"Site {x['nombre']}", x) for x in sitios if x.get("seguido") and x.get("aguas")] \
        + [(f"Pocket {x['id']}", x) for x in bolsillos if x.get("seguido") and x.get("aguas")]
    if not regiones:
        return ""

    def estancia(r, k):
        if not r or r.get(k) is None:
            return "-"
        return e(f"{r[k + '_ns']:.3g}" if r.get(k + "_ns") is not None else f"{r[k]:g} frames")

    def iones(x):
        return e(", ".join(f"{n} {v['media']:.2f} ({100 * v['frames']:.0f} %)"
                           for n, v in (x.get("iones") or {}).items()) or "-")
    filas = [(e(nombre), e(media_error(x["aguas"], 1)), e(media_error(x["densidad_agua"], 2))
              if x.get("densidad_agua") else "-", e(f"{100 * x['seco']:.0f}") if x.get("seco") is not None else "-",
              e(str((x.get("residencia") or {}).get("distintas", "-"))),
              e(str((x.get("residencia") or {}).get("estables", "-"))), estancia(x.get("residencia"), "media"),
              estancia(x.get("residencia"), "max"), iones(x)) for nombre, x in regiones]
    return ("<h3>Water and ions in each region</h3>" + tabla(
        ["Region", "Waters", "Density (pure water = 1)", "Dry (%)", "Different waters", "Persistent waters",
         "Mean stay (ns)", "Longest stay (ns)", "Ions (mean, % of frames)"], filas, numericas=tuple(range(1, 8)))
        + "<p class='nota'>" + e(
            f"The water and ions of the chunks of the production (the full trajectory has none), each frame fitted to "
            f"the full one, {agua['frames']} frames"
            + (f" ({agua['sin_casar']} without water: their chunk did not fit)" if agua.get("sin_casar") else "")
            + ". Waters: oxygens in the space the probe reaches in the region. Density: relative to pure water "
            f"({agua.get('densidad_pura', 0.0334):g} per Å³). It does not reach 1 even in a pocket full of water (the "
            "space next to the atoms, where no oxygen fits, counts in the volume): compare it with the water next to "
            "the protein, measured the same way"
            + (f" ({agua['capa_superficie']:g} Å around it"
               + (", not the water next to the lipids, which are part of the structure" if agua.get("sin_lipidos")
                  else "") + f"): {agua['densidad_superficie']:.2f}"
               if agua.get("densidad_superficie") is not None else "")
            + ". Lower than that, the pocket is drier than the surface (hydrophobic, or closed). Dry: frames with "
            "space and no water. Persistent: waters there in half of the frames or more (how often, not how long "
            "the same water stays: that is its residence, makep submit-hydration). A stay is the frames in a row "
            "it is there: with a stride, leaving and coming back between two frames is not seen. "
            "pockets_results/water_density.dx: where the water is in the pockets (pockets.pml shows twice the "
            "density of pure water)") + ".</p>")


def tabla_dinamica_bolsillos(parametros, sitios, bolsillos):
    """Cómo se abre cada sitio y bolsillo seguido con el motor de makep y con qué bolsillos se junta (fase 4: abierto
    con histéresis, lo que dura abierto y cerrado, las fusiones y divisiones). '' si no hay ninguno con ello"""
    regiones = [(f"Site {x['nombre']}", x) for x in sitios if x.get("seguido") and x.get("dividido") is not None] \
        + [(f"Pocket {x['id']}", x) for x in bolsillos if x.get("seguido") and x.get("dividido") is not None]
    if not regiones:
        return ""

    def dura(x, clave):
        if x.get(clave) is None:
            return "-"
        return e(texto_ns(x[clave + "_ns"]) if x.get(clave + "_ns") is not None else f"{x[clave]:g} frames")

    def con_quien(x):
        if x.get("fusiones") is None:
            return "-"
        return e(", ".join(f"Pocket {k} ({100 * v:.0f} %)" for k, v in list(x["fusiones"].items())[:3])
                 + ("..." if len(x["fusiones"]) > 3 else "") or "none")
    filas = [(e(nombre), e(str(x.get("aperturas", "-"))), dura(x, "apertura_media"), dura(x, "apertura_max"),
              dura(x, "cierre_medio"), dura(x, "cierre_max"), e(f"{100 * x['dividido']:.0f}"),
              e(f"{100 * x['fusionado']:.0f}") if x.get("fusionado") is not None else "-", con_quien(x))
             for nombre, x in regiones]
    return ("<h3>How each region opens and joins the others</h3>" + tabla(
        ["Region", "Openings", "Mean open (ns)", "Longest open (ns)", "Mean closed (ns)", "Longest closed (ns)",
         "Split (%)", "Joined (%)", "Joined with (% of the frames)"], filas, numericas=tuple(range(1, 8)))
        + "<p class='nota'>" + e(
            f"Open, with hysteresis: it opens when the part of its region that is a pocket reaches "
            f"{parametros.get('abre', 30):g} Å³ and closes when it drops below {parametros.get('cierra', 10):g} Å³ (in "
            "between it stays as it was, so the noise at a threshold is not an opening, and at the start it is open "
            "if it is nearer the first than the second). The first and the last "
            "stretch are cut by the start and the end of the analysis. Split: frames in which its region is in two or "
            "more pocket regions of the frame. Joined: frames in which one pocket region of the frame covers it and "
            "another pocket (they are one pocket then). A site joins nobody (it can be the same place as a pocket). "
            "Frame by frame: the columns pieces and merged of pockets_results/pocket_n.dat") + ".</p>")


def tabla_pares_bolsillos(pares, max_filas=10):
    """Los pares de regiones seguidas con el motor de makep cuyo volumen va junto o al revés (fase 4): los que tienen
    el intervalo del 95 % de su correlación sin el 0, por |r|. '' sin pares"""
    con_r = [p for p in pares or [] if p.get("r") is not None]
    if not con_r:
        return ""

    def nombre(x):
        return f"Pocket {x[1]}" if x[0] == "p" else f"Site {x[1]}"
    claros = sorted((p for p in con_r if p.get("ic95") and (p["ic95"][0] > 0 or p["ic95"][1] < 0)),
                    key=lambda p: -abs(p["r"]))
    if not claros:
        return ("<p class='nota'>The volumes of the followed regions do not move together: no pair has a 95 % "
                f"interval of its correlation without 0 ({len(con_r)} pair{'s' if len(con_r) != 1 else ''}, "
                "pockets_results/pairs.csv).</p>")
    filas = [(e(f"{nombre(p['a'])} and {nombre(p['b'])}"), e(f"{p['r']:.2f}"),
              e(f"{p['ic95'][0]:.2f} to {p['ic95'][1]:.2f}"), e(f"{p['n_efectivo']:.0f}"),
              e(f"{100 * p['juntos']:.0f}") if p.get("juntos") is not None else "-") for p in claros[:max_filas]]
    return ("<h3>Regions whose volumes move together</h3>" + tabla(
        ["Regions", "r", "95 % interval", "Independent frames", "Joined (%)"], filas, numericas=(1, 3, 4))
        + "<p class='nota'>" + e(
            "Pearson correlation of the volume per frame of each pair of followed regions, with its 95 % interval from "
            "the independent frames (the effective N of the autocorrelation of both series, Bretherton et al. 1999). "
            f"The pairs whose interval does not contain 0, by |r|: {len(claros)} of {len(con_r)}"
            + (f", the first {max_filas}" if len(claros) > max_filas else "")
            + " (about 1 in 20 pairs does so by chance). A negative r: one opens when the other closes. A site and a "
            "pocket in the same place go together by construction. Joined: frames in which both are one pocket. "
            "All the pairs: pockets_results/pairs.csv") + ".</p>")


def seccion(max_filas=15, max_residuos=10):
    """Bolsillos de mdpocket (pockets_results/summary.json)"""
    datos = leer_json("pockets_results/summary.json", tipo=dict)
    if datos is None:
        return ""
    bolsillos = datos.get("bolsillos") or []
    quitados = datos.get("quitados") or []
    pct = 100 * datos.get("frecuencia", 0.5)
    # el bolsillo de cada ligando se sigue aunque no esté entre los mayores (con --pockets 0, el defecto de mdpocket, se
    # dice cuál es pero no se sigue)
    de_ligando = [b for b in bolsillos if b.get("de_ligando") and b.get("seguido")
                  and b["id"] > datos.get("mayores", len(bolsillos))]
    texto_de_ligandos = (", and the pocket of each ligand (" + ", ".join(
        f"{b['id']}: {', '.join(b['de_ligando'])}" for b in de_ligando) + "),") if de_ligando else ""
    partes = ["<h2 id='pockets'>Pockets</h2>"]  # la línea de sus metadatos la pone report (con_meta)
    # cómo se buscan: plegado, después de las tablas (lo primero de la sección es el sitio, su volumen y su apertura)
    mp = datos.get("motor_parametros") or {}
    if datos.get("motor") == "makep":   # el motor de makep (motor_bolsillos.py): todos los bolsillos seguidos
        como = (f"<p class='nota'>The grid engine of makep on {datos.get('frames', '?')} frames, without "
                + e(", ".join(quitados)) + f". In each frame a grid point ({mp.get('paso', 0.5):g} Å) is in a pocket "
                f"if a probe of {mp.get('sonda', 1.4):g} Å reaches it and one of {mp.get('sonda_grande', 3):g} Å "
                f"coming from outside does not, more than {mp.get('recorte', 1):g} Å from where that one reaches "
                f"(regions of {mp.get('min_vol_frame', 10):g} Å³ or more; radii of Bondi). A pocket is a connected "
                f"region of grid points that are in a pocket in at least {pct:.0f} % of the frames "
                f"({mp.get('min_vol_bolsillo', 30):g} Å³ or more), and its volume is that region. All of them are "
                "followed frame by frame: their volume (the space the small probe reaches in the region and in the "
                f"points connected to it that are in a pocket in {100 * mp.get('frecuencia_ampliada', 0.1):.0f} % of "
                f"the frames or more), the % of the frames in which they are open (with hysteresis: from "
                f"{mp.get('abre', mp.get('min_vol_bolsillo', 30)):g} Å³ of that space that is a pocket in the frame, "
                f"until it drops below {mp.get('cierra', mp.get('min_vol_frame', 10)):g} Å³) and the % of the frames "
                "in which each residue lines them (its surface next to that space)."
                + (" Values changed from the defaults of the engine: "
                   + ", ".join("--" + k.replace("_", "-") for k in mp["cambiados"]) + "." if mp.get("cambiados")
                   else "")
                + " What is there: the % of ")
    else:
        n_mayores = datos.get("mayores", datos.get("seguidos", 0))
        sitios_seguidos = any(x.get("seguido") for x in datos.get("sitios") or [])
        ninguno = ("No pocket is followed frame by frame (--pockets 0, the default with mdpocket, as following is "
                   "the slow step: --pockets N follows the N largest and the pocket of each ligand)")
        seguir = ((ninguno + ", only the sites of --site: their volume (fpocket's, of the alpha spheres there), the % "
                   "of the frames in which they are open (some alpha sphere there) and the % of the frames in which "
                   "each residue lines them. The pockets: the residues within 4 Å in the first frame."
                   if sitios_seguidos else ninguno + ". Their residues: those within 4 Å in the first frame.")
                  if not any(b.get("seguido") for b in bolsillos) else
                  f"The {n_mayores} largest" + texto_de_ligandos
                  + " are followed frame by frame: their volume (fpocket's, of the alpha spheres there), the % of "
                  "the frames in which they are open (some alpha sphere there) and the % of the frames in which each "
                  "residue lines them. The others: the residues within 4 Å in the first frame.")
        como = (f"<p class='nota'>mdpocket (fpocket) on {datos.get('frames', '?')} frames, without "
                + e(", ".join(quitados)) + ". A pocket is a connected region of grid points (1 Å) that are in a "
                f"pocket in at least {pct:.0f} % of the frames, and its volume is that region. " + seguir
                + " What is there: the % of ")
    metodo = ("<details class='explica'><summary>How the pockets are found</summary>" + como
              + f"the pocket within {datos.get('dentro', 2):g} Å (fills) or {datos.get('contacto', 4):g} Å (next to) "
              "of the heavy atoms of each ligand or of the lipids, mean over the frames."
              + (" Without the lipids, grooves that face the membrane look like pockets: 'What is there' says how "
                 "much of each pocket the lipids fill in the simulation (--lipids wall keeps them as part of the "
                 "structure)." if "lipids" in quitados else "")
              + (" The lipids are part of the structure (--lipids wall): grooves that face the membrane are not "
                 "pockets, and 'What is there' says how much of each pocket is next to them."
                 if datos.get("lipidos") == "wall" else "")
              + " pockets_results/pockets.pml opens them in PyMOL (with the frequency map at the levels 0.50 and 0.70)"
              + (". The curves of each followed pocket and site (the volume in a pocket in at least each fraction of "
                 "the frames, and the frames with at least each volume): pockets_results/curves_level.csv and "
                 "curves_volume.csv, and the plot curves" if os.path.isfile("pockets_results/curves_level.csv") else "")
              + (", and pockets_results/mdpocket/ has the files of mdpocket itself (see its README.txt)"
                 if os.path.isdir("pockets_results/mdpocket") and datos.get("motor") != "makep" else "")
              + (", and pockets_results/freq_grid.dx the frequency map" if datos.get("motor") == "makep" else "")
              + ".</p></details>")
    def texto_residuos(b):
        res = b.get("residuos") or []
        textos = [residuo_bolsillo(x) + (f" ({100 * x['frecuencia']:.0f} %)"
                                                 if x.get("frecuencia") is not None else "") for x in res[:max_residuos]]
        return ", ".join(textos) + (f" and {len(res) - max_residuos} more" if len(res) > max_residuos else "")

    def por_frame(b):
        """El volumen por frame (y el de los frames abiertos, si no lo está siempre) y cuánto se abre: el % de los
        frames, cuántas veces y la apertura más larga (de un job de antes, solo el %)"""
        if not (b.get("seguido") and b.get("volumen_frame")):
            return "-", "-"
        volumen = media_error(b["volumen_frame"], 0)
        if b["abierto"] < 1 and (b.get("volumen_abierto") or {}).get("media") is not None:
            volumen += f" ({b['volumen_abierto']['media']:.0f} when open)"
        abierto = f"{100 * b['abierto']:.0f}"
        if b.get("aperturas") and b["abierto"] < 1:
            larga = (f"{texto_ns(b['apertura_max_ns'])} ns" if b.get("apertura_max_ns")
                     else f"{b['apertura_max']} frames")
            abierto += (f" ({b['frames_abierto']} frames, {b['aperturas']} "
                        f"time{'s' if b['aperturas'] != 1 else ''}, the longest {larga})")
        return e(volumen), e(abierto)

    sitios = datos.get("sitios") or []
    mitades = (datos.get("mitades") or {}).get("frames")

    def texto_mitades(b):
        """El bolsillo en cada mitad de la dinámica: lo que se solapan sus regiones y si en una no está, se parte o
        se junta con otro"""
        m = b.get("mitades")
        if not m:
            return "-"
        if not m["union"]:
            return "in neither"
        texto = f"{m['jaccard']:.2f} ({m['comunes']} of {m['union']} points)"
        notas = []
        for k, cual in enumerate(("1st", "2nd")):
            if not m["puntos"][k]:
                notas.append(f"not in the {cual} half")
            elif m["partes"][k] > 1:
                notas.append(f"in {m['partes'][k]} parts in the {cual} half")
            if m["con"][k]:
                notas.append(f"joined with {', '.join(str(x) for x in m['con'][k])} in the {cual} half")
        return texto + (". " + ", ".join(notas) if notas else "")

    # 1. Lo principal, arriba: cada sitio de --site (o, sin ellos, los bolsillos mayores) con su volumen y cuánto se
    # abre. Las listas de residuos, plegadas más abajo (antes el mapa quedaba a 1650 px del título, 5000 en móvil)
    if sitios:
        partes.append("<h3>Sites</h3>" + tabla(
            ["Site", "Region (Å³)", "Volume per frame (Å³)", "Open (%)", "What is there"],
            [(e(x["nombre"]), e(f"{x['volumen']:.0f}")) + por_frame(x) + (e(ocupacion_bolsillo(x) or "-"),)
             for x in sitios], numericas=(1, 2, 3)) + nota_region(datos, True))
    elif bolsillos:  # sin --site, los bolsillos (en el detalle, solo sus residuos y las dos mitades)
        partes.append("<h3>Pockets</h3>" + tabla(
            ["Pocket", "Region (Å³)", "Volume per frame (Å³)", "Open (%)", "What is there"],
            [(e(str(b["id"])), e(f"{b['volumen']:.0f}")) + por_frame(b) + (e(ocupacion_bolsillo(b) or "-"),)
             for b in bolsillos[:max_filas]], numericas=(0, 1, 2, 3)) + nota_region(datos, False))
    # 1b. Con el motor de makep, cómo es cada región en cada frame (fases 2 a 4: áreas, química, forma, agua, cuándo
    # se abre, con quién se junta y qué pares van juntos)
    if datos.get("motor") == "makep":
        partes.append(tabla_forma_bolsillos(sitios, bolsillos[:max_filas]))
        partes.append(tabla_agua_bolsillos(datos.get("agua") or {}, sitios, bolsillos[:max_filas]))
        partes.append(tabla_dinamica_bolsillos(datos.get("motor_parametros") or {}, sitios, bolsillos[:max_filas]))
        partes.append(tabla_pares_bolsillos(datos.get("pares")))
    if not bolsillos:
        partes.append(f"<p>No region is in a pocket in {pct:.0f} % of the frames.</p>")
    else:
        # 2. El mapa y la curva por nivel, y el volumen de cada región frame a frame
        partes.append(visor_bolsillos(datos))
    partes.append(curva_volumen_frames(datos))

    # 3. El detalle, plegado: la definición de cada sitio, en qué bolsillos cae, los residuos y las dos mitades
    detalle = []
    if sitios:
        filas = []
        for x in sitios:
            en = ", ".join(f"{o['id']} ({100 * o['fraccion']:.0f} %)" for o in x.get("bolsillos") or [])
            # un grupo de la definición sin ningún punto del sitio cerca (entra con la mitad de sus grupos)
            definicion = x["definicion"] + (f" ({', '.join(x['sin_aporte'])}: no point of the site near)"
                                            if x.get("sin_aporte") else "")
            filas.append((e(x["nombre"]), e(definicion), e(en or "-"),
                          e(texto_residuos(x) or ("never a pocket there" if not x["puntos"] else "-"))))
        detalle.append("<h4>Sites</h4><p class='nota'>The sites of --site: the grid points within "
                       f"{datos.get('cerca_sitio', 6):g} Å of at least half of their residues (of the ligand, for a "
                       "ligand)" + (f" in {100 * datos['sitio_frames']:.0f} % of the frames or more (a ligand that "
                                    "moves between two places makes a site with both)" if datos.get("sitio_frames")
                                    else "")
                       + " that are in a pocket in some frame, followed frame by frame. 'In pocket': the part of the "
                       "site in each pocket of the table below.</p>"
                       + tabla(["Site", "Definition", "In pocket", "Residues"], filas))
    if bolsillos:
        # con --site, la tabla entera de los bolsillos; sin él, lo que no lleva el resumen de arriba
        principal = bool(sitios)
        filas = []
        for b in bolsillos[:max_filas]:
            filas.append((e(str(b["id"])),)
                         + (((e(f"{b['volumen']:.0f}"),) + por_frame(b)) if principal else ())
                         + ((e(texto_mitades(b)),) if mitades else ())
                         + ((e(ocupacion_bolsillo(b) or "-"),) if principal else ())
                         + (e(texto_residuos(b) or "-"),))
        detalle.append("<h4>Pockets</h4>" + tabla(
            ["Pocket"] + (["Region (Å³)", "Volume per frame (Å³)", "Open (%)"] if principal else [])
            + (["Both halves"] if mitades else []) + (["What is there"] if principal else []) + ["Residues"],
            filas, numericas=(0, 1, 2, 3) if principal else (0,)))
        if mitades:
            detalle.append("<p class='nota'>" + e(
                f"Both halves: the map of pockets with the frames of each half of the run ({mitades[0]} and "
                f"{mitades[1]} frames), on the same grid and at the same frequency. For each pocket, its region in "
                "each half (the connected regions that touch its points) and how much they overlap (shared points / "
                "points in either): near 1, the pocket is in the same place in both halves. Low, it moves, grows or "
                "is a different cavity along the run. With few frames this only checks the calculation") + ".</p>")
        if len(bolsillos) > max_filas:
            detalle.append(f"<p class='nota'>{len(bolsillos) - max_filas} smaller pockets in "
                           "pockets_results/residues.dat.</p>")
    if detalle:
        partes.append(plegable("Sites and pockets in detail: definition, residues"
                               + (", both halves" if mitades else ""), "".join(detalle)))
    partes.append(metodo)
    partes.append(tema.rutas_png(sorted(glob.glob("plots_pockets/*.png"))))  # (repiten las de arriba)
    return "".join(partes)


def regiones_curvas(datos, max_regiones=6):
    """Las regiones de las curvas de pockets: los sitios de --site y los bolsillos seguidos (los de un ligando
    primero), [(nombre, region, fichero por frame)]"""
    regiones = [(f"Site {x['nombre']}", x, x.get("fichero") or f"site_{x['nombre']}.dat")
                for x in datos.get("sitios") or []]
    bolsillos = [b for b in datos.get("bolsillos") or [] if b.get("seguido")]
    bolsillos.sort(key=lambda b: (not b.get("de_ligando"), b["id"]))
    return (regiones + [(f"Pocket {b['id']}", b, f"pocket_{b['id']}.dat") for b in bolsillos])[:max_regiones]


BLOQUES_VOLUMEN = 200  # puntos de cada región en la curva del volumen por frame (medias por bloques)


def curva_volumen_frames(datos):
    """El volumen de cada sitio y bolsillo seguido frame a frame (pockets_results/<región>.dat: el pock_volume de
    mdpocket), interactivo: antes solo en una PNG plegada. Con un tiempo que no distingue los frames (0.0000 ns con
    20 fs por frame), por el número de frame. Una curva larga, en BLOQUES_VOLUMEN medias por bloques (las 800 de las
    otras: seis regiones de 1000 frames, que saltan de 0 a 400 Å³ de un frame al siguiente, eran una maraña), con una
    nota que lo dice y que un clic en una región de la leyenda la deja sola. '' sin datos"""
    series = []
    eje = "time (ns)"
    for k, (nombre, _, fichero) in enumerate(regiones_curvas(datos)):
        ts, vs = columnas_dat(os.path.join("pockets_results", fichero), 0, 1)  # una fila mala, fuera (no la curva)
        if vs:
            series.append([nombre, k + 1, ts, vs])
    if not series:
        return ""
    if any(len(set(s[2])) < len(s[2]) or s[2] != sorted(s[2]) for s in series):
        eje, inicio, paso = "frame", datos.get("inicio") or 1, datos.get("stride") or 1
        for s in series:
            s[2] = [inicio + i * paso for i in range(len(s[3]))]
    figura = graficos.grafico_lineas("pk-volumen", "Volume of each followed region per frame", eje, "Volume (Å³)",
                                    [tuple(s) for s in series], unidad="Å³", puntos=BLOQUES_VOLUMEN)
    largo = max(len(s[3]) for s in series)
    notas = ([f"Each point is the mean of a block of about {largo / BLOQUES_VOLUMEN:.0f} frames (the "
              f"{largo} frames in {BLOQUES_VOLUMEN} blocks)."] if largo > BLOQUES_VOLUMEN else [])
    if len(series) > 1:
        notas.append("Click a region in the legend to see it alone, and again to see them all.")
    return figura + (f"<p class='nota'>{' '.join(notas)}</p>" if notas else "")


def residuo_bolsillo(x):
    """'LYS A:45' (número del PDB del build) o 'LYS45' (el del top) de un residuo de pockets_results/summary.json"""
    return f"{x['nombre']} {x['pdb']}" if x.get("pdb") else f"{x['nombre']}{x['residuo']}"


def _ocupantes(b):
    """[(tipo, nombre, fracción)] de lo que hay en un bolsillo o un sitio (summary.json de pockets), en su orden.
    'llena': lo que mdpocket no vio (lípidos, ligandos con --ligands remove) a <= 2 Å de sus puntos (fracción: la de
    sus puntos, de media). 'junto': lo que lo toca (la de sus puntos a <= 4 Å)"""
    res = []
    for o in b.get("ocupacion") or []:
        nombre = "lipids" if o["grupo"] == "lipids" else o["grupo"] + (f" {o['pdb']}" if o.get("pdb") else "")
        if o.get("quitado") and o["dentro"] >= 0.10:
            res.append(("llena", nombre, o["dentro"]))
        else:
            res.append(("junto", nombre, o["contacto"]))
    return res


def _texto_ocupante(tipo, nombre, fraccion, cuenta=""):
    """'FAD fills 80 %', 'lipids fill 72 %', 'next to NAD (35 %)'. Con cuenta (en cuántas réplicas, compare):
    'FAD fills 80 % (2/3)', 'next to NAD (35 %, 2/3)'"""
    if tipo == "llena":
        return (f"{nombre} fill{'' if nombre == 'lipids' else 's'} {100 * fraccion:.0f} %"
                + (f" ({cuenta})" if cuenta else ""))
    return f"next to {nombre} ({100 * fraccion:.0f} %" + (f", {cuenta}" if cuenta else "") + ")"


def ocupacion_bolsillo(b):
    """'FAD fills 80 %, next to NAD (35 %)': qué hay en un bolsillo durante la dinámica (summary.json de pockets).
    Llena: lo que mdpocket no vio (lípidos, ligandos con --ligands remove) a <= 2 Å de sus puntos"""
    partes = [_texto_ocupante(*x) for x in _ocupantes(b)]
    # el sitio de un ligando del cristal que no se monta (pockets.sitio_vacio): el bolsillo mayor de KRAS sin su GCP
    for v in b.get("sitio_vacio") or []:
        partes.append(f"the empty site of {v['ligando']} of the crystal, not built ({v['motivo']}: "
                      f"{v['comunes']} of its {v['residuos']} residues)")
    return ", ".join(partes)


def ocupacion_fila(bolsillos):
    """Qué hay en un bolsillo emparejado entre réplicas (compare: el de cada réplica que lo tiene, summary.json de
    pockets): cada cosa con la media de su fracción en las réplicas en que está así y en cuántas de ellas ('9LI A:201
    fills 60 % (2/3), next to 9LI A:201 (20 %, 1/3)'). Lo que está en más réplicas primero y, a la par, lo que llena.
    Con una réplica, lo mismo que el report (ocupacion_bolsillo)"""
    if len(bolsillos) == 1:
        return ocupacion_bolsillo(bolsillos[0])
    m = len(bolsillos)
    por, vacios = {}, {}
    for b in bolsillos:
        vistos = {}
        for tipo, nombre, fraccion in _ocupantes(b):
            vistos.setdefault((tipo, nombre), fraccion)
        for clave, fraccion in vistos.items():
            por.setdefault(clave, []).append(fraccion)
        for clave in dict.fromkeys((v["ligando"], v["motivo"]) for v in b.get("sitio_vacio") or []):
            vacios[clave] = vacios.get(clave, 0) + 1
    orden = sorted(por, key=lambda k: (-len(por[k]), k[0] != "llena", -statistics.mean(por[k])))
    partes = [_texto_ocupante(tipo, nombre, statistics.mean(por[(tipo, nombre)]), f"{len(por[(tipo, nombre)])}/{m}")
              for tipo, nombre in orden]
    partes += [f"the empty site of {ligando} of the crystal, not built ({motivo}, {n}/{m})"
               for (ligando, motivo), n in sorted(vacios.items(), key=lambda x: -x[1])]
    return ", ".join(partes)


def _residuos_clave(b, minimo=0.5):
    """Los residuos de un bolsillo para emparejarlo entre réplicas: los que lo forman en >= la mitad de los frames en
    que está abierto (los no seguidos: todos los de su primer frame). Antes, la mitad de todos los frames: un bolsillo
    abierto menos de la mitad del tiempo no tenía ninguno y no se emparejaba con nada"""
    abierto = b.get("abierto") or 1.0
    return {residuo_bolsillo(x) for x in b.get("residuos") or []
            if x.get("frecuencia") is None or x["frecuencia"] >= minimo * abierto - 1e-9}


def _orden_residuo(etiqueta):
    """'LYS A:45' -> ('A', 45), 'LYS45' -> ('', 45): para ordenar residuos por cadena y número"""
    m = re.search(r"(?:([A-Za-z0-9]+):)?(-?\d+)\D*$", etiqueta.split()[-1])
    return (m.group(1) or "", int(m.group(2))) if m else ("", 0)


def emparejar_bolsillos(con, max_por_replica=10, parecido=0.3):
    """Los bolsillos de las réplicas (con: [(índice, summary.json de pockets)]) emparejados por sus residuos (Jaccard
    >= parecido) -> [{réplica: bolsillo}], las filas con más réplicas primero. Los de cada réplica, con las filas de
    las anteriores: primero los pares más parecidos de todos (cada fila y cada bolsillo, una vez), y los que quedan,
    filas nuevas. Antes cada bolsillo tomaba su mejor fila por orden de volumen, y uno grande que tocaba dos podía
    quitarle la suya a uno pequeño que solo se parecía a esa: tres filas en vez de dos"""
    filas = []  # {réplica: bolsillo}
    for i, d in con:
        bolsillos = (d.get("bolsillos") or [])[:max_por_replica]
        claves = [_residuos_clave(b) for b in bolsillos]
        pares = []
        for n, fila in enumerate(filas):
            otras = [_residuos_clave(otro) for otro in fila.values()]
            for k, clave in enumerate(claves):
                j = max((len(clave & otra) / len(clave | otra) if clave | otra else 0.0) for otra in otras)
                if j >= parecido:
                    pares.append((-j, n, k))
        usadas, puestos = set(), set()
        for _, n, k in sorted(pares):
            if n not in usadas and k not in puestos:
                filas[n][i] = bolsillos[k]
                usadas.add(n)
                puestos.add(k)
        filas += [{i: b} for k, b in enumerate(bolsillos) if k not in puestos]
    filas.sort(key=lambda f: -len(f))
    return filas


def summaries_pockets(carpetas):
    """El pockets_results/summary.json de cada carpeta, en su orden (None si no hay o no se lee)"""
    return compare.leer_resultados(carpetas, os.path.join("pockets_results", "summary.json"))


def residuos_fila(fila, n=6):
    """La primera columna de una fila de emparejar_bolsillos: los n residuos más comunes en sus réplicas, en orden"""
    cuenta = {}
    for b in fila.values():
        for r in _residuos_clave(b):
            cuenta[r] = cuenta.get(r, 0) + 1
    comunes = sorted(sorted(cuenta, key=lambda r: (-cuenta[r], _orden_residuo(r)))[:n], key=_orden_residuo)
    return ", ".join(comunes) + ("..." if len(cuenta) > n else "")


def tabla_pockets(cmp, max_por_replica=10, max_filas=12, parecido=0.3):
    """Los bolsillos de cada réplica emparejados por sus residuos (Jaccard >= parecido): una fila por bolsillo, una
    columna por réplica con su volumen (pockets_results/summary.json), con estados o proyectos una más por grupo con
    su media (las de grupos_media), y al final qué hay en él (ocupacion_fila: lo del report, juntando las réplicas, y
    con estados o proyectos una línea por grupo, sin mezclarlos)"""
    carpetas, nombres = cmp.carpetas, cmp.nombres
    datos = summaries_pockets(carpetas)
    con = [(i, d) for i, d in enumerate(datos) if d]
    if not con:
        return ""
    filas = emparejar_bolsillos(con, max_por_replica, parecido)
    g = cmp.grupos
    medias = cmp.grupos_media([i for i, _ in con]) if g["varios"] else []
    cab = ["Residues"] + [nombres[i] for i, _ in con] + [etiqueta for etiqueta, _ in medias] + ["What is there"]

    def celda(b, numero=True):
        """'#3: 245 Å³, open 91 %' (un bolsillo seguido), '#6: region 68 Å³' (no seguido). Un sitio, sin el número"""
        if b is None:
            return "-"
        n = f"#{b['id']}: " if numero else ""
        if b.get("seguido") and b.get("volumen_frame"):
            return e(f"{n}{b['volumen_frame']['media']:.0f} Å³, open {100 * b['abierto']:.0f} %")
        return e(f"{n}region {b['volumen']:.0f} Å³") if b.get("puntos") else "never a pocket"

    def celdas_media(por_replica):
        """La media de cada grupo de una fila ({réplica: bolsillo o sitio}): '245 ± 30 Å³, open 85 ± 10 % (3/3)' con
        las réplicas que lo siguen frame a frame, 'region 68 ± 5 Å³ (2/3)' si ninguna lo sigue (n/N: n réplicas en la
        media de las N del grupo). Una réplica sin ese bolsillo no entra (no es un volumen 0: puede no estar entre los
        mayores)"""
        res = []
        for _, ps in medias:
            bs = [por_replica.get(con[p][0]) for p in ps]
            seguidos = [b for b in bs if b and b.get("seguido") and b.get("volumen_frame")]
            regiones = [b for b in bs if b and b.get("puntos")]
            if seguidos:
                res.append(e(f"{media_sd([b['volumen_frame']['media'] for b in seguidos], 0)} Å³, open "
                             f"{media_sd([100 * b['abierto'] for b in seguidos], 0)} % ({len(seguidos)}/{len(ps)})"))
            elif regiones:
                res.append(e(f"region {media_sd([b['volumen'] for b in regiones], 0)} Å³ "
                             f"({len(regiones)}/{len(ps)})"))
            else:
                res.append("never a pocket" if any(bs) else "-")
        return res

    def que_hay(por_replica):
        """La columna What is there de una fila: con estados o proyectos, una línea por grupo"""
        presentes = [(i, por_replica[i]) for i, _ in con if por_replica.get(i)]
        if not g["varios"]:
            return e(ocupacion_fila([b for _, b in presentes]) or "-")
        por = {}
        for i, b in presentes:
            por.setdefault(g["grupo"][i], []).append(b)
        return "<br>".join(f"{e(grupo)}: {e(ocupacion_fila(bs) or '-')}" for grupo, bs in por.items()) or "-"

    # Los sitios de --site, por su nombre (los mismos en todas las réplicas si salen del mismo makep.conf)
    cuerpo = ""
    nombres_sitio = list(dict.fromkeys(x["nombre"] for _, d in con for x in d.get("sitios") or []))
    for nombre in nombres_sitio:
        por_replica = {i: next((x for x in d.get("sitios") or [] if x["nombre"] == nombre), None) for i, d in con}
        definicion = next(x["definicion"] for x in por_replica.values() if x)
        cuerpo += ("<tr>" + "".join(f"<td>{x}</td>" for x in
                                    [e(f"Site {nombre}" + (f" ({definicion})" if definicion != nombre else ""))]
                                    + [celda(por_replica[i], numero=False) for i, _ in con]
                                    + celdas_media(por_replica) + [que_hay(por_replica)]) + "</tr>")
    for fila in filas[:max_filas]:
        celdas = [e(residuos_fila(fila))]
        for i, _ in con:
            celdas.append(celda(fila.get(i)))
        celdas += celdas_media(fila) + [que_hay(fila)]
        cuerpo += "<tr>" + "".join(f"<td>{x}</td>" for x in celdas) + "</tr>"
    # el motor de cada réplica (mdpocket o el de makep, --engine): sus volúmenes no se comparan entre sí
    motores = {}
    for i, d in con:
        motores.setdefault(d.get("motor") or "mdpocket", []).append(nombres[i])
    que_mide = {"mdpocket": "open = % of the frames with an alpha sphere there",
               "makep": "the space a 1.4 Å probe reaches in its region, open = % of the frames in which part of it is "
                        "a pocket"}
    notas = ["Pockets matched between replicas by their residues (the same pocket if they share "
             f"{100 * parecido:.0f} % of them). #n = its number in that replica. Volume: mean per frame of the followed "
             "pockets (" + ". ".join((f"{m}: " if len(motores) > 1 else "") + que_mide[m] for m in sorted(motores))
             + "), region: grid points in a pocket in at least the frequency of the analysis."]
    if len(motores) > 1:
        notas.append("Warning: not all the replicas use the same engine ("
                     + ". ".join(f"{'the makep engine' if m == 'makep' else m}: {', '.join(n)}"
                                 for m, n in sorted(motores.items()))
                     + "): their volumes and open % are not comparable (makep submit-pockets --engine).")
    if medias:
        notas.append("Mean columns: for each state or project, the mean ± SD over its replicas of the volume per frame "
                     "and of the % of the frames open (n/N: n of its N replicas follow that pocket frame by frame, a "
                     "replica without it does not count as 0). Region: none of them follows it, the mean of its "
                     "region.")
    notas.append("What is there: what fills each pocket (lipids, ligands with --ligands remove) or is next to it, as "
                 "in the report of each replica, with the mean over the replicas where it is so and in how many of "
                 "the replicas with that pocket (2/3)" + (", one line per state or project" if g["varios"] else "") + ".")
    if nombres_sitio:
        notas.append("Site rows: the sites of --site, by their name (volume per frame and % of the frames open). If "
                     "the same name has another definition in a replica, its row mixes them: see the report of each.")
    if len(filas) > max_filas:
        notas.append(f"{len(filas) - max_filas} more pockets in pockets_results/ of each replica.")
    # el tramo en ns y el stride de los metadatos (tramos_meta), no el texto de --range
    tramos_p = compare.tramos_meta([carpetas[i] for i, _ in con], [str(i) for i, _ in con], "pockets_results")
    params = {(tramos_p.get(str(i)), d.get("frecuencia"), d.get("ligandos")) for i, d in con}
    if len(params) > 1:
        notas.append("Warning: not all the replicas use the same range, stride, frequency or ligands option.")
    sin = [n for n, d in zip(nombres, datos) if not d]
    if sin:
        notas.append(f"No pockets analysis: {', '.join(sin)}.")
    return ("<h2>Pockets</h2>"
            + envoltura_tabla(cab, cuerpo) + "".join(f"<p class='nota'>{e(n)}</p>" for n in notas))


# Lo que compare da de cada bolsillo emparejado con el motor de makep: (título, clave en el summary.json de pockets,
# escala, decimales). De un resumen por frame (un dict), su media; de un número, él
DESCRIPTORES_MOTOR = [("Apolar (%)", "fraccion_apolar", 100, 0), ("Depth max (Å)", "profundidad_max", 1, 1),
                      ("Enclosure (%)", "encierro", 100, 0), ("Waters", "aguas", 1, 1), ("Dry (%)", "seco", 100, 0),
                      ("Unpaired donors", "donadores_sin_pareja", 1, 1),
                      ("Unpaired acceptors", "aceptores_sin_pareja", 1, 1),
                      ("Openings", "aperturas", 1, 0), ("Joined (%)", "fusionado", 100, 0)]


def valor_motor(b, clave, escala=1):
    """El valor de un descriptor del motor de un bolsillo o sitio (summary.json de pockets), o None"""
    v = b.get(clave)
    if isinstance(v, dict):
        v = v.get("media")
    return None if v is None or isinstance(v, bool) else v * escala


def tabla_motor_pockets(cmp, max_por_replica=10, max_filas=12, parecido=0.3, tabla=piezas.tabla):
    """Cómo es cada sitio y bolsillo emparejado (las filas de tabla_pockets, en su orden) con el motor de makep: de
    cada descriptor de DESCRIPTORES_MOTOR, la media ± SD en las réplicas del motor que lo tienen (n/N, N las del motor),
    con estados o proyectos una línea por grupo. '' sin réplicas del motor"""
    carpetas = cmp.carpetas
    datos = summaries_pockets(carpetas)
    con = [(i, d) for i, d in enumerate(datos) if d]
    g = cmp.grupos
    grupos = {}
    for i, d in con:
        if d.get("motor") == "makep":
            grupos.setdefault(g["grupo"][i] if g["varios"] else None, []).append(i)
    if not grupos:
        return ""

    def celda(por_replica, clave, escala, decimales):
        lineas = []
        for grupo, ids in grupos.items():
            v = [valor_motor(por_replica[i], clave, escala) for i in ids if por_replica.get(i)]
            v = [x for x in v if x is not None]
            lineas.append(e((f"{grupo}: " if grupo is not None else "")
                            + (f"{media_sd(v, decimales)} ({len(v)}/{len(ids)})" if v else "-")))
        return "<br>".join(lineas)
    filas = []
    for nombre in dict.fromkeys(x["nombre"] for _, d in con for x in d.get("sitios") or []):
        por_replica = {i: next((x for x in d.get("sitios") or [] if x["nombre"] == nombre), None) for i, d in con}
        filas.append((f"Site {nombre}", por_replica))
    filas += [(residuos_fila(f), f) for f in emparejar_bolsillos(con, max_por_replica, parecido)[:max_filas]]
    del_motor = {i for ids in grupos.values() for i in ids}
    cuerpo = [[e(etiqueta)] + [celda(por_replica, clave, escala, dec) for _, clave, escala, dec in DESCRIPTORES_MOTOR]
              for etiqueta, por_replica in filas if any(por_replica.get(i) for i in del_motor)]
    if not cuerpo:
        return ""
    return ("<h3>Pockets with the makep engine</h3>"
            + tabla(["Residues"] + [t for t, *_ in DESCRIPTORES_MOTOR], cuerpo,
                    numericas=tuple(range(1, len(DESCRIPTORES_MOTOR) + 1)))
            + "<p class='nota'>" + e(
                "The sites and pockets of the table above (the same rows) with the makep engine: the mean ± SD over "
                "the replicas of the engine that have it (n/N: N replicas of the engine"
                + (" in that state or project" if g["varios"] else "") + ") of its mean per frame. Apolar: of the "
                "surface that faces it. Depth max: from the outside. Enclosure: the part of its border that is wall. "
                "Waters: in it. Dry: frames with space and no water. Unpaired donors and acceptors: hydrogen bond "
                "donors and acceptors that face it without a hydrogen bond to another atom the engine sees. Openings: "
                "with hysteresis. Joined: frames in which it is one pocket with another. The report of each replica "
                "has the rest") + ".</p>")


def nodo_global(i, j, k):
    """Un nodo (i, j, k) de la rejilla global como un entero (las claves de leer_mapa_dx: una tupla ocupa más)"""
    return ((i + (1 << 19)) << 40) | ((j + (1 << 19)) << 20) | (k + (1 << 19))


def leer_mapa_dx(ruta):
    """Los puntos que no son 0 de un mapa .dx del motor de bolsillos (freq_grid.dx) en la rejilla global -> (paso,
    {nodo_global(i, j, k): valor}), o None. Sin numpy (el portal): una línea de tres ceros no se lee"""
    try:
        with open(ruta) as f:
            forma, origen, paso = None, None, []
            for linea in f:
                if linea.startswith("object 1"):
                    forma = [int(x) for x in linea.split()[-3:]]
                elif linea.startswith("origin"):
                    origen = [float(x) for x in linea.split()[1:4]]
                elif linea.startswith("delta"):
                    paso.append(max(abs(float(x)) for x in linea.split()[1:4]))
                elif linea.startswith("object 3"):
                    break
            if not forma or not origen or len(paso) != 3:
                return None
            base = [int(round(o / p)) for o, p in zip(origen, paso)]
            nyz, nz = forma[1] * forma[2], forma[2]
            valores, n = {}, 0
            for linea in f:
                if linea[:1].isalpha():
                    break
                if linea == "0.000 0.000 0.000\n":
                    n += 3
                    continue
                for x in linea.split():
                    v = float(x)
                    if v:
                        i, r = divmod(n, nyz)
                        valores[nodo_global(base[0] + i, base[1] + r // nz, base[2] + r % nz)] = v
                    n += 1
            return tuple(paso), valores
    except (OSError, ValueError, IndexError, ZeroDivisionError):
        return None


def similitud_mapas(a, b):
    """El Tanimoto con pesos (Σ min / Σ max) de dos mapas {nodo: valor}: 1 el mismo mapa, 0 nada en común"""
    if len(a) > len(b):
        a, b = b, a
    comun = sum(min(v, b[k]) for k, v in a.items() if k in b)
    total = sum(a.values()) + sum(b.values()) - comun
    return comun / total if total > 0 else None


def tabla_mapas_pockets(cmp, maximo=12, tabla=piezas.tabla):
    """Lo que se parecen los mapas de frecuencia del motor de makep de cada par de réplicas (similitud_mapas), solo
    entre las alineadas a lo mismo (el "alineado" de su summary.json: sus mapas en los mismos puntos de la rejilla
    global), con la media de los pares de cada estado o proyecto. '' con menos de dos réplicas del motor"""
    carpetas, nombres = cmp.carpetas, cmp.nombres
    datos = summaries_pockets(carpetas)
    motor = [i for i, d in enumerate(datos) if d and d.get("motor") == "makep"]
    if len(motor) < 2:
        return ""
    if len(motor) > maximo:
        return (f"<p class='nota'>The frequency maps of the makep engine are not compared: more than {maximo} "
                "replicas.</p>")
    mapas = {}
    for i in motor:
        if datos[i].get("alineado"):
            m = leer_mapa_dx(os.path.join(carpetas[i], "pockets_results", "freq_grid.dx"))
            if m:
                mapas[i] = m
    pares = {}
    for k, i in enumerate(motor):
        for j in motor[k + 1:]:
            if i in mapas and j in mapas and datos[i]["alineado"] == datos[j]["alineado"] \
                    and mapas[i][0] == mapas[j][0]:
                pares[(i, j)] = similitud_mapas(mapas[i][1], mapas[j][1])
    if not any(v is not None for v in pares.values()):
        return ("<p class='nota'>The frequency maps of the makep engine are not compared: no two replicas have their "
                "full trajectory aligned to the same reference (fulltraj), or their freq_grid.dx is missing.</p>")

    def valor(i, j):
        v = pares.get((min(i, j), max(i, j)))
        return "1" if i == j else (e(f"{v:.2f}") if v is not None else "-")
    cuerpo = [[e(nombres[i])] + [valor(i, j) for j in motor] for i in motor]
    g = cmp.grupos
    por = {}
    for (i, j), v in pares.items():
        if v is not None and (not g["varios"] or g["grupo"][i] == g["grupo"][j]):
            por.setdefault(g["grupo"][i] if g["varios"] else None, []).append(v)
    medias = "; ".join((f"{grupo} " if grupo is not None else "") + f"{statistics.mean(v):.2f} ({len(v)} pair"
                       + ("s" if len(v) > 1 else "") + ")" for grupo, v in por.items())
    return ("<h3>How alike the pocket maps of the replicas are</h3>"
            + tabla(["Replica"] + [nombres[i] for i in motor], cuerpo, numericas=tuple(range(1, len(motor) + 1)))
            + "<p class='nota'>" + e(
                "The frequency maps of the makep engine (the fraction of the frames in which each point of the common "
                "grid is in a pocket) compared point by point: the weighted Tanimoto, the sum of the smaller value "
                "over the sum of the larger, 1 the same map. Only between replicas with the same grid step whose full "
                "trajectories are aligned to the same reference (fulltraj: the same file or the same --super-ref): "
                "their maps are on the same points (-: not). Replicas that sample the same pockets give alike maps: a "
                "low value between replicas of one state says they have not converged."
                + (f" Mean of the pairs{' within each state or project' if g['varios'] else ''}: {medias}."
                   if medias else "")) + "</p>")


def curvas_sitios(cmp):
    """Las dos curvas de cada sitio de --site (pockets_results/summary.json), con una línea por réplica: el volumen
    que es bolsillo en al menos cada nivel de frecuencia y la parte de los frames con al menos cada volumen. Los sitios
    por su nombre: si la definición no es la misma en todas, se dice"""
    carpetas, nombres = cmp.carpetas, cmp.nombres
    datos = []
    for c in carpetas:
        try:
            with open(os.path.join(c, "pockets_results", "summary.json")) as f:
                datos.append(json.load(f))
        except (OSError, ValueError):
            datos.append(None)
    nombres_sitio = list(dict.fromkeys(x["nombre"] for d in datos if d for x in d.get("sitios") or []
                                       if x.get("curva_niveles")))
    partes = []
    for k, nombre in enumerate(nombres_sitio):
        por = [(i, next((x for x in d.get("sitios") or [] if x["nombre"] == nombre and x.get("curva_niveles")),
                        None)) for i, d in enumerate(datos) if d]
        por = [(i, x) for i, x in por if x]
        definiciones = sorted({x.get("definicion") or "" for _, x in por})
        # el cartel en los niveles calculados (al 67 % daba el volumen del 65 % rotulado 67 %) y con lo guardado
        niveles = {p["nivel"] for _, x in por for p in x["curva_niveles"]}
        partes.append(grafico_lineas(
            f"sitio_nivel_{k}", f"Site {nombre}: volume in a pocket in at least that fraction of the frames",
            "Frequency level", "Volume (Å³)",
            [(nombres[i], cmp.estilo(i), [p["nivel"] for p in x["curva_niveles"]],
              [p["volumen"] for p in x["curva_niveles"]],
              [f"in {len(p['partes'])} parts" if len(p.get("partes") or []) > 1 else "" for p in x["curva_niveles"]])
             for i, x in por],
            rotulos={v: f"Frequency ≥ {100 * v:g} %" for v in niveles}, unidad="Å³"))
        volumenes = {p["volumen"] for _, x in por for p in x.get("curva_volumen") or []}
        partes.append(grafico_lineas(
            f"sitio_volumen_{k}", f"Site {nombre}: frames with at least that volume",
            "Volume per frame (Å³)", "Frames (%)",
            [(nombres[i], cmp.estilo(i), [p["volumen"] for p in x["curva_volumen"]],
              [100 * p["fraccion"] for p in x["curva_volumen"]],
              [f"{p['frames']}/{p['de']} frames" if p.get("de") else "" for p in x["curva_volumen"]])
             for i, x in por if x.get("curva_volumen")],
            rotulos={v: f"Volume ≥ {v:g} Å³" for v in volumenes}, unidad="%"))
        if len(definiciones) > 1:
            partes.append("<p class='nota'>" + e(f"Site {nombre} has another definition in some replica ("
                                                 + " / ".join(definiciones) + "): its curves are not of the same "
                                                 "site") + ".</p>")
    if not partes:
        return ""
    return ("<h3>Sites: how much space and how often</h3><p class='nota'>" + e(
        "For each site of --site, one line per replica. Left: the volume of the site that is in a pocket in at least "
        "that fraction of the frames (the same points of the site at every level). Right: the % of the frames in "
        "which its volume (with mdpocket, fpocket's and 0 when closed. With the makep engine, the space a 1.4 Å "
        "probe reaches in it) is at least that value. The numbers are in "
        "pockets_results/curves_level.csv and curves_volume.csv of each replica") + ".</p>" + "".join(partes))


def tabla_compare(cmp, tabla=piezas.tabla):
    """La sección de los bolsillos en makep compare (y en el report del proyecto): los bolsillos emparejados, los
    descriptores del motor, el parecido de los mapas y las curvas de cada sitio. tabla: la de compare (las pruebas
    ponen otra)"""
    return (tabla_pockets(cmp) + tabla_motor_pockets(cmp, tabla=tabla) + tabla_mapas_pockets(cmp, tabla=tabla)
            + curvas_sitios(cmp))


def _siguio(m):
    """True si el análisis de esos metadatos siguió frame a frame algún bolsillo o sitio (su summary.json, el
    "resumen" de los metadatos: metodos_proyecto.CON_RESUMEN). Sin summary.json, por sus opciones (--pockets, --site)"""
    r = m.get("resumen")
    if r:
        return bool(r.get("seguidos") or any(x.get("seguido") for x in r.get("sitios") or []))
    o = m.get("opciones") or {}
    return bool(o.get("bolsillos") or o.get("sitios") or o.get("sitios_puntos"))


# Los valores por defecto del motor de makep (motor_bolsillos.DEFECTOS, que el portal no puede importar: numpy y
# scipy; unit.py comprueba que son los mismos) y el nombre allí de cada opción (pockets.VALORES_MOTOR)
_DEFECTOS_MOTOR = {"paso": 0.5, "sonda": 1.4, "sonda_grande": 3.0, "recorte": 1.0, "min_vol_frame": 10.0,
                   "min_vol_bolsillo": 30.0, "frecuencia_ampliada": 0.10}
_OPCIONES_MOTOR = {"grid_step": "paso", "probe": "sonda", "large_probe": "sonda_grande", "trim": "recorte",
                   "min_frame_volume": "min_vol_frame", "min_pocket_volume": "min_vol_bolsillo",
                   "expanded_frequency": "frecuencia_ampliada", "open_volume": "abre", "close_volume": "cierra"}
# las opciones cuyo valor ya dice la frase del motor en methods.txt (las demás, en "changed from the defaults")
_OPCIONES_EN_LA_FRASE = {"grid_step", "probe", "large_probe", "trim", "open_volume", "close_volume"}


def _valores_motor(m):
    """Los valores que usó el motor de makep en la réplica de esos metadatos: los de su summary.json (el "resumen",
    motor_parametros); sin él, los por defecto con los de sus opciones (--probe...), y abre y cierra como en
    motor_bolsillos.configurar (sin --open-volume, el tamaño mínimo del bolsillo; sin --close-volume, el del frame)"""
    mp = (m.get("resumen") or {}).get("motor_parametros")
    if mp:
        return mp
    v = dict(_DEFECTOS_MOTOR)
    for k, x in ((m.get("opciones") or {}).get("valores_motor") or {}).items():
        if k in _OPCIONES_MOTOR and x is not None:
            v[_OPCIONES_MOTOR[k]] = float(x) / (100.0 if k == "expanded_frequency" else 1.0)
    v.setdefault("abre", v["min_vol_bolsillo"])
    v.setdefault("cierra", v["min_vol_frame"])
    return v


def parrafo_metodos(ms, n, cita):
    """Las frases de methods.txt de pockets (metodos_proyecto.texto_analisis las junta en el orden de
    ORDEN_PARRAFOS): ms, sus [(réplica, metadatos)]; n, las réplicas del proyecto; cita(clave), su referencia"""
    frases = []
    # el motor de cada réplica (--engine): mdpocket, o el de makep (motor_bolsillos.py)
    motores = [m or "mdpocket" for m in _opcion(ms, "motor")]
    con = []
    if "mdpocket" in motores:
        con.append(f"mdpocket{cita('mdpocket')}")
    if "makep" in motores:
        # los valores que usó el motor en cada réplica (no los de por defecto: con --probe 1.2 decía 1.4 Å, y con
        # --min-pocket-volume 50 abría a 30 Å³ en vez de a 50)
        vm = [_valores_motor(m) for _, m in ms if (m.get("opciones") or {}).get("motor") == "makep"]

        def v(clave):
            """El valor de esa clave en las réplicas del motor ('1.2 or 1.4' si no es el mismo en todas)"""
            vistos = []
            for x in vm:
                if x.get(clave) is not None and float(x[clave]) not in vistos:
                    vistos.append(float(x[clave]))
            return " or ".join(f"{x:g}" for x in vistos)
        con.append(f"the grid engine of makep (the two-probe scheme of KVFinder{cita('pykvfinder')} on a "
                   f"{v('paso')} Å grid: the space that a probe of {v('sonda')} Å reaches and one of "
                   f"{v('sonda_grande')} Å coming from outside does not, more than {v('recorte')} Å from where that "
                   f"one reaches, with the van der Waals radii of Bondi{cita('bondi')} and 1.10 Å for hydrogen"
                   f"{cita('rowland')}; every pocket followed, its volume per frame the space the small probe reaches "
                   f"in its region, with the solvent accessible surface of the atoms that face it{cita('shrake')} and "
                   f"its apolar part, the Kyte and Doolittle hydropathy of their side chains{cita('kyte')}, the charge "
                   "of the residues from the topology, its depth, mouths, radius of gyration and buriedness, and the "
                   "waters and ions in it from the chunks of the production fitted to the full trajectory; open with "
                   f"hysteresis, when {v('abre')} Å³ of its region are a pocket, until less than {v('cierra')} Å³ "
                   "are, with the frames in which two pockets are one, and the correlation of the volumes of each "
                   f"pair with the effective number of frames from their autocorrelations{cita('bretherton')})")
    # los valores del motor cambiados con sus opciones que no salen en la frase (los tamaños mínimos y la frecuencia de
    # la región ampliada), y los lípidos como pared (--lipids wall)
    cambiados = sorted({f"{k.replace('_', ' ')} {x:g}" for v in _opcion(ms, "valores_motor") if v
                        for k, x in v.items() if k not in _OPCIONES_EN_LA_FRASE})
    lipidos = "wall" in _opcion(ms, "lipidos")
    # seguidos frame a frame: solo si el job siguió algún bolsillo o sitio (su summary.json, CON_RESUMEN). Antes lo
    # decía siempre, y mdpocket sin --pockets no sigue ninguno
    seguidas = [rep for rep, m in ms if _siguio(m)]
    como = "detected and followed" if len(seguidas) == len(ms) else "detected"
    frases.append(f"Pockets were {como} along the trajectory with " + " or ".join(con)
                  + (" depending on the replica" if len(con) > 1 else "") + f"{_sobre(ms, n)}"
                  + (f", with the values of the engine changed from the defaults ({', '.join(cambiados)})"
                     if cambiados else "")
                  + (", the lipids taken as part of the structure" if lipidos else "") + ".")
    if not seguidas:
        frases.append("No pocket was followed frame by frame.")
    elif len(seguidas) < len(ms):
        frases.append("They were followed frame by frame only in " + (", ".join(seguidas[:-1]) + " and " + seguidas[-1]
                                                                      if len(seguidas) > 1 else seguidas[0]) + ".")
    return frases
