# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
La membrana (el job membrane: membrane_results/summary.json) en makep report y makep compare: el grosor, el área por
lípido, el orden y el perfil radial alrededor
de la proteína, con sus curvas; en compare, la media de cada réplica. Antes vivía en report.py y compare.py. Solo
biblioteca estándar (portal, Python 3.7).
"""

import glob
import os
import statistics

import compare
import graficos
import piezas
from piezas import (cifra_error, cuerpo_tabla, envoltura_tabla, figuras_job, media_error, media_sd, nota_sin_meseta,
                    plegable, tabla, texto_error)
from metodos_proyecto import _opcion, _sobre
from tema import e
from utils import leer_json

# El aviso del área por lípido de la caja, en el report de una réplica y bajo la tabla de varias (al lado de la de
# Voronoi, sin él, las dos parecían la misma medida)
NOTA_APL_CAJA = ("Area per lipid of the box: Lx·Ly over the lipids of the leaflet (with a protein it overestimates "
                 "it).")


def seccion():
    """Grosor, área por lípido (caja y Voronoi) y orden de las colas (membrane_results/summary.json)"""
    datos = leer_json("membrane_results/summary.json", tipo=dict)
    if datos is None:
        return ""
    lipidos = datos.get("lipidos", {})
    partes = ["<h2 id='membrane'>Membrane</h2>",
              "<p class='nota'>From the chunks (the full trajectory is aligned on the protein, which tilts the "
              "membrane). Leaflets by the z of each head (its P, or its O in a sterol) against the centre of the "
              f"bilayer. Thickness: P–P. {NOTA_APL_CAJA} Voronoi: the area of each lipid in its leaflet, the protein "
              "CA in that leaflet taking theirs. S<sub>CD</sub> = ⟨(3cos²θ − 1)/2⟩ of each C–H against z. ± = error "
              "of the mean (blocks).</p>"]
    filas = [("Lipids (upper / lower)", e(", ".join(f"{s} {n['arriba']} / {n['abajo']}" for s, n in lipidos.items()))),
             ("Thickness (P–P)", e(media_error(datos.get("grosor"), 2, " Å"))),
             ("Area per lipid, box (upper)", e(media_error((datos.get("apl_caja") or {}).get("arriba"), 1, " Å²"))),
             ("Area per lipid, box (lower)", e(media_error((datos.get("apl_caja") or {}).get("abajo"), 1, " Å²")))]
    for s, d in (datos.get("apl_voronoi") or {}).items():
        lados = " · ".join(f"{lado} {d[k]['media']:.1f} ± {d[k]['sd']:.1f}" for k, lado in
                           (("arriba", "upper"), ("abajo", "lower")) if d.get(k))
        filas.append((f"Area per lipid, Voronoi ({e(s)})",
                      e(media_error(d.get("ambas"), 1, " Å²")) + (f" <span class='nota'>({e(lados)}, ± sd of the "
                                                                    f"lipids)</span>" if lados else "")))
    if datos.get("cambios_de_hoja"):
        filas.append(("Lipids in another leaflet at the end", e(str(datos["cambios_de_hoja"]))))
    filas += filas_radial(datos.get("radial"))
    partes.append(tabla(None, filas))
    orden = datos.get("orden") or []
    if orden:
        colas = list(dict.fromkeys(o["cola"] for o in orden))
        por_pos = {}
        for o in orden:
            por_pos.setdefault(o["posicion"], {})[o["cola"]] = o["scd"]
        filas_o = [(e(str(p)),) + tuple(e(f"{-por_pos[p][c]:.3f}") if c in por_pos[p] else "-" for c in colas)
                   for p in sorted(por_pos)]
        partes.append(plegable("Order parameter of each carbon (−S_CD)",
                               tabla(["Carbon"] + colas, filas_o, numericas=tuple(range(1, len(colas) + 1)))))
    partes.append(curvas_membrana(orden))
    partes.append(curvas_radial(datos.get("radial")))
    partes.append(figuras_job(sorted(glob.glob("plots_membrane/*.png")),
                              ("membrane_thickness", "membrane_apl", "membrane_order", "membrane_radial")))
    return "".join(partes)


def _rango_anillo(a):
    """'r 15–20 Å' de un anillo del perfil radial"""
    return f"r {a['r'][0]:g}–{a['r'][1]:g} Å"


def filas_radial(radial):
    """Las filas del perfil radial alrededor de la proteína en la tabla de la membrana (summary.json de membrane, la
    versión 3): de qué lado está la proteína y el grosor en el anillo junto a ella y en el de fuera. [] sin él (un
    análisis de antes o sin proteína)"""
    if not radial:
        return []
    filas = [("Protein side", e(f"{100 * radial['ca_arriba']:.0f} % of its CA above the bilayer midplane"))]
    anillos = radial.get("anillos") or []
    if radial.get("cerca") is None:
        return filas + [("Thickness around the protein", e("no ring with P in both leaflets in half of the frames"))]
    for clave, nombre in (("cerca", "next to the protein"), ("lejos", "in the outer ring")):
        a = anillos[radial[clave]]
        filas.append((f"Thickness {nombre} ({e(_rango_anillo(a))})", e(media_error(a.get("grosor"), 2, " Å"))))
    return filas


def curvas_radial(radial):
    """El perfil radial alrededor de la proteína, interactivo: la z de los P de cada hoja respecto al plano medio de la
    bicapa y el grosor P–P, anillo a anillo, con su error y sus P por frame en el cartel"""
    anillos = (radial or {}).get("anillos") or []
    if not anillos:
        return ""
    centros = [(a["r"][0] + a["r"][1]) / 2 for a in anillos]
    rotulos = {c: _rango_anillo(a) for c, a in zip(centros, anillos)}

    def serie(nombre, slot, clave, n=None):
        puntos = [(c, a[clave], a.get(n)) for c, a in zip(centros, anillos) if a.get(clave)]
        notas = [texto_error(d["error"] if d.get("error") is not None else d.get("sd") or 0, d.get("meseta"), 2, " Å")
                 + (f" · {k:g} P per frame" if k is not None else "") for _, d, k in puntos]
        return (nombre, slot, [c for c, _, _ in puntos], [d["media"] for _, d, _ in puntos], notas)

    nota = ("<p class='nota'>Radial profile: each frame, the protein axis (the centre of its CA in xy) and, in rings "
            f"of {radial.get('ancho', 5):g} Å around it (in xy with the periodic box, up to half the shorter side of "
            "the box), the mean height of the P of each leaflet against the bilayer midplane and their P–P distance. "
            "A thinner bilayer, or a leaflet that bends, next to the protein shows here. Next to the protein: the "
            f"first ring with P in both leaflets in at least {100 * radial.get('fraccion', 0.5):.0f} % of the frames "
            "(the inner ones can be empty under the protein). ± = error of the mean (blocks).</p>")
    figuras = [graficos.grafico_lineas("mem_radial_z", "Height of the P around the protein", "distance from the "
                                      "protein axis (Å)", "z of the P (Å)",
                                      [serie("upper leaflet", 1, "z_arriba", "n_arriba"),
                                       serie("lower leaflet", 2, "z_abajo", "n_abajo")],
                                      y_desde_cero=False, rotulos=rotulos, ancho=560, alto=320),
               graficos.grafico_lineas("mem_radial_grosor", "Thickness around the protein (P–P)", "distance from "
                                      "the protein axis (Å)", "thickness (Å)", [serie("P–P", 3, "grosor")],
                                      y_desde_cero=False, rotulos=rotulos, ancho=560, alto=320)]
    figuras = [f for f in figuras if f]
    return nota + (f"<div class='par'>{''.join(figuras)}</div>" if figuras else "")


def curvas_membrana(orden):
    """El grosor y el área por lípido en el tiempo y el perfil de orden de cada cola, interactivos, desde
    membrane_results/ (antes, solo las PNG del job)"""
    figuras = []
    x, y = compare.leer_dat("membrane_results/thickness.dat", 0, 1)
    eje = "time (ns)" if "time_ns" in graficos.cabecera_dat("membrane_results/thickness.dat") else "frame"
    if y:
        figuras.append(graficos.grafico_lineas("mem_grosor", "Bilayer thickness (P–P)", eje, "thickness (Å)",
                                              [("P–P", 1, x, y)], y_desde_cero=False, ancho=560, alto=320))
    cab = graficos.cabecera_dat("membrane_results/apl.dat").split()
    series = []
    for k, nombre in enumerate(cab):
        if k < 3:
            continue  # tiempo, Lx, Ly
        xs, ys = compare.leer_dat("membrane_results/apl.dat", 0, k)
        etiqueta = {"apl_box_upper": "box, upper", "apl_box_lower": "box, lower"}.get(
            nombre, nombre.replace("voronoi_", "") + " (Voronoi)")
        if ys:
            series.append((etiqueta, len(series) + 1, xs, ys))
    if series:
        figuras.append(graficos.grafico_lineas("mem_apl", "Area per lipid", eje, "area (Å²)", series,
                                              y_desde_cero=False, ancho=560, alto=320))
    if orden:
        colas = list(dict.fromkeys(o["cola"] for o in orden))
        series_o = []
        for k, c in enumerate(colas, start=1):
            puntos = sorted((o["posicion"], -o["scd"]) for o in orden if o["cola"] == c)
            series_o.append((c, k, [p for p, _ in puntos], [v for _, v in puntos]))
        posiciones = sorted({o["posicion"] for o in orden})
        figuras.append(graficos.grafico_lineas("mem_orden", "Order parameter of each tail", "carbon", "−S_CD",
                                              series_o, rotulos={p: f"C{p}" for p in posiciones},
                                              ancho=560, alto=320))
    figuras = [f for f in figuras if f]
    return f"<div class='par'>{''.join(figuras)}</div>" if figuras else ""


def tabla_membrana(cmp):
    """La membrana de cada réplica: grosor, área por lípido (caja y Voronoi de cada especie) y el orden medio de
    cada cola (membrane_results/summary.json)"""
    carpetas, nombres = cmp.carpetas, cmp.nombres
    datos = compare.leer_resultados(carpetas, os.path.join("membrane_results", "summary.json"))
    con = [(i, n, d) for i, (n, d) in enumerate(zip(nombres, datos)) if d]
    if not con:
        return ""

    especies = list(dict.fromkeys(s for _, _, d in con for s in (d.get("apl_voronoi") or {})))
    colas = list(dict.fromkeys(o["cola"] for _, _, d in con for o in d.get("orden") or []))
    cab = (["Replica", "Thickness P–P (Å)", "APL box, upper/lower (Å²)"]
           + [f"APL {s} Voronoi (Å²)" for s in especies] + [f"⟨−S_CD⟩ {c}" for c in colas])
    filas, numeros = [], []
    for slot, nombre, d in con:
        caja = d.get("apl_caja") or {}
        fila = [cmp.muestra(slot) + e(nombre),
                e(cifra_error(d.get("grosor"), 2)),
                e(" / ".join(cifra_error(caja.get(k), 1) for k in ("arriba", "abajo")))]
        fila += [e(cifra_error((d.get("apl_voronoi") or {}).get(s, {}).get("ambas"), 1)) for s in especies]
        num = [(d.get("grosor") or {}).get("media")] + [(caja.get(k) or {}).get("media") for k in ("arriba", "abajo")]
        num += [((d.get("apl_voronoi") or {}).get(s, {}).get("ambas") or {}).get("media") for s in especies]
        for c in colas:
            v = [-o["scd"] for o in d.get("orden") or [] if o["cola"] == c]
            fila.append(e(f"{statistics.mean(v):.3f}") if v else "-")
            num.append(statistics.mean(v) if v else None)
        filas.append(fila)
        numeros.append(num)
    n_rep = len(filas)
    for etiqueta, ps in cmp.grupos_media([i for i, _, _ in con]):
        col = [[numeros[p][k] for p in ps] for k in range(len(numeros[0]))]
        filas.append([e(etiqueta), e(media_sd(col[0])), e(media_sd(col[1], 1) + " / " + media_sd(col[2], 1))]
                     + [e(media_sd(c, 1)) for c in col[3:3 + len(especies)]]
                     + [e(media_sd(c, 3)) for c in col[3 + len(especies):]])
    deltas = cmp.filas_delta([i for i, _, _ in con], [[nm[k] for nm in numeros] for k in range(len(numeros[0]))],
                         [2, 1, 1] + [1] * len(especies) + [3] * len(colas))
    deltas = [d[:2] + [d[2] + " / " + d[3]] + d[4:] for d in deltas]  # arriba / abajo en una celda, como las demás
    filas += deltas
    cuerpo = cuerpo_tabla(filas, n_rep)
    notas = ["Each replica: mean ± block error of the mean ((SD): the SD per frame, without a block error). Mean rows: "
             "mean ± SD of the replica means. ⟨−S_CD⟩: the mean over the carbons of that tail (each carbon in the "
             "report of the replica).", NOTA_APL_CAJA] + cmp.nota_delta(deltas)  # (su columna está siempre)
    notas += compare.nota_tramos([carpetas[i] for i, _, _ in con], [n for _, n, _ in con], "membrane_results")
    sin = [n for n, d in zip(nombres, datos) if not d]
    if sin:
        notas.append(f"No membrane analysis: {', '.join(sin)}.")
    notas += nota_sin_meseta(filas[:n_rep])
    return ("<h2>Membrane</h2>"
            + envoltura_tabla(cab, cuerpo) + "".join(f"<p class='nota'>{e(n)}</p>" for n in notas)
            + tabla_membrana_radial(cmp, con))


def tabla_membrana_radial(cmp, con):
    """El perfil radial alrededor de la proteína de cada réplica (summary.json de membrane, la versión 3): de qué lado
    está la proteína y el grosor P–P en el anillo junto a ella y en el de fuera, y su diferencia. con: las
    [(posición, nombre, summary)] de tabla_membrana. '' si ninguna lo tiene"""
    filas, numeros, indices = [], [], []
    for slot, nombre, d in con:
        rd = d.get("radial")
        if not rd or rd.get("cerca") is None:
            continue
        cerca, lejos = rd["anillos"][rd["cerca"]], rd["anillos"][rd["lejos"]]
        g_c, g_l = cerca.get("grosor") or {}, lejos.get("grosor") or {}
        dif = (g_c["media"] - g_l["media"]) if g_c and g_l else None
        filas.append([cmp.muestra(slot) + e(nombre), e(f"{100 * rd['ca_arriba']:.0f} %"),
                      e(f"{cifra_error(g_c, 2)} (r {cerca['r'][0]:g}–{cerca['r'][1]:g})"),
                      e(f"{cifra_error(g_l, 2)} (r {lejos['r'][0]:g}–{lejos['r'][1]:g})"),
                      e(f"{dif:+.2f}" if dif is not None else "-")])
        numeros.append([g_c.get("media"), g_l.get("media"), dif])
        indices.append(slot)
    if not filas:
        return ""
    n_rep = len(filas)
    for etiqueta, ps in cmp.grupos_media(indices):
        col = [[numeros[p][k] for p in ps] for k in range(3)]
        filas.append([e(etiqueta), "", e(media_sd(col[0])), e(media_sd(col[1])), e(media_sd(col[2]))])
    cab = ["Replica", "Protein CA above the midplane", "P–P next to the protein (Å)", "P–P in the outer ring (Å)",
           "Next − outer (Å)"]
    notas = ["Radial profile around the protein axis (the centre of its CA in xy), in rings: next to the protein, the "
             "first ring with P in both leaflets in at least half of the frames, and the outer ring, the last such "
             "ring (up to half the shorter side of the box). r in Å. Each replica: mean ± block error of the mean. Mean "
             "rows: mean ± SD of the replica means. The rings of each replica, in its report."]
    notas += nota_sin_meseta(filas[:n_rep])
    return ("<h3>Membrane around the protein</h3>" + envoltura_tabla(cab, cuerpo_tabla(filas, n_rep))
            + "".join(f"<p class='nota'>{e(n)}</p>" for n in notas))


def tabla_compare(cmp, tabla=piezas.tabla):
    """La sección de la membrana en makep compare (y en el report del proyecto). tabla: la firma común del
    registro (estas tablas son de compare: envoltura_tabla)"""
    return tabla_membrana(cmp)


def parrafo_metodos(ms, n, cita):
    """Las frases de methods.txt de membrane (metodos_proyecto.texto_analisis las junta en el orden de
    ORDEN_PARRAFOS): ms, sus [(réplica, metadatos)]; n, las réplicas del proyecto; cita(clave), su referencia. El
    perfil radial, solo si alguna réplica tenía proteína (el "radial" de su summary.json, en el "resumen" de los
    metadatos: metodos_proyecto.CON_RESUMEN); cada cola de cada especie, desde la versión 2 del método"""
    por_especie = all((m.get("metodo") or 1) >= 2 for _, m in ms)
    frases = [("The bilayer was followed in the production chunks (the full trajectory is fitted to the protein, "
               "which tilts the membrane): each lipid was assigned to a leaflet by the height of its head (the mean "
               "of its phosphorus atoms, or its oxygen for cholesterol) relative to the bilayer center, and the "
               "thickness (the distance between the mean phosphorus heights of the two leaflets), the area per lipid "
               "(the box area over the lipids of each leaflet, and from a Voronoi tessellation of each leaflet on a "
               "periodic grid of about 1 Å in which the protein CA atoms take their share) and the order parameter "
               "S_CD = <3 cos²(θ) - 1>/2 of each carbon of the acyl chains"
               + (" (each chain of each lipid species apart)" if por_especie else "")
               + ", with θ the angle between each C-H bond and the membrane normal (z), were computed with "
               f"cpptraj{cita('cpptraj')} and numpy{_sobre(ms, n)}.")]
    if any((m.get("resumen") or {}).get("radial") for _, m in ms):
        anchos = " or ".join(f"{a:g}" for a in sorted({float(a) for a in _opcion(ms, "ancho_anillo") if a}))
        frases.append("With the protein in the membrane, the height of each leaflet and the thickness were also "
                      f"computed in rings{' of ' + anchos + ' Å' if anchos else ''} around the protein axis (the "
                      "center of its CA atoms in the membrane plane in each frame), each ring with its mean and "
                      "error over the frames in which it had lipids.")
    return frases
