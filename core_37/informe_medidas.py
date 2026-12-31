# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Las distancias, los ángulos y los diedros (el job measures: measures_results/summary.json) en makep report y makep
compare: su media con su error por bloques, las curvas, los
histogramas y las superficies de energía libre; en compare, la media de cada réplica y de cada estado. Antes vivía
en report.py y compare.py. Solo biblioteca estándar (portal, Python 3.7).
"""

import math
import os
import statistics

import compare
import graficos
import piezas
import tema
from piezas import cifra, cuerpo_tabla, envoltura_tabla, error_celda, nota_sin_meseta, plegable, tabla, texto_fel
from tema import e
from utils import NOMBRE_TIPO, leer_json, ruta_compat
from medidas_comun import UNIDAD_MEDIDA
from metodos_proyecto import _sobre


NOTA_RAMA = ("The angles of a dihedral are on the branch of their circular mean (within 180° of it), so one can pass "
             "±180°: 190° is −170°.")
NOTA_COLUMNA = ("The angles of a dihedral are on the branch of their circular mean, one branch for the whole column "
                "(with several groups, the one that leaves the fewest values more than 180° from the mean of their "
                "group), so one can pass ±180°: 190° is −170°.")
NOTA_UMBRAL = ("The threshold of a dihedral is checked on its value between −180° and 180°, not on this branch.")
NOTA_DELTA = ("The Δ of a dihedral is the shortest way round, so it can be 360° away from the subtraction of the two "
              "means printed.")


def notas_diedros(nota, diedros):
    """La nota de la rama de una tabla con diedros (diedros: sus medidas) y, si alguno tiene umbral, la de su %:
    measures.py compara el valor en (-180, 180], y "< -165: 50 %" junto a 170 – 190 se leía como imposible"""
    return ([nota] if diedros else []) + ([NOTA_UMBRAL] if any(m.get("umbral") for m in diedros) else [])


def en_rama(valor, media):
    """Un ángulo de un diedro en la rama de media, a 180° de ella como mucho: el mismo ángulo, sin vueltas de más"""
    return valor - 360.0 * math.floor((valor - media + 180.0) / 360.0)


def media_circular(valores):
    """La media circular de unos ángulos, en (-180, 180]"""
    return math.degrees(math.atan2(sum(math.sin(math.radians(x)) for x in valores) / len(valores),
                                   sum(math.cos(math.radians(x)) for x in valores) / len(valores)))


def centro_columna(valores, partidas, ref):
    """El centro de la rama de un diedro en compare, uno para toda su columna (con uno por grupo, el mismo ángulo se
    leía a 360° en dos estados). valores y partidas: {grupo: [ángulos]}. Es la media circular de ref (o del primer
    grupo que lo tiene) si deja cada valor a 180° como mucho de la media de su grupo. Si no (un estado a media vuelta
    del otro: sus réplicas saldrían a 178 y -170), el corte entre dos ángulos de la columna que menos deja fuera y, a
    igual, el que deja las medias de los grupos a 180° como mucho de la de ref, como su Δ"""
    medias = {k: media_circular(v) for k, v in valores.items()}
    media_ref = medias.get(ref, next(iter(medias.values())))
    pares = [(x, medias[k]) for k in medias for x in valores[k] + partidas.get(k, [])]
    angulos = sorted({x % 360.0 for par in pares for x in par})
    huecos = sorted(((b - a, (a + b) / 2) for a, b in zip(angulos, angulos[1:] + [angulos[0] + 360.0])), reverse=True)
    # el centro de cada corte, en la vuelta en que la media de ref se lee como es
    centros = [media_ref] + [corte + 180.0 + media_ref - en_rama(media_ref, corte + 180.0) for _, corte in huecos]

    def fuera(centro):
        return (sum(abs(en_rama(x, centro) - en_rama(m, centro)) > 180.0 + 1e-6 for x, m in pares),
                sum(abs(en_rama(m, centro) - media_ref) > 180.0 + 1e-6 for m in medias.values()))
    return min(centros, key=fuera)


def desenrollar(valores, medida):
    """Diedros: cada valor a menos de 180° de la media (para dibujar sin saltos de 360°)"""
    if medida.get("tipo") != "diedro":
        return valores
    return [en_rama(v, medida["media"]) for v in valores]


def seccion():
    """Distancias/ángulos/diedros del job medidas: tabla y evolución (SVG) plegada, una gráfica por tipo"""
    datos = leer_json(ruta_compat("measures_results/summary.json"), tipo=dict)
    if datos is None:
        return ""
    medidas = datos.get("medidas", [])
    if not medidas:
        return ""
    partes = ["<h2 id='measures'>Distances, angles and dihedrals</h2>"]
    filas = []
    con_partida = any(m.get("partida") is not None or m.get("minimizada") is not None for m in medidas)
    for i, m in enumerate(medidas, start=1):
        u = m.get("unidad", "")
        err = error_celda(m.get("error"), m.get("meseta"))
        umbral = (f"{e(m['umbral'])} {u}: {m['pct_umbral']:.1f} %" if m.get("umbral") else "-")
        nombre = e(m["nombre"])
        if i <= 8:
            nombre = f'<span class="muestra" style="background:var(--serie-{i})"></span>{nombre}'
        fila = [f"<b>{nombre}</b>", e(NOMBRE_TIPO.get(m["tipo"], m["tipo"])),
                f"<span class='nota'>{e(' '.join(m['mascaras']))}</span>"]
        if con_partida:
            # en la rama de su media, como el mín y el máx: -170 junto a una media de 172 se leía como un giro
            fila += [e(f"{desenrollar([m[k]], m)[0]:.2f}") if m.get(k) is not None else "-"
                     for k in ("partida", "minimizada")]
        filas.append(fila + [e(f"{m['media']:.2f} ± {m['sd']:.2f} {u}"), err, e(f"{m['min']:.1f} – {m['max']:.1f}"),
                             umbral])
    cab = ["Measure", "Type", "Atoms"] + (["Start", "Minimized"] if con_partida else []) + [
        "Mean ± dev.", "Error of the mean", "Min – max", "Threshold (% of time)"]
    partes.append(tabla(cab, filas, numericas=tuple(range(3, len(cab)))))
    if con_partida:
        partes.append("<p class='nota'>Start: the structure of the build (the crystal or the model, before "
                      "minimizing). Minimized: the minimization the replicas start from.</p>")
    partes.append("<p class='nota'>Several atoms in a mask = their geometric centre. Dihedrals: circular mean "
                  "(−179° and 179° are 2° apart), and in the plot they are centred on their mean (a 180° dihedral "
                  "that oscillates shows up as 160–200° instead of jumping from 179 to −179). "
                  + "".join(n + " " for n in notas_diedros(NOTA_RAMA, [m for m in medidas if m["tipo"] == "diedro"]))
                  + "Block error of the mean, as in MM-GBSA.</p>")

    figuras = []

    def serie(i, m):  # (nombre, color, t, valores): t y valores de una misma lectura (compare.leer_dat)
        t, v = compare.leer_dat(ruta_compat("measures_results/measures.dat"), 0, i)
        return m["nombre"], i, t, desenrollar(v, m)
    for titulo, eje, tipos, grafico in (("Distances", "distance (Å)", ("distancia",), "med_dist"),
                                        ("Angles and dihedrals", "angle (°)", ("angulo", "diedro"), "med_ang")):
        series = [serie(i, m) for i, m in enumerate(medidas, start=1) if m["tipo"] in tipos and i <= 8]
        if series:
            figuras.append(graficos.grafico_lineas(grafico, titulo, "time (ns)", eje, series,
                                                  y_desde_cero=False, ancho=560, alto=320))
    figuras = [f for f in figuras if f]
    if figuras:
        partes.append(plegable("Evolution over time", f"<div class='par'>{''.join(figuras)}</div>"))
    fels = datos.get("fel") or []
    if fels:
        partes.append("<h3>Free energy surfaces</h3>" + texto_fel(fels[0].get("temperatura"))
                      + tabla(["Measures", "Minimum", "Frames"],
                              [(e(f"{f['x']} / {f['y']}"), e(f"{f['x']} = {f['min_x']:.2f}, {f['y']} = {f['min_y']:.2f}"),
                                e(f["frames"]) + (f' <span class="aviso">({e(f["aviso"])})</span>' if f.get("aviso") else ""))
                               for f in fels], numericas=(2,))
                      + tema.galeria(figuras_medidas([f"fel_{f['x']}_{f['y']}" for f in fels]),
                                titulos={ruta_compat(os.path.join("plots_measures", f"fel_{f['x']}_{f['y']}.png")):
                                         f"Free energy surface of {f['x']} and {f['y']}" for f in fels}))
    # (las de cada medida repiten sus gráficas de arriba: por su ruta)
    partes.append(tema.rutas_png(figuras_medidas([m["nombre"] for m in medidas])))
    return "".join(partes)


def figuras_medidas(nombres):
    """Las figuras de measures de la definición de ahora: plots_measures/<nombre>.png de cada medida (o fel_<x>_<y> de
    cada superficie) de su summary.json, las que hay. Antes todas las PNG de la carpeta: rsync no borra las de una
    definición de antes, y tras cambiar measures.txt el report enseñaba cinco figuras, con una superficie de energía
    libre vieja bajo la tabla de la nueva"""
    rutas = [ruta_compat(os.path.join("plots_measures", f"{n}.png")) for n in nombres]
    return [r for r in rutas if os.path.isfile(r)]


def tabla_medidas(cmp):
    """Medidas (job measures) de las réplicas, por nombre: media ± error de cada réplica y la media ± desviación
    entre las réplicas de cada grupo (circular en los diedros). Todas las medidas, no solo las comunes: la del
    puente salino que una mutación rompe (sin ese átomo en el mutante) desaparecía de la tabla. Avisa si una medida
    no tiene la misma definición en todas"""
    carpetas, nombres = cmp.carpetas, cmp.nombres
    datos = [None if d is None else {m["nombre"]: m for m in d.get("medidas", [])}
             for d in compare.leer_resultados(carpetas, os.path.join("measures_results", "summary.json"), compat=True)]
    con = [i for i, d in enumerate(datos) if d]
    if not con:
        return ""
    todas = list(dict.fromkeys(m for i in con for m in datos[i]))
    if not todas:
        return ""
    tipo = {m: next(datos[i][m] for i in con if m in datos[i]) for m in todas}
    # Una medida con el mismo nombre que en una réplica es una distancia y en otra un ángulo (o con otra unidad) no es
    # la misma medida: ni media ni diferencia, y cada valor con su unidad ("apertura", 3,66 Å y 119,84° en una
    # columna de Å, con una media de 61,75 ± 82,15). Con otros átomos en las réplicas de un grupo, sin su media
    def clase(x):  # el tipo y su unidad (la de su tipo en un summary.json sin ella)
        return x.get("tipo"), x.get("unidad") or UNIDAD_MEDIDA.get(x.get("tipo"), "")
    clases = {m: list(dict.fromkeys(clase(datos[i][m]) for i in con if m in datos[i])) for m in todas}
    mezcladas = [m for m in todas if len(clases[m]) > 1]
    # los diedros de una columna, en una rama: +178 y -142 son dos réplicas a 40°, y se leían a 320
    diedros = [m for m in todas if m not in mezcladas and tipo[m]["tipo"] == "diedro"]
    g, ref = cmp.grupos, cmp.referencia if diedros else None
    grupo_en = {i: g["grupo"][i] if g["varios"] else "" for i in con}
    ramas = {}  # {diedro: el centro de la rama de su columna}
    for m in diedros:
        suyos, partidas = {}, {}
        for i in con:
            if m in datos[i]:
                suyos.setdefault(grupo_en[i], []).append(datos[i][m]["media"])
                if datos[i][m].get("partida") is not None:
                    partidas.setdefault(grupo_en[i], []).append(datos[i][m]["partida"])
        ramas[m] = centro_columna(suyos, partidas, ref)

    def leido(m, valor):
        return en_rama(valor, ramas[m]) if m in ramas else valor
    filas = []
    for i in con:
        fila = [cmp.muestra(i) + e(nombres[i])]
        for m in todas:
            x = datos[i].get(m)
            unidad = f" {clase(x)[1]}" if x is not None and m in mezcladas else ""
            fila.append("-" if x is None else
                        cifra(leido(m, x["media"]), x.get("error"), x.get("meseta"), 2, unidad)
                        + (f" · {x['pct_umbral']:.0f} %" if x.get("umbral") else ""))
        filas.append(fila)
    n_rep = len(filas)
    # las de un grupo con otros átomos en sus réplicas: ni su media ni su diferencia ({medida: [grupo]}, {medida:
    # posiciones en con})
    grupo_de = cmp.grupos["grupo"]
    otros_atomos, fuera_delta = {}, {}
    for _, ps in cmp.grupos_media(con):
        for m in todas:
            if m not in mezcladas and len({tuple(datos[con[p]][m]["mascaras"]) for p in ps if m in datos[con[p]]}) > 1:
                otros_atomos.setdefault(m, []).append(os.path.basename(grupo_de[con[ps[0]]] or ""))
                fuera_delta.setdefault(m, set()).update(ps)
    for etiqueta, ps in cmp.grupos_media(con):
        fila = [e(etiqueta)]
        for m in todas:
            v = [datos[con[p]][m]["media"] for p in ps if m in datos[con[p]]]
            if m in mezcladas or ps[0] in fuera_delta.get(m, ()):
                fila.append("-")
            elif len(v) < 2:
                fila.append(f"{leido(m, v[0]):.2f}" if v else "-")
            elif tipo[m]["tipo"] == "diedro":
                media = leido(m, media_circular(v))
                fila.append(f"{media:.2f} ± {statistics.stdev([(x - media + 180) % 360 - 180 for x in v]):.2f}")
            else:
                fila.append(f"{statistics.mean(v):.2f} ± {statistics.stdev(v):.2f}")
        filas.append(fila)
    deltas = cmp.filas_delta(con, [[None if m in mezcladas or p in fuera_delta.get(m, ())
                                          else (datos[i].get(m) or {}).get("media") for p, i in enumerate(con)]
                                         for m in todas], 2,
                         [k for k, m in enumerate(todas) if tipo[m]["tipo"] == "diedro"])
    filas += deltas
    # La partida (la estructura del build: el cristal) de cada grupo: la misma en todas sus réplicas
    por_grupo = {}
    for i in con:
        por_grupo.setdefault(grupo_en[i], []).append(i)
    for grupo, indices in por_grupo.items():
        valores = [next((datos[i][m]["partida"] for i in indices if datos[i].get(m, {}).get("partida") is not None),
                        None) for m in todas]
        if any(v is not None for v in valores):
            filas.append([e(f"Start of {grupo} (build)" if grupo else "Start (build)")]
                         + ["-" if v is None else f"{leido(m, v):.2f}" for m, v in zip(todas, valores)])
    cab = ["Replica"] + [f"{m} ({' / '.join(u for _, u in clases[m])})" for m in todas]
    cuerpo = cuerpo_tabla(filas, n_rep)
    notas = ["Each replica: mean ± block error of the mean (· % of the time the threshold is met, if there is one). "
             "Mean rows: mean ± deviation of the replica means" + (" of each group." if cmp.grupos["varios"]
                                                                    else ".")
             + (" Start rows: the value in the structure of the build (the crystal or the model, before minimizing)."
                if any("Start" in f[0] for f in filas[n_rep:]) else "")]
    notas += notas_diedros(NOTA_COLUMNA, [datos[i][m] for m in diedros for i in con if m in datos[i]])
    notas += compare.nota_tramos([carpetas[i] for i in con], [nombres[i] for i in con], "measures_results", "measured")
    faltan = {m: [nombres[i] for i in con if m not in datos[i]] for m in todas}
    faltan = {m: v for m, v in faltan.items() if v}
    if faltan:
        notas.append("Not in every replica (-): " + ", ".join(f"{m} (not in {', '.join(v)})" for m, v in
                                                              faltan.items()) + ".")
    notas += cmp.nota_delta(deltas) + ([NOTA_DELTA] if deltas and diedros else [])
    nombres_tipo = {"distancia": "a distance", "angulo": "an angle", "diedro": "a dihedral"}
    for m in mezcladas:
        en = []
        for t, u in clases[m]:
            cuales = [nombres[i] for i in con if m in datos[i] and clase(datos[i][m]) == (t, u)]
            en.append(f"{nombres_tipo.get(t, t)} in {', '.join(cuales)}")
        notas.append(f"Warning: {m} is not the same measure in every replica ({' and '.join(en)}): no mean or "
                     "difference of it.")
    distintas = [m for m in todas if m not in mezcladas
                 and len({tuple(datos[i][m]["mascaras"]) for i in con if m in datos[i]}) > 1]
    if distintas:
        notas.append("Warning: different atoms depending on the replica: " + ", ".join(distintas) + "."
                     + (" No mean or difference of " + ", ".join(m + (f" for {' and '.join(g)}" if all(g) else "")
                                                                 for m, g in otros_atomos.items())
                        + " (other atoms in the replicas of the same group)." if otros_atomos else ""))
    sin = [n for n, d in zip(nombres, datos) if not d]
    if sin:
        notas.append(f"No measures: {', '.join(sin)}.")
    notas += nota_sin_meseta(filas[:n_rep])
    return ("<h2>Distances, angles and dihedrals</h2>"
            + envoltura_tabla(cab, cuerpo) + "".join(f"<p class='nota'>{e(n)}</p>" for n in notas))


def tabla_compare(cmp, tabla=piezas.tabla):
    """La sección de las medidas en makep compare (y en el report del proyecto). tabla: la firma común del
    registro (esta tabla es de compare: envoltura_tabla)"""
    return tabla_medidas(cmp)


def parrafo_metodos(ms, n, cita):
    """Las frases de methods.txt de measures (metodos_proyecto.texto_analisis las junta en el orden de
    ORDEN_PARRAFOS): ms, sus [(réplica, metadatos)]; n, las réplicas del proyecto; cita(clave), su referencia"""
    frases = []
    if all((m.get("opciones") or {}).get("imagen") == "por_molecula" for _, m in ms):
        # la imagen periódica solo entre dos moléculas: dentro de una, ninguna (fulltraj deja cada molécula entera)
        frases.append(f"Distances, angles and dihedrals were measured between the geometric centres of the masks"
                      f"{_sobre(ms, n)}, the distances with cpptraj{cita('cpptraj')} and the angles and dihedrals "
                      "by makep from those centres, with the shortest periodic image only for the measures between "
                      "two molecules.")
    else:  # las de antes: la imagen mínima en todas
        frases.append(f"Distances, angles and dihedrals were measured with cpptraj (minimum image){_sobre(ms, n)}.")
    return frases
