# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
La SASA (el job sasa: sasa_results/summary.json, LCPO de lcpo.py) en makep report y makep compare: por ligando, su SASA
libre y en el complejo, la enterrada y su evolución; en compare,
la media de cada réplica. Antes vivía en report.py y compare.py. Solo
biblioteca estándar (portal, Python 3.7).
"""

import glob
import os

import compare
import graficos
import piezas
import tema
from piezas import (_pm, cifra_error, cuerpo_tabla, envoltura_tabla, figuras_job, media_sd, nota_sin_meseta, plegable,
                    tabla)
from tema import e
from utils import leer_json, ruta_compat
from metodos_proyecto import _sobre


def seccion():
    """Tabla por ligando (sasa_results/resumen.json) y la evolución en SVG, plegada"""
    imagenes = sorted(glob.glob("plots_sasa/*.png"))
    datos = leer_json(ruta_compat("sasa_results/summary.json"))
    if not datos:
        if not imagenes:
            return ""
        # de un makep de antes de 6c6201f (molsurf): no se enseñan, solo cómo rehacerlo
        return "<h2 id='sasa'>SASA</h2>" + tema.aviso(
            "Results from an old makep (molsurf: molecular surface, not SASA, and a wrong interface with several "
            "ligands) that the report no longer shows: resubmit makep submit-sasa.", nota=True)

    partes = ["<h2 id='sasa'>SASA</h2>"]
    ligandos = datos.get("ligandos", [])
    filas = [(f'<span class="muestra" style="background:var(--serie-{i})"></span><b>{e(l["ligando"])}</b>'
              if i <= 8 else f"<b>{e(l['ligando'])}</b>",
              _pm(l.get("aislado")), _pm(l.get("en_complejo")), _pm(l.get("enterrado_pct"), 0), _pm(l.get("interfaz")))
             for i, l in enumerate(ligandos, start=1)]
    if filas:
        partes.append(tabla(["Ligand", "Isolated SASA (Å²)", "SASA in the complex (Å²)", "Buried (%)",
                             "Interface (Å²)"], filas, numericas=(1, 2, 3, 4)))
    partes.append(f"<p class='nota'>Isolated protein {_pm(datos.get('proteina'), 0)} Å² · complex "
                  f"{_pm(datos.get('complejo'), 0)} Å². LCPO (cpptraj surf, 1.4 Å probe), mean ± deviation "
                  "between frames. Buried = 1 − SASA in the complex / isolated SASA. Interface = (receptor + "
                  "ligand − complex) / 2, with receptor = protein + the other ligands + the metal ions.</p>")

    def serie(etiqueta, columna):
        ruta = f"sasa_results/sasa_{etiqueta}.dat"
        return compare.leer_dat(ruta, 0, columna)

    figuras = []
    series_ent = [(l["ligando"], i, *serie(l["ligando"], 4)) for i, l in enumerate(ligandos[:8], start=1)]
    series_int = [(l["ligando"], i, *serie(l["ligando"], 3)) for i, l in enumerate(ligandos[:8], start=1)]
    figuras.append(graficos.grafico_lineas("sasa_ent", "Buried part of each ligand", "time (ns)",
                                          "buried (%)", series_ent, ancho=560, alto=320))
    figuras.append(graficos.grafico_lineas("sasa_int", "Ligand-receptor interface area", "time (ns)",
                                          "interface (Å²)", series_int, ancho=560, alto=320))
    t, prot = compare.leer_dat("sasa_results/sasa_prot.dat")
    figuras.append(graficos.grafico_lineas("sasa_prot", "SASA of the isolated protein", "time (ns)", "SASA (Å²)",
                                          [("protein", 1, t, prot)],
                                          y_desde_cero=False, ancho=560, alto=320))
    figuras = [f for f in figuras if f]
    if figuras:
        partes.append(plegable("Evolution over time", f"<div class='par'>{''.join(figuras)}</div>"))
    if len(ligandos) > 8:
        partes.append(f"<p class='nota'>Plots with the first 8 ligands (there are {len(ligandos)}).</p>")
    partes.append(figuras_job(imagenes, ("sasa_prot", "sasa_buried", "sasa_interfaz_")))
    return "".join(partes)


def tabla_sasa(cmp):
    """SASA (sasa_results/summary.json): la de la proteína de cada réplica y, de los ligandos comunes, % enterrado e
    interfaz, con la media ± desviación entre réplicas de cada grupo; avisa si no se analizaron sobre el mismo tramo.
    Sin ligandos, la de la proteína (antes la tabla solo salía si había ligandos)"""
    carpetas, nombres = cmp.carpetas, cmp.nombres
    datos = compare.leer_resultados(carpetas, os.path.join("sasa_results", "summary.json"), compat=True)
    con = [i for i, d in enumerate(datos) if d]
    if not con:
        return ""
    # por ficha (nombre y aparición), no por el número del top: así casan proyectos con otra numeración
    por_ficha = []
    for i in con:
        ligs = datos[i].get("ligandos") or []
        fichas = compare.fichas_ligandos([l["ligando"] for l in ligs], {l["ligando"]: l.get("nombre") for l in ligs})
        por_ficha.append({cmp.etiqueta_ligando(fichas[l["ligando"]]): l for l in ligs})
    ligandos = sorted(set.intersection(*(set(p) for p in por_ficha)))
    cabecera = ["Replica", "Protein (Å²)"]
    for l in ligandos:
        cabecera += [f"{l} buried (%)", f"{l} interface (Å²)"]
    columnas = [("proteina", None, 0)] + [(clave, l, dec) for l in ligandos
                                          for clave, dec in (("enterrado_pct", 0), ("interfaz", 1))]
    filas, valores = [], []
    for i, por_lig in zip(con, por_ficha):
        d = datos[i]
        pares = [d.get("proteina") if l is None else por_lig[l].get(clave) for clave, l, _ in columnas]
        # el error por bloques de cada serie (sasa.py desde el 10/11/2026: "errores"), si no la SD por frame, dicha
        err = d.get("errores") or {}
        errs = [err.get("proteina") if l is None else ((err.get("ligandos") or {}).get(por_lig[l]["ligando"]) or {})
                .get(clave) for clave, l, _ in columnas]
        filas.append([cmp.muestra(i) + e(nombres[i])]
                     + [e(cifra_error(dict(media=p[0], sd=p[1], **(x or {})), dec)) if p else "-"
                        for p, x, (_, _, dec) in zip(pares, errs, columnas)])
        valores.append([p[0] if p else None for p in pares])
    n_rep = len(filas)
    for etiqueta, ps in cmp.grupos_media(con):
        filas.append([e(etiqueta)] + [media_sd([valores[p][k] for p in ps], dec) for k, (_, _, dec) in
                                      enumerate(columnas)])
    deltas = cmp.filas_delta(con, [[v[k] for v in valores] for k in range(len(columnas))],
                         [dec for _, _, dec in columnas])
    filas += deltas
    cuerpo = cuerpo_tabla(filas, n_rep)
    tabla_html = envoltura_tabla(cabecera, cuerpo)
    notas = ["SASA (LCPO). Each replica: mean ± block error of the mean ((SD): the SD per frame, without a block "
             "error). Mean rows: mean ± deviation of the replica means" + (" of each group." if cmp.grupos[
                 "varios"] else ".")
             + (" Buried = part of the ligand surface covered by the receptor." if ligandos else "")]
    notas += nota_sin_meseta(filas[:n_rep]) + cmp.nota_delta(deltas)
    notas += compare.nota_tramos([carpetas[i] for i in con], [nombres[i] for i in con], "sasa_results")
    sin = [n for n, d in zip(nombres, datos) if not d]
    if sin:
        notas.append(f"No SASA: {', '.join(sin)}.")
    return "<h2>SASA</h2>" + tabla_html + "".join(f"<p class='nota'>{e(n)}</p>" for n in notas)


def tabla_compare(cmp, tabla=piezas.tabla):
    """La sección de la SASA en makep compare (y en el report del proyecto). tabla: la firma común del registro
    (esta tabla es de compare: envoltura_tabla)"""
    return tabla_sasa(cmp)


def parrafo_metodos(ms, n, cita):
    """Las frases de methods.txt de sasa (metodos_proyecto.texto_analisis las junta en el orden de
    ORDEN_PARRAFOS): ms, sus [(réplica, metadatos)]; n, las réplicas del proyecto; cita(clave), su referencia"""
    frases = []
    frases.append(f"Solvent accessible surface areas were computed with the LCPO method{cita('lcpo')}"
                  f"{_sobre(ms, n)}.")
    return frases
