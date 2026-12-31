# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
La estructura secundaria (el job secstruct: secstruct_results/summary.json, DSSP de cpptraj) en makep report y makep
compare: el % de hélice, lámina y giro, su deriva entre las dos mitades,
los residuos que cambian y las curvas; en compare, la media de cada réplica. Antes vivía en report.py y compare.py. Solo
biblioteca estándar (portal, Python 3.7).
"""

import glob
import os

import compare
import graficos
import piezas
from piezas import (cifra_error, cuerpo_tabla, envoltura_tabla, figuras_job, media_error, media_sd, nota_sin_meseta,
                    plegable, tabla)
from tema import e
from utils import leer_json
from metodos_proyecto import _sobre


def _con_signo(valor, decimales=1, unidad=""):
    """'+3.2 %' / '−0.4 Å' (la deriva entre las dos mitades), '-' sin valor"""
    if valor is None:
        return "-"
    return f"{valor:+.{decimales}f}{unidad}".replace("-", "−")


# Nombres de las clases de summary.json (claves internas de secstruct.py)
CLASES_SS = (("helice", "Helix"), ("lamina", "Strand"), ("giro", "Turn/bend"))


def seccion():
    """Estructura secundaria (DSSP) y radio de giro (secstruct_results/summary.json)"""
    datos = leer_json("secstruct_results/summary.json", tipo=dict)
    if datos is None:
        return ""
    cadenas = datos.get("cadenas") or []
    partes = ["<h2 id='secstruct'>Secondary structure</h2>",
              "<p class='nota'>DSSP (cpptraj secstruct). Helix: α, 3-10 and π. Strand: extended and bridge. "
              "Turn/bend: T and S. The rest is coil, and the caps (ACE, NME) do not count. % of the residues, "
              "± error of the mean (blocks). Radius of gyration of the heavy atoms (not mass-weighted). Drift: "
              "the second half of the range minus the first."
              + (" Chains: stretches joined by peptide bonds (a gap splits a chain)."
                 if datos.get("cadenas_de") == "bonds" and len(cadenas) > 1 else "") + "</p>"]
    grupos = [("Protein", datos.get("proteina") or {})]
    if len(cadenas) > 1:
        grupos += [(f"Chain {c['cadena']} ({c.get('tramo', '')})", c) for c in cadenas]
    filas = []
    for nombre, d in grupos:
        deriva = d.get("deriva") or {}
        filas.append((e(nombre), e(str(d.get("residuos", "-"))))
                     + tuple(e(media_error(d.get(k), 1)) for k, _ in CLASES_SS)  # la unidad, en la cabecera
                     + (e(media_error(d.get("rg"), 2)),
                        e(f"helix {_con_signo(deriva.get('helice'), 1, ' %')}, "
                          f"Rg {_con_signo(deriva.get('rg'), 2, ' Å')}")))
    partes.append(tabla(["", "Residues"] + [f"{n} (%)" for _, n in CLASES_SS] + ["Rg (Å)", "Drift"], filas,
                        numericas=(1, 2, 3, 4, 5)))
    cambios = datos.get("cambios")
    if cambios:
        nombres = dict(CLASES_SS)
        filas_c = [(e(x["tramo"]), e(nombres.get(x["tipo"], x["tipo"])), e(str(len(x["residuos"]))),
                    e(f"{100 * x['antes']:.0f} % → {100 * x['despues']:.0f} %")) for x in cambios]
        partes.append(f"<p>Residues whose helix or strand content changes by {100 * datos.get('cambio', 0.5):.0f} "
                      "points or more from the first half of the range to the second:</p>"
                      + tabla(["Residues", "Class", "N", "First half → second half"], filas_c, numericas=(2,)))
    elif cambios is not None:
        partes.append(f"<p class='nota'>No residue changes its helix or strand content by "
                      f"{100 * datos.get('cambio', 0.5):.0f} points or more between the two halves of the range.</p>")
    partida = datos.get("partida")
    if partida:  # el DSSP de la estructura de partida del build (o de la minimización) frente a la dinámica
        nombres = dict(CLASES_SS)
        cual = "start structure of the build" if partida.get("estructura") == "start" else "minimization"
        por_cadena = "".join(f", chain {c['cadena']} {c['helice']:.1f} % and {c['lamina']:.1f} %"
                             for c in partida.get("cadenas") or [] if len(partida.get("cadenas") or []) > 1)
        texto = (f"In the {cual} ({partida.get('fichero', '-')}): helix {partida['proteina']['helice']:.1f} %, strand "
                 f"{partida['proteina']['lamina']:.1f} %{por_cadena}.")
        cambios0 = partida.get("cambios") or []
        q = partida.get("plddt")  # si se parte de un modelo predicho
        if q and q.get("perdidos"):
            texto += (f" Of the {q['perdidos']} residues that lose helix or strand, {q['perdidos_bajo']} have pLDDT < "
                      f"{q['bajo']} in the predicted model (not reliable there).")
        if cambios0:
            filas_p = [(e(x["tramo"]), e(nombres.get(x["tipo"], x["tipo"])), e(str(len(x["residuos"]))),
                        e(f"{100 * x['antes']:.0f} % → {100 * x['despues']:.0f} %"))
                       + ((e(f"{x['plddt']:.0f}") if x.get("plddt") is not None else "-",) if q else ())
                       for x in cambios0[:15]]
            partes.append(f"<p>{e(texto)} Residues with {100 * datos.get('cambio', 0.5):.0f} points or more of helix "
                          "or strand lost or gained from it to the dynamics (the whole range, which the two halves "
                          "do not see if it happens early):</p>"
                          + tabla(["Residues", "Class", "N", "Start → dynamics"] + (["pLDDT"] if q else []), filas_p,
                                  numericas=(2, 4) if q else (2,))
                          + (f"<p class='nota'>And {len(cambios0) - 15} more in secstruct_results/summary.json.</p>"
                             if len(cambios0) > 15 else ""))
        elif partida.get("cambios", []) is None:  # pocos frames: secstruct no compara residuo a residuo
            partes.append(f"<p class='nota'>{e(texto)} Too few frames ({partida.get('frames')}) to compare each "
                          "residue with it.</p>")
        else:
            partes.append(f"<p class='nota'>{e(texto)} No residue gains or loses "
                          f"{100 * datos.get('cambio', 0.5):.0f} points or more of helix or strand from it to the "
                          "dynamics.</p>")
    partes.append(curvas_secstruct())
    partes.append(figuras_job(sorted(glob.glob("plots_secstruct/*.png")), ("ss_time", "rg")))
    return "".join(partes)


def curvas_secstruct():
    """La hélice, la lámina y el giro de la proteína y su radio de giro en el tiempo, interactivos, desde
    secstruct_results/ (antes, solo las PNG del job)"""
    figuras = []
    eje = "time (ns)" if "time_ns" in graficos.cabecera_dat("secstruct_results/time.dat") else "frame"
    series = []
    for k, nombre in ((1, "helix"), (2, "strand"), (3, "turn")):
        x, y = compare.leer_dat("secstruct_results/time.dat", 0, k)
        if y:
            series.append((nombre, k, x, y))
    if series:
        figuras.append(graficos.grafico_lineas("ss_tiempo", "Secondary structure of the protein", eje,
                                              "residues (%)", series, ancho=560, alto=320))
    x, y = compare.leer_dat("secstruct_results/rg.dat", 0, 1)
    if y:
        figuras.append(graficos.grafico_lineas("ss_rg", "Radius of gyration of the protein", eje, "Rg (Å)",
                                              [("protein", 1, x, y)], y_desde_cero=False, ancho=560, alto=320))
    figuras = [f for f in figuras if f]
    return plegable("Evolution over time", f"<div class='par'>{''.join(figuras)}</div>") if figuras else ""


def tabla_secstruct(cmp):
    """La estructura secundaria y el radio de giro de cada réplica, de la proteína y de cada cadena que tengan todas,
    y los tramos que cambian (secstruct_results/summary.json)"""
    carpetas, nombres = cmp.carpetas, cmp.nombres
    datos = compare.leer_resultados(carpetas, os.path.join("secstruct_results", "summary.json"))
    con = [(i, n, d) for i, (n, d) in enumerate(zip(nombres, datos)) if d]
    if not con:
        return ""

    # Las cadenas, solo si hay más de una y todas las réplicas tienen las mismas
    letras = [tuple(x["cadena"] for x in d.get("cadenas") or []) for _, _, d in con]
    cadenas = list(letras[0]) if len(set(letras)) == 1 and len(letras[0]) > 1 else []
    cab = (["Replica", "Helix (%)", "Strand (%)", "Rg (Å)"]
           + [x for c in cadenas for x in (f"Helix {c} (%)", f"Rg {c} (Å)")] + ["Changes (first half → second)"])
    nombres_clase = {"helice": "helix", "lamina": "strand"}
    filas, numeros = [], []
    for slot, nombre, d in con:
        p = d.get("proteina") or {}
        fila = [cmp.muestra(slot) + e(nombre),
                e(cifra_error(p.get("helice"), 1)), e(cifra_error(p.get("lamina"), 1)), e(cifra_error(p.get("rg"), 2))]
        por_letra = {x["cadena"]: x for x in d.get("cadenas") or []}
        num = [(p.get(k) or {}).get("media") for k in ("helice", "lamina", "rg")]
        for c in cadenas:
            fila += [e(cifra_error(por_letra[c].get("helice"), 1)), e(cifra_error(por_letra[c].get("rg"), 2))]
            num += [(por_letra[c].get(k) or {}).get("media") for k in ("helice", "rg")]
        numeros.append(num)
        cambios = d.get("cambios")
        if cambios is None:
            fila.append("-")
        elif not cambios:
            fila.append("none")
        else:
            textos = [f"{x['tramo']} {nombres_clase.get(x['tipo'], x['tipo'])} {100 * x['antes']:.0f}→"
                      f"{100 * x['despues']:.0f} %" for x in cambios[:3]]
            fila.append(e(", ".join(textos) + (f" (+{len(cambios) - 3})" if len(cambios) > 3 else "")))
        filas.append(fila)
    n_rep = len(filas)
    for etiqueta, ps in cmp.grupos_media([i for i, _, _ in con]):
        col = [[numeros[p][k] for p in ps] for k in range(len(numeros[0]))]
        filas.append([e(etiqueta)] + [e(media_sd(c, 2 if k % 2 == 0 and k >= 2 else 1)) for k, c in enumerate(col)]
                     + [""])
    deltas = cmp.filas_delta([i for i, _, _ in con], [[nm[k] for nm in numeros] for k in range(len(numeros[0]))],
                         [2 if k % 2 == 0 and k >= 2 else 1 for k in range(len(numeros[0]))])
    filas += [d + [""] for d in deltas]
    cuerpo = cuerpo_tabla(filas, n_rep)
    # el umbral de "Changes", el que apuntó cada réplica (como report): antes "50 points" escrito aquí a mano
    umbrales = sorted({round(100 * (d.get("cambio") if d.get("cambio") is not None else 0.5)) for _, _, d in con})
    umbral = (f"{umbrales[0]} points" if len(umbrales) == 1
              else f"the threshold of each replica ({', '.join(str(u) for u in umbrales)} points)")
    notas = ["DSSP: helix = α, 3-10 and π, strand = extended and bridge (% of the residues). Rg of the heavy atoms. "
             "Each replica: mean ± block error of the mean ((SD): the SD per frame, without a block error). Mean rows: "
             f"mean ± SD of the replica means. Changes: stretches whose helix or strand content changes by {umbral} "
             "or more from the first half of the range to the second."] + cmp.nota_delta(
                 deltas)
    notas += compare.nota_tramos([carpetas[i] for i, _, _ in con], [n for _, n, _ in con], "secstruct_results")
    sin = [n for n, d in zip(nombres, datos) if not d]
    if sin:
        notas.append(f"No secondary structure analysis: {', '.join(sin)}.")
    notas += nota_sin_meseta(filas[:n_rep])
    return ("<h2>Secondary structure</h2>"
            + envoltura_tabla(cab, cuerpo) + "".join(f"<p class='nota'>{e(n)}</p>" for n in notas))


def tabla_compare(cmp, tabla=piezas.tabla):
    """La sección de la estructura secundaria en makep compare (y en el report del proyecto). tabla: la firma
    común del registro (esta tabla es de compare: envoltura_tabla)"""
    return tabla_secstruct(cmp)


def parrafo_metodos(ms, n, cita):
    """Las frases de methods.txt de secstruct (metodos_proyecto.texto_analisis las junta en el orden de
    ORDEN_PARRAFOS): ms, sus [(réplica, metadatos)]; n, las réplicas del proyecto; cita(clave), su referencia"""
    frases = []
    frases.append(f"The secondary structure was assigned with DSSP{cita('dssp')} in cpptraj, and the radius of "
                  f"gyration computed on the heavy atoms{_sobre(ms, n)}.")
    return frases
