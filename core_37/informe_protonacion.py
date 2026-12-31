# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
La protonación a lo largo de la dinámica en makep report, makep compare y makep status: lo del job protonation
(protonation_results/summary.json). Los residuos seguidos primero (los del bolsillo de un ligando en la partida, los
dudosos del review y los puestos a mano), con el estado que se montó, la mediana de su pKa en los frames y el
veredicto. Los demás, plegados. Solo biblioteca estándar (portal, Python 3.7).
"""

import glob
import os
import re

import graficos
import protonacion as pr
import piezas  # noqa: E402  (las piezas del report, por defecto en seccion)
import tema  # noqa: E402
from utils import resumen_job
from metodos import _version, _y
from metodos_proyecto import _opcion, _sobre

NOMBRE_USA = {"pka_ligandos": "with ligands", "pka": "without ligands"}
CABECERA = ["Residue", "Built", "Followed because", "pKa", "Review", "Start", "Median (quartiles)", "Min – max",
            "Frames for the built state", "Verdict"]


def cargar(carpeta="."):
    """protonation_results/summary.json o None"""
    return resumen_job(carpeta, pr.RESULTADOS, "residuos")


def _num(v, decimales=1):
    return "-" if v is None else f"{v:.{decimales}f}"


def celda_veredicto(x, e):
    """El veredicto de un residuo: marcado si contradice el estado montado. Sin veredicto, por qué no se juzga"""
    v = x.get("veredicto")
    if v == pr.CONTRADICE:
        return f"<span class='aviso'><b>{e(v)}</b></span>"
    if v == pr.DUDOSO:
        return f"<b>{e(v)}</b>"
    if v:
        return e(v)
    return e(f"not judged ({x['fuera']})" if x.get("fuera") else "no pKa")


def fila(x, e, con_motivo=True):
    """La fila de un residuo de summary.json"""
    usa = x.get("usa") or "pka"
    partida = (x.get("partida") or {}).get(usa)
    review = x.get("pka_ligandos_review" if usa == "pka_ligandos" else "pka_review")
    celdas = [e(x["etiqueta"]), e(x["montado"])]
    if con_motivo:
        celdas.append(e(pr.texto_seguido(x.get("seguido") or {})))
    celdas += [e(NOMBRE_USA.get(usa, usa)), e(_num(review)), e(_num(partida))]
    if x.get("n"):
        celdas += [e(f"{x['mediana']:.1f} ({x['q1']:.1f} – {x['q3']:.1f})"), e(f"{x['min']:.1f} – {x['max']:.1f}"),
                   e(f"{x['a_favor_pct']:.0f} %")]
    else:
        celdas += ["-", "-", "-"]
    celdas.append(celda_veredicto(x, e) + (e(" (Amber has no other state)") if x.get("sin_otro_estado")
                                           and x.get("veredicto") in (pr.CONTRADICE, pr.DUDOSO) else ""))
    return celdas


def frase(datos):
    """'8 residues followed (5 hold, 3 doubtful, 0 contradict the state that was built) and 65 other titratable
    residues (63 hold, 2 doubtful, 0 contradict)'. Los mismos residuos que las tablas: los que no tienen veredicto (sin
    pKa, o unidos a un metal) cuentan y se dicen al final ('..., 0 contradict, 2 without a verdict')"""
    seguidos = [x for x in datos["residuos"] if x.get("seguido")]
    otros = [x for x in datos["residuos"] if not x.get("seguido")]

    def cuentas(lista, final=""):
        n = {v: sum(1 for x in lista if x.get("veredicto") == v) for v in pr.VEREDICTOS}
        sin = len(lista) - sum(n.values())
        return (f"({n[pr.SOSTIENE]} hold, {n[pr.DUDOSO]} doubtful, {n[pr.CONTRADICE]} contradict{final}"
                + (f", {sin} without a verdict" if sin else "") + ")")
    de_seguidos = (f"{len(seguidos)} residue{'s' if len(seguidos) != 1 else ''} followed "
                   + cuentas(seguidos, " the state that was built") if seguidos else
                   "no residue to follow (none in the pocket of a ligand, doubtful in the review or set by hand)")
    if not otros:
        return de_seguidos
    return (f"{de_seguidos} and {len(otros)} other titratable residue{'s' if len(otros) != 1 else ''} "
            + cuentas(otros, "" if seguidos else " the state that was built"))


def contradicen(datos):
    """Los residuos cuyo veredicto es que contradicen el estado montado (los seguidos primero)"""
    return [x for x in pr.orden_informe(datos["residuos"]) if x.get("veredicto") == pr.CONTRADICE]


def texto_contradice(x, ph):
    """'LYS A:16 was built as LYS and its median pKa is 5.8 with ligands (pH 7): 6 % of the frames for LYS'"""
    return (f"{x['etiqueta']} was built as {x['montado']} and its median pKa is {x['mediana']:.1f} "
            f"{NOMBRE_USA.get(x.get('usa'), '')} (pH {ph:g}): {x['a_favor_pct']:.0f} % of the frames for "
            f"{x['montado']}")


def explicacion(datos, e):
    ph, margen = datos.get("ph"), datos.get("margen")
    v = datos.get("versiones") or {}
    con = (f"PROPKA {v.get('propka', '')}".strip()
           + (f" as makep system review runs it (through pdb2pqr {v.get('pdb2pqr', '')} without the ligands, and "
              "PROPKA with them)" if datos.get("metodo") == "pdb2pqr" else " with the ligands"))
    regla = ("with the ligands for the residues within "
             f"{datos.get('bolsillo', 5):g} Å of a ligand in the start (the rule of the review), without them for the "
             "rest" if any(x.get("usa") == "pka_ligandos" for x in datos["residuos"]) else
             "with the ligands" if datos.get("metodo") != "pdb2pqr" else "without the ligands")
    return ("<p class='nota'>From makep submit-protonation: " + e(con) + f" on {len(datos.get('frames') or [])} "
            "frames of the production, on what the build took from the structure (protein, ligands and ions, "
            f"without water or membrane). pKa: {e(regla)}. Built: the state in the topology. Review and Start: that "
            "pKa in the review and on the starting structure of the build. Frames for the built state: those whose "
            f"pKa gives that state at pH {ph:g}. Verdict, by the median pKa over the frames: holds if it favours the "
            f"built state by {margen:g} or more, doubtful if it is within {margen:g} of the pH (the margin of the "
            f"review), contradicts if it favours the other state by {margen:g} or more. PROPKA is an empirical "
            "predictor (about 1 pKa unit of error). It does not see the membrane, and it counts the charge of a metal "
            "ion only in the pKa with the ligands: a verdict is a reason to look at the residue, not a measured pKa. "
            "Nothing is changed in the project.</p>")


def curvas_pka(datos, plegable=piezas.plegable):
    """El pKa de cada residuo seguido frente al tiempo, dibujado en el portal desde summary.json (tiempos_ns y la serie
    del pKa que usa cada residuo), como la figura del job: una gráfica por residuo con el pH (discontinua) y la banda
    dudosa (pH ± margen), todas en un bloque plegado. "" sin ningún seguido con pKa"""
    tiempos = datos.get("tiempos_ns")
    eje = "time (ns)" if tiempos else "frame"
    xs = tiempos or datos.get("frames") or []
    ph, margen = datos.get("ph"), datos.get("margen")
    graficas = []
    for x in pr.orden_informe(datos["residuos"]):
        if not (x.get("seguido") and x.get("n")):
            continue
        puntos = [(t, v) for t, v in zip(xs, x.get(x.get("usa") or "pka") or []) if v is not None]
        if not puntos:
            continue
        graficas.append(graficos.grafico_lineas(
            "pka_" + re.sub(r"[^A-Za-z0-9]", "_", x["etiqueta"]),
            f"{x['etiqueta']}: {x.get('veredicto') or 'not judged'}", eje, "pKa",
            [(x["etiqueta"], 1, [p[0] for p in puntos], [p[1] for p in puntos])], y_desde_cero=False, alto=200,
            bandas=[(ph - margen, ph + margen)] if ph is not None and margen else None,
            referencias=[(ph, f"pH {ph:g}")] if ph is not None else None))
    if not graficas:
        return ""
    return plegable(f"pKa of each followed residue against time ({len(graficas)})", "".join(graficas))


def seccion(e=tema.e, tabla=piezas.tabla, plegable=piezas.plegable):
    """La sección "Protonation along the dynamics" de makep report ("" sin protonation_results/)"""
    datos = cargar()
    if not datos:
        return ""
    residuos = pr.orden_informe(datos["residuos"])
    seguidos = [x for x in residuos if x.get("seguido")]
    otros = [x for x in residuos if not x.get("seguido")]
    resumen = frase(datos)
    partes = ["<h2 id='protonation'>Protonation along the dynamics</h2>",
              f"<p>{e(resumen[:1].upper() + resumen[1:])}.</p>"]
    mal = contradicen(datos)
    if mal:
        partes.append(tema.aviso(e(". ".join(texto_contradice(x, datos["ph"]) for x in mal[:8]))
                                 + (e(f" and {len(mal) - 8} more") if len(mal) > 8 else "")
                                 + ". To simulate the other state: its line in [protonation] of system.conf (or a "
                                   "state, [state X: protonation]) and makep system build.", nota=True))
    if seguidos:
        partes.append(tabla(CABECERA, [fila(x, e) for x in seguidos], numericas=(4, 5, 6, 7, 8)))
    if otros:
        cab = [c for c in CABECERA if c != "Followed because"]
        partes.append(plegable(f"The other titratable residues ({len(otros)})",
                               tabla(cab, [fila(x, e, con_motivo=False) for x in otros], numericas=(3, 4, 5, 6, 7))))
    fallidos = datos.get("fallidos") or []
    if fallidos:
        partes.append(tema.aviso(e(
            f"PROPKA could not run on {len(fallidos)} of the {datos.get('frames_pedidos', '?')} frames, which are "
            "left out: " + ", ".join(f"frame {x['frame']} ({x['motivo']})" for x in fallidos[:6])
            + (f" and {len(fallidos) - 6} more" if len(fallidos) > 6 else "")) + ".", nota=True))
    partes.append(explicacion(datos, e))
    partes.append(curvas_pka(datos, plegable))
    partes.append(f"<p class='nota'>Start: {e(datos.get('partida') or '-')}. Each residue with its pKa in every frame "
                  f"in {pr.RESULTADOS}/ (residues.csv, pka_frames.csv, summary.json). In the plots, the pKa of each "
                  "followed residue against time, with the pH (dashed) and the doubtful band (grey). The pKa of the "
                  "start is in the table.</p>")
    partes.append(piezas.figuras_job(sorted(glob.glob(os.path.join(pr.PLOTS, "*.png"))),
                                     ("pka_followed", "pka_followed_")))
    return "".join(partes)


def lineas_status(carpeta="."):
    """Lo que makep status dice de la protonación a lo largo de la dinámica, bajo los análisis ([] sin resultados)"""
    datos = cargar(carpeta)
    if not datos:
        return []
    lineas = ["Protonation along the dynamics: " + frase(datos)]
    mal = contradicen(datos)
    if mal:
        lineas.append("Contradict the built state: " + ", ".join(
            f"{x['etiqueta']} (median pKa {x['mediana']:.1f}, pH {datos['ph']:g})" for x in mal[:6])
            + (f" and {len(mal) - 6} more" if len(mal) > 6 else "") + ". makep report says more")
    return lineas


def _clave_fila(x):
    """Lo que identifica al mismo residuo en dos réplicas o estados: su clave del PDB (o su número del top) y su
    residuo base, no el estado montado (LYS en uno y LYN en otro son la misma fila)"""
    return (x.get("clave") or str(x.get("residuo")), x.get("base"))


def tabla_compare(cmp, tabla=piezas.tabla):
    """makep compare (cmp: su Comparacion): una fila por residuo seguido en alguna réplica, o que en alguna no se
    sostiene, y por cada réplica el estado que se montó, la mediana de su pKa y el veredicto. Para ver si un estado
    de un fork de protonación se sostiene donde el otro no"""
    carpetas, nombres, e = cmp.carpetas, cmp.nombres, tema.e
    datos = [cargar(c) for c in carpetas]
    con = [i for i, d in enumerate(datos) if d]
    if not con:
        return ""
    por_rep = {i: {_clave_fila(x): x for x in datos[i]["residuos"]} for i in con}
    filas_clave = []
    for i in con:
        for x in pr.orden_informe(datos[i]["residuos"]):
            k = _clave_fila(x)
            if k not in filas_clave and (x.get("seguido") or x.get("veredicto") in (pr.CONTRADICE, pr.DUDOSO)):
                filas_clave.append(k)
    if not filas_clave:
        return ""
    filas = []
    for k in filas_clave:
        fila_ = [e(f"{k[1]} {k[0]}")]
        for i in con:
            x = por_rep[i].get(k)
            if not x or not x.get("n"):
                fila_.append("-")
                continue
            fila_.append(e(f"{x['montado']}, {x['mediana']:.1f}"
                           + (" with ligands" if x.get("usa") == "pka_ligandos" else "")
                           + f", {x['a_favor_pct']:.0f} % ") + celda_veredicto(x, e))
        filas.append(fila_)
    phs = sorted({datos[i].get("ph") for i in con if datos[i].get("ph") is not None})
    return ("<h2>Protonation along the dynamics</h2>"
            + tabla(["Residue"] + [nombres[i] for i in con], filas)
            + "<p class='nota'>From makep submit-protonation (PROPKA on frames of each production). Each cell: the "
              "state that was built, the median pKa over the frames, the % of frames whose pKa gives that state at pH "
              + e(" / ".join(f"{p:g}" for p in phs)) + " and the verdict. The residues followed in some replica (in "
              "the pocket of a ligand, doubtful in the review or set by hand) and those that do not hold in some. "
              "With the states of a protonation fork, a state whose residue holds in its own dynamics agrees "
              "with its pKa there. PROPKA is an empirical predictor: about 1 pKa unit of error.</p>")


def texto_protonacion(ms, n, cita):
    """La frase de la protonación a lo largo de la dinámica (makep submit-protonation), de sus metadatos: con qué
    PROPKA, en cuántos frames, qué residuos se siguen y el criterio"""
    metodos_ = [x for x in _opcion(ms, "metodo") if x]
    con_pdb2pqr = metodos_ != ["propka"]
    v = next((m.get("opciones", {}).get("versiones") or {} for _, m in ms), {})
    programa = (f"PROPKA3{_version(v.get('propka'))}{cita('propka')}"
                + (f", run through PDB2PQR{_version(v.get('pdb2pqr'))}{cita('pdb2pqr')} without the ligands and "
                   "directly with them, as in the preparation of the system" if con_pdb2pqr else " with the ligands"))
    frames = sorted({x for x in _opcion(ms, "frames_propka") if x})
    cuantos = (f"{frames[0]} frames" if len(frames) == 1 else f"{frames[0]} to {frames[-1]} frames"
               if frames else "frames")
    phs = [x for x in _opcion(ms, "ph") if x is not None]
    margenes = [x for x in _opcion(ms, "margen") if x is not None]
    bolsillos = [x for x in _opcion(ms, "bolsillo") if x is not None]
    con_lig = any(x for x in _opcion(ms, "con_ligandos"))
    seguidos = max((len(m.get("opciones", {}).get("seguidos") or []) for _, m in ms), default=0)
    margen = (f"{margenes[0]:g} pKa unit{'s' if margenes[0] != 1 else ''}" if len(margenes) == 1
              else "the margin of each replica")
    return (f"The protonation states were checked along the production with {programa}, on {cuantos} evenly "
            f"spaced{_sobre(ms, n)}, on the protein, the ligands and the ions of the starting structure (without "
            "water). For each titratable residue, the median over the frames of its pKa"
            + (f" (computed with the ligands for the residues within {bolsillos[0]:g} Å of a ligand in the starting "
               "structure, without them for the rest)" if con_lig and con_pdb2pqr and len(bolsillos) == 1 else "")
            + " was compared with the pH" + (f" ({_y(f'{x:g}' for x in phs)})" if phs else "")
            + f" and with the state that was built: it holds if the pKa favours that state by {margen} or more, it "
            "is doubtful within that margin of the pH, and it contradicts the state otherwise"
            + (f". The residues in the pocket of a ligand, those that were doubtful in the preparation and those set "
               f"by hand were followed ({seguidos} in all)" if seguidos else "") + ".")


def parrafo_metodos(ms, n, cita):
    """Las frases de methods.txt de protonation (metodos_proyecto.texto_analisis las junta en el orden de
    ORDEN_PARRAFOS): ms, sus [(réplica, metadatos)]; n, las réplicas del proyecto; cita(clave), su referencia"""
    frases = []
    frases.append(texto_protonacion(ms, n, cita))
    return frases
