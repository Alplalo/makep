# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Ficha de cada ligando en makep report y makep compare: lo del job ligand (ligand_results/summary.json: si sigue unido
y dónde: la pose frente a la partida, el tiempo en el sitio y las salidas, la fracción de sus contactos nativos, Q, y
los que conserva) junto a lo que dicen de ese ligando los demás análisis de la carpeta (el ΔG de MM-GBSA, la parte
enterrada de SASA) y lo medido en ChEMBL. Con qué interacciona lo dice la tarjeta de interacciones
(tarjeta_interacciones.py). Solo biblioteca estándar (portal, Python 3.7).
"""

import json
import os

import graficos
import piezas
import tema
from piezas import cifra
from utils import columnas_dat, leer_json, resumen_job, ruta_compat, clave_pdb, numeracion_proyecto
from metodos import _y
from metodos_proyecto import _ficha_con_q, _opcion, _sobre

MAX_RESIDUOS = 25    # contactos nativos de la tabla de cada ligando (los que más se pierden, delante)
CONSERVADO = 50.0    # % de los frames desde el que un contacto nativo se conserva, si summary.json no lo dice
CORTE_NATIVOS = 4.0  # Å de los contactos nativos, si summary.json no lo dice


def cargar(carpeta="."):
    """ligand_results/summary.json o None"""
    return resumen_job(carpeta, "ligand_results", "ligandos")


def criterios(datos):
    """(corte de los contactos nativos en Å, % desde el que uno se conserva) de la ficha (summary.json)"""
    c = (datos or {}).get("criterios") or {}
    return float(c.get("nativos", CORTE_NATIVOS)), float(c.get("conservado", CONSERVADO))


def rotura(datos):
    """Hasta dónde sigue un par nativo (Å): --cutoff + 1 desde la versión 7 del método; en una ficha de antes, el
    mismo corte"""
    c = (datos or {}).get("criterios") or {}
    return float(c.get("rotura_nativos", criterios(datos)[0]))


def _json(ruta):
    return leer_json(ruta)


def otros_analisis(carpeta, lig):
    """Lo de este ligando en los demás análisis de la carpeta: {"dg": (media, error, "sem" o "sd", meseta) de MM-GBSA,
    "enterrado": %, "medida": (medida, datos) de ChEMBL}. MM-GBSA y SASA lo llaman nombre + número del top
    ('9LI169')"""
    import informe_mmgbsa
    res = {}
    etiqueta = f"{lig['nombre']}{lig['residuo']}"
    mm = informe_mmgbsa.cargar(carpeta)
    for x in (mm or {}).get("ligandos", []):
        if x["ligando"] == etiqueta:
            par = x["componentes"].get("DELTA TOTAL")
            err = informe_mmgbsa.error_media(x.get("dg_frames"))
            if par:  # el error de la media por bloques o, sin dg_frames, la SD por frame (no es un error)
                res["dg"] = (par[0], err["sem"], "sem", err.get("meseta")) if err else (par[0], par[1], "sd")
                # hecho sin los lípidos de la membrana (informe_mmgbsa.cargar): la ficha lo dice junto a su ΔG
                res["sin_membrana"] = bool((x.get("config") or {}).get("membrana_quitada"))
    sasa = _json(ruta_compat(os.path.join(carpeta, "sasa_results", "summary.json"))) or {}
    for x in sasa.get("ligandos") or []:
        if x.get("ligando") == etiqueta and x.get("enterrado_pct"):
            res["enterrado"] = x["enterrado_pct"][0]
    medidas = informe_mmgbsa.medidas_chembl(carpeta, [lig["nombre"]])
    if lig["nombre"] in medidas:
        res["medida"] = medidas[lig["nombre"]]
    return res


def texto_q(nativos):
    """'0.85 ± 0.03' de la fracción de contactos nativos de una ficha (contactos_nativos de summary.json): la media
    de la dinámica ± su error por bloques, con '*' si no llega a meseta (una cota baja). Sin error (un frame, o una
    serie constante: un ligando que no pierde ninguno), la media sola. '-' si la ficha no los tiene (ningún residuo de
    la proteína junto al ligando en la partida, o una ficha de antes)"""
    q = (nativos or {}).get("q")
    if not q:
        return "-"
    return cifra(q["media"], q.get("error") or None, q.get("meseta"))


def celdas_resumen(lig, otros, e):
    """Las celdas de la fila de un ligando en la tabla de resumen"""
    import informe_mmgbsa
    r = lig.get("rmsd") or {}
    salidas = lig.get("salidas", 0)
    primera = lig.get("primera_salida_ns")
    nat = lig.get("contactos_nativos") or {}
    return [
        e(f"{r['mediana']:.2f} ({r['p25']:.2f}–{r['p75']:.2f})") if r else "-",
        e(f"{r['menor_2']:.0f} %") if r else "-",
        e(f"{lig['en_sitio']:.0f} %") if lig.get("en_sitio") is not None else "-",
        e(str(salidas) + (f" (first at {primera:.1f} ns)" if salidas and primera is not None else "")),
        e(texto_q(nat)),
        e(f"{nat['conservados']} of {nat['n']}") if nat.get("n") else "-",
        e(celda_dg(otros.get("dg"))),
        e(f"{otros['enterrado']:.0f} %") if otros.get("enterrado") is not None else "-",
        informe_mmgbsa.celda_medida(otros.get("medida"), e),
    ]


NOTA_MEDIDO = (" ΔG MM-GBSA and Measured are not the same quantity: MM-GBSA has no entropy and an approximate "
               "solvation, so its ΔG is much more negative than the measured one. Compare the order of a series of "
               "ligands, not the values. The measure can be of another variant of the protein (its mutation is "
               "shown when ChEMBL gives one) or another assay (an IC50 is not a Kd).")
COL_DG, COL_MEDIDA = "ΔG MM-GBSA (kcal/mol)", "Measured (ChEMBL)"
CABECERA = ["Ligand", "Pose RMSD (Å), median (IQR)", "Pose < 2 Å", "In the site", "Exits", "Native contacts (Q)",
            "Native contacts kept", COL_DG, "Buried (SASA)", COL_MEDIDA]


# El ΔG de MM-GBSA de un sistema con membrana, en la tabla de la ficha (junto a lo medido): la sección MM-GBSA lo avisa,
# pero la ficha es donde se compara con lo medido
NOTA_MEMBRANA = (" ΔG MM-GBSA of a system with a membrane: the lipids were removed and the implicit solvent is water, "
                 "so it does not compare with the one of a soluble protein (see the MM-GBSA section).")
# Una ficha sin contactos nativos porque es de antes de que la ficha los diera (sin la clave en summary.json)
NOTA_SIN_NATIVOS = ("Card made before the ligand card gave the native contacts: makep pipeline -q <queue> --outdated "
                    "redoes it.")


def nota_medido(filas):
    """NOTA_MEDIDO si alguna fila de la tabla (las columnas de CABECERA) tiene a la vez el ΔG de MM-GBSA y la medida de
    ChEMBL, o "". Por el nombre de la columna: con una posición fija se miraba otra columna, que nunca es "-", y la
    nota salía con una medida y sin ningún ΔG en la tabla"""
    i_dg, i_medida = CABECERA.index(COL_DG), CABECERA.index(COL_MEDIDA)
    return NOTA_MEDIDO if any(f[i_dg] != "-" and f[i_medida] != "-" for f in filas) else ""


def celda_dg(dg):
    """El ΔG de MM-GBSA en la tabla de la ficha, de otros_analisis: (media, error, de dónde, meseta). 'sem': el error
    de la media por bloques, con '*' si no llegó a meseta. 'sd': la SD por frame, dicha (no es un error). '-' sin
    él"""
    if not dg:
        return "-"
    if dg[2:3] == ("sd",):
        return f"{dg[0]:.1f} (SD {dg[1]:.1f} per frame)"
    return cifra(dg[0], dg[1], (dg[3:4] or (None,))[0], 1)


def celda_ocupacion(x):
    """'85 ± 4 %' de un contacto nativo (su ocupación ± el error por bloques, con '*' sin meseta), '100 %' sin error"""
    return cifra(x["ocupacion"], x.get("error") or None, x.get("meseta"), 0, " %")


def tabla_nativos(lig, e, tabla):
    """Los contactos nativos de un ligando: cada residuo de la proteína que lo toca en la partida, con el % de los
    frames en que lo sigue tocando y su error por bloques. Los que más se pierden, delante (MAX_RESIDUOS)"""
    residuos = (lig.get("contactos_nativos") or {}).get("residuos") or []
    if not residuos:
        return ""
    resto = len(residuos) - MAX_RESIDUOS
    return (tabla(["Native contact", "Kept (% of frames)"],
                  [[e(x["residuo"]), e(celda_ocupacion(x))] for x in residuos[:MAX_RESIDUOS]], numericas=(1,))
            + (f"<p class='nota'>And {resto} more, kept longer, in ligand_results/{_fichero(lig['ficha'])}"
               "_contacts.dat.</p>" if resto > 0 else ""))


def _fichero(ficha):
    import re
    return re.sub(r"[^A-Za-z0-9]", "_", ficha)


def explicacion(datos):
    """La nota de la sección de las fichas, con el corte de los contactos nativos y desde cuándo uno se conserva"""
    corte, conservado = criterios(datos)
    return (
        "<p class='nota'>From makep submit-ligand: is each ligand still bound, and where. On the chunks of the "
        "production, against the starting structure of the build (the crystal or the model with its H, before "
        "minimizing). Pose RMSD: heavy atoms of the ligand after superposing the CA of its pocket, without refitting "
        "the ligand (symmetric atoms matched). In the site: frames where it still touches (≤ 4.5 Å) at least a "
        "quarter of the residues it touched at the start. Exits: times it leaves for 2 frames or more. Native "
        f"contacts: the protein residues with a heavy atom within {corte:g} Å of a heavy atom of the ligand in the "
        f"start. A residue keeps its contact in a frame if one of its atom pairs of the start is still within "
        f"{rotura(datos):g} Å" + (" (so a pair that breathes is not lost)" if rotura(datos) > corte else "")
        + ". Q: the fraction of the native contacts kept in each frame, mean ± block error. ΔG MM-GBSA: mean ± "
        "block error (or the SD per frame, said). *: the block error found no plateau, a lower bound. Native "
        f"contacts kept: those present in ≥ {conservado:g} % of the frames. A residue can lose "
        "the atom pairs of its native contact and still touch the ligand with other atoms (see In the site and the "
        "Interactions). They are contacts by distance alone, also with residues that make no interaction of a type. "
        "With what the ligand interacts (H bonds, salt bridges, hydrophobic, π, water bridges): the Interactions "
        "section (makep submit-interactions).</p>")


def curva_pose(lig, grafico, carpeta="."):
    """El RMSD de la pose de un ligando en el tiempo, interactivo (grafico: graficos.grafico_lineas), de su
    ligand_results/<ficha>_time.dat; '' sin él o con menos de 3 frames"""
    xs, ys = columnas_dat(os.path.join(carpeta, "ligand_results", f"{_fichero(lig['ficha'])}_time.dat"), 0, 1)
    if len(ys) < 3:
        return ""
    return grafico(f"lig_pose_{_fichero(lig['ficha'])}", f"Pose RMSD of {lig['ficha']} against the start",
                   "time (ns)", "RMSD (Å)", [("Pose RMSD", 4, xs, ys)])


def rotulo(lig, numeracion):
    """'NAD#1 (A:401)': la ficha del ligando y, si hay varias copias (#n), su residuo del PDB (numbering.txt del build:
    utils.clave_pdb). Con una copia, el nombre a secas"""
    clave = clave_pdb(lig["residuo"], lig.get("nombre"), numeracion) \
        if "#" in lig["ficha"] and lig.get("residuo") else None
    return f"{lig['ficha']} ({clave})" if clave else lig["ficha"]


def seccion(e=tema.e, tabla=piezas.tabla, galeria=piezas.galeria_plegada, con_tarjeta=None,
            grafico=graficos.grafico_lineas):
    """La sección "Ligand cards" de makep report ("" sin ligand_results/). con_tarjeta: las fichas de los ligandos
    con tarjeta de interacciones (el job interactions; None: las de la carpeta, tarjeta_interacciones.fichas): de los
    que no la tienen, la ficha dice cómo hacerla. Cada
    ficha empieza por lo que se sabe del ligando en una frase (la del Overview, informe_resumen.frases_ligando) y, con
    grafico (graficos.grafico_lineas), el RMSD de su pose en el tiempo"""
    datos = cargar()
    if not datos:
        return ""
    import informe_resumen  # (importa este módulo)
    import tarjeta_interacciones
    if con_tarjeta is None:
        con_tarjeta = tarjeta_interacciones.fichas()
    inter = tarjeta_interacciones.cargar() or {}
    tarjetas = {x.get("ficha"): x for x in inter.get("ligandos") or []}
    umbral = float(inter.get("umbral") or tarjeta_interacciones.UMBRAL)
    numeracion = numeracion_proyecto()  # el residuo del PDB de cada copia (rotulo)
    conservada_t = float(inter.get("conservada") or tarjeta_interacciones.CONSERVADA)
    _, conservado = criterios(datos)
    partes = ["<h2 id='ligand'>Ligand cards</h2>", explicacion(datos)]
    filas, detalle, sin_membrana = [], [], False
    for lig in datos["ligandos"]:
        otros = otros_analisis(".", lig)
        sin_membrana = sin_membrana or bool(otros.get("sin_membrana"))
        filas.append([f"<b>{e(rotulo(lig, numeracion))}</b>"] + celdas_resumen(lig, otros, e))
        bloque = [f"<h3>{e(rotulo(lig, numeracion))}</h3>"]
        veredicto = informe_resumen.frases_ligando(lig, tarjetas.get(lig["ficha"]), umbral, conservada_t,
                                                   informe_resumen.nombre_ligando(lig, tarjetas))
        if veredicto:
            bloque.append(f"<p>{e(' '.join(veredicto))}</p>")
        if grafico:
            bloque.append(curva_pose(lig, grafico))
        nat = lig.get("contactos_nativos")
        perdidos = [x for x in (nat or {}).get("residuos") or [] if x["ocupacion"] < conservado]
        if perdidos:
            bloque.append(f"<p class='nota'>Native contacts kept less than {conservado:g} % of the time: "
                          + e(", ".join(f"{x['residuo']} {x['ocupacion']:.0f} %" for x in perdidos)) + ".</p>")
        elif nat:
            bloque.append(f"<p class='nota'>All its {nat['n']} native contacts are kept in ≥ {conservado:g} % of the "
                          "frames.</p>")
        elif "contactos_nativos" in lig:
            bloque.append("<p class='nota'>No protein residue next to the ligand in the start: no native "
                          "contacts.</p>")
        else:
            bloque.append(f"<p class='nota'>{e(NOTA_SIN_NATIVOS)}</p>")
        lip = lig.get("lipidos_fuera")
        if lip:  # los lípidos de la membrana junto al ligando: se intercambian, no son del bolsillo
            bloque.append(f"<p class='nota'>{lip['n']} lipid{'s' if lip['n'] != 1 else ''} of the membrane "
                          f"({e(', '.join(lip['tipos']))}) next to the ligand in the start are not in its pocket "
                          "or the time in the site: they exchange during the run. Their interactions, "
                          "in one row per type: Interactions (makep submit-interactions).</p>")
        peor = lig.get("peor_atomo")
        if peor and peor.get("nombre"):  # qué parte del ligando se mueve (un grupo expuesto, un anillo que gira)
            sobre = (f"over its {peor['frames']} frames in the site" if peor.get("frames") is not None
                     else "over the dynamics")
            bloque.append(f"<p class='nota'>The atom that moves most from the start: {e(peor['nombre'])}, "
                          f"{peor['rmsd']:.2f} Å (RMS {sobre}, in the frame of the pocket, with the symmetric atoms "
                          "matched).</p>")
        elif peor:  # casi nunca en el sitio: sería el ligando entero el que se aparta
            bloque.append(f"<p class='nota'>The atom that moves most from the start: not given, the ligand is in the "
                          f"site in {peor.get('frames', 0)} frames only (out of it, the whole ligand moves away).</p>")
        bloque.append(tabla_nativos(lig, e, tabla))
        if lig["ficha"] not in con_tarjeta:
            bloque.append("<p class='nota'>With what it interacts: makep submit-interactions.</p>")
        base = _fichero(lig["ficha"])
        bloque.append(f"<p class='nota'>Poses for figures: ligand_results/{e(base)}_poses.pdb (the start, the "
                      "median pose and the last frame, with the pocket and the waters next to the ligand).</p>")
        # solo las que hace el job ligand de ahora (FIGURAS): una de una versión de antes que quedó en plots_ligand
        # (la huella, ligand_NDX_fingerprint.png en 7BW1) contradecía a la tarjeta de interacciones
        figuras = figuras_ficha(base)
        if figuras:
            bloque.append(galeria(figuras))
        detalle.append("".join(bloque))
    partes.append(tabla(CABECERA, filas))
    partes.append(f"<p class='nota'>Reference: {e(datos.get('referencia', '?'))} ({e(datos.get('de_donde', ''))}). "
                  f"{datos.get('frames', '?')} frames, one out of {datos.get('stride', '?')}."
                  # el ΔG de MM-GBSA al lado del medido invitaba a comparar los valores (auditoría del 05/11/2026)
                  + nota_medido(filas) + (e(NOTA_MEMBRANA) if sin_membrana else "") + "</p>")
    partes += detalle
    return "".join(partes)


# Las figuras de un ligando que hace el job ligand (prog_jobs/ligand.py, versión 6 de METODOS): la pose y los
# contactos; otras de plots_ligand/ son de versiones de antes
FIGURAS = ("pose", "contacts")


def figuras_ficha(base, carpeta="."):
    """Las figuras de la ficha de un ligando (base: su nombre de fichero) que hay: solo las de FIGURAS"""
    rutas = [os.path.join("plots_ligand", f"ligand_{base}_{n}.png") for n in FIGURAS]
    return [r for r in rutas if os.path.exists(os.path.join(carpeta, r))]

# Las columnas con número de la tabla de la ficha (las de CABECERA, sin "Ligand"): (posición, decimales, sufijo) de
# las que tienen media entre réplicas y diferencia con la referencia en compare
NUMERICAS = ((0, 2, ""), (1, 0, " %"), (2, 0, " %"), (3, 1, ""), (4, 2, ""), (6, 1, ""))


def numeros(lig, otros):
    """Los valores de una ficha en las columnas de NUMERICAS (None el que no hay): la mediana del RMSD de la pose, el
    % a menos de 2 Å, el % en el sitio, las salidas, Q y el ΔG de MM-GBSA"""
    r = lig.get("rmsd") or {}
    q = (lig.get("contactos_nativos") or {}).get("q") or {}
    return [r.get("mediana"), r.get("menor_2"), lig.get("en_sitio"), lig.get("salidas"), q.get("media"),
            (otros.get("dg") or [None])[0]]


def tabla_compare(cmp, tabla=piezas.tabla):
    """makep compare: la ficha de cada ligando común (por su nombre común en una serie) en cada réplica, con la media
    de cada grupo y su diferencia con la referencia (las filas Δ de compare, con su intervalo), y la ocupación de cada
    contacto nativo en cada réplica. cmp: la Comparacion de compare (las carpetas, sus nombres, los grupos...)"""
    import statistics
    carpetas, nombres, e = cmp.carpetas, cmp.nombres, tema.e
    datos = [cargar(c) for c in carpetas]
    con = [i for i, d in enumerate(datos) if d]
    if not con:
        return ""
    por_rep = {i: {cmp.etiqueta_ligando(l["ficha"]): l for l in datos[i]["ligandos"]} for i in con}
    comunes = [f for f in por_rep[con[0]] if all(f in por_rep[i] for i in con)]
    if not comunes:
        return ""
    partes = ["<h2>Ligand cards</h2>"]
    sin_membrana, sin_nativos, deltas_todas, cota = False, [], [], False
    n_col = len(CABECERA) - 1
    for ficha in comunes:
        filas, valores = [], []
        for i in con:
            lig = por_rep[i][ficha]
            otros = otros_analisis(carpetas[i], lig)
            sin_membrana = sin_membrana or bool(otros.get("sin_membrana"))
            if "contactos_nativos" not in lig and nombres[i] not in sin_nativos:
                sin_nativos.append(nombres[i])
            filas.append([cmp.muestra(i) + e(nombres[i]) + (f" ({e(lig['ficha'])})" if lig["ficha"] != ficha
                                                                    else "")] + celdas_resumen(lig, otros, e))
            valores.append(numeros(lig, otros))
        for etiqueta, ps in cmp.grupos_media(con):
            fila = [f"<b>{e(etiqueta)}</b>"] + ["-"] * n_col
            for k, (col, dec, suf) in enumerate(NUMERICAS):
                v = [valores[p][k] for p in ps if valores[p][k] is not None]
                if len(v) > 1:
                    fila[1 + col] = e(f"{statistics.mean(v):.{dec}f} ± {statistics.stdev(v):.{dec}f}{suf}")
            filas.append(fila)
        # la diferencia de cada grupo con la referencia, con su intervalo (las filas Δ de compare)
        deltas = cmp.filas_delta(con, [[v[k] for v in valores] for k in range(len(NUMERICAS))],
                                 [dec for _, dec, _ in NUMERICAS])
        for d in deltas:
            fila = [d[0]] + ["-"] * n_col
            for k, (col, _, _) in enumerate(NUMERICAS):
                fila[1 + col] = d[1 + k]
            filas.append(fila)
        deltas_todas += deltas
        partes.append(f"<h3>{e(ficha)}</h3>" + tabla(["Replica"] + CABECERA[1:], filas))
        # Los contactos nativos: la ocupación de cada residuo en cada réplica (los que más se pierden, delante)
        ocup = [{x["residuo"]: x for x in (por_rep[i][ficha].get("contactos_nativos") or {}).get("residuos") or []}
                for i in con]
        residuos = sorted({r for o in ocup for r in o},
                          key=lambda r: (statistics.mean(o[r]["ocupacion"] for o in ocup if r in o), r))
        if residuos:
            cabeza_delta, filas_nat = [], []
            for r in residuos[:MAX_RESIDUOS]:
                v = [o[r]["ocupacion"] if r in o else None for o in ocup]
                cota = cota or any(o[r].get("meseta") is False and o[r].get("error") for o in ocup if r in o)
                fila = [e(r)] + [cmp.muestra(i) + (e(celda_ocupacion(o[r])) if r in o else "-")
                                 for i, o in zip(con, ocup)]
                for _, ps in cmp.grupos_media(con):
                    vs = [v[p] for p in ps if v[p] is not None]
                    fila.append(e(f"{statistics.mean(vs):.0f} ± {statistics.stdev(vs):.0f} %") if len(vs) > 1
                                else "-")
                deltas = cmp.filas_delta(con, [v], 0)
                cabeza_delta = cabeza_delta or [d[0] for d in deltas]
                fila += [d[1] for d in deltas]
                deltas_todas += deltas
                filas_nat.append(fila)
            cabecera = (["Native contact"] + [nombres[i] for i in con]
                        + [etiqueta.split(" (")[0] for etiqueta, _ in cmp.grupos_media(con)])
            partes.append(f"<p class='nota'><b>Native contacts of {e(ficha)}</b> (% of the frames in which each "
                          "residue of the start is still in contact ± its block error)</p>")
            # las cabeceras Δ vienen escapadas de filas_delta (para una celda): la tabla escapa su cabecera
            import html
            partes.append(tabla(cabecera + [html.unescape(x) + " (points)" for x in cabeza_delta], filas_nat))
            if len(residuos) > MAX_RESIDUOS:
                partes.append(f"<p class='nota'>And {len(residuos) - MAX_RESIDUOS} more, kept longer.</p>")
    corte, conservado = criterios(datos[con[0]])
    notas = ("From makep submit-ligand (see the report of each replica). Mean rows: mean ± deviation of the replicas "
             f"of each group. Native contacts: the protein residues within {corte:g} Å of the ligand in the start of "
             f"each replica (heavy atoms), Q the fraction of them kept in each frame, kept those in ≥ {conservado:g} % "
             "of the frames. -: not a native contact of that replica (the residue does not touch the ligand in its "
             "start). With what the ligand interacts: Interactions of the ligands, below.")
    if cota:
        notas += " *: a block error without a plateau, a lower bound."
    if sin_nativos:
        notas += (f" Without native contacts (cards made before the ligand card gave them: makep pipeline --outdated "
                  f"redoes them): {', '.join(sin_nativos)}.")
    partes.append(f"<p class='nota'>{e(notas)}{e(NOTA_MEMBRANA) if sin_membrana else ''}</p>")
    for nota in cmp.nota_delta(deltas_todas):
        partes.append(f"<p class='nota'>{e(nota)}</p>")
    return "".join(partes)


def texto_ficha(ms, n):
    """La frase de la ficha de ligando (el job ligand): la pose frente a la estructura de partida, el tiempo en el
    sitio y, si las fichas de todas las réplicas los tienen (_ficha_con_q), sus contactos nativos con su corte (el
    "cutoff" de sus metadatos; si las réplicas no tienen el mismo, sin número) como la fracción presente en cada
    frame. Con qué interacciona el ligando lo dice el párrafo del job interactions, que va detrás"""
    ligs = sorted({x for y in _opcion(ms, "ligandos") for x in (y or [])})
    cortes = [x for x in _opcion(ms, "cutoff") if x is not None]
    texto = (f"The pose of {_y(ligs) if ligs else 'each ligand'} was followed against the starting structure of the "
             f"build{_sobre(ms, n)}: the RMSD of its heavy atoms after superposing the alpha carbons of its pocket, "
             "without refitting the ligand and with its symmetric atoms matched, and the frames in which it still "
             "touches (within 4.5 Å) at least a quarter of the residues it touched in that structure.")
    if _ficha_con_q(ms):
        texto += (" Its native contacts (the protein residues with a heavy atom within "
                  + (f"{cortes[0]:g} Å" if len(cortes) == 1 else "the cutoff")
                  + " of a heavy atom of the ligand in the starting structure) were followed as the fraction of them "
                  "present in each frame.")
    return texto


def parrafo_metodos(ms, n, cita):
    """Las frases de methods.txt de ligand (metodos_proyecto.texto_analisis las junta en el orden de
    ORDEN_PARRAFOS): ms, sus [(réplica, metadatos)]; n, las réplicas del proyecto; cita(clave), su referencia"""
    frases = []
    frases.append(texto_ficha(ms, n))
    return frases
