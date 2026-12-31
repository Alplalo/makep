#!/usr/bin/env python3
# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
makep compare: compara réplicas (o variantes) de una simulación en un único HTML.

    makep compare R1/dyn R2/dyn R3/dyn     # carpetas indicadas
    makep compare                          # busca bajo la carpeta actual las que tengan resultados (RESULTADOS)
    makep compare ../kras_9li ../kras_bi2852 --ligand 9LI=F0K   # una serie: los dos ligandos en las mismas filas

Superpone RMSD de la proteína (vs tiempo), RMSF por residuo y RMSD de los ligandos
comunes, con una tabla resumen por réplica y la media entre réplicas. Gráficos en SVG
dentro del propio HTML (sin matplotlib: se ejecuta en el portal, Python 3.7).
"""

import datetime
import html
import json
import math
import os
import re
import statistics
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from modulos.config import JOBS_PATH  # noqa: E402

sys.path.insert(0, JOBS_PATH)
from utils import (ruta_compat, t_975, intervalo_welch, leer_json,  # noqa: E402,F401  (t_975: unit.py)
                   es_copia_job, carpetas_distintas, texto_repetidas)
from medidas_comun import UNIDAD_MEDIDA  # noqa: E402,F401

MAX_REPLICAS = 8  # una por color de la paleta categórica (o un grupo por color: un estado, un proyecto)
MAX_POR_GRUPO = 4  # con grupos, las réplicas de cada uno con su color y una raya distinta
DELTA_RMSF = 0.5   # Å: los residuos cuyo RMSF cambia al menos esto (y más que su intervalo) frente a la referencia
DELTA_PUENTE = 30  # puntos de ocupación: un puente que se gana o se pierde (por defecto: makep compare --min-change)
DELTA_DG = 1.0     # kcal/mol: un ΔG de MM-GBSA que cambia entre estados (seccion_protonacion; los % con cmp.cambio)
MAX_CAMBIOS = 15   # filas por grupo

CARPETAS_GENERICAS = {"dyn", "dyns", "md", "mds", "prod", "production", "amber", "run", "runs", "sim",
                      "sims", "analisis", "analysis", "results", "resultados", "dinamica", "dinamicas"}


from tema import e, clave_residuo, json_en_html  # noqa: E402,F401  (reexportadas: report y unit.py)
import informes  # noqa: E402  (el registro de los análisis: el id, el título y la familia de cada sección)
import vigencia  # noqa: E402
# Las gráficas y las piezas de los HTML, en sus hojas: reexportadas para unit.py y lo que las toma de aquí
from graficos import (MAX_PUNTOS, RAYAS, media, promediar, ticks, fmt_eje, grafico_lineas, cifras,  # noqa: E402,F401
                      ESTILO_GRAFICOS, SCRIPT)
from piezas import (media_sd, NOTA_SIN_MESETA, cifra, cifra_error, nota_sin_meseta, cuerpo_tabla,  # noqa: E402,F401
                    envoltura_tabla, tabla, _pm, Bloque)



def rmsf_por_residuo(carpeta, r):
    """{clave (A:37): (etiqueta, RMSF)} del RMSF de una réplica, con el número del PDB (numbering.txt del build)"""
    from utils import numeracion_proyecto
    numeracion = numeracion_proyecto(carpeta)
    nombres_top = [] if numeracion else nombres_residuos_top(carpeta)  # sin numbering.txt, el nombre del top
    res = {}
    for x, v in zip(r.get("rmsf_x") or [], r.get("rmsf") or []):
        n = int(round(x))
        pdb = numeracion.get(n)
        if pdb and ("<" in pdb[0] or ">" in pdb[0]):
            continue  # los caps
        etiqueta = (f"{pdb[1]} {pdb[0]}" if pdb
                    else f"{nombres_top[n - 1]} {n}" if 0 < n <= len(nombres_top) else str(n))
        res[pdb[0] if pdb else str(n)] = (etiqueta, v)
    return res


def nombres_residuos_top(carpeta):
    """Los nombres de residuo del top de la carpeta (el original, no un recortado), o [] si no lo hay"""
    from utils import ficheros, EXT_TOP, es_top_stripeado, residuos_top
    try:
        tops = [t for t in ficheros(EXT_TOP, carpeta) if not es_top_stripeado(t)]
        return [n.strip() for n in residuos_top(tops[0])] if tops else []
    except OSError:
        return []


_RE_CLAVE_RESIDUO = re.compile(r"^(?:(.+):)?(-?\d+)(\S*)$")


def marcas_residuo(rotulos):
    """Las marcas del eje X de una gráfica por residuo ({posición: 'TYR 35 · chain A'} de series_rmsf) -> {posición:
    '35'} con el número del PDB, o 'A:35' si hay más de una cadena; con el número del top, ese"""
    partes = {}
    for p, t in rotulos.items():
        m = re.match(r"(?:\S+ )?(\S+) · (?:chain (\S+)|topology index)$", str(t))
        partes[p] = (m.group(1), m.group(2)) if m else (str(t), None)
    varias = len({c for _, c in partes.values() if c}) > 1
    return {p: (f"{c}:{n}" if varias and c else n) for p, (n, c) in partes.items()}


def eje_residuo(rotulos):
    """El título del eje X de una gráfica por residuo: el número del PDB si todos lo tienen, o el del top"""
    return ("residue (topology index)" if any("topology index" in str(t) for t in rotulos.values())
            else "residue (PDB number)")


def rotulo_residuo(clave, nombre=None):
    """El rótulo de un residuo en el cartel: 'A:42A' -> 'TYR 42A · chain A' (con su nombre, si se da: el mismo en
    todas las series) o 'residue 42A · chain A'; '42' (sin numbering.txt: el número del top) -> 'TYR 42 · topology
    index'"""
    antes = f"{nombre} " if nombre else "residue "
    if ":" in clave:
        cadena, numero = clave.rsplit(":", 1)
        return f"{antes}{numero} · chain {cadena}"
    return f"{antes}{clave} · topology index"


def series_rmsf(cmp, replicas):
    """Las curvas del RMSF de las réplicas con cada residuo en la misma posición en todas, por su número del PDB
    (cadena, número e inserción: rmsf_por_residuo), y el rótulo de cada posición -> (series, rotulos). Antes cada una
    iba por el número de su top, y con otra numeración el cartel juntaba residuos distintos ("residue 2.2")"""
    carpetas, nombres = cmp.carpetas, cmp.nombres
    por = [rmsf_por_residuo(c, r) if r.get("rmsf") else {} for c, r in zip(carpetas, replicas)]
    cadenas = {}
    for d in por:  # las cadenas en el orden en que salen
        for k in d:
            m = _RE_CLAVE_RESIDUO.match(k)
            cadenas.setdefault(m.group(1) if m else None, len(cadenas))

    def orden(k):
        m = _RE_CLAVE_RESIDUO.match(k)
        return (cadenas.get(m.group(1)), int(m.group(2)), m.group(3)) if m else (len(cadenas), 0, k)
    posicion = {k: i + 1 for i, k in enumerate(sorted({k for d in por for k in d}, key=orden))}

    def nombre(et):
        return et.split()[0] if " " in et else ""
    # el nombre del residuo en el rótulo si es el mismo en todas las series que lo tienen ('TYR 35 · chain A'); si
    # no (un mutante), en la nota de cada serie
    nombres_en = {k: {nombre(d[k][0]) for d in por if k in d} for k in posicion}
    comun = {k: next(iter(v)) for k, v in nombres_en.items() if len(v) == 1 and next(iter(v))}
    series = []
    for i, (n, d) in enumerate(zip(nombres, por)):
        puntos = sorted((posicion[k], v, "" if k in comun else nombre(et)) for k, (et, v) in d.items())
        series.append((n, cmp.estilo(i), [x for x, _, _ in puntos], [v for _, v, _ in puntos],
                       [t for _, _, t in puntos]))
    return series, {p: rotulo_residuo(k, comun.get(k)) for k, p in posicion.items()}


def seccion_delta_rmsf(cmp, replicas):
    """ΔRMSF de cada grupo frente al de referencia, por residuo (emparejados por su número del PDB): la media de sus
    réplicas menos la de las de referencia, con el intervalo del 95 % (la t de Welch, con 2 o más réplicas en los
    dos). La figura, los residuos que cambian más que su intervalo y un aviso si los tramos no son los mismos"""
    carpetas, nombres = cmp.carpetas, cmp.nombres
    ref = cmp.referencia
    if not ref:
        return ""
    g = cmp.grupos
    por_grupo = {}
    for i, r in enumerate(replicas):
        if r.get("rmsf"):
            por_grupo.setdefault(g["grupo"][i], []).append((i, rmsf_por_residuo(carpetas[i], r)))
    if ref not in por_grupo or len(por_grupo) < 2:
        return ""
    orden = list(por_grupo[ref][0][1])  # las posiciones de la referencia

    def estadisticos(lista, clave):
        v = [d[clave][1] for _, d in lista if clave in d]
        if not v:
            return None
        return statistics.mean(v), (statistics.variance(v) if len(v) > 1 else None), len(v)
    series, filas = [], []
    for grupo, lista in por_grupo.items():
        if grupo == ref:
            continue
        xs, ys, notas, cambios = [], [], [], []
        for k, clave in enumerate(orden):
            a, b = estadisticos(lista, clave), estadisticos(por_grupo[ref], clave)
            if not a or not b:
                continue
            delta = a[0] - b[0]
            ic = intervalo_welch(a, b)
            xs.append(k + 1)
            ys.append(delta)
            et_ref = por_grupo[ref][0][1][clave][0]
            et = next((d[clave][0] for _, d in lista if clave in d), et_ref)
            # el cartel: el residuo y el RMSF de cada uno (el mutado con su nombre en cada estado)
            notas.append(f"{grupo} {et.split()[0] if ' ' in et else ''} {a[0]:.2f} Å, "
                         f"{ref} {et_ref.split()[0] if ' ' in et_ref else ''} {b[0]:.2f} Å".replace("  ", " "))
            if abs(delta) >= DELTA_RMSF and (ic is None or abs(delta) > ic):
                cambios.append((abs(delta), et_ref if et == et_ref else f"{et_ref} → {et.split()[0]}", delta, ic,
                                b[0], a[0]))
        i0 = lista[0][0]
        series.append((grupo, (g["color"][i0], 0), xs, ys, notas))
        for _, et, delta, ic, rr, rg in sorted(cambios, reverse=True)[:MAX_CAMBIOS]:
            filas.append([e(grupo), e(et), e(f"{delta:+.2f}" + (f" ± {ic:.2f}" if ic is not None else "")),
                          e(f"{rr:.2f}"), e(f"{rg:.2f}")])
    if not series:
        return ""
    partes = [f"<h2>RMSF against {e(ref)}</h2>",
              grafico_lineas("drmsf", f"ΔRMSF per residue (each group minus {ref})", f"residue (position in {ref})",
                             "ΔRMSF (Å)", series, y_desde_cero=False, unidad="Å",
                             rotulos={k + 1: rotulo_residuo(c) for k, c in enumerate(orden)})]
    if filas:
        partes.append(tabla(["Group", "Residue", "ΔRMSF (Å)", f"RMSF {ref}", "RMSF group"], filas))
    aviso = aviso_tramos(tramos_rmsd([carpetas[i] for lista in por_grupo.values() for i, _ in lista],
                                     [nombres[i] for lista in por_grupo.values() for i, _ in lista]))
    if aviso:
        partes.append(f"<p class='nota'><b>{e(aviso)}</b></p>")
    partes.append(f"<p class='nota'>Residues paired by their PDB number (the mutated one changes its name). ΔRMSF = "
                  f"mean of the replicas of the group minus that of {e(ref)}, ± the 95 % interval of the difference "
                  f"(Welch's t, with 2 or more replicas in both). Table: those that change at least {DELTA_RMSF:g} Å "
                  "and more than their interval (up to " + str(MAX_CAMBIOS) + " per group). The reference is --ref, "
                  "or the group called WT, or proposal, or the first one.</p>")
    return "".join(partes)


def nota_rmsf_partida(carpetas, nombres):
    """La nota del RMSF de cada réplica frente al pLDDT del modelo predicho o a los B del cristal de su proyecto (el
    Spearman de report.rmsf_frente_partida), o "". En el report ya estaba, réplica a réplica"""
    import report  # aquí: report importa este módulo
    por_tipo = {}
    for c, n in zip(carpetas, nombres):
        res = report.rmsf_frente_partida(c)
        if res:
            tipo, rho, k = res
            por_tipo.setdefault(tipo, []).append(f"{n} {rho:.2f} ({k} residues)")
    partes = []
    if por_tipo.get("pLDDT"):
        partes.append("RMSF against the pLDDT of the predicted model, Spearman rho: " + ", ".join(por_tipo["pLDDT"])
                      + ". A negative rho is expected (more movement where the prediction is less confident).")
    if por_tipo.get("B"):
        partes.append("RMSF against the B-factors of the crystal (backbone), Spearman rho: " + ", ".join(por_tipo["B"])
                      + ". A high rho says the MD moves where the crystal was already mobile.")
    return "".join(f"<p class='nota'>{e(x)}</p>" for x in partes)


def seccion_rmsf(cmp, replicas):
    """ΔRMSF (seccion_delta_rmsf) y, debajo, el RMSF de cada réplica frente a su estructura de partida
    (nota_rmsf_partida): también con un solo grupo, que no tiene ΔRMSF"""
    carpetas, nombres = cmp.carpetas, cmp.nombres
    nota = nota_rmsf_partida(carpetas, nombres)
    delta = seccion_delta_rmsf(cmp, replicas)
    return (delta or "<h2>RMSF</h2>") + nota if nota else delta


def estad_replicas(v):
    """(media, varianza o None con una, n) de los valores de las réplicas de un grupo, para intervalo_welch"""
    return statistics.mean(v), (statistics.variance(v) if len(v) > 1 else None), len(v)


def pares_puentes(d):
    """{(tipo, clave1, clave2): (etiqueta, ocupación, error por bloques o None)} de los puentes salinos y de H de un
    bridges_results/summary.json, por los números del PDB de los dos residuos (sin los de cadena principal con cadena
    principal). El error, el de la ocupación que se da (la de la cadena lateral en los de H): un bridges antiguo
    no lo tiene"""
    res = {}
    for x in d.get("puentes_salinos") or []:
        k = ("salt bridge",) + tuple(sorted((clave_residuo(x["acido"]), clave_residuo(x["base"]))))
        res[k] = (f"{x['acido']}–{x['base']}", x["ocupacion"], x.get("error"))
    for x in d.get("hbonds") or []:
        if x.get("clase") == "bb-bb":
            continue  # los de la estructura secundaria: los dice secstruct
        # por par de residuos, sin la clase (un mismo par pasa de bb-sc a sc-sc de un estado a otro), con los frames
        # en que una cadena lateral está en el puente (ocupacion_lateral; un bridges de antes no la tiene: la del par)
        k = ("H-bond",) + tuple(sorted(clave_residuo(r) for r in x["par"]))
        ocup = x.get("ocupacion_lateral", x["ocupacion"])
        error = x.get("error_lateral") if "ocupacion_lateral" in x else x.get("error")
        if k not in res or ocup > res[k][1]:
            res[k] = (f"{'–'.join(x['par'])} ({x['clase']})", ocup, error)
    return res


def corte_salino(d):
    """El corte de los puentes salinos de un bridges_results/summary.json (Å entre un O del ácido y un N de la base,
    el --cutoff del job; sin la clave, el de por defecto, 4: bridges.py la escribe siempre), o None si no se lee"""
    try:
        return float(d.get("cutoff", 4.0))
    except (TypeError, ValueError):
        return None


def cambio_protonacion(carpeta_ref, carpeta):
    """[(clave, estado, el de la referencia)] si las dos carpetas son de estados distintos del mismo proyecto que solo
    se distinguen en [protonation] (los que escribe makep system review para los dudosos de cerca del foco, o los
    puestos a mano), o None. El de cada uno: el de su [protonation] o, si no lo pone, el nombre del residuo en su
    build (numbering.txt)"""
    from modulos import proyecto
    import sistema_utils as su
    from utils import numeracion_proyecto
    r = proyecto.raiz(carpeta_ref)
    if not r or proyecto.raiz(carpeta) != r:
        return None
    import configparser
    try:  # un system.conf que no se lee no para la comparación: sin esta sección
        a, b = proyecto.estado_de(carpeta_ref, r), proyecto.estado_de(carpeta, r)
        p = proyecto.leer(r) if a and b and a != b else None
        if p is None:
            return None
        ca, cb = su.conf_estado(p, a), su.conf_estado(p, b)
    except (OSError, ValueError, configparser.Error):
        return None
    if any(ca[s] != cb[s] for s in ca if s != "protonation"):
        return None  # otra mutación, otro ligando...: no es una decisión de protonación
    na, nb = ({k: n for k, n in numeracion_proyecto(c).values()} for c in (carpeta_ref, carpeta))
    res = []
    for k in dict.fromkeys(list(ca["protonation"]) + list(cb["protonation"])):
        va, vb = ca["protonation"].get(k), cb["protonation"].get(k)
        if va != vb:
            res.append((k, vb or nb.get(k) or "the usual state", va or na.get(k) or "the usual state"))
    return res or None


def medidas_estado(cmp, ref, grupo, claves):
    """Lo que se compara entre las réplicas de referencia y las de un estado (índices en carpetas), con un valor por
    réplica: [(medida, unidad, umbral, valores ref, valores estado)]. De cada ligando común (makep submit-ligand) los
    frames con la pose a menos de 2 Å, el tiempo en el sitio y la fracción de sus contactos nativos (Q, en %), y la
    ocupación de cada residuo con el que interacciona (makep submit-interactions: cualquier tipo, el mayor; >= 20 %
    en alguna réplica, y siempre los que cambian: claves); su ΔG de MM-GBSA, y los puentes salinos y de H de los
    residuos que cambian (makep submit-bridges)"""
    carpetas = cmp.carpetas
    import ficha_ligando
    import informe_mmgbsa
    import tarjeta_interacciones
    todos = ref + grupo
    res = []
    fichas = {i: {cmp.etiqueta_ligando(x["ficha"]): x
                  for x in (ficha_ligando.cargar(carpetas[i]) or {}).get("ligandos", [])} for i in todos}
    for f in [f for f in fichas[todos[0]] if all(f in fichas[i] for i in todos)]:
        def q_pct(x):
            q = ((x.get("contactos_nativos") or {}).get("q") or {}).get("media")
            return None if q is None else 100.0 * q
        for medida, valor in (("pose < 2 Å", lambda x: (x.get("rmsd") or {}).get("menor_2")),
                              ("in the site", lambda x: x.get("en_sitio")), ("native contacts (Q)", q_pct)):
            vr, vg = [valor(fichas[i][f]) for i in ref], [valor(fichas[i][f]) for i in grupo]
            if None not in vr + vg:
                res.append((f"{f}: {medida}", "%", cmp.cambio, vr, vg))
    # la ocupación de cada residuo con el que interacciona (cualquier tipo, el mayor), por su número del PDB: ASP
    # A:25 y ASH A:25 son uno. De las interacciones de cada ligando común (interactions_results/summary.json)
    huellas = {i: {cmp.etiqueta_ligando(x["ficha"]): x
                   for x in (tarjeta_interacciones.cargar(carpetas[i]) or {}).get("ligandos", [])} for i in todos}
    for f in [f for f in huellas[todos[0]] if all(f in huellas[i] for i in todos)]:
        ocup, etiquetas_res = {i: {} for i in todos}, {}
        for i in todos:
            for x in huellas[i][f].get("interacciones") or []:
                if x.get("tipo") in tarjeta_interacciones.APARTE:
                    continue
                k = clave_residuo(x["residuo"])
                ocup[i][k] = max(ocup[i].get(k, 0.0), x["ocupacion"])
                etiquetas_res.setdefault(k, x["residuo"])  # la de la referencia, que va primero
        maximo = {k: max(ocup[i].get(k, 0.0) for i in todos) for k in etiquetas_res}
        for k in sorted(etiquetas_res, key=lambda k: (k not in claves, -maximo[k], k)):
            if k in claves or maximo[k] >= 20:
                res.append((f"{f}–{etiquetas_res[k]}", "%", cmp.cambio, [ocup[i].get(k, 0.0) for i in ref],
                            [ocup[i].get(k, 0.0) for i in grupo]))
    dg = {i: {x["ligando"]: (x["componentes"]["DELTA TOTAL"][0], x.get("config") or {})
              for x in (informe_mmgbsa.cargar(carpetas[i]) or {}).get("ligandos", [])
              if (x.get("componentes") or {}).get("DELTA TOTAL")} for i in todos}
    for lig in [x for x in dg[todos[0]] if all(x in dg[i] for i in todos)]:
        # solo con el mismo método (GB y sal) en todas: otro igb da otro ΔG sin que cambie la protonación
        if len(set(informe_mmgbsa.claves_metodo([dg[i][lig][1] for i in todos]))) == 1:
            res.append((f"{lig}: ΔG MM-GBSA", "kcal/mol", DELTA_DG, [dg[i][lig][0] for i in ref],
                        [dg[i][lig][0] for i in grupo]))
    puentes, cortes = {}, set()
    for i in todos:
        try:
            with open(os.path.join(carpetas[i], "bridges_results", "summary.json")) as fh:
                d = json.load(fh)
                puentes[i] = pares_puentes(d)
                cortes.add(corte_salino(d))
        except (OSError, ValueError, AttributeError):
            break
    else:
        pares = {}
        for i in todos:
            for k, (et, _, _) in puentes[i].items():
                if k[0] == "salt bridge" and (len(cortes) > 1 or None in cortes):
                    continue  # con otro corte la ocupación cambia sin que cambie la dinámica
                if k[1] in claves or k[2] in claves:
                    pares.setdefault(k, et)
        for k, et in pares.items():
            vr, vg = [puentes[i].get(k, ("", 0.0, None))[1] for i in ref], [puentes[i].get(k, ("", 0.0, None))[1]
                                                                          for i in grupo]
            if max(vr + vg) >= 20:
                res.append((f"{k[0]} {et}", "%", cmp.cambio, vr, vg))
    return res


MEDIDAS_AZAR = 10  # con tantas medidas o más, que cambie una sola puede ser azar (un intervalo del 95 % por medida)


def veredicto(vr, vg, umbral):
    """(Δ, intervalo, veredicto) de una medida entre la referencia y un estado (un valor por réplica): 'changes' si la
    diferencia de las medias es al menos el umbral y más que el intervalo del 95 % (la t de Welch), 'same' si el
    intervalo entero queda dentro de ± el umbral (no depende), 'undecided' si no es ninguna de las dos (el intervalo es
    demasiado ancho para saberlo) y 'one replica' si algún grupo tiene una (sin intervalo)"""
    delta = statistics.mean(vg) - statistics.mean(vr)
    ic = intervalo_welch(estad_replicas(vg), estad_replicas(vr))
    if ic is None:
        return delta, None, "one replica"
    if abs(delta) >= umbral and abs(delta) > ic:
        return delta, ic, "changes"
    if abs(delta) + ic < umbral:
        return delta, ic, "same"
    return delta, ic, "undecided"


def _cifra(v, unidad):
    return f"{v:.1f}" if unidad == "kcal/mol" else f"{v:.0f}"


def _diferencia(delta, ic, unidad):
    """'-45 ± 20 points', '+1.3 ± 0.9 kcal/mol'"""
    d = f"{delta:+.1f}" if unidad == "kcal/mol" else f"{delta:+.0f}"
    return d + (f" ± {_cifra(ic, unidad)}" if ic is not None else "") + (" kcal/mol" if unidad == "kcal/mol"
                                                                         else " points")


ORDEN_VEREDICTO = {"changes": 0, "undecided": 1, "one replica": 2, "same": 3}
NOMBRE_VEREDICTO = {"changes": "changes", "undecided": "more replicas", "one replica": "one replica",
                    "same": "does not depend"}


def seccion_protonacion(cmp):
    """¿Dependen los resultados de la protonación? Cada grupo que es un estado del mismo proyecto que el de referencia
    y solo cambia [protonation] (cambio_protonacion: los que escribe makep system review para los dudosos de cerca del
    foco): lo que se mide en los dos (medidas_estado) y si cambia, no depende o no se sabe con estas réplicas
    (veredicto), en una frase por estado y una tabla"""
    carpetas = cmp.carpetas
    ref = cmp.referencia
    if not ref:
        return ""
    g = cmp.grupos
    por = {}
    for i, x in enumerate(g["grupo"]):
        por.setdefault(x, []).append(i)
    frases, filas = [], []
    for grupo, indices in por.items():
        cambios = None if grupo == ref else cambio_protonacion(carpetas[por[ref][0]], carpetas[indices[0]])
        if not cambios:
            continue
        cambio = ", ".join(f"{k} {b} instead of {a}" for k, b, a in cambios)
        medidas = [(m, u, umbral, vr, vg) + veredicto(vr, vg, umbral)
                   for m, u, umbral, vr, vg in medidas_estado(cmp, por[ref], indices, {k for k, _, _ in cambios})]
        cuenta = {v: sum(1 for x in medidas if x[7] == v) for v in ORDEN_VEREDICTO}
        if not medidas:
            frase = ("nothing measured in both yet (makep submit-ligand, submit-mmgbsa or submit-bridges in the "
                     "replicas of both)")
        elif cuenta["changes"]:
            cambian = [x for x in medidas if x[7] == "changes"]
            # una sola de muchas: con un intervalo del 95 % por medida, una puede salir por azar (auditoría del
            # 05/11/2026: "depend on it" con 1 de 20)
            azar = cuenta["changes"] == 1 and len(medidas) >= MEDIDAS_AZAR
            frase = (("maybe the results depend on it. " if azar else "the results depend on it. ")
                     + f"{cuenta['changes']} of {len(medidas)} measures change"
                     + (f" (with {len(medidas)} measures, one can change by chance: more replicas would tell)"
                        if azar else "") + ": "
                     + ", ".join(f"{m} {_diferencia(d, ic, u)}" for m, u, _, _, _, d, ic, _ in cambian[:4])
                     + (" and more" if len(cambian) > 4 else ""))
        elif cuenta["same"] == len(medidas):
            frase = (f"what was measured does not depend on it (the {len(medidas)} measures, each with its 95 % "
                     "interval within its threshold)")
        else:
            otras = len(medidas) - cuenta["same"]
            razon = "an interval too wide to tell" if cuenta["undecided"] else "one replica in a group (no interval)"
            frase = ("cannot be told with these replicas. No measure changes"
                     + (f", {cuenta['same']} of {len(medidas)} {'does' if cuenta['same'] == 1 else 'do'} not depend "
                        f"and the other{'s' if otras > 1 else ''} {'has' if otras == 1 else 'have'} {razon}"
                        if cuenta["same"] else f" and {'it has' if otras == 1 else 'all have'} {razon}")
                     + ". More replicas in both would tell")
        frases.append(f"<li><b>{e(grupo)}</b> ({e(cambio)}): {e(frase)}.</li>")
        medidas.sort(key=lambda x: (ORDEN_VEREDICTO[x[7]], -abs(x[5])))
        for m, u, _, vr, vg, d, ic, v in medidas[:MAX_CAMBIOS]:
            filas.append([e(grupo), e(m), e(" · ".join(_cifra(x, u) for x in vr)),
                          e(" · ".join(_cifra(x, u) for x in vg)), e(_diferencia(d, ic, u)), e(NOMBRE_VEREDICTO[v])])
        if len(medidas) > MAX_CAMBIOS:
            filas.append([e(grupo), e(f"and {len(medidas) - MAX_CAMBIOS} more"), "", "", "", ""])
    if not frases:
        return ""
    return (f"<h2>Does it depend on the protonation?</h2><ul>{''.join(frases)}</ul>"
            + (tabla(["State", "Measure", f"{ref} (each replica)", "State (each replica)", "Δ (95 % CI)", ""], filas)
               if filas else "")
            + f"<p class='nota'>The states of this project that differ from {e(ref)} only in [protonation] (makep "
              "system review writes them for the doubtful protonations near the focus). One value per replica: from "
              "makep submit-ligand the frames with the pose under 2 Å, the time in the site and the occupancy of each "
              "residue the ligand touches (in 20 % of the frames or more in some replica, and always the changed "
              "residue), the ΔG of makep submit-mmgbsa and, from makep submit-bridges, the salt bridges and H bonds "
              f"of the changed residue. Changes: the mean of the state minus that of {e(ref)} is at least "
              f"{cmp.cambio:g} points ({DELTA_DG:g} kcal/mol for the ΔG) and more than the 95 % interval of the "
              "difference (Welch's t). Does not depend: the whole interval is within those limits. More replicas: "
              "neither of the two, the interval is too wide to tell.</p>")


def leer_serie(pares):
    """['9LI=F0K', 'A=B=C'] -> {'9LI': '9LI/F0K', 'F0K': '9LI/F0K', ...}. ValueError si alguno no tiene '='"""
    res = {}
    for par in pares or []:
        nombres = [x.strip() for x in par.split("=") if x.strip()]
        if len(nombres) < 2:
            raise ValueError(f"--ligand {par}: the ligands of the same site, separated by '=' (9LI=F0K)")
        for n in nombres:
            res[n] = "/".join(nombres)
    return res


def etiqueta_ligando(ficha, serie=None):
    """El nombre común de un ligando de la serie ('F0K' -> '9LI/F0K', 'F0K#2' -> '9LI/F0K#2', 'F0K0' (RMSD) ->
    '9LI/F0K0'), o el suyo. serie: la de --ligand (Comparacion.serie)"""
    if not serie:
        return ficha
    base, almohadilla, copia = ficha.partition("#")
    if base in serie:
        return serie[base] + almohadilla + copia
    for k in range(len(ficha) - 1, 0, -1):  # 'SF4170' = SF4 + 170: el nombre puede acabar en cifra
        if ficha[k:].isdigit() and ficha[:k] in serie:
            return serie[ficha[:k]] + ficha[k:]
    return ficha


# ---------------------------------------------------------------- datos

def leer_dat(ruta, col_x=0, col_y=1):
    """(xs, ys) de dos columnas de un .dat (utils.columnas_dat: una fila mala se salta entera)"""
    from utils import columnas_dat
    return columnas_dat(ruta, col_x, col_y)


def ns_por_frame(carpeta):
    """Tiempo por frame de la dinámica de una réplica (utils.ns_por_frame, la regla de los jobs y de status). None si
    no se sabe"""
    from utils import ns_por_frame_carpeta
    if not os.path.isdir(carpeta):
        return None
    return ns_por_frame_carpeta(carpeta)[0]


def eje_tiempo(carpeta, frames):
    """frames (1, 2, ... de rmsd_prot.dat) -> ns, con start/stride de rmsd_info.json si existe"""
    info = leer_json(os.path.join(carpeta, "rmsd_info.json"), {})
    ns = info.get("ns_por_frame") or ns_por_frame(carpeta)
    start, stride = info.get("start") or 1, info.get("stride") or 1
    if not ns:  # sin tiempo por frame: en frames, y no "supuesto" (no se ha calculado ningún tiempo)
        return frames, "frame", False
    return [(start + (k - 1) * stride) * ns for k in frames], "time (ns)", not info  # frame i = i·dt


def _partir_etiqueta(etiqueta, serie=()):
    """'F0K175' -> ('F0K', 175): el nombre de residuo y su número del top. Un nombre puede acabar en cifra (SF4170):
    el de la serie si lo es, si no el de 3 letras, si no el más largo de hasta 4. (nombre, None) si no lleva número"""
    cortes = [(etiqueta[:i], int(etiqueta[i:])) for i in range(1, len(etiqueta))
              if etiqueta[i:].isdigit() and etiqueta[i] != "0"]
    if not cortes:
        return etiqueta, None
    for nombre, numero in cortes:
        if nombre in serie:
            return nombre, numero
    tres = [c for c in cortes if len(c[0]) == 3]
    cuatro = [c for c in cortes if len(c[0]) <= 4]
    return (tres or cuatro or cortes)[-1]


def fichas_ligandos(etiquetas, nombres=None, serie=()):
    """{etiqueta (nombre + número del top, 'F0K175'): ficha ('F0K' con una copia; con varias, 'F0K#1', 'F0K#2' por
    número: utils.fichas_ligandos, la de las fichas y la tarjeta)}. Con el número del top, las réplicas de proyectos o
    estados con otra numeración (una serie, --ligand
    9LI=F0K, o un estado con un residuo de menos) no casaban. nombres: {etiqueta: nombre de residuo} si se sabe (los
    resultados nuevos lo guardan). serie: la de --ligand"""
    partes = {}
    for et in etiquetas:
        nombre = (nombres or {}).get(et)
        if nombre and et.startswith(nombre) and et[len(nombre):].isdigit():
            partes[et] = (nombre, int(et[len(nombre):]))
        else:
            partes[et] = _partir_etiqueta(et, serie or ())
    res = {}
    for et, (nombre, numero) in partes.items():
        if numero is None:
            res[et] = et
            continue
        orden = sorted(n for nm, n in partes.values() if nm == nombre and n is not None)
        k = orden.index(numero) + 1
        res[et] = nombre + (f"#{k}" if len(orden) > 1 else "")
    return res


def cargar_replica(carpeta, serie=None):
    """Las curvas de una réplica (el RMSD de la proteína y de sus ligandos, el RMSF). serie: la de --ligand, para el
    nombre de sus ligandos"""
    datos = {"carpeta": carpeta}
    frames, rmsd = leer_dat(os.path.join(carpeta, "rmsd_prot.dat"))
    if rmsd:
        datos["rmsd_x"], datos["eje_x"], datos["eje_supuesto"] = eje_tiempo(carpeta, frames)
        datos["rmsd"] = rmsd
    datos["rmsf_x"], datos["rmsf"] = leer_dat(os.path.join(carpeta, "rmsf_prot.dat"))
    datos["ligandos"] = {}
    try:
        with open(os.path.join(carpeta, "rmsd_info.json")) as f:
            nombres = json.load(f).get("ligandos") or {}
    except (OSError, ValueError, AttributeError):
        nombres = {}
    ficheros_lig = {m.group(1): f for f in sorted(os.listdir(carpeta))
                    for m in [re.fullmatch(r"rmsd_ligand_(.+)\.dat", f)] if m}
    fichas = fichas_ligandos(list(ficheros_lig), nombres, serie)
    for et, fichero in ficheros_lig.items():
        fr, v = leer_dat(os.path.join(carpeta, fichero))
        if v:
            x, eje, _ = eje_tiempo(carpeta, fr)
            datos.setdefault("eje_x", eje)  # sin rmsd_prot.dat, el de sus ligandos
            datos["ligandos"][etiqueta_ligando(fichas[et], serie)] = (x, v)
    return datos


def etiquetas(carpetas):
    """Nombre corto de cada carpeta: la ruta desde la carpeta común, sin carpetas genéricas finales"""
    absolutas = [os.path.abspath(c) for c in carpetas]
    comun = os.path.commonpath(absolutas) if len(absolutas) > 1 else os.path.dirname(absolutas[0])
    nombres = []
    for ruta in absolutas:
        partes = [p for p in os.path.relpath(ruta, comun).split(os.sep) if p not in (".", "")]
        while len(partes) > 1 and partes[-1].lower() in CARPETAS_GENERICAS:
            partes.pop()
        nombres.append("/".join(partes) or os.path.basename(ruta))
    return nombres


def agrupar(carpetas, a_mano=None):
    """
    {"grupo": [etiqueta o None], "color": [1-8], "raya": [0-3], "varios": bool} de las carpetas comparadas.
    Grupo = el sistema de cada réplica (la carpeta de rN: un estado o un proyecto): las réplicas de estados o
    proyectos distintos no son réplicas entre sí. Antes la fila "Mean across replicas" mezclaba WT con los mutantes,
    o dos compuestos. Con varios grupos, el color es el del grupo y cada réplica lleva una raya distinta. Carpetas
    que no son de un proyecto (R1/dyn, R2/dyn): un solo grupo, como antes. a_mano: los de --group, {carpeta real:
    grupo} (Comparacion.grupos)
    """
    from modulos import proyecto
    sistemas = []
    for c in carpetas:
        rep, paso = proyecto.replica_de(c)
        real = os.path.realpath(c)
        sistemas.append(os.path.dirname(real if paso is None else os.path.dirname(real)) if rep else None)
    if a_mano:  # --group: los grupos que se dan, con su nombre
        sistemas = [a_mano.get(os.path.realpath(c)) for c in carpetas]
    distintos = list(dict.fromkeys(sistemas))
    n = len(carpetas)
    # Todas las carpetas entran: con más que colores (o que rayas en un grupo), los estilos de las curvas se repiten
    # (estilos_repetidos lo dice). Antes las de más se quitaban de todo, también de las medias, y cuáles dependía del
    # orden de las carpetas: con 5 réplicas por estado, Δ +0,00 o -0,50 en vez de -0,40
    if None in distintos or len(distintos) < 2:
        # cada réplica con su color y su raya: dos curvas iguales no se tapan (r1 y r2 idénticas: la naranja
        # tapaba la azul)
        res = {"grupo": [None] * n, "color": [i % MAX_REPLICAS + 1 for i in range(n)],
               "raya": [i % MAX_POR_GRUPO for i in range(n)], "varios": False}
    else:
        nombres = {x: x for x in distintos} if a_mano else dict(zip(distintos, etiquetas(distintos)))
        cuenta, raya = {}, []
        for sist in sistemas:
            raya.append(cuenta.get(sist, 0) % MAX_POR_GRUPO)
            cuenta[sist] = cuenta.get(sist, 0) + 1
        res = {"grupo": [nombres[x] for x in sistemas],
               "color": [distintos.index(x) % MAX_REPLICAS + 1 for x in sistemas], "raya": raya, "varios": True}
    return res


class Comparacion:
    """El contexto de una comparación: las carpetas, sus nombres y lo que piden las opciones de makep compare
    (--min-change, --ligand, --ref, --group). Se crea uno por comparación (comparar, la de cada estado en el report del
    proyecto, makep landscape) y lo reciben las tablas de compare y la tabla_compare de los módulos del registro.
    Antes eran globales del módulo que main rellenaba (y landscape cambiaba): una segunda comparación en el mismo
    proceso arrastraba lo de la primera"""

    def __init__(self, carpetas, nombres=None, cambio=DELTA_PUENTE, serie=None, referencia=None, grupos=None):
        self.carpetas = list(carpetas)
        self.nombres = list(nombres) if nombres is not None else etiquetas(self.carpetas)
        # --min-change: los puntos de ocupación de un cambio en los puentes de la proteína, las interacciones de un
        # ligando y lo que depende de la protonación. Los 30 de antes dejaban fuera un puente de H que pasa del 95 al
        # 70 % en una serie
        self.cambio = float(cambio)
        # --ligand: una serie de compuestos (makep compare ../kras_9li ../kras_bi2852 --ligand 9LI=F0K). Los ligandos
        # del mismo sitio tienen nombres distintos en cada proyecto, y con un nombre común salen en las mismas columnas
        # y filas: {nombre de residuo: nombre común ('9LI/F0K')}
        self.serie = dict(serie or {})
        # --ref: el grupo frente al que se miran las diferencias (ΔRMSF, puentes que se ganan y se pierden)
        self.pedida = referencia
        # --group NOMBRE=carpeta1,carpeta2: {carpeta real: grupo}, en vez del sistema de cada réplica
        self.a_mano = dict(grupos or {})
        self._grupos = None

    @property
    def grupos(self):
        """agrupar de estas carpetas (se calcula una vez)"""
        if self._grupos is None:
            self._grupos = agrupar(self.carpetas, self.a_mano)
        return self._grupos

    @property
    def referencia(self):
        """El nombre del grupo de referencia, o None si no hay grupos"""
        g = self.grupos
        if not g["varios"]:
            return None
        grupos = list(dict.fromkeys(g["grupo"]))
        pedida = self.pedida
        if pedida:
            for x in grupos:
                if x == pedida or os.path.basename(x).lower() == pedida.lower():
                    return x
            print(f"Warning: --ref {pedida} is not one of {', '.join(grupos)}: the first one is used")
        # proposal: el estado de la propuesta del review frente a los que escribe para los dudosos de cerca del foco
        for nombre in ("wt", "proposal"):
            for x in grupos:
                if os.path.basename(x).lower() == nombre:
                    return x
        return grupos[0]

    def estilo(self, i):
        """(color, raya) de la carpeta i para grafico_lineas"""
        g = self.grupos
        return (g["color"][i], g["raya"][i])

    def muestra(self, i):
        """El cuadradito del color de la carpeta i (el de su grupo) delante de su nombre en las tablas"""
        return f'<span class="muestra" style="background:var(--serie-{self.grupos["color"][i]})"></span>'

    def grupos_media(self, indices, minimo=2, estadistico="SD"):
        """[(etiqueta, [posiciones en indices])] de las filas de media: indices = las carpetas (por su posición) que
        tienen datos en esa tabla. Un solo grupo: "Mean across replicas (± SD, n = 3)" con todas. Con estados o
        proyectos, una por grupo con al menos `minimo` réplicas ("Mean WT (± SD, n = 2)"), nunca mezclándolos.
        minimo=1: también los de una (lo medido de cada compuesto de una serie). estadistico: lo que es el ± de esas
        filas (SD entre las medias de las réplicas; SEM en MM-GBSA): con n = 3 difieren 1,7 veces, y la etiqueta lo
        dice"""
        g = self.grupos
        if not g["varios"]:
            return [(f"Mean across replicas (± {estadistico}, n = {len(indices)})", list(range(len(indices))))] \
                if len(indices) >= max(minimo, 1) else []
        por = {}
        for pos, i in enumerate(indices):
            por.setdefault(g["grupo"][i], []).append(pos)
        return [(f"Mean {grupo} (± {estadistico}, n = {len(ps)})", ps)
                for grupo, ps in por.items() if len(ps) >= minimo]

    def filas_delta(self, indices, columnas, decimales=2, circulares=()):
        """Las filas "Δ <grupo> − <referencia>" de una tabla con estados o proyectos (self.referencia): por columna,
        la diferencia de las medias de las réplicas de cada grupo y las de la referencia, ± el semiancho de su
        intervalo del 95 % (t de Welch sobre las medias de las réplicas, intervalo_welch), en negrita si no incluye el
        0. Antes las tablas daban la media de cada grupo y había que restar a ojo, sin saber si la diferencia era más
        que el ruido entre réplicas (consejo del 10/11/2026). indices = las carpetas con datos (como grupos_media);
        columnas = [[valor de cada una de ellas, o None]]; decimales: uno o uno por columna; circulares: las columnas
        de diedros (la diferencia, en (-180, 180]). [] sin grupos"""
        ref = self.referencia
        if ref is None:
            return []
        g = self.grupos["grupo"]
        por = {}
        for pos, i in enumerate(indices):
            por.setdefault(g[i], []).append(pos)
        if ref not in por:
            return []

        def nombre(x):
            return os.path.basename(x) if x else "-"
        filas = []
        for grupo, ps in por.items():
            if grupo == ref:
                continue
            fila = [e(f"Δ {nombre(grupo)} − {nombre(ref)}")]
            for k, col in enumerate(columnas):
                dec = decimales[k] if isinstance(decimales, (list, tuple)) else decimales
                a = [col[p] for p in ps if col[p] is not None]
                b = [col[p] for p in por[ref] if col[p] is not None]
                if not a or not b:
                    fila.append("-")
                    continue
                if k in circulares:  # la media circular de cada grupo y las desviaciones a ella, en (-180, 180]
                    def centro(v):
                        return math.degrees(math.atan2(sum(math.sin(math.radians(x)) for x in v),
                                                       sum(math.cos(math.radians(x)) for x in v)))
                    ca, cb = centro(a), centro(b)
                    a = [ca + (x - ca + 180) % 360 - 180 for x in a]
                    b = [cb + (x - cb + 180) % 360 - 180 for x in b]
                    d = (ca - cb + 180) % 360 - 180
                else:
                    d = statistics.mean(a) - statistics.mean(b)
                ic = intervalo_welch(estad_replicas(a), estad_replicas(b))
                texto = f"{d:+.{dec}f}" + (f" ± {ic:.{dec}f}" if ic is not None else "")
                fila.append(f"<b>{e(texto)}</b>" if ic is not None and abs(d) > ic else e(texto))
            filas.append(fila)
        return filas

    def nota_delta(self, filas):
        """La nota de las filas de filas_delta, con el nombre de la referencia, o []"""
        return nota_delta(filas, os.path.basename(self.referencia or ""))

    def etiqueta_ligando(self, ficha):
        """El nombre común de un ligando de la serie (--ligand), o el suyo"""
        return etiqueta_ligando(ficha, self.serie)


def nota_delta(filas, ref_nombre=None):
    """La nota de las filas de filas_delta, o [] si no hay"""
    if not filas:
        return []
    return ["Δ rows: the mean of each group minus that of the reference" + (f" ({ref_nombre})" if ref_nombre else "")
            + " ± the half-width of its 95 % interval (Welch's t over the replica means: with 2 or 3 replicas it is "
            "wide). In bold if the interval does not include 0. Without ±, a group with one replica. The reference is "
            "--ref, or the group called WT, or proposal, or the first one."]


def residuo_en(etiqueta, numeracion):
    """¿Tiene la réplica (numeracion: el numbering.txt de su build) el residuo 'THR A:877'? None si lo tiene (también
    en otro estado: HID por HIE) o no se sabe (sin numbering.txt, una etiqueta sin cadena), y si no: lo que tiene en su
    sitio ('ALA A:877') o False (nada: otra cadena, un residuo que el build quitó)"""
    from utils import _MISMO_AA
    m = re.fullmatch(r"(\S+) ([^\s:]+:-?\d+[A-Za-z]?)", str(etiqueta))
    if not m or not numeracion:
        return None
    nombres = [n for clave, n in numeracion.values() if clave == m.group(2)]
    if not nombres:
        return False
    base = _MISMO_AA.get(m.group(1), m.group(1))  # otro tautómero o estado (HID, HIE): el mismo residuo
    if any(_MISMO_AA.get(n, n) == base for n in nombres):
        return None
    return f"{nombres[0]} {m.group(2)}"


def clave_tautomero(etiqueta):
    """'HIE A:57' -> 'HIS A:57': otro estado del mismo residuo (utils._MISMO_AA) es la misma fila en compare"""
    from utils import _MISMO_AA
    partes = str(etiqueta).split(" ", 1)
    if len(partes) == 2 and partes[0] in _MISMO_AA:
        return f"{_MISMO_AA[partes[0]]} {partes[1]}"
    return etiqueta


# Lo que hace de una carpeta una réplica que comparar: los resultados de algún análisis que compare enseña. Antes solo
# rmsd_prot.dat, y en la ronda 8 del cluster (solo makep submit-metals en las réplicas de 1CZP) makep compare decía
# "0 replica(s) with rmsd results" y no hacía nada, aunque la tabla de los sitios metálicos sí sale sin el RMSD
RESULTADOS = informes.RESULTADOS  # los de los análisis del registro que compara (de los "resultados" de JOBS_CONFIG)


def tiene_resultados(carpeta, nombres=None):
    """¿Hay en la carpeta resultados de algún análisis que enseña compare? (nombres: lo que tiene, si ya se sabe)"""
    nombres = set(os.listdir(carpeta)) if nombres is None and os.path.isdir(carpeta) else set(nombres or ())
    return any(r in nombres for r in RESULTADOS)


def buscar_replicas(raiz, profundidad=4):
    encontradas = []
    for actual, dirs, ficheros in os.walk(raiz):
        if actual[len(raiz):].count(os.sep) >= profundidad:
            dirs[:] = []
        # lo que dejó un job que falló o una copia sin acabar (.makep_new_<id>, con su sasa_results) no es una réplica
        dirs[:] = sorted(d for d in dirs if not es_copia_job(d))
        if tiene_resultados(actual, ficheros + dirs):
            encontradas.append(os.path.relpath(actual, raiz))
            dirs[:] = []  # lo de dentro son sus resultados
    return encontradas



# ---------------------------------------------------------------- informe


# Lo propio de compare sobre el tema (tema.py): sus tablas van con los números a la derecha (la primera columna, el
# nombre, a la izquierda) y las filas de las medias resaltadas
ESTILO = """
.comparacion th, .comparacion td { text-align:right; white-space:nowrap; }
.comparacion th:first-child, .comparacion td:first-child { text-align:left; }
tr.media td { font-weight:600; border-top:2px solid var(--borde); }
"""


def leer_resultados(carpetas, subruta, compat=False):
    """El JSON de subruta (p.ej. 'sasa_results/summary.json') de cada carpeta, en su orden (None si no está o no se
    lee); con compat, también con el nombre de antes (ruta_compat). Lo que repetía cada tabla de compare"""
    return [leer_json(ruta_compat(os.path.join(c, subruta)) if compat else os.path.join(c, subruta))
            for c in carpetas]


def referencia_rmsd(carpeta):
    """Contra qué se midió el RMSD de la proteína: el nombre de la referencia externa (--super-ref), la de su sistema
    ("referencia" de rmsd_meta.json: la min2, la misma en todas, o la equilibración de cada réplica) o, en un rmsd de
    antes, "first frame" (el primero analizado de esa réplica). None si no hay metadatos (resultados de antes)"""
    from utils import leer_meta, coincide_prioridad
    m = leer_meta(os.path.join(carpeta, "rmsd_meta.json"))
    if not m:
        return None
    opciones = m.get("opciones") or {}
    ref = opciones.get("super_ref")
    if ref:
        return os.path.basename(ref)
    # la de su sistema, por lo que es (cada proyecto tiene su min2, con su nombre): el tramo no cambia la referencia
    propia = opciones.get("referencia")
    if propia:
        return ("the minimized structure (min2)" if coincide_prioridad(propia, "min2")
                else "the equilibrated structure of each replica")
    # sin --super-ref, el primer frame del tramo analizado: con --range 50% el del medio, y la curva empieza en 0 ahí
    # (antes las dos eran "first frame" y no se avisaba)
    inicio = m.get("inicio") or 1
    return "first frame" if inicio <= 1 else f"frame {inicio} (the first of its range)"


def tramos_rmsd(carpetas, nombres):
    """{nombre: '0–1000 ns'} del tramo del RMSD y el RMSF de cada réplica (rmsd_meta.json), de las que lo dicen"""
    from utils import leer_meta
    res = {}
    for n, c in zip(nombres, carpetas):
        m = leer_meta(os.path.join(c, "rmsd_meta.json"))
        if m and m.get("tramo_ns"):
            res[n] = "{:g}–{:g} ns".format(*m["tramo_ns"])
    return res


def tramos_meta(carpetas, nombres, subruta):
    """{nombre: '0–1000 ns'} del tramo de un análisis de cada réplica (tramo_ns de sus metadatos, utils.leer_meta;
    subruta, su carpeta de resultados), con ' (one frame out of 5)' si no los lee todos. De las que lo dicen"""
    from utils import leer_meta
    res = {}
    for n, c in zip(nombres, carpetas):
        m = leer_meta(ruta_compat(os.path.join(c, subruta)))
        if m and m.get("tramo_ns"):
            stride = m.get("stride") or 1
            res[n] = "{:g}–{:g} ns".format(*m["tramo_ns"]) + (f" (one frame out of {stride})" if stride != 1 else "")
    return res


def nota_tramos(carpetas, nombres, subruta, que="analysed"):
    """[el aviso] si las réplicas no se analizaron sobre el mismo tramo y con el mismo stride (tramos_meta), o [].
    Una regla para SASA, medidas, membrana y estructura secundaria: membrana y estructura secundaria comparaban el
    texto de --range de su summary.json, y dos réplicas de 1000 y 300 ns con "all" no avisaban, y "500ns-" y "50%"
    con los mismos frames sí"""
    tramos = tramos_meta(carpetas, nombres, subruta)
    if len(set(tramos.values())) <= 1:
        return []
    return [f"Warning: not all of them were {que} over the same range: "
            + ", ".join(f"{n} {t}" for n, t in tramos.items()) + "."]


def aviso_tramos(tramos):
    """El aviso de compare si el RMSD y el RMSF no son del mismo tramo en todas (un WT de 1 µs frente a un mutante de
    300 ns: el RMSF crece con lo que se muestrea, y su ΔRMSF no sería solo la mutación). None si son el mismo"""
    if len(set(tramos.values())) <= 1:
        return None
    return ("Warning: the RMSD and the RMSF were not analysed over the same range in all of them ("
            + ", ".join(f"{n} {t}" for n, t in tramos.items()) + "). The RMSF grows with the sampling (a longer "
            "run explores more), so their RMSF and ΔRMSF are not comparable: makep submit-rmsd again with the same "
            "--range in all")


def nota_partes(cmp):
    """La línea del resumen con la parte de la dinámica que cubre cada análisis de la página que tiene resultados en
    estas réplicas (informes.INFORMES, los que tienen compare), los de la misma juntos: "Part of the run analysed: RMSD
    / RMSF 0–500 ns. Interactions, SASA 250–500 ns.", con las réplicas de cada parte si un análisis no tiene la misma en
    todas. Delante, en negrita, si no es la misma en todos (no es un error: la SASA lee por defecto el último 20 %).
    nota_tramos y aviso_tramos solo miran las réplicas de un análisis. '' si ninguno tiene metadatos"""
    juntos, leidos = {}, []
    for x in informes.INFORMES:
        partes = {}
        for nombre, carpeta in zip(cmp.nombres, cmp.carpetas):
            if not x.compare or not vigencia.hay_resultados(x.job, carpeta):
                continue
            metas = vigencia.metadatos(x.job, carpeta)
            leidos += metas
            for texto in dict.fromkeys(vigencia.tramo(m) for m in metas or [{}]):  # sin inicio o sin fin, "None"
                partes.setdefault("not known" if "None" in texto else texto, []).append(nombre)
        if partes:
            texto = ", ".join(t + (f" ({', '.join(ns)})" if len(partes) > 1 else "") for t, ns in partes.items())
            juntos.setdefault(texto, []).append(x.titulo)
    if not leidos:
        return ""
    return ("<p class='nota'>" + ("<b>Not all the analyses cover the same part of the run.</b> "
                                  if len(vigencia.tramos_leidos(leidos)) > 1 else "")
            + e("Part of the run analysed: " + " ".join(f"{', '.join(ts)} {t}." for t, ts in juntos.items())) + "</p>")


def numeracion_uniprot(carpeta):
    """{acceso de UniProt: desfase} de las cadenas del proyecto de esa carpeta (00_source/source.json del review):
    desfase = número de UniProt - número del PDB, o None si no es uno solo (otra numeración). {} sin proyecto o sin
    review"""
    from modulos import proyecto
    raiz = proyecto.raiz(carpeta)
    try:
        with open(os.path.join(raiz, "00_source", "source.json")) as f:
            cadenas = (json.load(f).get("analisis") or {}).get("cadenas") or {}
    except (OSError, ValueError, TypeError, AttributeError):
        return {}
    res = {}
    for c in cadenas.values():
        accesos = [r.get("acceso") for r in c.get("referencias") or [] if r.get("base") == "UNP" and r.get("acceso")]
        if len(accesos) == 1:
            res.setdefault(accesos[0], c.get("desfase") if not c.get("otra_numeracion") else None)
    return res


def texto_desfase(d):
    """Cómo numera un proyecto su proteína frente a UniProt (desfase de numeracion_uniprot)"""
    if d is None:
        return "not as UniProt"
    if d == 0:
        return "as UniProt"
    return f"as UniProt {'-' if d > 0 else '+'} {abs(d)}"


def aviso_numeracion(cmp):
    """El aviso de compare si la misma proteína va numerada de otra forma en unos que en otros (2AMA numera el
    receptor de andrógenos como la literatura, UniProt - 1, y 7ZTZ como UniProt): los residuos se emparejan por su número
    del PDB, así que la Arg752 de uno es la Arg753 del otro. '' si no"""
    carpetas, nombres = cmp.carpetas, cmp.nombres
    grupos = cmp.grupos["grupo"]
    por_acceso = {}
    for n, g, c in zip(nombres, grupos, carpetas):
        for acc, d in numeracion_uniprot(c).items():
            por_acceso.setdefault(acc, {}).setdefault(d, [])
            if (g or n) not in por_acceso[acc][d]:
                por_acceso[acc][d].append(g or n)
    partes = [f"UniProt {acc} is numbered " + ", ".join(f"{texto_desfase(d)} in {', '.join(ns)}"
                                                         for d, ns in por.items())
              for acc, por in por_acceso.items() if len(por) > 1]
    if not partes:
        return ""
    return ("Warning: " + ". ".join(partes) + ". Residues are matched by their PDB number, so the same number is not "
            "the same residue in all of them: compare runs built from structures numbered the same way")


def cadenas_uniprot(carpeta):
    """{acceso de UniProt: {letras de las cadenas que se montan}} del proyecto de esa carpeta: las cadenas de
    numbering.txt de su build con un solo acceso en 00_source/source.json. {} sin proyecto, review o build"""
    from modulos import proyecto
    from utils import numeracion_proyecto
    raiz = proyecto.raiz(carpeta)
    try:
        with open(os.path.join(raiz, "00_source", "source.json")) as f:
            cadenas = (json.load(f).get("analisis") or {}).get("cadenas") or {}
    except (OSError, ValueError, TypeError, AttributeError):
        return {}
    montadas = {clave.split(":", 1)[0] for clave, _ in numeracion_proyecto(carpeta).values()}
    res = {}
    for letra, c in cadenas.items():
        accesos = [r.get("acceso") for r in c.get("referencias") or [] if r.get("base") == "UNP" and r.get("acceso")]
        if len(accesos) == 1 and letra in montadas:
            res.setdefault(accesos[0], set()).add(letra)
    return res


def aviso_cadenas(cmp):
    """El aviso de compare si la misma proteína va en una cadena con otra letra en unos que en otros (Abl: el WT de
    3OXZ es la cadena A y el T315I de 3IK3 la B): los residuos se emparejan por cadena y número, así que A:315 y B:315
    no son el mismo y las tablas salen con '-'. '' si no (o si comparten alguna letra)"""
    carpetas, nombres = cmp.carpetas, cmp.nombres
    grupos = cmp.grupos["grupo"]
    por_acceso = {}
    for n, g, c in zip(nombres, grupos, carpetas):
        for acc, letras in cadenas_uniprot(c).items():
            lista = por_acceso.setdefault(acc, {}).setdefault(frozenset(letras), [])
            if (g or n) not in lista:
                lista.append(g or n)
    partes = [f"UniProt {acc} is chain " + ", ".join(f"{','.join(sorted(letras))} in {', '.join(ns)}"
                                                     for letras, ns in por.items())
              for acc, por in por_acceso.items()
              if any(not (a & b) for a in por for b in por if a != b)]
    if not partes:
        return ""
    return ("Warning: " + ". ".join(partes) + ". Residues are matched by their chain and number, so the residues of "
            "one have no partner in the other: their rows show '-', and the same interaction comes out as absent in "
            "one and gained in the other. To compare them residue by residue, give both the same chain letter in the "
            "PDB before makep system review")


def nombres_ligandos(carpeta):
    """Los nombres de residuo de los ligandos analizados en una réplica (las fichas de ligand, interactions, SASA y
    MM-GBSA, sin su copia '#2'), en orden"""
    import glob
    res = []
    for ruta in [os.path.join(carpeta, d, "summary.json") for d in ("ligand_results", "interactions_results",
                                                                     "sasa_results")] \
            + sorted(glob.glob(os.path.join(carpeta, "mmgbsa_results", "*", "summary.json"))):
        d = leer_json(ruta_compat(ruta), tipo=dict)
        if d is None:
            continue
        for x in (d.get("ligandos") or []) if isinstance(d.get("ligandos"), list) else []:
            n = x.get("nombre") or str(x.get("ficha") or "").split("#")[0] if isinstance(x, dict) else None
            if n and n not in res:
                res.append(n)
        if d.get("nombre") and d["nombre"] not in res:  # MM-GBSA: uno por carpeta
            res.append(d["nombre"])
    return res


def aviso_ligandos(cmp):
    """El aviso de compare si los ligandos no tienen el mismo nombre en todas (DHT en 2AMA y HFT en 2AX6): las tablas
    de cada ligando (su ficha, sus interacciones, SASA, MM-GBSA) solo enseñan los que tienen todas, y antes desaparecían sin
    decir nada. Con un ligando distinto por grupo, el --ligand que los junta. '' si no"""
    carpetas, nombres = cmp.carpetas, cmp.nombres
    g = cmp.grupos
    por_grupo = {}
    for n, grupo, c in zip(nombres, g["grupo"], carpetas):
        ligs = [cmp.etiqueta_ligando(x) for x in nombres_ligandos(c)]
        if ligs:
            por_grupo.setdefault(grupo or n, set()).update(ligs)
    if len(por_grupo) < 2:
        return ""
    comunes = set.intersection(*por_grupo.values())
    propios = {k: sorted(v - comunes) for k, v in por_grupo.items()}
    if not any(propios.values()):
        return ""
    texto = ("Warning: the ligands are not the same in all of them (" + ", ".join(
        f"{', '.join(v) or 'none of its own'} in {k}" for k, v in propios.items()) + "): the tables of each ligand "
        "(its card, its interactions, SASA, MM-GBSA) only show those that all have" + (f" ({', '.join(sorted(comunes))})"
                                                                              if comunes else ""))
    if all(len(v) == 1 for v in propios.values()):
        texto += (". To compare them as the same ligand (a series of compounds): makep compare ... --ligand "
                  + "=".join(v[0] for v in propios.values()))
    return texto


def giros_build(carpeta):
    """Los residuos girados ([flips]) del build de la réplica ('A:733 GLN'), de su system.json, o None si no se sabe"""
    from utils import carpeta_build, leer_sistema
    build = carpeta_build(carpeta)
    sistema = leer_sistema(build)
    if sistema is None:
        return None
    try:
        return list((sistema.get("cambios") or {}).get("giros") or [])
    except (TypeError, AttributeError):
        return None


def aviso_giros(cmp, maximo=8):
    """La nota de compare si los grupos se montaron con otros [flips] (el review los decide con cada estructura: en el
    receptor de andrógenos la Gln733 se gira en cuatro de cinco cristales): una diferencia de puentes de H o de
    contactos de esos residuos puede venir del giro y no del ligando o la mutación. '' si no"""
    carpetas, nombres = cmp.carpetas, cmp.nombres
    g = cmp.grupos
    por_grupo = {}
    for n, grupo, c in zip(nombres, g["grupo"], carpetas):
        giros = giros_build(c)
        if giros is not None:
            por_grupo.setdefault(grupo or n, set()).update(giros)
    if len(por_grupo) < 2:
        return ""
    def orden(x):  # 'A:733 GLN': por cadena y número
        clave = x.split()[0]
        return clave.split(":")[0], int(re.sub(r"\D", "", clave.split(":")[-1]) or 0)
    todos = sorted(set.union(*por_grupo.values()), key=orden)
    distintos = [x for x in todos if not all(x in v for v in por_grupo.values())]
    if not distintos:
        return ""
    partes = [(f"{x.split()[1]} " if len(x.split()) > 1 else "") + f"{x.split()[0]} ("
              + ", ".join(k for k, v in por_grupo.items() if x in v) + ")" for x in distintos[:maximo]]
    return ("Note: not all of them were built with the same side chains flipped ([flips] of makep system review, "
            "decided on each structure, in parentheses where it is flipped): " + ", ".join(partes)
            + (f" and {len(distintos) - maximo} more" if len(distintos) > maximo else "")
            + ". A difference in the H bonds or contacts of those residues can come from the flip, not from the ligand "
            "or the mutation")


def inicio_equilibrado(carpeta):
    """Desde dónde está equilibrada una réplica para la tabla resumen de compare: la parte equilibrada del job rmsd
    (utils.equilibracion_series en rmsd_meta.json) con la regla de status (utils.propuesta_equilibracion): "start",
    "98 ns", "none (from 170 ns)" si es pasada la mitad, o "-" sin ella (un rmsd de antes). Si las réplicas no
    coinciden, la proteína no ha convergido en ese tiempo (ronda 12: 98 y 170 ns en dos de 4DST)"""
    from utils import leer_meta, propuesta_equilibracion, texto_ns, ns_propuesto
    eq = ((leer_meta(os.path.join(carpeta, "rmsd_meta.json")) or {}).get("opciones") or {}).get("equilibracion")
    if not eq or not eq.get("series"):
        return "-"
    p = propuesta_equilibracion(eq)
    if eq.get("ns") is None:
        cuando = f"frame {eq['frame']}"
    elif not p:  # dónde se equilibra, como lo escribe status (sin propuesta)
        cuando = f"{texto_ns(round(eq['ns'], 2))} ns"
    else:  # el inicio que propone status: con round() podía dar 0,1 ns antes (8 ns con 8.1ns- en status)
        cuando = f"{texto_ns(ns_propuesto(eq['ns']))} ns"
    if not p:
        return f"none (from {cuando})"
    return "start" if p["frame"] <= min(d["frames"][0] for d in eq["series"].values()) else cuando


def tabla_resumen(cmp, replicas):
    nombres = cmp.nombres
    filas, por_rep = [], []
    for i, (r, n) in enumerate(zip(replicas, nombres)):
        v = r.get("rmsd", [])
        mitad = v[len(v) // 2:]
        m2 = media(mitad) if mitad else None
        # los residuos de la curva (sin los caps del build): la media con el NME de 4DST daba 1,44 Å y la curva 1,38
        por_residuo = rmsf_por_residuo(cmp.carpetas[i], r) if r.get("rmsf") else {}
        rmsf = media([v for _, v in por_residuo.values()]) if por_residuo else None
        por_rep.append((m2, max(v) if v else None, rmsf))
        filas.append(
            f"<tr><td>{cmp.muestra(i)}{e(n)}</td>"
            f"<td>{len(v) or '-'}</td>"
            f"<td>{f'{statistics.mean(v):.2f}' if v else '-'}</td>"
            f"<td>{f'{m2:.2f} ± {statistics.pstdev(mitad):.2f}' if mitad else '-'}</td>"
            f"<td>{f'{max(v):.2f}' if v else '-'}</td>"
            f"<td>{f'{rmsf:.2f}' if rmsf is not None else '-'}</td>"
            f"<td>{e(inicio_equilibrado(r['carpeta']))}</td></tr>")
    con = [i for i, x in enumerate(por_rep) if x[0] is not None]
    for etiqueta, ps in cmp.grupos_media(con):
        sel = [por_rep[con[p]] for p in ps]
        filas.append(
            f'<tr class="media"><td>{e(etiqueta)}</td><td></td><td></td>'
            f"<td>{media_sd([x[0] for x in sel])}</td>"
            f"<td>{media_sd([x[1] for x in sel]).split(' ±')[0]}</td>"
            f"<td>{media_sd([x[2] for x in sel]).split(' ±')[0]}</td><td></td></tr>")
    return envoltura_tabla(["Replica", "Frames", "Mean RMSD (Å)", "RMSD 2nd half (Å)", "Max RMSD (Å)",
                            "Mean RMSF (Å)", "Equilibrated from"], "".join(filas))


def tabla_hbonds(cmp):
    """Puentes de H con el criterio estricto (el de hbond de cpptraj) por residuo de cada ligando común (por ficha),
    de lo que deja el job interactions (hbonds_strong de su summary.json: tarjeta_interacciones.puentes_estrictos):
    ocupación en cada réplica con su error por bloques, media ± desviación entre réplicas, en cuántas pasa de la
    ocupación mínima y la diferencia de cada grupo con la referencia. Filas: los residuos que la pasan en alguna
    réplica"""
    carpetas, nombres = cmp.carpetas, cmp.nombres
    import tarjeta_interacciones
    datos = [tarjeta_interacciones.puentes_estrictos(tarjeta_interacciones.cargar(c)) for c in carpetas]
    con = [(i, n, d) for i, (n, d) in enumerate(zip(nombres, datos)) if d]
    if not con:
        return ""
    medias = cmp.grupos_media([i for i, _, _ in con])
    varios = cmp.grupos["varios"]
    minimo = tarjeta_interacciones.MIN_ESTRICTOS
    # con el número del PDB (resultados de antes con el del top: se convierten con el numbering.txt de cada réplica)
    from utils import numeracion_proyecto, a_pdb
    por_rep, numeraciones, vistos, errores_ocup, estado_rep = [], [], {}, {}, {}
    for i, _, d in con:
        numeracion = numeracion_proyecto(carpetas[i])
        numeraciones.append(numeracion)
        fichas_rep = {}
        for lig in d.get("ligandos", []):
            ocup = {}
            for r in lig.get("residuos", []):
                et = a_pdb(r["residuo"], numeracion)
                # una His que es HIE en un proyecto y HID en otro: una fila (antes dos), con los dos nombres
                clave = clave_tautomero(et)
                vistos.setdefault(clave, [])
                if et.split(" ", 1)[0] not in vistos[clave]:
                    vistos[clave].append(et.split(" ", 1)[0])
                ocup[clave] = r["ocupacion"]
                errores_ocup[(len(por_rep), cmp.etiqueta_ligando(lig["ficha"]), clave)] = r  # su error por bloques
                estado_rep[(len(por_rep), cmp.etiqueta_ligando(lig["ficha"]), clave)] = et.split(" ", 1)[0]
            fichas_rep[cmp.etiqueta_ligando(lig["ficha"])] = ocup
        por_rep.append(fichas_rep)
    fichas = [f for f in por_rep[0] if all(f in p for p in por_rep)]
    if not fichas:
        return ""
    partes = ["<h2>Hydrogen bonds of the ligands (strict criterion)</h2>"]
    ausentes, con_error, sin_meseta_ocup, todas_deltas = [], False, False, []

    def celda_ocupacion(k, ficha, r, x):
        """'45 ± 8 %' (el error por bloques de la ocupación de esa réplica), '45 %' sin él (una serie constante)"""
        nonlocal con_error, sin_meseta_ocup
        err = errores_ocup.get((k, ficha, r)) or {}
        # con estados distintos del residuo entre réplicas (HIE/HID A:57), el de esta
        estado = f" ({estado_rep[(k, ficha, r)]})" if len(vistos.get(r, [])) > 1 and (k, ficha, r) in estado_rep \
            else ""
        if err.get("error") is None:
            return f"{x:.0f} %{estado}"
        con_error = True
        sin_meseta_ocup = sin_meseta_ocup or err.get("meseta") is False
        return cifra(x, err["error"], err.get("meseta"), 0, " %") + estado
    for ficha in fichas:
        residuos = []
        for p in por_rep:
            for r, ocupacion in sorted(p[ficha].items(), key=lambda x: -x[1]):
                if ocupacion >= minimo and r not in residuos:
                    residuos.append(r)
        if not residuos:
            continue
        # una columna de media por grupo (WT, L99A...: nunca mezclando estados) y en cuántas réplicas pasa del mínimo
        # una columna Δ por grupo frente a la referencia, con su intervalo (filas_delta)
        # sin escapar: envoltura_tabla escapa la cabecera (filas_delta da la etiqueta ya escapada, para una celda)
        nombres_delta = [html.unescape(d[0]) for d in cmp.filas_delta([i for i, _, _ in con], [[0.0] * len(con)],
                                                                  0)]
        cab = (["Residue"] + [n for _, n, _ in con]
               + [(f"Mean ± SD (n = {len(ps)})" if not varios else etiqueta.replace("Mean ", "", 1).split(" (")[0]
                   + f" mean ± SD (n = {len(ps)})") for etiqueta, ps in medias]
               + ([f"Replicas ≥ {minimo:g} %"] if medias else []) + [f"{x} (points)" for x in nombres_delta])
        filas = []
        for r in residuos:
            # un residuo que esa réplica no tiene (THR A:877 en el mutante T877A, ALA ahí): '-', no 0 %
            otros = [residuo_en(r, n) for n in numeraciones]
            v = [p[ficha].get(r, 0.0) if otro is None else None for p, otro in zip(por_rep, otros)]
            for otro in otros:
                if otro and otro not in ausentes:
                    ausentes.append(otro)
            nombre = ("/".join(vistos[r]) + " " + r.split(" ", 1)[1] if len(vistos.get(r, [])) > 1 and " " in r
                      else (vistos.get(r) or [r.split(" ", 1)[0]])[0] + (" " + r.split(" ", 1)[1] if " " in r else ""))
            fila = [e(nombre)] + [f"{cmp.muestra(i)}" + (e(celda_ocupacion(k, ficha, r, x)) if x is not None else
                                                           f"- ({e(otro)})" if otro else "-")
                             for k, ((i, _, _), x, otro) in enumerate(zip(con, v, otros))]
            fila += [media_sd([v[p] for p in ps], 0, " %") for _, ps in medias]
            if medias:
                fila.append(" · ".join(f"{sum(v[p] >= minimo for p in ps if v[p] is not None)}/"
                                       f"{sum(v[p] is not None for p in ps)}" if any(v[p] is not None for p in ps)
                                       else "-" for _, ps in medias))
            deltas = cmp.filas_delta([i for i, _, _ in con], [v], 0)
            todas_deltas += deltas
            fila += [d[1] for d in deltas]
            filas.append(fila)
        cuerpo = "".join("<tr>" + "".join(f"<td>{c}</td>" for c in f) + "</tr>" for f in filas)
        partes.append(f"<h3>{e(ficha)}</h3>"
                      + envoltura_tabla(cab, cuerpo))
    notas = [f"From makep submit-interactions. Occupancy per residue: % of frames with at least one H bond of the "
             f"strict criterion between the ligand and that residue (those inside a salt bridge too). Rows: "
             f"the residues above {minimo:g} % in at least one replica (residues are compared by name and number)."
             + (" ±: the block error of the occupancy of each replica." if con_error else "")]
    notas += ([NOTA_SIN_MESETA] if sin_meseta_ocup else []) + cmp.nota_delta(
        todas_deltas)
    if ausentes:
        notas.append("-: that replica does not have the residue (in parentheses, what it has there: "
                     + ", ".join(ausentes) + "), so it cannot make that bond.")
    criterios = {(d.get("criterio", {}).get("dist"), d.get("criterio", {}).get("angulo")) for _, _, d in con}
    if len(criterios) > 1:
        notas.append("Warning: not all the replicas use the same distance/angle criterion.")
    else:  # el criterio siempre: no es el de las filas "H bond" de la tabla de interacciones
        dist, angulo = next(iter(criterios))
        hb = (dist if dist is not None else 3.0, angulo if angulo is not None else 135)
        notas.append(f"An H bond here: donor–acceptor ≤ {hb[0]:g} Å and angle D–H···A ≥ {hb[1]:g}° (the one of "
                     "cpptraj hbond, the strong column of the interaction cards), stricter than the H bond rows of "
                     "the interactions table above.")
    sin = [n for n, d in zip(nombres, datos) if not d]
    if sin:
        notas.append(f"Without them (no interactions analysis, or one made before they were kept: makep pipeline "
                     f"--outdated redoes it): {', '.join(sin)}.")
    return "".join(partes) + "".join(f"<p class='nota'>{e(n)}</p>" for n in notas)


def aviso_derivado(cmp):
    """La nota de compare si uno de los proyectos comparados se derivó de otro de ellos (makep system derive): sus
    réplicas parten de los frames de las del padre y comparten la historia de su entorno. '' si no"""
    carpetas, nombres = cmp.carpetas, cmp.nombres
    from modulos import proyecto
    import derivacion
    g = cmp.grupos
    raices = {}
    for n, grupo, c in zip(nombres, g["grupo"], carpetas):
        raices.setdefault(grupo or n, proyecto.raiz(c))
    return " ".join(derivacion.nota_compare(raices))


RESUMEN = "Overview"  # el grupo del índice de compare con el resumen y si las conclusiones dependen de la protonación


def secciones_comparacion(cmp):
    """(secciones HTML, notas) de la comparación de esas carpetas: también para el report del proyecto"""
    carpetas, nombres = cmp.carpetas, cmp.nombres
    replicas = [cargar_replica(c, cmp.serie) for c in carpetas]
    sin_rmsd = [n for n, r in zip(nombres, replicas) if not r.get("rmsd")]

    import tema
    resumen = ["<h2>Summary</h2>", tabla_resumen(cmp, replicas), nota_partes(cmp)]
    # El RMSD contra referencias distintas no se compara (el cristal en unas, su primer frame en otras: el WT parecía
    # menos estable que el mutante)
    refs = {n: referencia_rmsd(c) for n, c in zip(nombres, carpetas) if referencia_rmsd(c)}
    if len(set(refs.values())) > 1:
        por_ref = {}
        for n, r in refs.items():
            por_ref.setdefault(r, []).append(n)
        aviso_rmsd = tema.aviso("<b>" + e(
            "Warning: the protein RMSD is not measured against the same reference in all of them ("
            + ". ".join(f"{r}: {', '.join(ns)}" for r, ns in por_ref.items()) + "), so its values are not "
            "comparable. Run makep submit-rmsd again with the same --super-ref (or none) in all (makep pipeline "
            "--outdated redoes the ones made with an earlier method)") + "</b>")
    else:
        aviso_rmsd = ""
    for aviso in (aviso_tramos(tramos_rmsd(carpetas, nombres)), aviso_numeracion(cmp),
                  aviso_cadenas(cmp), aviso_ligandos(cmp), aviso_giros(cmp),
                  aviso_derivado(cmp)):
        if aviso:
            resumen.append(tema.aviso("<b>" + e(aviso) + "</b>"))
    # Cada bloque con su sitio en el índice (Bloque: se une como texto), en el orden de los grupos de tema.py
    secciones = [Bloque("".join(resumen), "summary", "Summary", RESUMEN),
                 Bloque(seccion_protonacion(cmp), "protonation-states", "Does it depend on the "
                        "protonation?", RESUMEN)]
    # Un eje para todas: en ns si alguna lo sabe, y las que no saben su tiempo por frame fuera de las gráficas (antes
    # el eje era el de la primera, y unas iban en ns y otras en frames con la misma etiqueta)
    ejes = {r["eje_x"] for r in replicas if r.get("eje_x")}
    eje_x = "time (ns)" if "time (ns)" in ejes else "frame"
    sin_tiempo = [n for n, r in zip(nombres, replicas) if r.get("eje_x") and r["eje_x"] != eje_x]
    supuestos = [n for n, r in zip(nombres, replicas) if r.get("eje_supuesto")]

    def serie(n, x, y):
        return ([], []) if n in sin_tiempo else (x, y)
    secciones.append(Bloque(aviso_rmsd + grafico_lineas(  # el aviso de otra referencia, junto a la curva
        "rmsd", "Protein RMSD", eje_x, "RMSD (Å)",
        [(n, cmp.estilo(i), *serie(n, r.get("rmsd_x", []), r.get("rmsd", [])))
         for i, (n, r) in enumerate(zip(nombres, replicas))]), "rmsd", "Protein RMSD", tema.ESTRUCTURA))
    series_r, rotulos_r = series_rmsf(cmp, replicas)
    secciones.append(Bloque(grafico_lineas("rmsf", "RMSF per residue", eje_residuo(rotulos_r), "RMSF (Å)", series_r,
                                           rotulos=rotulos_r, unidad="Å", marcas_x=marcas_residuo(rotulos_r)),
                            "rmsf", "RMSF per residue", tema.ESTRUCTURA))
    secciones.append(Bloque(seccion_rmsf(cmp, replicas), "delta-rmsf", "ΔRMSF", tema.ESTRUCTURA))
    import informe_secstruct
    secciones.append(Bloque(informe_secstruct.tabla_compare(cmp), *informes.rotulo("secstruct")))
    import informe_landscape  # el mapa conformacional común (makep landscape), si se hizo con estas carpetas
    secciones.append(Bloque(informe_landscape.seccion_compare(carpetas, e, tabla), "landscape",
                            "Conformational landscape", tema.ESTRUCTURA))
    comunes = set.intersection(*(set(r["ligandos"]) for r in replicas)) if replicas else set()
    secciones.append(Bloque("".join(
        grafico_lineas(f"lig_{lig}", f"RMSD of ligand {lig}", eje_x, "RMSD (Å)",
                       [(n, cmp.estilo(i), *serie(n, *r["ligandos"][lig]))
                        for i, (n, r) in enumerate(zip(nombres, replicas))]) for lig in sorted(comunes)),
        "ligand-rmsd", "Ligand RMSD", tema.LIGANDO))

    import informe_mmgbsa  # aquí: informe_mmgbsa no depende de compare
    # Los módulos del registro (informes.INFORMES): su tabla_compare(cmp), con todo lo de la comparación en cmp
    secciones.append(Bloque(informe_mmgbsa.tabla_compare(cmp), *informes.rotulo("mmgbsa")))
    import ficha_ligando
    secciones.append(Bloque(ficha_ligando.tabla_compare(cmp), *informes.rotulo("ligand")))
    import tarjeta_interacciones
    secciones.append(Bloque(tarjeta_interacciones.tabla_compare(cmp), *informes.rotulo("interactions")))
    secciones.append(Bloque(tabla_hbonds(cmp), "hbonds", "Ligand H bonds", tema.LIGANDO))
    import informe_sasa
    secciones.append(Bloque(informe_sasa.tabla_compare(cmp), *informes.rotulo("sasa")))
    import informe_bolsillos
    secciones.append(Bloque(informe_bolsillos.tabla_compare(cmp), *informes.rotulo("pockets")))
    import informe_medidas
    secciones.append(Bloque(informe_medidas.tabla_compare(cmp), *informes.rotulo("measures")))
    import informe_puentes
    secciones.append(Bloque(informe_puentes.tabla_compare(cmp), *informes.rotulo("bridges")))
    import sitios_metal
    secciones.append(Bloque(sitios_metal.tabla_compare(cmp), *informes.rotulo("metals")))
    import informe_protonacion
    secciones.append(Bloque(informe_protonacion.tabla_compare(cmp), *informes.rotulo("protonation")))
    import informe_membrana
    secciones.append(Bloque(informe_membrana.tabla_compare(cmp), *informes.rotulo("membrane")))

    notas = []
    if len(replicas[0].get("rmsd", [])) > MAX_PUNTOS:
        notas.append(f"Long curves are shown averaged over {MAX_PUNTOS} blocks. The table uses all the frames.")
    if supuestos:
        notas.append("Time axis computed assuming --start 1 and --stride 1 (RMSD computed before rmsd_info.json was "
                     f"saved) in: {', '.join(supuestos)}.")
    if sin_tiempo:
        notas.append(f"Not in the RMSD plots, which are in ns: {', '.join(sin_tiempo)} (the time per frame of its "
                     "run is not known: no rmsd_info.json, and no trajectory or mdin to read it from). The tables "
                     "use all of them.")
    if sin_rmsd:
        notas.append(f"No rmsd_prot.dat (not shown in the RMSD): {', '.join(sin_rmsd)}.")
    if any(inicio_equilibrado(c) != "-" for c in carpetas):
        notas.append("Equilibrated from: where the protein RMSD, the potential energy and, in NPT, the density settle "
                     "(Chodera 2016, made by makep submit-rmsd), as makep status proposes it for the range of the "
                     "analyses. None when it is "
                     "only in the second half of the run. If the replicas do not agree, the protein has not converged "
                     "in that time.")
    return secciones, notas


def estilos_repetidos(cmp):
    """La nota de una comparación con más carpetas que estilos de curva (MAX_REPLICAS colores, o MAX_POR_GRUPO rayas
    por estado o proyecto): todas cuentan en las tablas y las medias, y en los gráficos algunas curvas comparten el
    suyo. None si caben"""
    carpetas = cmp.carpetas
    g = cmp.grupos
    if g["varios"]:
        cuenta = {}
        for x in g["grupo"]:
            cuenta[x] = cuenta.get(x, 0) + 1
        grupos = len(cuenta)
        if grupos <= MAX_REPLICAS and max(cuenta.values()) <= MAX_POR_GRUPO:
            return None
        return (f"{len(carpetas)} replicas in {grupos} states or projects: the plots have {MAX_REPLICAS} colours and "
                f"{MAX_POR_GRUPO} dashes per colour, so some curves share their style (the name is on the mouse "
                "over). The tables and the means use all the replicas.")
    if len(carpetas) <= MAX_REPLICAS:
        return None
    return (f"{len(carpetas)} replicas: the plots have {MAX_REPLICAS} colours, so some curves share theirs (the name "
            "is on the mouse over). The tables and the means use all the replicas.")


def bloques_documento(secciones, notas=()):
    """Los bloques de secciones_comparacion para tema.documento [(ident, etiqueta, grupo, HTML)], en el orden de los
    grupos (el resumen, la estructura, el ligando, el entorno) y con las notas generales en el resumen"""
    import tema
    orden = (RESUMEN, tema.ESTRUCTURA, tema.LIGANDO, tema.ENTORNO, tema.REGISTRO)
    bloques = [(b.ident, b.etiqueta, b.grupo, f"<div class='comparacion'>{b}</div>") for b in secciones
               if str(b) and getattr(b, "ident", "")]
    bloques.sort(key=lambda x: orden.index(x[2]) if x[2] in orden else len(orden))
    if notas and bloques and bloques[0][0] == "summary":
        i, t, g, h = bloques[0]
        texto = "".join(f"<p class='nota'>{e(n)}</p>" for n in notas)
        bloques[0] = (i, t, g, h.replace("</h2>", "</h2>" + texto, 1))
    return bloques


def comparar(carpetas, prefijo="", salida=None, **opciones):
    """Escribe comparison_<prefijo><réplicas>.html con la comparación de esas carpetas. salida: la carpeta del HTML
    (--out; por defecto, la de ahora). opciones: las de Comparacion (cambio, serie, referencia, grupos)"""
    carpetas, repetidas = carpetas_distintas(carpetas)  # dos rutas a una carpeta: una réplica, no dos
    if repetidas:
        print(f"Note: {texto_repetidas(repetidas)}")
    if len(carpetas) < 2:
        print("At least 2 different folders with analysis results are needed")
        return 1
    cmp = Comparacion(carpetas, **opciones)
    nombres = cmp.nombres
    g = cmp.grupos
    grupos = list(dict.fromkeys(x for x in g["grupo"] if x))
    fichero = "comparison_" + (prefijo + "_" if prefijo else "") \
        + "_".join(re.sub(r"[^A-Za-z0-9._-]+", "-", n) for n in (grupos if g["varios"] else nombres))[:80] + ".html"
    if salida:  # --out
        os.makedirs(salida, exist_ok=True)
        fichero = os.path.join(salida, fichero)
    secciones, notas = secciones_comparacion(cmp)
    repetidos = estilos_repetidos(cmp)
    if repetidos:
        print(f"Note: {repetidos}")
        notas.insert(0, repetidos)
    if repetidas:
        notas.insert(0, texto_repetidas(repetidas))
    import informe_mmgbsa
    import tema
    ahora = datetime.datetime.now().strftime("%Y-%m-%d %H:%M")
    def ruta_corta(c):  # relativa a donde se hace la comparación si está debajo (r1/prod), si no la absoluta
        rel = os.path.relpath(c)
        return os.path.abspath(c) if rel.startswith("..") else rel
    lista = "".join(f"<li>{cmp.muestra(i)}{e(n)} <span class='ruta'>{e(ruta_corta(c))}</span></li>"
                    for i, (n, c) in enumerate(zip(nombres, carpetas)))
    # lo que se compara: los estados o proyectos, o las réplicas
    titulo = " · ".join(grupos if g["varios"] else nombres) + (f" · {prefijo}" if prefijo else "")
    if g["varios"]:
        notas.insert(0, "Each colour is a state (or project), and its replicas have different dashes. The mean rows "
                        "are those of each one: replicas of different states are not replicas of each other.")
    por_grupo = {x: sum(1 for y in g["grupo"] if y == x) for x in grupos}
    cabecera = tema.cabecera(
        "compare", titulo,
        [("Comparing", e(", ".join(f"{x} ({por_grupo[x]} replica{'s' if por_grupo[x] != 1 else ''})"
                                   for x in grupos) if g["varios"] else f"{len(carpetas)} replicas")),
         ("Reference", e(cmp.referencia) if g["varios"] else None)],
        extra=f"<ul class='comparadas'>{lista}</ul>", fecha=ahora)
    documento = tema.documento(f"Compare {titulo}", cabecera, bloques_documento(secciones, notas),
                               css=ESTILO + ESTILO_GRAFICOS + informe_mmgbsa.ESTILO, js=SCRIPT, ruta=os.getcwd(),
                               identidad=("compare", titulo))
    with open(fichero, "w", encoding="utf-8") as f:
        f.write(documento)
    print(f"Comparison: {os.path.abspath(fichero)} ({os.path.getsize(fichero) / 1e6:.1f} MB)")
    return 0


def grupos_a_mano(textos):
    """--group NOMBRE=carpeta1,carpeta2 (repetible) -> (las carpetas de réplicas en orden (las de un estado o un
    proyecto, expandidas), {carpeta real: grupo}: Comparacion(grupos=)). ValueError si uno no se lee, no tiene
    réplicas o una carpeta va en dos grupos"""
    a_mano = {}
    carpetas = []
    for texto in textos:
        nombre, _, lista = texto.partition("=")
        nombre = nombre.strip()
        rutas = [x for x in lista.split(",") if x.strip()]
        if not nombre or not rutas:
            raise ValueError(f"--group {texto}: it is NAME=FOLDER,FOLDER (WT=../kras_a,../kras_b)")
        de_este = expandir([x.strip() for x in rutas])
        if not de_este:
            raise ValueError(f"--group {texto}: no replica with analysis results in those folders")
        for c in de_este:
            real = os.path.realpath(c)
            if real in a_mano and a_mano[real] != nombre:
                raise ValueError(f"{c} is in two groups ({a_mano[real]} and {nombre})")
            a_mano[real] = nombre
            carpetas.append(c)
    return list(dict.fromkeys(carpetas)), a_mano


def expandir(carpetas):
    """Cada carpeta sin resultados (la de un estado, la de las réplicas...) -> las que tiene debajo"""
    salida = []
    for c in carpetas:
        if os.path.isdir(c) and not tiene_resultados(c):
            salida += [os.path.normpath(os.path.join(c, d)) for d in buscar_replicas(c)] or [c]
        elif os.path.isdir(c):
            salida.append(c)
    return list(dict.fromkeys(salida))


def por_estado():
    """En la carpeta de un proyecto con estados: {estado: carpetas con resultados de sus réplicas}, o None"""
    from modulos import proyecto
    grupos = proyecto.replicas_desde(".")
    if len(grupos) < 2:
        return None
    return {estado: [os.path.relpath(os.path.join(os.path.dirname(reps[0][0]), d))
                     for d in buscar_replicas(os.path.dirname(reps[0][0]))]
            for estado, reps in grupos}


def leer_argumentos(argv):
    """carpetas y opciones de makep compare"""
    import argparse
    from modulos.cli import Formato
    p = argparse.ArgumentParser(prog="makep compare", formatter_class=Formato,
                                description="Compares replicas, states or projects in one HTML (comparison_*.html)")
    p.add_argument("carpetas", nargs="*", metavar="FOLDER",
                   help="Replica folders (rN/prod), or states and projects (all their replicas). Default: the "
                        "replicas of this project or folder")
    p.add_argument("--ref", default=None, metavar="STATE",
                   help="The state or project the others are compared with (ΔRMSF, salt bridges and H bonds gained "
                        "and lost, what depends on the protonation). Default: the one called WT, or proposal, or the "
                        "first")
    p.add_argument("--min-change", type=float, default=float(DELTA_PUENTE), dest="min_change", metavar="POINTS",
                   help=f"Points of occupancy for a salt bridge or H bond of the protein, an interaction of a ligand "
                        f"or what depends on the protonation to count as changed (and beyond its 95 %% interval). "
                        f"Default: {DELTA_PUENTE}")
    p.add_argument("--group", action="append", default=[], metavar="NAME=FOLDER,FOLDER",
                   help="A group of replicas with its name, instead of one per state or project (the replicas of "
                        "several projects as one: --group WT=../kras_a,../kras_b). Repeatable, instead of FOLDER")
    p.add_argument("--out", default=None, metavar="FOLDER",
                   help="The folder of the HTML (default: this one)")
    p.add_argument("--ligand", action="append", default=[], metavar="A=B",
                   help="A series of compounds in the same site: their MM-GBSA, H bonds, SASA and ligand cards in "
                        "the same columns (makep compare ../kras_9li ../kras_bi2852 --ligand 9LI=F0K). Repeatable")
    return p.parse_args(argv)


def main(argv):
    args = leer_argumentos(argv)
    if not 0 < args.min_change <= 100:
        print(f"ERROR: --min-change {args.min_change:g}: points of occupancy, between 0 and 100")
        return 1
    try:
        serie = leer_serie(args.ligand)
    except ValueError as err:
        print(f"ERROR: {err}")
        return 1
    # lo de las opciones, para el contexto de cada comparación (Comparacion)
    opciones = {"salida": args.out, "cambio": args.min_change, "serie": serie, "referencia": args.ref}
    if args.group:
        if args.carpetas:
            print("ERROR: give the folders in --group or as arguments, not both")
            return 1
        try:
            carpetas, a_mano = grupos_a_mano(args.group)
        except ValueError as err:
            print(f"ERROR: {err}")
            return 1
        return comparar(carpetas, grupos=a_mano, **opciones)
    argv = args.carpetas
    if not argv:
        from modulos import proyecto
        d = proyecto.lugar(".")
        # Dentro de un proyecto, desde cualquier carpeta: sus réplicas (las del estado, si se está en uno), y el HTML
        # siempre en la carpeta del proyecto. Dentro de una réplica de antes: todas las de su carpeta
        base = d["raiz"] or (proyecto.carpeta_de_replicas(d) if d["tipo"] in ("replica", "eq", "prod") else None)
        if base and os.path.realpath(base) != os.path.realpath("."):
            os.chdir(base)
            print(f"(replicas of {os.getcwd()}" + (f", state {d['estado']})" if d["estado"] else ")"))
        estados = por_estado()
        if estados and d["estado"] in estados:
            estados = {d["estado"]: estados[d["estado"]]}
        if estados:  # un HTML por estado: las réplicas de estados distintos no son réplicas entre sí
            hechos = 0
            for estado, carpetas in estados.items():
                if len(carpetas) < 2:
                    print(f"{estado}: {len(carpetas)} replica(s) with analysis results (rmsd, metals, sasa...), "
                          "at least 2 are needed")
                    continue
                comparar(carpetas, estado, **opciones)
                hechos += 1
            if len(estados) > 1:
                print(f"To compare states: makep compare {' '.join(estados)}")
            elif d["estado"]:
                print("All the states: makep compare in the project folder")
            return 0 if hechos else 1
    carpetas = expandir(argv) if argv else buscar_replicas(".")
    if len(carpetas) < 2:
        print("At least 2 folders with analysis results (rmsd, metals, sasa...) are needed.")
        print("Usage: makep compare R1/dyn R2/dyn ...   (or with no arguments from the folder that contains them)")
        return 1
    return comparar(carpetas, **opciones)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
