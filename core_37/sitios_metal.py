# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Sitios metálicos en makep report y makep compare: lo del job metals (metals_results/summary.json): cada dador de cada
metal con su distancia en la partida (el cristal o el modelo), en la minimización y en la dinámica frente a la típica,
el número de coordinación con las aguas y el núcleo de un cluster. Solo biblioteca estándar (portal, Python 3.7).
"""

import glob
import os
import re

import graficos
import piezas  # noqa: E402  (las piezas del report, por defecto en seccion)
import tema  # noqa: E402
from metodos_proyecto import _opcion, _sobre
from utils import columnas_dat, resumen_job

RESULTADOS = "metals_results"
MAX_DADORES = 6  # dadores por gráfica de distancias, como la figura del job (MAX_SERIES de metals.py)
TIPO = {"bond": "bonded (MCPB.py)", "coordination": "coordination", "near": "near, not bound"}
MODELO = {"bonded": "bonded model (MCPB.py)", "nonbonded": "nonbonded model"}


def cargar(carpeta="."):
    """metals_results/summary.json o None"""
    return resumen_job(carpeta, RESULTADOS, "sitios")


def leer_series(ruta):
    """{columna: [valores]} de distances.dat o coordination.dat de metals (la de la primera columna, 'time_ns'), en
    una sola pasada por el fichero. {} sin él (un metals de antes de que los escribiera)"""
    nombres = graficos.cabecera_dat(ruta).split()
    return dict(zip(nombres, columnas_dat(ruta, *range(len(nombres))))) if nombres else {}


def _bandas(tipicas, tolerancia):
    """La típica ± la tolerancia de cada dador, las que se solapan juntas (las bandas grises de la figura del job)"""
    bandas = []
    for t in sorted(set(tipicas)):
        if bandas and t - tolerancia <= bandas[-1][1]:
            bandas[-1][1] = t + tolerancia
        else:
            bandas.append([t - tolerancia, t + tolerancia])
    return [tuple(b) for b in bandas]


def curvas_sitio(s, distancias, coordinacion, tolerancia=None, plegable=piezas.plegable):
    """Las distancias de cada metal del sitio a sus dadores (hasta MAX_DADORES, con la típica ± la tolerancia en gris)
    y el número de coordinación de cada metal frente al tiempo, dibujados en el portal desde distances.dat y
    coordination.dat (distancias y coordinacion: leer_series), como la figura del job, en un bloque plegado. Las
    columnas se llaman como las escribe el job: '<sitio> <metal>-<dador>' y 'CN_<sitio> <metal>', los espacios en _.
    Sin tiempos distintos (frames de menos de 0,0001 ns), el eje va en frames. '' sin las series"""
    t = distancias.get("time_ns") or coordinacion.get("time_ns") or []
    eje = "time (ns)" if len(set(t)) > 1 else "frame"
    xs = t if len(set(t)) > 1 else list(range(1, len(t) + 1))
    base = "metal_" + re.sub(r"[^A-Za-z0-9]", "_", s["sitio"])
    graficas = []
    for m in s.get("metales") or []:
        propias = [x for x in s.get("distancias") or [] if x.get("metal") == m["metal"]][:MAX_DADORES]
        curvas = []
        for k, x in enumerate(propias):
            ys = distancias.get(f"{s['sitio']} {m['metal']}-{x['dador']}".replace(" ", "_"))
            if ys:
                curvas.append((x["dador"] + (" (near)" if x.get("tipo") == "near" else ""), k + 1, xs, ys))
        if curvas:
            graficas.append(graficos.grafico_lineas(
                f"{base}_{m['metal']}", f"{s['sitio']} {m['metal']}: distance to each donor", eje, "distance (Å)",
                curvas, y_desde_cero=False, alto=260,
                bandas=_bandas([x["tipica"] for x in propias if x.get("tipica")], tolerancia) if tolerancia else None))
    nc = [(m["metal"], k + 1, xs, coordinacion.get(f"CN_{s['sitio']} {m['metal']}".replace(" ", "_")))
          for k, m in enumerate(s.get("metales") or [])]
    nc = [c for c in nc if c[3]]
    if nc:
        graficas.append(graficos.grafico_lineas(
            f"{base}_nc", f"{s['sitio']}: coordination number (N, O, S and waters within the cutoff)", eje,
            "coordination", nc, y_desde_cero=False, alto=220, enteros=True))
    if not graficas:
        return ""
    return plegable(f"Distances and coordination of {s['sitio']} against time", "".join(graficas))


def _num(v, decimales=2):
    return "-" if v is None else f"{v:.{decimales}f}"


def _aviso(texto, malo, e):
    return f"<span class='aviso'>{e(texto)}</span>" if malo else e(texto)


ANTES = object()  # un summary.json de antes, sin las medias por cuartos (la clave "bloques" no está)


def _r0(r0, sesgo, e, bloques=ANTES):
    """'2.167 (-0.054)': el r0 del campo de fuerzas de un enlace de MCPB.py (o '2.290 – 2.312' los de un par del
    núcleo) y la media de la dinámica menos él. bloques: [las medias de los cuartos de la dinámica] (de cada enlace;
    de un par del núcleo, la lista de las de sus enlaces; None si la dinámica es corta para ellas): marcado si alguno
    deriva (DERIVA_ENLACE), no por un desplazamiento fijo (decidido tras la ronda 9 del cluster). Un summary.json de
    antes (ANTES, sin la clave): si se aparta SESGO_R0 o más"""
    from utils import deriva
    from sitios_metal_comun import SESGO_R0, DERIVA_ENLACE
    if not r0:
        return "-"
    texto = f"{r0[0]:.3f} – {r0[1]:.3f}" if isinstance(r0, list) else f"{r0:.3f}"
    if sesgo is None:
        return e(texto)
    if bloques is ANTES:
        return _aviso(f"{texto} ({sesgo:+.3f})", abs(sesgo) >= SESGO_R0, e)
    listas = bloques if bloques and isinstance(bloques[0], list) else [bloques]
    mayor = max((deriva(b) or 0 for b in listas if b), default=0)
    return _aviso(f"{texto} ({sesgo:+.3f}" + (f", drifts {mayor:.3f}" if mayor >= DERIVA_ENLACE else "") + ")",
                  mayor >= DERIVA_ENLACE, e)


def filas_distancias(sitio, e):
    """Las filas de la tabla de dadores de un sitio"""
    filas = []
    for x in sitio["distancias"]:
        d = x.get("dinamica") or {}
        tipica = f"{x['tipica']:.2f} ± 0.3" if x.get("tipica") else "-"
        rango = x.get("en_rango_pct")
        unido = x.get("unido_pct")
        filas.append([
            e(x["metal"]), e(x["dador"]), e(TIPO.get(x["tipo"], x["tipo"])), e(_num(x.get("partida"))),
            e(_num(x.get("minimizada"))),
            e(f"{d['media']:.2f} ± {d['sd']:.2f}") if d else "-",
            e(f"{d['min']:.2f} – {d['max']:.2f}") if d else "-", e(tipica),
            _r0(x.get("r0"), x.get("sesgo"), e, x.get("bloques", ANTES)),
            _aviso(f"{rango:.0f} %", rango < 50, e) if rango is not None else "-",
            _aviso(f"{unido:.0f} %", x["tipo"] != "near" and unido < 50, e) if unido is not None else "-"])
    return filas


CABECERA = ["Metal", "Donor", "Kind", "Start (Å)", "Minimized (Å)", "Dynamics (Å)", "Min – max (Å)", "Typical (Å)",
            "r0 (MD − r0, Å)", "In range", "Bound"]


def filas_coordinacion(sitio, e):
    filas = []
    for m in sitio["metales"]:
        nc, ag = m.get("nc") or {}, m.get("aguas") or {}
        igual = nc.get("igual_pct")
        filas.append([
            e(m["metal"]), e(_num(nc.get("partida"), 0)), e(_num(nc.get("minimizada"), 0)),
            e(f"{nc['media']:.2f} (mostly {nc['moda']})") if nc.get("media") is not None else "-",
            _aviso(f"{igual:.0f} %", igual < 50, e) if igual is not None else "-",
            e(f"{_num(ag.get('partida'), 0)} → {_num(ag.get('media'), 1)}"),
            e(", ".join(f"{g['dador']} {g['ocupacion']:.0f} %" for g in m.get("ganados") or []) or "-"),
            _aviso(", ".join(m.get("perdidos") or []) or "-", bool(m.get("perdidos")), e)])
    return filas


def filas_nucleo(sitio, e):
    def rango(v):
        return f"{v[0]:.2f} – {v[1]:.2f}" if v else "-"
    return [[e(n["par"]), e(str(n["n"])), e(rango(n.get("partida"))), e(rango(n.get("minimizada"))),
             e(f"{n['dinamica']['media']:.2f} ± {n['dinamica']['sd']:.2f} (max {n['dinamica']['max']:.2f})")
             if n.get("dinamica") else "-", _r0(n.get("r0"), n.get("sesgo"), e, _bloques_nucleo(n))]
            for n in sitio.get("nucleo") or []]


def _bloques_nucleo(n):
    """Las medias por cuartos de los enlaces de un par del núcleo ([[...] o None, ...]), o ANTES (un summary.json de
    antes, sin ellas)"""
    enlaces = n.get("enlaces") or []
    return [y.get("bloques") for y in enlaces] if enlaces and all("bloques" in y for y in enlaces) else ANTES


# El corte de coordinación de un summary.json de antes, sin el de cada metal: el de cada elemento (metals.CORTE y
# CORTE_ELEMENTO, de umbrales.py). Con él, _cortes da los de los metales que hay (decía siempre "3.0 for Ca", sin Sr ni
# Ba)
CORTES_DE_ANTES = "2.8 Å (3.0 Å for Ca, 3.1 Å for Sr and 3.2 Å for Ba)"
# lo que explica la sección del report, con {cortes} el corte de los metales de sus sitios (_cortes)
EXPLICACION = (
    "<p class='nota'>From makep submit-metals, on the chunks of the production (with their water). Start: the "
    "structure of the build (the crystal or the model, before minimizing). Donors: N, O and S of other residues within "
    "{cortes} of the metal in the start, those bonded to it in the topology (MCPB.py), and N, O, S of "
    "ligands up to 4 Å (near, not bound: the SD of SAM next to the unique Fe). Typical: the mean metal-donor distance "
    "in proteins (CSD and PDB), and In range: frames within ± 0.3 Å of it. r0: the equilibrium value of a bond of "
    "MCPB.py in the topology (that of the structure with mcpb_opt = hydrogens) and, in brackets, the mean of the "
    "dynamics minus r0: a harmonic bond alone stays on average a few thousandths of an Å above it, so a mean below it is "
    "a force that the bond does not have. A constant offset is how the model sits with the rest of the site pulling "
    "(the bonds of the unique Fe with the SAM of a radical SAM cluster, 0.05-0.08 Å): it is marked only if the bond "
    "drifts, the means of the four quarters of the dynamics 0.05 Å or more apart. Bound: frames within the cutoff. "
    "Coordination number: N, O and S within the cutoff, those of the same residue too (the S of a cluster) and the "
    "waters. Gained: donors that are not there in the start and come in ≥ 10 % of the frames. Lost: start donors bound "
    "less than half of the time.</p>")


def seccion(e=tema.e, tabla=piezas.tabla, plegable=piezas.plegable):
    """La sección "Metal sites" de makep report ("" sin metals_results/)"""
    datos = cargar()
    if not datos:
        return ""
    distancias = leer_series(os.path.join(RESULTADOS, "distances.dat"))
    coordinacion = leer_series(os.path.join(RESULTADOS, "coordination.dat"))
    tolerancia = (datos.get("criterios") or {}).get("tolerancia")
    partes = ["<h2 id='metals'>Metal sites</h2>",
              EXPLICACION.replace("{cortes}", _cortes(datos["sitios"]) or CORTES_DE_ANTES)]
    for s in datos["sitios"]:
        c14 = s.get("catorce") or {}
        catorce = (f", its {c14['pares']} 1-4 pair{'s' if c14['pares'] != 1 else ''} inside the site "
                   f"{'left out' if c14.get('modo') == 'exclude' else 'kept'} (mcpb_14 = {c14.get('modo')})"
                   if c14.get("pares") else "")
        partes.append(f"<h3>{e(s['sitio'])} <span class='nota'>({e(MODELO.get(s['modelo'], s['modelo']) + catorce)})"
                      "</span></h3>")
        if s.get("distancias"):
            partes.append(tabla(CABECERA, filas_distancias(s, e)))
        partes.append(tabla(["Metal", "Coordination, start", "Minimized", "Dynamics", "Same as the start",
                             "Waters, start → dynamics", "Gained", "Lost"], filas_coordinacion(s, e)))
        nc0 = [(m.get("nc") or {}).get("partida") for m in s["metales"] if m["elemento"] == "MG"]
        if s["modelo"] == "nonbonded" and nc0 and nc0[0] is not None and nc0[0] < 6:
            ganados = [g["dador"] for m in s["metales"] for g in m.get("ganados") or [] if "WAT" not in g["dador"]]
            aguas0 = (s["metales"][0].get("aguas") or {}).get("partida")
            causa = ("its crystal waters are probably not in the build (metal_waters = yes in system.conf keeps them)"
                     if not aguas0 else "something that bound it is not in the build (a ligand left out, a water)")
            partes.append(tema.aviso(f"{e(s['sitio'])} has {nc0[0]} donors in the start, and a Mg2+ has 6: "
                                     f"{e(causa)}, and what comes in first takes its place"
                                     + (f" (here {e(', '.join(ganados))})" if ganados else "") + ".", nota=True))
        if s.get("nucleo"):
            partes.append(tabla(["Core pair", "Pairs", "Start (Å)", "Minimized (Å)", "Dynamics (Å)",
                                 "r0 (MD − r0, Å)"], filas_nucleo(s, e)))
        se = s.get("sesgo_enlaces")
        if se:
            from sitios_metal_comun import texto_sesgo
            nota = texto_sesgo(s["sitio"], se, len(s["metales"]), s.get("catorce"))
            partes.append(tema.aviso(e(nota[0].upper() + nota[1:] + "."), nota=True) if nota else
                          "<p class='nota'>" + e(f"The {se['n']} bonds of the metals are on average {se['media']:+.3f} "
                                                 f"Å from their r0 in the dynamics ({se['min']:+.3f} to "
                                                 f"{se['max']:+.3f}).") + "</p>")
        from sitios_metal_comun import texto_desvio_nonbonded, texto_deriva, DERIVA_ENLACE, MIN_POR_BLOQUE
        nota = texto_desvio_nonbonded(s)
        if nota:  # un dador de un sitio no enlazado lejos de la típica y de la partida (4DST: el Mg con el GCP)
            partes.append(tema.aviso(f"{e(nota[0].upper() + nota[1:])}.", nota=True))
        # el criterio de un sitio de MCPB.py (ronda 9 del cluster): el núcleo estable y ningún enlace que derive
        nota = texto_deriva(s)
        if nota:
            partes.append(tema.aviso(f"{e(nota[0].upper() + nota[1:])}.", nota=True))
        else:
            con = [x for x in s.get("distancias") or [] if x.get("tipo") == "bond" and "bloques" in x] + [
                y for n in s.get("nucleo") or [] for y in n.get("enlaces") or [] if "bloques" in y]
            if any(x["bloques"] for x in con):
                partes.append(f"<p class='nota'>No bond of the metals drifts along the dynamics (the means of its "
                              f"four quarters within {DERIVA_ENLACE:g} Å of each other).</p>")
            elif con:  # una dinámica corta: ni el desplazamiento fijo se marca ni se sabe si deriva
                partes.append(f"<p class='nota'>The dynamics is too short to tell whether a bond of the metals drifts "
                              f"(fewer than {MIN_POR_BLOQUE} frames in each quarter).</p>")
        d = s.get("nucleo_deformado") or {}
        if d.get("pct"):
            partes.append(tema.aviso(
                f"The core of {e(s['sitio'])} is deformed in {d['pct']:g} % of the frames (a metal-metal distance "
                "more than 0.5 Å from the start or below 2.2 Å: "
                + e(", ".join(f"{x['par']} {x['partida']:.2f} → {x['min']:.2f}–{x['max']:.2f} Å"
                              for x in d.get("pares", [])[:6]))
                + "). The metals of a cluster do not see each other (1-3 pairs): only the bonds and angles of the site "
                  "hold them. Look at its force constants (parameters/metal_*/site.json).", nota=True))
        partes.append(curvas_sitio(s, distancias, coordinacion, tolerancia, plegable))
    partes.append(f"<p class='nota'>Start: {e(datos.get('partida') or '-')}. Minimized: "
                  f"{e(datos.get('minimizada') or '-')}. {datos.get('frames', '?')} frames, one out of "
                  f"{datos.get('stride', '?')}. All the distances in metals_results/distances.dat, the coordination "
                  "in coordination.dat.</p>")
    partes.append(piezas.figuras_job(sorted(glob.glob("plots_metals/*.png")), ("site_",)))
    return "".join(partes)


def tabla_compare(cmp, tabla=piezas.tabla):
    """makep compare (cmp: su Comparacion): por sitio común, cada dador (distancia media ± desviación y % unido) y el
    número de coordinación de cada metal en cada réplica, con una columna de media por grupo"""
    import statistics
    carpetas, nombres, e = cmp.carpetas, cmp.nombres, tema.e
    datos = [cargar(c) for c in carpetas]
    con = [i for i, d in enumerate(datos) if d]
    if not con:
        return ""
    por_rep = {i: {s["sitio"]: s for s in datos[i]["sitios"]} for i in con}
    comunes = [s for s in por_rep[con[0]] if all(s in por_rep[i] for i in con)]
    titulos = {s: s for s in comunes}
    if not comunes:  # otra numeración (dos estructuras del mismo sistema): por el nombre y el orden ('MG#1')
        def por_nombre(sitios):
            vistos, res = {}, {}
            for x in sitios:
                vistos[x["nombre"]] = vistos.get(x["nombre"], 0) + 1
                res[f"{x['nombre']}#{vistos[x['nombre']]}"] = x
            return res
        por_rep = {i: por_nombre(datos[i]["sitios"]) for i in con}
        comunes = [s for s in por_rep[con[0]] if all(s in por_rep[i] for i in con)]
        titulos = {s: " / ".join(dict.fromkeys(por_rep[i][s]["sitio"] for i in con)) for s in comunes}
    if not comunes:
        return ""
    grupos = cmp.grupos_media(con)
    partes = ["<h2>Metal sites</h2>"]
    for nombre in comunes:
        filas_clave = []
        for i in con:
            for x in por_rep[i][nombre]["distancias"]:
                clave = (x["metal"], x["dador"])
                if clave not in filas_clave:
                    filas_clave.append(clave)
        metales = list(dict.fromkeys(m["metal"] for i in con for m in por_rep[i][nombre]["metales"]))
        cab = ["Metal", "Donor"] + [nombres[i] for i in con] + [g for g, _ in grupos]  # (la tabla los escapa)
        filas = []
        for metal, dador in filas_clave:
            valores, fila = [], [e(metal), e(dador)]
            for i in con:
                x = next((x for x in por_rep[i][nombre]["distancias"] if (x["metal"], x["dador"]) == (metal, dador)),
                         None)
                d = (x or {}).get("dinamica")
                valores.append(d["media"] if d else None)
                if not d:
                    fila.append("-")
                    continue
                malo = x["tipo"] != "near" and (x.get("unido_pct") or 0) < 50
                fila.append(_aviso(f"{d['media']:.2f} ± {d['sd']:.2f} ({x.get('unido_pct', 0):.0f} %)", malo, e))
            for _, ps in grupos:
                v = [valores[p] for p in ps if valores[p] is not None]
                fila.append(e(f"{statistics.mean(v):.2f} ± {statistics.stdev(v):.2f}") if len(v) > 1 else "-")
            filas.append(fila)
        for metal in metales:
            valores, fila = [], [e(metal), "<i>coordination number</i>"]
            for i in con:
                m = next((m for m in por_rep[i][nombre]["metales"] if m["metal"] == metal), None)
                nc = (m or {}).get("nc") or {}
                valores.append(nc.get("media"))
                fila.append(e(f"{nc['media']:.2f} (start {_num(nc.get('partida'), 0)})")
                            if nc.get("media") is not None else "-")
            for _, ps in grupos:
                v = [valores[p] for p in ps if valores[p] is not None]
                fila.append(e(f"{statistics.mean(v):.2f} ± {statistics.stdev(v):.2f}") if len(v) > 1 else "-")
            filas.append(fila)
        if any(por_rep[i][nombre].get("sesgo_enlaces") for i in con):
            valores, fila = [], ["", "<i>bonds of the metals, mean − r0</i>"]
            for i in con:
                se = por_rep[i][nombre].get("sesgo_enlaces")
                valores.append(se["media"] if se else None)
                fila.append(e(f"{se['media']:+.3f} ({se['n']} bonds)") if se else "-")
            for _, ps in grupos:
                v = [valores[p] for p in ps if valores[p] is not None]
                fila.append(e(f"{statistics.mean(v):+.3f} ± {statistics.stdev(v):.3f}") if len(v) > 1 else "-")
            filas.append(fila)
        modelos = {por_rep[i][nombre]["modelo"] for i in con}
        modelo = ", ".join(MODELO.get(m, m) for m in sorted(modelos))
        partes.append(f"<h3>{e(titulos[nombre])} <span class='nota'>({e(modelo)})</span></h3>" + tabla(cab, filas))
    cortes = _cortes([por_rep[i][s] for i in con for s in comunes]) or CORTES_DE_ANTES
    partes.append("<p class='nota'>From makep submit-metals (see the report of each replica for the start and the "
                  "typical distances). Each cell: mean ± deviation along the dynamics (Å) and the % of frames the "
                  f"donor stays bound (within {cortes}). Bonds of the metals: the mean along the dynamics minus r0 "
                  "(the equilibrium value of the force field) of each bond of MCPB.py of the site, averaged (Å). Mean "
                  "columns: mean ± deviation of the replicas of each group.</p>")
    sin = [nombres[i] for i, d in enumerate(datos) if not d]
    if sin:
        partes.append(f"<p class='nota'>No metal site analysis: {e(', '.join(sin))}.</p>")
    return "".join(partes)


def _cortes(sitios):
    """'2.8 Å (3.0 Å for Ca)': el corte de coordinación de los metales de esos sitios (el de cada metal de su
    summary.json: más ancho para Ca, Sr y Ba), el más común primero, o '' si no lo dice"""
    por_elemento = {}
    for s in sitios:
        for m in s.get("metales") or []:
            if m.get("corte") is not None:
                por_elemento.setdefault(float(m["corte"]), set()).add(str(m.get("elemento", "")).capitalize())
    if not por_elemento:
        return ""
    cortes = sorted(por_elemento, key=lambda c: (-len(por_elemento[c]), c))
    otros = [f"{c:.1f} Å for {' and '.join(sorted(por_elemento[c]))}" for c in cortes[1:]]
    return f"{cortes[0]:.1f} Å" + (f" ({', '.join(otros)})" if otros else "")


def parrafo_metodos(ms, n, cita):
    """Las frases de methods.txt de metals (metodos_proyecto.texto_analisis las junta en el orden de
    ORDEN_PARRAFOS): ms, sus [(réplica, metadatos)]; n, las réplicas del proyecto; cita(clave), su referencia. Los
    criterios, del summary.json de cada réplica (el "resumen" de los metadatos: metodos_proyecto.CON_RESUMEN), con
    los que se hizo y no los de ahora; sin él (borrado), sin las cifras ni los ganados y perdidos. Lo de r0 y la
    deriva, solo con sitios enlazados de un análisis que lo midió"""
    from sitios_metal_comun import DERIVA_ENLACE
    resumenes = [m.get("resumen") or {} for _, m in ms]
    sitios = [s for r in resumenes for s in r.get("sitios") or []]
    crit = next((r["criterios"] for r in resumenes if r.get("criterios")), {})
    enlazados = [s for s in sitios if s.get("modelo") == "bonded"]
    corte = _cortes(sitios)
    aguas = [a for a in _opcion(ms, "waters") if a]

    frases = [("The metal sites (each residue with a metal other than an alkali ion"
               + (f", in the bonded model of MCPB.py{cita('mcpb')} or nonbonded" if enlazados else "")
               + ") were followed in the production chunks, which keep the water, preceded by the starting structure "
               f"of the build and the minimized one, with cpptraj{cita('cpptraj')} and numpy{_sobre(ms, n)}."),
              ("The donors of each metal were the N, O and S atoms of other residues within "
               + (corte or "the coordination cutoff") + " of it in the starting structure, those bonded to it in the "
               "topology and the N, O and S atoms of ligands "
               + (f"within {crit['cerca']:g} Å" if crit.get("cerca") is not None else "nearby")
               + ", and for each one the distance (mean and standard deviation), the % of frames "
               + (f"within {crit['tolerancia']:g} Å of" if crit.get("tolerancia") is not None else "close to")
               + " the typical distance for that metal and donor, and the % of frames within the cutoff were "
               "computed."),
              ("The coordination number of each metal in each frame counted the N, O and S atoms within the cutoff, "
               "those of its own residue included, and the oxygens of the "
               + (f"{' or '.join(str(a) for a in sorted(aguas))} " if aguas else "")
               + "waters closest to each site.")]
    if crit.get("ganado") is not None and crit.get("unido") is not None:
        frases.append(f"A donor was taken as gained when within the cutoff in at least {crit['ganado']:g} % of the "
                      "frames without being so at the start, and a donor of the start as lost when within it in less "
                      f"than {crit['unido']:g} % of them.")
    if any("sesgo_enlaces" in s for s in enlazados):
        deriva = any("bloques" in d for s in enlazados for d in s.get("distancias") or [])
        frases.append("For the bonded sites, the mean length of each bond of the metal in the topology was compared "
                      "with its equilibrium length (r0)"
                      + (", and a bond was taken to drift when the means of the four quarters of the dynamics "
                         f"differed by {DERIVA_ENLACE:g} Å or more" if deriva else "") + ".")
    return frases
