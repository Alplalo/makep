# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
El mapa conformacional común (makep landscape) en makep compare, makep status y makep landscape sin cola: lo que
dice el summary.json del job (prog_jobs/landscape_job.py). Biblioteca estándar (el portal, Python 3.7): aquí no se
calcula nada, los veredictos son los del job (paisaje.py).
"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from modulos.config import JOBS_PATH  # noqa: E402

sys.path.insert(0, JOBS_PATH)
import paisaje_comun as pc  # noqa: E402
from tema import aviso as aviso_html  # noqa: E402
from utils import NOMBRE_SERIE_EQ, leer_meta, netcdf_num_frames, fecha_completa, texto_ns  # noqa: E402
import vigencia  # noqa: E402
from metodos import _y  # noqa: E402

MODO = {"pdb": "their chain and number in the PDB", "uniprot": "their UniProt number",
        "top": "their number in the topology"}


def titulo(carpeta):
    nombre = pc.nombre_de(carpeta)
    return "Conformational landscape" + (f" {nombre}" if nombre else "")


def grupos_de(datos):
    """[(nombre del estado, [sus réplicas del resumen])]. Sin estados, uno: ('replicas', todas)"""
    if not datos.get("grupos"):
        return [("replicas", datos["replicas"])]
    return [(g, [r for r in datos["replicas"] if r.get("grupo") == g]) for g in datos["grupos"]]


def desactualizado(carpeta, datos):
    """Por qué el mapa ya no es el de las dinámicas de ahora, o None: está hecho con una versión anterior del método
    (vigencia.metodo_viejo), o la trayectoria completa de alguna réplica ha cambiado después (más frames, o rehecha)"""
    cambio = vigencia.metodo_viejo("landscape", leer_meta(carpeta) or {})
    if cambio:
        return "made " + cambio
    cambiadas = []
    for r in datos["replicas"]:
        ruta = os.path.join(r["carpeta"], r["trayectoria"])
        if not os.path.isfile(ruta):
            cambiadas.append(f"{r['nombre']} (its {r['trayectoria']} is not there)")
        elif netcdf_num_frames(ruta) != r["frames_trayectoria"]:
            cambiadas.append(f"{r['nombre']} ({netcdf_num_frames(ruta)} frames now, {r['frames_trayectoria']} then)")
        elif fecha_completa(ruta) != r.get("fecha_completa"):
            cambiadas.append(f"{r['nombre']} (its full trajectory was made again)")
    if cambiadas:
        return "the full trajectory changed after it in " + ", ".join(cambiadas)
    return None


def frase_cambios(datos):
    """Lo que cambia entre los estados, en una frase ('' sin estados)"""
    cambios = datos.get("cambios") or []
    if not cambios:
        return ""
    arriba = [x for x in cambios if x["veredicto"] == "above the noise"]
    if arriba:
        return ". ".join(f"{x['grupo']} against {x['ref']}: cluster {x['cluster']} {100 * x['delta']:+.0f} points "
                         f"(± {100 * x['ic95']:.0f}{pc.marca_rango(x['delta'], x['ic95'], -1.0, ', {}')}), above the "
                         "noise" for x in arriba)
    if all(x["veredicto"] == "no estimate" for x in cambios):
        return ("no estimate of the differences between the states (one replica in a state: how much its "
                "populations vary is not known)")
    return "no difference of population between the states above the noise of the replicas"


def frases_convergencia(datos):
    """Una frase por estado: si sus réplicas exploran lo mismo"""
    frases = []
    varios = bool(datos.get("grupos"))
    for nombre, cv in (datos.get("convergencia") or {}).items():
        if cv.get("converge") is None:
            frases.append(f"{nombre}: one replica, nothing to compare it with" if varios
                          else "One replica, nothing to compare it with")
            continue
        s = cv["solape_poblaciones"]
        texto = (f"{nombre}: the populations of its" if varios else "The populations of the") \
            + (f" {cv['replicas']} replicas overlap {s['minimo']:.2f} at least and their densities in the PC1-PC2 "
               f"plane {cv['solape_densidad']['minimo']:.2f}")
        if cv["converge"]:
            texto += ", they sample the same"
        else:
            texto += ", they do NOT sample the same"
            detalles = [f"cluster {x['cluster']} only in {x['replica']} ({100 * x['poblacion']:.0f} %)"
                        for x in cv.get("solo_en") or []] \
                + [f"cluster {x['cluster']} not visited by {x['replica']} ({100 * x['otras']:.0f} % in the others)"
                   for x in cv.get("falta_en") or []]
            if detalles:
                texto += " (" + ", ".join(detalles) + ")"
        frases.append(texto)
    return frases


def avisos(carpeta, datos):
    """Lo que hace que el mapa se lea con cuidado: clusters que parten un continuo, frágiles, réplicas sin equilibrar
    o un mapa que ya no es el de las dinámicas de ahora"""
    res = []
    cl, u = datos["clusters"], datos.get("umbrales") or {}
    viejo = desactualizado(carpeta, datos)
    if viejo:
        res.append(f"Outdated: {viejo}. makep landscape -q <queue> with the same folders redoes it")
    if cl.get("debil"):
        res.append(f"The clusters may split one continuous cloud (silhouette {cl['silueta']:.2f}, below "
                   f"{u.get('silueta_debil', 0.5):g}, and a single cloud cut by k-means gives up to that): they may "
                   "not be separate states, and then the populations depend on where the borders fall")
    if (datos.get("robustez") or {}).get("fragil"):
        res.append("The clusters are fragile: " + ". ".join(datos["robustez"]["motivos"]))
    # con la serie que tarda en cada una (un mapa de antes no la guarda: solo la réplica)
    sin = [r["nombre"] + (f" ({NOMBRE_SERIE_EQ.get(r['tramo_serie'], r['tramo_serie'])} settles last)"
                          if r.get("tramo_serie") else "") for r in datos["replicas"] if r.get("tramo") == "half"]
    if sin:
        res.append(f"Not equilibrated in the first half of the run (makep submit-rmsd): {', '.join(sin)}. The second "
                   "half is used, but the populations are those of a run that keeps changing")
    fuera = replicas_fuera(os.path.dirname(os.path.abspath(carpeta)), datos)  # (carpeta: la de los resultados)
    if fuera:
        res.append(f"Replicas here that are not in the map (made after it?): {', '.join(fuera)}. makep landscape "
                   "-q <queue> with them redoes it")
    return res


def replicas_fuera(carpeta, datos):
    """Las réplicas del proyecto (o de la carpeta) donde está el mapa cuya producción no está en él: una r4 hecha
    después (status no lo decía). [] si no se sabe"""
    try:
        from modulos import proyecto
        hay = [(os.path.realpath(p), os.path.relpath(rep, carpeta)) for _, reps in proyecto.replicas_desde(carpeta)
               for rep, p in reps if os.path.isdir(p)]
    except (OSError, ValueError, ImportError):
        return []
    en_mapa = {os.path.realpath(r["carpeta"]) for r in datos.get("replicas") or [] if r.get("carpeta")}
    return [nombre for real, nombre in hay if real not in en_mapa]


def lineas_status(carpeta="."):
    """Lo que makep status (y makep landscape sin cola) dice de los mapas hechos en esa carpeta ([] sin ninguno)"""
    lineas = []
    for ruta in pc.resultados_en(carpeta):
        datos = pc.cargar(ruta)
        if not datos:
            continue
        cl = datos["clusters"]
        n_grupos = len(datos.get("grupos") or [])
        partes = [f"{len(datos['replicas'])} replicas" + (f" in {n_grupos} states" if n_grupos else "")
                  + f", {cl['k']} clusters on {datos['pca']['n_pc']} PC (silhouette {cl['silueta']:.2f})"]
        cambios = frase_cambios(datos)
        if cambios:
            partes.append(cambios[:1].upper() + cambios[1:])
        partes += frases_convergencia(datos)
        lineas.append(f"{titulo(ruta)} ({os.path.basename(ruta)}/): " + ". ".join(partes))
        lineas += [f"  Warning: {a}" for a in avisos(ruta, datos)]
    return lineas


def buscar(carpetas):
    """Los mapas hechos con exactamente esas carpetas (rutas de sus resultados), y los que las incluyen entre otras
    (paisaje_comun.mapas_con)"""
    return pc.mapas_con(carpetas)


def _galeria(imagenes, e):
    """Las figuras del mapa en miniatura que se amplían (tema.galeria, como las del report): antes ocupaban todo el
    ancho de la página, y una sola casi toda la pantalla"""
    import tema
    return tema.galeria(imagenes, {r: e(os.path.relpath(r)) + (" · PDF next to it" if os.path.exists(
        os.path.splitext(r)[0] + ".pdf") else "") for r in imagenes})


def _pct(v):
    return f"{100 * v:.1f}"


def seccion(ruta, e, tabla):
    """La sección de un mapa en makep compare"""
    datos = pc.cargar(ruta)
    if not datos:
        return ""
    cl, at, pca = datos["clusters"], datos["atomos"], datos["pca"]
    k = cl["k"]
    grupos = grupos_de(datos)
    varios = bool(datos.get("grupos"))
    partes = [f"<h2 id='landscape'>{e(titulo(ruta))}</h2>"]
    partes.append("<p>" + e(
        f"One PCA and one set of clusters for the {len(datos['replicas'])} replicas together"
        + (f" ({len(grupos)} states or projects)" if varios else "") + f": {datos['frames']} frames of the "
        f"part of each one that went in (below), {at['n']} CA of the residues they share (matched by "
        f"{MODO.get(at['modo'], at['modo'])}), all fitted to their average structure, each replica with the same "
        f"weight. PC1 carries {100 * pca['varianza'][0]:.0f} % of the variance and PC2 "
        f"{100 * pca['varianza'][1]:.0f} %. {k} clusters (k-means on {pca['n_pc']} components, "
        f"{100 * pca['varianza_pc']:.0f} % of the variance. Silhouette {cl['silueta']:.2f})") + ".</p>")
    for a in avisos(ruta, datos):
        partes.append(aviso_html(f"<b>{e(a)}.</b>", nota=True))
    # las poblaciones: una fila por cluster, una columna por réplica y la media de cada estado con su intervalo
    cabecera = ["Cluster", "Representative"] + [r["nombre"] for r in datos["replicas"]] \
        + [f"Mean {g}" if varios else "Mean" for g, _ in grupos]
    reps = {x["cluster"]: x for x in cl.get("representantes") or []}
    filas = []
    for c in range(k):
        x = reps.get(c + 1)
        rep = (f"{e(x['replica'])}, " + (f"{texto_ns(round(x['ns'], 3))} ns" if x.get("ns") is not None
                                         else f"frame {x['frame']}") + f" ({e(x['pdb'])})") if x else "-"
        fila = [str(c + 1), rep] + [_pct(r["poblacion"][c]) for r in datos["replicas"]]
        for g, _ in grupos:
            p = datos["poblaciones"][g]
            fila.append(_pct(p["media"][c]) + (f" ± {_pct(p['ic95'][c])}" if p["ic95"][c] is not None else "")
                        + pc.marca_rango(p["media"][c], p["ic95"][c]))
        filas.append(fila)
    partes.append(tabla(cabecera, filas, numericas=tuple(range(2, len(cabecera)))))
    # la marca se explica una vez, aquí, también la de la tabla de las diferencias
    marcados = any(pc.marca_rango(m, ic) for g, _ in grupos
                   for m, ic in zip(datos["poblaciones"][g]["media"], datos["poblaciones"][g]["ic95"])) \
        or any(pc.marca_rango(x["delta"], x["ic95"], -1.0) for x in datos.get("cambios") or [])
    partes.append("<p class='nota'>" + e(
        "Population: % of the frames of each replica in each cluster. Mean: over the replicas of the state, ± the "
        "95 % interval of the mean between replicas (Student's t). The replicas are the independent units, not the "
        "frames" + (f". {pc.NOTA_RANGO}" if marcados else "")) + ".</p>")
    if datos.get("cambios"):
        orden = {"above the noise": 0, "within the noise": 1, "no estimate": 2}
        filas = [[e(x["grupo"]), str(x["cluster"]),
                  ("<b>" if x["veredicto"] == "above the noise" else "") + f"{100 * x['delta']:+.1f}"
                  + ("</b>" if x["veredicto"] == "above the noise" else ""),
                  f"± {100 * x['ic95']:.1f}{pc.marca_rango(x['delta'], x['ic95'], -1.0)}" if x["ic95"] is not None
                  else "-",
                  ("<b>" if x["veredicto"] == "above the noise" else "") + e(x["veredicto"])
                  + ("</b>" if x["veredicto"] == "above the noise" else "")]
                 for x in sorted(datos["cambios"], key=lambda x: (orden[x["veredicto"]], -abs(x["delta"])))]
        partes.append(f"<h3>{e('Populations against ' + datos['ref'])}</h3>")
        partes.append(tabla(["State", "Cluster", f"Δ population (points, − {datos['ref']})", "95 % interval",
                             "Verdict"], filas, numericas=(1, 2, 3)))
        partes.append("<p class='nota'>" + e(
            "Above the noise: with two replicas or more in both states, the difference is larger than its 95 % "
            f"interval (Welch's t on the populations of the replicas) and than {100 * datos.get('delta', 0.1):.0f} "
            "points. Within the noise: it is not, so it is within what the replicas vary among themselves. No "
            "estimate: one replica in a state") + ".</p>")
    partes.append("<p>" + e("Do the replicas sample the same? " + ". ".join(frases_convergencia(datos))) + ".</p>")
    u = datos.get("umbrales") or {}
    solapes = []
    for g, cv in (datos.get("convergencia") or {}).items():
        if cv.get("solape_poblaciones"):
            solapes += [[e(g) if varios else "", e(a), e(b), f"{v:.2f}", f"{w:.2f}"]
                        for (a, b, v), (_, _, w) in zip(cv["solape_poblaciones"]["pares"],
                                                        cv["solape_densidad"]["pares"])]
    if solapes:
        partes.append(tabla(["State", "Replica", "Replica", "Overlap of the populations",
                             "Overlap of the density (PC1-PC2)"], solapes, numericas=(3, 4)))
        partes.append("<p class='nota'>" + e(
            "Overlap: the sum over the clusters (or over the cells of the PC1-PC2 plane) of the smaller of the two "
            f"populations. 1 = the same, 0 = nothing in common. Below {u.get('solape', 0.7):g} (populations) or "
            f"{u.get('solape_densidad', 0.5):g} (density), or with a cluster "
            f"that one replica visits ({100 * u.get('visita', 0.05):.0f} % of its frames or more) and the others do "
            f"not (less than {100 * u.get('ausente', 0.01):.0f} %), the replicas do not sample the same: the state "
            "has not converged in that time, and its mean populations are not reliable") + ".</p>")
    R = datos.get("robustez") or {}
    if R.get("semillas"):
        partes.append("<p class='nota'>" + e(
            "Robustness (adjusted Rand index with the clusters above, 1 = the same clusters. Then, the largest "
            "change of the mean population of a state): other seeds of the k-means "
            f"{min(x['ari'] for x in R['semillas']):.2f} or more "
            f"({100 * max(x['delta_poblacion'] for x in R['semillas']):.0f} points)"
            + "".join(f", {x['n_pc']} components {x['ari']:.2f} ({100 * x['delta_poblacion']:.0f} points)"
                      for x in R.get("pcs") or [])
            + "".join(f", {x['k']} clusters {x['ari']:.2f}" for x in R.get("k") or [])
            + ". Silhouette of each number of clusters: "
            + ", ".join(f"{n}: {s:.2f}" for n, s in sorted(cl["siluetas"].items(), key=lambda x: int(x[0])))) + ".</p>")
    if at.get("colas") or at.get("mutados"):
        partes.append("<p class='nota'>" + e(
            (f"Flexible ends left out of the fit and of the PCA ({len(at['colas'])} residues): "
             + ", ".join(at["colas"][:12]) + ("..." if len(at["colas"]) > 12 else "")
             + " (makep landscape --tails keep keeps them). " if at.get("colas") else "")
            + (f"{len(at['mutados'])} common residues have another amino acid in some state (a mutation: its CA "
               "counts): " + ", ".join(f"{x['residuo']} ({'/'.join(x['nombres'])})" for x in at["mutados"][:10])
               + ("..." if len(at["mutados"]) > 10 else "") if at.get("mutados") else "")).rstrip() + "</p>")
    filas = [[e(r["nombre"]), e(r.get("tramo_texto") or ""), f"{r['inicio']}-{r['fin']}",
              str(r["frames"]), f"{r['rmsd_media']:.2f}"] for r in datos["replicas"]]
    partes.append("<details><summary>" + e("The part of each replica that went in") + "</summary>"
                  + tabla(["Replica", "Part", "Frames", "Frames used", "Mean CA RMSD to the average (Å)"], filas,
                          numericas=(3, 4)) + "</details>")
    plots = os.path.join(os.path.dirname(os.path.abspath(ruta)), pc.carpeta_plots(pc.nombre_de(ruta)))
    partes.append(_galeria([f for f in (os.path.join(plots, n + ".png") for n in ("density", "populations",
                                                                                 "pc_time")) if os.path.isfile(f)], e))
    partes.append(f"<p class='nota'>Files in {e(os.path.relpath(ruta))}/: summary.json, populations.csv, "
                  "projections.csv (each frame with its cluster and its projection), cluster_N.pdb (the "
                  "representative of each cluster, the frame closest to its centre, superposed on the average "
                  "structure), average_ca.pdb and landscape.pml (in PyMOL: @landscape.pml from that folder).</p>")
    return "".join(partes)


def seccion_compare(carpetas, e, tabla):
    """Las secciones de makep compare: los mapas hechos con exactamente las carpetas comparadas. Si no hay ninguno y
    sí uno que las incluye entre otras, una nota que dice dónde está ('' si no hay nada)"""
    mismos, mayores = buscar(carpetas)
    if mismos:
        return "".join(seccion(ruta, e, tabla) for ruta in mismos)
    if mayores:
        return ("<p class='nota'>" + e(
            "A conformational landscape (makep landscape) made with these replicas and others is in "
            + ", ".join(os.path.relpath(r) for r in mayores) + ": makep compare with all its folders shows it")
            + ".</p>")
    return ""


def texto_landscape(metas, cita):
    """La frase del mapa conformacional común (makep landscape), de los metadatos de los mapas en los que están las
    réplicas: los átomos, el ajuste, el PCA con un peso por réplica, los clusters y cómo se comparan los estados"""
    def op(clave):
        return list(dict.fromkeys((m.get("opciones") or {}).get(clave) for m in metas))
    ca, n_pc, k = op("ca"), op("n_pc"), op("k")
    replicas = [len((m.get("opciones") or {}).get("replicas") or []) for m in metas]
    partes = sorted({x.get("tramo") for m in metas for x in (m.get("opciones") or {}).get("replicas") or []})
    tramos = op("tramo")
    if partes == ["range"] and len(tramos) == 1:
        parte = ("the whole production" if tramos[0] == "all" else f"the last {float(tramos[0][:-1]):g} % of the "
                 "production" if str(tramos[0]).endswith("%") else f"the range {tramos[0]} of the production")
    elif "range" in partes:
        parte = "the part of the production chosen for each landscape"
    else:
        parte = (f"the equilibrated part of the production (from the frame given by the method of Chodera"
                 f"{cita('chodera')} on the protein RMSD, the potential energy and, in NPT, the density"
                 + (", or the second half of the replicas that did not settle in the first half" if "half" in partes
                    else "") + ")")
    colas = any(op("colas"))
    estados = any(x.get("grupo") for m in metas for x in (m.get("opciones") or {}).get("replicas") or [])
    frames = op("frames_replica")
    delta = op("delta")
    return (f"A common conformational landscape was built for {_y(str(n) for n in dict.fromkeys(replicas))} replicas "
            f"together with NumPy and SciPy{cita('scipy')}: {parte} of each replica"
            + (f" (at most {frames[0]} evenly spaced frames)" if len(frames) == 1 and frames[0] else "")
            + ", the C-alpha atoms of the residues common to all of them"
            + (f" ({_y(str(x) for x in ca)})" if all(ca) else "")
            + (", without the flexible ends of the chains" if colas else "")
            + f", fitted{cita('kabsch')} to their average structure. A principal component analysis{cita('amadei')} "
            "of their Cartesian coordinates was done with every replica given the same weight in the covariance "
            "matrix, and the frames were clustered in the space of the first "
            + (f"{n_pc[0]}" if len(n_pc) == 1 else "few") + f" components with k-means{cita('kmeans', 'kmeanspp')} "
            "(the number of clusters, " + (f"{k[0]}, " if len(k) == 1 else "")
            + f"with the best silhouette{cita('silhouette')}). The population of each cluster is the fraction of the "
            "frames of each replica in it, and its mean over the replicas is given with the 95 % interval from "
            "Student's t"
            + (". A difference of population between two states was taken as significant when it was larger than "
               f"its 95 % interval from Welch's t{cita('welch')} over the replicas"
               + (f" and than {100 * delta[0]:g} points" if len(delta) == 1 and delta[0] else "") if estados else "")
            + ".")
