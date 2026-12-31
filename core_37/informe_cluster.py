# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
El clustering (el job cluster: cluster_results, cpptraj) en makep report: los clusters
de cada entidad (la proteína, cada ligando) con su población y su representante. compare no lo compara. Antes vivía
en report.py. Solo biblioteca estándar (portal, Python 3.7).
"""

import glob
import os
import re

from piezas import tabla
from tema import e
from utils import leer_meta
from metodos import _y
from metodos_proyecto import _sobre

# la etiqueta de la proteína en los metadatos (la de cluster.py sin --protein-prefix, que makep no le da)
PROTEINA = "protein_cluster"


def resumenes_cluster(meta):
    """Los *_cluster_summary.dat del último cluster: con --target protein o ligands, solo los de lo que hizo. El job
    copia sus resultados sin borrar los de antes, y los de un cluster anterior de lo otro (de otro tramo) salían con
    los frames de este. Lo mismo con las entidades que fallaron en él (fallidas): lo que haya de ellas es de antes"""
    target = ((meta or {}).get("opciones") or {}).get("target") or "all"
    fuera = {"protein": "no_protein_clustering", "ligands": "protein_clustering"}.get(target)
    hechos = [r for r in sorted(glob.glob("clustering_results/**/*_cluster_summary.dat", recursive=True))
              if os.path.basename(r)[:-len("_cluster_summary.dat")] not in fallidas(meta)]
    return [r for r in hechos
            if fuera not in r.replace("\\", "/").split("/")]


def fallidas(meta):
    """Las entidades (protein_cluster, FAD300) que fallaron en el último cluster, que acabó con las demás: sus
    metadatos (el tramo, el stride) no son los de los ficheros que quedan de ellas"""
    return ((meta or {}).get("opciones") or {}).get("fallidas") or []


def frames_cluster_info(ruta):
    """Los frames que leyó el clustering, de su *_cluster_info.dat ("#Clustering: 3 clusters 2000 frames"), o None"""
    try:
        with open(ruta) as f:
            for linea in f:
                m = re.match(r"#Clustering:\s*\d+\s+clusters\s+(\d+)\s+frames", linea)
                if m:
                    return int(m.group(1))
    except OSError:
        pass
    return None


def seccion():
    # el centroide de cpptraj es el número entre los frames que leyó (los del tramo, uno de cada stride): el frame de
    # la dinámica es inicio + (n - 1)·stride (antes se enseñaba el de cpptraj como si fuera el de la dinámica)
    meta = leer_meta("clustering_results") or {}
    resumenes = resumenes_cluster(meta)
    if not resumenes:
        return ""
    partes = ["<h2 id='cluster'>Clustering</h2>"]
    inicio, stride, ns = meta.get("inicio"), meta.get("stride"), meta.get("ns_por_frame")
    for ruta in resumenes:
        filas, en_clusters = [], 0
        with open(ruta) as f:
            for linea in f:
                c = linea.split()
                if len(c) >= 6 and not c[0].startswith("#"):
                    try:
                        centroide = int(c[5])
                        if inicio and stride:
                            frame = inicio + (centroide - 1) * stride
                            texto = f"{frame}" + (f" ({frame * ns:.1f} ns)" if ns else "")
                        else:
                            texto = f"{centroide} of the frames read"
                        filas.append((e(c[0]), e(c[1]), e(f"{100 * float(c[2]):.1f}"), e(texto)))
                        en_clusters += int(c[1])
                    except ValueError:
                        pass
        # los frames de ningún cluster (el ruido de DBSCAN): una fila más. Sin ella, la tabla de un DBSCAN con un
        # cluster del 71,5 % no decía dónde estaba el resto
        total = frames_cluster_info(ruta.replace("_cluster_summary.dat", "_cluster_info.dat"))
        if filas and total and total > en_clusters:
            filas.append(("Noise", e(str(total - en_clusters)), e(f"{100 * (total - en_clusters) / total:.1f}"),
                          "in no cluster"))
        nombre = os.path.basename(ruta).replace("_cluster_summary.dat", "")
        partes.append(f"<h3>{e(nombre)}</h3>"
                      + tabla(["Cluster", "Frames", "%", "Representative (medoid, frame of the run)"], filas,
                              numericas=(1, 2)))
    if fallidas(meta):
        partes.append(f"<p class='nota'>The last cluster job failed for {e(', '.join(fallidas(meta)))}: not shown "
                      "here. Any files of it in clustering_results/ are of an earlier job.</p>")
    # el número de clusters es fijo, no sale de los datos (dejarlo y decirlo)
    n = ((meta.get("opciones") or {}).get("parametros") or {}).get("clusters")
    if n:
        partes.append(f"<p class='nota'>The number of clusters is fixed in advance ({e(str(n))}): it is "
                      "not chosen from the data, so a small cluster can be a transition and two clusters the same "
                      "state. The representative of a ligand cluster (rep_*.pdb) is the ligand alone, in the frame of "
                      "the protein.</p>")
    return "".join(partes)


ALGORITMOS = {"hieragglo": "hierarchical agglomerative clustering", "dbscan": "DBSCAN", "kmeans": "k-means",
              "dpeaks": "density peaks clustering"}


def parrafo_metodos(ms, n, cita):
    """Las frases de methods.txt de cluster (metodos_proyecto.texto_analisis las junta en el orden de
    ORDEN_PARRAFOS): ms, sus [(réplica, metadatos)]; n, las réplicas del proyecto; cita(clave), su referencia. Solo de
    lo que hizo cada cluster: la entidad que falló en todas las réplicas no sale, y la que falló en unas, con cuáles"""
    frases = []
    o = ms[0][1].get("opciones") or {}
    donde = {}  # {entidad: las réplicas donde falló}
    for replica, m in ms:
        for x in fallidas(m):
            donde.setdefault(x, []).append(replica)
    nunca = [x for x, rs in donde.items() if len(rs) == len(ms)]
    hechas = [(m.get("opciones") or {}).get("hechas") for _, m in ms]  # None: todas (solo se apuntan si alguna falló)
    proteina = o.get("target") != "ligands" and PROTEINA not in nunca
    ligandos = o.get("target") != "protein" and any(h is None or set(h) - {PROTEINA} for h in hechas)
    sin = [x for x in nunca if x != PROTEINA]
    par = o.get("parametros") or {}
    detalles = ([str(par["linkage"]).replace("linkage", " linkage")] if par.get("linkage") else []) \
        + ([f"{par['clusters']} clusters, a number fixed in advance"] if par.get("clusters") else []) \
        + [f"{k} {par[k]}" for k in ("epsilon", "minpoints") if par.get(k) is not None]
    que = " and ".join((["of the protein"] if proteina else [])
                       + (["of each ligand" + (f" except {_y(sin)}" if sin else "")] if ligandos else []))
    algoritmo = ALGORITMOS.get(o.get("algoritmo"), o.get("algoritmo") or "its default algorithm")
    frases.append(f"The conformations were clustered with cpptraj by {algoritmo}"
                  + (f" ({', '.join(detalles)})" if detalles else "") + f" on the RMSD {que}"
                  + (", the ligands in the frame of the protein (not fitted on themselves)"
                     if o.get("ligandos_sin_ajuste") and ligandos else "")
                  + f"{_sobre(ms, n)}.")
    frases += [f"{'The protein' if x == PROTEINA else x} was not clustered in {_y(rs)}." for x, rs in donde.items()
               if x not in nunca and (proteina if x == PROTEINA else ligandos)]
    return frases
