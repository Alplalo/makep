# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later
# Configuraciones de clustering para cpptraj
# FLAGS Y PARÁMETROS QUE ENTIENDE CLUSTER.PY

# ============================================================================
# ALGORITMOS CON SUS FLAGS PARA CPPTRAJ
# ============================================================================

CLUSTERING_ALGORITHMS = {
    "hieragglo": {
        "flag": "hieragglo",
        "clusters": 6,                          # número de clusters
        "linkage": "averagelinkage",            # linkage, averagelinkage, complete
    },
    "dbscan": {
        "flag": "dbscan",
        "minpoints": 5,
        "epsilon": 2.0,
    },
    "kmeans": {
        "flag": "kmeans",
        "clusters": 6,
        "randompoint": True,
        "kseed": 1,     # la semilla de los puntos de partida al azar: sin ella cpptraj toma el reloj y cada vez salen
        #                 otros clusters (dos ejecuciones con lo mismo, otros tamaños y representantes)
        "maxit": 100,
    },
    "dpeaks": {
        "flag": "dpeaks",
        "epsilon": 2.0,
        "choosepoints": "manual",               # manual o auto
        "distancecut": 0.5,
        "densitycut": 0.5,
    }
}

# ============================================================================
# MÉTRICAS CON SUS FLAGS
# ============================================================================

# Solo rms: makep no tiene --metric a propósito. Las otras
# métricas de cpptraj (srmsd, dme, qrmsd, euclid, manhattan) estaban aquí sin que nada las eligiera
CLUSTERING_METRICS = {
    "rms": {
        "flag": "rms",
        "mass": False,
        "nofit": False,
    },
}

# ============================================================================
# OPCIONES DE SALIDA
# ============================================================================

CLUSTERING_OUTPUT = {
    "summary": True,        # archivo _cluster_summary.dat
    "info": True,          # archivo _cluster_info.dat  
    "out": True,           # archivo _clusters.dat
    "repout": True,        # estructuras representativas .pdb
}
