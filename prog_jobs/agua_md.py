# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
El agua y los iones de una dinámica en el marco de su trayectoria completa: lo comparten el motor de bolsillos (la
fase 3 de `pockets --engine makep`) y el análisis del agua (`makep submit-hydration`). Solo numpy.

fulltraj quita el agua y los iones de la completa (*_mdfull.nc), así que salen de los trozos de la producción (la
topología con agua y el .json de fulltraj con los trozos en orden: la completa tiene todos sus frames, uno tras otro).
Cada frame del trozo: cada molécula en la imagen periódica más cercana al centro de la proteína (huella.Imagen,
también con un octaedro truncado) y, además, cada otra imagen de cada agua y cada ion que cae cerca de la proteína
(`imagenes_cerca`: la densidad periódica); ajustado por los Cα (Kabsch, `superponer`) al mismo frame de la
completa, ya alineada. Así el agua cae en el marco de la completa: en la rejilla global de los bolsillos y en la
misma en todas las réplicas.

Sin el .json (una completa hecha fuera de makep), el mapa de los trozos se reconstruye con la regla de fulltraj (los
trozos de la carpeta en su orden, con sus frames enteros) y se usa solo si pasa tres comprobaciones (`comprobar_mapa`):
la completa tiene los frames de todos los trozos, unos frames repartidos casan y la completa está alineada sobre la
proteína.
"""

import json

import numpy as np

from utils import kabsch

MAX_RMSD = 0.5               # Å: el frame del trozo ajustado al de la completa; si no casa, ese frame va sin agua
MAX_DESALINEO = 2.0          # Å: sin el .json de fulltraj, lo que los Cα de la completa se apartan entre frames sin
                             # ajustar más allá de lo que se apartan ajustados; más, y no está alineada (la densidad
                             # del agua saldría emborronada). Lo eligió el usuario
MUESTRA_MAPA = 5             # frames repartidos en que se comprueba un mapa de los trozos reconstruido
MAX_RMSD_MAPA = 0.01         # Å: en esa comprobación, el frame del trozo es el mismo de la completa (la precisión de
                             # los float32: el mismo frame casa a 0,000; con MAX_RMSD, uno de 0,04 ps después, a 0,083,
                             # pasaba, y dos frames a ns de una proteína estable casan a menos de 0,5)
ALCANCE = 12.0               # Å: sin la esfera de lo que se mide (agua["esfera"]), hasta dónde cuentan todas las
                             # imágenes más allá del átomo de la proteína más lejano de su centro en ese frame


def superponer(a, b):
    """El giro y la traslación que llevan los puntos a sobre los b (Kabsch, sin reflexión) -> (R, t, rmsd): a @ R.T
    + t ≈ b"""
    ca, giro, cb = kabsch(a, b)
    R = giro.T
    t = cb - ca @ R.T
    return R, t, float(np.sqrt(((a @ R.T + t - b) ** 2).sum(axis=1).mean()))


def nodos_planos(xyz, origen, paso, forma):
    """El índice plano del nodo más cercano a cada punto (-1 fuera de la rejilla). La usan el motor de bolsillos
    y el agua (hidratacion.distancia_a), que la copiaba"""
    nodo = np.rint((np.asarray(xyz, float) - origen) / paso).astype(int)
    dentro = np.all((nodo >= 0) & (nodo < np.array(forma)), axis=1)
    res = np.full(len(nodo), -1, np.int64)
    if dentro.any():
        res[dentro] = np.ravel_multi_index(tuple(nodo[dentro].T), forma)
    return res


def vectores_vecinos(celda):
    """Los 26 vectores de la red a las celdas vecinas (n en {-1, 0, 1}³ sin el 0) de una celda (vectores en filas)"""
    r = np.arange(-1, 2)
    n = np.stack(np.meshgrid(r, r, r, indexing="ij"), -1).reshape(-1, 3)
    return n[np.any(n != 0, axis=1)] @ np.asarray(celda, float)


def imagenes_cerca(puntos, celda, centro, radio):
    """Además de cada punto (oxígenos e iones, ya en su imagen más cercana al centro: huella.Imagen), cada otra imagen
    suya a <= radio del centro (los 26 vectores de las celdas vecinas). Es la densidad periódica: un agua cuenta en
    cada sitio junto a la proteína en que está alguna de sus imágenes. Con una sola imagen por agua (la más cercana al
    centro, o a la proteína), lejos del centro un vóxel queda más cerca de una copia periódica de la proteína que de la
    proteína (la caja gira alrededor de la proteína ajustada) y pierde su agua en una parte de los frames (en
    4DST, g 0,82 en la capa de 6-8 Å y 0,40 fuera de la esfera inscrita en la celda; contando todas las imágenes, 1,00).
    Solo pueden tener otra imagen así los que están a >= 2 r - radio del centro (r, el radio de la esfera inscrita en
    la celda: otra imagen está a >= 2 r - d de él). -> (puntos (n', 3), de qué punto es cada uno (n',)): los n de
    entrada primero, en su orden, y detrás las otras imágenes"""
    pts = np.asarray(puntos, dtype=float).reshape(-1, 3)
    idx = np.arange(len(pts))
    if celda is None or not len(pts):
        return pts, idx
    vecinos = vectores_vecinos(celda)
    v2 = (vecinos * vecinos).sum(axis=1)
    r_ins = 0.5 * np.sqrt(v2.min())
    d = pts - centro
    d2 = (d * d).sum(axis=1)
    cand = np.flatnonzero(d2 >= max(2 * r_ins - radio, 0.0) ** 2)
    if not len(cand):
        return pts, idx
    # |d + v|² = |d|² + 2 d·v + |v|², con un producto de matrices (sin la matriz (candidatos, 26, 3))
    i, k = np.nonzero(d2[cand, None] + 2.0 * (d[cand] @ vecinos.T) + v2[None, :] <= radio * radio)
    return np.concatenate([pts, pts[cand[i]] + vecinos[k]]), np.concatenate([idx, cand[i]])


def frames_de_trozos(trozos, frames):
    """De qué trozo y frame (desde 0) es cada frame (desde 1) de la trayectoria completa: trozos = [(fichero, frames)]
    en su orden (el .json de fulltraj) -> [(fichero, frame)], o None si alguno queda fuera"""
    limites = np.cumsum([n for _, n in trozos])
    res = []
    for g in frames:
        i = int(np.searchsorted(limites, g))       # el primer trozo cuyo final llega a g
        if g < 1 or i >= len(trozos):
            return None
        res.append((trozos[i][0], int(g - 1 - (limites[i - 1] if i else 0))))
    return res


def trozos_de_carpeta(carpeta="."):
    """Los trozos de la producción de la carpeta como los concatena fulltraj (utils.filtrar_chunks, sin los vacíos, en
    el orden de utils.orden_trozos) con sus frames enteros (utils.frames_leibles) -> [(fichero, frames)]. ValueError si
    uno que no es el último está cortado"""
    import os
    from utils import EXT_TRAYECTORIA, ficheros, filtrar_chunks, frames_leibles, netcdf_num_frames, orden_trozos
    trozos = sorted((t for t in filtrar_chunks(ficheros(EXT_TRAYECTORIA, carpeta))
                     if os.path.getsize(t) and netcdf_num_frames(t)), key=orden_trozos)
    frames, _ = frames_leibles(trozos)
    return [(t, int(n)) for t, n in zip(trozos, frames) if n]


def completa_de(json_full):
    """La trayectoria completa de su .json (el mismo nombre con una extensión de trayectoria que exista), o la .nc"""
    import os
    from utils import EXT_TRAYECTORIA
    base = json_full[:-len(".json")]
    return next((base + x for x in EXT_TRAYECTORIA if os.path.isfile(base + x)), base + ".nc")


def frames_casan(trozos, n_full, nombre_full):
    """Por qué la completa no es los trozos uno tras otro (sus frames no son la suma de los de los trozos: hecha con un
    stride, o con parte de ellos), o None"""
    total = sum(n for _, n in trozos)
    if total == n_full:
        return None
    return (f"{nombre_full} has {n_full} frames and the {len(trozos)} chunks of the production {total}: it is not all "
            "of them one after another (made with a stride, or from part of them)")


def desalineo(cas):
    """Cuánto más se apartan los Cα de unos frames de la completa ([(n, 3)], el primero de referencia) sin ajustar que
    ajustados (Kabsch): el máximo en Å. Una completa alineada sobre la proteína da casi 0; una sin alinear, lo que
    se mueve y gira la proteína en la caja"""
    ref = np.asarray(cas[0], float)
    peor = 0.0
    for x in cas[1:]:
        x = np.asarray(x, float)
        sin = float(np.sqrt(((x - ref) ** 2).sum(axis=1).mean()))
        peor = max(peor, sin - superponer(x, ref)[2])
    return peor


def comprobar_mapa(agua, ruta_full, trozos):
    """Un mapa de los trozos reconstruido (sin el .json de fulltraj) vale si la completa tiene los frames de todos los
    trozos (frames_casan), si MUESTRA_MAPA frames repartidos son los mismos (el trozo ajustado a la completa a menos
    de MAX_RMSD_MAPA, con agua_md.frame como la pasada) y si la completa está alineada sobre la proteína (desalineo de
    esos frames <= MAX_DESALINEO). -> None o por qué no"""
    import os
    from huella import Imagen
    from utils import leer_registro, netcdf_num_frames, netcdf_variables
    nombre = os.path.basename(ruta_full)
    n_full = netcdf_num_frames(ruta_full) or 0
    motivo = frames_casan(trozos, n_full, nombre)
    if motivo:
        return motivo
    completa = netcdf_variables(ruta_full)["coordinates"]
    imagen = Imagen(agua["primeros"], agua["molecula"])
    muestra = sorted({round(i * (n_full - 1) / (MUESTRA_MAPA - 1)) + 1 for i in range(MUESTRA_MAPA)})
    mapa = frames_de_trozos(trozos, muestra)
    cas = []
    for g, (t, k) in zip(muestra, mapa):
        ca = np.asarray(leer_registro(completa, g - 1), float)[agua["ca_full"]]
        fr = frame(agua, netcdf_variables(t), k, imagen, ca)
        if fr["rmsd"] > MAX_RMSD_MAPA:
            return (f"its frame {g} is not frame {k + 1} of {os.path.basename(t)} (the CA fit at {fr['rmsd']:.3f} Å, "
                    f"and the same frame fits at less than {MAX_RMSD_MAPA:g}): the chunks are not those of {nombre}, "
                    "or not in this order, or it was made with another imaging of the chains")
        cas.append(ca)
    peor = desalineo(cas)
    if peor > MAX_DESALINEO:
        return (f"{nombre} is not aligned on the protein (its CA move {peor:.1f} Å more between frames than after "
                f"fitting them, more than {MAX_DESALINEO:g}): the density of the water would be smeared")
    return None


def preparar(top_agua, top_full, json_full, frames, proteina, nombres):
    """Lo que hace falta para leer el agua de los frames (desde 1) de la completa: top_agua, la topología con el agua
    (la de la producción); top_full, la de la completa (FTraj); json_full, el .json de fulltraj; proteina, los
    residuos de proteína (desde 1, en top_full) y nombres {residuo: nombre} de top_full. -> ({"trozo": {i: (fichero
    del trozo, frame en él)} por cada frame pedido, en su orden, "primeros", "molecula" (para huella.Imagen),
    "ca_top", "ca_full" (los Cα de la proteína en el top con agua y en el de la completa), "prot_top" (los átomos
    pesados de la proteína en el top con agua: hasta dónde llega, imagenes_cerca), "o", "o_id" (el O y el residuo de
    cada agua),
    "ion", "ion_nombre" (los iones de un átomo), "top", y "mapa": "rebuilt" si no había .json}, None) o (None, por qué
    no hay agua). Sin el .json de fulltraj (una completa hecha fuera de makep), el mapa de los trozos se reconstruye
    con la regla de fulltraj y se comprueba (comprobar_mapa)"""
    import os
    import topologia
    from utils import (AGUAS, IONES_TOP, moleculas_residuos, netcdf_num_frames, netcdf_variables, primer_atomo_residuos,
                       _seccion_top)
    reconstruido = False
    try:
        with open(json_full) as f:
            trozos_full = [(t, int(n)) for t, n in json.load(f)["trozos"]]
    except (OSError, ValueError, KeyError, TypeError):
        try:
            trozos_full = trozos_de_carpeta(os.path.dirname(json_full) or ".")
        except ValueError as e:
            return None, f"no {os.path.basename(json_full)} of fulltraj, and the chunks here cannot be read: {e}"
        if not trozos_full:
            return None, f"no {os.path.basename(json_full)} of fulltraj, and no chunks of the production here"
        completa = completa_de(json_full)
        motivo = frames_casan(trozos_full, netcdf_num_frames(completa) or 0, os.path.basename(completa))
        if motivo:
            return None, motivo + ". makep submit-fulltraj makes one that fits"
        reconstruido = True
    mapa = frames_de_trozos(trozos_full, frames)
    if mapa is None:
        return None, f"the frames of {os.path.basename(json_full)[:-5]}.nc are not those of its chunks"
    faltan = sorted({t for t, _ in mapa if not os.path.isfile(t)})
    if faltan:
        return None, f"chunks not found: {', '.join(faltan[:3])}"
    try:
        for t in sorted({t for t, _ in mapa}):
            netcdf_variables(t)
    except ValueError:
        return None, "the chunks are not NetCDF"
    T = topologia.Top(top_agua)
    if max(proteina) > len(T.residuos) or any(T.residuos[r - 1] != nombres[r] for r in proteina):
        return None, f"the protein of {top_agua} is not that of {top_full}"
    nombres_ft = _seccion_top(top_full, "ATOM_NAME", 4)
    primeros_ft = primer_atomo_residuos(top_full)
    ca_top, ca_full = [], []
    for r in proteina:
        a_top = next((a for a in range(T.primeros[r - 1], T.primeros[r]) if T.nombres[a].strip() == "CA"), None)
        a_ft = next((a for a in range(primeros_ft[r - 1], primeros_ft[r]) if nombres_ft[a].strip() == "CA"), None)
        if a_top is not None and a_ft is not None:
            ca_top.append(a_top)
            ca_full.append(a_ft)
    if len(ca_top) < 3:
        return None, "fewer than 3 CA to fit the chunks"
    prot_top = [a for r in proteina for a in range(T.primeros[r - 1], T.primeros[r]) if T.z[a] > 1]
    o, o_id, ion, ion_nombre = [], [], [], []
    for r, n in enumerate(T.residuos):
        ats = range(T.primeros[r], T.primeros[r + 1])
        if n in AGUAS:
            a = next((a for a in ats if T.z[a] == 8), None)
            if a is not None:
                o.append(a)
                o_id.append(r)
        elif n in IONES_TOP and len(ats) == 1:
            ion.append(ats[0])
            ion_nombre.append(n)
    mol = moleculas_residuos(top_agua)
    ids = {m: i for i, m in enumerate(sorted(set(mol.values())))}
    agua = {"trozo": dict(enumerate(mapa)), "primeros": np.asarray(T.primeros),
            "molecula": np.array([ids[mol[r + 1]] for r in range(len(T.residuos))]), "ca_top": np.array(ca_top),
            "ca_full": np.array(ca_full), "prot_top": np.array(prot_top, int), "o": np.array(o, int),
            "o_id": np.array(o_id, int),
            "ion": np.array(ion, int), "ion_nombre": ion_nombre, "top": top_agua}
    return con_mapa(agua, json_full, trozos_full, reconstruido)


def con_mapa(agua, json_full, trozos_full, reconstruido):
    """El agua de preparar con su mapa de los trozos: si se reconstruyó (sin el .json de fulltraj), comprobado
    (comprobar_mapa) y marcado ("mapa": "rebuilt"). -> (agua, None) o (None, por qué no)"""
    import os
    if not reconstruido:
        return agua, None
    motivo = comprobar_mapa(agua, completa_de(json_full), trozos_full)
    if motivo:
        return None, (f"no {os.path.basename(json_full)} of fulltraj, and its chunks rebuilt as fulltraj joins them do "
                      f"not fit: {motivo}. makep submit-fulltraj makes one that fits")
    agua["mapa"] = "rebuilt"
    return agua, None


def frame(agua, vars_trozo, k, imagen, ca_completa):
    """El agua y los iones de un frame en el marco de la completa: el frame k del trozo (con agua), cada molécula en
    la imagen más cercana al centro de los Cα y, además, cada otra imagen de un agua o un ion que cae en la esfera de
    lo que se mide (imagenes_cerca: la densidad periódica), ajustado por los Cα al mismo frame de la completa (la
    alineada, ca_completa). agua["esfera"] = (centro, radio) en el marco de la completa: la que contiene la región
    del job (hydration, la de 8 Å; el motor de bolsillos, su rejilla); en este frame, centrada en los Cα con radio +
    lo que se ha apartado de ese centro el de los Cα (el ajuste lleva un centro al otro). Sin ella, ALCANCE más allá
    del átomo de la proteína más lejano en este frame, que se queda corto donde la proteína se mueve (en 4DST, fuera
    de la esfera inscrita en la celda, g 0,70 frente a 1,00 con la de la región)
    -> {"o": oxígenos (n', 3), "o_idx": de qué agua es cada uno (su índice en agua["o"]: las n primero, en su orden,
    y detrás las otras imágenes), "ion", "ion_idx" (lo mismo de los iones), "rmsd" del ajuste}"""
    from huella import matriz_celda
    from utils import leer_registro  # el frame, sin dejarlo mapeado en la memoria del proceso
    X = np.asarray(leer_registro(vars_trozo["coordinates"], k), dtype=float)
    celda = matriz_celda(leer_registro(vars_trozo["cell_lengths"], k), leer_registro(vars_trozo["cell_angles"], k)) \
        if "cell_lengths" in vars_trozo else None
    X = imagen.frame(X, celda, agua["ca_top"])
    centro = X[agua["ca_top"]].mean(axis=0)
    esfera = agua.get("esfera")
    if esfera is not None:
        radio = float(esfera[1]) + float(np.linalg.norm(np.asarray(ca_completa, float).mean(axis=0) - esfera[0]))
    elif len(agua["prot_top"]):
        radio = float(np.linalg.norm(X[agua["prot_top"]] - centro, axis=1).max()) + ALCANCE
    else:
        radio = 0.0
    R, t, rmsd = superponer(X[agua["ca_top"]], ca_completa)
    res = {"rmsd": rmsd}
    for clave in ("o", "ion"):
        pts, idx = imagenes_cerca(X[np.asarray(agua[clave], int)], celda, centro, radio)
        res[clave], res[clave + "_idx"] = pts @ R.T + t, idx
    return res
