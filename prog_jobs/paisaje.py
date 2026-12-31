# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
El mapa conformacional común de varias réplicas y estados (makep landscape): la regla, con numpy y scipy. La usan el
job (landscape_job.py) y las pruebas, no el portal.

1. ajuste_comun: todos los frames sobre una misma referencia, la estructura media (ajuste y media hasta que no cambia).
2. pca: la covarianza de los CA con un peso por frame (cada réplica pesa lo mismo) y la proyección de cada frame.
3. kmeans y elegir_k: unos clusters comunes sobre las primeras PC, con el número que da la mejor silueta.
4. poblaciones, cambio y convergencia: la población de cada cluster en cada réplica, la de cada estado con su
   intervalo entre réplicas (las unidades independientes son las réplicas, no los frames), si dos estados pueblan
   distinto un cluster o la diferencia cabe en lo que varían las réplicas, y si las réplicas de un estado exploran lo
   mismo.
5. robustez: cuánto cambian los clusters y las poblaciones con la semilla, el número de PC y el de clusters.

Los números de abajo los decidió el usuario y no vienen de un artículo: no se cambian solos.
"""

import math

import numpy as np

from utils import t_975, intervalo_welch

FRAMES_REPLICA = 2000      # frames por réplica como mucho: uno de cada N de su parte equilibrada
MIN_FRAMES = 50            # con menos frames en una réplica, se avisa: su población es de muy pocos puntos
MIN_CA = 10                # CA comunes como poco (como ca_pdb.MIN_CA)
COLA_FACTOR = 3.0          # una cola: los residuos seguidos del extremo de una cadena con un RMSF de más de
COLA_MINIMO = 2.0          # COLA_FACTOR veces la mediana y de más de COLA_MINIMO Å
COLA_MAXIMO = 0.15         # como mucho esta parte de la cadena por cada extremo
VARIANZA_PC = 0.05         # las PC del clustering: las que llevan cada una esta parte de la varianza o más,
PC_MINIMO, PC_MAXIMO = 2, 10   # entre estas dos
K_MINIMO, K_MAXIMO = 2, 8  # los números de clusters que se prueban
SEMILLA = 2016             # la del k-means (fija: el mismo resultado cada vez)
INICIOS = 10               # arranques del k-means (k-means++): se queda el de menor inercia
SILUETA_FRAMES = 3000      # puntos como mucho para la silueta (uno de cada N)
SILUETA_DEBIL = 0.5        # por debajo, los clusters pueden partir un continuo: una sola nube gaussiana partida por
#                            k-means da de 0,14 a 0,52 (medido), y Kaufman y Rousseeuw la llaman débil hasta 0,5
DELTA_POBLACION = 0.10     # una diferencia de población entre estados menor que esta no se da por un cambio
POBLACION_VISITA = 0.05    # una réplica visita un cluster si pasa en él esta parte de sus frames o más
POBLACION_AUSENTE = 0.01   # y no lo visita con menos de esta
SOLAPE_CONVERGE = 0.7      # las réplicas de un estado exploran lo mismo si el solape de sus poblaciones es este o más
SOLAPE_DENSIDAD = 0.5      # y el de sus densidades en el plano PC1-PC2, este o más
REJILLA = 25               # celdas por eje de la densidad en el plano PC1-PC2
SUAVIZADO = 1.0            # celdas del suavizado gaussiano de esa densidad
ARI_FRAGIL = 0.7           # un índice de Rand ajustado menor que este con otra semilla u otras PC: clusters frágiles
DELTA_FRAGIL = 0.10        # o una población de un estado que cambia más que esto
SEMILLAS_ROBUSTEZ = 5      # otras semillas con las que se repite el k-means


# ---------------------------------------------------------------------------------------------------------------
# El ajuste de todos los frames a una misma referencia

def pesos_replicas(frames):
    """El peso de cada frame para que cada réplica pese lo mismo: 1 / (réplicas x frames de la suya). frames: los
    de cada réplica, en el orden en que van sus frames. Suman 1"""
    return np.concatenate([np.full(n, 1.0 / (len(frames) * n)) for n in frames])


def superponer(X, ref, trozo=2000):
    """Cada frame de X (F, N, 3) superpuesto sobre ref (N, 3) por mínimos cuadrados (Kabsch), en el mismo array y en
    trozos (la memoria no se dobla). ref, centrada. -> el RMSD de cada frame a la referencia"""
    ref = np.asarray(ref, dtype=np.float64)
    ref = ref - ref.mean(axis=0)
    rmsd = np.empty(len(X))
    for a in range(0, len(X), trozo):
        Y = np.asarray(X[a:a + trozo], dtype=np.float64)
        Y = Y - Y.mean(axis=1, keepdims=True)
        U, _, Vt = np.linalg.svd(np.einsum("fni,nj->fij", Y, ref))
        d = np.sign(np.linalg.det(U @ Vt))
        d[d == 0] = 1.0
        U[:, :, 2] *= d[:, None]
        Y = Y @ (U @ Vt)
        rmsd[a:a + trozo] = np.sqrt(((Y - ref) ** 2).sum(axis=2).mean(axis=1))
        X[a:a + trozo] = Y
    return rmsd


def media_pesada(X, w, trozo=2000):
    """La media de los frames de X (F, ...) con los pesos w (suman 1), en float64 y por trozos"""
    media = np.zeros(X.shape[1:], dtype=np.float64)
    for a in range(0, len(X), trozo):
        media += np.tensordot(w[a:a + trozo], np.asarray(X[a:a + trozo], dtype=np.float64), axes=1)
    return media


def ajuste_comun(X, w, iteraciones=20, tolerancia=1e-3):
    """Todos los frames de X (F, N, 3, se modifica) sobre una misma referencia: la estructura media con los pesos w.
    Se parte del primer frame, se ajustan todos, se hace la media y se repite sobre ella hasta que la media cambia
    menos de tolerancia (Å de RMSD). No depende de qué réplica va primero más que en la orientación final.
    -> (la referencia (N, 3), el RMSD de cada frame a ella, las vueltas)"""
    ref = np.asarray(X[0], dtype=np.float64)
    ref = ref - ref.mean(axis=0)
    rmsd, vueltas = None, 0
    for vueltas in range(1, iteraciones + 1):
        rmsd = superponer(X, ref)
        nueva = media_pesada(X, w)
        nueva -= nueva.mean(axis=0)
        cambio = math.sqrt(((nueva - ref) ** 2).sum(axis=1).mean())
        ref = nueva
        if cambio < tolerancia:
            break
    rmsd = superponer(X, ref)
    return ref, rmsd, vueltas


def rmsf(X, w, media=None):
    """El RMSF de cada átomo (N) de los frames ya superpuestos, con los pesos w"""
    media = media_pesada(X, w) if media is None else media
    total = np.zeros(X.shape[1])
    for a in range(0, len(X), 2000):
        d = np.asarray(X[a:a + 2000], dtype=np.float64) - media
        total += np.tensordot(w[a:a + 2000], (d ** 2).sum(axis=2), axes=1)
    return np.sqrt(total)


def colas(fluctuacion, cadenas, factor=COLA_FACTOR, minimo=COLA_MINIMO, maximo=COLA_MAXIMO):
    """Los átomos de las colas flexibles: en cada extremo de cada cadena, los residuos seguidos con un RMSF mayor que
    factor x la mediana de todos y que minimo (Å), sin pasar de la parte maximo de la cadena por extremo.
    cadenas: los índices de los átomos de cada cadena, en orden. -> los índices, ordenados"""
    fluctuacion = np.asarray(fluctuacion)
    corte = max(factor * float(np.median(fluctuacion)), minimo)
    fuera = []
    for indices in cadenas:
        tope = int(len(indices) * maximo)
        for orden in (list(indices), list(indices)[::-1]):
            for k, i in enumerate(orden):
                if k >= tope or fluctuacion[i] <= corte:
                    break
                fuera.append(i)
    return sorted(set(fuera))


# ---------------------------------------------------------------------------------------------------------------
# El PCA con un peso por frame

def pca(X, w, componentes=PC_MAXIMO, trozo=2000):
    """El PCA de los frames superpuestos X (F, N, 3) con los pesos w: la covarianza pesada de las 3N coordenadas
    (cada réplica pesa lo mismo, pesos_replicas), sus mayores valores propios y la proyección de cada frame.
    -> {"media" (3N), "valores" (los `componentes` mayores, Å2), "total" (la traza), "vectores" (3N, componentes),
    "proyeccion" (F, componentes)}. El signo de cada vector: su mayor componente, positiva (el mismo cada vez)"""
    from scipy.linalg import eigh
    F, n = len(X), X.shape[1] * 3
    media = media_pesada(X, w).reshape(n)
    C = np.zeros((n, n))
    for a in range(0, F, trozo):
        D = np.asarray(X[a:a + trozo], dtype=np.float64).reshape(-1, n) - media
        C += (D * w[a:a + trozo, None]).T @ D
    m = min(componentes, n)
    try:
        valores, vectores = eigh(C, subset_by_index=[n - m, n - 1])
    except TypeError:   # un scipy de antes de la 1.5
        valores, vectores = eigh(C, eigvals=(n - m, n - 1))
    valores, vectores = valores[::-1], vectores[:, ::-1]
    for k in range(m):
        if vectores[np.argmax(np.abs(vectores[:, k])), k] < 0:
            vectores[:, k] = -vectores[:, k]
    P = np.empty((F, m), dtype=np.float32)
    for a in range(0, F, trozo):
        P[a:a + trozo] = (np.asarray(X[a:a + trozo], dtype=np.float64).reshape(-1, n) - media) @ vectores
    return {"media": media, "valores": np.maximum(valores, 0.0), "total": float(np.trace(C)), "vectores": vectores,
            "proyeccion": P}


def numero_pc(valores, total, varianza=VARIANZA_PC, minimo=PC_MINIMO, maximo=PC_MAXIMO):
    """Cuántas PC para el clustering: las primeras que llevan cada una esa parte de la varianza o más, entre minimo y
    maximo. Las de después son sobre todo ruido de cada átomo, y con ellas los clusters se emborronan"""
    if total <= 0:
        return min(minimo, len(valores))
    n = 0
    while n < len(valores) and valores[n] / total >= varianza:
        n += 1
    return max(min(minimo, len(valores)), min(n, maximo, len(valores)))


# ---------------------------------------------------------------------------------------------------------------
# Los clusters: k-means con pesos

def _distancias2(P, centros):
    """La distancia al cuadrado de cada punto (F, d) a cada centro (k, d): (F, k)"""
    return np.maximum((P ** 2).sum(axis=1)[:, None] + (centros ** 2).sum(axis=1)[None, :] - 2.0 * (P @ centros.T),
                      0.0)


def kmeans(P, w, k, semilla=SEMILLA, inicios=INICIOS, vueltas=300):
    """k-means de los puntos P (F, d) con los pesos w: `inicios` arranques con k-means++ y el algoritmo de Lloyd, y
    se queda el de menor inercia (la suma pesada de las distancias al cuadrado a su centro). Con la misma semilla da
    lo mismo. -> (centros (k, d), el cluster de cada punto, inercia)"""
    P = np.asarray(P, dtype=np.float64)
    w = np.asarray(w, dtype=np.float64)
    azar = np.random.RandomState(semilla)
    mejor = None
    for _ in range(inicios):
        # k-means++: cada centro nuevo, un punto con probabilidad proporcional a su peso por la distancia al cuadrado
        centros = [P[azar.choice(len(P), p=w / w.sum())]]
        for _ in range(1, k):
            d2 = _distancias2(P, np.array(centros)).min(axis=1) * w
            total = d2.sum()
            centros.append(P[azar.choice(len(P), p=d2 / total)] if total > 0 else P[azar.randint(len(P))])
        centros = np.array(centros)
        etiquetas = None
        for _ in range(vueltas):
            nuevas = _distancias2(P, centros).argmin(axis=1)
            if etiquetas is not None and (nuevas == etiquetas).all():
                break
            etiquetas = nuevas
            for c in range(k):
                suyos = etiquetas == c
                if suyos.any():
                    centros[c] = (P[suyos] * w[suyos, None]).sum(axis=0) / w[suyos].sum()
        d2 = _distancias2(P, centros)
        etiquetas = d2.argmin(axis=1)
        inercia = float((d2[np.arange(len(P)), etiquetas] * w).sum())
        if mejor is None or inercia < mejor[2] - 1e-12:
            mejor = (centros.copy(), etiquetas, inercia)
    return mejor


def ordenar_clusters(centros, etiquetas, w):
    """Los clusters del más poblado (con los pesos) al menos: (centros, etiquetas) renumerados"""
    k = len(centros)
    peso = np.bincount(etiquetas, weights=w, minlength=k)
    orden = np.argsort(-peso, kind="stable")
    nuevo = np.empty(k, dtype=int)
    nuevo[orden] = np.arange(k)
    return centros[orden], nuevo[etiquetas]


def silueta(P, etiquetas, w, maximo=SILUETA_FRAMES):
    """La silueta media (con pesos) del reparto: para cada punto, (b - a) / max(a, b), con a su distancia media a
    los de su cluster y b la del cluster ajeno más cercano. De -1 a 1: cerca de 0, los clusters parten un continuo.
    Con más de `maximo` puntos, uno de cada N (los mismos cada vez). nan con un solo cluster con puntos"""
    paso = max(1, int(math.ceil(len(P) / float(maximo))))
    P, etiquetas, w = np.asarray(P[::paso], dtype=np.float64), np.asarray(etiquetas[::paso]), np.asarray(w[::paso])
    presentes = np.unique(etiquetas)
    if len(presentes) < 2:
        return float("nan")
    cuadrados = (P ** 2).sum(axis=1)
    D = np.sqrt(np.maximum(cuadrados[:, None] + cuadrados[None, :] - 2.0 * (P @ P.T), 0.0))
    medias = np.empty((len(P), len(presentes)))
    a = np.zeros(len(P))
    solos = np.zeros(len(P), dtype=bool)
    for j, c in enumerate(presentes):
        suyos = etiquetas == c
        total = w[suyos].sum()
        suma = D[:, suyos] @ w[suyos]
        medias[:, j] = suma / total
        resto = total - w[suyos]     # sin el propio punto
        solos[suyos] = resto <= 0
        a[suyos] = np.where(resto > 0, suma[suyos] / np.where(resto > 0, resto, 1.0), 0.0)
        medias[suyos, j] = np.inf
    b = medias.min(axis=1)
    s = np.where(solos, 0.0, (b - a) / np.maximum(np.maximum(a, b), 1e-12))
    return float((s * w).sum() / w.sum())


def elegir_k(P, w, minimo=K_MINIMO, maximo=K_MAXIMO, semilla=SEMILLA):
    """El número de clusters con la mayor silueta entre minimo y maximo (con empate, el menor).
    -> (k, {k: silueta}, {k: (centros, etiquetas)})"""
    siluetas, repartos = {}, {}
    for k in range(minimo, min(maximo, len(P) - 1) + 1):
        centros, etiquetas, _ = kmeans(P, w, k, semilla)
        centros, etiquetas = ordenar_clusters(centros, etiquetas, w)
        s = silueta(P, etiquetas, w)
        siluetas[k] = -1.0 if math.isnan(s) else s
        repartos[k] = (centros, etiquetas)
    k = max(sorted(siluetas), key=lambda x: round(siluetas[x], 6))
    return k, siluetas, repartos


def rand_ajustado(a, b, w=None):
    """El índice de Rand ajustado de dos repartos de los mismos puntos: 1 si son el mismo, cerca de 0 si se parecen
    como dos al azar. w: el peso de cada punto (cada réplica pesa lo mismo): la tabla de contingencia con los
    pesos, llevada a los mismos puntos en total (con todos iguales, la de siempre). Antes contaba frames, y en una
    réplica con menos frames (la parte equilibrada corta) lo decidían las largas"""
    a, b = np.asarray(a), np.asarray(b)
    _, ia = np.unique(a, return_inverse=True)
    _, ib = np.unique(b, return_inverse=True)
    tabla = np.zeros((ia.max() + 1, ib.max() + 1))
    np.add.at(tabla, (ia, ib), 1 if w is None else np.asarray(w, dtype=float))
    if w is not None and tabla.sum() > 0:
        tabla *= len(a) / tabla.sum()

    def pares(x):
        return (x * (x - 1) / 2.0).sum()
    juntos, filas, columnas, total = pares(tabla), pares(tabla.sum(axis=1)), pares(tabla.sum(axis=0)), pares(
        np.array([float(len(a))]))
    esperado = filas * columnas / total if total else 0.0
    maximo = (filas + columnas) / 2.0
    return 1.0 if maximo == esperado else float((juntos - esperado) / (maximo - esperado))


def representantes(P, etiquetas, centros):
    """El frame más cercano al centro de cada cluster (su índice en P, o None si el cluster no tiene frames)"""
    reps = []
    for c, centro in enumerate(centros):
        suyos = np.flatnonzero(etiquetas == c)
        reps.append(int(suyos[((P[suyos] - centro) ** 2).sum(axis=1).argmin()]) if len(suyos) else None)
    return reps


# ---------------------------------------------------------------------------------------------------------------
# Las poblaciones, el cambio entre estados y la convergencia entre réplicas

def poblaciones(etiquetas, limites, k):
    """La parte de los frames de cada réplica en cada cluster: (réplicas, k). limites: [(primero, último + 1)] de
    los frames de cada réplica en etiquetas"""
    return np.array([np.bincount(etiquetas[a:b], minlength=k) / float(b - a) for a, b in limites])


def estadistica(valores):
    """(media, desviación entre réplicas, semiancho del intervalo del 95 % de la media con la t de Student) de la
    población de un cluster en las réplicas de un estado. Con una réplica, (valor, None, None): no hay intervalo"""
    valores = [float(v) for v in valores]
    n = len(valores)
    media = sum(valores) / n
    if n < 2:
        return media, None, None
    sd = math.sqrt(sum((v - media) ** 2 for v in valores) / (n - 1))
    return media, sd, t_975(n - 1) * sd / math.sqrt(n)


def cambio(ref, grupo, delta=DELTA_POBLACION):
    """La diferencia de la población de un cluster entre un estado y el de referencia (las poblaciones de sus
    réplicas): (diferencia de las medias, semiancho de su intervalo del 95 % con la t de Welch o None, veredicto).
    "above the noise": con dos réplicas o más en los dos, la diferencia pasa de su intervalo (lo que varían las
    réplicas entre sí) y de delta. "within the noise": con dos o más en los dos, no pasa. "no estimate": con una
    réplica en alguno no se sabe cuánto varían."""
    ref, grupo = [float(v) for v in ref], [float(v) for v in grupo]
    m_ref, m_grupo = sum(ref) / len(ref), sum(grupo) / len(grupo)
    d = m_grupo - m_ref
    if min(len(ref), len(grupo)) < 2:
        return d, None, "no estimate"

    def varianza(v, m):
        return sum((x - m) ** 2 for x in v) / (len(v) - 1)
    ic = intervalo_welch((m_ref, varianza(ref, m_ref), len(ref)), (m_grupo, varianza(grupo, m_grupo), len(grupo)))
    return d, ic, "above the noise" if abs(d) > ic and abs(d) >= delta - 1e-12 else "within the noise"


def solape(p, q):
    """El solape de dos repartos (suman 1 cada uno): la suma de los mínimos. 1 si son iguales, 0 si no comparten
    nada (1 menos la distancia de variación total)"""
    return float(np.minimum(np.asarray(p, dtype=float), np.asarray(q, dtype=float)).sum())


def bordes_plano(P, margen=0.05):
    """Los límites del plano PC1-PC2 para todos: ((x mínimo, x máximo), (y mínimo, y máximo)) con un margen"""
    res = []
    for eje in (0, 1):
        a, b = float(P[:, eje].min()), float(P[:, eje].max())
        m = (b - a) * margen or 1.0
        res.append((a - m, b + m))
    return tuple(res)


def densidad(P, bordes, w=None, rejilla=REJILLA, suavizado=SUAVIZADO):
    """La densidad de los puntos en el plano PC1-PC2 (rejilla x rejilla, suma 1), suavizada con una gaussiana de
    `suavizado` celdas: sin suavizar, el solape de dos muestras de lo mismo baja solo por el ruido del muestreo"""
    from scipy.ndimage import gaussian_filter
    H, _, _ = np.histogram2d(P[:, 0], P[:, 1], bins=rejilla, range=bordes, weights=w)
    if suavizado:
        H = gaussian_filter(H, suavizado, mode="constant")
    total = H.sum()
    return H / total if total > 0 else H


def convergencia(pobl, densidades, nombres, visita=POBLACION_VISITA, ausente=POBLACION_AUSENTE,
                 converge=SOLAPE_CONVERGE, converge_densidad=SOLAPE_DENSIDAD):
    """Si las réplicas de un estado exploran lo mismo. pobl: (réplicas, k) sus poblaciones. densidades: la de cada
    una en el plano PC1-PC2. -> {"replicas", "solape_poblaciones" y "solape_densidad": {"minimo", "media", "pares":
    [(a, b, solape)]} o None con una réplica, "solo_en": [{"cluster", "replica", "poblacion"}] (un cluster que visita
    una réplica y ninguna de las otras), "falta_en": [{"cluster", "replica", "poblacion", "otras"}] (uno que visitan
    todas las otras y ella no), "converge": True / False, o None con una réplica}.
    Convergen si los dos solapes mínimos llegan a su umbral y ningún cluster es de una sola réplica ni le falta a
    una. El de la densidad no depende de los clusters: con pocos clusters, dos réplicas en zonas distintas de uno
    mismo tendrían las mismas poblaciones"""
    pobl = np.asarray(pobl, dtype=float)
    n = len(pobl)
    res = {"replicas": n, "solape_poblaciones": None, "solape_densidad": None, "solo_en": [], "falta_en": [],
           "converge": None}
    if n < 2:
        return res
    for clave, cosas in (("solape_poblaciones", pobl), ("solape_densidad", densidades)):
        pares = [(nombres[i], nombres[j], round(solape(cosas[i], cosas[j]), 4))
                 for i in range(n) for j in range(i + 1, n)]
        valores = [v for _, _, v in pares]
        res[clave] = {"minimo": min(valores), "media": round(sum(valores) / len(valores), 4), "pares": pares}
    for c in range(pobl.shape[1]):
        for i in range(n):
            otras = np.delete(pobl[:, c], i)
            if pobl[i, c] >= visita and (otras < ausente).all():
                res["solo_en"].append({"cluster": c + 1, "replica": nombres[i], "poblacion": round(pobl[i, c], 4)})
            elif pobl[i, c] < ausente and (otras >= visita).all():
                res["falta_en"].append({"cluster": c + 1, "replica": nombres[i], "poblacion": round(pobl[i, c], 4),
                                        "otras": round(float(otras.mean()), 4)})
    res["converge"] = bool(res["solape_poblaciones"]["minimo"] >= converge
                           and res["solape_densidad"]["minimo"] >= converge_densidad
                           and not res["solo_en"] and not res["falta_en"])
    return res


# ---------------------------------------------------------------------------------------------------------------
# La robustez: otra semilla, otras PC, otro número de clusters

def emparejar_clusters(etiquetas, otras, k, w=None):
    """Qué cluster de `otras` es cada uno de `etiquetas` (los dos con k clusters): el emparejamiento que más frames
    deja juntos (asignación óptima sobre la tabla de contingencia, con el peso de cada frame si se da: cada réplica
    pesa lo mismo). -> {cluster de etiquetas: cluster de otras}"""
    from scipy.optimize import linear_sum_assignment
    tabla = np.zeros((k, k))
    np.add.at(tabla, (etiquetas, otras), 1 if w is None else np.asarray(w, dtype=float))
    filas, columnas = linear_sum_assignment(-tabla)
    return dict(zip(filas.tolist(), columnas.tolist()))


def robustez(proyeccion, w, limites, grupos, n_pc, k, etiquetas, valores, total, semilla=SEMILLA,
             siluetas=None):
    """Cuánto cambia el reparto de referencia (`etiquetas`: n_pc componentes, k clusters, esa semilla) con:
    - otras semillas del k-means (SEMILLAS_ROBUSTEZ): el índice de Rand ajustado con el de referencia;
    - una PC menos y una más (y dos más): el índice y cuánto cambia la población media de cada estado (con los
      clusters emparejados);
    - un cluster menos y uno más: el índice (las poblaciones no se comparan: no son los mismos clusters).
    grupos: los índices de las réplicas de cada estado. -> {"semillas": [...], "pcs": [...], "k": [...], "fragil":
    bool, "motivos": [texto]}"""
    referencia = poblaciones(etiquetas, limites, k)

    def delta_poblacion(otras):
        par = emparejar_clusters(etiquetas, otras, k, w)
        p = poblaciones(otras, limites, k)[:, [par[c] for c in range(k)]]
        return max(float(np.abs(p[indices].mean(axis=0) - referencia[indices].mean(axis=0)).max())
                   for indices in grupos)
    res = {"semillas": [], "pcs": [], "k": [], "fragil": False, "motivos": []}
    P = proyeccion[:, :n_pc]
    for i in range(1, SEMILLAS_ROBUSTEZ + 1):
        _, otras, _ = kmeans(P, w, k, semilla + i)
        res["semillas"].append({"semilla": semilla + i, "ari": round(rand_ajustado(etiquetas, otras, w), 4),
                                "delta_poblacion": round(delta_poblacion(otras), 4)})
    for n in sorted({n_pc - 1, n_pc + 1, n_pc + 2}):
        if n < 1 or n > proyeccion.shape[1] or n == n_pc:
            continue
        _, otras, _ = kmeans(proyeccion[:, :n], w, k, semilla)
        res["pcs"].append({"n_pc": n, "varianza": round(float(valores[:n].sum() / total), 4) if total else None,
                           "ari": round(rand_ajustado(etiquetas, otras, w), 4),
                           "delta_poblacion": round(delta_poblacion(otras), 4)})
    for otro in (k - 1, k + 1):
        if otro < 2 or otro >= len(P):
            continue
        _, otras, _ = kmeans(P, w, otro, semilla)
        res["k"].append({"k": otro, "ari": round(rand_ajustado(etiquetas, otras, w), 4),
                         "silueta": round(siluetas[otro], 4) if siluetas and otro in siluetas else None})
    for clave, que in (("semillas", "another seed of the k-means"), ("pcs", "one or two more or fewer components")):
        if res[clave]:
            ari = min(x["ari"] for x in res[clave])
            delta = max(x["delta_poblacion"] for x in res[clave])
            if ari < ARI_FRAGIL or delta > DELTA_FRAGIL:
                res["motivos"].append(f"with {que} the clusters change (adjusted Rand index down to {ari:.2f}, "
                                      f"populations of a state by up to {100 * delta:.0f} points)")
    res["fragil"] = bool(res["motivos"])
    return res
