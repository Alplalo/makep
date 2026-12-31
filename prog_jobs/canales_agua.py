# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
La fase 3 del agua de la proteína (`makep submit-hydration`): el interior, los canales y las cavidades con agua,
la red de saltos del agua entre sitios y las visitas a los canales. Solo numpy y scipy; la
geometría del interior, la del motor de bolsillos (motor_bolsillos.mascaras_frame), la misma en las dos cosas.

1. El interior (interior_trozo): en hasta unos cientos de frames de la completa, las máscaras del motor de bolsillos
   con la proteína, los ligandos y los lípidos como pared: lo que alcanza su sonda de 1,4 Å y no la de 3 Å desde fuera
   (su bolsillo) y lo que alcanza la de 3 Å (el disolvente). Interior, bolsillo en >= FRECUENCIA_INTERIOR de los
   frames (la del mapa del motor, su --frequency); fuera, disolvente en esa parte. Y el agua enterrada
   (agua_enterrada): el espacio con agua que la sonda de 3 Å no alcanza, aunque no quepa la de 1,4 Å
2. El espacio con agua (espacio_con_agua): la densidad media en la esfera de 1 Å de un sitio, >= G_ESPACIO
3. Las cavidades y los canales (canales): cada región conexa (por cara) del interior; con agua si guarda de media
   >= MIN_AGUAS_CANAL aguas (la densidad integrada en ella). Abierta si su espacio con agua sigue unido al de fuera;
   su cuello, la densidad más alta a la que lo está (por niveles, NIVELES_CUELLO): una cerrada con el cuello bajo es
   una cavidad aislada. Las que no guardan agua, secas (una cavidad hidrófoba vacía también cuenta)
4. La red (Red): la misma agua en el sitio A en un frame y en el B en el siguiente (A -> B), y desde y hacia el agua de
   alrededor (bulk: en ningún sitio). Por bloques de la matriz de ocupantes, como la residencia
5. Las visitas (Visitas): cada vez que un agua entra en un canal, cuánto se queda y por la zona de qué sitio entra y
   sale (AQUA-DUCT, con los sitios como bocas). Solo las que se ven con el Δt de la dinámica. Por bloques de eventos
"""

import numpy as np
from scipy import ndimage
from scipy.spatial import cKDTree

FRECUENCIA_INTERIOR = 0.5    # un vóxel es interior si es bolsillo para el motor en esta parte de los frames (la de su
                             # mapa, --frequency 50 %: la misma definición en las dos cosas)
G_ESPACIO = 1.0              # el espacio con agua: la densidad media en la esfera de 1 Å >= esto
MIN_AGUAS_CANAL = 0.5        # una cavidad o un canal tiene agua si guarda de media al menos esto (una de un
                             # agua ocupada la mitad del tiempo). Antes, 30 Å³ de espacio con agua: el volumen de un
                             # agua y no lo que ocupa su oxígeno (5-10 Å³), y no se veía ninguna cavidad de BPTI
MIN_VOL_SECA = 10.0          # Å³: las cavidades secas que se dicen (el mínimo de una región del motor en un frame)
NIVELES_CUELLO = (1.0, 0.8, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1, 0.05)   # densidades a las que se mira si un canal sigue
                             # unido al agua de fuera: la más alta a la que lo está es su cuello
JUNTAR = 1000000             # claves de la red pendientes de juntar, como mucho (más las ya juntas)


def interior_trozo(tarea):
    """Una parte de los frames muestreados (para un ProcessPoolExecutor): tarea = (completa (NetCDF), frames desde 0,
    índices de los átomos de la pared, sus radios, origen, paso, forma) -> (veces interior, veces fuera, frames), por
    vóxel: el bolsillo y el disolvente del motor de bolsillos en cada frame (mascaras_frame, con sus valores)"""
    import motor_bolsillos as mb
    from utils import leer_registro, netcdf_variables
    ruta, frames, idx, radios, origen, paso, forma = tarea
    coords = netcdf_variables(ruta)["coordinates"]
    idx = np.asarray(idx, int)
    tramo = (int(idx.min()), int(idx.max()) + 1) if len(idx) else None  # solo los átomos que se miran
    rel = idx - tramo[0] if tramo else idx
    dentro = np.zeros(forma, np.uint16)
    fuera = np.zeros(forma, np.uint16)
    for g in frames:
        xyz = np.asarray(leer_registro(coords, g, tramo), float)[rel]
        _, bolsillo, disolvente = mb.mascaras_frame(xyz, radios, origen, paso, forma)
        dentro += bolsillo
        fuera += disolvente
    return dentro, fuera, len(frames)


def espacio_con_agua(g3, paso, radio=None, umbral=G_ESPACIO):
    """La densidad media en la esfera de un sitio (1 Å) alrededor de cada vóxel y el espacio con agua (>= umbral) ->
    (g suavizada, máscara)"""
    from hidratacion import RADIO_SITIO, bola
    b = bola(RADIO_SITIO if radio is None else radio, paso)
    nucleo = np.zeros(tuple(2 * np.abs(b).max(axis=0) + 1))
    nucleo[tuple((b + np.abs(b).max(axis=0)).T)] = 1.0
    gs = ndimage.convolve(np.asarray(g3, np.float32), (nucleo / nucleo.sum()).astype(np.float32), mode="constant")
    return gs, gs >= umbral


def agua_enterrada(gs, fuera, paso, umbral=G_ESPACIO, recorte=None):
    """El espacio con agua (gs >= umbral) que la sonda grande del motor no alcanza desde fuera, a más de `recorte` Å de
    ese disolvente: un agua enterrada, unida a la proteína por puentes de H más cerca (2,7-2,8 Å) de lo que
    cabe la sonda de 1,4 Å con los radios de Bondi (1,4 + 1,52 Å). El motor no la ve como bolsillo (W122 de BPTI: en
    ningún frame; W112 y W113, en menos de la mitad), pero el agua dice que ahí hay sitio -> máscara"""
    import motor_bolsillos as mb
    recorte = mb.RECORTE if recorte is None else recorte
    fuera = np.asarray(fuera, bool)
    if not fuera.any():                      # todo dentro (una caja sin disolvente): nada que alejar
        return np.asarray(gs) >= umbral
    lejos = ndimage.distance_transform_edt(~fuera, sampling=paso) > recorte
    return (np.asarray(gs) >= umbral) & lejos


def canales(g, gs, interior, fuera, paso, rho, minimo=MIN_AGUAS_CANAL, umbral=G_ESPACIO, niveles=NIVELES_CUELLO,
            min_seca=MIN_VOL_SECA):
    """Las cavidades y los canales del interior: cada región conexa (por cara) del interior; con agua si guarda de
    media >= minimo aguas (la densidad integrada en sus vóxeles: la suma de g · rho · vóxel, g la densidad relativa a
    la de referencia rho). Su cuello: el nivel más alto de niveles al que su espacio con agua (gs >= nivel, gs la
    densidad media en la esfera de un sitio) sigue unido a algún vóxel de fuera con agua a ese nivel (None si a
    ninguno); abierta, si lo está a umbral. Las de menos agua, secas (las de >= min_seca Å³) -> (etiqueta de cada
    vóxel (0 fuera de una con agua; 1, 2... en el orden de la lista), [{"id", "voxeles", "volumen", "aguas",
    "abierto", "cuello", "g_media", "g_max", "centro" (índice del vóxel medio), "contiguas" (las que la tocan por
    una arista o un vértice, con más de una)}] de más a menos aguas, [{"volumen", "aguas", "centro"}] las secas, de
    mayor a menor)"""
    voxel = float(np.prod(paso))
    lab, n = ndimage.label(interior)
    if not n:
        return np.zeros(g.shape, np.int32), [], []
    planos_lab, g_plana = lab.ravel(), np.asarray(g, float).ravel()
    idx = np.flatnonzero(planos_lab)
    orden = idx[np.argsort(planos_lab[idx], kind="stable")]
    cortes = np.searchsorted(planos_lab[orden], np.arange(1, n + 2))
    vox = {k: orden[cortes[k - 1]:cortes[k]] for k in range(1, n + 1)}
    aguas = {k: float(g_plana[v].sum()) * rho * voxel for k, v in vox.items()}

    def centro(v):
        return [int(round(x)) for x in np.column_stack(np.unravel_index(v, g.shape)).mean(axis=0)]

    def aguas_seca(a):
        # las de una seca, con dos decimales sin llegar a minimo (0,4996 salía 0.5, lo de una con agua)
        return round(a, 2) if round(a, 2) < minimo else float(np.floor(a * 100) / 100)
    buenos = sorted((k for k in vox if aguas[k] >= minimo - 1e-9), key=lambda k: (-aguas[k], k))
    con_agua = set(buenos)
    secas = sorted(({"volumen": round(len(v) * voxel, 1), "aguas": aguas_seca(aguas[k]), "centro": centro(v)}
                    for k, v in vox.items() if k not in con_agua and len(v) * voxel >= min_seca - 1e-9),
                   key=lambda x: -x["volumen"])
    nueva = np.zeros(n + 1, np.int32)
    nueva[buenos] = np.arange(1, len(buenos) + 1)
    etiqueta = nueva[lab]
    cuello = {k: None for k in buenos}
    for t in sorted(set(niveles) | {umbral}, reverse=True):
        pendientes = [k for k in buenos if cuello[k] is None]
        if not pendientes:
            break
        L, _ = ndimage.label(gs >= t)
        semillas = np.unique(L[fuera & (gs >= t)])
        semillas = semillas[semillas > 0]
        planos_L = L.ravel()
        for k in pendientes:          # unida al agua de fuera: alguno de sus vóxeles con agua a t, con fuera
            if np.isin(planos_L[vox[k]], semillas).any():
                cuello[k] = float(t)
    lista = [{"id": n_k, "voxeles": int(len(vox[k])), "volumen": round(len(vox[k]) * voxel, 1),
              "aguas": round(aguas[k], 2), "abierto": cuello[k] is not None and cuello[k] >= umbral - 1e-9,
              "cuello": cuello[k], "g_media": round(float(g_plana[vox[k]].mean()), 2),
              "g_max": round(float(g_plana[vox[k]].max()), 2), "centro": centro(vox[k])}
             for n_k, k in enumerate(buenos, start=1)]
    # las que se tocan por una arista o un vértice de la rejilla (por cara no: son dos): pueden ser una. En BPTI, la de
    # W113 y la de W111-W112 (W112 y W113 a 2,64 Å en el cristal), a 0,71 Å, la diagonal de una cara
    if len(lista) > 1:
        grupo, _ = ndimage.label(etiqueta > 0, structure=np.ones((3, 3, 3), bool))
        de_grupo = {x["id"]: int(grupo.ravel()[vox[k][0]]) for x, k in zip(lista, buenos)}
        for x in lista:
            x["contiguas"] = [y for y in de_grupo if y != x["id"] and de_grupo[y] == de_grupo[x["id"]]]
    return etiqueta, lista, secas


def revestimiento(puntos, frames_xyz, radio):
    """Lo que rodea un canal: en cuántos frames está cada átomo a <= radio de alguno de sus vóxeles (puntos, sus
    centros en Å; frames_xyz, un iterable de coordenadas (átomos, 3)). Sin la matriz vóxeles x átomos de
    hidratacion.contactos, que con un canal grande no cabe -> (frames de cada átomo, frames)"""
    arbol = cKDTree(np.asarray(puntos, float))
    cuenta, n = None, 0
    for xyz in frames_xyz:
        d, _ = arbol.query(np.asarray(xyz, float), distance_upper_bound=radio + 1e-6)
        cerca = (d <= radio).astype(np.int32)
        cuenta = cerca if cuenta is None else cuenta + cerca
        n += 1
    return (cuenta if cuenta is not None else np.zeros(0, np.int32)), n


def _juntar(claves, cuentas):
    """Las cuentas de unas claves repetidas, juntas -> ([claves únicas], [sus cuentas])"""
    if len(claves) <= 1:
        return claves, cuentas
    u, inv = np.unique(np.concatenate(claves), return_inverse=True)
    return [u], [np.bincount(inv, weights=np.concatenate(cuentas)).astype(np.int64)]


class Red:
    """Los saltos del agua entre sitios: la misma agua en el sitio A en un frame y en el B en el siguiente (los dos
    frames con agua y seguidos), A -> B, y desde y hacia el agua de alrededor (bulk, el nodo n_sitios: en ningún
    sitio). Por bloques de la matriz de ocupantes (frames x sitios, el agua o -1), en su orden; lo que pasa de un bloque
    al siguiente, su última fila y su posición: por bloques da lo mismo que de una vez. Un agua en dos sitios a la vez
    (dos imágenes), en el primero"""

    def __init__(self, n_sitios):
        self.n = int(n_sitios)
        self.bulk = self.n
        self._fila = np.full(self.n, -1, np.int32)
        self._pos = -2
        self._claves, self._cuentas, self._pendientes, self._juntas = [], [], 0, 0

    def bloque(self, pos, M):
        pos, M = np.asarray(pos, np.int64), np.asarray(M, np.int32)
        if not len(pos):
            return
        previa = np.vstack([self._fila[None], M[:-1]])
        filas = np.flatnonzero(np.diff(np.concatenate([[self._pos], pos])) == 1)
        self._fila, self._pos = M[-1].copy(), int(pos[-1])
        if not len(filas):
            return
        A, B = previa[filas], M[filas]
        ra, sa = np.nonzero(A >= 0)
        rb, sb = np.nonzero(B >= 0)
        wa, wb = A[ra, sa].astype(np.int64), B[rb, sb].astype(np.int64)
        tope = int(max(wa.max(initial=0), wb.max(initial=0))) + 1
        ka, kb = ra.astype(np.int64) * tope + wa, rb.astype(np.int64) * tope + wb
        ub, ib = np.unique(kb, return_index=True)
        j = np.minimum(np.searchsorted(ub, ka), max(len(ub) - 1, 0))
        esta = (ub[j] == ka) if len(ub) else np.zeros(len(ka), bool)
        destino = np.where(esta, sb[ib[j]] if len(ub) else self.bulk, self.bulk)
        mueve = destino != sa
        ua = np.unique(ka)
        jb = np.minimum(np.searchsorted(ua, kb), max(len(ua) - 1, 0))
        vino = (ua[jb] == kb) if len(ua) else np.zeros(len(kb), bool)
        de = np.concatenate([sa[mueve], np.full(int((~vino).sum()), self.bulk)]).astype(np.int64)
        a = np.concatenate([destino[mueve], sb[~vino]]).astype(np.int64)
        if not len(de):
            return
        u, c = np.unique(de * (self.n + 1) + a, return_counts=True)
        self._claves.append(u)
        self._cuentas.append(c)
        self._pendientes += len(u)
        if self._pendientes > 2 * self._juntas + JUNTAR:
            self._claves, self._cuentas = _juntar(self._claves, self._cuentas)
            self._pendientes = self._juntas = len(self._claves[0])

    def resultado(self):
        """-> {(de, a): saltos}, con n_sitios el agua de alrededor"""
        claves, cuentas = _juntar(self._claves, self._cuentas)
        if not claves:
            return {}
        return {(int(k // (self.n + 1)), int(k % (self.n + 1))): int(c) for k, c in zip(claves[0], cuentas[0])}


class Visitas:
    """Las visitas del agua a los canales: cada tramo de frames seguidos (con agua) en que la misma agua está en un
    vóxel del mismo canal. Por bloques de eventos (las posiciones de sus frames, v, w, n: hidratacion.bloques_eventos),
    en su orden; lo que pasa de un bloque al siguiente, las visitas abiertas en su último frame. canal_de: el canal de
    cada vóxel de la región (-1, ninguno); zona: el sitio de su zona (hidratacion.zonas; -1, ninguno). Una visita
    cortada empieza en el primer frame o tras un frame sin agua, o acaba en el último o antes de uno sin agua: su
    duración es una cota"""

    def __init__(self, canal_de, zona):
        self.canal_de = np.asarray(canal_de, np.int32)
        self.zona = np.asarray(zona, np.int32)
        self._abiertas = {}          # (canal, agua) -> [inicio, fin, zona de entrada, de salida, cortada al entrar]
        self._cerradas = []          # [canal, agua, inicio, fin, zona de entrada, zona de salida, cortada]
        self._ultima = None          # la posición del último frame del bloque anterior

    def bloque(self, pos, v, w, n):
        pos, n = np.asarray(pos, np.int64), np.asarray(n, np.int64)
        if not len(pos):
            return
        v = np.asarray(v)
        en_canal = self.canal_de[v] >= 0 if len(v) else np.zeros(0, bool)
        fila = np.repeat(np.arange(len(n)), n)[en_canal]
        v = v[en_canal]
        f, c = pos[fila], self.canal_de[v].astype(np.int64)
        a, z = np.asarray(w, np.int64)[en_canal], self.zona[v]
        orden = np.lexsort((f, a, c))
        f, c, a, z = f[orden], c[orden], a[orden], z[orden]
        if len(f) > 1:                                    # una por (canal, agua, frame)
            otra = np.ones(len(f), bool)
            otra[1:] = (c[1:] != c[:-1]) | (a[1:] != a[:-1]) | (f[1:] != f[:-1])
            f, c, a, z = f[otra], c[otra], a[otra], z[otra]
        nuevo = np.ones(len(f), bool)
        if len(f) > 1:
            nuevo[1:] = (c[1:] != c[:-1]) | (a[1:] != a[:-1]) | (f[1:] != f[:-1] + 1)
        ini = np.flatnonzero(nuevo)
        fin = np.append(ini[1:] - 1, len(f) - 1) if len(ini) else ini
        validos = set(pos.tolist())
        primero, ultimo = int(pos[0]), int(pos[-1])
        sigue = self._ultima is not None and primero == self._ultima + 1
        abiertas, siguen = {}, set()
        for i, j in zip(ini, fin):
            clave = (int(c[i]), int(a[i]))
            s, e = int(f[i]), int(f[j])
            antes = self._abiertas.get(clave)
            if antes is not None and s == primero and sigue:
                inicio, entrada, cortada = antes[0], antes[2], antes[4]
                siguen.add(clave)
            else:
                inicio, entrada = s, int(z[i])
                cortada = not ((s - 1) in validos or (s == primero and sigue))
            if e == ultimo:
                abiertas[clave] = [inicio, e, entrada, int(z[j]), cortada]
            else:
                self._cerradas.append([clave[0], clave[1], inicio, e, entrada, int(z[j]),
                                       int(cortada or (e + 1) not in validos)])
        for clave, x in self._abiertas.items():   # las de antes que no siguen en el primer frame de este
            if clave not in siguen:
                self._cerradas.append([clave[0], clave[1], x[0], x[1], x[2], x[3], int(x[4] or not sigue)])
        self._abiertas = abiertas
        self._ultima = ultimo

    def resultado(self):
        """Las visitas, con las abiertas cerradas (cortadas: acaba la dinámica) -> array (visitas, 7): canal, agua,
        inicio, fin (posiciones), zona de entrada, zona de salida, cortada"""
        filas = self._cerradas + [[k[0], k[1], x[0], x[1], x[2], x[3], 1] for k, x in self._abiertas.items()]
        return np.array(filas, np.int64).reshape(-1, 7)


def resumen_visitas(visitas, n_canales, dt_ps, duracion_ps, maximo=3):
    """Lo de cada canal (de 1 a n_canales) de sus visitas (Visitas.resultado): cuántas, las completas (no cortadas),
    las aguas distintas, la mediana y la más larga de las completas (ps), las visitas por ns (cada una, una entrada:
    la de una cortada al empezar, antes del tramo) y por la zona de qué sitios entran y salen, las `maximo` más
    frecuentes (-1: ninguno) -> [dict]"""
    res = []
    ns = duracion_ps / 1000.0 if duracion_ps else None
    for k in range(1, n_canales + 1):
        mias = visitas[visitas[:, 0] == k]
        completas = mias[mias[:, 6] == 0]
        largo = (completas[:, 3] - completas[:, 2] + 1) * dt_ps

        def frecuentes(col, filas):
            u, cnt = np.unique(filas[:, col], return_counts=True)
            orden = np.argsort(-cnt, kind="stable")[:maximo]
            return [[int(u[i]), int(cnt[i])] for i in orden]
        res.append({"visitas": int(len(mias)), "completas": int(len(completas)),
                    "aguas_distintas": int(len(np.unique(mias[:, 1]))),
                    "mediana_ps": round(float(np.median(largo)), 2) if len(largo) else None,
                    "max_ps": round(float(largo.max()), 2) if len(largo) else None,
                    "entradas_por_ns": round(len(mias) / ns, 3) if ns else None,
                    "entradas": frecuentes(4, mias), "salidas": frecuentes(5, mias)})
    return res
