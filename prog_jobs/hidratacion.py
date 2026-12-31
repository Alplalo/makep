# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
El agua de la proteína (`makep submit-hydration`): por dónde está y en qué sitios se sienta. Solo numpy
y scipy; el agua de cada frame, de agua_md (en el marco de la trayectoria completa, como los bolsillos).

1. La región: los vóxeles de la rejilla global (0,5 Å, la de los bolsillos) a <= REGION Å de algún átomo pesado de la
   proteína en alguno de los frames muestreados; y la capa de referencia, entre CAPA_REFERENCIA Å de todos ellos
2. Una pasada por los frames (en procesos, por trozos): en cada vóxel de la región, cuántas veces cae un oxígeno, la
   suma de su desplazamiento al centro del vóxel y la de su cuadrado (los centros de los sitios y su dispersión, sin
   guardar posiciones); en la capa, cuántas
3. La densidad g = cuentas / (frames · vóxel · ρ), con ρ la del agua de la capa en la misma dinámica (la de los
   vóxeles que son agua: con más de la mitad del agua pura a su alrededor; así no cuentan los lípidos), o
   DENSIDAD_AGUA si no basta
4. Los sitios (Young 2007, SSTMap): la ocupación de una esfera de RADIO_SITIO centrada en cada vóxel, sus máximos
   locales con >= OCUPACION_SITIO, y de mayor a menor, los que no tienen otro a menos de SEPARACION_SITIOS. De cada
   uno: el centro (la media de los oxígenos de su esfera), la ocupación, su dispersión (RMSF, y el factor B que le
   corresponde), las aguas vecinas y los átomos de la proteína a su alrededor
5. La residencia (fase 2, sin volver a leer la trayectoria): la pasada de 2 deja en el scratch qué agua cae en qué
   vóxel de la región en cada frame (los eventos, a disco con cada bloque). Cada vóxel, a su sitio más cercano a
   <= RADIO_RESIDENCIA (zonas); en cada frame, el ocupante de cada sitio es el agua de su zona más cercana a su
   centro (ocupantes, por bloques de frames: la memoria no crece con la dinámica). De cada sitio (Residencia): p, la
   fracción de los pares de frames seguidos (los dos con agua) en que sigue la misma agua, y τ = −Δt / ln p (el
   estimador de un proceso de dos estados: sin el sesgo de contar estancias en frames, que nunca bajan de Δt), con
   cotas (sin salidas, τ > el tiempo ocupado; p < P_MINIMA, τ < Δt/3), las aguas distintas, la fracción de los
   frames ocupados de la más persistente, las estancias y su clase
"""

import numpy as np
from scipy import ndimage
from scipy.spatial import cKDTree

import agua_md
from agua_comun import RESIDUO_CLASE  # el nombre de residuo de cada clase (water_sites.pdb)
from utils import DENSIDAD_AGUA  # aguas por Å³ en agua pura: la referencia si la capa no basta

REGION = 8.0                 # Å: las aguas a <= esto de algún átomo pesado de la proteína
CAPA_REFERENCIA = (10.0, 13.0)   # Å: la capa del agua de referencia, lejos de la proteína en todos los frames
MIN_CUENTAS_REFERENCIA = 1000    # oxígenos en la capa, en todos los frames, para fiarse de su densidad
AGUA_EN_CAPA = 0.5           # un vóxel de la capa es agua si tiene alrededor más de esto del agua pura (no lípido ni
                             # proteína)
SUAVIZADO_CAPA = 3.0         # Å: la mitad de la caja de ese alrededor
MARGEN_CELDA = 1.5           # Å: la capa, dentro de la esfera inscrita en la celda periódica con este margen (el agua
                             # va a la imagen más cercana al centro de la proteína: fuera de esa esfera, según cómo
                             # gire la proteína en la caja, un vóxel queda o no dentro de la celda y sale medio vacío)
RADIO_SITIO = 1.0            # Å: la esfera de un sitio
OCUPACION_SITIO = 0.28       # la ocupación de esa esfera para ser un sitio: 2 veces la del agua pura
SEPARACION_SITIOS = 2.0      # Å entre los centros de dos sitios
RADIO_VECINAS = 3.5          # Å: las aguas vecinas de un sitio (las de su primera capa: enterramiento)
RADIO_CONTACTO = 3.5         # Å: los átomos de la proteína alrededor de un sitio (N y O: puentes de H posibles)
MIN_CONTACTO = 0.3           # fracción de los frames para nombrar un residuo o un átomo alrededor de un sitio
BLOQUE_FRAMES = 200          # frames entre cada bincount de la pasada (uno por frame, sobre toda la región, es caro)
RADIO_RESIDENCIA = 2.0       # Å: el agua de un sitio para su residencia (mayor que la esfera: sin los recruces)
P_MINIMA = 0.05              # con menos pares que siguen, τ < Δt/3: no se resuelve
TRANSITORIA_PS = 100.0       # ps: por debajo (o de Δt si es mayor), transitoria
ESTABLE_PS = 1000.0          # ps: desde aquí, estable
ESTRUCTURAL_PS = 10000.0     # ps: desde aquí con <= ESTRUCTURAL_AGUAS aguas distintas, o sin salidas, estructural
ESTRUCTURAL_AGUAS = 3
BLOQUE_RESIDENCIA = 500      # frames por bloque de la residencia (la memoria: bloque x sitios)


def bola(radio, paso):
    """Los desplazamientos de nodo (enteros) a <= radio del centro de un nodo"""
    n = int(np.ceil(radio / float(np.min(paso)))) + 1
    r = np.arange(-n, n + 1)
    d = np.stack(np.meshgrid(r, r, r, indexing="ij"), -1).reshape(-1, 3)
    return d[np.sqrt(((d * paso) ** 2).sum(-1)) <= radio + 1e-6]


def distancia_a(puntos, origen, paso, forma):
    """La distancia de cada nodo de la rejilla al nodo de un punto más cercano (una transformada de distancia: el
    redondeo al nodo, <= media diagonal); inf sin puntos en la rejilla"""
    plano = agua_md.nodos_planos(np.asarray(puntos, float).reshape(-1, 3), origen, paso, forma)
    marcas = np.zeros(int(np.prod(forma)), bool)
    marcas[plano[plano >= 0]] = True
    marcas = marcas.reshape(tuple(int(x) for x in forma))
    if not marcas.any():
        return np.full(forma, np.inf)
    return ndimage.distance_transform_edt(~marcas, sampling=paso)


def region_y_capa(centros, origen, paso, forma, radio=REGION, capa=CAPA_REFERENCIA, otros=None):
    """La región y la capa de referencia (máscaras de la rejilla): centros, las posiciones de los átomos pesados de la
    proteína en los frames muestreados (todas juntas); otros, las del resto del soluto (los ligandos y los lípidos):
    la capa, entre capa[0] y capa[1] de la proteína y a >= capa[0] de ellos (el agua a más de 10 Å del soluto.
    Sin esto, en una membrana entraba el agua de junto a las cabezas de los lípidos, menos densa: 0,0283 por Å³ en
    7BW1) -> (region, capa)"""
    d = distancia_a(centros, origen, paso, forma)
    lejos = (d >= capa[0]) & (d <= capa[1])
    if otros is not None and len(otros):
        lejos &= distancia_a(otros, origen, paso, forma) >= capa[0]
    return d <= radio, lejos


def radio_inscrito(celda):
    """La mitad del vector de la red más corto (la esfera inscrita en la celda de Wigner-Seitz: dentro, un punto es
    siempre su imagen más cercana al centro, gire como gire la proteína) de una celda (vectores en filas)"""
    r = np.arange(-1, 2)
    n = np.stack(np.meshgrid(r, r, r, indexing="ij"), -1).reshape(-1, 3)
    n = n[np.any(n != 0, axis=1)]
    return float(np.linalg.norm(n @ np.asarray(celda, float), axis=1).min() / 2)


def numeracion(mascara):
    """El índice de cada nodo de la máscara (plano), -1 fuera -> (int32 del tamaño de la rejilla, nodos)"""
    plana = mascara.ravel()
    num = np.full(plana.size, -1, np.int32)
    nodos = np.flatnonzero(plana)
    num[nodos] = np.arange(len(nodos), dtype=np.int32)
    return num, nodos


class Cuentas:
    """Lo que se suma de los frames: en la región, las cuentas de cada vóxel, la suma del desplazamiento de sus
    oxígenos al centro del vóxel y la de su cuadrado; en la capa, las cuentas. Los vóxeles de BLOQUE_FRAMES frames se
    cuentan juntos (un bincount de toda la región por frame es caro); los enteros dan lo mismo en cualquier orden.
    Con eventos (un prefijo de ficheros del scratch): qué agua cae en qué vóxel de la región en cada frame, para la
    residencia sin volver a leer la trayectoria; se escriben a disco con cada bloque (la memoria no crece con los
    frames) y se leen con `leer_eventos`"""

    def __init__(self, origen, paso, forma, num_region, n_region, num_capa, n_capa, eventos=None):
        self.origen, self.paso, self.forma = np.asarray(origen, float), np.asarray(paso, float), tuple(forma)
        self.num_region, self.num_capa = num_region, num_capa
        self.n_region, self.n_capa = n_region, n_capa
        self.cuentas = np.zeros(n_region, np.int64)
        self.suma = np.zeros((n_region, 3))
        self.suma2 = np.zeros(n_region)
        self.capa = np.zeros(n_capa, np.int64)
        self.frames = 0
        self._r, self._d, self._c = [], [], []
        # los eventos: de cada frame, su posición entre los analizados y cuántos tiene (en memoria, pequeños); el
        # vóxel de la región y el agua (su índice entre las del top) de cada uno, a <prefijo>_v.bin y _w.bin
        self.eventos = eventos
        self._ev_w, self._ev_n, self._ev_pos = [], [], []
        if eventos is not None:
            for sufijo in ("_v.bin", "_w.bin"):
                open(eventos + sufijo, "wb").close()

    def frame(self, o, pos=-1, ids=None):
        """Los oxígenos (n, 3) de un frame, en el marco de la completa; ids, de qué agua es cada uno (su índice entre
        las del top: una puede estar en varias imágenes, agua_md.frame; sin ids, en su orden); pos, su posición entre
        los frames analizados (la de los eventos)"""
        f = (np.asarray(o, float) - self.origen) / self.paso
        nodo = np.rint(f).astype(int)
        ok = np.all((nodo >= 0) & (nodo < np.array(self.forma)), axis=1)
        plano = np.ravel_multi_index(tuple(nodo[ok].T), self.forma)
        r = self.num_region[plano]
        en_r = r >= 0
        self._r.append(r[en_r])
        self._d.append(((f[ok] - nodo[ok]) * self.paso)[en_r])
        if self.eventos is not None:
            agua = np.arange(len(f)) if ids is None else np.asarray(ids)
            self._ev_w.append(agua[ok][en_r].astype(np.uint32))
            self._ev_n.append(int(en_r.sum()))
            self._ev_pos.append(int(pos))
        c = self.num_capa[plano]
        self._c.append(c[c >= 0])
        self.frames += 1
        if self.frames % BLOQUE_FRAMES == 0:
            self.vaciar()

    def vaciar(self):
        if self._r:
            r, d = np.concatenate(self._r), np.concatenate(self._d)
            self.cuentas += np.bincount(r, minlength=self.n_region)
            for j in range(3):
                self.suma[:, j] += np.bincount(r, weights=d[:, j], minlength=self.n_region)
            self.suma2 += np.bincount(r, weights=(d * d).sum(axis=1), minlength=self.n_region)
            self.capa += np.bincount(np.concatenate(self._c), minlength=self.n_capa)
            if self.eventos is not None:
                with open(self.eventos + "_v.bin", "ab") as f:
                    r.astype(np.uint32).tofile(f)
                with open(self.eventos + "_w.bin", "ab") as f:
                    np.concatenate(self._ev_w).tofile(f)
        self._r, self._d, self._c, self._ev_w = [], [], [], []

    def resultado(self):
        """-> {"cuentas", "suma", "suma2", "capa", "frames", "eventos" (el prefijo, o None)}"""
        self.vaciar()
        if self.eventos is not None:
            np.save(self.eventos + "_n.npy", np.array(self._ev_n, np.int64))
            np.save(self.eventos + "_pos.npy", np.array(self._ev_pos, np.int64))
        return {"cuentas": self.cuentas, "suma": self.suma, "suma2": self.suma2, "capa": self.capa,
                "frames": self.frames, "eventos": self.eventos}


SUFIJOS_EVENTOS = ("_v.bin", "_w.bin", "_n.npy", "_pos.npy")


def leer_eventos(prefijo):
    """Los eventos de una parte (Cuentas con eventos), sin cargarlos (memmap) -> (v, el vóxel de la región de cada
    uno; w, su agua; n, cuántos tiene cada frame; pos, la posición de cada frame entre los analizados)"""
    n = np.load(prefijo + "_n.npy")
    pos = np.load(prefijo + "_pos.npy")
    total = int(n.sum())
    if not total:
        return np.zeros(0, np.uint32), np.zeros(0, np.uint32), n, pos
    return (np.memmap(prefijo + "_v.bin", np.uint32, "r", shape=(total,)),
            np.memmap(prefijo + "_w.bin", np.uint32, "r", shape=(total,)), n, pos)


def bytes_eventos(prefijo):
    """Lo que ocupan en el disco los eventos de una parte"""
    import os
    return sum(os.path.getsize(prefijo + x) for x in SUFIJOS_EVENTOS if os.path.isfile(prefijo + x))


def borrar_eventos(prefijo):
    import os
    for x in SUFIJOS_EVENTOS:
        if os.path.isfile(prefijo + x):
            os.remove(prefijo + x)


def lector_ca(completa, ca_full):
    """Los Cα de un frame de la completa (coordinates de netcdf_variables) leyendo solo su tramo: van al principio de
    cada frame, sin los lípidos ni lo demás (en 7BW1 se leían los 28 GB de la completa entera) -> f(g) =
    completa[g][ca_full], en float"""
    from utils import leer_registro
    ca = np.asarray(ca_full, int)
    tramo = (int(ca.min()), int(ca.max()) + 1)
    rel = ca - tramo[0]
    return lambda g: np.asarray(leer_registro(completa, g, tramo), float)[rel]


def contar_trozo(tarea):
    """Una parte de los frames (para un ProcessPoolExecutor): tarea = (completa (NetCDF), [(posición entre los
    analizados, frame de la completa desde 0, fichero del trozo, frame en él)], agua (agua_md.preparar), ca_full,
    origen, paso, forma, num_region, n_region, num_capa, n_capa, prefijo de los eventos o None) -> lo de
    Cuentas.resultado, más "sin_casar", "rmsd_max" y "cpus_soltadas" (las veces que el proceso volvió a quedar atado a
    menos CPUs que su padre y se le devolvieron: se mira cada BLOQUE_FRAMES frames). Un frame cuyo trozo no casa
    con la completa (agua_md.MAX_RMSD) no cuenta ni tiene eventos (en la residencia corta: no es una salida)"""
    from huella import Imagen
    from utils import cpus_del_job, netcdf_variables
    (ruta_full, frames, agua, ca_full, origen, paso, forma, num_region, n_region, num_capa, n_capa, prefijo) = tarea
    cas = lector_ca(netcdf_variables(ruta_full)["coordinates"], ca_full)  # de la completa, solo el tramo de los Cα
    imagen = Imagen(agua["primeros"], agua["molecula"])
    trozos = {}
    suma = Cuentas(origen, paso, forma, num_region, n_region, num_capa, n_capa, eventos=prefijo)
    sin_casar, rmsd_max, soltadas = 0, 0.0, 0
    for n, (pos, g, fichero, k) in enumerate(frames):
        if n % BLOQUE_FRAMES == 1 and cpus_del_job():
            soltadas += 1
        if fichero not in trozos:
            trozos[fichero] = netcdf_variables(fichero)
        fr = agua_md.frame(agua, trozos[fichero], k, imagen, cas(g))
        rmsd_max = max(rmsd_max, fr["rmsd"])
        if fr["rmsd"] > agua_md.MAX_RMSD:
            sin_casar += 1
            continue
        suma.frame(fr["o"], pos, fr["o_idx"])
    return dict(suma.resultado(), sin_casar=sin_casar, rmsd_max=rmsd_max, cpus_soltadas=soltadas)


def densidad_referencia(cuentas3d, capa3d, frames, paso, pura=DENSIDAD_AGUA, agua=AGUA_EN_CAPA,
                        minimo=MIN_CUENTAS_REFERENCIA, suavizado=SUAVIZADO_CAPA):
    """La densidad del agua de la capa de referencia (cuentas3d, las de sus vóxeles; capa3d, la máscara): la de sus
    vóxeles que son agua, los que tienen alrededor (una caja de 2·suavizado Å) más de `agua` veces la pura. Así no
    cuentan los de los lípidos ni los de la proteína; con el entorno y no con sus propias cuentas, porque con pocos
    frames casi todos los vóxeles están a 0 y elegir los que no lo están sube la media. -> (densidad, vóxeles,
    oxígenos, medida o no)"""
    voxel = float(np.prod(paso))
    if not frames or not capa3d.any():
        return pura, 0, 0, False
    n = 2 * int(round(suavizado / float(np.min(paso)))) + 1
    capa_f = capa3d.astype(np.float32)
    alrededor = ndimage.uniform_filter(cuentas3d.astype(np.float32) * capa_f, n, mode="constant")
    peso = ndimage.uniform_filter(capa_f, n, mode="constant")
    rho = np.divide(alrededor, peso * frames * voxel, out=np.zeros_like(alrededor), where=peso > 0)
    sel = capa3d & (rho > agua * pura)
    total = int(cuentas3d[sel].sum())
    if total < minimo:
        return pura, int(sel.sum()), total, False
    return float(total / (frames * voxel * sel.sum())), int(sel.sum()), total, True


def buscar_sitios(cuentas3d, suma3d, frames, origen, paso, radio=RADIO_SITIO, umbral=OCUPACION_SITIO,
                  separacion=SEPARACION_SITIOS):
    """Los sitios: los máximos locales de la ocupación de una esfera de `radio` con >= umbral, de mayor a menor, sin
    otro a menos de `separacion`. cuentas3d (rejilla), suma3d (rejilla x 3: la suma del desplazamiento de los
    oxígenos al centro de su vóxel). El umbral se mira también en la esfera del centro refinado, la que se publica
    (estadisticos_sitio): en BPTI, siete sitios pasaban en su nodo y quedaban en 0,27 en su centro. -> [(nodo del
    máximo, centro refinado (la media de los oxígenos de la esfera))], de mayor a menor ocupación"""
    if not frames:
        return []
    b = bola(radio, paso)
    nucleo = np.zeros(tuple(2 * np.abs(b).max(axis=0) + 1))
    nucleo[tuple((b + np.abs(b).max(axis=0)).T)] = 1.0
    n1 = ndimage.convolve(cuentas3d.astype(np.float64), nucleo, mode="constant")
    maximo = ndimage.maximum_filter(n1, footprint=nucleo > 0, mode="constant")
    cand = np.argwhere((n1 >= umbral * frames - 1e-9) & (n1 >= maximo - 1e-9))
    if not len(cand):
        return []
    cand = cand[np.argsort(-n1[tuple(cand.T)], kind="stable")]
    forma = np.array(cuentas3d.shape)
    tapado = np.zeros(cuentas3d.shape, bool)
    excl = bola(separacion - 1e-6, paso)
    res = []
    for c in cand:
        if tapado[tuple(c)]:
            continue
        v = c + b
        v = v[np.all((v >= 0) & (v < forma), axis=1)]
        n = cuentas3d[tuple(v.T)].astype(float)
        if n.sum() <= 0:
            continue
        centro = origen + ((v * paso) * n[:, None] + suma3d[tuple(v.T)]).sum(axis=0) / n.sum()
        if cuentas3d[tuple(voxeles_esfera(centro, forma, origen, paso, radio).T)].sum() < umbral * frames - 1e-9:
            continue                         # no tapa nada: un candidato de al lado puede ser el sitio
        res.append((tuple(int(x) for x in c), centro))
        e = c + excl
        e = e[np.all((e >= 0) & (e < forma), axis=1)]
        tapado[tuple(e.T)] = True
    return res


def voxeles_esfera(centro, forma, origen, paso, r):
    """Los vóxeles (índices) de la rejilla de `forma` cuyo centro está a <= r de un punto cualquiera (no un nodo: el
    centro de un sitio)"""
    forma = np.asarray(forma)
    nodo = np.rint((np.asarray(centro) - origen) / paso).astype(int)
    v = nodo + bola(r + 0.5 * float(np.sqrt((np.asarray(paso) ** 2).sum())), paso)
    v = v[np.all((v >= 0) & (v < forma), axis=1)]
    cerca = np.sqrt((((origen + v * paso) - centro) ** 2).sum(axis=1)) <= r + 1e-6
    return v[cerca]


def estadisticos_sitio(centro, cuentas3d, suma3d, suma2_3d, frames, origen, paso, radio=RADIO_SITIO,
                       vecinas=RADIO_VECINAS):
    """De un sitio (su centro): la ocupación (los oxígenos en los vóxeles de su esfera por frame: en 1 Å no caben
    dos), la dispersión de sus oxígenos alrededor de su media (RMSF, exacta con las sumas por vóxel) y su factor B
    (8π²/3 · RMSF²), la densidad máxima y media de sus vóxeles en cuentas por frame, y las aguas vecinas (los
    oxígenos a <= `vecinas` de su centro que no están en el sitio, por frame) -> dict"""
    forma = np.array(cuentas3d.shape)

    def esfera(r):
        return voxeles_esfera(centro, forma, origen, paso, r)
    v = esfera(radio)
    n = cuentas3d[tuple(v.T)].astype(float)
    N = n.sum()
    if N <= 0:
        return {"ocupacion": 0.0, "rmsf": None, "b": None, "cuentas_max": 0.0, "vecinas": 0.0}
    c = origen + v * paso
    s = suma3d[tuple(v.T)]
    media = ((c * n[:, None]) + s).sum(axis=0) / N
    m2 = (n * (c * c).sum(axis=1) + 2 * (c * s).sum(axis=1) + suma2_3d[tuple(v.T)]).sum() / N
    rmsf = float(np.sqrt(max(m2 - (media * media).sum(), 0.0)))
    fuera = cuentas3d[tuple(esfera(vecinas).T)].sum() - N
    return {"ocupacion": N / frames, "rmsf": rmsf, "b": 8 * np.pi ** 2 / 3 * rmsf ** 2,
            "cuentas_max": float(n.max()) / frames, "vecinas": float(fuera) / frames}


def contactos(centros, frames_xyz, radio=RADIO_CONTACTO):
    """Cuántas veces está cada átomo a <= radio de cada sitio: frames_xyz, un iterable de coordenadas (átomos, 3) en
    el marco de la completa -> (cuentas (sitios, átomos), frames)"""
    centros = np.asarray(centros, float)
    arbol = cKDTree(centros)
    cuenta, n = None, 0
    for xyz in frames_xyz:
        xyz = np.asarray(xyz, float)
        if cuenta is None:
            cuenta = np.zeros((len(centros), len(xyz)), np.int32)
        m = arbol.sparse_distance_matrix(cKDTree(xyz), radio, output_type="coo_matrix")
        np.add.at(cuenta, (m.row, m.col), 1)
        n += 1
    return (cuenta if cuenta is not None else np.zeros((len(centros), 0), np.int32)), n


def zonas(centros, nodos, origen, paso, forma, radio=RADIO_RESIDENCIA):
    """La zona de residencia de cada sitio: cada vóxel de la región (nodos: sus índices planos en la rejilla) a su
    sitio más cercano a <= radio -> (sitio de cada vóxel o -1, su distancia al centro)"""
    if not len(centros) or not len(nodos):
        return np.full(len(nodos), -1, np.int32), np.full(len(nodos), np.inf)
    pos = np.asarray(origen, float) + np.column_stack(np.unravel_index(nodos, forma)) * np.asarray(paso, float)
    d, j = cKDTree(np.asarray(centros, float)).query(pos, distance_upper_bound=radio + 1e-6)
    zona = np.where(j < len(centros), j, -1).astype(np.int32)
    return zona, d


def ocupantes(v, w, n, zona, dist, n_sitios):
    """Los ocupantes de los sitios en unos frames seguidos (sus eventos: v, el vóxel de la región; w, el agua; n,
    cuántos tiene cada frame): en cada frame, el agua de la zona de cada sitio más cercana a su centro (la distancia,
    la del centro de su vóxel; con la misma, la primera del top) -> matriz (frames, sitios) int32 con el agua o -1"""
    n = np.asarray(n, np.int64)
    M = np.full((len(n), n_sitios), -1, np.int32)
    v = np.asarray(v)
    if not len(v) or not n_sitios:
        return M
    s = zona[v]
    en = s >= 0
    fila = np.repeat(np.arange(len(n)), n)[en]
    s, w, d = s[en], np.asarray(w)[en].astype(np.int32), dist[v[en]]
    orden = np.lexsort((d, s, fila))
    fila, s, w = fila[orden], s[orden], w[orden]
    primero = np.ones(len(fila), bool)
    primero[1:] = (fila[1:] != fila[:-1]) | (s[1:] != s[:-1])
    M[fila[primero], s[primero]] = w[primero]
    return M


def bloques_eventos(prefijo, bloque=BLOQUE_RESIDENCIA):
    """Los eventos de una parte (Cuentas con eventos), por bloques de `bloque` frames y sin cargarlos enteros
    (memmap): la memoria, la de un bloque, no la de la dinámica -> (posiciones de sus frames, v, w, n) por bloque"""
    v, w, n, pos = leer_eventos(prefijo)
    fin = np.concatenate([[0], np.cumsum(n)]).astype(np.int64)
    for a in range(0, len(n), bloque):
        b = min(a + bloque, len(n))
        yield pos[a:b], v[fin[a]:fin[b]], w[fin[a]:fin[b]], n[a:b]


def ocupantes_parte(prefijo, zona, dist, n_sitios, bloque=BLOQUE_RESIDENCIA):
    """Los ocupantes de los frames de una parte (sus eventos), por bloques de `bloque` frames -> (posiciones de sus
    frames, matriz de ocupantes) por bloque"""
    for pos, v, w, n in bloques_eventos(prefijo, bloque):
        yield pos, ocupantes(v, w, n, zona, dist, n_sitios)


def clase(tau_ps, tipo, distintas, dt_ps, ocupado_ps=None):
    """La clase de un sitio por su residencia: "transient" (τ < max(TRANSITORIA_PS, Δt), o sin resolver),
    "intermediate" (hasta ESTABLE_PS), "stable" (desde ESTABLE_PS) o "structural" (sin salidas en >= ESTABLE_PS
    ocupado, o τ >= ESTRUCTURAL_PS con <= ESTRUCTURAL_AGUAS aguas distintas). Sin salidas en menos tiempo ocupado, la
    cota cuenta como τ: en una dinámica corta, "sin salidas" no basta para ser estructural. R1: también
    estructural con <= ESTRUCTURAL_AGUAS aguas distintas en >= ESTRUCTURAL_PS ocupado (ocupado_ps), aunque salgan un
    frame de la esfera: el sitio 1 de 7BW1, una sola agua en 500 ns, salía "stable" """
    if tau_ps is None:
        return None
    if ocupado_ps is not None and ocupado_ps >= ESTRUCTURAL_PS and 0 < distintas <= ESTRUCTURAL_AGUAS:
        return "structural"
    if tipo == "<":
        return "transient"
    if (tipo == ">" and tau_ps >= ESTABLE_PS) or (tau_ps >= ESTRUCTURAL_PS and distintas <= ESTRUCTURAL_AGUAS):
        return "structural"
    if tau_ps >= ESTABLE_PS:
        return "stable"
    return "intermediate" if tau_ps >= max(TRANSITORIA_PS, dt_ps) else "transient"


class Residencia:
    """La residencia de los sitios, de sus ocupantes por bloques de frames en su orden (`bloque`: las posiciones de
    los frames entre los analizados y su matriz de ocupantes; los que faltan, sin agua, cortan: no son salidas). Lo
    que pasa de un bloque al siguiente es su última fila, su posición y la estancia en curso: por bloques da lo mismo
    que de una vez. Por sitio: los frames ocupados, los pares (un frame ocupado y el siguiente con agua), los que
    siguen con la misma agua, las estancias (frames seguidos de la misma agua: la más larga y cuántas de 1, 2-3, 4-7...
    frames) y las cuentas de cada agua (las distintas y la más persistente)"""

    TRAMOS = 32                  # las estancias, en tramos de potencias de 2 frames (hasta 2^32)

    def __init__(self, n_sitios):
        self.n = int(n_sitios)
        self.ocupados = np.zeros(self.n, np.int64)
        self.pares = np.zeros(self.n, np.int64)
        self.quedan = np.zeros(self.n, np.int64)
        self.estancia_max = np.zeros(self.n, np.int64)
        self.estancias = np.zeros((self.n, self.TRAMOS), np.int64)
        self._fila = np.full(self.n, -1, np.int32)
        self._pos = -2
        self._racha = np.zeros(self.n, np.int64)
        self._claves, self._cuentas, self._pendientes, self._juntas = [], [], 0, 0

    def _tramo(self, largo):
        return np.frexp(largo.astype(float))[1] - 1     # floor(log2) exacto en enteros

    def bloque(self, pos, M):
        pos, M = np.asarray(pos, np.int64), np.asarray(M, np.int32)
        if not len(pos):
            return
        i = np.arange(len(pos))[:, None]
        previa = np.vstack([self._fila[None], M[:-1]])
        seguido = np.diff(np.concatenate([[self._pos], pos])) == 1
        hay = M >= 0
        par = (previa >= 0) & seguido[:, None]
        sigue = par & (M == previa)
        self.ocupados += hay.sum(axis=0)
        self.pares += par.sum(axis=0)
        self.quedan += sigue.sum(axis=0)
        # la estancia en curso en cada fila: desde la última que no sigue (o desde la del bloque anterior)
        corte = np.maximum.accumulate(np.where(sigue, -1, i), axis=0)
        racha = np.where(hay, np.where(corte >= 0, i - corte + 1, self._racha[None] + i + 1), 0)
        previa_racha = np.vstack([self._racha[None], racha[:-1]])
        termina = (previa_racha > 0) & ~sigue
        if termina.any():
            _, s = np.nonzero(termina)
            np.add.at(self.estancias, (s, self._tramo(previa_racha[termina])), 1)
        self.estancia_max = np.maximum(self.estancia_max, racha.max(axis=0))
        self._fila, self._pos, self._racha = M[-1].copy(), int(pos[-1]), racha[-1].copy()
        # las cuentas de cada (sitio, agua), juntadas cuando crecen (la memoria: las parejas distintas)
        f, s = np.nonzero(hay)
        u, c = np.unique((s.astype(np.int64) << 32) | M[f, s].astype(np.int64), return_counts=True)
        self._claves.append(u)
        self._cuentas.append(c)
        self._pendientes += len(u)
        if self._pendientes > 2 * self._juntas + 1000000:
            self._juntar()

    def _juntar(self):
        if len(self._claves) > 1:
            u, inv = np.unique(np.concatenate(self._claves), return_inverse=True)
            c = np.bincount(inv, weights=np.concatenate(self._cuentas)).astype(np.int64)
            self._claves, self._cuentas = [u], [c]
        self._pendientes = self._juntas = len(self._claves[0]) if self._claves else 0

    def resultado(self, dt_ps, p_minima=P_MINIMA):
        """p = quedan / pares; τ = −Δt / ln p, o una cota: sin salidas, τ > el tiempo ocupado (">"); p < p_minima,
        τ < Δt/3 ("<"). -> [{"tau_ps", "tipo" ("=", ">" o "<"), "p", "pares", "aguas_distintas", "principal" (la
        fracción de los frames ocupados de la más persistente), "estancia_max_ps", "estancias" (cuántas de 1, 2-3,
        4-7... frames, las cortadas por el final o por un frame sin agua también), "clase"}] por sitio"""
        self._juntar()
        estancias = self.estancias.copy()
        abiertas = self._racha > 0
        np.add.at(estancias, (np.flatnonzero(abiertas), self._tramo(self._racha[abiertas])), 1)
        distintas = np.zeros(self.n, np.int64)
        principal = np.zeros(self.n, np.int64)
        if self._claves:
            s_u = (self._claves[0] >> 32).astype(np.int64)
            distintas = np.bincount(s_u, minlength=self.n)
            np.maximum.at(principal, s_u, self._cuentas[0])
        res = []
        for k in range(self.n):
            tau, tipo, p = None, None, None
            if self.pares[k] > 0:
                p = self.quedan[k] / self.pares[k]
                if p >= 1.0:
                    tau, tipo = self.ocupados[k] * dt_ps, ">"
                elif p < p_minima:
                    tau, tipo = dt_ps / 3.0, "<"
                else:
                    tau, tipo = -dt_ps / np.log(p), "="
            hist = [int(x) for x in estancias[k]]
            while hist and not hist[-1]:
                hist.pop()
            res.append({"tau_ps": None if tau is None else round(float(tau), 4), "tipo": tipo,
                        "p": None if p is None else round(float(p), 4), "pares": int(self.pares[k]),
                        "aguas_distintas": int(distintas[k]),
                        "principal": round(float(principal[k] / self.ocupados[k]), 3) if self.ocupados[k] else None,
                        "estancia_max_ps": round(float(self.estancia_max[k] * dt_ps), 4), "estancias": hist,
                        "clase": clase(tau, tipo, int(distintas[k]), dt_ps, float(self.ocupados[k] * dt_ps))})
        return res


NIVELES_VISOR = [1.0, 1.5, 2.0, 3.0, 5.0]   # densidades (veces la de referencia) de la barra del visor del report
FACTOR_VISOR = 2             # el mapa del visor, a 2 · 0,5 = 1 Å (la media de 2 x 2 x 2 nodos: 8 veces menos)
ESCALA_VISOR = 20            # el mapa del visor en uint8: la densidad por esto (de 0,05 en 0,05 hasta 12,75): la
                             # superficie sale continua (antes, a cuántos niveles llegaba cada punto: en escalones)


def mapa_visor(g, origen, paso, niveles=NIVELES_VISOR, factor=FACTOR_VISOR, margen=2, capas=None,
               escala=ESCALA_VISOR):
    """El mapa de densidad para el visor del report (sin numpy en el portal): la media de bloques de factor³ nodos,
    recortado a la caja de lo que llega al primer nivel (con margen), y en cada punto la densidad por escala, en uint8
    (hasta 255) y base64, en el orden del .dx (z la más rápida): el visor pone la superficie en nivel · escala. capas:
    {nombre: máscara de la forma de g} que van con el mismo recorte (en cada punto, si algún nodo de su bloque está en
    la máscara: las cavidades de la fase 3) -> {"origen", "paso", "forma", "niveles", "escala", "valores", "capas":
    {nombre: base64}} o None si nada llega"""
    import base64
    f = int(factor)
    forma = np.array(g.shape)
    pad = [(0, int(x)) for x in (-forma) % f]

    def bloques(a, como):
        a = np.pad(np.asarray(a), pad)
        s = a.shape
        return como(a.reshape(s[0] // f, f, s[1] // f, f, s[2] // f, f), axis=(1, 3, 5))
    media = bloques(np.asarray(g, np.float32), np.mean)
    cotas = np.asarray(niveles, dtype=np.float32) - 1e-6
    idx = np.argwhere(media >= cotas[0])
    if not len(idx):
        return None
    lo = np.maximum(idx.min(axis=0) - margen, 0)
    hi = np.minimum(idx.max(axis=0) + margen + 1, media.shape)
    corte = (slice(lo[0], hi[0]), slice(lo[1], hi[1]), slice(lo[2], hi[2]))
    valores = np.clip(np.rint(media[corte] * escala), 0, 255).astype(np.uint8)
    paso_v = np.asarray(paso, float) * f
    # el centro de un bloque: el de sus f nodos, (f - 1)/2 pasos del primero
    origen_v = np.asarray(origen, float) + (f - 1) / 2.0 * np.asarray(paso, float) + lo * paso_v
    res = {"origen": [round(float(x), 4) for x in origen_v], "paso": [float(x) for x in paso_v],
           "forma": [int(x) for x in valores.shape], "niveles": [float(x) for x in niveles], "escala": escala,
           "valores": base64.b64encode(valores.tobytes()).decode()}
    if capas:
        res["capas"] = {k: base64.b64encode(bloques(np.asarray(m, bool), np.max)[corte].astype(np.uint8).tobytes())
                        .decode() for k, m in capas.items()}
    return res


CLASES = ("structural", "stable", "intermediate", "transient")   # de la más estable a la que menos


def orden_sitios(x):
    """La clave del orden de los sitios (su número): primero los junto a la proteína (algún residuo a su alrededor),
    de la residencia más larga a la más corta (una cota, por su valor) y, con la misma, por ocupación y los más
    enterrados (menos aguas vecinas); después los del agua de alrededor, igual"""
    tau = (x.get("residencia") or {}).get("tau_ps")
    return (not x["residuos"], -(tau if tau is not None else -1.0), -x["ocupacion"], x["vecinas"], -x["polares"])


def avisos_residencia(dt_ps, duracion_ps):
    """Lo que el Δt y la duración dejan medir de la residencia, en inglés para el log y el informe"""
    from agua_comun import texto_residencia
    avisos = []
    if dt_ps > TRANSITORIA_PS:
        dt, umbral = texto_residencia({"tau_ps": dt_ps}), texto_residencia({"tau_ps": TRANSITORIA_PS})
        avisos.append(f"with {dt} between frames, the residence times shorter than that are poorly resolved: "
                      f"transient means below {dt} and not below {umbral} (use every frame, --stride 1, or a "
                      "production with frames closer in time)")
    if duracion_ps < ESTRUCTURAL_PS:
        avisos.append(f"the {texto_residencia({'tau_ps': duracion_ps})} analysed are shorter than "
                      f"{texto_residencia({'tau_ps': ESTRUCTURAL_PS})}: a site is structural only if the same "
                      f"water stayed in it for at least {texto_residencia({'tau_ps': ESTABLE_PS})} occupied, and the "
                      "longest residence times are lower bounds")
    return avisos


def cabecera_sitios(dt_ps):
    """Las líneas REMARK de water_sites.pdb"""
    return (f"REMARK   1 makep hydration: one O per hydration site ({RADIO_SITIO:g} A sphere with a water in at least "
            f"{100 * OCUPACION_SITIO:.0f} % of the frames)\n"
            "REMARK   1 occupancy column: fraction of the frames with a water there\n"
            "REMARK   1 B factor column: log10 of the residence time of its water in ps (2 = 100 ps, 3 = 1 ns), "
            f"from frames {dt_ps:g} ps apart\n"
            "REMARK   1 residue name: STR structural, STB stable, INT intermediate, TRN transient (HOH: unresolved)\n")


def linea_sitio(k, centro, ocupacion, residencia=None):
    """La línea HETATM de un sitio para water_sites.pdb: un O (cadena W, el residuo k con el nombre de su clase,
    RESIDUO_CLASE, o HOH), la ocupación en su columna y log10 de su residencia en ps en la del factor B (0 si no se
    resuelve)"""
    r = residencia or {}
    nombre = RESIDUO_CLASE.get(r.get("clase"), "HOH")
    b = float(np.log10(r["tau_ps"])) if r.get("tau_ps") else 0.0
    return (f"HETATM{k % 100000:5d}  O   {nombre} W{k % 10000:4d}    {centro[0]:8.3f}{centro[1]:8.3f}{centro[2]:8.3f}"
            f"{min(max(ocupacion, 0.0), 1.0):6.2f}{min(max(b, -99.99), 999.99):6.2f}           O")
