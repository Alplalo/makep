# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
El motor de bolsillos de makep (`makep submit-pockets --engine makep`), la alternativa a mdpocket. Solo numpy y scipy.

En cada frame, sobre una rejilla fija y global (origen en múltiplos del paso, PASO = 0,5 Å):

1. ocupado: el centro del vóxel a <= radio de van der Waals de algún átomo (radios de Bondi por elemento, H 1,10 Å)
2. D: la distancia exacta de cada nodo a la superficie de van der Waals (árbol k-d, los K_VECINOS átomos más cercanos)
3. accesible a la sonda (SONDA, 1,4 Å) = dentro de alguna bola vacía de radio >= SONDA: un nodo x lo es si algún nodo
   c cumple D(c) >= SONDA y |x - c| <= D(c). Primero con el c más cercano de los que pueden ser centro (una
   transformada de distancia con índices: condición suficiente) y, para lo que queda junto a la pared, con todos los
   c a <= SONDA + media diagonal (en la rejilla queda fuera un 0,05 % que solo cubre una bola grande de un centro
   lejano; en el continuo siempre hay otra más cerca). En cavidades de volumen conocido da -1 a -4 % con 0,5 Å (los
   hoyos entre átomos donde la sonda no cabe), y converge al afinar
4. disolvente: lo que barre una sonda grande (SONDA_GRANDE, 3 Å) conectado con el borde de la rejilla
5. bolsillo en ese frame: accesible, fuera del disolvente y a más de RECORTE (1 Å) de él (el recorte de KVFinder: sin
   él, una película de surcos someros une todos los bolsillos), en regiones de >= MIN_VOL_FRAME (10 Å³)

pockets.py hace con estas máscaras lo mismo que con mdpocket: el mapa de frecuencia (fracción de frames en que cada
punto es bolsillo), los bolsillos (regiones del mapa al --frequency de >= MIN_VOL_BOLSILLO, 30 Å³) y, de cada
región en cada frame, el hueco accesible dentro de ella (sin umbral de enterramiento: con él, los puntos del borde
parpadean entre frames), con la región ampliada a los puntos conectados de frecuencia >= FRECUENCIA_AMPLIADA.
Abierto, con histéresis (se abre con ABRE Å³ de bolsillo y se cierra por debajo de CIERRA); juntos, dos bolsillos
con una misma región de bolsillo del frame; y las correlaciones de su volumen con el N efectivo.
"""

import zlib

import numpy as np
from scipy import ndimage
from scipy.spatial import cKDTree

import agua_md
from agua_md import frames_de_trozos, superponer, nodos_planos  # noqa: F401  (los usan pockets.py y unit.py)
from utils import DENSIDAD_AGUA  # aguas por Å³ en agua pura (33,4 por nm³ a 300 K)

PASO = 0.5                  # Å entre nodos de la rejilla
SONDA = 1.4                 # Å: la sonda (agua)
SONDA_GRANDE = 3.0          # Å: la sonda que define el disolvente (lo de fuera del bolsillo)
RECORTE = 1.0               # Å: lo que está más cerca que esto del disolvente no es bolsillo
MIN_VOL_FRAME = 10.0        # Å³: una región de bolsillo de un frame, como mínimo
MIN_VOL_BOLSILLO = 30.0     # Å³: una región del mapa, para llamarla bolsillo (cabe un agua)
FRECUENCIA_AMPLIADA = 0.10  # la región de un bolsillo para su volumen por frame: con los puntos conectados de esta
                            # frecuencia
CAPA_SUPERFICIE = 4.0        # Å: la capa de disolvente junto a la proteína (la referencia del agua; fase 3, abajo)


def margen_rejilla(sonda_grande, capa=CAPA_SUPERFICIE):
    """Å de rejilla alrededor de los átomos: la sonda grande tiene que rodearlos (en el borde, cada nodo a >= el margen
    de los centros: D >= margen - R > sonda grande con R <= 3 Å, todo el borde es disolvente) y la capa de referencia
    del agua tiene que caber (R + capa, con R <= 2 Å). Con 8 Å, las máscaras eran las mismas con un 19 % más de
    puntos"""
    return max(sonda_grande + 3.0, capa + 2.0)


MARGEN = margen_rejilla(SONDA_GRANDE)
K_VECINOS = 8               # átomos más cercanos con los que se calcula D (con radios distintos, el de la menor D)
TOLERANCIA_BORDE = PASO     # Å: un átomo forma el bolsillo en un frame si su superficie está a esto de sus puntos
# Los valores por defecto: las opciones de pockets los cambian con configurar (más abajo)
DEFECTOS = {"paso": PASO, "sonda": SONDA, "sonda_grande": SONDA_GRANDE, "recorte": RECORTE,
            "min_vol_frame": MIN_VOL_FRAME, "min_vol_bolsillo": MIN_VOL_BOLSILLO,
            "frecuencia_ampliada": FRECUENCIA_AMPLIADA}

# Bondi 1964 (J. Phys. Chem. 68, 441), con el H de Rowland y Taylor 1996 (J. Phys. Chem. 100, 7384)
RADIOS = {1: 1.10, 3: 1.82, 6: 1.70, 7: 1.55, 8: 1.52, 9: 1.47, 11: 2.27, 12: 1.73, 14: 2.10, 15: 1.80, 16: 1.80,
          17: 1.75, 19: 2.75, 28: 1.63, 29: 1.40, 30: 1.39, 33: 1.85, 34: 1.90, 35: 1.85, 46: 1.63, 47: 1.72, 48: 1.58,
          53: 1.98, 78: 1.72, 79: 1.66, 80: 1.55}
RADIO_DESCONOCIDO = 1.80    # un elemento sin radio de Bondi (Fe, Co, Mn...): se dice en el log


def radios_de(numeros_atomicos):
    """-> (radios en Å, elementos sin radio propio que llevan RADIO_DESCONOCIDO)"""
    z = [int(x) for x in numeros_atomicos]
    return (np.array([RADIOS.get(x, RADIO_DESCONOCIDO) for x in z], dtype=float),
            sorted({x for x in z if x not in RADIOS}))


def rejilla(lo, hi, paso=None, margen=None):
    """La rejilla que cubre la caja [lo, hi] con margen, con el origen en múltiplos del paso (la misma red en todas las
    réplicas). Sin paso o margen, los del motor (configurar). -> (origen, paso (3,), forma)"""
    paso = PASO if paso is None else paso
    margen = MARGEN if margen is None else margen
    pasos = np.full(3, float(paso))
    origen = np.floor((np.asarray(lo, float) - margen) / pasos) * pasos
    forma = tuple(int(x) + 1 for x in np.ceil((np.asarray(hi, float) + margen - origen) / pasos))
    return origen, pasos, forma


_DESPLAZAMIENTOS = {}


def _desplazamientos(radio, paso):
    """Los nodos (enteros) que pueden quedar a <= radio de un punto, desde su nodo más cercano"""
    clave = (round(float(radio), 4), tuple(np.round(paso, 4)))
    if clave not in _DESPLAZAMIENTOS:
        n = int(np.ceil(radio / paso.min() + 0.5))
        rango = np.arange(-n, n + 1)
        desp = np.stack(np.meshgrid(rango, rango, rango, indexing="ij"), -1).reshape(-1, 3)
        _DESPLAZAMIENTOS[clave] = desp[np.sqrt(((desp * paso) ** 2).sum(-1))
                                       <= radio + 0.5 * np.sqrt((paso ** 2).sum()) + 1e-6]
    return _DESPLAZAMIENTOS[clave]


def rasterizar(xyz, radios, origen, paso, forma):
    """Rejilla booleana: los nodos a <= radio de algún átomo"""
    ocupado = np.zeros(forma, bool)
    limite = np.array(forma)
    for r in np.unique(radios):
        sel = xyz[radios == r]
        desp = _desplazamientos(r, paso)
        base = np.rint((sel - origen) / paso).astype(int)
        n = int(np.abs(desp).max()) if len(desp) else 0
        llega = np.all((base >= -n) & (base < limite + n), axis=1)   # los demás no tocan la rejilla
        sel, base = sel[llega], base[llega]
        for i in range(0, len(sel), 4000):   # por bloques: (átomos, desplazamientos, 3) en memoria
            vox = base[i:i + 4000, None, :] + desp[None, :, :]
            d2 = (((origen + vox * paso) - sel[i:i + 4000, None, :]) ** 2).sum(-1)
            dentro = (d2 <= r * r) & np.all((vox >= 0) & (vox < limite), axis=-1)
            v = vox[dentro]
            ocupado[v[:, 0], v[:, 1], v[:, 2]] = True
    return ocupado


def campo_D(xyz, radios, origen, paso, forma, hasta, ocupado=None):
    """D: la distancia de cada nodo vacío a la superficie de van der Waals (exacta, árbol k-d), -1 en los ocupados.
    Solo se calcula hasta `hasta` Å (más 2 pasos): los nodos más lejos llevan `hasta`, una cota por debajo de la suya
    (con la distancia al nodo ocupado más cercano d_o, D >= d_o - paso·√3). -> (D float32, ocupado)"""
    if ocupado is None:
        ocupado = rasterizar(xyz, radios, origen, paso, forma)
    h = float(paso.max())
    dist_occ = ndimage.distance_transform_edt(~ocupado, sampling=paso)
    capa = ~ocupado & (dist_occ <= hasta + 2 * h)
    D = np.full(forma, hasta, np.float32)
    D[ocupado] = -1.0
    idx = np.argwhere(capa)
    # los átomos que pueden dar la D de un nodo de la capa: más lejos de la rejilla que hasta + 2 pasos + 2 radios, su
    # d - R pasa de la del átomo que la ocupa cerca y nunca es el mínimo (con --lipids wall, la membrana de fuera)
    lejos = hasta + 2 * h + 2 * float(radios.max()) if len(radios) else 0.0
    cerca = np.all((xyz >= origen - lejos) & (xyz <= origen + (np.array(forma) - 1) * paso + lejos), axis=1) \
        if len(xyz) else np.zeros(0, bool)
    if len(idx) and cerca.any():
        xyz_c, radios_c = xyz[cerca], radios[cerca]
        k = min(K_VECINOS, len(xyz_c))
        d, j = cKDTree(xyz_c).query(origen + idx * paso, k=k)
        d, j = d.reshape(len(idx), k), j.reshape(len(idx), k)
        D[tuple(idx.T)] = np.minimum((d - radios_c[j]).min(axis=1), hasta)
    return D, ocupado


def cubiertos(D, paso, radio, exacto=True):
    """Los nodos dentro de alguna bola vacía de radio >= radio centrada en un nodo (|x - c| <= D(c)). Primero con el
    centro posible más cercano (suficiente, y lo cubre casi todo: en KRAS deja el 0,2 %) y, con exacto, los nodos
    junto a la pared que quedan, con todos los centros a <= radio + media diagonal (unit.py lo compara con todos los
    pares). radio <= el `hasta` de campo_D"""
    centros = D >= radio
    if not centros.any():
        return centros
    dist, ind = ndimage.distance_transform_edt(~centros, sampling=paso, return_indices=True)
    cub = (D >= 0) & (dist <= D[tuple(ind)] + 1e-6)
    if not exacto:
        return cub
    # los que quedan junto a la pared con algún centro a su alcance (sin ninguno a <= radio + media diagonal, esta
    # pasada no los cubre: mirarlos era el 95 % del tiempo), con todos sus desplazamientos a la vez, por bloques
    alcance = radio + 0.5 * float(np.sqrt((paso ** 2).sum())) + 1e-6
    pared = np.argwhere((D >= 0) & ~cub & (dist <= alcance))
    if not len(pared):
        return cub
    limite = np.array(D.shape)
    desp = _desplazamientos(radio, paso)
    largo = np.sqrt(((desp * paso) ** 2).sum(-1))
    hecho = np.zeros(len(pared), bool)
    for i in range(0, len(pared), 4096):
        c = pared[i:i + 4096, None, :] + desp[None, :, :]
        dentro = np.all((c >= 0) & (c < limite), axis=-1)
        c = np.where(dentro[..., None], c, 0)
        dc = D[c[..., 0], c[..., 1], c[..., 2]]
        hecho[i:i + 4096] = (dentro & (dc >= radio) & (largo[None, :] <= dc + 1e-6)).any(axis=1)
    cub[tuple(pared[hecho].T)] = True
    return cub


def en_el_borde(mascara):
    """Las regiones conexas de una máscara que tocan el borde de la rejilla"""
    lab, n = ndimage.label(mascara)
    if not n:
        return mascara
    borde = np.unique(np.concatenate([lab[0].ravel(), lab[-1].ravel(), lab[:, 0].ravel(), lab[:, -1].ravel(),
                                      lab[:, :, 0].ravel(), lab[:, :, -1].ravel()]))
    return np.isin(lab, borde[borde > 0])


def quitar_pequenas(mascara, min_puntos):
    """La máscara sin las regiones conexas (vecinos por cara) de menos de min_puntos nodos"""
    lab, n = ndimage.label(mascara)
    if not n:
        return mascara
    tam = np.bincount(lab.ravel())
    tam[0] = 0
    return tam[lab] >= min_puntos


def mascaras_frame(xyz, radios, origen, paso, forma, sonda=None, sonda_grande=None, recorte=None, min_vol=None):
    """Las tres máscaras de un frame -> (accesible a la sonda, bolsillo, disolvente). Sin sondas, recorte o mínimo,
    los del motor (configurar)"""
    sonda = SONDA if sonda is None else sonda
    sonda_grande = SONDA_GRANDE if sonda_grande is None else sonda_grande
    recorte = RECORTE if recorte is None else recorte
    min_vol = MIN_VOL_FRAME if min_vol is None else min_vol
    D, _ = campo_D(xyz, radios, origen, paso, forma, sonda_grande + 1.0)
    accesible = cubiertos(D, paso, sonda)
    disolvente = en_el_borde(cubiertos(D, paso, sonda_grande, exacto=False))
    bolsillo = accesible & ~disolvente
    if recorte > 0:
        bolsillo &= ndimage.distance_transform_edt(~disolvente, sampling=paso) > recorte
    bolsillo = quitar_pequenas(bolsillo, int(np.ceil(min_vol / float(np.prod(paso)) - 1e-9)))
    return accesible, bolsillo, disolvente


def empaquetar(mascara):
    """Una máscara en bytes (bits con zlib): en KRAS con 0,5 Å, unos 20 KB en vez de 1,8 MB"""
    return zlib.compress(np.packbits(mascara.ravel()).tobytes(), 1)


def desempaquetar(datos, forma):
    n = int(np.prod(forma))
    return np.unpackbits(np.frombuffer(zlib.decompress(datos), np.uint8), count=n).astype(bool).reshape(forma)


def frames_en_trozo(tarea):
    """Un trozo de frames (para un ProcessPoolExecutor): tarea = (fichero NetCDF, frames, índices de los átomos de la
    pared en él, sus radios, origen, paso, forma) -> [(frame, accesible, bolsillo, disolvente)] empaquetadas"""
    from utils import leer_registro, netcdf_variables
    ruta, frames, idx, radios, origen, paso, forma = tarea
    coords = netcdf_variables(ruta)["coordinates"]
    res = []
    for f in frames:
        xyz = np.asarray(leer_registro(coords, f), dtype=float)[idx]
        res.append((f,) + tuple(empaquetar(m) for m in mascaras_frame(xyz, radios, origen, paso, forma)))
    return res


def regiones_ampliadas(freq, regiones, umbral=None):
    """La región de cada bolsillo para su volumen por frame: sus puntos y los de frecuencia >= umbral conectados a
    ellos (sin umbral, FRECUENCIA_AMPLIADA). Una región conexa de esa frecuencia con varios bolsillos se reparte por
    el bolsillo más cercano (sin contar dos veces). regiones: [índices (n, 3)] -> [índices (m, 3)]"""
    umbral = FRECUENCIA_AMPLIADA if umbral is None else umbral
    forma = freq.shape
    etiqueta = np.zeros(forma, np.int32)
    for k, idx in enumerate(regiones, start=1):
        etiqueta[tuple(np.asarray(idx).T)] = k
    comp, _ = ndimage.label((freq >= umbral) | (etiqueta > 0))
    _, ind = ndimage.distance_transform_edt(etiqueta == 0, return_indices=True)
    duena = etiqueta[tuple(ind)]
    # cada región conexa, a los bolsillos que tiene: si el más cercano no es de ellos, al primero (el mayor)
    de_comp = {}
    for k, idx in enumerate(regiones, start=1):
        for c in np.unique(comp[tuple(np.asarray(idx).T)]):
            de_comp.setdefault(int(c), []).append(k)
    res = [[] for _ in regiones]
    for c, ks in de_comp.items():
        puntos = np.argwhere(comp == c)
        d = duena[tuple(puntos.T)]
        if len(ks) > 1:
            d = np.where(np.isin(d, ks), d, ks[0])
        else:
            d = np.full(len(puntos), ks[0])
        for k in ks:
            res[k - 1].append(puntos[d == k])
    return [np.concatenate(r) if r else np.zeros((0, 3), int) for r in res]


def atomos_del_borde(xyz, radios, puntos, tolerancia=None):
    """Los átomos (índices en xyz) cuya superficie está a <= tolerancia de algún punto (los que forman el bolsillo;
    sin tolerancia, TOLERANCIA_BORDE)"""
    tolerancia = TOLERANCIA_BORDE if tolerancia is None else tolerancia
    if not len(puntos) or not len(xyz):
        return np.zeros(0, int)
    lo, hi = puntos.min(axis=0), puntos.max(axis=0)
    alcance = radios.max() + tolerancia
    cerca = np.flatnonzero(np.all((xyz >= lo - alcance) & (xyz <= hi + alcance), axis=1))
    if not len(cerca):
        return cerca
    d, _ = cKDTree(puntos).query(xyz[cerca], distance_upper_bound=alcance + 1e-6)
    return cerca[d - radios[cerca] <= tolerancia + 1e-9]


def recorte_mapa(valores, margen=2):
    """(índice de la primera esquina, el trozo) del mapa recortado a los puntos > 0 con margen; (None, None) si no
    hay"""
    idx = np.argwhere(valores > 0)
    if not len(idx):
        return None, None
    lo = np.maximum(idx.min(axis=0) - margen, 0)
    hi = np.minimum(idx.max(axis=0) + margen + 1, valores.shape)
    return lo, valores[lo[0]:hi[0], lo[1]:hi[1], lo[2]:hi[2]]


def escribir_dx(ruta, valores, origen, paso, nota):
    """Un mapa en formato OpenDX (el de mdpocket y PyMOL), recortado a lo que no es 0: tres valores por línea, z la
    más rápida"""
    lo, trozo = recorte_mapa(valores)
    if trozo is None:
        lo, trozo = np.zeros(3, int), valores[:1, :1, :1]
    o = np.asarray(origen, float) + lo * np.asarray(paso, float)
    nx, ny, nz = trozo.shape
    with open(ruta, "w") as f:
        f.write(f"# makep: {nota}\n"
                f"object 1 class gridpositions counts {nx} {ny} {nz}\n"
                f"origin {o[0]:.3f} {o[1]:.3f} {o[2]:.3f}\n"
                f"delta {paso[0]:.3f} 0 0\ndelta 0 {paso[1]:.3f} 0\ndelta 0 0 {paso[2]:.3f}\n"
                f"object 2 class gridconnections counts {nx} {ny} {nz}\n"
                f"object 3 class array type double rank 0 items {trozo.size} data follows\n")
        v = trozo.ravel()
        n3 = v.size // 3 * 3
        if n3:
            np.savetxt(f, v[:n3].reshape(-1, 3), fmt="%.3f %.3f %.3f")
        if v.size > n3:
            f.write(" ".join(f"{x:.3f}" for x in v[n3:]) + "\n")
        f.write('attribute "dep" string "positions"\n'
                'object "regular positions regular connections" class field\n'
                'component "positions" value 1\ncomponent "connections" value 2\ncomponent "data" value 3\n')


############ FASE 2: CÓMO ES CADA BOLSILLO EN CADA FRAME ###########

PUNTOS_ESFERA = 128          # puntos por átomo para su superficie accesible (Shrake y Rupley)
DIRECCIONES_RAYOS = 30       # rayos repartidos en la esfera para el enterramiento (PocketPicker: 30)
LARGO_RAYOS = 8.0            # Å
MAX_PUNTOS_RAYOS = 1000      # puntos de cada región en los que se mira el enterramiento (repartidos por igual)
CARAS_POR_AREA = 1.5         # caras de vóxel por Å² de una superficie de orientación cualquiera (la media de |nx| +
                             # |ny| + |nz|): el área de la boca, por caras / 1,5
POLARES = {7, 8, 15}         # N, O y P son polares; C, S y los halógenos, apolares; un H, como el átomo al que va
CADENA_PRINCIPAL = {"N", "H", "H1", "H2", "H3", "HN", "CA", "HA", "HA2", "HA3", "C", "O", "OXT", "OT1", "OT2"}
# Kyte y Doolittle 1982 (J. Mol. Biol. 157, 105): solo para comparar con la literatura (la fracción apolar del área,
# por átomo, es la medida de makep)
HIDROPATIA_KD = {"ALA": 1.8, "ARG": -4.5, "ASN": -3.5, "ASP": -3.5, "CYS": 2.5, "GLN": -3.5, "GLU": -3.5, "GLY": -0.4,
                 "HIS": -3.2, "ILE": 4.5, "LEU": 3.8, "LYS": -3.9, "MET": 1.9, "PHE": 2.8, "PRO": -1.6, "SER": -0.8,
                 "THR": -0.7, "TRP": -0.9, "TYR": -1.3, "VAL": 4.2}
COLUMNAS_FASE2 = ["area", "area_polar", "area_apolar", "apolar_fraction", "hydropathy_kd", "charge", "depth_max",
                  "depth_mean", "mouths", "mouth_area", "enclosure", "radius_gyration", "anisotropy", "buriedness",
                  "donors", "acceptors", "unpaired_donors", "unpaired_acceptors"]


def esfera_unidad(n):
    """n direcciones repartidas por igual en la esfera (espiral de Fibonacci), siempre las mismas"""
    i = np.arange(n) + 0.5
    phi, th = np.arccos(1 - 2 * i / n), np.pi * (1 + 5 ** 0.5) * i
    return np.stack([np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)], 1)


def polaridad_atomos(z, xyz):
    """Si cada átomo es polar: N, O y P, y cada H como el átomo pesado más cercano (al que va unido)"""
    z = np.asarray(z)
    polar = np.isin(z, list(POLARES))
    h = np.flatnonzero(z == 1)
    pesados = np.flatnonzero(z > 1)
    if len(h) and len(pesados):
        _, j = cKDTree(xyz[pesados]).query(xyz[h])
        polar[h] = polar[pesados[j]]
    return polar


def hidropatia_atomos(nombres_res, nombres_at, de_proteina):
    """El valor de Kyte y Doolittle del residuo en cada átomo de cadena lateral de la proteína (sus estados, HID o
    ASH, como el aminoácido), NaN en los de la cadena principal, de ligandos o de residuos sin valor"""
    from utils import _MISMO_AA
    res = np.full(len(nombres_at), np.nan)
    for i, (r, a, p) in enumerate(zip(nombres_res, nombres_at, de_proteina)):
        if p and a.strip() not in CADENA_PRINCIPAL:
            res[i] = HIDROPATIA_KD.get(_MISMO_AA.get(r, r), np.nan)
    return res


def tipos_hbond(z, vecinos):
    """Dadores y aceptores de puente de H de cada átomo (z y sus vecinos con los H, índices de la misma lista): la
    regla del motor de interacciones y de bridges (un dador, un N u O con H; un aceptor, un N u O de
    utils.aceptor_hbond: no un amonio ni una amida) -> (dador, aceptor, sus H: n x 4 con -1)"""
    from utils import aceptor_hbond
    n = len(z)
    don, acep, hs = np.zeros(n, bool), np.zeros(n, bool), np.full((n, 4), -1, int)
    for i in range(n):
        if z[i] in (7, 8):
            h = [v for v in vecinos[i] if z[v] == 1][:4]
            hs[i, :len(h)] = h
            don[i] = bool(h)
            acep[i] = aceptor_hbond(z, vecinos, i)
    return don, acep, hs


def con_pareja(dadores, aceptores, xyz, don, acep, hs, arbol):
    """Qué dadores y qué aceptores (índices) tienen un puente de H con otro átomo de la pared en este frame: D···A <=
    HBOND_DA_MAX y D-H···A >= HBOND_DHA_MIN con alguno de los H del dador (los umbrales de umbrales.py, los de
    interactions; el ángulo en el aceptor no se mira) -> (bool por dador, bool por aceptor)"""
    from umbrales import UMBRALES
    da, dha = UMBRALES["HBOND_DA_MAX"][0], UMBRALES["HBOND_DHA_MIN"][0]

    def puente(d, a):
        for h in hs[d]:
            if h < 0:
                break
            u, v = xyz[d] - xyz[h], xyz[a] - xyz[h]
            c = float(np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v) + 1e-12))
            if np.degrees(np.arccos(np.clip(c, -1.0, 1.0))) >= dha - 1e-9:
                return True
        return False
    res_d = np.array([any(acep[a] and a != d and puente(d, a) for a in arbol.query_ball_point(xyz[d], da))
                      for d in dadores], bool)
    res_a = np.array([any(don[d] and d != a and puente(d, a) for d in arbol.query_ball_point(xyz[a], da))
                      for a in aceptores], bool)
    return res_d, res_a


def area_al_hueco(xyz, radios, arbol, cand, en_hueco, origen, paso, forma, sonda=None, n=PUNTOS_ESFERA):
    """La superficie accesible (Shrake y Rupley, sonda incluida: sin ella, SONDA) de cada átomo de cand que da al
    hueco: los puntos de su esfera de radio R + sonda que no tapa ningún otro átomo y cuyo nodo más cercano está en
    en_hueco (índices planos, ordenados). -> áreas en Å² (una por átomo de cand)"""
    sonda = SONDA if sonda is None else sonda
    if not len(cand):
        return np.zeros(0)
    u = esfera_unidad(n)
    r = radios[cand] + sonda
    p = (xyz[cand][:, None, :] + r[:, None, None] * u[None]).reshape(-1, 3)
    k = min(16, len(xyz))
    # solo tapa un punto un átomo a menos de su radio + sonda: más lejos no hace falta buscar (los que faltan salen con
    # d = inf y el índice len(xyz), que lleva radio 0). Lo mismo que sin el límite, un 37 % más rápido
    d, j = arbol.query(p, k=k, distance_upper_bound=float(radios.max()) + sonda)
    d, j = d.reshape(len(p), k), j.reshape(len(p), k)
    libre = ((d - np.append(radios, 0.0)[j] - sonda) >= -1e-6).all(axis=1)
    nodo = np.rint((p - origen) / paso).astype(int)
    dentro = np.all((nodo >= 0) & (nodo < np.array(forma)), axis=1)
    plano = np.zeros(len(p), np.int64)
    plano[dentro] = np.ravel_multi_index(tuple(nodo[dentro].T), forma)
    pos = np.searchsorted(en_hueco, plano)
    en = dentro & (pos < len(en_hueco)) & (en_hueco[np.minimum(pos, len(en_hueco) - 1)] == plano)
    cuenta = (libre & en).reshape(len(cand), n).sum(axis=1)
    return 4 * np.pi * r ** 2 * cuenta / n


def bocas_y_encierro(hueco3, disolvente3, accesible3, paso):
    """Del hueco de una región en un recorte de la rejilla (con 2 nodos de margen: np.roll da la vuelta) y lo de
    fuera (disolvente3: el disolvente y la franja del recorte): (número de bocas: las regiones conexas de sus nodos
    con una cara a lo de fuera, área de boca en Å²: esas caras / CARAS_POR_AREA · paso², encierro: caras a la pared
    (lo no accesible) / todas sus caras hacia fuera de él)"""
    boca, pared, todas = np.zeros(hueco3.shape, bool), 0, 0
    caras_boca = 0
    for eje in range(3):
        for s in (1, -1):
            vecino_dis = np.roll(disolvente3, s, axis=eje)
            vecino_acc = np.roll(accesible3, s, axis=eje)
            vecino_hueco = np.roll(hueco3, s, axis=eje)
            fuera = hueco3 & ~vecino_hueco
            caras_boca += int((fuera & vecino_dis).sum())
            pared += int((fuera & ~vecino_acc).sum())
            todas += int(fuera.sum())
            boca |= hueco3 & vecino_dis
    _, n = ndimage.label(boca, structure=np.ones((3, 3, 3), bool))
    area = caras_boca * float(paso[0] * paso[1]) / CARAS_POR_AREA
    return n, area, pared / todas if todas else np.nan


def forma_puntos(xyz):
    """(radio de giro, anisotropía relativa κ² = 1 - 3·(λ1λ2 + λ2λ3 + λ3λ1) / (λ1 + λ2 + λ3)²: 0 una esfera, 1 una
    línea) de los puntos"""
    if len(xyz) < 2:
        return np.nan, np.nan
    c = xyz - xyz.mean(axis=0)
    lam = np.clip(np.linalg.eigvalsh(c.T @ c / len(xyz)), 0, None)
    s = lam.sum()
    if s <= 0:
        return 0.0, np.nan
    return float(np.sqrt(s)), float(1 - 3 * (lam[0] * lam[1] + lam[1] * lam[2] + lam[2] * lam[0]) / s ** 2)


def enterramiento(ocupado3, origen, paso, xyz, largo=LARGO_RAYOS, n=DIRECCIONES_RAYOS, maximo=MAX_PUNTOS_RAYOS):
    """La fracción media de n rayos de largo Å que chocan con algún nodo ocupado, en hasta `maximo` puntos (repartidos
    por igual entre los de xyz)"""
    if not len(xyz):
        return np.nan
    xyz = xyz[::max(1, int(np.ceil(len(xyz) / maximo)))]
    u = esfera_unidad(n)
    pasos = np.arange(1, int(np.ceil(largo / paso.min())) + 1) * paso.min()
    choca = np.zeros((len(xyz), n), bool)
    forma = np.array(ocupado3.shape)
    for t in pasos:
        nodo = np.rint((xyz[:, None, :] + t * u[None] - origen) / paso).astype(int)
        dentro = np.all((nodo >= 0) & (nodo < forma), axis=-1)
        nodo = np.clip(nodo, 0, forma - 1)
        choca |= dentro & ocupado3[nodo[..., 0], nodo[..., 1], nodo[..., 2]]
    return float(choca.mean())


def descriptores_region(amp, acc, dis, ocupado3, prof, pared, arbol, origen, paso, forma):
    """Cómo es el hueco de una región en un frame (COLUMNAS_FASE2): amp, sus índices planos; acc y dis, las máscaras
    planas; pared: {"xyz", "radios", "polar", "kd", "residuo", "carga_res", "don", "acep", "hs"} de los átomos de la
    pared (don, acep, hs: tipos_hbond). Los dadores que dan al hueco (ellos o uno de sus H) y los aceptores, y
    cuántos no tienen pareja en la pared en este frame (con_pareja): los que solo puede llenar el agua o un
    ligando"""
    nada = [np.nan] * len(COLUMNAS_FASE2)
    hueco = np.sort(amp[acc[amp]])
    if not len(hueco):
        return nada
    xyz, radios = pared["xyz"], pared["radios"]
    pts = origen + np.column_stack(np.unravel_index(hueco, forma)) * paso
    cand = atomos_del_borde(xyz, radios, pts, tolerancia=SONDA + float(paso.max()))
    areas = area_al_hueco(xyz, radios, arbol, cand, hueco, origen, paso, forma)
    area = float(areas.sum())
    polar = float(areas[pared["polar"][cand]].sum()) if len(cand) else 0.0
    kd = pared["kd"][cand] if len(cand) else np.zeros(0)
    con_kd = ~np.isnan(kd) & (areas > 0)
    hidropatia = float((areas[con_kd] * kd[con_kd]).sum() / areas[con_kd].sum()) if areas[con_kd].sum() else np.nan
    carga = float(sum(pared["carga_res"].get(int(r), 0.0) for r in set(pared["residuo"][cand[areas > 0]].tolist())))
    en_cara = np.zeros(len(xyz), bool)
    en_cara[cand[areas > 0]] = True
    hs = pared["hs"]
    h_cara = (np.where(hs >= 0, en_cara[np.maximum(hs, 0)], False)).any(axis=1)
    dadores = np.flatnonzero(pared["don"] & (en_cara | h_cara))
    aceptores = np.flatnonzero(pared["acep"] & en_cara)
    par_d, par_a = con_pareja(dadores, aceptores, xyz, pared["don"], pared["acep"], hs, arbol)
    # Fuera: el disolvente y la franja del recorte (lo accesible a <= RECORTE de él). La región del bolsillo sale de
    # las máscaras de bolsillo, que no tienen esa franja: con solo el disolvente, su hueco casi nunca lo tocaba y no
    # se veía ninguna boca. Dentro: el hueco del bolsillo propiamente
    fuera = dis | (acc & (prof <= RECORTE))
    dentro = hueco[~fuera[hueco]]
    if len(dentro):
        p_dentro = prof[dentro]
        idx = np.column_stack(np.unravel_index(dentro, forma))
        lo, hi = np.maximum(idx.min(axis=0) - 2, 0), np.minimum(idx.max(axis=0) + 3, forma)
        caja = tuple(slice(a, b) for a, b in zip(lo, hi))
        hueco3 = np.zeros(tuple(hi - lo), bool)
        hueco3[tuple((idx - lo).T)] = True
        n_bocas, area_boca, encierro = bocas_y_encierro(hueco3, fuera.reshape(forma)[caja],
                                                        acc.reshape(forma)[caja], paso)
        xyz_dentro = origen + idx * paso
        rg, aniso = forma_puntos(xyz_dentro)
        enterrado = enterramiento(ocupado3, origen, paso, xyz_dentro)
        prof_max, prof_media = float(p_dentro.max()), float(p_dentro.mean())
    else:
        n_bocas, area_boca, encierro, rg, aniso, enterrado, prof_max, prof_media = 0, 0.0, np.nan, np.nan, np.nan, \
            np.nan, 0.0, 0.0
    return [area, polar, area - polar, (area - polar) / area if area else np.nan, hidropatia, carga, prof_max,
            prof_media, n_bocas, area_boca, encierro, rg, aniso, enterrado, len(dadores), len(aceptores),
            int((~par_d).sum()), int((~par_a).sum())]


############ FASE 3: EL AGUA Y LOS IONES DE CADA BOLSILLO ###########

MAX_RMSD_AGUA = agua_md.MAX_RMSD  # Å: el frame del trozo (con agua) ajustado al de la completa: si no casa, sin agua
ESTABLE = 0.5                # un agua que está en el bolsillo en esta parte de los frames (con agua) o más: estable
# CAPA_SUPERFICIE (arriba, con el margen de la rejilla): la capa de disolvente junto a la proteína con la que se compara
# el agua de un bolsillo (la densidad por el volumen del hueco no llega a 1 ni en un bolsillo bien hidratado: la capa
# pegada a los átomos, donde no cabe un oxígeno, cuenta en el volumen)
COLUMNAS_FASE3 = ["waters", "water_density", "ions"]


def en_conjunto(planos, conjunto):
    """Qué índices planos están en conjunto (ordenado)"""
    if not len(conjunto) or not len(planos):
        return np.zeros(len(planos), bool)
    pos = np.searchsorted(conjunto, planos)
    return (pos < len(conjunto)) & (conjunto[np.minimum(pos, len(conjunto) - 1)] == planos)


def residencia(presencia, ns_frame=None):
    """Cuánto se quedan las aguas en un bolsillo: presencia, por frame, los ids de las aguas dentro (None: un frame
    sin agua). -> {"distintas", "estables" (en >= ESTABLE de los frames con agua), "media", "max" (frames seguidos,
    y en ns con el tiempo entre frames)}. Los tramos, de frames analizados seguidos: con stride, una salida y vuelta
    entre dos frames no se ve"""
    con = [p for p in presencia if p is not None]
    tramos, actual, frames_de = [], {}, {}
    for p in list(presencia) + [None]:
        ahora = set() if p is None else {int(x) for x in p}
        for w in list(actual):
            if w not in ahora:
                tramos.append(actual.pop(w))
        for w in ahora:
            actual[w] = actual.get(w, 0) + 1
            frames_de[w] = frames_de.get(w, 0) + 1
    if not tramos:
        return {"distintas": 0, "estables": 0, "media": None, "max": None, "media_ns": None, "max_ns": None}
    media, maximo = float(np.mean(tramos)), int(max(tramos))
    return {"distintas": len(frames_de), "estables": sum(1 for n in frames_de.values() if n >= ESTABLE * len(con)),
            "media": round(media, 2), "max": maximo,
            "media_ns": round(media * ns_frame, 4) if ns_frame else None,
            "max_ns": round(maximo * ns_frame, 4) if ns_frame else None}


# ---- Fase 4: cuándo está abierto, fusiones y divisiones, correlaciones entre bolsillos ----

ABRE = MIN_VOL_BOLSILLO      # Å³ de bolsillo (encerrado) en su región: se abre (cabe un agua, su tamaño)
CIERRA = MIN_VOL_FRAME       # Å³: se cierra al bajar de esto (el mínimo de una región de un frame). Entre los
                             # dos sigue como estaba: un bolsillo en el umbral no se abre y se cierra en cada frame
COLUMNAS_FASE4 = ["pieces", "merged"]


def configurar(**valores):
    """Los valores del motor para este análisis (las opciones de pockets: --grid-step, --probe...): los que se dan,
    en las claves de DEFECTOS o abre y cierra; los demás, los de por defecto. Sin abre o cierra, los tamaños mínimos (como
    por defecto). Rehace lo que sale de ellos (MARGEN, TOLERANCIA_BORDE). Los procesos con fork los heredan. -> los
    valores puestos, o ValueError si no tienen sentido juntos"""
    global PASO, SONDA, SONDA_GRANDE, RECORTE, MIN_VOL_FRAME, MIN_VOL_BOLSILLO, FRECUENCIA_AMPLIADA, ABRE, CIERRA
    global MARGEN, TOLERANCIA_BORDE
    otras = set(valores) - set(DEFECTOS) - {"abre", "cierra"}
    if otras:
        raise TypeError(f"configurar: {', '.join(sorted(otras))}")
    v = {k: float(DEFECTOS[k] if valores.get(k) is None else valores[k]) for k in DEFECTOS}
    v["abre"] = float(v["min_vol_bolsillo"] if valores.get("abre") is None else valores["abre"])
    v["cierra"] = float(v["min_vol_frame"] if valores.get("cierra") is None else valores["cierra"])
    if v["sonda_grande"] <= v["sonda"]:
        raise ValueError(f"the large probe ({v['sonda_grande']:g} Å) has to be larger than the probe "
                         f"({v['sonda']:g} Å)")
    if v["cierra"] > v["abre"]:
        raise ValueError(f"the volume to close ({v['cierra']:g} Å³) can not be larger than the one to open "
                         f"({v['abre']:g} Å³)")
    PASO, SONDA, SONDA_GRANDE, RECORTE = v["paso"], v["sonda"], v["sonda_grande"], v["recorte"]
    MIN_VOL_FRAME, MIN_VOL_BOLSILLO, FRECUENCIA_AMPLIADA = v["min_vol_frame"], v["min_vol_bolsillo"], \
        v["frecuencia_ampliada"]
    ABRE, CIERRA = v["abre"], v["cierra"]
    MARGEN, TOLERANCIA_BORDE = margen_rejilla(SONDA_GRANDE), PASO
    return v
Z_975 = 1.959964             # el cuantil 0,975 de la normal (el intervalo del 95 % de una correlación, con Fisher)


def histeresis(valores, abre=None, cierra=None):
    """Abierto en cada frame con dos umbrales: se abre al llegar a abre y se cierra al bajar de cierra (sin ellos,
    ABRE y CIERRA). Entre los dos, como en el frame anterior. Al principio, hasta el primer frame que decide, abierto
    si el primero está más cerca de abre que de cierra (empezar cerrado dejaba cerrado siempre un bolsillo de 25 Å³
    en todos los frames)"""
    abre = ABRE if abre is None else abre
    cierra = CIERRA if cierra is None else cierra
    v = np.asarray(valores, float)
    decide = np.where(v >= abre - 1e-9, 1, np.where(v < cierra - 1e-9, 0, -1))
    ultimo = np.maximum.accumulate(np.where(decide >= 0, np.arange(len(v)), -1)) if len(v) else np.zeros(0, int)
    inicial = bool(len(v)) and v[0] >= (abre + cierra) / 2 - 1e-9
    return np.where(ultimo >= 0, decide[np.maximum(ultimo, 0)] == 1, inicial)


def tiempos_de_vida(abierto, ns_frame=None):
    """Cuánto dura abierto y cerrado: tramos de frames seguidos, en frames y en ns con el tiempo entre frames. El
    primer y el último tramo los cortan el principio y el final del análisis y cuentan como son. -> {"apertura_media",
    "cierre_medio", "cierre_max", "cierres" (veces que se cierra), y "..._ns" de los tres primeros}"""
    a = np.asarray(abierto, bool)
    abiertos = cerrados = np.zeros(0, int)
    if len(a):
        inicios = np.concatenate([[0], np.flatnonzero(a[1:] != a[:-1]) + 1]).astype(int)
        largos = np.diff(np.concatenate([inicios, [len(a)]]))
        abiertos, cerrados = largos[a[inicios]], largos[~a[inicios]]
    res = {"apertura_media": round(float(abiertos.mean()), 2) if len(abiertos) else None,
           "cierre_medio": round(float(cerrados.mean()), 2) if len(cerrados) else None,
           "cierre_max": int(cerrados.max()) if len(cerrados) else None,
           "cierres": int(np.sum(a[:-1] & ~a[1:]))}
    for k in ("apertura_media", "cierre_medio", "cierre_max"):
        res[k + "_ns"] = round(res[k] * ns_frame, 4) if ns_frame and res[k] is not None else None
    return res


def piezas_y_fusiones(bol, forma, estrictas, de_bolsillo, minimo):
    """Las regiones de bolsillo de un frame (las partes conexas de su máscara, vecinos por cara) en cada región
    seguida: estrictas, los índices planos de la región del mapa de cada una; de_bolsillo, si es un bolsillo (un sitio
    no se junta con nadie: puede ser el mismo sitio que un bolsillo); minimo, los nodos de una parte en una región para
    contarla (MIN_VOL_FRAME). -> ([en cuántas partes está cada región], [(k, l): dos bolsillos en una misma parte])"""
    etiquetas = ndimage.label(bol.reshape(forma))[0].ravel()
    partes = []
    for est in estrictas:
        en = etiquetas[est]
        u, n = np.unique(en[en > 0], return_counts=True)
        partes.append(set(u[n >= minimo].tolist()))
    juntos = [(k, m) for k in range(len(partes)) for m in range(k + 1, len(partes))
              if de_bolsillo[k] and de_bolsillo[m] and partes[k] & partes[m]]
    return [len(x) for x in partes], juntos


def autocorrelacion(x):
    """La autocorrelación de una serie en cada desfase (0 a n - 1, con la FFT), o None si no cambia"""
    x = np.asarray(x, float)
    if len(x) < 2 or np.ptp(x) == 0:
        return None
    x = x - x.mean()
    n = len(x)
    f = np.fft.rfft(x, 2 * n)
    acf = np.fft.irfft(f * np.conj(f))[:n]
    return acf / acf[0]


def n_efectivo(rx, ry):
    """Los frames independientes de la correlación de dos series, de sus autocorrelaciones (Bretherton et al. 1999,
    la de Bayley y Hammersley): n / (1 + 2 Σ (1 - k/n) ρx(k) ρy(k)), sumando hasta el primer desfase en que el
    producto deja de ser positivo"""
    n = len(rx)
    p = rx[1:] * ry[1:]
    hasta = int(np.argmax(p <= 0)) if (p <= 0).any() else len(p)
    k = np.arange(1, hasta + 1)
    return float(min(n, n / (1 + 2 * ((1 - k / n) * p[:hasta]).sum())))


def correlaciones(series):
    """La correlación de Pearson del volumen de cada par de regiones (series: el volumen por frame de cada una) con
    su N efectivo y su intervalo del 95 % (Fisher, con ese N; None con N <= 3) -> [(k, m, r, n_efectivo, (bajo,
    alto))]; los pares con una serie que no cambia no salen"""
    acf = [autocorrelacion(s) for s in series]
    res = []
    for k in range(len(series)):
        for m in range(k + 1, len(series)):
            if acf[k] is None or acf[m] is None:
                continue
            r = float(np.clip(np.corrcoef(series[k], series[m])[0, 1], -1.0, 1.0))
            ne = n_efectivo(acf[k], acf[m])
            ic = None
            if ne > 3 and abs(r) < 1:
                z, d = np.arctanh(r), Z_975 / np.sqrt(ne - 3)
                ic = (round(float(np.tanh(z - d)), 3), round(float(np.tanh(z + d)), 3))
            res.append((k, m, round(r, 3), round(ne, 1), ic))
    return res


def medir_frame(acc, bol, dis, planos, voxel, origen, paso, forma, pared, pes, agua_f=None, de_bolsillo=None):
    """Cada región en un frame, de sus máscaras (planas): planos = [(índices planos de la región ampliada, de la
    estricta)]; pared: los átomos de la pared (descriptores_region), pes: los pesados de la proteína entre ellos;
    agua_f: {"o": nodos planos de los O del agua, "o_id": sus residuos, "ion": nodos de los iones, "ion_nombre"} en
    este frame, o None (sin agua); de_bolsillo: si cada región es un bolsillo o un sitio (None: todas bolsillos) ->
    ([(hueco accesible en la ampliada, en la estricta, lo que es bolsillo, fracción expuesta) + COLUMNAS_FASE2 +
    COLUMNAS_FASE3 + COLUMNAS_FASE4 (en cuántas partes está, con cuántos bolsillos se junta; NaN en un sitio)],
    [átomos pesados de la proteína del borde, índices en pes], [(ids de las aguas en el hueco, nombres de los iones
    en el hueco), o None sin agua], (aguas, volumen en Å³) de la capa de disolvente de CAPA_SUPERFICIE junto a la
    proteína (la referencia del agua de los bolsillos) o None, [(k, l): bolsillos juntos en este frame])"""
    ocupado3 = rasterizar(pared["xyz"], pared["radios"], origen, paso, forma)
    prof = ndimage.distance_transform_edt(~dis.reshape(forma), sampling=paso).ravel()
    arbol = cKDTree(pared["xyz"])
    xyz_pes, radios_pes = pared["xyz"][pes], pared["radios"][pes]
    filas, bordes, extras = [], [], []
    superficie = None
    if agua_f is not None:
        # la capa junto a la proteína (y los ligandos): con --lipids wall los lípidos son pared, pero el agua junto a
        # ellos no es la referencia (en 7BW1, el 72 % de la capa entraba solo por los lípidos)
        lip = pared.get("lipido")
        junto = ocupado3 if lip is None or not np.any(lip) else \
            rasterizar(pared["xyz"][~lip], pared["radios"][~lip], origen, paso, forma)
        capa = (dis.reshape(forma) & (ndimage.distance_transform_edt(~junto, sampling=paso) <= CAPA_SUPERFICIE)) \
            .ravel()
        en_capa = agua_f["o"][agua_f["o"] >= 0]
        superficie = (int(capa[en_capa].sum()), int(capa.sum()) * voxel)
    de_bolsillo = [True] * len(planos) if de_bolsillo is None else list(de_bolsillo)
    piezas, juntos = piezas_y_fusiones(bol, forma, [est for _, est in planos], de_bolsillo,
                                       int(np.ceil(MIN_VOL_FRAME / voxel - 1e-9)))
    for k, (amp, est) in enumerate(planos):
        a_amp = acc[amp]
        n_acc = int(a_amp.sum())
        fila = [n_acc * voxel, int(acc[est].sum()) * voxel, int(bol[amp].sum()) * voxel,
                int((a_amp & dis[amp]).sum()) / n_acc if n_acc else 0.0]
        fila += descriptores_region(amp, acc, dis, ocupado3, prof, pared, arbol, origen, paso, forma)
        if agua_f is None:
            fila += [np.nan] * len(COLUMNAS_FASE3)
            extras.append(None)
        else:
            hueco = np.sort(amp[a_amp])
            dentro_o = en_conjunto(agua_f["o"], hueco)
            dentro_i = en_conjunto(agua_f["ion"], hueco)
            n_o = int(dentro_o.sum())
            fila += [n_o, n_o / (n_acc * voxel * DENSIDAD_AGUA) if n_acc else np.nan, int(dentro_i.sum())]
            extras.append((agua_f["o_id"][dentro_o], [agua_f["ion_nombre"][i] for i in np.flatnonzero(dentro_i)]))
        fila += [piezas[k], sum(1 for par in juntos if k in par) if de_bolsillo[k] else np.nan]
        filas.append(tuple(fila))
        if n_acc:
            pts = origen + np.column_stack(np.unravel_index(amp[a_amp], forma)) * paso
            bordes.append(atomos_del_borde(xyz_pes, radios_pes, pts))
        else:
            bordes.append(np.zeros(0, int))
    return filas, bordes, extras, superficie, juntos


def agua_en_frame(agua, vars_trozo, k, imagen, ca_completa, origen, paso, forma):
    """El agua y los iones de un frame en la rejilla del motor (agua_md.frame: en el marco de la completa, con cada
    imagen cerca de la proteína) -> ({"o", "o_id", "ion", "ion_nombre"} con los nodos planos, rmsd del ajuste)"""
    fr = agua_md.frame(agua, vars_trozo, k, imagen, ca_completa)
    return ({"o": nodos_planos(fr["o"], origen, paso, forma), "o_id": np.asarray(agua["o_id"])[fr["o_idx"]],
             "ion": nodos_planos(fr["ion"], origen, paso, forma),
             "ion_nombre": [agua["ion_nombre"][j] for j in fr["ion_idx"]]}, fr["rmsd"])


def medir_trozo(tarea):
    """Un trozo de frames (para un ProcessPoolExecutor): tarea = (fichero NetCDF, [(frame, accesible, bolsillo,
    disolvente) empaquetadas], pared ({"idx": los índices de sus átomos en el fichero, "radios", "polar", "kd",
    "residuo", "carga_res"}), pes, planos, origen, paso, forma, agua, de_bolsillo) con agua None o {"trozo": {frame:
    (fichero del trozo, frame en él)}, "primeros", "molecula" (para huella.Imagen), "ca_top", "ca_sel" (los Cα en el
    top del trozo y en el fichero), "o", "o_id", "ion", "ion_nombre", "union" (los nodos de todas las regiones,
    ordenados)} y de_bolsillo el de medir_frame -> {"frames": [(frame, filas, bordes, extras, juntos)] (medir_frame),
    "densidad": las aguas en cada nodo de la unión,
    "con_agua": frames con agua, "sin_casar": frames sin ella (el ajuste no casa), "rmsd_max", "superficie": [aguas,
    volumen] de la capa junto a la proteína, sumados}"""
    from utils import leer_registro, netcdf_variables
    ruta, mascaras, pared, pes, planos, origen, paso, forma, agua, de_bolsillo = tarea
    coords = netcdf_variables(ruta)["coordinates"]
    voxel = float(np.prod(paso))
    res = {"frames": [], "densidad": np.zeros(len(agua["union"]) if agua else 0, np.int64), "con_agua": 0,
           "sin_casar": 0, "rmsd_max": 0.0, "superficie": [0, 0.0]}
    imagen, trozos = None, {}
    if agua:
        from huella import Imagen
        imagen = Imagen(agua["primeros"], agua["molecula"])
    for f, *empaquetadas in mascaras:
        acc, bol, dis = (desempaquetar(x, forma).ravel() for x in empaquetadas)
        xyz_f = np.asarray(leer_registro(coords, f), dtype=float)
        pared_f = dict(pared, xyz=xyz_f[pared["idx"]])
        agua_f = None
        if agua:
            fichero, k = agua["trozo"][f]
            if fichero not in trozos:
                trozos[fichero] = netcdf_variables(fichero)
            agua_f, rmsd = agua_en_frame(agua, trozos[fichero], k, imagen, xyz_f[agua["ca_sel"]], origen, paso,
                                         forma)
            res["rmsd_max"] = max(res["rmsd_max"], rmsd)
            if rmsd > MAX_RMSD_AGUA:
                agua_f = None
                res["sin_casar"] += 1
            else:
                res["con_agua"] += 1
                en = en_conjunto(agua_f["o"], agua["union"])
                np.add.at(res["densidad"], np.searchsorted(agua["union"], agua_f["o"][en]), 1)
        filas, bordes, extras, superficie, juntos = medir_frame(acc, bol, dis, planos, voxel, origen, paso, forma,
                                                                pared_f, pes, agua_f, de_bolsillo)
        if superficie:
            res["superficie"][0] += superficie[0]
            res["superficie"][1] += superficie[1]
        res["frames"].append((f, filas, bordes, extras, juntos))
    return res

