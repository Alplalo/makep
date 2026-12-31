# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
La huella de interacciones de un grupo (un ligando) con su entorno, de los sucesos del motor (interacciones.py): lo
que el job interactions escribe y el report enseña. Solo en los nodos (numpy).

- La imagen periódica (imagen_moleculas): cada molécula entera a la imagen más cercana al grupo, con la celda de cada
  frame (también un octaedro truncado). Las aguas conservan su identidad: no hay closest
- El resumen (resumir): una fila por interacción con su ocupación y su error por bloques, sus tramos y su vida, si
  estaba en la estructura de partida, los pares de átomos concretos, el puente salino con su puente de H, el agua
  puente con sus aguas, y el snapshot de cada escalón del umbral del report (escalones: el frame en que están a
  la vez las que se ven. El del umbral por defecto es el frame representativo) con dónde dibujar cada una
- Las repulsiones (Repulsiones): dos grupos de la misma carga a SALT_D_MAX o menos (un aviso, no un tipo)
- Lo que se entrega: el PDB del frame representativo con el esqueleto de toda la proteína (pdb_representativo), el
  de los snapshots de los demás umbrales (pdb_snapshots), el guion de PyMOL de un solo fichero (pml) y el CSV (csv)
"""

import os

import numpy as np

import interacciones as I
import utils

# El orden en que se enseñan los tipos y su nombre (en inglés, ASCII: el CSV, el .pml y el log)
NOMBRE_TIPO = {"salt_bridge": "Salt bridge", "salt_bridge_water": "Salt bridge (water-mediated)", "hbond": "H-bond",
               "water_bridge": "Water bridge", "water_bridge2": "Water bridge (2 waters)",
               "hydrophobic": "Hydrophobic", "pi_stacking": "Pi-stacking", "pi_t": "Pi-stacking (T-shaped)",
               "cation_pi": "Cation-pi", "halogen": "Halogen bond (geometric)", "metal": "Metal"}
# El color de cada tipo: el de estilo.COLORES (Okabe-Ito), el mismo en la figura, el report y PyMOL. Halógeno y
# metal, en gris oscuro: una séptima tinta ya no se distingue
COLOR_TIPO = {"salt_bridge": "D55E00", "salt_bridge_water": "D55E00", "hbond": "0072B2", "water_bridge": "56B4E9",
              "water_bridge2": "56B4E9", "hydrophobic": "009E73", "pi_stacking": "CC79A7", "pi_t": "CC79A7",
              "cation_pi": "E69F00", "halogen": "555555", "metal": "555555"}
# Lo que no se cuenta ni se dibuja si no se pide: los puentes por dos aguas (más débiles y muchos más). Están en
# summary.json y en el CSV. Lo mismo que tarjeta_interacciones.APARTE (el portal no importa este módulo)
APARTE = ("water_bridge2",)
PARTIDA = {None: None, I.NO: "no", I.SI: "yes", I.POSIBLE: "possible"}
UMBRAL = 30.0        # % de ocupación desde el que una interacción se enseña (el deslizador del report empieza ahí)
CONSERVADA = 50.0    # % de ocupación desde el que una interacción de la partida se da por conservada
# Los escalones del deslizador del umbral del report: de cada uno, su snapshot (el frame en que están a la vez las
# que se ven con ese umbral). De 5 en 5: los que dan el mismo frame se juntan, y cada snapshot de más pesa unos
# pocos KB en el HTML
PASO = 5
ESCALONES = tuple(range(0, 100, PASO))
REPULSION_MIN = 10.0  # % de frames desde el que una repulsión se avisa
MAX_PARES = 4        # pares de átomos concretos que se dan de cada interacción
MAX_AGUAS = 3        # aguas que se nombran de cada agua puente
# Los lípidos de una membrana se intercambian a lo largo de la dinámica: cada uno en su fila daba muchas filas a
# medias (y otras en cada réplica). Van juntos, una fila por tipo con este nombre en vez del de un residuo (presente
# si lo está con cualquiera), con cuántos lípidos distintos la hacen y los que más (MAX_AGUAS)
LIPIDOS = "lipids"
CERCA = 6.0          # Å del ligando: los residuos que van enteros al PDB del frame representativo
PRINCIPAL = {"N", "O", "OXT", "H", "CA", "C"}   # la cadena principal de un aminoácido


# ------------------------------------------------------------------------------------------ imagen periódica
def matriz_celda(largos, angulos):
    """Los tres vectores de la celda (filas) de sus largos y ángulos (los de un NetCDF de Amber: cell_lengths,
    cell_angles en grados), o None sin caja (largos 0)"""
    a, b, c = (float(x) for x in largos)
    if min(a, b, c) <= 0:
        return None
    al, be, ga = (np.radians(float(x)) for x in angulos)
    cx = c * np.cos(be)
    cy = c * (np.cos(al) - np.cos(be) * np.cos(ga)) / np.sin(ga)
    return np.array([[a, 0.0, 0.0], [b * np.cos(ga), b * np.sin(ga), 0.0],
                     [cx, cy, np.sqrt(max(0.0, c * c - cx * cx - cy * cy))]])


# Los 26 vectores de la red de alrededor (en celdas): las imágenes vecinas de una celda no ortogonal
_VECINAS = np.array([(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1) if (i, j, k) != (0, 0, 0)],
                    dtype=float)


class Imagen:
    """Lleva cada molécula del top, entera, a la imagen periódica más cercana a un grupo de átomos. primeros: el
    primer átomo de cada residuo (y el total al final); molecula: la de cada residuo (Quimica.cadenas)"""

    def __init__(self, primeros, molecula):
        self.primeros = np.asarray(primeros[:-1], dtype=np.int64)
        self.cuantos = np.diff(np.asarray(primeros, dtype=np.int64))
        self.molecula = np.asarray(molecula, dtype=np.int64)
        self.n_mol = int(self.molecula.max()) + 1 if len(self.molecula) else 0
        # los residuos de las moléculas de más de un residuo (la proteína; un lípido de Lipid21 son tres): solo ellos
        # tienen que elegir el residuo más cercano de su molécula. El salto de un agua o de un ion es el de su residuo
        # (ordenar los 9075 residuos de 4DST en cada frame era la mitad del tiempo)
        cuantos_mol = np.bincount(self.molecula, minlength=self.n_mol) if self.n_mol else np.zeros(0, np.int64)
        self.multi = np.nonzero(cuantos_mol[self.molecula] > 1)[0] if self.n_mol else np.zeros(0, np.int64)

    def frame(self, X, celda, grupo):
        """Las coordenadas X (n, 3) con cada molécula movida por el vector de la red que deja su residuo más cercano
        al centro de `grupo` (índices de átomos) en su imagen más cercana a ese centro. Amber escribe las moléculas
        enteras (iwrap las lleva a la caja de una en una), así que una molécula no se parte. La imagen más cercana
        de cada residuo es la de verdad también en una celda que no es ortogonal (un octaedro truncado: redondear
        las coordenadas fraccionarias no basta más allá de 0,41 a, y se mira entre las 27 imágenes de alrededor).
        celda None (sin caja): X tal cual"""
        X = np.asarray(X, dtype=np.float64)
        if celda is None:
            return X
        centro = X[grupo].mean(axis=0)
        cent = np.add.reduceat(X, self.primeros, axis=0) / self.cuantos[:, None]
        salto = -np.rint((cent - centro) @ np.linalg.inv(celda)) @ celda       # por residuo
        d = np.linalg.norm(cent + salto - centro, axis=1)
        if np.abs(celda - np.diag(np.diag(celda))).max() > 1e-6:
            # no ortogonal: la más cercana de las imágenes vecinas (si empatan, la del redondeo). Solo hace falta
            # mirarlo más allá de la mitad del vector más corto de la red: más cerca, ya es la más cercana
            vecinas = _VECINAS @ celda
            largo = np.linalg.norm(vecinas, axis=1)
            lejos = np.nonzero(d > 0.5 * largo.min() - 1e-6)[0]
            vecinas = vecinas[largo < 2.0 * d.max()]       # un vector más largo que 2 d no acerca a nadie
            if len(lejos) and len(vecinas):
                # |p + v|² - |p|² = 2 p·v + |v|²: lo que acerca (negativo) cada vector a cada residuo
                gana = 2.0 * (cent[lejos] + salto[lejos] - centro) @ vecinas.T + (vecinas * vecinas).sum(axis=1)
                k = gana.argmin(axis=1)
                mejor = gana[np.arange(len(lejos)), k] < -1e-6
                salto[lejos[mejor]] += vecinas[k[mejor]]
                d[lejos[mejor]] = np.linalg.norm(cent[lejos[mejor]] + salto[lejos[mejor]] - centro, axis=1)
        # el salto de cada molécula, el de su residuo más cercano al centro (si empatan, el primero): con un solo
        # residuo, el suyo
        de_res = salto.copy()
        m = self.multi
        if len(m):
            orden = m[np.lexsort((d[m], self.molecula[m]))]
            primero = np.ones(len(orden), dtype=bool)
            primero[1:] = self.molecula[orden][1:] != self.molecula[orden][:-1]
            de_mol = np.zeros((self.n_mol, 3))
            de_mol[self.molecula[orden][primero]] = salto[orden][primero]
            de_res[m] = de_mol[self.molecula[m]]
        return X + np.repeat(de_res, self.cuantos, axis=0)


def junto_a(X, celda, centros, grupos):
    """X con cada grupo de átomos (una molécula entera: un agua) movido por el vector de la red que deja su primer
    átomo en su imagen más cercana al más cercano de `centros` ((k, 3): los metales). celda None (sin caja): X tal
    cual. metals: closest de cpptraj elige las aguas por su imagen más cercana, pero no las mueve, y el número de
    coordinación se contaba con distancias sin imagen (junto a la cara de la celda, una de dos aguas no contaba)"""
    X = np.array(X, dtype=np.float64)
    centros = np.asarray(centros, dtype=np.float64).reshape(-1, 3)
    if celda is None or not len(grupos) or not len(centros):
        return X
    d = X[[g[0] for g in grupos]][:, None, :] - centros[None, :, :]       # (grupos, centros, 3)
    salto = -np.rint(d @ np.linalg.inv(celda)) @ celda
    mejor = np.linalg.norm(d + salto, axis=2).argmin(axis=1)
    for g, v in zip(grupos, salto[np.arange(len(grupos)), mejor]):
        X[g] += v
    return X


# ---------------------------------------------------------------------------------------------- repulsiones
class Repulsiones:
    """Dos grupos de la misma carga, uno de A y otro de B, con algún átomo cargado a `corte` Å o menos (SALT_D_MAX:
    el criterio del puente salino con el signo cambiado). No es un tipo de interacción: es un aviso"""

    def __init__(self, Q, A, B, corte):
        self.Q, self.corte = Q, float(corte)
        enA, enB = np.zeros(Q.nres, bool), np.zeros(Q.nres, bool)
        enA[list(A)] = True
        enB[list(B)] = True
        self.lados = []
        for signo in (1, -1):
            ga = [(k, i) for k, g in enumerate(Q.cargados) if g[0] * signo > 0 and enA[g[2]] for i in g[1]]
            gb = [(k, i) for k, g in enumerate(Q.cargados) if g[0] * signo > 0 and enB[g[2]] for i in g[1]]
            if ga and gb:
                self.lados.append((np.array(ga), np.array(gb)))
        self.frames = {}     # (grupo de A, grupo de B) -> frames
        self.n_frames = 0

    def frame(self, X):
        for ga, gb in self.lados:
            i, j, _ = I.pares(X[ga[:, 1]], X[gb[:, 1]], self.corte)
            for par in set(zip(ga[i, 0].tolist(), gb[j, 0].tolist())):
                self.frames.setdefault(par, []).append(self.n_frames)
        self.n_frames += 1

    def exporta(self):
        return self.frames, self.n_frames

    def importa(self, parte):
        frames, n = parte
        for par, fs in frames.items():
            self.frames.setdefault(tuple(par), []).extend(f + self.n_frames for f in fs)
        self.n_frames += n

    def series(self):
        """{(grupo de A, grupo de B): la serie 0/1 de los frames}"""
        res = {}
        for par, fs in sorted(self.frames.items()):
            s = np.zeros(self.n_frames, dtype=bool)
            s[fs] = True
            res[par] = s
        return res


# -------------------------------------------------------------------------------------------------- resumen
def rle(serie):
    """[[inicio, largo]] de los tramos seguidos de una serie 0/1 (la tira de cuándo está, compacta)"""
    ini, largos, _, _ = I.tramos(serie)
    return [[int(a), int(n)] for a, n in zip(ini, largos)]


def de_rle(tramos, n):
    """La serie 0/1 de n frames de sus tramos (rle)"""
    s = np.zeros(n, dtype=bool)
    for a, largo in tramos:
        s[a:a + largo] = True
    return s


def frame_de(P, ver, antes=None):
    """El frame en que están a la vez las interacciones que se ven (ver: cuáles de las filas de P): el de mayor suma
    de las ocupaciones de las que están en él (una del 90 % pesa el doble que una del 45 %: si dos se excluyen, gana
    la frecuente). Con empate (los frames con las mismas), `antes` si es uno de ellos (el del escalón de al lado: el
    visor no cambia de frame sin motivo) y, si no, el que más se parece a la huella de toda la dinámica (la menor
    suma de |presencia - ocupación| de todas las filas: ausentes las raras), el primero de ellos.
    P: (interacciones, frames). None sin frames, 0 sin filas"""
    if P.shape[1] == 0:
        return None
    if P.shape[0] == 0:
        return 0
    p = P.mean(axis=1)
    ver = np.asarray(ver, dtype=bool)
    juntas = (P[ver] * p[ver, None]).sum(axis=0)
    mejores = np.nonzero(juntas >= juntas.max() - 1e-9)[0]
    if antes is not None and antes in mejores:
        return int(antes)
    return int(mejores[np.argmin(np.abs(P[:, mejores] - p[:, None]).sum(axis=0))])


def escalones(P, tipos=None, umbrales=ESCALONES, defecto=UMBRAL):
    """{umbral: frame} del snapshot de cada escalón del deslizador: el frame en que están a la vez (frame_de) las
    interacciones que se ven con ese umbral, las principales (sin las de APARTE; tipos: el de cada fila de P, o None
    si todas lo son) con ocupación >= umbral (la ocupación redondeada que lleva summary.json, la que compara la
    tarjeta). Primero el del umbral por defecto (el frame representativo) y, desde él, hacia arriba y hacia abajo:
    un escalón se queda con el frame del de al lado si en él también están las suyas. Si ninguna llega al umbral,
    el frame del escalón de debajo (en el de por defecto, cuentan todas las principales). {} sin frames"""
    if P.shape[1] == 0:
        return {}
    principal = np.array([t not in APARTE for t in tipos], dtype=bool) if tipos is not None \
        else np.ones(P.shape[0], dtype=bool)
    # el mismo redondeo que lleva summary.json (_redondea): np.round cae al otro lado en el borde de un escalón
    # (2.999 de 20.000 frames: 15,0 y no 14,99), y el frame se elegía con una interacción que la tarjeta no enseña
    oc = np.array([_redondea(100.0 * v) for v in P.mean(axis=1)], dtype=float)
    us = sorted(umbrales)
    i0 = us.index(defecto) if defecto in us else 0
    res = {}
    for i in list(range(i0, len(us))) + list(range(i0 - 1, -1, -1)):
        antes = None if i == i0 else res[us[i - 1 if i > i0 else i + 1]]
        ver = principal & (oc >= us[i])
        if not ver.any():
            if antes is not None and i > i0:
                res[us[i]] = antes
                continue
            ver = principal
        res[us[i]] = frame_de(P, ver, antes)
    return res


def representativo(P, tipos=None, umbral=UMBRAL):
    """El frame representativo: el snapshot del umbral por defecto (escalones), el frame en que están a la vez las
    interacciones que se enseñan. Lo que se dibuja existe en ese frame. No es el de menor suma de |presencia -
    ocupación| de todas: con casi todas por debajo del 50 % ese era un frame sin ninguna (un ligando que sale del
    bolsillo: uno de fuera). None sin frames"""
    return escalones(P, tipos, (umbral,), umbral).get(umbral)


def encajar(X, ref, atomos):
    """Las coordenadas X superpuestas a ref por esos átomos (Kabsch): el snapshot de otro frame sobre el esqueleto
    de la proteína del frame representativo, que es el que lleva la cinta. Con menos de 3 átomos, X tal cual"""
    atomos = np.asarray(atomos, dtype=int)
    if len(atomos) < 3:
        return X
    ca, giro, cb = utils.kabsch(X[atomos], ref[atomos])
    return (X - ca) @ giro + cb


def _redondea(x, n=2):
    return None if x is None else round(float(x), n)


def _es_principal(residuo, nombres, proteina):
    return bool(nombres) and residuo in proteina and all(n in PRINCIPAL for n in nombres)


def resumir(motor, S, etiqueta, proteina=(), ns_paso=None, repulsiones=None, X=None, pasos=None, grupos=None):
    """El resumen de las interacciones del grupo A del motor (un ligando) con el B, de sus sucesos S (con la partida
    delante si la hay): {"frames", "interacciones": [...], "repulsiones": [...], "frame_representativo" (de la
    dinámica, desde 0)}. Cada interacción (de mayor a menor ocupación): tipo, residuo (etiqueta(r): 'SER A:39') y
    sus átomos (la clase de equivalentes), los del ligando, ocupación y error por bloques (puntos), partida
    ("yes", "possible", "no" o None sin partida), tramos (rle), vida, distancia media, los pares de átomos concretos
    más frecuentes y, según el tipo: "strong" (el % con el criterio estricto de un puente de H), "con_hbond", "modos"
    y "por_agua" (un puente salino: una fila con su puente de H), "aguas" (las de un agua puente, con su identidad),
    "enlazado" (un metal unido en el top), "nota" (halógeno), "partida_plip" (una hidrofóbica a 4,0 Å en la
    partida). pasos: {umbral: frame} del snapshot de cada escalón del deslizador (escalones; si no se da, se
    calcula): el del umbral por defecto es el frame representativo. X: {frame: sus coordenadas, con su imagen} de esos
    frames (o las del representativo solas), para dibujar: "rep" de cada interacción son los dos puntos entre los que
    dibujarla en el representativo, None si en ese frame no está (no se dibuja entre átomos que no se tocan), y
    "snapshots" es [{"umbrales" (los escalones que dan ese frame), "frame", "representativo" (es él: su dibujo es
    "rep") o "dibujo" ({posición de la interacción en la lista: lo mismo que "rep"}, solo de las que están en él)}].
    etiqueta: f(residuo desde 0) -> su nombre con el número del PDB. proteina: los residuos (desde 0) que son de la
    proteína. grupos: {residuo desde 0: nombre} de los que van juntos (los lípidos de una membrana: LIPIDOS): una fila
    por tipo con el nombre del grupo como "residuo", sin "atomos_res", con "lipidos" ({"n": cuántas moléculas
    distintas, "tipos": sus nombres de residuo, "lista": los que más, con su %}); "res" es el del frame
    representativo (o el que más), los pares dicen de qué residuo es cada átomo, y un puente salino no lleva lo de
    sus grupos (con_hbond, modos, por_agua: son de un par de grupos)"""
    Q, c = motor.Q, motor.c
    top = Q.top
    proteina = set(proteina)
    grupos = grupos or {}
    filas, P = I.presencia(S, "interaccion", sin_salinos=True, grupos=grupos)
    n = P.shape[1]
    de_id = {i: k for k, x in enumerate(filas) for i in x["ids"]}
    # el criterio estricto (la columna "strong") y el corte de PLIP de las hidrofóbicas, de lo guardado
    # (por la fila de la interacción: la de un grupo junta varias)
    f_st, P_st = I.presencia(I.filtrar(S, d_max=c["HBOND_STRONG_DA_MAX"], ang_min=c["HBOND_STRONG_DHA_MIN"]),
                             "interaccion", sin_salinos=True, grupos=grupos)
    strong = {de_id[x["ids"][0]]: 100.0 * float(P_st[k].mean()) if n else 0.0 for k, x in enumerate(f_st)
              if x["tipo"] == "hbond" and x["ids"][0] in de_id}
    f_pl, _ = I.presencia(I.filtrar(S, tipos=("hydrophobic",), d_max=c["HYD_PLIP_D_MAX"]), "interaccion",
                          sin_salinos=True, grupos=grupos)
    plip = {de_id[x["ids"][0]]: x["partida"] for x in f_pl if x["tipo"] == "hydrophobic" and x["ids"][0] in de_id}
    salinos = {x["id"]: x for x in I.puentes_salinos(S)}
    # los pares de átomos concretos de cada interacción
    f_at, P_at = I.presencia(S, "atomos", sin_salinos=True)
    pares = {}
    for k, x in enumerate(f_at):
        fila = de_id.get(x["ids"][0])
        if fila is not None and x["at_a"] >= 0 and x["at_b"] >= 0 and n and P_at[k].any():   # los de la dinámica
            pares.setdefault(fila, []).append((100.0 * float(P_at[k].mean()), x["at_a"], x["at_b"]))
    # Una fila de un grupo (los lípidos) junta interacciones de varias clases de átomos del ligando y de los dos
    # sentidos: su desglose por clase y por sentido, de la serie de cada interacción (id). Antes atomos_lig era la
    # clase del par más frecuente (en las demás filas, todos sus átomos) y sentido, los sentidos unidos con "/" sin
    # cuánto cada uno: el tert-butilo de NDX al 83 % salía como "C17", y las flechas, al revés
    desglose = _desglose_grupos(S, filas, de_id, f_at, P_at, Q, n) if any(x.get("grupo") for x in filas) else {}
    # los sucesos presentes de la dinámica, por fila: las aguas y lo del frame representativo
    pres = S.presentes()
    dinamica = np.ones(S.n_frames, dtype=bool)
    dinamica[S.partida] = False
    f_din = np.cumsum(dinamica) - 1                      # frame de S -> frame de la dinámica
    fila_de = np.array([de_id.get(i, -1) for i in range(len(S.tabla))] + [-1])
    fila_suceso = fila_de[pres.id] if len(pres) else np.zeros(0, int)
    en_din = dinamica[pres.frame] if len(pres) else np.zeros(0, bool)
    # el residuo de B de cada interacción (id): de qué lípido es cada suceso de una fila de un grupo
    rb_de = np.array([x["rb"] for x in S.tabla] + [-1])
    molecula = Q.cadenas() if any(x.get("grupo") for x in filas) else None
    if pasos is None:
        pasos = escalones(P, [x["tipo"] for x in filas])
    rep = pasos.get(UMBRAL)
    if X is not None and not isinstance(X, dict):
        X = {rep: X}
    X = X or {}
    # los sucesos de cada frame con snapshot, por fila: lo que está en él
    en_frame = {}
    for f in set(pasos.values()) & set(X):
        suyos = np.nonzero(en_din & (f_din[pres.frame] == f))[0] if len(pres) else np.zeros(0, int)
        en_frame[f] = {}
        for j, k in zip(suyos.tolist(), fila_suceso[suyos].tolist()):
            en_frame[f].setdefault(k, []).append(j)
    res = []
    for k, x in enumerate(filas):
        tipo = x["tipo"]
        serie = P[k]
        oc = I.ocupacion(serie)
        vida = I.vida(serie, ns_paso, hueco=c["LIFE_TOL_FRAMES"])
        mios = (fila_suceso == k) & en_din
        rb = x["rb"]
        if x.get("grupo"):
            lip = _lipidos(pres, mios, f_din, n, etiqueta, rb_de, molecula, top)
            rb = _residuo_grupo(pres, en_frame.get(rep, {}).get(k), rb_de, lip, rb)
        fila = {"tipo": tipo, "residuo": x["grupo"] if x.get("grupo") else etiqueta(rb), "res": int(rb) + 1,
                "resn": top.residuos[rb], "atomos_res": [] if x.get("grupo") else list(x["atomos_b"]),
                "atomos_lig": list(x["atomos_a"]),
                "principal": False if x.get("grupo") else _es_principal(rb, x["atomos_b"], proteina),
                "sentido": "/".join(x["sentidos"]),
                "ocupacion": _redondea(oc["ocupacion"]), "error": _redondea(oc["error"]), "meseta": oc["meseta"],
                "partida": PARTIDA[x["partida"]], "tramos": rle(serie), "n_tramos": vida["tramos"],
                "ventanas": utils.ventanas_rle(rle(serie), len(serie)),
                "vida_media": _redondea(vida["vida_media"], 6), "vida_max": _redondea(vida["vida_max"], 6),
                "censurados": vida["censurados"], "distancia": _redondea(x.get("distancia"))}
        fila["deriva"] = utils.deriva_ventanas(fila["ventanas"])
        mis_pares = sorted(pares.get(k, []), key=lambda p: (-p[0], p[1], p[2]))
        # (de un grupo, con su residuo: 'OL4@C12')
        fila["pares"] = [{"lig": Q.nombre(a), "res": (f"{etiqueta(int(Q.res[b]))}@" if x.get("grupo") else "")
                          + Q.nombre(b), "ocupacion": _redondea(o)} for o, a, b in mis_pares[:MAX_PARES]]
        if x.get("grupo") and mis_pares:
            # el ancla del 2D, la clase del par más frecuente: con la unión de todos los átomos del ligando caía en
            # medio de él. atomos_lig sigue siendo todos, como en las demás filas. Una hidrofóbica no tiene átomos
            # (es por residuo): su clase entera (antes, el átomo del par solo: el tert-butilo de NDX, "C17")
            a = mis_pares[0][1]
            clase = [nm for nm in Q.nombres_grupo(a) if not x["atomos_a"] or nm in x["atomos_a"]]
            fila["ancla_lig"] = clase or [Q.nombre(a)]
        if k in desglose:
            fila["por_atomos_lig"], fila["sentidos"] = desglose[k]
        elif x["sentidos"]:
            fila["sentidos"] = {x["sentidos"][0]: fila["ocupacion"]}
        if x.get("grupo"):
            fila["lipidos"] = {kk: v for kk, v in lip.items() if kk != "frames"}
        if tipo == "hbond":
            fila["strong"] = _redondea(strong.get(k, 0.0))
        elif tipo == "salt_bridge":
            s = None if x.get("grupo") else salinos.get(x["ids"][0])
            if s:
                fila.update(con_hbond=_redondea(s["con_hbond"]), por_agua=_redondea(s["por_agua"]),
                            modos={m: _redondea(v) for m, v in s["modos"].items()})
        elif tipo == "hydrophobic":
            fila["partida_plip"] = PARTIDA[plip.get(k, I.NO if S.partida else None)]
        elif tipo == "halogen":
            fila["nota"] = "geometric"
        elif tipo == "metal":
            fila["enlazado"] = bool(len(pres.n_a[mios]) and int(pres.n_a[mios].max()) == 1)
        if tipo in ("water_bridge", "water_bridge2", "salt_bridge_water"):
            fila.update(_aguas(pres, mios, f_din, n, etiqueta, Q))
        if rep in en_frame:
            fila["rep"] = _dibujo(motor, x, pres, en_frame[rep].get(k), X[rep], rb_de)
        res.append(fila)
    orden = sorted(range(len(res)), key=lambda k: (-res[k]["ocupacion"], res[k]["res"], res[k]["tipo"],
                                                    res[k]["atomos_res"], res[k]["atomos_lig"]))
    datos = {"frames": int(n), "interacciones": [res[k] for k in orden], "frame_representativo": rep,
             "repulsiones": [], "snapshots": []}
    for f in sorted(set(pasos.values()), key=lambda f: min(u for u in pasos if pasos[u] == f)):
        snap = {"umbrales": sorted(u for u in pasos if pasos[u] == f), "frame": f, "representativo": f == rep}
        if f != rep and f in en_frame:
            snap["dibujo"] = {}
            for pos, k in enumerate(orden):
                d = _dibujo(motor, filas[k], pres, en_frame[f].get(k), X[f], rb_de)
                if d:
                    snap["dibujo"][str(pos)] = d
        datos["snapshots"].append(snap)
    for (ga, gb), serie in (repulsiones.series() if repulsiones is not None else {}).items():
        oc = I.ocupacion(serie)
        if oc["ocupacion"] < REPULSION_MIN:
            continue
        signo, atomos_a, _ = Q.cargados[ga]
        _, atomos_b, rb = Q.cargados[gb]
        datos["repulsiones"].append({
            "residuo": etiqueta(rb), "res": int(rb) + 1, "atomos_res": [Q.nombre(i) for i in atomos_b],
            "atomos_lig": [Q.nombre(i) for i in atomos_a], "carga": "+" if signo > 0 else "-",
            "ocupacion": _redondea(oc["ocupacion"]), "error": _redondea(oc["error"]), "tramos": rle(serie)})
    datos["repulsiones"].sort(key=lambda r: (-r["ocupacion"], r["res"]))
    datos["hbonds_strong"] = puentes_estrictos(S, c, etiqueta, grupos)
    return datos


def puentes_estrictos(S, c, etiqueta, grupos=None):
    """Los puentes de H del grupo A (un ligando) con el criterio estricto (HBOND_STRONG_DA_MAX y HBOND_STRONG_DHA_MIN:
    el de hbond de cpptraj, 3,0 Å y 135°), por residuo: lo que compara makep compare entre réplicas y estados.
    {"criterio": {"dist", "angulo"}, "n_medio" (pares dador-aceptor distintos por frame), "n_sd", "n_error" (el de la
    media por bloques) y "meseta", "frames_con_puente" (% de los frames con alguno), "residuos": [{"residuo",
    "ocupacion" (% de los frames con algún puente estricto con ese residuo), "error" (puntos), "meseta"}] de más a
    menos}. Con los que hay entre dos grupos de carga opuesta (en la huella son parte de su puente salino): aquí
    cuenta todo puente de H, como en cpptraj. De lo guardado (I.filtrar), sin releer la trayectoria. Los residuos de
    grupos (los lípidos de una membrana), juntos con el nombre del grupo"""
    St = I.filtrar(S, d_max=c["HBOND_STRONG_DA_MAX"], ang_min=c["HBOND_STRONG_DHA_MIN"])
    f_res, P_res = I.presencia(St, "residuo", grupos=grupos or {})
    series = {}   # por residuo de B: con cualquiera de los de A (un ligando es uno solo)
    for k, x in enumerate(f_res):
        if x["tipo"] == "hbond" and P_res[k].any():
            nombre = x["grupo"] if x.get("grupo") else etiqueta(x["rb"])
            series[nombre] = series[nombre] | P_res[k] if nombre in series else P_res[k]
    residuos = []
    for nombre, serie in series.items():
        oc = I.ocupacion(serie)
        residuos.append({"residuo": nombre, "ocupacion": _redondea(oc["ocupacion"]), "error": _redondea(oc["error"]),
                         "meseta": oc["meseta"]})
    residuos.sort(key=lambda r: (-r["ocupacion"], r["residuo"]))
    f_at, P_at = I.presencia(St, "atomos")
    n = P_at[[k for k, x in enumerate(f_at) if x["tipo"] == "hbond"]].sum(axis=0).astype(int)
    err = utils.error_media_bloques(n.tolist()) if len(n) >= 2 else None
    return {"criterio": {"dist": c["HBOND_STRONG_DA_MAX"], "angulo": c["HBOND_STRONG_DHA_MIN"]},
            "n_medio": _redondea(n.mean(), 3) if len(n) else 0.0, "n_sd": _redondea(n.std(), 3) if len(n) else 0.0,
            "n_error": _redondea(err["sem"], 3) if err else None, "meseta": err["meseta"] if err else None,
            "frames_con_puente": _redondea(100.0 * float((n > 0).mean())) if len(n) else 0.0, "residuos": residuos}


def _desglose_grupos(S, filas, de_id, f_at, P_at, Q, n):
    """{fila de un grupo: ([{"atomos": la clase de equivalentes de un átomo del ligando, "ocupacion"}], {sentido:
    ocupacion})}: en qué % de los frames de la dinámica está cada clase del ligando (los tres metilos de un
    tert-butilo son una) y cada sentido (el del ligando primero: donor-acceptor, el ligando da el H) con cualquiera de
    los residuos del grupo, de mayor a menor. De los pares de átomos de cada frame (f_at, P_at: presencia "atomos"):
    una hidrofóbica es por residuo y no guarda sus átomos"""
    clases, sentidos = {}, {}
    for k, x in enumerate(f_at):
        fila = de_id.get(x["ids"][0])
        if fila is None or not filas[fila].get("grupo"):
            continue
        if x["at_a"] >= 0:
            c = tuple(Q.nombres_grupo(x["at_a"]))
            previa = clases.setdefault(fila, {}).get(c)
            clases[fila][c] = P_at[k] if previa is None else previa | P_at[k]
        sentido = S.tabla[x["ids"][0]]["sentido"]
        if sentido:
            previa = sentidos.setdefault(fila, {}).get(sentido)
            sentidos[fila][sentido] = P_at[k] if previa is None else previa | P_at[k]
    res = {}
    for fila in set(clases) | set(sentidos):
        oc = {c: _redondea(100.0 * float(v.mean())) if n else 0.0 for c, v in clases.get(fila, {}).items()}
        oc_s = {s: _redondea(100.0 * float(v.mean())) if n else 0.0 for s, v in sentidos.get(fila, {}).items()}
        res[fila] = ([{"atomos": list(c), "ocupacion": oc[c]} for c in sorted(oc, key=lambda c: (-oc[c], c))],
                     {s: oc_s[s] for s in sorted(oc_s, key=lambda s: (-oc_s[s], s))})
    return res


def _aguas(pres, mios, f_din, n, etiqueta, Q):
    """Las aguas de un agua puente, con su identidad (el residuo de su O en el top): cuántas distintas lo hacen y las
    que más, con el % de los frames de la dinámica en que es ella"""
    frames = {}
    for col in (pres.agua, pres.agua2):
        for w, f in zip(col[mios].tolist(), f_din[pres.frame[mios]].tolist()):
            if w >= 0:
                frames.setdefault(int(Q.res[w]), set()).add(f)
    orden = sorted(frames, key=lambda r: (-len(frames[r]), r))
    return {"n_aguas": len(frames),
            "aguas": [{"agua": etiqueta(r), "res": r + 1, "ocupacion": _redondea(100.0 * len(frames[r]) / max(1, n))}
                      for r in orden[:MAX_AGUAS]]}


def _lipidos(pres, mios, f_din, n, etiqueta, rb_de, molecula, top):
    """Los lípidos de una fila de un grupo (sus sucesos de la dinámica, mios): {"n": cuántas moléculas distintas la
    hacen (en Lipid21 un lípido son tres residuos: cola, cabeza, cola), "tipos": los nombres de sus residuos, "lista":
    los lípidos que más, cada uno con sus residuos que la hacen ('PA3/OL4') y el % de los frames de la dinámica en
    que es él (MAX_AGUAS), "frames": {residuo: frames}}"""
    frames = {}
    for r, f in zip(rb_de[pres.id[mios]].tolist(), f_din[pres.frame[mios]].tolist()):
        frames.setdefault(int(r), set()).add(f)
    de = {}   # molécula -> (sus residuos, sus frames)
    for r, fs in frames.items():
        m = molecula[r] if molecula is not None else r
        de.setdefault(m, ([], set()))[0].append(r)
        de[m][1].update(fs)
    orden = sorted(de.values(), key=lambda x: (-len(x[1]), min(x[0])))
    return {"n": len(de), "tipos": sorted({top.residuos[r] for r in frames}),
            "lista": [{"lipido": "/".join(etiqueta(r) for r in sorted(rs)), "res": min(rs) + 1,
                       "ocupacion": _redondea(100.0 * len(fs) / max(1, n))} for rs, fs in orden[:MAX_AGUAS]],
            "frames": frames}


def grupos_lipidos(etiquetas, receptor, nombres):
    """{residuo desde 0: LIPIDOS} de los residuos de B (receptor) que son lípidos de una membrana (nombres: los del
    top, topologia.Top.lipidos, vacío sin membrana)"""
    nombres = set(nombres)
    return {r: LIPIDOS for r in receptor if etiquetas[r] in nombres}


def cadena_numero(Q, r, numeracion, moleculas):
    """(cadena, número) del residuo r (desde 0) en los PDB del job (el representativo y los snapshots): los de
    _lineas_pdb. moleculas: Q.cadenas()"""
    cadena, numero, _ = _cadena_numero(r, Q.top, numeracion, moleculas[r], bool(Q.agua[r]))
    return cadena, numero


def _residuo_grupo(pres, suyos, rb_de, lip, defecto):
    """El residuo con que se da una fila de un grupo: el de su suceso del frame representativo (el que se dibuja) o, si
    en él no está, el que más la hace"""
    if suyos:
        j = np.asarray(suyos)
        return int(rb_de[pres.id[j[np.argmin(pres.d[j])]]])
    orden = sorted(lip["frames"], key=lambda r: (-len(lip["frames"][r]), r))
    return orden[0] if orden else int(defecto)


def _centro(X, atomos):
    return X[list(atomos)].mean(axis=0)


def _dibujo(motor, x, pres, suyos, X, rb_de=None):
    """Dónde dibujar la interacción en un frame (el representativo o el snapshot de otro umbral), con sus coordenadas
    X: {"presente": True, "a", "b" (los dos puntos: el átomo de cada lado en ese frame, el centro del anillo o el del
    grupo cargado), "at_a", "at_b" (los nombres de esos átomos, None en un centro), "agua" y "agua2" (el O de cada
    agua del puente) y, de una fila de un grupo (los lípidos), "res_b": el residuo de B en ese frame}. suyos: sus
    sucesos presentes en ese frame (índices de pres). None si en ese frame no está: no se dibuja (entre su par de
    átomos más frecuente era una línea larga a ninguna parte)"""
    if not suyos:
        return None
    Q = motor.Q
    tipo = x["tipo"]
    # el suceso más corto de ese frame, y sus grupos (en una fila de un grupo, cada suceso es de un residuo)
    j = np.asarray(suyos)
    j = j[np.argmin(pres.d[j])]
    _, ga, gb = motor.claves[int(pres.id[j])]
    gira = motor.claves[int(pres.id[j])][0].endswith("_ba")
    d = {"presente": True, "at_a": None, "at_b": None}
    if x.get("grupo") and rb_de is not None:
        d["res_b"] = int(rb_de[pres.id[j]]) + 1
    if tipo in ("pi_stacking", "pi_t"):
        d.update(a=_centro(X, motor.anillos[ga]), b=_centro(X, motor.anillos[gb]))
    elif tipo == "cation_pi":   # con _ba el catión es de A
        cat, ani = (ga, gb) if gira else (gb, ga)
        pc, pa = _centro(X, Q.centro_cargado[cat]), _centro(X, motor.anillos[ani])
        d.update(a=pc if gira else pa, b=pa if gira else pc)
    else:
        a, b = int(pres.at_a[j]), int(pres.at_b[j])
        for campo, col in (("agua", pres.agua), ("agua2", pres.agua2)):
            if col[j] >= 0:
                d[campo] = X[int(col[j])]
                d["res_" + campo] = int(Q.res[int(col[j])]) + 1
        if a < 0 or b < 0:
            return None
        d.update(a=X[a], b=X[b], at_a=Q.nombre(a), at_b=Q.nombre(b))
    for campo in ("a", "b", "agua", "agua2"):
        if campo in d:
            d[campo] = [round(float(v), 3) for v in d[campo]]
    return d


# ------------------------------------------------------------------------------------- lo que se entrega
def principales(filas):
    """Las interacciones que se cuentan y se dibujan: todas menos las de APARTE"""
    return [x for x in filas if x["tipo"] not in APARTE]


def arriba(filas, umbral=UMBRAL):
    """Las que se enseñan: las principales con ocupación >= umbral (las de la frase de la tarjeta del report)"""
    return [x for x in principales(filas) if x["ocupacion"] >= umbral]


def filas_figura(filas, maximo, umbral=UMBRAL):
    """Las filas de la figura de la huella: las que se enseñan (arriba), `maximo` como mucho. Si ninguna llega al
    umbral, las 10 primeras principales"""
    return arriba(filas, umbral)[:maximo] or principales(filas)[:10]


MAX_ATOMOS = 3        # átomos de cada lado en la etiqueta de una fila de la figura


def etiquetas_figura(filas, nombre_residuo=str):
    """La etiqueta de cada fila de la figura de la huella: su tipo, su residuo (nombre_residuo: cómo se escribe) y los
    átomos de este. Con otra fila del mismo tipo y residuo, también los átomos del ligando y, si la otra los tiene
    iguales a los dos lados, el papel del ligando ("as donor": los dos sentidos de un puente de H). De una lista larga,
    los MAX_ATOMOS primeros, o los que hagan falta para que dos filas no se lean igual"""
    lados = ("atomos_res", "atomos_lig")
    cuantos = [dict.fromkeys(lados, MAX_ATOMOS) for _ in filas]

    def corta(i, lado):
        atomos, n = filas[i][lado], cuantos[i][lado]
        return "/".join(atomos[:n]) + ("..." if len(atomos) > n else "")

    def etiqueta_fila(i, x):
        t = f"{NOMBRE_TIPO[x['tipo']].replace('Pi', 'π').replace('pi', 'π')}  {nombre_residuo(x['residuo'])}"
        t += f" ({corta(i, 'atomos_res')})" if x["atomos_res"] else ""
        otras = [f for j, f in enumerate(filas) if j != i and (f["tipo"], f["residuo"]) == (x["tipo"], x["residuo"])]
        if otras and x["atomos_lig"]:
            t += f" with {corta(i, 'atomos_lig')}"
            if x.get("sentido") and any(all(f[lado] == x[lado] for lado in lados) for f in otras):
                t += f" as {x['sentido'].split('-')[0]}"  # el sentido da primero el papel del ligando
        return t
    while True:
        textos = [etiqueta_fila(i, x) for i, x in enumerate(filas)]
        faltan = {(i, lado) for i, a in enumerate(filas) for j, b in enumerate(filas) for lado in lados
                  if i != j and textos[i] == textos[j] and a[lado] != b[lado] and cuantos[i][lado] < len(a[lado])}
        if not faltan:
            return textos
        for i, lado in faltan:
            cuantos[i][lado] += 1


SUFIJOS_RESULTADOS = ("_events.npz", "_representative.pdb", "_snapshots.pdb", "_interactions.pml",
                      "_interactions.csv")
SUFIJOS_FIGURA = ("_fingerprint.png", "_fingerprint.pdf", "_2d.png", "_2d.pdf")


def quitar_ficheros(base, resultados, plots, al_final=None):
    """Borra los ficheros de un ligando (base: su ficha como nombre de fichero) de la carpeta de resultados y su
    figura de la de plots: los que se borraron. Por su nombre exacto: los de 9LI no son los de 9LI#2 (9LI_2_...). Con
    al_final (una lista) no borra nada: los añade a ella, para que el job los borre cuando acabe bien"""
    rutas = [os.path.join(resultados, base + s) for s in SUFIJOS_RESULTADOS] \
        + [os.path.join(plots, f"interactions_{base}{s}") for s in SUFIJOS_FIGURA]
    rutas = [ruta for ruta in rutas if os.path.isfile(ruta)]
    if al_final is not None:
        al_final += rutas
        return []
    for ruta in rutas:
        os.remove(ruta)
    return rutas


def sobran(base, resultados, plots, ficheros):
    """Los ficheros de un ligando que quedaron de un análisis anterior y este ya no da (ficheros: los de ahora, de
    summary.json): el PDB de los snapshots y la figura del diagrama 2D (PNG y PDF)"""
    rutas = []
    if not ficheros.get("snapshots"):
        rutas.append(os.path.join(resultados, base + "_snapshots.pdb"))
    if not ficheros.get("figura_2d"):
        rutas += [os.path.join(plots, f"interactions_{base}_2d{ext}") for ext in (".png", ".pdf")]
    return [r for r in rutas if os.path.isfile(r)]


def _cadena_numero(r, top, numeracion, molecula, es_agua):
    """(cadena, número, código de inserción) de un residuo (desde 0) para el PDB: los del PDB de partida (numbering.txt)
    o, si no los tiene (un cap, un ion o un agua de la caja, un proyecto sin build), el número del top en la cadena
    'W' (aguas) o 'X' (lo demás; sin numeración ninguna, la letra de su molécula)"""
    clave = utils.clave_pdb(r + 1, top.residuos[r], numeracion)
    if clave and ":" in clave:
        cadena, num = clave.split(":", 1)
        codigo = ""
        if num and not num[-1].isdigit() and num[-1] != "-":
            num, codigo = num[:-1], num[-1]
        try:
            return (cadena or " ")[:1], int(num), codigo
        except ValueError:
            pass
    if es_agua:
        return "W", (r + 1) % 10000, ""
    return ("X" if numeracion else "ABCDEFGHIJKLMNOPQRSTUV"[molecula % 22]), (r + 1) % 10000, ""


def pdb_representativo(Q, X, ligando, proteina, numeracion, filas, titulo=""):
    """(texto del PDB, {residuo desde 0: (cadena, número)}) del frame representativo: el ligando entero, los residuos
    a CERCA Å de él y los de sus interacciones enteros (sin los H unidos a C), las aguas de sus puentes en ese frame y
    el esqueleto (N, CA, C, O) de toda la proteína, para dibujarla en cinta. ligando: sus residuos (desde 0);
    proteina: los residuos de la proteína; filas: las interacciones de resumir (con "rep"); titulo: de qué son
    ('interactions of 9LI A:201')"""
    top = Q.top
    proteina = set(proteina)
    lig = [i for r in ligando for i in range(top.primeros[r], top.primeros[r + 1])]
    pesados = np.nonzero(Q.pesado & ~Q.agua[Q.res])[0]
    lig_pes = [i for i in lig if Q.z[i] > 1]
    i, _, _ = I.pares(X[pesados], X[lig_pes], CERCA)
    enteros = set(Q.res[pesados[i]].tolist()) | {x["res"] - 1 for x in filas} | set(ligando)
    aguas = {x["rep"][k] - 1 for x in filas if x.get("rep") for k in ("res_agua", "res_agua2") if k in x["rep"]}
    lineas = ["REMARK   makep: representative frame of the " + (titulo or "interactions"),
              "REMARK   Whole: the ligand, the residues around it and the waters of its bridges. Of the rest of the",
              "REMARK   protein, the backbone only"]
    atomos, donde = _lineas_pdb(Q, X, enteros | aguas, set(ligando) | aguas, proteina, numeracion, proteina)
    return "\n".join(lineas + atomos + ["END"]) + "\n", donde


def residuos_snapshot(filas, snap):
    """(los residuos que van enteros, las aguas) del PDB del snapshot de otro umbral, desde 0: los de las
    interacciones que se ven con el menor de sus umbrales (las principales con esa ocupación o más, estén o no en ese
    frame) y los de las que están en él (su "dibujo": también las de APARTE), y las aguas de sus puentes"""
    desde = min(snap["umbrales"])
    dibujo = snap.get("dibujo") or {}
    # (de una fila de un grupo, el lípido que la hace en ese snapshot, res_b, no el del representativo, "res")
    residuos = {x["res"] - 1 for x in principales(filas) if x["ocupacion"] >= desde and "lipidos" not in x} \
        | {filas[int(pos)]["res"] - 1 for pos in dibujo if "lipidos" not in filas[int(pos)]} \
        | {d["res_b"] - 1 for d in dibujo.values() if "res_b" in d}
    aguas = {d[k] - 1 for d in dibujo.values() for k in ("res_agua", "res_agua2") if k in d}
    return residuos, aguas


def texto_umbrales(umbrales, paso=PASO):
    """'30 to 45 %' o '30 %', o '0 to 10 and 50 to 95 %' si no son seguidos: los escalones de un snapshot"""
    tramos = []
    for u in sorted(umbrales):
        if tramos and u == tramos[-1][1] + paso:
            tramos[-1][1] = u
        else:
            tramos.append([u, u])
    return " and ".join(f"{a:g}" if a == b else f"{a:g} to {b:g}" for a, b in tramos) + " %"


def pdb_snapshots(Q, modelos, ligando, proteina, numeracion, titulo=""):
    """El PDB de los snapshots de los demás umbrales, un MODEL cada uno: el ligando, los residuos de las interacciones
    que se ven con ese umbral y las aguas de sus puentes en ese frame (sin el resto de la proteína: su esqueleto va
    una vez, en el PDB del frame representativo, y cada snapshot viene superpuesto a él). modelos: [(de qué es:
    'thresholds 0 to 10 %, frame 12, 0.3 ns', X, residuos enteros, aguas)]. ASCII"""
    lineas = ["REMARK   makep: snapshots of the " + (titulo or "interactions") + " for the other thresholds",
              "REMARK   One MODEL per snapshot: the frame where the interactions shown with it are together.",
              "REMARK   The ligand, the residues of those interactions and the waters of their bridges, superposed on",
              "REMARK   the protein backbone of the representative frame (the one of the default threshold)"]
    for n, (que, X, residuos, aguas) in enumerate(modelos, 1):
        atomos, _ = _lineas_pdb(Q, X, set(residuos) | set(ligando) | set(aguas), set(ligando) | set(aguas), proteina,
                                numeracion)
        lineas += [f"MODEL     {n:4d}", f"REMARK   {que}"] + atomos + ["ENDMDL"]
    return "\n".join(lineas + ["END"]) + "\n"


def _lineas_pdb(Q, X, enteros, con_h, proteina, numeracion, esqueleto=()):
    """(las líneas ATOM y HETATM, {residuo desde 0: (cadena, número)}) de los residuos de `enteros` (todos sus átomos
    menos los H unidos a C, que solo llevan los de `con_h`: el ligando y las aguas) y de los de `esqueleto` que no
    están en enteros (solo N, CA, C y O), con las coordenadas X. proteina: los residuos que van como ATOM"""
    top = Q.top
    moleculas = Q.cadenas()
    lineas, donde, serial = [], {}, 0
    for r in range(Q.nres):
        if not (r in enteros or r in esqueleto):
            continue
        cadena, numero, codigo = _cadena_numero(r, top, numeracion, moleculas[r], bool(Q.agua[r]))
        donde[r] = (cadena, numero)
        registro = "ATOM  " if r in proteina else "HETATM"
        for a in range(top.primeros[r], top.primeros[r + 1]):
            z, nombre = int(Q.z[a]), top.nombres[a].strip()
            if z < 1:   # un punto extra del agua
                continue
            if r not in enteros and nombre not in ("N", "CA", "C", "O"):
                continue
            if z == 1 and r not in con_h and any(Q.z[v] == 6 for v in top.vecinos[a]):
                continue
            serial += 1
            elemento = _SIMBOLO.get(z, "X")
            campo = f" {nombre:<3}" if len(nombre) < 4 and len(elemento) == 1 else f"{nombre:<4}"[:4]
            lineas.append(f"{registro}{serial % 100000:5d} {campo} {top.residuos[r][:3]:>3} {cadena}{numero:4d}"
                          f"{codigo or ' '}   {X[a, 0]:8.3f}{X[a, 1]:8.3f}{X[a, 2]:8.3f}  1.00  0.00          "
                          f"{elemento.upper():>2}")
    return lineas, donde


_SIMBOLO = {1: "H", 5: "B", 6: "C", 7: "N", 8: "O", 9: "F", 11: "Na", 12: "Mg", 14: "Si", 15: "P", 16: "S", 17: "Cl",
            19: "K", 20: "Ca", 25: "Mn", 26: "Fe", 27: "Co", 28: "Ni", 29: "Cu", 30: "Zn", 34: "Se", 35: "Br",
            42: "Mo", 53: "I"}


def _rgb(h):
    return [round(int(h[i:i + 2], 16) / 255.0, 3) for i in (0, 2, 4)]


def _nombre_pml(texto):
    return "".join(ch if ch.isalnum() else "_" for ch in texto).strip("_")


def pml(pdb, filas, donde, ligando, titulo, umbral=UMBRAL):
    """El guion de PyMOL de un solo fichero (el PDB va dentro): el frame representativo con cada interacción de
    ocupación >= umbral que está en ese frame como una línea de puntos entre sus dos átomos (o el centro del anillo),
    del color de su tipo y más gruesa cuanta más ocupación, con su % al lado; un grupo por tipo, para encenderlos y
    apagarlos. Las que no están en ese frame (sin "rep") no se dibujan: van en un comentario. ligando: sus
    residuos (desde 0); donde: {residuo: (cadena, número)} de pdb_representativo. ASCII"""
    L = [f"# makep: {titulo}",
         f"# Representative frame: the one where the interactions present in {umbral:g} % of the frames or more are",
         "# together (the frequent ones first).",
         f"# Dashes: colour = type, thickness = occupancy, label = % of the frames. Below {umbral:g} % not drawn.",
         "# Run: pymol this_file.pml   (no other file needed)",
         "reinitialize", "python", "from pymol import cmd", 'cmd.read_pdbstr("""' + pdb + '""", "complex")',
         "python end", "hide everything", "bg_color white", "set ray_opaque_background, 0", "set dash_gap, 0.25",
         "set dash_length, 0.35", "set dash_round_ends, 1", "set label_size, 14", "set label_color, black",
         "set label_font_id, 7", "set float_labels, 1", "set stick_radius, 0.18", "set cartoon_transparency, 0.55",
         "set ray_shadows, 0", "set antialias, 2", "set valence, 0", "set label_outline_color, white"]
    for tipo, color in COLOR_TIPO.items():
        L.append(f"set_color makep_{tipo}, {_rgb(color)}")

    def sele(r):
        cadena, numero = donde[r]
        return f"(chain {cadena} and resi {numero})" if numero >= 0 else f"(chain {cadena} and resi \\{numero})"
    vis = [x for x in filas if x["ocupacion"] >= umbral and x.get("rep") and x["res"] - 1 in donde]
    for x in filas:
        if x["ocupacion"] >= umbral and not x.get("rep") and x["tipo"] not in APARTE:
            L.append(f"# Not in this frame (not drawn): {NOMBRE_TIPO[x['tipo']]} {x['residuo']} "
                     f"({round(x['ocupacion'])} %)")
    lig = " or ".join(sele(r) for r in ligando if r in donde) or "none"
    L.append(f"select ligand, {lig}")
    cerca = sorted({x["res"] - 1 for x in vis})
    L.append("select contacts, " + (" or ".join(sele(r) for r in cerca) or "none"))
    L += ["show cartoon, polymer", "color grey80, polymer and elem C",
          "show sticks, ligand and not (elem H and neighbor elem C)",
          "show sticks, contacts and not (polymer and name N+C+O) and not (elem H and neighbor elem C)",
          "color 0xF2C14E, ligand and elem C", "show spheres, contacts and not polymer and not elem C+N+O+S+H+P",
          "set sphere_scale, 0.4", "color atomic, (ligand or contacts) and not elem C"]
    for x in vis:      # la cadena principal de un residuo, solo si la interacción es con ella
        if x["principal"]:
            L.append(f"show sticks, {sele(x['res'] - 1)} and name N+CA+C+O+H")
    grupos = {}
    for n, x in enumerate(vis):
        rep = x["rep"]
        nom = _nombre_pml(f"{x['tipo']}_{x['resn']}{donde[x['res'] - 1][1]}_{n}")
        puntos = []
        for lado, punto in (("a", rep["a"]), ("w", rep.get("agua")), ("v", rep.get("agua2")), ("b", rep["b"])):
            if punto is None:
                continue
            ps = f"p{n}{lado}"
            L.append(f"pseudoatom {ps}, pos={[round(v, 3) for v in punto]}")
            L.append(f"hide everything, {ps}")
            puntos.append(ps)
            grupos.setdefault("anchor_points", []).append(ps)
            if lado in ("w", "v"):
                r = rep.get("res_agua" if lado == "w" else "res_agua2")
                if r and r - 1 in donde:
                    L.append(f"show spheres, {sele(r - 1)} and elem O")
        for j in range(len(puntos) - 1):
            tramo = nom if len(puntos) == 2 else f"{nom}_{j + 1}"
            L.append(f"distance {tramo}, {puntos[j]}, {puntos[j + 1]}")
            L.append(f"hide labels, {tramo}")
            L.append(f"color makep_{x['tipo']}, {tramo}")
            L.append(f"set dash_radius, {round(0.04 + 0.12 * x['ocupacion'] / 100.0, 3)}, {tramo}")
            grupos.setdefault(_nombre_pml(NOMBRE_TIPO[x["tipo"]]), []).append(tramo)
        medio = [round((a + b) / 2, 2) for a, b in zip(rep["a"], rep["b"])]
        L.append(f'pseudoatom pct_{n}, pos={medio}, label="{round(x["ocupacion"])} %"')
        grupos.setdefault("percent_labels", []).append(f"pct_{n}")
    for g, lista in grupos.items():
        L.append(f"group {g}, {' '.join(lista)}")
    L += ['label contacts and name CB and polymer, "%s%s" % (resn, resi)',
          'label contacts and name CA and resn GLY, "%s%s" % (resn, resi)',
          "orient ligand or contacts", "zoom ligand or contacts, 3", "set label_position, (0, 1.0, 4)"]
    if grupos.get("percent_labels"):
        L += ["set label_position, (0, 0, 4), pct_*", "set label_size, 11, pct_*"]
    L += ["clip slab, 60", "deselect",
          "# for a figure:  png figure.png, width=2400, height=1800, dpi=300, ray=1"]
    return "\n".join(L) + "\n"


COLUMNAS_CSV = ("type", "residue", "residue_atoms", "ligand_atoms", "occupancy_pct", "error_pct", "in_start",
                "stretches", "mean_life_ns", "max_life_ns", "mean_distance_A", "strong_hbond_pct",
                "salt_bridge_with_hbond_pct", "waters")


def csv(filas):
    """La tabla de las interacciones (todas, sin umbral) en CSV, una por línea, en ASCII"""
    def celda(v):
        if v is None:
            return ""
        t = str(v)
        return '"' + t.replace('"', '""') + '"' if any(ch in t for ch in ',"\n') else t
    lineas = [",".join(COLUMNAS_CSV)]
    for x in filas:
        aguas = " ".join(f"{a['agua']} ({a['ocupacion']:g}%)" for a in x.get("aguas", []))
        if x.get("n_aguas", 0) > len(x.get("aguas", [])):
            aguas += f" and {x['n_aguas'] - len(x['aguas'])} more"
        lineas.append(",".join(celda(v) for v in (
            NOMBRE_TIPO[x["tipo"]], x["residuo"],
            (f"{x['lipidos']['n']} lipids ({' '.join(x['lipidos']['tipos'])})" if x.get("lipidos")
             else "/".join(x["atomos_res"])), "/".join(x["atomos_lig"]),
            x["ocupacion"], x["error"], x["partida"], x["n_tramos"], x["vida_media"], x["vida_max"], x["distancia"],
            x.get("strong"), x.get("con_hbond"), aguas)))
    return "\n".join(lineas) + "\n"
