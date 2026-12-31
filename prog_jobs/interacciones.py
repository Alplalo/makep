# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Motor de interacciones no covalentes: un grupo A de residuos frente a un grupo B (un ligando y la proteína, una cadena
y otra), o dentro de un grupo (B = None). Es una biblioteca para los jobs de los nodos: nada visible para el usuario
sale de aquí todavía. (Motor de interacciones)

- La química (Quimica) se percibe una vez de la topología: enlaces, elementos y los H que hay, sin nombres de residuo
  ni de átomo (los vecinos, sin contar metales). Dadores (N y O con H), aceptores (utils.aceptor_hbond), grupos
  cargados con su carga formal (carboxilato, fosfato, sulfato y sulfonato por sus O terminales sin H, tiolato,
  fenolato, hidroxamato, amonio, guanidinio y amidinio, imidazolio, sulfonio), C apolares, anillos aromáticos (5 o 6
  átomos sp2, planos en la referencia y con 4n+2 electrones π), C-X de halógeno, metales (utils.Z_METALES) y aguas
  (utils.AGUAS). comprobar_cargas dice los residuos cuya carga formal percibida no es la de sus cargas parciales.
- La identidad de cada átomo (Quimica.grupo): los átomos equivalentes son los que el grafo del residuo no distingue
  (el refinamiento de colores de Morgan) y que además un automorfismo lleva uno en otro sin cambiar la quiralidad de
  ningún centro (los dos O de un carboxilato, NH1 y NH2 de una Arg, los O terminales de un fosfato monoéster, los
  dos lados de un anillo que gira, los de un ligando simétrico). Una interacción se cuenta por clase de equivalentes
  y cada suceso guarda el átomo concreto. En los puentes de H y las aguas puente, los O terminales de un grupo oxo
  (carboxilato, fosfato, sulfato) aceptan como uno aunque no sean equivalentes (Quimica.grupo_hb: los dos O no
  puente de un fosfodiéster). Los H nunca son identidad: de un dador, el H de mayor ángulo de ese frame.
- La geometría, por frame, con numpy: los pares candidatos con scipy.spatial.cKDTree o, sin scipy (en los nodos no
  siempre está), con una rejilla de celdas (pares_rejilla). Coordenadas ya con su imagen (autoimage): no se mira
  la celda periódica.
- Todos los umbrales están en UMBRALES (una tabla, con su uso y su referencia: la del expediente de criterios).
  Cada suceso guarda la geometría medida y si cumple el criterio (cumple), y se guardan candidatos más allá del
  criterio (un puente de H hasta 3,9 Å y 90°, un par iónico hasta 6 Å): otro criterio, más estricto o más laxo, se
  aplica después (filtrar) sin releer la trayectoria.
- Los sucesos (Sucesos) se guardan compactos (guardar, cargar) y de ellos salen la ocupación con su error por
  bloques (ocupacion), los tramos y la vida con tolerancia de huecos (tramos, cerrar_huecos, vida), las
  correlaciones (phi, correlaciones), la diferencia entre dos conjuntos (delta) y la fila de cada puente salino con
  su puente de H y su modo (puentes_salinos).
"""

import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import utils  # noqa: E402

try:
    from scipy.spatial import cKDTree
except ImportError:  # sin scipy: pares_rejilla
    cKDTree = None

from umbrales import UMBRALES  # noqa: E402  (la tabla de umbrales, también para el portal)

# Radios de van der Waals de Bondi (J. Phys. Chem. 1964, 68, 441), por número atómico: el corte del enlace de halógeno
RADIOS_BONDI = {1: 1.20, 6: 1.70, 7: 1.55, 8: 1.52, 9: 1.47, 16: 1.80, 17: 1.75, 35: 1.85, 53: 1.98}
# Lo que no es un criterio de makep: cómo miden otros programas, solo para comparar el motor con ellos con sus mismos
# números (tests/unit.py). Con su valor de aquí, el motor hace lo de UMBRALES
OTROS = {
    "SALT_MODE": "atomos",        # "centros": entre los centros de carga (PLIP)
    "PI_NC_MAX": None,            # ángulo de la normal con la línea de centros, en vez del desplazamiento (ProLIF)
    "CATPI_OFFSET_MAX": None,     # desplazamiento del catión sobre el plano del anillo, en vez del cono (PLIP)
    "XB_D_MAX": None,             # un corte fijo de X···A, en vez de la suma de radios (PLIP)
    "XB_XAY_EXIGE": False,        # exigir el ángulo en el aceptor del enlace de halógeno (PLIP)
}
# PLIP 3.0.1 (plip/basic/config.py) y ProLIF 2.2.3 (prolif/interactions): lo que cambia frente a UMBRALES y OTROS
JUEGOS = {
    "makep": {},
    "plip": {"TOPO_MIN_BONDS": 1, "HBOND_DA_MAX": 4.1, "HBOND_DHA_MIN": 100.0, "HBOND_HAX_MIN": None,
             "SALT_MODE": "centros", "SALT_D_MAX": 5.5, "HYD_D_MAX": 4.0, "PI_PAR_OFFSET_MAX": 2.0, "PI_T_D_MAX": 5.5,
             "PI_T_ANG_MIN": 60.0, "CATPI_OFFSET_MAX": 2.0, "CATPI_THETA_MAX": None, "XB_D_MAX": 4.0,
             "XB_CXA_MIN": 135.0, "XB_XAY_EXIGE": True, "METAL_D_MAX": 3.0, "METAL_D_MAX_SR": 3.0,
             "METAL_D_MAX_BA": 3.0, "WATER_ORDER_MAX": 1},
    "prolif": {"TOPO_MIN_BONDS": 1, "HBOND_DHA_MIN": 130.0, "HBOND_HAX_MIN": None, "SALT_D_MAX": 4.5,
               "PI_PAR_ANG_MAX": 35.0, "PI_NC_MAX": 33.0, "PI_T_D_MAX": 6.5, "CATPI_D_MAX": 4.5,
               "CATPI_THETA_MAX": 30.0, "XB_D_MAX": 3.5, "XB_CXA_MIN": 130.0, "WATER_ORDER_MAX": 1},
}
TIPOS = ("hbond", "salt_bridge", "salt_bridge_water", "hydrophobic", "pi_stacking", "pi_t", "cation_pi", "halogen",
         "metal", "water_bridge", "water_bridge2", "contact")
TIPOS_DEFECTO = tuple(t for t in TIPOS if t != "contact")
# tipos que se guardan por par de residuos (por átomos serían muchos y no dicen más)
POR_RESIDUO = ("hydrophobic", "contact")
MAX_PASOS = 20000  # pasos de la búsqueda de un automorfismo: si no sale antes, los dos átomos no se juntan
# cumple: 0, un candidato guardado que no pasa el criterio; 1, lo pasa; 2, "possible": en la estructura de partida, un
# dador que rota (OH, NH3+, SH) o un agua, solo por distancia (sus H los puso tleap sin mirar el entorno)
NO, SI, POSIBLE = 0, 1, 2


def criterios(juego="makep", **cambios):
    """{constante: valor} de UMBRALES (y OTROS) con los cambios de un juego (JUEGOS) y los que se pasen"""
    c = {k: v[0] for k, v in UMBRALES.items()}
    c.update(OTROS)
    c.update(JUEGOS[juego])
    desconocidos = set(cambios) - set(c)
    if desconocidos:
        raise KeyError(f"unknown thresholds: {', '.join(sorted(desconocidos))}")
    c.update(cambios)
    return c


# ------------------------------------------------------------------------------------- identidad de los átomos
def _colores(ats, vec, z, dentro, fijo=None):
    """Colores de Weisfeiler-Lehman de los átomos de un residuo: {átomo: color}. De partida, el elemento y los vecinos
    de fuera del residuo (un O unido a un metal no es el otro O); después, el color y los de los vecinos, hasta que no
    se parte más. Dos átomos equivalentes tienen el mismo color (al revés no siempre). fijo: un átomo con color
    propio"""
    color = {i: (z[i], tuple(sorted(v for v in vec[i] if v not in dentro)), i == fijo) for i in ats}
    n = 0
    while True:
        nombres = {c: k for k, c in enumerate(sorted(set(color.values()), key=repr))}
        color = {i: nombres[c] for i, c in color.items()}
        if len(nombres) == n:
            return color
        n = len(nombres)
        color = {i: (color[i], tuple(sorted(color[v] for v in vec[i] if v in dentro))) for i in ats}


def _quiral(vecinos, ref):
    """Signo del volumen de los 4 vecinos de un centro, en ese orden (0: plano, o no tiene 4)"""
    if ref is None or len(vecinos) != 4:
        return 0
    p = ref[list(vecinos)]
    v = float(np.linalg.det(p[1:] - p[0]))
    return 0 if abs(v) < 0.1 else (1 if v > 0 else -1)


def _automorfismo(a, b, vec, color, dentro, ref):
    """Un automorfismo del residuo que lleva el átomo a al b y conserva la quiralidad de cada centro de 4 vecinos en
    la referencia (así no junta los dos O de un fosfodiéster ni los dos metilos de una Val: cambiarlos es invertir
    un centro): {átomo: imagen} o None. Búsqueda en profundidad desde a, con los colores para podar"""
    orden, padre, vistos = [a], {a: None}, {a}
    for u in orden:  # el orden de visita: a lo ancho desde a (solo su componente; lo demás no se mueve)
        for v in vec[u]:
            if v in dentro and v not in vistos:
                vistos.add(v)
                padre[v] = u
                orden.append(v)
    imagen, usados, pasos = {}, set(), [0]

    def bien(u):  # la quiralidad de u y de sus vecinos ya puestos del todo
        for c in [u] + [v for v in vec[u] if v in dentro]:
            if len(vec[c]) != 4 or c not in imagen:
                continue
            if any(v in dentro and v in vistos and v not in imagen for v in vec[c]):
                continue
            de = [imagen.get(v, v) for v in vec[c]]
            s = _quiral(vec[c], ref)
            if s and s != _quiral(de, ref):
                return False
        return True

    def poner(k):
        if k == len(orden):
            return True
        u = orden[k]
        candidatos = [b] if k == 0 else [v for v in vec[imagen[padre[u]]] if v in dentro]
        for v in candidatos:
            pasos[0] += 1
            if pasos[0] > MAX_PASOS:
                return False
            if v in usados or color[v] != color[u]:
                continue
            if any(w in imagen and imagen[w] not in vec[v] for w in vec[u] if w in dentro):
                continue
            imagen[u] = v
            usados.add(v)
            if bien(u) and poner(k + 1):
                return True
            del imagen[u]
            usados.discard(v)
        return False

    limite = sys.getrecursionlimit()
    sys.setrecursionlimit(max(limite, len(orden) + 200))
    try:
        return dict(imagen) if poner(0) else None
    finally:
        sys.setrecursionlimit(limite)


def equivalentes(ats, vec, z, ref=None):
    """Los grupos de átomos equivalentes de un residuo: {átomo: representante (el de índice menor de su grupo)}.
    Equivalentes = un automorfismo del grafo del residuo (con los enlaces a otros residuos fijos) lleva uno en otro
    conservando la quiralidad (con ref, las coordenadas de referencia; sin ella, solo el grafo). Se buscan para los
    átomos pesados, y los H salen de esos automorfismos"""
    ats = list(ats)
    dentro = set(ats)
    color = _colores(ats, vec, z, dentro)
    rep = {i: i for i in ats}

    def raiz(i):
        while rep[i] != i:
            rep[i] = rep[rep[i]]
            i = rep[i]
        return i

    clases = {}
    for i in ats:
        if z[i] > 1:
            clases.setdefault(color[i], []).append(i)
    for miembros in clases.values():
        for k, m in enumerate(miembros[1:], start=1):
            for r in miembros[:k]:
                if raiz(r) == raiz(m):
                    break
                # antes de buscar: con r marcado y con m marcado, los colores tienen que repartirse igual
                if sorted(_colores(ats, vec, z, dentro, r).values()) != sorted(_colores(ats, vec, z, dentro,
                                                                                         m).values()):
                    continue
                s = _automorfismo(r, m, vec, color, dentro, ref)
                if s:
                    for u, v in s.items():
                        ru, rv = raiz(u), raiz(v)
                        if ru != rv:
                            rep[max(ru, rv)] = min(ru, rv)
                    break
    return {i: raiz(i) for i in ats}


def _anillos(vec, z, atomos_res):
    """Anillos de 5 o 6 átomos pesados dentro de un residuo: [[índices en orden]]"""
    pes = [i for i in atomos_res if z[i] > 1 and len([v for v in vec[i] if z[v] > 1]) >= 2]
    conj, vistos, res = set(pes), set(), []
    for ini in pes:
        pila = [(ini, [ini])]
        while pila:
            act, cam = pila.pop()
            for v in vec[act]:
                if v not in conj:
                    continue
                if v == ini and len(cam) in (5, 6):
                    clave = frozenset(cam)
                    if clave not in vistos:
                        vistos.add(clave)
                        res.append(list(cam))
                elif v not in cam and len(cam) < 6 and v > ini:
                    pila.append((v, cam + [v]))
    return res


class Quimica:
    """Lo que hace falta de cada átomo, de los enlaces de la topología. top: topologia.Top (o algo con z, vecinos,
    residuos, primeros, residuo_de, nombres y enlaces); ref: coordenadas (n, 3) de referencia, para la planaridad de
    los anillos y la quiralidad de las equivalencias; azufre: los S con H dan y los tioéteres y tiolatos aceptan
    (apagado: HBOND_S_DA_MAX es opcional)"""

    def __init__(self, top, ref=None, azufre=False, plano=None):
        z, vec = top.z, top.vecinos
        n = len(z)
        metales = utils.Z_METALES
        ref = None if ref is None else np.asarray(ref, dtype=float)
        plano = UMBRALES["RING_PLANAR_MAX"][0] if plano is None else plano
        self.top = top
        self.z = np.array(z)
        self.res = np.array(top.residuo_de)
        self.nres = len(top.residuos)
        self.pesado = self.z > 1
        # los vecinos sin contar metales: el N de una His unido a un Zn de MCPB.py sigue teniendo 3
        nm = [[v for v in vec[i] if z[v] not in metales] for i in range(n)]
        hs = [[v for v in nm[i] if z[v] == 1] for i in range(n)]
        self.nm, self.hs = nm, hs
        self.con_metal = np.array([any(z[v] in metales for v in vec[i]) for i in range(n)], dtype=bool)
        # aguas: por su nombre (utils.AGUAS) o por composición (un O con dos H y nada más; un punto extra no cuenta)
        self.agua = np.zeros(self.nres, dtype=bool)
        for r in range(self.nres):
            zs = sorted(z[i] for i in range(top.primeros[r], top.primeros[r + 1]) if z[i] > 0)
            self.agua[r] = top.residuos[r] in utils.AGUAS or zs == [1, 1, 8]
        # dadores: cada N u O con H (el H que hay es lo que distingue HID de HIE, o GLH de GLU), con sus H en una tabla
        dadores = (7, 8, 16) if azufre else (7, 8)
        self.azufre = azufre
        self.don = np.array([i for i in range(n) if z[i] in dadores and hs[i]], dtype=int)
        self.don_h = np.full((len(self.don), 4), -1, dtype=int)
        for k, i in enumerate(self.don.tolist()):
            self.don_h[k, :min(4, len(hs[i]))] = hs[i][:4]
        self.dh = np.array([(i, h) for i in self.don.tolist() for h in hs[i]], dtype=int).reshape(-1, 2)
        # aceptores: O, y los N de utils.aceptor_hbond (no un amonio, una amida ni el N unido a un metal). El F no
        self.aceptor = np.array([z[i] in (7, 8) and utils.aceptor_hbond(z, vec, i) for i in range(n)], dtype=bool)
        if azufre:  # tioéter y tiolato (Met SD, Cys SG sin H)
            self.aceptor |= np.array([z[i] == 16 and len(vec[i]) <= 2 and not hs[i] for i in range(n)], dtype=bool)
        # dadores que rotan: un OH, un SH, un amonio y una amina neutra. En la partida sus H son los de la plantilla de
        # tleap, así que ahí cuentan solo por distancia ("possible"). Los de geometría fija (amida, Arg, Trp, His), no
        amina = [z[i] == 7 and (len(nm[i]) == 4 or (len(nm[i]) == 3 and self.aceptor[i])) for i in range(n)]
        self.rota = np.array([bool(hs[i]) and (z[i] in (8, 16) or amina[i]) for i in range(n)], dtype=bool)
        self.polar = np.isin(self.z, (7, 8))
        # C apolar: unido solo a C o H (la regla de PLIP): el C de un C-Cl, de un C-O o de un C-N no
        self.hidrofobo = np.array([z[i] == 6 and all(z[v] in (1, 6) for v in nm[i]) for i in range(n)], dtype=bool)
        self.metal = np.isin(self.z, sorted(metales))
        self.coordina = np.isin(self.z, (7, 8, 16)) & ~np.array([z[i] == 7 and len(nm[i]) >= 4 for i in range(n)],
                                                                dtype=bool)
        self._anillos_aromaticos(ref, plano)
        self._grupos_cargados()
        # C-X de un halógeno (el F no: sin hueco sigma útil)
        self.cx = np.array([(nm[i][0], i) for i in range(n) if z[i] in (17, 35, 53) and len(nm[i]) == 1
                            and z[nm[i][0]] == 6], dtype=int).reshape(-1, 2)
        # los vecinos pesados de cada átomo polar en una tabla (hasta 4, -1 si no hay): el ángulo en el aceptor. Un
        # agua no tiene (sus H no cuentan): a un agua aceptora no se le aplica
        self.pesados4 = np.full((n, 4), -1, dtype=int)
        for i in range(n):
            if z[i] in (7, 8, 9, 16):
                x = [v for v in nm[i] if z[v] > 1][:4]
                self.pesados4[i, :len(x)] = x
        # los H de cada N u O en una tabla (hasta 4, -1 si no hay): el ángulo de un dador con un agua
        self.h4 = np.full((n, 4), -1, dtype=int)
        for i in range(n):
            if z[i] in (7, 8) and hs[i]:
                self.h4[i, :min(4, len(hs[i]))] = hs[i][:4]
        self._cerca = {}
        self._identidad(ref)

    def _anillos_aromaticos(self, ref, plano):
        """anillos (los aromáticos: 5 o 6 átomos sp2 por su número de vecinos, con 2 C o más, planos en la referencia
        y con 4n+2 electrones π contados sin órdenes de enlace), rico[k] (sin C=O exocíclico: los que valen para
        catión-π) y los O de fenolato (un O terminal en un anillo de C que solo llega a 4n+2 si ese C pone uno)"""
        top, z, vec, nm = self.top, self.top.z, self.top.vecinos, self.nm
        self.anillos, self.rico, self.fenolatos = [], [], []
        for r in range(self.nres):
            if self.agua[r] or top.primeros[r + 1] - top.primeros[r] < 5:
                continue
            for a in _anillos(vec, z, range(top.primeros[r], top.primeros[r + 1])):
                if not all((z[i] in (6, 7) and 2 <= len(nm[i]) <= 3) or (z[i] in (8, 16) and len(nm[i]) == 2)
                           for i in a):
                    continue
                if sum(z[i] == 6 for i in a) < 2:
                    continue
                if ref is not None:
                    c = ref[a] - ref[a].mean(axis=0)
                    if np.abs(c @ np.linalg.svd(c)[2][2]).max() > plano:
                        continue
                # electrones π: C, 1 (0 con un O o S terminal fuera: un C=O); N con 2 vecinos, 1; N con 3, 2 o 1
                # (pirrol o piridinio: vale si alguna asignación da 4n+2); O y S, 2
                fijo, libres, exo = 0, 0, []
                for i in a:
                    if z[i] == 6:
                        fuera = [v for v in nm[i] if v not in a and z[v] in (8, 16) and len(nm[v]) == 1]
                        exo += fuera
                        fijo += 0 if fuera else 1
                    elif z[i] == 7:
                        fijo, libres = (fijo + 1, libres) if len(nm[i]) == 2 else (fijo, libres + 1)
                    else:
                        fijo += 2
                huckel = any((fijo + 2 * k + (libres - k)) % 4 == 2 for k in range(libres + 1))
                fenolato = (not huckel and len(exo) == 1 and z[exo[0]] == 8 and len(vec[exo[0]]) == 1
                            and all(z[i] == 6 for i in a) and (fijo + 1) % 4 == 2)
                if not huckel and not fenolato:
                    continue
                if fenolato:
                    self.fenolatos.append(exo[0])
                self.anillos.append(a)
                self.rico.append((huckel and not exo) or fenolato)

    def _grupos_cargados(self):
        """cargados[k] = (signo, [átomos que llevan la carga], residuo), con clase_cargado[k], formal[k] (la carga
        formal: un fosfato con n O terminales lleva -(n - 1) y un sulfato -(n - 2)) y centro_cargado[k] (los átomos
        cuyo centro es el de la carga para catión-π). Un O con H no es terminal: un ácido protonado (GLH, ASH) no es
        un carboxilato y el O-H de un fosfato monoanión no lleva la carga"""
        top, z, vec, nm, hs = self.top, self.top.z, self.top.vecinos, self.nm, self.hs
        en_anillo = {i for a in self.anillos for i in a}
        g = []   # (signo, clase, átomos, centro, formal, átomo del residuo)
        for c in range(len(z)):
            if z[c] in (6, 15, 16):
                term = [v for v in nm[c] if z[v] == 8 and len(nm[v]) == 1]
                if z[c] == 6 and len(term) == 2 and len(nm[c]) == 3:
                    g.append((-1, "carboxilato", term, term, -1, c))
                elif z[c] == 15 and len(term) >= 2:
                    g.append((-1, "fosfato", term, term, -(len(term) - 1), c))
                elif z[c] == 16 and len(term) >= 3:
                    g.append((-1, "sulfato", term, term, -(len(term) - 2), c))
            if z[c] == 16 and len(vec[c]) == 1 and z[vec[c][0]] == 6:       # tiolato (CYM), sin metal enlazado
                g.append((-1, "tiolato", [c], [c], -1, c))
            if c in self.fenolatos:
                g.append((-1, "fenolato", [c], [c], -1, c))
            if z[c] == 16 and len(vec[c]) == 3 and all(z[v] == 6 for v in vec[c]):   # sulfonio (la SAM)
                g.append((1, "sulfonio", [c], [c], 1, c))
            if z[c] == 8 and len(vec[c]) == 1 and z[vec[c][0]] == 7:        # hidroxamato: O terminal en un N
                nit = vec[c][0]
                if nit not in en_anillo and len(nm[nit]) == 3 \
                        and sum(z[v] == 8 and len(nm[v]) == 1 for v in nm[nit]) == 1:    # con dos, un nitro
                    g.append((-1, "hidroxamato", [c], [c], -1, c))
            if z[c] == 7 and len(nm[c]) == 4:                                # amonio (sin H, cuaternario)
                g.append((1, "amonio", [c], [c], 1, c))
            if z[c] == 6 and len(nm[c]) == 3 and c not in en_anillo:        # guanidinio, amidinio
                ns = [v for v in nm[c] if z[v] == 7]
                if len(ns) >= 2 and not any(z[v] in (8, 16) for v in nm[c]) and all(len(nm[v]) == 3 for v in ns) \
                        and sum(len(hs[v]) for v in ns) >= (4 if len(ns) == 3 else 3) \
                        and not any(z[w] == 6 and any(z[u] == 8 and len(nm[u]) == 1 for u in nm[w])
                                    for v in ns for w in nm[v] if w != c):
                    g.append((1, "guanidinio" if len(ns) == 3 else "amidinio", ns, [c], 1, c))
        for a in self.anillos:                                               # imidazolio (HIP): los dos N con H
            ns = [i for i in a if z[i] == 7]
            if len(a) == 5 and len(ns) == 2 and all(hs[i] for i in ns):
                g.append((1, "imidazolio", ns, list(a), 1, a[0]))
        self.cargados = [(s, at, top.residuo_de[c]) for s, _, at, _, _, c in g]
        self.clase_cargado = [x[1] for x in g]
        self.centro_cargado = [x[3] for x in g]
        self.formal = [x[4] for x in g]
        self.grupo_cargado = np.full(len(z), -1, dtype=int)
        # los O terminales de un grupo oxo (carboxilato, fosfato, fosfonato, sulfato, sulfonato), equivalentes o no:
        # de aceptores no llevan el ángulo en el aceptor y cuenta uno por dador (el H se pone sobre la cara de los O)
        self.grupo_oxo = np.full(len(z), -1, dtype=int)
        for k, x in enumerate(g):
            self.grupo_cargado[x[2]] = k
            if x[1] in ("carboxilato", "fosfato", "sulfato") and len(x[2]) >= 2:
                self.grupo_oxo[x[2]] = k

    def _identidad(self, ref):
        """grupo[i]: el representante del grupo de átomos equivalentes de i (él mismo si no tiene), y miembros[rep]"""
        top, z, vec = self.top, self.top.z, self.top.vecinos
        self.grupo = np.arange(len(z))
        hechos = {}  # un residuo igual a otro (mismos átomos y enlaces) da los mismos grupos: una vez
        for r in range(self.nres):
            p, q = top.primeros[r], top.primeros[r + 1]
            if self.agua[r] or q - p < 3:
                continue
            ats = range(p, q)
            clave = (top.residuos[r], tuple(z[p:q]),
                     tuple(tuple(v - p if p <= v < q else -1 for v in vec[i]) for i in ats))
            if clave not in hechos:
                eq = equivalentes(ats, vec, z, ref)
                hechos[clave] = [eq[i] - p for i in ats]
            self.grupo[p:q] = np.array(hechos[clave]) + p
        self.miembros = {}
        for i, g in enumerate(self.grupo.tolist()):
            self.miembros.setdefault(g, []).append(i)
        # La identidad en los puentes de H y las aguas puente (grupo_hb): la clase de equivalentes y, además, los O
        # terminales de un grupo oxo (grupo_oxo) son uno, aunque no sean equivalentes (los dos O no puente de un
        # fosfodiéster, los de un carboxilato con un O unido a un metal). Ahí el H se pone sobre la cara de los O y
        # de cada dador cuenta un solo O del grupo: quien acepta es el grupo, y por átomo un puente que está siempre
        # saldría en dos filas a medias. Un metal sí distingue esos O (grupo)
        rep = self.grupo.copy()

        def raiz(i):
            while rep[i] != i:
                rep[i] = rep[rep[i]]
                i = rep[i]
            return int(i)
        primero = {}
        for i in np.nonzero(self.grupo_oxo >= 0)[0].tolist():
            a, b = raiz(i), raiz(primero.setdefault(int(self.grupo_oxo[i]), i))
            if a != b:
                rep[max(a, b)] = min(a, b)
        self.grupo_hb = np.array([raiz(i) for i in range(len(z))])
        self.miembros_hb = {}
        for i, g in enumerate(self.grupo_hb.tolist()):
            self.miembros_hb.setdefault(g, []).append(i)

    def nombre(self, i):
        return self.top.nombres[i]

    def nombres_grupo(self, i):
        """Los nombres de los átomos del grupo de equivalentes de i: ['OE1', 'OE2']"""
        return [self.top.nombres[k] for k in self.miembros[int(self.grupo[i])]]

    def nombres_grupo_hb(self, i):
        """Los nombres de los átomos de i como dador o aceptor de un puente de H (grupo_hb): ['OP1', 'OP2']"""
        return [self.top.nombres[k] for k in self.miembros_hb[int(self.grupo_hb[i])]]

    def cerca(self, a, b, minimo):
        """¿Están a[k] y b[k] a menos de `minimo` enlaces? (TOPO_MIN_BONDS 4: los pares 1-2, 1-3 y 1-4 no
        interaccionan: el N-H de un residuo con el O de su carbonilo o con el del anterior no es un puente de H)"""
        a, b = np.asarray(a, dtype=np.int64), np.asarray(b, dtype=np.int64)
        if minimo <= 1 or not len(a):
            return np.zeros(len(a), dtype=bool)
        n = len(self.z)
        if minimo not in self._cerca:
            vec, codigos = self.top.vecinos, []
            for i in np.nonzero(np.isin(self.z, (7, 8, 16, 17, 35, 53)) | self.metal)[0].tolist():
                vistos, frente = {i}, [i]
                for _ in range(minimo - 1):
                    frente = [v for u in frente for v in vec[u] if v not in vistos and not vistos.add(v)]
                codigos += [i * n + v for v in vistos]
            self._cerca[minimo] = np.unique(np.array(codigos, dtype=np.int64))
        tabla = self._cerca[minimo]   # ordenada (np.unique): cada par se busca con searchsorted, sin reordenarla
        if not len(tabla):
            return np.zeros(len(a), dtype=bool)

        def esta(codigo):
            return tabla[np.minimum(np.searchsorted(tabla, codigo), len(tabla) - 1)] == codigo
        return esta(a * n + b) | esta(b * n + a)

    def comprobar_cargas(self, cargas=None, tol=None):
        """Los residuos cuya carga formal percibida (la suma de sus grupos cargados) no es la suma de sus cargas
        parciales, a tol (CHARGE_CHECK_TOL) o más: [{"residuo" (desde 0), "nombre", "formal", "parcial"}]. Un grupo
        que ninguna regla ve (un tetrazolato, un enolato) deja de ser un error callado. No se miran las aguas, los
        iones de un átomo ni los residuos unidos a un metal (MCPB.py reparte la carga entre el metal y sus ligandos).
        cargas: las parciales en e (por defecto, top.cargas o las del fichero del top, utils.cargas_top)"""
        top = self.top
        tol = UMBRALES["CHARGE_CHECK_TOL"][0] if tol is None else tol
        if cargas is None:
            cargas = getattr(top, "cargas", None)
            cargas = utils.cargas_top(top.ruta) if cargas is None else cargas
        cargas = np.asarray(cargas, dtype=float)
        formal = np.zeros(self.nres)
        for k, (_, _, r) in enumerate(self.cargados):
            formal[r] += self.formal[k]
        res = []
        for r in range(self.nres):
            p, q = top.primeros[r], top.primeros[r + 1]
            if self.agua[r] or q - p < 2 or self.con_metal[p:q].any() or self.metal[p:q].any():
                continue
            parcial = float(cargas[p:q].sum())
            if abs(parcial - formal[r]) >= tol:
                res.append({"residuo": r, "nombre": top.residuos[r], "formal": int(formal[r]), "parcial": parcial})
        return res

    def avisos_carga(self, cargas=None, tol=None):
        """Las líneas del log de comprobar_cargas: 'SHH 362: net charge -1 in the topology, 0 in the charged groups
        perceived'"""
        return [f"{x['nombre']} {x['residuo'] + 1}: net charge {x['parcial']:+.0f} in the topology, {x['formal']:+d} "
                "in the charged groups perceived" for x in self.comprobar_cargas(cargas, tol)]

    def cadenas(self):
        """El número de cadena de cada residuo: una por molécula del top (por enlaces), 0, 1, 2..."""
        top = self.top
        padre = list(range(self.nres))

        def raiz(a):
            while padre[a] != a:
                padre[a] = padre[padre[a]]
                a = padre[a]
            return a
        for a, b in top.enlaces:
            ra, rb = raiz(top.residuo_de[a]), raiz(top.residuo_de[b])
            if ra != rb:
                padre[max(ra, rb)] = min(ra, rb)
        letras, res = {}, []
        for r in range(self.nres):
            k = raiz(r)
            if k not in letras:
                letras[k] = len(letras)
            res.append(letras[k])
        return res


# ------------------------------------------------------------------------------------------------- geometría
def pares_rejilla(xa, xb, r):
    """Pares (i, j, d) con |xa[i] - xb[j]| <= r, con numpy: los puntos de xb en celdas de lado r y, de cada punto de
    xa, las 27 celdas de alrededor. Lo mismo que cKDTree.sparse_distance_matrix, para los nodos sin scipy"""
    xa, xb = np.asarray(xa, dtype=float).reshape(-1, 3), np.asarray(xb, dtype=float).reshape(-1, 3)
    if not len(xa) or not len(xb):
        return np.zeros(0, int), np.zeros(0, int), np.zeros(0)
    bajo = np.minimum(xa.min(axis=0), xb.min(axis=0))
    ca, cb = np.floor((xa - bajo) / r).astype(np.int64), np.floor((xb - bajo) / r).astype(np.int64)
    dim = np.maximum(ca.max(axis=0), cb.max(axis=0)) + 3

    def clave(c):
        return ((c[:, 0] + 1) * dim[1] + (c[:, 1] + 1)) * dim[2] + (c[:, 2] + 1)
    kb = clave(cb)
    orden = np.argsort(kb, kind="stable")
    kb = kb[orden]
    ii, jj = [], []
    for dx in (-1, 0, 1):
        for dy in (-1, 0, 1):
            for dz in (-1, 0, 1):
                k = clave(ca + np.array([dx, dy, dz]))
                ini, fin = np.searchsorted(kb, k, "left"), np.searchsorted(kb, k, "right")
                cuantos = fin - ini
                con = np.nonzero(cuantos > 0)[0]
                if not len(con):
                    continue
                c = cuantos[con]
                i = np.repeat(con, c)
                j = np.repeat(ini[con], c) + np.arange(len(i)) - np.repeat(np.cumsum(c) - c, c)
                ii.append(i)
                jj.append(orden[j])
    if not ii:
        return np.zeros(0, int), np.zeros(0, int), np.zeros(0)
    i, j = np.concatenate(ii), np.concatenate(jj)
    d = np.linalg.norm(xa[i] - xb[j], axis=1)
    ok = d <= r
    return i[ok], j[ok], d[ok]


def pares(xa, xb, r, con_scipy=None):
    """Pares (i, j, d) con |xa[i] - xb[j]| <= r: con cKDTree si está scipy (con_scipy=False: la rejilla de numpy)"""
    if not len(xa) or not len(xb):
        return np.zeros(0, int), np.zeros(0, int), np.zeros(0)
    if cKDTree is None or con_scipy is False:
        return pares_rejilla(xa, xb, r)
    m = cKDTree(xa).sparse_distance_matrix(cKDTree(xb), r, output_type="coo_matrix")
    return m.row.astype(int), m.col.astype(int), m.data


def _une(x, y):
    """Los pares (i, j) con x[i] == y[j] (dos listas de enteros), por i y, dentro de cada i, por j: lo que daría un
    bucle sobre x con otro sobre y dentro, con numpy"""
    x, y = np.asarray(x, dtype=np.int64), np.asarray(y, dtype=np.int64)
    orden = np.argsort(y, kind="stable")
    ini, fin = np.searchsorted(y[orden], x, "left"), np.searchsorted(y[orden], x, "right")
    cuantos = fin - ini
    i = np.repeat(np.arange(len(x)), cuantos)
    return i, orden[np.repeat(ini, cuantos) + np.arange(len(i)) - np.repeat(np.cumsum(cuantos) - cuantos, cuantos)]


def angulo(a, b, c):
    """Ángulo a-b-c (grados), fila a fila"""
    v1, v2 = a - b, c - b
    cos = (v1 * v2).sum(axis=1) / (np.linalg.norm(v1, axis=1) * np.linalg.norm(v2, axis=1) + 1e-12)
    return np.degrees(np.arccos(np.clip(cos, -1.0, 1.0)))


def _normales(X, anillos, cuales):
    """Centros y normales de los anillos de cuales (los demás, a 0): (n, 3) y (n, 3)"""
    cen, nor = np.zeros((len(anillos), 3)), np.zeros((len(anillos), 3))
    for tam in (5, 6):
        k = [i for i in cuales if len(anillos[i]) == tam]
        if not k:
            continue
        P = X[np.array([anillos[i] for i in k])]
        c = P.mean(axis=1)
        cen[k] = c
        nor[k] = np.linalg.svd(P - c[:, None, :])[2][:, 2, :]
    return cen, nor


# ---------------------------------------------------------------------------------------------------- sucesos
COLUMNAS = ("frame", "id", "cumple", "d", "d2", "ang", "ang2", "at_a", "at_b", "agua", "agua2", "n_a", "n_b")
REALES = ("d", "d2", "ang", "ang2")
# Qué guarda cada suceso según el tipo (lo que se ha medido, para aplicar después otro criterio). cumple: NO (un
# candidato guardado), SI o POSIBLE (en la partida, solo por distancia)
#   hbond              d = D···A, d2 = H···A, ang = D-H···A (el H de mayor ángulo del dador), ang2 = H···A-X (el menor
#                      de los vecinos pesados X del aceptor), n_b = cuántos X tiene el aceptor (0: no se le aplica:
#                      un agua, o un O de un grupo con varios O, donde cuenta solo el de H···A más corto),
#                      at_a y at_b = los dos átomos pesados. Candidatos hasta HBOND_STORE_DA_MAX y HBOND_STORE_DHA_MIN
#   salt_bridge        d = los átomos cargados más cercanos, d2 = entre los centros de carga, at_a y at_b = esos
#                      átomos, n_a y n_b = cuántos átomos cargados de cada grupo están en contacto (a
#                      SALT_CONTACT_D_MAX de alguno del otro: 2 y 2, bidentado). Candidatos hasta SALT_STORE_D_MAX
#   salt_bridge_water  un agua puente entre dos grupos de carga opuesta: d, d2, at_a y at_b como en salt_bridge, y
#                      agua = el O del agua. cumple si el par no es un puente salino directo en ese frame
#   hydrophobic        d = la mínima entre los C apolares de los dos residuos, at_a y at_b = esos átomos, n_a = cuántos
#                      pares C···C hay a HYD_D_MAX o menos. contact: lo mismo con los átomos pesados
#   pi_stacking, pi_t  d = entre centros, d2 = desplazamiento, ang = ángulo entre los planos
#   cation_pi          d = del centro de carga al del anillo, d2 = desplazamiento, ang = normal con la línea al catión
#   halogen            d = X···A, d2 = la suma de sus radios de Bondi, ang = C-X···A, ang2 = X···A-Y
#   metal              d = metal-dador, n_a = 1 si están enlazados en el top (siempre presente). Candidatos hasta
#                      METAL_NEAR_D_MAX
#   water_bridge       d = del átomo de A al O del agua, d2 = del de B, ang y ang2 = D-H···A de cada lado, agua
#   water_bridge2      lo mismo con dos aguas (agua, la de A; agua2, la de B)
# Un tipo acabado en _ba es el mismo con los papeles cambiados (el dador, el halógeno, el metal o el anillo es de B).
# at_a es siempre del grupo A y at_b del B


def _a_float32(x, arriba):
    """x en float32 sin pasarse del lado bueno: una distancia nunca queda por debajo de la medida (arriba) ni un
    ángulo por encima. Con el redondeo al más cercano, un D···A de 3,5 + 1e-7 Å quedaba en 3,5 justos, y `d <= 3.5`
    daba sobre lo guardado lo que no dio al medir"""
    x = np.asarray(x, dtype=np.float64)
    y = x.astype(np.float32)
    mal = (y < x) if arriba else (y > x)
    if mal.any():
        y[mal] = np.nextafter(y[mal], np.float32(np.inf if arriba else -np.inf))
    return y


class Sucesos:
    """Los sucesos de una pasada: una fila por interacción (o candidato) en un frame y par de átomos concretos. tabla:
    la descripción de cada interacción (id): {"tipo", "sentido", "ra", "rb", "atomos_a", "atomos_b", "clave"} y, si
    es entre dos grupos de carga opuesta (un puente de H o un agua puente de dentro de un puente salino), "salino":
    [grupo cargado de A, grupo cargado de B] (el de dos aguas no: es una fila suya); en un puente salino, "grupos":
    esos dos; un halógeno lleva "nota": "geometric" (GAFF sin punto extra no tiene hueco sigma)"""

    def __init__(self, n_frames, tabla, columnas, tiempo_ns=None, criterios=None, partida=()):
        self.n_frames = int(n_frames)
        self.tabla = list(tabla)
        for k in COLUMNAS:
            setattr(self, k, np.asarray(columnas[k]))
        self.tiempo_ns = None if tiempo_ns is None else np.asarray(tiempo_ns, dtype=float)
        self.criterios = criterios
        self.partida = sorted(int(f) for f in partida)   # los frames que son la estructura de partida (no una dinámica)

    def __len__(self):
        return len(self.frame)

    def columnas(self, mascara=None):
        return {k: getattr(self, k) if mascara is None else getattr(self, k)[mascara] for k in COLUMNAS}

    def con(self, mascara=None, cumple=None):
        """Los sucesos de la máscara (o todos), con la misma tabla; cumple: con ese valor de cumple en vez del suyo"""
        col = self.columnas(mascara)
        if cumple is not None:
            col["cumple"] = np.asarray(cumple, dtype=np.uint8)
        return Sucesos(self.n_frames, self.tabla, col, self.tiempo_ns, self.criterios, self.partida)

    def presentes(self):
        """Solo los sucesos que cumplen el criterio (también los POSIBLE de la partida), sin los candidatos"""
        return self.con(self.cumple > NO)

    def tipo(self):
        """El tipo (sin _ba) de cada suceso"""
        t = np.array([x["tipo"] for x in self.tabla] + [""])
        return t[self.id] if len(self.id) else np.zeros(0, dtype=t.dtype)


def guardar(ruta, S):
    """Los sucesos en un npz comprimido: por frames (indptr), el id en uint16 o uint32, las distancias en milésimas de
    Å redondeadas hacia arriba y los ángulos en centésimas de grado hacia abajo (uint16): `d <= x` y `ang >= y` dan
    sobre lo guardado lo mismo que sobre lo medido si x es múltiplo de 0,001 Å e y de 0,01 grados (en memoria ya
    van en float32 hacia ese mismo lado: _a_float32). Tamaño en bytes"""
    orden = np.lexsort((S.agua, S.at_b, S.at_a, S.id, S.frame))
    c = S.columnas(orden)
    indptr = np.searchsorted(c["frame"], np.arange(S.n_frames + 1)).astype(np.int64)

    def dist(x):
        return np.clip(np.ceil(np.round(x.astype(np.float64) * 1000.0, 6)), 0, 65535).astype(np.uint16)

    def ang(x):
        return np.clip(np.floor(np.round(x.astype(np.float64) * 100.0, 6)), 0, 65535).astype(np.uint16)
    np.savez_compressed(
        ruta, indptr=indptr, id=c["id"].astype(np.uint32 if len(S.tabla) > 65535 else np.uint16),
        cumple=c["cumple"].astype(np.uint8), d=dist(c["d"]), d2=dist(c["d2"]), ang=ang(c["ang"]), ang2=ang(c["ang2"]),
        at_a=c["at_a"].astype(np.int32), at_b=c["at_b"].astype(np.int32), agua=c["agua"].astype(np.int32),
        agua2=c["agua2"].astype(np.int32), n_a=c["n_a"].astype(np.int16), n_b=c["n_b"].astype(np.int16),
        tabla=np.array(json.dumps(S.tabla)), criterios=np.array(json.dumps(S.criterios)),
        partida=np.array(S.partida, dtype=np.int32),
        tiempo_ns=np.zeros(0, np.float32) if S.tiempo_ns is None else S.tiempo_ns.astype(np.float32))
    return os.path.getsize(ruta if str(ruta).endswith(".npz") else str(ruta) + ".npz")


def cargar(ruta):
    """Los Sucesos de un fichero de guardar"""
    with np.load(ruta) as z:
        indptr = z["indptr"]
        n = len(indptr) - 1
        col = {"frame": np.repeat(np.arange(n, dtype=np.int32), np.diff(indptr)), "id": z["id"].astype(np.int32),
               "cumple": z["cumple"], "d": z["d"] / 1000.0, "d2": z["d2"] / 1000.0, "ang": z["ang"] / 100.0,
               "ang2": z["ang2"] / 100.0, "at_a": z["at_a"], "at_b": z["at_b"], "agua": z["agua"],
               "agua2": z["agua2"], "n_a": z["n_a"], "n_b": z["n_b"]}
        tiempo = z["tiempo_ns"]
        return Sucesos(n, json.loads(str(z["tabla"])), col, tiempo if len(tiempo) else None,
                       json.loads(str(z["criterios"])), z["partida"].tolist())


# ------------------------------------------------------------------------------------------------------ motor
class Motor:
    """Interacciones del grupo A (residuos, desde 0) con el B. B = None (o el mismo): dentro del grupo, entre residuos
    distintos (hidrofóbicas y contactos, a `separacion` residuos o más en la secuencia). criterios_: un juego de
    criterios() (por defecto, UMBRALES). aguas: las del top hacen de puente (no tienen que estar en A ni en B)"""

    def __init__(self, Q, A, B=None, criterios_=None, tipos=TIPOS_DEFECTO, separacion=3, aguas=True, con_scipy=None):
        self.Q = Q
        self.c = dict(criterios() if criterios_ is None else criterios_)
        desconocidos = set(tipos) - set(TIPOS)
        if desconocidos:
            raise ValueError(f"unknown interaction types: {', '.join(sorted(desconocidos))}")
        self.tipos = set(tipos)
        A = sorted(set(A))
        B = A if B is None else sorted(set(B))
        self.intra = A == B
        if not self.intra and set(A) & set(B):
            raise ValueError("groups A and B share residues: give two disjoint groups, or one group alone")
        self.sep = separacion
        self.con_scipy = con_scipy
        enA, enB = np.zeros(Q.nres, bool), np.zeros(Q.nres, bool)
        enA[A] = True
        enB[B] = True
        self.enA, self.enB = enA, enB
        aA, aB = enA[Q.res], enB[Q.res]
        self.donA, self.donB = np.nonzero(aA[Q.don])[0], np.nonzero(aB[Q.don])[0]     # índices en Q.don
        self.accA, self.accB = np.nonzero(Q.aceptor & aA)[0], np.nonzero(Q.aceptor & aB)[0]
        self.hidA, self.hidB = np.nonzero(Q.hidrofobo & aA)[0], np.nonzero(Q.hidrofobo & aB)[0]
        self.pesA, self.pesB = np.nonzero(Q.pesado & aA)[0], np.nonzero(Q.pesado & aB)[0]
        en = enA | enB
        self.cat = np.array([k for k, g in enumerate(Q.cargados) if g[0] > 0 and en[g[2]]], dtype=int)
        self.an = np.array([k for k, g in enumerate(Q.cargados) if g[0] < 0 and en[g[2]]], dtype=int)
        self.anillos = Q.anillos
        self.res_anillo = np.array([Q.res[a[0]] for a in Q.anillos], dtype=int)
        self.mis_anillos = [k for k, r in enumerate(self.res_anillo.tolist()) if en[r]]
        self.metA, self.metB = np.nonzero(Q.metal & aA)[0], np.nonzero(Q.metal & aB)[0]
        self.cooA, self.cooB = np.nonzero(Q.coordina & aA)[0], np.nonzero(Q.coordina & aB)[0]
        self.cxA = Q.cx[aA[Q.cx[:, 0]]] if len(Q.cx) else Q.cx
        self.cxB = Q.cx[aB[Q.cx[:, 0]]] if len(Q.cx) else Q.cx
        # aguas: su O y sus dos H (una de 4 puntos, OPC o TIP4P, lleva además un punto sin masa que no cuenta)
        agua_at = Q.agua[Q.res] & ~aA & ~aB
        self.wO = np.array([i for i in np.nonzero(agua_at & (Q.z == 8))[0] if len(Q.hs[i]) == 2], dtype=int)
        self.wH = np.array([Q.hs[i] for i in self.wO], dtype=int).reshape(-1, 2)
        self.con_aguas = bool(aguas) and len(self.wO) > 0
        self.polA = np.nonzero(Q.polar & aA & ~Q.agua[Q.res])[0]
        self.polB = np.nonzero(Q.polar & aB & ~Q.agua[Q.res])[0]
        # la identidad de un átomo en los puentes de H y las aguas puente: con la regla de un O por grupo
        # (HBOND_HAX_MIN), el grupo oxo acepta como uno (Quimica.grupo_hb); sin ella (PLIP, ProLIF), su clase
        self.ident_hb = Q.grupo_hb if self.c["HBOND_HAX_MIN"] is not None else Q.grupo
        self.clave = {}     # (tipo, a, b) -> id
        self.claves = []
        self.filas = {k: [] for k in COLUMNAS}
        self.n_frames = 0
        self.partida = []
        self._directos = set()   # los pares de grupos cargados con un puente salino directo en el frame

    # --- registro ---
    def _apunta(self, tipo, ga, gb, d, d2=None, ang=None, ang2=None, a=None, b=None, agua=None, agua2=None,
                n_a=None, n_b=None, cumple=None):
        """Sucesos del frame: ga y gb, lo que identifica la interacción (clases de átomos equivalentes, grupos
        cargados, anillos o residuos); a y b, los átomos concretos. Uno por interacción, par de átomos y agua: el
        que cumple antes que el candidato, y el de menor distancia"""
        n = len(ga)
        if not n:
            return
        ga, gb = np.asarray(ga, dtype=np.int64), np.asarray(gb, dtype=np.int64)
        d = np.asarray(d, dtype=np.float64)

        def col(x, tipo_, vacio):
            return np.full(n, vacio, dtype=tipo_) if x is None else np.asarray(x, dtype=tipo_)
        d2, ang, ang2 = col(d2, float, 0.0), col(ang, float, 0.0), col(ang2, float, 0.0)
        a, b, agua, agua2 = col(a, int, -1), col(b, int, -1), col(agua, int, -1), col(agua2, int, -1)
        n_a, n_b, cumple = col(n_a, int, 0), col(n_b, int, 0), col(cumple, int, SI)
        cl, cls, ids = self.clave, self.claves, np.empty(n, dtype=np.int64)
        for k, (x, y) in enumerate(zip(ga.tolist(), gb.tolist())):
            key = (tipo, x, y)
            j = cl.get(key)
            if j is None:
                j = cl[key] = len(cls)
                cls.append(key)
            ids[k] = j
        orden = np.lexsort((d, cumple == NO, agua2, agua, b, a, ids))
        ids, a, b, agua, agua2 = ids[orden], a[orden], b[orden], agua[orden], agua2[orden]
        uno = np.ones(n, dtype=bool)
        uno[1:] = (ids[1:] != ids[:-1]) | (a[1:] != a[:-1]) | (b[1:] != b[:-1]) | (agua[1:] != agua[:-1]) \
            | (agua2[1:] != agua2[:-1])
        f = self.filas
        f["frame"].append(np.full(int(uno.sum()), self.n_frames, dtype=np.int32))
        f["id"].append(ids[uno].astype(np.int32))
        f["cumple"].append(cumple[orden][uno].astype(np.uint8))
        for k, x in (("d", d), ("d2", d2), ("ang", ang), ("ang2", ang2)):
            f[k].append(_a_float32(x[orden][uno], arriba=k in ("d", "d2")))
        for k, x in (("at_a", a), ("at_b", b), ("agua", agua), ("agua2", agua2)):
            f[k].append(x[uno].astype(np.int32))
        for k, x in (("n_a", n_a), ("n_b", n_b)):
            f[k].append(x[orden][uno].astype(np.int16))

    def _pares(self, xa, xb, r):
        return pares(xa, xb, r, self.con_scipy)

    def _ang_aceptor(self, X, H, A):
        """El ángulo H···A-X en el aceptor: (el menor de los vecinos pesados X de A, cuántos tiene). Sin vecinos
        pesados (un agua), 0 y 0: no se le aplica"""
        vec = self.Q.pesados4[A]
        res = np.full(len(A), 360.0)
        for k in range(4):
            R = vec[:, k]
            hay = R >= 0
            if hay.any():
                res[hay] = np.minimum(res[hay], angulo(X[H[hay]], X[A[hay]], X[R[hay]]))
        return np.where(res > 180.0, 0.0, res), (vec >= 0).sum(axis=1)

    def _mejor_h(self, X, kd, A):
        """De cada dador (índice en Q.don) con su aceptor A, el H de mayor ángulo D-H···A: (H, ángulo). Los H nunca
        son identidad: los tres de un amonio rotan"""
        Q = self.Q
        D = Q.don[kd]
        mejor, ang = np.full(len(kd), -1, dtype=int), np.full(len(kd), -1.0)
        for k in range(Q.don_h.shape[1]):
            H = Q.don_h[kd, k]
            hay = H >= 0
            if not hay.any():
                continue
            a = np.full(len(kd), -1.0)
            a[hay] = angulo(X[D[hay]], X[H[hay]], X[A[hay]])
            mas = a > ang
            mejor[mas], ang[mas] = H[mas], a[mas]
        return mejor, ang

    def _salino_de(self, a, b):
        """De cada par de átomos, si son de dos grupos de carga opuesta: (lo son, grupo de a, grupo de b)"""
        Q = self.Q
        ga, gb = Q.grupo_cargado[a], Q.grupo_cargado[b]
        signo = np.array([g[0] for g in Q.cargados] + [0])
        return (ga >= 0) & (gb >= 0) & (signo[ga] * signo[gb] < 0), ga, gb

    # --- cada tipo ---
    def _hbond(self, X, partida):
        Q, c = self.Q, self.c
        d_max = c["HBOND_DA_MAX"]
        guarda_d, guarda_a = max(d_max, c["HBOND_STORE_DA_MAX"]), min(c["HBOND_DHA_MIN"], c["HBOND_STORE_DHA_MIN"])
        radio = max(guarda_d, c["HBOND_S_DA_MAX"]) if Q.azufre else guarda_d
        for don, acc, gira in ((self.donA, self.accB, False),) + (() if self.intra else ((self.donB, self.accA,
                                                                                         True),)):
            i, j, dda = self._pares(X[Q.don[don]], X[acc], radio)
            if not len(i):
                continue
            kd, A = don[i], acc[j]
            D = Q.don[kd]
            ok = (Q.res[D] != Q.res[A]) & ~Q.cerca(D, A, c["TOPO_MIN_BONDS"])
            kd, D, A, dda = kd[ok], D[ok], A[ok], dda[ok]
            H, ang = self._mejor_h(X, kd, A)
            # con un S de dador o de aceptor (opcional), su distancia
            con_s = (Q.z[D] == 16) | (Q.z[A] == 16)
            limite = np.where(con_s, c["HBOND_S_DA_MAX"], d_max)
            rota = Q.rota[D] if partida else np.zeros(len(D), dtype=bool)
            # se guarda el candidato hasta guarda_d y guarda_a (un dador que rota, en la partida, hasta su distancia)
            ok = np.where(rota, dda <= limite, (dda <= np.where(con_s, limite, guarda_d)) & (ang >= guarda_a))
            D, H, A, dda, ang, limite, rota = D[ok], H[ok], A[ok], dda[ok], ang[ok], limite[ok], rota[ok]
            ang2, n_x = self._ang_aceptor(X, H, A)
            dha = np.linalg.norm(X[H] - X[A], axis=1)
            cumple = (dda <= limite) & (ang >= c["HBOND_DHA_MIN"])
            if c["HBOND_HAX_MIN"] is not None:
                # un aceptor suelto (carbonilo, hidroxilo, éter, N): el ángulo en el aceptor con cada vecino pesado
                # (a un agua, sin vecinos pesados, no se le aplica)
                oxo = Q.grupo_oxo[A]
                suelto = oxo < 0
                cumple &= ~suelto | (n_x == 0) | (ang2 >= c["HBOND_HAX_MIN"])
                # un O terminal de un grupo oxo (grupo_oxo): sin ángulo, y de cada dador y grupo cuenta un solo O, el
                # de H···A más corto (los demás se guardan como candidatos, con su ángulo)
                k = np.nonzero(cumple & ~suelto)[0]
                if len(k):
                    k = k[np.lexsort((dha[k], oxo[k], D[k]))]
                    otro = np.zeros(len(k), dtype=bool)
                    otro[1:] = (D[k][1:] == D[k][:-1]) & (oxo[k][1:] == oxo[k][:-1])
                    cumple[k[otro]] = False
                n_x = np.where(suelto, n_x, 0)   # 0: no se le aplica
            cumple = np.where(cumple, SI, np.where(rota, POSIBLE, NO))
            # la interacción es de la clase de equivalentes del dador con la del aceptor (los O de un grupo oxo son
            # uno: ident_hb); primero el átomo de A: el papel (dador o aceptor) va en el tipo
            gD, gA = self.ident_hb[D], self.ident_hb[A]
            if gira:
                self._apunta("hbond_ba", gA, gD, dda, dha, ang, ang2, A, D, n_b=n_x, cumple=cumple)
            else:
                self._apunta("hbond", gD, gA, dda, dha, ang, ang2, D, A, n_b=n_x, cumple=cumple)

    def _salino(self, X):
        Q, c = self.Q, self.c
        self._directos = set()
        if not len(self.cat) or not len(self.an):
            return
        centro = {k: X[Q.cargados[k][1]].mean(axis=0) for k in list(self.cat) + list(self.an)}
        guarda = max(c["SALT_D_MAX"], c["SALT_STORE_D_MAX"])
        i, j, dc = self._pares(np.array([centro[k] for k in self.cat]), np.array([centro[k] for k in self.an]),
                               guarda + 3.5)
        for a, b, d in zip(self.cat[i].tolist(), self.an[j].tolist(), dc.tolist()):
            ga, gb = Q.cargados[a], Q.cargados[b]
            ra, rb = ga[2], gb[2]
            if ra == rb or not ((self.enA[ra] and self.enB[rb]) or (self.enA[rb] and self.enB[ra])):
                continue
            dm = np.linalg.norm(X[ga[1]][:, None, :] - X[gb[1]][None, :, :], axis=2)
            p, q = np.unravel_index(int(dm.argmin()), dm.shape)
            dmin, xa, xb = float(dm[p, q]), ga[1][p], gb[1][q]
            directo = (d if c["SALT_MODE"] == "centros" else dmin) <= c["SALT_D_MAX"]
            if not directo and dmin > guarda:
                continue
            # cuántos átomos cargados de cada grupo están en contacto: 2 N y 2 O, bidentado
            cerca = dm <= c["SALT_CONTACT_D_MAX"]
            na, nb = int(cerca.any(axis=1).sum()), int(cerca.any(axis=0).sum())
            # primero el grupo de A (dentro de un grupo, el catión)
            if not (self.intra or self.enA[ra]):
                a, b, xa, xb, na, nb = b, a, xb, xa, nb, na
            if directo:
                self._directos.add((a, b))
            if "salt_bridge" in self.tipos:
                self._apunta("salt_bridge", [a], [b], [dmin], [d], a=[xa], b=[xb], n_a=[na], n_b=[nb],
                             cumple=[SI if directo else NO])

    def _por_residuos(self, tipo, X, ia, ib, r):
        """Un tipo que se guarda por par de residuos (hidrofóbicas, contactos): la distancia mínima, sus átomos y
        cuántos pares de átomos hay a r o menos"""
        Q = self.Q
        i, j, d = self._pares(X[ia], X[ib], r)
        a, b = ia[i], ib[j]
        ra, rb = Q.res[a], Q.res[b]
        ok = ((rb - ra) >= self.sep) if self.intra else (ra != rb)   # dentro de un grupo, cada par una vez
        a, b, ra, rb, d = a[ok], b[ok], ra[ok], rb[ok], d[ok]
        if not len(d):
            return
        orden = np.lexsort((d, rb, ra))
        a, b, ra, rb, d = a[orden], b[orden], ra[orden], rb[orden], d[orden]
        uno = np.ones(len(d), dtype=bool)
        uno[1:] = (ra[1:] != ra[:-1]) | (rb[1:] != rb[:-1])
        cuantos = np.diff(np.append(np.nonzero(uno)[0], len(d)))
        self._apunta(tipo, ra[uno], rb[uno], d[uno], a=a[uno], b=b[uno], n_a=cuantos)

    def _anillos(self, X):
        Q, c = self.Q, self.c
        if not self.mis_anillos:
            return
        cen, nor = _normales(X, self.anillos, self.mis_anillos)
        ra = self.res_anillo
        mios = np.array(self.mis_anillos)
        kA, kB = mios[self.enA[ra[mios]]], mios[self.enB[ra[mios]]]
        if {"pi_stacking", "pi_t"} & self.tipos and len(kA) and len(kB):
            i, j, d = self._pares(cen[kA], cen[kB], max(c["PI_D_MAX"], c["PI_T_D_MAX"]))
            a, b = kA[i], kB[j]
            ok = (ra[a] != ra[b]) & ((a < b) if self.intra else True)
            a, b, d = a[ok], b[ok], d[ok]
            if len(a):
                v = cen[b] - cen[a]
                cosn = np.abs((nor[a] * nor[b]).sum(axis=1))
                ang = np.degrees(np.arccos(np.clip(cosn, 0, 1)))
                pa = (v * nor[a]).sum(axis=1)[:, None] * nor[a]
                pb = (v * nor[b]).sum(axis=1)[:, None] * nor[b]
                desplaz = np.minimum(np.linalg.norm(v - pa, axis=1), np.linalg.norm(v - pb, axis=1))
                par = (ang <= c["PI_PAR_ANG_MAX"]) & (d <= c["PI_D_MAX"])
                te = (ang >= c["PI_T_ANG_MIN"]) & (d <= c["PI_T_D_MAX"])
                if c["PI_NC_MAX"] is None:   # el desplazamiento del centro de un anillo sobre el plano del otro
                    par &= desplaz <= c["PI_PAR_OFFSET_MAX"]
                    te &= desplaz <= c["PI_T_OFFSET_MAX"]
                else:                        # el ángulo de la normal con la línea de centros (ProLIF)
                    u = v / d[:, None]
                    nc = np.degrees(np.arccos(np.clip(np.maximum(np.abs((u * nor[a]).sum(axis=1)),
                                                                 np.abs((u * nor[b]).sum(axis=1))), 0, 1)))
                    par &= nc <= c["PI_NC_MAX"]
                    te &= nc <= 30.0
                te &= ~par
                if "pi_stacking" in self.tipos:
                    self._apunta("pi_stacking", a[par], b[par], d[par], desplaz[par], ang[par])
                if "pi_t" in self.tipos:
                    self._apunta("pi_t", a[te], b[te], d[te], desplaz[te], ang[te])
        if "cation_pi" in self.tipos and len(self.cat):
            kc = self.cat
            cc = np.array([X[Q.centro_cargado[k]].mean(axis=0) for k in kc])
            rc = np.array([Q.cargados[k][2] for k in kc])
            rico = np.array(Q.rico, dtype=bool)     # un anillo con un C=O exocíclico no vale para catión-π
            kA, kB = kA[rico[kA]], kB[rico[kB]]
            lados = [(kA, np.nonzero(self.enB[rc])[0], False)]
            if not self.intra:
                lados.append((kB, np.nonzero(self.enA[rc])[0], True))     # anillos de B, cationes de A
            for anis, cats, gira in lados:
                if not len(anis) or not len(cats):
                    continue
                i, j, d = self._pares(cen[anis], cc[cats], c["CATPI_D_MAX"])
                a, b = anis[i], cats[j]
                ok = ra[a] != rc[b]
                a, b, d = a[ok], b[ok], d[ok]
                if not len(a):
                    continue
                v = cc[b] - cen[a]
                desplaz = np.linalg.norm(v - (v * nor[a]).sum(axis=1)[:, None] * nor[a], axis=1)
                ang = np.degrees(np.arccos(np.clip(np.abs((v * nor[a]).sum(axis=1)) / np.maximum(d, 1e-9), 0, 1)))
                # un cono sobre la normal del anillo (o, como PLIP, el desplazamiento sobre su plano)
                ok = ang <= c["CATPI_THETA_MAX"] if c["CATPI_OFFSET_MAX"] is None else desplaz <= c["CATPI_OFFSET_MAX"]
                # (anillo, grupo cargado), con el de A delante; quién es el anillo va en el tipo
                if gira:
                    self._apunta("cation_pi_ba", kc[b[ok]], a[ok], d[ok], desplaz[ok], ang[ok])
                else:
                    self._apunta("cation_pi", a[ok], kc[b[ok]], d[ok], desplaz[ok], ang[ok])

    def _halogeno(self, X):
        Q, c = self.Q, self.c
        radio = np.zeros(int(Q.z.max()) + 1)
        for elemento, r in RADIOS_BONDI.items():
            if elemento < len(radio):
                radio[elemento] = r
        for cx, acc, gira in ((self.cxA, self.accB, False),) + (() if self.intra else ((self.cxB, self.accA, True),)):
            if not len(cx) or not len(acc):
                continue
            i, j, d = self._pares(X[cx[:, 1]], X[acc], c["XB_D_MAX"] or 2 * max(RADIOS_BONDI.values())
                                  + c["XB_D_EXTRA"])
            C, Xh, A = cx[i, 0], cx[i, 1], acc[j]
            ok = (Q.res[Xh] != Q.res[A]) & ~Q.cerca(Xh, A, c["TOPO_MIN_BONDS"])
            C, Xh, A, d = C[ok], Xh[ok], A[ok], d[ok]
            if not len(A):
                continue
            # hasta la suma de los radios de Bondi de X y A más un margen (o, como PLIP, un corte fijo)
            suma = radio[Q.z[Xh]] + radio[Q.z[A]]
            ang = angulo(X[C], X[Xh], X[A])
            R = Q.pesados4[A, 0]
            ang2 = np.where(R >= 0, angulo(X[Xh], X[A], X[np.where(R >= 0, R, A)]), 0.0)
            ok = (d <= (c["XB_D_MAX"] or suma + c["XB_D_EXTRA"])) & (ang >= c["XB_CXA_MIN"])
            if c["XB_XAY_EXIGE"]:
                ok &= (R < 0) | ((ang2 >= c["XB_XAY_MIN"]) & (ang2 <= c["XB_XAY_MAX"]))
            Xh, A, d, suma, ang, ang2 = Xh[ok], A[ok], d[ok], suma[ok], ang[ok], ang2[ok]
            if gira:
                self._apunta("halogen_ba", Q.grupo[A], Q.grupo[Xh], d, suma, ang, ang2, A, Xh)
            else:
                self._apunta("halogen", Q.grupo[Xh], Q.grupo[A], d, suma, ang, ang2, Xh, A)

    def _metal(self, X):
        Q, c = self.Q, self.c
        # Ca, Sr y Ba, de esfera más ancha, cada uno con su distancia al dador (las de metals.py); los demás,
        # METAL_D_MAX
        cortes = {20: c["METAL_D_MAX_CA"], 38: c["METAL_D_MAX_SR"], 56: c["METAL_D_MAX_BA"]}
        guarda = max([c["METAL_D_MAX"], c["METAL_NEAR_D_MAX"]] + list(cortes.values()))
        for met, coo, gira in ((self.metA, self.cooB, False),) + (() if self.intra else ((self.metB, self.cooA,
                                                                                         True),)):
            i, j, d = self._pares(X[met], X[coo], guarda)
            m, x = met[i], coo[j]
            # un dador enlazado al metal en el top (MCPB.py) está siempre, a la distancia que esté
            en_coo = set(coo.tolist())
            enlazados = [(a, v) for a in met.tolist() for v in Q.top.vecinos[a] if v in en_coo]
            unido = Q.cerca(m, x, 2)
            ok = (Q.res[m] != Q.res[x]) & ~unido
            m, x, d = m[ok], x[ok], d[ok]
            corte = np.full(len(m), float(c["METAL_D_MAX"]))
            for z, corte_z in cortes.items():
                corte[Q.z[m] == z] = corte_z
            cumple = np.where(d <= corte, SI, NO)
            n_a = np.zeros(len(m), dtype=int)
            if enlazados:
                em, ex = (np.array(v, dtype=int) for v in zip(*enlazados))
                m, x = np.concatenate((m, em)), np.concatenate((x, ex))
                d = np.concatenate((d, np.linalg.norm(X[em] - X[ex], axis=1)))
                cumple = np.concatenate((cumple, np.full(len(em), SI)))
                n_a = np.concatenate((n_a, np.ones(len(em), dtype=int)))
            if gira:
                self._apunta("metal_ba", Q.grupo[x], Q.grupo[m], d, a=x, b=m, n_a=n_a, cumple=cumple)
            else:
                self._apunta("metal", Q.grupo[m], Q.grupo[x], d, a=m, b=x, n_a=n_a, cumple=cumple)

    def _hb_agua(self, X, at, w, partida):
        """El puente de H entre el átomo at[k] y el agua w[k] (índice en self.wO), en cualquier sentido, con el
        criterio de hbond: (hay, el ángulo D-H···A mayor, la distancia al O). En la partida, solo la distancia (los H
        del agua son los de la plantilla de tleap)"""
        Q, c = self.Q, self.c
        O = self.wO[w]
        d = np.linalg.norm(X[at] - X[O], axis=1)
        ang = np.zeros(len(at))
        # el agua da: O-H···at, con at aceptor y, si se exige, su ángulo H···at-X
        acc = Q.aceptor[at]
        for k in (0, 1):
            H = self.wH[w, k]
            a = angulo(X[O], X[H], X[at])
            if c["HBOND_HAX_MIN"] is not None:   # solo en un aceptor suelto, como en _hbond
                ang2, n_x = self._ang_aceptor(X, H, at)
                a = np.where((n_x == 0) | (Q.grupo_oxo[at] >= 0) | (ang2 >= c["HBOND_HAX_MIN"]), a, 0.0)
            ang = np.where(acc, np.maximum(ang, a), ang)
        # el átomo da: at-H···O (a un agua aceptora no se le aplica el ángulo en el aceptor), con cada uno de sus H
        hs = Q.h4[at]
        for k in range(hs.shape[1]):
            hay = np.nonzero(hs[:, k] >= 0)[0]
            if len(hay):
                ang[hay] = np.maximum(ang[hay], angulo(X[at[hay]], X[hs[hay, k]], X[O[hay]]))
        cerca = d <= c["HBOND_DA_MAX"]
        if partida:   # solo la distancia, pero con un átomo que dé o acepte (el N de una amida terciaria, no)
            cerca &= acc | (Q.h4[at, 0] >= 0)
        return (cerca if partida else cerca & (ang >= c["HBOND_DHA_MIN"])), ang, d

    def _aguas_cerca(self, X, xw):
        """(las aguas que pueden hacer un puente con el lado A, por su índice en self.wO, y los polares del lado B que
        pueden llegar a ellas): a menos de HBOND_DA_MAX × WATER_ORDER_MAX de algún polar de A (la esfera de sus
        polares más ese alcance: por la desigualdad triangular no se deja ninguna) y, de B, a uno más. Antes los árboles
        de vecinos de cada frame iban con todas las aguas del sistema y todos los polares del receptor: los mismos
        sucesos, el motor de 10,6 a 4,6 ms por frame en 4DST"""
        c = self.c
        todas = np.arange(len(self.wO))
        if not len(self.polA):
            return todas, self.polB
        xa = X[self.polA]
        centro = xa.mean(axis=0)
        radio = float(np.sqrt(((xa - centro) ** 2).sum(axis=1)).max())
        alcance = radio + c["HBOND_DA_MAX"] * max(1, c["WATER_ORDER_MAX"])
        cerca = todas[((xw - centro) ** 2).sum(axis=1) <= alcance ** 2]
        lejos_b = radio + c["HBOND_DA_MAX"] * (max(1, c["WATER_ORDER_MAX"]) + 1)
        polB = self.polB[((X[self.polB] - centro) ** 2).sum(axis=1) <= lejos_b ** 2] if len(self.polB) else self.polB
        return cerca, polB

    def _agua(self, X, partida):
        """Lo que pasa por un agua, con la identidad del agua (el índice de su O en el top): puentes de agua de orden
        1 (A···agua···B con un puente de H de verdad a cada lado) y de orden 2 (A···agua···agua···B), hasta
        WATER_ORDER_MAX, y el puente salino por agua: un agua puente entre dos grupos de carga opuesta que no están
        en contacto directo (no es un corte de distancia)"""
        Q, c = self.Q, self.c
        if not self.con_aguas:
            return
        xw = X[self.wO]
        cumple = POSIBLE if partida else SI
        cerca, polB = self._aguas_cerca(X, xw)
        lados = []
        for pol in (self.polA,) if self.intra else (self.polA, polB):
            i, w, _ = self._pares(X[pol], xw[cerca], c["HBOND_DA_MAX"])
            at, w = pol[i], cerca[w]  # (w, el índice del agua en self.wO)
            ok, ang, d = self._hb_agua(X, at, w, partida)
            at, w, ang, d = at[ok], w[ok], ang[ok], d[ok]
            # de un grupo oxo, con cada agua cuenta un solo O: el más cercano (como en _hbond)
            if c["HBOND_HAX_MIN"] is not None and len(at):
                oxo = Q.grupo_oxo[at]
                orden = np.lexsort((d, oxo, w))
                otro = np.zeros(len(at), dtype=bool)
                otro[orden[1:]] = (oxo[orden][1:] >= 0) & (oxo[orden][1:] == oxo[orden][:-1]) \
                    & (w[orden][1:] == w[orden][:-1])
                at, w, ang, d = at[~otro], w[~otro], ang[~otro], d[~otro]
            lados.append((at, w, ang, d))
        (atA, wA, angA, dA), (atB, wB, angB, dB) = lados[0], lados[-1]
        ident = self.ident_hb

        def junta(k, q):
            """¿Vale el par del átomo k[i] del lado A con el q[i] del B? Residuos distintos, a TOPO_MIN_BONDS enlaces
            o más y, dentro de un grupo, cada par una vez (la clase de equivalentes menor, delante). Todos los pares
            en una sola búsqueda (Quimica.cerca), no una por par"""
            a, b = atA[k], atB[q]
            ok = Q.res[a] != Q.res[b]
            if self.intra:
                ok &= ident[a] < ident[b]
            ok[ok] = ~Q.cerca(a[ok], b[ok], c["TOPO_MIN_BONDS"])
            return ok
        if {"water_bridge", "salt_bridge_water"} & self.tipos and c["WATER_ORDER_MAX"] >= 1:
            k, q = _une(wA, wB)   # los pares que comparten agua
            ok = junta(k, q)
            k, q = k[ok], q[ok]
            f = (ident[atA[k]], ident[atB[q]], dA[k], dB[q], angA[k], angB[q], atA[k], atB[q], self.wO[wA[k]])
            if "water_bridge" in self.tipos:
                self._apunta("water_bridge", *f, cumple=[cumple] * len(k))
            if "salt_bridge_water" in self.tipos and len(k):
                a, b, w = f[6], f[7], f[8]
                es, ga, gb = self._salino_de(a, b)
                for k in np.nonzero(es)[0]:
                    x, y = int(ga[k]), int(gb[k])
                    if self.intra and Q.cargados[x][0] < 0:     # dentro de un grupo, el catión delante
                        x, y = y, x
                    dm = np.linalg.norm(X[Q.cargados[x][1]][:, None, :] - X[Q.cargados[y][1]][None, :, :], axis=2)
                    p, q = np.unravel_index(int(dm.argmin()), dm.shape)
                    dcen = float(np.linalg.norm(X[Q.cargados[x][1]].mean(axis=0) - X[Q.cargados[y][1]].mean(axis=0)))
                    self._apunta("salt_bridge_water", [x], [y], [dm[p, q]], [dcen], a=[Q.cargados[x][1][p]],
                                 b=[Q.cargados[y][1][q]], agua=[w[k]],
                                 cumple=[NO if (x, y) in self._directos else cumple])
        if "water_bridge2" in self.tipos and c["WATER_ORDER_MAX"] >= 2 and len(wA) and len(wB):
            ua, ub = np.unique(wA), np.unique(wB)
            i, j, dw = self._pares(xw[ua], xw[ub], c["HBOND_DA_MAX"])
            w1, w2 = ua[i], ub[j]
            ok = w1 != w2
            w1, w2 = w1[ok], w2[ok]
            ang = np.zeros(len(w1))
            for k in (0, 1):   # una de las dos da
                ang = np.maximum(ang, angulo(xw[w1], X[self.wH[w1, k]], xw[w2]))
                ang = np.maximum(ang, angulo(xw[w2], X[self.wH[w2, k]], xw[w1]))
            if not partida:
                ok = ang >= c["HBOND_DHA_MIN"]
                w1, w2 = w1[ok], w2[ok]
            # el átomo de A con su agua, esa con la otra, y la otra con el átomo de B
            k, par = _une(wA, w1)
            j, q = _une(w2[par], wB)
            k, par = k[j], par[j]
            ok = junta(k, q)
            k, q, par = k[ok], q[ok], par[ok]
            self._apunta("water_bridge2", ident[atA[k]], ident[atB[q]], dA[k], dB[q], angA[k], angB[q], atA[k],
                         atB[q], self.wO[w1[par]], self.wO[w2[par]], cumple=[cumple] * len(k))

    def frame(self, X, partida=False):
        """Las interacciones de un frame (coordenadas (n, 3) de todos los átomos del top, con su imagen). partida: es
        la estructura de partida del build (el cristal o el modelo con los H de tleap), no un frame de la dinámica:
        los puentes de H de los dadores que rotan (OH, NH3+, SH, aminas) y los de las aguas cuentan solo por
        distancia y quedan como POSIBLE; los de geometría fija (amida, Arg, Trp, His), con su ángulo"""
        X = np.asarray(X, dtype=np.float64)
        t, c = self.tipos, self.c
        if partida:
            self.partida.append(self.n_frames)
        if "hbond" in t:
            self._hbond(X, partida)
        if {"salt_bridge", "salt_bridge_water"} & t:
            self._salino(X)
        if "hydrophobic" in t:
            self._por_residuos("hydrophobic", X, self.hidA, self.hidB, c["HYD_D_MAX"])
        if {"pi_stacking", "pi_t", "cation_pi"} & t:
            self._anillos(X)
        if "halogen" in t:
            self._halogeno(X)
        if "metal" in t:
            self._metal(X)
        if {"water_bridge", "water_bridge2", "salt_bridge_water"} & t:
            self._agua(X, partida)
        if "contact" in t:
            self._por_residuos("contact", X, self.pesA, self.pesB, c["CONTACT_D_MAX"])
        self.n_frames += 1

    # --- salida ---
    def describe(self, k):
        """La interacción k: {"tipo" (sin _ba), "sentido", "ra", "rb" (residuos, desde 0), "atomos_a", "atomos_b" (los
        nombres de los átomos de la clase de equivalentes, del grupo cargado o del anillo), "clave" (la de dentro)}
        y lo de Sucesos ("salino", "grupos", "nota")"""
        Q = self.Q
        clave, a, b = self.claves[k]
        gira = clave.endswith("_ba")
        tipo = clave[:-3] if gira else clave
        x = {"tipo": tipo, "clave": clave, "sentido": ""}

        def cargado(g):
            return int(Q.cargados[g][2]), [Q.nombre(i) for i in Q.cargados[g][1]]

        def anillo(g):
            return int(self.res_anillo[g]), [Q.nombre(i) for i in self.anillos[g]]

        def atomo(g):
            if tipo in ("hbond", "water_bridge", "water_bridge2") and self.ident_hb is Q.grupo_hb:
                return int(Q.res[g]), Q.nombres_grupo_hb(g)
            return int(Q.res[g]), Q.nombres_grupo(g)
        if tipo in POR_RESIDUO:
            (ra, na), (rb, nb) = (int(a), []), (int(b), [])
        elif tipo in ("salt_bridge", "salt_bridge_water"):
            (ra, na), (rb, nb) = cargado(a), cargado(b)
            x["sentido"] = "cation-anion" if Q.cargados[a][0] > 0 else "anion-cation"
            x["grupos"] = [int(a), int(b)]
        elif tipo in ("pi_stacking", "pi_t"):
            (ra, na), (rb, nb) = anillo(a), anillo(b)
        elif tipo == "cation_pi":   # con _ba el anillo es de B
            (ra, na), (rb, nb) = (cargado(a), anillo(b)) if gira else (anillo(a), cargado(b))
            x["sentido"] = "cation-ring" if gira else "ring-cation"
        else:
            (ra, na), (rb, nb) = atomo(a), atomo(b)
            x["sentido"] = {"hbond": "acceptor-donor" if gira else "donor-acceptor",
                            "halogen": "acceptor-halogen" if gira else "halogen-acceptor",
                            "metal": "donor-metal" if gira else "metal-donor"}.get(tipo, "")
            if tipo == "halogen":
                x["nota"] = "geometric"
            es, ga, gb = self._salino_de(np.array([a]), np.array([b]))
            # el puente de H y el agua puente entre dos grupos de carga opuesta son parte de su puente salino (o
            # de su par por agua, salt_bridge_water). El de dos aguas no: no hay par por dos aguas que lo recoja
            if es[0] and tipo in ("hbond", "water_bridge"):
                x["salino"] = [int(ga[0]), int(gb[0])]
        x.update(ra=ra, rb=rb, atomos_a=na, atomos_b=nb)
        return x

    def exporta(self):
        """Lo que este motor ha visto, para juntarlo en otro motor de los mismos grupos (los frames repartidos entre
        procesos): (claves de las interacciones, columnas, frames, frames de la partida)"""
        col = {k: (np.concatenate(v) if v else np.zeros(0, np.float32 if k in REALES else np.int32))
               for k, v in self.filas.items()}
        return list(self.claves), col, self.n_frames, list(self.partida)

    def importa(self, parte):
        """Añade detrás de los frames de este motor los de otro de los mismos grupos (su exporta()): las
        interacciones se emparejan por su clave (el tipo y las dos clases, que no dependen del motor), no por su
        número, que cada motor da según el orden en que las ve"""
        claves, col, n_frames, partida = parte
        ids = np.empty(len(claves), dtype=np.int32)
        for k, clave in enumerate(claves):
            clave = tuple(clave)
            j = self.clave.get(clave)
            if j is None:
                j = self.clave[clave] = len(self.claves)
                self.claves.append(clave)
            ids[k] = j
        if len(col["frame"]):
            for k in COLUMNAS:
                x = np.asarray(col[k])
                self.filas[k].append((x + self.n_frames).astype(np.int32) if k == "frame"
                                     else ids[x] if k == "id" else x)
        self.partida += [f + self.n_frames for f in partida]
        self.n_frames += n_frames

    def sucesos(self, tiempo_ns=None):
        """Los Sucesos de los frames pasados"""
        col = {k: (np.concatenate(v) if v else np.zeros(0, np.float32 if k in REALES else np.int32))
               for k, v in self.filas.items()}
        return Sucesos(self.n_frames, [self.describe(k) for k in range(len(self.claves))], col, tiempo_ns, self.c,
                       self.partida)


# ---------------------------------------------------------------------------------------- análisis de los sucesos
def filtrar(S, tipos=("hbond",), d_max=None, ang_min=None, d2_max=None, ang2_min=None, desde_guardado=False):
    """Los sucesos con otro criterio en esos tipos, sin releer la trayectoria: los mismos sucesos con otro `cumple`
    (los de los demás tipos, igual). Más estricto: filtrar(S, d_max=3.0, ang_min=135.0) son los puentes de H 'strong'
    de los que cumplían. desde_guardado: el criterio se aplica a todo lo guardado, también a los candidatos que no
    cumplían (un criterio más laxo, o sin el ángulo en el aceptor: hasta donde se guardó; vuelven también los otros
    O de un carboxilato o un fosfato). ang2_min, en un puente de H, no se aplica a un agua ni a un O de un grupo. Un
    POSIBLE de la partida que pasa sigue POSIBLE"""
    de_tipo = np.isin(S.tipo(), tipos)
    ok = np.ones(len(S), dtype=bool)
    for valor, col, menor in ((d_max, S.d, True), (d2_max, S.d2, True), (ang_min, S.ang, False)):
        if valor is not None:
            ok &= (col <= valor) if menor else (col >= valor)
    if ang2_min is not None:
        ok &= (S.ang2 >= ang2_min) | ((S.tipo() == "hbond") & (S.n_b == 0))
    antes = np.where(S.cumple > NO, S.cumple, SI) if desde_guardado else S.cumple
    return S.con(cumple=np.where(de_tipo, np.where(ok, antes, NO), S.cumple))


def presencia(S, nivel="interaccion", sin_salinos=False, grupos=None):
    """(filas, P): P[k, f] = la fila k está (cumple) en el frame f de la dinámica. Los frames de la partida no son de
    la dinámica: no van en P, y cada fila dice en "partida" si estaba (NO, SI o POSIBLE; None sin partida). Las filas
    que no están nunca no salen. nivel: "interaccion" (una fila por interacción: una clase de átomos equivalentes
    con otra, lo que se cuenta), "residuo" (por tipo y par de residuos) o "atomos" (por tipo y par de átomos
    concretos: at_a, at_b). sin_salinos: sin los puentes de H y las aguas puente entre dos grupos de carga opuesta
    (son el puente salino: puentes_salinos los da como dato suyo). grupos: {residuo de B: nombre} de los residuos
    que se cuentan juntos (los lípidos de una membrana, que se intercambian): con "interaccion" o "residuo", una fila
    por tipo y grupo, presente si lo está con cualquiera de ellos, con "grupo" y "rb" el primero. filas: {"tipo",
    "ra", "rb", "atomos_a", "atomos_b", "sentidos", "ids", "distancia" (la media de la menor de cada frame),
    "partida"} y, por átomos, "at_a" y "at_b"}"""
    grupos = grupos or {}
    tabla = S.tabla
    S = S.presentes()
    if sin_salinos:
        S = S.con(~np.array([bool(tabla[i].get("salino")) for i in S.id.tolist()], dtype=bool))
    if nivel == "atomos":
        claves = np.stack([S.id, S.at_a, S.at_b], axis=1) if len(S) else np.zeros((0, 3), int)
        unicas, de = np.unique(claves, axis=0, return_inverse=True)
        de = de.reshape(-1)
        filas = [dict(tabla[i], sentidos=[tabla[i]["sentido"]] if tabla[i]["sentido"] else [], ids=[int(i)],
                      at_a=int(a), at_b=int(b)) for i, a, b in unicas.tolist()]
    else:
        grupo, filas, de_id = {}, [], np.zeros(len(tabla), dtype=int)
        for k in sorted(set(S.id.tolist())):
            x = tabla[k]
            clave = (x["tipo"], x["ra"], x["rb"]) if nivel == "residuo" else k
            if x["rb"] in grupos:
                clave = (x["tipo"], x["ra"], grupos[x["rb"]])
            if clave not in grupo:
                grupo[clave] = len(filas)
                filas.append({"tipo": x["tipo"], "ra": x["ra"], "rb": x["rb"], "atomos_a": [], "atomos_b": [],
                              "sentidos": [], "ids": []})
                if x["rb"] in grupos:
                    filas[-1]["grupo"] = grupos[x["rb"]]
            g = filas[grupo[clave]]
            for campo, valores in (("atomos_a", x["atomos_a"]), ("atomos_b", x["atomos_b"]),
                                   ("sentidos", [x["sentido"]] if x["sentido"] else [])):
                g[campo] += [v for v in valores if v not in g[campo]]
            g["ids"].append(k)
            de_id[k] = grupo[clave]
        de = de_id[S.id] if len(S) else np.zeros(0, int)
    estado = np.zeros((len(filas), S.n_frames), dtype=np.uint8)
    dinamica = np.ones(S.n_frames, dtype=bool)
    dinamica[S.partida] = False
    if len(S):
        np.maximum.at(estado, (de, S.frame), np.where(S.cumple == SI, 3, S.cumple))   # SI por delante de POSIBLE
        dm = np.full(estado.shape, np.inf)
        np.minimum.at(dm, (de, S.frame), S.d)
        dm = dm[:, dinamica]
        suma, cuenta = np.where(np.isfinite(dm), dm, 0.0).sum(axis=1), np.isfinite(dm).sum(axis=1)
        for k, x in enumerate(filas):
            x["distancia"] = float(suma[k] / cuenta[k]) if cuenta[k] else None
    for k, x in enumerate(filas):
        en_partida = int(estado[k, S.partida].max()) if S.partida else None
        x["partida"] = SI if en_partida == 3 else en_partida
    return filas, estado[:, dinamica] > 0


def puentes_salinos(S):
    """Una fila por par de grupos cargados con un puente salino directo en algún frame de la dinámica: {"id", "tipo",
    "ra", "rb", "atomos_a", "atomos_b", "presencia" (la serie de la dinámica), "con_hbond" (% de sus frames con un
    puente de H entre los dos grupos: es la misma interacción, no otra fila), "modos" ({"2:2": % de sus frames con 2
    átomos cargados de A y 2 de B en contacto a SALT_CONTACT_D_MAX: bidentado; "1:1", monodentado; "0:0", sin
    contacto}), "por_agua" (% de los frames de la dinámica en que no hay puente directo y un agua une los dos
    grupos: el par separado por solvente), "partida"}"""
    tabla = S.tabla
    dinamica = np.ones(S.n_frames, dtype=bool)
    dinamica[S.partida] = False
    tipo = S.tipo()
    res = []
    for k, x in enumerate(tabla):
        if x["tipo"] != "salt_bridge":
            continue
        grupos = set(x["grupos"])
        mios = (S.id == k) & (S.cumple > NO)
        P = np.zeros(S.n_frames, dtype=bool)
        P[S.frame[mios]] = True
        if not P[dinamica].any():
            continue

        def con(tipos_):
            """Los frames con un suceso de esos tipos entre los dos grupos"""
            ids = [i for i, y in enumerate(tabla) if y["tipo"] in tipos_
                   and set(y.get("salino") or y.get("grupos") or ()) == grupos]
            hay = np.zeros(S.n_frames, dtype=bool)
            hay[S.frame[np.isin(S.id, ids) & np.isin(tipo, tipos_) & (S.cumple > NO)]] = True
            return hay
        n = int(P[dinamica].sum())
        modos = {}
        for f, a, b in zip(S.frame[mios].tolist(), S.n_a[mios].tolist(), S.n_b[mios].tolist()):
            if dinamica[f]:
                modos[f"{a}:{b}"] = modos.get(f"{a}:{b}", 0) + 1
        res.append({"id": k, "tipo": "salt_bridge", "ra": x["ra"], "rb": x["rb"], "atomos_a": x["atomos_a"],
                    "atomos_b": x["atomos_b"], "presencia": P[dinamica],
                    "con_hbond": 100.0 * float((con(("hbond",)) & P)[dinamica].sum()) / n,
                    "modos": {m: 100.0 * v / n for m, v in sorted(modos.items())},
                    "por_agua": 100.0 * float((con(("salt_bridge_water",)) & ~P)[dinamica].mean()),
                    "partida": bool(P[S.partida].any()) if S.partida else None})
    return res


def ocupacion(serie):
    """{"ocupacion" (% de frames), "error" (el de la media por bloques, utils.error_media_bloques, en puntos de
    ocupación; None con una serie constante o de menos de 2 frames), "meseta", "n"}"""
    s = np.asarray(serie, dtype=float)
    res = {"ocupacion": 100.0 * float(s.mean()) if len(s) else 0.0, "error": None, "meseta": None, "n": len(s)}
    if len(s) >= 2:
        e = utils.error_media_bloques(s.tolist())
        if e and e["sd"] > 0:
            res.update(error=100.0 * e["sem"], meseta=e["meseta"])
    return res


def tramos(serie):
    """(inicio de cada tramo seguido con la interacción, su largo en frames, si el primero empieza en el borde de la
    serie, si el último acaba en él)"""
    s = np.asarray(serie, dtype=np.int8)
    if not s.any():
        return np.zeros(0, int), np.zeros(0, int), False, False
    borde = np.diff(np.concatenate(([0], s, [0])))
    ini, fin = np.nonzero(borde == 1)[0], np.nonzero(borde == -1)[0]
    return ini, fin - ini, bool(s[0]), bool(s[-1])


def cerrar_huecos(serie, hueco):
    """La serie con los huecos de hasta `hueco` frames entre dos tramos rellenos (una interacción que parpadea). Los
    de los bordes no: no se sabe si están entre dos tramos"""
    s = np.array(serie, dtype=bool)
    if hueco < 1:
        return s
    ini, largos, _, _ = tramos(~s)
    for a, n in zip(ini, largos):
        if n <= hueco and a > 0 and a + n < len(s):
            s[a:a + n] = True
    return s


def autocorrelacion(serie, max_lag=None):
    """C(t) intermitente = <h(0) h(t)> / <h> (Luzar y Chandler, Nature 1996, 379, 55): la probabilidad de que esté a
    un tiempo t de un frame en que estaba (aunque se haya roto entre medias)"""
    h = np.asarray(serie, dtype=float)
    n = len(h)
    if not h.any():
        return np.zeros(1)
    F = np.fft.rfft(h, 2 * n)
    ac = np.fft.irfft(F * np.conj(F))[:n] / (n - np.arange(n))
    return (ac / h.mean())[:max_lag or max(1, n // 2)]


def vida(serie, ns_frame=None, hueco=None):
    """{"tramos", "vida_media", "vida_max" (de los tramos seguidos, tras cerrar los huecos de hasta `hueco` frames:
    por defecto LIFE_TOL_FRAMES),
    "censurados" (los tramos cortados por un borde de la serie: su vida es una cota baja; uno que la ocupa entera
    es un tramo, no dos), "tau_int" (la integral de la
    autocorrelación intermitente sobre su valor a tiempo largo)}: en ns si se da ns_frame, y si no en frames. Depende
    de cada cuánto se guardan los frames: no es una constante física"""
    s = cerrar_huecos(serie, UMBRALES["LIFE_TOL_FRAMES"][0] if hueco is None else hueco)
    _, largos, c0, c1 = tramos(s)
    if not len(largos):
        return {"tramos": 0, "vida_media": None, "vida_max": None, "censurados": 0, "tau_int": None}
    dt = ns_frame or 1.0
    p = float(s.mean())
    tau = float(np.clip((autocorrelacion(s) - p) / max(1e-9, 1 - p), 0, None).sum() * dt) if p < 1 else None
    return {"tramos": int(len(largos)), "vida_media": float(largos.mean() * dt), "vida_max": float(largos.max() * dt),
            "censurados": int(c0) + int(c1) - int(len(largos) == 1 and c0 and c1), "tau_int": tau}
