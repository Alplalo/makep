# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: GPL-3.0-or-later
"""
La SASA de LCPO (Weiser, Shenkin y Still, J. Comput. Chem. 1999) que da `surf` de cpptraj (Action_Surf), con numpy y
scipy, para sasa.py. cpptraj busca los vecinos de cada átomo entre todos los demás (n² distancias por frame) y repite
todo en cada `surf`: con un ligando, la proteína, el complejo y el receptor (que es la proteína otra vez) son tres
pasadas enteras (4DST: 25 ms por frame cada una). Aquí los vecinos salen de un cKDTree, los pares de vecinos de cada
átomo de un producto de matrices dispersas, y el complejo se calcula una vez: en la proteína, el receptor de cada
ligando o el ligando aislado cambian solo los átomos que tocan lo que se quita, y solo esos se rehacen. Los frames, en
hilos. El job de 4DST, 3 veces más deprisa; con 14 000 átomos y tres ligandos, 6; con 44 000, un `surf` 3.

Las mismas cuentas que cpptraj, en su orden (sus radios y P1-P4 por elemento, tipo y enlaces, la misma prueba de
vecinos, las mismas fórmulas), salvo una suma: la de los aj-k de todos los pares de vecinos de cada átomo, que
cpptraj hace seguida y aquí por vecino j: con 4DST, a unos ulp del valor de cpptraj (1e-11 Å² de 9000) y los mismos
valores con los 4 decimales que escribe.
"""
import numpy as np

OFFSET = 1.4    # se suma a los radios de van der Waals (la sonda del agua): el `offset` de surf
NBRCUT = 2.5    # solo los átomos con un radio (más el offset) mayor tienen vecinos: el `nbrcut` de surf
PI, TWOPI, FOURPI = 3.141592653589793, 6.283185307179586, 12.566370614359172  # Constants.h de cpptraj

# Los números atómicos que cpptraj conoce (AtomicElementNum_ de Atom.cpp): con otro (Eu, Gd, U...) saca el elemento
# del nombre del átomo, y entonces lo hace cpptraj
Z_CPPTRAJ = {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29,
             30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47, 48, 49, 50, 51, 52, 53, 54, 55, 56,
             62, 71, 72, 73, 74, 75, 76, 77, 78, 79, 80, 81, 82, 83, 84, 85, 86, 87, 88}

# Radio y P1-P4 de Action_Surf::SetAtomLCPO (de gbsa=1 de sander): por elemento y número de vecinos pesados
_C4 = {1: (1.70, 0.77887, -0.28063, -0.0012968, 0.00039328), 2: (1.70, 0.56482, -0.19608, -0.0010219, 0.0002658),
       3: (1.70, 0.23348, -0.072627, -0.00020079, 0.00007967), 4: (1.70, 0.0, 0.0, 0.0, 0.0)}
_C = {2: (1.70, 0.51245, -0.15966, -0.00019781, 0.00016392), 3: (1.70, 0.070344, -0.019015, -0.000022009, 0.000016875)}
_C_DEFECTO = (1.70, 0.77887, -0.28063, -0.0012968, 0.00039328)
_O = {1: (1.60, 0.77914, -0.25262, -0.0016056, 0.00035071), 2: (1.60, 0.49392, -0.16038, -0.00015512, 0.00016453)}
_N3 = {1: (1.65, 0.078602, -0.29198, -0.0006537, 0.00036247), 2: (1.65, 0.22599, -0.036648, -0.0012297, 0.000080038),
       3: (1.65, 0.051481, -0.012603, -0.00032006, 0.000024774)}
_N = {1: (1.65, 0.73511, -0.22116, -0.00089148, 0.0002523), 2: (1.65, 0.41102, -0.12254, -0.000075448, 0.00011804),
      3: (1.65, 0.062577, -0.017874, -0.00008312, 0.000019849)}
_P = {3: (1.90, 0.3865, -0.18249, -0.0036598, 0.0004264), 4: (1.90, 0.03873, -0.0089339, 0.0000083582, 0.0000030381)}


def _lcpo_atomo(z, tipo, n_enlaces, pesados):
    """(radio, P1, P2, P3, P4, aviso) de un átomo: los mismos casos y el mismo orden que SetAtomLCPO. aviso = lo que
    cpptraj dice de él (un número de enlaces raro, un elemento sin parámetros), o None"""
    t0, t1 = tipo[:1].upper(), tipo[1:2].upper()
    if z == 6:
        tabla = _C4 if n_enlaces == 4 else _C
        if pesados in tabla:
            return tabla[pesados] + (None,)
        return _C_DEFECTO + (f"unusual number of bonds ({pesados})",)
    if z == 8:
        if t0 == "O" and t1 == "":
            return (1.60, 0.68563, -0.1868, -0.00135573, 0.00023743, None)
        if t0 == "O" and t1 == "2":
            return (1.60, 0.88857, -0.33421, -0.0018683, 0.00049372, None)
        if pesados in _O:
            return _O[pesados] + (None,)
        return (1.60, 0.77914, -0.25262, -0.0016056, 0.00035071, f"unusual number of bonds ({pesados})")
    if z == 7:
        tabla = _N3 if (t0 == "N" and t1 == "3") else _N
        if pesados in tabla:
            return tabla[pesados] + (None,)
        return (1.65, 0.078602, -0.29198, -0.0006537, 0.00036247, f"unusual number of bonds ({pesados})")
    if z == 16:
        if t0 == "S" and t1 == "H":
            return (1.90, 0.7722, -0.26393, 0.0010629, 0.0002179, None)
        return (1.90, 0.54581, -0.19477, -0.0012873, 0.00029247, None)
    if z == 15:
        if pesados in _P:
            return _P[pesados] + (None,)
        return (1.90, 0.3865, -0.18249, -0.0036598, 0.0004264, f"unusual number of bonds ({pesados})")
    if z == 1:
        return (0.0, 0.0, 0.0, 0.0, 0.0, None)
    if t0 == "Z":
        return (0.0, 0.0, 0.0, 0.0, 0.0, None)
    if t0 == "M" and t1 == "G":
        return (1.18, 0.49392, -0.16038, -0.00015512, 0.00016453, None)
    if t0 == "F":
        return (1.47, 0.68563, -0.1868, -0.00135573, 0.00023743, None)
    return (1.70, 0.51245, -0.15966, -0.00019781, 0.00016392, "carbon parameters (unknown atom)")


def parametros(z, tipos, enlaces):
    """Radios (con el offset) y P1-P4 de cada átomo del top, como cpptraj: z = números atómicos, tipos = los de Amber
    (AMBER_ATOM_TYPE), enlaces = pares de índices (con H y sin H). -> (radios, P (n, 4), {átomo: aviso})"""
    n = len(z)
    n_enlaces, pesados = [0] * n, [0] * n
    for a, b in enlaces:
        n_enlaces[a] += 1
        n_enlaces[b] += 1
        if z[b] != 1:
            pesados[a] += 1
        if z[a] != 1:
            pesados[b] += 1
    radios, P, avisos = np.zeros(n), np.zeros((n, 4)), {}
    for i in range(n):
        r, p1, p2, p3, p4, aviso = _lcpo_atomo(z[i], tipos[i], n_enlaces[i], pesados[i])
        radios[i] = r + OFFSET
        P[i] = (p1, p2, p3, p4)
        if aviso:
            avisos[i] = aviso
    return radios, P, avisos


def sumas_seguidas(indptr, datos):
    """La suma de cada fila de un CSR sumando de izquierda a derecha, como el bucle de cpptraj (np.sum y reduceat
    suman por parejas: otro redondeo)"""
    n = len(indptr) - 1
    largo = np.diff(indptr)
    ancho = int(largo.max()) if n and len(datos) else 0
    if not ancho:
        return np.zeros(n)
    M = np.zeros((n, ancho))
    M[np.repeat(np.arange(n), largo), np.arange(len(datos)) - np.repeat(indptr[:-1], largo)] = datos
    return np.cumsum(M, axis=1)[:, -1]


def suma_seguida(valores):
    """La suma de izquierda a derecha (la de SA += ... en cpptraj)"""
    return float(np.cumsum(valores)[-1]) if len(valores) else 0.0


class LCPO:
    """La SASA de `surf <máscara> solutemask <entorno>` de cpptraj para varias parejas (entorno, máscara) en cada frame,
    con los vecinos de la unión de los entornos calculados una vez por frame"""

    def __init__(self, radios, P, pedidos):
        self.radios, self.P = radios, P
        union = sorted({int(a) for entorno, _ in pedidos for a in entorno})
        self.union = np.asarray(union, dtype=np.int64)
        self.pesados = self.union[radios[self.union] > NBRCUT]  # los que tienen vecinos (HeavyAtoms_ de cpptraj)
        self.r = radios[self.pesados]
        self.Pp = P[self.pesados]
        self.Si = (self.r * self.r) * FOURPI
        self.rmax = 2.0 * float(self.r.max()) + 0.01 if len(self.pesados) else 0.0
        local = {int(a): k for k, a in enumerate(self.pesados)}
        n = len(self.pesados)
        self.entornos, self.pedidos = [], []
        claves = {}
        for entorno, mascara in pedidos:
            entorno = sorted({int(a) for a in entorno})
            mascara = {int(a) for a in mascara}
            clave = tuple(entorno)
            if clave not in claves:
                dentro = np.zeros(n, dtype=bool)
                dentro[[local[a] for a in entorno if a in local]] = True
                claves[clave] = len(self.entornos)
                self.entornos.append(dentro)
            # los átomos sin vecinos (radio <= nbrcut) de la máscara: P1·Si, que cpptraj suma a cada término
            sin = 0.0
            for a in entorno:
                if radios[a] <= NBRCUT and a in mascara:
                    sin += P[a, 0] * ((radios[a] * radios[a]) * FOURPI)
            sel = np.array([local[a] for a in entorno if a in local and a in mascara], dtype=np.int64)
            self.pedidos.append((claves[clave], sel, sin))

    def _aristas(self, Y):
        """Los pares de vecinos (los radios se tocan: r_i + r_j > d_ij, la d como DIST2_NoImage) en las dos
        direcciones, ordenados por (i, j): (fila, columna, d, indptr)"""
        from scipy.spatial import cKDTree
        n = len(Y)
        pares = cKDTree(Y).query_pairs(self.rmax, output_type="ndarray")
        p, q = pares[:, 0], pares[:, 1]
        dx = Y[p] - Y[q]
        d = np.sqrt(dx[:, 0] * dx[:, 0] + dx[:, 1] * dx[:, 1] + dx[:, 2] * dx[:, 2])
        si = (self.r[p] + self.r[q]) > d
        p, q, d = p[si], q[si], d[si]
        fil, col, dd = np.concatenate([p, q]), np.concatenate([q, p]), np.concatenate([d, d])
        orden = np.argsort(fil * n + col)  # claves distintas: da igual que no sea estable
        fil, col, dd = fil[orden], col[orden], dd[orden]
        return fil, col, dd, np.searchsorted(fil, np.arange(n + 1))

    def _terminos(self, filas, fil, col, dd, indptr):
        """El término P1·Si + P2·Σaij + P3·Σajk + P4·Σaij·Σajk de cada átomo de `filas` (índices locales) con los
        vecinos de las aristas dadas, como el bucle de cpptraj"""
        import scipy.sparse as sp
        n = len(self.pesados)
        vi, vj = self.r[fil], self.r[col]
        vi2, vj2 = vi * vi, vj * vj
        aij = TWOPI * vi * (vi - (dd * 0.5) - ((vi2 - vj2) / (2.0 * dd)))   # i = fila, j = columna
        ajk = PI * vi * ((2.0 * vi) - dd - ((vi2 - vj * vj) / dd))         # j = fila, k = columna
        A = sp.csr_matrix((np.ones(len(fil)), col, indptr), shape=(n, n))
        W = sp.csr_matrix((ajk, col, indptr), shape=(n, n))
        Aij = sp.csr_matrix((aij, col, indptr), shape=(n, n))
        if len(filas) < n:
            A, Aij = A[filas], Aij[filas]
        # S[i, j] = la suma de ajk[j, k] de los k vecinos de i y de j, de k menor a mayor (csr_matmat suma siguiendo
        # la fila de A): la sumajk_2 de cpptraj. Solo hace falta en las aristas (i, j)
        S = A.multiply(A @ W.T.tocsr()).tocsr()
        S.sort_indices()
        aij_s = Aij.multiply(S).tocsr()
        aij_s.sort_indices()
        sumaij = sumas_seguidas(Aij.indptr, Aij.data)
        sumajk = sumas_seguidas(S.indptr, S.data)          # cpptraj la suma seguida por (j, k): otro redondeo
        sumaijajk = sumas_seguidas(aij_s.indptr, aij_s.data)
        Pp = self.Pp[filas]
        return ((Pp[:, 0] * self.Si[filas]) + (Pp[:, 1] * sumaij)) + (Pp[:, 2] * sumajk) + (Pp[:, 3] * sumaijajk)

    def frame(self, X):
        """X = coordenadas del frame (átomos, 3) en float64 -> la SASA (Å²) de cada pareja, en su orden"""
        n = len(self.pesados)
        if n:
            fil, col, dd, indptr = self._aristas(X[self.pesados])
            todos = self._terminos(np.arange(n), fil, col, dd, indptr)
        terminos = []
        for dentro in self.entornos:
            t = todos if n else np.zeros(0)
            if n and not dentro.all():
                tocadas = np.unique(fil[dentro[fil] & ~dentro[col]])  # los que tienen de vecino algo que se quita
                if len(tocadas):
                    quedan = dentro[fil] & dentro[col]
                    f2, c2, d2 = fil[quedan], col[quedan], dd[quedan]
                    t = todos.copy()
                    t[tocadas] = self._terminos(tocadas, f2, c2, d2, np.searchsorted(f2, np.arange(n + 1)))
            terminos.append(t)
        return [suma_seguida(terminos[e][sel] + sin) for e, sel, sin in self.pedidos]


def calcular(archivo_top, trayectoria, inicio, fin, paso, pedidos, hilos=1):
    """`surf <máscara> solutemask <entorno>` de cpptraj para cada pedido (nombre, átomos del entorno, átomos de la
    máscara; índices desde 0) en los frames inicio..fin (desde 1 y los dos dentro, como trajin) de paso en paso de la
    trayectoria (NetCDF), con `hilos` frames a la vez: ({nombre: [SASA de cada frame]}, {átomo: aviso}).
    ValueError si no se puede hacer igual que cpptraj (un top sin números atómicos, otro número de átomos): entonces,
    cpptraj"""
    from concurrent.futures import ThreadPoolExecutor
    from utils import _seccion_top, enlaces_top, netcdf_variables

    z = [int(x) for x in _seccion_top(archivo_top, "ATOMIC_NUMBER", 8)]
    tipos = _seccion_top(archivo_top, "AMBER_ATOM_TYPE", 4)
    union = sorted({int(a) for _, entorno, _ in pedidos for a in entorno})
    if not z or len(z) != len(tipos):
        raise ValueError(f"{archivo_top} has no atomic numbers")
    if any(z[a] <= 0 for a in union):  # cpptraj sacaría el elemento de la masa o del nombre
        raise ValueError(f"{archivo_top} has atoms without an atomic number")
    otros = sorted({z[a] for a in union} - Z_CPPTRAJ)
    if otros:  # cpptraj sacaría su elemento del nombre
        raise ValueError(f"atomic numbers that cpptraj does not know ({', '.join(map(str, otros))})")
    radios, P, avisos = parametros(z, tipos, enlaces_top(archivo_top))
    coords = netcdf_variables(trayectoria)["coordinates"]
    if coords.shape[1] != len(z):
        raise ValueError(f"{trayectoria} has {coords.shape[1]} atoms and {archivo_top} {len(z)}")
    if not 1 <= inicio <= fin <= len(coords):
        raise ValueError(f"frames {inicio}-{fin} of {len(coords)}")
    calculo = LCPO(radios, P, [(entorno, mascara) for _, entorno, mascara in pedidos])

    def uno(f):
        return calculo.frame(np.asarray(coords[f], dtype=np.float64))  # los float32 del NetCDF, como cpptraj

    with ThreadPoolExecutor(max_workers=max(1, hilos)) as pool:
        filas = list(pool.map(uno, range(inicio - 1, fin, paso)))
    valores = {nombre: [fila[k] for fila in filas] for k, (nombre, _, _) in enumerate(pedidos)}
    return valores, {a: avisos[a] for a in union if a in avisos}


def escribir_dat(ruta, valores):
    """Las series ({nombre: valores}) en un fichero de datos como el de cpptraj: '#Frame' y cada nombre en su columna,
    y cada frame (desde 1) con %8i y sus valores con %12.4f"""
    nombres = list(valores)
    with open(ruta, "w") as f:
        f.write("%-8s" % "#Frame" + "".join(" %12s" % n for n in nombres) + "\n")
        for k, fila in enumerate(zip(*(valores[n] for n in nombres)), 1):
            f.write("%8i" % k + "".join(" %12.4f" % v for v in fila) + "\n")
