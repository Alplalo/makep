# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later
"""
La matriz de RMSD entre todos los pares de frames (con el mejor ajuste, sin masas: la métrica `rms` del cluster de
cpptraj) con numpy, para dársela a cpptraj con `loadpairdist`. cpptraj la calcula par a par en un hilo (10 000 frames
de 718 átomos: 483 de los 515 s de su cluster). Aquí las covarianzas 3x3 de todos los pares salen de productos de
matrices (BLAS) y el RMSD de cada par del autovalor mayor de la matriz de Horn por Newton (QCP de Theobald, el código
de qcprot), por bloques de filas en varios hilos: 25 s en un hilo y 9 en tres. Los float32 que guarda cpptraj
(comprobado contra su savepairdist: con 10 000 frames, 189 de 50 millones a un ulp, en el límite del redondeo, y QCP
más cerca del valor exacto en 130 de ellos) y su fichero byte a byte cuando todos coinciden; los mismos clusters (en
hieragglo, dbscan y kmeans con su semilla, de proteínas, ligandos, lípidos, metales y clusters Fe-S). Los pares de
frames casi iguales (< CERCA: repetidos), restando coordenadas: el valor exacto (cpptraj, a 3e-8 Å de él).
"""
import struct
from concurrent.futures import ThreadPoolExecutor

import numpy as np

BLOQUE = 64      # filas de la matriz por bloque, como mucho (con 10 000 frames, tan deprisa como 128 y la mitad de
#                  memoria: 6,3 frente a 9,7 s con 4 hilos)
MEMORIA_BLOQUE = 128 * 2 ** 20  # bytes por hilo para los ~32 arrays de bloque x frames en float64 de un bloque:
#                                 con muchos frames, bloques más pequeños (20 000: 26 filas; 50 000: 16). Con 128
#                                 filas, 20 000 frames y 4 hilos eran 5,2 GB, y 50 000 con 8 pasaban de los 16 del job
PRECISION = 1e-11  # la de qcprot: el paso de Newton relativo con el que para
COTA = 1e-9        # el autovalor de Newton puede quedar por debajo de la cota de Horn (abajo) solo esto (por E0)
MAX_BYTES = 2 ** 31 - 1  # la matriz de escribir_cmatrix: su tamaño va en un entero de 32 bits con signo (n <= 32768)
CERCA = 1e-3      # Å: los pares más cercanos (frames repetidos o casi) se rehacen restando coordenadas (rmsd_restando)


def rmsd_qcp(Sxx, Sxy, Sxz, Syx, Syy, Syz, Szx, Szy, Szz, ga, gb, m):
    """RMSD con el mejor ajuste de pares de estructuras centradas, de las nueve componentes de su covarianza A^T B
    (arrays de la misma forma), las sumas de cuadrados de cada una (ga, gb) y su número de átomos m: el polinomio
    característico de la matriz de Horn y su raíz mayor por Newton desde (ga + gb)/2, como qcprot (Theobald 2005,
    Liu et al. 2010). -> (RMSD, los índices (en el array aplanado) de los pares que hay que rehacer con SVD: los que
    Newton no cerró y los que acabaron en otra raíz). La raíz mayor no baja del mayor elemento de la diagonal de la
    matriz de Horn (cociente de Rayleigh) ni pasa de E0: con una molécula en línea (sus raíces dobles) Newton podía
    saltar a la menor, y dos orientaciones de la misma geometría salían a 1,9 Å (sobre 571d612)"""
    Sxx2, Syy2, Szz2 = Sxx * Sxx, Syy * Syy, Szz * Szz
    Sxy2, Syz2, Sxz2 = Sxy * Sxy, Syz * Syz, Sxz * Sxz
    Syx2, Szy2, Szx2 = Syx * Syx, Szy * Szy, Szx * Szx
    SyzSzymSyySzz2 = 2.0 * (Syz * Szy - Syy * Szz)
    Sxx2Syy2Szz2Syz2Szy2 = Syy2 + Szz2 - Sxx2 + Syz2 + Szy2
    C2 = -2.0 * (Sxx2 + Syy2 + Szz2 + Sxy2 + Syx2 + Sxz2 + Szx2 + Syz2 + Szy2)
    C1 = (8.0 * (Sxx * Syz * Szy + Syy * Szx * Sxz + Szz * Sxy * Syx)
          - 8.0 * (Sxx * Syy * Szz + Syz * Szx * Sxy + Szy * Syx * Sxz))
    SxzpSzx, SyzpSzy, SxypSyx = Sxz + Szx, Syz + Szy, Sxy + Syx
    SyzmSzy, SxzmSzx, SxymSyx = Syz - Szy, Sxz - Szx, Sxy - Syx
    SxxpSyy, SxxmSyy = Sxx + Syy, Sxx - Syy
    Sxy2Sxz2Syx2Szx2 = Sxy2 + Sxz2 - Syx2 - Szx2
    C0 = (Sxy2Sxz2Syx2Szx2 * Sxy2Sxz2Syx2Szx2
          + (Sxx2Syy2Szz2Syz2Szy2 + SyzSzymSyySzz2) * (Sxx2Syy2Szz2Syz2Szy2 - SyzSzymSyySzz2)
          + (-SxzpSzx * SyzmSzy + SxymSyx * (SxxmSyy - Szz)) * (-SxzmSzx * SyzpSzy + SxymSyx * (SxxmSyy + Szz))
          + (-SxzpSzx * SyzpSzy - SxypSyx * (SxxpSyy - Szz)) * (-SxzmSzx * SyzmSzy - SxypSyx * (SxxpSyy + Szz))
          + (SxypSyx * SyzpSzy + SxzpSzx * (SxxmSyy + Szz)) * (-SxymSyx * SyzmSzy + SxzpSzx * (SxxpSyy + Szz))
          + (SxypSyx * SyzmSzy + SxzmSzx * (SxxmSyy - Szz)) * (-SxymSyx * SyzpSzy + SxzmSzx * (SxxpSyy - Szz)))
    forma = np.broadcast(Sxx, ga, gb).shape
    E0 = np.broadcast_to((ga + gb) * 0.5, forma).ravel()
    C0, C1, C2 = C0.ravel(), C1.ravel(), C2.ravel()
    lam, activos = E0.copy(), None
    with np.errstate(divide="ignore", invalid="ignore"):
        for _ in range(50):
            if activos is None:
                x, c0, c1, c2 = lam, C0, C1, C2
            else:
                x, c0, c1, c2 = lam[activos], C0[activos], C1[activos], C2[activos]
            x2 = x * x
            b = (x2 + c2) * x
            a = b + c1
            nuevo = x - (a * x + c0) / (2.0 * x2 * x + b + a)
            sigue = np.abs(nuevo - x) >= np.abs(PRECISION * nuevo)
            if activos is None:
                lam, activos = nuevo, np.flatnonzero(sigue)
            else:
                lam[activos] = nuevo
                activos = activos[sigue]
            if not len(activos):
                break
        r = np.sqrt(np.abs(2.0 * (E0 - lam) / m))
    diagonal = np.maximum.reduce([Sxx + Syy + Szz, Sxx - Syy - Szz, Syy - Sxx - Szz, Szz - Sxx - Syy])
    diagonal = np.broadcast_to(diagonal, forma).ravel()
    otra_raiz = np.flatnonzero((lam < diagonal - COTA * E0) | (lam > E0 * (1.0 + COTA)) | ~np.isfinite(lam))
    return r.reshape(forma), np.union1d(activos, otra_raiz)


def rmsd_svd(A, B):
    """RMSD con el mejor ajuste de A (m, 3) frente a cada estructura de B (k, m, 3), centradas, por los valores
    singulares de la covarianza (Kabsch): para lo que QCP no resuelve (un ligando de uno o dos átomos, en línea)"""
    R = np.einsum("ma,kmb->kab", A, B)
    s = np.linalg.svd(R, compute_uv=False)
    e = s[:, 0] + s[:, 1] + np.sign(np.linalg.det(R)) * s[:, 2]
    r2 = (np.einsum("ma,ma->", A, A) + np.einsum("kma,kma->k", B, B) - 2.0 * e) / A.shape[0]
    return np.sqrt(np.maximum(r2, 0.0))


def rmsd_restando(A, B):
    """RMSD con el mejor ajuste de A (m, 3) frente a cada estructura de B (k, m, 3), centradas, girando B con la
    rotación de Kabsch y restando las coordenadas: sin restar sumas de cuadrados casi iguales, que en dos frames casi
    iguales (repetidos, 1e-4 Å) dejan un error de hasta 1e-6 Å (QCP) o 3e-8 (cpptraj); así, el valor exacto"""
    R = np.einsum("ma,kmb->kab", A, B)
    U, _, Vt = np.linalg.svd(R)
    d = np.sign(np.linalg.det(U @ Vt))
    U[:, :, 2] *= d[:, None]
    giro = U @ Vt                                       # A @ giro ~ B
    dif = np.einsum("ma,kab->kmb", A, giro) - B
    return np.sqrt(np.einsum("kmb,kmb->k", dif, dif) / A.shape[0])


def cabe_en_cmatrix(n):
    """¿Cabe la matriz de n frames en el fichero de savepairdist (escribir_cmatrix)? Hasta 32 768 frames"""
    return 4 * (n * (n - 1) // 2) <= MAX_BYTES


def bloque_para(n):
    """Las filas por bloque con n frames: BLOQUE, o menos para que un hilo no pase de MEMORIA_BLOQUE (16 como poco)"""
    return max(16, min(BLOQUE, MEMORIA_BLOQUE // (32 * 8 * max(n, 1))))


def matriz_rmsd(X, hilos=1, bloque=None):
    """Coordenadas (frames, átomos, 3) -> el triángulo superior de la matriz de RMSD (i < j, fila a fila: el orden de
    la de cpptraj) en float32. El bloque (filas a la vez por hilo) no cambia ningún valor"""
    X = np.asarray(X, dtype=np.float64)
    n, m = X.shape[0], X.shape[1]
    bloque = bloque or bloque_para(n)
    X = X - X.mean(axis=1, keepdims=True)
    G = np.einsum("ijk,ijk->i", X, X)
    comp = [np.ascontiguousarray(X[:, :, a]) for a in range(3)]
    salida = np.empty(n * (n - 1) // 2, dtype=np.float32)

    def hacer(r0):
        r1 = min(n - 1, r0 + bloque)
        S = [comp[a][r0:r1] @ comp[b][r0:].T for a in range(3) for b in range(3)]
        r, sin_converger = rmsd_qcp(*S, G[r0:r1, None], G[None, r0:], m)
        # las filas con algún par (de los de i < j) que Newton no cerró: con SVD
        fil, col = np.unravel_index(sin_converger, r.shape)
        malos = set(fil[col > fil].tolist())
        for i in range(r0, r1):
            p = i * n - i * (i + 1) // 2
            fila = r[i - r0, i + 1 - r0:]
            if m < 3 or (i - r0) in malos or not np.isfinite(fila).all():
                fila = rmsd_svd(X[i], X[i + 1:])
            cerca = np.flatnonzero(fila < CERCA)
            if len(cerca) and m >= 3:
                fila = fila.copy()
                fila[cerca] = rmsd_restando(X[i], X[i + 1 + cerca])
            salida[p:p + n - i - 1] = fila
        return r1

    with ThreadPoolExecutor(max_workers=max(1, hilos)) as pool:
        list(pool.map(hacer, range(0, max(n - 1, 0), bloque)))
    return salida


def matriz_rmsd_sin_ajuste(X, hilos=1, bloque=None):
    """Como matriz_rmsd, sin ajuste (la métrica `rms ... nofit` del cluster de cpptraj: la de los ligandos, su pose en
    el marco de la proteína): la raíz de la media de los cuadrados de las diferencias de coordenadas, restando, como
    cpptraj. Los mismos float32 que su savepairdist (20 frames de :1-8&!@H= de 4DST: todos iguales)"""
    X = np.asarray(X, dtype=np.float64)
    n, m = X.shape[0], X.shape[1]
    bloque = bloque or bloque_para(n)
    salida = np.full(n * (n - 1) // 2, np.nan, dtype=np.float32)  # un bloque sin hacer, a la vista

    def hacer(r0):
        r1 = min(n - 1, r0 + bloque)
        for i in range(r0, r1):
            p = i * n - i * (i + 1) // 2
            dif = X[i + 1:] - X[i]
            salida[p:p + n - i - 1] = np.sqrt(np.einsum("kmb,kmb->k", dif, dif) / m)
        return r1

    with ThreadPoolExecutor(max_workers=max(1, hilos)) as pool:
        list(pool.map(hacer, range(0, max(0, n - 1), bloque)))
    return salida


def escribir_cmatrix(ruta, matriz, n, metrica):
    """La matriz de pares (el triángulo superior en float32) en el NetCDF de 64 bits de cpptraj (Conventions
    CPPTRAJ_CMATRIX 1.0, sin sieve): lo que escribe `savepairdist` byte a byte, para `loadpairdist`. metrica = su
    MetricDescription ('rms <máscara>')"""
    def nombre(s):
        b = s.encode("ascii")
        return struct.pack(">i", len(b)) + b + b"\0" * (-len(b) % 4)

    def atributo(clave, texto):
        b = texto.encode("ascii")
        return nombre(clave) + struct.pack(">ii", 2, len(b)) + b + b"\0" * (-len(b) % 4)

    msize = n * (n - 1) // 2
    if not cabe_en_cmatrix(n):
        raise ValueError(f"{n} frames: the matrix ({4 * msize} bytes) does not fit in the file of savepairdist")
    cab = b"CDF\x02" + struct.pack(">i", 0)
    cab += struct.pack(">ii", 10, 3) + nombre("n_original_frames") + struct.pack(">i", n)
    cab += nombre("n_rows") + struct.pack(">i", n) + nombre("msize") + struct.pack(">i", msize)
    cab += struct.pack(">ii", 12, 3) + atributo("Conventions", "CPPTRAJ_CMATRIX") + atributo("Version", "1.0")
    cab += atributo("MetricDescription", metrica) + struct.pack(">ii", 11, 2)
    sieve = nombre("sieve") + struct.pack(">i", 0) + struct.pack(">iiii", 0, 0, 4, 4)
    datos = nombre("matrix") + struct.pack(">ii", 1, 2) + struct.pack(">iiii", 0, 0, 5, 4 * msize)
    inicio = len(cab) + len(sieve) + 8 + len(datos) + 8
    with open(ruta, "wb") as f:
        f.write(cab + sieve + struct.pack(">q", inicio) + datos + struct.pack(">q", inicio + 4))
        f.write(struct.pack(">i", 1))
        f.write(np.asarray(matriz, dtype=">f4").tobytes())
