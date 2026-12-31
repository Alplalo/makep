# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Superficie de energía libre 2D (free energy landscape) de dos variables de la dinámica:

    G(x, y) = -kT ln P(x, y)      (kcal/mol, con el mínimo en 0)

P sale del histograma 2D de los frames. Las casillas sin ningún frame no tienen energía (no se han visitado: en
blanco, no "energía alta"). Es una estimación: con frames correlacionados o una dinámica corta, las barreras y
los mínimos poco visitados tienen mucho error; las regiones con más de ~4-5 kcal/mol apenas tienen frames.

Lo usan pca.py (PC1 frente a PC2) y medidas.py (los pares de medidas que pida el usuario). Necesita numpy y
matplotlib (en el job, no en el portal).
"""

import numpy as np

import estilo

R_KCAL = 0.0019872041   # kcal/(mol K)
POCOS_FRAMES = 1000     # por debajo, la superficie es muy ruidosa: se avisa
G_MAX = 6.0             # kcal/mol: escala de color y contornos hasta aquí (más arriba casi no hay frames)


def n_casillas(n_puntos):
    """Casillas por eje: ~sqrt(n)/2, entre 10 y 60 (pocas con pocos frames: si no, el histograma es ruido)"""
    return int(min(60, max(10, np.sqrt(max(n_puntos, 1)) / 2)))


def superficie(x, y, temperatura=300.0, casillas=None):
    """-> (G [casillas_x × casillas_y] con NaN donde no hay frames, bordes x, bordes y)"""
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    validos = np.isfinite(x) & np.isfinite(y)
    x, y = x[validos], y[validos]
    n = casillas or n_casillas(len(x))
    cuentas, bx, by = np.histogram2d(x, y, bins=n)
    with np.errstate(divide="ignore"):
        g = -R_KCAL * temperatura * np.log(cuentas / cuentas.sum())
    g[cuentas == 0] = np.nan
    g -= np.nanmin(g)
    return g, bx, by


def minimo(g, bx, by):
    """(x, y) del centro de la casilla con G = 0"""
    i, j = np.unravel_index(np.nanargmin(g), g.shape)
    return (bx[i] + bx[i + 1]) / 2, (by[j] + by[j + 1]) / 2


def guardar_dat(ruta, g, bx, by, etiqueta_x, etiqueta_y):
    """Superficie en texto (x, y, G; una línea en blanco entre filas, como lee gnuplot)"""
    cx, cy = (bx[:-1] + bx[1:]) / 2, (by[:-1] + by[1:]) / 2
    with open(ruta, "w") as f:
        f.write(f"# {etiqueta_x}  {etiqueta_y}  G(kcal/mol)   (nan = no frames)\n")
        for i, xi in enumerate(cx):
            for j, yj in enumerate(cy):
                f.write(f"{xi:12.5f} {yj:12.5f} {g[i, j]:10.4f}\n")
            f.write("\n")


MIN_FRAMES = 10  # con menos no hay histograma que valga: no se dibuja (quien la pide lo dice)


def dibujar(x, y, etiqueta_x, etiqueta_y, ruta_sin_ext, rotulo=None, temperatura=300.0):
    """
    Figura de la superficie (relleno + contornos cada 1 kcal/mol + mínimo global marcado) en PNG + PDF y su .dat.
    Devuelve {"min_x", "min_y", "frames", "casillas", "temperatura"} o None si no hay datos (menos de MIN_FRAMES).
    """
    # los frames con las dos coordenadas (sin los NaN): con 50 válidos y 5000 NaN decía "5050 frames" sin aviso, y
    # con todo NaN se caía (All-NaN slice)
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    validos = np.isfinite(x) & np.isfinite(y)
    x, y = x[validos], y[validos]
    if len(x) < MIN_FRAMES:
        return None
    g, bx, by = superficie(x, y, temperatura)
    cx, cy = (bx[:-1] + bx[1:]) / 2, (by[:-1] + by[1:]) / 2
    techo = min(G_MAX, float(np.nanmax(g))) or 1.0
    niveles = np.arange(0, techo + 0.25, 0.25)
    if len(niveles) < 2:
        niveles = np.array([0.0, techo])
    # Secuencial de un solo tono (el azul de la paleta): oscuro = mínimo; sin frames = fondo
    import matplotlib.colors as mcolors
    mapa = mcolors.LinearSegmentedColormap.from_list("fel", ["#08306B", estilo.color(0), "#9ECAE1", "#D6E6F4"])
    mapa.set_bad(alpha=0)
    fig, ax = estilo.figura(estilo.UNA_COLUMNA, 2.7)
    gt = np.clip(g.T, 0, techo)
    relleno = ax.contourf(cx, cy, gt, levels=niveles, cmap=mapa, extend="neither")
    for c in getattr(relleno, "collections", []):
        c.set_rasterized(True)
    ax.contour(cx, cy, gt, levels=np.arange(1, techo + 0.01, 1.0), colors=estilo.NEGRO, linewidths=0.35, alpha=0.6)
    mx, my = minimo(g, bx, by)
    ax.plot(mx, my, marker="x", color="white", markersize=5, markeredgewidth=1.2)
    ax.set_xlabel(etiqueta_x)
    ax.set_ylabel(etiqueta_y)
    barra = fig.colorbar(relleno, ax=ax, pad=0.02, fraction=0.06)
    barra.set_label("ΔG (kcal/mol)")
    barra.set_ticks(np.arange(0, techo + 0.01, 1.0))
    barra.outline.set_linewidth(0.5)
    if rotulo:
        estilo.rotulo(ax, rotulo)
    estilo.guardar(fig, ruta_sin_ext)
    guardar_dat(ruta_sin_ext + ".dat", g, bx, by, etiqueta_x, etiqueta_y)
    info = {"min_x": round(float(mx), 4), "min_y": round(float(my), 4), "frames": int(len(x)),
            "casillas": int(len(cx)), "temperatura": temperatura}
    if len(x) < POCOS_FRAMES:
        info["aviso"] = (f"only {len(x)} frames: very noisy surface (better > {POCOS_FRAMES}: lower the stride "
                         "or use a longer range)")
    return info
