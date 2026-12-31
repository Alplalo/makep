# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
La PCA (el job pca: pca_results, cpptraj) en makep report: la varianza de los primeros
modos y la superficie de energía libre sobre PC1 y PC2. compare no la compara (el mapa común es makep landscape).
Antes vivía en report.py. Solo biblioteca estándar (portal, Python 3.7).
"""

import os

import tema
from piezas import tabla, texto_fel
from tema import e
from utils import columnas_dat, leer_json
from metodos_proyecto import _opcion, _sobre


def seccion():
    valores = columnas_dat("pca_results/pca_eigenval.xvg", 1)[0]
    if not valores:
        return ""
    total = sum(valores)
    if not total > 1e-12:  # la de una PCA que falló (covarianza nula: los frames iguales): antes paraba el informe entero
        return ("<h2 id='pca'>PCA</h2>"
                + "<p class='nota'>⚠ The PCA failed: its eigenvalues are all zero (the frames of the range are the same "
                  "structure, or there is only one). See pca.out, and submit it again with another range.</p>")
    filas, acumulado = [], 0.0
    for i, v in enumerate(valores[:10], start=1):
        acumulado += 100 * v / total
        filas.append((e(i), e(f"{v:.3f}"), e(f"{100 * v / total:.1f}"), e(f"{acumulado:.1f}")))
    partes = ["<h2 id='pca'>PCA</h2>", "<h3>Variance per mode (first 10)</h3>",
              tabla(["Mode", "Eigenvalue (nm²)", "% variance", "% cumulative"], filas, numericas=(0, 1, 2, 3))]
    if os.path.exists("pca_results/fel_pc1_pc2.png"):
        info = leer_json("pca_results/fel_pc1_pc2.json", {})
        minimo = (f" Minimum at PC1 = {info['min_x']:.2f} nm, PC2 = {info['min_y']:.2f} nm ({info['frames']} frames)."
                  if info else "") + (f" Warning: {info['aviso']}." if info.get("aviso") else "")
        partes += ["<h3>Free energy surface (PC1 / PC2)</h3>",
                   texto_fel(info.get("temperatura")).replace("</p>", e(minimo) + "</p>"),
                   tema.galeria(["pca_results/fel_pc1_pc2.png"])]
    return "".join(partes)


def parrafo_metodos(ms, n, cita):
    """Las frases de methods.txt de pca (metodos_proyecto.texto_analisis las junta en el orden de
    ORDEN_PARRAFOS): ms, sus [(réplica, metadatos)]; n, las réplicas del proyecto; cita(clave), su referencia"""
    frases = []
    grupo = [x for x in _opcion(ms, "grupo") if x]
    frases.append(f"The principal component analysis{' of the ' + grupo[0] + ' atoms' if len(grupo) == 1 else ''} "
                  f"was done with gmx covar and gmx anaeig of GROMACS{cita('gromacs')}{_sobre(ms, n)}, "
                  "and the free energy surface on the first two components as -kT ln P of their histogram at "
                  "the temperature of the run.")
    return frases
