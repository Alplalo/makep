# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
"Simulation setup" en el report de una réplica: qué sistema es y cómo se simula, lo que
se pregunta siempre y que el capítulo System no decía (solo ficheros). Del build (01_build/system.json: campo de
fuerzas, agua, caja o membrana, átomos, aguas, iones, carga, ligandos, HMR) y de la entrada de la producción (mdin, con
las reglas de metodos_proyecto.py: colectivo, temperatura, paso, termostato, barostato, corte, cada cuánto se guarda,
el programa). Debajo, el borrador de métodos del proyecto (metodos_proyecto.metodos_proyecto, el mismo texto que
methods.txt, sin escribir nada) con "Copy methods". Solo biblioteca estándar (portal, Python 3.7).
"""

import os

import metodos
import metodos_proyecto
from utils import RE_SALIDA_BLOQUE, leer_sistema


from tema import e  # noqa: E402


CAJAS = {"octahedron": "truncated octahedron", "box": "rectangular box"}  # [general] box de system.conf


def datos_build(r, estado):
    """El system.json del build de ese estado ({} sin él)"""
    from modulos import proyecto
    return leer_sistema(proyecto.carpeta_build(r, estado)) or {}


def texto_carga(carga):
    """La carga neta del sistema: entera si lo es (la suma de las cargas parciales de la topología deja un resto: en
    7BW1, 0.0001), con dos decimales si no"""
    c = float(carga)
    return f"{round(c):d}" if abs(c - round(c)) < 0.01 else f"{c:.2f}"


def filas_build(datos, ligandos_build):
    """Las filas del sistema montado: [(qué, valor)]. ligandos_build: la de report ('9LI (bcc +1)')"""
    g = (datos.get("configuracion") or {}).get("general", {})
    filas = []
    if g.get("force_field"):
        filas.append(("Force field", g["force_field"]))
    if g.get("water"):
        filas.append(("Water model", g["water"].upper()))
    membrana = datos.get("membrana")
    if membrana:
        filas.append(("Membrane", ":".join(membrana.get("lipidos") or [])
                      + (f" ({':'.join(str(x) for x in membrana['proporcion'])})"
                         if len(membrana.get("lipidos") or []) > 1 and membrana.get("proporcion") else "")))
        if membrana.get("caja"):
            filas.append(("Box", " x ".join(f"{x:.0f}" for x in membrana["caja"]) + " Å"))
    elif g.get("box"):
        filas.append(("Box", CAJAS.get(g["box"], g["box"]) + (f", {g['buffer']} Å around the solute"
                                                                if g.get("buffer") else "")))
    if datos.get("atomos") is not None:
        filas.append(("Atoms", f"{datos['atomos']:,}"))
    aguas = datos.get("aguas_topologia") or datos.get("aguas_caja")
    if aguas:
        filas.append(("Waters", f"{aguas:,}"))
    if datos.get("pares_sal") is not None:
        filas.append(("Salt", (f"{g['salt']} M " if g.get("salt") else "")
                      + f"{g.get('cation', 'cation')} and {g.get('anion', 'anion')}, {datos['pares_sal']} pairs"))
    if datos.get("carga") is not None:
        filas.append(("Net charge", texto_carga(datos["carga"])))
    lig = ligandos_build(datos)
    if lig and lig != "-":
        filas.append(("Ligands", lig))
    if datos:
        filas.append(("Hydrogen mass repartitioning", "yes" if datos.get("hmr") else "no"))
    return filas


def filas_produccion(carpeta="."):
    """Las filas de la producción, de su mdin (las reglas de metodos_proyecto.protocolo): [(qué, valor)], [] sin mdin"""
    c, _ = metodos.leer_cntrl(os.path.join(carpeta, "mdin"))
    if not c:
        return []
    num = metodos_proyecto._num
    filas = []
    termostato = num(c, "ntt", 0) != 0
    filas.append(("Ensemble", metodos_proyecto.ensemble(c) + (f" at {num(c, 'temp0', 300):g} K" if termostato else "")))
    filas.append(("Time step", f"{num(c, 'dt') * 1000:g} fs" + (", bonds with H constrained (SHAKE)"
                                                                 if num(c, "ntc") == 2 else "")))
    if num(c, "ntt") == 3:
        filas.append(("Thermostat", f"Langevin, collision frequency {num(c, 'gamma_ln'):g} ps-1"))
    elif num(c, "ntt") == 1:
        filas.append(("Thermostat", f"Berendsen, coupling time {num(c, 'tautp', 1):g} ps"))
    if metodos_proyecto.con_presion(c):
        filas.append(("Barostat", ("Monte Carlo" if num(c, "barostat", 1) == 2
                                   else f"Berendsen, relaxation time {num(c, 'taup', 1):g} ps")
                      + f", {num(c, 'pres0', 1):g} bar"))
    if num(c, "ntb", 1) > 0:
        filas.append(("Electrostatics", f"PME, cutoff {num(c, 'cut', 8):g} Å"))
    if num(c, "ntwx"):
        filas.append(("Coordinates saved every", metodos_proyecto._tiempo(num(c, "ntwx") * num(c, "dt"))))
    filas.append(("Block of the production", metodos_proyecto._tiempo(metodos_proyecto._ps(c))))
    # el motor de la salida de un bloque: .o, .out o .mdout (solo .o: con otro protocolo no salía)
    salidas = sorted(f for f in os.listdir(carpeta) if RE_SALIDA_BLOQUE.search(f))[:1]
    prog, version = metodos_proyecto.motor([os.path.join(carpeta, f) for f in salidas])
    if prog:
        filas.append(("Engine", f"{prog} (Amber {version})"))
    return filas


def texto_metodos(r, estado):
    """El borrador de métodos del proyecto (el texto de methods.txt, metodos_proyecto.metodos_proyecto), sin
    escribirlo, o None sin el methods.txt del build o sin minimización"""
    from modulos import proyecto
    ruta = os.path.join(proyecto.carpeta_build(r, estado), "methods.txt")
    if not os.path.exists(ruta):
        return None
    base = proyecto.carpeta_replicas(r, estado)
    replicas = [(d,) + tuple(proyecto.partes_replica(os.path.join(base, d))) for d in proyecto.replicas_en(base)]
    try:
        return metodos_proyecto.metodos_proyecto(ruta, proyecto.carpeta_min(r, estado), replicas)
    except (OSError, ValueError, KeyError, IndexError):  # un borrador no para el informe
        return None


def seccion(d, tabla, ligandos_build):
    """El capítulo "Simulation setup" ('' sin build ni mdin). d: proyecto.lugar('.') (raiz, estado)"""
    r, estado = d.get("raiz"), d.get("estado")
    build = datos_build(r, estado) if r else {}
    filas = filas_build(build, ligandos_build) + filas_produccion()
    if not filas:
        return ""
    partes = ["<h2 id='setup'>Simulation setup</h2>",
              "<p class='nota'>From the build (system.json) and the input of the production (mdin).</p>",
              tabla(None, [(f"<b>{e(a)}</b>", e(b)) for a, b in filas])]
    texto = texto_metodos(r, estado) if r else None
    if texto:
        partes.append("<p><button type='button' class='boton-copiar' data-copia='mt-texto'>Copy methods</button> "
                      "<span class='nota'>The methods draft of the project (the text of methods.txt): what was done, "
                      "not why. Read it and adapt it.</span></p>"
                      "<details class='graficas'><summary>Methods draft</summary>"
                      f"<pre id='mt-texto' style='white-space: pre-wrap'>{e(texto)}</pre></details>")
    return "".join(partes)
