#!/usr/bin/env python3
# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
makep report: informe HTML de la simulación del directorio actual.

Un único fichero autocontenido (imágenes incrustadas) con el estado del sistema,
los jobs y los resultados de cada análisis que exista en la carpeta. Se ejecuta
en el portal: solo biblioteca estándar (Python 3.7) y sin Amber.
"""

import argparse
import base64
import datetime
import glob
import importlib
import json
import os
import re
import statistics
import sys
import zlib

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import status  # noqa: E402  (reutiliza la lógica de makep status)
import vigencia  # noqa: E402
import tema  # noqa: E402  (el aspecto de los tres HTML: el de una dinámica, el del proyecto y el de compare)
import compare  # noqa: E402  (lo que comparte con makep compare: leer_dat, cargar_replica, series_rmsf...)
import graficos  # noqa: E402  (las gráficas SVG: grafico_lineas, su CSS y el cartel)
from tema import e  # noqa: E402
from piezas import tabla, plegable, figuras_job  # noqa: E402  (las piezas de los HTML)
import dinamica  # noqa: E402  (sección Dinámica: salidas de Amber)
import informes  # noqa: E402  (el registro de los análisis: el id, el título y la familia de cada sección)
import informe_mmgbsa  # noqa: E402  (sección MM-GBSA: mmgbsa_results/*/summary.json)
# Los módulos del registro (informes.INFORMES): secciones_analisis los llama por su nombre, y aquí se importan para
# que el cierre de imports (tests/cierre_imports.py, el despliegue) los vea
import ficha_ligando  # noqa: E402  (fichas de los ligandos: ligand_results/summary.json y lo de los demás)
import tarjeta_interacciones  # noqa: E402  (la tarjeta de interacciones: interactions_results/summary.json)
import sitios_metal  # noqa: E402  (sitios metálicos: metals_results/summary.json)
import informe_protonacion  # noqa: E402  (la protonación en la dinámica: protonation_results/summary.json)
import informe_agua  # noqa: E402  (el agua de la proteína: hydration_results/summary.json)
import informe_bolsillos  # noqa: E402  (los bolsillos: pockets_results/summary.json)
import informe_pca  # noqa: E402  (la PCA: pca_results)
import informe_cluster  # noqa: E402  (el clustering: cluster_results)
import informe_secstruct  # noqa: E402  (la estructura secundaria: secstruct_results)
import informe_membrana  # noqa: E402  (la membrana: membrane_results)
import informe_puentes  # noqa: E402  (los puentes de la proteína: bridges_results)
import informe_medidas  # noqa: E402  (distancias, ángulos y diedros: measures_results)
import informe_sasa  # noqa: E402  (SASA: sasa_results/summary.json)
import visor3d  # noqa: E402  (lo común de los visores 3D: V3D, detrás de 3Dmol.js)
import informe_resumen  # noqa: E402  (el capítulo Overview: lo que pasó, los ligandos, las tarjetas y los avisos)
import informe_montaje  # noqa: E402  (Simulation setup: el sistema y su protocolo, con Copy methods)
from modulos.sim_config import cargar as cargar_conf, valores_job  # noqa: E402
from utils import (glob_preferente, leer_review, leer_sistema, ficheros, es_top_stripeado, EXT_TOP,  # noqa: E402
                   EXT_TRAYECTORIA, numeracion_proyecto, review_build, confianza_modelo,
                   coincide_prioridad, texto_ns, propuesta_equilibracion,  # (status ya pone prog_jobs en el path)
                   texto_huecos, columnas_dat, leer_json)

# El tema (colores, tipografía, índice, tablas, miniaturas y su visor) es tema.py, el mismo de compare; aquí lo que
# añaden las gráficas, MM-GBSA y la tarjeta de interacciones
ESTILO = (graficos.ESTILO_GRAFICOS + informe_mmgbsa.ESTILO + tarjeta_interacciones.ESTILO + informe_bolsillos.ESTILO
          + informe_resumen.ESTILO)

# Las gráficas (carteles) y el botón CSV de las tablas; el visor de las imágenes y el índice los pone tema.documento
SCRIPT = graficos.SCRIPT

# El report del proyecto lleva dentro el de cada réplica (informe_dentro): el nombre de la réplica lo abre en otra
# pestaña, también con el fichero solo en otro ordenador. En otra, porque su dirección (blob:) vale mientras siga
# abierta la del proyecto. Un navegador sin DecompressionStream (de antes de 2023) sigue el enlace al fichero
SCRIPT_REPLICAS = r"""
(function () {
  document.addEventListener('click', function (ev) {
    var a = ev.target.closest ? ev.target.closest('a[data-informe]') : null;
    var dato = a && document.getElementById(a.getAttribute('data-informe'));
    if (!dato || ev.defaultPrevented || !window.DecompressionStream) return;
    ev.preventDefault();
    var otra = window.open('', '_blank');  // en el clic: después de descomprimir, el navegador la bloquearía
    var va = function (url) { if (otra) otra.location.href = url; else location.href = url; };
    var bytes = Uint8Array.from(atob(dato.textContent), function (c) { return c.charCodeAt(0); });
    new Response(new Blob([bytes]).stream().pipeThrough(new DecompressionStream('deflate'))).arrayBuffer().then(
      function (html) { va(URL.createObjectURL(new Blob([html], {type: 'text/html;charset=utf-8'}))); },
      function () { va(a.href); });
  });
})();
"""


def leer_columna(ruta, columna=1):
    """Valores numéricos de una columna de un .dat de cpptraj (ignora comentarios). Para una curva (x e y), una sola
    lectura de las dos con compare.leer_dat: dos lecturas por separado desemparejan x e y con una fila mala"""
    return columnas_dat(ruta, columna)[0]


def resumen(valores):
    return (f"{statistics.mean(valores):.2f}", f"{statistics.pstdev(valores):.2f}", f"{max(valores):.2f}")


# ---------------------------------------------------------------- piezas comunes

SISTEMA = {}  # vigencia.datos_sistema(), se rellena en main()


def completa():
    return SISTEMA["completas"][0] if SISTEMA.get("completas") else None


def linea_meta(job):
    """'Hecho sobre x_mdfull.nc: 880–1100 ns (...)' a partir de los metadatos del job; con aviso si la
    trayectoria completa ha cambiado después o está incompleta"""
    texto = ""
    metas = vigencia.metadatos(job)
    if metas:
        m = metas[0]
        frames = f"{m['frames_analizados']} frames" if m.get("frames_analizados") else ""
        if frames and m.get("stride", 1) > 1:
            frames += f", one every {m['stride']}"
        fecha = (m.get("fecha") or "").replace("T", " ")[:16]
        cpptraj = (m.get("amber") or {}).get("cpptraj")  # el Amber del nodo (utils.version_amber)
        texto = (f"Done on {e(m.get('trayectoria'))}: {e(vigencia.tramo(m))}" + (f" ({e(frames)})" if frames else "")
                 + (f" · job {e(m['job_id'])}" if m.get("job_id") else "") + (f" · {e(fecha)}" if fecha else "")
                 + (f" · cpptraj {e(cpptraj)}" if cpptraj else ""))
        if len(metas) > 1:
            texto += f" · {len(metas)} jobs"
    c = completa()
    if c is not None or job in status.TROZOS_JOBS:
        sobre, aviso = vigencia.sobre_que(job, status.RESULTADOS.get(job, []), c)
        if aviso:
            # el motivo puede ser otro que la completa (el eje de tiempo, la PCA o las distancias de antes): lo que
            # lo rehace es --outdated, que envía fulltraj solo si hace falta
            rehacer = "makep pipeline -q <queue> --outdated redoes it"
            texto += (" · " if texto else "") + tema.marca_aviso(f" {e(sobre)}: {rehacer}")
    return f"<p class='meta'>{texto}</p>" if texto else ""


# ---------------------------------------------------------------- secciones

def seccion_sistema():
    d = SISTEMA
    filas = [
        ("Top", e(", ".join(d["originales"]) or "none")),
        ("Stripped tops", e(", ".join(d["stripeados"]) or "-")),
    ]
    ref = e(d["ref"] or "none")
    if d["ref_produccion"]:
        ref += ' <span class="aviso">(no min/eq rst: fulltraj and rmsd use the first one)</span>'
    filas.append(("Reference", ref))
    if d["chunks"]:
        texto = e(f"{len(d['chunks'])} ({d['chunks'][0]}{' … ' + d['chunks'][-1] if len(d['chunks']) > 1 else ''}), "
                  f"{d['total']} frames" + (f", {vigencia.cantidad(d['total'], d['ns_frame'], reloj=d.get('reloj'))}"
                                            if d["ns_frame"] else ""))
        if d["vacios"]:
            texto += f' <span class="aviso">(no frames: {e(", ".join(d["vacios"]))})</span>'
        if d.get("huecos"):
            texto += f' <span class="aviso">({e(texto_huecos(d["huecos"], d.get("ns_trozo")))})</span>'
        filas.append(("Chunks", texto))
    for c in d["completas"]:
        texto = e(f"{c['fichero']} ({c['frames']} frames" + (f", {c['alcance']})" if d["ns_frame"] or c["parcial"] else ")"))
        if c["aviso"]:
            texto += f' <span class="aviso">({e(c["aviso"])}: resubmit fulltraj and the analyses)</span>'
        filas.append(("Full trajectory", texto))
    if os.path.exists("makep.conf"):
        filas.append(("makep.conf", "yes"))
    return "<h2 id='sistema'>System</h2>" + tabla(None, [(f"<b>{e(a)}</b>", b) for a, b in filas])


def con_meta(texto, job):
    """La sección (su HTML) con la línea de los metadatos del job detrás del título ('' sin sección). Eran siete
    copias de este replace"""
    return texto.replace("</h2>", "</h2>" + linea_meta(job), 1) if texto else ""


def seccion_jobs():
    ultimos = {job: status.ultimo_job(job) for job in status.RESULTADOS}
    estados = status.estados_sacct([i for i in ultimos.values() if i])
    c = completa()
    filas = []
    for job, patrones in status.RESULTADOS.items():
        hay = any(glob_preferente(p) for p in patrones)
        job_id = ultimos[job]
        if not hay and not job_id:
            continue
        estado, duracion = estados.get(job_id, ("?", "")) if job_id else ("-", "")
        celda_estado = f'<span class="{e(estado.split()[0])}">{e(estado)}</span>'
        if job_id and not estado.startswith(("COMPLETED", "RUNNING", "PENDING", "?")):
            error = status.linea_error(job, job_id)
            if error:
                celda_estado += f'<div class="error">{e(error)}</div>'
        # sin la completa también: los que leen los trozos (ligand, membrane) no la necesitan para avisar
        sobre, aviso = vigencia.sobre_que(job, patrones, c) if hay else ("", False)
        celda_sobre = f'<span class="aviso">{e(sobre)}</span>' if aviso else e(sobre or "-")
        filas.append((e(job), "yes" if hay else "-", celda_sobre, e(job_id or "-"), celda_estado, e(duracion)))
    if not filas:
        return ""
    return "<h2 id='jobs'>Jobs</h2>" + tabla(["Analysis", "Results", "On", "Last job", "State", "Duration"],
                                             filas)


def seccion_rmsd():
    imagenes = sorted(glob.glob("plots_rmsdf/*.png"))
    valores = leer_columna("rmsd_prot.dat")
    if not imagenes and not valores:
        return ""
    partes = ["<h2 id='rmsd'>RMSD / RMSF</h2>", linea_meta("rmsd"), curvas_rmsd_rmsf()]
    if valores:
        mitad = valores[len(valores) // 2:]
        filas = [("Analysed range", len(valores)) + resumen(valores),
                 ("Second half", len(mitad)) + resumen(mitad)]
        # contra qué: la referencia del sistema (la min2, o la equilibración sin ella: "referencia" en los metadatos),
        # la externa (super_ref) o, en un rmsd de antes, el primer frame del tramo (con --tramo 50% el RMSD partía de la
        # mitad de la dinámica)
        metas = vigencia.metadatos("rmsd")
        opciones = (metas[0].get("opciones") or {}) if metas else {}
        sref, minimizada = opciones.get("super_ref"), opciones.get("referencia")
        contra = (f"against {sref} (super_ref)" if sref
                  else f"backbone (CA, C, N, O), against {minimizada}, the minimized structure (the same for the whole "
                       "range and every replica)" if minimizada and coincide_prioridad(minimizada, "min2")
                  else f"backbone (CA, C, N, O), against {minimizada}, the equilibrated structure of this replica (the "
                       "same for the whole range)" if minimizada
                  else "backbone (CA, C, N, O), against the first frame of the analysed range")
        # la parte equilibrada (Chodera 2016, del job rmsd): su fila y la propuesta de tramo para los análisis
        eq = (opciones.get("equilibracion") or {}).get("series", {}).get("rmsd")
        if (eq and 0 < eq["t0"] < len(valores) and eq["n"] == len(valores)
                and propuesta_equilibracion(opciones.get("equilibracion"))):  # sin propuesta, sin fila
            desde = valores[eq["t0"]:]
            cuando = (f"from {texto_ns(round(eq['ns'], 2))} ns" if eq.get("ns") is not None
                      else f"from frame {eq['frame']}")
            filas.append((f"Equilibrated ({cuando})", len(desde)) + resumen(desde))
        partes.append(f"<h3>Protein RMSD (Å)</h3><p class='nota'>{e(contra)}</p>"
                      + tabla(["Range", "Frames", "Mean (Å)", "Dev. (Å)", "Max (Å)"],
                              [tuple(e(c) for c in f) for f in filas], numericas=(1, 2, 3, 4))
                      + "".join(f"<p class='nota'>{e(x)}</p>" for x in status.lineas_equilibracion()))
    partes.append(nota_rmsf_partida())
    partes.append(rmsd_cadenas())
    partes.append(figuras_job(imagenes, ("rmsd_prot", "rmsf_prot", "rmsd_")))
    return "".join(partes)


def curvas_rmsd_rmsf():
    """El RMSF por residuo y el RMSD de la proteína en el tiempo, interactivos: el cartel del RMSF dice el residuo
    ('TYR 35 · chain A · 1.24 Å', con el número del PDB del build o, sin él, el del top dicho así). '' sin datos"""
    r = compare.cargar_replica(".")
    figuras = []
    if r.get("rmsf"):
        series, rotulos = compare.series_rmsf(compare.Comparacion(["."], ["RMSF"]), [r])
        figuras.append(graficos.grafico_lineas("rep_rmsf", "RMSF per residue", compare.eje_residuo(rotulos), "RMSF (Å)",
                                              [(n, 1, x, y, t) for n, _, x, y, t in series], rotulos=rotulos,
                                              unidad="Å", marcas_x=compare.marcas_residuo(rotulos)))
    if r.get("rmsd"):
        figuras.append(graficos.grafico_lineas("rep_rmsd", "Protein RMSD", r.get("eje_x") or "frame", "RMSD (Å)",
                                              [("RMSD", 1, r["rmsd_x"], r["rmsd"])], y_desde_cero=False))
    if r.get("ligandos"):  # (antes solo su PNG)
        figuras.append(graficos.grafico_lineas(
            "rep_rmsd_lig", "RMSD of each ligand (protein fitted)", r.get("eje_x") or "frame", "RMSD (Å)",
            [(n, k, x, y) for k, (n, (x, y)) in enumerate(sorted(r["ligandos"].items())[:8], start=1)]))
    return "".join(f for f in figuras if f)  # una debajo de otra, con su ancho (en dos columnas, la letra no se lee)


MIN_RESIDUOS_PARTIDA = 10  # menos residuos con su valor en la estructura de partida: no se compara el RMSF


def b_cristal(carpeta="."):
    """{clave: B medio de N, CA, C y O} de la estructura de partida del proyecto de la carpeta si es un cristal de rayos
    X (lo dice fuente.metodo del review.json del build; el PDB o el mmCIF es el suyo, en esa carpeta), o {}. Los de RMN
    (0) y los mapas de crio-EM (otra escala, por zonas) no se usan"""
    ruta = review_build(carpeta)
    if not ruta:
        return {}
    try:
        review = leer_review(os.path.dirname(ruta)) or {}
        if "X-RAY" not in str((review.get("fuente") or {}).get("metodo") or "").upper():
            return {}
        import sistema_utils as su
        atomos = su.leer_pdb(os.path.join(os.path.dirname(ruta), os.path.basename(str(review.get("pdb") or ""))))
    except (OSError, ValueError, AttributeError, KeyError):
        return {}
    por_residuo = {}
    for a in atomos:
        if a["registro"] == "ATOM" and a["nombre"] in ("N", "CA", "C", "O") and a.get("b") is not None:
            por_residuo.setdefault(su.clave_res(a["cadena"], a["resi"], a["icode"]), []).append(a["b"])
    return {k: sum(v) / len(v) for k, v in por_residuo.items()}


def rmsf_frente_partida(carpeta="."):
    """(tipo, rho, n): el RMSF de la dinámica de la carpeta (rmsf_prot.dat, por residuo del top, de la cadena
    principal) frente a lo que la estructura de partida dice de cada residuo: los B del cristal ("B", b_cristal) o el
    pLDDT del modelo predicho ("pLDDT", utils.confianza_modelo), por la clave del PDB de numbering.txt. Spearman (por
    rangos: no hace falta pasar B a Å). None sin estructura con esos valores o con menos de MIN_RESIDUOS_PARTIDA
    residuos"""
    ruta = os.path.join(carpeta, "rmsf_prot.dat")
    x, rmsf = compare.leer_dat(ruta) if os.path.isfile(ruta) else ([], [])
    numeracion = numeracion_proyecto(carpeta) if rmsf else {}
    if not numeracion:
        return None
    tipo, valores = "pLDDT", confianza_modelo(carpeta)
    if not valores:
        tipo, valores = "B", b_cristal(carpeta)
    pares = [(v, valores[clave]) for r, v in zip(x, rmsf)
             for clave in [(numeracion.get(int(r)) or (None,))[0]] if clave in valores]
    if len(pares) < MIN_RESIDUOS_PARTIDA:
        return None
    rho = informe_mmgbsa.spearman([a for a, _ in pares], [b for _, b in pares])
    return (tipo, rho, len(pares)) if rho is not None else None


def nota_rmsf_partida():
    """La nota del RMSF frente a los B del cristal o al pLDDT del modelo (rmsf_frente_partida), o """""
    res = rmsf_frente_partida()
    if not res:
        return ""
    tipo, rho, n = res
    if tipo == "B":
        texto = (f"RMSF against the B-factors of the crystal (backbone, {n} residues): Spearman rho = {rho:.2f}. The "
                 "B-factors also hold crystal packing and static disorder: a high rho says the MD moves where the "
                 "crystal was already mobile, and where they differ is where to look.")
    else:
        texto = (f"RMSF against the pLDDT of the predicted model ({n} residues): Spearman rho = {rho:.2f}. A negative "
                 "rho is expected (more movement where the prediction is less confident).")
    return f"<p class='nota'>{e(texto)}</p>"


def rmsd_cadenas():
    """Homo-oligómero (rmsd_chain_A.dat, _B...; antes rmsd_cadena_A.dat): RMSD de cada cadena superpuesto y su tabla"""
    rutas = glob_preferente("rmsd_chain_*.dat")
    if len(rutas) < 2:
        return ""
    series, filas = [], []
    eje = "frame"
    for slot, ruta in enumerate(rutas, start=1):
        frames, valores = compare.leer_dat(ruta)
        if not valores:
            continue
        letra = re.sub(r"^rmsd_(chain|cadena)_", "", os.path.basename(ruta))[:-len(".dat")]
        x, eje, _ = compare.eje_tiempo(".", frames)
        series.append((f"chain {letra}", slot, x, valores))
        mitad = valores[len(valores) // 2:]
        filas.append((f'<span class="muestra" style="background:var(--serie-{slot})"></span>chain {e(letra)}',
                      e(f"{statistics.mean(mitad):.2f} ± {statistics.pstdev(mitad):.2f}"),
                      e(f"{max(valores):.2f}")))
    if len(series) < 2:
        return ""
    return ("<h3>RMSD of each chain (Å)</h3>"
            + tabla(["Chain", "2nd half (mean ± dev.)", "Max"], filas, numericas=(1, 2))
            + plegable("RMSD of each chain over time",
                       graficos.grafico_lineas("rmsd_cadenas", "RMSD of each chain (fitted onto itself)", eje,
                                              "RMSD (Å)", series))
            + "<p class='nota'>Homo-oligomer: the sequence repeats, so the rmsd job also computes the "
              "RMSD of each copy (CA, C, N, O). If one chain drifts more than the other, look there first "
              "(e.g. the MM-GBSA of its ligands, further down).</p>")


def libreria_3d(textos=None):
    """Lo de los visores 3D para un <script>, una vez al final del HTML (tema.documento): el aviso de licencia y
    3Dmol.js (si está) y detrás lo común de los visores (V3D: visor3d.COMUN, que hace falta también sin 3Dmol.js: la
    descarga del guion de PyMOL y el aviso de la caja). textos: las secciones del informe ('' si ninguna tiene un
    visor, visor3d.usa_v3d); None, siempre. Antes lo ponía la primera sección con un visor (lleva_3dmol)"""
    if textos is not None and not any(visor3d.usa_v3d(t) for t in textos):
        return ""
    lib = visor3d.libreria()
    return (visor3d.aviso_licencia() + lib + "\n" if lib else "") + visor3d.COMUN


# Carpetas que no distinguen una simulación de otra (se saltan al buscar el nombre)
CARPETAS_GENERICAS = {"dyn", "dyns", "md", "mds", "min", "eq", "equil", "equilibration", "prod", "production",
                      "amber", "gromacs", "charmm", "run", "runs", "sim", "sims", "simulacion", "simulation",
                      "analisis", "analysis", "traj", "trajs", "results", "resultados", "work", "dinamica",
                      "dinamicas", "dynamics"}
# Carpetas con aspecto de réplica: R1, rep2, replica_3, run4, seed5, r1...
PATRON_REPLICA = re.compile(r"^(r|rep|replica|run|seed)[_-]?\d+$", re.IGNORECASE)


def nombre_informe(sistema):
    """
    Nombre para report_<nombre>.html: sistema + carpeta distintiva.
      - subiendo desde la carpeta actual, la primera que no es genérica (dyn, md, eq...),
        salvo que sea el propio sistema
      - y cualquier carpeta de la ruta con aspecto de réplica (R1, rep2, run3...)
    Ej: .../9mqy_inter/R1/dyn -> 9mqy_inter_R1 ; .../9mqy_inter/min/eq/dyn -> 9mqy_inter
        .../K45A/rep_2/prod -> 9mqy_inter_K45A_rep_2
    """
    partes = [p for p in os.getcwd().split(os.sep) if p]
    extra = []
    for carpeta in reversed(partes):
        if carpeta.lower() in CARPETAS_GENERICAS:
            continue
        if PATRON_REPLICA.match(carpeta):  # réplica: se añade y se sigue subiendo (K45A/rep_2)
            extra.insert(0, carpeta)
            continue
        if not sistema or sistema.lower() not in carpeta.lower():
            extra.insert(0, carpeta)
        break
    for carpeta in partes:
        if PATRON_REPLICA.match(carpeta) and carpeta not in extra:
            extra.append(carpeta)
    nombre = "_".join([sistema] + extra) if sistema else "_".join(extra)
    return re.sub(r"[^A-Za-z0-9._-]+", "_", nombre).strip("_")


# ---------------------------------------------------------------- informe del proyecto

def grupos_proyecto():
    """En la carpeta del proyecto (o la de un estado, o una con r1, r2...), sin dinámica propia: sus réplicas por
    estado, [(estado, [(rN, prod)])] (puede estar vacía en un proyecto sin réplicas). None en otra carpeta"""
    from modulos import proyecto
    if ficheros(EXT_TRAYECTORIA) or [t for t in ficheros(EXT_TOP) if not es_top_stripeado(t)]:
        return None
    grupos = proyecto.replicas_desde(".")
    return grupos if grupos or proyecto.es_raiz(".") else None


def seccion_proyecto(r):
    """Montaje y minimización de cada estado (01_build/.../system.json, 02_min)"""
    from modulos import proyecto, flujo
    filas, montados, metodos = [], [], ""
    for estado in proyecto.estados(r) or [None]:
        nombre = proyecto.nombre(r, estado)
        datos = leer_sistema(proyecto.carpeta_build(r, estado)) or {}  # o el sistema.json de antes
        ruta = os.path.join(proyecto.carpeta_build(r, estado), "methods.txt")  # el borrador que deja el build
        if os.path.exists(ruta):
            texto, ruta = metodos_del_proyecto(r, estado, ruta)
            ident = f"mt-{re.sub(r'[^A-Za-z0-9_-]', '_', estado or 'proyecto')}"
            metodos += plegable(f"Methods draft{' of ' + estado if estado else ''} ({os.path.relpath(ruta, r)})",
                                f"<p><button type='button' class='boton-copiar' data-copia='{ident}'>Copy methods"
                                f"</button></p><pre id='{ident}' style='white-space: pre-wrap'>{e(texto)}</pre>")
        g = (datos.get("configuracion") or {}).get("general", {})
        mdir = proyecto.carpeta_min(r, estado)
        minimizada = bool(flujo.restart_min2(mdir, nombre))
        if datos.get("configuracion"):
            montados.append(datos["configuracion"])
        membrana = datos.get("membrana")
        caja = (f"{':'.join(membrana['lipidos'])} membrane, " + " x ".join(f"{x:.0f}" for x in membrana["caja"]) + " Å"
                if membrana else g.get("box", "-"))
        filas.append([estado or nombre, g.get("force_field", "-"), g.get("water", "-"), caja,
                      datos.get("atomos", "-"), datos.get("aguas_topologia") or datos.get("aguas_caja", "-"),
                      datos.get("pares_sal", "-"),
                      datos.get("carga", "-"), "yes" if datos.get("hmr") else ("-" if not datos else "no"),
                      ligandos_build(datos) if datos else "-",
                      cambios_build(datos.get("cambios")) if datos else "-",
                      (datos.get("fecha") or "not built").replace("T", " ")[:16],
                      "done" if minimizada else "-"])
        filas[-1] = [e(c) for c in filas[-1]]
    return ("<h2 id='proyecto'>Preparation and minimization</h2>" + seccion_fuente(r, montados)
            + tabla(["State", "Force field", "Water", "Box", "Atoms", "Waters", "Salt pairs", "Charge", "HMR",
                     "Ligands", "Changed from the PDB", "Built", "Minimization"], filas, numericas=(4, 5, 6, 7))
            + metodos)


def metodos_del_proyecto(r, estado, ruta_build):
    """El borrador de métodos del proyecto: el del build (la preparación) y el protocolo de la simulación de las
    entradas de 02_min y de las réplicas (metodos_proyecto.metodos_proyecto), en methods.txt de la raíz
    (methods_<estado>.txt con estados). Sin minimización aún, el del build. -> (texto, ruta)"""
    import metodos_proyecto
    from modulos import proyecto
    base = proyecto.carpeta_replicas(r, estado)
    replicas = [(d,) + tuple(proyecto.partes_replica(os.path.join(base, d))) for d in proyecto.replicas_en(base)]
    try:
        texto = metodos_proyecto.metodos_proyecto(ruta_build, proyecto.carpeta_min(r, estado), replicas)
    except (OSError, ValueError, KeyError, IndexError) as ex:  # un borrador no debe parar el informe
        print(f"  methods draft of the project not written ({ex})")
        texto = None
    if texto:
        destino = escribir_metodos(os.path.join(r, f"methods_{estado}.txt" if estado else "methods.txt"), texto)
        return texto, destino
    with open(ruta_build, encoding="utf-8", errors="replace") as f:
        return f.read(), ruta_build


HUELLAS_METODOS = ".methods_sha256.json"  # {methods.txt: sha256 de lo que escribió makep}, al lado de los methods


def escribir_metodos(destino, texto):
    """Escribe el borrador de métodos en destino, salvo que alguien lo haya editado: si lo que hay no es lo que makep
    escribió la última vez (su sha256 en HUELLAS_METODOS; uno de antes de apuntarlo, si no es igual al nuevo) ni el
    texto nuevo, el nuevo va a <nombre>_new.txt con un aviso. Antes cada makep report lo pisaba y se perdían los
    cambios (consejo del 10/11/2026). -> la ruta escrita"""
    from utils import sha256_fichero, escribir_atomico, escribir_json
    carpeta, nombre = os.path.dirname(destino), os.path.basename(destino)
    ruta_h = os.path.join(carpeta, HUELLAS_METODOS)
    huellas = leer_json(ruta_h, {})
    if os.path.exists(destino):
        with open(destino, encoding="utf-8", errors="replace") as f:
            actual = f.read()
        if actual != texto and sha256_fichero(destino) != huellas.get(nombre):
            nuevo = os.path.join(carpeta, nombre[:-4] + "_new.txt")
            escribir_atomico(nuevo, texto)
            print(f"  {nombre} was edited after makep wrote it (or by a makep before 11/2026): the new draft is in "
                  f"{os.path.basename(nuevo)}. To let makep update {nombre} again, delete it or replace it with "
                  f"{os.path.basename(nuevo)}")
            return nuevo
    escribir_atomico(destino, texto)
    huellas[nombre] = sha256_fichero(destino)
    escribir_json(ruta_h, huellas, indent=1)
    return destino


def ligandos_build(datos):
    """'9LI (bcc +1), CHT' de system.json: los ligandos del sistema, con el método y la carga si los hizo makep, y
    los sitios metálicos de MCPB.py ('SF4 A:500 bonded (MCPB.py, -1)')"""
    hechos = datos.get("parametros_makep") or {}
    lig = [k for k, v in ((datos.get("configuracion") or {}).get("ligands") or {}).items() if v == "yes"]
    partes = [f"{k} ({hechos[k]['metodo']} {hechos[k]['carga']:+d})" if k in hechos else k for k in lig]
    partes += [f"{' + '.join(m['metales'])} bonded (MCPB.py, site charge {m['carga']:+d})"
               for m in datos.get("metales") or []]
    return ", ".join(partes) or "-"


def cambios_build(c):
    """'1 removed, 1 mutation, 2 caps' de system.json["cambios"] (lo que el build cambió del PDB), o '-'"""
    if not c:
        return "-"
    partes = []
    for n, palabra in ((c.get("quitados") or 0, "removed"), (len(c.get("mutaciones") or []), "mutation"),
                       (len(c.get("caps") or []), "cap")):
        if n:
            partes.append(f"{n} {palabra}" + ("s" if n > 1 and palabra != "removed" else ""))
    return ", ".join(partes) or "-"


def _hecho_en_build(aviso, a, montados):
    """Si todos los estados montados ya resuelven ese aviso de la fuente (mutación revertida, colas quitadas,
    chains del ensamblaje), lo que se hizo. "" si no cuenta (mutación de una cadena que no se monta). Si no, None"""
    import sistema_utils as su
    if not montados:
        return None
    m = re.match(r"engineered mutation (\S+): (\S+) is ", aviso)
    if m and all(c["general"].get("chains", "all") != "all" and m.group(2).split(":")[0] not in
                 [x.strip() for x in c["general"]["chains"].split(",")] for c in montados):
        return ""  # de una cadena que no se monta: no cuenta
    if m and all(m.group(2) in c.get("mutations", {}) for c in montados):
        return f"{m.group(1)} reverted in the build ([mutations] {m.group(2)} = {montados[0]['mutations'][m.group(2)]})"
    extra = a.get("extra") or []
    if extra and " in the model (" in aviso and all(
            any(x["clave"].split(":")[0] == cad and lo <= int(re.sub(r"\D+$", "", x["clave"].split(":")[1])) <= hi
                for cad, lo, hi in su.leer_remove(c["general"].get("remove"))) for c in montados for x in extra):
        return f"{len(extra)} tag residue{'s' if len(extra) > 1 else ''} removed in the build (remove)"
    m = re.match(r"chain ends with pLDDT < \d+ \(disordered in the prediction\): (.*?)\. In MD", aviso)
    if m:  # extremos desordenados de un modelo predicho quitados con remove
        tramos = [t.strip() for t in m.group(1).split(",")]
        if all(all(any(t.split(":")[0] == cad and lo <= int(re.sub(r"\D+$", "", n)) <= hi
                       for cad, lo, hi in su.leer_remove(c["general"].get("remove")))
                   for t in tramos for n in t.split(":")[1].split("-")) for c in montados):
            return f"disordered ends {m.group(1)} removed in the build (remove)"
    m = re.match(r"ligand (\S+) (\S+) lacks ", aviso)
    if m and all(c.get("ligands", {}).get(m.group(1)) != "yes" for c in montados):
        return f"{m.group(1)} is not in the build ([ligands] {m.group(1)} = no)"
    if m and ":" in m.group(2):
        cad, num = m.group(2).split(":", 1)
        num = int(re.sub(r"\D+$", "", num) or 0)
        if all(any(cad == c2 and lo <= num <= hi for c2, lo, hi in su.leer_remove(c["general"].get("remove")))
               for c in montados):
            return f"{m.group(1)} {m.group(2)} (incomplete) left out of the build (remove)"
    if aviso.startswith("membrane protein (") and all(su.leer_membrana(c["general"].get("membrane"))
                                                      for c in montados):
        return f"built in a {montados[0]['general']['membrane']} membrane (membrane)"
    if a.get("chains") and aviso.endswith(f"chains = {a['chains']} proposed") and \
            all(c["general"].get("chains") == a["chains"] for c in montados):
        return f"built with chains = {a['chains']} (the biological assembly)"
    return None


def seccion_fuente(r, montados=()):
    """De dónde sale la estructura (00_source/source.json, de makep system review): entrada, calidad, ensamblaje y
    los avisos (mutaciones, colas...). montados = configuraciones de los estados montados (system.json): los avisos
    que el build ya resolvió salen como hechos"""
    from modulos import proyecto
    ruta = os.path.join(r, proyecto.SOURCE, "source.json")
    try:
        with open(ruta) as f:
            a = json.load(f)["analisis"]
    except (OSError, ValueError, KeyError):
        return ""
    ident = a.get("identificacion") or {}
    if not a.get("hay_cabecera", True) and not ident and not a.get("modelo"):
        return "<p class='nota'>Source: the starting PDB has no header (no comparison with UniProt).</p>"
    import fuente
    modelo = fuente.modelo_corto(a.get("modelo"))
    if modelo:  # AlphaFold, SWISS-MODEL...: no es un cristal
        texto = (f"<p><b>{e(modelo[0].upper() + modelo[1:])}</b>"
                 + (f"<br><span class='nota'>{e(' · '.join(fuente.identificacion_corta(ident)))}</span>"
                    if ident and a.get("por_secuencia") else "") + "</p>")
    elif ident and a.get("por_secuencia", True):  # sin cabecera: cada cadena por su secuencia (identity.json)
        cadenas = []
        for c, x in ident.items():
            u = (a.get("uniprot") or {}).get(x.get("uniprot")) or {}
            if x.get("uniprot"):
                cadenas.append(f"{c} = UniProt {x['uniprot']}" + (f" ({u['nombre']})" if u.get("nombre") else ""))
            elif x.get("uniparc"):
                cadenas.append(f"{c} = UniParc {x['uniparc'].get('upi')} (not in UniProtKB"
                               + (f", {x['uniparc']['nombres'][-1]}" if x["uniparc"].get("nombres") else "") + ")")
            elif fuente.mas_parecidas(x, 1):
                h = fuente.mas_parecidas(x, 1)[0]
                cadenas.append(f"{c} = unknown (closest: {h.get('descripcion') or h['entidad']}, "
                               f"{h['identidad'] * 100:.0f}%)")
            else:
                cadenas.append(f"{c} = unknown")
        texto = (f"<p><b>No header</b>: chains identified by their sequence (UniParc, RCSB)<br>"
                 f"<span class='nota'>{e(' · '.join(cadenas))}</span></p>")
    else:
        datos = fuente.datos_metodo(a)
        texto = (f"<p><b>{e(a.get('codigo') or '')}</b> {e(a.get('titulo') or '')}<br>"
                 f"<span class='nota'>{e(', '.join(datos))}")
        ens = a.get("ensamblaje")
        if ens:
            texto += e(f" · biological assembly {ens['id']}: {ens.get('oligomero') or '?'} "
                       f"({', '.join(ens['cadenas'])})")
        texto += "</span></p>"
    for x in a.get("avisos", []):
        hecho = _hecho_en_build(x, a, montados)
        if hecho != "":
            texto += f"<p class='nota'>✓ {e(hecho)}</p>" if hecho else tema.aviso(f"⚠ {e(x)}")
    return texto


ANSI = re.compile(r"\033\[[0-9;]*m")


def estado_replica_html(carpeta, c_prod, cola, informes_replica, nombre=None, dentro=None):
    """Fila de la tabla de réplicas: la réplica (su nombre abre su informe: en un móvil la última columna quedaba
    fuera), su estado (como makep replicas), ns y los análisis hechos. dentro: {c_prod: el id de su informe dentro de
    este HTML} (informe_dentro)"""
    import replicas  # aquí: replicas importa status, y con replicas.py como script arriba se cargaría otra copia
    estado = ANSI.sub("", replicas.estado_replica(carpeta, cola))
    ns, hechos = "-", []
    if os.path.isdir(c_prod):
        previa = os.getcwd()
        try:
            os.chdir(c_prod)
            d = vigencia.datos_sistema()
            if d["total"]:
                ns = vigencia.cantidad(d["total"], d["ns_frame"], reloj=d.get("reloj"))
            c = d["completas"][0] if d["completas"] else None
            for job, patrones in status.RESULTADOS.items():
                if job != "fulltraj" and any(glob_preferente(p) for p in patrones):
                    sobre, aviso = vigencia.sobre_que(job, patrones, c)  # sin la completa, los de los trozos
                    hechos.append(e(job) + (" " + tema.marca_aviso(titulo=sobre) if aviso else ""))
        finally:
            os.chdir(previa)
    enlace = informes_replica.get(c_prod)
    nombre = e(os.path.relpath(carpeta) if nombre is None else nombre)
    dato = (dentro or {}).get(c_prod)
    dato = f' data-informe="{e(dato)}"' if dato else ""
    return [f'<a href="{e(enlace)}" title="{e(enlace)}"{dato}>{nombre}</a>' if enlace else nombre, e(estado), e(ns),
            f"<span class='lista'>{', '.join(hechos)}</span>" if hechos else "-"]


def informe_replica(c_prod):
    """makep report en la producción de una réplica: ruta (relativa a aquí) del HTML, o None"""
    import subprocess
    res = subprocess.run([sys.executable, os.path.abspath(__file__)], cwd=c_prod, capture_output=True, text=True,
                         env=dict(os.environ, PWD=c_prod))
    m = re.search(r"^Report: (.+?) \(", res.stdout, re.M)
    if res.returncode != 0 or not m:
        print(f"  {os.path.relpath(c_prod)}: report failed\n    "
              + "\n    ".join((res.stderr or res.stdout).strip().splitlines()[-5:]))
        return None
    return os.path.relpath(m.group(1))


def informe_dentro(ruta, ident):
    """El HTML de un informe para llevarlo dentro de otro (SCRIPT_REPLICAS lo abre): comprimido (zlib) y en
    base64, en un <script> que el navegador no ejecuta. '' si no se puede leer"""
    try:
        with open(ruta, "rb") as f:
            datos = base64.b64encode(zlib.compress(f.read(), 9)).decode("ascii")
    except OSError as ex:
        print(f"  {ruta}: not included in the report of the project ({ex.strerror or ex})")
        return ""
    return f"<script type='application/octet-stream' id='{e(ident)}'>{datos}</script>"


def codigo_estructura(r):
    """El código del PDB de la estructura de partida del proyecto (00_source/source.json: 4DST), o None"""
    from modulos import proyecto
    try:
        with open(os.path.join(r, proyecto.SOURCE, "source.json")) as f:
            return json.load(f)["analisis"].get("codigo") or None
    except (OSError, ValueError, KeyError, TypeError):
        return None


def lema_estructura(r):
    """La estructura de partida bajo el nombre del proyecto ('4DST · small-molecule ligands bind...', del review:
    00_source/source.json), o None"""
    from modulos import proyecto
    try:
        with open(os.path.join(r, proyecto.SOURCE, "source.json")) as f:
            a = json.load(f)["analisis"]
    except (OSError, ValueError, KeyError, TypeError):
        return None
    partes = [f"<b>{e(a['codigo'])}</b>" if a.get("codigo") else "", e(a.get("titulo") or "")]
    return " · ".join(x for x in partes if x) or None


def secciones_comparacion_estado(estado, nombres, bloques):
    """Las secciones de la portada con la comparación de las réplicas de un estado (los bloques de
    compare.bloques_documento): una por análisis, con su entrada en el índice bajo "Replica comparison" (y el
    estado), los títulos un nivel por debajo y los rótulos de sus grupos dentro (antes, una sola entrada para
    12 800 px)"""
    clave = "comparacion" + (f"-{estado}" if estado else "")
    grupo = "Replica comparison" + (f" · {estado}" if estado else "")
    secciones = []
    for k, (ident, etiqueta, g, h) in enumerate(bloques):
        # cada análisis, un capítulo con su título (el del bloque, o su etiqueta) y su familia; el primero dice qué
        # se compara. Los ids, con el estado: los de dos estados no chocan
        cuerpo = h.replace('id="', f'id="{clave}-').replace("id='", f"id='{clave}-")
        if "<h2" not in cuerpo:
            cuerpo = f"<h2>{e(etiqueta)}</h2>" + cuerpo
        lema = (f"<p class='nota'>The {len(nombres)} replicas" + (f" of state {e(estado)}" if estado else "")
                + ": " + e(", ".join(nombres)) + "</p>") if k == 0 else ""
        # su grupo: la comparación (con el estado) y su familia (Structure and motion...) debajo, en el índice y
        # encima del título (tema.documento); el resumen, sin familia
        sub = "" if g == compare.RESUMEN else g
        secciones.append((f"{clave}-{ident}", etiqueta, (grupo, sub), cuerpo.replace("</h2>", "</h2>" + lema, 1)))
    return secciones


def main_proyecto(grupos):
    """makep report en la carpeta del proyecto: montaje, réplicas (con el informe de cada una) y la comparación de
    las réplicas de cada estado, en un HTML"""
    from modulos import proyecto
    r = proyecto.raiz()
    aqui = os.path.realpath(".")
    import replicas
    cola = replicas.jobs_en_cola()
    informes_replica = {}
    con_algo = [p for _, reps in grupos for _, p in reps if os.path.isdir(p)
                and (ficheros(EXT_TRAYECTORIA, p) or os.path.exists(os.path.join(p, "rmsd_prot.dat")))]
    if con_algo:
        print(f"Report of each replica ({len(con_algo)}):")
    for p in con_algo:
        informes_replica[p] = informe_replica(p)
        if informes_replica[p]:
            print(f"  {informes_replica[p]}")
    dentro, adjuntos = {}, []  # el informe de cada réplica, dentro de este: se baja un fichero y los enlaces abren
    for p in con_algo:
        ident = f"informe-{len(adjuntos) + 1}"
        dato = informe_dentro(informes_replica[p], ident) if informes_replica[p] else ""
        if dato:
            dentro[p] = ident
            adjuntos.append(dato)

    # Primero las réplicas (el nombre de cada una abre su informe), después la preparación y, con una entrada del
    # índice por análisis, la comparación de las réplicas de cada estado
    secciones = []
    con_estados = any(estado for estado, _ in grupos)
    filas = []
    for estado, reps in grupos:
        for c, p in reps:  # con estados, la columna State ya lo dice: rN
            filas.append([e(estado or "")] + estado_replica_html(c, p, cola, informes_replica,
                                                                 os.path.basename(c) if con_estados else None,
                                                                 dentro))
    cab = ["State"] * con_estados + ["Replica", "Status", "Simulated", "Analyses"]
    secciones.append(("replicas", "Replicas", "Project", "<h2 id='replicas'>Replicas</h2>" + (
        tabla(cab, [f[0 if con_estados else 1:] for f in filas], numericas=(cab.index("Simulated"),)) if filas
        else "<p class='nota'>No replicas yet: makep replicas -n 3 -q &lt;queue&gt;</p>")
        + "<p class='nota'>The name of a replica opens its report in a new tab (regenerated with this one and "
          "included in this file, which works alone on any computer). ⚠ = outdated (an earlier full trajectory or an "
          "old way of computing it: the reason when the mouse is over it. makep pipeline -q &lt;queue&gt; --outdated "
          "from here resubmits it in every replica).</p>"))
    if r == aqui:
        secciones.append(("proyecto", "Preparation", "Project", seccion_proyecto(r)))
    for estado, reps in grupos:
        base = os.path.dirname(reps[0][0])
        carpetas = [os.path.relpath(os.path.join(base, d)) for d in compare.buscar_replicas(base)]
        if len(carpetas) < 2:
            continue
        cmp = compare.Comparacion(carpetas)
        partes, notas = compare.secciones_comparacion(cmp)
        notas = [n for n in [compare.estilos_repetidos(cmp)] if n] + notas  # todas: las medias con todas
        secciones += secciones_comparacion_estado(estado, cmp.nombres, compare.bloques_documento(partes, notas))

    nombre_proyecto = os.path.basename(r or aqui)
    ahora = datetime.datetime.now().strftime("%Y-%m-%d %H:%M")
    estados = [x for x, _ in grupos if x]
    n_rep = sum(len(reps) for _, reps in grupos)
    ns = [float(f[3].split()[0]) for f in filas if f[3].endswith(" ns")]  # la suma solo si todas lo saben en ns
    simulado = f"{sum(ns):g} ns" if ns and len(ns) == len(filas) else None
    cabecera = tema.cabecera("report", nombre_proyecto,
                             [("States", e(", ".join(estados)) if estados else None),
                              ("Replicas", str(n_rep)), ("Simulated", simulado and f"{simulado} in total")],
                             lema=lema_estructura(r or aqui), fecha=ahora)
    documento = tema.documento(f"Project {nombre_proyecto}", cabecera, secciones,
                               css=ESTILO + compare.ESTILO, js=SCRIPT + SCRIPT_REPLICAS, ruta=os.getcwd(),
                               identidad=("report", nombre_proyecto), adjuntos="".join(adjuntos))
    nombre = valores_job(cargar_conf(), "report").get("name") or nombre_proyecto
    nombre = re.sub(r"[^A-Za-z0-9._-]+", "_", nombre).strip("_")
    salida = f"report_{nombre}.html" if nombre else "report.html"
    with open(salida, "w", encoding="utf-8") as f:
        f.write(documento)
    print(f"Report: {os.path.abspath(salida)} ({os.path.getsize(salida) / 1e6:.1f} MB)")
    return 0


def contar_analisis(secciones):
    """Los capítulos de análisis del report (los de la cabecera): sin el registro ni el Overview (sin familia)"""
    return sum(1 for _, _, g, h in secciones if h and g not in (tema.REGISTRO, ""))


def seccion_segura(id_seccion, titulo, hacer):
    """El HTML de una sección (hacer()), o, si se cae, su capítulo con un aviso y el error en el log: antes una
    excepción en un lector (un summary.json con otra forma) tumbaba el report entero, y es de todo el grupo"""
    try:
        return hacer()
    except Exception as ex:  # noqa: BLE001 (cualquier fallo de una sección: las demás salen)
        import traceback
        print(f"- Warning: the section {titulo} could not be made ({type(ex).__name__}: {ex}). The rest of the "
              "report is made. The error:", file=sys.stderr)
        traceback.print_exc()
        return f"<h2 id='{e(id_seccion)}'>{e(titulo)}</h2>" + tema.aviso(
            f"This section could not be made: {e(type(ex).__name__)}: {e(str(ex))}. The rest of the report is fine. "
            "Run makep report again after fixing it, and report the error to the makep maintainer if it persists.")


def secciones_analisis():
    """{id: la función que hace su sección} de cada análisis del registro (informes.INFORMES): la seccion() de su
    módulo, con la línea de sus metadatos detrás del título. Sin módulo, solo el rmsd (seccion_rmsd, aquí: en compare
    el RMSD y el RMSF van en varias secciones, el resumen, las curvas y el ΔRMSF). Al llamarla, no al importar: así
    una prueba puede cambiar una sección"""
    hacer = {"rmsd": seccion_rmsd}
    for x in informes.INFORMES:
        if x.modulo:
            hacer[x.id] = (lambda x=x: con_meta(importlib.import_module(x.modulo).seccion(), x.job))
    return hacer


def main():
    from modulos import proyecto
    d = proyecto.lugar(".")
    if d["tipo"] == "replica":  # rN con eq/ y prod/: el informe de su producción
        os.chdir(proyecto.partes_replica(d["replica"])[1])
        print(f"(report of {os.path.basename(d['replica'])}/{proyecto.PROD}/)")
    elif d["tipo"] in ("build", "min") or (d["tipo"] == "estado" and d["raiz"]):  # el del proyecto, en su carpeta
        os.chdir(d["raiz"])
        print(f"(report of the project, in {os.getcwd()})")
    grupos = grupos_proyecto()
    if grupos is not None:
        return main_proyecto(grupos)
    # Nombre del sistema a partir del top original (9mqy_inter.top -> 9mqy_inter): la carpeta
    # suele llamarse dyn/md/... y no identifica la simulación; la ruta completa va dentro
    SISTEMA.update(vigencia.datos_sistema())
    originales = SISTEMA["originales"]
    sistema = os.path.splitext(originales[0])[0] if originales else ""
    # Por grupos, en el orden de la página y del índice: lo que se viene a ver primero (los análisis, en el orden de
    # informes.INFORMES, con su id, su título y su familia), el registro al final. Las que no tienen resultados no
    # salen (ni en el índice). Cada una, por su cuenta (seccion_segura): una que se cae deja su aviso y las demás
    # salen
    registro = (
        ("setup", "Simulation setup", tema.REGISTRO, lambda: informe_montaje.seccion(d, tabla, ligandos_build)),
        ("dinamica", "Dynamics", tema.REGISTRO, lambda: dinamica.seccion(e, tabla, graficos.grafico_lineas, plegable)),
        ("sistema", "System", tema.REGISTRO, seccion_sistema),
        ("jobs", "Jobs", tema.REGISTRO, seccion_jobs))
    hacer = secciones_analisis()
    secciones = [(x.id, x.titulo, x.familia, seccion_segura(x.id, x.titulo, hacer[x.id])) for x in informes.INFORMES]
    secciones += [(i, t, f, seccion_segura(i, t, h)) for i, t, f, h in registro]
    # el Overview, lo primero (abre el report): sin familia, hecho de lo que dicen las demás
    secciones.insert(0, ("overview", "Overview", "", seccion_segura("overview", "Overview",
                                                                   lambda: informe_resumen.seccion(secciones))))

    ahora = datetime.datetime.now().strftime("%Y-%m-%d %H:%M")
    replica = os.path.basename(d["replica"]) if d.get("replica") else None
    if replica and d["tipo"] == "eq":
        replica += " · equilibration"
    simulado = (vigencia.cantidad(SISTEMA["total"], SISTEMA["ns_frame"], reloj=SISTEMA.get("reloj"))
                if SISTEMA.get("total") and SISTEMA.get("ns_frame") else
                f"{SISTEMA['total']} frames" if SISTEMA.get("total") else None)
    # lo que se lee: el sistema (con el código del PDB si es el suyo: 4DST), el estado (con el r1 de dos estados, dos
    # pestañas con el mismo título) y la réplica
    codigo = codigo_estructura(d.get("raiz"))
    visible = codigo if sistema and codigo and codigo.lower() == sistema.lower() else sistema
    titulo = " · ".join(x for x in (visible or "simulation", d.get("estado"), replica) if x)
    cabecera = tema.cabecera(
        "report", titulo,
        [("System", e(sistema) if sistema else None),
         ("Project", e(os.path.basename(d["raiz"])) if d.get("raiz") else None),
         ("State", e(d["estado"]) if d.get("estado") else None), ("Replica", e(replica) if replica else None),
         ("Simulated", e(simulado) if simulado else None),
         ("Analysis sections", str(contar_analisis(secciones)) or None)],
        fecha=ahora)
    # 3Dmol.js y V3D, una vez al final del HTML si alguna sección tiene un visor 3D
    documento = tema.documento(f"Report {titulo}", cabecera, secciones, css=ESTILO, js=SCRIPT, ruta=os.getcwd(),
                               identidad=("report", titulo), libreria=libreria_3d([h for _, _, _, h in secciones]))

    # Nombre: 'nombre' en [report] de makep.conf, o sistema + carpeta distintiva (réplicas R1, R2...)
    nombre = valores_job(cargar_conf(), "report").get("name") or nombre_informe(sistema)
    if d["tipo"] == "eq":  # el de la equilibración de una réplica: que no se confunda con el de su producción
        nombre += "_eq"
    nombre = re.sub(r"[^A-Za-z0-9._-]+", "_", nombre).strip("_")
    salida = f"report_{nombre}.html" if nombre else "report.html"
    with open(salida, "w", encoding="utf-8") as f:
        f.write(documento)
    tam = os.path.getsize(salida) / 1e6
    print(f"Report: {os.path.abspath(salida)} ({tam:.1f} MB)")
    return 0


if __name__ == "__main__":
    # Aquí y no en main(): quien la llame desde otro programa no le pasa sus argumentos
    argparse.ArgumentParser(prog="makep report", description="HTML report (a single file) with the status and the "
                            "results of the simulation of this folder, or of the project.").parse_args()
    sys.exit(main())
