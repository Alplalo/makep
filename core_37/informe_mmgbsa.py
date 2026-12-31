# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Sección "MM-GBSA" de makep report (y tabla + residuos clave entre réplicas de makep compare) a partir de
mmgbsa_results/*/summary.json, que deja el job mmgbsa. Solo biblioteca estándar.
"""

import glob
import html
import math
import json
import os
import re

import graficos
import piezas
import tema
from piezas import cifra, error_celda
from metodos import _y
from metodos_proyecto import _opcion, _sobre

# Un resumen por ligando (un job por ligando): summary.json (antes resumen.json). resumen.json en la raíz: formato
# de la primera versión
RESUMENES = (os.path.join("mmgbsa_results", "*", "summary.json"), os.path.join("mmgbsa_results", "*", "resumen.json"),
             os.path.join("mmgbsa_results", "resumen.json"))
CLAVES_CONFIG = ("inicio", "fin", "intervalo", "igb", "radios", "saltcon", "trayectoria", "frames_usados")
N_FAVORABLES = 12    # residuos del receptor que más favorecen la unión (los más negativos)
N_DESFAVORABLES = 8  # y los que más la dificultan (los más positivos): van aparte para que no los tapen
UMBRAL = 0.05        # kcal/mol: por debajo, el residuo no aporta nada

EXPLICACION = """
<details class="explica"><summary>How to read the MM-GBSA</summary>
<p><b>What it is.</b> For each frame, the energy of the complex, the receptor and the ligand is computed
separately (with the solvent as a continuum, GB model) and subtracted: <i>ΔG<sub>bind</sub> = G<sub>complex</sub> −
G<sub>receptor</sub> − G<sub>ligand</sub></i>. It is then averaged over the frames. The more negative, the more
favourable.</p>
<p><b>Components.</b></p>
<ul>
<li><b>VDWAALS</b>: van der Waals between ligand and receptor (the shape fit, almost always negative).</li>
<li><b>EEL</b>: electrostatics in vacuum (hydrogen bonds, ion pairs).</li>
<li><b>EGB</b>: polar solvation. It usually has the sign opposite to EEL and cancels a good part of it: positive,
the cost of stripping the water from charged and polar groups on binding, when EEL is attractive. That is why
<b>EEL + EGB</b> is what really counts for the electrostatics.</li>
<li><b>ESURF</b>: nonpolar solvation (proportional to the surface that gets buried, small and negative).</li>
<li><b>ΔG gas</b> = VDWAALS + EEL, <b>ΔG solv</b> = EGB + ESURF, <b>ΔG total</b> = the sum.</li>
</ul>
<p><b>What it is not.</b> It does not include the entropy (−TΔS), so the values come out more negative than an
experimental affinity. Use it to <b>compare</b> (ligands in the same site, mutants, states or replicas of the same
system), not as an absolute ΔG.</p>
<p><b>Reliability.</b> The ± of the components is the standard deviation between frames: how much it fluctuates,
not how well you know the mean. The <b>error of the mean</b> comes from block averaging (Flyvbjerg-Petersen):
consecutive frames resemble each other, so they are grouped into longer and longer blocks until the block means
are independent. The error then stops growing (plateau), and that is the right one. <i>n eff.</i> = how many
independent frames your frames are worth. If there is no plateau, or the 1st and 2nd halves do not agree, the
system is still drifting: the error is a lower bound and more dynamics is needed (the cumulative mean in the plot
has to level off). Across replicas, the spread of their means is still the most honest error (makep compare).</p>
<p><b>Per residue.</b> How much each residue contributes to the ΔG (negative = helps binding, positive = hinders
it). The residues with the largest contribution are candidates for mutation or for a closer look with the
interactions (makep submit-interactions).</p>
</details>
"""

ESTILO = """
.explica { background:var(--tarjeta); border:1px solid var(--borde); border-radius:8px; padding:8px 14px; margin:8px 0 16px; }
.explica summary { cursor:pointer; font-weight:600; color:var(--info); }
.explica p, .explica li { font-size:14px; }
.barra-fav { fill:var(--serie-1); } .barra-desf { fill:var(--serie-2); }
.valor { fill:var(--suave); font-size:11px; }
.barra-media { fill:var(--suave); opacity:.3; }
.punto { stroke:var(--tarjeta); stroke-width:1.5; }
.leyenda i.dot { width:9px; height:9px; border-radius:50%; }
/* ΔG frente al tiempo y descomposición, lado a lado si cabe (en móvil, una debajo de otra) */
.par { display:grid; grid-template-columns:repeat(auto-fit, minmax(min(460px, 100%), 1fr)); gap:16px;
       align-items:start; margin:0 0 24px; }
.par .fig { margin:0; }
"""

NOMBRES = [("DELTA TOTAL", "ΔG total"), ("VDWAALS", "VDWAALS"), ("EEL", "EEL"), ("EGB", "EGB"),
           ("ESURF", "ESURF"), ("DELTA G gas", "ΔG gas"), ("DELTA G solv", "ΔG solv")]


def cargar(carpeta="."):
    """
    Junta los resúmenes del job mmgbsa de esa carpeta (uno por ligando) en
    {parámetros del primero..., "ligandos": [...], "no_validos": [...]}; cada ligando lleva su "config". None si no
    hay. no_validos: los ligandos cuyo FINAL_RESULTS_MMPBSA.dat dice que no valen (mmgbsa_comun.AVISO_MMPBSA): no van en
    ligandos, así que ni report, ni compare, ni la ficha del ligando enseñan su ΔG (antes, "ΔG GDP 20984 kcal/mol").
    También los de antes de que el job los rechazara
    """
    from mmgbsa_comun import mmpbsa_inconsistente, lipidos_quitados
    from modulos.config import MEMBRANE_RESIDUES
    datos = None
    vistos = set()
    for patron in RESUMENES:
        for ruta in sorted(glob.glob(os.path.join(carpeta, patron))):
            try:
                with open(ruta) as f:
                    uno = json.load(f)
            except (OSError, ValueError):
                continue
            config = {k: uno.get(k) for k in CLAVES_CONFIG + ("ns_por_frame",)}
            # los lípidos sin los que se hizo: los que apuntó el job o, en un resumen de antes (sin la clave) o de una
            # trayectoria completa ya sin membrana, los del sistema (el top original o el build). None: no se sabe
            config["membrana_quitada"] = lipidos_quitados(uno.get("membrana_quitada"), carpeta, MEMBRANE_RESIDUES)
            if datos is None:
                datos = dict(uno, ligandos=[], no_validos=[])
            for lig in uno.get("ligandos", []):
                if lig["ligando"] not in vistos:  # el resumen por ligando manda sobre el antiguo común
                    vistos.add(lig["ligando"])
                    final = os.path.join(carpeta, "mmgbsa_results", lig["ligando"], "FINAL_RESULTS_MMPBSA.dat")
                    if mmpbsa_inconsistente(final):
                        datos["no_validos"].append(lig["ligando"])
                    else:
                        datos["ligandos"].append(dict(lig, config=config))
    if datos:
        # El número del PDB de cada residuo (numbering.txt del build del proyecto), para enseñarlo: el job guarda el
        # del top (con él se emparejan las copias de un homo-oligómero)
        try:
            from utils import numeracion_proyecto, a_pdb
            numeracion = numeracion_proyecto(carpeta)
        except ImportError:
            numeracion = {}
        for lig in datos["ligandos"]:
            lig["_numeracion"] = numeracion
            lig["_resn"] = nombre_ligando(lig, carpeta)
            for r in lig.get("residuos", []):
                pdb = a_pdb(" ".join(r["residuo"].split()), numeracion)
                if pdb != " ".join(r["residuo"].split()):
                    r["pdb"] = pdb
    return datos


def aviso_no_validos(no_validos, e):
    """El aviso de los ligandos cuyo MM-GBSA no vale (cargar: no_validos), o '' si no hay"""
    if not no_validos:
        return ""
    from mmgbsa_comun import TEXTO_INCONSISTENTE
    return tema.aviso(f"<b>{e(', '.join(no_validos))}: no ΔG.</b> {e(TEXTO_INCONSISTENTE)}")


def nombre_ligando(lig, carpeta="."):
    """El nombre de residuo de un ligando de MM-GBSA: su etiqueta es nombre + número del top ('9LI169', 'SF4170'), y un
    nombre puede acabar en cifra. El que guarda el job ("nombre", desde ahora), el de sus residuos propios en la
    descomposición, o el prefijo más largo que tiene un CCD en 00_source/ccd/"""
    if lig.get("nombre"):
        return lig["nombre"]
    propio = next((r["residuo"].split()[0] for r in lig.get("residuos") or [] if r.get("ubicacion") == "L"
                   and r.get("residuo")), None)
    if propio:
        return propio
    etiqueta = lig.get("ligando", "")
    try:
        import chembl
        fuente = chembl.carpeta_fuente(carpeta)
    except ImportError:
        fuente = None
    for k in range(len(etiqueta), 0, -1):
        if etiqueta[k:].isdigit() and fuente and os.path.exists(os.path.join(fuente, "ccd", etiqueta[:k] + ".cif")):
            return etiqueta[:k]
    m = re.fullmatch(r"(.+?)(\d+)", etiqueta)
    return m.group(1) if m else etiqueta


def _numero_top(lig):
    """El número del top de la etiqueta de MM-GBSA ('9LI169' -> 169), para ordenar las copias"""
    resto = lig.get("ligando", "")[len(lig.get("_resn") or ""):]
    return int(resto) if resto.isdigit() else 0


def _identidad_copia(lig):
    """Qué copia de su ligando es en su sistema: ("pdb", cadena, número, inserción) con el numbering.txt del proyecto,
    o ("top", "", número del top, "") sin él"""
    from utils import a_pdb
    n = _numero_top(lig)
    m = re.fullmatch(r"\S+ (\S+?):(-?\d+)(\S*)", a_pdb(f"{lig['_resn']} {n}", lig.get("_numeracion") or {}))
    return ("pdb", m.group(1), int(m.group(2)), m.group(3)) if m else ("top", "", n, "")


def columnas_copias(datos, indices, carpetas, alias):
    """La columna de cada ligando de las carpetas comparadas (su "_columna"): su nombre (el común de una serie) y #2,
    #3... en sus copias. Dentro de un proyecto (o entre carpetas sueltas: las réplicas de un sistema) #k es el puesto
    de esa copia entre todas las de su nombre que tiene alguna réplica, por su número del PDB: con las dos copias de
    9LI en r1 y solo la segunda en r2, la de r2 es 9LI#2 y la única común. Antes, su puesto en su réplica: la de r2
    salía 9LI, con la primera de r1, y la media de las dos copias era 12,87 kcal/mol en vez de 0,22. Sin el
    número del PDB (sin numbering.txt) y con las mismas copias en todas, por su puesto en cada una, como antes: en un
    estado con un residuo menos el mismo ligando tiene otro número del top. Entre proyectos (una serie, otra
    estructura con otros números), por su puesto en cada uno"""
    from modulos import proyecto
    espacio = {i: proyecto.raiz(carpetas[i]) or "" for i in indices}
    copias = {}  # (proyecto, nombre) -> {carpeta: [identidades]}
    for i in indices:
        for lig in datos[i]["ligandos"]:
            copias.setdefault((espacio[i], alias(lig["_resn"])), {}).setdefault(i, []).append(_identidad_copia(lig))
    for i in indices:
        for lig in datos[i]["ligandos"]:
            suyas = copias[espacio[i], alias(lig["_resn"])]
            ident = _identidad_copia(lig)
            por_pdb = all(x[0] == "pdb" for ids in suyas.values() for x in ids)
            if por_pdb or len({len(ids) for ids in suyas.values()}) > 1:
                todas = sorted({x for ids in suyas.values() for x in ids})
            else:
                todas = sorted(suyas[i])
            # con una copia, el nombre; con varias, #1, #2... en todas (la de las fichas)
            lig["_columna"] = alias(lig["_resn"]) + (f"#{todas.index(ident) + 1}" if len(todas) > 1 else "")


def texto_frames(c):
    """'frames 201–400 every 1' o, si no van a salto fijo (frames_usados: los N repartidos), '200 frames spread over
    frames 201–401'"""
    if c.get("intervalo"):
        return f"frames {c.get('inicio')}–{c.get('fin')} every {c.get('intervalo')}"
    usados = c.get("frames_usados") or []
    return f"{len(usados)} frames spread over frames {c.get('inicio')}–{c.get('fin')}"


def _pm(par, decimales=2):
    return "-" if not par else f"{par[0]:.{decimales}f} ± {par[1]:.{decimales}f}"


def error_media(dg):
    """utils.error_media_bloques del ΔG por frame (+ deriva: 2ª mitad − 1ª, y si es significativa)"""
    from utils import error_media_bloques  # prog_jobs está en el path (status/compare lo añaden)
    r = error_media_bloques(dg) if dg else None
    if r and len(dg) >= 20:
        a, b = dg[:len(dg) // 2], dg[len(dg) // 2:]
        ea, eb = error_media_bloques(a), error_media_bloques(b)
        r["deriva"] = sum(b) / len(b) - sum(a) / len(a)
        r["deriva_sig"] = abs(r["deriva"]) > 2 * (ea["sem"] ** 2 + eb["sem"] ** 2) ** 0.5
    return r


def media_acumulada(valores):
    salida, suma = [], 0.0
    for i, v in enumerate(valores, start=1):
        suma += v
        salida.append(suma / i)
    return salida


def grafico_barras(id_grafico, titulo, grupos, replicas=None, nota_eje="the thin line is ± deviation", ancho=560):
    """
    grupos: [(título del grupo, filas, texto si está vacío)] -> barras horizontales con una escala común.
    Fila: (etiqueta, valor, sd) -> barra azul si es negativo (favorable), naranja si positivo.
    Con replicas=[(nombre, slot)] (makep compare), fila: (etiqueta, media, sd, [valor por réplica o None],
    texto a la derecha) -> barra neutra con la media y un punto del color de cada réplica.
    """
    filas_todas = [f for _, filas, _ in grupos for f in filas]
    if not filas_todas:
        return ""
    e = html.escape
    alto_fila, alto_cab, izq, arr = 22, 26, 96, 6  # ancho 560: pensado para media anchura (report)
    der = 96 if replicas else 64
    alto = arr + sum(alto_cab + alto_fila * max(len(filas), 1) for _, filas, _ in grupos) + 30
    extremos = [0.0] + [f[1] - f[2] for f in filas_todas] + [f[1] + f[2] for f in filas_todas]
    if replicas:
        extremos += [v for f in filas_todas for v in f[3] if v is not None]
    minimo, maximo = min(extremos), max(extremos)
    rango = (maximo - minimo) or 1.0

    def px(x):
        return izq + (x - minimo) / rango * (ancho - izq - der)

    cero = px(0.0)
    partes = [f'<svg viewBox="0 0 {ancho} {alto}" role="img" aria-label="{e(titulo)}" class="grafico">']
    y = arr
    for titulo_grupo, filas, vacio in grupos:
        partes.append(f'<text class="etiqueta" x="8" y="{y + 18}" style="font-weight:600">{e(titulo_grupo)}</text>')
        y += alto_cab
        if not filas:
            partes.append(f'<text class="eje" x="{izq}" y="{y + alto_fila / 2 + 4:.1f}">{e(vacio)}</text>')
            y += alto_fila
            continue
        y_ini = y
        for fila in filas:
            etiqueta, valor, sd = fila[:3]
            x0, x1 = sorted((cero, px(valor)))
            medio = y + alto_fila / 2
            if replicas:
                clase = "barra-media"
                detalle = ", ".join(f"{n}: {v:+.2f}" for (n, _), v in zip(replicas, fila[3]) if v is not None)
                ayuda = f"{etiqueta}: mean {valor:+.2f} ± {sd:.2f} kcal/mol ({fila[4]}) · {detalle}"
            else:
                clase = "barra-fav" if valor < 0 else "barra-desf"
                ayuda = f"{etiqueta}: {valor:.2f} ± {sd:.2f} kcal/mol"
            partes.append(f'<g><title>{e(ayuda)}</title>'
                          f'<rect class="{clase}" x="{x0:.1f}" y="{y + 4}" width="{max(x1 - x0, 1):.1f}" '
                          f'height="{alto_fila - 8}" rx="3"/>'
                          f'<line class="cursor" style="stroke-dasharray:none" x1="{px(valor - sd):.1f}" '
                          f'x2="{px(valor + sd):.1f}" y1="{medio:.1f}" y2="{medio:.1f}"/>')
            if replicas:
                partes.extend(f'<circle class="punto" cx="{px(v):.1f}" cy="{medio:.1f}" r="4.5" '
                              f'style="fill:var(--serie-{slot})"/>'
                              for (_, slot), v in zip(replicas, fila[3]) if v is not None)
            partes.append("</g>")
            partes.append(f'<text class="eje" x="{izq - 8}" y="{medio + 4:.1f}" text-anchor="end">'
                          f'{e(etiqueta)}</text>')
            derecha = f"{valor:+.2f}" + (f" · {fila[4]}" if replicas else "")
            partes.append(f'<text class="valor" x="{ancho - der + 8}" y="{medio + 4:.1f}">{e(derecha)}</text>')
            y += alto_fila
        partes.append(f'<line class="base" x1="{cero:.1f}" x2="{cero:.1f}" y1="{y_ini}" y2="{y}"/>')
    partes.append(f'<text class="eje" x="{(izq + ancho - der) / 2}" y="{alto - 6}" text-anchor="middle">'
                  f'contribution to ΔG (kcal/mol) · {e(nota_eje)}</text>')
    partes.append("</svg>")
    if replicas:
        leyenda = ('<div class="leyenda">' + "".join(
            f'<span><i class="dot" style="background:var(--serie-{slot})"></i>{e(n)}</span>' for n, slot in replicas)
            + '<span><i style="background:var(--suave);opacity:.4;height:9px"></i>mean</span></div>')
    else:
        leyenda = ('<div class="leyenda"><span><i style="background:var(--serie-1)"></i>favours binding (−)</span>'
                   '<span><i style="background:var(--serie-2)"></i>hinders it (+)</span></div>')
    return (f'<figure class="fig" id="{id_grafico}"><figcaption>{e(titulo)}</figcaption>{leyenda}'
            f'<div class="lienzo">{"".join(partes)}</div></figure>')


def nombre_residuo(r):
    """Cómo se enseña un residuo de la descomposición: con el número del PDB si cargar() lo sabe ("pdb": 'GLU A:37'),
    si no 'GLU 36' (el del top, que es el que guarda el job y con el que se emparejan las copias)"""
    return r.get("pdb") or " ".join(r["residuo"].split())


def grupos_residuos(residuos):
    """Los que más favorecen (más negativo primero) y los que más dificultan (más positivo primero)"""
    def fila(r):
        return (nombre_residuo(r), r["total"], r["sd"])
    fav = sorted((r for r in residuos if r["total"] <= -UMBRAL), key=lambda r: r["total"])
    desf = sorted((r for r in residuos if r["total"] >= UMBRAL), key=lambda r: r["total"], reverse=True)
    return [
        (f"Favour binding ({min(len(fav), N_FAVORABLES)} of {len(fav)}, strongest first)",
         [fila(r) for r in fav[:N_FAVORABLES]], f"no residue below −{UMBRAL} kcal/mol"),
        (f"Hinder it ({min(len(desf), N_DESFAVORABLES)} of {len(desf)}, strongest first)",
         [fila(r) for r in desf[:N_DESFAVORABLES]], f"no residue above +{UMBRAL} kcal/mol"),
    ]


def aviso_membrana(ligandos, e, quien=""):
    """El aviso de un MM-GBSA hecho sin los lípidos de la membrana (summary.json, "membrana_quitada"), o '' si
    ninguno de esos ligandos lo es. quien: en qué réplicas (compare)"""
    lipidos = sorted({x for lig in ligandos for x in (lig.get("config") or {}).get("membrana_quitada") or []})
    if not lipidos:
        return ""
    from mmgbsa_comun import TEXTO_MEMBRANA_MMGBSA
    return tema.aviso(f"<b>Warning: MM-GBSA of a system with a membrane{e(quien)}.</b> "
                      + e(TEXTO_MEMBRANA_MMGBSA[0].upper() + TEXTO_MEMBRANA_MMGBSA[1:])
                      + f" (removed: {e(', '.join(lipidos))}).")


def seccion(e=tema.e, tabla=piezas.tabla, grafico_lineas=graficos.grafico_lineas, plegable=piezas.plegable):
    """HTML de la sección MM-GBSA de makep report ("" si no hay resultados). plegable(resumen, html):
    las gráficas de cada ligando van plegadas (la tabla de ΔG queda a la vista)"""
    datos = cargar()
    if not datos or not (datos.get("ligandos") or datos.get("no_validos")):
        return ""
    partes = ["<h2 id='mmgbsa'>MM-GBSA</h2>"] + [aviso_no_validos(datos["no_validos"], e)]
    if not datos.get("ligandos"):
        return "".join(partes)
    tpf = datos.get("ns_por_frame") or 0
    rango = (texto_frames(datos)
             + (f" ({(datos['inicio'] - 1) * tpf:.0f}–{datos['fin'] * tpf:.0f} ns)" if tpf else ""))  # tramo_ns
    partes.append(f"<p class='nota'>GB igb={datos['igb']} (radii {e(datos['radios'])}), salt "
                  f"{datos['saltcon']} M, {rango}. Trajectory {e(datos['trayectoria'])}.</p>")

    # Lo medido de cada ligando en la proteína (ChEMBL: lo baja el review o, si falta, aquí)
    medido = medidas_chembl(".", [lig["_resn"] for lig in datos["ligandos"]])
    filas, avisos = [], []
    for lig in datos["ligandos"]:
        c = lig["componentes"]
        err = error_media(lig.get("dg_frames"))
        if err:
            celda_err = error_celda(err["sem"], err["meseta"])
            if err["meseta"] is False:
                avisos.append(f"{lig['ligando']}: the block error does not level off, so it is a lower bound "
                              "(a longer run is needed: more frames of the same run do not help)")
            if err.get("deriva_sig"):
                avisos.append(f"{lig['ligando']}: the 2nd half differs from the 1st by {err['deriva']:+.2f} kcal/mol "
                              "(more than its error): the ΔG is still drifting, check the cumulative mean")
            ef = f"{err['n_ef']:.0f} of {err['n']}"
        else:
            celda_err, ef = "-", "-"
        filas.append([f"<b>{e(lig['ligando'])}</b>", f"<b>{_pm(c.get('DELTA TOTAL'))}</b>", celda_err, e(ef)]
                     + [_pm(c.get(k)) for k, _ in NOMBRES[1:5]]
                     + ([celda_medida(medido.get(lig["_resn"]), e)] if medido else []))
    partes.append(tabla(["Ligand", "ΔG total (kcal/mol)", "Error of the mean (kcal/mol)", "n eff. (frames)"]
                        + [f"{n} (kcal/mol)" for _, n in NOMBRES[1:5]] + (["Measured (ChEMBL)"] if medido else []),
                        filas, numericas=(1, 2, 3, 4, 5, 6, 7)))
    partes.append(aviso_membrana(datos["ligandos"], e))
    partes.append("".join(tema.aviso(e(a)) for a in avisos))
    partes.append("<p class='nota'>Mean ± standard deviation between frames. Error of the mean: block "
                  "averaging (correlated frames). n eff. = equivalent number of independent frames. EEL + EGB is "
                  "the net electrostatic contribution (they largely cancel each other).</p>")
    if medido:
        partes.append(nota_chembl(medido, e))
    partes.append(EXPLICACION)  # después del resultado: la tabla de ΔG es lo primero de la sección

    for n, lig in enumerate(datos["ligandos"]):
        nombre = lig["ligando"]
        partes.append(f"<h3>{e(nombre)}</h3>")
        config = lig.get("config") or {}
        if any(config.get(k) != datos.get(k) for k in CLAVES_CONFIG):  # lanzado con otros parámetros
            partes.append(f"<p class='nota'>This ligand: GB igb={config.get('igb')}, {texto_frames(config)}, salt "
                          f"{config.get('saltcon')} M.</p>")
        figuras = []
        t, dg = lig.get("tiempo_ns") or [], lig.get("dg_frames") or []
        if dg:
            eje = t if t and len(t) == len(dg) else list(range(1, len(dg) + 1))
            figuras.append(grafico_lineas(
                f"mm_conv_{n}", f"ΔG per frame and cumulative mean · {nombre}",
                "time (ns)" if eje is t else "frame", "ΔG (kcal/mol)",
                [("ΔG per frame", 1, eje, dg), ("cumulative mean", 2, eje, media_acumulada(dg))],
                y_desde_cero=False, ancho=560, alto=360))
        residuos = [r for r in lig.get("residuos", []) if r.get("ubicacion") == "R"]
        if residuos:
            figuras.append(grafico_barras(f"mm_res_{n}", f"Residues that contribute most · {nombre}",
                                          grupos_residuos(residuos)))
        figuras = [f for f in figuras if f]
        if figuras:
            bloque = f"<div class='par'>{''.join(figuras)}</div>"
            partes.append(plegable("Convergence and residues", bloque) if plegable else bloque)
        if residuos:
            propio = [r for r in lig.get("residuos", []) if r.get("ubicacion") == "L"]
            if propio:
                # las dos sumas: las interacciones se reparten a medias, pero la desolvatación (GB) y la superficie
                # de cada lado van enteras a ese lado (antes "its half": no lo es)
                suma = sum(r["total"] for r in propio)
                suma_r = sum(r["total"] for r in residuos)
                # y su total frente al ΔG: Amber calcula el término apolar de la descomposición de otra forma
                # (gbsa=2) que el del ΔG (LCPO), y no suman lo mismo (23,14 frente a 23,82 en 4DST)
                total = (lig.get("componentes") or {}).get("DELTA TOTAL")
                partes.append(f"<p class='nota'>Per-residue decomposition: the ligand itself {suma:+.2f} kcal/mol, the "
                              f"receptor residues {suma_r:+.2f} kcal/mol"
                              + (f", {suma + suma_r:+.2f} in all against the ΔG of {total[0]:+.2f}" if total else "")
                              + ". Each interaction is split half and half between its two residues, but the "
                              "desolvation and surface terms of each side stay on that side, so the two sums are not "
                              "halves of the ΔG"
                              + (". Amber computes the nonpolar (surface) term of the decomposition in another way "
                                 "(gbsa=2) than that of the ΔG (LCPO), so their total is not the ΔG: the residues "
                                 "show where the ligand interacts, and each value depends on the model" if total
                                 else "") + ".</p>")
    partes.append(seccion_copias(datos, e, tabla))
    return "".join(partes)


def medidas_chembl(carpeta, ligandos):
    """{ligando: (medida, datos)} de los que tienen una afinidad medida en ChEMBL en la proteína del proyecto (los
    que faltan se buscan: el portal tiene red)"""
    try:
        import chembl
    except ImportError:
        return {}
    chembl.buscar_en_report(carpeta, ligandos)
    fuente = chembl.carpeta_fuente(carpeta)
    res = {}
    for lig in ligandos:
        medida, datos = chembl.principal(fuente, lig, carpeta)
        if medida:
            res[lig] = (medida, datos)
    return res


def celda_medida(par, e):
    """'Kd 750 nM · pKd 6.12 · ΔG -8.4' (ΔG solo de un Kd o un Ki)"""
    if not par:
        return "-"
    import chembl
    m = par[0]
    texto = f"{chembl.texto_valor(m)} · p{m['tipo']} {m['pk']:.2f}"
    if m["tipo"] in ("Kd", "Ki") and m["relacion"] in ("=", "~"):
        texto += f" · ΔG {chembl.dg(m['pk']):.1f}"
    if m.get("mutacion"):  # la medida puede ser de otra variante que la que se simula
        texto += f" · on {m['mutacion']}"
    return f"<span class='nw'>{e(texto)}</span>"  # sin partir (una columna estrecha alargaba la fila)


def nota_chembl(medido, e):
    """De dónde sale cada medida, y cómo compararla con el ΔG de MM-GBSA"""
    import chembl
    lineas = []
    for lig, (m, datos) in medido.items():
        otras = len(chembl.medidas(datos)) - 1
        lineas.append(f"{e(lig)}: {e(chembl.texto_medida(m))} on {e(m['diana'] or '?')}, ChEMBL "
                      f"<a href='{chembl.URL_FICHA.format(datos['molecula'])}'>{e(datos['molecula'])}</a>"
                      + (f" ({otras} more on this protein)" if otras else "")
                      + (" (same connectivity, not the same InChIKey)" if datos.get("como") == "connectivity" else ""))
    return ("<p class='nota'>Measured: " + ". ".join(lineas) + ". ΔG = -RT ln(10) pK at 298 K, only from a Kd or a "
            "Ki (an IC50 depends on the assay). MM-GBSA has no entropy and an approximate solvation: its ΔG is much "
            "more negative than the measured one, compare the order of a series, not the values.</p>")


def tabla_compare(cmp, tabla=piezas.tabla):
    """Tabla de makep compare (cmp: su Comparacion): ΔG de cada ligando común por réplica y media ± SEM entre
    réplicas. El color de cada carpeta es el de su grupo; las filas de media, una por estado o proyecto
    (Comparacion.grupos_media), y los residuos clave de cada grupo por separado: las réplicas de estados distintos no
    son réplicas entre sí. Los ligandos de una serie con su nombre común (makep compare --ligand 9LI=F0K: '9LI/F0K'),
    para que salgan en la misma columna. Debajo, lo medido de cada uno (ChEMBL) y, con 3 o más grupos, si el orden de
    MM-GBSA es el medido"""
    import statistics
    carpetas, nombres, e = cmp.carpetas, cmp.nombres, tema.e
    alias, colores = cmp.etiqueta_ligando, cmp.grupos["color"]

    def medias(idx, minimo=2):  # las filas de media, con el SEM (las demás tablas de compare dan la SD)
        return cmp.grupos_media(idx, minimo, "SEM")
    datos = [cargar(c) for c in carpetas]
    indices = [i for i, d in enumerate(datos) if d and d.get("ligandos")]
    if not indices:
        return ""
    columnas_copias(datos, indices, carpetas, alias)
    ligandos = sorted(set.intersection(*({lig["_columna"] for lig in datos[i]["ligandos"]} for i in indices)))
    if not ligandos:
        return ""
    grupos = medias(indices)                                  # las filas de media (grupos de 2 o más réplicas)
    todos = medias(indices, 1) or [(f"Mean across replicas (± SEM, n = {len(indices)})",
                                    list(range(len(indices))))]  # lo medido, de cada uno
    filas, valores = [], []
    metodo = metodos_columnas(datos, indices, ligandos)  # [posición][ligando]: su GB y su sal
    for i in indices:
        por_lig = {lig["_columna"]: lig for lig in datos[i]["ligandos"]}
        fila = [f'<span class="muestra" style="background:var(--serie-{colores[i]})"></span>{e(nombres[i])}']
        vals = []
        for l in ligandos:
            par = por_lig[l]["componentes"].get("DELTA TOTAL") if l in por_lig else None
            err = error_media(por_lig[l].get("dg_frames")) if l in por_lig else None
            if par and err:
                # '*': sin meseta o con deriva entre mitades (su nota): las dos, una cota baja del error
                cota = err["meseta"] is False or bool(err.get("deriva_sig"))
                celda = cifra(par[0], err["sem"], not cota)
                fila.append(f'<span class="aviso">{celda}</span>' if cota else celda)
            else:  # sin la serie por frame, la SD entre frames de FINAL_RESULTS: dicho (antes, como el error)
                fila.append(_pm(par) + (" (SD)" if par else ""))
            vals.append(par[0] if par else None)
        filas.append(fila)
        valores.append(vals)
    mezclados = set()  # (grupo, ligando) con réplicas de otro GB o sal: sin media ni residuos clave
    for etiqueta, ps in grupos:
        fila = [f"<b>{e(etiqueta)}</b>"]
        for k in range(len(ligandos)):
            v = [valores[p][k] for p in ps if valores[p][k] is not None]
            # solo entre réplicas del mismo método (el GB y la sal): igb=5 (23,82) e igb=8 (22,75) daban una media de
            # 23,29 ± 0,54 con su intervalo, y el aviso debajo
            if len({metodo[p][k] for p in ps if valores[p][k] is not None}) > 1:
                mezclados.add((etiqueta, k))
                fila.append("- (another GB model or salt)")
            # ± el error de la media (SD / √n), su intervalo del 95 % (la t de Student con n - 1: con 2 o 3 réplicas,
            # 12,7 y 4,3 veces el error, no 2) y la SD entre réplicas aparte (antes la SD como "el error")
            elif len(v) > 1:
                from utils import t_975  # prog_jobs está en el path (status/compare lo añaden)
                sem = statistics.stdev(v) / math.sqrt(len(v))
                fila.append(f"<b>{statistics.mean(v):.2f} ± {sem:.2f}</b> (95 % CI ± {t_975(len(v) - 1) * sem:.2f}, "
                            f"SD {statistics.stdev(v):.2f})")
            else:
                fila.append("-")
        filas.append(fila)
    # Lo medido (ChEMBL) de cada grupo, también de los de una réplica: su proyecto puede ser otro (una serie)
    medias_grupo, medidos = [], []  # por grupo: [ΔG medio o None por ligando], [medida o None por ligando]
    for etiqueta, ps in todos:
        # el orden frente a lo medido, con la media de un método (la de réplicas mezcladas no es ninguna)
        medias_grupo.append([statistics.mean([valores[p][k] for p in ps if valores[p][k] is not None])
                             if any(valores[p][k] is not None for p in ps)
                             and len({metodo[p][k] for p in ps if valores[p][k] is not None}) == 1 else None
                             for k in range(len(ligandos))])
        i0 = indices[ps[0]]
        reales = {lig["_columna"]: lig["_resn"] for lig in datos[i0]["ligandos"]}
        con = medidas_chembl(carpetas[i0], [reales[l] for l in ligandos])
        medidos.append([con.get(reales[l]) for l in ligandos])
    if any(x for fila in medidos for x in fila):
        for (etiqueta, _), fila_m in zip(todos, medidos):
            nombre = "Measured (ChEMBL)" if len(todos) == 1 else \
                "Measured · " + etiqueta.replace("Mean ", "", 1).split(" (")[0]
            filas.append([e(nombre)] + [celda_medida(x, e) for x in fila_m])
    sin = [n for n, d in zip(nombres, datos) if not (d and d.get("ligandos"))]
    nota = (f"<p class='nota'>No MM-GBSA: {e(', '.join(sin))}.</p>" if sin else "")
    nota += orden_serie(ligandos, medias_grupo, medidos, e)
    nota += aviso_config_distinta(datos, indices, ligandos, nombres, e)
    con_membrana = [i for i in indices if aviso_membrana(datos[i]["ligandos"], e)]
    if con_membrana:
        # las réplicas se nombran solo si de las demás se sabe que no la tienen: con una de la que no se sabe (un
        # resumen de antes sin su top ni su build), "(r1)" se leía como que las otras no tenían membrana
        no_se_sabe = any((lig.get("config") or {}).get("membrana_quitada") is None
                         for i in indices for lig in datos[i]["ligandos"])
        nota += aviso_membrana([lig for i in con_membrana for lig in datos[i]["ligandos"]], e,
                               "" if len(con_membrana) == len(indices) or no_se_sabe
                               else " (" + ", ".join(nombres[i] for i in con_membrana) + ")")
    # Los residuos clave, con las réplicas de cada grupo (color = el de la réplica en el RMSD)
    residuos = ""
    for g, (etiqueta, ps) in enumerate(grupos):
        if len(ps) < 2:
            continue
        reps = [(nombres[indices[p]], colores[indices[p]], datos[indices[p]]) for p in ps]
        if len({c for _, c, _ in reps}) < len(reps):  # por grupos todas llevan el color del grupo: uno por réplica
            reps = [(n, k, d) for k, (n, _, d) in enumerate(reps, start=1)]
        sufijo = "" if etiqueta.startswith("Mean across replicas") else etiqueta.replace("Mean ", "", 1).split(" (")[0]
        residuos += "".join(residuos_compare(lig, reps, e, tabla, f"{g}_{k}", sufijo)
                            for k, lig in enumerate(ligandos) if (etiqueta, k) not in mezclados)
    return ("<h2>MM-GBSA</h2>" + tabla(["Replica"] + [f"ΔG {l} (kcal/mol)" for l in ligandos], filas)
            + "<p class='nota'>Each replica: mean ± block error of the mean (* = no plateau or drift between halves: "
              "unreliable error, check its report. (SD): the SD between frames, a result without its ΔG per frame). "
              "Mean rows: mean of the replicas ± its standard error (the SD between replicas over √n: the most "
              "reliable error of the mean), its 95 % interval (Student's t with n - 1 degrees of freedom: with 2 or "
              "3 replicas it is 12.7 or 4.3 times the error) and the SD between replicas. If the SD "
              "is much larger than the error of each replica, the replicas explore different states. Measured: the "
              "affinity in ChEMBL on the protein of each project (pK and, from a Kd or a Ki, ΔG = -RT ln(10) pK at "
              "298 K).</p>" + nota + residuos)


def claves_metodo(configs):
    """El método del ΔG de cada config (cargar: la de cada ligando), lo que hace que dos ΔG se puedan promediar: el
    modelo de GB (igb, y sus radios) y la sal. Los radios y la sal, solo si todas los apuntan (un resumen de antes no
    los tiene: no se sabe si son otros)"""
    radios = all(c.get("radios") for c in configs)
    sal = all(c.get("saltcon") is not None for c in configs)
    return [(c.get("igb"), c.get("radios") if radios else None, c.get("saltcon") if sal else None) for c in configs]


def metodos_columnas(datos, indices, ligandos):
    """[posición en indices][ligando]: el método de su ΔG (claves_metodo)"""
    res = [[None] * len(ligandos) for _ in indices]
    for k, l in enumerate(ligandos):
        configs = [(next((x for x in datos[i]["ligandos"] if x["_columna"] == l), None) or {}).get("config") or {}
                   for i in indices]
        for p, clave in enumerate(claves_metodo(configs)):
            res[p][k] = clave
    return res


def descripcion_config(c, en_ns=True, radios=True):
    """{'GB': 'igb=2 (mbondi2)', 'salt': '0.15 M', 'range': '20–100 ns', 'frames': '100'} de la config de un ligando
    (cargar): lo que hace que dos ΔG se puedan comparar. en_ns: el tramo en ns (con el tiempo por frame, frame i = i·dt
    como tramo_ns de utils.guardar_meta: empieza en (inicio − 1)·dt), si no en frames. radios=False: el GB solo por su
    igb (un resumen de antes no apuntaba los radios). Sin la sal (un resumen de antes), sin la clave salt"""
    d = {"GB": f"igb={c.get('igb')}" + (f" ({c['radios']})" if radios and c.get("radios") else "")}
    if c.get("saltcon") is not None:
        d["salt"] = f"{c['saltcon']:g} M"
    ini, fin, paso, tpf = c.get("inicio"), c.get("fin"), c.get("intervalo"), c.get("ns_por_frame")
    if ini is not None and fin is not None:
        d["range"] = (f"{round((ini - 1) * tpf, 6):g}–{round(fin * tpf, 6):g} ns" if en_ns and tpf
                      else f"frames {ini}–{fin}")
        if c.get("frames_usados"):  # repartidos sin salto fijo
            d["frames"] = str(len(c["frames_usados"]))
        elif paso:
            d["frames"] = str(len(range(ini, fin + 1, paso)))
    return d


def aviso_config_distinta(datos, indices, ligandos, nombres, e):
    """El aviso de compare si las réplicas no calcularon el MM-GBSA de un ligando igual (otro igb o radios, otra sal,
    otro tramo u otro número de frames): la tabla los ponía juntos, y sus medias, sin decirlo (consejo del
    10/11/2026). '' si todas igual"""
    valores = {}  # "GB" -> {"igb=2 (mbondi2)": [r1, r2], ...}
    for l in ligandos:
        configs = [(nombres[i], next(x for x in datos[i]["ligandos"] if x["_columna"] == l).get("config") or {})
                   for i in indices]
        en_ns = all(c.get("ns_por_frame") for _, c in configs)  # si a uno le falta, todos en frames
        radios = all(c.get("radios") for _, c in configs)  # lo mismo con los radios: si no, un aviso falso
        con_sal = all(c.get("saltcon") is not None for _, c in configs)
        for nombre, c in configs:
            for k, v in descripcion_config(c, en_ns, radios).items():
                if k == "salt" and not con_sal:
                    continue
                quien = valores.setdefault(k, {}).setdefault(v, [])
                if nombre not in quien:
                    quien.append(nombre)
    partes = [f"{k} " + " and ".join(f"{v} in {', '.join(q)}" for v, q in vs.items())
              for k, vs in valores.items() if len(vs) > 1]
    if not partes:
        return ""
    return tema.aviso("<b>Warning: not all the replicas computed the MM-GBSA alike</b> ("
                      + e(", ".join(partes)) + "). " + e(
                          "Another GB model or salt is another method: its ΔG does not compare with the others, and "
                          "the replicas of a group with more than one have no mean, interval or key residues. Another "
                          "range or number of frames is another sample. makep submit-mmgbsa again with the same "
                          "options in all of them."))


MIN_SPEARMAN = 5  # grupos para que una rho de Spearman de +1 tenga p < 0,05 (dos colas, exacta: 2/5! = 0,017)


def orden_serie(ligandos, medias_grupo, medidos, e):
    """Con 3 o más grupos con ΔG y medida (una serie de compuestos o de mutantes): ¿ordena MM-GBSA como lo medido?
    (rho de Spearman entre el ΔG medio de cada grupo y su pK). '' si no hay bastantes"""
    notas = []
    for k, l in enumerate(ligandos):
        # solo las medidas exactas (una censurada, > 10 uM, no tiene un pK que ordenar: antes contaba como si lo
        # fuera), y se dice si son de tipos distintos (Kd, Ki, IC50 no son la misma escala)
        con = [(ms[k], fm[k][0]) for ms, fm in zip(medias_grupo, medidos) if ms[k] is not None and fm[k]]
        pares = [(a, m["pk"]) for a, m in con if m["relacion"] in ("=", "~")]
        if len(pares) < 3:
            continue
        rho = spearman([-a for a, _ in pares], [b for _, b in pares])
        if rho is None:
            continue
        tipos = sorted({m["tipo"] for _, m in con if m["relacion"] in ("=", "~")})
        censuradas = len(con) - len(pares)
        notas.append(f"{l}: Spearman rho {rho:+.2f} between -ΔG (MM-GBSA) and the measured pK of {len(pares)} "
                     "groups (+1 = the same order)"
                     + (f", mixing {', '.join(tipos)} (not the same scale)" if len(tipos) > 1 else "")
                     + (f". Left out: {censuradas} with only a bound (> or <)" if censuradas else "")
                     # con 3 o 4, rho solo toma unos pocos valores y ni +1 es significativo (p exacta >= 0,08)
                     + (f". With {len(pares)} groups the order is weak evidence (even rho = +1 needs at least "
                        f"{MIN_SPEARMAN} for p < 0.05)" if len(pares) < MIN_SPEARMAN else ""))
    return "".join(f"<p class='nota'>{e(n)}</p>" for n in notas)


def spearman(x, y):
    """rho de Spearman (rangos medios en los empates), o None"""
    def rangos(v):
        orden = sorted(range(len(v)), key=lambda i: v[i])
        r = [0.0] * len(v)
        i = 0
        while i < len(orden):
            j = i
            while j + 1 < len(orden) and v[orden[j + 1]] == v[orden[i]]:
                j += 1
            for k in range(i, j + 1):
                r[orden[k]] = (i + j) / 2 + 1
            i = j + 1
        return r
    if len(x) < 3:
        return None
    rx, ry = rangos(x), rangos(y)
    mx, my = sum(rx) / len(rx), sum(ry) / len(ry)
    sxy = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    sx = sum((a - mx) ** 2 for a in rx) ** 0.5
    sy = sum((b - my) ** 2 for b in ry) ** 0.5
    return sxy / (sx * sy) if sx and sy else None


def _con_estadisticas(filas):
    """[(etiqueta, [valor por serie o None])] -> dicts con media, sd y nº de series favorables/desfavorables"""
    import statistics
    salida = []
    for etiqueta, valores in filas:
        v = [x for x in valores if x is not None]
        if not v:
            continue
        salida.append({"residuo": etiqueta, "valores": valores, "media": statistics.mean(v),
                       "sd": statistics.stdev(v) if len(v) > 1 else 0.0,
                       "favorable": sum(x <= -UMBRAL for x in v), "desfavorable": sum(x >= UMBRAL for x in v)})
    return salida


def residuos_entre_replicas(ligando, replicas):
    """replicas: [(nombre, slot, datos)] -> [(residuo, [valor por réplica o None])] de los residuos del receptor"""
    por_residuo, orden = {}, []
    for i, (_, _, d) in enumerate(replicas):
        lig = next((l for l in d["ligandos"] if l.get("_columna", l["ligando"]) == ligando), None)
        for r in (lig or {}).get("residuos", []):
            if r.get("ubicacion") != "R":
                continue
            nombre = nombre_residuo(r)
            if nombre not in por_residuo:
                por_residuo[nombre] = [None] * len(replicas)
                orden.append(nombre)
            por_residuo[nombre][i] = r["total"]
    return [(nombre, por_residuo[nombre]) for nombre in orden]


def figura_consistencia(ident, titulo, series, filas, e, tabla, quienes):
    """
    Residuos clave de varias series del mismo ligando (réplicas en compare, copias del ligando en un
    homo-oligómero): series [(nombre, slot)], filas [(residuo, [valor por serie o None])].
    Frase con los que coinciden en todas, barras de la media con un punto por serie y n/N, y tabla.
    """
    filas = _con_estadisticas(filas)
    if not filas:
        return ""
    total = len(series)
    fav = sorted((r for r in filas if r["media"] <= -UMBRAL), key=lambda r: r["media"])
    desf = sorted((r for r in filas if r["media"] >= UMBRAL), key=lambda r: r["media"], reverse=True)

    def fila(r, clave):
        return (r["residuo"], r["media"], r["sd"], r["valores"], f"{r[clave]}/{total}")

    grupos = [
        (f"Favour binding ({min(len(fav), N_FAVORABLES)} of {len(fav)}, by the mean)",
         [fila(r, "favorable") for r in fav[:N_FAVORABLES]], f"no residue with a mean below −{UMBRAL}"),
        (f"Hinder it ({min(len(desf), N_DESFAVORABLES)} of {len(desf)}, by the mean)",
         [fila(r, "desfavorable") for r in desf[:N_DESFAVORABLES]], f"no residue with a mean above +{UMBRAL}"),
    ]
    figura = grafico_barras(ident, titulo, grupos, replicas=series,
                            nota_eje=f"bar: mean · line: ± deviation across {quienes} · n/N: {quienes} that agree",
                            ancho=760)  # a todo el ancho, como las gráficas de compare

    siempre_fav = [r["residuo"] for r in fav if r["favorable"] == total]
    siempre_desf = [r["residuo"] for r in desf if r["desfavorable"] == total]
    resumen = []
    todas = "both" if total == 2 else f"all {total}"
    if siempre_fav:
        resumen.append(f"favour binding in {todas} {quienes}: <b>{e(', '.join(siempre_fav[:N_FAVORABLES]))}</b>"
                       + (f" and {len(siempre_fav) - N_FAVORABLES} more" if len(siempre_fav) > N_FAVORABLES else ""))
    if siempre_desf:
        resumen.append(f"hinder it in {todas}: <b>{e(', '.join(siempre_desf[:N_DESFAVORABLES]))}</b>"
                       + (f" and {len(siempre_desf) - N_DESFAVORABLES} more"
                          if len(siempre_desf) > N_DESFAVORABLES else ""))
    frase = ". ".join(r[:1].upper() + r[1:] for r in resumen)
    texto = f"<p>{frase[:1].upper()}{frase[1:]}.</p>" if resumen else \
        f"<p class='nota'>No residue goes beyond ±{UMBRAL} kcal/mol in all the {quienes}.</p>"

    visibles = fav[:N_FAVORABLES] + desf[:N_DESFAVORABLES]
    cuerpo = [[e(r["residuo"])] + ["-" if v is None else f"{v:+.2f}" for v in r["valores"]]
              + [f"<b>{r['media']:+.2f} ± {r['sd']:.2f}</b>",
                 f"{r['favorable' if r['media'] < 0 else 'desfavorable']}/{total}"] for r in visibles]
    detalle = ("<details class='explica'><summary>Values of each one</summary>"
               + tabla(["Residue"] + [nombre for nombre, _ in series] + ["Mean ± dev. (kcal/mol)", "Agree"], cuerpo)
               + "</details>")
    return texto + figura + detalle


def residuos_compare(ligando, replicas, e, tabla, n, grupo=""):
    """makep compare: residuos clave de un ligando con la media y el valor de cada réplica (las de un grupo: un
    estado o un proyecto)"""
    de = f" · {grupo}" if grupo else ""
    cuerpo = figura_consistencia(f"mm_rep_{n}", f"Key residues across replicas · {ligando}{de}",
                                 [(nombre, slot) for nombre, slot, _ in replicas],
                                 residuos_entre_replicas(ligando, replicas), e, tabla, "replicas")
    return f"<h3>Key residues · {e(ligando)}{e(de)}</h3>" + cuerpo if cuerpo else ""


def _residuo(texto):
    """'ARG  45' -> ('ARG', 45)"""
    partes = texto.split()
    return partes[0], int(partes[-1])


def _cadenas_de(lig):
    """[(primero, último)] de cada copia de la cadena, a partir de los residuos de la descomposición"""
    try:
        from modulos.config import AMINO_ACIDS
        from utils import cadenas_iguales
    except ImportError:
        return []
    prot = sorted(_residuo(r["residuo"])[::-1] for r in lig.get("residuos", [])
                  if _residuo(r["residuo"])[0] in AMINO_ACIDS)
    return cadenas_iguales([n for n, _ in prot], [nombre for _, nombre in prot])


def copias_equivalentes(ligandos):
    """{nombre de residuo: [ligandos]} de los que hay varias copias (MOL867, MOL868...), en orden"""
    grupos = {}
    for lig in ligandos:
        if lig.get("residuos"):  # por su nombre de residuo (quitar las cifras del final dejaba SF4170 en "SF")
            grupos.setdefault(lig.get("_resn") or re.sub(r"\d+$", "", lig["ligando"]), []).append(lig)
    return {nombre: ligs for nombre, ligs in grupos.items() if len(ligs) > 1}


def a_pdb_o(texto, lig):
    """'GLU 36' -> 'GLU A:37' con la numeración que cargar() dejó en el ligando (o tal cual)"""
    try:
        from utils import a_pdb
    except ImportError:
        return texto
    return a_pdb(texto, lig.get("_numeracion"))


def alinear_copias(copias, cadenas):
    """
    Copias del mismo ligando en un homo-oligómero -> (cadena de cada copia, [(residuo, [valor por copia])]).
    Cada copia se asigna a la cadena cuyos residuos más le aportan; los residuos se emparejan por su posición
    dentro de la cadena, relativa a la cadena de la copia (la propia con la propia, la vecina con la vecina).
    Los residuos que no son proteína (otros cofactores) se emparejan por nombre y orden de |aporte|.
    None si dos copias caen en la misma cadena (no son equivalentes).
    """
    k = len(cadenas)

    def cadena_de(numero):
        return next((i for i, (a, b) in enumerate(cadenas) if a <= numero <= b), None)

    propias, por_copia = [], []
    for lig in copias:
        receptor = [(_residuo(r["residuo"]), r["total"]) for r in lig["residuos"] if r.get("ubicacion") == "R"]
        peso = [0.0] * k
        for (_, numero), total in receptor:
            c = cadena_de(numero)
            if c is not None:
                peso[c] += abs(total)
        propias.append(max(range(k), key=lambda c: peso[c]))
        por_copia.append(receptor)
    if len(set(propias)) != len(propias):
        return None

    valores, etiquetas, orden = {}, {}, []
    for i, (propia, receptor) in enumerate(zip(propias, por_copia)):
        rango = {}
        for (nombre, numero), total in sorted(receptor, key=lambda x: -abs(x[1])):
            c = cadena_de(numero)
            if c is None:  # otro cofactor/ligando: por nombre y orden de aporte (el más cercano primero)
                rango[nombre] = rango.get(nombre, 0) + 1
                clave = ("otro", nombre, rango[nombre])
                texto = nombre + ("" if rango[nombre] == 1 else f" (#{rango[nombre]})")
            else:
                relativa, posicion = (c - propia) % k, numero - cadenas[c][0]
                clave = ("prot", relativa, posicion)
                # Numeración de la primera copia: su cadena (o la vecina) + la misma posición
                texto = (a_pdb_o(f"{nombre} {cadenas[(propias[0] + relativa) % k][0] + posicion}", copias[0])
                         + ("" if relativa == 0 else " (other chain)"))
            if clave not in valores:
                valores[clave] = [None] * len(copias)
                etiquetas[clave] = texto
                orden.append(clave)
            valores[clave][i] = total
    return propias, [(etiquetas[c], valores[c]) for c in orden]


def letras_cadenas(lig, cadenas):
    """La letra del PDB de cada copia (numbering.txt, por un residuo suyo de la descomposición), o A, B, C... por
    orden si no se sabe (antes siempre por orden)"""
    letras = []
    for k, (a, b) in enumerate(cadenas):
        letra = None
        for r in lig.get("residuos", []):
            try:
                nombre, numero = _residuo(r["residuo"])
            except (ValueError, IndexError):
                continue
            if a <= numero <= b:
                m = re.search(r" ([A-Za-z0-9]+):-?\d", a_pdb_o(f"{nombre} {numero}", lig))
                letra = m.group(1) if m else None
                break
        letras.append(letra or chr(65 + k % 26))
    return letras if len(set(letras)) == len(letras) else [chr(65 + k % 26) for k in range(len(cadenas))]


def seccion_copias(datos, e, tabla):
    """
    makep report, homo-oligómero con el mismo ligando en cada cadena: ΔG de cada copia y sus residuos
    clave emparejados (¿se comportan igual los dos sitios?). "" si no aplica.
    """
    partes = []
    for n, (nombre, copias) in enumerate(sorted(copias_equivalentes(datos["ligandos"]).items())):
        cadenas = _cadenas_de(copias[0])
        if len(cadenas) < 2:
            continue
        alineado = alinear_copias(copias, cadenas)
        partes.append(f"<h3>{e(nombre)} in each chain</h3>")
        if alineado is None:
            partes.append(f"<p class='nota'>There are {len(copias)} copies of {e(nombre)}, but they do not each "
                          "bind to a different chain, so they are not compared.</p>")
            continue
        propias, filas = alineado
        letras = letras_cadenas(copias[0], cadenas)
        series = [(f"{lig['ligando']} (chain {letras[c]})", i) for i, (lig, c) in enumerate(zip(copias, propias), 1)]
        dgs = [lig["componentes"].get("DELTA TOTAL") for lig in copias]
        tabla_dg = []
        for (etiqueta, slot), lig, dg in zip(series, copias, dgs):
            tabla_dg.append([f'<span class="muestra" style="background:var(--serie-{slot})"></span>{e(etiqueta)}',
                             _pm(dg), _pm(lig["componentes"].get("VDWAALS")),
                             _pm(lig["componentes"].get("EEL")), _pm(lig["componentes"].get("EGB"))])
        partes.append(tabla(["Copy", "ΔG total (kcal/mol)", "VDWAALS", "EEL", "EGB"], tabla_dg,
                            numericas=(1, 2, 3, 4)))
        medias = [dg[0] for dg in dgs if dg]
        if len(medias) > 1:
            partes.append(f"<p class='nota'>Difference between copies: {max(medias) - min(medias):.2f} kcal/mol. "
                          "To know if it is real, compare it with the spread of that ligand across replicas "
                          "(makep compare). If they are similar, both sites behave the same.</p>")
        partes.append(figura_consistencia(
            f"mm_copias_{n}", f"Key residues of each copy · {nombre}", series, filas, e, tabla, "copies"))
        partes.append("<p class='nota'>Each residue is paired with the one at the same position in the chain of the "
                      "other copy (numbered as in the first copy). \"other chain\": residue of the "
                      "neighbouring chain (interface).</p>")
    return "".join(partes)


GB = {1: ("HCT", "hct"), 2: ("OBC1", "obc"), 5: ("OBC2", "obc"), 7: ("GBn", "gbn"), 8: ("GBn2", "gbn2")}


def parrafo_metodos(ms, n, cita):
    """Las frases de methods.txt de mmgbsa (metodos_proyecto.texto_analisis las junta en el orden de
    ORDEN_PARRAFOS): ms, sus [(réplica, metadatos)]; n, las réplicas del proyecto; cita(clave), su referencia"""
    frases = []
    ligs = list(dict.fromkeys(l.get("nombre") or l.get("ligando") for _, m in ms
                              for l in (m.get("resumen") or {}).get("ligandos") or [])) \
        or [x for x in _opcion(ms, "ligando") if x]
    igbs = [x for x in _opcion(ms, "igb") if x is not None]
    sales = [x for x in _opcion(ms, "saltcon") if x is not None]
    radios = list(dict.fromkeys((m.get("resumen") or {}).get("radios") for _, m in ms))
    cita_mm = cita("mmpbsa")  # antes que la del modelo de GB: las referencias van en el orden del texto
    if len(igbs) == 1 and igbs[0] in GB:
        modelo = (f"the generalized Born model {GB[igbs[0]][0]}{cita(GB[igbs[0]][1])} (igb = {igbs[0]}"
                  + (f", {radios[0]} radii" if len(radios) == 1 and radios[0] else "") + ")")
    else:
        modelo = "the generalized Born model " + ("igb = " + ", ".join(str(x) for x in igbs)
                                                  + " (depending on the replica)" if igbs else "of the job")
    frames = sorted({m.get("frames_analizados") for _, m in ms if m.get("frames_analizados")})
    cuantos = (f"{frames[0]} frames" if len(frames) == 1 else f"{frames[0]} to {frames[-1]} frames"
               if frames else "the frames")
    frases.append(f"Binding free energies{' of ' + _y(ligs) if ligs else ''} were estimated with MMPBSA.py"
                  f"{cita_mm} (MM-GBSA, the complex, receptor and ligand from one trajectory) with {modelo}"
                  + (f" and {_y(f'{x:g}' for x in sales)} M salt" if sales else "")
                  + f", on {cuantos}{_sobre(ms, n)}, without the entropy term.")
    # con membrana: sin los lípidos y con agua implícita en su sitio. Lo que apuntó el job (summary.json o los
    # metadatos) o, en un MM-GBSA de antes o de una trayectoria completa ya sin membrana, lo que dice el sistema
    # (mmgbsa_comun.lipidos_quitados). Se nombran los lípidos del build (POPC), no los residuos de Lipid21 (PA, PC, OL)
    from restricciones import MEMBRANE_RESIDUES
    from mmgbsa_comun import lipidos_quitados, membrana_de_la_carpeta
    sin_lipidos, nombres_lip = False, []
    for _, m in ms:
        apuntado = (m.get("resumen") or {}).get("membrana_quitada") or (m.get("opciones") or {}).get(
            "membrana_quitada")
        prod = m.get("carpeta_prod")
        if apuntado or (prod and lipidos_quitados(apuntado, prod, MEMBRANE_RESIDUES)):
            sin_lipidos = True
            nombres_lip += [x for x in (membrana_de_la_carpeta(prod, MEMBRANE_RESIDUES)[0] or [] if prod else [])
                            if x not in nombres_lip]
    if sin_lipidos:
        frases.append("The lipids of the membrane" + (f" ({_y(nombres_lip)})" if nombres_lip else "")
                      + " were removed with the solvent for this calculation, so the implicit solvent is water "
                      "also where the ligand faces the lipid tails.")
    return frases
