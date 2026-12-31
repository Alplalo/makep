# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Estructura secundaria (DSSP, cpptraj secstruct) y radio de giro de la proteína a lo largo de la dinámica.

DSSP (Kabsch y Sander, 1983) da a cada residuo en cada frame: hélice α (H), 3-10 (G) o π (I), lámina (E) o puente β
(B), giro (T), curva (S) o nada. Aquí: hélice = H + G + I, lámina = E + B, giro = T + S y el resto, coil. Los caps
(ACE, NME) no cuentan. El radio de giro es el de los átomos pesados sin pesar por la masa (con HMR las masas no son
las de verdad), de toda la proteína y de cada cadena.

Cadenas: las del PDB si el sistema se montó con makep system build (el numbering.txt del proyecto) y, si no, cada
tramo seguido de enlaces peptídicos (utils.cadenas_proteina).

Cambios: los residuos cuya fracción de hélice o de lámina cambia en CAMBIO (0,5) o más de la primera mitad del
tramo a la segunda, juntos en tramos seguidos (una hélice que se deshace, una lámina que se forma). Y desde la
partida: el DSSP de la estructura de partida del build (o de la minimización) frente a la fracción de toda la
dinámica, que las mitades no ven si el cambio pasa al principio.

Resultados en secstruct_results/: residues.dat (fracciones de cada residuo), time.dat (% de cada tipo en cada frame,
de la proteína y de cada cadena), dssp.txt (la cadena DSSP de cada frame), rg.dat, summary.json y metadatos. Plots
en plots_secstruct/.
"""

import argparse
import json
import os
import sys

import estilo
import numpy as np
import trabajo
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator

from analisis import DEFAULT_STRIP_MASK
from utils import (run_cpptraj, indices_to_cpptraj_mask, guardar_meta, resumen_serie, cadenas_proteina, CAPS,
                   top_num_atoms, residuos_top, confianza_modelo, PLDDT_BAJO)


RESULTADOS = "secstruct_results"
PLOTS = "plots_secstruct"
CAMBIO = 0.5             # cambio de fracción (de una mitad a la otra) para contar como cambio
MIN_FRAMES_CAMBIOS = 20  # con menos, las mitades no dicen nada
MAX_COLUMNAS_MAPA = 1500  # frames que se dibujan en el mapa (el resto de cálculos usa todos)
MAX_CAMBIOS_LOG = 15     # tramos de cambio desde la partida en el log (todos en summary.json)
# Códigos de cpptraj secstruct en "out": 0 nada, 1 E, 2 B, 3 G, 4 H, 5 I, 6 T, 7 S
LETRAS = np.array(list("-EBGHITS"))
CLASE = np.array([3, 1, 1, 0, 0, 0, 2, 2], dtype=np.int8)  # código -> 0 hélice, 1 lámina, 2 giro, 3 coil
CLASES = ("helice", "lamina", "giro", "coil")
NOMBRE_CLASE = {"helice": "Helix", "lamina": "Strand", "giro": "Turn/bend", "coil": "Coil"}


def leyenda_clases(color):
    """Los recuadros de la leyenda de las dos figuras por residuo (ss_map y ss_residues): las cuatro clases con su
    color ({clase: color}), y la blanca, coil, con un borde gris"""
    return [Patch(facecolor=color[k], label=NOMBRE_CLASE[k], linewidth=0.6,
                  edgecolor=estilo.GRIS_CLARO if color[k] == "white" else "none") for k in CLASES]


def columnas(ruta):
    """Nombres de las columnas de un .dat de cpptraj (la primera línea, sin '#Frame')"""
    with open(ruta) as f:
        return f.readline().lstrip("#").split()[1:]


############ RESUMEN ###########


def tramo_residuos(rs, pdb, nombres):
    """'A:58-64' (PDB) o 'GLY58-ALA64' (top)"""
    a, b = rs[0], rs[-1]
    if a in pdb and b in pdb:
        return pdb[a] if a == b else f"{pdb[a]}-{pdb[b].split(':', 1)[1]}"
    return f"{nombres[a]}{a}" if a == b else f"{nombres[a]}{a}-{nombres[b]}{b}"


def porcentajes(clases, js):
    """% de residuos de cada clase en cada frame (columnas js) -> {clase: array}"""
    sub = clases[:, js]
    return {k: 100.0 * (sub == i).mean(axis=1) for i, k in enumerate(CLASES)}


def deriva(serie):
    """Media de la segunda mitad − media de la primera (None con menos de 2 frames por mitad)"""
    m = len(serie) // 2
    return round(float(np.mean(serie[m:]) - np.mean(serie[:m])), 3) if m >= 2 else None


def resumen_grupo(clases, js, serie_rg):
    p = porcentajes(clases, js)
    d = {k: resumen_serie(p[k]) for k in CLASES}
    d["rg"] = resumen_serie(serie_rg) if serie_rg is not None else None
    d["deriva"] = {"helice": deriva(p["helice"]), "lamina": deriva(p["lamina"]),
                   "rg": deriva(serie_rg) if serie_rg is not None else None}
    return d, p


def tramos_cambio(antes, despues, tipo, con_ss, cadena_de, nombre_tramo):
    """Los tramos de residuos seguidos de la misma cadena cuya fracción de una clase (antes y despues: por residuo, en
    el orden de con_ss) cambia en CAMBIO o más en el mismo sentido: [{"tipo", "residuos", "tramo", "antes",
    "despues"}]. cadena_de: la cadena de cada residuo, nombre_tramo: el nombre de un tramo (tramo_residuos)"""
    columna = {r: j for j, r in enumerate(con_ss)}
    tramos, grupo = [], []
    for j, r in enumerate(con_ss + [None]):  # el None cierra el último grupo
        signo = 0 if r is None else (1 if despues[j] - antes[j] >= CAMBIO
                                      else -1 if antes[j] - despues[j] >= CAMBIO else 0)
        seguido = (grupo and r is not None and signo == grupo[-1][1] and r == grupo[-1][0] + 1
                   and cadena_de[r] == cadena_de[grupo[-1][0]])
        if grupo and not seguido:
            rs = [x[0] for x in grupo]
            js = [columna[x] for x in rs]
            tramos.append({"tipo": tipo, "residuos": rs, "tramo": nombre_tramo(rs),
                           "antes": round(float(antes[js].mean()), 3),
                           "despues": round(float(despues[js].mean()), 3)})
            grupo = []
        if signo:
            grupo.append((r, signo))
    return tramos


def por_tamano(tramos):
    """De más a menos residuos por cambio"""
    return sorted(tramos, key=lambda x: (-len(x["residuos"]) * abs(x["despues"] - x["antes"])))


############ LA ESTRUCTURA DE PARTIDA ###########
# El DSSP de la estructura de partida del build (el cristal o el modelo, con los H de tleap) o, sin ella, de la
# minimización: lo que se pierde o se gana desde el principio. Las dos mitades del tramo no lo ven si pasa en la
# equilibración o al empezar la producción (un tramo de pLDDT bajo de un modelo predicho que se deshace enseguida)


def dssp_partida(ap, archivo_top, nombres, con_ss, scratch):
    """(códigos de cpptraj de cada residuo de con_ss en la partida, "start" o "minimized", su fichero) o (None, por
    qué no). Con el top del sistema entero, si numera la proteína como el de la trayectoria (archivo_top)"""
    originales = [f for f in ap.busca_top() if not ap.es_top_stripeado(f)]
    if not originales:
        return None, "no topology of the whole system"
    top = originales[0]
    inicial, minimizada = ap.referencias_build(top_num_atoms(top))
    estructura, cual = (inicial, "start") if inicial else (minimizada, "minimized")
    if not estructura:
        return None, "neither the start structure of the build nor the minimization are here"
    etiquetas = residuos_top(top)
    if any(r > len(etiquetas) or etiquetas[r - 1] != nombres[r] for r in con_ss):
        return None, f"{top} does not number the protein as {archivo_top}"
    crudo = os.path.join(scratch, "secstruct_start.dat")
    ent = os.path.join(scratch, "secstruct_start.in")
    with open(ent, "w") as f:
        f.write(f"parm {top}\ntrajin {estructura}\nsecstruct SS0 :{indices_to_cpptraj_mask(con_ss)} out {crudo}\n"
                "run\nquit\n")
    if not run_cpptraj(ent, os.path.join(scratch, "secstruct_start.out"), check=False):
        return None, "cpptraj failed on it"
    cods = np.loadtxt(crudo, comments="#", usecols=range(1, len(con_ss) + 1), dtype=np.int8, ndmin=2)
    for ruta in (crudo, crudo + ".sum"):
        if os.path.exists(ruta):
            os.remove(ruta)
    if cods.shape != (1, len(con_ss)):
        return None, f"cpptraj gave DSSP for {cods.shape[1]} residues ({len(con_ss)} expected)"
    return (np.clip(cods[0], 0, 7), cual, os.path.basename(estructura)), None


def linea_resumen(d):
    rg_texto = f", Rg {d['rg']['media']:.2f} Å" if d.get("rg") else ""
    return f"helix {d['helice']['media']:.1f} %, strand {d['lamina']['media']:.1f} %{rg_texto}"


def main(argv=None):
    parser = argparse.ArgumentParser(description="Secondary structure (DSSP) and radius of gyration of the protein")
    trabajo.opciones_tramo(parser, stride=10, ayuda_stride="One frame out of N (default: 10)")
    args = parser.parse_args(argv)
    trabajo.comprobar(args)
    ctx = trabajo.Contexto("SECONDARY STRUCTURE AND RADIUS OF GYRATION", RESULTADOS, PLOTS)
    ap = ctx.ap

    ############### TOP, CADENAS Y TRAMO ################

    archivo_top = ap.busca_top_fulltraj(DEFAULT_STRIP_MASK)
    etiquetas_res = ap.leer_top(archivo_top)
    _, _, _, nombres, proteina = ap.clasificar_residuos(etiquetas_res, ranges=[], top=archivo_top)
    con_ss = [r for r in proteina if nombres[r] not in CAPS]
    if not con_ss:
        print("- No protein residues for DSSP.")
        sys.exit(1)
    cadenas, origen_cadenas = cadenas_proteina(archivo_top, proteina, nombres)
    for c in cadenas:
        c["con_ss"] = [r for r in c["residuos"] if nombres[r] not in CAPS]
    cadenas = [c for c in cadenas if c["con_ss"]]
    print(f"- {len(con_ss)} residues in {len(cadenas)} chain{'s' if len(cadenas) != 1 else ''} ("
          + ("chains of the PDB, from numbering.txt of the build" if origen_cadenas == "numbering"
             else "stretches joined by peptide bonds: a gap splits a chain") + ")")

    archivo_full = ap.busca_fulltraj()
    n_total, inicio, fin, tiempo_por_frame = ap.tramo_completa(archivo_full, args.tramo)
    print(f"- {archivo_full}: {n_total} frames. Range {args.tramo}: frames {inicio}-{fin}, one out of {args.stride}")

    scratch, plots = ctx.crear_carpetas()

    ############ CPPTRAJ: DSSP Y RADIO DE GIRO EN UNA PASADA ###########

    crudo_ss = os.path.join(scratch, "secstruct_raw.dat")
    crudo_rg = os.path.join(scratch, "rg_raw.dat")
    entrada = os.path.join(scratch, "secstruct.in")
    salida = os.path.join(scratch, "secstruct.out")
    lineas = [f"parm {archivo_top}", f"trajin {archivo_full} {inicio} {fin} {args.stride}",
              f"secstruct SS :{indices_to_cpptraj_mask(con_ss)} out {crudo_ss}",
              f"radgyr RG_protein (:{indices_to_cpptraj_mask(proteina)})&!@H= out {crudo_rg} nomax"]
    if len(cadenas) > 1:
        for c in cadenas:
            lineas.append(f"radgyr RG_{c['cadena']} (:{indices_to_cpptraj_mask(c['residuos'])})&!@H= "
                          f"out {crudo_rg} nomax")
    lineas += ["run", "quit"]
    with open(entrada, "w") as f:
        f.write("\n".join(lineas) + "\n")
    print("- DSSP and radius of gyration with cpptraj...")
    run_cpptraj(entrada, salida)

    # DSSP: frames x residuos, con las columnas en el orden de la máscara ('THR:1 GLU:2 ...')
    cabecera = columnas(crudo_ss)
    residuos_ss = [int(x.rsplit(":", 1)[1]) for x in cabecera]
    if residuos_ss != con_ss:
        print(f"- ERROR: cpptraj gave DSSP for {len(residuos_ss)} residues ({len(con_ss)} expected)")
        sys.exit(1)
    codigos = np.loadtxt(crudo_ss, comments="#", usecols=range(1, len(cabecera) + 1), dtype=np.int8, ndmin=2)
    codigos = np.clip(codigos, 0, 7)
    clases = CLASE[codigos]
    n_frames = codigos.shape[0]
    datos_rg = np.loadtxt(crudo_rg, comments="#", ndmin=2)
    nombres_rg = columnas(crudo_rg)
    rg = {nombre[3:]: datos_rg[:, i + 1] for i, nombre in enumerate(nombres_rg)}  # "RG_A" -> "A"
    for ruta in (crudo_ss, crudo_ss + ".sum", crudo_rg):  # .sum: el resumen por residuo que cpptraj escribe solo
        if os.path.exists(ruta):
            os.remove(ruta)
    tiempos = np.array([(inicio + i * args.stride) * tiempo_por_frame for i in range(n_frames)])
    print(f"- {n_frames} frames")

    ############ RESUMEN ###########

    columna = {r: j for j, r in enumerate(con_ss)}
    pdb = {}  # residuo -> 'A:12' (si se sabe)
    for c in cadenas:
        pdb.update(c["pdb"] or {})

    def nombre_tramo(rs):
        return tramo_residuos(rs, pdb, nombres)

    todo, por_tiempo = resumen_grupo(clases, list(range(len(con_ss))), rg.get("protein"))
    resumen = {"tramo": args.tramo, "inicio": inicio, "fin": fin, "stride": args.stride, "frames": n_frames,
               "tiempo_ns": [round(float(tiempos[0]), 4), round(float(tiempos[-1]), 4)] if n_frames else None,
               "cadenas_de": origen_cadenas, "cambio": CAMBIO,
               "proteina": dict(todo, residuos=len(con_ss)), "cadenas": [], "cambios": None}
    series_cadena = {}
    for c in cadenas:
        js = [columna[r] for r in c["con_ss"]]
        d, p = resumen_grupo(clases, js, rg.get(c["cadena"]) if len(cadenas) > 1 else rg.get("protein"))
        series_cadena[c["cadena"]] = p
        resumen["cadenas"].append(dict(d, cadena=c["cadena"], residuos=len(c["con_ss"]),
                                       tramo=nombre_tramo(c["con_ss"])))

    cadena_de = {r: c["cadena"] for c in cadenas for r in c["con_ss"]}

    # Fracción de cada clase por residuo, y en cada mitad para los cambios
    fraccion = {k: (clases == i).mean(axis=0) for i, k in enumerate(CLASES)}
    if n_frames >= MIN_FRAMES_CAMBIOS:
        mitad = n_frames // 2
        resumen["cambios"] = por_tamano([x for i, k in ((0, "helice"), (1, "lamina"))
                                         for x in tramos_cambio((clases[:mitad] == i).mean(axis=0),
                                                                (clases[mitad:] == i).mean(axis=0), k,
                                                                con_ss, cadena_de, nombre_tramo)])

    ############ LA ESTRUCTURA DE PARTIDA ###########

    ss0, sin_partida = dssp_partida(ap, archivo_top, nombres, con_ss, scratch)
    if ss0:
        codigos0, cual0, fichero0 = ss0
        clases0 = CLASE[codigos0]

        def pct0(rs):
            js = [columna[r] for r in rs]
            return {k: round(100.0 * float((clases0[js] == i).mean()), 1) for i, k in ((0, "helice"), (1, "lamina"))}
        resumen["partida"] = {
            "estructura": cual0, "fichero": fichero0, "dssp": "".join(LETRAS[codigos0]), "proteina": pct0(con_ss),
            "cadenas": [dict(pct0(c["con_ss"]), cadena=c["cadena"]) for c in cadenas],
            # los tramos cuya clase en la partida (0 o 1) y su fracción en la dinámica se apartan CAMBIO o más. Con
            # menos de MIN_FRAMES_CAMBIOS frames, como las mitades, no (con uno, cada residuo que parpadea era un
            # "cambio")
            "cambios": por_tamano([x for i, k in ((0, "helice"), (1, "lamina"))
                                   for x in tramos_cambio((clases0 == i).astype(float), fraccion[k], k,
                                                          con_ss, cadena_de, nombre_tramo)])
            if n_frames >= MIN_FRAMES_CAMBIOS else None, "frames": n_frames}
        # Si se parte de un modelo predicho: el pLDDT de cada tramo, y cuántos de los residuos que pierden hélice o
        # lámina la predicción ya daba como poco fiables (< PLDDT_BAJO)
        confianza = confianza_modelo()
        plddt = {r: confianza[pdb[r]] for r in con_ss if pdb.get(r) in confianza}
        if plddt and resumen["partida"]["cambios"] is not None:
            for x in resumen["partida"]["cambios"]:
                vs = [plddt[r] for r in x["residuos"] if r in plddt]
                x["plddt"] = round(sum(vs) / len(vs), 1) if vs else None
            perdidos = [r for x in resumen["partida"]["cambios"] if x["despues"] < x["antes"] for r in x["residuos"]
                        if r in plddt]
            resumen["partida"]["plddt"] = {"bajo": PLDDT_BAJO, "perdidos": len(perdidos),
                                           "perdidos_bajo": sum(1 for r in perdidos if plddt[r] < PLDDT_BAJO)}
    else:
        resumen["partida"] = None
        print(f"- No DSSP of the start structure: {sin_partida}")

    print(f"- Protein: {linea_resumen(todo)}")
    if len(cadenas) > 1:
        for d in resumen["cadenas"]:
            print(f"  - Chain {d['cadena']} ({d['tramo']}): {linea_resumen(d)}")
    if resumen["cambios"]:
        print(f"- Changes from the first half of the range to the second (>= {100 * CAMBIO:.0f} points):")
        for x in resumen["cambios"]:
            print(f"  - {x['tramo']}: {NOMBRE_CLASE[x['tipo']].lower()} {100 * x['antes']:.0f} % -> "
                  f"{100 * x['despues']:.0f} %")
    elif resumen["cambios"] is not None:
        print(f"- No residue changes its helix or strand content by {100 * CAMBIO:.0f} points or more between the two "
              "halves of the range")
    if resumen["partida"]:
        p0 = resumen["partida"]
        print(f"- {'Start structure of the build' if p0['estructura'] == 'start' else 'Minimization'} "
              f"({p0['fichero']}): helix {p0['proteina']['helice']:.1f} %, strand {p0['proteina']['lamina']:.1f} %")
        if p0["cambios"]:
            print(f"- Changes from the start to the dynamics (>= {100 * CAMBIO:.0f} points):")
            for x in p0["cambios"][:MAX_CAMBIOS_LOG]:
                print(f"  - {x['tramo']}: {NOMBRE_CLASE[x['tipo']].lower()} {100 * x['antes']:.0f} % -> "
                      f"{100 * x['despues']:.0f} %"
                      + (f" (pLDDT {x['plddt']:.0f})" if x.get("plddt") is not None else ""))
            if len(p0["cambios"]) > MAX_CAMBIOS_LOG:
                print(f"  - ... and {len(p0['cambios']) - MAX_CAMBIOS_LOG} more (summary.json)")
            if p0.get("plddt") and p0["plddt"]["perdidos"]:
                q = p0["plddt"]
                print(f"- Of the {q['perdidos']} residues that lose helix or strand, {q['perdidos_bajo']} have "
                      f"pLDDT < {q['bajo']} in the predicted model (not reliable there)")
        elif p0["cambios"] is None:
            print(f"- Too few frames ({n_frames}, fewer than {MIN_FRAMES_CAMBIOS}) to compare each residue with the "
                  "start")
        else:
            print(f"- No residue has {100 * CAMBIO:.0f} points more or less helix or strand in the dynamics than in "
                  "the start structure")

    ############ FICHEROS ###########

    with open(os.path.join(scratch, "residues.dat"), "w") as f:
        f.write("# Fraction of the frames in each DSSP class: helix = H+G+I, strand = E+B, turn = T+S\n")
        f.write("# residue  name  pdb  chain  helix  strand  turn  coil   H  G  I  E  B  T  S\n")
        for j, r in enumerate(con_ss):
            por_codigo = [(codigos[:, j] == k).mean() for k in (4, 3, 5, 1, 2, 6, 7)]
            f.write(f"{r:6d} {nombres[r]:>5} {pdb.get(r, '-'):>8} {cadena_de[r]:>3} "
                    + " ".join(f"{fraccion[k][j]:6.3f}" for k in CLASES) + "  "
                    + " ".join(f"{x:5.3f}" for x in por_codigo) + "\n")
    with open(os.path.join(scratch, "time.dat"), "w") as f:
        nombres_col = [f"{k}_protein" for k in ("helix", "strand", "turn")]
        if len(cadenas) > 1:
            nombres_col += [f"{k}_{c}" for c in series_cadena for k in ("helix", "strand", "turn")]
        f.write("# % of the residues in each class\n# time_ns " + " ".join(nombres_col) + "\n")
        series = [por_tiempo[k] for k in ("helice", "lamina", "giro")]
        if len(cadenas) > 1:
            series += [p[k] for p in series_cadena.values() for k in ("helice", "lamina", "giro")]
        for i, t in enumerate(tiempos):
            f.write(f"{t:12.4f} " + " ".join(f"{s[i]:7.2f}" for s in series) + "\n")
    with open(os.path.join(scratch, "dssp.txt"), "w") as f:
        f.write("# DSSP of each frame, one letter per residue (H alpha, G 3-10, I pi, E strand, B bridge, T turn, "
                "S bend, - none)\n")
        f.write(f"# residues: {indices_to_cpptraj_mask(con_ss)} (topology numbering)\n")
        letras = LETRAS[codigos]
        for i, t in enumerate(tiempos):
            f.write(f"{t:12.4f} {''.join(letras[i])}\n")
    with open(os.path.join(scratch, "rg.dat"), "w") as f:
        f.write("# Radius of gyration of the heavy atoms (A, not mass-weighted)\n# time_ns "
                + " ".join(rg) + "\n")
        for i, t in enumerate(tiempos):
            f.write(f"{t:12.4f} " + " ".join(f"{v[i]:9.3f}" for v in rg.values()) + "\n")
    with open(os.path.join(scratch, "summary.json"), "w") as f:
        json.dump(resumen, f, indent=1)

    guardar_meta(scratch, "secstruct", archivo_full, inicio, fin, args.stride, tiempo_por_frame,
                 {"tramo": args.tramo, "cadenas": origen_cadenas})

    ############ PLOTS ###########

    print("- Making plots...")
    estilo.aplicar()
    COLOR = {"helice": estilo.color(0), "lamina": estilo.color(1), "giro": estilo.color(2), "coil": "white"}
    inicios_cadena = [c["con_ss"][0] for c in cadenas[1:]]

    # Mapa: residuo x tiempo, un color por clase (como los de VMD o los de DSSP)
    n_res = len(con_ss)
    cols = np.unique(np.linspace(0, n_frames - 1, min(n_frames, MAX_COLUMNAS_MAPA)).round().astype(int))
    alto = min(6.0, max(estilo.ALTO, 1.2 + n_res / 220))
    fig, ax = estilo.figura(estilo.DOS_COLUMNAS, alto)
    mapa = ListedColormap([COLOR[k] for k in CLASES])
    # Cada columna centrada en su tiempo (media columna a cada lado)
    paso = (tiempos[cols[-1]] - tiempos[cols[0]]) / (len(cols) - 1) if len(cols) > 1 else (tiempo_por_frame or 1.0)
    ax.imshow(clases[cols].T, aspect="auto", origin="lower", interpolation="nearest", cmap=mapa, vmin=-0.5,
              vmax=3.5, extent=[tiempos[cols[0]] - paso / 2, tiempos[cols[-1]] + paso / 2, -0.5, n_res - 0.5],
              rasterized=True)
    # Marcas en números de residuo redondos (las filas son los residuos con DSSP, sin los caps)
    redondos = MaxNLocator(nbins=8, integer=True).tick_values(con_ss[0], con_ss[-1])
    ax.set_yticks([columna[int(r)] for r in redondos if int(r) in columna])
    estilo.eje_residuo_pdb(ax, "y", {r: nombres[r] for r in con_ss}, de_posicion=dict(enumerate(con_ss)))
    for r in inicios_cadena:
        ax.axhline(columna[r] - 0.5, color=estilo.NEGRO, linewidth=0.6)
    if len(cadenas) > 1:
        for c in cadenas:
            medio = (columna[c["con_ss"][0]] + columna[c["con_ss"][-1]]) / 2
            ax.text(1.005, medio, c["cadena"], transform=ax.get_yaxis_transform(), va="center", fontsize=7,
                    color=estilo.NEGRO)
    estilo.eje_tiempo(ax)
    ax.legend(handles=leyenda_clases(COLOR), loc="lower right", bbox_to_anchor=(1.0, 1.0), ncol=4,
              borderaxespad=0.2)
    estilo.guardar(fig, os.path.join(plots, "ss_map"))

    # Fracción de cada clase por residuo (áreas apiladas), cadenas separadas como en el RMSF
    fig, ax = estilo.figura(estilo.DOS_COLUMNAS, 2.4)
    x = np.array(con_ss)
    abajo = np.zeros(n_res)
    # una barra por residuo: en un hueco (caps, residuos que faltan) no se pinta nada, y lo que queda en blanco de una
    # barra es coil (la leyenda lo dice)
    for k in CLASES[:3]:
        ax.bar(x, 100 * fraccion[k], width=1.0, bottom=abajo, color=COLOR[k], linewidth=0, rasterized=n_res > 300)
        abajo = abajo + 100 * fraccion[k]
    for r in inicios_cadena:
        ax.axvline(r - 0.5, color=estilo.GRIS, linestyle=(0, (2, 2)), linewidth=0.7, zorder=3)
    if len(cadenas) > 1:
        for c in cadenas:
            ax.text((c["con_ss"][0] + c["con_ss"][-1]) / 2, 1.01, f"Chain {c['cadena']}",
                    transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=7, color=estilo.NEGRO)
    ax.set_xlim(x[0] - 0.5, x[-1] + 0.5)
    ax.set_ylim(0, 100)
    ax.set_ylabel("Frames (%)")
    estilo.enteros(ax, "x")
    estilo.eje_residuo_pdb(ax, "x", {r: nombres[r] for r in con_ss})
    ax.legend(handles=leyenda_clases(COLOR), loc="upper left", bbox_to_anchor=(1.0, 1.0))
    estilo.guardar(fig, os.path.join(plots, "ss_residues"))

    # % de hélice y de lámina de toda la proteína en el tiempo
    fig, ax = estilo.figura(estilo.UNA_COLUMNA)
    for i, k in enumerate(("helice", "lamina")):
        estilo.serie_temporal(ax, tiempos, por_tiempo[k], i, NOMBRE_CLASE[k], alfa=0.2)
    estilo.eje_tiempo(ax)
    ax.set_ylabel("Residues (%)")
    ax.set_ylim(bottom=0)
    estilo.leyenda_arriba(ax)
    estilo.guardar(fig, os.path.join(plots, "ss_time"))

    # Radio de giro: la proteína y, si hay varias (hasta 5), cada cadena
    fig, ax = estilo.figura(estilo.UNA_COLUMNA if len(rg) <= 2 else estilo.DOS_COLUMNAS)
    for i, (nombre, serie) in enumerate(rg.items()):
        if i > 5:
            break
        estilo.serie_temporal(ax, tiempos, serie, i, "Protein" if nombre == "protein" else f"Chain {nombre}",
                              alfa=0.15 if len(rg) > 1 else 0.25)
    estilo.eje_tiempo(ax)
    ax.set_ylabel("Radius of gyration (Å)")
    estilo.leyenda(ax, loc="upper left", bbox_to_anchor=(1.0, 1.0))
    estilo.guardar(fig, os.path.join(plots, "rg"))

    ctx.terminar()


if __name__ == "__main__":
    main()
