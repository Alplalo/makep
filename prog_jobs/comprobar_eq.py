# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Comprobación de la equilibración (sub_eq.sh de makep replicas, en el nodo tras eq_press): lo que no debería pasar a la
producción, que va encadenada con afterok y en agua corre en NVT (con la densidad de eq_press):

- Las restricciones posicionales de cada paso: los átomos de cada grupo que dice la salida de pmemd ("Number of atoms in
  this group") son los que pide su entrada (las líneas ATOM). Comprueba la entrada de grupos con el pmemd de verdad
- eq_press en meseta: la densidad de la segunda mitad de sus últimos 2 ns no se aparta más de un 0,5 % de la de la
  primera mitad (con membrana solo aviso: la producción sigue en NPT), y la temperatura media a menos de 3 K de temp0
- La estructura frente a la minimización (comprobar_min): anillos atravesados, centros quirales invertidos, cis/trans
  y el núcleo de los clusters (los metales de un mismo residuo que se juntan o se separan)
- El RMSD de los CA de la proteína frente a la minimización (solo se apunta; aviso si pasa de 3 Å)
- Cada ligando y cada ion metálico del cristal frente a la minimización, con los CA de su bolsillo superpuestos: aviso
  si se ha ido de su sitio (RMSD de sus pesados > 2 Å) al soltar las restricciones (un ligando de Kd mM, un cofactor
  trasplantado, un Mg2+ sin sus aguas)
- Los pasos que pmemd.cuda paró (la caja cambió demasiado) y sub_eq.sh siguió desde su restart (seguir_paso.py):
  una nota, y la meseta de eq_press con todos sus trozos

    python comprobar_eq.py --top x.parm7 --min x_min2.rst --name x --steps eq_heat eq_step2 eq_step3 eq_press

Escribe eq_check.json y acaba con PROBLEMAS (3) si encuentra algo (1: Python no ha podido; sub_eq.sh los distingue).
"""

import argparse
import json
import math
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import comprobar_min  # noqa: E402
from restricciones import leer_coordenadas, NO_LIGANDOS  # noqa: E402
from topologia import Top, lipidos_de, proteina_de  # noqa: E402
from sistema_utils import AMINOACIDOS  # noqa: E402
from utils import (AGUAS, Z_METALES, partes_salida, unir_partes, numeracion_proyecto, etiqueta_pdb,  # noqa: E402
                   valor_namelist, comprobar_huella_in, leer_json, kabsch)

FICHERO = "eq_check.json"
PROBLEMAS = 3
VENTANA_PS = 2000.0     # la meseta se mira en los últimos 2 ns de eq_press
MIN_PS = 500.0          # con menos de esto (o de MIN_REGISTROS energías) no se juzga: un eq_press de prueba
MIN_REGISTROS = 20
DERIVA_DENSIDAD = 0.005  # 0,5 %
# Con membrana, la deriva del área de la caja en xy (con ella, la del área por lípido) en la misma ventana: un aviso,
# no para nada (primero el control de la deriva; alargar eq_press solo si se pide). 1 %: propuesto
DERIVA_AREA = 0.01
MIN_FRAMES_AREA = 10
DESVIO_T = 3.0           # K
RMSD_AVISO = 3.0         # Å
# Un ligando o un ion metálico en su sitio, como lo dice el job ligand (ligand.CONTACTO y ligand.EN_SITIO): los residuos
# con un átomo pesado a <= CONTACTO_SITIO Å de los suyos en la minimización, y se
# ha ido si al final de eq_press sigue tocando menos de EN_SITIO de ellos. Antes un RMSD de más de SITIO_AVISO ya era
# una salida: en 4DST, 9LI con 3,6 Å "left its site" con 8 de sus 12 contactos
CONTACTO_SITIO = 4.5     # Å
EN_SITIO = 0.25
SITIO_AVISO = 2.0        # Å: con más RMSD que esto frente a la minimización y en su sitio, ha cambiado de pose
BOLSILLO = 10.0          # Å: los residuos de proteína a menos de esto de un ligando son su bolsillo (sus CA se superponen)
BOLSILLO_CA = 6          # con menos CA en el bolsillo (casi en línea: la rotación no queda definida), todos los CA
RE_REGISTRO = re.compile(r"NSTEP\s*=\s*\d+\s+TIME\(PS\)\s*=\s*([-\d.]+)\s+TEMP\(K\)\s*=\s*([-\d.]+)")
RE_DENSIDAD = re.compile(r"Density\s*=\s*([-\d.]+)")
RE_GRUPO_SALIDA = re.compile(r"Number of atoms in this group\s*=\s*(\d+)")


def energias(ruta):
    """[(ps, K, densidad o None)] de la salida de sander/pmemd, sin las medias y fluctuaciones del final. Con los
    trozos de un paso que pmemd.cuda paró y sub_eq.sh siguió (<x>_part1.o...), los de todos seguidos"""
    return unir_partes([_energias(r) for r in partes_salida(ruta)])


def _energias(ruta):
    res = []
    with open(ruta, errors="replace") as f:
        for linea in f:
            if "A V E R A G E S" in linea:
                break
            m = RE_REGISTRO.search(linea)
            if m:
                res.append([float(m.group(1)), float(m.group(2)), None])
                continue
            m = RE_DENSIDAD.search(linea)
            if m and res and res[-1][2] is None:
                res[-1][2] = float(m.group(1))
    return [tuple(x) for x in res]


def grupos_entrada(ruta):
    """Los átomos de cada grupo de restricciones de la entrada (tras &end: título, peso, líneas ATOM a b ..., END)"""
    with open(ruta, errors="replace") as f:
        lineas = f.read().splitlines()
    try:
        i = next(k for k, x in enumerate(lineas) if x.strip().lower() == "&end")
    except StopIteration:
        return []
    grupos, actual = [], None
    for x in lineas[i + 1:]:
        p = x.split()
        if p and p[0].upper() == "ATOM":
            n = [int(v) for v in p[1:]]
            actual = (actual or 0) + sum(b - a + 1 for a, b in zip(n[0::2], n[1::2]))
        elif p and p[0].upper() == "END":
            if actual is not None:
                grupos.append(actual)
            actual = None
    return grupos


def grupos_salida(ruta):
    with open(ruta, errors="replace") as f:
        return [int(x) for x in RE_GRUPO_SALIDA.findall(f.read())]


def meseta(registros, temp0):
    """{"ps", "densidad", "deriva", "temperatura", "desvio"} de los últimos VENTANA_PS de eq_press, o None si es corto"""
    if len(registros) < MIN_REGISTROS or registros[-1][0] - registros[0][0] < MIN_PS:
        return None
    fin = registros[-1][0]
    ventana = [r for r in registros if r[0] >= fin - VENTANA_PS]
    if len(ventana) < MIN_REGISTROS:
        ventana = registros[len(registros) // 2:]
    res = {"ps": round(ventana[-1][0] - ventana[0][0], 1)}
    t = sum(r[1] for r in ventana) / len(ventana)
    res.update(temperatura=round(t, 2), desvio=round(t - temp0, 2) if temp0 is not None else None)
    dens = [r[2] for r in ventana if r[2] is not None]
    if len(dens) >= MIN_REGISTROS:
        mitad = len(dens) // 2
        a, b = sum(dens[:mitad]) / mitad, sum(dens[mitad:]) / (len(dens) - mitad)
        res.update(densidad=round(b, 5), deriva=round((b - a) / a, 5))
    return res


def deriva_area(ruta):
    """{"ps", "area", "deriva"} del área de la caja en xy (a·b de cell_lengths, Å²) en la última VENTANA_PS de la
    trayectoria de eq_press: la media de su segunda mitad frente a la de la primera. None sin caja o con pocos frames"""
    try:
        from utils import netcdf_variables
        v = netcdf_variables(ruta)
        area = [float(c[0]) * float(c[1]) for c in v["cell_lengths"]]
        tiempos = [float(x) for x in v["time"]] if "time" in v else []
    except (OSError, ValueError, KeyError, ImportError, IndexError):
        return None
    if len(tiempos) == len(area) and tiempos:
        ventana = [a for a, t in zip(area, tiempos) if t >= tiempos[-1] - VENTANA_PS]
        ps = min(VENTANA_PS, tiempos[-1] - tiempos[0])
    else:
        ventana, ps = area[len(area) // 2:], None
    if len(ventana) < MIN_FRAMES_AREA:
        return None
    mitad = len(ventana) // 2
    a, b = sum(ventana[:mitad]) / mitad, sum(ventana[mitad:]) / (len(ventana) - mitad)
    return {"ps": round(ps, 1) if ps is not None else None, "area": round(b, 1), "deriva": round((b - a) / a, 5)}


def rmsd_ca(top, ref, fin):
    """RMSD (Å) de los CA de la proteína tras superponerlos (Kabsch, numpy), o None"""
    try:
        import numpy as np
    except ImportError:
        return None
    ca = [i for r, nombre in enumerate(top.residuos) if nombre in AMINOACIDOS
          for i in top.atomos(r) if top.nombres[i] == "CA"]
    if len(ca) < 3:
        return None
    p, q = np.array([ref[i] for i in ca]), np.array([fin[i] for i in ca])
    p, q = p - p.mean(axis=0), q - q.mean(axis=0)
    u, s, vt = np.linalg.svd(p.T @ q)
    d = np.sign(np.linalg.det(u @ vt))
    s[-1] *= d
    e = (p ** 2).sum() + (q ** 2).sum() - 2 * s.sum()
    return round(math.sqrt(max(e, 0.0) / len(ca)), 2)


def _kabsch(p, q):
    """(R, cp, cq): la rotación que lleva q (centrado en cq) sobre p (centrado en cp), numpy"""
    cq, giro, cp = kabsch(q, p)
    return giro, cp, cq


def sitios_movidos(top, ref, fin, numeracion=None):
    """[{"residuo": 'MG A:203', "rmsd", "centro", "atomos"}] de cada ligando (los pesados de lo que no es proteína,
    agua, ion alcalino, haluro ni membrana) y cada ion metálico: su RMSD frente a la minimización (sin reajustarlo,
    tras superponer los CA de su bolsillo, los residuos de proteína a BOLSILLO de él; con menos de BOLSILLO_CA, todos) y lo
    que se ha movido su centro. Sin imagen periódica: las entradas de la eq no llevan iwrap. None sin numpy"""
    try:
        import numpy as np
    except ImportError:
        return None
    ref, fin = np.asarray(ref, dtype=float), np.asarray(fin, dtype=float)
    proteina = [r for r, n in enumerate(top.residuos) if n in AMINOACIDOS]
    ca = {r: i for r in proteina for i in top.atomos(r) if top.nombres[i] == "CA"}
    if len(ca) < 3:
        return None
    pesados = [(r, i) for r in proteina for i in top.atomos(r) if top.z[i] > 1]
    x_prot = ref[[i for _, i in pesados]]
    res = []
    lipidos = lipidos_de(top)
    de_proteina = proteina_de(top)
    # lo que puede tocar un ligando (su sitio): todo menos el agua y los iones de la disolución (un átomo y no metal)
    vecinos = [(r, i) for r, nombre in enumerate(top.residuos) if nombre not in AGUAS
               and not (len(top.atomos(r)) == 1 and top.z[top.atomos(r)[0]] not in Z_METALES)
               for i in top.atomos(r) if top.z[i] > 1]
    res_vecino = np.array([r for r, _ in vecinos])
    x_ref_v, x_fin_v = ref[[i for _, i in vecinos]], fin[[i for _, i in vecinos]]

    def tocan(x_vecinos, x_lig, propio):
        """Los residuos (sin el propio) con un pesado a <= CONTACTO_SITIO Å de un pesado del ligando"""
        d2 = ((x_vecinos[:, None, :] - x_lig[None, :, :]) ** 2).sum(axis=2).min(axis=1)
        return {int(r) for r in res_vecino[d2 <= CONTACTO_SITIO ** 2]} - {propio}

    for r, nombre in enumerate(top.residuos):
        atomos = [i for i in top.atomos(r) if top.z[i] > 1]
        ion = len(list(top.atomos(r))) == 1 and atomos and top.z[atomos[0]] in Z_METALES
        if not atomos or not ion and (r in de_proteina or nombre in AMINOACIDOS or nombre in lipidos
                                      or nombre in AGUAS or nombre in NO_LIGANDOS):
            continue
        d2 = ((x_prot[:, None, :] - ref[atomos][None, :, :]) ** 2).sum(axis=2).min(axis=1)
        cerca = sorted({pesados[k][0] for k in np.nonzero(d2 <= BOLSILLO ** 2)[0]} & set(ca))
        cas = [ca[x] for x in cerca] if len(cerca) >= BOLSILLO_CA else list(ca.values())
        rot, cp, cq = _kabsch(ref[cas], fin[cas])
        movido = (fin[atomos] - cq) @ rot + cp
        rmsd = float(np.sqrt(((movido - ref[atomos]) ** 2).sum(axis=1).mean()))
        centro = float(np.sqrt(((movido.mean(axis=0) - ref[atomos].mean(axis=0)) ** 2).sum()))
        sitio = tocan(x_ref_v, ref[atomos], r)
        siguen = sitio & tocan(x_fin_v, fin[atomos], r)
        res.append({"residuo": etiqueta_pdb(nombre, r + 1, numeracion or {}), "rmsd": round(rmsd, 2),
                    "centro": round(centro, 2), "atomos": len(atomos), "contactos": len(sitio),
                    "siguen": len(siguen)})
    return res


def fuera_del_sitio(x):
    """Un ligando o ion de sitios_movidos se ha ido de su sitio: sigue tocando menos de EN_SITIO de los residuos que
    tocaba en la minimización (el criterio del job ligand). Sin ninguno entonces no estaba en un sitio: no se juzga"""
    return bool(x.get("contactos")) and x["siguen"] < EN_SITIO * x["contactos"]


def juzgar_sitios(sitios):
    """(fuera, pose, avisos) de los ligandos e iones de sitios_movidos: los que se han ido de su sitio
    (fuera_del_sitio), los que siguen en él con otra pose (más de SITIO_AVISO de RMSD) y el aviso de cada uno"""
    fuera = [x["residuo"] for x in sitios if fuera_del_sitio(x)]
    pose = [x["residuo"] for x in sitios if not fuera_del_sitio(x) and x["rmsd"] > SITIO_AVISO]
    avisos = []
    for x in sitios:
        movido = (f"RMSD {x['rmsd']:.1f} Å of its {x['atomos']} heavy atoms (its centre moved {x['centro']:.1f} Å) "
                  "from the minimized structure, with the CA of its pocket superposed")
        contactos = (f"{x['siguen']} of the {x['contactos']} residues within {CONTACTO_SITIO:g} Å of it in the "
                     "minimized structure")
        if fuera_del_sitio(x):
            avisos.append(f"{x['residuo']} left its site during the equilibration: it touches {contactos} (less "
                          f"than {100 * EN_SITIO:g} %, as the ligand analysis counts it), {movido}. Look at it "
                          "before the production (a weak ligand can leave, or a metal ion without its waters)")
        elif x["rmsd"] > SITIO_AVISO and not x.get("contactos"):
            avisos.append(f"{x['residuo']} changed its pose during the equilibration: {movido}. It touched no "
                          f"residue within {CONTACTO_SITIO:g} Å in the minimized structure. Look at it before the "
                          "production")
        elif x["rmsd"] > SITIO_AVISO:
            avisos.append(f"{x['residuo']} changed its pose in its site during the equilibration: {movido}. It "
                          f"still touches {contactos}. Look at it before the production")
    return fuera, pose, avisos


def comprobar(top_ruta, minimizada, nombre, pasos, carpeta=".", proyecto=None):
    """eq_check.json de la equilibración de carpeta. proyecto: la carpeta de la réplica (la del envío: sub_eq.sh corre
    en el scratch), para la numeración del PDB del build (numbering.txt)"""
    res = {"ok": True, "problemas": [], "avisos": [], "pasos": pasos, "grupos": {}}
    for paso in pasos:
        entrada, salida = os.path.join(carpeta, f"{paso}.in"), os.path.join(carpeta, f"{nombre}_{paso}.o")
        if not os.path.isfile(entrada) or not os.path.isfile(salida):
            continue
        pedidos, hechos = grupos_entrada(entrada), grupos_salida(salida)
        if not pedidos:
            continue
        res["grupos"][paso] = {"pedidos": pedidos, "salida": hechos}
        if not hechos:
            res["avisos"].append(f"{paso}: the output does not say how many atoms each restraint group has")
        elif hechos != pedidos:
            res["problemas"].append(f"{paso}: restraint groups with {', '.join(map(str, hechos))} atoms in the output, "
                                    f"{', '.join(map(str, pedidos))} in {paso}.in (pmemd did not read the groups as "
                                    "written)")
    press_in, press_o = os.path.join(carpeta, "eq_press.in"), os.path.join(carpeta, f"{nombre}_eq_press.o")
    temp0, membrana = None, False
    if os.path.isfile(press_in):
        with open(press_in, errors="replace") as f:
            texto = f.read()
        temp0 = valor_namelist(texto, "temp0")
        membrana = valor_namelist(texto, "ntp", entero=True) in (2, 3, 4)
    if os.path.isfile(press_o):
        m = meseta(energias(press_o), temp0)
        res["meseta"] = m
        if m is None:
            res["avisos"].append(f"eq_press is too short to judge its density and temperature (< {MIN_PS:g} ps)")
        else:
            if m.get("desvio") is not None and abs(m["desvio"]) > DESVIO_T:
                res["problemas"].append(f"eq_press: mean temperature {m['temperatura']:.1f} K over its last "
                                        f"{m['ps']:g} ps, {temp0:g} K asked for")
            if m.get("deriva") is not None and abs(m["deriva"]) > DERIVA_DENSIDAD:
                texto = (f"eq_press: the density still drifts {100 * m['deriva']:+.2f} % over its last {m['ps']:g} ps "
                         f"(more than {100 * DERIVA_DENSIDAD:g} %)")
                if membrana:  # la producción con membrana sigue en NPT
                    res["avisos"].append(texto + ": the production is NPT and goes on equilibrating it")
                else:
                    res["problemas"].append(
                        texto + ": the production is NVT at the box of eq_press. To make eq_press longer: copy the .in "
                        "files of this eq/ folder (eq_heat.in, eq_step*.in, eq_press.in) to the folder where makep "
                        "replicas runs, raise nstlim in its eq_press.in and makep replicas --redo <replica> (--redo "
                        "writes new ones if they are not there)")
    if membrana:  # el área de la caja en xy: la producción es NPT y la sigue equilibrando, pero se dice
        d = deriva_area(os.path.join(carpeta, f"{nombre}_eq_press.x"))
        if d:
            res["deriva_area"] = d
            if abs(d["deriva"]) > DERIVA_AREA:
                res["avisos"].append(
                    f"eq_press: the area of the box in xy (the area per lipid) still drifts {100 * d['deriva']:+.2f} % "
                    + (f"over its last {d['ps']:g} ps " if d.get("ps") else "")
                    + f"(more than {100 * DERIVA_AREA:g} %): the membrane is not equilibrated yet. The production is "
                    "NPT and goes on equilibrating it. For a longer eq_press: copy the .in files of this eq/ folder to "
                    "the folder where makep replicas runs, raise nstlim in its eq_press.in and makep replicas --redo")
    for paso in pasos:  # los pasos que pmemd.cuda paró y siguieron desde su restart (seguir_paso.py)
        salida = os.path.join(carpeta, f"{nombre}_{paso}.o")
        trozos = len([f for f in partes_salida(salida) if f != salida])
        if trozos > 0:
            res.setdefault("continuados", {})[paso] = trozos
            res["avisos"].append(f"{paso} went on {'once' if trozos == 1 else f'{trozos} times'} from its last restart "
                                 "(pmemd.cuda stopped: the box changed too much)")
    final = os.path.join(carpeta, f"{nombre}_eq_press.rst")
    if os.path.isfile(final) and os.path.isfile(minimizada):
        top = Top(top_ruta)
        ref, fin = leer_coordenadas(minimizada), leer_coordenadas(final)
        res["rmsd_ca"] = rmsd_ca(top, ref, fin)
        if res["rmsd_ca"] is not None and res["rmsd_ca"] > RMSD_AVISO:
            res["avisos"].append(f"CA RMSD of {res['rmsd_ca']:g} Å from the minimized structure (a domain or a tail "
                                 "that moves?)")
        sitios = sitios_movidos(top, ref, fin, numeracion_proyecto(proyecto or carpeta))
        if sitios is not None:
            res["sitios"] = sitios
            res["fuera"], res["pose"], avisos = juzgar_sitios(sitios)
            res["avisos"] += avisos
        estructura = comprobar_min.comprobar(top_ruta, minimizada, final)
        res["estructura"] = estructura
        if not estructura["ok"]:
            res["problemas"].append("the structure after eq_press has " + ", ".join(
                t for t, n in (("rings pierced by a bond", len(estructura["anillos"])),
                               ("chiral centres inverted", len(estructura["quirales"])),
                               ("cis/trans flips", len(estructura["isomeros"])),
                               ("cluster cores deformed (" + ", ".join(
                                   f"{x['atomos'][0]}-{x['atomos'][1].split('@')[1]} {x['antes']:.2f} -> "
                                   f"{x['despues']:.2f} Å" for x in estructura.get("nucleos", [])[:6]) + ")",
                                len(estructura.get("nucleos", [])))) if n)
                + " with respect to the minimization")
    res["ok"] = not res["problemas"]
    return res


def lineas_informe(res):
    """El resumen para el log (y para makep replicas / status)"""
    m = res.get("meseta") or {}
    datos = ", ".join(x for x in (
        f"T {m['temperatura']:.1f} K" if m.get("temperatura") is not None else "",
        f"density {m['densidad']:.4f} g/cm3 ({100 * m['deriva']:+.2f} % in its last {m['ps']:g} ps)"
        if m.get("densidad") is not None else "",
        f"CA RMSD {res['rmsd_ca']:g} Å from the minimization" if res.get("rmsd_ca") is not None else "",
        f"restraint groups as written in {len(res.get('grupos') or {})} steps" if res.get("grupos") else "") if x)
    if res["ok"]:
        lin = ["Equilibration check: ok" + (f" ({datos})" if datos else "")]
    else:
        lin = ["ERROR: the equilibration has problems (eq_check.json):"] + [f"  {x}" for x in res["problemas"]]
        lin += ["  The production is not started. To go on anyway: makep prod ... --ignore-eq-check"]
    lin += [f"  note: {x}" for x in res["avisos"]]
    return lin


def leer(carpeta="."):
    """eq_check.json de una carpeta (o None)"""
    return leer_json(os.path.join(carpeta, FICHERO))


def main(argv=None):
    p = argparse.ArgumentParser(description="Check of the equilibration: restraint groups, density and temperature "
                                            "of eq_press, structure and RMSD against the minimization")
    p.add_argument("--top", required=True)
    p.add_argument("--min", help="Minimized structure (the start of the equilibration)")
    p.add_argument("--name", help="Prefix of the outputs (<name>_eq_press.o, .rst)")
    p.add_argument("--steps", nargs="+", required=True, help="Steps in order (eq_heat ... eq_press)")
    p.add_argument("--out", default=FICHERO)
    p.add_argument("--project", default=os.environ.get("SLURM_SUBMIT_DIR", "."),
                   help="Folder of the replica, for the PDB numbering of the build (default: the submit folder)")
    p.add_argument("--check-inputs", action="store_true",
                   help="Before the equilibration (sub_eq.sh): only that the <step>.in were written for this topology "
                        "(their restraint groups are atom numbers)")
    args = p.parse_args(argv)
    if args.check_inputs:
        errores = comprobar_huella_in(args.top, [f"{x}.in" for x in args.steps])
        for e in errores:
            print(f"ERROR: {e}")
        return 1 if errores else 0
    if not args.min or not args.name:
        p.error("--min and --name are needed (except with --check-inputs)")
    res = comprobar(args.top, args.min, args.name, args.steps, proyecto=args.project)
    with open(args.out, "w") as f:
        json.dump(res, f, indent=1)
    print("\n".join(lineas_informe(res)))
    return 0 if res["ok"] else PROBLEMAS


if __name__ == "__main__":
    sys.exit(main())
