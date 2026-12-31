#!/usr/bin/env python3
# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
makep system derive: un proyecto HIJO desde un proyecto PADRE ya equilibrado, con un ligando cambiado por otro. En el
portal, sin cola: lee los restarts del padre sin Amber (derivacion.leer_restart).

    makep system derive --from ../finasteride --export-frame          # el frame de r1 como PDB, para el docking
    mkdir dutasteride && cd dutasteride
    makep system derive --from ../finasteride --replace-ligand NDX DUA --pose dua_pose.pdb
    makep system build -q cpu        # los parámetros de DUA y la topología del hijo (sin solvatar)
    makep system verify              # el entorno sin cambios, la caja, la carga...
    makep replicas -n 3 -q gpu       # r1 <- r1 del padre...: minimización localizada, relajación y producción

El padre no se toca: de él se copian a 00_source/parent/ la topología, el restart de cada réplica y lo que dice cómo
se montó. Aquí se escribe la propuesta del hijo (01_build/system.conf con [derive], el PDB del padre con el ligando
nuevo en el sitio del viejo y derive.json); la topología la hace makep system build.
"""

import argparse
import glob
import math
import os
import re
import shutil
import sys
import urllib.request

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from modulos.config import JOBS_PATH, PRIORIDADES_REF  # noqa: E402
from modulos.cli import Formato  # noqa: E402
from modulos import proyecto, flujo  # noqa: E402
from modulos.proyecto import BUILD, SOURCE  # noqa: E402

sys.path.insert(0, JOBS_PATH)
import sistema_utils as su  # noqa: E402
import derivacion as dv  # noqa: E402
from utils import (EXT_RESTART, sha256_fichero as sha256, leer_numeracion, ruta_compat, tiempo_restart,  # noqa: E402
                   escribir_json, leer_sistema,
                   paso_amber_acabado, restart_num_atoms, top_num_atoms, valor_namelist, escribir_atomico,
                   estructura_build, elegir_referencia)

ELEMENTOS_2 = {"CL", "BR", "NA", "MG", "ZN", "FE", "CA", "MN", "CU", "CO", "NI", "SE", "SI", "LI"}


class Mal(Exception):
    """Algo que no deja derivar: el mensaje, para el usuario"""


def create_parser():
    p = argparse.ArgumentParser(
        prog="makep system derive", formatter_class=Formato,
        description="A child project from an equilibrated parent project, with a ligand replaced by another one. Each "
                    "replica of the child starts from a frame of the production of the same replica of the parent "
                    "(the last finished block, or --frame; coordinates and box from its restart, nothing is "
                    "reimaged), so the water and the "
                    "membrane do not have to settle again. The parent is not touched. Run it in the (empty) folder of "
                    "the child. Then: makep system build, makep system verify, makep replicas.")
    p.add_argument("--from", dest="padre", required=True, metavar="PROJECT",
                   help="The parent project (the folder with 01_build/ and the replicas r1, r2...)")
    p.add_argument("--replace-ligand", nargs=2, metavar=("OLD", "NEW"), default=None,
                   help="The ligand of the parent to replace (its residue name, or its PDB residue: NDX or A:301) and "
                        "the residue name of the new one (3 characters)")
    p.add_argument("--pose", default=None, metavar="PDB",
                   help="The new ligand placed in the pocket (a PDB with it alone, or with the residue NEW): in the "
                        "coordinates of the exported frame (--export-frame). It may have its own atom names and "
                        "hydrogens (a docking pose)")
    p.add_argument("--frame", default="last", metavar="last|NS",
                   help="Where each replica starts: the last finished production block of the same replica of the "
                        "parent (last), or the block that ends closest to this time in ns")
    p.add_argument("--replicas", default="same", metavar="same|r1,r2",
                   help="The replicas of the parent to derive (same: all the ones with a production)")
    p.add_argument("--docking-replica", default=None, metavar="rN",
                   help="The replica whose frame the pose was made on (default: the first one)")
    p.add_argument("--export-frame", nargs="?", const="", default=None, metavar="PDB",
                   help="Only write the frame of the docking replica as a PDB (protein, ligands, ions and lipids "
                        "with their hydrogens, in the coordinates the pose has to come back in) and stop. Default "
                        "file: <parent name>_<rN>_frame.pdb here. With several ligands in the parent, give "
                        "--replace-ligand too")
    p.add_argument("--waters", type=float, default=0.0, metavar="A",
                   help="--export-frame: also the waters within this distance of the old ligand (default: none)")
    p.add_argument("--parameters", default="bcc", metavar="bcc|resp|FILES",
                   help="[parameters] of the new ligand: bcc (AM1-BCC, makep system params), resp, or its files "
                        "(default: bcc)")
    p.add_argument("--name", default=None,
                   help="Name of the files and jobs of the child (default: the name of this folder)")
    p.add_argument("--allow-unbound", action="store_true",
                   help="Derive also from a frame in which the old ligand has left its site (by default makep stops: "
                        "the child would start from an unbound ligand). The numbers are unbound_rmsd and "
                        "unbound_contacts")
    p.add_argument("--overwrite", action="store_true",
                   help="Write the proposal again over one that is here (not with replicas already made)")
    g = p.add_argument_group("numbers of the derivation (proposals: each one goes to [derive] of system.conf, where "
                             "it can be changed before makep system build or makep replicas)")
    for clave, defecto, ayuda in dv.OPCIONES:
        # (argparse formatea la ayuda con %: el "% of the contacts" de unbound_contacts rompía derive -h)
        # las de una lista: un número por paso de la relajación, en un solo argumento (--relax-ps 50,100,100,100)
        lista = clave in dv.LISTAS
        g.add_argument("--" + clave.replace("_", "-"), dest=clave, default=None,
                       metavar=",".join("N" * len(dv.PASOS)) if lista else "N",
                       help=(f"{ayuda}, one per step, separated by commas" if lista else ayuda)
                       .replace("%", "%%") + f" (default: {defecto})".replace("%", "%%"))
    return p


# ------------------------------------------------------------------------------------------------ el padre
def copias_del_padre(bdir):
    """[(fichero del build del padre, su nombre en 00_source/parent/)] de lo que derive copia de él, con los nombres de
    ahora también de un padre de antes (sistema.json, numeracion.txt): antes no se copiaban y el system.json del hijo
    salía sin lo del padre"""
    return [(ruta_compat(os.path.join(bdir, f)), f) for f in ("numbering.txt", "system.json", "leap.in", "methods.txt")
            if os.path.isfile(ruta_compat(os.path.join(bdir, f)))]


def leer_padre(ruta):
    """Lo del proyecto padre: {"raiz", "nombre", "bdir", "top", "conf" (ConfigParser), "c" (configuración),
    "numeracion", "sistema" (system.json)}"""
    if not os.path.isdir(ruta):
        raise Mal(f"{ruta} is not a folder")
    raiz = proyecto.raiz(ruta)
    if raiz is None or os.path.realpath(ruta) != raiz:
        raise Mal(f"{ruta} is not a makep project (the folder with {BUILD}/)"
                  + (f": its project folder is {os.path.relpath(raiz)}" if raiz else ""))
    p = proyecto.leer(raiz)
    if p is None:
        raise Mal(f"{ruta} has no system.conf in {BUILD}/")
    if su.estados(p):
        raise Mal(f"{ruta} has states ({', '.join(su.estados(p))}): deriving from a project with states is not "
                  "supported yet")
    if p.has_section(dv.SECCION):
        pass  # un hijo también puede ser padre
    nombre = proyecto.nombre(raiz)
    bdir = proyecto.carpeta_build(raiz)
    top = os.path.join(bdir, f"{nombre}.parm7")
    if not os.path.isfile(top):
        raise Mal(f"{os.path.relpath(top)} does not exist: the parent is not built")
    motivo = su.build_terminado(bdir, top)
    if motivo:
        raise Mal(f"{os.path.relpath(top)} {motivo}")
    sistema = leer_sistema(bdir)  # o los nombres de antes
    try:
        if sistema is None:
            raise ValueError
        numeracion = leer_numeracion(ruta_compat(os.path.join(bdir, "numbering.txt")))
    except (OSError, ValueError):
        raise Mal(f"{os.path.relpath(bdir)} has no system.json or numbering.txt: the parent has to be a project "
                  "built by makep system build")
    return {"raiz": raiz, "nombre": nombre, "bdir": bdir, "top": top, "conf": p, "c": su.conf_estado(p),
            "numeracion": numeracion, "sistema": sistema}


def bloques_replica(padre, rep):
    """Los bloques de producción acabados de una réplica del padre: [(n, restart, ps, ns de producción o None)], con
    el tiempo de su restart (el de Amber sigue contando desde la equilibración: se le quita el del final de ella)"""
    eq, prod = proyecto.partes_replica(os.path.join(padre["raiz"], rep))
    nombre = padre["nombre"]
    bloques = []
    for ext in EXT_RESTART:
        for f in glob.glob(os.path.join(glob.escape(prod), f"{glob.escape(nombre)}_md*{ext}")):
            m = dv.RE_BLOQUE.search(os.path.splitext(os.path.basename(f))[0])
            if m and os.path.getsize(f) > 0 and paso_amber_acabado(f):
                bloques.append((int(m.group(1)), f, tiempo_restart(f)))
    bloques.sort()
    final_eq = flujo.restart_eq(eq)
    inicio = tiempo_restart(final_eq) if final_eq else None
    if inicio is None and len(bloques) > 1 and bloques[0][2] is not None and bloques[1][2] is not None:
        inicio = bloques[0][2] - (bloques[1][2] - bloques[0][2]) * bloques[0][0]
    return [(n, f, ps, None if ps is None or inicio is None else (ps - inicio) / 1000.0) for n, f, ps in bloques]


def elegir_frames(padre, replicas, frame):
    """{réplica: {"origen", "bloque", "ps", "ns"}} del restart del que parte cada una. frame: 'last' o los ns"""
    todas = proyecto.replicas_estado(padre["raiz"])
    if replicas == "same":
        elegidas = [r for r in todas if bloques_replica(padre, r)]
        if not elegidas:
            raise Mal(f"no replica of {os.path.relpath(padre['raiz'])} has a finished production block "
                      f"({', '.join(todas) or 'it has no replicas'}): the child starts from the production of the "
                      "parent")
    else:
        elegidas = [r.strip() for r in replicas.split(",") if r.strip()]
        malas = [r for r in elegidas if r not in todas]
        if malas:
            raise Mal(f"the parent has no replica {', '.join(malas)} (it has: {', '.join(todas) or 'none'})")
    try:
        objetivo = None if frame == "last" else float(frame)
    except ValueError:
        raise Mal(f"--frame {frame}: last, or a time in ns") from None
    natom = top_num_atoms(padre["top"])
    res = {}
    for rep in elegidas:
        bloques = bloques_replica(padre, rep)
        if not bloques:
            raise Mal(f"{rep} of the parent has no finished production block")
        if objetivo is None:
            n, f, ps, ns = bloques[-1]
        else:
            con_tiempo = [b for b in bloques if b[3] is not None]
            if not con_tiempo:
                raise Mal(f"{rep}: the time of its production blocks cannot be read: use --frame last")
            n, f, ps, ns = min(con_tiempo, key=lambda b: abs(b[3] - objetivo))
        if restart_num_atoms(f) != natom:
            raise Mal(f"{os.path.relpath(f)} has {restart_num_atoms(f)} atoms and the topology of the parent {natom}")
        top_rep = os.path.join(os.path.dirname(f), os.path.basename(padre["top"]))
        if os.path.isfile(top_rep) and sha256(top_rep) != sha256(padre["top"]):
            raise Mal(f"{rep} of the parent runs with another topology than {os.path.relpath(padre['top'])}")
        res[rep] = {"origen": os.path.abspath(f), "bloque": n, "ps": ps, "ns": None if ns is None else round(ns, 3)}
    return res


def ligando_viejo(padre, top, pedido):
    """(residuo del top desde 0, clave del PDB, nombre) del ligando que se cambia: por su nombre de residuo (si solo
    hay uno en el soluto) o por su clave (A:301)"""
    num = padre["numeracion"]
    candidatos = [(n - 1, k, r) for n, (k, r) in sorted(num.items()) if pedido in (k, r)]
    if not candidatos:
        ligandos = sorted({f"{r} {k}" for n, (k, r) in num.items() if r not in su.AMINOACIDOS and r not in su.AGUAS
                           and r not in ("ACE", "NME")})
        raise Mal(f"there is no {pedido} in the solute of the parent (it has: {', '.join(ligandos[:12]) or 'none'})")
    if len(candidatos) > 1:
        raise Mal(f"the parent has {len(candidatos)} residues {pedido} ({', '.join(k for _, k, _ in candidatos)}): "
                  "say which one by its PDB residue (--replace-ligand A:301 NEW)")
    r, clave, resn = candidatos[0]
    if resn in su.AMINOACIDOS or resn in su.AGUAS:
        raise Mal(f"{resn} {clave} is not a ligand")
    if r in top.entre or any(r in v for v in top.entre.values()):
        # unido a un sitio de MCPB.py (la SAM del cluster [4Fe-4S] de 3CB8): decirlo, que es por el sitio
        socios = sorted(top.entre.get(r, set()) | {a for a, v in top.entre.items() if r in v})
        metales = padre["c"].get("metals") or {}
        sitios = [f"{num[x + 1][1]} {num[x + 1][0]}" for x in socios
                  if x + 1 in num and metales.get(num[x + 1][0], "").split()[:1] == ["mcpb"]]
        if sitios:
            raise Mal(f"{resn} {clave} is part of the metal site {', '.join(sitios)} made with MCPB.py (its bonds to "
                      "the metal are in the topology of the parent): replacing it needs the parameters of the site "
                      "made again, and makep system derive does not do that. Derive from a parent where the ligand "
                      "is not bound to the site, or make the new system with makep system review and build")
        raise Mal(f"{resn} {clave} is covalently bound to another residue in the topology of the parent: replacing a "
                  "covalent ligand is not supported")
    return r, clave, resn


# ------------------------------------------------------------------------------------------------ exportar el frame
def _elemento(z, nombre):
    """El elemento de un átomo del top (columnas 77-78 del PDB): el de su número atómico (su.ELEMENTO_Z: era una
    tabla de 20 y un Cd o un Li salían con la primera letra de su nombre) o, sin él (0 o -1 en el parm7), la
    primera letra del nombre"""
    return su.ELEMENTO_Z.get(z) or re.sub(r"[^A-Za-z]", "", nombre)[:1].upper()


def exportar_frame(padre, top, marco, res_viejo, salida, aguas=0.0, de_que="", junto=None):
    """El frame como PDB para el docking: la proteína tal cual (la pose tiene que volver en estas coordenadas) y cada
    otra molécula (ligandos, iones, lípidos, y las aguas a menos de `aguas` Å del ligando viejo) en la imagen periódica
    más cercana al ligando viejo, entera. Con los H y la numeración del PDB del padre. junto: los pesados del ligando
    viejo en la imagen de su bolsillo (dv.junto_al_bolsillo: el centro de todo lo que se enseña)"""
    t, xyz, caja = top.top, marco["xyz"], marco["caja"]
    m, inv = dv.celda(caja), dv.inversa(dv.celda(caja))
    del_lig = list(junto) if junto else [xyz[i] for i in t.atomos(res_viejo)]
    centro = tuple(sum(p[k] for p in del_lig) / len(del_lig) for k in range(3))
    cerca = set()
    if aguas > 0:
        oxigenos = [(r, xyz[i]) for r, c in enumerate(top.clase) if c == "agua" for i in t.atomos(r) if t.z[i] == 8]
        malla = dv.Malla([p for _, p in oxigenos], caja, aguas)
        for p in del_lig:
            cerca |= {oxigenos[k][0] for k, _ in malla.cerca(p)}
    # moléculas: los residuos unidos por enlaces van juntos
    grupo = list(range(len(t.residuos)))

    def raiz(r):
        while grupo[r] != r:
            grupo[r] = grupo[grupo[r]]
            r = grupo[r]
        return r

    for a, vecinos in top.entre.items():
        for b in vecinos:
            grupo[raiz(b)] = raiz(a)
    con_proteina = {raiz(r) for r in top.proteina}
    desplazado = {}
    lineas = [f"REMARK   frame of {de_que} written by makep system derive --export-frame\n",
              "REMARK   dock the new ligand in these coordinates: the pose goes back with makep system derive --pose\n",
              "CRYST1%9.3f%9.3f%9.3f%7.2f%7.2f%7.2f P 1           1\n" % tuple(caja)]
    serial, n_otros = 0, 0
    for r, nombre in enumerate(t.residuos):
        clase = top.clase[r]
        if clase == "agua" and r not in cerca:
            continue
        if clase == "ion" and r >= top.n_soluto:
            continue  # los iones de la disolución
        g = raiz(r)
        if g not in desplazado:
            if g in con_proteina:
                desplazado[g] = (0.0, 0.0, 0.0)
            else:
                suyos = [xyz[i] for q in range(len(t.residuos)) if raiz(q) == g for i in t.atomos(q)] \
                    if r in top.entre or any(r in v for v in top.entre.values()) else [xyz[i] for i in t.atomos(r)]
                c = tuple(sum(p[k] for p in suyos) / len(suyos) for k in range(3))
                q = dv.imagen_cercana(c, centro, m, inv)
                desplazado[g] = tuple(q[k] - c[k] for k in range(3))
        d = desplazado[g]
        clave = padre["numeracion"].get(r + 1)
        mk = re.match(r"(\S*?):(-?\d+)", clave[0]) if clave else None
        if mk:
            cadena, resi = mk.group(1), int(mk.group(2))
        else:
            n_otros += 1
            cadena, resi = "", n_otros
        registro = "ATOM" if r in top.proteina else "HETATM"
        for i in t.atomos(r):
            if t.z[i] == 0:
                continue  # el punto extra del agua
            serial += 1
            p = tuple(xyz[i][k] + d[k] for k in range(3))
            lineas.append(dv._linea(registro, serial, t.nombres[i], nombre, "" if cadena == "_" else cadena, resi, p)
                          .rstrip("\n") + f"          {_elemento(t.z[i], t.nombres[i]):>2}\n")
    lineas.append("END\n")
    with open(salida, "w") as f:
        f.writelines(lineas)
    return serial


def partida_padre(padre, rep, natom):
    """La estructura de partida de esa réplica del padre (utils.estructura_build desde rN/prod: la del build, o la de
    esa réplica si el padre también es derivado) o, sin ella, la minimizada de la réplica. None si no hay"""
    ruta = estructura_build(os.path.join(padre["raiz"], rep, "prod"), natom)
    if ruta:
        return ruta
    restarts = sorted(f for d in proyecto.partes_replica(os.path.join(padre["raiz"], rep)) for ext in EXT_RESTART
                      for f in glob.glob(os.path.join(glob.escape(d), f"*{ext}")))
    ruta = elegir_referencia(restarts, PRIORIDADES_REF)
    return ruta if ruta and restart_num_atoms(ruta) == natom else None


def union_replicas(padre, top, marcos_info, res_viejo, op, viejo, clave, permitir, leidos=None):
    """¿Sigue el ligando viejo en su sitio en el frame de cada réplica (dv.union_ligando, frente a la partida de esa
    réplica del padre)? -> {réplica: {"rmsd", "contactos", "porcentaje", "en_sitio"} o None}. Si en alguna no lo está,
    Mal salvo con permitir (--allow-unbound): el hijo empezaría con el ligando fuera de su sitio"""
    natom = len(top.top.nombres)
    res, fuera, sin_partida = {}, [], []
    for rep, info in marcos_info.items():
        ruta = partida_padre(padre, rep, natom)
        if not ruta:
            res[rep] = None
            sin_partida.append(rep)
            continue
        try:
            partida = dv.leer_restart(ruta)
            frame = (leidos or {}).get(rep) or dv.leer_restart(info["origen"])
        except ValueError as e:
            raise Mal(str(e))
        u = dv.union_ligando(top, partida, frame, res_viejo, op)
        res[rep] = u
        if u and not u["en_sitio"]:
            cuando = f"{rep}" + (f" at {info['ns']:.1f} ns" if info.get("ns") is not None else
                                 f", block {info['bloque']}")
            fuera.append(f"{cuando}: {dv.texto_union(u)}")
    if sin_partida:
        print(f"  note: {', '.join(sin_partida)} of the parent has no starting structure with its atoms: whether "
              f"{viejo} is still in its site there was not checked")
    if fuera:
        limite = (f"(more than {op['unbound_rmsd']:g} A, or fewer than {op['unbound_contacts']:g} % of the "
                  "residues, unbound_rmsd and unbound_contacts)")
        if not permitir:
            raise Mal(f"the old ligand {viejo} {clave} is not in its site in the frame of "
                      + ", ".join(fuera) + f" {limite}. A child derived from there starts from an unbound ligand. "
                      "Take an earlier frame with --frame <ns>, leave that replica out with --replicas, or derive "
                      "anyway with --allow-unbound")
        print(f"  WARNING: the old ligand {viejo} {clave} is not in its site in the frame of " + ", ".join(fuera)
              + f" {limite}. Derived anyway (--allow-unbound): those replicas start from an unbound ligand")
    return res


# ------------------------------------------------------------------------------------------------ la pose
def leer_pose(ruta, nuevo):
    """Los átomos del ligando nuevo de la pose (su.leer_pdb): el único residuo del fichero, o el que se llama NEW"""
    if not os.path.isfile(ruta):
        raise Mal(f"{ruta} does not exist")
    if not ruta.lower().endswith((".pdb", ".ent", ".cif", ".mmcif")):
        raise Mal(f"{ruta}: the pose has to be a PDB (or mmCIF) file. Convert a mol2 or an sdf first (obabel x.sdf -O "
                  "x.pdb)")
    try:
        lista = su.residuos(su.leer_pdb(ruta))
    except (OSError, ValueError, SystemExit) as e:
        raise Mal(f"{ruta} cannot be read: {e}")
    lista = [r for r in lista if r["tipo"] != "agua"]
    if len(lista) != 1:
        suyos = [r for r in lista if r["resn"] == nuevo]
        if len(suyos) != 1:
            raise Mal(f"{ruta} has {len(lista)} residues ({', '.join(sorted({r['resn'] for r in lista}))[:80]}) and "
                      f"{len(suyos)} named {nuevo}: give a file with the new ligand alone, or with it named {nuevo}")
        lista = suyos
    atomos = lista[0]["atomos"]
    if sum(1 for a in atomos if (a.get("elemento") or "").upper() != "H") < 3:
        raise Mal(f"{ruta}: the ligand has fewer than 3 heavy atoms")
    return atomos


def a_cristal(padre, top, marco, residuos_bolsillo):
    """La transformación del frame de la pose al PDB del padre (el cristal), por los átomos pesados del bolsillo con
    el mismo nombre en los dos. {"R", "t", "rmsd", "atomos"}"""
    t = top.top
    lista = su.residuos_conf(padre["c"]["general"], padre["bdir"])
    por_clave = {r["clave"]: r for r in lista}
    del_frame, del_pdb = [], []
    for r in residuos_bolsillo:
        clave = padre["numeracion"].get(r + 1)
        res = por_clave.get(clave[0]) if clave else None
        if res is None:
            continue
        suyos = {a["nombre"]: (a["x"], a["y"], a["z"]) for a in res["atomos"]}
        for i in t.atomos(r):
            if t.z[i] > 1 and t.nombres[i] in suyos:
                del_frame.append(marco["xyz"][i])
                del_pdb.append(suyos[t.nombres[i]])
    if len(del_frame) < 12:
        raise Mal(f"only {len(del_frame)} heavy atoms of the pocket are in {padre['c']['general']['pdb']} of the "
                  "parent: the pose cannot be placed in its coordinates")
    o = dv.superponer(del_frame, del_pdb)
    o["atomos"] = len(del_frame)
    return o, lista


def pdb_hijo(texto, viejo, atomos_viejo, nuevo, pose):
    """El texto del PDB del padre con el ligando viejo (sus líneas ATOM/HETATM/ANISOU) cambiado por la pose del nuevo
    (ya en las coordenadas del PDB), con su cadena y su número. Los CONECT se quitan (eran de los números de antes)"""
    a0 = atomos_viejo[0]
    cadena, resi, icode = a0.get("cadena_pdb", a0["cadena"]), a0["resi"], a0.get("icode") or " "
    cadena = " " if cadena == "_" else cadena

    def es_viejo(linea):
        if not linea.startswith(("ATOM", "HETATM", "ANISOU")) or len(linea) < 27:
            return False
        try:
            # el número del PDB entero o en hybrid-36 (su.numero_pdb: con int(), un ligando por encima de 9999 no se
            # encontraba)
            return (linea[17:20].strip() == viejo and linea[21] == cadena and su.numero_pdb(linea[22:26]) == resi
                    and (linea[26] or " ") == (icode or " "))
        except ValueError:
            return False

    nuevas = []
    for k, a in enumerate(pose, 1):
        nombre = a["nombre"]
        campo = nombre if len(nombre) >= 4 else f" {nombre:<3}"
        elemento = (a.get("elemento") or "").upper()
        if len(elemento) == 2 and elemento not in ELEMENTOS_2:
            elemento = elemento[:1]
        if len(elemento) == 2 and len(nombre) < 4:
            campo = f"{nombre:<4}"
        # el número del viejo, en hybrid-36 si no cabe en 4 columnas (con % 10000, el 10000 salía como 0)
        nuevas.append(f"HETATM{k % 100000:>5} {campo[:4]} {nuevo:>3} {cadena:1}{su.texto_pdb(resi)}{icode:1}   "
                      f"{a['x']:8.3f}{a['y']:8.3f}{a['z']:8.3f}{1.0:6.2f}{0.0:6.2f}          {elemento:>2}\n")
    salida, dentro, hecho = [], False, 0
    for linea in texto.splitlines(True):
        if es_viejo(linea):
            if not dentro:
                salida += nuevas
                hecho += 1
            dentro = True
            continue
        dentro = False
        if linea.startswith("CONECT"):
            continue
        salida.append(linea)
    if hecho == 0:
        raise Mal(f"the residue {viejo} {cadena}:{resi} was not found in the PDB of the parent")
    return ("REMARK   derived by makep system derive: the PDB of the parent with the ligand "
            f"{viejo} replaced by the pose of {nuevo}\n" + "".join(salida))


# ------------------------------------------------------------------------------------------------ system.conf
def conf_hijo(texto, viejo, nuevo, parametros, nombre, queda_viejo, derive):
    """El system.conf del hijo: el texto del del padre con el ligando cambiado en [ligands] y [parameters], su name y
    la sección [derive] (derive: [(clave, valor, comentario)]). Con otra pose del mismo ligando (nuevo == viejo), sus
    líneas del padre"""
    lineas, seccion, vistos = [], None, set()
    for linea in texto.splitlines():
        m = re.match(r"\s*\[(.+?)\]\s*$", linea)
        if m:
            if seccion in ("ligands", "parameters") and seccion not in vistos:  # sin línea del viejo: al final
                lineas.append(_linea_conf(nuevo, "yes" if seccion == "ligands" else parametros))
            seccion = m.group(1).strip().lower()
            if seccion == dv.SECCION:
                seccion = "(derive de antes)"
                continue
            lineas.append(linea)
            continue
        if seccion == "(derive de antes)":
            continue
        clave = re.match(r"\s*([^#=\s][^=]*?)\s*=", linea)
        if seccion == "general" and clave and clave.group(1).lower() == "name":
            linea = _linea_conf("name", nombre, "name of the files and of the jobs in squeue")
        elif seccion in ("ligands", "parameters") and clave and clave.group(1) == viejo and nuevo == viejo:
            # otra pose del mismo ligando: su línea del padre (sus parámetros, que se copian). Con dos copias y una
            # línea más con la misma clave, system.conf no se leía
            vistos.add(seccion)
            lineas.append(linea)
            continue
        elif seccion in ("ligands", "parameters") and clave and clave.group(1) == viejo:
            vistos.add(seccion)
            nueva = _linea_conf(nuevo, "yes" if seccion == "ligands" else parametros,
                                f"replaces {viejo} (makep system derive)")
            lineas += ([linea] if queda_viejo else []) + [nueva]
            continue
        lineas.append(linea)
    if seccion in ("ligands", "parameters") and seccion not in vistos:
        lineas.append(_linea_conf(nuevo, "yes" if seccion == "ligands" else parametros))
    while lineas and not lineas[-1].strip():
        lineas.pop()
    lineas += ["", f"[{dv.SECCION}]",
               "# This project was derived from another one (makep system derive): makep system build makes its "
               "topology from", "# the frames of the parent, without solvating. The numbers are proposals: change "
               "them here before the build", "# (clash_, bulk_, pocket_) or before makep replicas (min_, relax_)"]
    lineas += [_linea_conf(k, v, c) for k, v, c in derive]
    return "\n".join(lineas) + "\n"


def _linea_conf(clave, valor, comentario=None):
    base = f"{clave} = {valor}"
    return f"{base:<33} # {comentario}" if comentario else base


# ------------------------------------------------------------------------------------------------ derivar
def bajar_ccd(resn, carpeta):
    """El CCD del ligando nuevo en 00_source/ccd/, si lo hay en el PDB (los nombres, la estereoquímica y los H si la
    pose no los trae). Sin red o sin entrada, nada: una pose con sus H no lo necesita"""
    import fuente
    ruta = os.path.join(carpeta, f"{resn}.cif")
    if os.path.exists(ruta):
        return True
    try:
        with urllib.request.urlopen(fuente.URL_CCD.format(resn), timeout=10) as r:
            datos = r.read()
    except Exception:  # noqa: BLE001  (sin red, un 404, un proxy)
        return False
    if not datos.lstrip().startswith(b"data_"):
        return False
    os.makedirs(carpeta, exist_ok=True)
    escribir_atomico(ruta, datos)
    return True


def produccion_padre(padre, rep):
    """La temperatura, el mdin y los bloques de la producción del padre (los de esa réplica)"""
    res = {"temperatura": None, "mdin": None, "bloques": None}
    try:
        datos = (proyecto.registro_replicas(padre["raiz"]).get("replicas") or {}).get(rep) or {}
        res["temperatura"], res["bloques"] = datos.get("temperatura"), datos.get("bloques")
    except AttributeError:
        pass
    mdin = os.path.join(proyecto.partes_replica(os.path.join(padre["raiz"], rep))[1], "mdin")
    if os.path.isfile(mdin):
        with open(mdin, errors="replace") as f:
            res["mdin"] = f.read()
        if res["temperatura"] is None:
            res["temperatura"] = valor_namelist(res["mdin"], "temp0")
    return res


def main(argv=None):
    args = create_parser().parse_args(argv)
    try:
        return derivar(args)
    except Mal as e:
        print(f"Cannot derive: {e}")
        return 1


def nombre_nuevo(nuevo):
    """El nombre del ligando nuevo (--replace-ligand OLD NEW), en mayúsculas. Va a rutas y a guiones: la regla de todos
    los nombres de residuo (su.resn_valido) y, además, lo que cabe en el PDB del hijo (pdb_hijo le da 3 columnas), sin
    +, - ni _, que son de los iones"""
    if not su.resn_valido(nuevo) or len(nuevo) > 3 or not nuevo.isalnum():
        raise Mal(f"{nuevo}: the residue name of the new ligand has 1 to 3 letters or digits")
    return nuevo.upper()


def derivar(args):
    padre = leer_padre(args.padre)
    numeros = {k: getattr(args, k) for k, _, _ in dv.OPCIONES if getattr(args, k) is not None}
    try:
        op = dv.opciones(numeros)
    except ValueError as e:
        m = re.match(r"\[%s\] (\w+) = (.*)" % dv.SECCION, str(e), re.S)
        raise Mal(f"--{m.group(1).replace('_', '-')} {m.group(2)}" if m else str(e))
    marcos_info = elegir_frames(padre, args.replicas, args.frame)
    docking = args.docking_replica or next(iter(marcos_info))
    info_docking = marcos_info.get(docking) or elegir_frames(padre, docking, args.frame)[docking]
    top = dv.Padre(padre["top"], len(padre["numeracion"]))
    if args.replace_ligand is None:
        if args.export_frame is None:
            raise Mal("say what changes: --replace-ligand OLD NEW (with --pose), or --export-frame to write the "
                      "frame for the docking")
        ligandos = [(n - 1, k, r) for n, (k, r) in sorted(padre["numeracion"].items())
                    if top.clase[n - 1] == "soluto" and (n - 1) not in top.proteina and r not in ("ACE", "NME")
                    and len(top.top.atomos(n - 1)) > 6]
        if len(ligandos) != 1:
            raise Mal("--export-frame: say which ligand the pocket is of with --replace-ligand OLD NEW (the parent "
                      f"has {', '.join(f'{r} {k}' for _, k, r in ligandos) or 'no ligand'})")
        res_viejo, clave, viejo = ligandos[0]
        nuevo = None
    else:
        res_viejo, clave, viejo = ligando_viejo(padre, top, args.replace_ligand[0])
        nuevo = args.replace_ligand[1]
    try:
        marco = dv.leer_restart(info_docking["origen"])
    except ValueError as e:
        raise Mal(str(e))
    if not marco["caja"]:
        raise Mal(f"{info_docking['origen']} has no box")
    cuando = f"{docking} of {os.path.basename(padre['raiz'])}" + (
        f" at {info_docking['ns']:.1f} ns" if info_docking["ns"] is not None else f", block {info_docking['bloque']}")
    # el bolsillo, y que el frame no esté reimaginado (el ligando, en la misma imagen que su bolsillo)
    try:
        residuos_b = dv.bolsillo(top, marco["xyz"], marco["caja"], res_viejo, op["pocket_distance"])
    except ValueError as e:
        raise Mal(str(e))
    atomos_b = dv.atomos_bolsillo(top, residuos_b)
    if len(atomos_b) < 12:
        raise Mal(f"{viejo} {clave} has only {len(atomos_b)} heavy atoms of the protein within "
                  f"{op['pocket_distance']:g} A in the frame of {cuando}: it is not in a pocket there")
    # el ligando viejo en la imagen de su bolsillo (sin reimaginar puede estar en otra: salió y volvió por otra cara de
    # la caja). Solo para medir y enseñar: las coordenadas que se escriben no se mueven
    viejos_pesados = [i for i in top.top.atomos(res_viejo) if top.top.z[i] > 1]
    junto, _ = dv.junto_al_bolsillo(marco["xyz"], viejos_pesados, atomos_b, marco["caja"])
    del_lig = [junto[i] for i in viejos_pesados]
    # (cada residuo del bolsillo, por la imagen más cercana, tiene que estarlo también con el ligando en esa imagen)
    juntos = sum(1 for r in residuos_b if min(
        math.sqrt(sum((a - b) ** 2 for a, b in zip(marco["xyz"][i], p)))
        for i in top.top.atomos(r) if top.top.z[i] > 1 for p in del_lig) < op["pocket_distance"] + 0.01)
    if juntos < len(residuos_b):
        raise Mal(f"in the restart of {cuando} the residues around {viejo} {clave} cannot be put in one periodic "
                  f"image with it ({juntos} of {len(residuos_b)}): the pocket is split across the box")
    # (también el frame de la pose, si su réplica no es de las que se derivan: --docking-replica)
    union = union_replicas(padre, top, dict(marcos_info, **{docking: info_docking}), res_viejo, op, viejo, clave,
                           args.allow_unbound, {docking: marco})

    if args.export_frame is not None:
        salida = args.export_frame or f"{padre['nombre']}_{docking}_frame.pdb"
        n = exportar_frame(padre, top, marco, res_viejo, salida, args.waters, cuando, del_lig)
        print(f"{salida}: the frame of {cuando} ({n} atoms: the protein, the ligands, the ions of the structure"
              + (", the lipids" if "lipido" in top.clase else "")
              + (f" and the waters within {args.waters:g} A of {viejo}" if args.waters > 0 else "")
              + f"). Dock the new ligand on it, in the pocket of {viejo} {clave} ({len(residuos_b)} residues "
              f"within {op['pocket_distance']:g} A), without moving the protein, and give the pose with --pose")
        return 0

    if not args.pose:
        raise Mal("the pose of the new ligand is missing (--pose): makep does not place it. --export-frame writes "
                  "the frame to dock it on")
    nuevo = nombre_nuevo(nuevo)
    if nuevo in su.AMINOACIDOS or nuevo in su.AGUAS or \
            (nuevo != viejo and any(r == nuevo for _, r in padre["numeracion"].values())):
        raise Mal(f"{nuevo} is already the name of another residue of the parent: give the new ligand another name")
    if os.path.realpath(".") == padre["raiz"] or proyecto.raiz(".") not in (None, os.path.realpath(".")):
        raise Mal("run it in the folder of the child (a new, empty one), not inside another project")
    # ni en una carpeta con proyectos debajo (~/sims): los tendría dentro. Sí en el hijo que ya está (--overwrite),
    # aunque tenga dentro una copia o un export descomprimido
    debajo = [] if os.path.isdir(BUILD) else proyecto.proyectos_debajo()
    if debajo:
        raise Mal(f"this folder has projects below it ({', '.join(debajo)}): run it in a new, empty folder for the "
                  "child")
    if os.path.exists(os.path.join(BUILD, su.FICHERO_CONF)) or os.path.exists(os.path.join(BUILD, dv.FICHERO)):
        if not args.overwrite:
            raise Mal(f"there is already a project here ({BUILD}/{su.FICHERO_CONF}). --overwrite writes the "
                      "proposal again")
        if proyecto.replicas_estado(os.path.realpath(".")):
            raise Mal("this project already has replicas: derive again in another folder")
        if not os.path.exists(os.path.join(BUILD, dv.FICHERO)):
            raise Mal("the project here was not made by makep system derive: it is not overwritten")
    pose = leer_pose(args.pose, nuevo)
    pesados = [(a["x"], a["y"], a["z"]) for a in pose if (a.get("elemento") or "").upper() != "H"]
    cerca = min(math.sqrt(sum((a - b) ** 2 for a, b in zip(p, marco["xyz"][i]))) for p in pesados for i in atomos_b)
    centro = tuple(sum(p[k] for p in pesados) / len(pesados) for k in range(3))
    centro_viejo = tuple(sum(p[k] for p in del_lig) / len(del_lig) for k in range(3))
    lejos = math.sqrt(sum((a - b) ** 2 for a, b in zip(centro, centro_viejo)))
    if cerca > 6.0:
        raise Mal(f"the pose is {cerca:.1f} A from the pocket of {viejo} {clave} in the frame of {cuando}: it has to "
                  "be in the coordinates of that frame (makep system derive --from ... --export-frame writes it)")
    transformacion, lista_padre = a_cristal(padre, top, marco, residuos_b)
    viejo_pdb = next((r for r in lista_padre if r["clave"] == clave and r["resn"] == viejo), None)
    if viejo_pdb is None:
        raise Mal(f"{viejo} {clave} is not in {padre['c']['general']['pdb']} of the parent")
    g = padre["c"]["general"]
    pdb_padre = os.path.join(padre["bdir"], g["pdb"])
    if su.es_cif(pdb_padre):
        raise Mal(f"the structure of the parent ({g['pdb']}) is an mmCIF file: deriving from it is not supported yet")
    for a in pose:
        a["x"], a["y"], a["z"] = dv.aplicar(transformacion, (a["x"], a["y"], a["z"]))
    with open(pdb_padre, errors="replace") as f:
        texto_pdb = pdb_hijo(f.read(), viejo, viejo_pdb["atomos"], nuevo, pose)
    queda_viejo = any(r["resn"] == viejo and r["clave"] != clave for r in lista_padre)

    # ---- el hijo: 00_source (lo del padre), parameters, 01_build
    nombre = args.name or su.nombre_sistema(os.path.basename(os.path.realpath(".")) + ".pdb")
    if nombre == "system":
        nombre = padre["nombre"]
    destino_padre = dv.CARPETA_PADRE
    os.makedirs(destino_padre, exist_ok=True)
    os.makedirs(BUILD, exist_ok=True)
    for origen, f in copias_del_padre(padre["bdir"]):
        shutil.copyfile(origen, os.path.join(destino_padre, f))
    top_copia = os.path.join(destino_padre, os.path.basename(padre["top"]))
    shutil.copyfile(padre["top"], top_copia)
    for origen in (SOURCE, "parameters"):  # los CCD, la estructura original, los parámetros de los otros ligandos
        desde = os.path.join(padre["raiz"], origen)
        for carpeta, _, ficheros in os.walk(desde) if os.path.isdir(desde) else ():
            rel = os.path.relpath(carpeta, desde)
            if rel.split(os.sep)[0] in ("parent", "papers", "homologs") or (origen == "parameters" and rel == viejo
                                                                and viejo != nuevo and not queda_viejo):
                continue
            os.makedirs(os.path.join(origen, rel), exist_ok=True)
            for f in ficheros:
                if not os.path.exists(os.path.join(origen, rel, f)):
                    shutil.copyfile(os.path.join(carpeta, f), os.path.join(origen, rel, f))
    con_ccd = bajar_ccd(nuevo, os.path.join(SOURCE, "ccd"))

    def copiar_restart(rep, info):
        copia = os.path.join(destino_padre, f"{rep}_{os.path.basename(info['origen'])}")
        shutil.copyfile(info["origen"], copia)
        return dict(info, restart=copia, sha256=sha256(copia))

    replicas = {rep: copiar_restart(rep, info) for rep, info in marcos_info.items()}
    pose_copia = os.path.join(BUILD, f"pose_{nuevo}{os.path.splitext(args.pose)[1].lower()}")
    shutil.copyfile(args.pose, pose_copia)
    datos_docking = replicas.get(docking) or copiar_restart(docking, info_docking)
    with open(os.path.join(BUILD, g["pdb"]), "w") as f:
        f.write(texto_pdb)
    for f in glob.glob(os.path.join(padre["raiz"], "makep.conf")):  # las opciones de la simulación del padre
        if not os.path.exists("makep.conf"):
            shutil.copyfile(f, "makep.conf")
    prod = produccion_padre(padre, next(iter(replicas)))
    registro = {
        "version": 1, "tipo": dv.TIPO,
        "padre": dict(ruta=padre["raiz"], nombre=padre["nombre"], top=top_copia, sha256_top=sha256(top_copia),
                      membrana=bool(su.leer_membrana(g.get("membrane"))), **prod),
        "ligando": {"viejo": viejo, "nuevo": nuevo, "clave": clave, "residuo_top": res_viejo + 1},
        "pose": dict(datos_docking, fichero=os.path.basename(pose_copia), sha256_pose=sha256(pose_copia),
                     replica=docking),
        "a_cristal": transformacion, "replicas": replicas,
        "union": {rep: union.get(rep) for rep in replicas}, "allow_unbound": bool(args.allow_unbound)}
    escribir_json(os.path.join(BUILD, dv.FICHERO), registro, salto_final=True, indent=1)
    derive = [("kind", dv.TIPO, "what changes from the parent (ligand: a ligand is replaced by another one)"),
              ("parent", padre["raiz"], "the project it comes from (what is used of it is in 00_source/parent/)"),
              ("parent_top", f"{os.path.basename(top_copia)} sha256 {registro['padre']['sha256_top']}", None),
              ("changes", f"{viejo} {clave} -> {nuevo}", "the ligand replaced and the new one"),
              ("pose", f"{os.path.basename(pose_copia)} on {docking} sha256 {registro['pose']['sha256_pose']}", None)]
    derive += [(rep, f"{os.path.basename(v['restart'])} | block {v['bloque']}"
                + (f" | {v['ns']:.3f} ns" if v["ns"] is not None else "") + f" | sha256 {v['sha256']}",
                None) for rep, v in replicas.items()]
    ayudas = {k: a for k, _, a in dv.OPCIONES}
    derive += [(k, numeros.get(k, dv.DEFECTOS[k]), ayudas[k]) for k, _, _ in dv.OPCIONES]
    with open(su.ruta_conf(padre["bdir"]), errors="replace") as f:
        texto_conf = conf_hijo(f.read(), viejo, nuevo, args.parameters, nombre, queda_viejo, derive)
    import fuente
    with open(os.path.join(BUILD, su.FICHERO_CONF), "w") as f:
        f.write(fuente.a_ascii(texto_conf))

    print(f"Derived from {os.path.relpath(padre['raiz'])}: {viejo} {clave} replaced by {nuevo} "
          f"({len(pesados)} heavy atoms, {len(pose) - len(pesados)} H in the pose, its centre {lejos:.1f} A from the "
          f"one of {viejo}), on the frame of {cuando}")
    print(f"  pocket: {len(residuos_b)} residues within {op['pocket_distance']:g} A of {viejo} "
          f"({len(atomos_b)} heavy atoms). It is {transformacion['rmsd']:.2f} A (RMSD) from the structure of the "
          f"parent ({g['pdb']})")
    for rep, v in replicas.items():
        u = union.get(rep)
        print(f"  {rep}: starts from {os.path.relpath(v['origen'])} (block {v['bloque']}"
              + (f", {v['ns']:.1f} ns of production" if v["ns"] is not None else "") + ")"
              + (f". {viejo} there: {dv.texto_union(u)}" if u else ""))
    print(f"  {BUILD}/{su.FICHERO_CONF}: the one of the parent with {nuevo} = {args.parameters} and [derive] (where "
          "it comes from and the numbers of the derivation, to change before the build)")
    if not con_ccd and len(pose) == len(pesados):
        print(f"  WARNING: {nuevo} is not in the CCD (or it could not be downloaded) and the pose has no hydrogens: "
              "makep system params needs one of the two. Give the pose with all its hydrogens")
    aviso_cola(replicas)
    print(f"Next: check [derive] in {BUILD}/{su.FICHERO_CONF}, then makep system build -q <queue> (it makes the "
          f"parameters of {nuevo} first), makep system verify and makep replicas -n {len(replicas)} -q <queue>")
    return 0


def aviso_cola(replicas):
    """Si la producción del padre sigue corriendo, se dice: el hijo parte del último bloque acabado ahora"""
    try:
        jobs = proyecto.jobs_squeue()
    except Exception:  # noqa: BLE001
        return
    carpetas = {os.path.realpath(os.path.dirname(v["origen"])) for v in replicas.values()}
    if any(j[3] in carpetas for j in jobs):
        print("  note: the production of the parent is still running: the child starts from the last block finished "
              "now")


if __name__ == "__main__":
    sys.exit(main())
