#!/usr/bin/env python3
# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later
"""
makep cancel [JOBID...] [--yes]: los jobs en cola o corriendo enviados desde esta carpeta o desde una de debajo (el
%Z de squeue). Sin --yes solo los lista; con --yes, scancel de todos (o de los JOBID, que tienen que estar en la
lista). Una cuenta la puede compartir un grupo: nunca un job de otra carpeta, y sin JOBID solo los de un proyecto
y desde su carpeta o una de debajo (desde el HOME o más arriba, o desde una carpeta con los proyectos de varios como
~/sims, se piden los JOBID, aunque en la cola solo haya los de un proyecto: puede ser el de otro). Los
jobs de makep llevan --kill-on-invalid-dep: los que esperan con afterok a uno cancelado los cancela SLURM aunque estén
en otra carpeta (el pipeline de la raíz que espera a la producción de r1), y se dicen antes
"""
import argparse
import os
import re
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from modulos import planificador, proyecto  # noqa: E402

CAMPOS = "%i|%j|%T|%E|%Z"  # %E: la dependencia ("afterok:123(unfulfilled)", "(null)"); %Z al final (ruta real)


def dentro(carpeta, base):
    """carpeta es base o está debajo (rutas reales)"""
    return carpeta == base or carpeta.startswith(base.rstrip(os.sep) + os.sep)


def esperan_a(dependencia):
    """Los ids de los que un job espera con afterok (lo que con --kill-on-invalid-dep lo cancela si se cancelan).
    Vale el formato de sbatch (afterok:1:2,afterany:3) y el de %E (afterok:1(unfulfilled),afterok:2_*(failed))"""
    ids = set()
    for parte in re.split(r"[,?]", re.sub(r"\([^)]*\)", "", dependencia or "")):
        tipo, _, resto = parte.strip().partition(":")
        if tipo == "afterok":
            ids.update(m.group(0) for m in (re.match(r"\d+", x) for x in resto.split(":")) if m)
    return ids


def arrastrados(jobs, elegidos):
    """Los jobs que SLURM cancelaría con los elegidos (ids): los que esperan con afterok a uno que se cancela,
    también a través de otros. jobs: [(id, nombre, estado, dependencia, carpeta real)]"""
    caen, res = set(elegidos), []
    cambia = True
    while cambia:
        cambia = False
        for j in jobs:
            if j[0] not in caen and esperan_a(j[3]) & caen:
                caen.add(j[0])
                res.append(j)
                cambia = True
    return res


def linea(j, base):
    carpeta = os.path.relpath(j[4], base)
    espera = sorted(esperan_a(j[3]), key=int)
    return f"  {j[0]:>9}  {j[1]:<32} {j[2]:<10} {carpeta}" + (f" (waits for {', '.join(espera)})" if espera else "")


def desde_home(base):
    """base es el HOME o una carpeta por encima: ahí estarían los jobs de todos los del grupo"""
    home = os.path.realpath(os.path.expanduser("~"))
    return dentro(home, base)


# Estados de squeue de un job que ya se va (acabando o acabado): los demás (PENDING, RUNNING, SUSPENDED,
# CONFIGURING, REQUEUED...) siguen en la cola
ACABANDO = {"COMPLETING", "COMPLETED", "CANCELLED", "FAILED", "TIMEOUT", "PREEMPTED", "NODE_FAIL", "BOOT_FAIL",
            "DEADLINE", "OUT_OF_MEMORY"}


def vivos():
    """Los ids que siguen en la cola ahora (los que acaban o se cancelan, como COMPLETING, ya no). None sin squeue"""
    try:
        return {j[0] for j in proyecto.squeue(CAMPOS, estricto=True) if j[2] not in ACABANDO}
    except RuntimeError:
        return None


def fallidos(ids, error):
    """Los ids en los que scancel dice que falló ('Kill job error on job id 123: ...'). Si no dice ninguno, todos:
    no se sabe cuáles (los demás sí se cancelaron: uno que squeue aún ve RUNNING es que la señal no ha llegado)"""
    dichos = [i for i in ids if re.search(rf"(?<![\d.]){re.escape(i)}(?![\d])", error or "")]
    return dichos or list(ids)


def de_varios(carpeta):
    """True si la carpeta tiene las simulaciones de varios (como ~/sims): alguna de sus carpetas que no es una
    réplica es un proyecto (con 01_build/) o tiene sus réplicas r1, r2... No es la carpeta de una simulación"""
    try:
        nombres = os.listdir(carpeta)
    except OSError:
        return False
    for n in nombres:
        sub = os.path.join(carpeta, n)
        if proyecto.RE_REPLICA.fullmatch(n) or not os.path.isdir(sub):
            continue
        if os.path.isdir(os.path.join(sub, proyecto.BUILD)) or proyecto.replicas_desde(sub):
            return True
    return False


def grupo_de(carpeta, base):
    """La carpeta a la que pertenece un job enviado desde carpeta (ruta real): la raíz de su proyecto (con 01_build/).
    Fuera de un proyecto (un sistema de antes, una réplica enlazada a otro disco), la carpeta con sus réplicas r1,
    r2..., y así desde la carpeta de la simulación se cancelan los de sus réplicas. Salvo que esa carpeta sea la de
    varios (de_varios: una r1 suelta en ~/sims se agrupaba en ~/sims, y desde allí --yes cancelaba ese job, que
    puede ser de otro): entonces la réplica. Si no es de una réplica por su nombre, base (desde donde se cancela) si
    tiene eq/ o prod/ y el job es de una de ellas (una réplica enlazada a una carpeta con otro nombre: proj/r1 ->
    /disco2/kras_r1, desde proj/r1) y, si no, la suya"""
    r = proyecto.raiz(carpeta)
    if r:
        return r
    d = proyecto.lugar(carpeta)
    if d["replica"]:
        arriba = proyecto.carpeta_de_replicas(d)
        return d["replica"] if de_varios(arriba) else arriba
    if carpeta in proyecto.partes_replica(base):  # base/eq o base/prod (sin ellas, partes_replica da base: su grupo)
        return base
    return carpeta


def grupos(propios, base):
    """Las carpetas (grupo_de: proyectos, simulaciones) de esos jobs"""
    return sorted({grupo_de(j[4], base) for j in propios})


def main(argv=None):
    p = argparse.ArgumentParser(prog="makep cancel",
                                description="The jobs submitted from this folder or from a folder below it, in the "
                                            "queue or running. Without --yes it only lists them.")
    p.add_argument("ids", nargs="*", metavar="JOBID", help="Only these jobs (they have to be in the list)")
    p.add_argument("--yes", action="store_true", help="Cancel them (scancel)")
    args = p.parse_args(argv)
    base = os.path.realpath(".")
    try:
        jobs = proyecto.squeue(CAMPOS, estricto=True)
    except RuntimeError:
        print("squeue did not answer, so the jobs of this folder cannot be listed. Nothing is cancelled: try again "
              "in a moment")
        return 1
    propios = [j for j in jobs if dentro(j[4], base)]
    ajenos = [i for i in args.ids if i not in {j[0] for j in propios}]  # antes de "no hay ninguno": se dicen
    if ajenos:
        print(f"Not a job of this folder or of the folders below it: {', '.join(ajenos)}. Nothing is cancelled "
              "(makep cancel lists them)")
        return 1
    if not propios:
        print("No job of this folder or of the folders below it is in the queue.")
        return 0
    if args.ids:
        propios = [j for j in propios if j[0] in args.ids]
    caen = arrastrados(jobs, {j[0] for j in propios})
    print(f"Jobs of this folder and of the folders below it ({len(propios)}):" if not args.ids else
          f"Jobs to cancel ({len(propios)}):")
    for j in propios:
        print(linea(j, base))
    if caen:
        lo = "them" if len(propios) > 1 else "it"
        print(f"These {len(caen)} jobs wait for {lo} (afterok), so SLURM cancels them too:" if len(caen) > 1 else
              f"This job waits for {lo} (afterok), so SLURM cancels it too:")
        for j in caen:
            print(linea(j, base))
    if desde_home(base) and not args.ids:  # con JOBID, los que se han dicho (y son de debajo)
        print("This is the home folder (or above it), where the jobs of everyone in the group are: without JOBID, "
              "makep cancel only lists them here. Run it in the folder of the simulation or of the project, or give "
              "the JOBID to cancel")
        return 1 if args.yes else 0
    varios = [] if args.ids else grupos(propios, base)
    if len(varios) > 1:
        print(f"These jobs are of {len(varios)} projects or folders "
              f"({', '.join(os.path.relpath(g, base) for g in varios)}): without JOBID, makep cancel --yes only "
              "cancels the jobs of one project. Run it in the folder of the project, or give the JOBID to cancel")
        return 1 if args.yes else 0
    if varios and not args.ids and proyecto.es_raiz(varios[0]) and proyecto.proyectos_debajo(varios[0], maximo=1):
        # la "raíz" de estos jobs es una carpeta con proyectos debajo (un 01_build/ suelto en ~/sims): sus jobs
        # fuera de un proyecto pueden ser de cualquiera
        donde = "this folder" if varios[0] == base else os.path.relpath(varios[0], base)
        print(f"These jobs belong to {donde}, a folder with a {proyecto.BUILD}/ and other projects below it (like "
              "the folder of everyone), so they can be anyone's: without JOBID, makep cancel --yes does not cancel "
              "them. Give the JOBID to cancel (if it is your project with a copy of another inside, an export "
              "unpacked there for example, moving the copy out also works)")
        return 1 if args.yes else 0
    if varios and not dentro(base, varios[0]):  # desde encima del proyecto: ~/sims con uno solo en la cola, de otro
        quien = "This job is" if len(propios) == 1 else "These jobs are"
        print(f"{quien} of {os.path.relpath(varios[0], base)}, below this folder: without JOBID, makep cancel --yes "
              "only cancels from the folder of the project (or of the simulation) or from one below it. Run it there, "
              "or give the JOBID to cancel")
        return 1 if args.yes else 0
    if not args.yes:
        print("To cancel them: makep cancel " + (" ".join(args.ids) + " --yes" if args.ids else
                                                 "--yes (or only some: makep cancel JOBID ... --yes)"))
        return 0
    ids = [j[0] for j in propios]
    try:
        rc, error = planificador.cancelar(ids)
    except (OSError, subprocess.SubprocessError) as e:
        print(f"scancel did not answer ({e}): makep cancel shows what is still in the queue")
        return 1
    if rc != 0:  # uno que acaba entre squeue y scancel hace fallar a scancel, y los demás sí se cancelan
        dudosos = fallidos(ids, error)
        ahora = vivos()
        if ahora is None:
            print(f"scancel error: {error}. squeue did not answer, so it could not be checked which of "
                  f"{' '.join(dudosos)} are still in the queue: makep cancel shows them")
            return 1
        quedan = [i for i in dudosos if i in ahora]
        hechos = [i for i in ids if i not in quedan]
        print(f"scancel error: {error}"
              + (f". Cancelled (or already ended): {' '.join(hechos)}" if hechos else "")
              + (f". Still in the queue: {' '.join(quedan)}" if quedan else ""))
        return 1 if quedan else 0
    print(f"Cancelled: {' '.join(ids)}. makep status shows where each simulation stands.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
