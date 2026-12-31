#!/usr/bin/env python3
# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
makep min: minimización del sistema montado con makep system, en 02_min/ (con estados, 02_min/<estado>/).

    cd proyecto            # la carpeta con 01_build/
    makep min -q cpu       # una por estado; si el build aún está en cola, espera a que acabe (afterok)

Los mismos tres pasos que el menú 5.1 (H de la proteína, aguas, todo) con sander.MPI, desde el <name>.parm7 /
<name>.rst7 de 01_build. Deja <name>_min2.rst, de donde salen las réplicas (makep replicas). Con membrana, los diedros
de los lípidos restringidos (restricciones.py), y al final comprobar_min.py (min_check.json)
"""

import argparse
import os
import shutil
import time
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from modulos.config import (nombre_qos, QOS_ELEGIBLES, ayuda_qos, MAX_JOB_CPUS, colas_validas,  # noqa: E402
                            cola_pedida, cpus_defecto, COLA_UNICA, motor_min)
from modulos.sim_config import cola_desde_conf, CONF_FILE  # noqa: E402
from modulos import proyecto, flujo  # noqa: E402
from modulos.proyecto import BUILD, MIN  # noqa: E402
from modulos.protocolo import (escribir_min, SUB_MIN, CICLOS_MIN2, tiene_membrana,  # noqa: E402
                               ciclos_hechos)
from restricciones import reconstruidos, min_free_build, mascaras_min_libres as mascaras_libres  # noqa: E402
from modulos.cli import Formato  # noqa: E402

from utils import EXT_RESTART, sha256_fichero as sha256  # noqa: E402  (proyecto pone prog_jobs en el path)
from sistema_utils import build_terminado  # noqa: E402
import sistema_utils as su  # noqa: E402

CPUS_DEFECTO = 16


def con_membrana(r, estado, top):
    """¿El sistema tiene membrana? Por el top si ya está; si el build sigue en cola, por membrane de system.conf"""
    if top and os.path.exists(top):
        return tiene_membrana(top)
    import sistema_utils as su
    p = proyecto.leer(r)
    try:
        return bool(p and su.leer_membrana(su.conf_estado(p, estado)["general"].get("membrane")))
    except ValueError:
        return False


def libres_min0(r, estado, bdir):
    """Las cadenas laterales que se mueven ya en min0: (los residuos del top de las que reconstruyó tleap, system.json
    del build; [(número del top, clave)] de las de [general] min_free del system.conf de ahora, con la numeración del
    build, numbering.txt: cambiar min_free no pide otro build; los errores de min_free: lo que no se entiende, un
    residuo que no está, que no es un aminoácido o que no se monta). Si system.conf o el PDB no se leen, las que
    apuntó el build"""
    de_tleap = reconstruidos(bdir, min_free=False)
    try:
        from utils import leer_numeracion
        c = su.conf_estado(proyecto.leer(r), estado)
        try:
            su.leer_remove(c["general"].get("min_free"), "min_free")
        except ValueError as e:
            return de_tleap, [], [str(e)]
        if not str(c["general"].get("min_free") or "").strip():
            return de_tleap, [], []
        lista = su.residuos_conf(c["general"], os.path.join(r, BUILD))
        numeracion = leer_numeracion(os.path.join(bdir, "numbering.txt"))
    except (OSError, ValueError, KeyError, TypeError, AttributeError):
        return de_tleap, min_free_build(bdir), []
    validos, errores = su.residuos_min_free(c, lista)
    en_top = {clave for clave, _ in numeracion.values()}
    errores += [f"min_free = {x['clave']}: it is not in the topology of the build" for x in validos
                if x["clave"] not in en_top]
    return de_tleap, [(n, k) for n, k, _ in su.min_free_top(c, lista, numeracion)], errores


def apartar_min(mdir, nombre):
    """Lo de una minimización de antes (makep min --overwrite) a previous_min_<fecha>/: sus restarts, salidas y
    min_check.json. Si no, una minimización nueva que fallaba dejaba el min2 de antes en la carpeta y el job acababa
    bien: las réplicas que esperaban partían de él, y status decía que estaba hecha. -> la carpeta, o None"""
    ficheros = [os.path.join(mdir, f"{nombre}_min{k}{ext}") for k in range(3) for ext in EXT_RESTART] \
        + [os.path.join(mdir, f"min{k}.{ext}") for k in range(3) for ext in ("o", "inf")] \
        + [os.path.join(mdir, f) for f in ("min_check.json", "min.out", "min.err")]
    ficheros = [f for f in ficheros if os.path.isfile(f)]
    if not ficheros:
        return None
    destino = os.path.join(mdir, "previous_min_" + time.strftime("%Y%m%d_%H%M%S"))
    os.makedirs(destino, exist_ok=True)
    for f in ficheros:
        shutil.move(f, os.path.join(destino, os.path.basename(f)))
    return destino


def minimizar(r, estado, args, queue_config, qos_name, job_build, jobs):
    """Prepara y envía la minimización de un estado. True si va bien (o no hacía falta)"""
    nombre = proyecto.nombre(r, estado)
    etiqueta = estado or nombre
    bdir, mdir = proyecto.carpeta_build(r, estado), proyecto.carpeta_min(r, estado)
    top_b, crd_b = os.path.join(bdir, f"{nombre}.parm7"), os.path.join(bdir, f"{nombre}.rst7")
    rel = os.path.relpath(mdir, r)
    en_cola = proyecto.job_min(r, estado, jobs)
    if en_cola:
        print(f"{etiqueta}: a minimization is already in the queue (job {en_cola[0]}, {en_cola[2]}) in {rel}/")
        return True
    hecha = flujo.restart_min2(mdir, nombre)
    continuar = getattr(args, "continuar", False)
    # un --continue cuyo job falló: en la carpeta no hay min2, pero la minimización de la que partía sigue apartada
    # (previous_min_<fecha>/). Se sigue desde ella: antes solo quedaba minimizar otra vez desde el build
    apartada_antes = None if hecha or not continuar else proyecto.min2_apartada(mdir, nombre, EXT_RESTART)
    if continuar and not hecha and not apartada_antes:  # --continue: desde la minimización que hay
        print(f"{etiqueta}: --continue goes on from a finished minimization, and there is no {nombre}_min2 restart in "
              f"{rel}/. First: makep min -q <queue>")
        return False
    # con réplicas ya hechas, otra minimizada deja replicas.json nombrando una estructura que ya no es esa: makep
    # replicas se niega a añadir o rehacer réplicas. No se envía sin pedirlo
    reps = proyecto.replicas_estado(r, estado) if (continuar or (hecha and args.overwrite)) else []
    if reps and not args.with_replicas:
        print(f"{etiqueta}: {', '.join(reps[:6])}{' ...' if len(reps) > 6 else ''} "
              f"{'was' if len(reps) == 1 else 'were'} started from this minimization. With another minimized "
              "structure, makep replicas will not add or redo replicas (replicas.json names the one of now), and new "
              "ones would not start from the same structure as those. To do it anyway: --with-replicas")
        return False
    if hecha and not args.overwrite and not continuar:
        import comprobar_min
        nota = comprobar_min.nota_sin_converger(comprobar_min.leer(mdir) or {})
        print(f"{etiqueta}: already minimized ({os.path.relpath(hecha, r)}). --overwrite to redo it")
        if nota:  # paró por pasos con el GMAX alto: no ha acabado
            print(f"{etiqueta}: {nota}")
        return True
    # con el build en cola, la topología que saldrá de él (también si se está rehaciendo: antes se minimizaba la de antes)
    pendiente = bool(job_build) or not (os.path.isfile(top_b) and os.path.isfile(crd_b))
    if continuar and pendiente:
        print(f"{etiqueta}: --continue needs the build that was minimized, and "
              + ("a build is in the queue" if job_build else f"{os.path.relpath(top_b, r)} does not exist")
              + ". For a new build: makep min -q <queue>" + (" --overwrite" if hecha else ""))
        return False
    hecha = hecha or apartada_antes
    # --continue sigue la minimización de ESTE build: la de otro top (un build rehecho después) no se continúa
    if continuar and (not os.path.isfile(os.path.join(mdir, os.path.basename(top_b)))
                      or sha256(os.path.join(mdir, os.path.basename(top_b))) != sha256(top_b)):
        print(f"{etiqueta}: the minimization in {rel}/ is not of {os.path.relpath(top_b, r)} (the build changed after "
              "it): --continue cannot go on from it. makep min -q <queue> --overwrite minimizes the new build")
        return False
    if pendiente and not job_build:
        print(f"{etiqueta}: {os.path.relpath(top_b, r)} does not exist and no build is in the queue. "
              "First: makep system build -q <queue>")
        return False
    motivo = None if pendiente else build_terminado(bdir, top_b)
    if motivo:  # el de un build que falló o no acabó, o cambiado después
        print(f"{etiqueta}: {os.path.relpath(top_b, r)} {motivo}")
        return False
    # un build hecho con otra configuración o con otros parámetros (el finish de un sitio que se rehacía falló): se
    # minimiza como está, pero se dice
    desfasado = [] if pendiente else su.build_desfasado(bdir, os.path.join(r, proyecto.BUILD), estado)
    if desfasado:
        print(f"{etiqueta}: note: {' and '.join(desfasado)} changed since the build of {os.path.relpath(top_b, r)}. "
              "It is minimized as it is. For what system.conf asks now: makep system build -q <queue> --overwrite "
              "first")
    # la protonación sobre el modelo del build (protonation_check.txt): con otra carga que no es dudosa, no se sigue
    # sin decidirlo. Con el build en cola aún no se sabe: lo mira makep replicas
    if pendiente:
        print(f"{etiqueta}: the protonation on the built model is checked when the build finishes: makep replicas "
              "does not start if it gives another charge state, or if a ligand has a stereocentre in the other "
              "configuration than in its CCD (makep system says it)")
    elif not flujo.comprobar_build(bdir, estado, "makep min -q <queue>" + (f" --state {estado}" if estado else ""),
                                   args, "makep min"):
        return False
    # [general] min_free del system.conf de ahora: si algo de ella no vale, no se envía (antes se ignoraba en silencio:
    # la validan el review y el build, pero el camino normal es escribirla después del build)
    de_tleap, suyas, errores = ([], [], []) if pendiente else libres_min0(r, estado, bdir)
    if errores:
        for e in errores:
            print(f"{etiqueta}: {e}")
        print(f"{etiqueta}: fix min_free in [general] of system.conf: nothing has been submitted")
        return False
    esperar = [j for j in (args.after, job_build[0] if pendiente else None) if j]
    texto_espera = f", waits for {' and '.join(esperar)}" if esperar else ""
    if args.dry_run:
        print(f"{etiqueta}: would " + (f"minimize {args.cycles} more cycles from {os.path.relpath(hecha, r)}"
                                       if continuar else f"minimize {os.path.relpath(top_b, r)}")
              + f" in {rel}/ ({texto_cpus(args.cpus)}{texto_espera})")
        return True
    os.makedirs(mdir, exist_ok=True)
    desde = None
    # los ciclos del último paso que lleva la minimización que se continúa (antes de apartar su salida)
    previos = ciclos_hechos(mdir) if continuar else 0
    if apartada_antes:  # el --continue de antes falló: desde la minimización de la que partía, que sigue apartada
        desde = os.path.relpath(apartada_antes, mdir)
        apartar_min(mdir, nombre)  # (lo que dejó el job que falló)
        print(f"{etiqueta}: there is no {nombre}_min2 in {rel}/ (a --continue that failed?): going on from "
              f"{os.path.relpath(apartada_antes, r)}")
    elif hecha:  # --overwrite o --continue: la de antes, apartada (con --continue, de su restart sale la nueva)
        apartada = apartar_min(mdir, nombre)
        if apartada:
            print(f"{etiqueta}: the previous minimization is moved to {os.path.relpath(apartada, r)}/")
            if continuar:
                desde = os.path.join(os.path.relpath(apartada, mdir), os.path.basename(hecha))
    if continuar and not desde:
        print(f"{etiqueta}: could not set the previous minimization aside to go on from it")
        return False
    traer = []
    for origen in (top_b, crd_b):
        destino = os.path.join(mdir, os.path.basename(origen))
        if pendiente:
            traer.append((os.path.relpath(origen, mdir), os.path.basename(origen)))
        elif not os.path.exists(destino) or sha256(destino) != sha256(origen):
            if os.path.exists(destino):
                print(f"{etiqueta}: {os.path.relpath(destino, r)} is replaced by the one in {os.path.relpath(bdir, r)}/")
            shutil.copy2(origen, destino)
    # las cadenas laterales que se mueven ya en min0: las que reconstruyó tleap y las de [general] min_free (con
    # --continue no: el primer paso no se corre)
    try:
        mascara_h, mascara_agua, van_tleap, van_suyas = mascaras_libres(
            None if pendiente else os.path.join(mdir, os.path.basename(top_b)), de_tleap, [n for n, _ in suyas])
    except ValueError as e:
        print(f"{etiqueta}: {e}")
        return False
    if van_suyas and not continuar:
        print(f"{etiqueta}: min_free: the side chains of {', '.join(k for _, k in suyas)} move in the first step")
    for van, cuantas, de_que in ((van_tleap, len(de_tleap), "rebuilt by tleap"),
                                 (van_suyas, len(suyas), "of min_free")):
        if cuantas and not van and not continuar:
            print(f"{etiqueta}: the {cuantas} side chains {de_que} do not fit in the mask of the first step: they "
                  "move in min2 (the whole system)")
    membrana = con_membrana(r, estado, None if pendiente else top_b)
    previa = os.getcwd()
    try:
        os.chdir(mdir)
        usuario = os.environ.get("USER", "x")[:1]
        escribir_min(os.path.basename(top_b), os.path.basename(crd_b), args.cpus, queue_config, qos_name,
                     f"{usuario}_{nombre}{'_' + estado if estado else ''}_min", mascara_h, mascara_agua, traer,
                     membrana=membrana, build=os.path.relpath(bdir, mdir) if pendiente else None,
                     continuar=desde, ciclos=args.cycles, previos=previos,
                     libres=(van_tleap, [k for _, k in suyas] if van_suyas else ()), en_proyecto=True)
        job, error = proyecto.sbatch(SUB_MIN, esperar)
    finally:
        os.chdir(previa)
    if job is None:
        print(f"{etiqueta}: sbatch error: {error}")
        return False
    print(f"{etiqueta}: " + (f"{args.cycles} more cycles of the whole system from {os.path.basename(hecha)}"
                             if continuar else "minimization") + f" submitted (job {job}, {texto_cpus(args.cpus)}) in "
          f"{rel}/{texto_espera}"
          + (". With a membrane: lipid dihedrals restrained (cis double bonds, chiral centres)" if membrana else ""))
    return True


def texto_cpus(n):
    """'16 CPUs' / '1 CPU' (el min_engine sander de la cola va en una)"""
    return f"{n} CPU" + ("s" if n != 1 else "")


def create_parser():
    p = argparse.ArgumentParser(
        prog="makep min", formatter_class=Formato,
        description=f"Minimization of the system built with makep system, in {MIN}/ ({MIN}/<state>/ with states): "
                    "first the hydrogens of the protein (and the side chains rebuilt by tleap or in min_free), then "
                    "the waters, ions and lipids, then the whole system (sander.MPI, or the min_engine of the queue in "
                    "the site profile). With a membrane, the lipid dihedrals (cis double bonds, chiral centres) are "
                    "restrained, as in CHARMM-GUI. At the end, a check of the "
                    "structure (rings pierced by a bond, inverted chiral centres, cis/trans flips: min_check.json) that "
                    "makep replicas reads. Run it from the project folder "
                    f"(the one with {BUILD}/). If the build is still in the queue, it waits for it.")
    p.add_argument("--queue", "-q", default=COLA_UNICA,
                   help=f"Queue: {colas_validas()} (default: 'queue =' in {CONF_FILE})")
    p.add_argument("--qos", choices=QOS_ELEGIBLES, default=None, help=ayuda_qos(f"'qos =' in {CONF_FILE}, or "))
    p.add_argument("--cpus", "-c", type=int, default=None,
                   help=f"MPI processes (default {CPUS_DEFECTO}, or the CPUs of a node of the queue if it has fewer). "
                        "With min_engine sander in the site profile, 1")
    p.add_argument("--state", nargs="+", default=None, help="Only these states of system.conf (default: all)")
    p.add_argument("--after", default=None, metavar="JOBID", help="Also wait for this job")
    p.add_argument("--overwrite", action="store_true", help="Minimize again even if it is already done")
    p.add_argument("--continue", dest="continuar", action="store_true",
                   help="Minimize further from the minimized structure that is there: only the last step (the whole "
                        "system), --cycles more cycles from <name>_min2, with the same restraints and the same check "
                        "against the build. For a minimization that stopped at its cycles with a high GMAX "
                        "(min_check.json and the end of min.out say it). The previous one is kept in "
                        "previous_min_<date>/")
    p.add_argument("--with-replicas", action="store_true",
                   help="--continue or --overwrite although there are replicas started from this minimization: makep "
                        "replicas will not add or redo replicas until replicas.json names the new minimized "
                        "structure")
    p.add_argument("--cycles", type=int, default=CICLOS_MIN2,
                   help=f"Cycles of the last step, the whole system (default {CICLOS_MIN2}). With --continue, how "
                        "many more")
    flujo.anadir_opciones(p, "min")  # --ignore-protonation-check, --ignore-stereo-check
    p.add_argument("--dry-run", action="store_true", help="Only show what would be submitted")
    return p


def main(argv=None):
    args = create_parser().parse_args(argv)
    r = proyecto.raiz()
    if r is None:
        print(f"No project here: makep min works from a project folder (the one with {BUILD}/, "
              "made by makep system review). For a system made in another way: menu 5.1")
        return 1
    if not proyecto.conf(r):
        print(f"There is no system.conf in {BUILD}/. First: makep system review <pdb> -q <queue>")
        return 1
    tipo = flujo.tipo(proyecto.carpeta_build(r))
    if not flujo.tiene(tipo, "min"):  # un derivado (FLUJOS): el Next de makep status y makep system
        import derivacion  # aquí: solo para decir cuántas réplicas
        n = len((derivacion.leer_derivado(proyecto.carpeta_build(r)) or {}).get("replicas") or []) or 1
        print("This project was derived from another one (makep system derive): it has no minimization of its own. "
              "Each replica starts from its frame of the parent and minimizes around the new ligand at the start of "
              f"its equilibration. Next: {flujo.ordenes(tipo, n=n)}")
        return 0
    if args.continuar and args.overwrite:
        print("--continue goes on from the minimization that is there and --overwrite starts again from the build: "
              "one of the two")
        return 1
    if args.cycles < 1:
        print("--cycles must be at least 1")
        return 1
    if args.cpus is not None and not 1 <= args.cpus <= MAX_JOB_CPUS:
        print(f"--cpus must be between 1 and {MAX_JOB_CPUS}")
        return 1
    todos = proyecto.estados(r)
    estados = args.state or todos or [None]
    malos = [e for e in estados if e is not None and e not in todos]
    if malos:
        print(f"There is no [state {' '.join(malos)}] in system.conf (there are: {', '.join(todos) or 'none'})")
        return 1
    cola_desde_conf(args, "min")  # -q y --qos, o los de makep.conf
    queue_config = None
    if args.queue or not args.dry_run:
        queue_config, error = cola_pedida(args.queue, "min", cpus=args.cpus)
        if error:
            print(error)
            return 1
    if args.cpus is None:  # 16, o las de un nodo de la cola si tiene menos (un ordenador en el modo local)
        args.cpus = cpus_defecto(CPUS_DEFECTO, queue_config)
    if queue_config and not motor_min(queue_config).endswith(".MPI"):  # min_engine sander: en una CPU
        args.cpus = 1
    qos_name = None
    if queue_config:
        qos_name = nombre_qos(queue_config, args.qos)
    if args.dry_run:  # no envía ni escribe: sin cerrojo
        return enviar_min(r, estados, args, queue_config, qos_name)
    return proyecto.con_cerrojo(os.path.join(r, MIN), lambda: enviar_min(r, estados, args, queue_config, qos_name),
                                crear=True)


def enviar_min(r, estados, args, queue_config, qos_name):
    """Mirar la cola y enviar la minimización de cada estado. Con el cerrojo de 02_min/ (uno para todos los estados):
    dos makep min a la vez no envían dos veces la misma. El código de salida de makep min"""
    # sin squeue no se sabe si el build (o otra minimización) sigue en cola: antes se enviaba sin esperar a él
    try:
        jobs = proyecto.jobs_squeue(estricto=not args.dry_run)
    except RuntimeError as e:
        print(e)
        return 1
    job_build = proyecto.job_build(r, jobs)
    if job_build:
        print(f"The build is in the queue (job {job_build[0]}, {job_build[2]}): the minimization waits for it")
    ok = [minimizar(r, e, args, queue_config, qos_name, job_build, jobs) for e in estados]
    if args.dry_run:
        print("(--dry-run: nothing has been submitted)")
    elif all(ok):
        print("Next: " + ("when the build finishes (makep status), " if job_build else "")
              + "makep replicas -n 3 -q <queue> (it waits for the minimization if it is still running)")
    return 0 if all(ok) else 1


if __name__ == "__main__":
    sys.exit(main())
