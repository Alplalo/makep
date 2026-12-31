#!/usr/bin/env python3
# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
makep landscape: el mapa conformacional común de varias réplicas, estados o proyectos.

    makep landscape -q cpu                    # las réplicas de este proyecto (todos sus estados)
    makep landscape WT L99A -q cpu --ref WT              # las de esos estados
    makep landscape ../kras_wt ../kras_g12d -q cpu       # las de dos proyectos
    makep landscape                            # sin cola: qué entraría, y lo que dice el que ya está hecho

Un solo job (prog_jobs/landscape_job.py) con la lista de carpetas: un PCA de los CA comunes con todas las réplicas
juntas, unos clusters comunes y la población de cada uno en cada réplica y en cada estado. No es un job de
JOBS_CONFIG: esos corren en cada rN/prod, y este, sobre varias. Aquí (el portal, sin numpy ni Amber) se comprueba
antes de enviar que cada carpeta tiene su *mdfull.nc, su top, los residuos comunes y su parte equilibrada
(paisaje_comun.py, la misma regla del job). Los resultados, en la carpeta desde la que se lanza (sin carpetas, la del
proyecto): landscape_results/ y plots_landscape/. makep compare con las mismas carpetas los enseña.
"""

import argparse
import os
import shlex
import stat
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from modulos.config import (QUEUES, purgar_modulos, nombre_qos, QOS_ELEGIBLES, ayuda_qos, JOBS_PATH,  # noqa: E402
                            AMINO_ACIDS, colas_validas, nombre_corto, cabecera_sbatch, tiempo_job, leer_mem,
                            cola_pedida, lineas_scratch, cpus_defecto, resolver_cola)
from modulos import proyecto  # noqa: E402
from modulos.sim_config import cola_desde_conf, CONF_FILE  # noqa: E402
from modulos.cli import Formato, alias  # noqa: E402

import utils as job_utils  # noqa: E402  (proyecto pone prog_jobs en el path)
import paisaje_comun as pc  # noqa: E402

CPUS_DEFECTO = 4
TIEMPO_DEFECTO = "04:00:00"
MEM_MINIMA = 4          # GB
SCRIPT = "landscape_job"
ENVIA = "envia_landscape.sh"
# Los números del job que se enseñan en la ayuda sin importar paisaje.py (numpy): los mismos, y unit.py lo comprueba
FRAMES_REPLICA = 2000
DELTA_POBLACION = 0.10


def create_parser():
    p = argparse.ArgumentParser(
        prog="makep landscape", formatter_class=Formato,
        description="Common conformational landscape of several replicas, states or projects: one PCA of the CA "
                    "atoms of the residues they share, fitted with all the replicas together (each replica with the "
                    "same weight), common clusters on it, and the population of each cluster in each replica and "
                    "state, with its interval between replicas. It says whether two states populate a cluster "
                    "differently or the difference is within what the replicas vary, and whether the replicas of a "
                    "state sample the same. One job, submitted from here: the results stay in this folder "
                    "(landscape_results/, plots_landscape/), and makep compare with the same folders shows them. "
                    "Each replica needs its full trajectory (makep submit-fulltraj) and, without --range, the "
                    "equilibrated part estimated by makep submit-rmsd. Without -q it only shows what would go in.")
    p.add_argument("carpetas", nargs="*", metavar="FOLDER",
                   help="Replica folders (rN/prod), or states and projects (all their replicas). Default: the "
                        "replicas of this project or folder")
    p.add_argument("--queue", "-q", default=None,
                   help=f"Queue: {colas_validas()} (default: 'queue =' in [landscape] of {CONF_FILE}, not the general "
                        "one. Without a queue it only shows what would go in)")
    p.add_argument("--qos", choices=QOS_ELEGIBLES, default=None,
                   help=ayuda_qos(f"'qos =' in [landscape] of {CONF_FILE}, or "))
    p.add_argument("--cpus", "-c", type=int, default=None,
                   help=f"CPUs (default {CPUS_DEFECTO}, or the CPUs of a node of the queue if it has fewer)")
    p.add_argument("--time", "-t", default=None, help=f"Time limit of the job (default {TIEMPO_DEFECTO})")
    p.add_argument("--mem", default=None, help="Memory in GB (default: estimated from the frames and the residues)")
    p.add_argument("--after", default=None, metavar="JOBID", help="Wait for this job (e.g. the fulltraj pipeline)")
    p.add_argument("--name", default=None,
                   help="A name for this landscape, to keep several in the same folder "
                        "(landscape_<name>_results/)")
    p.add_argument("--ref", default=None, metavar="STATE",
                   help="The state or project the others are compared with. Default: the one called WT, or "
                        "proposal, or the first")
    p.add_argument("--range", *alias("--tramo"), dest="tramo", default=None,
                   help="The part of every replica that goes in, by hand: \"50%%\" (the last 50 %%), \"20ns-\", "
                        "\"all\". Default: the equilibrated part of each replica, as makep submit-rmsd estimates it")
    p.add_argument("--frames", type=int, default=None,
                   help=f"Frames of each replica at most, evenly spaced (default: {FRAMES_REPLICA}. 0: all)")
    p.add_argument("--tails", choices=("auto", "keep"), default=None,
                   help="auto (default): the flexible ends of each chain are left out of the fit and of the PCA. "
                        "keep: all the common residues")
    p.add_argument("--pcs", type=int, default=None,
                   help="Principal components for the clustering (default: those with 5 %% of the variance or more "
                        "each, 2 to 10)")
    p.add_argument("--clusters", type=int, default=None,
                   help="Number of clusters (default: the one with the best silhouette, 2 to 8)")
    p.add_argument("--seed", type=int, default=None, help="Seed of the k-means (default: 2016)")
    p.add_argument("--delta", type=float, default=None,
                   help="Smallest difference of population between two states that counts as a change (default: "
                        f"{DELTA_POBLACION:g}, 10 points)")
    p.add_argument("--dry-run", action="store_true", help="Only show what would be submitted")
    return p


def proteina_de(etiquetas, fichero):
    return job_utils.proteina_top(etiquetas, AMINO_ACIDS, fichero)


def con_trayectoria(raiz, profundidad=4):
    """Las carpetas bajo raiz (y ella) con una trayectoria completa"""
    encontradas = []
    for actual, dirs, _ in os.walk(raiz):
        if actual[len(raiz):].count(os.sep) >= profundidad:
            dirs[:] = []
        dirs[:] = sorted(d for d in dirs if not d.startswith(".") and not d.endswith("_results")
                         and not job_utils.es_copia_job(d))
        if job_utils.trayectorias_completas(actual):
            encontradas.append(os.path.normpath(actual))
            dirs[:] = []
    return encontradas


def expandir(carpetas):
    """Cada carpeta -> las de las dinámicas que tiene: rN/prod, ella misma. Una réplica rN, su producción. Un proyecto,
    un estado o una carpeta con r1, r2..., las de sus réplicas (también las que aún no tienen la *mdfull.nc: se dirá
    que falta). Si no, ella misma si tiene una trayectoria completa o, si no, las de debajo que la tengan. Una que
    no tiene nada queda como está (se dirá que no tiene trayectoria)"""
    salida = []
    for c in carpetas:
        rep, paso = proyecto.replica_de(c)
        if paso == proyecto.PROD:
            salida.append(os.path.normpath(c))
        elif rep and paso is None:
            salida.append(os.path.relpath(proyecto.partes_replica(os.path.realpath(c))[1]))
        else:
            grupos = proyecto.replicas_desde(c) if os.path.isdir(c) else []
            suyas = [os.path.relpath(prod) for _, reps in grupos for _, prod in reps]
            if suyas:
                salida += suyas
            elif job_utils.trayectorias_completas(c):
                salida.append(os.path.normpath(c))
            else:
                salida += con_trayectoria(c) or [os.path.normpath(c)]
    return list(dict.fromkeys(salida))


def plan(carpetas, args):
    """Lo que entraría: (replicas para el job, líneas que decir, errores). Con errores no se envía"""
    import compare
    cmp = compare.Comparacion(carpetas, referencia=args.ref)
    nombres = cmp.nombres
    g = cmp.grupos
    lineas, errores, datos = [], [], []
    for nombre, c in zip(nombres, carpetas):
        try:
            datos.append(pc.datos_carpeta(c, proteina_de))
        except (ValueError, OSError, IndexError) as e:
            errores.append(f"{nombre}: {e}")
            datos.append(None)
    if errores:
        return None, lineas, errores
    C = pc.comunes(datos)
    modo = {"pdb": "the chain and number of the PDB", "uniprot": "the UniProt number",
            "top": "the number in the topology (a folder has no numbering.txt of makep system build)"}[C["modo"]]
    lineas.append(f"Common residues: {len(C['claves'])} CA, matched by {modo}"
                  + (f". {len(C['mutados'])} with another amino acid in some folder (a mutation, it counts)"
                     if C["mutados"] else ""))
    if len(C["claves"]) < pc.ca_pdb.MIN_CA:
        errores.append(f"only {len(C['claves'])} common CA, at least {pc.ca_pdb.MIN_CA} are needed. Are they the "
                       "same protein, numbered the same way?")
    replicas, total = [], 0
    frames_max = FRAMES_REPLICA if args.frames is None else args.frames
    for nombre, c, d, grupo in zip(nombres, carpetas, datos, g["grupo"]):
        ns = compare.ns_por_frame(d["carpeta"])
        try:
            tramo = pc.tramo_replica(d["carpeta"], d["frames"], ns, args.tramo)
        except ValueError as e:
            errores.append(f"{nombre}: {e}")
            continue
        paso = pc.paso_frames(tramo["inicio"], tramo["fin"], frames_max)
        n = len(range(tramo["inicio"], tramo["fin"] + 1, paso))
        total += n
        lineas.append(f"  {nombre + (' (' + grupo + ')' if grupo and grupo != nombre else ''):<28} "
                      f"{tramo['texto']}: frames {tramo['inicio']}-{tramo['fin']} of {d['frames']}"
                      + (f", one out of {paso}" if paso > 1 else "") + f" ({n})")
        replicas.append({"carpeta": d["carpeta"], "nombre": nombre, "grupo": grupo})
    if errores:
        return None, lineas, errores
    grupos = list(dict.fromkeys(x for x in g["grupo"] if x))
    ref = cmp.referencia
    if g["varios"]:
        por = {x: sum(1 for y in g["grupo"] if y == x) for x in grupos}
        lineas.insert(0, "States or projects: " + ", ".join(f"{x} ({por[x]} replica{'s' if por[x] != 1 else ''})"
                                                            for x in grupos) + f". Reference: {ref}")
        if min(por.values()) < 2:
            lineas.append("Note: with one replica in a state there is no estimate of how much its populations vary: "
                          "its differences come out as \"no estimate\"")
    elif args.ref:
        lineas.append("Note: --ref is for states or projects. These folders are replicas of one system")
    return {"replicas": replicas, "ref": ref if g["varios"] else None, "frames": total,
            "ca": len(C["claves"])}, lineas, errores


def memoria_gb(frames, ca):
    """GB de --mem: las coordenadas de los CA en float32 y sus copias de trabajo (x4), la covarianza de 3N x 3N en
    float64 y lo de su diagonalización (x4), más 2 GB. Nunca menos de MEM_MINIMA"""
    b = 4 * frames * ca * 3 * 4 + 4 * (3 * ca) ** 2 * 8
    return max(MEM_MINIMA, int(b / 1e9) + 3)


def escribir_guion(args, queue_config, qos_name, tiempo, mem_gb, entrada, etiqueta):
    """envia_landscape.sh en esta carpeta: como los de los análisis (jobs.py), con el entorno de los nodos y los
    resultados del scratch copiados aquí. La carpeta de resultados se cambia entera por la de antes (lineas_cambio):
    los cluster_N.pdb de un mapa anterior con más clusters no se quedan"""
    usuario = os.environ.get("USER", "x")[:1]
    resultados, plots = pc.carpeta_resultados(args.name), pc.carpeta_plots(args.name)
    opciones = ["--input", shlex.quote(entrada)]
    for nombre, valor in (("--name", args.name), ("--range", args.tramo), ("--frames", args.frames),
                          ("--tails", args.tails), ("--pcs", args.pcs), ("--clusters", args.clusters),
                          ("--seed", args.seed), ("--delta", args.delta)):
        if valor is not None:
            opciones += [nombre, shlex.quote(str(valor))]
    mods = queue_config.get("modules", {})
    with open(ENVIA, "w") as f:
        f.write(cabecera_sbatch(f"{usuario}_landscape_{etiqueta}", "landscape_%j.out", "landscape_%j.err",
                                queue_config, qos_name, tiempo, cpus_por_tarea=args.cpus, mem_gb=mem_gb,
                                dependencia=f"afterok:{args.after}" if args.after else None))
        f.write(f"\nsource /etc/profile\n\n{purgar_modulos(queue_config)}\n# Load modules\n")
        for tipo in ("cuda", "amber", "python"):
            if mods.get(tipo):
                f.write(f"{mods[tipo]}\n")
        f.write("\nWORK_DIR=${SLURM_SUBMIT_DIR}\n"
                "ln -sf landscape_${SLURM_JOB_ID}.out \"$WORK_DIR\"/landscape.out\n"
                "ln -sf landscape_${SLURM_JOB_ID}.err \"$WORK_DIR\"/landscape.err\n"
                f"{lineas_scratch()}\n\n# Other settings\n"
                f"export OMP_NUM_THREADS={args.cpus}\nulimit -s unlimited\n\n# Run the job\n"
                f"python3 {JOBS_PATH}/{SCRIPT}.py {' '.join(opciones)}\nrc=$?\n\n"
                "# Post-processing (the results are copied only if it finished: the ones of a previous landscape "
                "stay otherwise)\nif [ $rc -eq 0 ]; then\n" + lineas_cambio(resultados, plots) + "fi\n\nexit $rc\n")
    os.chmod(ENVIA, stat.S_IRWXU)


def lineas_cambio(resultados, plots):
    """Las líneas que ponen el mapa nuevo en el sitio del de antes: las dos carpetas van a .makep_new_<id>/, en
    la misma carpeta, y solo si llegan enteras se cambia cada una por la suya (la de antes a un lado y la nueva a su
    sitio). Las dos de antes se borran al final, con los dos cambios hechos: si falla cualquier mv, vuelven las dos (una
    nueva junto a otra de antes serían los números de un mapa con las figuras de otro). Con una copia cortada (la
    cuota), el mapa de antes sigue como estaba"""
    return f"""\
  copia=0
  NEW="$WORK_DIR/.makep_new_${{SLURM_JOB_ID}}"
  rm -rf "$NEW"
  mkdir "$NEW" && rsync -a "$SCRATCH_DIR"/{resultados} "$NEW"/ && rsync -a "$SCRATCH_DIR"/{plots} "$NEW"/ || copia=1
  [ $copia -ne 0 ] && echo "ERROR: could not copy the results to $WORK_DIR (disk quota?)"
  placed=()
  for name in {resultados} {plots}; do
    [ $copia -eq 0 ] || break
    if [ -e "$WORK_DIR/$name" ]; then
      mv -T "$WORK_DIR/$name" "$NEW/$name.old" || copia=1
    fi
    if [ $copia -eq 0 ]; then
      mv -T "$NEW/$name" "$WORK_DIR/$name" && placed+=("$name") || copia=1
    fi
    [ $copia -eq 0 ] || echo "ERROR: could not put $name in its place in $WORK_DIR"
  done
  if [ $copia -ne 0 ]; then  # both folders back to those of before
    for name in "${{placed[@]}}"; do
      mv -T "$WORK_DIR/$name" "$NEW/$name" || copia=2
    done
    for name in {resultados} {plots}; do
      if [ -e "$NEW/$name.old" ]; then
        mv -T "$NEW/$name.old" "$WORK_DIR/$name" || copia=2
      fi
    done
  fi
  if [ $copia -eq 2 ]; then
    echo "The results of before are in $NEW"
  else
    rm -rf "$NEW"
  fi
  [ $copia -eq 0 ] || rc=1
"""


def mostrar_hechos():
    """Lo que dicen los mapas ya hechos en esta carpeta"""
    import informe_landscape
    lineas = informe_landscape.lineas_status(".")
    for linea in lineas:
        print(linea)
    return bool(lineas)


def main(argv=None):
    args = create_parser().parse_args(argv)
    if args.name is not None and not pc.RE_NOMBRE.fullmatch(args.name):
        print("--name: letters, digits, '.', '_' and '-' (up to 40), starting with a letter or a digit")
        return 1
    for nombre, valor, minimo in (("--pcs", args.pcs, 1), ("--clusters", args.clusters, 2),
                                  ("--frames", args.frames, 0), ("--cpus", args.cpus, 1)):
        if valor is not None and valor < minimo:
            print(f"{nombre} must be at least {minimo}")
            return 1
    if args.delta is not None and not 0 <= args.delta <= 1:
        print("--delta is a fraction of the frames, between 0 and 1 (0.1 = 10 points)")
        return 1
    if args.tramo:
        try:
            job_utils.validar_tramo(args.tramo)
        except ValueError as e:
            print(f"--range: {e}")
            return 1
    try:
        mem_pedida = leer_mem(args.mem) if args.mem else None
    except ValueError as e:
        print(f"--mem: {e}")
        return 1
    carpetas = args.carpetas
    if not carpetas:
        d = proyecto.lugar(".")
        # dentro de un proyecto: desde su carpeta, 01_build o 02_min, todas sus réplicas (las de todos los estados),
        # y los resultados en la carpeta del proyecto. Desde la carpeta de un estado o una de sus réplicas, las de
        # ese estado, en su carpeta. Fuera de un proyecto, desde una réplica: las de su carpeta
        if d["tipo"] in ("raiz", "build", "min"):
            base = d["raiz"]
        else:
            base = proyecto.carpeta_de_replicas(d) if d["raiz"] or d["tipo"] in ("replica", "eq", "prod") else None
        if base and os.path.realpath(base) != os.path.realpath("."):
            os.chdir(base)
            print(f"(replicas of {os.getcwd()}" + (f", state {d['estado']})" if d["estado"] else ")"))
        carpetas = ["."]
    falta = [c for c in carpetas if not os.path.isdir(c)]
    if falta:
        print(f"Not a folder: {', '.join(falta)}")
        return 1
    carpetas, repetidas = job_utils.carpetas_distintas(expandir(carpetas))
    if repetidas:  # una carpeta y un enlace a ella: una réplica. Antes 24 frames de 12 y un solape de 1,00
        print(f"Note: {job_utils.texto_repetidas(repetidas)}")
    if len(carpetas) < 2:
        print("At least 2 replicas are needed: folders with a full trajectory (*mdfull.nc of makep submit-fulltraj), "
              "or states and projects with their replicas.")
        print("Usage: makep landscape [FOLDER ...] -q <queue>   (no folders: the replicas of this project)")
        return 1
    lo_que_hay, lineas, errores = plan(carpetas, args)
    print(f"Conformational landscape of {len(carpetas)} replicas"
          + (f" ({args.name})" if args.name else "") + f", in {os.getcwd()}")
    for linea in lineas:
        print(linea)
    if errores:
        for e in errores:
            print(f"ERROR: {e}")
        print("Nothing has been submitted")
        return 1
    mem_gb = mem_pedida or memoria_gb(lo_que_hay["frames"], lo_que_hay["ca"])
    # -q o [landscape] de makep.conf, no la cola general: sin cola, esto es una consulta
    cola_desde_conf(args, "landscape")
    if args.cpus is None:  # 4, o las de un nodo de la cola si tiene menos (un ordenador en el modo local)
        args.cpus = cpus_defecto(CPUS_DEFECTO, QUEUES.get(resolver_cola(args.queue)) if args.queue else None)
    print(f"{lo_que_hay['frames']} frames of {lo_que_hay['ca']} CA: {args.cpus} CPUs and {mem_gb} GB")
    if not args.queue:
        if not args.dry_run:
            mostrar_hechos()
            ejemplo = nombre_corto(next(iter(QUEUES.values())))
            print(f"To submit it: makep landscape{' ' + ' '.join(args.carpetas) if args.carpetas else ''} -q "
                  f"{ejemplo}   ({colas_validas()})\n  or 'queue = {ejemplo}' in [landscape] of {CONF_FILE}")
        else:
            print("(--dry-run: nothing has been submitted)")
        return 0
    queue_config, error = cola_pedida(args.queue, "landscape", cpus=args.cpus)
    if error:
        print(error)
        return 1
    qos_name = nombre_qos(queue_config, args.qos)
    tiempo, aviso = tiempo_job(queue_config, args.time, TIEMPO_DEFECTO)
    if aviso:
        print(f"Warning: {aviso}")
    etiqueta = args.name or proyecto.etiqueta_analisis(".")
    if args.dry_run:
        print(f"Would submit one job to {queue_config['name']} ({tiempo}"
              + (f", waits for {args.after}" if args.after else "") + ")")
        print("(--dry-run: nothing has been submitted)")
        return 0
    # sin squeue no se sabe si ya hay uno en cola: no se envía dos veces
    try:
        en_cola = proyecto.jobs_de(".", r"_landscape_" + etiqueta.replace(".", r"\.") + "$",
                                   proyecto.jobs_squeue(estricto=True))
    except RuntimeError as e:
        print(e)
        return 1
    if en_cola:
        print(f"This landscape is already in the queue (job {en_cola[0][0]}, {en_cola[0][2]}). Nothing submitted")
        return 1
    entrada = f"landscape{'_' + args.name if args.name else ''}_input.json"
    job_utils.escribir_json(entrada, {"carpetas": lo_que_hay["replicas"], "ref": lo_que_hay["ref"]}, indent=1)
    escribir_guion(args, queue_config, qos_name, tiempo, mem_gb, entrada, etiqueta)
    try:
        job, error = proyecto.sbatch(ENVIA)
    except OSError:
        job, error = None, None
    if job is None:
        print("Error: failed to submit the job to the queue" + (f": {error}" if error is not None else ""))
        return 1
    print(f"Submitted job landscape (ID {job}) to queue {queue_config['name']}"
          + (f", waits for {args.after}" if args.after else ""))
    print(f"When it finishes: {pc.carpeta_resultados(args.name)}/ and {pc.carpeta_plots(args.name)}/ here, makep "
          "status, and makep compare with the same folders")
    return 0


if __name__ == "__main__":
    sys.exit(main())
