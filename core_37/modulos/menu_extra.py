# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Opciones del menú que no son un job suelto: pipeline y herramientas (status, report,
compare, conf, colas). Llaman a los mismos scripts que "makep <comando>", así que
el comportamiento es idéntico al de la CLI.
"""

import os
import subprocess
import sys

from modulos.config import PROG_ROOT, QUEUES, PIPELINE_JOBS, HORAS_JOB_PROD, QOS_DEFECTO
from modulos.sim_config import cargar as cargar_conf, valores_job, cola_y_qos, valores_replicas
from modulos.queue_selector import QueueSelector
from modulos import amber_md

CORE = PROG_ROOT / "core_37"

PIPELINE_DEFAULT = ["fulltraj", "rmsd", "sasa"]


def _ejecutar(cmd):
    """Ejecuta un script de core_37/prog_bash en la carpeta actual y espera a Enter"""
    try:
        subprocess.run(cmd)
    except KeyboardInterrupt:
        print()
    input("\nPress Enter to return to the menu...")


def _qos_prioridad(queue_id, qos_name):
    """Nombre de QOS (gpu1_lab_low_ana) -> su nivel (low), que es lo que acepta la CLI. Si la cola no tiene ese
    "qos", QOS_DEFECTO (antes normal): None sin niveles en el perfil"""
    for prioridad, cfg in QUEUES.get(queue_id, {}).get("qos", {}).items():
        if cfg.get("name") == qos_name:
            return prioridad
    return QOS_DEFECTO


def _con_qos(queue_id, qos_name):
    """["--qos", nivel] para la línea de órdenes, o [] si no hay nivel (un perfil sin QOS: antes "--qos None")"""
    nivel = _qos_prioridad(queue_id, qos_name)
    return ["--qos", nivel] if nivel else []


def menu_pipeline(job_manager):
    """Elige jobs, cola y QOS, y envía el pipeline con submit_job.py (dependencias afterok)"""
    ui = job_manager.ui
    por_defecto = valores_job(cargar_conf(), "pipeline").get("jobs") or PIPELINE_DEFAULT
    opciones = [f"{i}. {job}" for i, job in enumerate(PIPELINE_JOBS, start=1)]
    opciones += ["", "Analyses wait for fulltraj (pca for amb2gro)",
                 f"Enter = {' '.join(por_defecto)}",
                 "d = only what is outdated, with the same parameters as last time"]
    while True:
        ui.mostrar_menu(opciones, titulo="PIPELINE JOBS")
        raw = input("(Numbers separated by spaces + Enter, 0 = return): $").strip()
        ui.limpiar_pantalla()
        if raw == "0":
            return
        if not raw:
            jobs = list(por_defecto)
            break
        if raw.lower() == "d":
            jobs = None  # submit_job.py pipeline --desactualizados
            break
        numeros = raw.replace(",", " ").split()
        if all(n.isdigit() and 1 <= int(n) <= len(PIPELINE_JOBS) for n in numeros):
            jobs = [PIPELINE_JOBS[int(n) - 1] for n in numeros]
            break
        print(f"Only numbers from 1 to {len(PIPELINE_JOBS)}, e.g.: 1 4 5")

    queue_id, qos_name = job_manager.which_queue("cpu", 1, cola_y_qos("pipeline")[1])
    if queue_id is None:
        return

    print("Wait for a running job before starting? (e.g. the dynamics)")
    after = input("(Job ID + Enter, or Enter for none): $").strip()
    ui.limpiar_pantalla()

    qos = _con_qos(queue_id, qos_name)
    cmd = [sys.executable, str(CORE / "submit_job.py"), "pipeline", "--queue", queue_id, *qos]
    cmd += ["--outdated"] if jobs is None else ["--jobs", *jobs]
    if after:
        cmd += ["--after", after]
    print("makep pipeline -q {} {}{}{}\n".format(
        queue_id, "".join(f"{x} " for x in qos), "--outdated" if jobs is None else f'--jobs "{" ".join(jobs)}"',
        f" --after {after}" if after else ""))
    _ejecutar(cmd)
    ui.limpiar_pantalla()


def menu_produccion(ui, queue_status):
    """Inputs -> production: cola GPU, QOS y nº de bloques; envía con prod.py (makep prod)"""
    queue_id, qos_name = QueueSelector.elegir(ui, queue_status, "gpu", por_defecto=cola_y_qos("prod")[1])
    if queue_id is None:
        return

    conf = valores_job(cargar_conf(), "prod")
    bloques_def = conf.get("blocks", 200)
    por_job_def = conf.get("per_job") or f"the ones that fit in about {HORAS_JOB_PROD} h"
    # sin decir nada, makep prod sigue con el total de la cadena de antes
    total = (amber_md.leer_sub() or {}).get("total")
    bloques_def = total if total is not None else bloques_def
    print("Production in chained blocks (mdin: 5 ns NVT each by default).")
    print("It always continues from the last finished block, so it also extends a finished run.")
    while True:
        raw = input(f"(Total blocks + Enter, default {bloques_def}): $").strip()
        if not raw or (raw.isdigit() and int(raw) > 0):
            break
    while True:
        raw_job = input(f"(Blocks per job + Enter, default {por_job_def}): $").strip()
        if not raw_job or (raw_job.isdigit() and int(raw_job) > 0):
            break
    analisis_def = conf.get("analysis") or []
    print("Analyses to run when the whole chain finishes (pipeline: fulltraj is added if one of them uses it).")
    print("  " + " ".join(PIPELINE_JOBS))
    while True:
        raw_an = input(f"(Job names + Enter, '-' = none, default {' '.join(analisis_def) or 'none'}): $").strip()
        jobs_an = raw_an.replace(",", " ").split()
        if raw_an in ("", "-") or all(j in PIPELINE_JOBS for j in jobs_an):
            break
        print(f"Unknown: {' '.join(j for j in jobs_an if j not in PIPELINE_JOBS)}")
    ui.limpiar_pantalla()

    qos = _con_qos(queue_id, qos_name)
    cmd = [sys.executable, str(CORE / "prod.py"), "--queue", queue_id, *qos]
    texto = " ".join(["makep prod -q", queue_id, *qos])
    if raw:
        cmd += ["--blocks", raw]
        texto += f" --blocks {raw}"
    if raw_job:
        cmd += ["--per-job", raw_job]
        texto += f" --per-job {raw_job}"
    if raw_an == "-" and analisis_def:
        cmd += ["--analysis", "-"]
        texto += " --analysis -"
    elif jobs_an:
        cmd += ["--analysis", *jobs_an]
        texto += f" --analysis {' '.join(jobs_an)}"
    print(texto + "\n")
    _ejecutar(cmd)
    ui.limpiar_pantalla()


def menu_replicas(ui, queue_status):
    """Inputs -> replicas: cuántas, cola GPU, QOS, bloques y análisis; enseña de dónde salen (--dry-run) y, si se
    confirma, las crea con replicas.py (makep replicas)"""
    print("Independent replicas of the system in this folder (r1, r2...): same minimization, each with its own")
    print("equilibration (different seed) and chained production. Current state:\n")
    _ejecutar_sin_pausa([sys.executable, str(CORE / "replicas.py")])
    while True:
        raw_n = input("\n(Total number of replicas + Enter, empty = return): $").strip()
        if not raw_n:
            ui.limpiar_pantalla()
            return
        if raw_n.isdigit() and int(raw_n) > 0:
            break
    queue_id, qos_name = QueueSelector.elegir(ui, queue_status, "gpu", por_defecto=cola_y_qos("replicas")[1])
    if queue_id is None:
        return
    # los de makep.conf como replicas.py: [prod] y encima [replicas] (antes solo [prod], y "empty = none" no era
    # verdad: sin --analysis replicas.py toma el de makep.conf)
    conf = valores_replicas(cargar_conf())
    bloques_def = conf.get("blocks", 200)
    while True:
        raw = input(f"(Production blocks of each replica + Enter, default {bloques_def}): $").strip()
        if not raw or (raw.isdigit() and int(raw) > 0):
            break
    analisis_def = conf.get("analysis") or []
    print("Analyses to run when each production finishes (pipeline: fulltraj is added if one of them uses it).")
    print("  " + " ".join(PIPELINE_JOBS))
    while True:
        raw_an = input(f"(Job names + Enter, '-' = none, default {' '.join(analisis_def) or 'none'}): $").strip()
        jobs_an = raw_an.replace(",", " ").split()
        if raw_an in ("", "-") or all(j in PIPELINE_JOBS for j in jobs_an):
            break
        print(f"Unknown: {' '.join(j for j in jobs_an if j not in PIPELINE_JOBS)}")
    if raw_an == "-":
        jobs_an = ["-"]  # replicas.py: --analysis - = ninguno
    ui.limpiar_pantalla()

    qos = _con_qos(queue_id, qos_name)
    cmd = [sys.executable, str(CORE / "replicas.py"), "-n", raw_n, "--queue", queue_id, *qos]
    texto = " ".join(["makep replicas -n", raw_n, "-q", queue_id, *qos])
    if raw:
        cmd += ["--blocks", raw]
        texto += f" --blocks {raw}"
    if jobs_an:
        cmd += ["--analysis", *jobs_an]
        texto += f" --analysis {' '.join(jobs_an)}"
    print(texto + "\n")
    if subprocess.run(cmd + ["--dry-run"]).returncode != 0:
        input("\nPress Enter to return...")
        ui.limpiar_pantalla()
        return
    if input("\nSubmit them? (y/n): $").strip().lower() in ("y", "s", "yes", "si", "sí"):
        _ejecutar(cmd)
    ui.limpiar_pantalla()


def _cola_cpu(ui, queue_status, comando="system"):
    """(id de cola, ["--qos", nivel] o []) para un job corto de CPU, o (None, None). Enter en el QOS: el de makep.conf
    del comando"""
    queue_id, qos_name = QueueSelector.elegir(ui, queue_status, "cpu", por_defecto=cola_y_qos(comando)[1])
    if queue_id is None:
        return None, None
    return queue_id, _con_qos(queue_id, qos_name)


def menu_sistema(ui, queue_status):
    """Inputs -> system: revisar un PDB (propuesta en system.conf) o montarlo con tleap (sistema.py)"""
    import glob
    sys.path.insert(0, str(PROG_ROOT / "prog_jobs"))
    import sistema_utils as su
    script = str(CORE / "sistema.py")
    from modulos.proyecto import BUILD
    # Donde trabaja makep system (sistema.carpeta_trabajo): 01_build/ desde la carpeta del proyecto
    base = "." if os.path.exists(su.ruta_conf()) or os.path.basename(os.path.realpath(".")) == BUILD else BUILD
    print(f"Build the system from a PDB: 1) review it (protonation, ligands, gaps... -> {su.FICHERO_CONF}),")
    print(f"2) edit {su.FICHERO_CONF} if needed, 3) build it with tleap. Current state:")
    _ejecutar_sin_pausa([sys.executable, script])
    hay_conf = os.path.exists(su.ruta_conf(base))
    opciones = [f"1. review a PDB (writes {su.FICHERO_CONF} with the proposal)"]
    if hay_conf:
        opciones.append(f"2. build the system (tleap) with {os.path.relpath(su.ruta_conf(base))}")
    opciones.append(f"{len(opciones) + 1}. return")
    ui.mostrar_menu(opciones, titulo="SYSTEM")
    eleccion = input("(Num + Enter): $").strip()
    if eleccion == "1":
        pdbs = sorted(glob.glob("*.pdb"))
        defecto = pdbs[0] if len(pdbs) == 1 else ""
        pdb = input(f"(PDB file or 4-letter code{', default ' + defecto if defecto else ''}): $").strip() or defecto
        if not pdb:
            return
        ph = input("(pH + Enter, default 7): $").strip() or "7"
        metodo = input("(protonation: pdb2pqr / propka / none, default pdb2pqr): $").strip() or "pdb2pqr"
        metodo = su.ANTIGUOS["valores"].get(metodo, metodo)
        if metodo not in su.VALIDOS["protonation"]:
            print(f"Unknown: {metodo}")
            return
        queue_id, qos = _cola_cpu(ui, queue_status)
        if queue_id is None:
            return
        cmd = [sys.executable, script, "review", pdb, "--ph", ph, "--protonation", metodo, "-q", queue_id, *qos]
    elif eleccion == "2" and hay_conf:
        p = su.leer_conf(su.ruta_conf(base))
        actual = dict(su.DEFECTOS)
        actual.update(dict(p.items("general")) if p.has_section("general") else {})
        print(f"Main options (Enter = keep the current value. They are written to {os.path.relpath(su.ruta_conf(base))}):")
        cambios = {}
        ayudas = {k: (a, v) for k, _, v, a in su.OPCIONES}
        for clave in ("force_field", "water", "box", "buffer", "salt", "cation", "chains", "crystal_waters",
                      "metal_waters", "hmr"):
            ayuda, validos = ayudas[clave]
            while True:
                valor = input(f"  {clave} = {actual[clave]}   ({' / '.join(validos) if validos else ayuda}): $").strip()
                valor = su.ANTIGUOS["valores"].get(valor, valor)
                if not valor or not validos or valor in validos:
                    break
                print(f"  {valor}: it has to be {' / '.join(validos)}")
            if valor and valor != actual[clave]:
                cambios[clave] = valor
        estados = su.estados(p)
        elegidos = []
        if estados:
            raw = input(f"(states to build: {' '.join(estados)}. Enter = all): $").strip()
            elegidos = raw.split()
        queue_id, qos = _cola_cpu(ui, queue_status)
        if queue_id is None:
            return
        cmd = [sys.executable, script, "build", "-q", queue_id, *qos]
        for k, v in cambios.items():
            cmd += ["--" + k.replace("_", "-"), v]
        if elegidos:
            cmd += ["--state"] + elegidos
        nombre = cambios.get("name", actual["name"])
        hechos = [os.path.join(base, e, f"{su.conf_estado(p, e)['general']['name']}.parm7") if e
                  else os.path.join(base, f"{nombre}.parm7") for e in (elegidos or estados or [None])]
        hechos = [h for h in hechos if os.path.exists(h)]
        if hechos:
            if input(f"Already built: {', '.join(hechos)}. Rebuild (overwrite)? (y/n): $").strip().lower() not in (
                    "y", "s", "yes", "si", "sí"):
                ui.limpiar_pantalla()
                return
            cmd.append("--overwrite")
    else:
        ui.limpiar_pantalla()
        return
    ui.limpiar_pantalla()
    print(" ".join(["makep system"] + cmd[2:]) + "\n")
    _ejecutar(cmd)
    ui.limpiar_pantalla()


def _ejecutar_sin_pausa(cmd):
    try:
        subprocess.run(cmd)
    except KeyboardInterrupt:
        pass


def menu_herramientas(ui):
    """Submenú con los comandos de consulta de la carpeta actual"""
    opciones = [
        "1. status        (state of this simulation)",
        "2. report        (HTML report of this folder)",
        "3. compare       (replicas side by side)",
        "4. makep.conf    (create / show defaults)",
        "5. queues        (jobs of the group)",
        "6. return to main menu",
    ]
    while True:
        ui.mostrar_menu(opciones, titulo="TOOLS")
        opcion = input("(Num + Enter): $").strip()
        ui.limpiar_pantalla()
        if not ui.validar_respuesta(opcion, ["1", "2", "3", "4", "5", "6"]):
            continue
        if opcion == "6":
            return
        if opcion == "1":
            _ejecutar([sys.executable, str(CORE / "status.py")])
        elif opcion == "2":
            _ejecutar([sys.executable, str(CORE / "report.py")])
        elif opcion == "3":
            print("Folders to compare (e.g. R1/dyn R2/dyn R3/dyn)")
            carpetas = input("(Folders + Enter, or Enter to search from here): $").split()
            _ejecutar([sys.executable, str(CORE / "compare.py"), *carpetas])
        elif opcion == "4":
            _ejecutar([sys.executable, str(CORE / "modulos" / "sim_config.py")])
        elif opcion == "5":
            _ejecutar(["bash", str(PROG_ROOT / "prog_bash" / "colas.sh")])
        ui.limpiar_pantalla()
