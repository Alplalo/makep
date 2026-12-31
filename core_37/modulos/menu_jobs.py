# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
El menú de los jobs sueltos y los análisis (opciones 1-4 de makep): lo que pregunta cada uno y la línea de órdenes de
makep submit-<job> que arma con lo contestado y corre (submit_job.py). No envía nada por su cuenta: lo que escribe el
guion y lo envía es jobs.py. Pipeline y tools, en menu_extra.py
"""

import os
import re
import shlex
import sys

from modulos.config import (
    UPDATES_PATH,
    QUEUES,
    JOBS_CONFIG,
    JOBS_POR_SCRIPT,
    TRAMO_JOBS,
    FRAMES_KEY,
    mem_job,
    con_gpu,
    MIN_PROCESSORS,
    MAX_JOB_CPUS,
    STRIP_KEY,
    SUPER_REF_JOBS,
    nombre_corto,
)
from modulos.validator import FileValidator
from modulos import proyecto
from modulos.sim_config import cargar as cargar_conf, valores_job, job_params_desde, validar_tramo
from modulos.validar_envio import motivo_no_enviar, fichero_medidas
from modulos.queue_status import QueueStatus
from modulos.jobs import DEFAULT_STRIP_MASK

# prog_jobs/utils.py, el mismo módulo que usan los scripts (proyecto pone prog_jobs en el path)
import utils as job_utils  # noqa: E402


# ------------------------------------------------------------------ el tramo y el stride en el menú
# rmsd, cluster y pca los preguntan con los suyos (FRAMES_KEY); los demás análisis con tramo (TRAMO_JOBS), con estas
# piezas: lo mismo que --range y --stride de makep submit-<job>, con sus valores por defecto dichos como en su ayuda
def donde_stride(job_script):
    """Dónde va el stride de un análisis en los parámetros de envia_job: (clave, subclave o None), o None sin stride.
    mmgbsa no tiene stride sino cuántos frames (--frames, repartidos en el tramo)"""
    c = JOBS_POR_SCRIPT.get(job_script, {})
    if job_script == "sasa":
        return ("SASA_STRIDE", None)
    if job_script == "measures":
        return ("MEDIDAS", "stride")
    if job_script == "mmgbsa":
        return ("MMGBSA", "frames")
    if c.get("params") and "stride" in (c.get("opciones") or []):
        return (c["params"], "stride")
    return None


def opcion_stride(donde):
    """La opción de makep submit-<job> del stride que va en donde (donde_stride): --frames en mmgbsa, --stride en los
    demás"""
    return "--" + (donde[1] if donde[1] == "frames" else "stride")


def lee_param(job_params, donde):
    clave, sub = donde
    return job_params.get(clave) if sub is None else (job_params.get(clave) or {}).get(sub)


def ayudas_cli(job_script):
    """{dest: (por defecto, ayuda)} de las opciones de makep submit-<job> (submit_job.create_parser): el menú dice
    de su tramo y su stride lo mismo que la línea de órdenes"""
    import argparse
    import submit_job  # (importa este módulo: al pedirlo, no al cargarlo)
    p = submit_job.create_parser()
    sub = next(a for a in p._actions if isinstance(a, argparse._SubParsersAction))
    return {a.dest: (a.default, a.help or "") for a in sub.choices[job_script]._actions}


def texto_tramo_defecto(job_script, ayudas):
    """El tramo por defecto de un análisis en palabras ('all', 'the last 50 %'...): el de JOBS_CONFIG"""
    tramo = JOBS_POR_SCRIPT.get(job_script, {}).get("tramo") or "all"
    if tramo == "--percent" and "percent" in ayudas:
        return f"the last {ayudas['percent'][0]:g} %"
    return tramo


def texto_stride_defecto(ayudas):
    """El stride por defecto de un análisis en palabras, de la ayuda de su --stride ('10', 'the smallest that keeps
    2000 frames'...: --max-frames con su número)"""
    m = re.search(r"\(default: (.*)\)\s*$", (ayudas.get("stride") or (None, ""))[1])
    texto = m.group(1) if m else "1"
    n = re.search(r"default: (\d+)", (ayudas.get("max_frames") or (None, ""))[1])
    if n:
        texto = re.sub(r"--max-frames( frames)?", f"{n.group(1)} frames", texto)
    return texto


class MenuJobs:
    """El menú de los jobs: core.py lo crea y llama a which_job con la opción elegida"""

    def __init__(self, ui, nombre_usuario, inicial_nombre, input_manager, logger=None):
        self.ui = ui
        self.nombre_usuario = nombre_usuario
        self.inicial_nombre = inicial_nombre
        self.input_manager = input_manager
        self.logger = logger
        self.queue_status = QueueStatus()

    @staticmethod
    def _conf_job(job_script):
        """Valores de makep.conf (carpeta actual) que aplican a este job"""
        return valores_job(cargar_conf(), job_script)

    def _carpeta_de_dinamica(self, opcion):
        """Los jobs sueltos y los análisis van en la carpeta de una dinámica: en la del proyecto o en rN se dice dónde
        (False). En 01_build, 02_min o rN/eq, aquí si está lo que pide el job de la opción (1-3; 4, los análisis: el top
        y una trayectoria): rst2pdb con el top y los restarts de la minimización o de la equilibración"""
        d = proyecto.lugar(".")
        if d["tipo"] in ("raiz", "estado"):
            texto = ("This is the folder of the replicas: the analyses run in each one (rN/prod). From here, "
                     "6 (pipeline) submits them in every replica, or cd rN/prod and makep")
        elif d["tipo"] == "replica":
            texto = f"This is replica {os.path.basename(d['replica'])}: its run is in {proyecto.PROD}/ (cd prod and makep)"
        elif d["tipo"] in ("build", "min", "eq"):
            job = JOBS_CONFIG.get(opcion, {}).get("script") if opcion != "4" else None
            falta = FileValidator.falta_para(FileValidator.requiere_de([job]) if job else ["top", "nc"])
            if not falta:
                return True
            texto = (f"{proyecto.aqui_no(d, 'submit-' + job.replace('_', '-') if job else 'the analyses')}. Not here: "
                     f"{falta[0].lower()}{falta[1:]}")
        else:
            return True
        self.ui.escribir_lento(texto)
        input("Press Enter to return to the menu...")
        return False

    def which_job(self, input_usuario):
        # pipeline y tools (menu_extra), al usarlos
        from modulos.menu_extra import menu_pipeline, menu_herramientas
        if input_usuario == "6":
            menu_pipeline(self)
            return
        elif input_usuario == "7":
            menu_herramientas(self.ui)
            return
        elif input_usuario == "8":
            self.mostrar_updates()
            return
        elif input_usuario == "9":
            self.ui.limpiar_pantalla()
            sys.exit(0)
        elif input_usuario == "5":
            self.input_manager.which_input()
            return
        elif input_usuario in ["1", "2", "3", "4"] and not self._carpeta_de_dinamica(input_usuario):
            return
        elif input_usuario == "4":
            # Submenú de análisis
            self.mostrar_menu_analysis()
            return
        elif input_usuario in ["1", "2", "3"]:
            self.enviar_desde_menu(input_usuario)

    def enviar_desde_menu(self, opcion):
        """Menú: el job de la opción (1-3 o un análisis, 4.x). Antes de preguntar nada, lo que no deja enviarlo aquí
        (los ficheros que pide, lo que el top no tiene, measures sin su fichero); luego las CPUs, la cola y el QOS, y lo
        de cada job (_preguntas_job), y lo envía makep submit-<job> con esa línea de órdenes, que se enseña. El menú no
        envía por su cuenta: él y la línea de órdenes dan el mismo job"""
        from modulos.menu_extra import _ejecutar, _con_qos, CORE
        job_config = JOBS_CONFIG[opcion]
        job_script = job_config["script"]
        conf = self._conf_job(job_script)
        fijos = job_params_desde(job_script, conf)  # lo que fija makep.conf no se pregunta: lo pone submit_job.py
        try:
            # sin la completa sí se envía: makep submit-<job> pone fulltraj delante
            FileValidator.check_for_job(job_script, fijos.get(job_config.get("params") or "") or {}, completa=False)
            motivo = motivo_no_enviar(job_script)
        except ValueError as e:
            motivo = str(e)
            if self.logger:
                self.logger.log_error("JOB_VALIDATION", motivo)
        if motivo:
            self.ui.escribir_lento(f"Error: {motivo}")
            input("Press Enter to return to the menu...")
            return
        if job_script == "measures" and not self._medidas_listas(fijos):
            return
        n_cpus = self._prompt_n_cpus(default=conf.get("cpus", job_config.get("n_cpus", 1)))
        if n_cpus is None:
            return
        queue_id, qos_name = self.which_queue("gpu" if con_gpu(job_config)[0] else "cpu", n_cpus, conf.get("qos"))
        if queue_id is None:
            return
        opciones = self._preguntas_job(job_script, fijos, n_cpus)
        if opciones is None:
            return
        argv = ["-q", nombre_corto(QUEUES[queue_id]), *_con_qos(queue_id, qos_name),
                "-c", str(n_cpus)] + opciones
        print(f"makep submit-{job_script.replace('_', '-')} " + " ".join(shlex.quote(a) for a in argv) + "\n")
        _ejecutar([sys.executable, str(CORE / "submit_job.py"), job_script] + argv)
        self.ui.limpiar_pantalla()

    # Lo que dice el menú de los frames de rmsd, cluster y pca (FRAMES_KEY)
    ETIQUETA_FRAMES = {"rmsd": "RMSD/RMSF frame", "cluster": "frame analysis", "pca": "PCA frame"}

    def _preguntas_job(self, job_script, fijos, n_cpus):
        """Menú: lo que pregunta cada job, como sus opciones de makep submit-<job> (["--range", "50%", "--stride",
        "3"]), o None si se cancela, en el orden de siempre: el tramo y el stride de los análisis que no los preguntan
        aparte, el strip, la referencia externa, el método y qué agrupar de cluster, los frames de
        rmsd, cluster y pca y su memoria. Lo que fija makep.conf (fijos, de job_params_desde) no se pregunta"""
        job_config = JOBS_POR_SCRIPT[job_script]
        opciones = []
        if job_script in TRAMO_JOBS and job_script not in FRAMES_KEY:
            opciones += self._prompt_tramo_stride(job_script, fijos)
        strip_key = STRIP_KEY.get(job_script)
        if strip_key and strip_key not in fijos:  # fulltraj, rst2pdb, rmsd
            strip = self._prompt_strip_options(job_config.get("etiqueta", job_script.upper()))
            if strip is None:
                return None
            if strip["remove_membrane"]:  # (lo de por defecto no se escribe: makep.conf no dice nada del strip)
                opciones.append("--remove-membrane")
            if strip["strip_mask"] != DEFAULT_STRIP_MASK:  # "": sin máscara
                opciones += ["--strip-mask", strip["strip_mask"]]
        if job_script in SUPER_REF_JOBS and "SUPER_REF" not in fijos:
            super_ref = self._prompt_super_ref()
            if super_ref is False:  # cancelado
                return None
            if super_ref:
                opciones += ["--super-ref", super_ref["ref"]] + (["--super-top", super_ref["top"]]
                                                                 if super_ref.get("top") else [])
        if job_script == "cluster":
            for clave, opcion, pregunta in (("CLUSTERING_METHOD", "--method", self._prompt_clustering_method),
                                            ("CLUSTERING_TARGET", "--target", self._prompt_clustering_target)):
                if clave not in fijos:
                    valor = pregunta()
                    if valor is None:
                        return None
                    opciones += [opcion, valor]
        if job_script in FRAMES_KEY and FRAMES_KEY[job_script] not in fijos:  # rmsd, cluster, pca
            frames = self._prompt_frame_parameters(self.ETIQUETA_FRAMES.get(job_script, "frame"))
            opciones += (["--range", frames["tramo"]] if frames.get("tramo") else []) \
                + (["--stride", str(frames["stride"])] if frames["stride"] != 1 else [])
        if job_script in ("cluster", "pca") and "MEM_GB" not in fijos:
            mem = self._prompt_mem_gb(default_gb=mem_job(job_config, n_cpus, None, con_gpu(job_config)[0]))
            opciones += ["--mem", str(mem)]
        return opciones

    def _medidas_listas(self, fijos):
        """Menú, measures: sin su fichero (measures.txt, o el file de makep.conf) ni medidas en makep.conf, ofrece
        crearlo con ejemplos de este sistema (makep submit-measures --init) y no envía. True: se sigue con el envío"""
        from modulos.menu_extra import _ejecutar, CORE
        mp = fijos.get("MEDIDAS") or {}
        fichero = mp.get("fichero") or fichero_medidas()
        if mp.get("medida") or os.path.exists(fichero):
            return True
        respuesta = input(f"There is no {fichero}. Create it with commented examples for this "
                          "system? (y/n): $").strip().lower()
        if respuesta in ("y", "s", "yes", "si", "sí"):
            _ejecutar([sys.executable, str(CORE / "submit_job.py"), "measures", "--init"]
                      + (["--file", fichero] if mp.get("fichero") else []))
        else:
            print(f"Nothing submitted: measures reads {fichero}. Template with examples of this system: "
                  "makep submit-measures --init")
            input("Press Enter to return to the menu...")
        return False

    def _prompt_frame_parameters(self, label):
        """Generic prompt for frame range parameters (start, stop, stride)."""
        try:
            self.ui.escribir_lento(f"Configure {label} parameters:")
            total_frames = self._try_get_total_frames()
            if total_frames is not None:
                self.ui.escribir_lento(f"Total frames available: {total_frames}")

            # Tramo como en la CLI (--tramo): 50%, 500-1100ns, 20000-40000; Enter = el de por defecto del job
            tramo = None
            self.ui.escribir_lento("Part of the trajectory: 50% = last half, 500-1100ns, 20000-40000 (frames), all")
            while True:
                texto = input("(Range or Enter for default): $").strip()
                if not texto:
                    break
                try:
                    tramo = validar_tramo(texto)
                    break
                except ValueError as e:
                    print(e)
            start, stop = 1, None

            self.ui.escribir_lento("Stride - analyze every N frames (default: 1):")
            while True:  # antes int() sin comprobar: una letra acababa en una traza
                stride_input = input("(Stride or Enter for default): $").strip()
                if not stride_input:
                    stride = 1
                    break
                if stride_input.isdigit() and int(stride_input) > 0:
                    stride = int(stride_input)
                    break
                print("The stride is a whole number above 0")

            self.ui.limpiar_pantalla()
            frames = {"start": start, "stop": stop, "stride": stride}
            if tramo:
                frames["tramo"] = tramo
            return frames
        except KeyboardInterrupt:
            self.ui.limpiar_pantalla()
            sys.exit(0)

    def _prompt_tramo_stride(self, job_script, fijos):
        """Menú: el tramo y el stride de un análisis que no los pregunta aparte (TRAMO_JOBS sin FRAMES_KEY): sus
        opciones de makep submit-<job> (["--range", "50%", "--stride", "3"]. mmgbsa: --frames, cuántos frames). Lo que
        ya fija makep.conf (fijos) no se pregunta, y Enter deja el del job"""
        opciones = []
        try:
            ayudas = ayudas_cli(job_script)
            total = self._try_get_total_frames()
            if total is not None:
                self.ui.escribir_lento(f"Total frames available: {total}")
            if not fijos.get("TRAMO"):
                self.ui.escribir_lento("Part of the trajectory: 50% = last half, 500-1100ns, 20000-40000 (frames), all "
                                       f"(Enter: {texto_tramo_defecto(job_script, ayudas)})")
                while True:
                    texto = input("(Range or Enter for default): $").strip()
                    if not texto:
                        break
                    try:
                        opciones += ["--range", validar_tramo(texto)]
                        break
                    except ValueError as e:
                        print(e)
            donde = donde_stride(job_script)
            if donde and lee_param(fijos, donde) is None:
                if job_script == "mmgbsa":
                    self.ui.escribir_lento("Frames to compute, spread over the range "
                                           f"(Enter: {(ayudas.get('frames') or (200,))[0]})")
                    pide = "(Frames or Enter for default): $"
                else:
                    self.ui.escribir_lento(f"Stride - one frame out of N (Enter: {texto_stride_defecto(ayudas)})")
                    pide = "(Stride or Enter for default): $"
                while True:
                    texto = input(pide).strip()
                    if not texto:
                        break
                    if texto.isdigit() and int(texto) > 0:
                        opciones += [opcion_stride(donde), str(int(texto))]
                        break
                    print("A whole number above 0")
            self.ui.limpiar_pantalla()
        except KeyboardInterrupt:
            self.ui.limpiar_pantalla()
            sys.exit(0)
        return opciones

    def _prompt_mem_gb(self, default_gb=4):
        """Prompt user for SLURM memory allocation in GB."""
        try:
            opciones = [
                f"1. {default_gb}G (default)",
                "2. 8G",
                "3. 16G",
                "4. 32G",
                "5. custom",
            ]
            self.ui.escribir_lento("How much memory does the job need?")
            self.ui.mostrar_menu(opciones, titulo="MEMORY (GB)")
            choice = input("(Num + Enter): $").strip()
            self.ui.limpiar_pantalla()
            presets = {"1": default_gb, "2": 8, "3": 16, "4": 32}
            if choice in presets:
                return presets[choice]
            elif choice == "5":
                self.ui.escribir_lento("Enter memory in GB (integer):")
                raw = input("(GB + Enter): $").strip()
                self.ui.limpiar_pantalla()
                try:
                    return max(1, int(raw))
                except ValueError:
                    self.ui.escribir_lento(f"Invalid value, using {default_gb}G")
                    return default_gb
            else:
                return default_gb
        except KeyboardInterrupt:
            self.ui.limpiar_pantalla()
            sys.exit(0)

    def mostrar_menu_analysis(self):
        """Mostrar submenú de análisis"""
        try:
            while True:
                # Los análisis son los "4.x" de JOBS_CONFIG: un job nuevo sale aquí solo
                analisis = [k for k in JOBS_CONFIG if k.startswith("4.")]
                menu_to_job = {str(i): k for i, k in enumerate(analisis, start=1)}
                volver = str(len(analisis) + 1)
                respuestas_posibles = list(menu_to_job) + [volver]
                opciones = [f"{i}. {JOBS_CONFIG[k].get('menu', JOBS_CONFIG[k]['script'])}" for i, k in menu_to_job.items()]
                opciones.append(f"{volver}. return to main menu")

                self.ui.mostrar_menu(opciones, titulo="ANALYSIS OPTIONS")
                input_usuario = input("(Num + Enter): $").strip()
                self.ui.limpiar_pantalla()

                if not self.ui.validar_respuesta(input_usuario, respuestas_posibles):
                    continue

                if input_usuario == volver:
                    return

                self.enviar_desde_menu(menu_to_job[input_usuario])
        except KeyboardInterrupt:
            self.ui.limpiar_pantalla()
            sys.exit(0)

    def mostrar_updates(self):
        self.ui.limpiar_pantalla()
        try:
            with open(UPDATES_PATH, "r") as f:
                print(f.read())
        except FileNotFoundError:
            self.ui.escribir_lento("Updates file not found.")
        self.ui.escribir_lento("\nPress Enter to return to the menu...")
        input()
        self.ui.limpiar_pantalla()

    def which_queue(self, queue_type="cpu", min_cpus=1, por_defecto=None):
        """(id de la cola, nombre del QOS) del menú de los jobs, o (None, None): QueueSelector.elegir con Enter en el
        QOS = por_defecto (el qos de makep.conf del job) o QOS_DEFECTO"""
        from modulos.queue_selector import QueueSelector
        return QueueSelector.elegir(self.ui, self.queue_status, queue_type, min_cpus=min_cpus, menu_title="QUEUES",
                                    return_label="return to menu", por_defecto=por_defecto)

    def _prompt_n_cpus(self, default=None):
        """Prompt user for number of CPUs. Enter accepts the default."""
        try:
            while True:
                hint = f"default: {default}" if default else f"1-{MAX_JOB_CPUS}"
                self.ui.escribir_lento(f"How many CPUs? [{hint}]")
                raw = input("(Num + Enter, or Enter for default): $").strip()
                self.ui.limpiar_pantalla()
                if not raw and default is not None:
                    return default
                try:
                    n = int(raw)
                except ValueError:
                    self.ui.escribir_lento("Error: I need an integer value")
                    continue
                if n < MIN_PROCESSORS:
                    self.ui.escribir_lento(f"Error: minimum is {MIN_PROCESSORS}")
                elif n > MAX_JOB_CPUS:
                    self.ui.escribir_lento(f"Error: maximum is {MAX_JOB_CPUS}")
                else:
                    return n
        except KeyboardInterrupt:
            self.ui.limpiar_pantalla()
            sys.exit(0)

    def _prompt_strip_options(self, label):
        """Generic prompt for strip options (membrane removal + mask selection)."""
        try:
            default_strip_mask = DEFAULT_STRIP_MASK
            self.ui.escribir_lento(f"For {label}, do you want to remove membrane residues if present?")
            self.ui.mostrar_menu(["1. yes", "2. no", "3. cancel"], titulo=f"{label} MEMBRANE")
            input_mem = input("(Num + Enter): $").strip()
            self.ui.limpiar_pantalla()
            if input_mem == "1":
                remove_membrane = True
            elif input_mem == "2":
                remove_membrane = False
            else:
                return None

            self.ui.escribir_lento(f"For {label}, mask for strip: default, custom or none?")
            self.ui.mostrar_menu(
                [f"1. default mask ({default_strip_mask})", "2. custom mask", "3. no mask", "4. cancel"],
                titulo=f"{label} STRIP MASK"
            )
            input_mask = input("(Num + Enter): $").strip()
            self.ui.limpiar_pantalla()
            if input_mask == "1":
                strip_mask = default_strip_mask
            elif input_mask == "2":
                self.ui.escribir_lento("Enter custom strip mask (without leading ':')")
                custom_mask = input("(Mask + Enter): $").strip()
                self.ui.limpiar_pantalla()
                if not custom_mask:
                    self.ui.escribir_lento("Error: Empty mask, using default mask")
                    strip_mask = default_strip_mask
                else:
                    strip_mask = custom_mask
            elif input_mask == "3":
                strip_mask = ""
            else:
                return None

            return {"remove_membrane": remove_membrane, "strip_mask": strip_mask}
        except KeyboardInterrupt:
            self.ui.limpiar_pantalla()
            sys.exit(0)

    def _prompt_super_ref(self):
        """
        Pregunta si alinear a una referencia externa (super_ref).
        Devuelve None (no), False (cancelar) o {"ref": ..., "top": ...}.
        """
        try:
            self.ui.escribir_lento("Do you want to align to an external reference structure (super_ref)?")
            self.ui.mostrar_menu(
                ["1. no, use this simulation's reference (default)",
                 "2. yes, a PDB or rst/top I already have",
                 "3. cancel"],
                titulo="ALIGN REFERENCE"
            )
            choice = input("(Num + Enter): $").strip()
            self.ui.limpiar_pantalla()
            if choice in ("", "1"):
                return None
            if choice != "2":
                return False

            self.ui.escribir_lento("Path to the reference (PDB, or rst/rst7/crd). Relative to this folder or absolute:")
            ref = input("(Path + Enter): $").strip()
            self.ui.limpiar_pantalla()
            if not ref:
                return False
            top = None
            if not ref.lower().endswith(".pdb"):
                self.ui.escribir_lento("Path to the topology of that reference (.top/.parm7):")
                top = input("(Path + Enter): $").strip() or None
                self.ui.limpiar_pantalla()
            return {"ref": ref, "top": top}
        except KeyboardInterrupt:
            self.ui.limpiar_pantalla()
            sys.exit(0)

    def _prompt_clustering_method(self):
        """Prompt user for clustering method and parameters"""
        try:
            self.ui.escribir_lento("Which clustering method do you want to use?")
            opciones = [
                "1. hieragglo (hierarchical agglomerative, default)",
                "2. dbscan (density-based clustering)",
                "3. kmeans (k-means clustering)",
                "4. dpeaks (density peaks)",
                "5. cancel"
            ]
            self.ui.mostrar_menu(opciones, titulo="CLUSTERING METHOD")
            input_method = input("(Num + Enter): $").strip()
            self.ui.limpiar_pantalla()
            
            if input_method == "1":
                return "hieragglo"
            elif input_method == "2":
                return "dbscan"
            elif input_method == "3":
                return "kmeans"
            elif input_method == "4":
                return "dpeaks"
            elif input_method == "5":
                return None
            else:
                self.ui.escribir_lento("Error: Invalid option")
                return None
        except KeyboardInterrupt:
            self.ui.limpiar_pantalla()
            sys.exit(0)

    def _prompt_clustering_target(self):
        """Prompt user for what to cluster: protein, ligands, or both."""
        try:
            self.ui.escribir_lento("What do you want to cluster?")
            opciones = [
                "1. all (protein + ligands/cofactors)",
                "2. protein only",
                "3. ligands/cofactors only",
                "4. cancel"
            ]
            self.ui.mostrar_menu(opciones, titulo="CLUSTERING TARGET")
            choice = input("(Num + Enter): $").strip()
            self.ui.limpiar_pantalla()
            if choice == "1":
                return "all"
            elif choice == "2":
                return "protein"
            elif choice == "3":
                return "ligands"
            else:
                return None
        except KeyboardInterrupt:
            self.ui.limpiar_pantalla()
            sys.exit(0)

    def _try_get_total_frames(self):
        """Try to compute total frames from an Amber trajectory in the cwd."""
        frames_files = [f for f in os.listdir() if f.endswith("mdfull.frames")]
        if frames_files:
            try:
                with open(frames_files[0], "r") as f:
                    return int(f.read().strip())
            except (ValueError, OSError):
                pass

        # Cabecera NetCDF de la trayectoria completa: no necesita Amber
        # (en el portal no hay cpptraj ni ncdump)
        for archivo in sorted(os.listdir()):
            if archivo.endswith("mdfull.nc"):
                n_frames = job_utils.netcdf_num_frames(archivo)
                if n_frames:
                    return n_frames

        try:
            files = FileValidator.check_required_files(["top", "nc"])
        except ValueError:
            return None

        archivo_top = files.get("top")
        archivo_full = files.get("nc")
        if not archivo_top or not archivo_full:
            return None

        # su cabecera NetCDF (el portal no tiene cpptraj ni ncdump: el respaldo con ellos no corría nunca)
        return job_utils.netcdf_num_frames(archivo_full)


        return None
