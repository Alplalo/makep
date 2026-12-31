# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

import os
import sys

from modulos.config import (
    MAX_PROCESSOR_ATTEMPTS,
    MIN_PROCESSORS,
    MAX_JOB_CPUS,
    QUEUES,
    INPUT_DEFAULT_CPU_QUEUE_ID,
    INPUT_DEFAULT_GPU_QUEUE_ID,
    nombre_qos,
    QOS_DEFECTO,
)
from modulos.queue_status import QueueStatus
from modulos.queue_selector import QueueSelector
from modulos.validator import FileValidator, EXT_RESTART
from modulos.sim_config import cola_y_qos
# el protocolo de min y eq (escribirlo, leerlo de una carpeta): modulos/protocolo.py
from modulos.protocolo import (TEMPERATURA, tiene_membrana, escribir_min, escribir_sub_eq, escribir_in_eq,
                               partida_eq, quitar_pasos_intermedios)
# (validator pone prog_jobs en el path)
from restricciones import mascaras_min  # noqa: E402


def temperatura_conf():
    """temperature de makep.conf (general o [replicas]) o TEMPERATURA"""
    from modulos.sim_config import cargar, valores_job
    try:
        return float(valores_job(cargar(), "replicas").get("temperature") or TEMPERATURA)
    except (OSError, ValueError):
        return TEMPERATURA


def minimizaciones_hechas(raiz):
    """[(restart min2 desde la raíz, nota)] de las minimizaciones hechas del proyecto (de cada estado). La nota, la de
    min_check si paró sin converger (por pasos con el GMAX alto, o por la búsqueda en línea), o "" """
    from modulos import proyecto, flujo
    import comprobar_min
    res = []
    for e in proyecto.estados(raiz) or [None]:
        mdir = proyecto.carpeta_min(raiz, e)
        hecha = flujo.restart_min2(mdir, proyecto.nombre(raiz, e))
        if hecha:
            res.append((os.path.relpath(hecha, raiz), comprobar_min.nota_sin_converger(comprobar_min.leer(mdir) or {})))
    return res


class InputManager:
    def __init__(self, ui, amino_acids, inicial_nombre, dir_trabajo, logger=None):
        self.ui = ui
        self.amino_acids = amino_acids
        self.inicial_nombre = inicial_nombre
        self.dir_trabajo = dir_trabajo
        self.logger = logger
        self.queue_status = QueueStatus()

    def _queue_config(self, queue_id, default_id):
        """Configuración de la cola elegida (o la de por defecto, o la primera)"""
        return QUEUES.get(queue_id) or QUEUES.get(default_id) or next(iter(QUEUES.values()))

    def _prompt_restraints(self):
        """Pregunta al usuario si quiere usar restraints durante la equilibración."""
        while True:
            self.ui.escribir_lento("Apply restraints in equilibration?")
            self.ui.mostrar_menu(["1. yes", "2. no"], titulo="RESTRAINTS")
            answer = input("(Num + Enter): $").strip()
            self.ui.limpiar_pantalla()
            if self.ui.validar_respuesta(answer, ["1", "2"]):
                return answer == "1"

    def _prompt_min_hecha(self, hechas):
        """Con una minimización ya hecha en el proyecto (hechas: sus restarts min2): seguirla (--continue: la que paró
        sin converger, o por la búsqueda en línea), rehacerla desde el build (--overwrite) o volver (None). Antes el
        menú solo decía "already minimized"."""
        while True:
            self.ui.escribir_lento(f"Already minimized ({', '.join(r for r, _ in hechas)}). What now?")
            for r, nota in hechas:
                if nota:
                    self.ui.escribir_lento(f"{r}: {nota}")
            self.ui.mostrar_menu([
                "1. go on from it (makep min --continue): for a minimization that stopped before it converged",
                "2. minimize again from the build (makep min --overwrite)", "3. back"], titulo="MINIMIZATION")
            answer = input("(Num + Enter): $").strip()
            self.ui.limpiar_pantalla()
            if self.ui.validar_respuesta(answer, ["1", "2", "3"]):
                return {"1": "--continue", "2": "--overwrite"}.get(answer)

    def _prompt_protocolo_eq(self):
        """El protocolo de la equilibración del menú 5.2: True = el clásico (eq_heat y eq_press, el de antes), False =
        por pasos con el soluto sujeto (el de makep replicas)"""
        while True:
            self.ui.escribir_lento("Which equilibration protocol?")
            self.ui.mostrar_menu([
                "1. step by step: the solute restrained to the minimized structure while heating, released in "
                "eq_step2 and eq_step3, then eq_press free (with a membrane, the 6 steps of CHARMM-GUI). The one of "
                "makep replicas",
                "2. classic: eq_heat (0 -> T in 1 ns NVT, no positional restraints) and eq_press (5 ns NPT)"],
                titulo="EQUILIBRATION PROTOCOL")
            answer = input("(Num + Enter): $").strip()
            self.ui.limpiar_pantalla()
            if self.ui.validar_respuesta(answer, ["1", "2"]):
                return answer == "2"

    def which_input(self):
        respuestas_posibles = ["1", "2", "3", "4", "5", "6"]
        try:
            while True:
                self.ui.escribir_lento("What input do you need?")
                opciones = [
                    "1. minimization",
                    "2. equilibration",
                    "3. production (chained blocks, submits them)",
                    "4. replicas (same minimization, eq + production each)",
                    "5. system from a PDB (protonation, ligands, tleap)",
                    "6. return to menu"
                ]
                self.ui.mostrar_menu(opciones, titulo="INPUTS")
                input_usuario = input("(Num + Enter): $").strip()
                self.ui.limpiar_pantalla()
                if not self.ui.validar_respuesta(input_usuario, respuestas_posibles):
                    continue
                if input_usuario == "6":
                    return
                self.which_input_assign(input_usuario)
        except KeyboardInterrupt:
            self.ui.limpiar_pantalla()
            sys.exit(0)

    def which_input_assign(self, input_usuario):
        if input_usuario == "1":
            input_procesadores = self._prompt_processors(max_intentos=3)
            if input_procesadores is None:
                self.ui.escribir_lento("Error: No valid number of processors selected.")
                if self.logger:
                    self.logger.log_input_creation("minimization", success=False)
                return

            queue_id, qos_name = QueueSelector.elegir(self.ui, self.queue_status, "cpu", min_cpus=input_procesadores,
                                                      por_defecto=cola_y_qos("min")[1])
            if queue_id is None:
                return

            from modulos import proyecto
            if proyecto.raiz() is not None:  # proyecto de makep system: makep min (02_min/, la envía)
                from modulos.menu_extra import _ejecutar, _con_qos, CORE
                cmd = [sys.executable, str(CORE / "minimizacion.py"), "-q", str(queue_id),
                       *_con_qos(queue_id, qos_name), "--cpus", str(input_procesadores)]
                hechas = minimizaciones_hechas(proyecto.raiz())
                if hechas:
                    opcion = self._prompt_min_hecha(hechas)
                    if opcion is None:
                        return
                    cmd.append(opcion)
                print(" ".join(["makep min"] + cmd[2:]) + "\n")
                _ejecutar(cmd)
                return
            print("- Creating minimization inputs with the group protocol...")
            try:
                self.inputs_minimizar(input_procesadores, queue_id, qos_name=qos_name)
                print(f"  - Minimization inputs and submit script created in: {self.dir_trabajo}")
                if self.logger:
                    self.logger.log_input_creation("minimization", input_procesadores, success=True)
            except ValueError as exc:
                self.ui.escribir_lento(f"Error: {exc}")
                if self.logger:
                    self.logger.log_error("INPUT_CREATION", str(exc))
                return
        elif input_usuario == "2":
            queue_id, qos_name = QueueSelector.elegir(self.ui, self.queue_status, "gpu",
                                                      por_defecto=cola_y_qos("replicas")[1])
            if queue_id is None:
                return

            restraints = self._prompt_restraints()
            clasico = self._prompt_protocolo_eq()

            self.ui.limpiar_pantalla()
            print("Creating equilibration inputs with the " + ("classic protocol..." if clasico else
                                                               "step by step protocol..."))
            try:
                pasos = self.inputs_equilibrar(queue_id, restraints=restraints, qos_name=qos_name, clasico=clasico)
                print(f"  - Equilibration inputs ({', '.join(f'{x}.in' for x in pasos)}) and submit script created "
                      f"in: {self.dir_trabajo}")
                if self.logger:
                    self.logger.log_input_creation("equilibration", success=True)
            except ValueError as exc:
                self.ui.escribir_lento(f"Error: {exc}")
                if self.logger:
                    self.logger.log_error("INPUT_CREATION", str(exc))
                return
        elif input_usuario == "3":
            from modulos.menu_extra import menu_produccion
            menu_produccion(self.ui, self.queue_status)
        elif input_usuario == "4":
            from modulos.menu_extra import menu_replicas
            menu_replicas(self.ui, self.queue_status)
        elif input_usuario == "5":
            from modulos.menu_extra import menu_sistema
            menu_sistema(self.ui, self.queue_status)

    def _parse_positive_int(self, value):
        try:
            return int(value)
        except (TypeError, ValueError):
            return None

    def _prompt_processors(self, max_intentos=None):
        if max_intentos is None:
            max_intentos = MAX_PROCESSOR_ATTEMPTS
        intentos = 0
        try:
            while intentos < max_intentos:
                self.ui.escribir_lento("How many processors do you want to use?")
                input_procesadores = input("(Num + Enter): $").strip()
                self.ui.limpiar_pantalla()
                input_procesadores = self._parse_positive_int(input_procesadores)
                if input_procesadores is None:
                    self.ui.escribir_lento("Error: I need an integer value")
                elif input_procesadores > MAX_JOB_CPUS:  # el nodo más grande del perfil (antes 32, los de gpu1)
                    self.ui.escribir_lento(f"Error: The maximum number of processors is {MAX_JOB_CPUS} (the "
                                           f"biggest node of the site profile)")
                elif input_procesadores < MIN_PROCESSORS:
                    self.ui.escribir_lento(f"Error: The minimum number of processors is {MIN_PROCESSORS}")
                else:
                    return input_procesadores
                intentos += 1
            return None
        except KeyboardInterrupt:
            self.ui.limpiar_pantalla()
            sys.exit(0)

    def inputs_minimizar(self, input_procesadores, queue_id=INPUT_DEFAULT_CPU_QUEUE_ID, qos_name=None):
        archivo_top_normal = FileValidator.check_top_file()
        print(f"  - Reading {archivo_top_normal}...")
        mascara_h, mascara_solvente = mascaras_min(archivo_top_normal)
        prefijo = os.path.splitext(archivo_top_normal)[0]
        archivo_crd = FileValidator.check_crd_file()  # .crd / .inpcrd
        queue_config = self._queue_config(queue_id, INPUT_DEFAULT_CPU_QUEUE_ID)
        if qos_name is None:
            qos_name = nombre_qos(queue_config, QOS_DEFECTO)
        escribir_min(archivo_top_normal, archivo_crd, input_procesadores, queue_config, qos_name,
                     f"{self.inicial_nombre}_{prefijo}_min", mascara_h, mascara_solvente,
                     membrana=tiene_membrana(archivo_top_normal))

    def inputs_equilibrar(self, queue_id=INPUT_DEFAULT_GPU_QUEUE_ID, restraints=False, qos_name=None, clasico=False):
        archivo_top_normal = FileValidator.check_top_file()
        prefijo = os.path.splitext(archivo_top_normal)[0]
        # Restart de la minimización: el que haya (cualquier extensión) o el que dejará sub_min.sh
        min2 = next((f"{prefijo}_min2{ext}" for ext in EXT_RESTART if os.path.exists(f"{prefijo}_min2{ext}")),
                    f"{prefijo}_min2.rst")
        gpu_queue_config = self._queue_config(queue_id, INPUT_DEFAULT_GPU_QUEUE_ID)
        if qos_name is None:
            qos_name = nombre_qos(gpu_queue_config, QOS_DEFECTO)
        partida = partida_eq(archivo_top_normal, min2)  # las aguas de los metales que se sujetan
        membrana, pasos = self.crear_in_eq(archivo_top_normal, restraints=restraints, coords=partida, clasico=clasico)
        escribir_sub_eq(prefijo, archivo_top_normal, min2, gpu_queue_config, qos_name,
                        f"{self.inicial_nombre}_{prefijo}_eq", restraints=restraints, membrana=membrana, pasos=pasos)
        return pasos

    def crear_in_eq(self, top, restraints=False, coords=None, clasico=False):
        """Los .in de la equilibración con las restricciones posicionales que se sueltan poco a poco (con membrana, los
        pasos de CHARMM-GUI), o los dos de antes (clasico). (¿con membrana?, [pasos])"""
        membrana = tiene_membrana(top)
        if clasico:
            quitados = quitar_pasos_intermedios()
            if quitados:
                print(f"  - Removed {', '.join(quitados)}, of the step by step protocol written here before (makep "
                      "status reads the steps from the .in files of the folder)")
        pasos = escribir_in_eq(restraints=restraints, membrana=membrana, top=top, temperatura=temperatura_conf(),
                               coords=coords, clasico=clasico)
        return membrana, pasos
