# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

import argparse
import atexit
import sys
from modulos.config import AMINO_ACIDS, POSIBLES_NOMBRES, USUARIOS_PERMITIDOS
from modulos.env_utils import who_ejec
from modulos.input_manager import InputManager
from modulos.menu_jobs import MenuJobs
from modulos.ui_helpers import UI
from modulos.logger import Logger


class Core:
    def __init__(self):
        self.nombre_usuario, self.dir_trabajo = who_ejec(POSIBLES_NOMBRES, USUARIOS_PERMITIDOS)
        
        self.inicial_nombre = self.nombre_usuario[0]
        self.indeciso = False

        self.ui = UI(self.nombre_usuario)
        self.logger = Logger(self.nombre_usuario, self.dir_trabajo)
        self.input_manager = InputManager(
            self.ui,
            AMINO_ACIDS,
            self.inicial_nombre,
            self.dir_trabajo,
            self.logger,
        )
        self.job_manager = MenuJobs(
            self.ui,
            self.nombre_usuario,
            self.inicial_nombre,
            self.input_manager,
            self.logger,
        )

    def run(self):
        # El hámster dormido sale con cualquier salida: opción 9, Ctrl+C en cualquier menú, Ctrl+D...
        atexit.register(self.ui.despedir)
        self.ui.limpiar_pantalla()
        self.ui.saludar(f"Hello {self.nombre_usuario}, what do you need?")
        try:
            while True:
                if self.indeciso:
                    self.ui.escribir_lento("I'm still here. What do you need?", velocidad=self.ui.VELOCIDAD_SALUDO)

                respuestas_posibles = ["1", "2", "3", "4", "5", "6", "7", "8", "9"]
                opciones = [
                    "1. fulltraj",
                    "2. rst2pdb",
                    "3. amber2gromacs",
                    "4. analysis",
                    "5. inputs",
                    "6. pipeline (chained jobs)",
                    "7. tools (status, report, compare...)",
                    "8. version notes",
                    "9. exit"
                ]

                self.ui.mostrar_menu(opciones, titulo="OPTIONS")
                input_usuario = input("(Num + Enter): $").strip()
                self.ui.limpiar_pantalla()
                if not self.ui.validar_respuesta(input_usuario, respuestas_posibles):
                    continue
                self.job_manager.which_job(input_usuario)
                self.indeciso = True
        except (KeyboardInterrupt, EOFError):
            self.ui.limpiar_pantalla()
            sys.exit(0)


if __name__ == "__main__":
    argparse.ArgumentParser(prog="makep core", description="The interactive menu of makep (the same as makep with "
                            "nothing else).").parse_args()
    core = Core()
    try:
        core.run()
    except (KeyboardInterrupt, EOFError):  # Ctrl+C / Ctrl+D en un submenú que no lo recoge
        sys.exit(0)
