# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

import os
import re
from datetime import datetime
from modulos.config import LOG_DEFECTO, abrir_compartido, crear_compartido, ruta_log

CABECERA = "=== makep program log ===\n\n"


class Logger:
    """Simple logger"""

    def __init__(self, nombre_usuario, dir_trabajo=None):
        self.nombre_usuario = nombre_usuario
        self.dir_trabajo = dir_trabajo or os.getenv("PWD", "UNKNOWN")
        self.log_path = ruta_log()  # MAKEP_LOG: en otro sitio, o None (apagado: no se escribe nada)
        self._ensure_log_file()

    def _ensure_log_file(self):
        """Create log file if it doesn't exist"""
        if self.log_path:
            try:
                if self.log_path == LOG_DEFECTO:  # ~/.makep: la primera vez de esta cuenta
                    os.makedirs(os.path.dirname(self.log_path), exist_ok=True)
                crear_compartido(self.log_path, CABECERA)
            except OSError as e:  # una carpeta que no existe o sin permiso (MAKEP_LOG): avisar y seguir sin registro
                print(f"Warning: Could not write to log: {e}")
                self.log_path = None

    def _format_message(self, action, status, details=""):
        """Format log message with timestamp, user and working directory"""
        timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
        msg = (f"[{timestamp}] User: {self.nombre_usuario} | Dir: {self.dir_trabajo} | Action: {action} | "
               f"Status: {status}")
        if details:
            msg += f" | Details: {details}"
        return msg

    def log_action(self, action, status, details=""):
        """Log an action with status"""
        if not self.log_path:
            return
        try:
            msg = self._format_message(action, status, details)
            with abrir_compartido(self.log_path, "a", CABECERA) as f:
                f.write(msg + "\n")
        except Exception as e:
            print(f"Warning: Could not write to log: {e}")

    def log_job_submission(self, job_name, queue, cpus, success=True, job_id=None):
        """Log job submission"""
        status = "SUCCESS" if success else "FAILED"
        details = f"job={job_name}, queue={queue}, cpus={cpus}"
        if job_id:
            details += f", job_id={job_id}"
        self.log_action("JOB_SUBMISSION", status, details)

    def log_input_creation(self, input_type, num_processors=None, success=True):
        """Log input file creation"""
        status = "SUCCESS" if success else "FAILED"
        details = f"type={input_type}"
        if num_processors:
            details += f", processors={num_processors}"
        self.log_action("INPUT_CREATION", status, details)

    def log_error(self, action, error_msg):
        """Log an error"""
        self.log_action(action, "ERROR", error_msg)


def apuntar_envio(guion, job_id, error=None, despues=None):
    """Una línea en el registro de makep por cada envío de proyecto.sbatch (min, la equilibración, prod, system,
    landscape): solo se apuntaban los análisis de jobs.py. Del guion, su nombre de job, cola, QOS y CPUs (las líneas
    #SBATCH de config.cabecera_sbatch); quién, como el menú (el nombre de su cuenta en el perfil)."""
    from modulos.config import POSIBLES_NOMBRES
    campos = []
    try:
        with open(guion) as f:
            for linea in f:
                m = re.match(r"#SBATCH --(job-name|partition|qos|cpus-per-task)=(\S+)", linea)
                if m:
                    campos.append(f"{m.group(1)}={m.group(2)}")
    except OSError:
        pass
    usuario = os.getenv("USER") or "UNKNOWN"
    nombre = POSIBLES_NOMBRES.get(usuario, usuario)
    detalles = ", ".join([f"script={os.path.basename(guion)}"] + campos
                         + ([f"after={despues}"] if despues else [])
                         + ([f"job_id={job_id}"] if job_id else [f"error={error}"]))
    Logger(nombre, os.getcwd()).log_action("SBATCH", "SUCCESS" if job_id else "FAILED", detalles)
