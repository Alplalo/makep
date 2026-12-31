# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

import os
import sys

from modulos.config import JOBS_PATH, JOBS_POR_SCRIPT, PIPELINE_DEPENDE_DE, requiere_job, lee_trayectoria

if JOBS_PATH not in sys.path:
    sys.path.insert(0, JOBS_PATH)
from utils import (EXT_TOP, EXT_RESTART, EXT_COORD, EXT_TRAYECTORIA, es_top_stripeado,  # noqa: E402
                   trayectorias_completas, filtrar_chunks)


class FileValidator:
    """Validates required files for jobs and input generation"""

    @staticmethod
    def check_top_file():
        """Check if .top file exists in current directory"""
        top_files = sorted(f for f in os.listdir() if f.endswith(EXT_TOP))
        if not top_files:
            raise ValueError("No topology file found in the working directory")
        originales = [f for f in top_files if not es_top_stripeado(f)]
        return (originales or top_files)[0]

    @staticmethod
    def check_crd_file():
        """Las coordenadas de partida de la minimización (menú 5.1 fuera de un proyecto): .crd/.inpcrd o, si no hay,
        el .rst7 de tleap (antes no se aceptaba)"""
        crd_files = sorted(f for f in os.listdir() if f.endswith(EXT_COORD)) \
            or sorted(f for f in os.listdir() if f.endswith(".rst7"))
        if not crd_files:
            raise ValueError("No coordinate file (.crd/.inpcrd/.rst7) found in the working directory")
        return crd_files[0]
    
    @staticmethod
    def check_rst_file():
        """Check if .rst file exists in current directory"""
        rst_files = sorted(f for f in os.listdir() if f.endswith(EXT_RESTART))
        if not rst_files:
            raise ValueError("No restart file found in the working directory")
        return rst_files[0]
    
    @staticmethod
    def check_nc_file():
        """Los trozos de una dinámica o una trayectoria completa en la carpeta. Las de la equilibración no (los jobs
        no las leen: filtrar_chunks): en rN/eq, fulltraj se enviaba y fallaba en el nodo"""
        nc_files = sorted(f for f in os.listdir() if f.endswith(EXT_TRAYECTORIA))
        if not nc_files:
            raise ValueError("No trajectory file found in the working directory")
        validos = sorted(filtrar_chunks(nc_files)) + trayectorias_completas()
        if not validos:
            raise ValueError(f"Only trajectories of the equilibration or the minimization here ({', '.join(nc_files)}): "
                             "the analyses read the chunks of a production run")
        return validos[0]

    @staticmethod
    def check_amber2gromacs_xtc():
        """Check if amber2gromacs folder with .xtc exists in current directory"""
        amber_dir = os.path.join(os.getcwd(), "amber2gromacs")
        if not os.path.isdir(amber_dir):
            raise ValueError("No amber2gromacs folder found in the working directory (pca reads the .xtc of amb2gro: "
                             "makep pipeline --jobs pca adds amb2gro before it)")
        xtc_files = [f for f in os.listdir(amber_dir) if f.endswith(".xtc")]
        if not xtc_files:
            raise ValueError("No .xtc file found inside amber2gromacs")
        return os.path.join(amber_dir, xtc_files[0])
    
    @staticmethod
    def check_required_files(file_types):
        """
        Validate multiple required files
        
        Args:
            file_types: list of file types to check (e.g., ["top", "crd"])
        
        Returns:
            dict with file paths or raises ValueError
        """
        result = {}
        
        if "top" in file_types:
            result["top"] = FileValidator.check_top_file()
        
        if "crd" in file_types:
            result["crd"] = FileValidator.check_crd_file()

        if "rst" in file_types:
            result["rst"] = FileValidator.check_rst_file()

        if "nc" in file_types:
            result["nc"] = FileValidator.check_nc_file()

        return result

    @staticmethod
    def requiere_de(jobs):
        """Lo que piden esos jobs en la carpeta ("requiere" de JOBS_CONFIG), sin el .xtc de pca (lo hace amb2gro)"""
        tipos = {r for j in jobs for r in JOBS_POR_SCRIPT.get(j, {}).get("requiere", ["top"]) if r != "xtc"}
        return sorted(tipos)

    @staticmethod
    def falta_para(requiere):
        """Lo primero que falta en esta carpeta de requiere (top, rst, nc...), o None si está todo. Con esto se decide
        dónde se envía un job: aquí si tiene lo que necesita, sea la carpeta que sea (rst2pdb en 02_min o en rN/eq,
        con su top y sus restarts: antes no se dejaba porque no era la producción)"""
        try:
            FileValidator.check_required_files(requiere)
        except ValueError as e:
            return str(e)
        return None

    @staticmethod
    def check_for_job(job_name, opciones=None, completa=True):
        """
        Check required files for specific job type
        
        Args:
            job_name: script del job (JOBS_CONFIG: lo que pide está en su "requiere")
            opciones: sus opciones propias (config.requiere_job)
            completa: si pide ya la trayectoria completa. False en el menú: corre makep submit-<job>, que pone
                fulltraj delante si hace falta (submit_job.previos_del_job)
        
        Returns:
            dict with required files or raises ValueError
        """
        if job_name not in JOBS_POR_SCRIPT:
            raise ValueError(f"Unknown job: {job_name}")
        requiere = requiere_job(job_name, opciones)
        result = FileValidator.check_required_files([r for r in requiere if r != "xtc"])
        # Los que leen la trayectoria completa: los trozos de la producción no valen (antes se encolaba y fallaba
        # en el nodo con "No full trajectory file found")
        if completa and PIPELINE_DEPENDE_DE.get(job_name) == "fulltraj" and lee_trayectoria(job_name, opciones) \
                and not trayectorias_completas():
            raise ValueError(f"there is no full trajectory (*mdfull.nc) here yet. makep pipeline -q <queue> --jobs "
                             f"{job_name} puts fulltraj before it")
        if "xtc" in requiere:  # pca: el .xtc de amb2gro
            result["amber2gromacs_xtc"] = FileValidator.check_amber2gromacs_xtc()
        return result
