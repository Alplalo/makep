# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later
"""
Lo que SLURM contesta a un job sin enviarlo: sbatch --test-only valida la cabecera (la partición, la cuenta, las CPUs,
la GPU, la memoria) y no deja nada en la cola. makep site init elige con ello lo que escribe en el perfil de un
cluster, y makep doctor dice qué cola no aceptaría los jobs de makep. No importa config: makep site init corre sin
perfil.
"""
import re
import subprocess

from modulos import sitio

# lo que dice SLURM cuando la cuenta no puede usar la partición (no es cosa de lo que pide el job)
SIN_ACCESO = re.compile(r"invalid account|account/partition|not permitted|permission denied|access denied", re.I)

# lo que dice cuando la partición pide un QOS y el job no lleva ninguno, o uno que no es de ella
SIN_QOS = re.compile(r"\bqos specification|invalid qos", re.I)

# los tiempos que se prueban cuando SLURM no acepta el límite de la partición
TIEMPOS = ("2-00:00:00", "1-00:00:00", "12:00:00", "8:00:00", "6:00:00", "4:00:00", "3:00:00", "2:00:00", "1:00:00",
           "0:30:00")


def probar(guion, timeout=20):
    """(True, "") si SLURM aceptaría ese guion (su texto); (False, el motivo) si no; (None, el motivo) si sbatch no está
    o no contesta: no se sabe. El guion va por la entrada de sbatch, sin fichero: en el disco de red de un portal, la
    carpeta temporal no se podía borrar justo después y makep site init se paraba"""
    try:
        r = subprocess.run(["sbatch", "--test-only"], input=guion if guion.endswith("\n") else guion + "\n",
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True, timeout=timeout)
    except (OSError, subprocess.TimeoutExpired) as e:
        return None, "sbatch did not answer" if isinstance(e, subprocess.TimeoutExpired) else str(e)
    if r.returncode == 0:
        return True, ""
    lineas = [x.strip() for x in r.stdout.splitlines() if x.strip()]
    motivo = lineas[-1] if lineas else "no reason given"
    return False, re.sub(r"^(sbatch: )?(error: )?(allocation failure: )?", "", motivo)


def sin_acceso(motivo):
    """Si ese motivo de probar es que la cuenta no puede usar la partición"""
    return bool(SIN_ACCESO.search(motivo or ""))


def tiempo_aceptado(limite, acepta):
    """El --time más largo que SLURM acepta en una cola, hasta limite (texto): limite, o el primero más corto de
    TIEMPOS; None si ninguno. acepta(tiempo) es la prueba de un job que ya se sabe que vale. sinfo da el límite de la
    partición, y su QOS puede tener uno menor (MaxWall): un job con el de la partición no entraría"""
    if acepta(limite):
        return limite
    return next((t for t in TIEMPOS if sitio.segundos_tiempo(t) < sitio.segundos_tiempo(limite) and acepta(t)), None)


def guion_minimo(particion, gpu_request=None, cpus=2, tareas=1, mem_gb=8, tiempo="0:20:00", qos=None):
    """El guion de prueba de una partición que aún no está en ningún perfil, con lo que piden los jobs de makep (en el
    orden de config.cabecera_sbatch): cpus CPUs para cada una de sus tareas, en un nodo, y una GPU con gpu_request"""
    lineas = ["#!/bin/bash", "#SBATCH --job-name=makep_test", f"#SBATCH --ntasks={tareas}",
              f"#SBATCH --cpus-per-task={cpus}", "#SBATCH --nodes=1"]
    if gpu_request:
        lineas.append(f"#SBATCH {gpu_request}")
    return "\n".join(lineas + [f"#SBATCH --mem={mem_gb}G", f"#SBATCH --partition={particion}",
                               *([f"#SBATCH --qos={qos}"] if qos else []), f"#SBATCH --time={tiempo}",
                               "#SBATCH --export=NONE", "true", ""])
