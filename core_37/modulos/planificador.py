# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later
"""
El planificador de colas: lo que makep le pide desde el portal. Enviar un guion (con dependencia de otros), los jobs
del usuario en cola, cómo acabaron los que ya no están, la memoria que pidió uno y cancelar. Con SLURM: sbatch,
squeue, sacct y scancel, y fuera de aquí nada del portal los llama. Lo demás de SLURM que lee makep no es del flujo:
la carga de las colas del menú (queue_status.py), validate_queue, makep doctor y makep site init.

Con scheduler = local en el perfil, lo mismo con la cola local de este ordenador (cola_local.py): sus respuestas
tienen la forma de las de SLURM (las líneas de squeue con sus campos, los estados de sacct), y quien pregunta no
distingue.

Quien envía o pregunta lo hace por proyecto.sbatch y proyecto.squeue (el registro de makep, no enviar dos veces sin
saber qué hay en cola), y status por estados_sacct y memoria_pedida.
"""
import re
import subprocess

if __package__ in (None, ""):
    from modulos import config
else:
    from . import config


def local():
    """El módulo de la cola local si el perfil dice scheduler = local, o None (SLURM)"""
    if config.PLANIFICADOR != "local":
        return None
    if __package__ in (None, ""):
        from modulos import cola_local
    else:
        from . import cola_local
    return cola_local


def enviar(guion, despues=None):
    """sbatch --parsable de un guion; con despues (un id de job o una lista), afterok de ellos con
    --kill-on-invalid-dep=yes. -> (id del job, None) o, si sbatch falla o no se puede ejecutar, (None, el motivo).
    Antes, sin sbatch, el FileNotFoundError llegaba a quien llamaba y min, system, prod, replicas y landscape daban
    una traza"""
    if local():
        return local().enviar(guion, despues, config.recursos_locales())
    cmd = ["sbatch", "--parsable"]
    if despues:
        ids = despues if isinstance(despues, (list, tuple)) else [despues]
        cmd += [f"--dependency=afterok:{':'.join(str(x) for x in ids)}", "--kill-on-invalid-dep=yes"]
    try:
        r = subprocess.run(cmd + [guion], capture_output=True, text=True)
    except OSError as e:
        job, error = None, f"sbatch could not run ({e})"
    else:
        job, error = (None, r.stderr.strip()) if r.returncode != 0 else (r.stdout.strip().split(";")[0], None)
    return job, error


def consultar(campos, usuario):
    """La salida de squeue -h -u <usuario> -o <campos> (los jobs del usuario en cola o corriendo, una línea cada uno),
    o None si squeue no responde (no está, tarda más de 10 s o acaba con error). En el modo local, la cola de este
    ordenador, y antes arranca su corredor si tiene jobs y no corre (el ordenador se apagó con ellos en cola)"""
    if local():
        local().asegurar_corredor()
        return local().consultar(campos)
    try:
        r = subprocess.run(["squeue", "-h", "-u", usuario, "-o", campos],
                           capture_output=True, text=True, timeout=10)
        ok = r.returncode == 0
    except (OSError, subprocess.SubprocessError):
        ok = False
    return r.stdout if ok else None


def estados_sacct(ids):
    """{id: (estado, duración)} con una sola llamada a sacct"""
    if not ids:
        return {}
    if local():
        return local().estados(ids)
    try:
        r = subprocess.run(
            ["sacct", "-n", "-X", "-P", "-j", ",".join(str(i) for i in ids),
             "--format=JobID,State,Elapsed"],
            capture_output=True, text=True, timeout=10,
        )
    except (FileNotFoundError, subprocess.TimeoutExpired):
        return {}
    estados = {}
    for linea in r.stdout.splitlines():
        partes = linea.split("|")
        if len(partes) >= 3 and partes[0].isdigit():
            estados[int(partes[0])] = (partes[1].split()[0], partes[2])
    return estados


def memoria_pedida(job_id):
    """GB que pidió el job (ReqMem de sacct: '16G', '4000M', '2000Mc' = por CPU...), None si no se sabe (en el modo
    local: un job no pide memoria)"""
    if local():
        return None
    try:
        r = subprocess.run(["sacct", "-n", "-X", "-P", "-j", str(job_id), "--format=ReqMem,AllocCPUS"],
                           capture_output=True, text=True, timeout=10)
    except (FileNotFoundError, subprocess.TimeoutExpired):
        return None
    m = re.match(r"\s*([\d.]+)([KMGT])([cn]?)\|(\d*)", r.stdout)
    if not m:
        return None
    gb = float(m.group(1)) * {"K": 1 / 1024 ** 2, "M": 1 / 1024, "G": 1, "T": 1024}[m.group(2)]
    if m.group(3) == "c" and m.group(4):  # SLURM antiguo: por CPU
        gb *= int(m.group(4))
    return gb


def cancelar(ids):
    """scancel de esos ids -> (código de salida, lo que dijo si falló). OSError o SubprocessError si no se pudo
    correr o no contestó en 30 s"""
    if local():
        return local().cancelar(ids)
    r = subprocess.run(["scancel"] + list(ids), capture_output=True, text=True, timeout=30)
    return r.returncode, (r.stderr or r.stdout).strip() if r.returncode != 0 else ""
