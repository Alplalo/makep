#!/usr/bin/env python3
# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later
"""
Diagnóstico de estado de colas: compara el parseo interno con la salida
bruta de SLURM para validar que los conteos de CPUs/GPUs son correctos.

Uso:
    python validate_queue.py
"""

import subprocess
import sys
import os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from modulos.queue_status import QueueStatus, jobs_corriendo, gpus_tres, _expand_nodelist, no_acepta
from modulos.config import GROUP, GRUPOS, NOMBRE_SITIO, PERFIL_SITIO, PLANIFICADOR, QUEUES, gpu_excluded_nodes
from modulos.sitio import gpus_gres


# ─── helpers ────────────────────────────────────────────────────────────────

def run(cmd):
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=10)
        return r.stdout.strip(), r.returncode
    except (subprocess.TimeoutExpired, FileNotFoundError):
        return "", -1


def jobs_scontrol():
    """[{"qos", "particion", "cpus", "gpus"}] de los jobs RUNNING según scontrol show job (sus TRES asignados): la
    comprobación de lo que lee QueueStatus de squeue -O por otro camino. None si scontrol no está"""
    import re
    out, rc = run(["scontrol", "show", "job", "-o"])
    if rc != 0:
        return None
    res = []
    for line in out.splitlines():
        estado = re.search(r"\bJobState=(\S+)", line)
        if not estado or estado.group(1) != "RUNNING":
            continue
        campo = {k: (re.search(rf"\b{k}=(\S*)", line) or [None, ""])[1]
                 for k in ("QOS", "Partition", "NumCPUs", "AllocTRES", "TRES")}
        try:
            cpus = int(campo["NumCPUs"])
        except ValueError:
            cpus = 0
        res.append({"qos": campo["QOS"], "particion": campo["Partition"], "cpus": cpus,
                    "gpus": gpus_tres(campo["AllocTRES"] or campo["TRES"])})
    return res


def header(title):
    print(f"\n{'─'*64}")
    print(f"  {title}")
    print('─'*64)


def ok(msg):   print(f"  [OK]  {msg}")
def warn(msg): print(f"  [!!]  {msg}")
def info(msg): print(f"        {msg}")


# ─── sección 1: nodos y CPUs ────────────────────────────────────────────────

def check_nodes(qs):
    header("1. NODES: sinfo raw vs our parsing")

    out, rc = run(["sinfo", "-N", "-h", "-o", "%N|%P|%T|%c"])
    if rc != 0:
        warn("sinfo not available: no node data")
        return

    # Contar desde raw
    raw_totals = {}   # partition → total_cpus (solo nodos UP)
    raw_down   = {}   # partition → down_nodes
    # los nodos que no aceptan jobs y el nombre de la partición, con las reglas de QueueStatus (no_acepta,
    # _normalize_partition_name): con su propia lista, un nodo idle* o reserved y un .rstrip(".q") (que también se
    # come las q del final del nombre) daban diferencias que no lo eran
    for line in out.splitlines():
        parts = line.split("|")
        if len(parts) < 4:
            continue
        node, partition, state, cpus_str = parts[0], parts[1], parts[2], parts[3]
        partition = qs._normalize_partition_name(partition.split(",")[0])
        try:
            cpus = int(cpus_str)
        except ValueError:
            continue
        is_down = no_acepta(state)
        raw_down[partition] = raw_down.get(partition, 0) + (1 if is_down else 0)
        if not is_down:
            raw_totals[partition] = raw_totals.get(partition, 0) + cpus

    # Comparar con nuestro parseo
    stats = qs.get_queue_stats()
    for qid, qcfg in QUEUES.items():
        pname = qs._normalize_partition_name(qcfg["name"])
        parsed = stats.get(pname, {})
        p_total = parsed.get("total_cpus", 0)
        p_down  = parsed.get("down_nodes", 0)
        r_total = raw_totals.get(pname, 0)
        r_down  = raw_down.get(pname, 0)

        print(f"\n  Partition {qcfg['name']}:")
        info(f"sinfo raw  → {r_total} CPUs available, {r_down} nodes down")
        info(f"our parsing → {p_total} CPUs available, {p_down} nodes down")

        if p_total == r_total:
            ok("total_cpus coincide")
        else:
            warn(f"total_cpus DIFFERS: raw={r_total} vs parsed={p_total}")

        if p_down == r_down:
            ok("down_nodes coincide")
        else:
            warn(f"down_nodes DIFFERS: raw={r_down} vs parsed={p_down}")


# ─── sección 2: jobs running y CPUs usados ───────────────────────────────────

def check_running_jobs(qs):
    header("2. CPUs IN USE: squeue raw vs our parsing")

    # Por otro camino que QueueStatus (el %C de sinfo de cada nodo): las CPUs de los jobs RUNNING de squeue en los
    # nodos de la partición que aceptan jobs, de cualquier partición (los nodos se comparten). Los jobs de la partición
    # en un nodo que se vacía (drng) no ocupan sus CPUs libres: contarlos daba 163/64 CPUs en gpu1
    out_si, rc_si = run(["sinfo", "-N", "-h", "-o", "%N|%P|%T"])
    out, rc = run(["squeue", "-h", "-t", "RUNNING", "-o", "%P|%C|%N"])
    if rc != 0 or rc_si != 0:
        warn("squeue or sinfo not available")
        return

    usables = {}  # partición -> nodos que aceptan jobs
    for line in out_si.splitlines():
        parts = line.split("|")
        if len(parts) < 3:
            continue
        partition = qs._normalize_partition_name(parts[1].split(",")[0].strip())
        if not no_acepta(parts[2]):
            usables.setdefault(partition, set()).add(parts[0].strip())

    raw_particion, raw_nodos = {}, {}
    for line in out.splitlines():
        parts = line.split("|")
        if len(parts) < 3:
            continue
        partition = qs._normalize_partition_name(parts[0].split(",")[0].strip())
        try:
            cpus = int(parts[1].strip())
        except ValueError:
            continue
        raw_particion[partition] = raw_particion.get(partition, 0) + cpus
        nodos = _expand_nodelist(parts[2].strip())
        for p, conjunto in usables.items():
            if any(n in conjunto for n in nodos):
                raw_nodos[p] = raw_nodos.get(p, 0) + cpus

    stats = qs.get_queue_stats()
    for qid, qcfg in QUEUES.items():
        pname = qs._normalize_partition_name(qcfg["name"])
        parsed = stats.get(pname, {})
        p_used = parsed.get("cpus_used_total", 0)
        p_total = parsed.get("total_cpus", 0)
        p_free = parsed.get("cpus_free", 0)
        r_used = raw_nodos.get(pname, 0)

        print(f"\n  Partition {qcfg['name']}:")
        info(f"squeue raw  → {r_used} CPUs of RUNNING jobs (of any partition) on its nodes that accept jobs")
        info(f"squeue raw  → {raw_particion.get(pname, 0)} CPUs of RUNNING jobs of the partition (also on nodes "
             "that are draining)")
        info(f"our parsing → {p_used}/{p_total} CPUs in use, {p_free} free, "
             f"{parsed.get('draining_nodes', 0)} nodes draining")

        if p_used == r_used:
            ok("cpus_used coincide")
        else:
            warn(f"cpus_used DIFFERS: raw={r_used} vs parsed={p_used}")

        if 0 <= p_free <= p_total:
            ok(f"0 <= cpus_free <= total_cpus  ({p_free} of {p_total})")
        else:
            warn(f"cpus_free out of range: {p_free} of {p_total}")


# ─── sección 3: GPUs ────────────────────────────────────────────────────────

def check_gpus(qs):
    header("3. GPUs: sinfo raw vs our parsing")

    import re
    gpu_names = [qcfg["name"] for qcfg in QUEUES.values()]
    out_si, rc_si = run(["sinfo", "-N", "-h", "-o", "%N|%P|%T|%G"])
    # Las GPUs ocupadas de cada nodo (GresUsed): otro camino que el de QueueStatus (las asignadas a cada job, de
    # squeue -O tres-alloc). Antes las dos leían %b de squeue, el mismo campo, y siempre coincidían
    out_gu, rc_gu = run(["sinfo", "-N", "-h", "-O", "NodeList:60,Partition:60,StateLong:30,GresUsed:500"])
    out_sq, rc_sq = run(["squeue", "-h", "-t", "RUNNING", "-o", "%P|%b"])

    raw_total_gpu = {}
    raw_used_gpu  = {}
    old_used_gpu  = {}

    if rc_si == 0:
        for line in out_si.splitlines():
            parts = line.split("|")
            if len(parts) < 4:
                continue
            partition = qs._normalize_partition_name(parts[1].split(",")[0])
            gres = parts[3].strip()
            if no_acepta(parts[2]):
                continue
            for m in re.finditer(r'gpu(?::[A-Za-z0-9_.\-]+)*:(\d+)', gres):
                raw_total_gpu[partition] = raw_total_gpu.get(partition, 0) + int(m.group(1))

    if rc_gu == 0:
        for line in out_gu.splitlines():
            parts = line.split()
            if len(parts) < 4:
                continue
            node, partition = parts[0], qs._normalize_partition_name(parts[1].split(",")[0])
            if no_acepta(parts[2]) or node in gpu_excluded_nodes(partition):
                continue
            raw_used_gpu[partition] = raw_used_gpu.get(partition, 0) + gpus_gres(parts[3])
    else:
        warn("sinfo -O GresUsed not available: no independent count of the GPUs in use")

    if rc_sq == 0:  # lo que se leía antes (%b, lo pedido por nodo): para ver cuánto se escapaba
        for line in out_sq.splitlines():
            parts = line.split("|")
            if len(parts) == 2:
                partition = qs._normalize_partition_name(parts[0].split(",")[0])
                old_used_gpu[partition] = old_used_gpu.get(partition, 0) + gpus_gres(parts[1])

    gpu_stats = qs.get_gpu_queue_stats(gpu_names)
    for qid, qcfg in QUEUES.items():
        pname = qs._normalize_partition_name(qcfg["name"])
        parsed = gpu_stats.get(pname, {})
        p_total = parsed.get("total_gpus", 0)
        p_used  = parsed.get("used_gpus", 0)
        p_free  = parsed.get("free_gpus", 0)
        r_total = raw_total_gpu.get(pname, 0)
        r_used  = raw_used_gpu.get(pname, 0)

        print(f"\n  Partition {qcfg['name']}:")
        info(f"sinfo raw   → {r_total} GPUs in total (UP nodes)")
        info(f"sinfo GresUsed → {r_used} GPUs in use on its nodes (jobs of any partition)")
        info(f"squeue %b   → {old_used_gpu.get(pname, 0)} GPUs (what was read before: requested per node, empty "
             "with --gpus)")
        info(f"our parsing → total={p_total}, used={p_used}, free={p_free} (allocated to its RUNNING jobs)")

        if p_total == r_total:
            ok("total_gpus coincide")
        else:
            warn(f"total_gpus DIFFERS: raw={r_total} vs parsed={p_total}")

        if p_used == r_used:
            ok("used_gpus coincide")
        else:
            warn(f"used_gpus DIFFERS: GresUsed={r_used} vs parsed={p_used}"
                 + (" (jobs of another partition on its nodes?)" if r_used > p_used else ""))

        if p_free >= 0:
            ok(f"free_gpus >= 0  ({p_free})")
        else:
            warn(f"free_gpus is NEGATIVE: {p_free}")


# ─── sección 4: QOS usage ────────────────────────────────────────────────────

def check_qos(qs):
    header("4. QOS USAGE: squeue filtered by QOS")

    for qid, qcfg in QUEUES.items():
        pname = qcfg["name"]
        print(f"\n  Partition {pname}:")

        # Raw: los jobs RUNNING de esta partición según scontrol (sus TRES asignados), no el squeue de QueueStatus
        jobs = jobs_scontrol()
        if jobs is None:
            warn("scontrol show job not available")
            continue

        raw_by_qos = {}
        for job in jobs:
            if qs._normalize_partition_name(job["particion"].split(",")[0]) != qs._normalize_partition_name(pname):
                continue
            entry = raw_by_qos.setdefault(job["qos"], {"cpus": 0, "gpus": 0, "jobs": 0})
            entry["cpus"] += job["cpus"]
            entry["gpus"] += job["gpus"]
            entry["jobs"] += 1

        for prio, qos_cfg in qcfg.get("qos", {}).items():
            qos_name = qos_cfg.get("name", "")
            max_cpu  = qos_cfg.get("max_cpu", 0)
            max_gpu  = qos_cfg.get("max_gpu", 0)
            parsed   = qs.get_qos_usage(qos_name, pname)
            raw      = raw_by_qos.get(qos_name, {"cpus": 0, "gpus": 0, "jobs": 0})

            p_cpu, p_gpu, p_jobs = parsed.get("running_cpus", 0), parsed.get("running_gpus", 0), parsed.get("running_jobs", 0)
            r_cpu, r_gpu, r_jobs = raw["cpus"], raw["gpus"], raw["jobs"]

            print(f"\n    QOS {prio} ({qos_name}):")
            info(f"scontrol raw → jobs={r_jobs}, CPUs={r_cpu}, GPUs={r_gpu}")
            info(f"our parsing → jobs={p_jobs}, CPUs={p_cpu}, GPUs={p_gpu}")
            info(f"config limits → max_cpu={max_cpu}, max_gpu={max_gpu}")

            if p_cpu == r_cpu:
                ok("running_cpus coincide")
            else:
                warn(f"running_cpus DIFFERS: raw={r_cpu} vs parsed={p_cpu}")

            if p_gpu == r_gpu:
                ok("running_gpus coincide")
            else:
                warn(f"running_gpus DIFFERS: raw={r_gpu} vs parsed={p_gpu}")

            if p_cpu <= max_cpu:
                ok(f"CPUs within the QOS limit ({p_cpu}/{max_cpu})")
            else:
                warn(f"CPUs exceed the QOS limit: {p_cpu} > {max_cpu}")

            if p_gpu <= max_gpu:
                ok(f"GPUs within the QOS limit ({p_gpu}/{max_gpu})")
            else:
                warn(f"GPUs exceed the QOS limit: {p_gpu} > {max_gpu}")


# ─── sección 5: coherencia global ────────────────────────────────────────────

def check_global_coherence(qs):
    header("5. GLOBAL CONSISTENCY")

    stats     = qs.get_queue_stats()
    gpu_stats = qs.get_gpu_queue_stats([qcfg["name"] for qcfg in QUEUES.values()])

    for qid, qcfg in QUEUES.items():
        pname  = qs._normalize_partition_name(qcfg["name"])
        c_info = stats.get(pname, {})
        g_info = gpu_stats.get(pname, {})

        part_cpu_total = c_info.get("total_cpus", 0)
        part_gpu_total = g_info.get("total_gpus", 0)

        print(f"\n  Partition {qcfg['name']}:")
        info(f"Partition total: {part_cpu_total} CPU, {part_gpu_total} GPU")

        for prio, qos_cfg in qcfg.get("qos", {}).items():
            max_cpu = qos_cfg.get("max_cpu", 0)
            max_gpu = qos_cfg.get("max_gpu", 0)
            info(f"QOS {prio}: max {max_cpu} CPU, {max_gpu} GPU")

            if max_cpu <= part_cpu_total or part_cpu_total == 0:
                ok(f"max_cpu QOS {prio} <= partition CPUs ({max_cpu} <= {part_cpu_total})")
            else:
                warn(f"max_cpu QOS {prio} > partition CPUs: {max_cpu} > {part_cpu_total} "
                     f"(partition misreporting or wrong config?)")

            if max_gpu <= part_gpu_total or part_gpu_total == 0:
                ok(f"max_gpu QOS {prio} <= partition GPUs ({max_gpu} <= {part_gpu_total})")
            else:
                warn(f"max_gpu QOS {prio} > partition GPUs: {max_gpu} > {part_gpu_total} "
                     f"(wrong config?)")

        # auto del menú prueba los QOS en el orden del perfil y se queda con el último si no cabe en ninguno: el de
        # después da al menos lo mismo que el de antes (en el clúster de origen, low >= normal; antes esos dos nombres,
        # a mano)
        niveles = list(qcfg.get("qos", {}).items())
        for (antes, ca), (despues, cd) in zip(niveles, niveles[1:]):
            for clave, unidad in (("max_cpu", "CPU"), ("max_gpu", "GPU")):
                if clave not in ca or clave not in cd:
                    continue
                if cd[clave] >= ca[clave]:
                    ok(f"{despues} {unidad} limit >= {antes} ({cd[clave]} >= {ca[clave]})")
                else:
                    warn(f"{despues} {unidad} limit < {antes}: config the wrong way round?")


# ─── sección 6: límites reales de SLURM vs nuestro config ───────────────────

def check_slurm_qos_config():
    """
    Compara los límites MaxTRES del QOS en SLURM contra los del perfil de sitio (config.QUEUES).
    Si difieren hay que actualizar el perfil.
    """
    header("6. QOS LIMITS: sacctmgr vs the site profile")

    import re

    for qid, qcfg in QUEUES.items():
        print(f"\n  Partition {qcfg['name']}:")
        for prio, qos_cfg in qcfg.get("qos", {}).items():
            qos_name = qos_cfg.get("name", "")
            cfg_cpu  = qos_cfg.get("max_cpu", 0)
            cfg_gpu  = qos_cfg.get("max_gpu", 0)

            out, rc = run(["sacctmgr", "-n", "-P", "show", "qos", f"name={qos_name}",
                           "format=Name,MaxTRESPerUser,GrpTRES,MaxTRESPerAccount"])
            if rc != 0 or not out.strip():
                info(f"sacctmgr not available or QOS '{qos_name}' not found")
                continue

            def parse_tres(tres_str):
                """Extrae cpu y gpu de un string TRES (cpu=X,gres/gpu=Y)."""
                cpu = re.search(r'\bcpu=(\d+)', tres_str)
                gpu = re.search(r'gres/gpu=(\d+)', tres_str)
                return (int(cpu.group(1)) if cpu else None,
                        int(gpu.group(1)) if gpu else None)

            slurm_cpu, slurm_gpu = None, None
            for line in out.splitlines():
                parts = line.strip().split("|")
                # columns: Name | MaxTRESPerUser | GrpTRES | MaxTRESPerAccount
                for i, field_name in enumerate(["MaxTRESPerUser", "GrpTRES", "MaxTRESPerAccount"], start=1):
                    if len(parts) <= i or not parts[i].strip():
                        continue
                    c, g = parse_tres(parts[i])
                    if c is not None and slurm_cpu is None:
                        slurm_cpu = c
                    if g is not None and slurm_gpu is None:
                        slurm_gpu = g

            print(f"\n    QOS {prio} ({qos_name}):")
            # Mostrar el raw output para referencia
            raw_fields = out.splitlines()[0] if out.strip() else ""
            info(f"sacctmgr raw → {raw_fields}")
            info(f"Our config → max_cpu={cfg_cpu}, max_gpu={cfg_gpu}")

            if slurm_cpu is None:
                info("SLURM defines no CPU limit via TRES for this QOS")
                info("  (SLURM may apply the limit at node/partition level)")
            elif slurm_cpu == cfg_cpu:
                ok(f"max_cpu matches SLURM TRES ({cfg_cpu})")
            else:
                warn(f"max_cpu DIFFERS: SLURM={slurm_cpu} vs profile={cfg_cpu}: update {PERFIL_SITIO}")

            if slurm_gpu is None:
                info("SLURM defines no GPU limit via TRES for this QOS")
                info("  (SLURM may apply the limit at node/partition level)")
            elif slurm_gpu == cfg_gpu:
                ok(f"max_gpu matches SLURM TRES ({cfg_gpu})")
            else:
                warn(f"max_gpu DIFFERS: SLURM={slurm_gpu} vs profile={cfg_gpu}: update {PERFIL_SITIO}")


# ─── sección 7: nodos por QOS (accesibilidad) ────────────────────────────────

def check_node_accessibility(qs):
    """
    Muestra la topología de nodos y verifica el estado de ocupación.
    Nota: los nodos pueden ser COMPARTIDOS entre grupos (los de groups en el perfil).
    El primer QOS de cada cola (en el clúster de origen, normal) limita el cupo de cada grupo, no reserva nodos
    exclusivos.
    """
    header("7. NODE TOPOLOGY AND USAGE")

    import re

    for qid, qcfg in QUEUES.items():
        pname = qcfg["name"]
        print(f"\n  Partition {pname}:")

        # Nodos UP en la partición con sus recursos
        out_si, rc = run(["sinfo", "-N", "-h", "-o", "%N|%T|%c|%G", "--partition", pname])
        if rc != 0:
            warn("sinfo no disponible")
            continue

        nodes_up   = {}  # name → {cpus, gpus}
        nodes_down = []

        for line in out_si.splitlines():
            parts = line.split("|")
            if len(parts) < 4:
                continue
            node, state, cpus_str, gres = parts[0].strip(), parts[1].strip().lower(), parts[2].strip(), parts[3].strip()
            if no_acepta(state):  # la regla de QueueStatus
                nodes_down.append(node)
                continue
            gpus = sum(int(m.group(1)) for m in re.finditer(r'gpu(?::[A-Za-z0-9_\-]+)*:(\d+)', gres))
            try:
                cpus = int(cpus_str)
            except ValueError:
                cpus = 0
            nodes_up[node] = {"cpus": cpus, "gpus": gpus}

        info(f"UP nodes   ({len(nodes_up)}): {', '.join(sorted(nodes_up.keys()))}")
        if nodes_down:
            info(f"DOWN nodes ({len(nodes_down)}): {', '.join(sorted(nodes_down))}")
        else:
            info("DOWN nodes: none")

        total_cpus = sum(v["cpus"] for v in nodes_up.values())
        total_gpus = sum(v["gpus"] for v in nodes_up.values())
        info(f"Total UP resources: {total_cpus} CPU, {total_gpus} GPU")
        info(f"Per node: {total_cpus // max(len(nodes_up), 1)} CPU, "
             f"{total_gpus // max(len(nodes_up), 1)} GPU")
        # el QOS del cupo del grupo: el primero de la cola en el perfil, el que auto prueba antes (en el clúster de origen,
# normal:
        # antes ese nombre escrito aquí)
        nivel, cfg_nivel = next(iter(qcfg.get("qos", {}).items()), ("", {}))
        if len(GRUPOS) > 1:  # sin qos en la cola, el cupo lo pone SLURM (el QOS de la cuenta)
            quien = f"the {nivel} QOS" if nivel else "SLURM"
            info(f"(Nodes shared by {', '.join(GRUPOS)}: {quien} limits the quota per group)")

        # Ver dónde están corriendo los jobs de ese QOS (con sus GPUs asignadas: jobs_corriendo, no %b)
        normal_qos = cfg_nivel.get("name", "")
        grupo_qos = f" ({GROUP})" if GROUP else ""  # el grupo del perfil (antes, escrito a mano)
        if normal_qos:
            jobs = jobs_corriendo(particion=pname) or []
            normal_nodes = set()
            for job in jobs:
                if job["qos"] == normal_qos:
                    normal_nodes.update(_expand_nodelist(job["nodos"]))

            if normal_nodes:
                info(f"{nivel.capitalize()} QOS{grupo_qos} jobs run on: {', '.join(sorted(normal_nodes))}")
            else:
                info(f"No RUNNING jobs with the {nivel} QOS{grupo_qos} now")

            # Mostrar occupación total del nodo (todos los grupos). Un job de varios nodos cuenta entero en cada uno
            node_cpu_used = {}
            node_gpu_used = {}
            for job in jobs:
                for n in _expand_nodelist(job["nodos"]):
                    node_cpu_used[n] = node_cpu_used.get(n, 0) + job["cpus"]
                    node_gpu_used[n] = node_gpu_used.get(n, 0) + job["gpus"]

            if node_cpu_used:
                info("Actual usage per node (ALL groups):")
                for n in sorted(nodes_up.keys()):
                    cap_cpu = nodes_up[n]["cpus"]
                    cap_gpu = nodes_up[n]["gpus"]
                    u_cpu   = node_cpu_used.get(n, 0)
                    u_gpu   = node_gpu_used.get(n, 0)
                    info(f"  {n}: {u_cpu}/{cap_cpu} CPU, {u_gpu}/{cap_gpu} GPU in use")
            else:
                info("No RUNNING jobs in this partition now")

            # Detectar jobs de otros QOS corriendo en los nodos del grupo
            group_nodes = qcfg.get("group_nodes", [])
            if group_nodes:
                info(f"Group nodes in config: {', '.join(group_nodes)}")
                intrusos = []
                for job in jobs:
                    if job["qos"] == normal_qos:
                        continue  # es del QOS del cupo, no es intruso
                    for gnode in group_nodes:
                        if gnode in _expand_nodelist(job["nodos"]):
                            intrusos.append(f"{job['qos']} on {gnode} ({job['cpus']} CPU, {job['gpus']} GPU)")
                if intrusos:
                    warn("Jobs of OTHER QOS running on the group nodes:")
                    for i in intrusos:
                        warn(f"  → {i}")
                    warn(f"The 'free' count for the {nivel} QOS may be overestimated")
                else:
                    ok("No jobs of other QOS on the group nodes")


# ─── main ────────────────────────────────────────────────────────────────────

def cabecera_sitio(nombre):
    """El recuadro del principio, con el nombre del sitio del perfil (antes, escrito a mano). Del ancho de
    antes y de las cabeceras (header: 64 con los bordes), o más si el nombre no cabe"""
    titulo = f"QUEUE AND QOS DIAGNOSTICS: {nombre or 'site'}"
    ancho = max(62, len(titulo) + 4)
    return "\n".join(["╔" + "═" * ancho + "╗", "║" + titulo.center(ancho) + "║", "╚" + "═" * ancho + "╝"])


def main():
    print(cabecera_sitio(NOMBRE_SITIO))
    if PLANIFICADOR == "local":  # sin SLURM: lo de la cola local lo mira makep doctor
        print("  The site profile has scheduler = local: there are no SLURM queues to check here.\n"
              "  makep doctor checks the CPUs and the GPUs of the local queue against this computer.")
        return

    qs = QueueStatus()

    check_nodes(qs)
    check_running_jobs(qs)
    check_gpus(qs)
    check_qos(qs)
    check_global_coherence(qs)
    check_slurm_qos_config()
    check_node_accessibility(qs)

    print(f"\n{'─'*64}")
    print("  Diagnostics finished.")
    print("  [OK] = matches  |  [!!] = check")
    print('─'*64)


if __name__ == "__main__":
    main()
