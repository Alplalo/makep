# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

import subprocess
import re
from typing import Dict, List, Optional

from modulos import config
from modulos.config import gpu_excluded_nodes
from modulos.sitio import gpus_gres


# Nodos a ignorar por partición, p.ej. {"gpu1_lab": {"node11"}}
EXCLUDED_HOSTS_BY_QUEUE = {}

# Las GPUs de un job son las que tiene asignadas: tres-alloc de squeue -O ("cpu=8,mem=10G,node=1,gres/gpu=2,
# gres/gpu:rtx_3080=2"). Antes se leía %b, que es tres_per_node: vacío en un job que pide la GPU con --gpus (gpu2
# daba 1 de 6 ocupadas con las 6 ocupadas) y lo de un nodo en un job de varios. Con eso _auto_select_qos mandaba
# al QOS normal sin cupo. Los campos de squeue -O van con su ancho (sin separador): los nodos al final, que es el
# único que puede ir vacío; los demás no llevan espacios
CAMPOS_SQUEUE = (("jobid", 30), ("qos", 60), ("partition", 60), ("numcpus", 12), ("tres-alloc", 1000),
                 ("nodelist", 1000))


def gpus_tres(texto):
    """Las GPUs de una cadena de TRES de SLURM: las de gres/gpu y, si solo vienen por tipo (gres/gpu:rtx_3080=2),
    la suma de los tipos. Con las dos, cada tipo repite parte del total: sumarlas todas contaba el doble"""
    total, por_tipo, hay_total = 0, 0, False
    for tipo, n in re.findall(r"gres/gpu(:[^=,\s]+)?=(\d+)", texto or ""):
        if tipo:
            por_tipo += int(n)
        else:
            total += int(n)
            hay_total = True
    return total if hay_total else por_tipo


# Estados de sinfo (%T, o %t abreviado) de un nodo que no acepta jobs nuevos. "drain" cubre draining (drng: los jobs
# que tiene siguen hasta acabar), drained y los combinados (mixed+drain); "reserv", reserved (%T) y resv (%t);
# "unk", unknown
NO_ACEPTA = ("down", "drain", "drng", "fail", "maint", "reserv", "resv", "inval", "unk")


def no_acepta(estado):
    """True si un nodo en ese estado de sinfo no acepta jobs nuevos. También uno que no responde (idle*, mixed*): sus
    CPUs salían libres"""
    estado = (estado or "").strip().lower()
    return estado.endswith("*") or any(t in estado for t in NO_ACEPTA)


def drenando(estado):
    """True si el nodo está vaciándose: no acepta jobs nuevos pero aún corre los que tiene (draining, drng, o los
    combinados de versiones nuevas de SLURM: mixed+drain, allocated+drain, completing+drain; idle+drain es drained)"""
    estado = (estado or "").lower()
    return ("draining" in estado or estado.startswith("drng")
            or ("drain" in estado and any(t in estado for t in ("mix", "alloc", "comp"))))


def cpus_nodo(texto):
    """(asignadas, libres, otras, total) del %C de sinfo de un nodo ("20/12/0/32"); None si no se entiende"""
    try:
        a, i, o, t = (int(x) for x in (texto or "").strip().split("/"))
    except ValueError:
        return None
    return a, i, o, t


def barra(carga, largo=15):
    """La barra de carga de una cola, de 0 a largo caracteres aunque la carga se salga de 0-100 %"""
    llenos = max(0, min(largo, int(largo * carga / 100)))
    return "█" * llenos + "░" * (largo - llenos)


def nodos_fuera(fuera, drenando_, total=None):
    """"2 down, 2 draining of 6 nodes": los nodos que no aceptan jobs, los que se vacían (drng) aparte"""
    partes = [f"{fuera - drenando_} down"] if fuera > drenando_ else []
    partes += [f"{drenando_} draining"] if drenando_ else []
    return ", ".join(partes) + (f" of {total} nodes" if total else f" node{'' if fuera == 1 else 's'}")


def _salida(orden, timeout=5):
    """(código de salida, stdout) de una orden de SLURM; (None, "") si no está o no contesta"""
    try:
        r = subprocess.run(orden, capture_output=True, text=True, timeout=timeout)
    except (subprocess.TimeoutExpired, FileNotFoundError, OSError):
        return None, ""
    return r.returncode, r.stdout


def jobs_corriendo(particion=None, nodos=None):
    """[{"id", "qos", "particion", "cpus", "gpus", "nodos"}] de los jobs RUNNING (de una partición, o en unos nodos),
    con las GPUs que tienen asignadas (gpus_tres de tres-alloc). None si squeue falla"""
    orden = ["squeue", "-h", "-t", "RUNNING", "-O", ",".join(f"{c}:{w}" for c, w in CAMPOS_SQUEUE)]
    if particion:
        orden += ["--partition", particion]
    if nodos:
        orden.append(f"--nodelist={','.join(nodos)}")
    rc, out = _salida(orden)
    if rc != 0:
        return None
    res = []
    for linea in out.splitlines():
        p = linea.split()
        if len(p) < 5:
            continue
        try:
            cpus = int(p[3])
        except ValueError:
            cpus = 0
        res.append({"id": p[0], "qos": p[1], "particion": p[2], "cpus": cpus, "gpus": gpus_tres(p[4]),
                    "nodos": p[5] if len(p) > 5 else ""})
    return res


def _expand_nodelist(texto):
    """'node[11-12,14],big01' -> ['node11', 'node12', 'node14', 'big01']"""
    nodos = []
    for prefijo, rangos, suelto in re.findall(r"([^,\[]+)\[([^\]]+)\]|([^,\[\]]+)", texto):
        if suelto:
            nodos.append(suelto)
            continue
        for rango in rangos.split(","):
            ini, _, fin = rango.partition("-")
            try:
                if fin:
                    nodos += [f"{prefijo}{i:0{len(ini)}d}" for i in range(int(ini), int(fin) + 1)]
                    continue
            except ValueError:  # un rango que no es de números (node[1-9:2]): tal cual, sin hundir el menú
                pass
            nodos.append(prefijo + rango)
    return nodos


class QueueStatus:
    """
    Gestiona la información del estado de las particiones SLURM.
    Obtiene información de sinfo/squeue/sacctmgr para mostrar carga y disponibilidad.
    """
    
    def __init__(self):
        self.queue_info = {}

    def _normalize_partition_name(self, name: str) -> str:
        """Normaliza nombre de cola/partición (quita sufijos '.q' y '*')."""
        if not name:
            return name
        normalized = name.strip()
        if normalized.endswith("*"):
            normalized = normalized[:-1]
        if normalized.endswith(".q"):
            normalized = normalized[:-2]
        return normalized

    def _resolve_stats_key(self, requested_name: str, stats: Dict) -> Optional[str]:
        """Busca la clave correcta en stats aunque cambie sufijo .q o *."""
        if requested_name in stats:
            return requested_name

        normalized_requested = self._normalize_partition_name(requested_name)
        for key in stats.keys():
            if self._normalize_partition_name(key) == normalized_requested:
                return key
        return None
    
    def _carga_local(self) -> Dict:
        """En el modo local (scheduler = local): {partición: (CPUs, GPUs, CPUs usadas, GPUs usadas)} de la única
        cola, este ordenador, con lo que usan los jobs que corren en su cola local"""
        from modulos import cola_local
        r = config.recursos_locales()
        c = cola_local.carga()
        return {self._normalize_partition_name(r["particion"]): (r["cpus"], len(r["gpus"]), c["cpus"], c["gpus"])}

    def get_qos_usage(self, qos_name: str, partition_name: str) -> Dict:
        """CPUs y GPUs (asignadas) en uso por los jobs RUNNING con un QOS concreto en una partición"""
        if config.PLANIFICADOR == "local":
            return {}  # sin QOS
        jobs = jobs_corriendo(particion=partition_name)
        if jobs is None:
            return {}
        suyos = [j for j in jobs if j["qos"] == qos_name]
        return {"running_jobs": len(suyos), "running_cpus": sum(j["cpus"] for j in suyos),
                "running_gpus": sum(j["gpus"] for j in suyos)}

    def get_node_capacity(self, node_names: list) -> Dict:
        """CPUs y GPUs totales de una lista de nodos (solo los que están UP)."""
        if not node_names:
            return {"total_cpus": 0, "total_gpus": 0}
        try:
            nodelist = ",".join(node_names)
            result = subprocess.run(
                ["sinfo", "-N", "-h", "-o", "%N|%T|%c|%G", f"--nodes={nodelist}"],
                capture_output=True, text=True, timeout=5,
            )
            if result.returncode != 0:
                return {"total_cpus": 0, "total_gpus": 0}

            total_cpus = 0
            total_gpus = 0
            for line in result.stdout.splitlines():
                parts = line.split("|")
                if len(parts) < 4:
                    continue
                if no_acepta(parts[1].strip()):
                    continue
                try:
                    total_cpus += int(parts[2].strip())
                except ValueError:
                    pass
                total_gpus += gpus_gres(parts[3])

            return {"total_cpus": total_cpus, "total_gpus": total_gpus}
        except (subprocess.TimeoutExpired, FileNotFoundError):
            return {"total_cpus": 0, "total_gpus": 0}

    def get_queue_stats(self) -> Dict:
        """
        Carga de las colas de CPU, de sinfo (las CPUs de cada nodo: %C, asignadas/libres/otras/total) y squeue (los
        jobs). Total, usadas y libres son las de los nodos que aceptan jobs: las libres, las que están libres en ellos
        (también con jobs de otras particiones en los mismos nodos). Antes las usadas eran las de todos los jobs de la
        partición, también los que siguen en un nodo que se está vaciando (drng), cuyas CPUs no entraban en el total:
        gpu1 daba 163/64 CPUs (254,7 %). Los nodos que se vacían se cuentan aparte (draining_nodes) y entran en
        down_nodes (los que no aceptan jobs)
        """
        if config.PLANIFICADOR == "local":
            return {p: {'total_nodes': 1, 'available_nodes': 1, 'down_nodes': 0, 'draining_nodes': 0,
                        'mix_nodes': 0, 'total_cpus': cpus, 'cpus_slurm_used': usadas, 'cpus_used_total': usadas,
                        'cpus_free': max(cpus - usadas, 0), 'slurm_running_jobs': 0, 'slurm_pending_jobs': 0,
                        'slurm_total_jobs': 0, 'load_percentage': round(100 * usadas / cpus, 1) if cpus else 0.0,
                        'status': 'healthy'}
                    for p, (cpus, _, usadas, _) in self._carga_local().items()}
        rc_sinfo, out_sinfo = _salida(["sinfo", "-N", "-h", "-o", "%N|%P|%T|%c|%C"])
        rc_squeue, out_squeue = _salida(["squeue", "-h", "-o", "%P|%T|%C"])
        if rc_sinfo != 0:
            return self._get_default_stats()

        node_stats = {}
        for line in out_sinfo.splitlines():
            parts = line.split("|")
            if len(parts) < 4:
                continue
            node_name = parts[0].strip()
            partition = self._normalize_partition_name(parts[1].split(",")[0].strip())
            state = parts[2].strip()
            try:
                cpus = int(parts[3].strip())
            except ValueError:
                continue
            n = node_stats.setdefault(partition, {'total_nodes': 0, 'available_nodes': 0, 'down_nodes': 0,
                                                  'draining_nodes': 0, 'total_cpus': 0, 'cpus_free': 0})
            if self._is_excluded_host(f"{partition}.q", node_name) or self._is_excluded_host(partition, node_name):
                continue
            n['total_nodes'] += 1
            if no_acepta(state):
                n['down_nodes'] += 1
                n['draining_nodes'] += drenando(state)
                continue
            n['available_nodes'] += 1
            n['total_cpus'] += cpus
            # libres: las del %C; sin él (un sinfo que no lo da), las de un nodo idle
            c = cpus_nodo(parts[4]) if len(parts) > 4 else None
            n['cpus_free'] += min(c[1], cpus) if c else (cpus if state.lower().startswith("idle") else 0)

        running_jobs, pending_jobs, total_jobs = {}, {}, {}
        if rc_squeue == 0:
            for line in out_squeue.splitlines():
                parts = line.split("|")
                if len(parts) < 3:
                    continue
                partition = self._normalize_partition_name(parts[0].split(",")[0].strip())
                state = parts[1].strip().upper()
                if state.startswith("R"):
                    running_jobs[partition] = running_jobs.get(partition, 0) + 1
                elif state.startswith("PD"):
                    pending_jobs[partition] = pending_jobs.get(partition, 0) + 1
                total_jobs[partition] = total_jobs.get(partition, 0) + 1

        stats = {}
        for partition in set(node_stats) | set(total_jobs):
            n = node_stats.get(partition, {})
            total_cpus = n.get('total_cpus', 0)
            cpus_free = n.get('cpus_free', 0)
            cpus_used_total = total_cpus - cpus_free
            load_percentage = (cpus_used_total / total_cpus * 100) if total_cpus > 0 else 0.0
            stats[partition] = {
                'total_nodes': n.get('total_nodes', 0),
                'available_nodes': n.get('available_nodes', 0),
                'down_nodes': n.get('down_nodes', 0),
                'draining_nodes': n.get('draining_nodes', 0),
                'mix_nodes': 0,
                'total_cpus': total_cpus,
                'cpus_slurm_used': cpus_used_total,
                'cpus_used_total': cpus_used_total,
                'cpus_free': cpus_free,
                'slurm_running_jobs': running_jobs.get(partition, 0),
                'slurm_pending_jobs': pending_jobs.get(partition, 0),
                'slurm_total_jobs': total_jobs.get(partition, 0),
                'load_percentage': round(load_percentage, 1),
                'status': 'healthy' if load_percentage < 50 else 'degraded' if load_percentage < 80 else 'critical'
            }
        return stats if stats else self._get_default_stats()

    def get_gpu_queue_stats(self, gpu_queue_names: List[str]) -> Dict:
        """
        Obtiene estado de colas GPU en SLURM.
        Total GPUs: sinfo (%G). GPUs usadas: las asignadas a los jobs RUNNING (tres-alloc, jobs_corriendo). En el modo
        local, las del perfil y las de los jobs que corren en la cola local
        """
        if config.PLANIFICADOR == "local":
            return {p: {'total_gpus': gpus, 'used_gpus': usadas, 'free_gpus': max(gpus - usadas, 0), 'down_nodes': 0,
                        'draining_nodes': 0, 'total_nodes': 1,
                        'load_percentage': round(100 * usadas / gpus, 1) if gpus else 0.0}
                    for p, (_, gpus, _, usadas) in self._carga_local().items()}
        try:
            rc_sinfo, out_sinfo = _salida(["sinfo", "-N", "-h", "-o", "%N|%P|%T|%G"])
            jobs = jobs_corriendo()

            if rc_sinfo != 0 or not out_sinfo.strip():
                return {}

            requested = {self._normalize_partition_name(name) for name in gpu_queue_names}
            total_gpus_by_partition = {}
            down_nodes_by_partition = {}
            draining_by_partition = {}
            nodes_by_partition = {}  # los nodos cuyas GPUs se miran (sin los de gpu_exclude)
            usables = {}  # partición -> nodos cuyas GPUs se cuentan (aceptan jobs y no son de gpu_exclude)

            for line in out_sinfo.splitlines():
                if not line.strip() or "|" not in line:
                    continue
                parts = line.split("|")
                if len(parts) < 4:
                    continue

                node_name = parts[0].strip()
                partition = self._normalize_partition_name(parts[1].split(",")[0].strip())
                state = parts[2].strip().lower()
                gres = parts[3].strip()

                if partition not in requested:
                    continue

                if self._is_excluded_host(f"{partition}.q", node_name) or self._is_excluded_host(partition, node_name):
                    continue
                if node_name in gpu_excluded_nodes(partition):
                    continue  # GPUs que no se usan (gpu_exclude en config)

                nodes_by_partition[partition] = nodes_by_partition.get(partition, 0) + 1
                if no_acepta(state):
                    down_nodes_by_partition[partition] = down_nodes_by_partition.get(partition, 0) + 1
                    draining_by_partition[partition] = draining_by_partition.get(partition, 0) + drenando(state)
                    continue

                total_gpus_by_partition[partition] = total_gpus_by_partition.get(partition, 0) + gpus_gres(gres)
                usables.setdefault(partition, set()).add(node_name)

            # Las GPUs de un job ocupan las de una partición si corre en sus nodos que se cuentan, sea de la
            # partición que sea (los nodos se comparten con otros grupos, como las CPUs del %C). Un job en nodos que
            # no se cuentan (gpu_exclude, o uno que se vacía: drng, que sigue con sus jobs) no ocupa las del total:
            # antes solo se miraba gpu_exclude, y un nodo en drng daba 0 libres con otro nodo vacío
            used_gpus_by_partition = {}
            for job in jobs or []:
                propia = self._normalize_partition_name(job["particion"].split(",")[0])
                nodos = _expand_nodelist(job["nodos"]) if job["nodos"] else []
                for partition in requested:
                    if any(n in usables.get(partition, ()) for n in nodos) if nodos else partition == propia:
                        used_gpus_by_partition[partition] = used_gpus_by_partition.get(partition, 0) + job["gpus"]

            gpu_stats = {}
            for partition in requested:
                total = total_gpus_by_partition.get(partition, 0)
                used = min(used_gpus_by_partition.get(partition, 0), total)
                free = max(total - used, 0)
                load = (used / total * 100) if total > 0 else 0.0
                gpu_stats[partition] = {
                    'total_gpus': total,
                    'used_gpus': used,
                    'free_gpus': free,
                    'down_nodes': down_nodes_by_partition.get(partition, 0),
                    'draining_nodes': draining_by_partition.get(partition, 0),
                    'total_nodes': nodes_by_partition.get(partition, 0),
                    'load_percentage': round(load, 1),
                }

            return gpu_stats
        except (subprocess.TimeoutExpired, FileNotFoundError):
            return {}

    def _is_excluded_host(self, queue_name: str, host_name: str) -> bool:
        """Devuelve True si el host debe excluirse para esa cola."""
        excluded_hosts = EXCLUDED_HOSTS_BY_QUEUE.get(queue_name, set())
        if host_name in excluded_hosts:
            return True

        # También cubrir caso fqdn (p.ej. node13.domain)
        return any(host_name.startswith(f"{excluded}.") for excluded in excluded_hosts)

    def format_status_display(self, partition_name: str, stats: Dict) -> str:
        """Formatea el estado de una partición CPU para mostrar al usuario."""
        key = self._resolve_stats_key(partition_name, stats)
        if key is None:
            return "status unavailable"

        info = stats[key]
        total_cpus = info.get('total_cpus', 0)
        cpus_used = info.get('cpus_used_total', 0)
        cpus_free = info.get('cpus_free', 0)
        load = info.get('load_percentage', 0)
        down_nodes = info.get('down_nodes', 0)
        total_nodes = info.get('total_nodes', 0)

        bar = barra(load)

        status_line = f"{bar} {load:>5.1f}% | {cpus_used}/{total_cpus} CPUs | {cpus_free} free"
        if down_nodes > 0:
            status_line += f" | {nodos_fuera(down_nodes, info.get('draining_nodes', 0), total_nodes)}"

        return status_line

    def format_gpu_status_display(self, queue_name: str, gpu_stats: Dict) -> str:
        """Formatea estado específico de GPU (used/total GPUs)."""
        key = self._resolve_stats_key(queue_name, gpu_stats)
        if key is None:
            return "status unavailable"

        info = gpu_stats[key]
        total_gpus = info.get('total_gpus', 0)
        used_gpus = info.get('used_gpus', 0)
        free_gpus = info.get('free_gpus', 0)
        load = info.get('load_percentage', 0)
        down_nodes = info.get('down_nodes', 0)

        bar = barra(load)

        status_line = f"{bar} {load:>5.1f}% | {used_gpus}/{total_gpus} GPUs | {free_gpus} free"
        if down_nodes > 0:
            status_line += f" | {nodos_fuera(down_nodes, info.get('draining_nodes', 0), info.get('total_nodes'))}"

        return status_line
    
    def _get_default_stats(self) -> Dict:
        """Retorna dict vacío cuando SLURM no está disponible (sinfo/squeue no accesibles)."""
        return {}
