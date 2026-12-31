# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

import sys

from modulos.config import QOS_DEFECTO, QUEUES, nombre_corto, nombre_qos
from modulos.queue_status import barra


class QueueSelector:
    @staticmethod
    def elegir(ui, queue_status, queue_type="cpu", min_cpus=1, min_gpus=1, menu_title=None, return_label="return",
               por_defecto=None):
        """La cola y el QOS del menú -> (id de la cola, nombre del QOS en SLURM), o (None, None) si se vuelve: la
        cola con sus barras de carga (prompt_queue; "0. auto" elige también el QOS) y, si no, el QOS (prompt_qos, con
        Enter = por_defecto, el qos de makep.conf del comando, o QOS_DEFECTO). Eran ocho copias de este par en el
        menú (input_manager, jobs y menu_extra)"""
        queue_id, qos = QueueSelector.prompt_queue(
            ui=ui, queue_status=queue_status, queue_catalog=QUEUES, queue_type=queue_type,
            menu_title=menu_title or ("GPU QUEUES" if queue_type == "gpu" else "CPU QUEUES"),
            return_label=return_label, min_cpus=min_cpus, min_gpus=min_gpus)
        if queue_id is None:
            return None, None
        return queue_id, qos or QueueSelector.prompt_qos(ui, QUEUES[queue_id], queue_status, queue_type=queue_type,
                                                         por_defecto=por_defecto)

    @staticmethod
    def prompt_qos(ui, queue_config, queue_status=None, queue_type="cpu", por_defecto=None):
        """Pregunta el QOS (prioridad) de la cola elegida -> su nombre en SLURM (config.nombre_qos). Sin "qos" en la
        cola, None sin preguntar (el job no pide QOS). Enter da por_defecto (el qos de makep.conf del comando,
        sim_config.cola_y_qos) o, si no lo hay, QOS_DEFECTO, y el menú dice cuál y de dónde sale; otra respuesta
        vuelve a preguntar. Antes Enter, y cualquier cosa que no fuera "2", daba normal y la línea de órdenes low:
        el menú gastaba el cupo del grupo sin que se notara. queue_type: las barras de carga en GPUs o en CPUs"""
        qos_options = queue_config.get("qos", {})
        if not qos_options:
            return nombre_qos(queue_config)
        defecto = por_defecto if por_defecto in qos_options else QOS_DEFECTO
        origen = "from makep.conf" if por_defecto in qos_options else "default"
        barras = QueueSelector._barras_qos(queue_config, queue_status, queue_type)
        ancho = max(8, max(len(n) + 1 for n in qos_options))
        opciones = [f"{i}. {nivel:<{ancho}}- {cfg.get('name', '?')}{barras.get(nivel, '')} | "
                    f"{cfg.get('description', '')}" for i, (nivel, cfg) in enumerate(qos_options.items(), 1)]
        opciones += ["", f"Enter = {defecto} ({origen})"]
        respuestas = {"": defecto, **{str(i): nivel for i, nivel in enumerate(qos_options, 1)}}
        numeros = ", ".join(str(i) for i in range(1, len(qos_options) + 1))

        try:
            ui.escribir_lento("Which QOS (priority) do you want to use?")
            while True:
                ui.mostrar_menu(opciones, titulo="QOS PRIORITY")
                choice = input("(Num + Enter): $").strip()
                ui.limpiar_pantalla()
                if choice in respuestas:
                    return nombre_qos(queue_config, respuestas[choice])
                print(f"{choice}: answer {numeros} or Enter ({defecto})")
        except KeyboardInterrupt:
            ui.limpiar_pantalla()
            sys.exit(0)

    @staticmethod
    def _barras_qos(queue_config, queue_status, queue_type="cpu"):
        """{nivel: " | barra  carga% | usadas/total CPU"} de los QOS de una cola, para el menú. El último de varios es
        el de reserva (el que auto toma si no cabe en los otros: en el clúster de origen, low): lo limita lo libre de la
        partición,
        y su barra es la de la partición. Los demás (normal), su cupo: lo que gastan los jobs con ese QOS. No se mira
        si el cupo pasa del total de la partición: ese total no cuenta los nodos caídos ni los de gpu_exclude (en el
        clúster de origen, las GPUs de normal son las de una cola sin algunos nodos). Antes normal y low escritos en el
        código"""
        if queue_status is None:
            return {}
        particion = queue_config.get("name", "")
        gpu = queue_type == "gpu"
        unidad = "GPU" if gpu else "CPU"
        niveles = list(queue_config.get("qos", {}).items())
        barras = {}
        for i, (nivel, cfg) in enumerate(niveles):
            total = cfg.get("max_gpu" if gpu else "max_cpu", 0)
            if total <= 0:
                continue
            if len(niveles) > 1 and i == len(niveles) - 1:
                pkey = queue_status._normalize_partition_name(particion)
                datos = (queue_status.get_gpu_queue_stats([particion]) if gpu
                         else queue_status.get_queue_stats()).get(pkey, {})
                used = total - datos.get("free_gpus" if gpu else "cpus_free", total)
            else:
                usage = queue_status.get_qos_usage(cfg.get("name", ""), particion)
                used = usage.get("running_gpus" if gpu else "running_cpus", 0)
            load = used / total * 100
            barras[nivel] = f" | {barra(load)} {load:>5.1f}% | {used}/{total} {unidad}"
        return barras

    @staticmethod
    def opcion_auto(queue_catalog):
        """La opción 0 del menú de colas, con la que "auto" prueba primero: la de menor auto_priority, como
        _find_best_queue (antes decía una cola escrita a mano)"""
        primera = min(queue_catalog.values(), key=lambda q: q.get("auto_priority", 99))
        return f"0. auto: find the best available queue ({nombre_corto(primera)} first)"

    @staticmethod
    def _find_best_queue(queue_catalog, queue_status, queue_type, stats, gpu_stats,
                         min_cpus=1, min_gpus=1):
        """Devuelve (queue_id, queue_config) con suficientes recursos libres, por auto_priority."""
        sorted_queues = sorted(
            queue_catalog.items(),
            key=lambda x: x[1].get("auto_priority", 99)
        )
        for queue_id, queue_config in sorted_queues:
            # El job va en un solo nodo: descartar colas cuyos nodos son más pequeños
            if queue_type != "gpu" and min_cpus > queue_config.get("max_cpus", min_cpus):
                continue
            queue_name = queue_config.get("name", "")
            normalized = queue_status._normalize_partition_name(queue_name)
            if queue_type == "gpu":
                free = gpu_stats.get(normalized, {}).get("free_gpus", 0)
                has_space = free >= min_gpus
            else:
                free = stats.get(normalized, {}).get("cpus_free", 0)
                has_space = free >= min_cpus
            if has_space:
                return queue_id, queue_config
        return None, None

    @staticmethod
    def _auto_select_qos(queue_config, queue_status, queue_type="cpu", min_cpus=1, min_gpus=1):
        """Elige QOS automáticamente: el primero de la cola (en el orden del perfil) en cuyo cupo cabe lo que pide el
        job (las CPUs, y las GPUs si es de GPU; sin cpus o gpus en el perfil, cabe), y si no cabe en ninguno, el
        último. En el clúster de origen, normal si cabe, low si no (antes esos dos escritos en el código). Antes normal
        en cuanto
        quedaba una CPU o una GPU libre en el cupo, cupiera el job o no"""
        niveles = list(queue_config.get("qos", {}).values())
        if not niveles:
            return None
        partition_name = queue_config.get("name", "")
        for cfg in niveles[:-1] if queue_status else ():
            usage = queue_status.get_qos_usage(cfg.get("name", ""), partition_name)
            cpu_cabe = "max_cpu" not in cfg or cfg["max_cpu"] - usage.get("running_cpus", 0) >= max(1, min_cpus)
            gpu_cabe = "max_gpu" not in cfg or cfg["max_gpu"] - usage.get("running_gpus", 0) >= max(1, min_gpus)
            if cpu_cabe and (queue_type != "gpu" or gpu_cabe):
                return cfg.get("name")
        return niveles[-1].get("name")

    @staticmethod
    def prompt_queue(ui, queue_status, queue_catalog, queue_type="cpu", menu_title="QUEUES",
                     return_label="return to menu", min_cpus=1, min_gpus=1):
        """Pregunta al usuario qué cola usar.

        Devuelve (queue_id, auto_qos) donde auto_qos es None si la selección fue manual,
        o un nombre de QOS si fue automática.
        """
        if not queue_catalog:
            return None, None

        n = len(queue_catalog)
        respuestas_posibles = ["0"] + list(queue_catalog.keys()) + [str(n + 1)]

        stats = queue_status.get_queue_stats() if queue_type == "cpu" else {}
        gpu_stats = {}
        if queue_type == "gpu":
            gpu_stats = queue_status.get_gpu_queue_stats(
                [qc.get("name", "") for qc in queue_catalog.values()]
            )
        title_type = "GPU" if queue_type == "gpu" else "CPU"

        ui.escribir_lento(f"These are the available {title_type} queues:")
        ui.escribir_lento("(Loading queue status...)\n")

        opciones = [QueueSelector.opcion_auto(queue_catalog)]
        for queue_id, queue_config in queue_catalog.items():
            queue_name = queue_config.get("name", "unknown")
            if queue_type == "gpu":
                status_display = queue_status.format_gpu_status_display(queue_name, gpu_stats)
            else:
                status_display = queue_status.format_status_display(queue_name, stats)
            if "status unavailable" in status_display:
                description = queue_config.get("description", "")
                opciones.append(f"{queue_id}. {queue_name} | {description}" if description else f"{queue_id}. {queue_name}")
            else:
                opciones.append(f"{queue_id}. {queue_name} | {status_display}")
        opciones.append(f"{n + 1}. {return_label}")

        try:
            while True:
                ui.mostrar_menu(opciones, titulo=menu_title)
                input_queue = input("(Num + Enter): $").strip()
                ui.limpiar_pantalla()
                if not ui.validar_respuesta(input_queue, respuestas_posibles):
                    continue
                if input_queue == str(n + 1):
                    return None, None
                if input_queue == "0":
                    queue_id, queue_config = QueueSelector._find_best_queue(
                        queue_catalog, queue_status, queue_type, stats, gpu_stats,
                        min_cpus=min_cpus, min_gpus=min_gpus,
                    )
                    if queue_id is None:
                        ui.escribir_lento("No free resources found in any queue: please select one manually")
                        continue
                    auto_qos = QueueSelector._auto_select_qos(queue_config, queue_status, queue_type, min_cpus,
                                                              min_gpus)
                    queue_name = queue_config.get("name", "")
                    qos_label = f" (qos: {auto_qos})" if auto_qos else ""
                    ui.escribir_lento(f"Auto-selected: {queue_name}{qos_label}")
                    return queue_id, auto_qos
                # el job va en un solo nodo: una cola de nodos más pequeños no le sirve (las CPUs se preguntan antes
                # que la cola, hasta las del nodo más grande del perfil)
                tope = queue_catalog[input_queue].get("max_cpus", min_cpus)
                if queue_type != "gpu" and min_cpus > tope:
                    ui.escribir_lento(f"{nombre_corto(queue_catalog[input_queue])}: its nodes have {tope} CPUs and "
                                      f"the job asks for {min_cpus}. Choose another queue")
                    continue
                return input_queue, None
        except KeyboardInterrupt:
            ui.limpiar_pantalla()
            sys.exit(0)
