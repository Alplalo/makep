# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
trabajo.py: lo que hace cada job al empezar y al acabar, para que uno nuevo no copie el prólogo de otro: --range y
--stride, el rótulo del log, las carpetas de resultados y de figuras en el scratch y
el final del log. No obliga a heredar de nada: un job toma lo que le sirve. Corre en los nodos (no lo importa el
portal).

Un job nuevo (secstruct.py es el modelo):

    import trabajo

    def main(argv=None):
        p = argparse.ArgumentParser(description="...")
        trabajo.opciones_tramo(p, stride=10, ayuda_stride="One frame out of N (default: 10)")
        args = p.parse_args(argv)
        trabajo.comprobar(args)
        ctx = trabajo.Contexto("MY ANALYSIS", "myjob_results", "plots_myjob")
        ...  # ctx.ap es el AnalisisAP: lee la topología y la trayectoria y comprueba que hay con qué
        resultados, plots = ctx.crear_carpetas()
        ...
        ctx.terminar()

    if __name__ == "__main__":
        main()

Un job con versión de GPU ("gpu" de JOBS_CONFIG) añade --gpu con opciones_motor(p) y elige con
qué calcula con motor(job, args.gpu): CuPy con la GPU o, si no hay, numpy, con el mismo código (xp).
"""

import collections
import multiprocessing
import os
import sys

from analisis import AnalisisAP
from utils import AYUDA_TRAMO


def opciones_tramo(parser, stride, ayuda_stride, tramo="all"):
    """--range (el tramo de la dinámica, con su valor por defecto) y --stride (uno de cada N frames)"""
    parser.add_argument("--range", "--tramo", dest="tramo", default=tramo, help=AYUDA_TRAMO + f" (default: {tramo})")
    parser.add_argument("--stride", type=int, default=stride, help=ayuda_stride)


def comprobar(args):
    """Lo que no vale de las opciones comunes: un --stride menor que 1 acaba el job con un error"""
    if getattr(args, "stride", None) is not None and args.stride < 1:
        print("- ERROR: --stride must be >= 1")
        sys.exit(1)


def rotulo(titulo):
    """El rótulo del log de un job: el título en un recuadro de su ancho"""
    raya = " " + "-" * (len(titulo) + 4)
    print(raya)
    print(f"|  {titulo}  |")
    print(raya)
    print("")


class Contexto:
    """El AnalisisAP del job (lee TMPDIR y empieza el log), su rótulo y dónde van sus resultados y sus figuras en el
    scratch (lo que el envia_<job>.sh copia a la carpeta de la dinámica: "copiar" de JOBS_CONFIG)"""

    def __init__(self, titulo, resultados, plots=None):
        self.ap = AnalisisAP()
        rotulo(titulo)
        self.nombre_resultados, self.nombre_plots = resultados, plots
        self.resultados = os.path.join(self.ap.scratch_dir, resultados)
        self.plots = os.path.join(self.ap.scratch_dir, plots) if plots else None

    def crear_carpetas(self):
        """Las carpetas de resultados y de figuras, cuando el job ya sabe que tiene con qué: uno que acaba antes con
        un error no deja carpetas vacías que se copian a la de la dinámica. -> (resultados, plots)"""
        for carpeta in (self.resultados, self.plots):
            if carpeta:
                os.makedirs(carpeta, exist_ok=True)
        return self.resultados, self.plots

    def terminar(self):
        """El final del log: dónde están los resultados, que el análisis ha acabado y cuánto ha tardado"""
        print(f"- Results in {self.nombre_resultados}/"
              + (f" and plots in {self.nombre_plots}/" if self.nombre_plots else ""))
        print("")
        print("THE ANALYSIS HAS FINISHED")
        self.ap.log_elapsed()


# MAKEP_MOTOR: con qué calcula un job que tiene más de un motor, para comparar con la referencia o seguir sin GPU.
# "cpptraj": sasa y cluster con cpptraj, y no con lcpo.py ni rmsd_pares.py (que dan lo mismo); "cpu": un job con GPU,
# con su versión de CPU aunque haya GPU. Un valor para todos ("cpptraj") o por job ("cluster=cpptraj,sasa=cpptraj").
# Una sola variable en lugar de una por job; las de antes siguen valiendo
MOTOR_ANTIGUAS = {"sasa": "MAKEP_SASA_CPPTRAJ", "cluster": "MAKEP_CLUSTER_CPPTRAJ"}


def motor_pedido(job, entorno=None):
    """El motor que pide MAKEP_MOTOR para ese job (lo suyo antes que lo de todos), o la variable de antes del job
    ("cpptraj" con MAKEP_SASA_CPPTRAJ=1), o None"""
    entorno = os.environ if entorno is None else entorno
    general, por_job = None, {}
    for trozo in (entorno.get("MAKEP_MOTOR") or "").split(","):
        nombre, igual, valor = trozo.strip().partition("=")
        if igual:
            por_job[nombre.strip()] = valor.strip()
        elif nombre:
            general = nombre
    pedido = por_job.get(job, general)
    if not pedido and entorno.get(MOTOR_ANTIGUAS.get(job, "")) == "1":
        pedido = "cpptraj"
    return pedido or None


Motor = collections.namedtuple("Motor", "nombre xp motivo")


def motor(job, gpu=False, entorno=None):
    """Con qué calcula un job con versión de GPU -> Motor(nombre, xp, motivo): ("cupy", cupy, None) si se pide la GPU
    (--gpu) y CuPy ve una; si no, ("numpy", numpy, por qué no la GPU, o None si no se pidió), y lo dice en el log.
    El nombre va a sus metadatos (guardar_meta, calculado_con). Solo en el proceso principal: CUDA no sobrevive a un
    fork, así que los procesos de CPU se abren antes de tocar la GPU, o con spawn y sus datos explícitos"""
    import numpy
    if not gpu:
        return Motor("numpy", numpy, None)
    if motor_pedido(job, entorno) == "cpu":
        motivo = "MAKEP_MOTOR asks for the CPU version"
    elif multiprocessing.current_process().name != "MainProcess":
        raise RuntimeError("the GPU is only used in the main process of the job (CUDA does not survive a fork)")
    else:
        try:
            import cupy
            if cupy.cuda.runtime.getDeviceCount() < 1:
                raise RuntimeError("CuPy sees no GPU")
            print("- Engine: the GPU (CuPy)")
            return Motor("cupy", cupy, None)
        except Exception as e:  # sin CuPy, sin GPU, otro CUDA: la versión de CPU, que da lo mismo
            motivo = f"no GPU ({e})"
    print(f"- Engine: the CPU version (numpy), {motivo}")
    return Motor("numpy", numpy, motivo)


def opciones_motor(parser):
    """--gpu, que pone el guion de un job enviado con makep submit-<job> --gpu (config.con_gpu)"""
    parser.add_argument("--gpu", action="store_true", help="Compute on the GPU (CuPy). Without one, its CPU version")
