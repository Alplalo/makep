# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

from __future__ import annotations  # "str | None" en anotaciones: importable también en Python 3.7 (portal)

import os
import sys
import glob
import platform
import re
import textwrap
import importlib.util
import time
from datetime import datetime

from utils import (rmsf_por_residuo, primer_atomo_residuos, temperatura_dinamica)  # noqa: E402  (T del FEL)
from utils import soltar_cpus, requested_cpus_from_env  # noqa: E402  (las CPUs del job)
from utils import error_sin_traza  # noqa: E402
from utils import (run_cpptraj, cadenas_iguales, netcdf_num_frames, top_num_atoms, filtrar_chunks, pdb_hibrido36,
                   nota_hibrido36, un_atomo, iones_sueltos, centrar_bicapa_pdb,
                   trayectorias_completas, AGUAS, estructura_build, restart_num_atoms, validar_tramo, resolver_tramo,
                   lecturas_trozos, frames_leibles, con_membrana, IONES_TOP, numeracion_proyecto, letra_tramo,
                   proteina_top,
                   etiquetas_de_cadena, texto_residuo_cadena, nombres_proteina, apuntar_de_cadena, apuntar_trozos,
                   apuntar_tramo,
                   residuos_de_cadena, restos_de_ligando, borrar_al_final,
                   EXT_TOP, EXT_RESTART, EXT_TRAYECTORIA, elegir_referencia, orden_trozos,
                   referencia_por_defecto, ns_por_frame_carpeta, stride_max_frames,
                   es_top_stripeado as _es_top_stripeado, mascara_residuos, tops_recortados,
                   top_trayectoria_completa, carpeta_build, residuos_top, ligandos_top, fichas_ligandos,
                   seleccionar_ligandos, PISTA_SIN_LIGANDOS)

# Importar configuraciones centralizadas desde core_37/modulos/config.py
config_path = os.path.join(os.path.dirname(os.path.dirname(__file__)), 'core_37', 'modulos', 'config.py')
spec = importlib.util.spec_from_file_location("config", config_path)
assert spec is not None, "Could not load the configuration spec"
config = importlib.util.module_from_spec(spec)
assert spec.loader is not None, "Could not load the configuration loader"
spec.loader.exec_module(config)

AMINO_ACIDS = config.AMINO_ACIDS
RES_TO_AVOID = config.RES_TO_AVOID
MEMBRANE_RESIDUES = config.MEMBRANE_RESIDUES
DEFAULT_STRIP_MASK = config.STRIP_MASK
# los iones del disolvente (los nombres de la máscara de fulltraj): ni ligandos ni sitios en ligand, interactions,
# metals y protonation (estaba copiado en los cuatro)
IONES_SOLVENTE = set(DEFAULT_STRIP_MASK.split(","))
PRIORIDADES_REF = config.PRIORIDADES_REF


_SIN_01 = str.maketrans("", "", "01")


def leer_uuseries(ruta):
    """uuseries del hbond de cpptraj -> (nº de frames, {"aceptor-donador-H": array bool por frame}). (0, {}) si no
    está (lo usa bridges). Los valores 0 y 1 que escribe cpptraj van a un byte por celda; con cualquier otra
    cosa (un decimal, una fila con otras columnas) se lee otra vez como antes, valor a valor: lo mismo que antes, 4
    veces más deprisa y con un cuarto de la memoria en 5000 frames x 2000 pares"""
    import numpy as np  # aquí: solo lo necesita quien lee un uuseries (bridges)
    if not os.path.exists(ruta):
        return 0, {}
    if ruta.endswith(".nc"):
        return _leer_uuseries_nc(ruta)
    cabecera, datos, n, ancho = None, bytearray(), 0, None
    with open(ruta) as f:
        for linea in f:
            if linea.startswith("#"):
                cabecera = linea.split()[1:]
            elif linea.strip():
                valores = linea.split()[1:]
                fila = "".join(valores)
                if len(fila) != len(valores) or fila.translate(_SIN_01) or ancho not in (None, len(fila)):
                    return _leer_uuseries_valores(ruta)
                ancho = len(fila)
                datos += fila.encode("ascii")
                n += 1
    if not cabecera or not n:
        return n, {}
    matriz = np.frombuffer(datos, dtype=np.uint8).reshape(n, ancho) == ord("1")
    return n, {c: matriz[:, i] for i, c in enumerate(cabecera)}


def _leer_uuseries_nc(ruta):
    """leer_uuseries de la serie que cpptraj escribe en NetCDF (con .nc: una variable entera por puente, con su nombre
    en "legend", en el orden de las columnas del de texto). cpptraj la escribe 9 veces más deprisa que en texto y ocupa
    5 veces menos (bridges con 20 000 frames: 6,6 -> 0,7 s y 524 -> 93 MB), y se lee sin trocear texto"""
    from utils import netcdf_variables
    variables, atributos = netcdf_variables(ruta, atributos=True)
    series = {}
    for nombre, valores in variables.items():
        leyenda = atributos.get(nombre, {}).get("legend")
        if leyenda is not None and valores.ndim == 1:
            series[leyenda] = valores != 0
    return (len(next(iter(series.values()))) if series else 0), series


def _leer_uuseries_valores(ruta):
    """leer_uuseries valor a valor (int(float(x))), como antes: para lo que no son solo 0 y 1"""
    import numpy as np
    cabecera, filas = None, []
    with open(ruta) as f:
        for linea in f:
            if linea.startswith("#"):
                cabecera = linea.split()[1:]
            elif linea.strip():
                filas.append([int(float(x)) for x in linea.split()[1:]])
    if not cabecera or not filas:
        return len(filas), {}
    matriz = np.array(filas, dtype=bool)
    return len(filas), {c: matriz[:, i] for i, c in enumerate(cabecera)}


def atomo_hbond(texto):
    """Un átomo en la salida del hbond de cpptraj, 'ASP_45@OD1' -> ('ASP', 45, 'OD1'). None si no tiene esa forma"""
    m = re.match(r"(.+)_(\d+)@(.+)", texto)
    return (m.group(1), int(m.group(2)), m.group(3)) if m else None


def escribir_rmsf_residuos(atomos_dat, archivo_top, salida):
    """rmsf_prot.dat (#Res AtomicFlx, como byres de cpptraj, que leen el report y compare) con el RMSF de cada residuo
    sin pesar por la masa (utils.rmsf_por_residuo) del de sus átomos (atomicfluct byatom), que se borra"""
    if not os.path.isfile(atomos_dat):
        return
    atomos = []
    with open(atomos_dat) as f:
        for linea in f:
            c = linea.split()
            if c and not linea.startswith("#"):
                atomos.append((int(float(c[0])), float(c[1])))
    with open(salida, "w") as f:
        f.write("#Res        AtomicFlx\n")
        f.writelines(f"{r:8.3f} {v:12.4f}\n" for r, v in rmsf_por_residuo(atomos, primer_atomo_residuos(archivo_top)))
    os.remove(atomos_dat)


class AnalisisAP:

    def __init__(self):
        """
        Inicializar las variables de la class
        """

        self._start_time = time.time()
        # unos metadatos que no se pueden escribir acaban el job con un error de una línea, en todos los programas
        sys.excepthook = error_sin_traza
        tmpdir = os.environ.get("TMPDIR")
        if tmpdir is None:
            print("ERROR: no temporary directory defined (TMPDIR)")
            sys.exit(1)
        self.scratch_dir: str = tmpdir
        self.work_dir = os.getcwd()
        self.AMINO_ACIDS = AMINO_ACIDS
        self.AMINO_ACIDS_ANTES = config.AMINO_ACIDS_ANTES
        self.RES_TO_AVOID = RES_TO_AVOID
        self.MEMBRANE_RESIDUES = MEMBRANE_RESIDUES
        self._membrane_cache: dict = {}

        pdb_dir = os.path.join(self.scratch_dir, "pdb")
        if not os.path.exists(pdb_dir):
            os.mkdir(pdb_dir)

        self.log()
        # las CPUs del job: si una biblioteca ató el proceso a menos al arrancar, sus procesos y sus cpptraj las
        # compartirían (utils.soltar_cpus)
        cpus = soltar_cpus()
        if cpus:
            print(f"- This process was bound to {cpus[0]} CPU{'s' if cpus[0] != 1 else ''} (by a library when it "
                  f"started): set back to the {cpus[1]} of the job")
        if hasattr(os, "sched_getaffinity") and len(os.sched_getaffinity(0)) < requested_cpus_from_env():
            print(f"- Warning: {requested_cpus_from_env()} CPUs asked for, but this process can use "
                  f"{len(os.sched_getaffinity(0))}: its parts will share them")

    def log(self):
        """
        Imprime la informacion del usuario, hora de ejecucion, directorio
        de trabajo, cola@nodo y especificaciones del nodo
        """

        def cpu_info():
            try:
                with open('/proc/cpuinfo', 'r') as f:
                    for line in f:
                        if line.startswith('model name'):
                            return line.split(':')[1].strip()
            except Exception:
                return "Could not get the CPU information"

        directorio_envio = os.getenv("SLURM_SUBMIT_DIR") or os.getcwd()
        usuario = os.getenv("USER") or os.getenv("LOGNAME") or "Unknown"
        cola    = os.getenv("SLURM_JOB_PARTITION") or "Unknown"
        nodo    = os.getenv("SLURMD_NODENAME") or os.getenv("HOSTNAME", "Unknown")
        job_id  = os.getenv("SLURM_JOB_ID") or ""

        print("--------------------------------------------------\n")
        print(f"Script run by {usuario}\n")
        print(f"Start time: {datetime.now().strftime('%c')}\n")
        print(f"Working directory: {directorio_envio}\n")
        job_id_str = f"  (Job: {job_id})" if job_id else ""
        print(f"Queue@Node: {cola}@{nodo}{job_id_str}\n")
        print("Node information:")
        print(f"- CPU: {cpu_info()}")
        print(f"- System: {platform.system()} {platform.release()}\n")
        print("--------------------------------------------------\n")


    def log_elapsed(self):
        elapsed = int(time.time() - self._start_time)
        hours, rem = divmod(elapsed, 3600)
        minutes, seconds = divmod(rem, 60)
        if hours > 0:
            duration = f"{hours}h {minutes}m {seconds}s"
        elif minutes > 0:
            duration = f"{minutes}m {seconds}s"
        else:
            duration = f"{seconds}s"
        print(f"\n- Run time: {duration}")


    def busca_top(self):
        """
        Busca todos los archivos top o derivados que existen en el directorio
        """

        archivos_top = []

        for extension in EXT_TOP:
            archivos_top.extend(glob.glob(f"*{extension}"))

        if not archivos_top:
            print("No valid top file found")
            sys.exit(1)

        return sorted(archivos_top)
    
    def busca_rst(self):
        """
        Busca todos los archivos rst o derivados que existen en el directorio
        """

        archivos_rst = []

        for extension in EXT_RESTART:
            archivos_rst.extend(glob.glob(f"*{extension}"))

        if not archivos_rst:
            print("No valid rst file found")
            sys.exit(1)

        archivos_rst.sort(key=orden_trozos)

        return archivos_rst
    
    def busca_referencia(self):
        """
        Devuelve un rst del propio sistema para usar como referencia
        (min2, eq6...eq1, ... segun PRIORIDADES_REF; si no, el primero que haya).
        """
        ref, respaldo = referencia_por_defecto(self.busca_rst(), PRIORIDADES_REF)
        if respaldo:
            print(f"- Warning: no rst matches {', '.join(PRIORIDADES_REF)}. Using {ref}")
        return ref

    def rutas_cpptraj(self, carpeta):
        """Para una entrada de cpptraj que corre en carpeta, una del scratch (run_cpptraj con cwd): la función que da
        cada ruta relativa a ella. Las del proyecto, por un enlace a él en el scratch (.makep_project), que no se copia:
        así ni los espacios del scratch ni los del proyecto llegan a cpptraj, que parte por ellos las rutas. Una de
        fuera de los dos (--super-ref), como está"""
        enlace = os.path.join(self.scratch_dir, ".makep_project")
        if os.path.islink(enlace):  # un scratch que no es solo de este job: puede ser de otro proyecto
            os.remove(enlace)
        os.symlink(os.path.abspath(self.work_dir), enlace)
        # si una está dentro de la otra, primero la de dentro
        bases = sorted([(os.path.abspath(self.scratch_dir), self.scratch_dir),
                        (os.path.abspath(self.work_dir), enlace)], key=lambda b: -len(b[0]))

        def ruta_en(ruta):
            for base, por in bases:
                dentro = os.path.relpath(ruta, base)
                if dentro.split(os.sep)[0] != os.pardir:
                    return os.path.relpath(os.path.join(por, dentro), carpeta)
            return ruta
        return ruta_en

    def referencia_recortada(self, estructura, top_original, top_recortado, mascaras, salida):
        """La estructura (un restart del sistema entero, el de top_original) con los átomos de top_recortado (el de la
        trayectoria) y reimaginada como ella (autoimage, como fulltraj: sin él, una cadena o un ligando en otra imagen
        periódica daría un RMSD del tamaño de la caja): la primera de mascaras (strip de cpptraj, sin ':'; "" =
        ninguna, solo autoimage) con la que salen los mismos átomos, en salida (en el scratch: un .rst7 en la carpeta
        se tomaría por un restart de la dinámica). -> salida, o None si con ninguna sale (otra máscara, otro sistema)"""
        n = top_num_atoms(top_recortado)
        carpeta = os.path.dirname(salida)
        ruta_en = self.rutas_cpptraj(carpeta)
        for mascara in dict.fromkeys(mascaras):  # sin repetir (sin membrana, la de quitarla es la misma)
            if not mascara and restart_num_atoms(estructura) != n:
                continue
            entrada = salida + ".in"
            with open(entrada, "w") as f:
                f.write(f"parm {ruta_en(top_original)}\ntrajin {ruta_en(estructura)}\nautoimage\n"
                        + (f"strip :{mascara}\n" if mascara else "")
                        + f"trajout {ruta_en(salida)} restart\nrun\nquit\n")
            ok = run_cpptraj(entrada, salida + ".out", check=False, cwd=carpeta)
            for ruta in (entrada, salida + ".out"):
                if os.path.exists(ruta):
                    os.remove(ruta)
            if ok and os.path.exists(salida) and restart_num_atoms(salida) == n:
                return salida
        return None

    def referencias_build(self, natom):
        """(partida, minimizada) con natom átomos: la estructura de partida del build (utils.estructura_build: el
        cristal o el modelo con sus H, antes de minimizar) y la minimización de la carpeta (el restart de
        PRIORIDADES_REF: min2...; nunca uno cualquiera, como el respaldo de busca_referencia). None la que no esté"""
        restarts = sorted((f for ext in EXT_RESTART for f in glob.glob(f"*{ext}")), key=orden_trozos)
        minimizada = elegir_referencia(restarts, PRIORIDADES_REF)
        if minimizada and restart_num_atoms(minimizada) != natom:
            minimizada = None
        return estructura_build(".", natom), minimizada

    def sin_referencias(self, natom, archivo_top):
        """El error de un job que necesita la estructura de partida o la minimizada y no tiene ninguna con natom átomos
        (referencias_build): qué hay de cada una, para no decir "no tienen los N átomos" cuando no están (la ronda 9
        del cluster: un proyecto copiado a mano, sin 01_build/ ni el min2 en la carpeta)"""
        build = carpeta_build(".")
        if not build:
            de_build = "there is no 01_build/ (with numbering.txt) in this project"
        else:
            rst7 = [os.path.join(build, f) for f in sorted(os.listdir(build)) if f.endswith(".rst7")]
            de_build = (f"{os.path.relpath(build)} has no .rst7" if not rst7 else
                        ", ".join(f"{os.path.relpath(r)} has {restart_num_atoms(r)} atoms" for r in rst7[:3]))
        restarts = sorted((f for ext in EXT_RESTART for f in glob.glob(f"*{ext}")), key=orden_trozos)
        minimizada = elegir_referencia(restarts, PRIORIDADES_REF)
        de_min = (f"{minimizada} has {restart_num_atoms(minimizada)} atoms" if minimizada else
                  "there is no minimized restart (min2...) in this folder")
        return (f"- ERROR: no starting or minimized structure with the {natom} atoms of {archivo_top}: {de_build}, and "
                f"{de_min}")

    def tramo_trozos(self, tramo, stride=None, max_frames=None):
        """Los trozos de la producción y los frames de --range que se leen de cada uno (los jobs que leen los trozos,
        con su agua: ligand, metals, membrane). Sin stride, el menor que deja max_frames frames. Escribe el resumen.
        -> (trozos, total, inicio, fin, stride, lecturas, globales, ns_frame): lecturas de utils.lecturas_trozos,
        globales los frames leídos (numeración de toda la dinámica, desde 1), ns_frame el tiempo por frame"""
        trozos = self.busca_x()
        try:  # los frames enteros: de uno cortado, los que dice su cabecera se leían como ceros
            frames, avisos = frames_leibles(trozos)
        except ValueError as e:
            print(f"- ERROR: {e}")
            sys.exit(1)
        for aviso in avisos:
            print(f"- Warning: {aviso}")
        apuntar_trozos(trozos)  # su huella, en los metadatos: status ve si luego cambia alguno
        ns_frame = self.obtener_tiempo_por_frame()
        if any(n is None for n in frames):
            if validar_tramo(tramo) != "all":
                print("- ERROR: --range needs NetCDF chunks (the number of frames of each one). Use --range all")
                sys.exit(1)
            print("- Warning: some chunks are not NetCDF: all their frames, one out of --stride, time axis approximate")
        total = sum(n or 0 for n in frames)
        try:
            inicio, fin = resolver_tramo(validar_tramo(tramo), total, ns_frame) if total else (1, 0)
        except ValueError as e:
            print(f"- ERROR: {e}")
            sys.exit(1)
        stride = stride_max_frames(inicio, fin, stride, max_frames)  # max_frames 0: todos
        lecturas = lecturas_trozos(trozos, frames, inicio, fin, stride)
        if not lecturas:
            print("- ERROR: no frames in that range")
            sys.exit(1)
        apuntar_tramo(inicio, fin, ns_frame, total)  # para la línea de las figuras (estilo.guardar)
        globales = [g for _, _, _, gs in lecturas for g in (gs or [])]
        print(f"- {len(trozos)} chunks ({trozos[0]} ... {trozos[-1]}), {total} frames. Range {tramo}: frames "
              f"{inicio}-{fin}, one out of {stride} ({len(globales)} frames)")
        return trozos, total, inicio, fin, stride, lecturas, globales, ns_frame

    def ligandos(self, archivo_top, etiquetas, n_atomos, pedido=None):
        """Los ligandos de un top para ligand e interactions -> (pares [(número desde 1, nombre)], fichas {número:
        ficha}, elegidos): utils.ligandos_top sin los de un átomo (los iones sueltos) ni IONES_SOLVENTE, sus fichas
        (NAD#1...) y los de --ligand (pedido). Sin ninguno, "- ERROR" y fuera. Era el mismo prólogo en los dos jobs"""
        todos = ligandos_top(etiquetas, self.AMINO_ACIDS, self.RES_TO_AVOID, self.MEMBRANE_RESIDUES, IONES_SOLVENTE,
                             archivo_top)
        pares = [(i, n) for i, n in todos if n_atomos[i - 1] > 1]  # sin iones sueltos
        if not pares:
            print(f"- ERROR: there are no ligands in {archivo_top}. {PISTA_SIN_LIGANDOS}")
            sys.exit(1)
        fichas = dict(zip([p[0] for p in pares], fichas_ligandos(pares)))
        elegidos = seleccionar_ligandos(pares, pedido)
        if not elegidos:
            print(f"- ERROR: there are no ligands matching {pedido} in {archivo_top}")
            sys.exit(1)
        return pares, fichas, elegidos

    def tramo_completa(self, archivo_full, tramo, n_total=None, ns_frame=None, error=None):
        """El --range de los jobs que leen la trayectoria completa -> (frames de la completa, inicio, fin, tiempo por
        frame): los frames de su cabecera (o n_total, de otra fuente: pca, mmgbsa), el tiempo por frame de la dinámica
        (o ns_frame) y utils.resolver_tramo; si el tramo no vale, "- ERROR: ..." y fuera (o
        error(texto)). La pareja de tramo_trozos: once jobs escribían este prólogo. El resumen del
        tramo y el stride (utils.stride_max_frames), cada job el suyo"""
        if n_total is None:
            n_total = netcdf_num_frames(archivo_full) or 0
        if ns_frame is None:
            ns_frame = self.obtener_tiempo_por_frame()
        try:
            inicio, fin = resolver_tramo(validar_tramo(tramo), n_total, ns_frame)
        except ValueError as e:
            if error:
                error(str(e))
            print(f"- ERROR: {e}")
            sys.exit(1)
        apuntar_tramo(inicio, fin, ns_frame, n_total)  # para la línea de las figuras (estilo.guardar)
        return n_total, inicio, fin, ns_frame

    @staticmethod
    def es_top_stripeado(nombre):
        """True si el top es una version stripeada (NoWat/FTraj/RMSDMask/dry): sin agua, iones, membrana..."""
        return _es_top_stripeado(nombre)

    def busca_top_original(self):
        """Top original del sistema completo, ignorando los stripeados"""
        archivos_top = self.busca_top()
        originales = [f for f in archivos_top if not self.es_top_stripeado(f)]
        if not originales:
            print("- ERROR: only stripped tops (NoWat/FTraj/RMSDMask/dry). The original top of the system is missing")
            sys.exit(1)
        return originales[0]

    def _trayectoria_completa(self):
        """*mdfull.nc (o nombre con full/traj/dry) sin imprimir nada; None si no hay"""
        return (trayectorias_completas() or [None])[0]

    def busca_top_fulltraj(self, strip_mask=DEFAULT_STRIP_MASK):
        """
        Top que corresponde a la trayectoria completa (mdfull.nc).

        Los tops stripeados (FTraj./NoWat./RMSDMask./dry) pueden haber quitado
        agua, iones, membrana o una mascara propia, asi que se elige el que
        tenga el MISMO numero de atomos que la trayectoria. Orden de preferencia:
          1. FTraj.<top> (lo genera fulltraj con la mascara de la trayectoria)
          2. NoWat.* / *nowat* / *dry*
          3. RMSDMask.* (generado por rmsd)
          4. el top original (por si la trayectoria no esta stripeada)
          5. genera NoWat.<top> con strip_mask
        Si no se puede leer el numero de atomos de la trayectoria, se usa el
        primero que exista en ese orden.
        """
        archivos_top = self.busca_top()
        candidatos = tops_recortados(archivos_top)
        top_original = self.busca_top_original()

        trayectoria = self._trayectoria_completa()
        top, n_traj = top_trayectoria_completa(archivos_top, top_original, trayectoria)
        if top and n_traj is None:
            print(f"- Stripped top for the full trajectory: {top}")
            return top
        if top:
            print(f"- Top of the full trajectory: {top} ({n_traj} atoms, same as {trayectoria})")
            return top

        ref = self.busca_referencia()
        nowat = f"NoWat.{top_original}"
        print(f"- Generating {nowat} with {ref} (mask {strip_mask})...")
        hecho = self.cpptraj_NoWat(ref, top_original, strip_mask)
        if hecho and not os.path.exists(nowat) and n_traj is None:
            # una máscara que no quita nada (un sistema sin agua ni iones): cpptraj no escribe el top, y es el original
            print(f"- Nothing to strip ({strip_mask} is not in the system): the top of the full trajectory is "
                  f"{top_original}")
            return top_original
        if not hecho or not os.path.exists(nowat):
            print(f"- ERROR: could not generate {nowat} (see the cpptraj error above)")
            sys.exit(1)
        if n_traj is not None and top_num_atoms(nowat) != n_traj:
            print(f"- ERROR: no top matches {trayectoria} ({n_traj} atoms):")
            for top in candidatos + [top_original, nowat]:
                print(f"    {top}: {top_num_atoms(top)} atoms")
            print("  The trajectory was made with another mask (e.g. removing the membrane in fulltraj).")
            print("  Resubmit fulltraj, or leave in the folder the FTraj.* it was made with.")
            sys.exit(1)
        return nowat

    def busca_x(self):
        """
        Busca todos los archivos .x o .nc que representan trocos de trayectoria
        """

        archivos_x = []

        for extension in EXT_TRAYECTORIA:
            archivos_x.extend(glob.glob(f"*{extension}"))

        if not archivos_x:
            print("No valid trajectory file found")
            sys.exit(1)

        archivos_x = filtrar_chunks(archivos_x)

        # Saltar trayectorias vacías (dinámica que acaba de empezar o que falló al arrancar)
        vacios = [f for f in archivos_x
                  if os.path.getsize(f) == 0 or netcdf_num_frames(f) == 0]
        for f in vacios:
            print(f"- Warning: {f} has no frames (still running or failed?). Skipped")
        archivos_x = [f for f in archivos_x if f not in vacios]
        if not archivos_x:
            print("There is no trajectory file with frames")
            sys.exit(1)

        archivos_x.sort(key=orden_trozos)

        return archivos_x
    
    def detectar_membrana(self, archivo_top: str):
        """
        Detecta si hay residuos de membrana en el sistema leyendo el archivo top
        Retorna una lista con los índices de residuos de membrana o None si no hay
        """
        if archivo_top in self._membrane_cache:
            return self._membrane_cache[archivo_top]

        residue_labels = self.leer_top(archivo_top)
        indices_membrana = []

        if con_membrana([r.strip() for r in residue_labels], self.MEMBRANE_RESIDUES):  # unos pocos: ligandos (PC)
            for i, residue in enumerate(residue_labels, start=1):
                residue_stripped = residue.strip()
                if residue_stripped in self.MEMBRANE_RESIDUES:
                    indices_membrana.append(i)

        if indices_membrana:
            print(f"  - Membrane detected: {len(indices_membrana)} residues found")
        else:
            print("  - No membrane detected in the system")

        result = indices_membrana if indices_membrana else None
        self._membrane_cache[archivo_top] = result
        return result
    
    def seleccionar_residuos_anchor(self, indices_membrana, num_intermedios=4):
        """
        Selecciona algunos residuos de membrana para usar como anchor:
        primero, último y algunos del medio distribuidos uniformemente
        """
        if not indices_membrana or len(indices_membrana) < 2:
            return indices_membrana
        
        seleccionados = [indices_membrana[0]]  # Primero
        
        # Seleccionar algunos del medio si hay suficientes residuos
        if len(indices_membrana) > 2:
            # Calcular índices intermedios distribuidos uniformemente
            paso = len(indices_membrana) // (num_intermedios + 1)
            for i in range(1, min(num_intermedios + 1, len(indices_membrana))):
                idx = i * paso
                if idx < len(indices_membrana) - 1:
                    seleccionados.append(indices_membrana[idx])
        
        seleccionados.append(indices_membrana[-1])  # Último
        
        return sorted(set(seleccionados))  # Eliminar duplicados y ordenar
    
    def get_autoimage_cmd(self, archivo_top: str):
        """
        El comando autoimage según si hay membrana: con membrana, anclado a algunos residuos representativos de ella
        (autoimage anchor :...); sin membrana, autoimage a secas
        """
        indices_membrana = self.detectar_membrana(archivo_top)
        
        if indices_membrana:
            # Seleccionar solo algunos residuos representativos
            residuos_seleccionados = self.seleccionar_residuos_anchor(indices_membrana)
            # Crear máscara con los residuos seleccionados
            mask = ",".join(map(str, residuos_seleccionados))
            return f"autoimage anchor :{mask}"
        else:
            return "autoimage"
    
    def busca_fulltraj(self):
        """
        Busca archivo de trayectoria completa (.nc) mirando si tiene "full", 
        "traj" o "dry" en el nombre
        """
        
        # La misma que elige el top (busca_top_fulltraj) y status: antes, el primero de os.listdir() sin ordenar
        archivo_full = trayectorias_completas()

        if not archivo_full:
            print("- ERROR: no full trajectory file found (makep pipeline --jobs <job> puts fulltraj before it)")
            sys.exit(1)

        if len(archivo_full) > 1:
            print(f"- There is more than one file with the whole run. Using {archivo_full[0]} "
                  f"(also: {', '.join(archivo_full[1:])})")
        else:
            print(f"- Using {archivo_full[0]} as the trajectory")

        return archivo_full[0]

    def cpptraj_NoWat(self, ref: str, archivo_top: str, strip_mask: str, outprefix: str | None = "NoWat"):

        file_cpptraj_inp = os.path.join(self.scratch_dir, "cpptraj_ref.in")
        file_cpptraj_out = os.path.join(self.scratch_dir, "cpptraj_ref.out")

        contenido = [f"parm {archivo_top}", f"trajin {ref}", "autoimage"]
        if strip_mask:
            strip_line = f"strip :{strip_mask}"
            if outprefix:
                strip_line += f" outprefix {outprefix}"
            contenido.append(strip_line)
        contenido.extend([
            f"trajout {self.scratch_dir}/pdb/{os.path.splitext(os.path.basename(ref))[0]}.pdb",
            "run",
            "quit",
        ])

        with open(file_cpptraj_inp, "w") as file_cpptraj:
            file_cpptraj.write("\n".join(contenido))

        ok = run_cpptraj(file_cpptraj_inp, file_cpptraj_out, check=False)
        os.remove(file_cpptraj_inp)
        os.remove(file_cpptraj_out)
        return ok

    def rst2pdb(self, archivo_original: str, ref: str, archivo_top: str, strip_mask: str,
                super_top: str | None = None, rms_mask: str = "@CA", rms_ref_mask: str | None = None,
                lecturas=None, nombre: str | None = None, observaciones=(), membrana=None):
        """
        Convierte un rst a PDB alineado a `ref`. Con super_top, `ref` es una
        referencia externa (super_ref) con su propia topologia; rms_mask y
        rms_ref_mask indican que atomos se superponen en cada sistema.
        lecturas: frames de los trozos en vez del rst ([(trozo, frame del trozo)]; con varios, un PDB con un MODEL
        por frame), en pdb/<nombre>.pdb, con observaciones como líneas REMARK al principio (de qué frame sale).
        membrana: (máscara de la proteína, nombres de los lípidos) para la vista de la membrana (--membrane-view):
        sin ajustar nada, autoimage anclado a la proteína (en el centro del plano de la caja) y la bicapa plana a
        media altura (centrar_bicapa_pdb): se ve cómo gira, se inclina o se ancla la proteína
        """

        prefix_rst = nombre or os.path.splitext(os.path.basename(archivo_original))[0]
        file_cpptraj_inp = os.path.join(self.scratch_dir, f"cpptraj_{prefix_rst}.inp")
        file_cpptraj_out = os.path.join(self.scratch_dir, f"cpptraj_{prefix_rst}.out")

        autoimage_cmd = f"autoimage anchor {membrana[0]}" if membrana else self.get_autoimage_cmd(archivo_top)

        contenido = [
            f"parm {archivo_top}\nparm {super_top} [super]" if super_top else f"parm {archivo_top}",
        ] + ([] if membrana else [f"reference {ref} parm [super]" if super_top else f"reference {ref}"]) + (
            [f"trajin {t} {f} {f} 1" for t, f in lecturas] if lecturas else [f"trajin {archivo_original}"]) + [
            autoimage_cmd,
        ]
        if strip_mask:
            contenido.append(f"strip :{strip_mask}")
        rms_line = f"rms reference {rms_mask}"
        if rms_ref_mask:
            rms_line += f" {rms_ref_mask}"
        if not membrana:  # (con la vista de la membrana, nada gira: la caja tal cual)
            contenido.append(rms_line)

        salida = f"{self.scratch_dir}/pdb/{prefix_rst}.pdb"
        contenido.extend([
            f"trajout {salida}" + (" model" if lecturas and len(lecturas) > 1 else ""),
            "run",
            "quit"
        ])

        with open(file_cpptraj_inp, "w") as file_cpptraj:
            file_cpptraj.write("\n".join(contenido))

        ok = run_cpptraj(file_cpptraj_inp, file_cpptraj_out, check=False)
        os.remove(file_cpptraj_inp)
        os.remove(file_cpptraj_out)
        if not ok or (lecturas and not os.path.exists(salida)):
            if os.path.exists(salida):  # a medias: con los demás PDB iría encima del bueno de antes
                os.remove(salida)
            return f"- ERROR: could not convert {archivo_original} to pdb"
        if observaciones and os.path.exists(salida):  # de qué frame sale, en el PDB (para quien lo abra después)
            with open(salida) as f:
                texto = f.read()
            with open(salida, "w") as f:
                f.write("".join(f"REMARK   1 {linea}\n" for o in observaciones
                                for linea in textwrap.wrap(o, 69)) + texto)  # 80 columnas, sin cortar el texto
        nota = nota_hibrido36(pdb_hibrido36(salida)) if os.path.exists(salida) else ""
        if membrana and os.path.exists(salida) and not centrar_bicapa_pdb(salida, membrana[1], IONES_SOLVENTE):
            nota = (nota + "\n  " if nota else "") + ("Note: the bilayer could not be put at mid-height (no lipids or "
                                                      "no rectangular box in the PDB): the box as autoimage left it")
        return f"- Converted {archivo_original} to pdb" + (f"\n  {nota}" if nota else "")

    def reducir_trayectoria(self, archivo_full, archivo_top, keep_mask, trajin_args, outdir, outprefix="reduced"):
        """
        Genera una trayectoria reducida (stride/rango via trajin_args) con
        cpptraj, util para cargar trayectorias grandes con MDAnalysis sin
        agotar la memoria virtual disponible en el nodo.

        Si keep_mask no es None, ademas se restringe a esos residuos
        (strip del resto) y se genera una topologia reducida a juego.
        Si keep_mask es None (p.ej. la topologia ya esta minimizada y
        cubre todo el sistema), no se hace strip y se reutiliza
        archivo_top como topologia.

        Devuelve (topologia_reducida, trayectoria_reducida)
        """
        os.makedirs(outdir, exist_ok=True)

        file_cpptraj_inp = os.path.join(self.scratch_dir, f"{outprefix}_cpptraj.in")
        file_cpptraj_out = os.path.join(self.scratch_dir, f"{outprefix}_cpptraj.out")
        out_top_prefix = os.path.join(outdir, outprefix)
        out_traj = os.path.join(outdir, f"{outprefix}.nc")

        autoimage_cmd = self.get_autoimage_cmd(archivo_top)

        contenido = [
            f"parm {archivo_top}",
            f"trajin {archivo_full} {trajin_args}",
            autoimage_cmd,
        ]
        if keep_mask:
            contenido.append(f"strip !({keep_mask}) outprefix {out_top_prefix}")
        contenido += [
            f"trajout {out_traj}",
            "run",
            "quit",
        ]

        with open(file_cpptraj_inp, "w") as file_cpptraj:
            file_cpptraj.write("\n".join(contenido))

        run_cpptraj(file_cpptraj_inp, file_cpptraj_out)
        os.remove(file_cpptraj_inp)
        os.remove(file_cpptraj_out)

        if keep_mask:
            out_top = f"{out_top_prefix}.{os.path.basename(archivo_top)}"
            if not os.path.exists(out_top):
                out_top = archivo_top  # keep_mask es todo el sistema: sin nada que quitar, cpptraj no escribe el top
        else:
            out_top = archivo_top
        if not os.path.exists(out_traj):
            raise FileNotFoundError(f"The expected reduced trajectory was not generated: {out_traj}")

        return out_top, out_traj

    def leer_top(self, archivo_top: str):
        """
        Lee un archivo .top y encuentra los residuos en la %FLAG RESIDUE_LABEL
        Parsea correctamente residuos con formato de 4 caracteres (CHARMM/AMBER)
        """
        print (f"- Reading {archivo_top}...")
        residue_labels = residuos_top(archivo_top)  # la misma lectura
        if not residue_labels:
            print(f"  - No residues found in {archivo_top}.")
            sys.exit(1)

        return residue_labels
    
    def proteina(self, etiquetas, top):
        """Los residuos de proteína de ese top (números desde 1): utils.proteina_top con los aminoácidos de config.py.
        Dice en el log, una vez por top, los que no están en la lista y son de la cadena por sus enlaces"""
        proteina = proteina_top(etiquetas, self.AMINO_ACIDS, top)
        dichos = self.__dict__.setdefault("_tops_dichos", set())  # también sin __init__ (las pruebas)
        if top and top not in dichos:
            dichos.add(top)
            # con la lista de antes: los metadatos apuntan también los que ahora están en la lista (S2P), que en un
            # análisis de antes eran ligandos. El log, solo los que no están en la de ahora
            numeros = residuos_de_cadena(top, etiquetas, getattr(self, "AMINO_ACIDS_ANTES", self.AMINO_ACIDS))
            de_cadena = [f"{etiquetas[r - 1]}{r}" for r in numeros]
            apuntar_de_cadena(top, de_cadena)
            self.__dict__.setdefault("_pares_cadena", set()).update((r, etiquetas[r - 1]) for r in numeros)
            # los que no son proteína y se llaman como uno de ellos (otro XYZ suelto, un ligando de verdad): el job
            # de antes numeraba sus fichas con todos (XYZ#1, XYZ#2), y quitar_restos_ligando las busca así
            nombres, es_proteina = {etiquetas[r - 1] for r in numeros}, set(proteina)
            self.__dict__.setdefault("_mismo_nombre", set()).update(
                (r, n) for r, n in enumerate(etiquetas, start=1) if n in nombres and r not in es_proteina)
            ahora = set(etiquetas_de_cadena(top, etiquetas, self.AMINO_ACIDS))
            for etiqueta in de_cadena:
                if etiqueta in ahora:
                    print(texto_residuo_cadena(etiqueta))
        return proteina

    def borra_al_final(self, rutas, aviso=""):
        """Apunta esas rutas de la carpeta de la simulación para que el guion las borre, y diga aviso, cuando los
        resultados de este job estén ya en su sitio (utils.borrar_al_final). Aquí no se borra nada"""
        borrar_al_final(rutas, self.scratch_dir, getattr(self, "work_dir", os.getcwd()), aviso)

    def quitar_restos_ligando(self, *patrones):
        """Quita de la carpeta de la simulación (borra_al_final) lo que dejó un análisis de antes de este job con un
        residuo de la cadena como ligando (utils.restos_de_ligando: patrones con {e} = S2P306 y {f} = su ficha), de los
        residuos de cadena que ha visto (proteina). Sin ellos, nada. Al final del job, con todo escrito y si acaba
        bien. -> las rutas"""
        pares = self.__dict__.get("_pares_cadena") or set()
        rutas = restos_de_ligando(getattr(self, "work_dir", os.getcwd()), patrones, pares,
                                  self.__dict__.get("_mismo_nombre") or ()) if pares else []
        if rutas:
            nombres = sorted({f"{n}{r}" for r, n in pares})
            self.borra_al_final(rutas, f"- Removed {len(rutas)} result{'s' if len(rutas) > 1 else ''} of an earlier "
                                f"job that took {', '.join(nombres)} as a ligand: "
                                + ", ".join(os.path.relpath(r, getattr(self, "work_dir", os.getcwd())) for r in rutas))
        return rutas

    def nombres_proteina(self, top):
        """Los nombres de residuo de la proteína de ese top para una máscara por nombre (utils.nombres_proteina): los
        de config.py y los de sus residuos de cadena por enlaces"""
        return nombres_proteina(residuos_top(top), self.AMINO_ACIDS, top)

    def clasificar_residuos(self, residue_labels, ranges = None, top = None):
        """
        Clasifica los residuos en proteina y no proteína (utils.proteina_top). top: el top del que son las etiquetas
        """
        protein_residues = []
        non_protein_residues = []
        nombres = []
        dic_residues = {}

        # como utils.ligandos_top: los lípidos solo si son una membrana, y sin las aguas que no se llaman WAT (de un
        # top de CHARMM-GUI: TIP3, SOL...) ni los iones de un átomo (IONES_TOP)
        lipidos = set(self.MEMBRANE_RESIDUES) if con_membrana(residue_labels, self.MEMBRANE_RESIDUES) else set()
        proteina = set(self.proteina(residue_labels, top))
        # un ion de un átomo no es un ligando con cualquier nombre (utils.un_atomo: por el top), como en ligand e
        # interactions. Antes sí si su nombre no estaba en IONES_TOP
        iones = un_atomo(top, residue_labels) if top else set()
        sueltos = iones_sueltos(top, residue_labels) if iones else []
        if sueltos:
            print(f"- {', '.join(sueltos)}: one atom, an ion and not a ligand (its name is not one makep knows)")
        for i, residue in enumerate(residue_labels, start=1):
            dic_residues[i] = residue
            if i in proteina:
                protein_residues.append(i)
            else:
                if residue not in self.RES_TO_AVOID and residue not in lipidos and residue not in AGUAS \
                        and residue not in IONES_TOP and i not in iones:
                    non_protein_residues.append(i)
                    nombres.append(residue)
        all_protein_residues = protein_residues.copy()
        if ranges:
            valid_indices = []
            for start, end in ranges:
                valid_indices.extend(range(start, end + 1))
            protein_residues = [i for i in protein_residues if i in valid_indices]

        self.protein_residues = protein_residues
        self.non_protein_residues = non_protein_residues
        self.nombres_noprot = nombres
        self.dic_residues = dic_residues
        self.all_protein_residues = all_protein_residues

        if self.protein_residues:
            print(f"- Found {len(self.all_protein_residues)} protein residues")
            print(f"- Using protein residues {self.protein_residues[0]} to {self.protein_residues[-1]}")
        else:
            print("- No protein residues found.")
            sys.exit(1)
        if self.non_protein_residues:
            ligandos_str = ", ".join([f"{nombre}{numero}" for nombre, numero in zip(self.nombres_noprot, self.non_protein_residues)])
            print(f"- Ligands or cofactors: {ligandos_str}")

        return protein_residues, non_protein_residues, nombres, dic_residues, all_protein_residues

    def obtener_tiempo_por_frame(self, defecto=0.005):
        """Tiempo por frame (ns) de la dinámica de la carpeta: utils.ns_por_frame, la misma regla que makep status. Si
        no se sabe, el de por defecto (0,005 ns: dt 2 fs y ntwx 2500), con un aviso. defecto=None para quien no puede
        suponerlo (rst2pdb --frames: un tiempo daría otro frame con el nombre de ese tiempo)"""
        ns, de_donde, avisos = ns_por_frame_carpeta()
        for k, aviso in enumerate(avisos):
            print(("- Warning: " if k == 0 else "  ") + aviso)
        if ns:
            print(f"- Time per frame: {ns:g} ns ({de_donde})")
            return ns
        if defecto is None:
            print("- Could not read dt/ntwx (no time in the NetCDF chunks, no input or output of Amber): the time of "
                  "each frame is unknown")
            return None
        print("- Could not read dt/ntwx (no time in the NetCDF chunks, no input or output of Amber): using the "
              f"default value, {defecto:g} ns (dt 2 fs and ntwx 2500)")
        return defecto

    def obtener_temperatura(self, pedida=None, defecto=300.0):
        """La temperatura (K) de -kT ln P en las superficies de energía libre: la pedida (--temperature), si no el temp0
        de la dinámica de la carpeta (utils.temperatura_dinamica), y si no se sabe la de por defecto, con un aviso"""
        if pedida:
            print(f"- Temperature for the free energy: {pedida:g} K (--temperature)")
            return pedida
        t, de_donde = temperatura_dinamica()
        if t:
            print(f"- Temperature for the free energy: {t:g} K (temp0 of {de_donde})")
            return t
        print("- Warning: no temp0 in the inputs or outputs of Amber of this folder: the free energy uses "
              f"{defecto:g} K (--temperature to give it)")
        return defecto


    def rmsd_rmsf(self, archivo_full, archivo_top, start_frame=1, stop_frame=None, stride=1, super_ref=None,
                  referencia=None, carpeta=""):
        """
        RMSD de proteina y ligandos + RMSF de la proteina. Escribe en carpeta (la del scratch; lo que lee, de la
        actual) y devuelve las letras de los rmsd_chain_<letra>.dat que ha escrito.

        referencia: la minimización con los átomos de archivo_top (referencia_recortada): el RMSD de la proteína, de
        cada cadena y de los ligandos frente a ella, la misma para todo el tramo y todas las réplicas (antes frente al
        primer frame del tramo: con --range 50% la curva empezaba en 0 a mitad de la dinámica). Sin ella, el primer
        frame. super_ref: una tupla (rst, top, mask, ref_mask): RMSD de la proteina respecto a una referencia externa,
        superponiendo `mask` del sistema sobre `ref_mask` (las cadenas y los ligandos, entonces frente al primer frame:
        la minimización está en otro marco)
        """
        ref = None if super_ref else referencia
        frente = "ref [minimizada]" if ref else "first"
        print("- Analysing RMSD and RMSF...")

        # cpptraj corre en carpeta: lo que escribe, con su nombre, y lo que lee, con ruta_en
        ruta_en = self.rutas_cpptraj(carpeta) if carpeta else str
        file_cpptraj_inp = os.path.join(carpeta, "rmsd_cpptraj.in")
        file_cpptraj_out = os.path.join(carpeta, "rmsd_cpptraj.out")
        j = 0
        with open(file_cpptraj_inp, "w") as file_cpptraj:
            file_cpptraj.write(f"parm {ruta_en(archivo_top)}\n")
            if super_ref:
                super_rst, super_top, super_mask, super_ref_mask = super_ref
                file_cpptraj.write(f"parm {ruta_en(super_top)} [super]\n")
                file_cpptraj.write(f"reference {ruta_en(super_rst)} parm [super]\n")
            if ref:
                file_cpptraj.write(f"reference {ruta_en(ref)} [minimizada]\n")
            if stop_frame is None:
                file_cpptraj.write(f"trajin {ruta_en(archivo_full)} {start_frame} last {stride}\n")
            else:
                file_cpptraj.write(f"trajin {ruta_en(archivo_full)} {start_frame} {stop_frame} {stride}\n")
            if super_ref:
                file_cpptraj.write(f"rms reference out rmsd_prot.dat {super_mask} {super_ref_mask}\n")
            else:
                file_cpptraj.write(f"rms {frente} out "
                                   f"rmsd_prot.dat {mascara_residuos(self.protein_residues, 'CA,C,N,O')}\n")
            # por átomo, y la media de cada residuo sin pesar (rmsf_por_residuo): byres pesa por la masa
            file_cpptraj.write(f"atomicfluct out rmsf_atomos.dat {mascara_residuos(self.protein_residues, 'CA,C,N,O')} "
                               "byatom\n")
            for i in self.non_protein_residues:
                # los átomos pesados, como la ficha del ligando (antes con los H: dos RMSD del ligando distintos en
                # el mismo informe, auditoría del 05/11/2026), en el marco de la proteína (nofit tras su ajuste) y
                # con los átomos equivalentes por simetría emparejados (el giro de un fenilo o de un carboxilato no
                # es un movimiento: 1 Å de más en un ligando de 20 átomos pesados). utils.RMSD_LIGANDO
                file_cpptraj.write(f"symmrmsd {frente} out rmsd_ligand_{self.nombres_noprot[j]}{i}.dat "
                                   f":{i}&!@H= nofit\n")
                j += 1
            # Homo-oligómero: RMSD de cada cadena ajustada sobre sí misma. Al final, porque cada rms
            # superpone el frame y así no cambia el ajuste de los cálculos de arriba
            copias = self.cadenas()
            letras = self.letras_cadenas(copias)
            for letra, (a, b) in zip(letras, copias):
                tramo = [i for i in self.all_protein_residues if a <= i <= b]
                file_cpptraj.write(f"rms {frente} out rmsd_chain_{letra}.dat {mascara_residuos(tramo, 'CA,C,N,O')}\n")
            file_cpptraj.write("run\n")
            file_cpptraj.write("quit\n")

        run_cpptraj(file_cpptraj_inp, file_cpptraj_out, cwd=carpeta or None)

        os.remove(file_cpptraj_inp)
        os.remove(file_cpptraj_out)
        escribir_rmsf_residuos(os.path.join(carpeta, "rmsf_atomos.dat"), archivo_top,
                               os.path.join(carpeta, "rmsf_prot.dat"))
        return letras

    def quitar_rmsd_cadenas(self, letras):
        """Quita de la carpeta de la simulación (borra_al_final) los rmsd_chain_<letra>.dat de un rmsd de antes con una
        letra que ya no sale (la de cada copia es la del PDB aunque empiece por un cap,
        versión 5 del método): el report los enseñaría junto a los de ahora. Al final del job, como
        quitar_restos_ligando. -> las rutas"""
        viejos = sorted(r for r in glob.glob(os.path.join(getattr(self, "work_dir", os.getcwd()), "rmsd_chain_*.dat"))
                        if os.path.basename(r)[len("rmsd_chain_"):-len(".dat")] not in letras)
        if viejos:
            self.borra_al_final(viejos, "- Removed the RMSD of each chain of an earlier rmsd with other chain letters: "
                                + ", ".join(os.path.basename(r) for r in viejos))
        return viejos

    def cadenas(self):
        """[(primero, último)] de cada copia de la cadena si la proteína es un homo-oligómero, si no []"""
        numeros = getattr(self, "all_protein_residues", None) or []
        return cadenas_iguales(numeros, [self.dic_residues[i] for i in numeros]) if numeros else []

    def letras_cadenas(self, copias):
        """La letra de cadena del PDB de cada copia [(primero, último)] (utils.letra_tramo con numbering.txt del
        build del proyecto: la del primer residuo que la tiene, no la del primero, que puede ser un cap), o A, B,
        C... por orden si no se sabe (antes siempre por orden: un dímero de las cadenas B y C salía A y B)"""
        numeracion = numeracion_proyecto()
        letras = [letra_tramo([i for i in self.all_protein_residues if a <= i <= b], self.dic_residues, numeracion, n)
                  for n, (a, b) in enumerate(copias)]
        if len(set(letras)) < len(letras):  # dos tramos con la misma letra: por orden
            letras = [chr(65 + n % 26) for n in range(len(copias))]
        return letras

    def amber2gromcs(self, archivo_top, archivo_nc):
        """Convert Amber trajectory to GROMACS format"""

        file_cpptraj_in = os.path.join(self.work_dir, "amber2gromcs.in")
        file_cpptraj_out = os.path.join(self.work_dir, "amber2gromcs.out")
        nombre_trj = os.path.splitext(os.path.basename(archivo_nc))[0]
        
        with open(file_cpptraj_in, "w") as file_traj:
            file_traj.write(f"parm {archivo_top}\n")
            file_traj.write(f"trajin {archivo_nc}\n")
            file_traj.write(f"trajout {nombre_trj}.xtc\n")

        run_cpptraj(file_cpptraj_in, file_cpptraj_out)

        os.remove(file_cpptraj_in)
        os.remove(file_cpptraj_out)
