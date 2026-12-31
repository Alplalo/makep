# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Los parámetros de un sitio metálico (makep system params --metal A500 --step ...): la QM (Gaussian u ORCA, en
el scratch local), el relax del sitio y MCPB.py. Sale de sistema_job.py: sistema_job.main lo llama, y de
sistema_job toma lo del build que usa (leap_in, tleap, preparar_pdb...: va después en tests/capas.py). Lo de
la QM que usan también los ligandos (correr, cola, gaussian, recursos_job) está aquí.
"""

import datetime
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
from types import SimpleNamespace

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from utils import escribir_json  # noqa: E402
from utils import sha256_fichero as sha256  # noqa: E402
import metales  # noqa: E402
import puente_orca  # noqa: E402
import sistema_utils as su  # noqa: E402
import utils as utils_top  # noqa: E402
from sistema_job import (_SIGUE, carpeta_local, leap_in, parametros_auto, plantilla_cluster, preparar_pdb, tleap,
                         traer_de_local, version_mcpb, version_qm, versiones)  # noqa: E402


# ------------------------------------------------------------------------------------------ params de un sitio metálico
JOBS_DIR = os.path.dirname(os.path.abspath(__file__))
CHOQUE_RELAX = 2.2                  # Å: un átomo pesado movido por el relax más cerca de esto de otro de fuera, aviso
METAL_MOVIDO_RELAX = 0.3            # Å: un metal que el relax mueve más que esto, aviso (el sitio ya no es el del PDB)


def correr(cmd, carpeta, log, entrada=None, entorno=None):
    """Ejecuta un programa en esa carpeta con su salida en log (entorno: el de os.environ si None). -> código de salida
    (negativo si lo mató una señal: -11 = Segmentation fault)"""
    with open(os.path.join(carpeta, log), "w") as f:
        if entrada:
            with open(os.path.join(carpeta, entrada)) as e:
                return subprocess.run(cmd, cwd=carpeta, stdin=e, stdout=f, stderr=subprocess.STDOUT,
                                      env=entorno).returncode
        return subprocess.run(cmd, cwd=carpeta, stdout=f, stderr=subprocess.STDOUT, env=entorno).returncode


# ORCA en el scratch local del job: en work/ (NFS) dejaba allí sus temporales (650 MB el modelo pequeño y 4,4 GB el
# grande de 1CZP) y usaba de media 5-6 de las 16 CPUs (Gaussian, con su scratch en $TMPDIR, 15): su primer SCF del
# modelo pequeño tardó 36 min y Gaussian hizo la optimización entera en 9. Lo que va
# escribiendo vuelve a work/ cada SINCRONIZAR_S y al acabar, también si SLURM para el job: con eso sigue un TIMEOUT
SINCRONIZAR_S = 120


def correr_en_local(cmd, trabajo, log, prefijo, ficheros=()):
    """
    correr() en el scratch del job (carpeta_local) con ficheros (los de entrada, de trabajo) copiados allí: lo que
    escribe con prefijo vuelve a trabajo cada SINCRONIZAR_S (la salida y la geometría) y al acabar (todo). Si SLURM
    para el job (SIGTERM, el tiempo), para el programa y trae lo que haya antes de salir. Sin scratch, en trabajo
    """
    import signal
    local = carpeta_local(trabajo, prefijo)
    if local is None:
        return correr(cmd, trabajo, log)
    for f in ficheros:
        shutil.copy2(os.path.join(trabajo, f), os.path.join(local, f))
    print(f"  {prefijo}: running in the local scratch of the job ({local}), copied back to work/", flush=True)

    def parar(signum, _):
        raise SystemExit(f"ERROR: the job was stopped (signal {signum}) while running {prefijo}: what it wrote is "
                         "in work/, and makep system params -q <queue> again goes on from there")

    anterior = signal.signal(signal.SIGTERM, parar)
    proc = None
    try:
        with open(os.path.join(local, log), "w") as f:
            proc = subprocess.Popen(cmd, cwd=local, stdout=f, stderr=subprocess.STDOUT)
            while True:
                try:
                    return proc.wait(timeout=SINCRONIZAR_S)
                except subprocess.TimeoutExpired:
                    traer_de_local(local, trabajo, prefijo, todo=False)
    finally:
        signal.signal(signal.SIGTERM, anterior)
        if proc is not None and proc.poll() is None:
            proc.terminate()
            try:
                proc.wait(timeout=10)
            except subprocess.TimeoutExpired:
                proc.kill()
        traer_de_local(local, trabajo, prefijo)
        shutil.rmtree(local, ignore_errors=True)


def resp_de_modulo(trabajo):
    """
    El resp de los ajustes RESP (ligandos con resp y MCPB.py -s 3): el del módulo de MAKEP_RESP_MODULE
    (config.MODULO_RESP, amber/24: el resp de amber/26 del cluster acaba con Segmentation fault, también con la pila
    sin límite; el de amber/24 no, con el mismo ESP), en un guion work/resp_bin/resp con las librerías de ese módulo.
    -> el entorno con esa carpeta delante en el PATH, o None (el resp del PATH, y lo dice)
    """
    modulo = os.environ.get("MAKEP_RESP_MODULE")
    if not modulo:
        return None
    r = subprocess.run(["bash", "-c", "source /etc/profile >/dev/null 2>&1; module purge >/dev/null 2>&1; "
                        f"{modulo} >/dev/null 2>&1 && command -v resp && printf '%s\\n' \"$LD_LIBRARY_PATH\""],
                       capture_output=True, text=True)
    lineas = r.stdout.splitlines()
    if r.returncode or not lineas or not os.path.isfile(lineas[0]):
        print(f"  note: no resp with '{modulo}': the resp of the PATH ({shutil.which('resp') or 'none'})", flush=True)
        return None
    carpeta = os.path.join(trabajo, "resp_bin")
    os.makedirs(carpeta, exist_ok=True)
    guion = os.path.join(carpeta, "resp")
    with open(guion, "w") as f:
        f.write(f"#!/bin/bash\n# makep: the resp of {modulo}\n"
                f"export LD_LIBRARY_PATH={shlex.quote(lineas[1] if len(lineas) > 1 else '')}\n"
                f"exec {shlex.quote(lineas[0])} \"$@\"\n")
    os.chmod(guion, 0o755)
    print(f"  resp: {lineas[0]} ({modulo})", flush=True)
    return dict(os.environ, PATH=carpeta + os.pathsep + os.environ.get("PATH", ""))


def cola(ruta, n=12):
    try:
        with open(ruta, errors="replace") as f:
            return "".join(f.readlines()[-n:])
    except OSError:
        return ""


def minutos(desde):
    """Los minutos enteros desde ese momento (datetime)"""
    return int((datetime.datetime.now() - desde).total_seconds() // 60)


def recursos_job():
    """(CPUs, GB para %mem de Gaussian: el 80 % de lo que da SLURM, que Gaussian usa algo más que %mem). Las CPUs: las
    de la tarea (Gaussian, --cpus-per-task) por las tareas (ORCA, que lanza un proceso MPI por tarea: --ntasks)"""
    cpus = int(os.environ.get("SLURM_CPUS_PER_TASK") or 1) * int(os.environ.get("SLURM_NTASKS") or 1)
    mem_slurm = int(os.environ.get("SLURM_MEM_PER_NODE") or 0) / 1024 or 2 * cpus / 0.8
    return cpus, max(1, int(0.8 * mem_slurm))


def gaussian(trabajo, entrada, t0):
    """
    g16 < entrada > .log en la carpeta de trabajo, con los recursos del job. SystemExit si no acaba bien. Para seguir
    tras un intento que no acabó (TIMEOUT: la partición da un día): si su .log ya dice Normal termination no se
    repite, una optimización que hizo algún paso sigue como una nueva desde la última geometría de su .log
    (metales.entrada_reinicio: con sus átomos congelados) y lo demás empieza de nuevo (si toma la geometría del .chk,
    del .chk de antes del primer intento, <x>_start.chk). El .log anterior queda como <x>_try<N>.log
    """
    base = os.path.splitext(entrada)[0]
    log = base + ".log"
    ruta_log = os.path.join(trabajo, log)
    if metales.termino_bien(ruta_log):
        print(f"  {entrada}: already done (work/{log})", flush=True)
        return
    cpus, mem_gb = recursos_job()
    metales.recursos_gaussian(os.path.join(trabajo, entrada), cpus, mem_gb)
    a_correr, reinicio = entrada, None
    if os.path.exists(ruta_log):
        antes = metales.apartar_log(ruta_log)
        reinicio = metales.entrada_reinicio(os.path.join(trabajo, entrada), antes)
        if reinicio:
            a_correr = os.path.basename(reinicio[0])
            agotados = metales.pasos_agotados(antes)
            print(f"  {entrada}: goes on from step {reinicio[1]} of the previous run (a new optimization from its last "
                  "geometry, with the same frozen atoms"
                  + (f", with more steps than the {agotados} it used up" if agotados else "")
                  + f", the previous log is work/{os.path.basename(antes)})", flush=True)
        else:
            print(f"  {entrada}: starts again (the previous run did not finish: work/{os.path.basename(antes)})",
                  flush=True)
    chk = metales.chk_de(os.path.join(trabajo, entrada))
    if chk and not reinicio and metales.lee_chk(metales.ruta_gaussian(os.path.join(trabajo, entrada))):
        inicio = os.path.join(trabajo, f"{base}_start.chk")  # el .chk tal como lo dejó el paso anterior
        if os.path.isfile(inicio):
            shutil.copy2(inicio, os.path.join(trabajo, chk))
        elif os.path.isfile(os.path.join(trabajo, chk)):
            shutil.copy2(os.path.join(trabajo, chk), inicio)
    inicio_g16 = datetime.datetime.now()
    correr(["g16"], trabajo, log, entrada=a_correr)
    if reinicio:  # que siga con el mismo método (con "#P Opt=(Restart)", g16 B.01 pasaba a RHF/STO-3G)
        antes_m, ahora_m = metales.metodo_scf(antes), metales.metodo_scf(ruta_log)
        if antes_m and ahora_m and antes_m != ahora_m:
            raise SystemExit(f"ERROR: the restart of {entrada} ran with {ahora_m}, not with {antes_m} as the previous "
                             f"run (work/{log}, work/{os.path.basename(reinicio[0])}). makep system params --overwrite "
                             "starts all again")
    if not metales.termino_bien(ruta_log):
        agotados = metales.pasos_agotados(ruta_log)
        raise SystemExit(f"ERROR: Gaussian did not finish {entrada} (work/{log}):\n" + cola(ruta_log, 25)
                         + (f"\nThe optimization used up its {agotados} steps (Number of steps exceeded)."
                            if agotados else "")
                         + "\nmakep system params -q <queue> again goes on from here (what finished is not repeated "
                           "and an optimization goes on from its last geometry"
                         + (", with more steps" if agotados else "")
                         + "). With --overwrite, all from the start")
    print(f"  {entrada}: done in {minutos(inicio_g16)} min ({minutos(t0)} min since the job started)", flush=True)


def orca_exe():
    """El ORCA de MAKEP_ORCA (config.ORCA, con su ruta completa: así encuentra sus programas MPI) o el del PATH"""
    exe = os.path.expandvars(os.environ.get("MAKEP_ORCA", "")) or shutil.which("orca") or ""
    if not os.path.isfile(exe):
        raise SystemExit(f"ERROR: ORCA not found (MAKEP_ORCA={exe or 'not set'}): dir of [orca] and orca of the queue "
                         "in the site profile")
    return exe


def orca(trabajo, entrada, t0, xyz=None, moinp=None, de=None):
    """
    ORCA para una entrada de Gaussian de MCPB.py (puente_orca: <x>.com -> <x>_orca.inp/.out). Si ya acabó (y, si es
    una optimización, convergió) no se repite. Si no, la salida anterior queda como <x>_orca_try<N>.out y una
    optimización que hizo algún ciclo sigue como una nueva desde su última geometría (los congelados, en su sitio),
    con el doble de ciclos si los agotó. xyz/moinp: la geometría y los orbitales de otro paso (las frecuencias, de la
    optimización). de: la entrada de la que tomar carga, multiplicidad y átomos si esta los lee del .chk (Geom=
    AllCheckpoint, las frecuencias de MCPB.py). SystemExit si no acaba bien
    """
    g = puente_orca.leer_gaussian(os.path.join(trabajo, entrada))
    if g["carga"] is None and de:
        g0 = puente_orca.leer_gaussian(os.path.join(trabajo, de))
        g = dict(g, carga=g0["carga"], mult=g0["mult"], atomos=[(el, False, xyz0) for el, _, xyz0 in g0["atomos"]])
    base = entrada[:-len(".com")] + "_orca"
    out = os.path.join(trabajo, base + ".out")
    optimizacion = g["tipo"] == "opt"
    if puente_orca.hecho(out, optimizacion):
        print(f"  {entrada}: already done with ORCA (work/{base}.out)", flush=True)
        return
    exe = orca_exe()
    nproc, mem_gb = recursos_job()
    maxcore = max(500, int(mem_gb * 1024 * 0.85 / nproc))  # MB por proceso: ORCA usa algo más que %maxcore
    maxiter = None
    if os.path.exists(out):
        n = 1
        while os.path.exists(os.path.join(trabajo, f"{base}_try{n}.out")):
            n += 1
        antes = os.path.join(trabajo, f"{base}_try{n}.out")
        os.rename(out, antes)
        if os.path.isfile(os.path.join(trabajo, base + ".inp")):  # y su entrada, con el mismo número
            shutil.copy2(os.path.join(trabajo, base + ".inp"), os.path.join(trabajo, f"{base}_try{n}.inp"))
        ciclos = puente_orca.ciclos(antes) if optimizacion else 0
        geometria = puente_orca.ultima_geometria(os.path.join(trabajo, base)) if ciclos else None
        if geometria and len(geometria) == len(g["atomos"]):
            g = dict(g, atomos=[(el, c, xyz0 if c else nueva) for (el, c, xyz0), nueva in zip(g["atomos"], geometria)])
            agotados = puente_orca.agotados(antes)
            if agotados:
                maxiter = 2 * puente_orca.maxiter_de(os.path.join(trabajo, base + ".inp"))
            print(f"  {entrada}: goes on from cycle {ciclos} of the previous ORCA run (a new optimization from its "
                  f"last geometry, with the same frozen atoms" + (f", {maxiter} cycles" if maxiter else "")
                  + f", the previous output is work/{os.path.basename(antes)})", flush=True)
        else:
            print(f"  {entrada}: starts again with ORCA (the previous run did not finish: work/{os.path.basename(antes)})",
                  flush=True)
    with open(os.path.join(trabajo, base + ".inp"), "w") as f:
        f.write(puente_orca.entrada(g, nproc, maxcore, xyz=xyz, moinp=moinp, maxiter=maxiter))
    inicio = datetime.datetime.now()
    correr_en_local([exe, base + ".inp"], trabajo, base + ".out", base,
                    [base + ".inp"] + [f for f in (xyz, moinp) if f])
    if not puente_orca.hecho(out, optimizacion):
        agotados = puente_orca.agotados(out)
        raise SystemExit(f"ERROR: ORCA did not finish {entrada} (work/{base}.out):\n" + cola(out, 25)
                         + (f"\nThe optimization used up its {agotados} cycles." if agotados else "")
                         + "\nmakep system params -q <queue> again goes on from here (what finished is not repeated "
                           "and an optimization goes on from its last geometry"
                         + (", with more cycles" if agotados else "") + "). With --overwrite, all from the start")
    print(f"  {entrada}: done with ORCA in {minutos(inicio)} min ({minutos(t0)} min since the job started)", flush=True)


def comprobar_hessiana(trabajo, nombre):
    """SystemExit si la Hessiana del .fchk del modelo pequeño es 0 para algún átomo: MCPB.py -s 2 daría 0 en sus
    constantes de fuerza sin decir por qué (metales.hessiana_nula)"""
    fchk = f"{nombre}_small_opt.fchk"
    nulos, n = metales.hessiana_nula(os.path.join(trabajo, fchk))
    if not nulos:
        return
    with open(os.path.join(trabajo, f"{nombre}_small_opt.com")) as f:
        lineas = f.read().splitlines()
    _, _, i_carga, fin = metales.partes_gaussian(lineas)
    etiquetas = [f"{ln.split()[0]}{k + 1}" for k, ln in enumerate(lineas[i_carga + 1:fin])]
    nombres = [etiquetas[a] if a < len(etiquetas) else str(a + 1) for a in nulos]
    raise SystemExit(f"ERROR: the Hessian in work/{fchk} is 0 for {len(nulos)} of its {n} atoms ("
                     + ", ".join(nombres[:12]) + (", ..." if len(nombres) > 12 else "") + "): MCPB.py -s 2 would "
                     "give 0 for their force constants. They were left out of the frequency calculation (frozen). "
                     "makep system params -q <queue> --overwrite redoes the site")


def orca_small(trabajo, nombre, t0):
    """El modelo pequeño con ORCA: optimización, frecuencias en su geometría (con sus orbitales) y el .fchk para
    MCPB.py -s 2 (coordenadas y Hessiana del .hess)"""
    opt = f"{nombre}_small_opt_orca"
    orca(trabajo, f"{nombre}_small_opt.com", t0)
    gbw = opt + ".gbw" if os.path.isfile(os.path.join(trabajo, opt + ".gbw")) else None
    orca(trabajo, f"{nombre}_small_fc.com", t0, xyz=opt + ".xyz", moinp=gbw, de=f"{nombre}_small_opt.com")
    hess = os.path.join(trabajo, f"{nombre}_small_fc_orca.hess")
    try:
        coords, h = puente_orca.leer_hess(hess)
    except (OSError, ValueError) as e:
        raise SystemExit(f"ERROR: the Hessian of ORCA could not be read (work/{os.path.basename(hess)}): {e}")
    n = len(puente_orca.leer_gaussian(os.path.join(trabajo, f"{nombre}_small_opt.com"))["atomos"])
    if len(coords) != 3 * n:
        raise SystemExit(f"ERROR: work/{os.path.basename(hess)} has {len(coords) // 3} atoms, the small model {n}")
    puente_orca.escribir_fchk(os.path.join(trabajo, f"{nombre}_small_opt.fchk"), coords, h, os.path.basename(hess))
    print(f"  {nombre}_small_opt.fchk: written from the ORCA Hessian ({n} atoms)", flush=True)
    comprobar_hessiana(trabajo, nombre)


def mixto_small(trabajo, nombre, t0):
    """qm = mixed: la optimización del modelo pequeño con ORCA (más rápido optimizando) y las frecuencias con Gaussian
    (más rápido con la Hessiana) en la geometría de ORCA, con 5D (la misma base), y el .fchk de formchk para MCPB.py
    -s 2 (metales.programa_de: en 3CB8, 130 + 241 min frente a 337 + 241 con Gaussian y 130 + 478 con ORCA)"""
    if not shutil.which("g16"):
        raise SystemExit("ERROR: g16 is not in the PATH (qm = mixed: the frequencies are done with the Gaussian of "
                         "[gaussian] in the site profile, loaded by the job)")
    os.environ.setdefault("GAUSS_SCRDIR", os.environ.get("TMPDIR") or trabajo)
    opt = f"{nombre}_small_opt_orca"
    orca(trabajo, f"{nombre}_small_opt.com", t0)
    if not metales.frecuencias_mixto_hecho(trabajo, nombre):
        geometria = puente_orca.leer_xyz(os.path.join(trabajo, opt + ".xyz"))
        try:
            antes = metales.frecuencias_en(trabajo, nombre, geometria, metales.TITULO_MIXTO, mixto=True)
        except ValueError as e:
            raise SystemExit(f"ERROR: {e} (work/{opt}.xyz, the geometry optimized by ORCA)")
        print(f"  {nombre}_small_fc.com: Gaussian frequencies at the geometry optimized by ORCA (work/{opt}.xyz), with "
              "5D, the spherical d functions of ORCA, and no atom frozen"
              + (f". The previous frequencies: work/{os.path.basename(antes)}" if antes else ""), flush=True)
    gaussian(trabajo, f"{nombre}_small_fc.com", t0)
    rc = correr(["formchk", f"{nombre}_small_opt.chk", f"{nombre}_small_opt.fchk"], trabajo, "formchk.log")
    if rc != 0 or not os.path.isfile(os.path.join(trabajo, f"{nombre}_small_opt.fchk")):
        raise SystemExit("ERROR: formchk failed (work/formchk.log):\n" + cola(os.path.join(trabajo, "formchk.log")))
    comprobar_hessiana(trabajo, nombre)


def orca_large(trabajo, nombre, t0):
    """El modelo grande con ORCA: el SCF, el potencial en los puntos de Merz-Kollman con orca_vpot y el .log con el
    formato de Gaussian que lee MCPB.py -s 3"""
    entrada = f"{nombre}_large_mk.com"
    base = f"{nombre}_large_mk_orca"
    g = puente_orca.leer_gaussian(os.path.join(trabajo, entrada))
    radios, faltan = puente_orca.radios_mk(g["atomos"], g["radios"])
    if faltan:  # antes del SCF: sin radio no hay puntos
        raise SystemExit(f"ERROR: no Merz-Kollman radius for {', '.join(faltan)} (puente_orca.RADIOS_MK, or ReadRadii "
                         f"at the end of work/{entrada})")
    orca(trabajo, entrada, t0)
    puntos = puente_orca.puntos_mk(g["atomos"], radios, g["densidad"])
    puente_orca.escribir_puntos(os.path.join(trabajo, base + "_vpot.xyz"), puntos)
    vpot = os.path.join(os.path.dirname(orca_exe()), "orca_vpot")
    # <base>.scfp no es un fichero: es el nombre de la densidad del SCF dentro de <base>.densities (ORCA 6, KeepDens)
    rc = correr([vpot, base + ".gbw", base + ".scfp", base + "_vpot.xyz", base + "_vpot.out"], trabajo,
                base + "_vpot.log")
    try:
        valores = puente_orca.leer_vpot(os.path.join(trabajo, base + "_vpot.out"), len(puntos))
    except ValueError as e:
        raise SystemExit(f"ERROR: orca_vpot failed (code {rc}): {e}. work/{base}_vpot.log:\n"
                         + cola(os.path.join(trabajo, base + "_vpot.log")))
    puente_orca.escribir_log_esp(os.path.join(trabajo, f"{nombre}_large_mk.log"), g["atomos"], puntos, valores,
                                 base + ".out")
    print(f"  {nombre}_large_mk.log: the ESP of ORCA at {len(puntos)} Merz-Kollman points, for MCPB.py", flush=True)


def lejos_tras_relax(sitios, indice, antes, despues, lista, distancias):
    """Lo que el relax deja lejos (auditoría del 05/11/2026: el Zn de 1CA2 dejó su agua a 2,95 Å sin que nadie lo
    dijera): ([{"metal", "movido"}] de los metales que se movieron más de METAL_MOVIDO_RELAX, [textos] de las aguas
    del cristal de cada metal que no entraron en el relax (fuera del modelo QM; las que entraron son dadores de
    distancias) y de los dadores del sitio más allá de CORTE_METAL: MCPB.py -s 1
    sobre la geometría relajada decide los enlaces con su corte). indice: {(clave, átomo): i} de antes/despues"""
    por_clave = {r["clave"]: r for r in lista}
    movidos, lejos = [], []
    for t in sitios:
        for mt in t["metales"]:
            a = indice.get((t["clave"], mt))
            if a is None:
                continue
            mov = metales.distancia(antes[a], despues[a])
            if mov > METAL_MOVIDO_RELAX:
                movidos.append({"metal": f"{mt} {t['clave']}", "movido": round(mov, 2)})
            for clave_w in t.get("aguas") or []:
                o = next((x for x in (por_clave.get(clave_w) or {}).get("atomos", []) if x["elemento"] == "O"), None)
                # una que entró en el relax (metales.aguas_relax) es un dador más: la dicen las distancias, y no está
                # fuera del modelo QM (antes salía dos veces, una diciendo que estaba fuera)
                if o is None or (clave_w, o["nombre"]) in indice:
                    continue
                d = metales.distancia(despues[a], [o["x"], o["y"], o["z"]])
                if d > su.CORTE_METAL:
                    lejos.append(f"the crystal water {clave_w} at {d:.2f} Å of {mt} {t['clave']} (it is outside "
                                 "the QM model: the build keeps it, it binds the metal in the PDB)")
    lejos += [f"{d['dador']} at {d['despues']:.2f} Å of {d['metal']} (MCPB.py may not bond it)"
              for d in distancias if d["despues"] > su.CORTE_METAL]
    return movidos, lejos


def relajar(trabajo, nombre, gr, info, lista, aguas=()):
    """
    [metals] X = mcpb relax: GFN2-xTB (relajar_sitio.py con el Python del entorno de xTB, MAKEP_XTB_PYTHON) sobre el
    modelo grande de MCPB.py con lo de metales.libres_relax libre (y los H) y el resto congelado. aguas: las del
    cristal que coordinan los metales (metales.aguas_relax), con sus H y libres: no están en el modelo de MCPB.py, y
    sin ellas el metal buscaba su ligando entre los residuos. Pone las coordenadas nuevas en mcpb.pdb. -> el resumen
    de relax.json (distancias antes y después, choques, coordenadas para el build, las aguas incluidas)
    """
    python = os.path.expandvars(os.environ.get("MAKEP_XTB_PYTHON", ""))
    if not python or not os.path.isfile(python):
        raise SystemExit("ERROR: relax needs the Python of the xTB environment (python of [xtb] in the site profile, "
                         f"MAKEP_XTB_PYTHON={python or 'not set'})")
    modelo = metales.leer_modelo(os.path.join(trabajo, f"{nombre}_large.pdb"))
    lineas_mcpb, de_mcpb = [], {}
    with open(os.path.join(trabajo, "mcpb.pdb")) as f:
        for i, ln in enumerate(f):
            lineas_mcpb.append(ln)
            if ln.startswith(("ATOM", "HETATM")):
                de_mcpb[int(ln[6:11])] = (i, ln[12:16].strip(), ln[76:78].strip())
    libres_claves = metales.libres_relax(gr)
    elementos, coords, libres, quien = [], [], [], []
    for i, (serial, nombre_at, resn, _, xyz) in enumerate(modelo):
        linea, nombre_mcpb, el = de_mcpb.get(serial, (None, None, None))
        corte = resn in ("ACE", "NME") or nombre_mcpb != nombre_at or not el  # los cortes: H y CH3 nuevos
        clave, nombre_sis = (None, None) if corte else info["atomos"][serial]
        el = (re.sub(r"[^A-Za-z]", "", nombre_at)[:1] if corte else el).capitalize()
        elementos.append(el)
        coords.append(xyz)
        quien.append((clave, nombre_sis, linea))
        if not corte and (el == "H" or clave in libres_claves):
            libres.append(i)
    # las aguas del cristal de los metales, con dos H lejos del metal más cercano: libres (no van a mcpb.pdb)
    por_clave = {r["clave"]: r for r in lista}
    indice = {(c, n): i for i, (c, n, _) in enumerate(quien) if c}  # {(clave, átomo): i}, con el O de cada agua
    metales_xyz = [coords[indice[(t["clave"], mt)]] for t in gr["sitios"] for mt in t["metales"]
                   if (t["clave"], mt) in indice]
    aguas_dentro = []
    for clave_w in aguas:
        o = next((a for a in (por_clave.get(clave_w) or {}).get("atomos", []) if a["elemento"] == "O"), None)
        if not o or not metales_xyz:
            continue
        xyz_o = [o["x"], o["y"], o["z"]]
        h1, h2 = metales.hidrogenos_agua(xyz_o, min(metales_xyz, key=lambda m_: metales.distancia(m_, xyz_o)))
        for el, xyz, q_ in (("O", xyz_o, (clave_w, o["nombre"], None)), ("H", h1, (None, None, None)),
                            ("H", h2, (None, None, None))):
            elementos.append(el)
            coords.append(xyz)
            quien.append(q_)
            libres.append(len(coords) - 1)
        indice[(clave_w, o["nombre"])] = len(coords) - 3
        aguas_dentro.append(clave_w)
    q, m = metales.carga_multiplicidad(os.path.join(trabajo, f"{nombre}_large_mk.com"))
    cpus, _ = recursos_job()
    escribir_json(os.path.join(trabajo, "relax_in.json"),
                  {"elementos": elementos, "coords": coords, "libres": libres, "carga": q, "uhf": m - 1,
                   "etemp": 1000.0, "max_pasos": 500, "cpus": cpus})
    # los hilos de xtb y de su BLAS, los del job (OpenBLAS abriría tantos como núcleos tiene el nodo)
    entorno = dict(os.environ, OMP_NUM_THREADS=str(cpus), OPENBLAS_NUM_THREADS=str(cpus), MKL_NUM_THREADS=str(cpus),
                   OMP_STACKSIZE="1G", PATH=os.path.dirname(python) + os.pathsep + os.environ.get("PATH", ""))
    for v in ("PYTHONPATH", "PYTHONHOME"):  # el Python del entorno de xTB, con lo suyo
        entorno.pop(v, None)

    print(f"  relax: GFN2-xTB of the large model ({len(modelo)} atoms"
          + (f" and the crystal water{'s' if len(aguas_dentro) > 1 else ''} {', '.join(aguas_dentro)} of the metal"
             if aguas_dentro else "") + f", charge {q:+d}, multiplicity {m}): "
          f"{len(libres)} free atoms ({', '.join(sorted(libres_claves) + aguas_dentro)} and the H), the rest fixed",
          flush=True)
    orden = [python, os.path.join(JOBS_DIR, "relajar_sitio.py"), "relax_in.json", "relax_out.json"]
    activar = os.path.join(os.path.dirname(python), "activate")
    if os.path.isfile(activar):  # como se usa ese entorno: source bin/activate (puede poner LD_LIBRARY_PATH...)
        orden = ["bash", "-c", f'source "{activar}" && exec "$@"', "relax"] + orden
    with open(os.path.join(trabajo, "relax.log"), "w") as f:
        rc = subprocess.run(orden, cwd=trabajo, stdout=f, stderr=subprocess.STDOUT, env=entorno).returncode
    if rc != 0 or not os.path.isfile(os.path.join(trabajo, "relax_out.json")):
        raise SystemExit("ERROR: the GFN2-xTB relaxation failed (work/relax.log):\n"
                         + cola(os.path.join(trabajo, "relax.log"), 20))
    with open(os.path.join(trabajo, "relax_out.json")) as f:
        out = json.load(f)
    nuevas = out["coords"]
    # mcpb.pdb con las coordenadas nuevas (lo que lee MCPB.py -s 1 otra vez)
    coordenadas, desplazamiento = {}, 0.0
    for i in libres:
        clave, nombre_sis, linea = quien[i]
        x, y, z = nuevas[i]
        if linea is not None:  # las aguas no están en mcpb.pdb (MCPB.py las deja fuera): solo en las coordenadas
            ln = lineas_mcpb[linea]
            lineas_mcpb[linea] = f"{ln[:30]}{x:8.3f}{y:8.3f}{z:8.3f}{ln[54:]}"
        if elementos[i] != "H" and clave:
            coordenadas.setdefault(clave, {})[nombre_sis] = [round(x, 3), round(y, 3), round(z, 3)]
            desplazamiento = max(desplazamiento, metales.distancia(coords[i], nuevas[i]))
    with open(os.path.join(trabajo, "mcpb.pdb"), "w") as f:
        f.writelines(lineas_mcpb)
    # distancias metal-dador antes y después
    distancias = []
    for t in gr["sitios"]:
        for mt, clave, resn, at, _, tipo in t["enlaces"]:
            a, b = indice.get((t["clave"], mt)), indice.get((clave, at))
            if a is not None and b is not None:  # las aguas, si entraron en el relax
                distancias.append({"metal": f"{mt} {t['clave']}", "dador": f"{at} {resn} {clave}",
                                   "antes": round(metales.distancia(coords[a], coords[b]), 2),
                                   "despues": round(metales.distancia(nuevas[a], nuevas[b]), 2)})
    metales_movidos, lejos = lejos_tras_relax(gr["sitios"], indice, coords, nuevas, lista, distancias)
    # choques con lo que no está en el modelo (sus átomos no se movieron). Los residuos de los cortes (ACE/NME del
    # modelo) están enlazados a lo que se mueve: no cuentan
    en_modelo = {c for c, _, _ in quien if c} | {info["atomos"][serial][0] for serial, _, resn, _, _ in modelo
                                                 if resn in ("ACE", "NME") and serial in info["atomos"]}
    movidos = [nuevas[i] for i in libres if elementos[i] != "H"]
    centro = [sum(p[k] for p in movidos) / len(movidos) for k in range(3)] if movidos else [0, 0, 0]
    choques = []
    for r in lista:
        if r["clave"] in en_modelo or r["tipo"] == "agua":
            continue
        for a in r["atomos"]:
            if a["elemento"] in ("H", "D"):
                continue
            p = [a["x"], a["y"], a["z"]]
            if metales.distancia(p, centro) > 25.0:
                break
            d = min(metales.distancia(p, n) for n in movidos)
            if d < CHOQUE_RELAX:
                choques.append(f"{a['nombre']} {r['resn']} {r['clave']} at {d:.2f} Å")
    resumen = {"metodo": out["metodo"], "convergido": out["convergido"], "pasos": out["pasos"],
               "energia": out["energia"], "libres": sorted(libres_claves), "carga": q, "multiplicidad": m,
               "distancias": distancias, "desplazamiento_max": round(desplazamiento, 2), "choques": choques[:20],
               "metales_movidos": metales_movidos, "lejos": lejos, "aguas": aguas_dentro,
               "coordenadas": coordenadas, "fecha": metales.ahora()}
    escribir_json(os.path.join(trabajo, metales.FICHERO_RELAX), resumen, indent=1)
    print(f"  relax: {'converged' if out['convergido'] else 'NOT converged'} after {out['pasos']} steps "
          f"({out['metodo']}), largest move {desplazamiento:.2f} Å", flush=True)
    for d in distancias:
        if abs(d["antes"] - d["despues"]) >= 0.05:
            print(f"    {d['metal']} - {d['dador']}: {d['antes']:.2f} -> {d['despues']:.2f} Å")
    if not out["convergido"]:
        print("  WARNING: the relaxation did not converge (work/relax.log). Its last geometry is used")
    for c_ in choques[:5]:
        print(f"  WARNING: after the relaxation a moved atom is close to {c_} (outside the QM model)")
    for x in metales_movidos:
        print(f"  WARNING: the relaxation moved {x['metal']} {x['movido']:.2f} Å (more than {METAL_MOVIDO_RELAX} Å): "
              "the site is no longer the one of the structure")
    for x in lejos:
        print(f"  WARNING: after the relaxation, {x}")
    return resumen


def _parametros_metal_plan(pm):
    """El plan del sitio (metales.planes) y si ya está hecho"""
    args, = pm.args,
    carpeta = os.getcwd()
    p = su.leer_conf()
    c = su.conf_estado(p, args.state)
    g = c["general"]
    lista = su.residuos_conf(g)
    pls = metales.planes(p, args.state, carpeta, lista)
    for pl in pls:
        if pl["error"]:
            raise SystemExit(f"ERROR: {pl['error']}")
    pl = next((x for x in pls if x["grupo"]["nombre"] == args.metal), None)
    if pl is None:
        raise SystemExit(f"ERROR: there is no metal site {args.metal} with mcpb in [metals] "
                         f"(there are: {', '.join(x['grupo']['nombre'] for x in pls) or 'none'})")
    gr, destino = pl["grupo"], pl["carpeta"]
    trabajo = os.path.join(destino, "work")
    nombre = gr["nombre"]
    if pl["hecho"] and not args.overwrite:
        print(f"{metales.texto_sitio(gr)}: already made ({os.path.relpath(destino)}/)")
        return 0
    t0 = datetime.datetime.now()
    pm.c, pm.carpeta, pm.destino, pm.g, pm.gr, pm.lista, pm.nombre = c, carpeta, destino, g, gr, lista, nombre
    pm.pl, pm.t0, pm.trabajo = pl, t0, trabajo
    return _SIGUE


def _parametros_metal_prep(pm):
    """El paso prep: tleap pone los H, MCPB.py -s 1, el relax si se pide y las entradas de QM"""
    args, c, carpeta, destino, g, gr, lista = pm.args, pm.c, pm.carpeta, pm.destino, pm.g, pm.gr, pm.lista
    nombre, pl, trabajo = pm.nombre, pm.pl, pm.trabajo
    if args.step == "prep":
        faltan = [x for x in ("tleap", "MCPB.py") if not shutil.which(x)]
        if faltan:
            raise SystemExit(f"ERROR: {', '.join(faltan)} not found: the metal sites need Amber (module amber of "
                             "the queue in the site profile)")
        if os.path.isdir(trabajo):  # lo de otra vez (MCPB.py no borra todo lo suyo, y un .fchk viejo se colaría)
            shutil.rmtree(trabajo)
        os.makedirs(trabajo)
        for f in (metales.FICHERO_SITIO, metales.FICHERO_FRCMOD):
            if os.path.exists(os.path.join(destino, f)):
                os.remove(os.path.join(destino, f))
        for clave, e in pl["receta"]["estados"].items():
            c["protonation"].setdefault(clave, e)
        auto = parametros_auto(c, lista, carpeta)
        c["general"]["crystal_waters"] = "no"  # el modelo de MCPB.py, sin aguas
        c["general"]["metal_waters"] = "no"
        numeracion, _ = preparar_pdb(c, lista, trabajo, auto)
        por_clave = {r["clave"]: r for r in lista}
        plantillas = []
        for _, k, _ in numeracion:  # una plantilla por cluster (la del primero: aquí solo cuentan los nombres)
            r = por_clave.get(k)
            if r and r["resn"] in su.CLUSTERS and r["resn"] not in [x for x, _ in plantillas]:
                plantilla_cluster(r, os.path.join(trabajo, f"{r['resn']}_template.mol2"))
                plantillas.append((r["resn"], f"{r['resn']}_template.mol2"))

        def rel(f):
            return os.path.relpath(os.path.join(carpeta, f), trabajo)

        rc, log = tleap(trabajo, leap_in(c, numeracion, rel, metal={"plantillas": plantillas},
                                         guardar_soluto="solute.pdb"), "leap_solute.in")
        if not os.path.exists(os.path.join(trabajo, "solute.pdb")):
            raise SystemExit("ERROR: tleap (the solute with its H for MCPB.py):\n  "
                             + "\n  ".join(log.splitlines()[-20:]))
        otros = {st["clave"] for st in su.sitios_metal(lista)}
        # los ligandos con N, CA, C y O (la SAM), con otros nombres para MCPB.py (si no, los toma por aminoácidos)
        renombres = {resn: metales.renombres_mcpb(a["nombre"] for a in por_clave[cl[0]]["atomos"])
                     for resn, cl in metales.ligandos_sitio(lista, gr).items()}
        info = metales.pdb_mcpb(os.path.join(trabajo, "solute.pdb"), numeracion, gr, otros,
                                os.path.join(trabajo, "mcpb.pdb"), renombres)
        # mol2 de los metales (un residuo por elemento, con su carga: la misma para todos los Fe del sitio) y de lo
        # que no es aminoácido: los S2- de cada cluster y los ligandos (su mol2 y frcmod, de [parameters])
        iones, naa, frcmods, sha_ligandos = {}, [], [], {}
        for t in gr["sitios"]:
            q, _, por_metal = su.carga_metal(t, t["conf"]["carga"])
            el = "FE" if t["tipo"] == "cluster" else t["residuo"]["atomos"][0]["elemento"].upper()
            if el in iones and abs(iones[el] - por_metal) > 1e-6:
                raise SystemExit(f"ERROR: the site {nombre} has {el} with two charges ({iones[el]:g} and "
                                 f"{por_metal:g}): MCPB.py takes one per element. Make them separate sites or give "
                                 "them the same charge")
            iones[el] = por_metal
            if t["tipo"] == "cluster":
                s_ = [(a["nombre"], "S", -2.0, a["x"], a["y"], a["z"]) for a in t["residuo"]["atomos"]
                      if a["elemento"].upper() == "S"]
                resn_s = metales.nombre_cluster_s(t["resn"])
                metales.mol2_atomos(os.path.join(trabajo, f"{resn_s}.mol2"), resn_s, s_)
                if f"{resn_s}.mol2" not in naa:
                    naa.append(f"{resn_s}.mol2")
        for el, q in iones.items():
            metales.mol2_atomos(os.path.join(trabajo, f"{el}.mol2"), el, [(el, el, q, 0.0, 0.0, 0.0)])
        for resn in metales.ligandos_sitio(lista, gr):
            fich = c["parameters"].get(resn, "").split()
            mol2 = [f for f in fich if f.lower().endswith(".mol2")]
            if not mol2:
                raise SystemExit(f"ERROR: {resn} binds the metal site {nombre}, and MCPB.py needs it as mol2 (+ "
                                 f"frcmod): [parameters] {resn} = {' '.join(fich)}")
            shutil.copy2(os.path.join(carpeta, mol2[0]), os.path.join(trabajo, f"{resn}.mol2"))
            sha_ligandos[resn] = {"ruta": mol2[0], "sha256": sha256(os.path.join(carpeta, mol2[0]))}
            metales.renombrar_mol2(os.path.join(trabajo, f"{resn}.mol2"), renombres.get(resn))
            naa.append(f"{resn}.mol2")
            for f in fich:
                if f.lower().endswith(".frcmod"):
                    shutil.copy2(os.path.join(carpeta, f), os.path.join(trabajo, f"{resn}.frcmod"))
                    frcmods.append(f"{resn}.frcmod")
        metales.entrada_mcpb(os.path.join(trabajo, "mcpb.in"), nombre, "mcpb.pdb", info["metales"],
                             [f"{el}.mol2" for el in iones], naa, frcmods, g, gr["multiplicidad"])
        entradas = [f"{nombre}_small_opt.com", f"{nombre}_small_fc.com", f"{nombre}_large_mk.com"]
        relax = None
        for vez in ((1, 2) if gr.get("relax") else (1,)):
            rc = correr(metales.orden_mcpb(shutil.which("MCPB.py"), "-i", "mcpb.in", "-s", "1"), trabajo,
                        "mcpb_1.log")
            if rc != 0 or not all(os.path.isfile(os.path.join(trabajo, e)) for e in entradas):
                raise SystemExit("ERROR: MCPB.py -s 1 failed (work/mcpb_1.log):\n"
                                 + cola(os.path.join(trabajo, "mcpb_1.log"), 25))
            if vez == 1 and gr.get("relax"):  # el modelo grande con los residuos del metal relajados, y otra vez
                relax = relajar(trabajo, nombre, gr, info, lista, pl["receta"].get("aguas_relax") or [])
                os.rename(os.path.join(trabajo, "mcpb_1.log"), os.path.join(trabajo, "mcpb_1_before_relax.log"))
        with open(os.path.join(trabajo, "mcpb_1.log")) as f:
            salida = f.read()
        e_peq, e_gra = metales.electrones(salida)
        m = gr["multiplicidad"]
        for cual, e in (("small", e_peq), ("large", e_gra)):
            if e is not None and (e - (m - 1)) % 2:
                raise SystemExit(f"ERROR: the {cual} model has {e} electrons, which cannot have multiplicity {m}. "
                                 "Check the charge of the metals ([metals] charge=) and the protonation of what "
                                 "binds them")
        abierta = m > 1
        hidrogenos = g.get("mcpb_opt", "hydrogens") == "hydrogens"
        metales.editar_gaussian(os.path.join(trabajo, entradas[0]), congelar=hidrogenos, abierta=abierta)
        metales.editar_gaussian(os.path.join(trabajo, entradas[1]), frecuencias=hidrogenos, abierta=abierta)
        metales.editar_gaussian(os.path.join(trabajo, entradas[2]), abierta=abierta)
        n_peq = sum(1 for ln in open(os.path.join(trabajo, f"{nombre}_small.pdb")) if ln.startswith(("ATOM", "HETATM")))
        n_gra = sum(1 for ln in open(os.path.join(trabajo, f"{nombre}_large.pdb")) if ln.startswith(("ATOM", "HETATM")))
        elementos = {}
        with open(os.path.join(trabajo, "mcpb.pdb")) as f:
            for ln in f:
                if ln.startswith(("ATOM", "HETATM")):
                    elementos[int(ln[6:11])] = ln[76:78].strip()
        escribir_json(os.path.join(trabajo, metales.FICHERO_PREP),
                      {"sitio": nombre, "receta": pl["receta"], "multiplicidad": m, "electrones": [e_peq, e_gra],
                       "ligandos_sha": sha_ligandos,
                       "atomos": {str(k): v + [elementos.get(k, "")] for k, v in info["atomos"].items()},
                       "metales": info["metales"], "modelo_pequeno": n_peq, "modelo_grande": n_gra,
                       "relax": relax, "fecha": metales.ahora(), "job_id": os.environ.get("SLURM_JOB_ID")},
                      indent=1)
        print(f"{metales.texto_sitio(gr)}: small model {n_peq} atoms, large model {n_gra} atoms "
              f"({e_peq} and {e_gra} electrons), Gaussian inputs in {os.path.relpath(trabajo)}/ "
              f"({'H optimized, then frequencies' if hidrogenos else 'optimization and Opt=CalcAll'}, "
              f"{metales.METODO_QM}{', unrestricted' if abierta else ''})")
        return 0
    return _SIGUE


def _parametros_metal_qm(pm):
    """Los pasos small y large: el QM de los modelos pequeño y grande (Gaussian, ORCA o los dos)"""
    args, nombre, pl, t0, trabajo = pm.args, pm.nombre, pm.pl, pm.t0, pm.trabajo
    if not os.path.isfile(os.path.join(trabajo, metales.FICHERO_PREP)):
        raise SystemExit(f"ERROR: {os.path.relpath(trabajo)}/{metales.FICHERO_PREP} is missing: the prep step did "
                         "not run")
    if args.step in ("small", "large") and pl["receta"].get("qm") == "orca":  # puente_orca.py
        (orca_small if args.step == "small" else orca_large)(trabajo, nombre, t0)
        return 0
    if args.step in ("small", "large") and pl["receta"].get("qm") == "mixed":  # ORCA y Gaussian (programa_de)
        (mixto_small if args.step == "small" else orca_large)(trabajo, nombre, t0)
        return 0
    if args.step in ("small", "large"):
        if not shutil.which("g16"):
            raise SystemExit("ERROR: g16 is not in the PATH (the job loads the Gaussian of [gaussian] in the site "
                             "profile)")
        os.environ.setdefault("GAUSS_SCRDIR", os.environ.get("TMPDIR") or trabajo)
        if args.step == "small":
            gaussian(trabajo, f"{nombre}_small_opt.com", t0)
            try:  # las frecuencias, con todos los átomos libres (del .chk tomarían los congelados de la optimización)
                hecho = metales.frecuencias_sin_congelar(trabajo, nombre)
            except ValueError as e:
                raise SystemExit(f"ERROR: {e}")
            if hecho:
                print(f"  {nombre}_small_fc.com: the frequencies at the optimized geometry of {nombre}_small_opt.log, "
                      "with no atom frozen (from the .chk they would take the frozen atoms of the optimization and "
                      "leave them out of the Hessian)"
                      + (f". The previous frequencies, done that way: work/{os.path.basename(hecho[1])}" if hecho[1]
                         else ""), flush=True)
            gaussian(trabajo, f"{nombre}_small_fc.com", t0)
            rc = correr(["formchk", f"{nombre}_small_opt.chk", f"{nombre}_small_opt.fchk"], trabajo, "formchk.log")
            if rc != 0 or not os.path.isfile(os.path.join(trabajo, f"{nombre}_small_opt.fchk")):
                raise SystemExit("ERROR: formchk failed (work/formchk.log):\n"
                                 + cola(os.path.join(trabajo, "formchk.log")))
            comprobar_hessiana(trabajo, nombre)
        else:
            gaussian(trabajo, f"{nombre}_large_mk.com", t0)
        return 0
    return _SIGUE


def _parametros_metal_mcpb(pm):
    """El finish con MCPB.py (-s 2 Seminario, -s 3 RESP): tipos, cargas y enlaces del sitio"""
    nombre, pl, trabajo = pm.nombre, pm.pl, pm.trabajo
    # finish: Seminario (-s 2) y RESP (-s 3) de MCPB.py, y lo que usa el build. xstru según la receta (un work/ de
    # antes de xstru, con mcpb_opt = all, no la tenía)
    metales.poner_xstru(os.path.join(trabajo, "mcpb.in"), 1 if pl["receta"].get("equilibrio") == "structure" else 0)
    for paso_mcpb, debe in (("2", f"{nombre}_mcpbpy.frcmod"), ("3", "resp2.chg")):
        if not shutil.which("MCPB.py"):
            raise SystemExit("ERROR: MCPB.py not found: the metal sites need Amber (module amber of the queue in the "
                             "site profile)")
        # -s 3 llama a resp (el del PATH): el de resp_de_modulo
        entorno = resp_de_modulo(trabajo) if paso_mcpb == "3" else None
        rc = correr(metales.orden_mcpb(shutil.which("MCPB.py"), "-i", "mcpb.in", "-s", paso_mcpb), trabajo,
                    f"mcpb_{paso_mcpb}.log", entorno=entorno)
        if rc != 0 or not os.path.isfile(os.path.join(trabajo, debe)):
            raise SystemExit(f"ERROR: MCPB.py -s {paso_mcpb} failed (work/mcpb_{paso_mcpb}.log):\n"
                             + cola(os.path.join(trabajo, f"mcpb_{paso_mcpb}.log"), 25)
                             + ("work/resp1.out:\n" + cola(os.path.join(trabajo, "resp1.out"))
                                + "If resp crashed (Segmentation fault): resp_module in [software] of the site "
                                  "profile loads another one" if paso_mcpb == "3" else ""))
    with open(os.path.join(trabajo, metales.FICHERO_PREP)) as f:
        prep = json.load(f)
    tipos, enlaces = metales.leer_huella_estandar(os.path.join(trabajo, f"{nombre}_standard.fingerprint"))
    cargas = metales.leer_cargas(os.path.join(trabajo, f"{nombre}_large.fingerprint"), os.path.join(trabajo, "resp2.chg"))
    atomos, nuevos = [], {}
    for clave_mcpb, (serial, viejo, nuevo) in tipos.items():
        clave, nombre_at, el = prep["atomos"][str(serial)]
        atomos.append({"clave": clave, "nombre": nombre_at, "tipo": nuevo.strip(), "tipo_antes": viejo.strip(),
                       "carga": cargas[clave_mcpb], "elemento": el})
        if nuevo.strip() != viejo.strip():
            nuevos[nuevo.strip()] = metales.elemento_simbolo(el)
    total = sum(a["carga"] for a in atomos)
    if abs(total - round(total)) > 0.02:
        raise SystemExit(f"ERROR: the RESP charges of the site add up to {total:.4f}, not an integer (work/resp2.out)")
    resto = round(total) - total  # el redondeo de resp (6 decimales), repartido
    for a in atomos:
        a["carga"] = round(a["carga"] + resto / len(atomos), 6)
    a_max = max(atomos, key=lambda a: abs(a["carga"]))
    a_max["carga"] = round(a_max["carga"] + round(total) - sum(a["carga"] for a in atomos), 6)
    pares = []
    for s1, s2 in enlaces:
        (c1, n1, _), (c2, n2, _) = prep["atomos"][str(s1)], prep["atomos"][str(s2)]
        if [c2, n2, c1, n1] not in pares and [c1, n1, c2, n2] not in pares:
            pares.append([c1, n1, c2, n2])
    pm.atomos, pm.nuevos, pm.pares, pm.prep, pm.resto, pm.total = atomos, nuevos, pares, prep, resto, total


def _parametros_metal_frcmod(pm):
    """Las constantes a 0, los ángulos empíricos y site.frcmod"""
    atomos, destino, nombre, pl, trabajo = pm.atomos, pm.destino, pm.nombre, pm.pl, pm.trabajo
    ceros = metales.constantes_cero(os.path.join(trabajo, "mcpb_2.log"))  # las que MCPB.py dejó en 0
    # los ángulos con un metal de media de Seminario negativa (y con mcpb_angles = floor los que quedan por debajo),
    # con la constante empírica de MCPB.py: con 0 el cubo de un [4Fe-4S] se aplastaba (metales.angulos_empiricos)
    with open(os.path.join(trabajo, f"{nombre}_mcpbpy.frcmod")) as f:
        frcmod = f.read()
    elementos = {a["tipo"]: a["elemento"] for a in atomos}
    frcmod, empiricos = metales.angulos_empiricos(frcmod, ceros, elementos, pl["receta"].get("angulos", "negative"))
    hechos = {c["nombre"] for c in empiricos if c["por_que"] == "negative"}
    ceros = [c for c in ceros if not (c["tipo"] == "angle" and c["motivo"] == "negative"
                                      and ("-".join(c["nombre"].replace(" ", "").split("-")) in hechos
                                           or "-".join(reversed(c["nombre"].replace(" ", "").split("-"))) in hechos))]
    # Un enlace con el metal a 0 no lo sujeta: el par 1-2 no tiene término no enlazante (antes solo paraba con la
    # Hessiana a 0, y uno con la media de Seminario negativa llegaba a la topología)
    if any(x["tipo"] == "bond" for x in ceros):
        raise SystemExit("ERROR: " + metales.texto_ceros(ceros, explicar=True) + (
            f". The Hessian of work/{nombre}_small_opt.fchk is 0 for those atoms. makep system params -q <queue> "
            "--overwrite redoes the site" if any(x["motivo"] == "zero" for x in ceros if x["tipo"] == "bond") else ""))
    # después de comprobarlo: un finish rechazado no deja un site.frcmod en parameters/ (ronda 5 del cluster: el de un
    # enlace a 0 se quedaba ahí, y verify decía que había cambiado después del build)
    utils_top.escribir_atomico(os.path.join(destino, metales.FICHERO_FRCMOD), frcmod)
    # un r0 metal-dador lejos de lo típico: el modelo enlazado lo mantiene (auditoría del 05/11/2026: con
    # mcpb_opt = hydrogens, el de un Na+ tomado por un Mg2+ quedaría a 2,4-2,7 Å, fijando la asignación dudosa)
    raros = metales.r0_raros(frcmod, elementos, metales.residuos_tipos(atomos, pm.gr))
    for x in raros:
        print(f"WARNING: the bonded model keeps {x['metal']}-{x['dador']} ({x['enlace']}) at r0 {x['r0']:.2f} A, "
              f"{abs(x['r0'] - x['tipica']):.2f} A from the typical {x['tipica']:.2f} A: the structure is off there, "
              "or the ion is another one. Check it before running")
    pm.ceros, pm.empiricos, pm.r0_raros = ceros, empiricos, raros


def _parametros_metal_sitio(pm):
    """site.json y lo que se dice del sitio"""
    atomos, ceros, destino, empiricos, g, gr = pm.atomos, pm.ceros, pm.destino, pm.empiricos, pm.g, pm.gr
    nombre, nuevos, pares, pl, prep, resto, total = pm.nombre, pm.nuevos, pm.pares, pm.pl, pm.prep, pm.resto, pm.total
    trabajo, = pm.trabajo,
    sitio = {"sitio": nombre, "receta": pl["receta"], "atomos": atomos, "enlaces": pares, "tipos": nuevos,
             "frcmod": metales.FICHERO_FRCMOD, "carga": round(total), "multiplicidad": prep["multiplicidad"],
             "metodo": puente_orca.METODO if pl["receta"].get("qm") == "orca" else metales.METODO_QM,
             "qm": pl["receta"].get("qm", "gaussian"), "mcpb_opt": g.get("mcpb_opt", "hydrogens"),
             "modelo_pequeno": prep["modelo_pequeno"], "modelo_grande": prep["modelo_grande"],
             "ligandos_sha": prep.get("ligandos_sha", {}), "relax": prep.get("relax"), "constantes_cero": ceros,
             "angulos_empiricos": empiricos, "r0_raros": pm.r0_raros,
             "fecha": metales.ahora(), "job_id": os.environ.get("SLURM_JOB_ID"),
             "amberhome": os.environ.get("AMBERHOME"), "versiones": versiones("ambertools")}
    if version_qm(trabajo, sitio["qm"]):
        sitio["versiones"]["qm"] = version_qm(trabajo, sitio["qm"])
    if version_mcpb(trabajo):  # MCPB.py tiene la suya, aparte de la de AmberTools (methods.txt la dice)
        sitio["versiones"]["mcpb"] = version_mcpb(trabajo)
    # <S**2> de los modelos de capa abierta (sin comprobar antes: un SCF en otro estado no decía nada). Con qm =
    # mixed, también el de las frecuencias de Gaussian (su SCF empieza de cero, sin los orbitales de ORCA)
    salidas = {"small model": f"{nombre}_small_opt", "large model": f"{nombre}_large_mk"}
    if sitio["qm"] == "mixed":
        salidas["small model frequencies"] = f"{nombre}_small_fc"
    sitio["s2"] = {k: metales.s2(os.path.join(trabajo, v + (
        "_orca.out" if metales.programa_de(sitio["qm"], v + ".com") == "orca" else ".log"))) for k, v in salidas.items()}
    if metales.texto_s2(sitio["s2"], prep["multiplicidad"]):
        print("WARNING: " + metales.texto_s2(sitio["s2"], prep["multiplicidad"]))
    # las frecuencias imaginarias del modelo pequeño (de qué mínimo sale la Hessiana), en site.json
    fc = f"{nombre}_small_fc"
    sitio["imaginarias"] = metales.frecuencias_imaginarias(os.path.join(trabajo, fc + (
        "_orca.out" if metales.programa_de(sitio["qm"], fc + ".com") == "orca" else ".log")))
    if sitio["imaginarias"]:
        texto_im = metales.texto_imaginarias(sitio["imaginarias"], g.get("mcpb_opt", "hydrogens"))
        print(("WARNING: " if g.get("mcpb_opt", "hydrogens") == "all" else "Note: ") + texto_im)
    if g.get("mcpb_opt", "hydrogens") == "all":
        # con varios metales de capa abierta (un cluster) es un error antes (su.grupos_mcpb)
        print("Note: mcpb_opt = all: the force constants come from the Hessian of the optimized small model, the "
              "equilibrium values from the structure (xstru 1 in mcpb.in)")
    # de dónde salen los Lennard-Jones de los metales: el comentario de su línea NONB en el frcmod de MCPB.py ('IOD set
    # for Zn2+ ion for the OPC water model from Li et al. JCTC, 2020, 16, 4429'), para methods.txt
    sitio["lj_metales"] = lj_metales(os.path.join(destino, metales.FICHERO_FRCMOD), nuevos)
    escribir_json(os.path.join(destino, metales.FICHERO_SITIO), sitio, indent=1, ensure_ascii=False)
    print(f"{metales.texto_sitio(gr)}: {os.path.relpath(destino)}/{metales.FICHERO_SITIO} and {metales.FICHERO_FRCMOD} "
          f"({len(atomos)} atoms with RESP charges, {len(nuevos)} new atom types, {len(pares)} bonds to the metals"
          + (f", {resto:+.4f} spread to make the charge an integer" if abs(resto) >= 1e-4 else "") + ")")
    if empiricos:
        print("Note: " + metales.texto_empiricos(empiricos) + ". With 0 nothing held them in the MD (in the [4Fe-4S] "
              "of 3CB8 the Fe of the cube came together). See work/mcpb_2.log and "
              f"{os.path.relpath(destino)}/{metales.FICHERO_FRCMOD}")
    if ceros:
        print("WARNING: " + metales.texto_ceros(ceros, explicar=True))
    return 0


def parametros_metal(args):
    """
    makep system params --metal <sitio> --step prep / small / large / finish: los parámetros de un sitio de
    [metals] X = mcpb con MCPB.py en parameters/metal_<sitio>/ (metales.py: qué hace cada paso)
    """
    pm = SimpleNamespace(args=args)
    r = _parametros_metal_plan(pm)
    if r is not _SIGUE:
        return r
    r = _parametros_metal_prep(pm)
    if r is not _SIGUE:
        return r
    r = _parametros_metal_qm(pm)
    if r is not _SIGUE:
        return r
    _parametros_metal_mcpb(pm)
    _parametros_metal_frcmod(pm)
    return _parametros_metal_sitio(pm)


def lj_metales(frcmod, nuevos):
    """{tipo de un metal: el comentario de su línea NONB} del frcmod de un sitio (nuevos = {tipo: elemento})"""
    res, dentro = {}, False
    try:
        with open(frcmod, errors="replace") as f:
            for linea in f:
                if linea.startswith("NONB"):
                    dentro = True
                    continue
                partes = linea.split()
                if dentro and len(partes) > 3 and nuevos.get(partes[0], "").upper() not in ("", "C", "N", "O", "S", "H",
                                                                                          "P"):
                    res[partes[0]] = " ".join(partes[3:])
    except OSError:
        pass
    return res
