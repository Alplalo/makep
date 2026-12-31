# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
MM-GBSA de cada ligando con MMPBSA.py (AmberTools).

Ligando = cada residuo que no es proteína, solvente, iones ni membrana (lo mismo que usan
sasa/cluster). Para cada uno: ΔG de unión frente al resto del sistema (receptor =
proteína + los demás ligandos/cofactores), con descomposición por residuo.

Pasos:
  1. ante-MMPBSA.py: tops de complejo / receptor / ligando sin solvente, con radios GB
  2. MMPBSA.py(.MPI): GB sobre N frames de la parte final de la trayectoria completa
  3. mmgbsa_results/<LIG><n>/summary.json: lo que lee makep report / compare (ΔG, componentes,
     ΔG por frame y residuos que más contribuyen)
"""

import argparse
import json
import os
import re
import shutil
import subprocess
import sys

# Radios GB que corresponden a cada modelo (Onufriev: igb 5 con mbondi2, GBn2 con mbondi3)
RADIOS = {5: "mbondi2", 8: "mbondi3", 2: "mbondi2", 1: "mbondi"}


_RE_NUM = re.compile(r"-?\d+\.\d+")


# ------------------------------------------------------------------ lectura de salidas

def leer_resultados(ruta):
    """
    {componente: (media, desviación)} de la sección de diferencias (complejo - receptor - ligando).
    Vale para el formato antiguo (Average, Std. Dev., SEM) y el nuevo de Amber >= 20
    (Average, SD(Prop.), SD, SEM(Prop.), SEM): la desviación es la SD "real" de los frames.
    """
    with open(ruta, errors="replace") as f:
        texto = f.read()
    partes = re.split(r"Differences \(Complex - Receptor - Ligand\):", texto)
    if len(partes) < 2:
        return {}
    resultados = {}
    for linea in partes[1].splitlines():
        if linea.startswith("---") and resultados:
            break  # fin de la tabla
        m = re.match(r"\s*(Δ?[A-Za-z][A-Za-z0-9 \-]*?)\s+(-?\d+\.\d+(?:\s+-?\d+\.\d+)*)\s*$", linea)
        if not m:
            continue
        nombre = m.group(1).strip().replace("Δ", "DELTA ")
        numeros = [float(x) for x in m.group(2).split()]
        desviacion = numeros[2] if len(numeros) >= 5 else numeros[1] if len(numeros) > 1 else 0.0
        resultados[nombre] = (numeros[0], desviacion)
    return resultados


def leer_frames(ruta):
    """ΔG total por frame (lista) de la sección DELTA del CSV de -eo"""
    try:
        with open(ruta, errors="replace") as f:
            lineas = f.read().splitlines()
    except OSError:
        return []
    valores = []
    dentro = False
    columna = None
    for linea in lineas:
        if linea.startswith("DELTA Energy Terms"):
            dentro = True
            continue
        if not dentro:
            continue
        campos = [c.strip() for c in linea.split(",")]
        if columna is None:
            # "DELTA TOTAL" (Amber 26) o "TOTAL" según la versión: la última columna
            if campos and campos[-1].endswith("TOTAL"):
                columna = len(campos) - 1
            continue
        if not linea.strip() or not campos[0].lstrip("-").isdigit():
            break
        try:
            valores.append(float(campos[columna]))
        except (ValueError, IndexError):
            break
    return valores


def leer_decomposicion(ruta):
    """
    [(residuo, total, desviación, ubicación R/L)] de la tabla "Total Energy Decomposition" de la
    sección DELTAS de FINAL_DECOMP_MMPBSA.dat (lo que aporta cada residuo al ΔG de unión)
    """
    try:
        with open(ruta, errors="replace") as f:
            texto = f.read()
    except OSError:
        return []
    if "DELTAS:" not in texto:
        return []
    deltas = texto.split("DELTAS:", 1)[1]
    bloque = deltas.split("Total Energy Decomposition:", 1)
    if len(bloque) < 2:
        return []
    residuos = []
    for linea in bloque[1].splitlines()[1:]:
        if not linea.strip():
            if residuos:
                break
            continue
        if "Decomposition:" in linea:
            break
        campos = linea.split(",") if linea.count(",") > linea.count("|") else linea.split("|")
        if len(campos) < 3:
            continue
        numeros = _RE_NUM.findall(campos[-1])
        if not numeros:
            continue
        # Formato con "|": "LYS  12 | R LYS  12 |  x +/- y | ... | TOTAL +/- sd"
        # Formato CSV (csv_format): "LYS  12,R LYS  12,avg,sd,sem,...": TOTAL son las 3 últimas columnas
        if linea.count(",") > linea.count("|"):
            try:
                total, sd = float(campos[-3]), float(campos[-2])
            except (ValueError, IndexError):
                continue
        else:
            total = float(numeros[0])
            sd = float(numeros[1]) if len(numeros) > 1 else 0.0
        ubicacion = campos[1].strip()[:1] if len(campos) > 1 else ""
        residuos.append((campos[0].strip(), total, sd, ubicacion))
    return residuos


# ------------------------------------------------------------------ preparación

def construir_input(igb, saltcon, inicio, fin, intervalo, strip_mask, decomp, mascara_lig):
    # receptor_mask/ligand_mask explícitas: si no, MMPBSA.py adivina el ligando comparando topologías y,
    # con dos residuos iguales (dos NAD, dos BNZ...), coge siempre el primero
    lineas = [
        "MM-GBSA generated by makep (prog_jobs/mmgbsa.py)",
        "&general",
        f"  startframe={inicio}, endframe={fin}, interval={intervalo},",
        "  verbose=1, keep_files=0,",
        f'  ligand_mask="{mascara_lig}", receptor_mask="!{mascara_lig}",',
    ]
    if strip_mask:
        lineas.append(f'  strip_mask="{strip_mask}",')
    lineas += ["/", "&gb", f"  igb={igb}, saltcon={saltcon},", "/"]
    if decomp:
        # idecomp=1: por residuo, 1-4 sumados a la energía interna. Se imprimen todos los residuos
        # (print_res de MMPBSA.py solo acepta números; "within X" es de gmx_MMPBSA): el informe
        # enseña los que más contribuyen
        lineas += ["&decomp", "  idecomp=1, dec_verbose=0,", "/"]
    return "\n".join(lineas) + "\n"


def indice_en_complejo(indice, quitados):
    """Número del residuo en el complejo (tras quitar solvente/iones/membrana, que renumera)"""
    return indice - sum(1 for q in quitados if q < indice)


def residuo_en_top(etiqueta, conservados):
    """'VAL 104' de la descomposición (el número del complejo, sin lo quitado) -> 'VAL 105' con el del top
    (conservados: los residuos del top que quedan en el complejo, en orden), que es el que lee el report con
    numbering.txt. Antes el del complejo: con un agua antes de la proteína, la Val A:105 salía como A:104"""
    m = re.fullmatch(r"(\S+)(\s+)(\d+)", etiqueta.strip())
    if not m or not 1 <= int(m.group(3)) <= len(conservados):
        return etiqueta
    # en el mismo ancho que Amber ('VAL  12'), con un espacio al menos
    numero = str(conservados[int(m.group(3)) - 1])
    return m.group(1) + numero.rjust(max(len(m.group(2)) + len(m.group(3)), len(numero) + 1))


def residuos_resumen(decomp, conservados):
    """La descomposición (leer_decomposicion) para summary.json: cada residuo con su número del top (residuo_en_top)"""
    return [{"residuo": residuo_en_top(r, conservados), "total": round(t, 3), "sd": round(s, 3), "ubicacion": u}
            for r, t, s, u in decomp]


def ejecutar(cmd, log, cwd):
    """Ejecuta y añade la salida al log; devuelve el código de salida"""
    with open(log, "a") as f:
        f.write("$ " + " ".join(cmd) + "\n")
        f.flush()
        return subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT, cwd=cwd).returncode


def cola_log(log, n=25):
    try:
        with open(log, errors="replace") as f:
            return [l.rstrip() for l in f if l.strip()][-n:]
    except OSError:
        return []


# ------------------------------------------------------------------ main

def main():
    parser = argparse.ArgumentParser(description="MM-GBSA of each ligand (MMPBSA.py)")
    parser.add_argument("--percent", "--porcentaje", dest="porcentaje", type=float, default=50.0,
                        help="Final percentage of the trajectory to use (default: 50)")
    parser.add_argument("--range", "--tramo", dest="tramo", default=None,
                        help='Range: "50%%", "500-1100ns", "20000-40000" (frames)... (overrides --percent)')
    parser.add_argument("--frames", type=int, default=200,
                        help="Number of frames to compute, spread over that range (default: 200)")
    parser.add_argument("--igb", type=int, choices=sorted(RADIOS), default=5,
                        help="GB model (default: 5, OBC with mbondi2. 8 = GBn2 with mbondi3)")
    parser.add_argument("--saltcon", type=float, default=0.15, help="Salt concentration in M (default: 0.15)")
    parser.add_argument("--ligand", "--ligando", dest="ligando", default=None,
                        help="Only these ligands: residue names separated by commas (default: all)")
    parser.add_argument("--no-decomp", dest="decomp", action="store_false",
                        help="No per-residue decomposition (faster)")
    args = parser.parse_args()
    if not 0 < args.porcentaje <= 100 or args.frames < 1:
        print("- ERROR: --percent must be between 0 and 100 and --frames >= 1")
        sys.exit(1)

    from analisis import AnalisisAP, DEFAULT_STRIP_MASK
    from utils import PISTA_SIN_LIGANDOS
    from utils import (netcdf_num_frames, requested_cpus_from_env, ligandos_top, seleccionar_ligandos,
                       AGUAS, guardar_meta, error_media_bloques, con_membrana,
                       SOLVENTE_OTROS, tiene_1264, frames_repartidos, run_cpptraj, salida_job, apartar_fallidos,
                       RC_PARCIAL, leer_meta, ErrorEscritura)
    from mmgbsa_comun import mmpbsa_inconsistente, TEXTO_INCONSISTENTE, TEXTO_MEMBRANA_MMGBSA, lipidos_del_top

    ap = AnalisisAP()
    print(" -------------------------")
    print("|         MM-GBSA         |")
    print(" -------------------------\n")

    ante = shutil.which("ante-MMPBSA.py")
    mmpbsa = shutil.which("MMPBSA.py")
    if not ante or not mmpbsa:
        print("- ERROR: ante-MMPBSA.py / MMPBSA.py not found (module amber of the queue in the site profile)")
        sys.exit(1)

    top = ap.busca_top_fulltraj(DEFAULT_STRIP_MASK)  # top que corresponde a la trayectoria completa
    # la topología recortada de un sistema con el 12-6-4 no lo tiene (cpptraj no la recorta con él: utils.CCOEF_1264)
    if tiene_1264(ap.busca_top_original()):
        print(f"- WARNING: {ap.busca_top_original()} has the 12-6-4 term of the metals (LENNARD_JONES_CCOEF) and "
              f"{top} does not: this MM-GBSA uses the 12-6 model for them, not the one of the dynamics")
    traj = ap.busca_fulltraj()
    n_total = netcdf_num_frames(traj)
    if not n_total:
        print(f"- ERROR: could not read the number of frames of {traj}")
        sys.exit(1)

    etiquetas = ap.leer_top(top)
    _, _, _, dic_residuos, _ = ap.clasificar_residuos(etiquetas, top=top)
    solvente_iones = set(DEFAULT_STRIP_MASK.split(",")) | set(AGUAS) | set(SOLVENTE_OTROS)
    membrana = set(ap.MEMBRANE_RESIDUES) if con_membrana(etiquetas, ap.MEMBRANE_RESIDUES) else set()
    quitar = [i for i, r in dic_residuos.items() if r in solvente_iones or r in membrana]
    nombres_quitar = sorted({dic_residuos[i] for i in quitar})
    conservados = sorted(set(dic_residuos) - set(quitar))  # el complejo: los del top que quedan, en orden
    # los lípidos que se quitan: al resumen y a los metadatos, para que report, compare y methods.txt lo digan
    # (los del sistema, por su top original: con remove_membrane = yes fulltraj ya los quitó de la trayectoria completa
    # y de su top, y el ΔG es igual de sin membrana. Antes se apuntaba [] como si no la tuviera)
    membrana_quitada = sorted({dic_residuos[i] for i in quitar if dic_residuos[i] in membrana}
                              | set(lipidos_del_top(ap.busca_top_original(), ap.MEMBRANE_RESIDUES)))
    if membrana_quitada:
        print("- WARNING: membrane " + ("found and removed" if membrana else "already removed from the full trajectory")
              + f" ({', '.join(membrana_quitada)}): {TEXTO_MEMBRANA_MMGBSA}")
    # Mismo criterio que al enviar (utils.ligandos_top): el portal lanza un job por ligando con
    # --ligando FAD / --ligando NAD#2 (2ª aparición de NAD si hay varios iguales)
    todos = ligandos_top(etiquetas, ap.AMINO_ACIDS, ap.RES_TO_AVOID, membrana, solvente_iones, top)
    pares = seleccionar_ligandos(todos, args.ligando)
    print("- Ligands of the system: " + ", ".join(f"{n}{i}" for i, n in todos)
          + (f". In this job: {', '.join(f'{n}{i}' for i, n in pares)}" if args.ligando else ""))
    if not pares:
        print("- ERROR: there are no ligands (residues that are not protein, solvent, ions or membrane)"
              + (f" named {args.ligando}" if args.ligando else f". {PISTA_SIN_LIGANDOS}"))
        sys.exit(1)
    if len(pares) > 10:
        print(f"- Warning: {len(pares)} ligands. Computing the first 10 (use --ligand to choose)")
        pares = pares[:10]

    # Frames: los N repartidos en el tramo (por defecto, el porcentaje final)
    tpf = ap.obtener_tiempo_por_frame()
    tramo = args.tramo or f"{args.porcentaje}%"
    _, inicio, fin, _ = ap.tramo_completa(None, tramo, n_total=n_total, ns_frame=tpf)
    # los N repartidos por igual (frames_repartidos). Antes uno de cada ceil(ventana / N): 200 en 201 frames eran 101.
    # A salto fijo, MMPBSA.py los lee de la completa; si no, de un NetCDF con esos (cpptraj, más abajo)
    usados = frames_repartidos(inicio, fin, args.frames)
    pasos = {b - a for a, b in zip(usados, usados[1:])}
    intervalo = pasos.pop() if len(pasos) == 1 else (1 if len(usados) == 1 else None)
    n_usados = len(usados)
    print(f"- Trajectory: {traj} ({n_total} frames), top {top}")
    print(f"- Range {tramo}: frames {inicio} to {fin}, "
          + (f"from {usados[0]} every {intervalo}" if intervalo else "spread evenly") + f" ({n_usados} frames)")
    print(f"- GB: igb={args.igb}, radii {RADIOS[args.igb]}, salt {args.saltcon} M"
          + (", with per-residue decomposition" if args.decomp else ""))

    cpus = requested_cpus_from_env()
    mpi = shutil.which("MMPBSA.py.MPI") and shutil.which("mpirun") and cpus > 1
    comando_mmpbsa = (["mpirun", "-np", str(min(cpus, n_usados)), "MMPBSA.py.MPI"] if mpi else [mmpbsa])
    print(f"- {'MMPBSA.py.MPI with ' + str(min(cpus, n_usados)) + ' processes' if mpi else 'MMPBSA.py (serial)'}")

    base = os.path.join(ap.scratch_dir, "mmgbsa_results")
    os.makedirs(base, exist_ok=True)
    if intervalo:  # MMPBSA.py: startframe, endframe e interval de la completa
        traj_mm, en_traj = os.path.abspath(traj), (usados[0], usados[-1], intervalo)
    else:  # los frames elegidos, en un NetCDF (de 1 a n): MMPBSA.py solo sabe de saltos fijos
        traj_mm, en_traj = os.path.join(ap.scratch_dir, "mmgbsa_frames.nc"), (1, n_usados, 1)
        entrada = os.path.join(ap.scratch_dir, "mmgbsa_frames.in")
        with open(entrada, "w") as f:
            f.write(f"parm {os.path.abspath(top)}\n" + "".join(f"trajin {os.path.abspath(traj)} {k} {k}\n"
                                                                for k in usados)
                    + f"trajout {traj_mm} netcdf\nrun\nquit\n")
        run_cpptraj(entrada, os.path.join(ap.scratch_dir, "mmgbsa_frames.out"))
        if netcdf_num_frames(traj_mm) != n_usados:
            print(f"- ERROR: cpptraj wrote {netcdf_num_frames(traj_mm)} of the {n_usados} frames to {traj_mm}")
            sys.exit(1)
    strip = ":" + ",".join(nombres_quitar) if nombres_quitar else ""
    comun = {"trayectoria": traj, "top": top, "frames_totales": n_total, "inicio": inicio, "fin": fin,
             "intervalo": intervalo, "frames_usados": usados, "ns_por_frame": tpf, "igb": args.igb,
             "radios": RADIOS[args.igb],
             "saltcon": args.saltcon, "decomp": args.decomp, "membrana_quitada": membrana_quitada}
    fallos = hechos = 0

    for indice, nombre in pares:
        etiqueta = f"{nombre}{indice}"
        carpeta = os.path.join(base, etiqueta)
        os.makedirs(carpeta, exist_ok=True)
        log = os.path.join(carpeta, "mmgbsa.log")
        print(f"\n- Ligand {etiqueta}")
        mascara_lig = f":{indice_en_complejo(indice, quitar)}"
        for f in ("complex.prmtop", "receptor.prmtop", "ligand.prmtop"):
            if os.path.exists(os.path.join(carpeta, f)):
                os.remove(os.path.join(carpeta, f))
        cmd = [ante, "-p", os.path.abspath(top), "-c", "complex.prmtop", "-r", "receptor.prmtop",
               "-l", "ligand.prmtop", "-n", mascara_lig, f"--radii={RADIOS[args.igb]}"]
        cmd += ["-s", strip] if strip else ["-s", "!:*"]  # "!:*" = no quitar nada
        if ejecutar(cmd, log, carpeta) != 0 or not os.path.exists(os.path.join(carpeta, "ligand.prmtop")):
            print("  - ERROR in ante-MMPBSA.py:\n    " + "\n    ".join(cola_log(log)))
            fallos += 1
            continue

        with open(os.path.join(carpeta, "mmgbsa.in"), "w") as f:
            f.write(construir_input(args.igb, args.saltcon, *en_traj, strip, args.decomp, mascara_lig))
        cmd = comando_mmpbsa + ["-O", "-i", "mmgbsa.in", "-o", "FINAL_RESULTS_MMPBSA.dat",
                                "-eo", "frames.csv", "-cp", "complex.prmtop", "-rp", "receptor.prmtop",
                                "-lp", "ligand.prmtop", "-y", traj_mm]
        if strip:
            cmd += ["-sp", os.path.abspath(top)]
        if args.decomp:
            cmd += ["-do", "FINAL_DECOMP_MMPBSA.dat"]
        rc = ejecutar(cmd, log, carpeta)
        if rc != 0 and mpi:
            # MMPBSA.py.MPI necesita mpi4py; si no arranca, se repite en serie en vez de perder el job
            print("  - MMPBSA.py.MPI failed. Running it again in serial")
            rc = ejecutar([mmpbsa] + cmd[len(comando_mmpbsa):], log, carpeta)
        if rc != 0 or not os.path.exists(os.path.join(carpeta, "FINAL_RESULTS_MMPBSA.dat")):
            print("  - ERROR in MMPBSA.py:\n    " + "\n    ".join(cola_log(log)))
            fallos += 1
            continue
        # el ΔG de unas topologías que no cuadran no se guarda (mmgbsa_comun.AVISO_MMPBSA): report y compare lo enseñaban
        if mmpbsa_inconsistente(os.path.join(carpeta, "FINAL_RESULTS_MMPBSA.dat")):
            print(f"  - ERROR: {TEXTO_INCONSISTENTE} Its ΔG is not saved (see {etiqueta}/FINAL_RESULTS_MMPBSA.dat in "
                  "the mmgbsa_results.failed folder of this job)")
            fallos += 1
            continue

        resultados = leer_resultados(os.path.join(carpeta, "FINAL_RESULTS_MMPBSA.dat"))
        por_frame = leer_frames(os.path.join(carpeta, "frames.csv"))
        decomp = leer_decomposicion(os.path.join(carpeta, "FINAL_DECOMP_MMPBSA.dat")) if args.decomp else []
        tiempos = [round(k * tpf, 6) for k in usados[:len(por_frame)]]  # frame i = i·dt
        total = resultados.get("DELTA TOTAL")
        err = error_media_bloques(por_frame)
        if total:
            print(f"  - ΔG = {total[0]:.2f} ± {total[1]:.2f} kcal/mol (deviation between frames)"
                  + (f", error of the mean {err['sem']:.2f} (blocks, {err['n_ef']:.0f} independent frames"
                     + (", no plateau: lower bound" if err["meseta"] is False else "") + ")" if err else ""))
        # Un resumen por ligando (en su carpeta): los jobs de cada ligando no se pisan
        resumen = dict(comun, ligandos=[{
            "ligando": etiqueta, "nombre": nombre, "mascara_complejo": mascara_lig,
            "componentes": {k: list(v) for k, v in resultados.items()},
            "tiempo_ns": tiempos, "dg_frames": [round(v, 3) for v in por_frame],
            "error_media": {k: (round(v, 3) if isinstance(v, float) else v) for k, v in err.items()} if err else None,
            "residuos": residuos_resumen(decomp, conservados),
        }])
        with open(os.path.join(carpeta, "summary.json"), "w") as f:
            json.dump(resumen, f, indent=1)
        try:
            guardar_meta(carpeta, "mmgbsa", traj, inicio, fin, intervalo or 1, tpf,
                         {"ligando": etiqueta, "igb": args.igb, "saltcon": args.saltcon, "tramo": tramo,
                          "membrana_quitada": membrana_quitada}, frames=None if intervalo else usados)
        except ErrorEscritura as error:  # sin sus metadatos el resultado de este ligando no vale (los demás, sí)
            print(f"  - ERROR: {error}")
            fallos += 1
            continue
        hechos += 1

    print(f"\n- Results in mmgbsa_results/ ({hechos} ligands" + (f", {fallos} with errors" if fallos else "") + ")")
    # los ligandos con todo lo suyo: el summary.json y los metadatos (el que no los tiene ya está entre los fallos)
    enteros = [x for x in os.listdir(base) if os.path.exists(os.path.join(base, x, "summary.json"))
               and leer_meta(os.path.join(base, x)) is not None]
    rc = salida_job(len(enteros), fallos)
    if rc == RC_PARCIAL:  # lo de los demás, aparte: no va encima de lo suyo de antes
        apartar_fallidos(base, [x for x in sorted(os.listdir(base)) if x not in enteros])
    if rc:
        sys.exit(rc)  # que el job salga FAILED en makep status aunque otro ligando haya ido bien


if __name__ == "__main__":
    main()
