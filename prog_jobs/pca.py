# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later
"""
Programa para PCA de la proteina con GROMACS.
Usa la trayectoria generada por amber2gromacs (xtc).
"""
import os
import sys
import subprocess
import argparse
import shlex
import shutil
import struct

from analisis import AnalisisAP
from utils import run_cpptraj, guardar_meta, leer_meta, netcdf_num_frames, AYUDA_TRAMO
from utils import numeros_atomicos, _seccion_top, guardar_json, apuntar_tramo


def parse_args():
    parser = argparse.ArgumentParser(description="PCA with GROMACS (gmx covar/anaeig)")
    parser.add_argument("--group", type=str, default="Backbone",
                        help="GROMACS group for the PCA (default: Backbone)")
    parser.add_argument("--modes", type=int, default=2, help="Number of modes to export (default: 2)")
    parser.add_argument("--start", type=int, default=1, help="First frame (default: 1)")
    parser.add_argument("--stop", type=int, help="Last frame (default: last)")
    parser.add_argument("--stride", type=int, default=1, help="Stride (default: 1)")
    parser.add_argument("--range", "--tramo", dest="tramo", default=None, help=AYUDA_TRAMO + " (overrides --start/--stop)")
    parser.add_argument("--mask", type=str, help="(Ignored) Amber mask: use --group")
    parser.add_argument("--nframes", type=int, default=50,
                        help="Number of frames for -extr in anaeig (default: 50)")
    parser.add_argument("--temperatura", "--temperature", dest="temperatura", type=float, default=None,
                        help="Temperature of the run for the PC1/PC2 free energy surface (K, default: temp0 of the "
                             "mdin of the run, or 300 if there is none)")
    return parser.parse_args()


def leer_xvg_2d(ruta):
    """Columnas x, y de un .xvg de GROMACS (sin las líneas @ y #)"""
    xs, ys = [], []
    with open(ruta) as f:
        for linea in f:
            if linea.startswith(("@", "#")) or not linea.strip():
                continue
            p = linea.split()
            xs.append(float(p[0]))
            ys.append(float(p[1]))
    return xs, ys


def autovalores(ruta):
    """Los autovalores de gmx covar (pca_eigenval.xvg), [] si no hay fichero"""
    try:
        return leer_xvg_2d(ruta)[1]
    except (OSError, ValueError, IndexError):
        return []


def problema_covarianza(valores):
    """Texto si gmx covar no dio componentes principales (una ventana con un frame: traza 0, sin autovectores; antes
    el job acababa bien y sus metadatos decían los frames pedidos), o None"""
    if not valores:
        return "gmx covar wrote no eigenvalues"
    if sum(v for v in valores if v > 0) <= 1e-12:
        return "the covariance is zero (gmx covar read one frame or none: check the range and the stride)"
    return None


def find_gmx():
    for cmd in ["gmx", "gmx_mpi"]:
        if shutil.which(cmd):
            return cmd
    return None


def run_gmx(command, input_text, log_file, cwd=None):
    with open(log_file, "w") as log:
        result = subprocess.run(
            shlex.split(command),
            input=input_text,
            text=True,
            stdout=log,
            stderr=log,
            cwd=cwd,
        )
    return result.returncode


# Masa atómica media (IUPAC) por número atómico: la de cada átomo del atommass.dat de la PCA
MASA_ELEMENTO = {1: 1.008, 3: 6.94, 4: 9.0122, 5: 10.81, 6: 12.011, 7: 14.007, 8: 15.999, 9: 18.998, 11: 22.990,
                 12: 24.305, 13: 26.982, 14: 28.085, 15: 30.974, 16: 32.06, 17: 35.45, 19: 39.098, 20: 40.078,
                 21: 44.956, 22: 47.867, 23: 50.942, 24: 51.996, 25: 54.938, 26: 55.845, 27: 58.933, 28: 58.693,
                 29: 63.546, 30: 65.38, 31: 69.723, 32: 72.630, 33: 74.922, 34: 78.971, 35: 79.904, 37: 85.468,
                 38: 87.62, 39: 88.906, 40: 91.224, 42: 95.95, 44: 101.07, 45: 102.91, 46: 106.42, 47: 107.87,
                 48: 112.41, 49: 114.82, 50: 118.71, 51: 121.76, 53: 126.90, 55: 132.91, 56: 137.33, 57: 138.91,
                 58: 140.12, 63: 151.96, 64: 157.25, 65: 158.93, 70: 173.05, 74: 183.84, 76: 190.23, 77: 192.22,
                 78: 195.08, 79: 196.97, 80: 200.59, 81: 204.38, 82: 207.2, 83: 208.98}


def escribir_masas(ref_pdb, top_file, carpeta):
    """atommass.dat en la carpeta donde corre gmx (GROMACS lo busca ahí antes que en el suyo): la masa de cada
    nombre de residuo y átomo del PDB de referencia, por su número atómico en el top (o su masa del top si no se
    conoce). Sin él, gmx covar busca la masa por el nombre del átomo, con mayúsculas y minúsculas: MG (el Mg2+ de
    4DST, del smoke) no es Mg y paraba ("Can not find mass in database"), y FE o CU salían con la de F o C sin
    decir nada. -> número de entradas"""
    z = numeros_atomicos(top_file)
    masas = [float(m) for m in _seccion_top(top_file, "MASS", 16)]
    entradas, k = {}, 0
    with open(ref_pdb) as f:
        for linea in f:
            if not linea.startswith(("ATOM", "HETATM")):
                continue
            if k < len(masas):
                clave = (linea[17:21].strip(), linea[12:16].strip())
                entradas.setdefault(clave, MASA_ELEMENTO.get(z[k] if k < len(z) else 0, masas[k]))
            k += 1
    with open(os.path.join(carpeta, "atommass.dat"), "w") as f:
        f.write("; masses of this system for gmx (makep pca: from the atomic numbers of its Amber topology)\n")
        for (res, atomo), masa in sorted(entradas.items()):
            f.write(f"{res:<6s} {atomo:<6s} {masa:10.5f}\n")
    return len(entradas)


def create_reference_pdb(top_file, traj_file, out_pdb, work_dir):
    file_inp = os.path.join(work_dir, "pca_ref_cpptraj.in")
    file_out = os.path.join(work_dir, "pca_ref_cpptraj.out")
    with open(file_inp, "w") as f:
        f.write(f"parm {top_file}\n")
        f.write(f"trajin {traj_file} 1 1 1\n")
        f.write("autoimage\n")
        f.write(f"trajout {out_pdb} pdb\n")
        f.write("run\n")
        f.write("quit\n")
    run_cpptraj(file_inp, file_out)
    if os.path.exists(file_inp):
        os.remove(file_inp)
    if os.path.exists(file_out):
        os.remove(file_out)


def tiempo_inicial_xtc(ruta):
    """Tiempo (ps) del primer frame de un .xtc (la cabecera XDR: 1995, átomos, paso, tiempo), o None"""
    try:
        with open(ruta, "rb") as f:
            magia, _, _, tiempo = struct.unpack(">iiif", f.read(16))
    except (OSError, struct.error):
        return None
    return float(tiempo) if magia == 1995 else None


def main():
    args = parse_args()
    ap = AnalisisAP()

    print (" -----------------------")
    print ("|      PCA ANALYSIS     |")
    print (" -----------------------")

    gmx = find_gmx()
    if not gmx:
        print("- ERROR: gmx/gmx_mpi not found in the PATH")
        sys.exit(1)

    print("- Looking for the top file...")
    # El mismo top que usó amb2gro para el .xtc (el de la trayectoria completa)
    top_file = ap.busca_top_fulltraj()

    amber2gmx_dir_candidates = [
        os.path.join(ap.work_dir, "amber2gromacs"),
        os.path.join(ap.scratch_dir, "amber2gromacs"),
    ]
    amber2gmx_dir = next((d for d in amber2gmx_dir_candidates if os.path.isdir(d)), None)
    if not amber2gmx_dir:
        print("- ERROR: the amber2gromacs folder was not found. Run amb2gro first.")
        sys.exit(1)

    xtc_files = sorted(f for f in os.listdir(amber2gmx_dir) if f.endswith(".xtc"))  # (os.listdir: sin orden)
    if not xtc_files:
        print("- ERROR: no .xtc found in amber2gromacs")
        sys.exit(1)

    if len(xtc_files) > 1:
        print(f"- WARNING: there are several .xtc, using {xtc_files[0]}")

    traj_xtc = os.path.abspath(os.path.join(amber2gmx_dir, xtc_files[0]))

    pca_dir = os.path.abspath(os.path.join(ap.scratch_dir, "pca_results"))
    modes_dir = os.path.join(pca_dir, "modes")
    os.makedirs(pca_dir, exist_ok=True)
    os.makedirs(modes_dir, exist_ok=True)

    ref_pdb = os.path.join(pca_dir, "pca_ref.pdb")
    eigenval = os.path.join(pca_dir, "pca_eigenval.xvg")
    eigenvec = os.path.join(pca_dir, "pca_eigenvec.trr")

    print("- Generating the reference structure (PDB)...")
    create_reference_pdb(top_file, traj_xtc, ref_pdb, pca_dir)
    escribir_masas(ref_pdb, top_file, pca_dir)  # gmx corre en pca_dir: lee este atommass.dat

    print("- Reading the time parameters...")
    tiempo_por_frame = ap.obtener_tiempo_por_frame()
    origen = leer_meta(amber2gmx_dir) or {}
    if args.tramo:
        # frames del .xtc = los de la *mdfull.nc de la que salió (metadatos de amb2gro)
        n_frames = origen.get("frames_trayectoria") or netcdf_num_frames(ap.busca_fulltraj()) or 0
        _, args.start, args.stop, _ = ap.tramo_completa(None, args.tramo, n_total=n_frames, ns_frame=tiempo_por_frame)
        print(f"- Range {args.tramo}: frames {args.start}-{args.stop}")
    apuntar_tramo(args.start, args.stop, tiempo_por_frame, origen.get("frames_trayectoria"))  # (o --start y --stop)
    # -b/-e de gmx son tiempos del .xtc, y cpptraj le pone el de Amber (la producción sigue el reloj de la
    # equilibración: el primer frame no está en 0). Antes se contaba desde 0 y la ventana quedaba desplazada. Medio
    # frame de margen a cada lado para no perder el primero o el último por el redondeo
    frame_ps = tiempo_por_frame * 1000.0
    t0 = tiempo_inicial_xtc(traj_xtc)
    if t0 is None:
        print("- Warning: could not read the time of the first frame of the .xtc: the range counts from 0 ps")
        t0 = 0.0
    start_time_ps = t0 + (args.start - 1.5) * frame_ps if args.start > 1 else None
    stop_time_ps = t0 + (args.stop - 0.5) * frame_ps if args.stop else None
    dt_ps = max(0.0, args.stride * frame_ps)

    # Mismo tramo para covar, los extremos de cada modo y la proyección (-2d)
    rango = ""
    if start_time_ps is not None:
        rango += f" -b {start_time_ps:.3f}"
    if stop_time_ps is not None:
        rango += f" -e {stop_time_ps:.3f}"
    if dt_ps > 0:
        rango += f" -dt {dt_ps}"
    covar_cmd = (
        f"{gmx} covar -f {traj_xtc} -s {ref_pdb} -o {eigenval} "
        f"-v {eigenvec} -tu ps -nopbc" + rango
    )

    ultimo = args.stop or origen.get("frames_trayectoria")
    pedidos = len(range(args.start, ultimo + 1, max(1, args.stride))) if ultimo else None
    if pedidos is not None and pedidos < 2:
        print(f"- ERROR: the range has {pedidos} frame{'s' if pedidos != 1 else ''} with stride {args.stride}: a PCA "
              "needs at least 2")
        sys.exit(1)
    print("- Running gmx covar...")
    covar_log = os.path.join(pca_dir, "gmx_covar.log")
    if run_gmx(covar_cmd, f"{args.group}\n{args.group}\n", covar_log, cwd=pca_dir) != 0:
        print("- ERROR: gmx covar failed. Check gmx_covar.log")
        sys.exit(1)
    problema = problema_covarianza(autovalores(eigenval))
    if problema:
        print(f"- ERROR: {problema}. Check gmx_covar.log")
        sys.exit(1)

    print("- Running gmx anaeig for each mode...")
    extracted_count = 0
    for mode in range(1, args.modes + 1):
        mode_extreme = os.path.join(modes_dir, f"mode{mode:02d}_extreme.pdb")
        mode_log = os.path.join(modes_dir, f"mode{mode:02d}_anaeig.log")

        anaeig_cmd = (
            f"{gmx} anaeig -f {traj_xtc} -s {ref_pdb} -v {eigenvec} "
            f"-first {mode} -last {mode} -extr {mode_extreme} -nframes {args.nframes}" + rango
        )
        if run_gmx(anaeig_cmd, f"{args.group}\n{args.group}\n", mode_log, cwd=pca_dir) != 0:
            print(f"  WARNING: gmx anaeig failed for mode {mode}")
            continue

        if os.path.exists(mode_extreme):
            extracted_count += 1

    # Proyección de cada frame en PC1 y PC2, y su superficie de energía libre (-kT ln P)
    proj = os.path.join(pca_dir, "pca_proj_pc1_pc2.xvg")
    proj_cmd = (f"{gmx} anaeig -f {traj_xtc} -s {ref_pdb} -v {eigenvec} -first 1 -last 2 -2d {proj} -tu ps"
                + rango)
    if run_gmx(proj_cmd, f"{args.group}\n{args.group}\n", os.path.join(pca_dir, "gmx_anaeig_2d.log"), cwd=pca_dir) != 0:
        print("  WARNING: gmx anaeig -2d failed: no free energy surface")
    else:
        try:
            pc1, pc2 = leer_xvg_2d(proj)
            if pedidos and len(pc1) != pedidos:
                # gmx salta hasta -b con -dt contando desde t = 0, no desde el primer frame: un .xtc con su t0 no
                # múltiplo del tiempo por frame (CHARMM-GUI) o un --stride > 1 daban otros frames (o ninguno) y los
                # metadatos decían los pedidos
                print(f"- ERROR: gmx read {len(pc1)} frames and the range has {pedidos}: the PCA is not of the frames "
                      "of the range. Use --range all, or a stride of 1")
                sys.exit(1)
            import estilo
            import fel
            estilo.aplicar()  # fel es una biblioteca: el estilo lo pone el job, como measures
            temperatura = ap.obtener_temperatura(args.temperatura)
            info = fel.dibujar(pc1, pc2, "PC1 (nm)", "PC2 (nm)", os.path.join(pca_dir, "fel_pc1_pc2"),
                               rotulo="Free energy", temperatura=temperatura)
            if info:
                guardar_json(os.path.join(pca_dir, "fel_pc1_pc2.json"), info, indent=1)
                print(f"- PC1/PC2 free energy surface ({info['frames']} frames): minimum at "
                      f"PC1 = {info['min_x']:.2f} nm, PC2 = {info['min_y']:.2f} nm"
                      + (f"  (warning: {info['aviso']})" if info.get("aviso") else ""))
            else:
                print(f"- PC1/PC2 free energy surface not made: {len(pc1)} frames (it needs at least "
                      f"{fel.MIN_FRAMES})")
        except Exception as e:  # sin matplotlib, .xvg raro o sin sitio para su .json: la PCA sigue valiendo
            print(f"  WARNING: could not make the free energy surface: {e}")

    # La trayectoria de verdad es la *mdfull.nc de la que salió el .xtc (metadatos de amb2gro)
    guardar_meta(pca_dir, "pca", origen.get("trayectoria") or traj_xtc, args.start, args.stop, args.stride,
                 tiempo_por_frame, {"modos": args.modes, "xtc": xtc_files[0], "tramo": args.tramo, "t0_xtc": t0,
                                    "grupo": args.group},
                 frames_trayectoria=origen.get("frames_trayectoria"), completa=origen.get("fecha_completa"))
    # una figura nueva sin su .json (no se pudo escribir): el report le pondría el mínimo y los frames de la de antes
    datos_fel = os.path.join(ap.work_dir, "pca_results", "fel_pc1_pc2.json")
    if (os.path.exists(os.path.join(pca_dir, "fel_pc1_pc2.png")) and os.path.exists(datos_fel)
            and not os.path.exists(os.path.join(pca_dir, "fel_pc1_pc2.json"))):
        ap.borra_al_final([datos_fel], "- pca_results/fel_pc1_pc2.json of an earlier run removed: it was not of this "
                          "figure")

    print("- PCA finished")
    print(f"  Results in: {pca_dir}")
    print(f"  Mode PDBs in: {modes_dir}")
    print(f"  PDBs extracted: {extracted_count}")
    ap.log_elapsed()


if __name__ == "__main__":
    main()
