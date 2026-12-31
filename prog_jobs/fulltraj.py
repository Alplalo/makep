# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

import datetime
import json
import stat
import os
import shutil
import sys
import subprocess
import argparse
import multiprocessing
from analisis import AnalisisAP, PRIORIDADES_REF, DEFAULT_STRIP_MASK
from utils import (CPPTRAJ, huella_makep, huella_trozo, trozo_cambiado, huellas_referencia, referencia_cambiada,
                   build_strip_mask, requested_cpus_from_env, protein_ca_mask, resolve_super_ref, cpptraj_log_tail,
                   referencia_por_defecto,
                   netcdf_num_frames, netcdf_num_atoms, top_num_atoms, params_envio, params_de, leer_meta,
                   mascara_residuos,
                   strip_de_moleculas_enteras, entrada_cpptraj_1264, netcdf_anadir, huecos_trozos, texto_huecos,
                   ns_por_frame, frames_leibles, escribir_atomico)

"""
Programa para concatenar los archivos de salida de MD

Incremental: si ya hay una <x>_mdfull.nc hecha con la misma referencia, strip mask y super_ref, y su
<x>_mdfull.json dice que lleva los primeros trozos de la carpeta tal cual están (mismo nombre, frames y fecha),
solo se procesan los trozos nuevos (--completa: rehacerla entera). Si toda ella es lo que se reutiliza, los nuevos se
juntan en el scratch y se añaden a ella en su sitio (utils.netcdf_anadir, en escrituras grandes; en_su_sitio); si no
(un trozo cambiado o quitado, o frames de más), se escribe otra en el scratch con sus primeros frames y los nuevos, y
el envío la copia.
"""

ap = AnalisisAP()



############# FUNCIONES #############

# Lo que lleva la completa en el scratch hasta comprobar sus frames (el envío copia *mdfull.nc: esta no)
PARCIAL = ".part"


def parse_args():
    parser = argparse.ArgumentParser(description="Concatenate MD trajectory files with cpptraj")
    parser.add_argument("--strip-mask", type=str, default=DEFAULT_STRIP_MASK,
                        help="Base strip mask (without ':')")
    parser.add_argument("--remove-membrane", action="store_true",
                        help="Remove membrane residues if there are any")
    parser.add_argument("--reference", type=str, default=None,
                        help="rst file to use as the reference")
    parser.add_argument("--top-file", type=str, default=None,
                        help="top file to use")
    parser.add_argument("--super-ref", type=str, default=None,
                        help="External reference to align to (PDB, or rst/crd together with --super-top)")
    parser.add_argument("--super-top", type=str, default=None,
                        help="Topology of the external reference (not needed for a PDB)")
    parser.add_argument("--super-mask", type=str, default=None,
                        help="Atoms to superpose in the system (default: protein CA)")
    parser.add_argument("--super-ref-mask", type=str, default=None,
                        help="Atoms to superpose in the reference (default: same as --super-mask)")
    parser.add_argument("--full", "--completa", dest="completa", action="store_true",
                        help="Rebuild the whole full trajectory even if its frames could be reused")
    return parser.parse_args()




def split_in_ordered_chunks(items, n_chunks):
    """
    Divide una lista en n grupos equilibrados preservando el orden.
    """
    if n_chunks <= 0:
        return [items]

    base_size, extra = divmod(len(items), n_chunks)
    groups = []
    start = 0
    for group_id in range(n_chunks):
        size = base_size + (1 if group_id < extra else 0)
        if size == 0:
            continue
        end = start + size
        groups.append(items[start:end])
        start = end
    return groups


def cpptraj_group(ref, topology, prefix, strip_mask, protein_range, group, group_id, super_ref=None,
                  strip_primero=False):
    """
    Ejecuta cpptraj para un grupo de archivos .nc

    super_ref: None (alinear a `ref`, del propio sistema) o una tupla
    (rst, top, mask, ref_mask) con una referencia externa y su topologia.
    strip_primero: el strip antes del autoimage (si quita moléculas enteras, utils.strip_de_moleculas_enteras: la
    misma completa bit a bit, y el autoimage solo con el soluto: el job, unas 2 veces más deprisa con 10 trozos de
    38 424 átomos)
    """
    group_tmp_dir = os.path.join(ap.scratch_dir, f"group{group_id}")
    os.makedirs(group_tmp_dir, exist_ok=True)
    file_cpptraj_inp = os.path.join(group_tmp_dir, f"Ainptrj_group{group_id}.in")
    file_cpptraj_out = os.path.join(group_tmp_dir, f"Ainptrj_group{group_id}.out")
    output_nc = os.path.join(group_tmp_dir, f"{prefix}_group{group_id}.nc")

    with open(file_cpptraj_inp, "w") as file_cpptraj:
        file_cpptraj.write(f"parm {topology} \n")
        for archivo, n in group:  # con sus frames enteros, contados al empezar (frames_leibles)
            file_cpptraj.write(f"trajin {archivo}" + (f" 1 {n}" if n else "") + "\n")
        if super_ref:
            super_rst, super_top, super_mask, super_ref_mask = super_ref
            file_cpptraj.write(f"parm {super_top} [super]\n")
            file_cpptraj.write(f"reference {super_rst} parm [super]\n")
        else:
            file_cpptraj.write(f"reference {ref} \n")
        if strip_mask and strip_primero:
            file_cpptraj.write(f"strip :{strip_mask}\n")
        file_cpptraj.write("autoimage\n")
        if strip_mask and not strip_primero:
            file_cpptraj.write(f"strip :{strip_mask}\n")
        if super_ref:
            file_cpptraj.write(f"rms reference {super_mask} {super_ref_mask}\n")
        else:
            file_cpptraj.write(f"rms reference {protein_range}@CA \n")
        file_cpptraj.write(f"trajout {output_nc} netcdf\n")
        file_cpptraj.write("run\n")
        file_cpptraj.write("quit\n")

    # Sin check: el error se devuelve al proceso principal para imprimirlo allí
    # (lo que imprime un proceso hijo del Pool se puede perder)
    entrada_cpptraj_1264(file_cpptraj_inp)
    os.chmod(file_cpptraj_inp, stat.S_IRWXU)
    with open(file_cpptraj_out, "w") as log:
        result = subprocess.run([CPPTRAJ, "-i", file_cpptraj_inp], stdout=log, stderr=subprocess.STDOUT)
    if result.returncode != 0:
        return None, cpptraj_log_tail(file_cpptraj_out, 20)
    return output_nc, None


def select_reference(archivos_rst, provided_ref=None):
    """Selecciona un archivo rst de referencia usando prioridades o el proporcionado."""
    prefijos_prioritarios = PRIORIDADES_REF

    if provided_ref:
        if os.path.exists(provided_ref):
            return provided_ref
        else:
            print(f"Reference given not found: {provided_ref}")

    archivo, respaldo = referencia_por_defecto(archivos_rst, prefijos_prioritarios)  # la de status y los análisis
    if archivo:
        archivos_rst.remove(archivo)
        print(f"- Using {archivo} as the reference" + (" (fallback)" if respaldo else ""))
    return archivo


def select_top_and_nowat(archivos_top: list, provided_top: str | None = None, ref: str | None = None, strip_mask: str = ""):
    """Selecciona top principal y genera la topología stripeada (FTraj) para el combine."""
    if provided_top:
        if os.path.exists(provided_top):
            archivos_top = [provided_top]
        else:
            print(f"Top given not found: {provided_top}")

    if not archivos_top:
        return None, None

    # Top original (con agua): ignorar los stripeados (NoWat/FTraj/RMSDMask/dry)
    principal_top = archivos_top[0] if provided_top and archivos_top == [provided_top] else ap.busca_top_original()

    # Siempre regenerar el top stripeado con el strip_mask actual para garantizar
    # que coincide exactamente con los grupos procesados en paralelo.
    # Usamos el prefijo FTraj para distinguirlo de los NoWat generados por otros
    # scripts (sasa, rst2pdb) que pueden tener un strip mask diferente.
    if ref is None:
        raise RuntimeError("No reference available to generate the fulltraj topology")
    print("- Generating the stripped topology for the combine (FTraj)...")
    archivo_top_sin_agua = f"FTraj.{principal_top}"
    # el de una vez anterior (otra máscara) no vale: si ahora no se quita nada, cpptraj no lo escribe
    antes = os.stat(archivo_top_sin_agua).st_mtime_ns if os.path.exists(archivo_top_sin_agua) else None
    if not ap.cpptraj_NoWat(ref, principal_top, strip_mask, outprefix="FTraj"):
        print(f"- ERROR: could not generate {archivo_top_sin_agua} (see the cpptraj error above)")
        return None, None
    if not os.path.exists(archivo_top_sin_agua) or os.stat(archivo_top_sin_agua).st_mtime_ns == antes:
        # sin máscara ("no mask" del menú) o con una que no quita nada (un sistema sin agua): cpptraj no escribe el top,
        # y es el original (antes el job paraba)
        shutil.copyfile(principal_top, archivo_top_sin_agua)
        print("- Nothing to strip" + (f" ({strip_mask} is not in the system)" if strip_mask else "")
              + ": the topology for the combine is the original one")
    print(f"- Topology for the combine: {archivo_top_sin_agua}")

    return principal_top, archivo_top_sin_agua



def reutilizable(completa, archivos_nc, ref, strip_mask, super_ref, top_sin_agua):
    """
    (k, frames, motivo): los k primeros trozos de archivos_nc ya están en `completa` (sus primeros `frames`
    frames) y se pueden reutilizar; k = 0 -> hay que hacerla entera y `motivo` dice por qué.
    """
    if not os.path.exists(completa):
        return 0, 0, None
    meta = leer_meta(completa[:-len(".nc")] + ".json")
    if not meta or not isinstance(meta.get("trozos"), list):
        return 0, 0, f"{completa} has no .json with its chunks (made before makep or by another script)"
    distinto = [(nombre, antes, ahora) for nombre, antes, ahora in (
        ("the reference", meta.get("referencia"), ref),
        ("the strip mask", meta.get("strip_mask"), strip_mask),
        ("super_ref", meta.get("super_ref"), list(super_ref) if super_ref else None)) if antes != ahora]
    if "super_ref" not in meta and (params_de(meta) or {}).get("SUPER_REF"):
        distinto = distinto or [("super_ref", "?", None)]  # .json de antes de guardar super_ref
    if distinto:
        nombre, antes, ahora = distinto[0]
        return 0, 0, f"{nombre} changed ({antes} -> {ahora})"
    cambiada = referencia_cambiada(meta)  # el mismo nombre con otro contenido
    if cambiada:
        return 0, 0, f"{cambiada} has changed since {completa} was made (its frames are aligned to the one of before)"
    frames_completa = netcdf_num_frames(completa)
    trozos = [t for t in meta["trozos"] if isinstance(t, list) and len(t) == 2]
    suma = sum(t[1] or 0 for t in trozos)
    # Con más frames que los de su .json, sus primeros son los de los trozos del .json: un job que añadió en su sitio y
    # se cortó antes de escribir el .json (en_su_sitio). Con menos, está a medias
    if frames_completa is None or frames_completa < suma:
        return 0, 0, f"{completa} does not have the frames its .json says (incomplete?)"
    atomos, atomos_top = netcdf_num_atoms(completa), top_num_atoms(top_sin_agua)
    if atomos != atomos_top:
        return 0, 0, f"{completa} has {atomos} atoms and the top without water {atomos_top}"
    k = frames = 0
    for (nombre, n), actual in zip(trozos, archivos_nc):
        # el mismo nombre y los mismos frames con otro contenido (otra dinámica copiada encima): por su huella
        if nombre != actual or n != netcdf_num_frames(actual) or trozo_cambiado(meta, nombre, actual):
            break
        k, frames = k + 1, frames + n
    if k == 0:
        return 0, 0, f"the first chunk ({archivos_nc[0]}) is not the one it has ({trozos[0][0] if trozos else '-'})"
    motivo = None
    if k < len(trozos):
        motivo = (f"the chunks have changed from {trozos[k][0]} on: reusing "
                  + (f"the first {k}" if k > 1 else "the first one"))
    elif frames_completa > suma:
        motivo = (f"{completa} has {frames_completa - suma} frames after those of its .json (an addition that was "
                  f"cut off?): keeping its first {frames}")
    return k, frames, motivo


def en_su_sitio(hacer, reutilizados, frames_reutilizados, frames_completa):
    """Si los trozos nuevos se añaden a la completa en su sitio (cpptraj trajout append) en vez de escribir otra: cuando
    toda ella es lo que se reutiliza. Antes, con 40 trozos hechos y 2 nuevos, cpptraj volvía a leer los 40 para
    escribir otra completa y el envío la copiaba entera (1,53 GB por 73 MB nuevos); añadidos en su sitio, el
    fichero es el mismo byte a byte"""
    return hacer == "añadir" and reutilizados > 0 and frames_completa == frames_reutilizados


def cpptraj_juntar(top, entradas, salida, append=False):
    """Junta trayectorias (`entradas`: lo que va detrás de cada trajin) en `salida` con cpptraj, sin más acciones (ya
    alineadas y sin agua). append: al final de `salida`. True si cpptraj acaba bien (si no, imprime su log)"""
    nombre = os.path.join(ap.scratch_dir, "juntar.in")
    with open(nombre, "w") as f:
        f.write(f"parm {top}\n" + "".join(f"trajin {e}\n" for e in entradas)
                + f"trajout {salida} netcdf{' append' if append else ''}\nrun\nquit\n")
    entrada_cpptraj_1264(nombre)
    log = os.path.join(ap.scratch_dir, "juntar.out")
    with open(log, "w") as f:
        r = subprocess.run([CPPTRAJ, "-i", nombre], stdout=f, stderr=subprocess.STDOUT)
    if r.returncode:
        print("  Last lines of the cpptraj log:")
        for linea in cpptraj_log_tail(log, 20):
            print(f"    {linea}")
    return r.returncode == 0


def que_hacer(reutilizados, archivos_nc, motivo):
    """Con lo que da reutilizable: "nada" (la completa tiene los trozos de ahora y ninguno más), "recortar" (todos los
    de ahora y además alguno que ya no está, el último quitado: se rehace con sus primeros frames; antes decía "nothing
    to add" y seguía con los frames del trozo quitado) o "añadir" (trozos nuevos que pasar por cpptraj)"""
    if archivos_nc and reutilizados == len(archivos_nc):
        return "recortar" if motivo else "nada"
    return "añadir"


def ruta_hermana(completa, ext):
    """La ruta del .json o del .frames de la completa: su nombre sin la extensión y ext. Un .replace(".nc", ...)
    cambiaba también un ".nc" de la carpeta del scratch"""
    return os.path.splitext(completa)[0] + ext


############# PROGRAMA PRINCIPAL #############
print(" -------------------------------------")
print("|      CONCATENATE TRAJECTORIES       |")
print(" -------------------------------------")
print("")


def main():
    args = parse_args()
    base_strip_mask = args.strip_mask

    try:
        super_rst, super_top = resolve_super_ref(args.super_ref, args.super_top)
    except ValueError as e:
        print(f"- ERROR super_ref: {e}")
        return 1
    super_ref = None
    if super_rst:
        super_mask = args.super_mask or protein_ca_mask(ap.AMINO_ACIDS, ".")
        super_ref = (super_rst, super_top, super_mask, args.super_ref_mask or super_mask)
        print(f"- Aligning to the external reference (super_ref): {super_rst}")
        if super_top != super_rst:
            print(f"  Reference topology: {super_top}")
        print(f"  System mask: {super_ref[2]}")
        print(f"  Reference mask: {super_ref[3]}")

    rango = []

    # Buscar rst disponibles y seleccionar referencia
    archivos_rst = ap.busca_rst()
    ref = select_reference(archivos_rst, provided_ref=args.reference)
    if ref is None:
        print("No rst file found to use as the reference")
        return 1

    archivos_nc = ap.busca_x()
    # los frames enteros de cada trozo, una vez y al empezar: de uno cortado, cpptraj leía como ceros los que dice su
    # cabecera y no tiene; y uno que crece mientras (una producción fuera de makep) daba otros frames al final
    try:
        frames_lista, avisos_frames = frames_leibles(archivos_nc)
    except ValueError as e:
        print(f"ERROR: {e}")
        return 1
    for aviso in avisos_frames:
        print(f"- Warning: {aviso}")
    frames_trozo = dict(zip(archivos_nc, frames_lista))
    with open("nc_list.txt", "w") as lista_nc:
        for archivo in archivos_nc:
            lista_nc.write(f"{archivo}\n")
    huecos = huecos_trozos(archivos_nc)  # los que faltan en la numeración (los junta sin ellos: el tiempo se corre)
    if huecos:
        # lo que dura un trozo: los frames de la mayoría (el primero puede ser un _kM o uno corto), como status
        frames = [n for n in frames_lista if n]
        n_comun = max(set(frames), key=frames.count) if frames else None
        ns_frame = ns_por_frame(archivos_nc)[0] if n_comun else None
        print(f"- Warning: {texto_huecos(huecos, n_comun * ns_frame if ns_frame else None)}")

    ####### TOP #######
    archivos_top = ap.busca_top()

    # Construir strip mask final ANTES de generar el NoWat, usando el top original
    top_para_deteccion = args.top_file if args.top_file and os.path.exists(args.top_file) else ap.busca_top_original()
    strip_mask = build_strip_mask(ap, base_strip_mask, args.remove_membrane, top_para_deteccion)

    principal_top, archivo_top_sin_agua = select_top_and_nowat(archivos_top, provided_top=args.top_file, ref=ref, strip_mask=strip_mask)
    if principal_top is None or archivo_top_sin_agua is None:
        print("Could not find the original top or generate the stripped top")
        return 1

    prefijo = os.path.splitext(os.path.basename(principal_top))[0]  # (con ./x.top, split(".") daba "")

    # Leer los residuos de la proteína del top generado con la strip mask completa
    residue_labels = ap.leer_top(archivo_top_sin_agua)
    protein_residues, *_ = ap.clasificar_residuos(residue_labels, ranges=rango, top=archivo_top_sin_agua)
    protein_range = mascara_residuos(protein_residues)  # los residuos, no del primero al último

    ######## REUTILIZAR LA COMPLETA QUE YA HAY ########

    completa_previa = f"{prefijo}_mdfull.nc"
    reutilizados, frames_reutilizados, motivo = 0, 0, None
    if args.completa:
        print("- --full: rebuilding the whole full trajectory")
    else:
        reutilizados, frames_reutilizados, motivo = reutilizable(
            completa_previa, archivos_nc, ref, strip_mask, super_ref, archivo_top_sin_agua)
        if motivo:
            print(f"- {'Warning' if reutilizados else 'Rebuilding it whole'}: {motivo}")
    hacer = que_hacer(reutilizados, archivos_nc, motivo)
    añadir = en_su_sitio(hacer, reutilizados, frames_reutilizados,
                         netcdf_num_frames(completa_previa) if reutilizados else None)
    if hacer == "nada":
        print(f"- {completa_previa} already has the {len(archivos_nc)} chunks ({frames_reutilizados} frames): "
              "nothing to add (--full to rebuild it)")
        ap.log_elapsed()
        return 0
    if reutilizados:
        n_nuevos = len(archivos_nc) - reutilizados
        print(f"- Reusing the {frames_reutilizados} frames of {completa_previa} "
              f"({reutilizados} chunk{'s' * (reutilizados > 1)}) and adding {n_nuevos} "
              f"new chunk{'s' * (n_nuevos > 1)}" + (" to it, in place" if añadir else ""))
    if hacer == "recortar":
        print(f"- Keeping the first {frames_reutilizados} frames of {completa_previa} (its chunks that are still here)")
    nuevos = archivos_nc[reutilizados:]

    ######## SEPARAR POR GRUPOS ########

    # Limitar el número de procesadores al número de archivos disponibles
    num_cpus_requested = requested_cpus_from_env()  # Numero de procesadores solicitados
    num_groups = min(num_cpus_requested, len(nuevos))  # No usar más CPUs que archivos

    if nuevos and num_groups < num_cpus_requested:
        print(f"- Note: {num_cpus_requested} CPUs were requested but there are only {len(nuevos)} files.")
        print(f"  Using {num_groups} CPUs so that none is idle.")

    groups = split_in_ordered_chunks(nuevos, num_groups) if nuevos else []  # sin nuevos: solo recortar
    groups = [[(t, frames_trozo[t]) for t in g] for g in groups]


    ######## CPPTRAJ PARALELIZADO ########

    print(f"- Processing {len(groups)} groups of trajectory files")
    output_files = []

    # Usar multiprocessing.Pool para evitar límites del GIL y paralelizar subprocess
    # El top original (con agua) se usa para leer las .nc originales y aplicar strip
    topology_for_groups = principal_top
    strip_primero = bool(strip_mask) and strip_de_moleculas_enteras(topology_for_groups, strip_mask)
    args_for_pool = [(ref, topology_for_groups, prefijo, strip_mask, protein_range, group, gid, super_ref,
                      strip_primero) for gid, group in enumerate(groups)]
    results = []
    if groups:
        with multiprocessing.Pool(processes=len(groups)) as pool:
            try:
                results = pool.starmap(cpptraj_group, args_for_pool)
            except Exception as e:
                print(f"ERROR during the parallel cpptraj: {e}")
                results = []

    fallidos = 0
    for gid, (output_nc, error_tail) in enumerate(results):
        if output_nc:
            output_files.append(output_nc)
            continue
        fallidos += 1
        print(f"\nERROR: cpptraj failed in group {gid} with the files: {', '.join(t for t, _ in groups[gid])}")
        print("  Last lines of the cpptraj log:")
        for linea in error_tail:
            print(f"    {linea}")
    if fallidos:
        print(f"\nERROR: {fallidos} of {len(groups)} groups failed. The full trajectory is not generated")
        print("  (a .nc from a run that is still going or was cut off may be incomplete)")
        ap.log_elapsed()
        return 1


    # Concatenar los archivos de los grupos y generar el archivo final
    output_files = sorted(output_files, key=lambda x: int(x.split("_group")[1].split(".")[0]))
    # Otra vez sus frames justo antes de añadir: otro fulltraj de esta carpeta puede haber añadido mientras tanto (y se
    # añadirían dos veces los mismos trozos)
    if añadir and netcdf_num_frames(completa_previa) != frames_reutilizados:
        print(f"- Note: {completa_previa} has changed while the new chunks were processed (another fulltraj?): "
              "writing another one instead of adding to it")
        añadir = False
    print(f"- Using the stripped top {archivo_top_sin_agua} to combine the groups"
          + (f", added to {completa_previa}" if añadir else ""))
    combine_input = os.path.join(ap.scratch_dir, "combine.in")
    file_cpptraj_out = os.path.join(ap.scratch_dir, "combine.out")
    nuevos_nc = os.path.join(ap.scratch_dir, "frames_nuevos.nc")  # no *mdfull.nc: el envío no la copia
    with open(combine_input, "w") as file_cpptraj:
        file_cpptraj.write(f"parm {archivo_top_sin_agua} \n")
        if reutilizados and not añadir:  # ya alineados y sin agua: se copian tal cual (sin rms ni autoimage)
            file_cpptraj.write(f"trajin {completa_previa} 1 {frames_reutilizados}\n")
        for output_file in output_files:
            file_cpptraj.write(f"trajin {output_file}\n")
        if añadir:  # los nuevos, juntos en el scratch; después, al final de la completa de la carpeta
            final_output_nc = os.path.abspath(completa_previa)
            file_cpptraj.write(f"trajout {nuevos_nc} netcdf\n")
        else:  # con otro nombre hasta comprobar sus frames: el envío copia *mdfull.nc aunque el job falle, y una a
            # medias (el scratch lleno) pisaba la buena de la carpeta
            final_output_nc = os.path.join(ap.scratch_dir, f"{prefijo}_mdfull.nc{PARCIAL}")
            file_cpptraj.write(f"trajout {final_output_nc} netcdf\n")
        file_cpptraj.write("run\n")
        file_cpptraj.write("quit\n")

    if not output_files and not reutilizados:
        print("ERROR: there are no group files to combine (the parallel runs failed)")
        ap.log_elapsed()
        return 1

    entrada_cpptraj_1264(combine_input)
    os.chmod(combine_input, stat.S_IRWXU)
    combine_ok = True
    try:
        with open(file_cpptraj_out, "w") as cpptraj_log:
            subprocess.run([CPPTRAJ, "-i", combine_input], stdout=cpptraj_log, stderr=subprocess.STDOUT, check=True)
    except subprocess.CalledProcessError as e:
        print(f"ERROR combining the groups with cpptraj: {e}")
        if os.path.exists(file_cpptraj_out):
            with open(file_cpptraj_out) as f:
                lines = f.readlines()
            print("  Last lines of the cpptraj log:")
            for line in lines[-30:]:
                print(f"  {line.rstrip()}")
        combine_ok = False

    if not combine_ok:  # añadiendo, se juntaban en el scratch: la completa de la carpeta no se ha tocado
        print("ERROR: the final file was NOT generated. Check the cpptraj log above.")
        ap.log_elapsed()
        return 1

    if añadir:
        # Sus frames, otra vez: otro fulltraj de esta carpeta puede haber añadido mientras se juntaban los nuevos
        if netcdf_num_frames(completa_previa) != frames_reutilizados:
            print(f"- Note: {completa_previa} has changed while the new chunks were processed (another fulltraj?): "
                  "writing another one instead of adding to it")
            añadir = False
            final_output_nc = os.path.join(ap.scratch_dir, f"{prefijo}_mdfull.nc{PARCIAL}")
            combine_ok = cpptraj_juntar(archivo_top_sin_agua,
                                        [f"{completa_previa} 1 {frames_reutilizados}", nuevos_nc], final_output_nc)
        else:
            # sus registros, en escrituras grandes; con otra cabecera (otro cpptraj la escribió), cpptraj append
            total = netcdf_anadir(completa_previa, nuevos_nc)
            if total is None:
                print(f"- Note: {completa_previa} does not have the header of the new frames (written by another "
                      "cpptraj?): adding them with cpptraj append")
                combine_ok = cpptraj_juntar(archivo_top_sin_agua, [nuevos_nc], final_output_nc, append=True)
                if not combine_ok:
                    print(f"  {completa_previa} may have frames after those of its .json: the next fulltraj keeps "
                          "only its first ones")
            else:
                print(f"- {total - frames_reutilizados} new frames added to {completa_previa} "
                      f"({os.path.getsize(nuevos_nc) / 1e6:.0f} MB, in large writes)")
        if not combine_ok:
            print("ERROR: the new frames were NOT added to the full trajectory. Check the cpptraj log above.")
            ap.log_elapsed()
            return 1


    # Qué trozos lleva (makep status/report: si luego hay más, la completa se ha quedado corta)
    # (huellas de los trozos y super_ref: para saber la próxima vez si se puede reutilizar; ver reutilizable)
    params = params_envio()
    if params and isinstance(params.get("FULLTRAJ"), dict):
        params["FULLTRAJ"].pop("completa", None)  # --desactualizados no tiene que repetir --completa
        if not params["FULLTRAJ"]:
            del params["FULLTRAJ"]
    frames_final = netcdf_num_frames(final_output_nc)
    frames_nuevos = [frames_trozo[t] for t in nuevos]  # los de al empezar: el último pudo crecer mientras tanto
    esperados = frames_reutilizados + sum(n or 0 for n in frames_nuevos)
    if None in frames_nuevos:
        # trozos que no son NetCDF (un mdcrd de texto): sus frames no se leen de la cabecera y no se puede comprobar
        # (antes acababa siempre con error)
        print(f"- Note: {sum(1 for n in frames_nuevos if n is None)} pieces are not NetCDF (text trajectories?): "
              f"the frames of the full trajectory ({frames_final}) are not checked against them")
    elif frames_final != esperados:
        print(f"ERROR: the full trajectory has {frames_final} frames and it should have {esperados}"
              + (" (its .json is still the one of before: the next fulltraj keeps only its first frames)"
                 if añadir else ""))
        ap.log_elapsed()
        return 1
    if final_output_nc.endswith(PARCIAL):  # bien: ya con su nombre (la copia la lleva a la carpeta)
        os.replace(final_output_nc, final_output_nc[:-len(PARCIAL)])
        final_output_nc = final_output_nc[:-len(PARCIAL)]
    print(f"- Final concatenated file: {final_output_nc.split('/')[-1]}")
    # el .json y el .frames, al lado de la completa: en el scratch (los copia el envío) o, añadida en su sitio, en la
    # carpeta, de una vez
    def escribir(ruta, texto):
        if añadir:
            escribir_atomico(ruta, texto)
        else:
            with open(ruta, "w") as f:
                f.write(texto)
    escribir(ruta_hermana(final_output_nc, ".json"), json.dumps(
                  {"job": "fulltraj", "fecha": datetime.datetime.now().isoformat(timespec="seconds"),
                   "job_id": os.environ.get("SLURM_JOB_ID"),
                   "makep": huella_makep(),  # el código que la ensambló
                   "referencia": ref, "strip_mask": strip_mask,
                   "super_ref": list(super_ref) if super_ref else None,
                   "huellas": huellas_referencia(ref, super_ref),
                   "frames": frames_final,
                   "trozos": [[t, frames_trozo[t]] for t in archivos_nc],
                   "huellas_trozos": {t: huella_trozo(t) for t in archivos_nc},
                   "reutilizados": dict({"trozos": reutilizados, "frames": frames_reutilizados},
                                        **({"en_su_sitio": True} if añadir else {})) if reutilizados else None,
                   "params": params}, indent=1))

    # Los frames de la completa en <x>_mdfull.frames (de su cabecera NetCDF, como el .json: antes con otra pasada de
    # cpptraj sobre toda la trayectoria)
    frames_file = ruta_hermana(final_output_nc, ".frames")
    if frames_final:
        escribir(frames_file, str(frames_final))
        print(f"- Total frames saved in: {frames_file.split('/')[-1]}")

    ap.log_elapsed()
    return 0


if __name__ == "__main__":
    sys.exit(main())