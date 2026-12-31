# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

from multiprocessing import Pool
from functools import partial
import os
import sys
import argparse
from analisis import AnalisisAP, PRIORIDADES_REF, DEFAULT_STRIP_MASK
from utils import (build_strip_mask, requested_cpus_from_env, protein_ca_mask, resolve_super_ref,
                   referencia_por_defecto,
                   frames_de_trozos, lecturas_trozos, resolver_frames, strip_por_detras, residuos_top, AYUDA_FRAMES,
                   texto_ns, nombre_pdb_frames, reloj_trozos, reloj_uniforme, tiempo_frame, texto_reloj,
                   proteina_top, mascara_residuos, elegir_restarts, salida_job)


"""
Programa para convertir ficheros de formato rst a pdb usando cpptraj. Con --frames, frames de la dinámica (de los
trozos de la producción, con su agua) en vez de los restarts: uno por PDB o, con --multimodel, todos en uno. Con --rst,
solo esos restarts (alineados a la misma referencia que todos)
"""
ap = AnalisisAP()


def parse_args():
    parser = argparse.ArgumentParser(description="Convert rst to pdb with cpptraj")
    parser.add_argument("--strip-mask", type=str, default=DEFAULT_STRIP_MASK,
                        help="Base strip mask (without ':')")
    parser.add_argument("--remove-membrane", action="store_true",
                        help="Remove membrane residues if there are any")
    parser.add_argument("--super-ref", type=str, default=None,
                        help="External reference to align to (PDB, or rst/crd together with --super-top)")
    parser.add_argument("--super-top", type=str, default=None,
                        help="Topology of the external reference (not needed for a PDB)")
    parser.add_argument("--super-mask", type=str, default=None,
                        help="Atoms to superpose in the system (default: protein CA)")
    parser.add_argument("--super-ref-mask", type=str, default=None,
                        help="Atoms to superpose in the reference (default: same as --super-mask)")
    parser.add_argument("--pdb-frames", "--frames", dest="frames", type=str, default=None,
                        help=AYUDA_FRAMES + " (instead of the restarts)")
    parser.add_argument("--multimodel", action="store_true",
                        help="With --frames, all of them in one PDB with a MODEL per frame (default: a PDB per frame)")
    parser.add_argument("--restarts", "--rst", nargs="+", default=None,
                        help="Only these restarts of the folder, not all of them: file names or steps (x_md10.rst, "
                             "md10 eq6), separated by spaces or commas")
    parser.add_argument("--membrane-view", action="store_true",
                        help="With a membrane: nothing fitted, the protein in the centre of the box plane and the "
                             "bilayer flat at mid-height (to see the protein turn, tilt or anchor)")
    return parser.parse_args()



print(" ---------------------")
print("|       RST2PDB       |")
print(" ---------------------")
print("")

args = parse_args()
strip_mask = args.strip_mask

try:
    rst_super, top_super = resolve_super_ref(args.super_ref, args.super_top)
except ValueError as e:
    print(f"- ERROR super_ref: {e}")
    sys.exit(1)
super_ref = rst_super is not None
# los CA de la proteína (como fulltraj): con @CA, un Ca2+ (átomo CA del residuo CA) o un átomo CA de un ligando
# entraban en el ajuste, y los PDB no quedaban alineados como la trayectoria completa
mascara_ca = protein_ca_mask(ap.AMINO_ACIDS, ".")
super_mask = args.super_mask or mascara_ca
super_ref_mask = args.super_ref_mask or super_mask

# Archivos restart para sacar los pdbs
archivos_rst = ap.busca_rst()

# Archivo top
archivos_top = [ap.busca_top_original()]  # con agua; ignora NoWat/FTraj/RMSDMask/dry

strip_mask = build_strip_mask(ap, strip_mask, args.remove_membrane, archivos_top[0])
print(f"- Strip mask final: {strip_mask}")
# Los números de átomo y de residuo del PDB son los del top (los de las máscaras de Amber, @1234 y :45: el id de
# PyMOL, no su rank) si lo que se quita va detrás de lo que queda: el agua y los iones, al final del top
detras = strip_por_detras(residuos_top(archivos_top[0]), strip_mask)
if detras:
    print("- Atom and residue numbers of the PDB: those of the topology up to atom 99999 and residue 9999 (as in the "
          "masks, @1234 and :45: the id in PyMOL, not its rank)")
elif detras is False:
    print("- Note: the strip mask removes residues that are not at the end of the topology: the atom numbers of the "
          "PDB are not those of the topology. For masks (a QM region, measures), --strip-mask '' keeps them")
if args.multimodel and not args.frames:
    print("- ERROR: --multimodel goes with --frames")
    sys.exit(1)

# --rst: solo esos restarts (el resto de pdb/ se queda como estaba: la copia de vuelta no borra). La referencia sigue
# siendo la de todos, para que un PDB salga alineado igual que si se hubieran hecho todos
todos_rst = list(archivos_rst)
if args.restarts:
    if args.frames:
        print("- ERROR: --rst picks restarts of the folder and --frames frames of the run: one or the other")
        sys.exit(1)
    archivos_rst, sueltos = elegir_restarts(args.restarts, todos_rst)
    if sueltos:
        print(f"- ERROR --rst: no restart of the folder is {', '.join(sueltos)} (the restarts: {', '.join(todos_rst)})")
        sys.exit(1)
    print(f"- Only these restarts (--rst): {', '.join(archivos_rst)}")

# La vista de la membrana: sin ajustar nada (la caja tal cual, la bicapa plana), autoimage anclado a la proteína y
# la bicapa a media altura (AnalisisAP.rst2pdb, membrana=)
membrana = None
if args.membrane_view:
    if super_ref:
        print("- ERROR: --membrane-view fits nothing, so it does not go with --super-ref")
        sys.exit(1)
    if args.remove_membrane:
        print("- ERROR: --membrane-view puts the bilayer at mid-height, so it needs it: without --remove-membrane")
        sys.exit(1)
    if not ap.detectar_membrana(archivos_top[0]):
        print("- ERROR: --membrane-view: there is no membrane in the topology")
        sys.exit(1)
    proteina = proteina_top(residuos_top(archivos_top[0]), ap.AMINO_ACIDS, archivos_top[0])
    if not proteina:
        print("- ERROR: --membrane-view: there is no protein in the topology to put in the centre")
        sys.exit(1)
    membrana = (mascara_residuos(proteina), tuple(ap.MEMBRANE_RESIDUES))
    print("- Membrane view: nothing fitted, the protein in the centre of the box plane and the bilayer flat at "
          "mid-height of the box")

# Seleccionar archivo de referencia
ref = None
pdb_referencia = False  # su PDB lo escribe cpptraj_NoWat (sin ajuste: es la referencia)
prefijos_prioritarios = PRIORIDADES_REF

print("Reference:")
if super_ref:
    print(f"- Aligning to the external reference (super_ref): {rst_super}")
    if top_super != rst_super:
        print(f"  Reference topology: {top_super}")
    print(f"  System mask: {super_mask}")
    print(f"  Reference mask: {super_ref_mask}")
else:
    ref, _ = referencia_por_defecto(todos_rst, prefijos_prioritarios)  # la de status y los análisis
    if ref and membrana:  # (sin ajuste, la referencia es un restart más, con la misma vista)
        if ref in archivos_rst:
            print(f"- {ref}: written like the others (nothing is fitted to it)")
    elif ref and ref not in archivos_rst:  # (--rst sin ella: se alinea a ella y su PDB no se escribe)
        print(f"- Using {ref} as the reference (its PDB is not written: it is not in --rst)")
    elif ref:
        print(f"- Using {ref} as the reference")
        archivos_rst.remove(ref)
        pdb_referencia = True

resultados = []  # lo que devuelve cada conversión: si una falla, el job acaba con error
if args.frames:
    # Frames de la dinámica: de los trozos de la producción (con su agua), con la numeración de --range (desde 1, de
    # toda la dinámica) y el mismo tratamiento que un restart (autoimage, strip, alineado a la referencia)
    trozos = ap.busca_x()
    try:
        n_trozo, avisos = frames_de_trozos(trozos)  # los frames enteros de cada trozo (uno cortado no da ceros)
    except ValueError as e:
        print(f"- ERROR --frames: {e}")
        sys.exit(1)
    for aviso in avisos:
        print(f"- Warning: {aviso}")
    # Sin el tiempo de cada frame, nada por defecto: --frames 150ns daría otro frame con el nombre de 150 ns
    total, ns_frame = sum(n_trozo), ap.obtener_tiempo_por_frame(defecto=None)
    # el tiempo de cada frame, el de su trozo: con un bloque que guarda a otro ritmo, frame i = i·dt era otro frame
    reloj = reloj_trozos(trozos, n_trozo)
    if reloj and not reloj_uniforme(reloj):
        print("- The chunks do not all save at the same interval, so the time of each frame is that of its chunk: "
              + texto_reloj([os.path.basename(t) for t in trozos], reloj))
    try:
        pedidos = resolver_frames(args.frames, total, ns_frame, reloj)
    except ValueError as e:
        print(f"- ERROR --frames: {e}")
        sys.exit(1)
    base = os.path.splitext(os.path.basename(archivos_top[0]))[0]
    origen = {}
    for f in pedidos:
        (trozo, local, _, _), = lecturas_trozos(trozos, n_trozo, f, f, 1)
        t = tiempo_frame(reloj, f) if reloj else (f * ns_frame if ns_frame else None)
        cuando = f" ({texto_ns(t)} ns)" if t is not None else ""
        origen[f] = (trozo, local, f"makep rst2pdb: frame {f} of the run{cuando}, frame {local} of {trozo}")
        print(f"- Frame {f}{cuando}: {trozo}, its frame {local}")
    comun = dict(ref=rst_super if super_ref else ref, archivo_top=archivos_top[0], strip_mask=strip_mask,
                 rms_mask=mascara_ca, membrana=membrana)
    if super_ref:
        comun.update(super_top=top_super, rms_mask=super_mask, rms_ref_mask=super_ref_mask)
    if args.multimodel and len(pedidos) == 1:
        print("- Only one frame: written as a PDB of its own (--multimodel puts two or more in one PDB)")
    if args.multimodel and len(pedidos) > 1:
        nombre = nombre_pdb_frames(base, pedidos, ns_frame, multimodel=True, reloj=reloj)
        resultados.append(ap.rst2pdb(nombre, lecturas=[origen[f][:2] for f in pedidos], nombre=nombre,
                                     observaciones=[f"MODEL {k}: {origen[f][2]}" for k, f in enumerate(pedidos, 1)],
                                     **comun))
        print(resultados[-1])
    else:
        for f in pedidos:
            nombre = nombre_pdb_frames(base, [f], ns_frame, reloj=reloj)
            resultados.append(ap.rst2pdb(nombre, lecturas=[origen[f][:2]], nombre=nombre,
                                         observaciones=[origen[f][2]], **comun))
            print(resultados[-1])
    archivos_rst = []  # con --frames, solo los frames

if not super_ref and not args.frames and not membrana and pdb_referencia:
    assert ref is not None, "No valid rst reference found"
    # outprefix=None: no escribir top, evita pisar el NoWat.* compartido por fulltraj/sasa/cluster/pca
    pdb_ref = os.path.join(ap.scratch_dir, "pdb", os.path.splitext(os.path.basename(ref))[0] + ".pdb")
    if ap.cpptraj_NoWat(ref, archivos_top[0], strip_mask, outprefix=None) and os.path.exists(pdb_ref):
        resultados.append(f"- Converted {ref} to pdb")
    else:  # un fallo como el de cualquier otro PDB, y a medias no se copia
        if os.path.exists(pdb_ref):
            os.remove(pdb_ref)
        resultados.append(f"- ERROR: could not convert {ref} to pdb")
    print(resultados[-1])

if archivos_rst:
    num_cpus = requested_cpus_from_env()

    if num_cpus > 1:
        print(f"\n# Parallel mode: {num_cpus} cores")
        if super_ref:
            assert rst_super is not None, "super_ref not available"
            assert top_super is not None, "super_ref top not available"
            cpptraj_partial = partial(ap.rst2pdb, ref=rst_super, archivo_top=archivos_top[0], strip_mask=strip_mask,
                                      super_top=top_super, rms_mask=super_mask, rms_ref_mask=super_ref_mask)
        else:
            assert ref is not None, "ref not available"
            cpptraj_partial = partial(ap.rst2pdb, ref=ref, archivo_top=archivos_top[0], strip_mask=strip_mask,
                                      rms_mask=mascara_ca, membrana=membrana)
        with Pool(processes=num_cpus) as pool:
            for resultado in pool.map(cpptraj_partial, archivos_rst):
                resultados.append(resultado)
                print(resultado)
    else:
        print("\n# Sequential mode")
        for archivo_rst in archivos_rst:
            if super_ref:
                assert rst_super is not None, "super_ref not available"
                assert top_super is not None, "super_ref top not available"
                resultado = ap.rst2pdb(archivo_rst, rst_super, archivos_top[0], strip_mask, super_top=top_super,
                                       rms_mask=super_mask, rms_ref_mask=super_ref_mask)
            else:
                assert ref is not None, "ref not available"
                resultado = ap.rst2pdb(archivo_rst, ref, archivos_top[0], strip_mask, rms_mask=mascara_ca,
                                       membrana=membrana)
            resultados.append(resultado)
            print(resultado)
ap.log_elapsed()
fallos = [r for r in resultados if str(r).startswith("- ERROR")]
if fallos:  # un PDB que falta no es un job bien acabado (status daría rst2pdb por hecho)
    print(f"- ERROR: {len(fallos)} of {len(resultados)} PDB could not be written")
    # los que sí están enteros (el que se queda a medias se quita) y se copian. No llevan metadatos
    sys.exit(salida_job(len(resultados) - len(fallos), len(fallos)))