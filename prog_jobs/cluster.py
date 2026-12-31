# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later
"""
Programa para hacer análisis de clustering molecular.
Lee configuración de clustering_config.py y ejecuta cpptraj
"""
import os
import sys
import time
import importlib.util
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed

# Una hebra de BLAS por llamada: la matriz de pares (rmsd_pares) reparte sus bloques entre las CPUs del job con hilos,
# y OpenBLAS abriría en cada uno las de todo el nodo (con dos por llamada, 10 veces más lento)
for _variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_variable] = "1"

# Importar clase analisis
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from analisis import AnalisisAP
import trabajo
from utils import (stride_max_frames, requested_cpus_from_env, run_cpptraj, protein_ca_mask, resolve_super_ref,
                   guardar_meta, salida_job, apartar_fallidos, RC_PARCIAL,
                   netcdf_num_frames, netcdf_variables, AYUDA_TRAMO, mascara_residuos)

# Importar configuraciones
config_path = os.path.join(os.path.dirname(os.path.dirname(__file__)), 'core_37', 'modulos', 'config.py')
spec = importlib.util.spec_from_file_location("config", config_path)
config = importlib.util.module_from_spec(spec)
spec.loader.exec_module(config)

clustering_config_path = os.path.join(os.path.dirname(os.path.dirname(__file__)), 'core_37', 'modulos', 'clustering_config.py')
spec_clustering = importlib.util.spec_from_file_location("clustering_config", clustering_config_path)
clustering_config = importlib.util.module_from_spec(spec_clustering)
spec_clustering.loader.exec_module(clustering_config)

STRIP_MASK = config.STRIP_MASK
CLUSTERING_CONFIG = config.CLUSTERING_CONFIG

# Parsear argumentos de línea de comando
parser = argparse.ArgumentParser(description='Clustering analysis with cpptraj')
parser.add_argument('--method', type=str, default=CLUSTERING_CONFIG.get('method', 'hieragglo'),
                    help='Clustering method: hieragglo, dbscan, kmeans, dpeaks')

# Argumentos para cada método
parser.add_argument('--clusters', type=int, help='Number of clusters (hieragglo, kmeans)')
parser.add_argument('--linkage', type=str, help='Linkage method (hieragglo)')
parser.add_argument('--minpoints', type=int, help='Min points for density (dbscan)')
parser.add_argument('--epsilon', type=float, help='Epsilon parameter (dbscan, dpeaks)')
parser.add_argument('--randompoint', action='store_true', help='Use random point (kmeans)')
parser.add_argument('--maxit', type=int, help='Max iterations (kmeans)')
parser.add_argument('--kseed', type=int, help='Seed of the random starting points (kmeans, default 1: the same clusters '
                    'every time)')
parser.add_argument('--choosepoints', type=str, help='Choose points method (dpeaks)')
parser.add_argument('--distancecut', type=float, help='Distance cutoff (dpeaks)')
parser.add_argument('--densitycut', type=float, help='Density cutoff (dpeaks)')

# Parámetros para frames
parser.add_argument('--start', type=int, default=1, help='Starting frame (default: 1)')
parser.add_argument('--stop', type=int, help='Ending frame (default: last)')
parser.add_argument('--stride', type=int, default=1, help='Stride (analyze every N frames, default: 1)')
parser.add_argument('--range', '--tramo', dest='tramo', default=None,
                    help=AYUDA_TRAMO + ' (overrides --start/--stop. With none of them: the last 50%%)')
parser.add_argument('--max-frames', type=int, default=None,
                    help='Maximum number of frames to cluster: if --stride gives more, the stride is raised '
                         '(default: 10000, 0 = no limit)')

# Parámetros para clustering de proteína
parser.add_argument('--protein-mask', type=str, help='Mask for protein clustering (default: protein backbone CA,C,N,O range)')
parser.add_argument('--protein-prefix', type=str, default='protein_cluster', help='Output prefix for protein clustering')

# Selección de qué clusterizar
parser.add_argument('--target', type=str, default='all', choices=['all', 'protein', 'ligands'],
                    help='What to cluster: all (default), protein only, or ligands/cofactors only')

# Referencia externa para alinear antes del clustering (representantes alineados a ella)
parser.add_argument('--super-ref', type=str, default=None,
                    help='External reference to align to (PDB, or rst/crd together with --super-top)')
parser.add_argument('--super-top', type=str, default=None,
                    help='Topology of the external reference (not needed for a PDB)')
parser.add_argument('--super-mask', type=str, default=None,
                    help='Atoms to superpose in the system (default: protein CA)')
parser.add_argument('--super-ref-mask', type=str, default=None,
                    help='Atoms to superpose in the reference (default: same as --super-mask)')

args = parser.parse_args()

try:
    _super_rst, _super_top = resolve_super_ref(args.super_ref, args.super_top)
except ValueError as e:
    print(f"- ERROR super_ref: {e}")
    sys.exit(1)
SUPER_REF = None
if _super_rst:
    _super_mask = args.super_mask or protein_ca_mask(config.AMINO_ACIDS, ".")
    SUPER_REF = (_super_rst, _super_top, _super_mask, args.super_ref_mask or _super_mask)

# ALGO_PARAMS: los del diccionario por defecto del método con lo que se haya pasado encima. Antes, con uno solo
# (--method kmeans --maxit 100) se perdían los demás (clusters) y cpptraj paraba
ALGO_METHOD = args.method
ALGO_PARAMS = dict(clustering_config.CLUSTERING_ALGORITHMS.get(ALGO_METHOD, {}), flag=ALGO_METHOD)

# Agregar parámetros que fueron pasados (no None)
if args.clusters is not None:
    ALGO_PARAMS["clusters"] = args.clusters
if args.linkage is not None:
    ALGO_PARAMS["linkage"] = args.linkage
if args.minpoints is not None:
    ALGO_PARAMS["minpoints"] = args.minpoints
if args.epsilon is not None:
    ALGO_PARAMS["epsilon"] = args.epsilon
if args.randompoint:
    ALGO_PARAMS["randompoint"] = True
if args.maxit is not None:
    ALGO_PARAMS["maxit"] = args.maxit
if args.kseed is not None:
    ALGO_PARAMS["kseed"] = args.kseed
if args.choosepoints is not None:
    ALGO_PARAMS["choosepoints"] = args.choosepoints
if args.distancecut is not None:
    ALGO_PARAMS["distancecut"] = args.distancecut
if args.densitycut is not None:
    ALGO_PARAMS["densitycut"] = args.densitycut

METRIC_METHOD = 'rms'
METRIC_PARAMS = clustering_config.CLUSTERING_METRICS.get(METRIC_METHOD, {})
OUTPUT_PARAMS = clustering_config.CLUSTERING_OUTPUT

# La matriz de pares de la métrica rms (con ajuste, sin masas) la calcula rmsd_pares y cpptraj la lee con
# loadpairdist: es el 95 % del job si la calcula cpptraj (10 000 frames de 718 átomos, 483 de 515 s, en un hilo; así,
# 25 s en un hilo y 9 en tres). Los mismos clusters, representantes y ficheros (clusters.dat con otro nombre de columna:
# la matriz cargada es un conjunto más de cpptraj). MAKEP_MOTOR=cpptraj (o cluster=cpptraj): la de cpptraj
MATRIZ_PROPIA = (METRIC_METHOD == "rms" and not METRIC_PARAMS.get("mass") and not METRIC_PARAMS.get("nofit")
                 and trabajo.motor_pedido("cluster") != "cpptraj")
# con qué se calculó la matriz de cada entidad ("numpy": rmsd_pares; "cpptraj"), para los metadatos (calculado_con)
CALCULADO_CON = set()


# Los ligandos se agrupan por su pose en el bolsillo: nofit tras superponer la proteína (_lineas_previas), así que dos
# frames con el ligando igual pero en otro sitio del bolsillo van a clusters distintos. Antes se superponía cada ligando
# sobre sí mismo y solo contaba su conformación (un ligando que se desliza o sale salía como un solo cluster)
NOFIT_LIGANDOS = True


def build_cluster_flags_for_mask(selection, output_prefix, repout_prefix, algo_method, algo_params, metric_method,
                                 metric_params, output_params, sin_ajuste=False):
    """
    Construye el comando cluster para cpptraj. sin_ajuste: nofit (la pose de un ligando en el marco de la proteína)
    
    Ejemplo de salida:
    cluster rms :1&!@H= hieragglo clusters 6 averagelinkage summary LIG1_cluster_summary.dat ...
    """
    # Base del comando
    flags = f"cluster {metric_params.get('flag', 'rms')} {selection}"
    
    # Algoritmo
    algo = algo_params or {}
    flags += f" {algo.get('flag', 'hieragglo')}"
    
    # Parámetros del algoritmo
    if algo_method == "hieragglo":
        if 'clusters' in algo:
            flags += f" clusters {algo['clusters']}"
        if 'linkage' in algo:
            flags += f" {algo['linkage']}"
    elif algo_method == "dbscan":
        if 'minpoints' in algo:
            flags += f" minpoints {algo['minpoints']}"
        if 'epsilon' in algo:
            flags += f" epsilon {algo['epsilon']}"
    elif algo_method == "kmeans":
        if 'clusters' in algo:
            flags += f" clusters {algo['clusters']}"
        if algo.get('randompoint'):
            flags += " randompoint"
            if algo.get('kseed') is not None:
                flags += f" kseed {algo['kseed']}"
        if 'maxit' in algo:
            flags += f" maxit {algo['maxit']}"
    elif algo_method == "dpeaks":
        if 'epsilon' in algo:
            flags += f" epsilon {algo['epsilon']}"
        if 'choosepoints' in algo:
            flags += f" choosepoints {algo['choosepoints']}"
            if algo.get('distancecut'):
                flags += f" distancecut {algo['distancecut']}"
            if algo.get('densitycut'):
                flags += f" densitycut {algo['densitycut']}"
    
    # Parámetros de métrica
    metric = clustering_config.CLUSTERING_METRICS.get(metric_method, {})
    if metric_method == "rms":
        if metric.get('mass'):
            flags += " mass"
        if metric.get('nofit') or sin_ajuste:
            flags += " nofit"
    
    # Opciones de salida
    if output_params.get('summary'):
        flags += f" summary {output_prefix}_cluster_summary.dat"
    if output_params.get('info'):
        flags += f" info {output_prefix}_cluster_info.dat"
    if output_params.get('out'):
        flags += f" out {output_prefix}_clusters.dat"
    if output_params.get('repout'):
        flags += f" repout {repout_prefix} repfmt pdb"
    
    return flags


def _lineas_previas(top_file, trajectory_file, start_frame, stop_frame, stride, protein_range, strip_to_residue):
    """Las líneas de cpptraj de antes del cluster: los frames, autoimage, el ajuste y el strip del ligando"""
    lineas = [f"parm {top_file}"]
    if SUPER_REF:
        super_rst, super_top, super_mask, super_ref_mask = SUPER_REF
        lineas += [f"parm {super_top} [super]", f"reference {super_rst} parm [super]"]
    lineas += [f"trajin {trajectory_file} {start_frame} {stop_frame} {stride}", "autoimage"]
    if SUPER_REF:
        lineas.append(f"rms reference {super_mask} {super_ref_mask}")
    else:
        lineas.append(f"rms first {protein_range}")
    if strip_to_residue is not None:
        lineas.append(f"strip !:{strip_to_residue}")
    return lineas


def matriz_propia(previas, seleccion, base, label, hilos, sin_ajuste=False):
    """La matriz de pares de la selección con rmsd_pares (MATRIZ_PROPIA): cpptraj escribe sus coordenadas con las
    mismas líneas de antes del cluster (los float32 que guarda el cluster) y la matriz va al fichero de savepairdist.
    sin_ajuste: la de `rms ... nofit` (los ligandos, NOFIT_LIGANDOS). -> su ruta, o None (con un aviso) si algo falla:
    entonces la calcula cpptraj, como antes"""
    if not MATRIZ_PROPIA:
        return None
    sel_nc, inp, out, pares = base + "_sel.nc", base + "_sel.in", base + "_sel.out", base + "_pairs.cmd"
    try:
        with open(inp, "w") as f:
            f.write("\n".join(previas + [f"strip !({seleccion})", f"trajout {sel_nc} netcdf", "run", "quit"]) + "\n")
        if not run_cpptraj(inp, out, check=False, tail=8):
            raise RuntimeError("cpptraj did not write the coordinates")
        import rmsd_pares
        X = netcdf_variables(sel_nc)["coordinates"]
        if len(X) < 2:
            return None
        if not rmsd_pares.cabe_en_cmatrix(len(X)):
            # antes se calculaban los pares (536 millones con 32 769 frames) y fallaba al escribirlos
            print(f"  {label}: {len(X)} frames, more than the matrix file of cpptraj holds (32768): cpptraj computes "
                  "the distances")
            return None
        t0 = time.time()
        # cpptraj guarda la máscara con '*' por '=' (@H= -> @H*), y nofit detrás
        matriz = (rmsd_pares.matriz_rmsd_sin_ajuste if sin_ajuste else rmsd_pares.matriz_rmsd)(X, hilos)
        rmsd_pares.escribir_cmatrix(pares, matriz, len(X),
                                    "rms " + seleccion.replace("=", "*") + (" nofit" if sin_ajuste else ""))
        print(f"  {label}: distances between the {len(X)} frames in {time.time() - t0:.0f} s ({hilos} threads)")
        return pares
    except Exception as e:  # noqa: BLE001 (cualquier fallo: la calcula cpptraj)
        print(f"  Warning: {label}: the distance matrix could not be computed here ({e}), cpptraj computes it")
        if os.path.exists(pares):
            os.remove(pares)
        return None
    finally:
        for ruta in (sel_nc, inp, out):
            if os.path.exists(ruta):
                os.remove(ruta)


def _run_cpptraj_entity(top_file, trajectory_file, start_frame, stop_frame, stride,
                        protein_range, cluster_cmd, inp_path, out_path, label,
                        strip_to_residue=None, seleccion=None, hilos=1):
    """Ejecuta un cpptraj independiente para una entidad (ligando o proteína).

    strip_to_residue: si se pasa un número de residuo, hace strip de todo lo demás
    después de la alineación, reduciendo drásticamente el uso de memoria.
    seleccion: la máscara del cluster, para calcular su matriz de pares aquí (matriz_propia) con hilos
    """
    previas = _lineas_previas(top_file, trajectory_file, start_frame, stop_frame, stride, protein_range,
                              strip_to_residue)
    # la de un ligando, sin ajuste (su pose en el marco de la proteína, como el nofit de su cluster)
    sin_ajuste = strip_to_residue is not None and NOFIT_LIGANDOS
    pares = matriz_propia(previas, seleccion, inp_path[:-len(".in")], label, hilos, sin_ajuste) if seleccion \
        else None
    CALCULADO_CON.add("numpy" if pares else "cpptraj")
    if pares:
        cluster_cmd += f" loadpairdist pairdist {pares}"
    with open(inp_path, "w") as f:
        f.write("\n".join(previas + [cluster_cmd, "run", "quit"]) + "\n")
    ok = run_cpptraj(inp_path, out_path, check=False, tail=8)
    if not ok:
        print(f"  WARNING: cpptraj error in {label}")
    for path in (inp_path, out_path, pares):
        if path and os.path.exists(path):
            os.remove(path)
    return ok


def run_clustering(analisis, top_file, trajectory_file):
    """
    Ejecuta el análisis de clustering usando cpptraj.
    Cada entidad (ligando/cofactor o proteína) se procesa en un cpptraj independiente
    para evitar acumulación de memoria entre runs. Devuelve (las etiquetas de las que se hicieron, [(etiqueta, su
    carpeta)] de las que fallaron).
    """
    do_protein = args.target in ("all", "protein")
    do_ligands = args.target in ("all", "ligands")

    if do_ligands and not analisis.non_protein_residues:
        print("- There are no ligands or cofactors to cluster")
        if not do_protein:
            return [], []

    clustering_dir = os.path.join(analisis.scratch_dir, "clustering_results")
    os.makedirs(clustering_dir, exist_ok=True)
    print(f"- Results folder: {clustering_dir}")

    if do_protein:
        protein_clustering_dir = os.path.join(clustering_dir, "protein_clustering")
        os.makedirs(protein_clustering_dir, exist_ok=True)

    if do_ligands:
        non_protein_clustering_dir = os.path.join(clustering_dir, "no_protein_clustering")
        os.makedirs(non_protein_clustering_dir, exist_ok=True)

    start_frame = args.start
    stop_frame = args.stop if args.stop else "last"
    stride = args.stride
    protein_range = mascara_residuos(analisis.protein_residues, "CA,C,N,O")

    print("- Clustering settings:")
    print(f"  Target:    {args.target}")
    print(f"  Algorithm: {ALGO_METHOD}")
    print(f"  Metric:    {METRIC_METHOD}")
    print(f"  Frames:    {start_frame} to {stop_frame}, every {stride}")
    if SUPER_REF:
        print(f"  Aligned to the external reference (super_ref): {SUPER_REF[0]}")
        print(f"    System mask: {SUPER_REF[2]}")
        print(f"    Reference mask: {SUPER_REF[3]}")

    # Construir lista de tareas
    tasks = []  # (label, cluster_cmd, inp_path, out_path, result_dir)

    if do_ligands and analisis.non_protein_residues:
        for residue_num, residue_name in zip(analisis.non_protein_residues, analisis.nombres_noprot):
            label = f"{residue_name}{residue_num}"
            ligand_dir = os.path.join(non_protein_clustering_dir, label)
            os.makedirs(ligand_dir, exist_ok=True)
            output_prefix = os.path.join(ligand_dir, label)
            repout_prefix = os.path.join(ligand_dir, f"rep_{label}")
            # Tras strip !:{residue_num}, solo queda el ligando → mask !@H= selecciona
            # todos sus átomos no-H sin depender de la renumeración interna de cpptraj
            cluster_cmd = build_cluster_flags_for_mask(
                "!@H=", output_prefix, repout_prefix,
                ALGO_METHOD, ALGO_PARAMS, METRIC_METHOD, METRIC_PARAMS, OUTPUT_PARAMS, sin_ajuste=NOFIT_LIGANDOS,
            )
            inp = os.path.join(ligand_dir, f"cluster_{label}.in")
            out = os.path.join(ligand_dir, f"cluster_{label}.out")
            tasks.append((label, cluster_cmd, inp, out, ligand_dir, residue_num, "!@H="))

    if do_protein:
        label = args.protein_prefix
        protein_mask = args.protein_mask or protein_range
        protein_output_prefix = os.path.join(protein_clustering_dir, label)
        protein_repout_prefix = os.path.join(protein_clustering_dir, f"rep_{label}")
        protein_cluster_cmd = build_cluster_flags_for_mask(
            protein_mask, protein_output_prefix, protein_repout_prefix,
            ALGO_METHOD, ALGO_PARAMS, METRIC_METHOD, METRIC_PARAMS, OUTPUT_PARAMS,
        )
        inp = os.path.join(protein_clustering_dir, f"cluster_{label}.in")
        out = os.path.join(protein_clustering_dir, f"cluster_{label}.out")
        tasks.append((label, protein_cluster_cmd, inp, out, protein_clustering_dir, None, protein_mask))

    if not tasks:
        print("- There is nothing to cluster")
        return [], []

    n_workers = min(requested_cpus_from_env(), len(tasks))
    # los hilos de la matriz de pares de cada entidad: todos para la de la proteína (la que pesa: 5000 frames de 2400
    # átomos, 14,6 s con uno y 4,2 con cuatro) y uno para la de cada ligando (unos pocos átomos: casi nada). Antes se
    # repartían por igual, y con un ligando y 4 CPUs la proteína iba con 2
    hilos_de = {label: (requested_cpus_from_env() if strip_to_residue is None else 1)
                for label, _, _, _, _, strip_to_residue, _ in tasks}
    print(f"- Running {len(tasks)} entities in parallel ({n_workers} workers)...")

    results_ok = {}
    with ThreadPoolExecutor(max_workers=n_workers) as executor:
        future_to_label = {
            executor.submit(
                _run_cpptraj_entity,
                top_file, trajectory_file, start_frame, stop_frame, stride,
                protein_range, cluster_cmd, inp, out, label, strip_to_residue, seleccion, hilos_de[label],
            ): (label, result_dir)
            for label, cluster_cmd, inp, out, result_dir, strip_to_residue, seleccion in tasks
        }
        for future in as_completed(future_to_label):
            label, result_dir = future_to_label[future]
            try:
                ok = future.result()
            except Exception as e:
                print(f"  ERROR in {label}: {e}")
                ok = False
            results_ok[label] = ok
            if ok:
                print(f"  OK: {label} → {result_dir}/")

    n_ok = sum(results_ok.values())
    # (un recuento, no que el job acabe: faltan sus metadatos)
    print(f"\n- Clusters made for {n_ok}/{len(tasks)} entities")
    for label, *_ in tasks:
        status = "OK" if results_ok.get(label) else "ERROR"
        print(f"  [{status}] {label}")
    return ([label for label, *_ in tasks if results_ok.get(label)],
            [(label, result_dir) for label, _, _, _, result_dir, _, _ in tasks if not results_ok.get(label)])


# hieragglo/dpeaks guardan la matriz de distancias entre todos los pares de frames (n²/2 floats) y cpptraj
# guarda las coordenadas de cada frame: con 220 000 frames son ~97 GB y el job (16 GB) falla. Por encima de
# este número de frames se sube el stride (1 µs a 10 ps/frame = 100 000 frames -> stride 10)
MAX_FRAMES = 10000
# Sin --tramo ni --start/--stop: la parte final, más equilibrada (el principio de la dinámica crea clusters que
# solo son la relajación desde la estructura de partida)
TRAMO_DEFECTO = "50%"


def aplicar_tramo(ap, trajectory_file, ns_por_frame):
    """--tramo (o el de por defecto si no se ha pedido ningún frame) -> args.start / args.stop (ap: el AnalisisAP del
    job, AnalisisAP.tramo_completa)"""
    tramo = args.tramo or (TRAMO_DEFECTO if args.start == 1 and not args.stop else None)
    if not tramo:
        return
    _, args.start, args.stop, _ = ap.tramo_completa(trajectory_file, tramo, ns_frame=ns_por_frame)
    args.tramo = tramo
    print(f"- Range {tramo}: frames {args.start}-{args.stop}")


def ajustar_stride(trajectory_file):
    """Sube args.stride si el tramo pedido tiene más de --max-frames frames (o MAX_FRAMES)"""
    limite = MAX_FRAMES if args.max_frames is None else args.max_frames
    total = netcdf_num_frames(trajectory_file)
    if not limite or not total:
        return
    fin = min(args.stop, total) if args.stop else total
    n = len(range(args.start, fin + 1, args.stride))
    nuevo = stride_max_frames(args.start, fin, args.stride, limite, subir=True)
    if nuevo == args.stride:
        return
    print(f"- Warning: stride {args.stride} would give {n} frames and the distance matrix would take "
          f"~{n * (n - 1) / 2 * 4 / 1e9:.0f} GB. Using stride {nuevo} ({len(range(args.start, fin + 1, nuevo))} "
          f"frames. For another limit: --max-frames N, 0 = no limit)")
    args.stride = nuevo


def main():
    """
    Función principal del programa de clustering
    """

    # Inicializar análisis
    analisis = AnalisisAP()

    print(" -------------------------------")
    print("|      CLUSTERING ANALYSIS      |")
    print(" -------------------------------")
    
    # Top que corresponde a la trayectoria completa (FTraj de fulltraj, NoWat, o se genera)
    print("- Looking for the top file...")
    top_file = analisis.busca_top_fulltraj(STRIP_MASK)
    
    # Leer y clasificar residuos
    residue_labels = analisis.leer_top(top_file)
    analisis.clasificar_residuos(residue_labels, top=top_file)

    # Buscar archivo de trayectoria completa
    print("- Looking for the trajectory file...")
    trajectory_file = analisis.busca_fulltraj()
    ns_por_frame = analisis.obtener_tiempo_por_frame()
    aplicar_tramo(analisis, trajectory_file, ns_por_frame)
    ajustar_stride(trajectory_file)
    print()
    
    # Ejecutar clustering
    print("- Starting the clustering...")
    hechas, fallidas = run_clustering(analisis, top_file, trajectory_file)
    carpeta = os.path.join(analisis.scratch_dir, "clustering_results")
    if fallidas:
        print(f"- ERROR: no clusters for {', '.join(x for x, _ in fallidas)} (see the messages above)")
    if hechas or not fallidas:
        # con --target ligands y sin ligandos no hay clusters ni carpeta, y los metadatos lo dicen igual
        os.makedirs(carpeta, exist_ok=True)
        guardar_meta(carpeta, "cluster", trajectory_file,
                     args.start, args.stop, args.stride, ns_por_frame,
                     dict({"target": args.target, "algoritmo": ALGO_METHOD, "metrica": METRIC_METHOD,
                           "tramo": args.tramo, "ligandos_sin_ajuste": NOFIT_LIGANDOS,
                           "parametros": {k: v for k, v in ALGO_PARAMS.items() if k != "flag"}},
                          **({"fallidas": [x for x, _ in fallidas], "hechas": hechas} if fallidas else {})),
                     calculado_con="+".join(sorted(CALCULADO_CON)) or None)
    rc = salida_job(len(hechas), len(fallidas), carpeta)
    if rc == RC_PARCIAL:  # los clusters de las demás se copian, con sus metadatos. Lo que quedó de estas, aparte
        apartar_fallidos(carpeta, [os.path.relpath(c, carpeta) for _, c in fallidas])
    if rc == 0:  # si falla algo no borra nada: lo que dejó uno de antes con un residuo de la cadena como ligando
        analisis.quitar_restos_ligando("clustering_results/no_protein_clustering/{e}")
    analisis.log_elapsed()
    return rc


if __name__ == "__main__":
    sys.exit(main())