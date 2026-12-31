# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

import io
import json
import os
import shlex
import stat
import importlib.util
import re
import textwrap

from modulos.config import (
    PERFIL_SITIO,
    purgar_modulos,
    QUEUES,
    JOBS_CONFIG,
    FRAMES_KEY,
    JOBS_PATH,
    mem_job,
    con_gpu,
    entorno_job,
    MAX_JOB_CPUS,
    cpus_defecto,
    MINIFORGE_HOME,
    CLUSTERING_CONFIG,
    STRIP_MASK,
    STRIP_KEY,
    SUPER_REF_JOBS,
    cabecera_sbatch,
    lineas_scratch,
    tiempo_job,
    requiere_job,
    nombre_qos,
    carpetas_copiar,
)
from modulos.validator import FileValidator
from modulos import proyecto
# lo que se comprueba antes de enviar (el top y los ficheros de la carpeta) y lo que se prepara en el portal
from modulos.validar_envio import (fichas_ligandos_carpeta, ligandos_enlazados_carpeta, validar_envio,
                                   motivo_no_enviar, bajar_2d, fichero_medidas, top_medidas)

# Importar clustering_config.py
clustering_config_path = os.path.join(os.path.dirname(__file__), 'clustering_config.py')
spec_clustering = importlib.util.spec_from_file_location("clustering_config", clustering_config_path)
clustering_config = importlib.util.module_from_spec(spec_clustering)
spec_clustering.loader.exec_module(clustering_config)

# prog_jobs/utils.py, el mismo módulo que usan los scripts (proyecto pone prog_jobs en el path)
import utils as job_utils  # noqa: E402
import medidas_comun  # noqa: E402
import opciones_jobs  # noqa: E402


# Máscara de strip por defecto (la misma que usan los scripts de prog_jobs)
DEFAULT_STRIP_MASK = STRIP_MASK

# Valores por defecto cuando no se pregunta (modo CLI)
DEFAULT_FRAMES = {"start": 1, "stop": None, "stride": 1}


# Lo que no se guarda en los metadatos del job: depende de cada envío (cola, QOS, a quién espera)
PARAMS_NO_GUARDAR = ("DEPENDENCY", "QOS_NAME", "QOS_PRIORITY")


def params_a_guardar(job_params):
    """MAKEP_PARAMS de un envío (su esquema, en utils junto a params_envio): los parámetros sin los de este envío
    (PARAMS_NO_GUARDAR), con su "formato" (utils.params_de los lee en la forma de ahora)"""
    guardar = {"formato": job_utils.FORMATOS["MAKEP_PARAMS"]}
    guardar.update((k, v) for k, v in job_params.items() if k not in PARAMS_NO_GUARDAR and k != "formato")
    return guardar


# ------------------------------------------------------------------ el guion de un job
# Lo que recibe el job y el envia_<job>.sh, puros (sin preguntar, escribir ni enviar): envia_job los llama con los
# parámetros ya completos
def _opcion(nombre, *valores):
    """Una opción y sus valores en la línea de python3 del guion (" --stride 10", " --strip-mask ':1-10 | :WAT'"),
    citados para bash: llegan al job tal cual, tengan lo que tengan (vienen de la línea de órdenes, de makep.conf o de
    los metadatos que relee --outdated). shlex.quote deja igual un número o una palabra"""
    return "".join(" " + shlex.quote(str(x)) for x in (nombre,) + valores)


def _opciones_grupo(grupo):
    """[(opción, [sus valores])] del grupo de "params" de un job, como van en la línea de python3: una lista (--site de
    pockets), la opción una vez con todos sus valores; un True, sin valor; lo que es None o False no va"""
    res = []
    for clave, valor in (grupo or {}).items():
        opcion = f"--{clave.replace('_', '-')}"
        if valor is True:
            res.append((opcion, []))
        elif isinstance(valor, (list, tuple)):
            if valor:
                res.append((opcion, list(valor)))
        elif valor is not None and valor is not False:  # un 0 vale (max_frames = 0: sin límite)
            res.append((opcion, [valor]))
    return res


def error_mascaras(job_params):
    """El error de una máscara de unos parámetros de envío que no vale ("--strip-mask ... must be ..."), o None. La
    regla (opciones_jobs.mascara) es la de la línea de órdenes y makep.conf, que ya la miran al leerla: aquí, para las
    de los metadatos de un análisis (--outdated)"""
    super_ref = job_params.get("SUPER_REF") or {}
    mascaras = [("--strip-mask", (job_params.get(clave) or {}).get("strip_mask")) for clave in STRIP_KEY.values()]
    mascaras += [("--super-mask", super_ref.get("mask")), ("--super-ref-mask", super_ref.get("ref_mask"))]
    # las de la tabla de opciones de cada job (--protein-mask de cluster), cada valor como se escribe en el guion
    for c in JOBS_CONFIG.values():
        if c.get("params"):
            suyas = [o.flags[0] for o in opciones_jobs.de(c["script"]) if o.conf is opciones_jobs.mascara]
            mascaras += [(opcion, valor) for opcion, valores in _opciones_grupo(job_params.get(c["params"]))
                         if opcion in suyas for valor in valores]
    for opcion, valor in mascaras:
        try:
            opciones_jobs.mascara(str(valor))
        except ValueError as e:
            return f"{opcion} {str(valor)!r} {e}"
    return None


def argumentos_clustering(method):
    """
    Build command-line arguments for clustering with all parameters from the method dict

    Ejemplo: --method hieragglo --clusters 6 --linkage averagelinkage
    """
    args = _opcion("--method", method)

    # Obtener el diccionario del método
    if method not in clustering_config.CLUSTERING_ALGORITHMS:
        return args

    algo_dict = clustering_config.CLUSTERING_ALGORITHMS[method]

    # Agregar cada parámetro como argumento
    for key, value in algo_dict.items():
        if key != "flag":  # No incluir 'flag', solo los parámetros
            # Convertir booleans a string para pasar como argumento
            if isinstance(value, bool):
                if value:
                    args += _opcion(f"--{key}")
            else:
                args += _opcion(f"--{key}", value)

    return args


def argumentos_job(job_config, job_params):
    """Los argumentos de prog_jobs/<job>.py en la línea del guion (" --stride 10 --range ..."), de sus
    parámetros de envío: las claves de antes por job (FULLTRAJ_OPTIONS, RMSD_FRAMES, CLUSTERING_*, MEDIDAS, MMGBSA...)
    y el grupo de "params" de su JOBS_CONFIG. Todo lo que no está escrito aquí, citado (_opcion)"""
    script_args = ""
    if "FULLTRAJ_OPTIONS" in job_params:
        ft_options = job_params["FULLTRAJ_OPTIONS"]
        if ft_options.get("remove_membrane"):
            script_args += " --remove-membrane"
        script_args += _opcion("--strip-mask", ft_options.get("strip_mask", ""))
    if "RST2PDB_OPTIONS" in job_params:
        rst_options = job_params["RST2PDB_OPTIONS"]
        if rst_options.get("remove_membrane"):
            script_args += " --remove-membrane"
        script_args += _opcion("--strip-mask", rst_options.get("strip_mask", ""))
    if "RMSD_STRIP_OPTIONS" in job_params:
        rmsd_options = job_params["RMSD_STRIP_OPTIONS"]
        if rmsd_options.get("remove_membrane"):
            script_args += " --remove-membrane"
        script_args += _opcion("--strip-mask", rmsd_options.get("strip_mask", ""))

    def tramo_frames(frames):
        return (_opcion("--start", frames["start"])
                + (_opcion("--stop", frames["stop"]) if frames["stop"] is not None else "")
                + _opcion("--stride", frames["stride"]))

    if "RMSD_FRAMES" in job_params:
        script_args += tramo_frames(job_params["RMSD_FRAMES"])
    if "CLUSTERING_METHOD" in job_params:
        script_args = argumentos_clustering(job_params['CLUSTERING_METHOD'])
        if "CLUSTERING_TARGET" in job_params:
            script_args += _opcion("--target", job_params["CLUSTERING_TARGET"])
        if "CLUSTERING_FRAMES" in job_params:
            script_args += tramo_frames(job_params["CLUSTERING_FRAMES"])
    if "PCA_FRAMES" in job_params:
        # Para PCA, agregar parámetros de frames
        script_args = tramo_frames(job_params["PCA_FRAMES"])
    # Al final: algunos bloques de arriba reasignan script_args con '='
    for clave, opcion in (("SASA_PORCENTAJE", "--percent"), ("SASA_STRIDE", "--stride")):
        if job_params.get(clave) is not None:
            script_args += _opcion(opcion, job_params[clave])
    mp = job_params.get("MEDIDAS") or {}
    if mp.get("fichero"):
        script_args += _opcion("--file", mp["fichero"])
    for medida in mp.get("medida") or []:
        script_args += _opcion("--measure", medida)
    if mp.get("stride") is not None:
        script_args += _opcion("--stride", mp["stride"])
    for par in mp.get("fel") or []:
        script_args += _opcion("--fel", *(par.split() if isinstance(par, str) else par))
    # el del menú (en los frames) antes que el de makep.conf (TRAMO): antes ganaba el del fichero aunque se
    # hubiera contestado otro (la CLI da el suyo como TRAMO, sin "tramo" en los frames)
    tramo = next((job_params[k].get("tramo") for k in ("RMSD_FRAMES", "CLUSTERING_FRAMES", "PCA_FRAMES")
                  if isinstance(job_params.get(k), dict) and job_params[k].get("tramo")),
                 None) or job_params.get("TRAMO")
    if tramo:
        script_args += _opcion("--range", tramo)
    # (las claves internas siguen en castellano: las de MAKEP_PARAMS de los análisis de antes)
    ingles = {"porcentaje": "percent", "ligando": "ligand"}
    for opcion, valor in job_params.get("MMGBSA", {}).items():
        if opcion == "decomp":
            script_args += "" if valor else " --no-decomp"
        elif valor is not None:
            script_args += _opcion(f"--{ingles.get(opcion, opcion)}", valor)
    # Opciones propias de los jobs que las declaran en JOBS_CONFIG ("params"/"opciones"): tal cual
    for opcion, valores in _opciones_grupo(job_params.get(job_config.get("params") or "")):
        script_args += _opcion(opcion, *valores)
    if job_params.get("SUPER_REF"):
        sr = job_params["SUPER_REF"]
        script_args += _opcion("--super-ref", sr["ref"])
        if sr.get("top") and sr["top"] != sr["ref"]:
            script_args += _opcion("--super-top", sr["top"])
        if sr.get("mask"):
            script_args += _opcion("--super-mask", sr["mask"])
        if sr.get("ref_mask"):
            script_args += _opcion("--super-ref-mask", sr["ref_mask"])
    # con una GPU (con_gpu): el job la usa (trabajo.motor) y, si no puede, sigue con su versión de CPU
    if job_params.get("GPU"):
        script_args += " --gpu"
    return script_args


def guion_job(job_config, job_params, queue_config, job_name, qos_name, tiempo, n_cpus, dependencia=None):
    """El texto de envia_<job>.sh: la cabecera SBATCH, los módulos, la orden del job con sus argumentos
    (argumentos_job) y MAKEP_PARAMS, y la copia de los resultados a la carpeta"""
    job_script = job_config["script"]
    f = io.StringIO()
    # Un log por job (no se pisan): <job>.out/.err apuntan siempre al último. Sin --mem SLURM da ~2 GB por
    # CPU: poco para un job de 1 CPU con un sistema grande. Con GPU (job_params["GPU"], lo de con_gpu en envia_job)
    gpu = bool(job_params.get("GPU"))
    f.write(cabecera_sbatch(job_name, f"{job_script}_%j.out", f"{job_script}_%j.err", queue_config, qos_name, tiempo,
                            cpus_por_tarea=n_cpus,
                            mem_gb=mem_job(job_config, n_cpus, job_params.get("MEM_GB"), gpu, queue_config),
                            gpu=gpu, dependencia=dependencia))
    f.write("\nsource /etc/profile\n\n")
    f.write(f"{purgar_modulos(queue_config)}\n")
    f.write("# Load modules\n")
    mods = queue_config.get("modules", {})
    mod_types = job_config.get("modules", ["cuda", "amber", "python"])
    for mod_type in mod_types:
        if mod_type in mods and mods[mod_type]:
            f.write(f"{mods[mod_type]}\n")

    entorno = entorno_job(job_config, queue_config)
    if entorno:  # su carpeta en esta cola (envia_job no envía si esta cola no lo tiene)
        f.write(f"\n# Activate the conda/mamba (Miniforge) environment {entorno[0]}\n")
        f.write(f'export MINIFORGE_HOME="{MINIFORGE_HOME}"\n')
        f.write(f'export MAKEP_ENV="{entorno[1]}"\n')
        f.write('source "$MINIFORGE_HOME/etc/profile.d/conda.sh"\n')
        f.write('conda activate "$MAKEP_ENV"\n\n')

    f.write("\nWORK_DIR=${SLURM_SUBMIT_DIR}\n")
    # "$WORK_DIR" siempre entre comillas (la carpeta de un proyecto puede tener espacios), y un comodín, fuera de ellas
    f.write(f"ln -sf {job_script}_${{SLURM_JOB_ID}}.out \"$WORK_DIR\"/{job_script}.out\n")
    f.write(f"ln -sf {job_script}_${{SLURM_JOB_ID}}.err \"$WORK_DIR\"/{job_script}.err\n")
    f.write(lineas_scratch() + "\n")
    f.write("\n# Other settings\n")
    if job_script == "pca":
        f.write(f"export OMP_NUM_THREADS={n_cpus}\n")
    else:
        f.write("export OMP_NUM_THREADS=1\n")
    # que el BLAS y el OpenMP de numpy no aten el proceso (ni sus procesos ni sus cpptraj) a una sola CPU del
    # job: en el cluster, los ocho de hydration acababan en la misma
    f.write("export OPENBLAS_MAIN_FREE=1 GOTOBLAS_MAIN_FREE=1 OMP_PROC_BIND=false\n")
    f.write("ulimit -s unlimited\n")
    f.write("\n# Run the job\n")
    script_args = argumentos_job(job_config, job_params)
    # Parámetros del envío: el job los guarda en sus metadatos (utils.guardar_meta) para que
    # "makep pipeline --desactualizados" lo pueda relanzar igual
    f.write(f"export MAKEP_PARAMS={shlex.quote(json.dumps(params_a_guardar(job_params), default=str))}\n")
    f.write(f"python3 {JOBS_PATH}/{job_script}.py{script_args}\n")
    # Guardar el código de salida del análisis: si no, SLURM usaría el del
    # último rsync y un job fallido saldría como COMPLETED
    f.write("rc=$?\n\n")
    f.write(lineas_resultados(job_config))
    f.write("\nexit $rc\n")
    return f.getvalue()


# ------------------------------------------------------------------ la copia de los resultados a la carpeta
def _lineas_rsync(entradas, destino):
    """Las líneas que copian cada entrada de "copiar" a destino. Si una copia falla (cuota del home), copia=1 y no se
    copia lo de detrás: el job acaba con error (antes fulltraj acababa COMPLETED con la *mdfull.nc de antes y su .json
    nuevo, y status la daba por buena). --ignore-missing-args: lo que el job no escribió (fulltraj sin trozos nuevos,
    plots que no hay) no es un error. Sin -u: lo copiado es lo que acaba de hacer el job, y con -u no se copiaba si el
    de la carpeta tenía una fecha más nueva (el reloj del NFS por delante del nodo: un fulltraj --full justo después de
    otro que añadió en su sitio dejó la completa y el .json de antes, ronda de derive del 21/11)"""
    texto = ""
    for origen in entradas:
        sin_comillas = origen.replace('"', "")  # en el mensaje, que ya va entre comillas
        texto += (f"if [ $copia -eq 0 ] && ! rsync -a --ignore-missing-args {origen} {destino}/; then\n"
                  f"  copia=1\n  echo \"ERROR: could not copy {sin_comillas} to $WORK_DIR (disk quota?). The "
                  "results there are not those of this job\"\nfi\n")
    return texto


# Las carpetas <nombre>.failed_<id> de los fallos de antes de este job (NAMES), por su nombre exacto: nunca un comodín
# abierto. $1: el id cuya carpeta se queda. OTHER: con "por_ligando", _OTRO_LIGANDO_SH
_QUITA_FALLOS_SH = """\
# Removes the folders of earlier failures of this job (only <name>.failed_<digits>), except that of the job $1
clean_failed() {
  local name d id sub
  for name in "${NAMES[@]}"; do
    for d in "$WORK_DIR/$name".failed_*; do
      id=${d#"$WORK_DIR/$name.failed_"}
      case $id in ''|*[!0-9]*|"$1") continue;; esac
      if [ ! -d "$d" ] || [ -L "$d" ]; then continue; fi
OTHER      rm -rf "$d"
    done
  done
}
"""
# MM-GBSA: un job por ligando, varios a la vez y en la misma carpeta. Cada uno quita solo los fallos de los suyos
_OTRO_LIGANDO_SH = """\
      for sub in "$d"/*/; do  # one job for each ligand: what another ligand left stays
        sub=${sub%/}
        sub=${sub##*/}
        [ -d "$SCRATCH_DIR/$name/$sub" ] || [ -d "$SCRATCH_DIR/$name.failed/$sub" ] || continue 2
      done
"""
_GUARDA_FALLO_SH = """\
# Keeps what this job left unfinished ($2...) in $1.failed_<job>, away from the good results
keep_failed() {
  local name=$1.failed_${SLURM_JOB_ID}
  shift
  if rsync -a "$@" "$WORK_DIR/$name"/; then
    echo "What this job left unfinished is in $name"
    clean_failed "$SLURM_JOB_ID"
  else
    rm -rf "$WORK_DIR/$name"
    echo "WARNING: could not copy to $name what this job left unfinished (disk quota?)"
  fi
}
has_files() { [ -n "$(find "$1" ! -type d -print -quit 2>/dev/null)" ]; }
"""
# Todo ha llegado entero a $NEW: cada fichero a su sitio con un mv (un rename: atómico y sin gastar cuota), creando las
# carpetas que faltan, y al final los que dicen de qué son los demás. La lista, entera antes de mover nada y en un
# fichero, para tener el código de find: con media lista (un error al leer la carpeta), los metadatos iban sin sus datos
# (LEFT: las líneas que apartan lo que no llegó a su sitio, si un mv falla. STALE: utils.POR_BORRAR, lo que el job
# apuntó que sobra de uno de antes. Nada que el job haya escrito también, que está en $NEW, ni la propia carpeta: "" o
# "." también están)
# before: un fichero de metadatos de makep con el nombre de una carpeta de este job (cluster --target ligands sin
# ligandos los dejaba en uno llamado clustering_results). Deja su sitio a la carpeta y espera en $NEW: con todo movido
# se borra con $NEW, y si algo falla vuelve a su sitio, y a $NEW lo que llegó a esa carpeta, que es solo de este job
_MUEVE_SH = """\
  list="$SCRATCH_DIR/.makep_files"
  if [ $copia -eq 0 ] && ! (cd "$NEW" && find . -mindepth 1 -print0) > "$list"; then
    copia=1
    echo "ERROR: could not list the files in $NEW, nothing was moved to $WORK_DIR. The results there are not those of \
this job"
  fi
  if [ $copia -eq 0 ]; then
    folders=()
    data=()
    last=()
    while IFS= read -r -d '' f; do
      if [ -d "$NEW/$f" ] && [ ! -L "$NEW/$f" ]; then
        folders+=("$f")
      else
        case ${f##*/} in summary.json|*_meta.json) last+=("$f");; *) data+=("$f");; esac
      fi
    done < "$list"
    stale=()
    if [ -f "$SCRATCH_DIR/STALE" ]; then
      while IFS= read -r -d '' f; do
        [ -e "$NEW/$f" ] || stale+=("$f")
      done < "$SCRATCH_DIR/STALE"
    fi
    before=()
    for f in "${folders[@]}"; do
      # the metadata that an earlier makep left in a file with the name of this folder
      if [ -f "$WORK_DIR/$f" ] && grep -qs '^ "job": "' "$WORK_DIR/$f"; then
        mv -fT "$WORK_DIR/$f" "$NEW/.before_${#before[@]}" && before+=("$f")
      fi
      mkdir -p "$WORK_DIR/$f" || copia=2
    done
    for f in "${data[@]}" "${last[@]}"; do
      [ $copia -eq 0 ] || break
      mv -fT "$NEW/$f" "$WORK_DIR/$f" || copia=2
    done
    if [ $copia -ne 0 ]; then
      for i in "${!before[@]}"; do  # that file goes back to its place, and what is in the new folder, with the rest
        for f in "${last[@]}" "${data[@]}"; do
          [[ $f != "${before[i]}"/* ]] || [ -e "$NEW/$f" ] || mv -fT "$WORK_DIR/$f" "$NEW/$f"
        done
        find "$WORK_DIR/${before[i]}" -type d -empty -delete
        mv -fT "$NEW/.before_$i" "$WORK_DIR/${before[i]}"
      done
      echo "ERROR: could not move all the results to $WORK_DIR: some files there are of this job and others of before"
LEFT    fi
  fi
  rm -rf "$NEW"
  if [ $copia -eq 0 ] && [ $rc -eq 0 ]; then  # what an earlier job left and this one no longer gives
    for f in "${stale[@]}"; do
      rm -rf -- "$WORK_DIR/$f"
    done
    [ ! -f "$SCRATCH_DIR/STALE.log" ] || cat "$SCRATCH_DIR/STALE.log"
  fi
"""


# Un job que acaba bien, o con algo hecho, y no ha dejado sus metadatos: lo suyo iría a la carpeta con los de antes, y
# status y el report lo tomarían por aquel análisis. Se trata como un fallo (METAS: _metadatos_scratch, sin comillas en
# el comodín. PARTIAL: utils.RC_PARCIAL)
_SIN_METADATOS_SH = """\
# This job writes metadata. Without them its results would be taken for those of the analysis of before
has_metadata() { local f; for f in "$@"; do [ -f "$f" ] && [ -s "$f" ] && return 0; done; return 1; }
if { [ $rc -eq 0 ] || [ $rc -eq PARTIAL ]; } && ! has_metadata METAS; then
  echo "ERROR: this job left no metadata (NAME), so it counts as failed and the results of before stay as they were"
  rc=1
fi
"""


def _metadatos_scratch(job_config):
    """Dónde deja el job sus metadatos en el scratch, como va en el guion: los globs de su "meta" (JOBS_CONFIG), que son
    de la carpeta del proyecto. El que no está en una carpeta de "copiar" está en la que va suelta (rmsd/)"""
    carpetas = carpetas_copiar(job_config)
    suelta = [nombre for entrada, nombre in zip(job_config["copiar"], carpetas) if entrada.endswith("/")]
    return ['"$SCRATCH_DIR"/' + "/".join(([] if glob.split("/")[0] in carpetas else suelta) + [glob])
            for glob in job_config.get("meta") or []]


def lineas_resultados(job_config):
    """
    El final de envia_<job>.sh, con el código del job en rc: sus resultados, a la carpeta del proyecto.

    Si acabó (0, o utils.RC_PARCIAL: hizo lo que pudo y sus resultados valen), cada entrada de "copiar" va primero a
    .makep_new_<id>/, en la misma carpeta (una cuota o una copia cortada se ven ahí), y solo con todo entero cada
    fichero a su sitio, los metadatos los últimos. Se mezclan con lo que hay: una carpeta puede tener lo de otros
    ligandos o de otro job que corre a la vez. Lo que el job apuntó que sobra de uno de antes (utils.borrar_al_final) se
    borra entonces, y solo con rc y copia a cero. Si falló, nada se pone encima de lo bueno: lo que dejó va a
    <nombre>.failed_<id>, que status nombra. De una entrada que acaba en / (rmsd) va lo de dentro, suelto en la carpeta,
    y con un error, a <nombre>.failed_<id> como las demás. Con "copia_directa" (fulltraj), derecho a la carpeta, también
    si falló. Uno con "meta" en JOBS_CONFIG que no ha dejado sus metadatos ha fallado, acabe como acabe
    """
    entradas = job_config.get("copiar", [])
    if job_config.get("copia_directa"):
        return ("# Post-processing (the results are copied even if it failed)\ncopia=0\n"
                + _lineas_rsync(entradas, '"$WORK_DIR"') + "[ $copia -ne 0 ] && [ $rc -eq 0 ] && rc=1\n")
    carpetas, parcial = carpetas_copiar(job_config), job_utils.RC_PARCIAL
    texto = ("# Post-processing: what a job that fails left, or half a copy, never goes over the results of before\n"
             f"copia=0\nNEW=\"$WORK_DIR/.makep_new_${{SLURM_JOB_ID}}\"\nNAMES=({' '.join(carpetas)})\n"
             + _QUITA_FALLOS_SH.replace("OTHER", _OTRO_LIGANDO_SH if job_config.get("por_ligando") else "")
             + _GUARDA_FALLO_SH)
    metas = _metadatos_scratch(job_config)
    if metas:
        texto += (_SIN_METADATOS_SH.replace("PARTIAL", str(parcial)).replace("METAS", " ".join(metas))
                  .replace("NAME", os.path.basename(metas[0])))
    texto += f"if [ $rc -eq 0 ] || [ $rc -eq {parcial} ]; then  # {parcial}: finished without some of its items\n"
    # (el mkdir, para un job que no dejó nada, que no es un error: sin él, que haya carpeta que listar dependía de si
    # rsync la hace sin nada que copiar)
    sin_mover = ""
    for entrada, nombre in zip(entradas, carpetas):
        resto = "$NEW" if entrada.endswith("/") else f"$NEW/{nombre}"
        sin_mover += f'      has_files "{resto}" && keep_failed {nombre} "{resto}"/\n'
    texto += ("  rm -rf \"$NEW\"\n  mkdir \"$NEW\"\n" + textwrap.indent(_lineas_rsync(entradas, '"$NEW"'), "  ")
              + _MUEVE_SH.replace("LEFT", sin_mover).replace("STALE", job_utils.POR_BORRAR))
    texto += "  [ $copia -eq 0 ] && [ $rc -eq 0 ] && clean_failed \"\"\nfi\n"
    texto += "if [ $rc -ne 0 ]; then\n"
    for nombre in carpetas:  # de lo hecho en parte, lo que el job apartó (utils.apartar_fallidos)
        texto += (f"  left=\"$SCRATCH_DIR\"/{nombre}\n  [ $rc -eq {parcial} ] && left=\"$left.failed\"\n"
                  f"  has_files \"$left\" && keep_failed {nombre} \"$left\"/\n"
                  # (sin metadatos es un fallo entero: también lo que ya había apartado)
                  f"  [ $rc -ne {parcial} ] && has_files \"$left.failed\" && keep_failed {nombre} \"$left.failed\"/\n")
    return texto + ("fi\n[ $copia -ne 0 ] && [ $rc -eq 0 ] && rc=1\n"
                    f"[ $rc -eq {parcial} ] && rc=1  # some of its items failed\n")


class JobManager:
    def __init__(self, ui, nombre_usuario, inicial_nombre, input_manager, logger=None):
        self.ui = ui
        self.nombre_usuario = nombre_usuario
        self.inicial_nombre = inicial_nombre
        self.input_manager = input_manager
        self.logger = logger

    def _get_queue_catalog(self, queue_type: str):
        """Devuelve el catálogo de colas (CPU y GPU comparten particiones)."""
        return QUEUES

    MAX_JOBS_MMGBSA = 10  # como mucho, un job por ligando para estos

    def _ligandos_mmgbsa(self):
        return fichas_ligandos_carpeta()

    @staticmethod
    def _ligandos_enlazados():
        return ligandos_enlazados_carpeta()

    def envia_job(self, input_usuario, queue_id, extra_params=None, _esperar=True):
        """
        Genera envia_<job>.sh y lo envía con sbatch. Nunca pregunta nada: lo que no venga en extra_params toma el
        valor por defecto. Lo llama submit_job.py (makep submit-<job> y pipeline); el menú arma esa línea de órdenes y
        la corre (enviar_desde_menu). _esperar=False: el job de un ligando de MM-GBSA (no se reparte otra vez)
        """
        if input_usuario not in JOBS_CONFIG:
            self.ui.escribir_lento("Error: Unknown job option")
            return

        job_config = JOBS_CONFIG[input_usuario]
        job_script = job_config["script"]
        queue_catalog = self._get_queue_catalog("gpu" if con_gpu(job_config)[0] else "cpu")

        if queue_id not in queue_catalog:
            self.ui.escribir_lento("Error: Unknown queue")
            return
        
        # Validate required files before submission. Si el job espera a otro
        # (pipeline), sus entradas (mdfull.nc, .xtc...) aún no existen: solo el top
        dependencia = (extra_params or {}).get("DEPENDENCY")
        # con sus opciones propias (las del envío: submit_job.py ya les puso las de makep.conf)
        propias = dict((extra_params or {}).get(job_config.get("params") or "") or {})
        try:
            if dependencia:
                FileValidator.check_required_files([r for r in requiere_job(job_script, propias) if r == "top"])
            else:
                FileValidator.check_for_job(job_script, propias)
        except ValueError as e:
            self.ui.escribir_lento(f"Error: {e}")
            if self.logger:
                self.logger.log_error("JOB_VALIDATION", str(e))
            return
        
        # Job-specific parameters
        job_params = dict(extra_params) if extra_params else {}

        def falta(key):
            return key not in job_params

        # Con una GPU o en CPUs (--gpu / --cpu: job_params["GPU"]; sin ellas, lo del job): en los parámetros solo si
        # va con GPU (MAKEP_PARAMS de los demás, como antes; --outdated lo rehace igual)
        gpu, error_gpu = con_gpu(job_config, job_params.pop("GPU", None))
        if error_gpu:
            self.ui.escribir_lento(f"Error: {error_gpu}")
            return
        if gpu:
            job_params["GPU"] = True

        motivo = error_mascaras(job_params)
        if motivo:
            self.ui.escribir_lento(f"Error: {motivo}")
            return

        # Lo que el job necesita en el top (ligandos, lípidos, metales) y los residuos y ligandos de cada --site de
        # pockets, con el top de la carpeta (no al llegar al nodo). Las medidas, más abajo
        if job_script != "measures":
            motivo = validar_envio(job_script, job_params)
            if motivo:
                self.ui.escribir_lento(f"Error: {motivo}")
                return
        else:
            motivo = motivo_no_enviar(job_script)
            if motivo:
                self.ui.escribir_lento(f"Error: {motivo}")
                return

        if job_script == "interactions":
            bajar_2d()

        # Medidas: se comprueban aquí (fichero, máscaras, NAME#n, átomos), no al llegar al nodo
        if job_script == "measures":
            mp = job_params.get("MEDIDAS") or {}
            fichero = mp.get("fichero") or fichero_medidas()
            if not mp.get("fichero") and os.path.dirname(fichero):  # el de la carpeta de las réplicas
                print(f"(using {os.path.relpath(fichero)})")
                mp = dict(mp, fichero=fichero)
                job_params["MEDIDAS"] = mp
            try:
                meds = medidas_comun.cargar_medidas(fichero, mp.get("medida") or [])
                _, avisos = medidas_comun.comprobar_medidas(meds, top_medidas())
                fels = medidas_comun.cargar_fel(fichero, mp.get("fel") or [], meds)
            except (ValueError, OSError) as e:
                print("Error in the measures:\n  " + str(e).replace("\n", "\n  "))
                print(f"Example of {medidas_comun.FICHERO_MEDIDAS} (one per line. 2 masks = distance, 3 = angle, "
                      "4 = dihedral):\n  d_hydride  :NDP#1@C4N  :MOL#1@C7   < 3.5\n  chi1_Y45   :45@N :45@CA :45@CB :45@CG\n"
                      "Template with examples of this system: makep submit-measures --init")
                return
            for a in avisos:
                print(f"Warning: {a}")
            print(f"Measures ({len(meds)}): " + ", ".join(f"{m['nombre']} ({job_utils.NOMBRE_TIPO[m['tipo']]})"
                                                         for m in meds))
            if fels:
                print("Free energy surfaces: " + ", ".join(f"{a} / {b}" for a, b in fels))

        # MM-GBSA con varios ligandos: un job por ligando, en paralelo (no en serie dentro de un solo job).
        # Con --ligando "FAD,NAD" también uno por cada uno; con un solo ligando, un job normal
        if job_script == "mmgbsa" and _esperar:
            pedido = (job_params.get("MMGBSA") or {}).get("ligando")
            fichas = ([x.strip() for x in pedido.split(",") if x.strip()] if pedido
                      else self._ligandos_mmgbsa())
            enlazados = self._ligandos_enlazados()
            fuera = [f for f in fichas if f in enlazados]
            if fuera:  # un ligando enlazado (sitio metálico de MCPB.py, glicano): no hay receptor y ligando aparte
                print("Warning: " + ", ".join(f"{f} (bonded to {', '.join(enlazados[f])})" for f in fuera)
                      + ": MM-GBSA cannot split a ligand bonded to the rest, left out")
                fichas = [f for f in fichas if f not in enlazados]
                if not fichas:
                    print("No ligand left for MM-GBSA")
                    return None
                if len(fichas) == 1:
                    job_params["MMGBSA"] = dict(job_params.get("MMGBSA") or {}, ligando=fichas[0])
            if len(fichas) > 1:
                if len(fichas) > self.MAX_JOBS_MMGBSA:
                    print(f"Warning: {len(fichas)} ligands, submitting the first {self.MAX_JOBS_MMGBSA} "
                          "(choose with --ligand)")
                    fichas = fichas[:self.MAX_JOBS_MMGBSA]
                print(f"MM-GBSA of {len(fichas)} ligands ({', '.join(fichas)}): one job for each")
                enviados, fallidos = [], []
                for ficha in fichas:
                    params = dict(job_params, MMGBSA=dict(job_params.get("MMGBSA") or {}, ligando=ficha))
                    job_id = self.envia_job(input_usuario, queue_id, extra_params=params, _esperar=False)
                    if job_id:
                        enviados.append((ficha, job_id))
                    else:
                        fallidos.append(ficha)
                ids = [i for _, i in enviados]
                if fallidos:  # a medias es un error: antes se devolvían los que sí y el pipeline acababa bien
                    print(f"MM-GBSA of {', '.join(fallidos)} not submitted"
                          + (f". Submitted, still in the queue: {', '.join(f'{f} {i}' for f, i in enviados)}"
                             f" (scancel {' '.join(ids)} to start again)" if ids else ""))
                return None if fallidos else ":".join(ids) or None

        strip_key = STRIP_KEY.get(job_script)
        # lo que no viene en los parámetros (los de un envío anterior que --outdated repite), por defecto
        if strip_key and falta(strip_key):  # fulltraj, rst2pdb, rmsd
            job_params[strip_key] = {"remove_membrane": False, "strip_mask": DEFAULT_STRIP_MASK}
        if job_script in SUPER_REF_JOBS and job_params.get("SUPER_REF"):
            sr = job_params["SUPER_REF"]
            try:
                sr["ref"], sr["top"] = job_utils.resolve_super_ref(sr["ref"], sr.get("top"))
            except ValueError as e:
                self.ui.escribir_lento(f"Error: {e}")
                return
        if job_script == "cluster":
            job_params.setdefault("CLUSTERING_METHOD", CLUSTERING_CONFIG.get("method", "hieragglo"))
            job_params.setdefault("CLUSTERING_TARGET", "all")
        if job_script in FRAMES_KEY and falta(FRAMES_KEY[job_script]):  # rmsd, cluster, pca
            job_params[FRAMES_KEY[job_script]] = dict(DEFAULT_FRAMES)

        queue_config = queue_catalog[queue_id]
        entorno = entorno_job(job_config, queue_config)
        if entorno and not entorno[1]:
            self.ui.escribir_lento(f"Error: {job_script} needs the conda environment {entorno[0]}, and "
                                   f"{queue_config['name']} has none (env {entorno[0]} in [software] or in its "
                                   f"queue of the site profile, {PERFIL_SITIO})")
            return
        # Nombre del job con la carpeta de la simulación, para distinguirlos en squeue
        carpeta = proyecto.etiqueta_analisis()  # rN/prod: N1H_r2 (status.jobs_en_cola lo busca así)
        job_name = f"{self.inicial_nombre}{job_config['name_suffix']}_{carpeta}"
        ligando_mm = (job_params.get("MMGBSA") or {}).get("ligando") if job_script == "mmgbsa" else None
        if ligando_mm:  # un job por ligando: que se distingan en squeue
            job_name += "_" + re.sub(r"[^A-Za-z0-9_.-]", "_", ligando_mm.replace("#", "_"))
        n_cpus = job_params.get("N_CPUS") or cpus_defecto(job_config["n_cpus"], queue_config)
        queue_name = queue_config["name"]
        max_cpus_cola = queue_config.get("max_cpus", MAX_JOB_CPUS)
        if n_cpus > max_cpus_cola:
            self.ui.escribir_lento(
                f"Error: {queue_name} has nodes of {max_cpus_cola} CPUs and you asked for {n_cpus}. "
                f"Ask for {max_cpus_cola} or fewer, or use another queue."
            )
            return

        # el QOS lo pone submit_job.py (QOS_NAME); sin él, QOS_DEFECTO (antes el nombre de normal, armado a mano)
        qos_name = job_params.get("QOS_NAME") or nombre_qos(queue_config)

        # Con --time el planificador puede meterlo en huecos (backfill); sin él, SLURM le da el máximo de la cola
        tiempo, aviso_tiempo = tiempo_job(queue_config, job_params.get("TIME"), job_config.get("time"))
        if aviso_tiempo:
            self.ui.escribir_lento(f"Warning: {aviso_tiempo}")

        file_envia = f"envia_{job_script}.sh"
        with open(file_envia, "w") as f:
            f.write(guion_job(job_config, job_params, queue_config, job_name, qos_name, tiempo, n_cpus,
                              dependencia))

        os.chmod(file_envia, stat.S_IRWXU)
        job_id, error = proyecto.sbatch(file_envia, apuntar=False)  # lo apunta self.logger, con el usuario del menú
        if job_id is None:
            self.ui.escribir_lento("Error: failed to submit the job to the queue")
            if error:
                print(error)
            if self.logger:
                self.logger.log_job_submission(job_script, queue_name, n_cpus, success=False)
            return
        print(f"Submitted job \033[31m{job_script}\033[0m (ID {job_id}) to queue \033[31m{queue_name}\033[0m")
        if self.logger:
            self.logger.log_job_submission(job_script, queue_name, n_cpus, success=True, job_id=job_id)
        return job_id

