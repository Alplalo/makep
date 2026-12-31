#!/usr/bin/env python3
# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
makep prod: producción en bloques encadenados.

    makep prod -q gpu                       # 200 bloques del mdin, 10 por job (20 jobs afterok)
    makep prod -q gpu --blocks 300          # alargar: sigue desde el último bloque hecho (300 en total)
    makep prod -q gpu --more 40             # alargar 40 bloques más de los que hay
    makep prod -q gpu --no-submit           # solo genera mdin y sub_prod.sh
    makep prod -q gpu --analysis fulltraj rmsd sasa      # y el pipeline cuando acabe la cadena

Cada job (sub_prod.sh) mira en la carpeta el último bloque terminado (<sistema>_mdN.x, o la
serie de otro script que se esté alargando, p.ej. block_001.nc) y sigue desde ahí, así que relanzar tras un fallo o para alargar no rehace nada. Corre en
$TMPDIR del nodo, pero cada bloque se copia a la carpeta al acabar (el .rst el último:
marca el bloque como terminado) y el mdinfo se copia cada 2 min para que "makep status"
muestre el progreso. Si no queda tiempo de job para otro bloque, termina bien y el
siguiente job de la cadena continúa; si es el último job de la cadena y faltan bloques,
termina con error (así el análisis encadenado no corre sobre una trayectoria a medias).
"""

import argparse
import glob
import math
import os
import re
import shlex
import shutil
import stat
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from modulos.config import (nombre_qos, modulo_amber, limite_cola, CPUS_PROD, motor_md, mem_md,  # noqa: E402
                            cola_ejemplo, JOBS_PATH, cabecera_sbatch, purgar_modulos, colas_validas, QOS_DEFECTO,
                            QOS_ELEGIBLES, ayuda_qos, PIPELINE_JOBS, ALIAS_JOBS, PIPELINE_DEPENDE_DE, HORAS_JOB_PROD,
                            ENERGIA_ROTA_SH, segundos_tiempo, falta_cola, cola_pedida, lineas_scratch, trap_salida,
                            APUNTAR_MONITOR, PARAR_MONITOR, COLA_UNICA, PARA_SANDER_SH)
from modulos.sim_config import cargar as cargar_conf, valores_job, CONF_FILE  # noqa: E402
from modulos.cli import alias, Formato  # noqa: E402
from modulos import proyecto, flujo, planificador, rendimiento  # noqa: E402
from modulos.protocolo import (tiene_membrana, BAROSTATO_MEMBRANA, TEMPERATURA, CORTES, corte_de,  # noqa: E402
                               corte_entradas, ritmo_estimado, entorno_mdin, es_agua)
# lo que se lee de una producción en disco (la serie de bloques, sub_prod.sh, el mdin, la huella del top)
from modulos.amber_md import (SUB_PROD, JOBS_FILE, registro_de, tol_mdin, dt_mdin, temperatura_mdin,  # noqa: E402
                              serie_estandar, nombre_bloque, bloques_hechos, candidatos_restart, restart_de,
                              salida_de, trozos, detectar_serie, cambios_mdin, mdin_de_salida, huella_top,
                              huella_salida, coincide_huella, NIVELES_ARRIBA, NIVELES_ABAJO, tops_candidatos,
                              por_que_no, ns_por_bloque, segundos_salida, leer_sub)


sys.path.insert(0, JOBS_PATH)
from utils import (ficheros, es_top_stripeado, restart_desbordado, EXT_TOP, EXT_RESTART,  # noqa: E402
                   sha256_fichero as sha256, top_con_hmr, paso_amber_acabado, valor_namelist)


BLOQUES_DEFAULT = 200
# Bloques por job: sin --per-job, los que caben en unas HORAS_JOB_PROD horas (config; nunca más de 5/6 del --time de la
# cola) por lo que tarda un bloque (por_job_auto). Con 10 fijos, en la ronda 9 del cluster la cola entre jobs se llevó
# hasta el 44 % de una cadena de 200 ns (1,1-9,9 h por cadena), con jobs de 3-6 h
POR_JOB_DEFAULT = 10  # sin top ni mdin con los que estimarlo
# en el entorno del makep prod de cada réplica: el de la carpeta del proyecto ya recogió las velocidades de todas
YA_RECOGIDO = "MAKEP_SPEEDS_DONE"
MEDIDOS_MAX = 20  # los últimos bloques medidos de cada carpeta que cuentan (se lee el final de su salida)

# Estructura inicial (último paso de la equilibración), por orden de preferencia
# (cualquier extensión de restart: .rst, .rst7, .ncrst, .r)
PATRONES_INICIAL = tuple(f"*{base}{ext}" for base in flujo.FINALES_EQ for ext in EXT_RESTART)

MDIN_ESTANDAR = """#
# Production (5 ns, NVT)
#
&cntrl
      imin=0, ntx=5, irest=1,
      ntxo=2, ntpr=2500, ntwr=2500, ntwx=2500, ntwe=2500,
      cut=10.0, ioutfm=1,
      nstlim=2500000, dt=0.002,
      ntf=2, ntc=2, tol=0.00001,
      ntb=1, ntp=0,
      ntt=3, gamma_ln=1.0,
      nscm=100,
      temp0=300.0, ig=-1,
/
"""
# Con membrana, NPT semiisotrópico (en NVT el área por lípido se queda la del final de la equilibración)
MDIN_MEMBRANA = MDIN_ESTANDAR.replace("(5 ns, NVT)", "(5 ns, NPT semi-isotropic: membrane)").replace(
    "ntb=1, ntp=0,", BAROSTATO_MEMBRANA)
_RE_TEMP0 = re.compile(r"\btemp0\s*=\s*([0-9.]+)")


def mdin_estandar(membrana=False, temperatura=TEMPERATURA, hmr=False, corte=None):
    """El mdin del protocolo estándar (NVT o, con membrana, NPT semiisotrópico) a esa temperatura (K). Con un top con
    HMR, a 4 fs: los mismos 5 ns por bloque y 5 ps por frame. corte: el cut (Å), por defecto el de corte_de(membrana)
    (8 en agua, 10 con membrana)"""
    texto = MDIN_MEMBRANA if membrana else MDIN_ESTANDAR
    texto = texto.replace("cut=10.0,", f"cut={corte_de(membrana) if corte is None else corte:.1f},")
    if hmr:
        texto = (texto.replace("ntpr=2500, ntwr=2500, ntwx=2500, ntwe=2500", "ntpr=1250, ntwr=1250, ntwx=1250, ntwe=1250")
                 .replace("nstlim=2500000, dt=0.002", "nstlim=1250000, dt=0.004").replace("(5 ns, ", "(5 ns, 4 fs: HMR, "))
    return _RE_TEMP0.sub(f"temp0={float(temperatura):.1f}", texto)


def es_mdin_estandar(texto, cortes=CORTES):
    """True si el mdin es uno de los que escribe makep (mdin_estandar, a cualquier temperatura) con uno de esos cut:
    makep replicas --redo no tiene que guardar ese (lo vuelve a escribir), y sí uno cambiado a mano. Con
    el cut de la eq de su réplica (replicas.entradas_propias), uno al que solo se le cambió el cut cuenta como propio"""
    t = _RE_TEMP0.sub("temp0=T", texto)
    return any(t == _RE_TEMP0.sub("temp0=T", mdin_estandar(m, TEMPERATURA, h, c)) for m in (False, True)
               for h in (False, True) for c in cortes)


# SHAKE: el manual de Amber recomienda tol < 0,00005 Å (por defecto 0,00001). makep escribía 0,0005 hasta el
# 24/10/2026: 10 veces el máximo, y con HMR a 4 fs se nota más
TOL_MAXIMA = 0.00005


def buscar_top():
    """Top original (ruta) en esta carpeta; si no hay, en las de arriba"""
    for nivel in range(4):
        carpeta = os.path.join(*([".."] * nivel)) if nivel else "."
        tops = [f for f in ficheros(EXT_TOP, carpeta) if not es_top_stripeado(f)]
        if tops:
            return os.path.normpath(tops[0])
    return None


def traer_top(ruta):
    """Copia aquí el top si está en otra carpeta (fulltraj y los análisis lo buscan en la carpeta); su nombre.
    None si aquí ya hay otro fichero distinto con ese nombre (no se pisa)"""
    nombre = os.path.basename(ruta)
    if os.path.normpath(ruta) != nombre:
        if os.path.exists(nombre) and sha256(nombre) != sha256(ruta):
            print(f"There is already a {nombre} here that differs from {ruta}: not overwriting it. "
                  "Rename the one here or pass --top.")
            return None
        if os.path.exists(nombre):
            return nombre
        shutil.copy2(ruta, nombre)
        print(f"Copied {ruta} here (fulltraj and the analyses need it in this folder)")
    return nombre


def buscar_inicial():
    """.rst del final de la equilibración: en esta carpeta, en ../eq (réplica: rN/eq y rN/prod) o hasta 3 niveles
    por encima"""
    carpetas = ["."] + ([os.path.join("..", "eq")] if os.path.basename(os.path.realpath(".")) == "prod" else []) \
        + [os.path.join(*([".."] * nivel)) for nivel in range(1, 4)]
    for carpeta in carpetas:
        for patron in PATRONES_INICIAL:
            encontrados = sorted(glob.glob(os.path.join(carpeta, patron)))
            if encontrados:
                return os.path.normpath(encontrados[0])
    return None


def ultimo_registro():
    """Campos (clave=valor) de la última línea de prod_blocks.txt (o prod_bloques.txt), o {}"""
    try:
        with open(registro_de()) as f:
            lineas = [l for l in f if "sha256_top=" in l]
    except OSError:
        return {}
    return dict(c.split("=", 1) for c in lineas[-1].split() if "=" in c) if lineas else {}


def buscar_fichero_arriba(nombre_fichero):
    """Fichero en esta carpeta o hasta 3 niveles por encima (ruta), o None"""
    for nivel in range(4):
        ruta = os.path.join(*([".."] * nivel), os.path.basename(nombre_fichero)) if nivel \
            else os.path.basename(nombre_fichero)
        if os.path.isfile(ruta):
            return ruta
    return None


def carpeta_eq_propia():
    """La equilibración de esta réplica (rN/eq; en una de antes con todo junto, rN), o None fuera de una réplica"""
    d = proyecto.lugar(".")
    return proyecto.partes_replica(d["replica"])[0] if d["replica"] else None


def carpetas_hermanas():
    """Las producciones de las otras réplicas de la misma carpeta (rN/prod, rutas reales), o [] fuera de una réplica"""
    d = proyecto.lugar(".")
    if not d["replica"]:
        return []
    real = os.path.realpath(".")
    return [p for _, reps in proyecto.replicas_desde(os.path.dirname(d["replica"])) for _, p in reps
            if os.path.isdir(p) and os.path.realpath(p) != real]


def bloques_medidos(serie, sha_top, sha_mdin, nodos, carpetas):
    """Lo que tardó cada bloque de makep prod de esas carpetas (Total wall time de su salida, s) hecho con este top y
    este mdin (sha256 de prod_blocks.txt) en un nodo de la cola (nodos: rendimiento.nodos_cola, None cualquiera): los
    últimos MEDIDOS_MAX de cada carpeta. Otro mdin (otro cut, HMR) u otra GPU (gpu2 frente a gpu1) tardan otra
    cosa"""
    medidos = []
    for carpeta in carpetas:
        try:
            with open(registro_de(carpeta)) as f:
                lineas = [l for l in f if "sha256_top=" in l]
        except OSError:
            continue
        cuenta = 0
        for linea in reversed(lineas):
            c = dict(p.split("=", 1) for p in linea.split() if "=" in p)
            if c.get("sha256_top") != sha_top or c.get("sha256_mdin") != sha_mdin \
                    or (nodos is not None and c.get("nodo") not in nodos) or not c.get("bloque", "").isdigit():
                continue
            s = segundos_salida(os.path.join(carpeta, nombre_bloque(serie, int(c["bloque"]), serie["ext_out"])))
            if s:
                medidos.append(s)
                cuenta += 1
                if cuenta >= MEDIDOS_MAX:
                    break
    return medidos


def segundos_bloque(top, texto_mdin, medidos, membrana=None, factor=1.0, de_donde=None):
    """(s que tarda un bloque, de dónde sale) o (None, None): el más lento de los medidos o, sin ninguno, por los
    átomos y los pasos (ritmo_estimado, la regla de makep; membrana, si ya se sabe) a la velocidad de la cola (factor,
    de rendimiento.factor_cola, y de_donde, de dónde sale: None, la regla). factor None: no se sabe (en CPUs, sin
    bloques medidos en sus nodos)"""
    if medidos:
        return max(medidos), f"the slowest of {len(medidos)} measured in this queue"
    if not factor:
        return None, None
    from utils import top_num_atoms
    natom, nstlim = top_num_atoms(top), valor_namelist(texto_mdin, "nstlim", entero=True)
    if not natom or not nstlim or nstlim <= 0:
        return None, None
    velocidad = f" and the speed of the queue (x{factor:.2f}: {de_donde})" if de_donde else ""
    return (natom * nstlim / ritmo_estimado(top, texto_mdin, natom, membrana) / factor,
            f"estimated from its {natom} atoms{velocidad} until some blocks are measured")


def por_job_auto(s_bloque, limite):
    """Bloques por job que caben en HORAS_JOB_PROD horas sin pasar de 5/6 del --time (limite, s); POR_JOB_DEFAULT si no
    se sabe lo que tarda un bloque"""
    if not s_bloque:
        return POR_JOB_DEFAULT
    return max(1, int(min(HORAS_JOB_PROD * 3600, limite * 5 / 6) // s_bloque))


def etiqueta_prod(nombre, antigua=False):
    """<sistema>_prod, o <sistema>_<rN>_prod en una réplica (makep replicas: rN o rN/prod) y <sistema>_<estado>_<rN>_prod
    en una de un estado (proyecto.etiqueta_replica): que se distingan en squeue. antigua: el de antes, sin el estado
    (para reconocer las cadenas enviadas con él)"""
    real = os.path.realpath(".")
    carpeta = os.path.basename(real)
    if carpeta == "prod" and re.fullmatch(r"r\d+", os.path.basename(os.path.dirname(real))):
        carpeta = os.path.basename(os.path.dirname(real))
    if not re.fullmatch(r"r\d+", carpeta):
        return f"{nombre}_prod"
    return f"{nombre}_{carpeta if antigua else proyecto.etiqueta_replica('.') or carpeta}_prod"


def jobs_prod_activos(nombre):
    """
    Jobs de producción de esta carpeta en cola o corriendo (para no lanzar dos cadenas).
    Por el nombre completo (<u>_<sistema>_prod): los análisis enviados desde una carpeta
    "prod" también acaban en _prod (g_f_prod) y no cuentan.
    """
    aqui = os.path.realpath(os.getcwd())
    return [i for i, nom, carpeta in proyecto.squeue("%i|%j|%Z", estricto=True)
            if (nom.endswith(f"_{etiqueta_prod(nombre)}") or nom.endswith(f"_{etiqueta_prod(nombre, True)}"))
            and carpeta == aqui]


def resumen_cola(queue_config, qos_name):
    """La cola del envío en el mensaje de makep prod: la partición, el QOS (si la cola lo pide), el --time y, si no
    es pmemd.cuda, el md_engine con sus CPUs"""
    motor = motor_md(queue_config)
    return (f"{queue_config['name']}, " + (f"qos {qos_name}, " if qos_name else "")
            + f"--time={limite_cola(queue_config)}"
            + ("" if motor["gpu"] else f", {motor['programa']} on {motor['procesos']} CPU"
               + ("s" if motor["procesos"] > 1 else "")))


# Una producción a la vez en la carpeta, en el nodo: dos jobs calculaban el bloque N+1 con semillas distintas y
# copiaban .x, .o y .rst uno encima del otro. @VIVOS@ es la orden que da los ids en cola o corriendo, y @COLA@ su nombre
RESERVA_SH = r"""
# One production at a time in this folder: while a job runs it has the folder @DIR@ with its job id inside, and it
# removes it at the end. If another job that is still in the queue has it, this one stops before touching any file (two
# jobs would write the same block over each other). If that job is gone (a node that died), this one takes it over
EN_MARCHA="$WORK_DIR/@DIR@"
soltar_carpeta() {  # only the one of this job
    [[ -n "$SLURM_JOB_ID" && "$(cat "$EN_MARCHA/job" 2>/dev/null)" == "$SLURM_JOB_ID" ]] && rm -rf "$EN_MARCHA"
}
apuntar_job() {  # only if no other job has written its id (noclobber: the file is made or it fails)
    (
        trap '' TERM INT HUP
        set -o noclobber
        { echo "$SLURM_JOB_ID" || rm -f "$EN_MARCHA/job"; } > "$EN_MARCHA/job"  # (disk full: no empty file is left)
    ) 2>/dev/null
    [[ "$(cat "$EN_MARCHA/job" 2>/dev/null)" == "$SLURM_JOB_ID" ]]
}
hacer_carpeta() {  # the only way to have the folder: 0 if this job made it, with its id inside
    local senal="" rc=1
    # A signal (makep cancel, the time limit) waits until the id is written. Before that, the trap of the exit cannot
    # tell that the folder is of this job and would leave it
    trap 'senal=1' TERM INT HUP
    if ( trap '' TERM INT HUP; exec mkdir "$EN_MARCHA" ) 2>/dev/null; then
        if apuntar_job; then rc=0; else rmdir "$EN_MARCHA" 2>/dev/null; fi
    fi
    trap - TERM INT HUP
    [[ -n "$senal" ]] && exit 143
    return $rc
}
tomar_carpeta() {
    local otro vivos i f id vistos ids muerto="" mio="$EN_MARCHA/stale.$SLURM_JOB_ID"
    for i in 1 2 3 4 5; do
        if hacer_carpeta; then
            [[ -n "$muerto" ]] && echo "Taking over the folder: job $muerto (@DIR@) is not in the queue any more"
            return 0
        fi
        if [[ ! -d "$EN_MARCHA" ]]; then  # just released, or it cannot be made
            sleep 1
            continue
        fi
        otro=$(cat "$EN_MARCHA/job" 2>/dev/null)
        if [[ -z "$otro" ]]; then  # just made: its job id takes a moment (more on the NFS)
            sleep 10
            otro=$(cat "$EN_MARCHA/job" 2>/dev/null)
        fi
        [[ -n "$otro" && "$otro" == "$SLURM_JOB_ID" ]] && return 0  # this job, requeued by SLURM
        # stale.<job>: the file that another job renamed (below) and is checking now. Its id and the one inside count
        vistos=() ids=("$otro")
        for f in "$EN_MARCHA"/stale.*; do
            [[ -e "$f" ]] && vistos+=("$f") && ids+=("${f##*.}" $(cat "$f" 2>/dev/null))
        done
        if ! vivos=$(@VIVOS@ 2>/dev/null); then
            echo "ERROR: @DIR@ says that job ${otro:-?} is running a production in this folder, and @COLA@ did not"
            echo "       answer, so it cannot be checked. This job stops and no file was touched: run makep prod again"
            return 1
        fi
        for id in "${ids[@]}"; do
            [[ "$id" == "$SLURM_JOB_ID" ]] && continue
            if [[ -n "$id" && " ${vivos//[[:space:]]/ } " == *" $id "* ]]; then
                echo "ERROR: job $id is running a production in this folder (@DIR@) and it is still in the queue."
                echo "       Two at once would write over each other: this job stops and no file was touched"
                return 1
            fi
        done
        # It is of a job that is gone: its files are removed and, if nothing else is inside (rmdir), the folder. Then
        # this job makes its own, as any other one that is trying at the same time: only one mkdir works
        if [[ -n "$otro" || -e "$EN_MARCHA/job" ]]; then
            mv -T "$EN_MARCHA/job" "$mio" 2>/dev/null || continue
            if [[ "$(cat "$mio" 2>/dev/null)" != "$otro" ]]; then  # another job had already taken it over
                mv -T "$mio" "$EN_MARCHA/job"
                continue
            fi
            rm -f "$mio"
        fi
        rm -f "${vistos[@]}"
        rmdir "$EN_MARCHA" 2>/dev/null && muerto=${otro:-?}
    done
    echo "ERROR: cannot have $EN_MARCHA (another job took it just now, permissions or disk quota)."
    echo "       This job stops and no file was touched"
    return 1
}
"""


def reserva_sh():
    """Las líneas de RESERVA_SH y su trap (el de después, con la copia del último bloque, la suelta también). Los jobs
    vivos, los de squeue (de todos los usuarios y particiones); en el modo local no hay squeue, y son los de la cola de
    este ordenador (cola_local.py --ids: los que esperan o corren)"""
    local = planificador.local()
    if local:
        vivos = f"{shlex.quote(sys.executable)} -E {shlex.quote(os.path.abspath(local.__file__))} --ids"
    else:
        vivos = "timeout 60 squeue -a -h -o %i"
    texto = RESERVA_SH.strip("\n").replace("@VIVOS@", vivos).replace("@DIR@", proyecto.EN_MARCHA) \
        .replace("@COLA@", "the local queue" if local else "squeue")
    return f"{texto}\n{trap_salida('soltar_carpeta')}\ntomar_carpeta || exit 1"


def escribir_sub(nombre, serie, top, inicial, total, por_job, queue_config, qos_name, inicial_usuario):
    registro = os.path.basename(registro_de())
    limite = limite_cola(queue_config)
    amber = modulo_amber(queue_config)
    motor = motor_md(queue_config)
    # con la GPU (o en una CPU), una CPU más para la copia de cada bloque; con mpirun, sus procesos
    cabecera = cabecera_sbatch(f"{inicial_usuario}_{etiqueta_prod(nombre)}", "prod_%j.out", "prod_%j.err",
                               queue_config, qos_name, limite, tareas=motor["procesos"],
                               cpus_por_tarea=1 if motor["procesos"] > 1 else CPUS_PROD,
                               mem_gb=mem_md(motor, queue_config), gpu=motor["gpu"])
    sander = motor["programa"].startswith("sander")
    # sander: la copia del mdin sin la &end de la entrada de grupos (config.PARA_SANDER_SH)
    para_sander = (PARA_SANDER_SH + "para_sander mdin .mdin.sander || exit 1\n") if sander else ""
    entrada = ".mdin.sander" if sander else "mdin"
    bases = ['"${PREFIJO}${num}"'] + (['"${PREFIJO}${ultimo}"'] if serie["ancho"] > 1 else []) \
        + (['"md${ultimo}"'] if serie["prefijo"].endswith("_md") else [])
    candidatos = " ".join(f"{b}{ext}" for b in bases for ext in EXT_RESTART)
    guion = f"""{cabecera}
# Production in blocks (generated by makep prod). Each job runs up to POR_JOB blocks
# from the last one finished in the folder. If there is no time left for another one, it ends
# cleanly and the next job of the chain continues. Resubmitting (makep prod) picks up where it stopped.
name={nombre}
PREFIJO="{serie['prefijo']}"
ANCHO={serie['ancho']}
EXT_X="{serie['ext_x']}"
EXT_RST="{serie['ext_rst']}"
EXT_OUT="{serie['ext_out']}"
TOP={top}
INICIAL="{inicial}"
TOTAL={total}
POR_JOB={por_job}
LIMITE_S={segundos_tiempo(limite)}

source /etc/profile
{purgar_modulos(queue_config)}
{amber}
export OMP_NUM_THREADS=1

INICIO=$(date +%s)
WORK_DIR=${{SLURM_SUBMIT_DIR}}
{lineas_scratch()}
cd "$WORK_DIR" || exit 1
{reserva_sh()}
ln -sf "prod_${{SLURM_JOB_ID}}.out" prod.out
ln -sf "prod_${{SLURM_JOB_ID}}.err" prod.err

# Last block done: the highest N with ${{PREFIJO}}N${{EXT_X}} (what fulltraj concatenates)
bloque() {{ printf "%s%0${{ANCHO}}d%s" "$PREFIJO" "$1" "$2"; }}
ultimo=0
for f in "$PREFIJO"*"$EXT_X"; do
    n=${{f#"$PREFIJO"}}; n=${{n%"$EXT_X"}}
    [[ "$n" =~ ^[0-9]+$ && -s "$f" ]] && (( 10#$n > ultimo )) && ultimo=$((10#$n))
done
if (( ultimo >= TOTAL )); then
    echo "All $TOTAL blocks are done: nothing to do"
    exit 0
fi
previo=""
num=$(printf "%0${{ANCHO}}d" "$ultimo")
if (( ultimo == 0 )); then
    previo="$INICIAL"
else
    for f in {candidatos}; do
        [[ -s "$f" ]] && {{ previo="$f"; break; }}
    done
fi
if [[ -z "$previo" || ! -s "$previo" ]]; then
    echo "ERROR: cannot find the restart to continue from (block $ultimo). Stopping so that no block is overwritten"
    exit 1
fi

# Registry: the top/mdin/restart used by each block (sha256), to always know what it was run with
SHA_TOP=$(sha256sum "$TOP" | cut -d' ' -f1)
SHA_MDIN=$(sha256sum mdin | cut -d' ' -f1)
[[ -s {registro} ]] || echo "# makep prod: one block per line (sha256 of top, mdin and starting restart)" > {registro}
cp "$TOP" mdin "$SCRATCH_DIR"/ || exit 1
# the restraint files a mdin of the user reads (nmropt=1, DISANG=...): without them every block failed. In the
# scratch folder at the same relative path (DISANG=restraints/k10.list), an absolute one is read from where it is,
# and one outside this folder (../restraints/k10.list) too, with its absolute path in the mdin of the scratch folder
# (copied to $SCRATCH_DIR/../ it went outside the scratch folder)
for f in $(sed -n 's/^[[:space:]]*DISANG[[:space:]]*=[[:space:]]*\\([^[:space:],]*\\).*/\\1/p' mdin); do
    [[ $f == /* ]] && continue
    if [[ $f == ../* || $f == */../* ]]; then
        abs=$(realpath "$f") || exit 1
        sed -i "s#^\\([[:space:]]*DISANG[[:space:]]*=[[:space:]]*\\)$f#\\1$abs#" "$SCRATCH_DIR/mdin" || exit 1
        continue
    fi
    mkdir -p "$SCRATCH_DIR/$(dirname "$f")" && cp "$f" "$SCRATCH_DIR/$f" || exit 1
done
PARTIDA=$(basename "$previo")
cp "$previo" "$SCRATCH_DIR/partida.rst" || exit 1
cd "$SCRATCH_DIR" || exit 1
previo=partida.rst
{para_sander}# Text restart (ntxo=1) with overflowed fields (****): pmemd cannot read it ("could not understand line N")
if [[ "$(head -c 3 "$previo")" != CDF ]] && n=$(grep -n -m1 '[*][*][*][*]' "$previo"); then
    echo "ERROR: $PARTIDA has overflowed coordinates (line ${{n%%:*}}: they do not fit in the text format, ntxo=1)."
    echo "       Repeat the step that wrote it with ntxo=2 (NetCDF restart)"
    exit 1
fi

# mdinfo to the folder every 2 min: makep status reads it to show the progress
( while sleep 120; do [[ -f mdinfo ]] && cp -f mdinfo "$WORK_DIR/mdinfo"; done ) >/dev/null 2>&1 &
{APUNTAR_MONITOR}

# Each finished block is copied to the folder in the background while the GPU runs the next one (writing to the NFS
# takes minutes: in round 9 of the cluster, 85 s per block of 0.6 GB with the GPU idle). One copy at a time and in
# order, on the second CPU of the job (pmemd.cuda keeps one busy) and with low priority. The restart is copied last: its
# presence in the folder marks the block as finished, and only then its line goes to the registry
COPIA=""
esperar_copia() {{
    [[ -z "$COPIA" ]] && return 0
    wait "$COPIA"
    local rc=$?
    COPIA=""
    return $rc
}}
copiar_bloque() {{  # n x out rst starting_restart its_sha256
    local t=$(date +%s) semilla motor gpu
    if ! nice -n 19 rsync -a "$2" "$3" "$WORK_DIR/" || ! nice -n 19 rsync -a "$4" "$WORK_DIR/"; then
        echo "ERROR copying block $1 to $WORK_DIR"
        return 1
    fi
    # La semilla de este bloque (ig=-1: Amber la toma del reloj y la escribe en su salida), el programa con su versión
    # y la GPU: para rehacer o explicar un bloque (antes no se apuntaban). Y el md_engine de la cola con sus procesos:
    # la velocidad de cada nodo (rendimiento.py, makep site speeds)
    semilla=$(grep -m1 -o 'random seed to *-*[0-9]*' "$3" | grep -o -- '-*[0-9]*$')
    motor=$(grep -m1 -oE 'Amber +[0-9.]+ +(PMEMD|SANDER)' "$3" | awk '{{print tolower($3) "_" $2}}')
    gpu=$(grep -m1 'CUDA Device Name:' "$3" | sed 's/.*Name: *//; s/ *$//; s/ /_/g')
    echo "$(date '+%Y-%m-%d %H:%M') bloque=$1 job=$SLURM_JOB_ID nodo=$SLURMD_NODENAME top=$TOP" \\
        "sha256_top=$SHA_TOP sha256_mdin=$SHA_MDIN partida=$5" \\
        "sha256_partida=$6${{semilla:+ ig=$semilla}}${{motor:+ motor=$motor}}${{gpu:+ gpu=$gpu}}" \\
        "programa={motor['programa']} procesos={motor['procesos']}" >> "$WORK_DIR/{registro}"
    t=$(( $(date +%s) - t ))
    echo "$t" > copia.dur
    echo "  block $1 copied to the folder in $((t / 60))m $((t % 60))s"
    rm -f "$2"
}}
# On any exit, the copy that is running ends first (a block that failed on the GPU does not lose the one before), and
# then the folder is free for another job
{trap_salida(PARAR_MONITOR + '; esperar_copia; soltar_carpeta')}
# A block that blew up: pmemd.cuda can end with 0 and write its restart, and the next block would start from it
{ENERGIA_ROTA_SH}
max_dur=0
max_copia=0
for (( i = 0; i < POR_JOB; i++ )); do
    n=$((ultimo + 1))
    (( n > TOTAL )) && break
    x=$(bloque $n "$EXT_X"); rst=$(bloque $n "$EXT_RST"); out=$(bloque $n "$EXT_OUT")
    if [[ -e "$WORK_DIR/$x" || -e "$WORK_DIR/$rst" ]]; then
        echo "ERROR: $x or $rst already exists in the folder: not overwriting it"
        exit 1
    fi
    # time for this block and for its copy, the last one of the job
    restante=$(( LIMITE_S - ($(date +%s) - INICIO) ))
    if (( max_dur > 0 && restante < (max_dur + max_copia) * 11 / 10 + 300 )); then
        echo "$((restante / 60)) min of job left and a block takes ~$((max_dur / 60)) min: the next job continues"
        break
    fi
    t0=$(date +%s)
    sha_previo=$(sha256sum "$previo" | cut -d' ' -f1)
    echo "bloque=$n inicio=$t0 job=$SLURM_JOB_ID nodo=$SLURMD_NODENAME total=$TOTAL" > "$WORK_DIR/prod.info"
    echo "$(date '+%d/%m %H:%M') block $n/$TOTAL on $SLURMD_NODENAME"
    rm -f mdinfo
    {motor['orden']} -O -i {entrada} -o "$out" -p "$TOP" -c "$previo" -r "$rst" -x "$x" -inf mdinfo
    rc=$?
    if (( rc != 0 )) || [[ ! -s "$rst" ]]; then
        cp -f "$out" "$WORK_DIR/" 2>/dev/null
        echo "ERROR in block $n ({motor['programa']} rc=$rc): see $out"  # status.error_amber looks for "see <output>"
        exit 1
    fi
    if energia_rota "$out"; then  # not kept, and the chain stops at the last good block
        cp -f "$out" "$WORK_DIR/" 2>/dev/null
        echo "ERROR in block $n: NaN or overflowed (****) temperature or energies, the run blew up: see $out"
        exit 1
    fi
    dur=$(( $(date +%s) - t0 ))
    (( dur > max_dur )) && max_dur=$dur
    echo "  finished in $((dur / 3600))h $((dur % 3600 / 60))m"
    cp -f mdinfo "$WORK_DIR/mdinfo" 2>/dev/null
    # The copy of the block before has to have ended well before this one starts (the folder keeps them in order)
    esperar_copia || exit 1
    c=$(cat copia.dur 2>/dev/null)
    [[ "$c" =~ ^[0-9]+$ ]] && (( c > max_copia )) && max_copia=$c
    rm -f "$previo"  # the restart this block started from: already in the folder
    copiar_bloque "$n" "$x" "$out" "$rst" "$PARTIDA" "$sha_previo" &
    COPIA=$!
    PARTIDA="$rst"
    previo="$rst"
    ultimo=$n
done
esperar_copia || exit 1
echo "fin=$(date +%s) ultimo=$ultimo job=$SLURM_JOB_ID total=$TOTAL" > "$WORK_DIR/prod.info"
# Last job of the chain and the total not reached: error, so that the chained analysis
# (--analysis) does not start on an incomplete trajectory
if (( ultimo < TOTAL )) && [[ "$(tail -n 1 "$WORK_DIR/{JOBS_FILE}" 2>/dev/null)" == "$SLURM_JOB_ID" ]]; then
    echo "ERROR: the chain ended with $((TOTAL - ultimo)) blocks left: run makep prod again to continue"
    exit 1
fi
"""
    with open(SUB_PROD, "w") as f:
        f.write(guion)
    os.chmod(SUB_PROD, stat.S_IRWXU | stat.S_IRGRP | stat.S_IXGRP)


def estimar_disco(top, texto_mdin, bloques, carpeta="."):
    """(GB que escriben esos bloques en la carpeta, GB libres en ella) o None si no se sabe: las trayectorias NetCDF
    (float32, 12 bytes por átomo y frame: nstlim / ntwx frames por bloque) y un restart por bloque (coordenadas y
    velocidades en double). Antes nada lo decía antes de enviar: solo el 'disk quota?' de después del fallo"""
    from utils import top_num_atoms
    try:
        natom = top_num_atoms(top)
        st = os.statvfs(carpeta)
    except (OSError, ValueError, AttributeError):
        return None
    nstlim = valor_namelist(texto_mdin, "nstlim", entero=True) or 0
    ntwx = valor_namelist(texto_mdin, "ntwx", entero=True) or 0
    if not natom:
        return None
    frames = nstlim // ntwx if ntwx > 0 else 0
    gb = bloques * natom * (frames * 12 + 48) / 1e9
    return gb, st.f_bavail * st.f_frsize / 1e9


def enviar_cadena(n_jobs, after=None):
    """sbatch del mismo sub_prod.sh n_jobs veces, cada uno afterok del anterior"""
    ids = []
    previo = after
    for _ in range(n_jobs):
        job, error = proyecto.sbatch(SUB_PROD, previo)
        if job is None:
            print(f"sbatch error: {error}")
            break
        previo = job
        ids.append(previo)
    return ids


def create_parser(conf=None):
    parser = argparse.ArgumentParser(
        prog="makep prod", formatter_class=Formato,
        description="Production in chained blocks (pmemd.cuda on 1 GPU, or the md_engine of the queue in the site "
                    "profile). "
                    "It always continues from the last finished block in the folder.",
    )
    parser.add_argument("--queue", "-q", default=COLA_UNICA, help="Queue: " + colas_validas())
    parser.add_argument("--qos", choices=QOS_ELEGIBLES, default=QOS_DEFECTO,
                        help=ayuda_qos("'qos =' in makep.conf, or "))
    parser.add_argument("--blocks", *alias("--bloques"), type=int, default=BLOQUES_DEFAULT,
                        help=f"Total number of blocks of the run (default {BLOQUES_DEFAULT})")
    parser.add_argument("--more", *alias("--mas"), type=int, default=None, metavar="N",
                        help="Extend by N more blocks on top of the existing ones "
                             "(instead of giving the total with --blocks)")
    parser.add_argument("--per-job", *alias("--por-job"), type=int, default=None, metavar="N",
                        help=f"Blocks per job (default: the ones that fit in about {HORAS_JOB_PROD} h, by how long a "
                             "block took in this queue or, with none done, by the atoms. A job does fewer if they do "
                             "not fit in its time limit)")
    parser.add_argument("--top", default=None, metavar="FILE",
                        help="Topology (default: the one in this folder or above. When extending, the one that "
                             "matches the output of the last block)")
    parser.add_argument("--rst", default=None,
                        help="Starting structure of block 1 (default: the restart of the end of the equilibration, "
                             "*eq_press or *eq_6 with any restart extension, here, in ../eq or up to three folders "
                             "above)")
    parser.add_argument("--after", default=None, metavar="JOBID", help="Start when this job finishes successfully")
    parser.add_argument("--analysis", *alias("--analisis"), nargs="+", default=None, metavar="JOB",
                        help="When the chain ends, submit the pipeline with these jobs "
                             f"({' '.join(PIPELINE_JOBS)}). fulltraj is added if one of them uses the full trajectory. "
                             "'-' = none (overrides makep.conf)")
    parser.add_argument("--temperature", type=float, default=None, metavar="K",
                        help=f"Temperature of a new mdin (default {TEMPERATURA:g} K, or temperature = in makep.conf). "
                             "With an mdin in the folder, it must say the same")
    parser.add_argument("--no-submit", *alias("--no-enviar"), action="store_true",
                        help="Only write mdin and sub_prod.sh")
    parser.add_argument("--changed-mdin", action="store_true",
                        help="Go on although the mdin changes the protocol of the blocks already done (dt, cut, "
                             "temperature, thermostat, barostat, frames...): one run would mix two protocols")
    flujo.anadir_opciones(parser, "prod")  # --ignore-eq-check
    parser.add_argument("--replicas", nargs="+", default=None, metavar="rN",
                        help="From the project folder, where it runs in every replica (rN/prod): only these ones, "
                             "e.g. r1 r3 (default: all)")
    parser.add_argument("--state", nargs="+", default=None,
                        help="From the project folder: only the replicas of these states of system.conf")
    if conf:
        destinos = {a.dest for a in parser._actions}
        parser.set_defaults(**{k: v for k, v in valores_job(conf, "prod").items() if k in destinos})
    return parser


def jobs_analisis(pedidos):
    """--analisis/makep.conf -> jobs del pipeline en orden, con fulltraj si alguno la usa (la trayectoria cambia: los
    que leen los trozos, ligand, metals, membrane, no la necesitan); ValueError si hay alguno desconocido"""
    jobs = [ALIAS_JOBS.get(j, j) for p in pedidos for j in p.replace(",", " ").split()]
    malos = [j for j in jobs if j not in PIPELINE_JOBS]
    if malos:
        raise ValueError(f"unknown jobs in --analysis: {', '.join(malos)} (valid: {' '.join(PIPELINE_JOBS)})")

    def usa_completa(job):
        vistos = set()
        while job and job not in vistos:
            vistos.add(job)
            job = PIPELINE_DEPENDE_DE.get(job)
            if job == "fulltraj":
                return True
        return False
    if any(usa_completa(j) for j in jobs):
        jobs.append("fulltraj")
    return [j for j in PIPELINE_JOBS if j in jobs]


def enviar_analisis(jobs, queue, qos, after):
    """makep pipeline --after <último job de la cadena>; True si se ha enviado"""
    con_qos = ["--qos", qos] if qos else []  # sin QOS en el perfil, ninguno (antes "--qos None")
    cmd = [sys.executable, os.path.join(os.path.dirname(os.path.abspath(__file__)), "submit_job.py"),
           "pipeline", "--queue", str(queue), *con_qos, "--jobs", *jobs, "--after", after]
    print(f"\nAnalysis when the chain ends: makep pipeline -q {queue} {''.join(x + ' ' for x in con_qos)}"
          f"--jobs \"{' '.join(jobs)}\" --after {after}")
    return subprocess.run(cmd).returncode == 0


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    conf = cargar_conf()
    args = create_parser(conf).parse_args(argv)
    blocks_dados = any(a.split("=")[0] in ("--blocks", "--bloques") for a in argv)

    # Dentro de un proyecto: la producción va en rN/prod. Desde la carpeta del proyecto (o la de un estado), en todas
    d = proyecto.lugar(".")
    if not os.environ.get("MAKEP_REPLICA"):
        if d["tipo"] in ("build", "min", "eq"):
            print(proyecto.aqui_no(d, "prod"))
            return 1
        if d["tipo"] == "replica":
            return proyecto.en_su_produccion(os.path.abspath(__file__), argv, d, "prod")
        if d["tipo"] in ("raiz", "estado") and not trozos():
            # sin -q, vale la de makep.conf de cada réplica (como makep pipeline desde la raíz): antes la pedía aunque
            # todas la tuvieran
            sin = [os.path.relpath(p) for _, reps in proyecto.replicas_desde(".") for _, p in reps
                   if os.path.isdir(p)
                   and not valores_job(cargar_conf(os.path.join(p, CONF_FILE)), "prod").get("queue")]
            if not args.queue and sin:
                print(falta_cola("prod", sin))
                return 1
            # los bloques acabados de todas al fichero de velocidades, aquí y una vez: si otro makep lo tiene, la orden
            # espera como la de una réplica, y no lo de cada una
            rendimiento.recoger([p for _, reps in proyecto.replicas_desde(".") for _, p in reps])
            os.environ[YA_RECOGIDO] = "1"
            try:
                return proyecto.en_cada_replica(os.path.abspath(__file__), argv, args, "prod")
            finally:
                del os.environ[YA_RECOGIDO]
    if args.replicas or args.state:
        print("--replicas and --state are for the project folder (or the one with r1, r2...)")
        return 1

    queue_config, error = cola_pedida(args.queue, "prod")
    if error:
        print(error)
        return 1
    if args.blocks < 1 or args.per_job is not None and args.per_job < 1 or (args.more is not None and args.more < 1):
        print("--blocks, --more and --per-job must be >= 1")
        return 1

    analisis = None
    if args.analysis and args.analysis != ["-"]:
        try:
            analisis = jobs_analisis(args.analysis)
        except ValueError as e:
            print(e)
            return 1

    # (también con --no-submit: escribe el mdin y el sub_prod.sh que otro makep podría estar enviando)
    return proyecto.con_cerrojo(".", lambda: preparar_y_enviar(args, queue_config, analisis, blocks_dados))


def preparar_y_enviar(args, queue_config, analisis, blocks_dados):
    """makep prod en esta carpeta, con su cerrojo (proyecto.cerrojo): mirar los bloques hechos y la cola, escribir el
    mdin y sub_prod.sh, y enviar la cadena. Dos a la vez no envían dos cadenas"""
    if args.top and not os.path.isfile(args.top):
        print(f"{args.top} does not exist")
        return 1
    top = os.path.normpath(args.top) if args.top else buscar_top()
    if not top:
        print("No topology (.top/.parm7) here or in the folders above")
        return 1
    nombre = os.path.splitext(os.path.basename(top))[0]

    # Seguridad: nunca empezar donde hay trayectorias que no se reconocen como una serie de bloques
    serie, ajenos = detectar_serie(nombre)
    if serie is None:
        print(f"Some trajectories have names that do not follow the series of the rest: {', '.join(ajenos[:5])}"
              + (" ..." if len(ajenos) > 5 else ""))
        print("Nothing is submitted, so they are not overwritten. makep prod continues a series of blocks")
        print(f"with the same name and a number ({nombre}_md1.x, {nombre}_md2.x... or block_001.nc, "
              "block_002.nc...): move the others away.")
        return 1
    hechos = bloques_hechos(serie)
    ultimo = hechos[-1] if hechos else 0
    ajena = serie["prefijo"] != serie_estandar(nombre)["prefijo"]
    if ultimo:
        if not restart_de(serie, ultimo):
            print(f"Last block done: {nombre_bloque(serie, ultimo, serie['ext_x'])}, but its restart is missing "
                  f"(tried {', '.join(candidatos_restart(serie, ultimo)[:4])}...).")
            print("Nothing is submitted.")
            return 1
    if ajena:
        print(f"Blocks from another protocol: {nombre_bloque(serie, hechos[0], serie['ext_x'])} ... "
              f"{nombre_bloque(serie, ultimo, serie['ext_x'])}. Continuing with the same names "
              f"({nombre_bloque(serie, ultimo + 1, serie['ext_x'])}, {serie['ext_rst']}, {serie['ext_out']})")
    salida = salida_de(serie, ultimo) if ultimo else None
    mdin_previo, top_previo = mdin_de_salida(salida) if salida else (None, None)
    # El top con el que se hicieron los bloques, por su huella (fecha del %VERSION y punteros que Amber copia en
    # la salida), no por el nombre: el otro script pudo llamarlo distinto (system.parm7 en el scratch)
    h_salida = huella_salida(salida) if salida else None
    if h_salida:
        candidatos = [top] if args.top else tops_candidatos(top_previo)
        if top_previo and not args.top and os.path.isfile(top_previo):  # PARM con ruta (relativa o absoluta)
            candidatos.insert(0, os.path.normpath(top_previo))
        huellas = {t: huella_top(t) for t in candidatos}
        buenos = [t for t in candidatos if coincide_huella(huellas[t], h_salida)]
        p = h_salida["punteros"]
        descripcion = (f"{top_previo or '?'}: {p['NATOM']} atoms" + (f", {p['NRES']} residues" if "NRES" in p else "")
                       + (f", date {h_salida['fecha']}" if h_salida["fecha"] else ""))
        if ajena and buenos:
            top = buenos[0]
            nombre = os.path.splitext(os.path.basename(top))[0]
        if not buenos or os.path.normpath(top) not in buenos:
            print(f"The topology {top} is not the one {salida} used ({descripcion})"
                  + (f". The one that matches: {buenos[0]}" if buenos else "" if args.top else
                     f". None matches here, in the {NIVELES_ARRIBA} folders above or in their "
                     f"subfolders ({NIVELES_ABAJO} levels)") + ".")
            if not buenos:
                for t in candidatos[:8]:
                    print(f"  {t}: {por_que_no(huellas[t], h_salida)}")
                if len(candidatos) > 8:
                    print(f"  ... and {len(candidatos) - 8} more")
            print("Nothing is submitted. If you know which one it is: makep prod ... --top PATH "
                  "(it is checked all the same).")
            return 1
        if ajena or top_previo and os.path.basename(top_previo) != os.path.basename(top):
            print(f"top: {top} = the one {salida} used"
                  + (" (same date and pointers)" if h_salida["fecha"] and huella_top(top)["fecha"]
                     else " (same pointers. Without a date in the top, e.g. HMR masses cannot be told apart)"))
    elif ajena:
        # sin huella en la salida: por el nombre del top que dice la salida
        if top_previo and os.path.basename(top_previo) != os.path.basename(top):
            ruta = buscar_fichero_arriba(top_previo)
            if ruta:
                top = ruta
                nombre = os.path.splitext(os.path.basename(top))[0]
                print(f"top: {os.path.basename(top)} (the one {salida} used)")
            else:
                print(f"WARNING: {salida} was run with {top_previo}, which I cannot find. Using {top}")
    top = traer_top(top)
    if not top:
        return 1
    # El mismo fichero (sha256) que los bloques anteriores de makep prod (prod_bloques.txt)
    registro = ultimo_registro()
    sha_top = sha256(top)
    hermanas = carpetas_hermanas()  # las otras réplicas: su cut (mdin nuevo) y sus bloques medidos (bloques por job)
    if registro.get("sha256_top") and registro["sha256_top"] != sha_top:
        print(f"{top} is not the same file block {registro.get('bloque', '?')} used "
              f"(its sha256 differs from the one in {registro_de()}: {registro['sha256_top'][:12]}...).")
        print("Nothing is submitted. If you changed it on purpose, move or delete the last line of "
              + registro_de() + ".")
        return 1

    try:
        activos = [] if args.no_submit else jobs_prod_activos(nombre)
    except RuntimeError as e:  # squeue no responde: no se sabe si ya hay una cadena
        print(str(e))
        return 1
    if activos:
        print(f"A production is already running in this folder (jobs {', '.join(activos)}).")
        print("Cancel it first (scancel ...) if you want to resubmit it with other parameters.")
        return 1

    if ajena:
        if not os.path.exists("mdin"):
            if not mdin_previo:
                print(f"There is no mdin in the folder and I cannot get it from the output of block {ultimo}"
                      + (f" ({salida})" if salida else "") + ".")
                print("Put the production input here, named mdin (the same one the blocks used).")
                return 1
            if valor_namelist(mdin_previo, "irest", entero=True) != 1 \
                    or valor_namelist(mdin_previo, "ntx", entero=True) != 5:
                print(f"The input of {salida} is not a restart run (irest=1, ntx=5): put the production mdin here.")
                return 1
            if re.search(r"\big\s*=\s*(?!-1\b)-?\d+", mdin_previo, re.I):
                mdin_previo = re.sub(r"\big\s*=\s*-?\d+", "ig=-1", mdin_previo, flags=re.I)
                print("mdin: fixed ig changed to ig=-1 "
                      "(with the same seed in every block the thermostat repeats itself)")
            with open("mdin", "w") as f:
                f.write(mdin_previo)
            print(f"mdin: taken from {salida} (the input block {ultimo} was run with). Check it")
        else:
            print("mdin: using the one in the folder")
    if args.more is not None:
        args.blocks = ultimo + args.more
    elif not blocks_dados and os.path.exists(SUB_PROD):  # sin --blocks: el total de la cadena de antes
        total = (leer_sub() or {}).get("total")
        if total is not None and total != args.blocks:
            args.blocks = total
            print(f"Total: {args.blocks} blocks, as the previous chain (to change it: --blocks N or --more N)")

    inicial = args.rst or buscar_inicial()
    if ultimo == 0:
        # Con --after, la estructura de partida puede ser la que dejará ese job (makep replicas: la equilibración)
        if not inicial or not os.path.exists(inicial) and not (args.rst and args.after):
            print("Cannot find the starting structure (*eq_press / *eq_6 .rst/.rst7/.r here or in ../).")
            print(f"Give it with: makep prod -q {cola_ejemplo()} --rst ../system_eq_press.rst")
            return 1

    partida = inicial if ultimo == 0 else restart_de(serie, ultimo)
    if ultimo == 0 and partida and os.path.exists(partida) and not paso_amber_acabado(partida):
        print(f"{partida} is from a step that did not finish (its Amber output does not reach the TIMINGS of the end): it is "
              "an intermediate restart. Redo the equilibration (a replica: makep replicas --redo <rN> -q <queue> from "
              "the system folder). Nothing is submitted.")
        return 1
    if ultimo == 0 and partida and os.path.exists(partida) and not args.ignore_eq_check:
        import comprobar_eq  # la comprobación del final de la equilibración (sub_eq.sh): eq_check.json a su lado
        chequeo = comprobar_eq.leer(os.path.dirname(os.path.abspath(partida)))
        if chequeo and not chequeo.get("ok", True):
            print("\n".join(comprobar_eq.lineas_informe(chequeo)))
            print(f"(the check of the equilibration that wrote {partida}). Nothing is submitted.")
            return 1
    linea = restart_desbordado(partida) if partida and os.path.exists(partida) else None
    if linea:
        print(f"{partida} has overflowed coordinates (line {linea}: '****'). It is a text restart (ntxo=1) and")
        print("some coordinate does not fit in its 12 characters (-1000 Å or less): pmemd cannot read it. Repeat the")
        print("step that wrote it with ntxo=2 (NetCDF restart, without that limit). For a replica equilibration:")
        print("makep replicas --redo <rN> -q <queue> from the system folder. Nothing is submitted.")
        return 1

    hmr = top_con_hmr(top)
    membrana = None  # con un mdin en la carpeta no se mira (ritmo_estimado lo lee si hace falta)
    if os.path.exists("mdin"):
        if not ajena:
            print("mdin: using the one in the folder")
        with open("mdin") as f:
            texto_mdin = f.read()
        t_mdin, dt = temperatura_mdin(texto_mdin), dt_mdin(texto_mdin)
        if args.temperature is not None and t_mdin is not None and abs(t_mdin - args.temperature) > 0.01:
            print(f"The mdin of this folder runs at {t_mdin:g} K (temp0) and you asked for {args.temperature:g} K "
                  "(--temperature or temperature = in makep.conf). The blocks of a run go at one temperature: change "
                  "temp0 in mdin by hand or do not give a temperature. Nothing is submitted.")
            return 1
        tol = tol_mdin(texto_mdin)
        if tol is not None and tol > TOL_MAXIMA:
            print(f"WARNING: the mdin of this folder has tol={tol:g} (SHAKE), above the {TOL_MAXIMA:.5f} that the "
                  "Amber manual gives as maximum (its default is 0.00001, the one makep writes now). It stays for the "
                  "blocks of this run. For a new run, tol=0.00001 in mdin before the first block")
        if dt is not None and dt > 0.0025 and not hmr:
            print(f"The mdin of this folder has dt={dt:g} and {top} has no hydrogen mass repartitioning: above 2 fs "
                  "the H bonds (even with SHAKE) are not stable. Use a top with HMR (hmr = yes in system.conf) or "
                  "dt=0.002. Nothing is submitted.")
            return 1
    else:
        membrana = tiene_membrana(top)
        temperatura = TEMPERATURA if args.temperature is None else args.temperature
        # el cut de la equilibración de esta réplica y, si no se sabe, el de las hermanas (las de un proyecto de antes
        # siguen a 10) o el de makep: antes solo el de las hermanas, y una eq propia a 10 acababa con la prod a 8
        eq_propia = carpeta_eq_propia()
        de_eq = corte_entradas([eq_propia]) if eq_propia else None
        de_hermanas = None if de_eq else corte_entradas(hermanas)
        corte = de_eq or de_hermanas or corte_de(membrana)
        como = (" as its equilibration" if de_eq else " as the other replicas") \
            if (de_eq or de_hermanas) and corte != corte_de(membrana) else ""
        with open("mdin", "w") as f:
            f.write(mdin_estandar(membrana, temperatura, hmr, corte))
        print("mdin: created with the standard protocol (5 ns " + ("NPT semi-isotropic, membrane" if membrana else
                                                                    "NVT") + f" per block, {temperatura:g} K, cut "
              + f"{corte:g} Å" + como
              + (", 4 fs: the top has hydrogen mass repartitioning)" if hmr else ")"))
    with open("mdin") as f:
        texto_mdin = f.read()
    if valor_namelist(texto_mdin, "ntr", entero=True) == 1:
        print("The mdin has positional restraints (ntr=1) and sub_prod.sh does not pass -ref: "
              "remove them or run it by hand.")
        return 1
    # los ficheros de restricciones de DISANG (sub_prod.sh los copia al scratch): que estén aquí
    faltan = [f for f in re.findall(r"^\s*DISANG\s*=\s*([^\s,]+)", texto_mdin, re.M) if not os.path.isfile(f)]
    if faltan:
        print(f"The mdin reads {', '.join(faltan)} (DISANG), which is not in this folder: nothing is submitted.")
        return 1
    # Otro mdin a mitad de la dinámica: si cambia el protocolo (cambios_mdin, frente al eco del mdin en la salida del
    # último bloque), no se envía sin --changed-mdin (una trayectoria con dos protocolos). Antes solo un aviso que no
    # decía qué cambió
    cambios = cambios_mdin(mdin_previo, texto_mdin) if mdin_previo else []
    # una clave que no está (el valor por defecto de Amber) como '-', aquí y en el aviso de --changed-mdin (allí salía
    # "None")
    texto_cambios = ", ".join(f"{k} {a if a is not None else '-'} -> {b if b is not None else '-'}"
                              for k, a, b in cambios)
    if cambios and not args.changed_mdin:
        print(f"The mdin changes the protocol of the blocks already done (block {ultimo}, {salida}): " + texto_cambios
              + ". One run would mix two protocols: put back the mdin of the run, start a new replica, or, if it is "
              "what you want, makep prod --changed-mdin. Nothing is submitted.")
        return 1
    if registro.get("sha256_mdin") and registro["sha256_mdin"] != sha256("mdin"):
        print(f"WARNING: the mdin is not the same one block {registro.get('bloque', '?')} used ({registro_de()})"
              + (": " + texto_cambios if cambios else ""))
    ns = ns_por_bloque()

    # Bloques por job: los que caben en unas HORAS_JOB_PROD h por lo que tarda un bloque en esta cola (medido aquí o en
    # las réplicas hermanas con el mismo top y mdin) o, sin ninguno, por los átomos. Con --per-job, ese número
    # Antes, los bloques acabados de aquí y de las hermanas al fichero de velocidades del sitio (rendimiento.py), y
    # sin bloques medidos aquí, la velocidad de la cola de ahí para este tipo de sistema, agua o los demás (o gpu_speed
    # del perfil, o la regla de makep)
    limite = segundos_tiempo(limite_cola(queue_config))  # la regla de SLURM ("2-12": 60 h)
    if not os.environ.get(YA_RECOGIDO):
        rendimiento.recoger(["."] + hermanas, membrana)
    corte, membrana = entorno_mdin(top, texto_mdin, membrana)
    factor, de_donde = rendimiento.factor_cola(queue_config, es_agua(corte, membrana))
    medidos = bloques_medidos(serie, sha_top, sha256("mdin"), rendimiento.nodos_cola(queue_config),
                              ["."] + hermanas)
    s_bloque, origen = segundos_bloque(top, texto_mdin, medidos, membrana, factor, de_donde)
    por_job_dado = args.per_job is not None
    if not por_job_dado:
        args.per_job = por_job_auto(s_bloque, limite)
    elif medidos and args.per_job * s_bloque > limite * 0.95:
        print(f"WARNING: {args.per_job} blocks per job at ~{s_bloque / 60:.0f} min each ({origen}) do not fit in "
              f"the --time of the queue ({limite / 3600:g} h): each job does the ones that fit and the chain would "
              "end with blocks left (without --per-job, makep prod chooses them)")

    qos_name = nombre_qos(queue_config, args.qos)
    proyecto.comprobar_cerrojos()  # (parado aquí más de 10 minutos, el sub_prod.sh ya puede ser de otro makep)
    escribir_sub(nombre, serie, top, inicial or "", args.blocks, args.per_job, queue_config, qos_name,
                 os.environ.get("USER", "x")[:1])

    faltan = args.blocks - ultimo
    if faltan <= 0:
        print(f"The {args.blocks} blocks are already done ({ultimo} done). To extend: --more N (more blocks) "
              "or --blocks N (total)")
        if analisis:
            print(f"To analyse it now: makep pipeline -q {args.queue} --jobs \"{' '.join(analisis)}\"")
        return 0
    n_jobs = math.ceil(faltan / args.per_job)
    total_ns = f" = {args.blocks * ns:g} ns" if ns else ""
    print(f"System {nombre}: {ultimo} blocks done out of {args.blocks}{total_ns}"
          + (f", starting from {inicial}" if ultimo == 0 else f", continuing at block {ultimo + 1}"))
    print(f"{faltan} block{'s' if faltan > 1 else ''} in {n_jobs} job{'s' if n_jobs > 1 else ''}"
          + (f" of {args.per_job}" if n_jobs > 1 else "")
          + f" ({resumen_cola(queue_config, qos_name)})")
    if s_bloque:
        print(f"  a block takes ~{s_bloque / 60:.0f} min ({origen}): about "
              f"{min(args.per_job, faltan) * s_bloque / 3600:.1f} h per job"
              + ("" if por_job_dado else " (--per-job N to choose)"))
    disco = estimar_disco(top, texto_mdin, faltan)
    if disco:
        gb, libres = disco
        print(f"Disk: about {gb:.1f} GB more in this folder ({libres:.0f} GB free here)")
        if gb > 0.9 * libres:
            print(f"\033[33mWARNING: the {faltan} blocks need about {gb:.0f} GB and there are {libres:.0f} GB free: the "
                  "chain would stop when the disk is full (fewer --blocks, a larger ntwx in the mdin, or free some "
                  "space)\033[0m")

    if args.no_submit:
        extra = "" if args.blocks == BLOQUES_DEFAULT else f" --blocks {args.blocks}"
        extra += f" --per-job {args.per_job}" if por_job_dado else ""
        print(f"Wrote {SUB_PROD} (not submitted). To submit the chain: makep prod -q {args.queue}{extra}")
        return 0

    ids = enviar_cadena(n_jobs, args.after)
    if not ids:
        return 1
    with open(JOBS_FILE, "w") as f:
        f.write("\n".join(ids) + "\n")
    print(f"Submitted {len(ids)} chained jobs: {ids[0]} ... {ids[-1]}" if len(ids) > 1 else f"Submitted 1 job: {ids[0]}")
    print("Progress: makep status")
    if len(ids) != n_jobs:
        if analisis:
            print("The chain was not submitted in full: the analysis is not submitted")
        return 1
    if analisis and not enviar_analisis(analisis, args.queue, args.qos, ids[-1]):
        print(f"Could not submit the analysis (the production is submitted). Later: "
              f"makep pipeline -q {args.queue} --jobs \"{' '.join(analisis)}\" --after {ids[-1]}")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
