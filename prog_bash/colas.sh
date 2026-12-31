#!/bin/bash
# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later
# Vista de los jobs SLURM de un grupo (usuarios que empiezan por el prefijo), o de la cola local.
# Uso: colas.sh [grupo]   (sin grupo, los de la cuenta de SLURM del perfil de sitio, account: squeue -A; sin ella,
# los de su group: lab -> labana, labjoan, ...; si no tiene ninguno, los del propio usuario: $USER)
# colas.sh -h solo explica, y otra opción o una segunda palabra es un error (rc 2), como en los programas de Python

USO="usage: makep queues [group]"
SOBRA="${2:-}"
for x in "$@"; do
    if [[ "$x" == "-h" || "$x" == "--help" ]]; then
        printf '%s\n\n%s\n%s\n' "$USO" "Jobs in the queues of the users whose names begin with <group>. Without it," \
            "those of the account or the group of the site profile, or your own jobs."
        exit 0
    fi
    [[ "$x" == -* ]] && SOBRA="$x"
done
if [[ $# -gt 1 || -n "$SOBRA" ]]; then  # una segunda palabra vacía también sobra
    printf '%s\n%s\n' "$USO" "makep queues: error: unrecognized arguments: $SOBRA" >&2
    exit 2
fi

# shellcheck source=/dev/null
source "$(dirname "${BASH_SOURCE[0]}")/perfil.sh"
# El modo local (scheduler = local en el perfil): los jobs de la cola de este ordenador (core_37/modulos/cola_local.py)
if [[ $(_makep_del_perfil site scheduler | tr '[:upper:]' '[:lower:]') == local ]]; then
    exec "$(_makep_python)" "$_MAKEP_ROOT/core_37/modulos/cola_local.py" --list
fi
# la cuenta del perfil (account), si no se da un grupo: los jobs que se le cargan, de quien sean
CUENTA=""
[[ -z "$1" ]] && CUENTA=$(_makep_del_perfil site account)
GRUPO=${1:-$(_makep_del_perfil site group)}
GRUPO=${GRUPO:-$USER}
if [[ -z "$GRUPO" && -z "$CUENTA" ]]; then
    echo "Error: give the group (makep queues <group>): the site profile $(_makep_perfil) has no group" >&2
    exit 1
fi

if ! command -v squeue >/dev/null 2>&1; then
    echo "Error: squeue not available (are you on the portal?)" >&2
    exit 1
fi

# %i id | %u usuario | %j nombre | %P partición | %q QOS | %T estado | %C CPUs
# %b (sin usar: las GPUs salen de tres-alloc) | %m memoria pedida | %M tiempo | %R nodos o motivo de espera
FORMATO="%i|%u|%j|%P|%q|%T|%C|%b|%m|%M|%R"
if [[ -n "$CUENTA" ]]; then
    JOBS=$(squeue -h -A "$CUENTA" -o "$FORMATO")
else
    JOBS=$(squeue -h -o "$FORMATO" | awk -F'|' -v g="$GRUPO" 'index($2, g) == 1')
fi
# Las GPUs de cada job: tres-alloc (las asignadas; si espera, las que pidió). %b es lo pedido por nodo y está vacío
# en un job que pide la GPU con --gpus. Campos de ancho fijo, sin espacios dentro: id y TRES
TRES=$(squeue -h -O "jobid:30,tres-alloc:1000" 2>/dev/null | awk '{print $1 "|" $2}')

# Pico de memoria (MaxRSS) de los jobs en ejecución: una sola llamada a sstat.
# Si no se puede consultar (otro usuario, sin accounting...), la columna queda en "-".
RUNNING=$(awk -F'|' '$6 == "RUNNING" {print $1}' <<< "$JOBS" | paste -sd, -)
PICOS=""
if [[ -n "$RUNNING" ]] && command -v sstat >/dev/null 2>&1; then
    PICOS=$(sstat -a -n -P -j "$RUNNING" --format=JobID,MaxRSS 2>/dev/null)
fi

{
    echo "JobID|User|Name|Queue|QOS|State|CPUs|GPUs|Mem|Peak mem|Time|Nodes/Reason"
    awk -F'|' -v OFS='|' '
        # Tamaño de SLURM (1234K, 900M, 10G, 4000 = MB) -> MB
        function a_mb(v,    n, u) {
            if (v == "" || v == "0") return 0
            n = v + 0; u = substr(v, length(v))
            if (u == "K") return n / 1024
            if (u == "G") return n * 1024
            if (u == "T") return n * 1024 * 1024
            return n  # M o sin unidad
        }
        function legible(mb) {
            if (mb <= 0) return "-"
            if (mb >= 1024) return (mb % 1024 == 0 ? sprintf("%dG", mb / 1024) : sprintf("%.1fG", mb / 1024))
            return sprintf("%dM", mb)
        }
        # Los TRES de un job -> sus GPUs: gres/gpu:nvidia_geforce_rtx_3080=1 -> rtx_3080 x1 ; gres/gpu=2 -> gpu x2
        # (con tipo y total, el tipo: dice más y la cuenta es la misma)
        function gpus(v,    p, n, i, k, tipo, total, tipos) {
            if (v == "" || v !~ /gres\/gpu/) return "-"
            n = split(v, p, ","); total = ""; tipos = ""
            for (i = 1; i <= n; i++) {
                if (p[i] ~ /^gres\/gpu=/) { sub(/^gres\/gpu=/, "", p[i]); total = p[i] }
                else if (p[i] ~ /^gres\/gpu:[^=]+=/) {
                    tipo = p[i]; sub(/^gres\/gpu:/, "", tipo); k = tipo; sub(/=.*/, "", tipo); sub(/^[^=]*=/, "", k)
                    sub(/^nvidia_/, "", tipo); sub(/^geforce_/, "", tipo)
                    tipos = tipos (tipos == "" ? "" : "+") tipo " x" k
                }
            }
            if (tipos != "") return tipos
            return total == "" ? "-" : "gpu x" total
        }
        FNR == 1 { fichero++ }
        fichero == 1 {  # salida de sstat (JobID|MaxRSS), el máximo por job
            split($1, id, "."); mb = a_mb($2)
            if (mb > pico[id[1]]) pico[id[1]] = mb
            next
        }
        fichero == 2 { tres[$1] = $2; next }  # jobid|tres-alloc
        $1 != "" {
            print $1, $2, $3, $4, $5, $6, $7, gpus(tres[$1]), legible(a_mb($9)),
                  ($6 == "RUNNING" ? legible(pico[$1]) : "-"), $10, $11
        }
    ' <(printf '%s\n' "$PICOS") <(printf '%s\n' "$TRES") <(printf '%s\n' "$JOBS") \
        | sort -t'|' -k2,2 -k6,6r -k1,1n
} | if command -v column >/dev/null 2>&1; then
    column -t -s '|'
else
    tr '|' '\t'
fi

TOTAL=$(awk 'NF' <<< "$JOBS" | wc -l)
echo
if [[ -n "$CUENTA" ]]; then
    echo "Total jobs of the account ${CUENTA}: ${TOTAL}"
else
    echo "Total jobs of ${GRUPO}*: ${TOTAL}"
fi
