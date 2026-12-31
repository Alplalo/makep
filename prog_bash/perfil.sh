# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later
# El perfil de sitio desde bash (makep.bash, el autocompletado y colas.sh): cuál es y lo que dice una clave. La misma
# regla que core_37/modulos/sitio.py (ruta_perfil): MAKEP_SITE es el nombre de un perfil de sites/ (sin .conf) o la
# ruta de uno; sin ella, lo que dice sites/default. Se carga con source: define funciones y nada más.

_MAKEP_ROOT="${_MAKEP_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"

_makep_python() {
    # El Python de makep: MAKEP_PYTHON, el del entorno que hace makep install (env/, en esta copia) o el python3 del
    # PATH. El de un cluster puede ser más viejo que el 3.7 que pide makep
    if [[ -n "${MAKEP_PYTHON:-}" ]]; then
        printf '%s\n' "$MAKEP_PYTHON"
    elif [[ -x "$_MAKEP_ROOT/env/bin/python3" ]]; then
        printf '%s\n' "$_MAKEP_ROOT/env/bin/python3"
    else
        echo python3
    fi
}

_makep_perfil() {
    # La ruta del perfil de sitio (exista o no: lo que falta lo dice config.py). Sin MAKEP_SITE, lo que dice
    # sites/default (su primera línea que no es un comentario); sin ninguno, nada
    local valor="${MAKEP_SITE:-}"
    valor="${valor#"${valor%%[![:space:]]*}"}"
    valor="${valor%"${valor##*[![:space:]]}"}"
    if [[ -z "$valor" && -f "$_MAKEP_ROOT/sites/default" ]]; then
        valor="$(awk '/^[ \t]*#/ || !NF { next } { sub(/^[ \t]+/, ""); sub(/[ \t\r]+$/, ""); print; exit }' \
                 "$_MAKEP_ROOT/sites/default")"
    fi
    if [[ -z "$valor" ]]; then
        return 0
    elif [[ "$valor" == */* ]]; then
        printf '%s\n' "${valor/#\~/$HOME}"
    else
        valor="${valor%.conf}"
        printf '%s\n' "$_MAKEP_ROOT/sites/${valor}.conf"
    fi
}

_makep_del_perfil() {
    # _makep_del_perfil <sección> <clave>: el valor (una línea) de esa clave del perfil, o nada
    local perfil
    perfil="$(_makep_perfil)"
    [[ -f "$perfil" ]] || return 0
    awk -v s="[$1]" -v k="$2" '
        /^\[/ { h = $0; sub(/[ \t\r]+$/, "", h); dentro = (h == s); next }
        dentro && index($0, k) == 1 {
            r = substr($0, length(k) + 1)
            if (r ~ /^[ \t]*=/) { sub(/^[ \t]*=[ \t]*/, "", r); sub(/[ \t\r]+$/, "", r); print r; exit }
        }' "$perfil"
}

_makep_en_host() {
    # _makep_en_host <host del perfil>: si makep corre en esta máquina (varios nombres o patrones, login*; vacío, en
    # todas). La regla de sitio.en_host
    local h
    local -a hosts
    read -ra hosts <<< "$1"
    (( ${#hosts[@]} )) || return 0
    for h in "${hosts[@]}"; do
        # shellcheck disable=SC2053
        [[ "$HOSTNAME" == $h ]] && return 0
    done
    return 1
}

_makep_colas_perfil() {
    # Los nombres cortos de las colas del perfil (los de sus secciones [queue <nombre>], los de -q), en su orden
    local perfil
    perfil="$(_makep_perfil)"
    [[ -f "$perfil" ]] || return 0
    sed -nE 's/^\[queue[[:space:]]+([^][:space:]]+)[[:space:]]*\][[:space:]]*$/\1/p' "$perfil"
}

_makep_cola_propia() {
    # _makep_cola_propia <job>: "cola: porqué" de la [queue] del perfil con "default <job> = <porqué>" (la de ese job
    # sin -q: config.cola_propia), o nada
    local perfil
    perfil="$(_makep_perfil)"
    [[ -f "$perfil" ]] || return 0
    awk -v job="$1" '
        /^\[/ { cola = ""; if ($0 ~ /^\[queue[ \t]+[^] \t]+[ \t]*\]/) { split($0, p, /[][ \t]+/); cola = p[3] }; next }
        cola != "" && $1 == "default" && ($2 == job || $2 == job "=") && /=/ {
            v = $0; sub(/^[^=]*=[ \t]*/, "", v); sub(/[ \t\r]+$/, "", v); print cola ": " v; exit
        }' "$perfil"
}

_makep_niveles_qos() {
    # Los niveles de QOS del perfil (las claves "qos <nivel> =" de sus colas), en su orden y sin repetir: los de --qos
    # (config.NIVELES_QOS), en una línea
    local perfil
    perfil="$(_makep_perfil)"
    [[ -f "$perfil" ]] || return 0
    awk '
        /^\[/ { cola = ($0 ~ /^\[queue[ \t]+[^] \t]+[ \t]*\]/); next }
        cola && /^qos[ \t]+[^ \t=]+[ \t]*=/ {
            n = $0; sub(/^qos[ \t]+/, "", n); sub(/[ \t]*=.*/, "", n)
            if (!(n in visto)) { visto[n] = 1; printf "%s%s", (k++ ? " " : ""), n }
        }
        END { if (k) print "" }' "$perfil"
}

_makep_qos_ejemplo() {
    # El nivel de QOS de los ejemplos de makep help (--qos X): el primero que no es el de por defecto (default_qos, o
    # el último, como sitio.py). Nada sin dos niveles: no hay nada que elegir
    local defecto n
    local -a niveles
    read -r -a niveles <<< "$(_makep_niveles_qos)"
    (( ${#niveles[@]} > 1 )) || return 0
    defecto="$(_makep_del_perfil site default_qos)"
    defecto="${defecto:-${niveles[${#niveles[@]}-1]}}"
    for n in "${niveles[@]}"; do
        [[ "$n" != "$defecto" ]] && { printf '%s\n' "$n"; return 0; }
    done
}

_makep_ayuda_colas() {
    # Las dos líneas de las colas de makep help: "-q a|b" y "(queues: a = su partición, b = ... 1 and 2 also work)"
    local perfil
    perfil="$(_makep_perfil)"
    [[ -f "$perfil" ]] || return 0
    awk -v qos="$(_makep_qos_ejemplo)" '
        /^\[/ {
            q = ""
            if ($0 ~ /^\[queue[ \t]+[^] \t]+[ \t]*\]/) { split($0, p, /[][ \t]+/); q = p[3]; n++; corto[n] = q }
            next
        }
        q != "" && /^partition[ \t]*=/ {
            v = $0; sub(/^partition[ \t]*=[ \t]*/, "", v); sub(/[ \t\r]+$/, "", v); part[n] = v
        }
        END {
            if (!n) exit
            for (i = 1; i <= n; i++) {
                l = l (i > 1 ? "|" : "") corto[i]
                t = t (i > 1 ? ", " : "") corto[i] " = " part[i]
                ids = ids (i > 1 ? (i == n ? " and " : ", ") : "") i
            }
            printf "  makep submit-<job> -q %s%s [-c N] [-t 8h] [--after JOBID] [--job options]\n", l,
                   (qos != "" ? " [--qos " qos "]" : "")
            printf "  (queues: %s. %s also work%s)\n", t, ids, (n == 1 ? "s" : "")
        }' "$perfil"
}
