# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later
# Función makep + autocompletado con Tab (bash >= 4).
#
# En ~/.bashrc (<makep>, la carpeta de la copia):
#     source <makep>/prog_bash/makep.bash
#
# Además de lo de siempre (makep, makep status, makep submit-rmsd QUEUE=cpu ARGS="..."),
# acepta opciones como cualquier comando:
#     makep submit-rmsd -q cpu --stride 10 --remove-membrane
#     makep pipeline -q cpu --jobs "fulltraj rmsd sasa"
#     makep prod -q gpu --blocks 200
#     makep prod -q gpu --analysis rmsd sasa mmgbsa
#     makep replicas -n 3 -q gpu --blocks 200
#     makep system review 9mqy.pdb -q cpu --ph 7
#   -q/--queue, --qos, -c/--cpus, --after y --jobs pasan a QUEUE=, QOS=, CPUS=, AFTER= y JOBS=;
#   el resto de --opciones (con su valor si lo llevan) van a ARGS.
# Los comandos con el nombre de antes (makep colas, makep sistema, makep submit-medidas) siguen valiendo:
# _MAKEP_ALIAS los traduce.

_MAKEP_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
# El perfil de sitio (MAKEP_SITE o el de sites/default): de él, el host donde corre makep (host de [site])
# shellcheck source=/dev/null
source "$_MAKEP_ROOT/prog_bash/perfil.sh"

# Fecha de makep.bash y del autocompletado al cargarlos: si se copian versiones nuevas, makep se recarga solo
# (si no, la terminal seguía con la función vieja: "makep sistema revisar x.pdb -q gpu2" acababa como
# "make sistema revisar x.pdb -q", y -q es el modo pregunta de make: no hacía nada y no decía nada)
_makep_firma_bash() {
    stat -c %Y "$_MAKEP_ROOT/prog_bash/makep.bash" "$_MAKEP_ROOT/prog_bash/makep_completion.bash" \
        "$_MAKEP_ROOT/prog_bash/perfil.sh" 2>/dev/null \
        | sort -n | tail -n 1
}
_MAKEP_CARGADO="$(_makep_firma_bash)"

# Las variables del Makefile que se pueden dar como VAR=valor (formato antiguo: makep submit-rmsd QUEUE=cpu).
# Cualquier otra palabra con "=" es un valor de una opción: --transplant SF4=8FSI SAM=8FSI (antes SAM=8FSI iba a
# make como una variable y se perdía)
_MAKEP_VAR='^(QUEUE|QOS|CPUS|AFTER|JOBS|ARGS|JOB)='

# Comandos con el nombre de antes -> el de ahora (no salen en el Tab)
declare -gA _MAKEP_ALIAS=([colas]=queues [sistema]=system [submit-medidas]=submit-measures)

# Comandos que aceptan opciones (-q, --qos... y el resto a ARGS): los del Makefile cuya receta usa $(ARGS)
# o $(SUBMIT_OPTS). Así un comando nuevo acepta opciones con solo su regla en el Makefile (su Tab y su .PHONY)
_makep_con_opciones() {
    local target="$1"
    [[ "$target" == submit-* && "$target" != "submit-help" ]] && return 0
    awk -v t="$target" '
        $0 ~ "^" t ":" { dentro = 1; next }
        dentro && /^[^\t]/ { exit }
        dentro && /\$\((ARGS|SUBMIT_OPTS)\)/ { encontrado = 1; exit }
        END { exit !encontrado }' "$_MAKEP_ROOT/Makefile"
}

# La receta de un comando del Makefile (submit-X sin regla propia: la de submit-%), con SUBMIT_OPTS si la usa: para
# saber qué variables (QUEUE, QOS, CPUS, AFTER, JOBS) recoge
_makep_receta() {
    local target="$1" mk="$_MAKEP_ROOT/Makefile" texto
    texto=$(awk -v t="$target" 'index($0, t ":") == 1 { d = 1; next } d && /^[^\t]/ { exit } d { print }' "$mk")
    [[ -z "$texto" && "$target" == submit-* ]] && \
        texto=$(awk 'index($0, "submit-%:") == 1 { d = 1; next } d && /^[^\t]/ { exit } d { print }' "$mk")
    [[ "$texto" == *'$(SUBMIT_OPTS)'* ]] && texto+=$'\n'$(grep '^SUBMIT_OPTS =' "$mk")
    printf '%s\n' "$texto"
}

# Lo que dice makep help de un comando, leído de su receta en el Makefile (sin make): la línea que empieza por "makep
# <comando>" y las que la siguen, sangradas. Sin una suya (submit-help), la primera que lo nombra
_makep_linea_ayuda() {
    awk -v c="makep $1 " '
        !/^\t@echo "/ { if (dentro) exit; next }
        { t = $0; sub(/^\t@echo "/, "", t); sub(/"$/, "", t); gsub(/\\"/, "\"", t) }
        dentro && t !~ /^          / { exit }
        index(t " ", c) == 1 { dentro = 1 }
        dentro { print t; next }
        otra == "" && index(t " ", c) { otra = t; sub(/^ +/, "", otra) }
        END { if (!dentro && otra != "") print otra }' "$_MAKEP_ROOT/Makefile"
}

makep() {
    if [[ "$(_makep_firma_bash)" != "$_MAKEP_CARGADO" ]]; then
        # shellcheck source=/dev/null
        source "$_MAKEP_ROOT/prog_bash/makep.bash"
        makep "$@"
        return
    fi
    # makep doctor, install y site, sin make y en cualquier máquina: dicen qué falta (make, SLURM, un perfil de otro
    # host) y hacen el perfil de un cluster nuevo
    if [[ "$1" == "doctor" ]]; then
        "$(_makep_python)" "$_MAKEP_ROOT/core_37/doctor.py" "${@:2}"
        return
    fi
    if [[ "$1" == "install" ]]; then
        bash "$_MAKEP_ROOT/install.sh" "${@:2}"
        return
    fi
    if [[ "$1" == "site" ]]; then
        "$(_makep_python)" "$_MAKEP_ROOT/core_37/perfil_sitio.py" "${@:2}"
        return
    fi
    # make parte por los espacios la ruta de su Makefile (MAKEFILE_LIST), la dada o la de verdad si es un enlace: con
    # makep en una carpeta así ningún comando encuentra el código
    local ruta
    for ruta in "$_MAKEP_ROOT" "$(cd "$_MAKEP_ROOT" && pwd -P)"; do
        if [[ "$ruta" == *[[:space:]]* ]]; then
            echo "makep cannot be installed in a path with spaces, and it is in $ruta: move it to a folder without" \
                 "them and load its makep.bash from there (~/.bashrc)" >&2
            return 1
        fi
    done
    local mk="$_MAKEP_ROOT/Makefile"
    if [[ -n "$1" && -n "${_MAKEP_ALIAS[$1]+x}" ]]; then
        set -- "${_MAKEP_ALIAS[$1]}" "${@:2}"
    fi
    # makep status -h: el -h de un comando sin opciones lo contesta makep, con lo que dice makep help de él (el de los
    # demás, su programa). Sin make ni nada del comando y, como makep help, en cualquier máquina
    local x
    for x in "${@:2}"; do
        [[ "$x" == "-h" || "$x" == "--help" ]] || continue
        if _makep_targets | grep -qxF -- "$1" && ! _makep_con_opciones "$1"; then
            _makep_linea_ayuda "$1"
            echo "It takes no options."
            return 0
        fi
        break
    done
    if [[ "$1" == "-h" || "$1" == "--help" || "$1" == "help" ]]; then  # la ayuda también, en cualquier máquina
        make -s -f "$mk" help
        return
    fi
    local host
    host="$(_makep_del_perfil site host)"
    if ! _makep_en_host "$host"; then
        echo "It can only be run on $host (host of the site profile $(_makep_perfil): MAKEP_SITE chooses another)." \
             "makep doctor: what is missing"
        return 1
    fi

    # Menú interactivo: directo, sin make ni el filtro de stderr de abajo. Python escribe la pregunta
    # de input() ("(Num + Enter): $") por stderr cuando no es un terminal, y grep la retiene hasta el
    # siguiente salto de línea: el menú funcionaba pero no se veía la pregunta
    if [[ -z "$1" || "$1" == "core" ]]; then
        "$(_makep_python)" "$_MAKEP_ROOT/core_37/core.py"
        return
    fi

    local target="$1"
    # Comando inexistente: el Makefile tiene una regla comodín (%:) para "makep colas lab",
    # así que make lo aceptaría en silencio. Se comprueba aquí contra los targets reales.
    if [[ -n "$target" && "$target" != *=* ]] && ! _makep_targets | grep -qxF -- "$target"; then
        echo "Unknown command: makep $target" >&2
        # Sugerencias: los comandos que comparten el prefijo más largo (mínimo 3 letras)
        local parecidos="" i
        for (( i = ${#target}; i >= 3; i-- )); do
            parecidos=$(_makep_targets | P="${target:0:i}" awk 'index($0, ENVIRON["P"]) == 1' | tr '\n' ' ')
            [[ -n "$parecidos" ]] && break
        done
        [[ -n "$parecidos" ]] && echo "Did you mean: ${parecidos% }?" >&2
        echo "List of commands: makep help  (or makep <Tab><Tab>)" >&2
        return 1
    fi
    # Solo los comandos de envío aceptan opciones; el resto (queues lab, status...) tal cual
    if ! _makep_con_opciones "$target"; then
        # una opción aquí la leería make como suya (makep report -q cpu -> make -q: no hace nada y no lo dice)
        for x in "${@:2}"; do
            if [[ "$x" == -* ]]; then
                echo "makep $target takes no options ($x). List of commands: makep help" >&2
                return 1
            fi
        done
        make -f "$mk" "$@" 2> >(grep -v '^make: \*\*\*' >&2)
        return
    fi
    shift

    local -a vars=() extra=()
    local args_previo=""
    local opcion var
    # Las variables que recoge la receta de este comando: una opción cuya variable no usa va con las demás a ARGS
    # (el programa la acepta o dice que no la conoce). Antes iba siempre a la variable y se perdía sin decir nada
    # (makep pipeline -c 8, makep replicas --after 123)
    local receta
    receta=$(_makep_receta "$target")
    while (( $# )); do
        case "$1" in
            -q|--queue|--qos|-c|--cpus|--after|--jobs)
                opcion="$1"
                if [[ $# -lt 2 || "$2" == -* ]]; then
                    echo "The value of $opcion is missing (e.g. makep $target $opcion ...)" >&2
                    return 1
                fi
                case "$opcion" in
                    -q|--queue) var=QUEUE ;;
                    --qos)      var=QOS ;;
                    -c|--cpus)  var=CPUS ;;
                    --after)    var=AFTER ;;
                    --jobs)     var=JOBS ;;
                esac
                if [[ "$var" == JOBS ]]; then
                    # --jobs fulltraj rmsd sasa (sin comillas): hasta la siguiente opción
                    local lista="$2"
                    shift
                    while [[ $# -gt 1 && "$2" != -* && ! "$2" =~ $_MAKEP_VAR ]]; do
                        lista+=" $2"
                        shift
                    done
                    if [[ "$receta" == *'$(JOBS)'* ]]; then
                        vars+=("JOBS=$lista")
                    else
                        extra+=(--jobs $lista)
                    fi
                    shift
                    continue
                fi
                if [[ "$receta" == *"\$($var)"* ]]; then
                    vars+=("$var=$2")
                else
                    extra+=("$opcion" "$2")
                fi
                shift 2 ;;
            --queue=*|--qos=*|--cpus=*|--after=*|--jobs=*)
                case "$1" in
                    --queue=*) var=QUEUE ;;
                    --qos=*)   var=QOS ;;
                    --cpus=*)  var=CPUS ;;
                    --after=*) var=AFTER ;;
                    --jobs=*)  var=JOBS ;;
                esac
                if [[ "$receta" == *"\$($var)"* ]]; then vars+=("$var=${1#*=}"); else extra+=("$1"); fi
                shift ;;
            ARGS=*)      args_previo="${1#ARGS=}"; shift ;;
            *=*)         if [[ "$1" =~ $_MAKEP_VAR ]]; then vars+=("$1"); else extra+=("$1"); fi; shift ;;
            -*)
                extra+=("$1")
                # Valor de la opción, si lo lleva (lo siguiente no es otra opción ni VAR=)
                if [[ $# -gt 1 && "$2" != -* && ! "$2" =~ $_MAKEP_VAR ]]; then
                    extra+=("$2")
                    shift
                fi
                shift ;;
            *)  extra+=("$1"); shift ;;
        esac
    done
    # Cada opción extra va citada (printf %q): --measure "d1 :A@C1 :B@C2 < 3.5" llega entera al job, sin que
    # make/la shell partan el texto ni lean el "<" como redirección
    local citados=""
    (( ${#extra[@]} )) && printf -v citados '%q ' "${extra[@]}"
    # y cada $ doble: make lee $x como una variable suya (--strip-mask ':1-10&!@H=$x' perdía el $x), y $$ es un $
    citados=${citados//\$/\$\$}
    local todos_args="${args_previo}${args_previo:+ }${citados% }"
    # Un salto de línea dentro de ARGS="..." (lo de printf %q no lleva ninguno tal cual): make corta ahí la receta y
    # corría lo de antes, con una máscara a medias. Uno al final o tras una \ no corta nada
    if [[ "${todos_args//\\$'\n'}" == *$'\n'*[![:space:]]* ]]; then
        echo "ARGS has a line break: write it in one line (a mask, or any other value, cannot have one)" >&2
        return 1
    fi
    # Con bash la receta que recibe ARGS: printf %q escribe un salto de línea como $'\n', y el /bin/sh de make (dash
    # en Debian y Ubuntu) no lo entiende: la máscara llegaba cambiada y sin el error de su salto de línea
    [[ -n "${todos_args// }" ]] && vars+=("SHELL=/bin/bash" "ARGS=$todos_args")

    make -f "$mk" "$target" "${vars[@]}" 2> >(grep -v '^make: \*\*\*' >&2)
}

source "$_MAKEP_ROOT/prog_bash/makep_completion.bash"
