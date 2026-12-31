# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later
# Autocompletado con Tab para makep (bash >= 4).
#
# Se carga desde prog_bash/makep.bash (que define también la función makep):
#     source <makep>/prog_bash/makep.bash
#
#   makep <Tab>                          comandos (leídos del Makefile)
#   makep submit-rmsd <Tab>              opciones de ese job (--queue --stride ...; las ya puestas no)
#   makep submit-rmsd -q <Tab>           las colas del perfil de sitio (gpu cpu en sites/example.conf, 1 y 2 también)
#   makep submit-rmsd ARGS="--<Tab>      opciones de ese job (de submit_job.py)
#   makep pipeline JOBS="<Tab>           nombres de los jobs
#   makep submit-help JOB=<Tab>          nombres de los jobs
#   makep submit-rmsd --st<Tab>          opciones directas (-q <Tab> -> las colas)
#   makep submit-cluster --method <Tab>  valores de las opciones con choices (de la ayuda de argparse)
#   makep submit-mmgbsa --ligand <Tab>   ligandos del top de la carpeta (MOL#1 NDP#2...)
#   makep submit-rmsd --after <Tab>      tus jobs en cola (squeue, o la cola local)
#   makep pipeline --jobs fulltraj <Tab> más jobs (los ya puestos no); igual con prod --analysis
#   makep prod --<Tab>                   opciones de prod.py
#   makep compare <Tab>                  carpetas; makep queues <Tab> -> grupos; makep cancel -<Tab> -> --yes
#   makep landscape <Tab>                carpetas; makep landscape --<Tab> -> las opciones de landscape.py
#   makep system <Tab>                   review params build... derive; makep system review <Tab> -> .pdb/.cif
#   makep doctor -<Tab>                  -q --qos --gpu (las de doctor.py)
#   makep site <Tab>                     init speeds; makep site init x --<Tab> -> las de perfil_sitio.py

_MAKEP_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
declare -gA _MAKEP_OPCIONES  # caché por job: opciones de submit_job.py <job> -h
declare -gA _MAKEP_CON_VALOR  # caché por job: las que llevan valor (--stride N), no las de sí/no
declare -gA _MAKEP_CHOICES    # caché "job --opcion": valores posibles ({kmeans,dbscan} de la ayuda)
_MAKEP_FIRMA=""              # fecha de los .py de los que sale la ayuda cuando se llenó la caché

_makep_targets() {
    # Los del Makefile + submit-<job> de cada job de JOBS_CONFIG (el Makefile los envía con la regla submit-%)
    {
        grep -oE '^[a-zA-Z][a-zA-Z0-9_-]*:' "$_MAKEP_ROOT/Makefile" | tr -d ':'
        _makep_jobs | sed 's/_/-/g; s/^/submit-/'
    } | sort -u
}

_makep_colas() {
    # Nombres cortos de las colas del perfil de sitio (sus secciones [queue <nombre>]: config.nombre_corto)
    _makep_colas_perfil | sort -u
}

_makep_mis_jobs() {
    # Los ids de tus jobs en cola o corriendo: los de squeue, o los de la cola local (scheduler = local en el perfil)
    if [[ $(_makep_del_perfil site scheduler | tr '[:upper:]' '[:lower:]') == local ]]; then
        "$(_makep_python)" "$_MAKEP_ROOT/core_37/modulos/cola_local.py" --ids 2>/dev/null
    else
        squeue -h -u "$USER" -o %i 2>/dev/null
    fi
}

_makep_jobs() {
    # Scripts de JOBS_CONFIG en config.py ("script": "secstruct"), en su orden
    grep -vE '^\s*#' "$_MAKEP_ROOT/core_37/modulos/config.py" | grep -oE '"script": "[a-z0-9_]+"' \
        | sed -E 's/.*"([a-z0-9_]+)"$/\1/'
}

_makep_opciones_job() {
    local job="$1"
    local -a ayuda=("$(_makep_python)" "$_MAKEP_ROOT/core_37/submit_job.py" "$job" -h)
    # un comando (prod, replicas, system, min, landscape...): el -h del script de su receta del Makefile (antes una
    # lista aquí: un comando nuevo con opciones había que añadirlo en dos sitios del Tab)
    local script
    script=$(_makep_receta "$job" 2> /dev/null | grep -oE 'core_37/[a-z_]+\.py' | head -n 1)
    [[ -n "$script" && "$script" != "core_37/submit_job.py" ]] && ayuda=("$(_makep_python)" "$_MAKEP_ROOT/$script" -h)
    [[ "$job" == install ]] && ayuda=(bash "$_MAKEP_ROOT/install.sh" -h)
    # Si se han copiado .py nuevos (opciones nuevas), la caché se vacía: si no, hasta abrir otra terminal
    # el Tab seguía enseñando las opciones de antes (p.ej. faltaba --mas en prod)
    local firma
    firma="$(stat -c %Y "$_MAKEP_ROOT"/core_37/*.py "$_MAKEP_ROOT"/core_37/modulos/*.py \
        "$_MAKEP_ROOT"/prog_jobs/utils.py 2>/dev/null | sort -n | tail -n 1)"
    if [[ "$firma" != "$_MAKEP_FIRMA" ]]; then
        _MAKEP_OPCIONES=() _MAKEP_CON_VALOR=() _MAKEP_CHOICES=()
        _MAKEP_FIRMA="$firma"
    fi
    if [[ -z "${_MAKEP_OPCIONES[$job]+x}" ]]; then
        local texto
        texto="$("${ayuda[@]}" 2>/dev/null)"
        # las opciones de la lista de argparse (2 espacios delante), no las que se nombran en una ayuda (la de
        # --repack dice "packmol-memgen --random": el Tab ofrecía --random)
        _MAKEP_OPCIONES[$job]="$(grep -oE -- '^  (-[A-Za-z0-9], )?--[a-z][a-z-]*' <<< "$texto" \
            | grep -oE -- '--[a-z][a-z-]*' | grep -v -- '^--help$' | sort -u | tr '\n' ' ')"
        # En la línea de uso de argparse: "[--stride STRIDE]" lleva valor, "[--remove-membrane]" no
        _MAKEP_CON_VALOR[$job]="$(tr '\n' ' ' <<< "$texto" | grep -oE -- '\[--[a-z][a-z-]* [^]]+\]' \
            | grep -oE -- '^\[--[a-z-]+' | tr -d '[' | sort -u | tr '\n' ' ')"
        # "--method {hieragglo,dbscan,kmeans,dpeaks}" -> valores de --method
        local par
        while read -r par; do
            [[ -n "$par" ]] && _MAKEP_CHOICES["$job ${par%% *}"]="$(sed -E 's/.*\{(.*)\}/\1/; s/,/ /g' <<< "$par")"
        done < <(tr '\n' ' ' <<< "$texto" | grep -oE -- '--[a-z][a-z-]* \{[^}]+\}' | sort -u)
    fi
    echo "${_MAKEP_OPCIONES[$job]}"
}

# Opciones de ese comando que aún no están en la línea
_makep_opciones_libres() {
    local job="$1" linea="$2" opcion salida=""
    local todas="$3"
    [[ -z "$todas" ]] && todas="$(_makep_opciones_job "$job")"
    # Las cortas cuentan como la larga (-q cpu = --queue cpu)
    linea=" $linea "
    linea="${linea// -q / --queue }"
    linea="${linea// -c / --cpus }"
    for opcion in $todas; do
        [[ "$linea" == *" $opcion "* || "$linea" == *" $opcion="* ]] || salida+="$opcion "
    done
    echo "$salida"
}

_makep_complete() {
    local linea="${COMP_LINE:0:$COMP_POINT}"
    local -a palabras
    read -ra palabras <<< "$linea"
    local n=${#palabras[@]}
    [[ "$linea" == *" " || $n -eq 0 ]] && n=$((n + 1))
    local actual=""  # texto que readline va a sustituir (sin espacios ni comillas)
    [[ "$linea" != *" " ]] && actual="${palabras[${#palabras[@]}-1]}"

    # 1) Primer argumento: el comando
    if (( n <= 2 )); then
        COMPREPLY=($(compgen -W "$(_makep_targets)" -- "$actual"))
        return
    fi

    local target="${palabras[1]}"
    [[ -n "${_MAKEP_ALIAS[$target]+x}" ]] && target="${_MAKEP_ALIAS[$target]}"  # makep sistema, colas...
    local job=""
    if [[ "$target" == submit-* && "$target" != "submit-help" ]]; then
        job="${target#submit-}"
        job="${job//-/_}"
    elif [[ "$target" == "prod" || "$target" == "pipeline" || "$target" == "replicas" || "$target" == "system" \
            || "$target" == "min" || "$target" == "landscape" || "$target" == "doctor" || "$target" == "site" \
            || "$target" == "install" ]]; then
        job="$target"
        # makep system <Tab>: la acción; makep system review <Tab>: el PDB
        if [[ "$target" == "system" && "$actual" != -* ]]; then
            if (( n == 3 )); then
                COMPREPLY=($(compgen -W "review params build verify diff export derive" -- "$actual")); return
            elif (( n == 4 )) && [[ "${palabras[2]}" == "review" || "${palabras[2]}" == "revisar" ]]; then
                COMPREPLY=($(compgen -f -- "$actual" | grep -iE '\.(pdb|ent|cif)$') $(compgen -d -- "$actual"))
                compopt -o filenames 2>/dev/null; return
            fi
        fi
        # makep site <Tab>: init y speeds (makep site init <nombre> --<Tab>: sus opciones)
        if [[ "$target" == "site" && "$actual" != -* ]]; then
            (( n == 3 )) && COMPREPLY=($(compgen -W "init speeds" -- "$actual"))
            return
        fi
    elif [[ "$target" == "compare" ]]; then  # carpetas de réplicas, y sus opciones (las de su -h: --ref, --group...)
        if [[ "$actual" == -* ]]; then
            COMPREPLY=($(compgen -W "$(_makep_opciones_job compare)" -- "$actual"))
        elif [[ "${palabras[${#palabras[@]}-$([[ "$linea" == *" " ]] && echo 1 || echo 2)]}" == "--ligand" ]]; then
            COMPREPLY=()  # 9LI=F0K: nada que ofrecer
        else
            COMPREPLY=($(compgen -d -- "$actual"))
            compopt -o filenames 2>/dev/null
        fi
        return
    elif [[ "$target" == "cancel" ]]; then  # makep cancel --yes (los JOBID, de makep cancel)
        [[ "$actual" == -* ]] && COMPREPLY=($(compgen -W "--yes" -- "$actual"))
        return
    elif [[ "$target" == "queues" ]]; then
        (( n == 3 )) && COMPREPLY=($(compgen -W "$(_makep_del_perfil site groups) $(_makep_del_perfil site group)" \
            -- "$actual"))
        return
    fi

    # 2) Valor de una variable: QUEUE=cpu, ARGS="--stride 10 --rem", JOBS="fulltraj rm"
    if [[ "$linea" =~ ([A-Z]+)=(\"|\')?([^\"\']*)$ ]]; then
        local clave="${BASH_REMATCH[1]}" comilla="${BASH_REMATCH[2]}" valor="${BASH_REMATCH[3]}"
        # Sin comillas el valor no puede tener espacios: si los hay, ya no estamos en el valor
        if [[ -n "$comilla" || "$valor" != *" "* ]]; then
            local valores=""
            case "$clave" in
                QUEUE) valores="$(_makep_colas)" ;;
                QOS)   valores="$(_makep_niveles_qos)" ;;
                JOBS|JOB) valores="$(_makep_jobs)" ;;
                ARGS)  [[ -n "$job" ]] && valores="$(_makep_opciones_job "$job")" ;;
            esac
            # Readline sustituye todo lo que hay tras "=" o tras la comilla: se conserva
            # lo ya escrito y solo se completa la última palabra
            local previo="" ultima="$valor"
            if [[ "$valor" == *" "* ]]; then
                previo="${valor% *} "
                ultima="${valor##* }"
            fi
            local opcion
            COMPREPLY=()
            for opcion in $(compgen -W "$valores" -- "$ultima"); do
                COMPREPLY+=("${previo}${opcion}")
            done
            return
        fi
    fi

    # 3) Opciones directas: makep submit-rmsd -q <Tab>, makep submit-rmsd --st<Tab>
    local anterior=""
    if [[ "$linea" == *" " ]]; then
        anterior="${palabras[${#palabras[@]}-1]}"
    elif (( ${#palabras[@]} >= 2 )); then
        anterior="${palabras[${#palabras[@]}-2]}"
    fi
    case "$anterior" in
        -q|--queue) COMPREPLY=($(compgen -W "$(_makep_colas)" -- "$actual")); return ;;
        --after)    # tus jobs en cola o corriendo
            COMPREPLY=($(compgen -W "$(_makep_mis_jobs)" -- "$actual")); return ;;
        # las opciones de un fichero (las de submit_job.OPCIONES_FICHERO y las de los comandos: unit.py lo comprueba)
        --super-ref|--super-top|--rst|--file|--fichero|--from|--desde|--top|--library|--biblioteca|--reference|\
        --align-to|--matrices|--numbering|--site-from)
            COMPREPLY=($(compgen -f -- "$actual")); compopt -o filenames 2>/dev/null; return ;;
        -r|--reference-frame) COMPREPLY=($(compgen -W "start last first" -- "$actual")); return ;;
        --range|--tramo)    # ejemplos; también vale 500-1100ns, 500ns-, 20000-40000 (frames)
            COMPREPLY=($(compgen -W "all 25% 50% 75%" -- "$actual")); return ;;
        --ligand|--ligando)  # los ligandos del top de esta carpeta, con el mismo criterio que el job
            COMPREPLY=($(compgen -W "$("$(_makep_python)" -c "import sys; sys.path.insert(0, '$_MAKEP_ROOT/core_37')
from modulos.validar_envio import fichas_ligandos_carpeta; print(' '.join(fichas_ligandos_carpeta()))" 2>/dev/null)" \
                -- "$actual")); return ;;
    esac
    # Opciones con varios valores (--jobs fulltraj rmsd, --analysis rmsd sasa): mientras no venga otra opción
    if [[ "$actual" != -* ]]; then
        local i ultima="" puestos=" "
        for (( i = 2; i < ${#palabras[@]}; i++ )); do
            [[ "$linea" != *" " && $i -eq $(( ${#palabras[@]} - 1 )) ]] && break  # la que se está escribiendo
            if [[ "${palabras[i]}" == -* ]]; then
                ultima="${palabras[i]}"; puestos=" "
            else
                puestos+="${palabras[i]} "
            fi
        done
        # makep submit-rst2pdb --rst x_eq6.rst x_md<Tab>: los restarts que se quieran, uno tras otro
        if [[ "$ultima" == "--rst" && "$job" == "rst2pdb" ]]; then
            COMPREPLY=($(compgen -f -- "$actual")); compopt -o filenames 2>/dev/null; return
        fi
        if [[ "$ultima" == "--jobs" || "$ultima" == "--analysis" || "$ultima" == "--analisis" ]]; then
            local j libres=""
            for j in $(_makep_jobs); do [[ "$puestos" == *" $j "* ]] || libres+="$j "; done
            COMPREPLY=($(compgen -W "$libres" -- "$actual"))
            return
        fi
    fi
    # Valores de las opciones con choices de argparse (--qos, --method, --target, --mode, --igb...)
    if [[ -n "$job" ]]; then
        _makep_opciones_job "$job" > /dev/null
        if [[ -n "${_MAKEP_CHOICES["$job $anterior"]+x}" ]]; then
            COMPREPLY=($(compgen -W "${_MAKEP_CHOICES["$job $anterior"]}" -- "$actual"))
            return
        fi
    fi

    # 4) Opciones del comando (--queue, --stride...): con Tab-Tab o empezando a escribirlas
    local opciones=""
    if [[ -n "$job" ]]; then
        # Tras una opción que espera valor (--stride <Tab>) no se sugieren otras opciones
        _makep_opciones_job "$job" > /dev/null
        if [[ -n "$anterior" && " ${_MAKEP_CON_VALOR[$job]} " == *" $anterior "* ]]; then
            COMPREPLY=()
            return
        fi
        opciones="$(_makep_opciones_libres "$job" "$linea")"
        # makep landscape <Tab>: las carpetas de las réplicas, los estados o los proyectos
        if [[ "$target" == "landscape" && "$actual" != -* ]]; then
            COMPREPLY=($(compgen -d -- "$actual")); compopt -o filenames 2>/dev/null; return
        fi
    elif [[ "$target" == "submit-help" ]]; then
        opciones="JOB="  # makep submit-help JOB=rmsd
    fi
    COMPREPLY=($(compgen -W "$opciones" -- "$actual"))
    # Tras "JOB=" no añadir espacio: el valor va pegado
    [[ "${COMPREPLY[*]}" == *= ]] && compopt -o nospace 2>/dev/null
}

complete -F _makep_complete makep
