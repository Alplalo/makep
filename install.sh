#!/bin/bash
# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later
#
# Instala makep con una orden: el entorno de conda con todo lo que conda puede dar (en env/, dentro de esta copia: el
# mismo para todo el grupo, y los nodos lo ven), el perfil de sitio y la línea de ~/.bashrc, y acaba con makep doctor.
# Solo bash y conda: el python3 del cluster puede ser más viejo que el que pide makep. Repetirla no pisa nada: el
# entorno que ya está y el perfil que ya está se quedan.

RAIZ="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"
ENTORNO="$RAIZ/env"
MINIFORGE="https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname -s)-$(uname -m).sh"

uso() {
    cat <<'U'
usage: makep install [NAME] [options]     (the first time: bash <makep>/install.sh)

Installs what makep needs: a conda environment in the folder of makep (env/) with the Python of makep and of
its jobs, pdb2pqr, PROPKA and fpocket, and AmberTools if there is no Amber here. Then it writes the site
profile and runs makep doctor, which says what is still missing. What is already there stays as it is.

  NAME                 the name of the site profile (without it, the one of the cluster)
  --local              a computer without SLURM (without it, only if there is no sinfo)
  --ambertools         AmberTools in the environment even if there is an Amber here
  --no-ambertools      never
  --conda FOLDER       the conda to use (without it: the one of this terminal, of your home or of a module)
  --bashrc             add the line that loads makep to ~/.bashrc without asking
  --no-bashrc          do not add it and do not ask
  --yes                yes to every question except ~/.bashrc
  --dry-run            say what it would do, and do nothing
  -h, --help           this help

Not here, because of their licences or because they belong to the cluster: pmemd and pmemd.cuda of Amber (the
dynamics on GPUs), Gaussian and ORCA. They are lines of the site profile.
U
}

nombre="" modo="" ambertools=auto conda_dada="" bashrc=preguntar si=no seco=no
while (( $# )); do
    case "$1" in
        -h|--help) uso; exit 0 ;;
        --local) modo=local ;;
        --ambertools) ambertools=si ;;
        --no-ambertools) ambertools=no ;;
        --conda) [[ -n "${2:-}" ]] || { echo "--conda needs the folder of a conda" >&2; exit 2; }
                 conda_dada="$2"; shift ;;
        --bashrc) bashrc=si ;;
        --no-bashrc) bashrc=no ;;
        --yes|-y) si=si ;;
        --dry-run) seco=si ;;
        -*) echo "makep install has no option $1 (makep install -h)" >&2; exit 2 ;;
        *) [[ -z "$nombre" ]] || { echo "makep install takes one name, and it has $nombre and $1" >&2; exit 2; }
           nombre="$1" ;;
    esac
    shift
done
if [[ -n "$nombre" && ! "$nombre" =~ ^[A-Za-z0-9_-]+$ ]]; then
    echo "the name of the site profile takes letters, digits, _ and -: $nombre" >&2; exit 2
fi

falla() { echo "ERROR: $*" >&2; exit 1; }
paso() { echo; echo "== $*"; }
pregunta() {  # pregunta "texto": sí con --yes; sin terminal, no
    [[ "$si" == si ]] && return 0
    [[ -t 0 ]] || return 1
    local r; read -r -p "$1 [y/N] " r; [[ "$r" == [yY]* ]]
}

[[ "$RAIZ" != *[[:space:]]* ]] || falla "makep cannot be in a path with spaces, and it is in $RAIZ"
command -v make > /dev/null || falla "make is not in the PATH: makep runs its commands with it (install GNU make)"
[[ -w "$RAIZ" ]] || falla "$RAIZ cannot be written: whoever installed this copy of makep runs makep install"
[[ -n "$modo" ]] || { command -v sinfo > /dev/null && modo=slurm || modo=local; }
# module, si el cluster lo tiene: en un guion no siempre está cargado
command -v module > /dev/null || { [[ -r /etc/profile ]] && source /etc/profile > /dev/null 2>&1; }

# ---- 1. conda
paso "1/4 conda"
con_conda() { [[ -n "$1" && -x "$1/bin/conda" && -f "$1/etc/profile.d/conda.sh" ]]; }
busca_conda() {  # deja en BASE un conda: el dado, el que hizo env/, el de la terminal, el del home o el de un módulo
    local c
    if [[ -n "$conda_dada" ]]; then
        BASE="${conda_dada%/}"; con_conda "$BASE" || falla "--conda $conda_dada: there is no bin/conda in it"
        return 0
    fi
    for c in "$(cat "$ENTORNO/makep_conda" 2>/dev/null)" "$(dirname "$(dirname "${CONDA_EXE:-/x/x/x}")")" \
             "$RAIZ/conda" "$HOME/miniforge3" "$HOME/mambaforge" "$HOME/miniconda3" "$HOME/anaconda3"; do
        con_conda "$c" && { BASE="$c"; return 0; }
    done
    command -v module > /dev/null || return 1
    for c in conda miniforge miniforge3 mambaforge miniconda miniconda3 anaconda anaconda3; do
        # en una subshell: el módulo no se queda cargado aquí
        c="$(module load "$c" > /dev/null 2>&1; [[ -x "${CONDA_EXE:-}" ]] || CONDA_EXE="$(type -P conda)"
             [[ -n "$CONDA_EXE" ]] && dirname "$(dirname "$CONDA_EXE")")"
        con_conda "$c" && { BASE="$c"; return 0; }
    done
    return 1
}
BASE=""
if busca_conda; then
    echo "conda: $BASE"
elif [[ "$seco" == si ]]; then
    echo "no conda here: it would ask to install Miniforge in $RAIZ/conda"
elif pregunta "There is no conda here. Install Miniforge in $RAIZ/conda (about 500 MB)?"; then
    guion="$(mktemp)"
    curl -fsSL "$MINIFORGE" -o "$guion" && bash "$guion" -b -p "$RAIZ/conda" > /dev/null
    rc=$?; rm -f "$guion"
    (( rc == 0 )) || falla "Miniforge could not be installed from $MINIFORGE"
    BASE="$RAIZ/conda"; echo "conda: $BASE"
else
    falla "there is no conda here: --yes installs Miniforge in $RAIZ/conda, and --conda FOLDER uses yours"
fi

# ---- 2. el entorno
paso "2/4 the environment of makep ($ENTORNO)"
hay_amber() {  # Amber en esta terminal o en un módulo: con él, AmberTools en el entorno sobra
    [[ -n "${AMBERHOME:-}" ]] && return 0
    type -P sander > /dev/null && return 0
    command -v module > /dev/null && module -t avail amber 2>&1 | grep -qiE '^amber(tools)?(/|$)'
}
if [[ "$ambertools" == auto ]]; then
    if hay_amber; then ambertools=no; echo "Amber is already here: without AmberTools"
    else ambertools=si; echo "no Amber here: with AmberTools"; fi
fi
receta="$(mktemp --suffix=.yml)"; trap 'rm -f "$receta"' EXIT
# el name de environment.yml no: el entorno va en una carpeta. AmberTools, delante de pip
awk -v at="$ambertools" '/^name:/ { next } /^ *- pip *$/ && at == "si" { print "  - ambertools" } { print }' \
    "$RAIZ/environment.yml" > "$receta"
if [[ -x "$ENTORNO/bin/python3" ]] && cmp -s "$receta" "$ENTORNO/makep_environment.yml"; then
    echo "it is already there and up to date"
elif [[ "$seco" == si ]]; then
    echo "it would be made with:"; grep -E '^ +- ' "$receta" | grep -v 'pip:'
else
    nuevo=si; orden=(create -y); [[ -x "$ENTORNO/bin/python3" ]] && { nuevo=no; orden=(update); }
    [[ "$nuevo" == no || ! -e "$ENTORNO" ]] || falla "$ENTORNO is there and is not an environment of conda: move it"
    registro="$RAIZ/install.log"  # lo que escribe conda: solo se enseña si falla
    echo "conda env ${orden[0]}: it takes some minutes (its messages, in $registro)"
    if ! PYTHONPATH="" "$BASE/bin/conda" env "${orden[@]}" -q -p "$ENTORNO" -f "$receta" > "$registro" 2>&1; then
        tail -n 25 "$registro" >&2
        # uno a medias no vale, y la próxima vez parecería hecho
        [[ "$nuevo" == si && -d "$ENTORNO/conda-meta" ]] && rm -rf "$ENTORNO"
        falla "conda could not make the environment (its message is above). Without internet here, conda needs the" \
              "proxy of the cluster (proxy_servers in ~/.condarc)"
    fi
    cp "$receta" "$ENTORNO/makep_environment.yml"; echo "$BASE" > "$ENTORNO/makep_conda"
    echo "made: $("$ENTORNO/bin/python3" --version)"
fi

# ---- 3. el perfil de sitio
paso "3/4 the site profile"
source "$RAIZ/prog_bash/perfil.sh"
perfil="$(_makep_perfil)"
if [[ -n "$perfil" && -f "$perfil" ]]; then
    echo "$perfil (it stays as it is)"
else
    if [[ -z "$nombre" ]]; then
        [[ "$modo" == slurm ]] && nombre="$(scontrol show config 2>/dev/null | awk '$1 == "ClusterName" { print $3 }')"
        [[ -n "$nombre" ]] || { nombre="$(hostname -s 2>/dev/null || hostname)"; }
        nombre="$(printf '%s' "$nombre" | tr -c 'A-Za-z0-9_-' '_')"
    fi
    opciones=(init "$nombre"); [[ "$modo" == local ]] && opciones+=(--local)
    if [[ "$seco" == si ]]; then
        echo "it would run: makep site ${opciones[*]}"
    else
        CONDA_EXE="$BASE/bin/conda" "$(_makep_python)" "$RAIZ/core_37/perfil_sitio.py" "${opciones[@]}" \
            || falla "makep site ${opciones[*]} could not write the profile"
    fi
fi

# ---- 4. ~/.bashrc
paso "4/4 ~/.bashrc"
linea="source $RAIZ/prog_bash/makep.bash"
if grep -qF "prog_bash/makep.bash" "$HOME/.bashrc" 2>/dev/null; then
    echo "it already loads a makep: $(grep -F "prog_bash/makep.bash" "$HOME/.bashrc" | tail -1)"
elif [[ "$seco" == si ]]; then
    echo "it would ask to add: $linea"
elif [[ "$bashrc" == si ]] ||
        { [[ "$bashrc" == preguntar && -t 0 ]] && si=no pregunta "Add '$linea' to ~/.bashrc?"; }; then
    printf '\n# makep\n%s\n' "$linea" >> "$HOME/.bashrc"
    echo "added: $linea"
else
    echo "not added. To load makep in a terminal: $linea"
fi
[[ "$seco" == si ]] && exit 0

paso "makep doctor"
"$(_makep_python)" "$RAIZ/core_37/doctor.py"
rc=$?
echo
echo "makep is installed. In a new terminal (or after: $linea): makep help"
exit $rc
