# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Seguir un paso de la equilibración que pmemd.cuda ha parado (sub_eq.sh, en el nodo; Python 3.7, sin numpy):

    ERROR: Calculation halted.  Periodic box dimensions have changed too much from their initial values.

El código de GPU no rehace sus celdas de la rejilla cuando la caja cambia en NPT (la densidad todavía lejos de la del
equilibrio: el primer NPT tras calentar en NVT, una membrana), y lo que dice el manual de Amber es seguir desde el
último restart, las veces que haga falta: así se hacen celdas nuevas. Escribe la entrada del trozo siguiente,
<paso>_part<N+1>.in, desde la del paso (<paso>.in):

- nstlim = lo que falta: el restart dice su tiempo (utils.tiempo_restart) y lo hecho es (ese tiempo - el de la partida
  del paso) / dt (con irest=0 el paso empezó en t, 0 por defecto)
- irest=1, ntx=5 (sigue con las velocidades del restart), ig + SEMILLA·N si la semilla era fija (si no, el ruido del
  termostato repetiría el del principio del paso), ntwr como mucho NTWR (si se para antes del siguiente restart, no
  hay desde dónde seguir)
- las rampas de &wt (TEMP0...) movidas a lo que falta (la que ya acabó, fuera; la que va por la mitad, desde el valor
  de ahora)

Los ficheros de DUMPAVE / LISTOUT del trozo parado pasan a <nombre>_part<N>... (el siguiente los pisaría).

    python seguir_paso.py --input eq_press.in --start x_eq_step3.rst --restart x_eq_press.rst --part 1 \\
        --out eq_press_part2.in

Acaba con 1 (y no escribe nada) si el restart no tiene pasos de este paso o no ha avanzado desde el trozo anterior.
"""

import argparse
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from utils import tiempo_restart  # noqa: E402

SEMILLA = 1000     # ig del trozo N+1 = ig + SEMILLA·N
NTWR = 1000        # ntwr de los trozos que siguen (como mucho)
MAX_PARTES = 20    # sub_eq.sh no sigue más veces (y status lo dice)
MARCA = "makep continuation"
RE_CONTINUACION = re.compile(MARCA + r": part (\d+) of (\S+) from step (\d+) of (\d+)")
_RE_CITA = re.compile(r"'[^']*'|\"[^\"]*\"")
_RE_CLAVE = r"(?<![\w%])({})\s*=\s*([^,\s/]+)"


def numero(texto):
    """'0.002', '2.0d-3', '500000' -> float"""
    return float(str(texto).strip().lower().replace("d", "e"))


def bloque_cntrl(texto):
    """(inicio, fin) del cuerpo de &cntrl en el texto de la entrada (tras '&cntrl', hasta la línea de '/' o '&end')"""
    m = re.search(r"&cntrl\b", texto, re.I)
    if not m:
        raise ValueError("no &cntrl namelist")
    fin = re.search(r"^\s*(/|&end)\s*$|/\s*$", texto[m.end():], re.M | re.I)
    if not fin:
        raise ValueError("the &cntrl namelist does not end")
    return m.end(), m.end() + fin.start()


def leer(cuerpo):
    """{clave en minúsculas: valor en texto} de un namelist (sin mirar dentro de las comillas: máscaras)"""
    sin_citas = _RE_CITA.sub("''", cuerpo)
    return {k.lower(): v for k, v in re.findall(_RE_CLAVE.format(r"[A-Za-z_]\w*"), sin_citas)}


def poner(cuerpo, clave, valor):
    """El cuerpo del namelist con clave = valor (cambiada donde esté, fuera de las comillas, o añadida delante)"""
    citas = [m.span() for m in _RE_CITA.finditer(cuerpo)]
    hecho = []

    def cambiar(m):
        if any(a <= m.start() < b for a, b in citas):
            return m.group(0)
        hecho.append(1)
        return m.group(0)[:m.start(2) - m.start()] + str(valor)

    nuevo = re.sub(_RE_CLAVE.format(re.escape(clave)), cambiar, cuerpo, flags=re.I)
    return nuevo if hecho else f"\n      {clave}={valor}," + cuerpo


def ajustar_rampas(texto, hechos):
    """Las tarjetas &wt con istep1/istep2 (TEMP0, REST...) en los pasos del trozo que sigue tras 'hechos' pasos: la
    que ya acabó se quita, la que va por la mitad empieza en el valor de ahora (lineal), las demás se adelantan.
    END y DUMPFREQ (su istep1 es una frecuencia) quedan igual"""
    def cambiar(m):
        cuerpo = m.group(1)
        tipo = re.search(r"type\s*=\s*['\"]?(\w+)", cuerpo, re.I)
        if not tipo or tipo.group(1).upper() in ("END", "DUMPFREQ"):
            return m.group(0)
        v = leer(cuerpo)
        if "istep1" not in v:
            return m.group(0)
        i1, i2 = int(numero(v["istep1"])), int(numero(v.get("istep2", 0)))
        if i2 > 0 and hechos >= i2:
            return ""
        if i2 > i1 and hechos > i1 and "value1" in v and "value2" in v:
            v1, v2 = numero(v["value1"]), numero(v["value2"])
            cuerpo = poner(cuerpo, "value1", f"{v1 + (v2 - v1) * (hechos - i1) / (i2 - i1):.4f}")
        cuerpo = poner(cuerpo, "istep1", max(0, i1 - hechos))
        if i2 > 0:
            cuerpo = poner(cuerpo, "istep2", i2 - hechos)
        return "&wt" + cuerpo + "/"
    return re.sub(r"&wt\b(.*?)/", cambiar, texto, flags=re.I | re.S)


def con_parte(nombre, parte):
    """'restraints_k10_eq_press.ave.md' -> 'restraints_k10_eq_press_part1.ave.md'"""
    i = nombre.find(".")
    return nombre[:i] + f"_part{parte}" + nombre[i:] if i > 0 else f"{nombre}_part{parte}"


def con_parte_restart(restart, parte):
    """El nombre que sub_eq.sh le da al restart del trozo parado: x_eq_press.rst -> x_eq_press_part1.rst"""
    base, ext = os.path.splitext(os.path.basename(restart))
    return f"{base}_part{parte}{ext}"


def continuacion(ruta):
    """(parte, paso, desde, total) de la línea que seguir_paso pone en la entrada de un trozo, o None"""
    try:
        with open(ruta, errors="replace") as f:
            m = RE_CONTINUACION.search(f.read(2000))
    except OSError:
        return None
    return (int(m.group(1)), m.group(2), int(m.group(3)), int(m.group(4))) if m else None


def ultima_continuacion(paso, carpeta="."):
    """La del trozo más alto de un paso que hay en la carpeta (sub_eq.sh la copia al empezarlo), o None"""
    partes = []
    for f in os.listdir(carpeta):
        m = re.fullmatch(re.escape(paso) + r"_part(\d+)\.in", f)
        if m:
            partes.append((int(m.group(1)), os.path.join(carpeta, f)))
    for _, ruta in sorted(partes, reverse=True):
        c = continuacion(ruta)
        if c:
            return c
    return None


def seguir(entrada, partida, restart, parte, salida):
    """Escribe la entrada del trozo parte + 1 (salida) y devuelve (hechos, nstlim). ValueError si no se puede"""
    with open(entrada, errors="replace") as f:
        texto = f.read()
    a, b = bloque_cntrl(texto)
    c = leer(texto[a:b])
    nstlim, dt = int(numero(c.get("nstlim", 1))), numero(c.get("dt", 0.001))
    irest = int(numero(c.get("irest", 0)))
    t0 = tiempo_restart(partida) if irest == 1 else numero(c.get("t", 0.0))
    t1 = tiempo_restart(restart)
    if t0 is None:
        raise ValueError(f"cannot read the time of {partida}")
    if t1 is None:
        raise ValueError(f"cannot read the time of {restart}")
    hechos = int(round((t1 - t0) / dt))
    if hechos <= 0:
        raise ValueError(f"{restart} is from the start of the step ({t1:g} ps, the step started at {t0:g} ps)")
    if hechos >= nstlim:
        raise ValueError(f"{restart} is from step {hechos} of {nstlim}: nothing left, but pmemd did not end")
    paso = os.path.splitext(os.path.basename(entrada))[0]
    previa = continuacion(os.path.join(os.path.dirname(entrada), f"{paso}_part{parte}.in")) if parte > 1 else None
    if previa and hechos <= previa[2]:
        raise ValueError(f"no progress since the last restart (step {hechos}): pmemd stops before writing another "
                         "one")
    cuerpo = texto[a:b]
    for clave, valor in (("nstlim", nstlim - hechos), ("irest", 1), ("ntx", 5)):
        cuerpo = poner(cuerpo, clave, valor)
    ig = int(numero(c.get("ig", -1)))
    if ig > 0:
        cuerpo = poner(cuerpo, "ig", ig + SEMILLA * parte)
    ntwr = int(numero(c.get("ntwr", 0)))
    if ntwr > NTWR:
        cuerpo = poner(cuerpo, "ntwr", NTWR)
    resto = ajustar_rampas(texto[b:], hechos)
    # Lo que escribió el trozo parado con las restricciones de nmropt (el siguiente lo pisaría)
    for nombre in re.findall(r"^\s*(?:DUMPAVE|LISTOUT)\s*=\s*(\S+)", resto, re.M | re.I):
        if nombre.upper() != "POUT" and os.path.isfile(nombre):
            os.replace(nombre, con_parte(nombre, parte))
    lineas = (texto[:a] + cuerpo + resto).split("\n")
    nota = (f"# {MARCA}: part {parte + 1} of {paso} from step {hechos} of {nstlim} ({nstlim - hechos} left). "
            "pmemd.cuda stopped because the box changed too much (the GPU code does not rebuild its grid cells): "
            f"it goes on from {con_parte_restart(restart, parte)}")
    lineas.insert(1, nota)
    with open(salida, "w") as f:
        f.write("\n".join(lineas))
    return hechos, nstlim


def main(argv=None):
    p = argparse.ArgumentParser(description="Input to go on with an Amber step that pmemd.cuda stopped (the box "
                                            "changed too much) from its last restart")
    p.add_argument("--input", required=True, help="Input of the step (<step>.in)")
    p.add_argument("--start", required=True, help="Starting structure of the step (-c of its first run)")
    p.add_argument("--restart", required=True, help="Last restart of the run that stopped")
    p.add_argument("--part", type=int, required=True, help="Number of the run that stopped (1 the first)")
    p.add_argument("--out", required=True, help="Input of the next part (<step>_part<N+1>.in)")
    args = p.parse_args(argv)
    paso = os.path.splitext(os.path.basename(args.input))[0]
    try:
        hechos, nstlim = seguir(args.input, args.start, args.restart, args.part, args.out)
    except (OSError, ValueError) as e:
        print(f"ERROR: cannot go on with {paso}: {e}")
        return 1
    print(f"{paso}: pmemd.cuda stopped at step {hechos} of {nstlim} because the box changed too much (the GPU code "
          f"does not rebuild its grid cells). Going on from its last restart: part {args.part + 1}, "
          f"{nstlim - hechos} steps left ({args.out})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
