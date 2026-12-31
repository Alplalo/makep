# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
El borrador de métodos del proyecto (methods.txt de su raíz, que escribe makep report del proyecto, y el Simulation
setup del report): la preparación del sistema (el methods.txt del build, prog_jobs/metodos.py), el protocolo de la
simulación desde las entradas de verdad (02_min/min*.in, rN/eq/*.in, rN/prod/mdin) y sus salidas, y un párrafo por
análisis hecho, de sus metadatos: el de cada uno, del parrafo_metodos de su módulo (informes.INFORMES), en el orden de
ORDEN_PARRAFOS. Antes vivía en prog_jobs/metodos.py: solo lo
usa el portal, y así cambiar la frase de un análisis no toca lo que importa el review. Las referencias (REFERENCIAS,
_Citas) y lo que lee las entradas de Amber (leer_cntrl, comentario) siguen en metodos, que también lo usa el build.
Python 3.7 (el portal), solo biblioteca estándar.
"""

import importlib
import os
import re

import informes
import vigencia
from metodos import REFERENCIAS, _Citas, _n, _y, comentario, leer_cntrl, leer_json
from modulos.config import META_JOBS
from utils import CLAVES_PROTOCOLO, META, NOMBRE_SERIE_EQ, RE_SALIDA_BLOQUE


# ------------------------------------------------------------------------------------------------ protocolo
# El protocolo de la simulación desde las entradas de verdad (02_min/min*.in, rN/eq/*.in, rN/prod/mdin) y sus
# salidas (programa y versión): lo escribe makep report del proyecto junto a la preparación del build
RE_MOTOR = re.compile(r"Amber (\d+) (SANDER|PMEMD)")
RE_RAMPA = re.compile(r"&wt\s+type\s*=\s*'TEMP0'\s*,\s*istep1\s*=\s*(\d+)\s*,\s*istep2\s*=\s*(\d+)\s*,\s*"
                      r"value1\s*=\s*([-\d.]+)\s*,\s*value2\s*=\s*([-\d.]+)", re.I)


def cita_amber(version):
    """La referencia de Amber de esa versión (como la pide su manual): un texto que hace de clave de _Citas"""
    anio = f"20{version}" if len(str(version)) == 2 else str(version)
    return f"Case D. A. et al. Amber {anio}. University of California, San Francisco, {anio}."


def _num(c, clave, defecto=0.0):
    try:  # con el exponente de Fortran (dt=2.0d-3)
        return float(str(c.get(clave, defecto)).lower().replace("d", "e"))
    except ValueError:
        return defecto


def motor(salidas):
    """('pmemd.cuda', '24') / ('sander', '26') de la primera salida de Amber que lo diga, o (None, None)"""
    for ruta in salidas:
        try:
            with open(ruta, errors="replace") as f:
                cabeza = "".join(next(f, "") for _ in range(20))
        except OSError:
            continue
        m = RE_MOTOR.search(cabeza)
        if m:
            ruta_exe = re.search(r"Executable path:\s*(\S+)", cabeza)
            nombre = os.path.basename(ruta_exe.group(1)) if ruta_exe else m.group(2).lower()
            if m.group(2) == "PMEMD" and "cuda" in nombre.lower():
                nombre = "pmemd.cuda"
            elif m.group(2) == "PMEMD":
                nombre = "pmemd"
            else:
                nombre = "sander"
            return nombre, m.group(1)
    return None, None


def ensemble(c):
    """'NVT' / 'NPT' / 'semi-isotropic NPT', y sin termostato (ntt = 0, lo de Amber por defecto) 'NVE' / 'NPH': antes
    una producción con ntt=0 salía "NVT ensemble at 300 K"."""
    termostato = _num(c, "ntt", 0) != 0
    if _num(c, "ntb", 1) != 2 and _num(c, "ntp", 0) == 0:
        return "NVT" if termostato else "NVE"
    if not termostato:
        return "NPH"
    return "semi-isotropic NPT" if _num(c, "ntp") == 3 else "NPT"


def con_presion(c):
    """¿Con barostato? (NPT, semi-isotropic NPT, NPH)"""
    return ensemble(c) not in ("NVT", "NVE")


def _ps(c):
    return _num(c, "nstlim") * _num(c, "dt", 0.001)


def _tiempo(ps):
    """'500 ps' / '5 ns' / '1 µs'"""
    if ps >= 1e6 and abs(ps / 1e6 - round(ps / 1e6, 2)) < 1e-6:
        return f"{ps / 1e6:g} µs"
    return f"{ps / 1000:g} ns" if ps >= 1000 else f"{ps:g} ps"


def tramos(numeros):
    """[3, 4, 5, 9] -> '3-5, 9': los seguidos, juntos"""
    res, inicio = [], None
    for k, n in enumerate(numeros):
        if inicio is None:
            inicio = n
        if k + 1 == len(numeros) or numeros[k + 1] != n + 1:
            res.append(f"{inicio}" if n == inicio else f"{inicio}-{n}")
            inicio = None
    return ", ".join(res)


def semillas_eq(replicas):
    """La frase de las semillas (ig) de la equilibración de cada réplica, leídas de sus entradas en orden (makep
    replicas les da una a cada una y las apunta en replicas.json; un ig ausente es el 71277 de Amber). Antes methods.txt
    solo decía que estaban en replicas.json. Con las de los trozos de un paso que siguió desde su último restart
    (<paso>_partN.in de seguir_paso.py, con ig + 1000·N: sin ellas, la dinámica no se repite con las que se dicen),
    detrás de las de los pasos, que siguen en el formato de tramos. '' si no hay entradas"""
    partes = []
    for nombre, eq, _ in replicas:
        pasos = pasos_eq(eq)
        igs = [int(_num(leer_cntrl(r)[0], "ig", 71277)) for r in pasos]
        if igs:
            seguidas = []
            for k, r in enumerate(pasos, start=1):
                otras = [str(int(_num(leer_cntrl(x)[0], "ig", 71277))) for x in partes_paso(r)]
                if otras:
                    seguidas.append(f"{_y(otras)} in step {k}")
            partes.append((nombre, tramos(igs) + (f", and {_y(seguidas)} where it went on from its last restart"
                                                  if seguidas else "")))
    if not partes:
        return ""
    if len(partes) == 1:
        return f"The random seeds (ig) of the equilibration steps, in order, were {partes[0][1]}."
    return ("The random seeds (ig) of the equilibration steps, in order, were "
            + _y(f"{n} ({s})" for n, s in partes) + ".")


def pasos_eq(carpeta):
    """Las entradas de la equilibración en orden (eq_heat, eq_step2..N, eq_press)"""
    nombres = [f for f in os.listdir(carpeta) if re.fullmatch(r"eq_(heat|press|step\d+)\.in", f)] \
        if os.path.isdir(carpeta) else []

    def orden(f):
        m = re.match(r"eq_step(\d+)", f)
        return (0, 0) if f.startswith("eq_heat") else (2, 0) if f.startswith("eq_press") else (1, int(m.group(1)))
    return [os.path.join(carpeta, f) for f in sorted(nombres, key=orden)]


def partes_paso(entrada):
    """Las entradas de los trozos que siguen de un paso de la equilibración (eq_press.in -> eq_press_part2.in,
    eq_press_part3.in...: seguir_paso.py), en orden"""
    carpeta, paso = os.path.dirname(entrada), os.path.basename(entrada)[:-len(".in")]
    hay = []
    for f in (os.listdir(carpeta) if os.path.isdir(carpeta) else []):
        m = re.fullmatch(re.escape(paso) + r"_part(\d+)\.in", f)
        if m:
            hay.append((int(m.group(1)), os.path.join(carpeta, f)))
    return [r for _, r in sorted(hay)]


def seguidos_eq(replicas, pasos):
    """[(nº del paso desde 1, réplicas)]: los pasos que pmemd.cuda paró (la caja cambió demasiado) y sub_eq.sh siguió
    desde su último restart (<x>_<paso>_partN.o en la carpeta de la eq, seguir_paso.py)"""
    en = {}
    for _, eq, _ in replicas:
        for f in (os.listdir(eq) if os.path.isdir(eq) else []):
            m = re.search(r"_(eq_(?:heat|press|step\d+))_part\d+\.o$", f)
            if m and m.group(1) in pasos:
                en.setdefault(m.group(1), set()).add(eq)
    return [(pasos.index(paso) + 1, len(en[paso])) for paso in pasos if paso in en]


RE_DISANG = re.compile(r"^\s*DISANG\s*=\s*(\S+)", re.M)


def restricciones_distancia(eq, entradas):
    """(fichero, restricciones, [constantes]) del .list de --restraints de la equilibración: el DISANG de sus entradas
    (en agua) o el --extra de sub_eq.sh (con membrana: restricciones.py lo pone detrás de los diedros de los lípidos en
    cada <paso>.rest). None si no hay. Las restricciones, None si no se puede leer el fichero"""
    lista = None
    for ruta in entradas:
        for f in RE_DISANG.findall(leer_cntrl(ruta)[1]):
            if not re.fullmatch(r"(eq_\w+|min)\.rest", f):
                lista = f
    if lista is None:
        try:
            with open(os.path.join(eq, "sub_eq.sh"), errors="replace") as f:
                m = re.search(r"--extra\s+(\S+)", f.read())
        except OSError:
            m = None
        lista = m.group(1).strip("'\"") if m else None
    if not lista:
        return None
    try:
        with open(os.path.join(eq, lista), errors="replace") as f:
            texto = f.read()
    except OSError:
        return lista, None, []
    ks = sorted({float(x) for x in re.findall(r"\brk2\s*=\s*(-?[\d.]+)", texto, re.I)})
    return lista, len(re.findall(r"&rst\b", texto, re.I)), ks


def _bloques(prod):
    """Bloques hechos de la producción de una carpeta (las salidas de pmemd que acabaron: Final Performance Info)"""
    hechos = 0
    for f in os.listdir(prod) if os.path.isdir(prod) else []:
        if RE_SALIDA_BLOQUE.search(f):
            try:
                with open(os.path.join(prod, f), errors="replace") as fh:
                    if "Final Performance Info" in fh.read():
                        hechos += 1
            except OSError:
                pass
    return hechos


_RE_MIN_DERIVADO = re.compile(r"#\s*Minimization of (.+?) \(the new ligand of a derived system\) and the (\d+) "
                              r"residues with an\s*\n#\s*atom within (\S+) A of it \((\d+) atoms\)")
_RE_FINAL_MIN = re.compile(r"FINAL RESULTS.*?NSTEP\s+ENERGY.*?\n\s*(\d+)\s", re.S)


def _rango(valores, formato="{:,}"):
    """'48' o '48 to 51'"""
    a, b = min(valores), max(valores)
    return formato.format(a) if a == b else f"{formato.format(a)} to {formato.format(b)}"


def minimizacion_derivada(replicas, cita):
    """La frase de la minimización localizada de las réplicas de un proyecto derivado (eq_min.in y <name>_eq_min.o de
    cada una): lo que se movió en cada una (no solo en la primera) y los ciclos que hizo de verdad (como mucho
    maxcyc: pmemd para antes si la búsqueda en línea falla, REPEATED LINMIN FAILURE)"""
    c, texto = leer_cntrl(os.path.join(replicas[0][1], "eq_min.in"))
    sujeto = comentario(texto, "Positional restraints")
    movidos, salidas, hechos, linmin = [], [], [], 0
    for _, eq, _ in replicas:
        ruta = os.path.join(eq, "eq_min.in")
        if not os.path.isfile(ruta):
            continue
        with open(ruta, errors="replace") as f:
            m = _RE_MIN_DERIVADO.search(f.read())
        if m:
            movidos.append((m.group(1).strip(), int(m.group(2)), m.group(3), int(m.group(4))))
        for o in sorted(x for x in os.listdir(eq) if x.endswith("_eq_min.o")):
            salidas.append(os.path.join(eq, o))
            with open(os.path.join(eq, o), errors="replace") as f:
                salida = f.read()
            n = _RE_FINAL_MIN.search(salida)
            if n:
                hechos.append(int(n.group(1)))
                linmin += "REPEATED LINMIN FAILURE" in salida
    prog, version = motor(salidas)
    maxcyc, ncyc = int(_num(c, "maxcyc")), int(_num(c, "ncyc"))
    cuantas = "Each replica" if len(replicas) > 1 else "The system"
    texto = (f"{cuantas} was first minimized locally"
             + (f" with {prog} (Amber {version}{cita(cita_amber(version))})" if prog else "")
             + f" (at most {maxcyc:,} steps, the first {ncyc:,} of steepest descent"
             + (f". It stopped after {_rango(hechos)} steps" + (
                 ", when the line search could not lower the energy further" if linmin == len(hechos) else
                 f" ({linmin} of {len(hechos)} when the line search could not lower the energy further)"
                 if linmin else "") if hechos and max(hechos) < maxcyc else "") + ")")
    if movidos:
        lig = movidos[0][0]
        texto += (f": {lig} (the new ligand) and the {_rango([x[1] for x in movidos])} residues with an atom "
                  f"within {movidos[0][2]} A of it ({_rango([x[3] for x in movidos])} atoms"
                  + (", depending on the replica" if len(movidos) > 1 and len({(x[1], x[3]) for x in movidos}) > 1
                     else "") + ") moved")
    return texto + (f", with positional restraints to the starting structure (kcal/mol/Å²: {sujeto})" if sujeto
                    else "") + "."


def protocolo(carpeta_min, replicas, cita, temperatura=None):
    """
    El párrafo del protocolo: la minimización (carpeta_min/min*.in), la equilibración y la producción (las de la
    primera réplica: makep replicas las escribe todas igual, con otras semillas), cuántas réplicas y cuánto lleva cada
    una. replicas = [(nombre, carpeta eq, carpeta prod)]. '' si no hay minimización
    """
    p = []
    mins = sorted(f for f in os.listdir(carpeta_min) if re.fullmatch(r"min\d+\.in", f)) \
        if os.path.isdir(carpeta_min) else []
    # un proyecto derivado (makep system derive) no tiene minimización del proyecto: cada réplica minimiza alrededor
    # del ligando nuevo al empezar su equilibración (eq_min.in)
    min_derivado = os.path.join(replicas[0][1], "eq_min.in") if replicas else None
    if not mins and min_derivado and os.path.isfile(min_derivado):
        p.append(minimizacion_derivada(replicas, cita))
    elif not mins:
        return ""
    prog, version = motor(sorted(os.path.join(carpeta_min, os.path.splitext(f)[0] + ".o") for f in mins)) \
        if mins else (None, None)
    etapas = []
    for f in mins:
        c, texto = leer_cntrl(os.path.join(carpeta_min, f))
        que = None
        for linea in texto.splitlines()[:4]:
            m = re.match(r"#\s*Minimization of (.+)", linea)
            if m:  # (las de [general] min_free, por sus residuos: "the side chains of A:20, A:23")
                que = m.group(1).strip().replace(" (min_free)", "")
        if not que:
            que = (f"the atoms of {c['bellymask']}" if c.get("bellymask") else "the whole system")
        n, sd = int(_num(c, "maxcyc")), int(_num(c, "ncyc"))
        diedros = " with the lipid dihedrals restrained" if "DISANG" in texto else ""
        # makep min --continue: los ciclos de este paso hechos antes (el comentario de su min2.in)
        antes = re.search(r"after (\d+) cycles of this step before", texto)
        etapas.append(f"{que}{diedros} ({n:,} steps, the first {min(sd, n):,} of steepest descent"
                      + (f", after {int(antes.group(1)):,} steps of the same stage in earlier runs" if antes else "")
                      + ")")
    orden = "" if not etapas else (
        etapas[0] if len(etapas) == 1 else f"first {etapas[0]}, then " + ", then ".join(etapas[1:-1])
        + (" and " if len(etapas) > 2 else "") + f"finally {etapas[-1]}" if len(etapas) > 2
        else f"first {etapas[0]} and then {etapas[1]}")
    if mins:
        p.append(f"The system was minimized in {len(etapas)} stage{'s' if len(etapas) > 1 else ''}"
                 + (f" with {prog} (Amber {version}{cita(cita_amber(version))})" if prog else "") + ": " + orden
                 + ".")
    if not replicas:
        return " ".join(p)
    nombre, eq, prod = replicas[0]
    entradas = pasos_eq(eq)
    if entradas:
        prog_eq, v_eq = motor(sorted(os.path.join(eq, f) for f in os.listdir(eq)
                                     if re.search(r"_eq_(heat|press|step\d+)\.o$", f)))
        frases, primero_restr, dt_antes = [], True, None
        for k, ruta in enumerate(entradas):
            c, texto = leer_cntrl(ruta)
            ps, ens = _ps(c), ensemble(c)
            rampa = RE_RAMPA.search(texto)
            restr = comentario(texto, "Positional restraints")
            diedros = comentario(texto, "Lipid dihedrals")
            if restr is None and c.get("restraint_wt"):  # una entrada propia con restraintmask
                restr = f"{c.get('restraintmask', 'restraintmask')} {c['restraint_wt']}"
            libre = not restr or restr == "none"
            frase = f"{_tiempo(ps)} {ens}"
            if k == 0 and not rampa and _num(c, "irest", 0) == 0 and _num(c, "tempi"):
                frase += f" with new velocities at {_num(c, 'tempi'):g} K"
            if rampa:
                t0, t1 = float(rampa.group(3)), float(rampa.group(4))
                calentar = (int(rampa.group(2)) - int(rampa.group(1))) * _num(c, "dt", 0.001)
                frase += f" heating from {t0:g} to {t1:g} K in {_tiempo(calentar)}"
            if _num(c, "dt") != dt_antes:
                frase += f" (time step {_num(c, 'dt') * 1000:g} fs)"
            dt_antes = _num(c, "dt")
            if libre:
                frase += " without restraints"
            elif primero_restr:
                frase += f" with positional restraints to the minimized structure (kcal/mol/Å²: {restr})"
                primero_restr = False
            else:
                frase += f" with {restr}"
            if diedros and not re.match(r"0(\.0*)?\s", diedros):
                frase += f" and lipid dihedral restraints ({diedros})"
            frases.append(frase)
        p.append(f"{'Each replica' if len(replicas) > 1 else 'The system'} was then equilibrated in {len(frases)} "
                 "steps"
                 + (f" with {prog_eq} (Amber {v_eq})" if prog_eq else "") + ": " + _y(frases) + ".")
        if semillas_eq(replicas):
            p.append(semillas_eq(replicas))
        # las de --restraints (un .list propio con restricciones de distancia, ángulo o diedro), en todos los pasos
        dist = restricciones_distancia(eq, entradas)
        if dist:
            lista, n, ks = dist
            p.append(f"All equilibration steps also had the {'' if n is None else f'{_n(n)} '}restraints of {lista}"
                     " (Amber NMR restraints" + (f", rk2 = {', '.join(f'{k:g}' for k in ks)}" if ks else "") + ").")
        seguidos = seguidos_eq(replicas, [os.path.splitext(os.path.basename(r))[0] for r in entradas])
        if seguidos:
            varios = len(seguidos) > 1
            p.append(f"Equilibration step{'s' if varios else ''} "
                     + _y(f"{k}" + (f" (in {m} of {len(replicas)} replicas)" if len(replicas) > 1 else "")
                          for k, m in seguidos)
                     + " stopped when the box had changed too much for the GPU code of pmemd (it does not rebuild its "
                     f"grid cells) and went on from {'their' if varios else 'its'} last restart for the remaining "
                     "steps.")
    c, texto = leer_cntrl(os.path.join(prod, "mdin"))
    if c:
        # el motor de la salida de un bloque: .o, .out o .mdout (solo .o: la cita salía sin versión)
        prog_md, v_md = motor(sorted(os.path.join(prod, f) for f in os.listdir(prod) if RE_SALIDA_BLOQUE.search(f))[:1])
        bloque = _ps(c)
        hechos = [(n, _bloques(pr) * bloque) for n, _, pr in replicas]
        ns = [x for _, x in hechos]
        if ns and max(ns) == min(ns):
            cuanto = (f"of {_tiempo(ns[0])}" + (" each" if len(ns) > 1 else "")) if ns[0] else "(not run yet)"
        else:
            cuanto = "(" + ", ".join(f"{n} {_tiempo(x)}" for n, x in hechos) + ")"
        dt = _num(c, "dt") * 1000
        t = _num(c, "temp0", temperatura or 300)
        frase = (f"Production: {len(replicas)} replica{'s' if len(replicas) > 1 else ''} {cuanto}"
                 + (", each from its own starting structure with different random seeds for the thermostat"
                    if len(replicas) > 1 and min_derivado and os.path.isfile(min_derivado) else
                    ", from the same minimized structure with different random seeds for the thermostat"
                    if len(replicas) > 1 else "") + ", in blocks of "
                 f"{_tiempo(bloque)} in the {ensemble(c)} ensemble"
                 + (f" at {t:g} K" if _num(c, "ntt", 0) != 0 else " (no thermostat"
                    + (f": initial velocities at {_num(c, 'tempi'):g} K" if _num(c, "irest", 0) == 0
                       and _num(c, "tempi") else "") + ")")
                 + f" with a {dt:g} fs time step"
                 + (" (hydrogen mass repartitioning)" if dt > 2.5 else "")
                 + (f", coordinates saved every {_tiempo(_num(c, 'ntwx') * _num(c, 'dt'))}" if _num(c, "ntwx") else "")
                 + (f", with {prog_md} (Amber {v_md}{cita(cita_amber(v_md))})"
                    + (cita("pmemd_cuda") if prog_md == "pmemd.cuda" else "") if prog_md else "") + ".")
        p.append(frase)
        if int(_num(c, "ig", 71277)) == -1:  # makep prod no deja otra: cada bloque, la del reloj, que apunta
            p.append("Each production block took its random seed from the clock (ig = -1), recorded with the block in "
                     "prod_blocks.txt.")
        # el protocolo es el de la primera réplica: si el mdin de otra cambia algo de él, se dice (antes no se miraba)
        distintas = []
        for n_rep, _, pr in replicas[1:]:
            c2, _ = leer_cntrl(os.path.join(pr, "mdin"))
            # las claves de utils.CLAVES_PROTOCOLO, las mismas con que makep prod no envía otro mdin (antes una copia
            # a mano, sin ntr)
            dif = [f"{k} = {c2.get(k, '-')}" for k in CLAVES_PROTOCOLO if c2 and _num(c2, k, None) != _num(c, k, None)]
            if dif:
                distintas.append(f"{n_rep} ({', '.join(dif)})")
        if distintas:
            p.append(f"The production input of {_y(distintas)} is not that of {nombre}, the one described here.")
        detalles = []
        if _num(c, "ntc") == 2:
            detalles.append(f"bonds with hydrogens were constrained with SHAKE{cita('shake')}")
        if _num(c, "ntt") == 3:
            detalles.append(f"temperature was kept with a Langevin thermostat{cita('langevin')} (collision frequency "
                            f"{_num(c, 'gamma_ln'):g} ps-1)")
        ce, _ = leer_cntrl(entradas[-1]) if entradas else ({}, "")
        npt = c if con_presion(c) else ce
        if con_presion(npt):
            # la presión de pres0 (antes siempre "1 bar", también con pres0=100), 1 bar la de Amber
            baro, bar = _num(npt, "barostat", 1), f"pressure ({_num(npt, 'pres0', 1):g} bar)"
            detalles.append((f"{bar} with a Monte Carlo barostat" + cita("montecarlo") if baro == 2 else
                             f"{bar} with a Berendsen barostat{cita('berendsen')} (relaxation time "
                             f"{_num(npt, 'taup', 1):g} ps)") + (" in the NPT steps" if npt is ce else ""))
        if _num(c, "ntb", 1) > 0:
            detalles.append(f"long-range electrostatics with particle mesh Ewald{cita('pme')} and a cutoff of "
                            f"{_num(c, 'cut', 8):g} Å for the direct-space and Lennard-Jones interactions"
                            + (" (with the long-range correction of the Lennard-Jones energy and pressure)"
                               if _num(c, "vdwmeth", 1) == 1 else ""))
        if detalles:
            frase_d = _y(detalles)
            p.append(frase_d[0].upper() + frase_d[1:] + ".")
    return " ".join(p)


# Los análisis de los que methods.txt dice cómo se hicieron: el job y dónde deja sus metadatos (utils.guardar_meta),
# desde la carpeta de la producción de cada réplica. Los de config.META_JOBS (el "meta" de JOBS_CONFIG; la carpeta sin
# su makep_meta.json, que utils.leer_meta busca dentro), salvo los que methods.txt no describe. Antes era una lista a
# mano, otra copia de META_JOBS
SIN_METODOS = {"amb2gro": "a conversion to GROMACS, not an analysis"}
# Los análisis cuyo párrafo lee también su summary.json (en el "resumen" de sus metadatos): de MM-GBSA el nombre del
# ligando (9LI, no 9LI181) y los radios; de metals los criterios con que se hizo y el modelo de cada sitio; de
# membrane si había proteína (el perfil radial)
CON_RESUMEN = ("mmgbsa", "metals", "membrane", "pockets")
META_ANALISIS = tuple((job, os.path.dirname(r) if os.path.basename(r) == META else r)
                      for job, rutas in META_JOBS.items() if job not in SIN_METODOS for r in rutas)
# media ± error por bloques
CON_ERROR_BLOQUES = ("mmgbsa", "secstruct", "measures", "membrane", "ligand", "interactions")


def _ficha_con_q(ms):
    """True si las fichas de ligando de todas las réplicas son del método que da la fracción de contactos nativos de
    cada frame (Q) con su error por bloques (utils.METODOS, la versión 6). De las de antes, methods.txt dice lo que
    hicieron: la pose y el tiempo en el sitio"""
    return all((m.get("metodo") or 1) >= 6 for _, m in ms)


def metas_analisis(replicas):
    """{job: [(réplica, metadatos)]} de los análisis hechos en la producción de cada réplica (META_ANALISIS). Con
    los nombres de antes (medidas_results/, resumen.json) si no están los nuevos, como status (glob_preferente) y
    report (ruta_compat): antes methods.txt no decía las medidas de un proyecto de entonces"""
    from utils import glob_preferente, leer_meta, ruta_compat
    res = {}
    for nombre, _, prod in replicas:
        for job, donde in META_ANALISIS:
            for ruta in glob_preferente(os.path.join(prod, donde)):
                if "*" in donde and not os.path.isdir(ruta):  # mmgbsa_results/resumen.json de antes: no son metadatos
                    continue
                m = leer_meta(ruta)
                if m and m.get("job", job) == job:
                    if job in CON_RESUMEN:  # lo que el párrafo saca de su summary.json (CON_RESUMEN)
                        m = dict(m, resumen=leer_json(ruta_compat(os.path.join(ruta, "summary.json"))),
                                 carpeta_prod=prod)
                    res.setdefault(job, []).append((nombre, m))
    return res


def _opcion(metas, clave):
    """Los valores de una opción en los metadatos de esas réplicas, sin repetir y en orden (también listas)"""
    valores = []
    for _, m in metas:
        v = (m.get("opciones") or {}).get(clave)
        if v not in valores:
            valores.append(v)
    return valores


def _dice_extremos(m):
    """¿Dicen unos metadatos los dos extremos de su tramo? En ns, o en frames si no se sabe el tiempo por frame. Los de
    antes de tramo_ns, no"""
    return bool(m.get("tramo_ns") or (m.get("inicio") and m.get("fin") and not m.get("ns_por_frame")))


def _tramo_pedido(m):
    """El --range con que se hizo un análisis: 'all' si no se dio ninguno, y '' si sin él leyó solo una parte (rmsd,
    cluster y pca con --start y --stop): antes methods.txt decía que era toda la producción"""
    t, n = (m.get("opciones") or {}).get("tramo"), m.get("frames_trayectoria") or 0
    if t:
        return str(t)
    parte = (m.get("inicio") or 1) > 1 or (m.get("fin") or 0) < n
    return "" if parte and _dice_extremos(m) else "all"


def _tramo_leido(metas):
    """'250–500 ns' (o 'frames 2501–5000' si de alguna réplica no se sabe el tiempo por frame): el tramo que leyeron
    todas (vigencia.tramo). '' si no leyeron el mismo, y None si los metadatos de alguna no lo dicen (_dice_extremos)"""
    ms = [m for _, m in metas]
    if not all(_dice_extremos(m) for m in ms):
        return None
    if len(vigencia.tramos_leidos(ms)) > 1:
        return ""
    return vigencia.tramo(next((m for m in ms if not m.get("tramo_ns")), ms[0]))


def _sobre(metas, n_replicas):
    """' over the last 50 % of each replica' (el tramo de los metadatos) y ' (in 2 of 3 replicas)' si no está en
    todas. Toda la dinámica o un porcentaje, si es lo que se pidió en todas; si no, con sus dos extremos
    (_tramo_leido), y si es el mismo en todas lo dice lo que leyeron, no lo que se escribió: '250ns-' y '50%' pueden
    ser el mismo, y '250ns-' de dos réplicas que no duran igual son dos"""
    pedidos = {_tramo_pedido(m) for _, m in metas}
    t = pedidos.pop() if len(pedidos) == 1 else ""
    de = "each replica" if n_replicas > 1 else "the production"
    leido = None if t == "all" or t.endswith("%") else _tramo_leido(metas)
    if t == "all":
        texto = " over the whole production"
    elif t.endswith("%"):
        texto = f" over the last {float(t[:-1]):g} % of {de}"
    elif leido:
        texto = f" over {leido} of {de}"
    elif t and leido is None:
        texto = f" over the range {t} of {de}"
    else:
        texto = " over different ranges depending on the replica (makep report says which)"
    hechas = len({n for n, _ in metas})
    return texto + (f" (in {hechas} of {n_replicas} replicas)" if hechas < n_replicas else "")


# El orden de los párrafos de los análisis en methods.txt: el de sus referencias numeradas (cambiarlo cambia
# los números). Cada uno, del parrafo_metodos(ms, n, cita) del módulo de su análisis (informes.INFORMES),
# salvo el rmsd (aquí: no tiene módulo)
ORDEN_PARRAFOS = ("rmsd", "sasa", "mmgbsa", "cluster", "secstruct", "ligand", "interactions", "bridges", "protonation",
                  "measures", "pca", "pockets", "hydration", "membrane", "metals")


def parrafo_rmsd(ms, n, cita):
    """Las frases de methods.txt de rmsd (metodos_proyecto.texto_analisis las junta en el orden de
    ORDEN_PARRAFOS): ms, sus [(réplica, metadatos)]; n, las réplicas del proyecto; cita(clave), su referencia"""
    frases = []
    ref = os.path.basename(str(_opcion(ms, "referencia")[0] or ""))
    frente = ("an external reference structure" if any(_opcion(ms, "super_ref")) else
              "the minimized structure" if re.search(r"min\d", ref) else
              "the equilibrated structure" if re.search(r"eq|heat|press", ref) else
              (ref or "the first frame"))
    pesado = "not mass weighted" if min(m.get("metodo", 1) for _, m in ms) >= 3 else "mass weighted"
    frases.append(f"The RMSD of the protein backbone (N, CA, C and O) against {frente}, after fitting to it, and "
                  f"the RMSF of each residue (the mean over its backbone atoms, {pesado}) were computed with "
                  f"cpptraj{cita('cpptraj')}{_sobre(ms, n)}.")
    eqs = [(m.get("opciones") or {}).get("equilibracion") for _, m in ms]
    if any(eqs):  # las series de verdad: la densidad solo en NPT (rmsd.equilibracion_series)
        usadas = {s for eq in eqs if eq for s in (eq.get("series") or {})} or {"rmsd", "eptot"}
        frases.append(f"The equilibrated part of each replica was estimated on "
                      f"{_y(v for k, v in NOMBRE_SERIE_EQ.items() if k in usadas)} with the method of "
                      f"Chodera{cita('chodera')}.")
    return frases


def parrafo_de(job):
    """La función que da las frases de methods.txt de un análisis: parrafo_rmsd o el parrafo_metodos de su
    módulo (informes.INFORMES)"""
    if job == "rmsd":
        return parrafo_rmsd
    return importlib.import_module(informes.informe(job).modulo).parrafo_metodos


def texto_analisis(replicas, cita):
    """El párrafo de los análisis hechos en las réplicas (sus metadatos: qué, con qué opciones y sobre qué tramo) con
    sus referencias, o ''. Antes methods.txt acababa en el protocolo y lo de los análisis (el modelo de GB, el
    criterio de los puentes de hidrógeno, el error por bloques...) había que sacarlo de cada report"""
    metas, n = metas_analisis(replicas), len(replicas)
    frases = []
    for job in ORDEN_PARRAFOS:
        if job in metas:
            frases += parrafo_de(job)(metas[job], n, cita)
    # el mapa conformacional común (makep landscape): no está en cada réplica, sino en una carpeta de por encima
    import paisaje_comun
    from utils import leer_meta
    mismos, mayores = paisaje_comun.mapas_con([prod for _, _, prod in replicas]) if replicas else ([], [])
    metas_mapa = [m for m in (leer_meta(r) for r in mismos + mayores) if m]
    if metas_mapa:
        import informe_landscape
        frases.append(informe_landscape.texto_landscape(metas_mapa, cita))
    # el cpptraj con que se hicieron (utils.version_amber, en los metadatos desde el 10/11/2026)
    versiones = {}
    for ms in metas.values():
        for nombre, m in ms:
            v = (m.get("amber") or {}).get("cpptraj")
            if v:
                versiones.setdefault(v, set()).add(nombre)
    if len(versiones) == 1:
        frases.append(f"The analyses were run with cpptraj {next(iter(versiones))}{cita('cpptraj')}.")
    elif versiones:
        frases.append(f"The analyses were run with cpptraj{cita('cpptraj')} "
                      + _y(f"{v} (in {_y(sorted(n))})" for v, n in sorted(versiones.items())) + ".")
    if any(j in metas and (j != "ligand" or _ficha_con_q(metas[j])) for j in CON_ERROR_BLOQUES):
        # lo que dan las tablas de compare: ± la SD de las medias de las réplicas, salvo MM-GBSA (± su error estándar
        # y su intervalo del 95 %), y las diferencias entre grupos con el intervalo de Welch (antes decía "standard
        # error" de todas)
        frases.append(f"The error of the mean of each replica was estimated by block averaging{cita('flyvbjerg')}, "
                      f"with the block size chosen as in Lee et al.{cita('lee2011')} (a lower bound when it reaches no "
                      "plateau). Means over replicas are given with the standard deviation of the replica means"
                      + (", and those of the binding free energies with their standard error and a 95 % interval from "
                         "Student's t" if "mmgbsa" in metas else "")
                      + ". Differences between groups of replicas are given with the 95 % interval from Welch's t.")
    return " ".join(frases)


def metodos_proyecto(ruta_metodos, carpeta_min, replicas, temperatura=None):
    """El methods.txt del build (ruta_metodos) con el párrafo del protocolo detrás y las referencias seguidas (las del
    build primero, con sus números). None si no hay methods.txt o aún no hay minimización"""
    from fuente import a_ascii
    try:
        with open(ruta_metodos, errors="replace") as f:
            texto = f.read()
    except OSError:
        return None
    cuerpo, _, refs = texto.partition("\nReferences\n")
    inversa = {a_ascii(v): k for k, v in REFERENCIAS.items()}
    cita = _Citas()
    for linea in refs.splitlines():
        m = re.match(r"\[\d+\] (.*)", linea)
        if m:
            cita.orden.append(inversa.get(m.group(1), m.group(1)))
    parrafo = protocolo(carpeta_min, replicas, cita, temperatura)
    if not parrafo:
        return None
    analisis = texto_analisis(replicas, cita)
    if analisis:
        parrafo += "\n\n" + analisis
    lineas = cuerpo.rstrip("\n").split("\n")
    if lineas and lineas[0].startswith("#"):
        lineas[0] = ("# Draft of the methods section of the project, written by makep report: the system preparation "
                     f"(from {os.path.basename(os.path.dirname(os.path.abspath(ruta_metodos)))}/methods.txt) and "
                     "the simulation protocol (from the input files of the minimization, the equilibration and the "
                     "production). It says what was done, not why: read it and adapt it.")
    return a_ascii("\n".join(lineas) + "\n\n" + parrafo + "\n\nReferences\n" + "\n".join(cita.referencias()) + "\n")
