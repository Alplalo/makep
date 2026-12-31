# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
puente_orca.py: los modelos QM de MCPB.py con ORCA en vez de Gaussian ([general] qm = orca en system.conf), sin tocar
MCPB.py. Lee las entradas de Gaussian que escribe MCPB.py -s 1 y deja lo que MCPB.py lee de Gaussian:

  small  <n>_small_opt.com -> ORCA Opt (los átomos con -1, congelados con {C i C}) y <n>_small_fc.com -> ORCA Freq en
         la geometría optimizada. Su .hess -> <n>_small_opt.fchk con "Current cartesian coordinates" y "Cartesian
         Force Constants" (el triángulo inferior): es lo único que lee MCPB.py -s 2 (Seminario) de Gaussian
  large  <n>_large_mk.com -> ORCA SCF + orca_vpot en los puntos de Merz-Kollman (capas de 1,4/1,6/1,8/2,0 radios,
         la densidad de IOp(6/42), los radios de ReadRadii para los metales) -> <n>_large_mk.log con las líneas que
         lee MCPB.py -s 3 (get_esp_from_gau): "Atomic Center", "ESP Fit Center" y los valores "Fit"

B3LYP/G es el B3LYP de Gaussian (VWN3). ORCA usa funciones d esféricas y el 6-31G* de Gaussian cartesianas (6D): no es
exactamente el mismo cálculo (en Fe, 34 funciones frente a 36; comprobado en el cluster). RIJCOSX con AutoAux acelera
el SCF y la Hessiana.

Una optimización que no acabó (TIMEOUT, ciclos agotados) sigue como una nueva desde su última geometría (<base>.xyz /
<base>_trj.xyz), como las de Gaussian (metales.entrada_reinicio). ORCA devuelve 0 aunque falle el paralelo: lo que
vale es "ORCA TERMINATED NORMALLY" en la salida.

Lo usan el job (sistema_job, en el nodo) y el portal (metales.pasos_hechos: qué está hecho): Python 3.7, sin numpy.
"""

import math
import re

TERMINO = "ORCA TERMINATED NORMALLY"
CONVERGIO = "THE OPTIMIZATION HAS CONVERGED"
AGOTADOS = "reached the maximum number of optimization cycles"
METODO = "B3LYP/G 6-31G*"
MAXITER_OPT = 200           # ciclos de la optimización (los de ORCA por defecto son 50)
BOHR = 0.52917721092        # Å
# Radios de Merz-Kollman (Å) de Gaussian para Pop=MK; los de los metales vienen en ReadRadii de la entrada de MCPB.py
RADIOS_MK = {"H": 1.20, "C": 1.50, "N": 1.50, "O": 1.40, "F": 1.35, "P": 1.80, "S": 1.75, "CL": 1.70, "BR": 1.85,
             "I": 1.98}
CAPAS_MK = (1.4, 1.6, 1.8, 2.0)


# ------------------------------------------------------------------------------------------------ entradas
def leer_gaussian(ruta):
    """
    Una entrada de Gaussian de MCPB.py -> {"ruta", "carga", "mult", "atomos": [(elemento, congelado, (x, y, z))],
    "radios": {ELEMENTO: Å} (ReadRadii), "tipo": "opt" | "freq" | "sp", "densidad": puntos por Å² (IOp(6/42))}.
    Con Geom=AllCheckpoint (las frecuencias del modelo pequeño) no hay título ni molécula: carga y mult None, sin átomos
    """
    with open(ruta) as f:
        lineas = f.read().splitlines()
    k = next(i for i, ln in enumerate(lineas) if ln.startswith("#"))
    partes = []
    while k < len(lineas) and lineas[k].strip():
        partes.append(lineas[k].strip())
        k += 1
    texto_ruta = " ".join(partes)
    rl = texto_ruta.lower()
    carga = mult = None
    atomos = []
    if not re.search(r"geom=\(?allcheck", rl):
        k += 1
        while k < len(lineas) and lineas[k].strip():  # el título
            k += 1
        k += 1
        carga, mult = (int(x) for x in lineas[k].split()[:2])
        k += 1
    while carga is not None and k < len(lineas) and lineas[k].strip():
        p = lineas[k].split()
        el = re.sub(r"[^A-Za-z]", "", p[0].split("-")[0]).capitalize()
        atomos.append((el, len(p) >= 5 and p[1] == "-1", tuple(float(x) for x in p[-3:])))
        k += 1
    radios = {}
    for ln in lineas[k:]:
        p = ln.split()
        if len(p) >= 2 and re.fullmatch(r"[A-Za-z]{1,2}", p[0]):
            try:
                radios[p[0].upper()] = float(p[1])
            except ValueError:
                pass
    densidad = re.search(r"6/42=(\d+)", rl)
    # Opt=CalcAll (el small_fc.com de MCPB.py con mcpb_opt = all) son las frecuencias: antes salía "opt", ORCA volvía a
    # optimizar y no escribía el .hess
    tipo = ("freq" if re.search(r"\bfreq\b|calcall", rl) else
            "opt" if re.search(r"(?<![\w/=])opt(?![\w])", rl) else "sp")
    return {"ruta": texto_ruta, "carga": carga, "mult": mult, "atomos": atomos, "radios": radios, "tipo": tipo,
            "densidad": int(densidad.group(1)) if densidad else 1}


def entrada(g, nproc, maxcore_mb, xyz=None, moinp=None, maxiter=None):
    """La entrada de ORCA de una de MCPB.py (leer_gaussian): opt, freq (xyz: la geometría de la optimización) o el SCF
    del ESP (KeepDens: la densidad para orca_vpot). maxcore_mb: MB por proceso"""
    abierta = g["mult"] > 1
    claves = ["UKS" if abierta else "RKS", "B3LYP/G", "6-31G*", "RIJCOSX", "AutoAux", "TightSCF", "DefGrid3"]
    claves += ["SlowConv"] if abierta else []
    claves += {"opt": ["Opt"], "freq": ["Freq"], "sp": ["KeepDens"]}[g["tipo"]]
    claves += ["MORead"] if moinp else []
    lin = ["# makep (puente_orca.py): " + g["ruta"], "! " + " ".join(claves)]
    if moinp:
        lin.append(f'%moinp "{moinp}"')
    lin += [f"%pal nprocs {nproc} end", f"%maxcore {maxcore_mb}", "%scf MaxIter 500 end"]
    if g["tipo"] == "opt":
        congelados = [i for i, (_, c, _) in enumerate(g["atomos"]) if c]
        lin += ["%geom", f"  MaxIter {maxiter or MAXITER_OPT}"]
        if congelados:  # posiciones cartesianas fijas (índices desde 0), como los -1 de Gaussian
            lin += ["  Constraints"] + [f"    {{C {i} C}}" for i in congelados] + ["  end"]
        lin.append("end")
    if xyz:
        lin.append(f"* xyzfile {g['carga']} {g['mult']} {xyz}")
    else:
        lin.append(f"* xyz {g['carga']} {g['mult']}")
        lin += [f"  {el:<2} {x:14.8f} {y:14.8f} {z:14.8f}" for el, _, (x, y, z) in g["atomos"]]
        lin.append("*")
    return "\n".join(lin) + "\n"


# ------------------------------------------------------------------------------------------------ salidas
def _texto(ruta):
    try:
        with open(ruta, errors="replace") as f:
            return f.read()
    except OSError:
        return ""


def hecho(ruta_out, optimizacion):
    """Acabó bien (y, si es una optimización, convergió)"""
    texto = _texto(ruta_out)
    return TERMINO in texto[-3000:] and (not optimizacion or CONVERGIO in texto)


def ciclos(ruta_out):
    """Los ciclos de la optimización que hizo (0 si ninguno)"""
    return len(re.findall(r"GEOMETRY OPTIMIZATION CYCLE\s+\d+", _texto(ruta_out)))


def agotados(ruta_out):
    """Si la optimización se paró por hacer todos sus ciclos: cuántos hizo (si no, None)"""
    return ciclos(ruta_out) if AGOTADOS in _texto(ruta_out) else None


def maxiter_de(ruta_inp):
    """El MaxIter de %geom de una entrada de ORCA (MAXITER_OPT si no lo dice)"""
    texto = _texto(ruta_inp)
    m = re.search(r"(?im)^\s*MaxIter\s+(\d+)", texto.split("%geom", 1)[1]) if "%geom" in texto else None
    return int(m.group(1)) if m else MAXITER_OPT


def leer_xyz(ruta):
    """Las coordenadas (Å) del último fotograma completo de un .xyz (uno o varios seguidos) o None"""
    lineas = _texto(ruta).splitlines()
    ultimo, i = None, 0
    while i < len(lineas):
        try:
            n = int(lineas[i].split()[0])
        except (ValueError, IndexError):
            break
        bloque = lineas[i + 2:i + 2 + n]
        if len(bloque) < n:
            break
        try:
            ultimo = [tuple(float(x) for x in ln.split()[1:4]) for ln in bloque]
        except ValueError:
            break
        i += n + 2
    return ultimo


def ultima_geometria(base):
    """La última geometría de una optimización de ORCA (base = la ruta sin extensión): la de <base>_trj.xyz o, si no,
    la de <base>.xyz"""
    return leer_xyz(base + "_trj.xyz") or leer_xyz(base + ".xyz")


def leer_hess(ruta):
    """El .hess de ORCA -> (coordenadas en bohr [x1, y1, z1, ...], Hessiana 3N x 3N en Eh/bohr²)"""
    lineas = [ln.strip() for ln in _texto(ruta).splitlines()]
    i = lineas.index("$hessian")
    n = int(lineas[i + 1])
    h = [[0.0] * n for _ in range(n)]
    k, hechas = i + 2, 0
    while hechas < n:  # bloques de columnas: una línea con sus índices y una fila por coordenada
        columnas = [int(x) for x in lineas[k].split()]
        for fila in lineas[k + 1:k + 1 + n]:
            p = fila.split()
            for c, v in zip(columnas, p[1:]):
                h[int(p[0])][c] = float(v)
        k += n + 1
        hechas += len(columnas)
    j = lineas.index("$atoms")
    coords = []
    for ln in lineas[j + 2:j + 2 + int(lineas[j + 1])]:
        coords += [float(x) for x in ln.split()[2:5]]
    if len(coords) != n:
        raise ValueError(f"{ruta}: {len(coords) // 3} atoms for a Hessian of {n} coordinates")
    return coords, h


def escribir_fchk(ruta, coords, h, origen):
    """Un .fchk con lo que lee MCPB.py -s 2: las coordenadas (bohr) y la Hessiana (el triángulo inferior por filas)"""
    def bloque(nombre, valores):
        lin = [f"{nombre:<43}R   N={len(valores):>12}"]
        lin += ["".join(f"{v:16.8E}" for v in valores[i:i + 5]) for i in range(0, len(valores), 5)]
        return lin
    tri = [h[i][j] for i in range(len(h)) for j in range(i + 1)]
    lineas = [f"makep: written from ORCA ({origen}) for MCPB.py -s 2", f"Freq      {METODO}"]
    lineas += bloque("Current cartesian coordinates", coords) + bloque("Cartesian Force Constants", tri)
    with open(ruta, "w") as f:
        f.write("\n".join(lineas) + "\n")


# ------------------------------------------------------------------------------------------------ ESP (RESP)
def radios_mk(atomos, radios):
    """El radio de Merz-Kollman de cada átomo (Å) -> (radios, elementos sin radio)"""
    res, faltan = [], set()
    for el, _, _ in atomos:
        r = radios.get(el.upper()) or RADIOS_MK.get(el.upper())
        if not r:
            faltan.add(el)
        res.append(r or 0.0)
    return res, sorted(faltan)


def puntos_mk(atomos, radios, densidad):
    """
    Los puntos de Merz-Kollman (Å), como Pop=MK de Gaussian: en capas de 1,4/1,6/1,8/2,0 veces el radio de cada
    átomo, `densidad` puntos por Å² (espiral de Fibonacci), los que no caen dentro de la misma capa de otro átomo.
    radios: el de cada átomo (radios_mk)
    """
    xyz = [a[2] for a in atomos]
    puntos = []
    for capa in CAPAS_MK:
        r = [capa * x for x in radios]
        lado = max(r) or 1.0
        celdas = {}  # rejilla para mirar solo los átomos cercanos
        for i, p in enumerate(xyz):
            celdas.setdefault(tuple(int(math.floor(c / lado)) for c in p), []).append(i)
        for i, (cx, cy, cz) in enumerate(xyz):
            n = max(1, int(round(4 * math.pi * r[i] ** 2 * densidad)))
            for t in range(n):
                z = 1 - 2 * (t + 0.5) / n
                rho = math.sqrt(max(0.0, 1 - z * z))
                phi = t * math.pi * (3 - math.sqrt(5))
                q = (cx + r[i] * rho * math.cos(phi), cy + r[i] * rho * math.sin(phi), cz + r[i] * z)
                celda = tuple(int(math.floor(c / lado)) for c in q)
                dentro = False
                for dx in (-1, 0, 1):
                    for dy in (-1, 0, 1):
                        for dz in (-1, 0, 1):
                            for j in celdas.get((celda[0] + dx, celda[1] + dy, celda[2] + dz), ()):
                                if j != i and sum((a - b) ** 2 for a, b in zip(q, xyz[j])) < (r[j] - 1e-6) ** 2:
                                    dentro = True
                                    break
                            if dentro:
                                break
                        if dentro:
                            break
                if not dentro:
                    puntos.append(q)
    return puntos


def escribir_puntos(ruta, puntos):
    """Los puntos para orca_vpot: su número y x y z en bohr"""
    with open(ruta, "w") as f:
        f.write(f"{len(puntos)}\n" + "".join(f"{x / BOHR:16.8f} {y / BOHR:16.8f} {z / BOHR:16.8f}\n"
                                             for x, y, z in puntos))


def leer_vpot(ruta, n):
    """Los potenciales (u. a.) de la salida de orca_vpot (x y z V por punto, después de su número)"""
    valores = []
    for ln in _texto(ruta).splitlines():
        p = ln.split()
        if len(p) >= 4:
            try:
                valores.append(float(p[-1]))
            except ValueError:
                pass
    if len(valores) != n:
        raise ValueError(f"{ruta}: {len(valores)} potentials for {n} points")
    return valores


def escribir_log_esp(ruta, atomos, puntos, valores, origen):
    """
    <n>_large_mk.log con el formato de Gaussian que lee MCPB.py -s 3 (pymsmt get_esp_from_gau): tras "Electrostatic
    Properties Using The SCF Density", "Atomic Center" por átomo y "ESP Fit Center" por punto (Å, columnas 32-62), y 6
    líneas después de "Electrostatic Properties (Atomic Units)" una línea "Atom" por átomo (no se usa: 0) y "Fit" por
    punto. Coordenadas respecto al centro de los átomos (caben en 10 columnas; el ESP no depende del origen)
    """
    centro = [sum(a[2][k] for a in atomos) / len(atomos) for k in range(3)]

    def rel(p):
        return [p[k] - centro[k] for k in range(3)]

    raya = " " + "-" * 65
    lin = [f" makep: ESP of the large model computed with ORCA ({origen}), written as Gaussian prints it for MCPB.py",
           "              Electrostatic Properties Using The SCF Density",
           " " + "*" * 70]
    lin += ["      Atomic Center{:5d} is at  {:10.6f}{:10.6f}{:10.6f}".format(i, *rel(a[2]))
            for i, a in enumerate(atomos, start=1)]
    # el número en 5 columnas (MCPB.py lee las 32-62): con 100 000 puntos o más, las de las coordenadas se movían
    lin += ["     ESP Fit Center{:5d} is at  {:10.6f}{:10.6f}{:10.6f}".format(i % 100000, *rel(p))
            for i, p in enumerate(puntos, start=len(atomos) + 1)]
    lin += [" " + "*" * 70, "            Electrostatic Properties (Atomic Units)", "", raya,
            "    Center     Electric         -------- Electric Field --------",
            "               Potential          X             Y             Z", raya]
    lin += [f"{i:5d} Atom {0.0:14.6f}" for i in range(1, len(atomos) + 1)]
    lin += [f"{i:5d} Fit  {v:13.6f}" for i, v in enumerate(valores, start=len(atomos) + 1)]
    lin.append(raya)
    with open(ruta, "w") as f:
        f.write("\n".join(lin) + "\n")
