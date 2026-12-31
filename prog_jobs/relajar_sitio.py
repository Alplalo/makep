# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
relajar_sitio.py ENTRADA.json SALIDA.json: optimiza con GFN2-xTB los átomos libres de un modelo de un sitio metálico
(el modelo grande de MCPB.py) con el resto congelado. Lo llama el prep de makep system params ([metals] X = mcpb relax)
con el Python del entorno de xTB (config.XTB: el de los fits de GFN2-xTB, xTB 6.7.1), no con el del entorno mol.

ENTRADA: {"elementos": ["Fe", "S", ...], "coords": [[x, y, z] en Å], "libres": [índices desde 0], "carga": q,
          "uhf": electrones desapareados, "etemp": K, "max_pasos": n, "cpus": n}
SALIDA:  {"coords": [...] (los congelados, exactamente los de entrada), "convergido", "pasos", "energia" (Eh),
          "gmax" (Eh/bohr), "metodo", "historia": [[paso, energía, gmax]]}

Dos maneras, por este orden:
  xtb-python  Calculator(GFN2-xTB) y un L-BFGS propio (numpy) sobre los átomos libres: los congelados no se mueven
              (el gradiente de esos átomos se anula). Es lo que usan los fits, así que es lo validado
  xtb (CLI)   si no hay xtb-python: xtb --opt con $constrain (las distancias entre los congelados no cambian: el $fix
              de xtb 6.7.1 no los deja quietos) y después se superpone el resultado sobre los congelados
"""

import json
import os
import re
import shutil
import subprocess
import sys
import tempfile

import numpy as np

BOHR = 0.52917721092  # Å
NUMERO = {"H": 1, "C": 6, "N": 7, "O": 8, "F": 9, "P": 15, "S": 16, "CL": 17, "BR": 35, "I": 53, "SE": 34,
          "NA": 11, "K": 19, "MG": 12, "CA": 20, "MN": 25, "FE": 26, "CO": 27, "NI": 28, "CU": 29, "ZN": 30,
          "MO": 42, "W": 74, "V": 23, "CR": 24, "CD": 48, "HG": 80, "PT": 78, "PD": 46, "AG": 47, "AU": 79}
# Convergencia (la "normal" de xtb): energía, gradiente máximo y RMS (Eh, Eh/bohr)
E_CONV, G_MAX, G_RMS = 5e-6, 1e-3, 5e-4
PASO_MAX = 0.3   # bohr: lo más que se mueve un átomo en un paso


def lbfgs(energia_gradiente, x0, libres, max_pasos, registro, memoria=20):
    """L-BFGS con búsqueda lineal hacia atrás sobre las coordenadas (bohr) de los átomos libres. -> (x, convergido,
    pasos, energía, gmax)"""
    mascara = np.zeros(x0.shape, dtype=bool)
    mascara[libres] = True
    x = x0.copy()
    e, g = energia_gradiente(x)
    g = np.where(mascara, g, 0.0)
    s_hist, y_hist = [], []
    paso = 0
    for paso in range(1, max_pasos + 1):
        gmax = np.abs(g[mascara]).max()
        grms = np.sqrt((g[mascara] ** 2).mean())
        registro(paso - 1, e, gmax)
        # dirección: dos bucles de L-BFGS
        q = g.ravel().copy()
        alfas = []
        for s, y in reversed(list(zip(s_hist, y_hist))):
            a = s.dot(q) / y.dot(s)
            alfas.append(a)
            q -= a * y
        if s_hist:
            q *= s_hist[-1].dot(y_hist[-1]) / y_hist[-1].dot(y_hist[-1])
        else:
            q *= 1.0  # primer paso: el gradiente (con el tope de PASO_MAX)
        for (s, y), a in zip(zip(s_hist, y_hist), reversed(alfas)):
            b = y.dot(q) / y.dot(s)
            q += s * (a - b)
        d = -q.reshape(x.shape)
        d = np.where(mascara, d, 0.0)
        if (d * g).sum() >= 0:  # no baja: se empieza de nuevo por el gradiente
            s_hist, y_hist = [], []
            d = -g
        mayor = np.linalg.norm(d, axis=1).max()
        if mayor > PASO_MAX:
            d *= PASO_MAX / mayor
        t = 1.0
        for _ in range(8):  # hacia atrás hasta que baje (Armijo)
            e_n, g_n = energia_gradiente(x + t * d)
            if e_n <= e + 1e-4 * t * (g * d).sum():
                break
            t *= 0.5
        g_n = np.where(mascara, g_n, 0.0)
        s, y = (t * d).ravel(), (g_n - g).ravel()
        if y.dot(s) > 1e-10:
            s_hist.append(s)
            y_hist.append(y)
            if len(s_hist) > memoria:
                s_hist.pop(0)
                y_hist.pop(0)
        x, de = x + t * d, e_n - e
        e, g = e_n, g_n
        gmax = np.abs(g[mascara]).max()
        grms = np.sqrt((g[mascara] ** 2).mean())
        if abs(de) < E_CONV and gmax < G_MAX and grms < G_RMS:
            registro(paso, e, gmax)
            return x, True, paso, e, gmax
    return x, False, paso, e, np.abs(g[mascara]).max()


def con_xtb_python(d, registro):
    from xtb.interface import Calculator, Param, XTBException, VERBOSITY_MUTED
    numeros = np.array([NUMERO[el.upper()] for el in d["elementos"]])
    x0 = np.array(d["coords"], dtype=float) / BOHR
    calc = Calculator(Param.GFN2xTB, numeros, x0, charge=d["carga"], uhf=d["uhf"])
    calc.set_verbosity(VERBOSITY_MUTED)
    calc.set_electronic_temperature(d.get("etemp", 1000.0))
    calc.set_max_iterations(500)
    estado = {"res": None}

    def energia_gradiente(x):
        calc.update(x)
        try:
            estado["res"] = calc.singlepoint(estado["res"])  # la función de onda de antes como punto de partida
        except XTBException:
            estado["res"] = calc.singlepoint()  # desde cero
        return estado["res"].get_energy(), np.array(estado["res"].get_gradient())

    x, conv, pasos, e, gmax = lbfgs(energia_gradiente, x0, d["libres"], d.get("max_pasos", 500), registro)
    import xtb
    return x * BOHR, conv, pasos, e, gmax, f"GFN2-xTB with xtb-python ({os.path.dirname(xtb.__file__)})"


def superponer(mover, fijo, indices):
    """mover (N x 3) llevado sobre fijo con el ajuste de Kabsch de esos átomos"""
    a, b = mover[indices], fijo[indices]
    ca, cb = a.mean(axis=0), b.mean(axis=0)
    u, _, vt = np.linalg.svd((a - ca).T @ (b - cb))
    sgn = np.sign(np.linalg.det(u @ vt))
    r = u @ np.diag([1.0, 1.0, sgn]) @ vt
    return (mover - ca) @ r + cb


def con_xtb_cli(d, registro):
    xtb = shutil.which("xtb")
    if not xtb:
        raise SystemExit("ERROR: neither xtb-python nor the xtb program are in the xTB environment")
    x0 = np.array(d["coords"], dtype=float)
    libres = set(d["libres"])
    fijos = [i for i in range(len(x0)) if i not in libres]
    carpeta = tempfile.mkdtemp(prefix="relax_", dir=os.environ.get("TMPDIR"))
    with open(os.path.join(carpeta, "in.xyz"), "w") as f:
        f.write(f"{len(x0)}\nmakep site\n")
        for el, (px, py, pz) in zip(d["elementos"], x0):
            f.write(f"{el:2s} {px:14.8f} {py:14.8f} {pz:14.8f}\n")
    with open(os.path.join(carpeta, "xcontrol"), "w") as f:
        f.write("$constrain\n   force constant=1.0\n   atoms: " + ",".join(str(i + 1) for i in fijos) + "\n$end\n")
    r = subprocess.run([xtb, "in.xyz", "--gfn", "2", "--chrg", str(d["carga"]), "--uhf", str(d["uhf"]),
                        "--etemp", str(d.get("etemp", 1000.0)), "--opt", "--input", "xcontrol",
                        "-P", str(d.get("cpus", 1))], cwd=carpeta, capture_output=True, text=True)
    salida = r.stdout
    with open(os.path.join(carpeta, "xtb.out"), "w") as f:
        f.write(salida + r.stderr)
    opt = os.path.join(carpeta, "xtbopt.xyz")
    if not os.path.exists(opt):
        raise SystemExit(f"ERROR: xtb did not finish ({carpeta}/xtb.out)")
    with open(opt) as f:
        lineas = f.read().splitlines()
    x = np.array([[float(v) for v in ln.split()[1:4]] for ln in lineas[2:2 + len(x0)]])
    x = superponer(x, x0, fijos)
    x[fijos] = x0[fijos]
    conv = "GEOMETRY OPTIMIZATION CONVERGED" in salida
    m = re.search(r"(?:CONVERGED|CONVERGE GEOMETRY OPTIMIZATION IN|AFTER)\s+(\d+)\s+ITERATIONS", salida)
    pasos = int(m.group(1)) if m else 0
    e = next((float(ln.split()[3]) for ln in reversed(salida.splitlines()) if "TOTAL ENERGY" in ln), None)
    registro(pasos, e, None)
    version = next((ln.strip() for ln in subprocess.run([xtb, "--version"], capture_output=True,
                                                         text=True).stdout.splitlines() if "version" in ln), "")
    return x, conv, pasos, e, None, f"GFN2-xTB with the xtb program ({version or xtb})"


def main():
    with open(sys.argv[1]) as f:
        d = json.load(f)
    historia = []

    def registro(paso, e, gmax):
        historia.append([paso, e, gmax])
        if paso % 10 == 0:
            print(f"  step {paso}: E = {e:.6f} Eh" + (f", max gradient {gmax:.5f} Eh/bohr" if gmax is not None else ""),
                  flush=True)

    try:
        import xtb.interface  # noqa: F401
        hay_python = True
    except ImportError:
        hay_python = False
    if hay_python:
        x, conv, pasos, e, gmax, metodo = con_xtb_python(d, registro)
    else:
        x, conv, pasos, e, gmax, metodo = con_xtb_cli(d, registro)
    x = np.array(x)
    fijos = [i for i in range(len(x)) if i not in set(d["libres"])]
    x[fijos] = np.array(d["coords"])[fijos]  # exactamente los de entrada
    with open(sys.argv[2], "w") as f:
        json.dump({"coords": x.round(4).tolist(), "convergido": bool(conv), "pasos": pasos, "energia": e,
                   "gmax": gmax, "metodo": metodo, "historia": historia}, f)
    print(f"  {metodo}: {'converged' if conv else 'NOT converged'} after {pasos} steps, E = {e:.6f} Eh")
    return 0


if __name__ == "__main__":
    sys.exit(main())
