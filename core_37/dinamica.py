# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Sección "Dinámica" de makep report: temperatura, presión, densidad y energía a lo largo
de la equilibración y la producción, leídas de las salidas de Amber (.o / .out / .mdout).

- Producción: la salida de cada trozo de trayectoria de la carpeta (9mqy_inter_md1.x -> 9mqy_inter_md1.o).
- Equilibración: *eq_heat, *eq_stepN, *eq_press, *eq_N / *eqN, step6.x_equilibration aquí o hasta 2 carpetas
  arriba.

El tiempo es acumulado (cada fichero empieza donde acabó el anterior), así se ve la historia
entera aunque un paso reinicie TIME(PS). Solo biblioteca estándar (se ejecuta en el portal).
"""

import glob
import math
import os
import re
import statistics

from utils import (ficheros, filtrar_chunks, orden_trozos, partes_salida, unir_partes, EXT_TRAYECTORIA,
                   netcdf_num_frames, netcdf_tiempos, EXT_SALIDA_AMBER)

EXT_MDOUT = EXT_SALIDA_AMBER
PATRONES_EQ = ("*eq_heat", "*eq_step[0-9]", "*eq_press", "*eq_[0-9]", "*eq[0-9]", "step6.*_equilibration")

_RE_CABECERA = re.compile(r"TIME\(PS\)\s*=\s*(\S+)\s+TEMP\(K\)\s*=\s*(\S+)\s+PRESS\s*=\s*(\S+)")
_RE_ETOT = re.compile(r"Etot\s*=\s*(\S+)")
_RE_EPTOT = re.compile(r"EPtot\s*=\s*(\S+)")
_RE_DENSIDAD = re.compile(r"Density\s*=\s*(\S+)")


def _num(texto):
    """'300.12' -> 300.12; '******' (desbordamiento de Amber) -> nan"""
    try:
        return float(texto)
    except ValueError:
        return math.nan


def leer_mdout(ruta):
    """
    Registros de energía de una salida de Amber: lista de (t_ps, T, P, Etot, EPtot, densidad|None).
    Se para en "A V E R A G E S" (las medias y fluctuaciones finales tienen el mismo formato).
    """
    try:
        with open(ruta, errors="replace") as f:
            texto = f.read()
    except OSError:
        return []
    texto = texto.split("A V E R A G E S", 1)[0]
    registros = []
    for trozo in texto.split(" NSTEP =")[1:]:
        cab = _RE_CABECERA.search(trozo)
        etot = _RE_ETOT.search(trozo)
        if not cab or not etot:
            continue
        eptot = _RE_EPTOT.search(trozo)
        dens = _RE_DENSIDAD.search(trozo)
        registros.append((_num(cab.group(1)), _num(cab.group(2)), _num(cab.group(3)), _num(etot.group(1)),
                          _num(eptot.group(1)) if eptot else math.nan,
                          _num(dens.group(1)) if dens else None))
    return registros


def _salida_de(base):
    """Salida de Amber con esa base (sin extensión), o None"""
    for ext in EXT_MDOUT:
        if os.path.isfile(base + ext):
            return base + ext
    return None


def _orden_natural(nombre):
    return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", os.path.basename(nombre))]


def atomos_salida(ruta):
    """NATOM de la cabecera de una salida de Amber, o None"""
    try:
        with open(ruta, errors="replace") as f:
            for n, linea in enumerate(f):
                m = re.search(r"NATOM\s*=\s*(\d+)", linea)
                if m:
                    return int(m.group(1))
                if n > 2000:  # la entrada de grupos va antes
                    break
    except OSError:
        pass
    return None


def trozos_produccion():
    """[(trozo, su salida de Amber o None)] de los trozos de trayectoria de la carpeta, en orden (como fulltraj)"""
    chunks = sorted(filtrar_chunks(ficheros(EXT_TRAYECTORIA)), key=orden_trozos)
    return [(chunk, _salida_de(os.path.splitext(chunk)[0])) for chunk in chunks]


def duracion_trozo(chunk):
    """Lo que dura un trozo (ps), de la variable time de su NetCDF: del inicio (un paso antes de su primer frame) a su
    último frame. None si no se lee (otro formato, un frame, sin time)"""
    n = netcdf_num_frames(chunk)
    tiempos = netcdf_tiempos(chunk, (0, 1, n - 1)) if n and n > 1 else None
    if not tiempos or any(k not in tiempos for k in (0, 1, n - 1)) or tiempos[n - 1] <= tiempos[0]:
        return None
    return tiempos[n - 1] - tiempos[0] + (tiempos[n - 1] - tiempos[0]) / (n - 1)


def serie_produccion(trozos):
    """
    La serie de la producción (como serie_acumulada) con cada registro en su tiempo, en ns desde el inicio. trozos:
    [(trozo, salida o None)] (trozos_produccion). Si el TIME(PS) sigue de una salida a la siguiente (lo normal en
    Amber: cada bloque sigue el reloj), el suyo; si vuelve a empezar en cada una, acumulado. Un trozo sin salida deja
    su hueco: lo que dura su NetCDF. Antes la siguiente salida empezaba donde acababa la anterior: sin el .o del
    segundo de tres trozos de 1 ns, el tercero se dibujaba 1 ns antes y la deriva pasaba de +12,0 a +21,1 kcal/mol/ns.
    Devuelve además, como novena, los trozos sin salida cuyo hueco no se sabe (el tiempo de lo que sigue no
    es el real)
    """
    leidas = [(c, s, leer_mdout(s) if s else None) for c, s in trozos]
    con = [r for _, _, r in leidas if r]
    sigue = all(b[0][0] > a[-1][0] for a, b in zip(con, con[1:]))
    t, temp, pres, etot, eptot, dens = [], [], [], [], [], []
    desbordes, vacios, sin_hueco = [], [], []
    fin = 0.0      # ns: dónde acaba lo ya puesto (el inicio del trozo siguiente)
    origen = None  # el TIME(PS) del inicio de la producción, si las salidas siguen el reloj
    for chunk, salida, registros in leidas:
        if not registros:
            if salida:
                vacios.append(salida)
            if origen is None or not sigue:  # con el reloj ya puesto, el hueco sale solo
                duracion = duracion_trozo(chunk)
                if duracion is None:
                    sin_hueco.append(chunk)
                else:
                    fin += duracion / 1000
            continue
        t0 = registros[0][0]
        paso = (registros[1][0] - t0) if len(registros) > 1 else 0.0
        if any(math.isnan(v) for r in registros for v in r[1:4]):
            desbordes.append(salida)
        if sigue and origen is None:
            origen = t0 - paso - fin * 1000
        for tr, T, P, E, EP, D in registros:
            t.append((tr - origen) / 1000 if sigue else fin + (tr - t0 + paso) / 1000)
            temp.append(T)
            pres.append(P)
            etot.append(E)
            eptot.append(EP)
            dens.append(D)
        fin = t[-1]
    return t, temp, pres, etot, eptot, dens, desbordes, vacios, sin_hueco


def salidas_equilibracion():
    """Salidas de la equilibración: en la primera carpeta (aquí, ../eq de la producción de una réplica, .., ../..)
    donde las haya. Antes sin ../eq: el report de rN/prod salía sin la equilibración"""
    for carpeta in (".", os.path.join("..", "eq"), "..", os.path.join("..", "..")):
        if not os.path.isdir(carpeta):
            continue
        encontradas = set()
        for patron in PATRONES_EQ:
            for ext in EXT_MDOUT:
                encontradas.update(glob.glob(os.path.join(carpeta, patron + ext)))
        if encontradas:
            # heat lo primero y press lo último; el resto por orden natural (eq_step2, eq_step3... / eq1, eq2... /
            # step6.1, step6.2...)
            return sorted(encontradas, key=lambda f: (0 if "heat" in f else 2 if "press" in f else 1,
                                                      _orden_natural(f)))
    return []


def serie_acumulada(salidas, inicio_ns=0.0, partes=False):
    """
    Une las salidas en una sola serie con tiempo acumulado (ns).
    Devuelve (t, T, P, Etot, EPtot, densidad, ficheros con '******', ficheros sin registros).
    partes: cada salida con los trozos que pmemd.cuda paró antes y sub_eq.sh siguió (<x>_part1.o...: los de la
    equilibración)
    """
    t, temp, pres, etot, eptot, dens = [], [], [], [], [], []
    desbordes, vacios = [], []
    desplazamiento = inicio_ns
    for ruta in salidas:
        registros = unir_partes([leer_mdout(r) for r in partes_salida(ruta)]) if partes else leer_mdout(ruta)
        if not registros:
            vacios.append(ruta)
            continue
        t0 = registros[0][0]
        paso = (registros[1][0] - t0) if len(registros) > 1 else 0.0
        if any(math.isnan(v) for r in registros for v in r[1:4]):
            desbordes.append(ruta)
        for tr, T, P, E, EP, D in registros:
            t.append(desplazamiento + (tr - t0 + paso) / 1000)
            temp.append(T)
            pres.append(P)
            etot.append(E)
            eptot.append(EP)
            dens.append(D)
        desplazamiento = t[-1]
    return t, temp, pres, etot, eptot, dens, desbordes, vacios


def _limpios(valores):
    return [v for v in valores if v is not None and not math.isnan(v)]


def _media_desv(valores, decimales):
    v = _limpios(valores)
    if not v:
        return "-"
    return f"{statistics.mean(v):.{decimales}f} ± {statistics.pstdev(v):.{decimales}f}"


def deriva(t, valores):
    """Pendiente de la recta de regresión (unidades/ns); None si no hay datos suficientes"""
    pares = [(x, y) for x, y in zip(t, valores) if y is not None and not math.isnan(y)]
    if len(pares) < 3:
        return None
    mx = statistics.mean(p[0] for p in pares)
    my = statistics.mean(p[1] for p in pares)
    sxx = sum((p[0] - mx) ** 2 for p in pares)
    if sxx == 0:
        return None
    return sum((p[0] - mx) * (p[1] - my) for p in pares) / sxx


def _fila(e, nombre, datos, detalle=""):
    t, temp, pres, etot, eptot, dens = datos[:6]
    pendiente = deriva(t, etot)
    return [
        # el detalle (el último paso de la equilibración), en una segunda línea: la primera columna no se parte y
        # "Equilibration (last step: 7bw1_eq_press.o)" sacaba la última columna de la caja (7BW1)
        e(nombre) + (f"<br><small>{e(detalle)}</small>" if detalle else ""),
        f"{t[-1] - t[0] + (t[1] - t[0] if len(t) > 1 else 0):.1f}",
        _media_desv(temp, 1),
        # sin presión: volumen constante (NVT o NVE: aquí no se sabe si había termostato)
        _media_desv(pres, 0) if any(abs(p) > 1e-6 for p in _limpios(pres)) else "- (constant volume)",
        _media_desv(dens, 4) if _limpios(dens) else "-",
        _media_desv(etot, 0),
        "-" if pendiente is None else f"{pendiente:+.1f}",
    ]


def _graficos(grafico_lineas, prefijo, slot, datos):
    """Temperatura, presión (si NPT), densidad (si hay) y energía total de una etapa"""
    t = datos[0]
    figuras = []
    for indice, clave, titulo, unidad, filtro in (
            (1, "temp", "Temperature", "T (K)", None),
            (2, "pres", "Pressure", "P (bar)", lambda p: abs(p) > 1e-6),
            (5, "dens", "Density", "g/cm³", None),
            (3, "etot", "Total energy", "Etot (kcal/mol)", None)):
        pares = [(x, y) for x, y in zip(t, datos[indice])
                 if y is not None and not math.isnan(y) and (filtro is None or filtro(y))]
        if len(pares) > 1:
            figuras.append(grafico_lineas(f"din_{prefijo}_{clave}", titulo, "time (ns)", unidad,
                                          [(titulo, slot, [p[0] for p in pares], [p[1] for p in pares])],
                                          y_desde_cero=False, ancho=560, alto=320))
    return f"<div class='par'>{''.join(figuras)}</div>" if figuras else ""


def seccion(e, tabla, grafico_lineas, plegable=None):
    """
    HTML de la sección (o "" si no hay salidas de Amber). Recibe las funciones de report/compare
    para no duplicarlas: e (escape), tabla(cabecera, filas, numericas), grafico_lineas(...) y
    plegable(resumen, html) para dejar las gráficas plegadas (la tabla queda a la vista).
    """
    if plegable is None:
        def plegable(resumen, contenido):
            return f"<h3>{e(resumen)}</h3>{contenido}"

    trozos = trozos_produccion()
    prod, sin_salida = [s for _, s in trozos if s], [c for c, s in trozos if not s]
    eq = [s for s in salidas_equilibracion() if os.path.abspath(s) not in {os.path.abspath(p) for p in prod}]
    if not prod and not eq:
        return ""

    datos_eq = serie_acumulada(eq, partes=True) if eq else None
    datos_prod = serie_produccion(trozos) if prod else None
    if datos_eq and not datos_eq[0]:
        datos_eq = None
    if datos_prod and not datos_prod[0]:
        datos_prod = None
    if not datos_eq and not datos_prod:
        return ""

    filas, avisos = [], []
    if datos_eq:
        # Estadísticas solo del último paso (el calentamiento no es un estado estacionario)
        ultimo = serie_acumulada(eq[-1:], partes=True)
        if ultimo[0]:
            filas.append(_fila(e, "Equilibration", ultimo, f"last step: {os.path.basename(eq[-1])}"))
    if datos_prod:
        filas.append(_fila(e, "Production", datos_prod))
        temps = _limpios(datos_prod[1])
        # la fluctuación canónica es T·√(2/Ndof) ~ T/√N (SHAKE y el agua rígida dejan ~2 grados por átomo): con
        # pocos átomos pasa de 5 K sin que pase nada (antes el aviso era fijo, 5 K)
        natom = atomos_salida(prod[0])
        if temps:
            media_t, sd_t = statistics.mean(temps), statistics.pstdev(temps)
            esperada = media_t / math.sqrt(natom) if natom else None
            limite = max(5.0, 2 * esperada) if esperada else 5.0
            if sd_t > limite:
                avisos.append(f"Production: the temperature fluctuates by {sd_t:.1f} K (standard deviation)"
                              + (f", more than twice the canonical {esperada:.1f} K of {natom} atoms" if esperada
                                 else "") + ". Check the thermostat")
    for nombre, datos in (("Equilibration", datos_eq), ("Production", datos_prod)):
        if not datos:
            continue
        for ruta in datos[6][:5]:
            avisos.append(f"{nombre}: {ruta} has ****** values (overflow: the dynamics has blown up)")
        for ruta in datos[7][:5]:
            avisos.append(f"{nombre}: {ruta} has no energy records (did it ever run?)")
    if sin_salida:
        sin_hueco = datos_prod[8] if datos_prod else []
        avisos.append(f"{len(sin_salida)} chunks without Amber output (.o/.out): "
                      f"{', '.join(sin_salida[:5])}{' ...' if len(sin_salida) > 5 else ''}. "
                      + (f"The length of {', '.join(sin_hueco[:5])} cannot be read, so the time after "
                         f"{'it' if len(sin_hueco) == 1 else 'them'} is shifted" if sin_hueco
                         else "Their time is left as a gap in the curves and the drift"))

    partes = ["<h2 id='dinamica'>Dynamics</h2>"]
    partes.append(tabla(["Stage", "Time (ns)", "T (K)", "P (bar)", "Density (g/cm³)",
                         "Etot (kcal/mol)", "Etot drift (kcal/mol/ns)"], filas, numericas=(1, 2, 3, 4, 5, 6)))
    import tema  # el párrafo de aviso (el índice lo cuenta)
    partes.append("".join(tema.aviso(e(a)) for a in avisos))
    partes.append("<p class='nota'>Mean ± standard deviation. Drift: slope of the regression line of Etot. "
                  "Time is cumulative within each stage (each output starts where the previous one ended). "
                  "Long curves are shown block-averaged. The table uses all the records.</p>")
    if datos_eq:
        partes.append(plegable(f"Equilibration · {', '.join(os.path.basename(s) for s in eq)}",
                               _graficos(grafico_lineas, "eq", 2, datos_eq)))
    if datos_prod:
        partes.append(plegable(f"Production · {len(prod)} block{'' if len(prod) == 1 else 's'}",
                               _graficos(grafico_lineas, "prod", 1, datos_prod)))
    return "".join(partes)
