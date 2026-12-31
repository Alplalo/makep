# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
El capítulo Overview de makep report: lo primero que se lee de una dinámica.
- Lo que pasó: desde cuándo está equilibrada (Chodera 2016, del job rmsd) y, si lo último en equilibrarse lo hace
  pasada la mitad de la dinámica, qué cambia y cuándo: la media antes y después de ese tiempo del RMSD de la
  proteína, la hélice, el radio de giro y la pose de cada ligando.
- Cada ligando: el tiempo en el sitio, las salidas, la mediana de su pose en cada cuarto de la dinámica, el átomo que
  más se mueve y, de la tarjeta de interacciones, las más frecuentes y las de la partida que se pierden.
- Una tarjeta por análisis con su número, una línea y el enlace a su capítulo. Con estado (verde, ámbar o rojo, y
  una palabra que lo dice) las de la estabilidad, el ligando, sus interacciones y la estructura secundaria, con los
  umbrales de ESTADOS; membrana y agua, neutras hasta tener referencias.
  Los demás capítulos, en una línea de enlaces.
- "Before you use these numbers": las marcas de un error sin meseta (cuántas hay), la media que junta el antes y el
  después, los capítulos con avisos. Debajo, los nombres de residuo de Amber que salen en el report.
Cada frase usa un criterio que makep ya calcula, ninguno nuevo, y lee los mismos ficheros que la sección del dato.
Solo biblioteca estándar (portal, Python 3.7).
"""

import html
import os
import re
import statistics

import compare
import ficha_ligando
import informe_agua
import informe_mmgbsa
import informes
import piezas
import status
import tarjeta_interacciones
from utils import columnas_dat, leer_json, propuesta_equilibracion, texto_ns

MAX_LIGANDOS = 3        # ligandos con su veredicto y sus tarjetas (los demás, en las fichas)
MAX_FRECUENTES = 4      # interacciones más frecuentes que se nombran de cada ligando
MAX_PERDIDAS = 3        # interacciones de la partida perdidas que se nombran
PUNTOS_MINI = 120       # puntos de una minigráfica, como mucho (la media de cada tramo)
CAPS = ("ACE", "NME", "NHE", "NH2")  # no son residuos para el RMSF más alto

# Los estados de las tarjetas (sus umbrales)
MITADES_RMSD = 0.3      # Å: verde si el t0 de Chodera del RMSD está en la primera mitad y sus mitades, a menos de esto
EN_SITIO_OK = 95.0      # %: el ligando, verde en el sitio >= esto, sin salidas y la pose < 2 Å en >= POSE_OK %
POSE_OK = 80.0
EN_SITIO_ROJO = 50.0    # %: por debajo, rojo (ámbar entre medias)
ANCLA = 90.0            # %: una interacción que ancla, en los cuatro cuartos
PIERDE_PRIMERO = 50.0   # %: una que se pierde, en el primer cuarto, y por debajo de PIERDE_ULTIMO en el último
PIERDE_ULTIMO = 10.0
HELICE_PUNTOS = 5.0     # puntos: la hélice, verde a menos de esto de la de la partida
RG_PCT = 2.0            # %: el radio de giro, sus dos mitades a menos de esto (si no, la tarjeta pasa a ámbar)
POSE_MOVIENDO = 0.5     # Å: la mediana de la pose en el último cuarto, sobre la del anterior: "still moving"
RMSF_BORDE = 3          # residuos: un pico a esto o menos de un hueco o de un extremo no es el que se nombra
# (palabra, clase) de cada estado: el color no es lo único que lo dice
ESTADOS = {"ok": "e-ok", "ambar": "e-ambar", "rojo": "e-rojo"}

# Los nombres de residuo de Amber que no son el del aminoácido, dichos una vez (los que salen en el report)
NOMBRES_AMBER = (
    ("GLH", "GLU with its carboxylate protonated (neutral)"),
    ("ASH", "ASP with its carboxylate protonated (neutral)"),
    ("HID", "HIS with the H on ND1 (neutral)"),
    ("HIE", "HIS with the H on NE2 (neutral)"),
    ("HIP", "HIS with both H (charged)"),
    ("CYX", "CYS in a disulfide bond"),
    ("CYM", "CYS deprotonated (charged)"),
    ("LYN", "LYS neutral"),
)

# Lo que se ve en el Overview: las tarjetas y la caja de avisos, con el tema del report (tema.py)
ESTILO = """
.rs-frases p { margin:6px 0; max-width:80ch; }
.rs-tarjetas { display:grid; grid-template-columns:repeat(auto-fill, minmax(210px, 1fr)); gap:12px;
               margin:12px 0 10px; }
.rs-tarjeta { display:flex; flex-direction:column; gap:1px; padding:12px 14px; background:var(--superficie);
              border:1px solid var(--linea); border-radius:8px; color:var(--tinta); text-decoration:none; }
.rs-tarjeta:hover { border-color:var(--lacre); }
.rs-tarjeta.e-ok { border-left:4px solid var(--ok); }
.rs-tarjeta.e-ambar { border-left:4px solid var(--aviso); }
.rs-tarjeta.e-rojo { border-left:4px solid var(--mal); }
.rs-estado { font:var(--peso-rotulo) 11px/1.3 var(--sans); letter-spacing:.04em; margin-top:2px; }
.rs-estado.e-ok { color:var(--ok); } .rs-estado.e-ambar { color:var(--aviso); } .rs-estado.e-rojo { color:var(--mal); }
.rs-tarjeta:focus-visible { outline:2px solid var(--lacre); outline-offset:2px; }
.rs-titulo { font:var(--peso-rotulo) 11px/1.3 var(--sans); letter-spacing:.08em; text-transform:uppercase;
             color:var(--tinta-2); }
.rs-cifra { font:400 24px/1.25 var(--serif); margin-top:4px; }
.rs-que, .rs-linea { font-size:13px; line-height:1.4; color:var(--tinta-2); }
.rs-linea { margin-top:4px; }
.rs-mini { display:block; width:100%; height:28px; margin-top:6px; overflow:visible; }
.rs-mini polyline { fill:none; stroke:currentColor; stroke-width:1.5; vector-effect:non-scaling-stroke; }
.rs-mini line { stroke:var(--tinta-2); stroke-width:1; stroke-dasharray:3 3; vector-effect:non-scaling-stroke; }
.rs-prot { color:var(--serie-1); }
.rs-lig { color:var(--serie-4); }
.rs-mas { font-size:14px; margin:4px 0 0; }
.rs-antes { border-left:3px solid var(--aviso); padding:10px 16px; background:var(--superficie); margin:18px 0 10px;
            border-radius:0 8px 8px 0; }
.rs-antes h3 { margin:0 0 6px; font-size:15px; }
.rs-antes ul { margin:0; padding-left:18px; }
.rs-antes li { margin:4px 0; }
@media (max-width: 520px) { .rs-tarjetas { grid-template-columns:1fr 1fr; gap:8px; }
  .rs-tarjeta { padding:10px; } .rs-cifra { font-size:20px; } }
"""

from tema import e  # noqa: E402


def _lista(cosas):
    """'a', 'a and b', 'a, b and c'"""
    cosas = list(cosas)
    if len(cosas) < 2:
        return "".join(cosas)
    return ", ".join(cosas[:-1]) + " and " + cosas[-1]


def _mayuscula(texto):
    return texto[:1].upper() + texto[1:]  # no capitalize(): pasaría RMSD a minúsculas


def leer_serie(ruta, columna=1):
    """(x, y) de un .dat con el tiempo (o el frame) en la primera columna: ([], []) sin él"""
    return columnas_dat(ruta, 0, columna)


def cuartos(valores):
    """La mediana de cada cuarto de una serie (en su orden), o None con menos de 8 valores"""
    n = len(valores)
    if n < 8:
        return None
    return [statistics.median(valores[k * n // 4:(k + 1) * n // 4]) for k in range(4)]


def antes_despues(x, y, corte):
    """(media antes de corte, media desde corte) de una serie (x en ns), o None si un lado tiene menos de 2 valores"""
    a = [v for t, v in zip(x, y) if t < corte]
    b = [v for t, v in zip(x, y) if t >= corte]
    if len(a) < 2 or len(b) < 2:
        return None
    return statistics.mean(a), statistics.mean(b)


def _cuando(d):
    return f"{texto_ns(round(d['ns'], 2))} ns" if d.get("ns") is not None else f"frame {d['frame']}"


def cambio(eq):
    """El tiempo desde el que se equilibra lo último (la serie eq["de"], Chodera 2016) si es pasada la mitad de la
    dinámica (la misma regla que no propone tramo: utils.propuesta_equilibracion): {"serie", "ns"}, o None"""
    if not eq or not eq.get("series") or propuesta_equilibracion(eq):
        return None
    d = eq["series"].get(eq.get("de"))
    if not d or d.get("ns") is None:
        return None
    return {"serie": eq["de"], "ns": d["ns"]}


def frase_equilibrio(eq):
    """Desde cuándo está equilibrada cada serie (Chodera 2016, del job rmsd), en una frase, o '' sin ellas"""
    if not eq or not eq.get("series"):
        return ""
    series = eq["series"]
    nombres = {n: status.NOMBRE_SERIE_EQ.get(n, n) for n in series}
    primero = min(d["frames"][0] for d in series.values())
    if eq["frame"] <= primero:
        return (_mayuscula(_lista(nombres[n] for n in series)) + " are steady from the start of the production "
                "(Chodera 2016).")
    orden = sorted(series, key=lambda n: (series[n].get("ns") or 0, series[n]["frame"]))
    return ("Steady part of each series (Chodera 2016): " + _lista(f"{nombres[n]} from {_cuando(series[n])}"
                                                                    for n in orden) + ".")


def _fmt(v, decimales):
    return f"{v:.{decimales}f}"


def frase_cambio(c, medidas):
    """'What changed and when': la serie que se equilibra pasada la mitad y la media antes y después de ese tiempo de
    cada medida ([(nombre, (antes, después), decimales, unidad)])"""
    t = f"{texto_ns(round(c['ns'], 2))} ns"
    texto = (f"{_mayuscula(status.NOMBRE_SERIE_EQ.get(c['serie'], c['serie']))} settles only from {t}, past half of "
             "the run.")
    partes = [f"{n} {_fmt(ad[0], d)} → {_fmt(ad[1], d)}{u}" for n, ad, d, u in medidas if ad]
    if partes:
        texto += f" Mean before and after {t}: " + _lista(partes) + "."
    return texto


def minigrafica(x, y, clase, marca=None):
    """La serie en una línea sin ejes (SVG de 120 × 28, la media de cada tramo de puntos) y, en marca (el mismo eje
    que x), una línea vertical: '' con menos de 3 puntos"""
    if len(y) < 3 or len(x) != len(y) or x[-1] <= x[0]:
        return ""
    k = max(1, -(-len(y) // PUNTOS_MINI))
    xs = [statistics.mean(x[i:i + k]) for i in range(0, len(x), k)]
    ys = [statistics.mean(y[i:i + k]) for i in range(0, len(y), k)]
    lo, hi = min(ys), max(ys)
    alto = (hi - lo) or 1.0
    x0, ancho = xs[0], (xs[-1] - xs[0]) or 1.0
    puntos = " ".join(f"{120 * (a - x0) / ancho:.1f},{26 - 24 * (b - lo) / alto:.1f}" for a, b in zip(xs, ys))
    linea = ""
    if marca is not None and xs[0] < marca < xs[-1]:
        mx = 120 * (marca - x0) / ancho
        linea = f"<line x1='{mx:.1f}' x2='{mx:.1f}' y1='0' y2='28'/>"
    return (f"<svg class='rs-mini {clase}' viewBox='0 0 120 28' preserveAspectRatio='none' aria-hidden='true'>"
            f"{linea}<polyline points='{puntos}'/></svg>")


def _seccion(id_seccion):
    """(id, título) de la sección de un análisis (el registro, informes): el enlace de su tarjeta y su nombre"""
    return informes.rotulo(id_seccion)[:2]


def tarjeta(ident, titulo, cifra, que, linea="", mini="", estado=None):
    """Una tarjeta: el enlace a su capítulo con el número principal, qué es, una línea y su minigráfica. estado:
    (clave de ESTADOS, palabra, por qué) o None (neutra): el borde de su color, la palabra y el porqué al pasar"""
    clase, extra, titulo_a = "", "", ""
    if estado:
        clase = " " + ESTADOS[estado[0]]
        extra = f"<span class='rs-estado {ESTADOS[estado[0]]}'>{e(estado[1])}</span>"
        titulo_a = f" title='{e(estado[2])}'"
    return (f"<a class='rs-tarjeta{clase}' href='#s-{e(ident)}'{titulo_a}><span class='rs-titulo'>{e(titulo)}</span>"
            f"{extra}<span class='rs-cifra'>{e(cifra)}</span><span class='rs-que'>{e(que)}</span>{mini}"
            + (f"<span class='rs-linea'>{e(linea)}</span>" if linea else "") + "</a>")


# ------------------------------------------------------------------------------------- los estados
def estado_rmsd(eq, v):
    """Verde si el t0 de Chodera del RMSD de la proteína está en la primera mitad y las medias de sus dos mitades
    difieren menos de MITADES_RMSD; si no, ámbar. None sin la serie o sin el equilibrado"""
    d = ((eq or {}).get("series") or {}).get("rmsd")
    if not d or d.get("t0") is None or not d.get("n") or len(v) < 4:
        return None
    dif = abs(statistics.mean(v[:len(v) // 2]) - statistics.mean(v[len(v) // 2:]))
    if d["t0"] <= d["n"] / 2 and dif < MITADES_RMSD:
        return ("ok", "steady", f"Steady in the first half (Chodera) and the two halves within {MITADES_RMSD:g} Å")
    return ("ambar", "drifting", "It settles past half of the run" if d["t0"] > d["n"] / 2 else
            f"The means of the two halves differ by {dif:.2f} Å (more than {MITADES_RMSD:g})")


def estado_ligando(lig, pose=None):
    """Verde en el sitio >= EN_SITIO_OK %, sin salidas y la pose < 2 Å en >= POSE_OK % de los frames (y sin seguir
    moviéndose: still_moving); rojo en el sitio < EN_SITIO_ROJO %; ámbar lo demás. None sin el dato"""
    en = lig.get("en_sitio")
    if en is None:
        return None
    if en < EN_SITIO_ROJO:
        return ("rojo", "leaves", f"In its site in less than {EN_SITIO_ROJO:g} % of the frames")
    menor = (lig.get("rmsd") or {}).get("menor_2")
    salidas = lig.get("salidas", 0) or 0
    moviendo = still_moving(pose or [])
    if en >= EN_SITIO_OK and not salidas and menor is not None and menor >= POSE_OK and not moviendo:
        return ("ok", "bound", f"In its site >= {EN_SITIO_OK:g} % of the frames, no exits, pose < 2 Å in >= "
                f"{POSE_OK:g} %")
    return ("ambar", "still moving" if moviendo else "moves",
            "The median pose of the last quarter is more than 0.5 Å above that of the one before" if moviendo else
            f"In its site but not all of: >= {EN_SITIO_OK:g} % of the frames, no exits, pose < 2 Å in >= {POSE_OK:g} %")


def still_moving(pose):
    """¿La mediana de la pose en el último cuarto pasa a la del anterior en más de POSE_MOVIENDO Å?"""
    q = cuartos(pose)
    return bool(q) and q[3] - q[2] > POSE_MOVIENDO


def por_residuo(filas):
    """[(nombre, cuántas, [filas])]: las interacciones de un tipo con un residuo, una entrada de una frase aunque sean
    varias filas (un residuo que une dos grupos del ligando salía dos veces con las mismas palabras). cuántas: '' con
    una fila, '2 groups of the ligand' si cada fila tiene el suyo, 'both ways' con los dos sentidos de un mismo par
    (dos hidroxilos que se turnan de dador) y, lo demás, '4 interactions' (dos anillos con dos anillos)"""
    def atomos(x, lado):
        return tuple(sorted(x.get(lado) or []))

    def cuantas(xs):
        n, pares = len(xs), {(atomos(x, "atomos_lig"), atomos(x, "atomos_res")) for x in xs}
        if n == 1:
            return ""
        if len({lig for lig, _ in pares if lig}) == n:
            return f"{n} groups of the ligand"
        sentidos = {x.get("sentido") for x in xs if x.get("sentido")}
        return "both ways" if len(pares) == 1 and len(sentidos) == n else f"{n} interactions"
    grupos = {}
    for x in filas:
        nombre = f"{tarjeta_interacciones.NOMBRE_TIPO.get(x['tipo'], x['tipo'])} {x['residuo']}"
        grupos.setdefault(nombre, []).append(x)
    return [(nombre, cuantas(xs), xs) for nombre, xs in grupos.items()]


def estado_interacciones(tarjeta_lig):
    """Ámbar si alguna interacción se pierde (>= PIERDE_PRIMERO % en el primer cuarto y < PIERDE_ULTIMO % en el
    último); verde si alguna ancla (>= ANCLA % en los cuatro cuartos) y ninguna se pierde; None (neutra) si no.
    (ámbar o verde, la palabra, el porqué y las que lo deciden)"""
    filas = [x for x in (tarjeta_lig or {}).get("interacciones") or [] if x["tipo"] not in tarjeta_interacciones.APARTE]
    n = (tarjeta_lig or {}).get("frames") or 0
    pierden, anclan = [], []
    for x in filas:
        vs = tarjeta_interacciones.ventanas(x, n)
        if not vs or len(vs) != 4:
            continue
        if vs[0] >= PIERDE_PRIMERO and vs[3] < PIERDE_ULTIMO:
            pierden.append(x)
        elif min(vs) >= ANCLA:
            anclan.append(x)

    def cuales(xs):
        return ", ".join(nombre + (f" ({cuantas})" if cuantas else "") for nombre, cuantas, _ in por_residuo(xs)[:3])
    if pierden:
        return ("ambar", "one is lost" if len(pierden) == 1 else f"{len(pierden)} are lost",
                f">= {PIERDE_PRIMERO:g} % in the first quarter and < {PIERDE_ULTIMO:g} % in the last: "
                + cuales(pierden))
    if anclan:
        return ("ok", "anchored", f">= {ANCLA:g} % in the four quarters: " + cuales(anclan))
    return None


def estado_secstruct(hel, partida, rg=None, rg_deriva=None):
    """Verde si la hélice está a menos de HELICE_PUNTOS de la de la partida (y el radio de giro de la segunda mitad,
    a menos de RG_PCT % del de la primera: rg_deriva, su diferencia en Å); si no, ámbar. None sin la de la partida"""
    if hel is None or partida is None:
        return None
    if abs(hel - partida) >= HELICE_PUNTOS:
        return ("ambar", "changed", f"The helix is {hel - partida:+.1f} points from the start structure")
    if rg and rg_deriva is not None:
        pct = 100.0 * rg_deriva / rg
        if abs(pct) >= RG_PCT:
            return ("ambar", "changed", f"The radius of gyration changes {pct:+.1f} % from the first half to the "
                                        "second")
    return ("ok", "as at the start", f"The helix within {HELICE_PUNTOS:g} points of the start structure")


# ------------------------------------------------------------------------------------------------ las medidas
def _residuo(rotulo):
    """'GLU 38 · chain A' -> ('GLU', 'A', 38, 'GLU A:38'); None con el número del top"""
    m = re.match(r"(?:(\S+) )?(-?\d+)(\S*) · chain (\S+)$", str(rotulo))
    if not m:
        return None
    nombre = m.group(1) if m.group(1) and m.group(1) != "residue" else ""
    return nombre, m.group(4), int(m.group(2)), f"{nombre + ' ' if nombre else ''}{m.group(4)}:{m.group(2)}{m.group(3)}"


def donde_rmsf(rotulos, p):
    """Junto a qué está el residuo de la posición p del RMSF: ' (the first residue of chain A)', ' (next to the
    unmodelled stretch A:39-43)'... o ''. Un pico en un extremo libre no es un lazo móvil"""
    r = _residuo(rotulos.get(p))
    if not r:
        return ""
    _, cadena, numero, _ = r
    antes, despues = _residuo(rotulos.get(p - 1)), _residuo(rotulos.get(p + 1))
    if not antes or antes[1] != cadena:
        return f" (the first residue of chain {cadena})"
    if not despues or despues[1] != cadena:
        return f" (the last residue of chain {cadena})"
    for a, b in ((antes[2], numero), (numero, despues[2])):
        if b - a > 1:
            hueco = f"{cadena}:{a + 1}" + (f"-{b - 1}" if b - a > 2 else "")
            return f" (next to the unmodelled stretch {hueco})"
    return ""


def cerca_de_borde(rotulos, p, n=RMSF_BORDE):
    """¿El residuo de la posición p del RMSF está a n residuos o menos de un extremo de su cadena o de un hueco? Su
    pico no es el que se nombra (un extremo libre no es un lazo móvil)"""
    r = _residuo(rotulos.get(p))
    if not r:
        return False
    for k in range(1, n + 2):  # (el del extremo está a 0; el que está a n, tiene n vecinos seguidos y el siguiente no)
        for lado in (-1, 1):
            o = _residuo(rotulos.get(p + lado * k))
            if not o or o[1] != r[1] or o[2] != r[2] + lado * k:
                return True
    return False


def _rmsd(r, c, eq=None):
    """La tarjeta del RMSD de la proteína y el RMSF (compare.cargar_replica), o ''"""
    v = r.get("rmsd") or []
    if not v:
        return ""
    a, b = v[:len(v) // 2], v[len(v) // 2:]
    linea = (f"{statistics.mean(a):.2f} Å in the first half, {statistics.mean(b):.2f} Å in the second"
             if len(a) >= 1 and len(b) >= 1 and len(v) >= 4 else "")
    if r.get("rmsf"):
        series, rotulos = compare.series_rmsf(compare.Comparacion(["."], ["RMSF"]), [r])
        puntos = [(y, p) for p, y in zip(series[0][2], series[0][3])
                  if (_residuo(rotulos.get(p)) or ("",))[0] not in CAPS] if series else []
        if puntos:
            # el pico más alto lejos de un hueco o de un extremo; si todos lo están, el más alto
            lejos = [(y, p) for y, p in puntos if not cerca_de_borde(rotulos, p)]
            y, p = max(lejos or puntos)
            res = _residuo(rotulos.get(p))
            linea += (". " if linea else "") + (
                f"RMSF median {statistics.median(y for y, _ in puntos):.2f} Å, the largest "
                + ("away from the chain ends and gaps " if lejos and max(lejos) != max(puntos) else "")
                + f"{y:.2f} Å at {res[3] if res else rotulos.get(p, p)}{donde_rmsf(rotulos, p)}")
    marca = c["ns"] if c and "ns" in (r.get("eje_x") or "") else None
    return tarjeta(*_seccion("rmsd"), f"{statistics.mean(v):.2f} Å", "protein RMSD, mean", linea,
                   minigrafica(r["rmsd_x"], v, "rs-prot", marca), estado_rmsd(eq, v))


def _secstruct(datos, c):
    """La tarjeta de la estructura secundaria (secstruct_results/summary.json), o ''"""
    p = (datos or {}).get("proteina") or {}
    hel = (p.get("helice") or {}).get("media")
    if hel is None:
        return ""
    partes = []
    partida = ((datos.get("partida") or {}).get("proteina") or {}).get("helice")
    if partida is not None:
        partes.append(f"{partida:.1f} % in the start structure")
    rg = (p.get("rg") or {}).get("media")
    if rg is not None:
        partes.append(f"radius of gyration {rg:.2f} Å")
    x, y = leer_serie(os.path.join("secstruct_results", "time.dat"))
    return tarjeta(*_seccion("secstruct"), f"{hel:.1f} %", "helix, mean", _mayuscula(", ".join(partes)),
                   minigrafica(x, y, "rs-prot", c["ns"] if c else None),
                   estado_secstruct(hel, partida, rg, (p.get("deriva") or {}).get("rg")))


def _base(lig):
    return ficha_ligando._fichero(lig["ficha"])


def serie_pose(lig):
    """(tiempo en ns, RMSD de la pose) de un ligando (ligand_results/<ficha>_time.dat)"""
    return leer_serie(os.path.join("ligand_results", f"{_base(lig)}_time.dat"))


def nombre_ligando(lig, tarjetas):
    """Cómo se llama un ligando: el de su tarjeta de interacciones ('NDX A:602'), o el de la ficha"""
    t = tarjetas.get(lig["ficha"])
    return (t or {}).get("etiqueta") or lig["ficha"]


# --------------------------------------------------------------------------------------------- los ligandos
def frases_ligando(lig, tarjeta_lig, umbral, conservada, quien):
    """Lo que se sabe de un ligando (su ficha y su tarjeta de interacciones), en frases de texto"""
    frases = []
    if lig.get("en_sitio") is not None:
        salidas, primera = lig.get("salidas", 0), lig.get("primera_salida_ns")
        frases.append(f"{quien} is in its site in {lig['en_sitio']:.0f} % of the frames, "
                      + ("with no exits." if not salidas else
                         f"with {salidas} exit{'s' if salidas != 1 else ''}"
                         + (f" (the first at {primera:.1f} ns)." if primera is not None else ".")))
    _, pose = serie_pose(lig)
    q = cuartos(pose)
    r = lig.get("rmsd") or {}
    if q:
        frases.append("Pose RMSD against the start, median in each quarter of the run: "
                      + _lista(f"{v:.1f}" for v in q) + " Å.")
    elif r.get("mediana") is not None:
        frases.append(f"Pose RMSD against the start: median {r['mediana']:.2f} Å.")
    peor = lig.get("peor_atomo") or {}
    if peor.get("nombre"):
        frases.append(f"The atom that moves most: {peor['nombre']} ({peor['rmsd']:.1f} Å).")
    nat = lig.get("contactos_nativos") or {}
    if nat.get("n"):
        frases.append(f"Native contacts kept (by their atom pairs of the start): {nat['conservados']} of {nat['n']}.")
    if tarjeta_lig:
        filas = [x for x in tarjeta_lig.get("interacciones") or [] if x["tipo"] not in tarjeta_interacciones.APARTE]
        frecuentes = sorted(filas, key=lambda x: -x["ocupacion"])
        frecuentes = [x for x in frecuentes if x["ocupacion"] >= umbral]
        if frecuentes:
            frases.append("Most frequent interactions: " + _lista(
                f"{nombre} ({_lista(format(x['ocupacion'], '.0f') for x in xs)} %{', ' + cuantas if cuantas else ''})"
                for nombre, cuantas, xs in por_residuo(frecuentes)[:MAX_FRECUENTES]) + ".")
        perdidas = tarjeta_interacciones.cuentas(tarjeta_lig, umbral, conservada)["perdidas"]
        if perdidas:
            nombradas = [tarjeta_interacciones.perdida_texto(x, filas, conservada) for x in perdidas[:MAX_PERDIDAS]]
            resto = len(perdidas) - len(nombradas)
            frases.append(f"Lost from the start (below {conservada:g} % of the frames): " + ", ".join(nombradas)
                          + (f" and {resto} more" if resto > 0 else "") + ".")
    return frases


def _tarjetas_ligando(lig, tarjeta_lig, umbral, conservada, quien, c):
    """Las tarjetas de un ligando: [(capítulo, HTML)] de la ficha (en el sitio y la pose) y de sus interacciones"""
    salida = []
    if lig.get("en_sitio") is not None:
        r = lig.get("rmsd") or {}
        linea = ", ".join(x for x in (f"pose RMSD median {r['mediana']:.2f} Å" if r.get("mediana") is not None
                                      else "",
                                      f"{lig.get('salidas', 0)} exit{'s' if lig.get('salidas', 0) != 1 else ''}")
                          if x)
        x, y = serie_pose(lig)
        salida.append(("ligand", tarjeta("ligand", f"Ligand {quien}", f"{lig['en_sitio']:.0f} %",
                                         "of the frames in the site", _mayuscula(linea),
                                         minigrafica(x, y, "rs-lig", c["ns"] if c else None),
                                         estado_ligando(lig, y))))
    if tarjeta_lig:
        k = tarjeta_interacciones.cuentas(tarjeta_lig, umbral, conservada)
        if k["partida"] is None:
            linea = ""
        elif not k["partida"]:
            linea = "None of them in the start structure"
        else:
            linea = (f"Of the {k['partida']} in the start structure, {k['conservadas']} kept and "
                     f"{len(k['perdidas'])} lost")
        salida.append(("interactions", tarjeta("interactions", f"Interactions of {quien}", str(k["arriba"]),
                                               f"in at least {umbral:g} % of the frames", linea,
                                               estado=estado_interacciones(tarjeta_lig))))
    return salida


# ------------------------------------------------------------------------------------------- otras tarjetas
def _mmgbsa(nombres):
    """Las tarjetas de MM-GBSA (una por ligando). nombres: {etiqueta del top ('9LI181'): cómo se llama en el report}"""
    datos = informe_mmgbsa.cargar(".")
    salida = []
    for x in ((datos or {}).get("ligandos") or [])[:MAX_LIGANDOS]:
        par = (x.get("componentes") or {}).get("DELTA TOTAL")
        if not par:
            continue
        err = informe_mmgbsa.error_media(x.get("dg_frames"))
        cifra = piezas.cifra(par[0], (err or {}).get("sem"), (err or {}).get("meseta"), 1)
        sin = bool((x.get("config") or {}).get("membrana_quitada"))
        salida.append(tarjeta("mmgbsa", f"MM-GBSA {nombres.get(x['ligando'], x['ligando'])}", cifra, "ΔG, kcal/mol",
                              "No entropy: to rank ligands, not a measured ΔG"
                              + (", without the lipids" if sin else "")))
    return salida


def _pockets(datos):
    bolsillos = (datos or {}).get("bolsillos") or []
    if not bolsillos:
        return ""
    de_lig = [b for b in bolsillos if b.get("de_ligando")]
    b = de_lig[0] if de_lig else max(bolsillos, key=lambda x: x.get("volumen") or 0)
    quien = (f"the pocket of {', '.join(b['de_ligando'])}" if de_lig else "the largest")
    linea = f"{_mayuscula(quien)}: {b.get('volumen', 0):.0f} Å³"
    if b.get("abierto") is not None:
        linea += f", open in {100 * b['abierto']:.0f} % of the frames"
    return tarjeta(*_seccion("pockets"), str(len(bolsillos)),
                   f"in at least {100 * datos.get('frecuencia', 0.5):.0f} % of the frames", linea)


def _agua(datos):
    sitios = (datos or {}).get("sitios") or []
    if not sitios:
        return ""
    clases = ((datos.get("residencia") or {}).get("clases")) or {}
    linea = ", ".join(f"{clases[k]} {k}" for k in ("structural", "stable", "intermediate", "transient")
                      if clases.get(k))
    atrapados = informe_agua.atrapados(datos)
    if atrapados:
        linea += f". {len(atrapados)} trapped (site{'s' if len(atrapados) != 1 else ''} " \
                 f"{informe_agua._lista_sitios(atrapados)})"
    seco = informe_agua.tramo_seco(datos, informe_agua.fosforos())
    if seco:
        linea += f". No site in {seco['tramo']:.0f} Å of the {seco['grosor']:.0f} Å inside the bilayer"
    return tarjeta(*_seccion("hydration"), str(len(sitios)), "hydration sites", _mayuscula(linea.lstrip(". ")))


def _membrana(datos):
    g = (datos or {}).get("grosor") or {}
    if g.get("media") is None:
        return ""
    apl = ""
    for s, d in (datos.get("apl_voronoi") or {}).items():
        if (d.get("ambas") or {}).get("media") is not None:
            apl = f"Area per lipid {d['ambas']['media']:.1f} Å² ({s}, Voronoi)"
            break
    return tarjeta(*_seccion("membrane"), f"{g['media']:.1f} Å", "thickness (P to P)", apl)


def _json(ruta):
    return leer_json(ruta)


# -------------------------------------------------------------------------------------------- los avisos
def marcas_sin_meseta(textos):
    """Cuántos valores llevan la marca de un error por bloques sin meseta ('(no plateau)' o '*' tras el ±) en el HTML
    de las secciones (sin sus scripts)"""
    return sum(piezas.Bloque(h).sin_meseta for h in textos)


def marcas_por_capitulo(secciones):
    """[(id, título, cuántos valores sin meseta)] de las secciones que tienen alguno, de más a menos (marcas_sin_meseta
    de cada una): en 7BW1, 198 de los 235 eran filas de la huella de interacciones, y el total solo asustaba"""
    por = [(i, t, marcas_sin_meseta([h])) for i, t, _, h in secciones if h]
    return sorted((x for x in por if x[2]), key=lambda x: -x[2])


def nombres_amber(textos):
    """Los nombres de residuo de Amber de NOMBRES_AMBER que salen en el texto de las secciones: [(nombre, qué es)]"""
    junto = " ".join(piezas.sin_guiones(h) for h in textos)
    # una pasada con los ocho nombres (eran ocho búsquedas por todo el HTML, con sus PNG: 0,17 s del report)
    vistos = set(re.findall(r"\b(" + "|".join(n for n, _ in NOMBRES_AMBER) + r")\b", junto))
    return [(n, q) for n, q in NOMBRES_AMBER if n in vistos]


def caja_avisos(secciones, c):
    """'Before you use these numbers': las marcas sin meseta, la media que junta el antes y el después del cambio y
    los capítulos con avisos (con su enlace). '' sin nada que decir"""
    items = []
    por = marcas_por_capitulo(secciones)
    n = sum(k for _, _, k in por)
    if n:
        if len(por) > 1:
            donde = ": " + _lista(f"{k} in <a href='#s-{e(i)}'>{e(t)}</a>" for i, t, k in por)
        else:
            donde = f", in <a href='#s-{e(por[0][0])}'>{e(por[0][1])}</a>"
        items.append(f"<b>(no plateau)</b> or <b>*</b> after a ± value: the block error found no plateau, so the ± "
                     "is a lower bound of the error of the mean (the series is correlated over longer times than the "
                     f"blocks that fit). {n} value{'s' if n != 1 else ''} in this report carr"
                     f"{'y' if n != 1 else 'ies'} it{donde}.")
    if c:
        t = texto_ns(round(c["ns"], 2))
        items.append(f"Averages over the whole run join the part before {e(t)} ns, while "
                     f"{e(status.NOMBRE_SERIE_EQ.get(c['serie'], c['serie']))} had not settled, with the part after "
                     f"it. The part after it alone: --range {e(t)}ns- in makep submit-&lt;job&gt; (less than half of "
                     "the run). A longer run, or more replicas, would say whether it settles.")
    con = [(i, t, piezas.Bloque(h).avisos) for i, t, _, h in secciones if h]
    con = [x for x in con if x[2]]
    if con:
        items.append("Warnings in " + _lista(f"<a href='#s-{e(i)}'>{e(t)}</a> ({k})" for i, t, k in con) + ".")
    if not items:
        return ""
    return ("<div class='rs-antes'><h3>Before you use these numbers</h3><ul>"
            + "".join(f"<li>{x}</li>" for x in items) + "</ul></div>")


# ------------------------------------------------------------------------------------------------ la sección
def seccion(secciones):
    """El capítulo Overview: secciones, las demás del report [(id, título, grupo, HTML)] (para los enlaces, los
    avisos y las marcas). '' sin nada que resumir"""
    hechas = [(i, t, g, h) for i, t, g, h in secciones if h]
    ids = {i for i, _, _, _ in hechas}
    eq, _ = status.equilibracion_rmsd()
    c = cambio(eq)
    r = compare.cargar_replica(".")
    ss = _json(os.path.join("secstruct_results", "summary.json"))
    fichas = ficha_ligando.cargar() or {}
    inter = tarjeta_interacciones.cargar() or {}
    tarjetas_lig = {x.get("ficha"): x for x in inter.get("ligandos") or []}
    umbral = float(inter.get("umbral") or tarjeta_interacciones.UMBRAL)
    conservada = float(inter.get("conservada") or tarjeta_interacciones.CONSERVADA)
    ligandos = (fichas.get("ligandos") or [])[:MAX_LIGANDOS]
    # los ligandos con tarjeta de interacciones y sin ficha (sin el job ligand): su tarjeta también
    sin_ficha = [x for f, x in tarjetas_lig.items() if f not in {lig["ficha"] for lig in fichas.get("ligandos") or []}]

    frases = []
    linea = frase_equilibrio(eq)
    if linea:
        frases.append(f"<p>{e(linea)}</p>")
    if c:
        medidas = [("protein RMSD", antes_despues(r["rmsd_x"], r["rmsd"], c["ns"]) if r.get("rmsd")
                    and "ns" in (r.get("eje_x") or "") else None, 2, " Å")]
        x, y = leer_serie(os.path.join("secstruct_results", "time.dat"))
        medidas.append(("helix", antes_despues(x, y, c["ns"]), 1, " %"))
        x, y = leer_serie(os.path.join("secstruct_results", "rg.dat"))
        medidas.append(("radius of gyration", antes_despues(x, y, c["ns"]), 2, " Å"))
        for lig in ligandos:
            x, y = serie_pose(lig)
            medidas.append((f"pose of {nombre_ligando(lig, tarjetas_lig)}", antes_despues(x, y, c["ns"]), 1, " Å"))
        frases.append(f"<h3>What changed and when</h3><p>{e(frase_cambio(c, medidas))}</p>")
    for lig in ligandos:
        quien = nombre_ligando(lig, tarjetas_lig)
        texto = frases_ligando(lig, tarjetas_lig.get(lig["ficha"]), umbral, conservada, quien)
        if texto:
            frases.append(f"<h3>Ligand {e(quien)}</h3><p>{e(' '.join(texto))}</p>")
    for t in sin_ficha[:MAX_LIGANDOS - len(ligandos)]:
        quien = t.get("etiqueta") or t.get("ficha")
        texto = frases_ligando({"ficha": t.get("ficha")}, t, umbral, conservada, quien)
        if texto:
            frases.append(f"<h3>Ligand {e(quien)}</h3><p>{e(' '.join(texto))}</p>")
    resto = len(fichas.get("ligandos") or []) - len(ligandos)
    if resto > 0:
        frases.append(f"<p>And {resto} more ligand{'s' if resto != 1 else ''} in the "
                      "<a href='#s-ligand'>Ligand cards</a>.</p>")

    tarjetas, con_tarjeta = [], set()

    def pon(ident, html_):
        if html_ and ident in ids:
            tarjetas.append(html_)
            con_tarjeta.add(ident)
    pon("rmsd", _rmsd(r, c, eq))
    pon("secstruct", _secstruct(ss, c))
    for lig in ligandos:
        for ident, t in _tarjetas_ligando(lig, tarjetas_lig.get(lig["ficha"]), umbral, conservada,
                                          nombre_ligando(lig, tarjetas_lig), c):
            pon(ident, t)
    for t in sin_ficha[:MAX_LIGANDOS - len(ligandos)]:
        for ident, x in _tarjetas_ligando({"ficha": t.get("ficha")}, t, umbral, conservada,
                                          t.get("etiqueta") or t.get("ficha"), c):
            pon(ident, x)
    for t in _mmgbsa({f"{lig['nombre']}{lig['residuo']}": nombre_ligando(lig, tarjetas_lig)
                      for lig in fichas.get("ligandos") or [] if lig.get("nombre") and lig.get("residuo")}):
        pon("mmgbsa", t)
    pon("pockets", _pockets(_json(os.path.join("pockets_results", "summary.json"))))
    pon("hydration", _agua(_json(os.path.join("hydration_results", "summary.json"))))
    pon("membrane", _membrana(_json(os.path.join("membrane_results", "summary.json"))))
    otras = [(i, t) for i, t, _, _ in hechas if i not in con_tarjeta]
    if not frases and not tarjetas:
        return ""
    partes = ["<h2 id='overview'>Overview</h2>"]
    if frases:
        partes.append("<div class='rs-frases'>" + "".join(frases) + "</div>")
    if tarjetas:
        partes.append("<div class='rs-tarjetas'>" + "".join(tarjetas) + "</div>")
    if otras:
        partes.append("<p class='rs-mas'>Also in this report: "
                      + ", ".join(f"<a href='#s-{e(i)}'>{e(t)}</a>" for i, t in otras) + ".</p>")
    partes.append(caja_avisos(hechas, c))
    nombres = nombres_amber(h for _, _, _, h in hechas)
    if nombres:
        partes.append("<p class='nota'>Residue names of Amber in this report: "
                      + ", ".join(f"{e(n)} is {e(q)}" for n, q in nombres) + ".</p>")
    # "Copy summary" (tema.JS): las frases y las tarjetas en texto, para un correo o una diapositiva
    partes.append("<p><button type='button' class='boton-copiar' data-copia='rs-texto'>Copy summary</button></p>"
                  f"<pre id='rs-texto' hidden>{e(texto_plano(frases, tarjetas))}</pre>")
    return "".join(partes)


def _plano(h):
    return html.unescape(re.sub(r"<[^>]+>", "", h)).strip()


def texto_plano(frases, tarjetas):
    """El resumen en texto: las frases (sus títulos aparte) y una línea por tarjeta ('- RMSD / RMSF: 1.74 Å, protein
    RMSD, mean. 1.59 Å in the first half...')"""
    lineas = []
    for f in frases:
        for titulo, texto in re.findall(r"(?:<h3>(.*?)</h3>)?<p>(.*?)</p>", f, re.S):
            if titulo:
                lineas += ["", _plano(titulo)]
            lineas.append(_plano(texto))
    for t in tarjetas:
        partes = [_plano(x) for x in re.findall(r"<span class='rs-[a-z]+'>(.*?)</span>", t, re.S)]
        estado = re.search(r"<span class='rs-estado [^']*'>(.*?)</span>", t, re.S)
        if partes:
            lineas.append(f"- {partes[0]}" + (f" [{_plano(estado.group(1))}]" if estado else "")
                          + f": {partes[1]} {partes[2]}" + (f". {partes[3]}" if len(partes) > 3 else ""))
    return "\n".join(lineas).strip()
