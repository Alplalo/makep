# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
El diagrama 2D de un ligando con sus interacciones (el job interactions y la tarjeta del report). Lo importan el
portal (Python 3.7, sin numpy) y los jobs.

- Las coordenadas 2D de PDBe (pdbechem_v2/<ID>.cif: los bloques _pdbe_chem_comp_atom_depiction y
  _pdbe_chem_comp_bond_depiction, por nombre de átomo del CCD). Los jobs no tienen red: las baja el portal a
  00_source/depiction/ (bajar: en el review y al enviar makep submit-interactions) y el job las lee (leer)
- El dibujo de un ligando del top (del_ligando): sus átomos pesados con las coordenadas de PDBe, por nombre o, si sus
  nombres no son los del CCD, emparejando sus enlaces (grafo_mol.isomorfismos). Sin PDBe, una proyección de su 3D
  sobre su plano principal (proyeccion)
- Dónde va cada cosa (anclas, disposicion): el punto del ligando de cada interacción y la etiqueta de cada residuo
  alrededor del ligando, sin pisarse. Una sola regla para la figura del job y para la tarjeta
"""

import math
import os
import re

from utils import escribir_atomico, buscar_arriba

URL = "https://www.ebi.ac.uk/pdbe/static/files/pdbechem_v2/{}.cif"
SOURCE = "00_source"
CARPETA = "depiction"          # en 00_source/: <ID>.cif, como se baja
NIVELES = 5                    # carpetas por encima en las que se busca 00_source/
ORDEN = {"SING": 1, "SINGLE": 1, "DOUB": 2, "DOUBLE": 2, "TRIP": 3, "TRIPLE": 3, "AROM": 1, "AROMATIC": 1}
MARGEN = 3.0                   # del borde del ligando a la etiqueta de un residuo (unidades del dibujo: un enlace, 1,5)
ALTO = 1.5                     # alto de la etiqueta de un residuo
ANCHO_LETRA = 0.52             # ancho de cada letra de la etiqueta
MAX_SOBRAN = 3                 # pesados de PDBe que pueden faltarle al ligando del top (los de un grupo que sale)
SIN_2D = ".missing"            # en 00_source/depiction/: <ID>.missing, un código que PDBe no tiene (no se repite)
_TOKEN = re.compile(r'"[^"]*"|\'[^\']*\'|\S+')


def carpeta_source(carpeta="."):
    """La carpeta 00_source/ del proyecto (en esta carpeta o hasta NIVELES por encima), o None"""
    return buscar_arriba(carpeta, SOURCE, NIVELES)


def ruta(source, codigo):
    return os.path.join(source, CARPETA, f"{codigo}.cif")


def codigos(nombre):
    """Los códigos del CCD que puede tener un residuo del top, por orden: su nombre o, si es uno de los que pone
    MCPB.py a un cofactor de un sitio metálico (SM1 = la SAM: dos caracteres y un número), los cofactores que
    encajan en él (sistema_utils.CANDIDATOS_MCPB: SM1 -> S?M -> SAM), y entonces su nombre no (SM1 es en el CCD otra
    molécula). Cuál es lo dice del_ligando: sus enlaces tienen que ser los de PDBe"""
    import sistema_utils as su
    nombre = (nombre or "").strip()
    if su._RE_MCPB.match(nombre) and nombre not in su.AMINOACIDOS:
        candidatos = [c for c in su.CANDIDATOS_MCPB if c[0] == nombre[0] and c[2] == nombre[1]]
        if candidatos:
            return candidatos
    return [nombre] if nombre else []


def leer_de(source, nombre):
    """[leer() del CIF de PDBe de cada código posible de ese residuo (codigos) que esté en source/depiction/]"""
    if not source:
        return []
    return [d for d in (leer(ruta(source, c)) for c in codigos(nombre)) if d]


def _bucle(lineas, prefijo):
    """Las filas ({columna: valor}) del bucle de un mmCIF cuyas columnas empiezan por prefijo"""
    filas, columnas, dentro = [], [], False
    for linea in lineas:
        t = linea.strip()
        if t.startswith(prefijo):
            columnas.append(t.split()[0][len(prefijo):])
            dentro = True
        elif dentro:
            if not t or t.startswith("#") or t.startswith("loop_") or t.startswith("_"):
                break
            valores = [v[1:-1] if len(v) > 1 and v[0] == v[-1] and v[0] in "\"'" else v for v in _TOKEN.findall(t)]
            if len(valores) == len(columnas):
                filas.append(dict(zip(columnas, valores)))
    return filas


def leer(fichero):
    """{"atomos": {nombre: (elemento, x, y)}, "enlaces": [(nombre, nombre, orden)]} del CIF de PDBe de un ligando (sus
    coordenadas 2D, con la y hacia arriba), o None si no está o no las tiene"""
    try:
        with open(fichero, encoding="utf-8", errors="replace") as f:
            lineas = f.read().splitlines()
    except OSError:
        return None
    atomos = {}
    for a in _bucle(lineas, "_pdbe_chem_comp_atom_depiction."):
        try:
            atomos[a["atom_id"]] = (a["element"], float(a["model_Cartn_x"]), float(a["model_Cartn_y"]))
        except (KeyError, ValueError):
            return None
    enlaces = [(b.get("atom_id_1"), b.get("atom_id_2"), ORDEN.get((b.get("value_order") or "").upper(), 1))
               for b in _bucle(lineas, "_pdbe_chem_comp_bond_depiction.")]
    enlaces = [b for b in enlaces if b[0] in atomos and b[1] in atomos]
    return {"atomos": atomos, "enlaces": enlaces} if atomos else None


def bajar(source, codigos, timeout=15):
    """Baja a source/depiction/ el CIF de PDBe (coordenadas 2D) de los ligandos que aún no lo tengan. Solo en el
    portal (los jobs no tienen red). -> (los bajados, los que no se pudo). Un código que PDBe no tiene (un ligando
    sin CCD) no para los demás, un fallo de la red sí. Nunca lanza un error: sin el fichero se dibuja una proyección"""
    # urllib y socket aquí: al cargar el módulo eran 12 a 17 ms de cada orden del portal (report, submit_job), y solo
    # baja esta función
    import socket
    import urllib.error
    import urllib.request
    import sistema_utils as su  # los nombres pueden ser los de un top, que no han pasado por su.leer_pdb
    hechos, fallos = [], []

    def falta(c):
        return not os.path.exists(ruta(source, c)) and not os.path.exists(ruta(source, c)[:-len(".cif")] + SIN_2D)
    pendientes = [c for c in dict.fromkeys(codigos) if su.resn_valido(c or "") and falta(c)]
    for n, codigo in enumerate(pendientes):
        try:
            try:
                with urllib.request.urlopen(URL.format(codigo.upper()), timeout=timeout) as r:
                    datos = r.read()
            except urllib.error.HTTPError as e:
                if e.code != 404:
                    raise
                datos = b""
            os.makedirs(os.path.dirname(ruta(source, codigo)), exist_ok=True)
            if not datos.lstrip().startswith(b"data_") or b"_pdbe_chem_comp_atom_depiction." not in datos:
                # PDBe no lo tiene (un 404, un ligando sin CCD) o no trae coordenadas 2D: se apunta y no se repite
                # en cada envío y en cada report
                escribir_atomico(ruta(source, codigo)[:-len(".cif")] + SIN_2D,
                                 "PDBe has no 2D coordinates for this code. Delete this file to ask again\n")
                raise ValueError("no 2D coordinates")
            escribir_atomico(ruta(source, codigo), datos)
            hechos.append(codigo)
        except (urllib.error.HTTPError, ValueError):
            fallos.append(codigo)
        except (urllib.error.URLError, socket.timeout, OSError):
            fallos += pendientes[n:]
            break
    return hechos, fallos


def _con_h(nombres, elementos, enlaces):
    """(los índices de los pesados, {nombre de cada H: nombre de su pesado})"""
    pesados = [i for i, e in enumerate(elementos) if e.upper() not in ("H", "D")]
    es_pesado = set(pesados)
    de_h = {}
    for a, b in enlaces:
        for h, p in ((a, b), (b, a)):
            if h not in es_pesado and p in es_pesado:
                de_h[nombres[h]] = nombres[p]
    return pesados, de_h


def del_ligando(nombres, elementos, enlaces, dep):
    """El dibujo 2D de un ligando del top con las coordenadas de PDBe: {"origen": "pdbe", "atomos": [[nombre del top,
    elemento, x, y]] (los pesados), "enlaces": [[i, j, orden]] (índices de "atomos"), "de_h": {H: su pesado}}, o None
    si no es esa molécula. nombres, elementos (símbolos) y enlaces (pares de índices) de todos sus átomos; dep: leer().
    Primero por nombre (el review deja los del CCD) y, si no cuadran (los de otro programa), emparejando sus enlaces
    con los de PDBe: el mismo elemento, unidos si y solo si lo están allí. A PDBe le pueden sobrar MAX_SOBRAN
    pesados como mucho (los de un grupo que sale al enlazarse): con más, el ligando es un trozo de otra molécula que
    tiene ese código, y no se dibuja con sus coordenadas"""
    if not dep:
        return None
    pesados, de_h = _con_h(nombres, elementos, enlaces)
    if not 0 <= len(dep["atomos"]) - len(pesados) <= MAX_SOBRAN:
        return None
    local = {i: k for k, i in enumerate(pesados)}
    mios = [(local[a], local[b]) for a, b in enlaces if a in local and b in local]
    el = {n: e.upper() for n, (e, _, _) in dep["atomos"].items()}
    unidos = {frozenset(b[:2]) for b in dep["enlaces"]}
    de = {k: nombres[i] for k, i in enumerate(pesados)}
    por_nombre = (len(set(de.values())) == len(de)
                  and all(de[k] in el and el[de[k]] == elementos[pesados[k]].upper() for k in de)
                  and all(frozenset((de[a], de[b])) in unidos for a, b in mios))
    if not por_nombre:
        import grafo_mol
        vec_p = [[] for _ in pesados]
        for a, b in mios:
            vec_p[a].append(b)
            vec_p[b].append(a)
        vec_c = {n: [] for n in el}
        for a, b, _ in dep["enlaces"]:
            vec_c[a].append(b)
            vec_c[b].append(a)
        de = next(iter(grafo_mol.isomorfismos([elementos[i].upper() for i in pesados], vec_p, el, vec_c, 1)), None)
        if not de:
            return None
    orden = {frozenset(b[:2]): b[2] for b in dep["enlaces"]}
    return {"origen": "pdbe",
            "atomos": [[nombres[i], dep["atomos"][de[k]][0], round(dep["atomos"][de[k]][1], 3),
                        round(dep["atomos"][de[k]][2], 3)] for k, i in enumerate(pesados)],
            "enlaces": [[a, b, orden.get(frozenset((de[a], de[b])), 1)] for a, b in mios], "de_h": de_h}


def proyeccion(nombres, elementos, enlaces, xyz):
    """El dibujo 2D de un ligando sin coordenadas de PDBe: sus pesados proyectados sobre su plano principal (los dos
    ejes en que más se extiende), con todos los enlaces sencillos (el top no dice su orden). Lo mismo que del_ligando,
    con "origen": "projection". xyz: las coordenadas de todos sus átomos. Solo en los jobs (numpy)"""
    import numpy as np
    pesados, de_h = _con_h(nombres, elementos, enlaces)
    local = {i: k for k, i in enumerate(pesados)}
    X = np.asarray(xyz, dtype=float)[pesados]
    X = X - X.mean(axis=0)
    ejes = np.linalg.svd(X, full_matrices=False)[2][:2] if len(pesados) > 1 else np.eye(3)[:2]
    P = X @ ejes.T
    return {"origen": "projection",
            "atomos": [[nombres[i], elementos[i], round(float(P[k, 0]), 3), round(float(P[k, 1]), 3)]
                       for k, i in enumerate(pesados)],
            "enlaces": [[local[a], local[b], 1] for a, b in enlaces if a in local and b in local], "de_h": de_h}


# ------------------------------------------------------------------------------------- dónde va cada cosa
def anclas(dibujo, filas):
    """{posición de la fila: [x, y]} del punto del ligando de cada interacción en su dibujo 2D: el centro de sus
    átomos del ligando (la clase de equivalentes: el centro de un anillo o de un carboxilato; en una fila de los
    lípidos, ancla_lig, la clase del par más frecuente) o, si la fila no los da
    (una hidrofóbica), el del par de átomos más frecuente. Un H cuenta como su átomo pesado. Sin átomos en el dibujo,
    la fila no tiene ancla (no se dibuja)"""
    xy = {a[0]: (a[2], a[3]) for a in dibujo["atomos"]}
    de_h = dibujo.get("de_h") or {}
    res = {}
    for k, x in enumerate(filas):
        nombres = x.get("ancla_lig") or x.get("atomos_lig") or [p["lig"] for p in (x.get("pares") or [])[:1]]
        puntos = [xy[de_h.get(n, n)] for n in nombres if de_h.get(n, n) in xy]
        if puntos:
            res[k] = [round(sum(p[0] for p in puntos) / len(puntos), 3),
                      round(sum(p[1] for p in puntos) / len(puntos), 3)]
    return res


def ancho_etiqueta(texto):
    return ANCHO_LETRA * len(texto) + 0.7


def disposicion(dibujo, etiquetas):
    """{etiqueta: [x, y]} del centro de la etiqueta de cada residuo alrededor del ligando: en la dirección de sus
    interacciones desde el centro del ligando, a MARGEN de su borde en esa dirección, y separadas entre sí lo que
    ocupan (más a los lados de arriba y abajo, donde se pisan a lo ancho). etiquetas: {etiqueta: [[x, y] de cada
    ancla suya]}. Si no caben alrededor, más lejos"""
    atomos = [(a[2], a[3]) for a in dibujo["atomos"]]
    if not atomos or not etiquetas:
        return {}
    cx, cy = sum(p[0] for p in atomos) / len(atomos), sum(p[1] for p in atomos) / len(atomos)
    nombres = sorted(etiquetas)
    angulo = {}
    for k, n in enumerate(nombres):
        ax = sum(p[0] for p in etiquetas[n]) / len(etiquetas[n]) - cx
        ay = sum(p[1] for p in etiquetas[n]) / len(etiquetas[n]) - cy
        # un ancla en el centro del ligando no tiene dirección: repartidas, por su orden
        angulo[n] = math.atan2(ay, ax) if math.hypot(ax, ay) > 1e-6 else 2.0 * math.pi * k / len(nombres)

    def radio(t, lejos):
        borde = max((p[0] - cx) * math.cos(t) + (p[1] - cy) * math.sin(t) for p in atomos)
        return max(borde, 0.0) + MARGEN * lejos

    lejos = 1.0
    for _ in range(8):
        orden = sorted(nombres, key=lambda n: (angulo[n], n))
        t = [angulo[n] for n in orden]
        ancho = [ancho_etiqueta(n) for n in orden]

        def falta(i, j, salto=0.0):
            """Lo que les falta a dos etiquetas seguidas para no pisarse, en radianes"""
            medio = 0.5 * (t[i] + t[j] + salto)
            pide = abs(math.sin(medio)) * (0.5 * (ancho[i] + ancho[j]) + 0.3) + abs(math.cos(medio)) * (ALTO + 0.25)
            r = 0.5 * (radio(t[i], lejos) + radio(t[j], lejos)) + 0.5 * ALTO
            return pide / max(r, 1e-6) - (t[j] + salto - t[i])
        cabe = True
        if len(orden) > 1:
            for _ in range(200):
                movido = False
                for i in range(len(orden)):
                    j = (i + 1) % len(orden)
                    f = falta(i, j, 2.0 * math.pi if j == 0 else 0.0)
                    if f > 1e-4:
                        t[i] -= 0.5 * f
                        t[j] += 0.5 * f
                        movido = True
                if not movido:
                    break
            cabe = not movido
        if cabe:
            break
        lejos *= 1.35
    res = {}
    for n, ang, w in zip(orden, t, ancho):
        r = radio(ang, lejos) + 0.5 * (abs(math.cos(ang)) * w + abs(math.sin(ang)) * ALTO)
        res[n] = [round(cx + r * math.cos(ang), 2), round(cy + r * math.sin(ang), 2)]
    return res


def punto_pct(ancla, pos, etiqueta):
    """[x, y] de dónde va el % de una línea: en el centro del tramo que se ve, del ancla al punto en que la línea
    entra en la caja de la etiqueta de su residuo (centrada en pos). A una fracción fija de la línea, una etiqueta
    al lado del ligando tapaba el número ('100 %' se leía '00 %')"""
    dx, dy = pos[0] - ancla[0], pos[1] - ancla[1]
    dentro = min(0.5 * ancho_etiqueta(etiqueta) / abs(dx) if abs(dx) > 1e-9 else 1.0,
                 0.5 * ALTO / abs(dy) if abs(dy) > 1e-9 else 1.0, 1.0)      # la fracción final, dentro de la caja
    t = 0.5 * (1.0 - dentro)
    return [round(ancla[0] + t * dx, 2), round(ancla[1] + t * dy, 2)]


def puntos_pct(vis, pos):
    """{posición de la fila: [x, y] de su %} de las filas que se dibujan (vis y pos, de del_umbral)"""
    return {k: punto_pct(ancla, pos[x["residuo"]], x["residuo"]) for k, x, ancla in vis}


def caja(dibujo, posiciones):
    """[x mínima, y mínima, x máxima, y máxima] del dibujo con sus etiquetas (posiciones: las de disposicion, de uno o
    de varios umbrales), con su margen"""
    xs = [a[2] for a in dibujo["atomos"]]
    ys = [a[3] for a in dibujo["atomos"]]
    x0, x1, y0, y1 = min(xs) - 1.0, max(xs) + 1.0, min(ys) - 1.0, max(ys) + 1.0
    for pos in posiciones:
        for n, (x, y) in pos.items():
            w = 0.5 * ancho_etiqueta(n) + 0.3
            x0, x1 = min(x0, x - w), max(x1, x + w)
            y0, y1 = min(y0, y - 0.5 * ALTO - 0.3), max(y1, y + 0.5 * ALTO + 0.3)
    return [round(x0, 2), round(y0, 2), round(x1, 2), round(y1, 2)]


def del_umbral(dibujo, filas, umbral, aparte=()):
    """(las filas que se dibujan con ese umbral: [(posición, fila, ancla)], {etiqueta: [x, y]}) del diagrama 2D: las
    interacciones principales (sin las de `aparte`) con ocupación >= umbral y con ancla en el dibujo, y dónde va la
    etiqueta de cada residuo"""
    donde = anclas(dibujo, filas)
    vis = [(k, x, donde[k]) for k, x in enumerate(filas)
           if k in donde and x["tipo"] not in aparte and x["ocupacion"] >= umbral]
    etiquetas = {}
    for _, x, ancla in vis:
        etiquetas.setdefault(x["residuo"], []).append(ancla)
    return vis, disposicion(dibujo, etiquetas)
