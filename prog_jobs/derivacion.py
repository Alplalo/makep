# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
makep system derive: un proyecto HIJO desde un proyecto PADRE ya equilibrado. Lo que usan
el portal (core_37/derivar.py: crear el hijo, exportar el frame, makep replicas, makep system verify) y el job del
build (montar_derivado.py). Python 3.7 y sin numpy.

Ahora solo un tipo de derivación: cambiar un ligando por otro (TIPO "ligand"), con la pose que da el usuario sobre un
frame del padre. El registro ([derive] de system.conf y "derivado" de system.json) vale para otros tipos.

Por secciones:
- las opciones de [derive] (OPCIONES: cada número del protocolo, con su valor por defecto)
- los restarts de Amber: leerlos (NetCDF o texto, coordenadas y caja) y escribirlos (NetCDF, con la caja y sus ángulos
  tal cual: no se reimagina nada)
- la caja periódica: la imagen más cercana en una caja cualquiera (también el octaedro) con una malla de celdas
- lo que choca con el ligando nuevo, las aguas lejos del soluto, los iones que neutralizan y la igualación de las
  aguas entre réplicas (plan)
- el bolsillo y su superposición (la pose de la réplica de docking, a las demás)
- las ranuras del hijo (qué residuo del padre va en cada sitio) y sus coordenadas
- el PDB y la entrada de tleap, la caja en el parm7
- la comprobación del hijo (makep system verify) y los textos (methods.txt, compare)
"""

import math
import os
import random
import re
import struct
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from utils import AGUAS, netcdf_numeros, _seccion_top, sha256_fichero, CARGA_AMBER, residuos_pdb  # noqa: E402
from utils import leer_json, leer_sistema  # noqa: E402
# los vectores de la celda de una caja: en utils (también min_check); aquí, como celda
from utils import vectores_celda as celda  # noqa: E402
from restricciones import PROTOCOLOS  # noqa: E402  (el registro de los protocolos de la equilibración)

SECCION = "derive"
FICHERO = "derive.json"      # lo que apunta makep system derive en 01_build (el build lo pasa a system.json)
TIPO = "ligand"
CARPETA_PADRE = os.path.join("00_source", "parent")
PASOS = PROTOCOLOS["derived"]["pasos"]  # los de la relajación (los nombres de siempre)
MIN_IN = "eq_min.in"            # la minimización localizada, antes de los pasos (sub_eq.sh)
TOLERANCIA_PDB = 0.002          # Å: el redondeo de un PDB (3 decimales) en una coordenada
MINIMO_LEJOS = 4.0              # Å: por debajo de esto un agua no es "lejos" de nada (no se baja más)
ENTRE_IONES = 6.0               # Å entre dos iones nuevos
ENLACE_PARTIDO = 3.0            # Å sobre su r0: un enlace así es una molécula partida por la caja
# (el corte de "toca el ligando" de la partida, 4,0 Å; el del sitio en la dinámica, 4,5 Å)
CONTACTO_PARTIDA = 4.0          # Å entre pesados: un residuo en contacto con el ligando en la partida del padre
TOLERANCIA_CONTACTO = 0.5       # Å de más con que ese contacto sigue en el frame (lo que se mueve en una dinámica)

# ------------------------------------------------------------------------------------------------ opciones
# (clave, defecto, ayuda). Los números son propuestas: cada uno se puede cambiar en [derive] de system.conf o con su
# opción de makep system derive (--clash-heavy ...). Las listas, un valor por paso de la relajación (PASOS)
OPCIONES = [
    ("clash_heavy", "2.2", "A between two heavy atoms (new ligand and water, ion or lipid) below which they clash"),
    ("clash_h", "1.4", "A below which a pair with a hydrogen clashes"),
    ("clash_metal", "1.7", "A between a cation (an ion of one atom: Mg, Zn, Ca...) and an O, N or S of the new ligand "
                           "below which they clash. Above it is a coordination (1.9 to 2.5 A), not a clash"),
    ("bulk_distance", "8.0", "A from any atom that is not water: the waters removed to give every replica the same "
                             "number, and those replaced by ions, are at least this far"),
    ("pocket_distance", "6.0", "A from the old ligand: the residues with a heavy atom this close are the pocket, "
                               "compared between the frame of the pose and each replica (pocket_rmsd_warning)"),
    ("pocket_rmsd_warning", "1.5", "A of pocket RMSD between two frames above which makep warns"),
    ("ligand_rmsd_warning", "2.0", "A of RMSD of the old ligand between the frame of the pose and another replica "
                                   "above which makep warns: with the pocket superposed (it sits elsewhere in its "
                                   "pocket) or superposed on itself (another shape, which the pose carried onto it "
                                   "does not follow)"),
    ("unbound_rmsd", "3.0", "A of RMSD of the old ligand from its pose in the start of the parent (with its pocket "
                            "superposed) above which it is not in its site: makep system derive stops unless "
                            "--allow-unbound"),
    ("unbound_contacts", "50", "% of the contacts of the old ligand in the start of the parent (the residues within "
                               "4 A of it) that it has to keep (within 4.5 A) to be in its site"),
    ("min_free_distance", "6.0", "A from the new ligand: the residues with an atom this close move in the localized "
                                 "minimization"),
    ("min_restraint", "10.0", "kcal/mol/A2 on every other atom in the localized minimization"),
    ("min_cycles", "2000", "cycles of the localized minimization"),
    ("relax_ps", "100 100 100 100", "ps of each step of the restrained relaxation (new velocities in the first)"),
    ("relax_dt_fs", "1 2 2 2", "time step (fs) of each step"),
    ("relax_backbone", "10 5 1 0.1", "kcal/mol/A2 on the protein backbone in each step"),
    ("relax_side", "5 2.5 0.5 0", "kcal/mol/A2 on the other heavy atoms of the protein and on the ligands"),
    ("relax_lipid", "2.5 1 0.1 0", "kcal/mol/A2 on the lipid head groups (membrane)"),
]
DEFECTOS = {k: v for k, v, _ in OPCIONES}
LISTAS = ("relax_ps", "relax_dt_fs", "relax_backbone", "relax_side", "relax_lipid")


def opciones(seccion=None):
    """Las opciones de [derive] (un dict de textos: las que no están, con su valor por defecto) ya como números:
    {clave: float | int | [float]}. ValueError con lo que no vale"""
    res = {}
    for clave, defecto, _ in OPCIONES:
        texto = str((seccion or {}).get(clave, defecto)).split("#")[0].strip()
        try:
            if clave in LISTAS:
                valor = [float(x) for x in texto.replace(",", " ").split()]
                if len(valor) != len(PASOS):
                    raise ValueError
            elif clave == "min_cycles":
                valor = int(texto)
            else:
                valor = float(texto)
        except ValueError:
            raise ValueError(f"[{SECCION}] {clave} = {texto}: "
                             + (f"{len(PASOS)} numbers are needed, one per relaxation step" if clave in LISTAS
                                else "a number is needed")) from None
        negativos = [v for v in (valor if clave in LISTAS else [valor]) if v < 0]
        if negativos or (clave in ("relax_ps", "relax_dt_fs", "min_cycles", "clash_heavy", "clash_h", "clash_metal",
                                   "pocket_distance", "min_free_distance", "unbound_rmsd")
                         and min(valor if clave in LISTAS else [valor]) <= 0):
            raise ValueError(f"[{SECCION}] {clave} = {texto}: it must be positive")
        res[clave] = valor
    if res["unbound_contacts"] > 100:
        raise ValueError(f"[{SECCION}] unbound_contacts = {res['unbound_contacts']:g}: a percentage, at most 100")
    if max(res["relax_dt_fs"]) > 2.0:
        raise ValueError(f"[{SECCION}] relax_dt_fs: at most 2 fs (makep does not use hydrogen mass repartitioning)")
    return res


def pasos_relajacion(op):
    """Los pasos de la relajación como los de restricciones.PASOS (lo que escribe protocolo.escribir_in_pasos):
    todos en NPT (el barostato del padre: semiisotrópico con membrana), sin diedros de los lípidos (vienen de una
    membrana ya equilibrada)"""
    return [{"nombre": nombre, "npt": True, "dt": op["relax_dt_fs"][k] / 1000.0, "ps": op["relax_ps"][k],
             "bb": op["relax_backbone"][k], "sc": op["relax_side"][k], "lip": op["relax_lipid"][k], "fc": 0.0}
            for k, nombre in enumerate(PASOS)]


# ------------------------------------------------------------------------------------------------ restarts
def leer_restart(ruta):
    """{"xyz": [(x, y, z)], "caja": [a, b, c, alfa, beta, gamma] o None, "ps": tiempo o None} de un restart de Amber
    (NetCDF, ntxo=2, o de texto), sin numpy. Las coordenadas, tal cual (dobles en NetCDF). ValueError si no se lee"""
    with open(ruta, "rb") as f:
        datos = f.read()
    if datos[:3] == b"CDF":
        plano = netcdf_numeros(ruta, datos, "coordinates", trayectoria=False)
        if plano is None:
            raise ValueError(f"{ruta} has no coordinates")
        lados, angulos, tiempo = (netcdf_numeros(ruta, datos, n, trayectoria=False)
                                  for n in ("cell_lengths", "cell_angles", "time"))
        return {"xyz": [tuple(plano[i:i + 3]) for i in range(0, len(plano), 3)],
                "caja": lados + angulos if lados and angulos else None,
                "ps": tiempo[0] if tiempo else None}
    try:
        lineas = datos.decode("ascii", "replace").splitlines()
        campos = lineas[1].split()
        natom = int(campos[0])
        ps = float(campos[1].replace("D", "E")) if len(campos) > 1 else None
        por_bloque = (3 * natom + 5) // 6
        numeros = []
        for linea in lineas[2:2 + por_bloque]:
            numeros += [float(linea[k:k + 12]) for k in range(0, len(linea.rstrip()), 12)]
        resto = [x for x in lineas[2 + por_bloque:] if x.strip()]
        # detrás de las coordenadas: la caja sola (una línea), o las velocidades y la caja. Solo velocidades: sin caja
        ultima = resto[-1].rstrip() if len(resto) in (1, por_bloque + 1) else None
        caja = [float(ultima[k:k + 12]) for k in range(0, len(ultima), 12)] if ultima else None
    except (IndexError, ValueError):
        raise ValueError(f"{ruta} cannot be read as an Amber restart") from None
    if len(numeros) != 3 * natom:
        raise ValueError(f"{ruta} cannot be read as an Amber restart")
    if caja is not None and len(caja) == 3:
        caja += [90.0, 90.0, 90.0]
    return {"xyz": [tuple(numeros[i:i + 3]) for i in range(0, len(numeros), 3)],
            "caja": caja if caja and len(caja) == 6 else None, "ps": ps}


def escribir_restart(ruta, xyz, caja, ps=0.0, titulo="makep system derive"):
    """Un restart de Amber en NetCDF (AMBERRESTART, como ntxo=2) con esas coordenadas (dobles, sin redondeo de texto
    ni límite de -1000 Å) y esa caja [a, b, c, alfa, beta, gamma], tal cual. Sin velocidades: la relajación del hijo
    las pone nuevas"""
    def relleno(b):
        return b + b"\0" * (-len(b) % 4)

    def texto(s):
        b = s.encode("ascii")
        return struct.pack(">i", len(b)) + relleno(b)

    def atributos(pares):
        if not pares:
            return struct.pack(">ii", 0, 0)
        res = struct.pack(">ii", 12, len(pares))
        for clave, valor in pares:
            b = valor.encode("ascii")
            res += texto(clave) + struct.pack(">ii", 2, len(b)) + relleno(b)
        return res

    natom = len(xyz)
    dims = [("spatial", 3), ("atom", natom), ("cell_spatial", 3), ("cell_angular", 3), ("label", 5)]
    plano = [v for p in xyz for v in p]
    variables = [  # (nombre, dims, atributos, tipo, datos)
        ("time", [], [("units", "picosecond")], 6, struct.pack(">d", float(ps or 0.0))),
        ("spatial", [0], [], 2, b"xyz"),
        ("coordinates", [1, 0], [("units", "angstrom")], 6, struct.pack(f">{len(plano)}d", *plano)),
        ("cell_spatial", [2], [], 2, b"abc"),
        ("cell_angular", [3, 4], [], 2, b"alphabeta gamma"),
        ("cell_lengths", [2], [("units", "angstrom")], 6, struct.pack(">3d", *caja[:3])),
        ("cell_angles", [3], [("units", "degree")], 6, struct.pack(">3d", *caja[3:6])),
    ]
    cabeza = b"CDF\x02" + struct.pack(">i", 0) + struct.pack(">ii", 10, len(dims))
    for nombre, n in dims:
        cabeza += texto(nombre) + struct.pack(">i", n)
    cabeza += atributos([("title", titulo), ("application", "AMBER"), ("program", "makep"),
                         ("programVersion", "1"), ("Conventions", "AMBERRESTART"), ("ConventionVersion", "1.0")])
    cabeza += struct.pack(">ii", 11, len(variables))
    partes = []
    for nombre, ids, atts, tipo, datos in variables:
        partes.append(texto(nombre) + struct.pack(f">i{len(ids)}i", len(ids), *ids) + atributos(atts)
                      + struct.pack(">ii", tipo, len(relleno(datos))))
    inicio = len(cabeza) + sum(len(p) + 8 for p in partes)
    cuerpo = b""
    for parte, (_, _, _, _, datos) in zip(partes, variables):
        cabeza += parte + struct.pack(">q", inicio + len(cuerpo))
        cuerpo += relleno(datos)
    with open(ruta, "wb") as f:
        f.write(cabeza + cuerpo)


# ------------------------------------------------------------------------------------------------ la caja periódica
def _cruz(u, v):
    return [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]


def inversa(m):
    """La inversa de la matriz de la celda (filas = vectores): fraccionarias = x · inversa"""
    a, b, c = m
    vol = sum(a[k] * _cruz(b, c)[k] for k in range(3))
    filas = [_cruz(b, c), _cruz(c, a), _cruz(a, b)]
    return [[filas[j][i] / vol for j in range(3)] for i in range(3)]


def anchuras(m):
    """La distancia entre cada par de caras opuestas de la celda (en el octaedro, 0,816 de su arista)"""
    a, b, c = m
    vol = abs(sum(a[k] * _cruz(b, c)[k] for k in range(3)))
    return [vol / math.sqrt(sum(x * x for x in n)) for n in (_cruz(b, c), _cruz(c, a), _cruz(a, b))]


class Malla:
    """Unos puntos en celdas de una caja periódica cualquiera, para buscar los que están a menos de un corte de otro
    punto por la imagen más cercana. Con el corte por debajo de la mitad de la anchura más pequeña de la caja, la
    imagen más cercana es la de las fraccionarias redondeadas (cada una es d · b_i, y |b_i| = 1 / anchura_i)"""

    def __init__(self, puntos, caja, corte):
        self.m = celda(caja)
        self.inv = inversa(self.m)
        ancho = anchuras(self.m)
        if corte >= min(ancho) / 2:
            raise ValueError(f"the box is too small ({min(ancho):.1f} A between faces) to look {corte:g} A around")
        self.corte = corte
        self.n = [max(1, int(w // corte)) for w in ancho]
        self.f = [self.fraccionarias(p) for p in puntos]
        self.celdas = {}
        for i, f in enumerate(self.f):
            self.celdas.setdefault(self._celda(f), []).append(i)

    def fraccionarias(self, p):
        inv = self.inv
        return tuple(p[0] * inv[0][k] + p[1] * inv[1][k] + p[2] * inv[2][k] for k in range(3))

    def _celda(self, f):
        return tuple(int(math.floor((f[k] - math.floor(f[k])) * self.n[k])) % self.n[k] for k in range(3))

    def cerca(self, p, corte=None):
        """[(índice, distancia)] de los puntos a menos de corte (como mucho el de la malla) de p"""
        corte = self.corte if corte is None else corte
        if corte > self.corte + 1e-9:
            raise ValueError("the grid was made for a shorter cutoff")
        f = self.fraccionarias(p)
        c = self._celda(f)
        m, n, c2 = self.m, self.n, corte * corte
        vecinas = {((c[0] + i) % n[0], (c[1] + j) % n[1], (c[2] + k) % n[2])
                   for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)}
        res = []
        for v in vecinas:
            for i in self.celdas.get(v, ()):
                g = self.f[i]
                d0, d1, d2 = g[0] - f[0], g[1] - f[1], g[2] - f[2]
                d0 -= round(d0)
                d1 -= round(d1)
                d2 -= round(d2)
                x = d0 * m[0][0] + d1 * m[1][0] + d2 * m[2][0]
                y = d0 * m[0][1] + d1 * m[1][1] + d2 * m[2][1]
                z = d0 * m[0][2] + d1 * m[1][2] + d2 * m[2][2]
                r2 = x * x + y * y + z * z
                if r2 < c2:
                    res.append((i, math.sqrt(r2)))
        return res


def imagen_cercana(p, centro, m, inv):
    """El punto p en la imagen periódica más cercana a centro (solo para enseñar o medir: lo que se escribe para
    simular no se mueve nunca)"""
    d = [p[k] - centro[k] for k in range(3)]
    f = [d[0] * inv[0][k] + d[1] * inv[1][k] + d[2] * inv[2][k] for k in range(3)]
    n = [round(x) for x in f]
    return tuple(p[k] - n[0] * m[0][k] - n[1] * m[1][k] - n[2] * m[2][k] for k in range(3))


# ------------------------------------------------------------------------------------------------ el padre
class Padre:
    """La topología del padre con lo que hace falta: residuos, átomos, enlaces, tipos y cargas, y qué es cada residuo
    (agua, lípido, ion de la disolución o soluto: la proteína, los ligandos y lo del cristal, los de numbering.txt)"""

    def __init__(self, ruta, n_soluto):
        import restricciones as R  # aquí: lee config.py
        self.ruta = ruta
        self.top = top = R.Top(ruta)
        self.tipos = _seccion_top(ruta, "AMBER_ATOM_TYPE", 4)
        self.cargas = [float(x) / CARGA_AMBER for x in _seccion_top(ruta, "CHARGE", 16)]
        self.n_soluto = n_soluto
        lipidos = R.lipidos_de(top)
        self.proteina = R.proteina_de(top)
        self.clase = []
        for r, nombre in enumerate(top.residuos):
            if nombre in AGUAS:
                self.clase.append("agua")
            elif nombre in lipidos:
                self.clase.append("lipido")
            elif r >= n_soluto and len(top.atomos(r)) == 1:
                self.clase.append("ion")
            else:
                self.clase.append("soluto")
        # los residuos unidos a otro por un enlace (el siguiente de la cadena u otro)
        self.entre = {}
        for a, b in top.enlaces:
            ra, rb = top.residuo_de[a], top.residuo_de[b]
            if ra != rb:
                self.entre.setdefault(min(ra, rb), set()).add(max(ra, rb))

    def carga(self, r):
        return sum(self.cargas[i] for i in self.top.atomos(r))

    def es_ion(self, r):
        """Un residuo de un solo átomo (de la disolución o del cristal)"""
        return len(self.top.atomos(r)) == 1 and self.clase[r] != "agua"

    def cationes(self):
        """Los residuos de un solo átomo con carga positiva (Na+, Mg2+, Zn2+...: los que coordina un O, N o S)"""
        if not hasattr(self, "_cationes"):
            self._cationes = {r for r in range(len(self.top.residuos)) if self.es_ion(r) and self.carga(r) > 0.5}
        return self._cationes

    def nombre(self, r, numeracion=None):
        clave = (numeracion or {}).get(r + 1)
        return f"{self.top.residuos[r]} {clave[0]}" if clave else f"{self.top.residuos[r]} {r + 1}"


# ------------------------------------------------------------------------------------------------ choques
def chocan(ligando, atomos, caja, d_pesado, d_h, d_metal=None):
    """Los grupos de atomos con algún átomo demasiado cerca de uno del ligando, por la imagen más cercana: un par de
    pesados a menos de d_pesado, o un par con algún H a menos de d_h. ligando: [(xyz, es_h[, es_dador])]. atomos:
    [(xyz, es_h, grupo[, es_cation])]. Con d_metal, un dador del ligando (O, N, S) y un catión (un ion de un átomo)
    chocan solo a menos de d_metal: a 2,0 Å es la coordinación de un Mg, no un choque. -> {grupo: (distancia, índice
    en ligando, índice en atomos)} del par más cercano de los que chocan. Distancia por par de átomos, no por residuo:
    un agua a distancia de puente de H del ligando no choca"""
    malla = Malla([a[0] for a in atomos], caja, max(d_pesado, d_h))
    res = {}
    for k, lig in enumerate(ligando):
        p, h = lig[0], lig[1]
        dador = len(lig) > 2 and lig[2]
        for i, d in malla.cerca(p):
            a = atomos[i]
            corte = d_h if h or a[1] else \
                d_metal if d_metal is not None and dador and len(a) > 3 and a[3] else d_pesado
            if d < corte:
                grupo = atomos[i][2]
                if grupo not in res or d < res[grupo][0]:
                    res[grupo] = (d, k, i)
    return res


def choques_replica(padre, xyz, caja, ligando, res_viejo, op):
    """Lo que choca con el ligando nuevo en un frame del padre (sin el ligando viejo): (aguas {residuo}, errores
    [texto] de los iones y lípidos, contactos [(distancia, residuo, átomo)] con el resto del soluto, que no se
    quita: lo relaja la minimización localizada)"""
    top = padre.top
    cationes = padre.cationes()
    atomos = [(xyz[i], top.z[i] == 1, top.residuo_de[i], top.residuo_de[i] in cationes) for i in range(len(xyz))
              if top.z[i] > 0 and top.residuo_de[i] != res_viejo]
    indices = [i for i in range(len(xyz)) if top.z[i] > 0 and top.residuo_de[i] != res_viejo]
    hallados = chocan(ligando, atomos, caja, op["clash_heavy"], op["clash_h"], op.get("clash_metal"))
    aguas, malos, contactos = set(), [], []
    for r, (d, _, k) in sorted(hallados.items()):
        if padre.clase[r] == "agua":
            aguas.add(r)
        elif padre.clase[r] in ("ion", "lipido") or padre.es_ion(r):
            malos.append((r, d, indices[k]))
        else:
            contactos.append((d, r, indices[k]))
    return aguas, malos, sorted(contactos)


# ------------------------------------------------------------------------------------------------ aguas lejanas e iones
def aguas_lejanas(oxigenos, no_agua, caja, n, distancia, excluidas=(), separadas=0, semilla=0):
    """n aguas lejos de todo lo que no es agua (el bulk): {residuo: xyz de su O} -> ([residuos], distancia usada).
    Lejos = ningún átomo de no_agua ([xyz]: proteína, ligandos, lípidos, iones) a menos de distancia por la imagen más
    cercana. Si no hay bastantes, con 1 Å menos cada vez hasta MINIMO_LEJOS (ValueError si ni así). El orden en que
    se prueban es fijo (una permutación con esa semilla): el mismo frame da siempre las mismas. separadas: las n
    primeras, además, a ENTRE_IONES o más entre sí (las que se cambian por iones)"""
    if n <= 0:
        return [], distancia
    malla = Malla(no_agua, caja, distancia)
    orden = sorted(r for r in oxigenos if r not in excluidas)
    random.Random(semilla).shuffle(orden)
    m, inv = malla.m, malla.inv
    d = distancia
    while True:
        elegidas = []
        for r in orden:
            if malla.cerca(oxigenos[r], d):
                continue
            if len(elegidas) < separadas:
                otras = [imagen_cercana(oxigenos[e], oxigenos[r], m, inv) for e in elegidas]
                if any(math.sqrt(sum((a - b) ** 2 for a, b in zip(o, oxigenos[r]))) < ENTRE_IONES for o in otras):
                    continue
            elegidas.append(r)
            if len(elegidas) == n:
                return elegidas, d
        if d - 1.0 < MINIMO_LEJOS:
            raise ValueError(f"there are not {n} waters at {MINIMO_LEJOS:g} A or more from the solute (only "
                             f"{len(elegidas)}): the box has too little water")
        d -= 1.0


def plan_iones(dq, cationes, aniones):
    """(cationes, aniones) que hay que añadir (> 0) o quitar (< 0) cuando la carga del soluto cambia en dq (entero),
    sin tocar la caja y dejando la sal donde estaba: los pares de la sal (el menor de los dos) no cambian, y los iones
    de más que neutralizan pasan a ser los de la carga nueva. La carga del soluto de antes es la que neutralizan los
    que hay (aniones - cationes, monovalentes)"""
    pares = min(cationes, aniones)
    q = (aniones - cationes) + dq
    return pares + max(0, -q) - cationes, pares + max(0, q) - aniones


def iones_lejanos(candidatos, mallas, n, distancia):
    """n iones de la disolución (candidatos: {residuo: [xyz en cada réplica]}) lejos del soluto en todas las réplicas
    (mallas: la del soluto de cada una), los mismos en todas (la topología es una). Como aguas_lejanas, bajando la
    distancia si hace falta. -> ([residuos], distancia)"""
    if n <= 0:
        return [], distancia
    orden = sorted(candidatos)
    random.Random(0).shuffle(orden)
    d = distancia
    while True:
        elegidos = [r for r in orden if not any(malla.cerca(p, d) for malla, p in zip(mallas, candidatos[r]))]
        if len(elegidos) >= n:
            return elegidos[:n], d
        if d - 1.0 < MINIMO_LEJOS:
            raise ValueError(f"there are not {n} ions at {MINIMO_LEJOS:g} A or more from the solute in every replica "
                             "to remove")
        d -= 1.0


def igualar(choques):
    """{réplica: aguas que chocan} -> {réplica: cuántas aguas lejanas quitar además}, para que todas pierdan las
    mismas (las de la que más pierde) y compartan una topología"""
    maximo = max((len(v) for v in choques.values()), default=0)
    return {rep: maximo - len(v) for rep, v in choques.items()}


def nota_choque_llevada(error, info_rep, docking):
    """Lo que añadir a un error de planear de una réplica que no es la de la pose (docking): allí la pose es la del
    frame de docking llevada superponiendo el bolsillo, y si el bolsillo es otro el choque es del traslado, no de la
    pose (el GCP de 4DST: en r2, con el bolsillo a 1,95 Å del de r1, un O del GCP quedaba a 1,45 Å de su Mg, que en el
    restart de r2 está a 1,95 Å). info_rep: {réplica: {"rmsd_bolsillo", "rmsd_ligando_viejo"}}. "" si no toca"""
    rep = error.split(":", 1)[0]
    v = info_rep.get(rep)
    if not v or not docking or rep == docking or "the new ligand clashes with" not in error:
        return ""
    if v.get("por") == "ligando":
        como = (f"carried there onto the old ligand of {rep} (its RMSD superposed on itself "
                f"{v.get('rmsd_ajuste') or 0.0:.2f} A, the pocket {v['rmsd_bolsillo']:.2f} A from the one of "
                f"{docking}): the pose made for the pocket of {docking} does not fit in the one of {rep}")
    else:
        como = (f"carried there by superposing the pocket (RMSD {v['rmsd_bolsillo']:.2f} A, and the old ligand of "
                f"{rep} {v['rmsd_ligando_viejo']:.2f} A from the carried one): the pocket of {rep} is not the same")
    return (f". In {rep} the pose is the one made on the frame of {docking}, {como}. Derive without {rep} "
            f"(--replicas), or with a pose made on the frame of {rep} (--docking-replica {rep}) for the replicas "
            "where it fits")


def planear(padre, marcos, ligandos, res_viejo, carga_nueva, cation, anion, op):
    """El plan de la derivación de todas las réplicas. marcos: {réplica: {"xyz", "caja"}} del padre. ligandos:
    {réplica: [(xyz, es_h[, es_dador])]} del ligando nuevo en cada una (es_dador: O, N o S, para clash_metal).
    -> {"replicas": {réplica: {"chocan": [aguas], "lejanas":
    [aguas quitadas del bulk para igualar], "iones": [(nombre, agua que se cambia)], "contactos": [...]}},
    "iones_quitados": [residuos], "carga": (antes, después), "distancia_bulk": la usada, "avisos": [...]}.
    ValueError con los iones o lípidos que chocan (una pose mala: no se quitan)"""
    top = padre.top
    avisos, chocan_rep, contactos = [], {}, {}
    for rep, marco in marcos.items():
        aguas, malos, cont = choques_replica(padre, marco["xyz"], marco["caja"], ligandos[rep], res_viejo, op)
        if malos:
            raise ValueError(f"{rep}: the new ligand clashes with "
                             + ", ".join(f"{padre.nombre(r)} ({top.nombres[i]} at {d:.2f} A)" for r, d, i in malos[:6])
                             + (f" and {len(malos) - 6} more" if len(malos) > 6 else "")
                             + ". An ion or a lipid on top of the ligand usually means a wrong pose. makep does not "
                             "remove them (a lipid less would leave a hole in the membrane): check the pose")
        chocan_rep[rep], contactos[rep] = aguas, cont
    q_antes = padre.carga(res_viejo)
    dq = int(round(carga_nueva - q_antes))
    n_cat = sum(1 for r, c in enumerate(padre.clase) if c == "ion" and top.residuos[r] == cation)
    n_an = sum(1 for r, c in enumerate(padre.clase) if c == "ion" and top.residuos[r] == anion)
    d_cat, d_an = plan_iones(dq, n_cat, n_an)
    nuevos = [cation] * max(0, d_cat) + [anion] * max(0, d_an)
    de_mas = igualar(chocan_rep)
    res = {"replicas": {}, "carga": (round(q_antes, 4), round(carga_nueva, 4)), "avisos": avisos,
           "iones_antes": {cation: n_cat, anion: n_an}}
    usadas = []
    mallas = {}
    for rep, marco in marcos.items():
        xyz = marco["xyz"]
        no_agua = [xyz[i] for i in range(len(xyz)) if top.z[i] > 1 and padre.clase[top.residuo_de[i]] != "agua"
                   and top.residuo_de[i] != res_viejo] + [x[0] for x in ligandos[rep] if not x[1]]
        oxigenos = {r: xyz[next(i for i in top.atomos(r) if top.z[i] == 8)]
                    for r, c in enumerate(padre.clase) if c == "agua" and r >= padre.n_soluto}
        n = de_mas[rep] + len(nuevos)
        elegidas, d = aguas_lejanas(oxigenos, no_agua, marco["caja"], n, op["bulk_distance"],
                                    excluidas=chocan_rep[rep], separadas=len(nuevos))
        usadas.append(d)
        res["replicas"][rep] = {"chocan": sorted(chocan_rep[rep]), "lejanas": elegidas[len(nuevos):],
                                "iones": list(zip(nuevos, elegidas[:len(nuevos)])),
                                "contactos": [(round(d, 2), r, i) for d, r, i in contactos[rep][:10]]}
        if d_cat < 0 or d_an < 0:  # el soluto de cada réplica, para los iones que se quitan
            soluto = [xyz[i] for i in range(len(xyz)) if top.z[i] > 1
                      and padre.clase[top.residuo_de[i]] in ("soluto", "lipido") and top.residuo_de[i] != res_viejo]
            mallas[rep] = Malla(soluto + [x[0] for x in ligandos[rep] if not x[1]], marco["caja"],
                                op["bulk_distance"])
    quitados = []
    for nombre, cuantos in ((cation, -d_cat), (anion, -d_an)):
        if cuantos <= 0:
            continue
        candidatos = {r: [marcos[rep]["xyz"][top.primeros[r]] for rep in marcos]
                      for r, c in enumerate(padre.clase) if c == "ion" and top.residuos[r] == nombre}
        elegidos, d = iones_lejanos(candidatos, [mallas[rep] for rep in marcos], cuantos, op["bulk_distance"])
        usadas.append(d)
        quitados += elegidos
    res["iones_quitados"] = sorted(quitados)
    res["distancia_bulk"] = min(usadas) if usadas else op["bulk_distance"]
    if res["distancia_bulk"] < op["bulk_distance"]:
        avisos.append(f"there were not enough waters or ions at {op['bulk_distance']:g} A from the solute: the ones "
                      f"taken are at {res['distancia_bulk']:g} A or more (a small box)")
    return res


# ------------------------------------------------------------------------------------------------ bolsillo
def centro(puntos):
    puntos = list(puntos)
    return tuple(sum(p[k] for p in puntos) / len(puntos) for k in range(3))


def junto_al_bolsillo(xyz, atomos, bolsillo_atomos, caja):
    """Las coordenadas de esos átomos (los de un ligando) movidos todos el mismo vector de la red: el que lleva su
    centro a la imagen periódica más cercana al centro de los átomos de su bolsillo. Sin reimaginar (iwrap=0), un
    ligando que sale del sitio y vuelve por otra cara de la caja queda en otra imagen que su bolsillo: así se mide y se
    enseña junto a él. Lo que se escribe para simular no se mueve (es la misma posición, por la periodicidad).
    -> ({átomo: xyz}, el vector)"""
    if not caja or not atomos or not bolsillo_atomos:
        return {i: tuple(xyz[i]) for i in atomos}, (0.0, 0.0, 0.0)
    m = celda(caja)
    c = centro(xyz[i] for i in atomos)
    q = imagen_cercana(c, centro(xyz[i] for i in bolsillo_atomos), m, inversa(m))
    d = tuple(q[k] - c[k] for k in range(3))
    return {i: tuple(xyz[i][k] + d[k] for k in range(3)) for i in atomos}, d


def es_dador(nombre):
    """¿Un átomo de un ligando (por su nombre: tleap no escribe bien la columna del elemento) es un O, N o S, de los
    que coordinan un catión?"""
    return nombre.lstrip("0123456789")[:1].upper() in ("O", "N", "S")


def _cerca_por_residuo(padre, xyz, caja, ligando, corte):
    """{residuo de proteína: distancia mínima de sus pesados a los átomos de ligando ({átomo: xyz})} de los que están a
    menos de corte, por la imagen más cercana (sin caja, sin imágenes)"""
    top = padre.top
    prot = [i for i in range(len(xyz)) if top.z[i] > 1 and top.residuo_de[i] in padre.proteina]
    res = {}
    if caja:
        malla = Malla([xyz[i] for i in prot], caja, corte)
        for p in ligando.values():
            for k, d in malla.cerca(p):
                r = top.residuo_de[prot[k]]
                res[r] = min(d, res.get(r, d))
        return res
    for i in prot:
        d = min(math.sqrt(sum((a - b) ** 2 for a, b in zip(xyz[i], p))) for p in ligando.values())
        if d < corte:
            r = top.residuo_de[i]
            res[r] = min(d, res.get(r, d))
    return res


def union_ligando(padre, partida, frame, res, op):
    """¿Sigue el ligando viejo (residuo res, desde 0) en su sitio de la partida del padre en un frame? partida y frame:
    {"xyz", "caja"} (la partida: la estructura de partida de esa réplica del padre, el cristal o el modelo con sus H).
    El bolsillo de la partida (los residuos de proteína a pocket_distance de los pesados del ligando) se superpone del
    frame a la partida, y se miden el RMSD de los pesados del ligando (en la imagen de su bolsillo) y cuántos de los
    residuos en contacto con él en la partida (a menos de CONTACTO_PARTIDA Å) siguen a menos de CONTACTO_PARTIDA +
    TOLERANCIA_CONTACTO. -> {"rmsd", "contactos": [siguen, de], "porcentaje", "en_sitio"}, en_sitio si el RMSD no pasa
    de unbound_rmsd y conserva al menos unbound_contacts % de los contactos. None sin bolsillo en la partida"""
    top = padre.top
    lig = [i for i in top.atomos(res) if top.z[i] > 1]
    del_bolsillo = _cerca_por_residuo(padre, partida["xyz"], partida["caja"], {i: partida["xyz"][i] for i in lig},
                                      max(op["pocket_distance"], CONTACTO_PARTIDA + TOLERANCIA_CONTACTO))
    bolsillo_p = sorted(r for r, d in del_bolsillo.items() if d < op["pocket_distance"])
    atomos_b = atomos_bolsillo(padre, bolsillo_p)
    if len(atomos_b) < 3 or not lig:
        return None
    lig_p, _ = junto_al_bolsillo(partida["xyz"], lig, atomos_b, partida["caja"])
    lig_f, _ = junto_al_bolsillo(frame["xyz"], lig, atomos_b, frame["caja"])
    o = superponer([frame["xyz"][i] for i in atomos_b], [partida["xyz"][i] for i in atomos_b])
    rmsd = math.sqrt(sum(sum((a - b) ** 2 for a, b in zip(aplicar(o, lig_f[i]), lig_p[i])) for i in lig) / len(lig))
    contactos = [r for r, d in del_bolsillo.items() if d < CONTACTO_PARTIDA]
    en_frame = _cerca_por_residuo(padre, frame["xyz"], frame["caja"], lig_f, CONTACTO_PARTIDA + TOLERANCIA_CONTACTO)
    siguen = sum(1 for r in contactos if r in en_frame)
    porcentaje = 100.0 * siguen / len(contactos) if contactos else 100.0
    return {"rmsd": round(rmsd, 2), "contactos": [siguen, len(contactos)], "porcentaje": round(porcentaje, 1),
            "en_sitio": rmsd <= op["unbound_rmsd"] and porcentaje >= op["unbound_contacts"]}


def texto_union(u):
    """'RMSD 1.20 A from its pose in the start, 8 of its 9 contacts'"""
    return (f"RMSD {u['rmsd']:.2f} A from its pose in the start of the parent, {u['contactos'][0]} of the "
            f"{u['contactos'][1]} residues it touched there")


def avisos_pose(rep, rmsd_bolsillo, rmsd_viejo, op, viejo, fichero, n_residuos, n_atomos, rmsd_ajuste=None):
    """Los avisos de la pose llevada a una réplica: su bolsillo lejos del del frame de la pose (pocket_rmsd_warning),
    el ligando viejo de esa réplica en otro sitio de su bolsillo que en el frame de la pose (ligand_rmsd_warning, con
    el bolsillo superpuesto: la pose va sobre él, pero se hizo para el bolsillo del otro frame) o con otra forma
    (rmsd_ajuste, el de superponerlo sobre sí mismo: la pose, rígida, no la sigue)"""
    avisos = []
    if rmsd_viejo > op["ligand_rmsd_warning"]:
        avisos.append(f"{rep}: {viejo} is {rmsd_viejo:.2f} A (RMSD, pocket superposed) from where it is in the frame "
                      f"of the pose (more than {op['ligand_rmsd_warning']:g}): the pose is carried onto it, but it "
                      f"was made for the pocket of the other frame. Look at {fichero} before running it, or derive "
                      "that replica from its own frame with its own pose")
    if rmsd_ajuste is not None and rmsd_ajuste > op["ligand_rmsd_warning"]:
        avisos.append(f"{rep}: {viejo} has another shape than in the frame of the pose ({rmsd_ajuste:.2f} A of RMSD "
                      f"superposed on itself, more than {op['ligand_rmsd_warning']:g}): the pose carried onto it does "
                      f"not follow it. Look at {fichero} before running it")
    if rmsd_bolsillo > op["pocket_rmsd_warning"]:
        avisos.append(f"{rep}: the pocket ({n_residuos} residues, {n_atomos} heavy atoms) is {rmsd_bolsillo:.2f} A "
                      f"(RMSD) from the one of the frame of the pose (more than {op['pocket_rmsd_warning']:g}): the "
                      f"pose carried there may not fit. Look at {fichero} before running it")
    return avisos


def bolsillo(padre, xyz, caja, res_ligando, distancia):
    """Los residuos de proteína (desde 0, en orden) con algún átomo pesado a menos de distancia de un pesado del
    ligando, por la imagen más cercana"""
    top = padre.top
    indices = [i for i in range(len(xyz)) if top.z[i] > 1 and top.residuo_de[i] in padre.proteina]
    malla = Malla([xyz[i] for i in indices], caja, distancia)
    cerca = set()
    for i in top.atomos(res_ligando):
        if top.z[i] > 1:
            cerca |= {top.residuo_de[indices[k]] for k, _ in malla.cerca(xyz[i])}
    return sorted(cerca)


def atomos_bolsillo(padre, residuos):
    """Los átomos pesados (desde 0) de esos residuos"""
    return [i for r in residuos for i in padre.top.atomos(r) if padre.top.z[i] > 1]


def superponer(moviles, fijos):
    """{"R", "t", "rmsd"} que lleva moviles sobre fijos (fuente.superponer: Horn, sin numpy)"""
    import fuente  # aquí: un módulo grande
    r, t, rmsd = fuente.superponer(moviles, fijos)
    return {"R": r, "t": list(t), "rmsd": rmsd}


def aplicar(o, p):
    r, t = o["R"], o["t"]
    return tuple(r[i][0] * p[0] + r[i][1] * p[1] + r[i][2] * p[2] + t[i] for i in range(3))


def invertir(o):
    """La transformación inversa: x = R^T (x' - t)"""
    r = o["R"]
    rt = [[r[j][i] for j in range(3)] for i in range(3)]
    return {"R": rt, "t": [-sum(rt[i][j] * o["t"][j] for j in range(3)) for i in range(3)], "rmsd": o.get("rmsd")}


def colineales(puntos, tol=0.2):
    """¿Están los puntos (casi) en una recta? Una superposición sobre ellos no fija el giro alrededor de ella (un
    ligando lineal: SCN, una azida): el más alejado de la recta de los dos más separados, a menos de tol Å"""
    if len(puntos) < 3:
        return True
    p, q = max(((a, b) for i, a in enumerate(puntos) for b in puntos[i + 1:]),
               key=lambda x: sum((u - v) ** 2 for u, v in zip(*x)))
    eje = [v - u for u, v in zip(p, q)]
    largo = math.sqrt(sum(e * e for e in eje))
    if largo == 0:
        return True
    for x in puntos:
        w = [a - b for a, b in zip(x, p)]
        cruz = (w[1] * eje[2] - w[2] * eje[1], w[2] * eje[0] - w[0] * eje[2], w[0] * eje[1] - w[1] * eje[0])
        if math.sqrt(sum(c * c for c in cruz)) / largo > tol:
            return False
    return True


def llevar_a_replica(pose, viejo_origen, viejo_destino, bolsillo_origen, bolsillo_destino):
    """La pose ([xyz], en el frame de docking) en otra réplica: superponiendo el ligando viejo del frame de docking
    (viejo_origen, sus pesados en la imagen de su bolsillo) sobre el mismo de esa réplica (viejo_destino), así el nuevo
    queda donde está el viejo en ella, también respecto a un metal que lo coordina (por el bolsillo, el GCP de
    4DST quedaba en r2 con un O a 1,45 Å de su Mg). Con menos de 3 pesados o en línea (colineales: el giro alrededor
    de ella quedaba al azar, sin aviso), por el bolsillo. El bolsillo (sus
    pesados en los dos frames) da los avisos: su RMSD, y el del ligando viejo con el bolsillo superpuesto (dónde está
    en su bolsillo). -> {"xyz", "por": "ligando" | "bolsillo", "rmsd_bolsillo", "rmsd_ligando_viejo", "rmsd_ajuste"}"""
    o_b = superponer(bolsillo_origen, bolsillo_destino)
    rmsd_viejo = math.sqrt(sum(sum((a - b) ** 2 for a, b in zip(aplicar(o_b, p), q))
                               for p, q in zip(viejo_origen, viejo_destino)) / max(1, len(viejo_origen)))
    o_l = superponer(viejo_origen, viejo_destino) if not colineales(viejo_origen) else None
    o = o_l or o_b
    return {"xyz": [aplicar(o, p) for p in pose], "por": "ligando" if o_l else "bolsillo",
            "rmsd_bolsillo": o_b["rmsd"], "rmsd_ligando_viejo": rmsd_viejo,
            "rmsd_ajuste": o_l["rmsd"] if o_l else None}


# ------------------------------------------------------------------------------------------------ ranuras
def ranuras(padre, res_viejo, plan, replicas=None):
    """Qué va en cada residuo del hijo, en cada réplica: {réplica: [("p", residuo del padre) | ("lig",) | ("ion",
    nombre, agua del padre cuyo sitio toma)]}. El mismo orden y los mismos nombres en todas (una topología): el del
    padre, con el ligando nuevo en el sitio del viejo, sin las aguas quitadas ni los iones quitados, y los iones
    nuevos delante de la primera agua del disolvente (la primera que no es del soluto): tleap escribe el disolvente
    al final, y un ion puesto detrás de las aguas lo sube ahí (así quedan también los que añade addIonsRand). Las
    aguas son intercambiables: la primera réplica fija qué huecos de agua quedan, y otra que perdió otras aguas pone
    en los huecos de las que le faltan las que le sobran, en orden"""
    top = padre.top
    replicas = list(replicas or plan["replicas"])
    quitados = set(plan.get("iones_quitados") or ())

    def fuera(rep):
        d = plan["replicas"][rep]
        return set(d["chocan"]) | set(d["lejanas"]) | {r for _, r in d["iones"]}

    base = fuera(replicas[0])
    res = {}
    for rep in replicas:
        mias = fuera(rep)
        sobran, faltan = sorted(base - mias), sorted(mias - base)
        if len(sobran) != len(faltan):
            raise ValueError(f"{rep} does not lose as many waters as {replicas[0]}: the replicas cannot share a "
                             "topology")
        cambio = dict(zip(faltan, sobran))
        lista, puestos = [], False
        nuevos = [("ion", nombre, r) for nombre, r in plan["replicas"][rep]["iones"]]
        for r in range(len(top.residuos)):
            if not puestos and r >= padre.n_soluto and padre.clase[r] == "agua":
                lista += nuevos  # delante del disolvente
                puestos = True
            if r == res_viejo:
                lista.append(("lig",))
            elif r in quitados or r in base:
                continue
            else:
                lista.append(("p", cambio.get(r, r)))
        res[rep] = lista if puestos else lista + nuevos
    return res


def atomo_ion(padre, nombre):
    """El nombre del átomo de un ion de ese nombre de residuo (el de uno que ya haya, o el del residuo)"""
    top = padre.top
    for r, n in enumerate(top.residuos):
        if n == nombre and len(top.atomos(r)) == 1:
            return top.nombres[top.primeros[r]]
    return nombre


def ensamblar(padre, xyz, lista, ligando, nombre_ligando):
    """Los residuos del hijo en una réplica: [(nombre, [(átomo, xyz, átomo del padre o None)])]. ligando: [(átomo,
    xyz)] en el orden de su plantilla. El ion nuevo va donde estaba el O del agua que sustituye"""
    top = padre.top
    res = []
    for ranura in lista:
        if ranura[0] == "lig":
            res.append((nombre_ligando, [(n, p, None) for n, p in ligando]))
        elif ranura[0] == "ion":
            o = next(i for i in top.atomos(ranura[2]) if top.z[i] == 8)
            res.append((ranura[1], [(atomo_ion(padre, ranura[1]), xyz[o], None)]))
        else:
            r = ranura[1]
            res.append((top.residuos[r], [(top.nombres[i], xyz[i], i) for i in top.atomos(r)]))
    return res


def enlaces_hijo(padre, lista):
    """Los enlaces entre residuos del hijo, por los del padre: {(residuo, átomo, residuo, átomo)} con los residuos del
    hijo desde 1 (como los numera tleap), y los residuos (desde 0) que no están unidos al siguiente (TER detrás)"""
    top = padre.top
    de_padre = {ranura[1]: k for k, ranura in enumerate(lista) if ranura[0] == "p"}
    enlaces = set()
    unidos_al_siguiente = set()
    for a, b in top.enlaces:
        ra, rb = top.residuo_de[a], top.residuo_de[b]
        if ra == rb or ra not in de_padre or rb not in de_padre:
            continue
        (ka, a), (kb, b) = sorted(((de_padre[ra], a), (de_padre[rb], b)))
        enlaces.add((ka + 1, top.nombres[a], kb + 1, top.nombres[b]))
        if kb == ka + 1:
            unidos_al_siguiente.add(ka)
    return enlaces, {k for k in range(len(lista)) if k not in unidos_al_siguiente}


# ------------------------------------------------------------------------------------------------ PDB y tleap
def _linea(registro, serial, nombre, resn, cadena, resi, p):
    campo = nombre if len(nombre) >= 4 else f" {nombre:<3}"
    return (f"{registro:<6}{serial % 100000:>5} {campo[:4]} {resn:<4}{cadena[:1] or ' ':1}{resi % 10000:>4}    "
            f"{p[0]:8.3f}{p[1]:8.3f}{p[2]:8.3f}{1.0:6.2f}{0.0:6.2f}\n")


def escribir_pdb_leap(ruta, residuos, cortes, caja):
    """El PDB del sistema entero del hijo para tleap (todos los átomos con los nombres de la topología: no añade
    ninguno), con TER tras cada residuo que no está unido al siguiente (cortes). Las coordenadas de cada residuo, en
    su imagen dentro de la celda si no caben en las columnas del PDB (aguas que han difundido lejos sin iwrap): tleap
    solo las usa para leerlo, y las coordenadas de partida del hijo se escriben aparte, tal cual"""
    m = celda(caja)
    inv = inversa(m)
    centro = tuple(sum(m[i][k] for i in range(3)) / 2 for k in range(3))
    with open(ruta, "w") as f:
        f.write("REMARK   derived system (makep system derive): only read by tleap, see the restarts for the "
                "coordinates\n")
        serial = 0
        for k, (resn, atomos) in enumerate(residuos):
            if any(not -999.0 < v < 9999.0 for _, p, _ in atomos for v in p):
                q = imagen_cercana(atomos[0][1], centro, m, inv)
                d = [q[i] - atomos[0][1][i] for i in range(3)]
                atomos = [(n, tuple(p[i] + d[i] for i in range(3)), x) for n, p, x in atomos]
            for nombre, p, _ in atomos:
                serial += 1
                f.write(_linea("ATOM", serial, nombre, resn, "", k + 1, p))
            if k in cortes:
                f.write("TER\n")
        f.write("END\n")


def leer_residuo_pdb(ruta, numero):
    """[(átomo, xyz, es H)] del residuo número `numero` (por orden, desde 1) de un PDB escrito por tleap"""
    with open(ruta) as f:
        grupos = residuos_pdb(f)
    res = []
    for linea in (grupos[numero - 1][1] if 1 <= numero <= len(grupos) else []):
        nombre, elemento = linea[12:16].strip(), linea[76:78].strip().upper()
        # (sin la columna del elemento: un H por su nombre, con cifras delante o no)
        es_h = elemento == "H" if elemento else nombre.lstrip("0123456789")[:1] == "H"
        res.append((nombre, (float(linea[30:38]), float(linea[38:46]), float(linea[46:54])), es_h))
    return res


def texto_leap(cabecera, pdb, enlaces, sets, cristal, caja, nombre, quitar=()):
    """leap.in del hijo: la cabecera del build (los leaprc, los parámetros y las plantillas, las líneas de leap_in
    hasta cargar el PDB), el PDB del sistema entero sin solvatar (como el build con la membrana de packmol), los
    enlaces entre residuos que tleap no pone solo, el tipo y la carga de los átomos de los sitios de MCPB.py (sets:
    [(residuo, átomo, tipo, carga)]) y la caja. quitar: los enlaces que tleap puso y el padre no tiene"""
    # Rehacerlo pisa la topología del hijo, a la que makep pone después la caja del padre (poner_caja_top): tleap solo
    # sabe una rectangular. No es "it can be rerun" como decía
    lineas = ["# leap.in written by makep system build for a derived project. tleap -f leap.in in this folder overwrites",
              "# the topology, and makep then sets the box of the parent in it (tleap only writes a rectangular one)"]
    lineas += cabecera
    lineas.append(f"mol = loadpdb {pdb}")
    lineas += [f"bond mol.{a}.{x} mol.{b}.{y}" for a, x, b, y in sorted(enlaces)]
    lineas += [f"deletebond mol.{a}.{x} mol.{b}.{y}" for a, x, b, y in sorted(quitar)]
    for n, atomo, tipo, q in sets:
        lineas += [f"set mol.{n}.{atomo} type {tipo}", f"set mol.{n}.{atomo} charge {q:.6f}"]
    lineas += [f"set mol.{n} restype undefined" for n in cristal]
    lineas.append(f"set mol box {{{caja[0]:.7f} {caja[1]:.7f} {caja[2]:.7f}}}")
    lineas += [f"saveamberparm mol {nombre}.parm7 {nombre}_tleap.rst7", "quit"]
    return "\n".join(lineas) + "\n"


def poner_caja_top(parm7, ifbox, caja):
    """La caja del frame del padre en el parm7 que escribió tleap (que solo sabe poner una caja rectangular con set
    box): IFBOX (1 rectangular, 2 octaedro truncado, 3 otra) y BOX_DIMENSIONS (beta y los tres lados). Por texto"""
    with open(parm7) as f:
        lineas = f.read().split("\n")
    k = 0
    hecho = set()
    while k < len(lineas):
        if lineas[k].startswith("%FLAG POINTERS"):
            fila = k + 2 + 27 // 10
            col = (27 % 10) * 8
            lineas[fila] = lineas[fila][:col] + f"{ifbox:8d}" + lineas[fila][col + 8:]
            hecho.add("p")
        elif lineas[k].startswith("%FLAG BOX_DIMENSIONS"):
            lineas[k + 2] = "".join(f"{v:16.8E}" for v in (caja[4], caja[0], caja[1], caja[2]))
            hecho.add("b")
        k += 1
    if hecho != {"p", "b"}:
        raise ValueError(f"{parm7} has no box (POINTERS or BOX_DIMENSIONS is missing)")
    with open(parm7, "w") as f:
        f.write("\n".join(lineas))


def ifbox_top(parm7):
    punteros = _seccion_top(parm7, "POINTERS", 8)
    return int(punteros[27]) if len(punteros) > 27 else None


def comparar_topologia(padre, hijo, lista, nombre_ligando):
    """La topología que montó tleap (hijo: un Padre de su parm7) frente a la del padre con esas ranuras: -> (errores
    de nombres de residuo y de átomo, enlaces entre residuos que faltan, enlaces que sobran). Los enlaces, como
    (residuo, átomo, residuo, átomo) con los residuos desde 1"""
    top, th = padre.top, hijo.top
    errores = []
    if len(th.residuos) != len(lista):
        return [f"the topology has {len(th.residuos)} residues, {len(lista)} expected"], set(), set()
    for k, ranura in enumerate(lista):
        if ranura[0] == "p":
            r = ranura[1]
            if th.residuos[k] != top.residuos[r] or [th.nombres[i] for i in th.atomos(k)] != \
                    [top.nombres[i] for i in top.atomos(r)]:
                errores.append(f"residue {k + 1} ({th.residuos[k]}) does not have the atoms of {top.residuos[r]} "
                               f"{r + 1} of the parent in the same order")
        elif th.residuos[k] != (nombre_ligando if ranura[0] == "lig" else ranura[1]):
            errores.append(f"residue {k + 1} is {th.residuos[k]}, not "
                           f"{nombre_ligando if ranura[0] == 'lig' else ranura[1]}")
        if len(errores) > 10:
            break
    esperados, _ = enlaces_hijo(padre, lista)
    hay = set()
    for a, b in th.enlaces:
        ra, rb = th.residuo_de[a], th.residuo_de[b]
        if ra != rb:
            (ka, a), (kb, b) = sorted(((ra, a), (rb, b)))
            hay.add((ka + 1, th.nombres[a], kb + 1, th.nombres[b]))
    return errores, esperados - hay, hay - esperados


# ------------------------------------------------------------------------------------------------ comprobación
def entorno_cambiado(padre, xyz_padre, hijo, xyz_hijo, lista, tolerancia=TOLERANCIA_PDB, maximo=8):
    """Los átomos del entorno (todo menos el ligando cambiado y los iones nuevos) que no son en el hijo lo que eran
    en el frame del padre: sus coordenadas (cada una, a menos de tolerancia), su nombre, su tipo y su carga. hijo: un
    Padre de la topología del hijo. -> ([textos], cuántos átomos se miraron)"""
    top, th = padre.top, hijo.top
    malos, mirados = [], 0
    if len(lista) != len(th.residuos):
        return [f"the topology has {len(th.residuos)} residues and the derivation {len(lista)}"], 0
    for k, ranura in enumerate(lista):
        if ranura[0] != "p":
            continue
        r = ranura[1]
        suyos, mios = list(top.atomos(r)), list(th.atomos(k))
        if len(suyos) != len(mios):
            malos.append(f"{th.residuos[k]} {k + 1}: {len(mios)} atoms, {len(suyos)} in the parent "
                         f"({top.residuos[r]} {r + 1})")
            continue
        for i, j in zip(suyos, mios):
            mirados += 1
            que = []
            if top.nombres[i] != th.nombres[j]:
                que.append(f"name {th.nombres[j]} (parent {top.nombres[i]})")
            if padre.tipos[i] != hijo.tipos[j]:
                que.append(f"type {hijo.tipos[j]} (parent {padre.tipos[i]})")
            if abs(padre.cargas[i] - hijo.cargas[j]) > 1e-5:
                que.append(f"charge {hijo.cargas[j]:+.5f} (parent {padre.cargas[i]:+.5f})")
            d = max(abs(a - b) for a, b in zip(xyz_padre[i], xyz_hijo[j]))
            if d > tolerancia:
                que.append(f"moved {d:.3f} A")
            if que:
                malos.append(f"{th.residuos[k]} {k + 1}@{th.nombres[j]}: " + ", ".join(que))
    return (malos[:maximo] + ([f"... and {len(malos) - maximo} more atoms"] if len(malos) > maximo else [])), mirados


def atomos_esperados(padre, res_viejo, plan, n_ligando):
    """Los átomos del hijo: los del padre, sin el ligando viejo, las aguas quitadas (las mismas en cada réplica) y los
    iones quitados, con el ligando nuevo y un átomo por ion nuevo"""
    top = padre.top
    d = next(iter(plan["replicas"].values()))
    aguas = len(d["chocan"]) + len(d["lejanas"]) + len(d["iones"])
    por_agua = next((len(top.atomos(r)) for r, c in enumerate(padre.clase) if c == "agua"), 0)
    return (len(top.nombres) - len(top.atomos(res_viejo)) - aguas * por_agua - len(plan.get("iones_quitados") or ())
            + n_ligando + len(d["iones"]))


def moleculas_partidas(parm7, xyz, maximo=4):
    """Los enlaces mucho más largos que su r0 (ENLACE_PARTIDO): una molécula partida por la caja (el padre se
    reimaginó, o las coordenadas no son de esta topología). [(átomo i, átomo j, distancia)] desde 0"""
    res = []
    for flag in ("BONDS_INC_HYDROGEN", "BONDS_WITHOUT_HYDROGEN"):
        b = [int(x) for x in _seccion_top(parm7, flag, 8)]
        eq = [float(x) for x in _seccion_top(parm7, "BOND_EQUIL_VALUE", 16)]
        for k in range(0, len(b) - 2, 3):
            i, j, t = b[k] // 3, b[k + 1] // 3, b[k + 2] - 1
            d = math.sqrt(sum((x - y) ** 2 for x, y in zip(xyz[i], xyz[j])))
            if d - (eq[t] if t < len(eq) else 0.0) > ENLACE_PARTIDO:
                res.append((i, j, d))
                if len(res) >= maximo:
                    return res
    return res


def leer_derivado(bdir):
    """Lo que pidió el último makep system derive del proyecto (derive.json) o, sin él, el "derivado" de system.json
    (lo que montó el build), o None si el proyecto no es derivado. derive.json primero: es lo último que se escribió.
    Un derive --overwrite (otra pose, otro ligando, otros frames) tras un build deja el system.json de antes: makep
    system build anunciaba el derive de antes y el review marcaba el ligando viejo, que leía en otro orden. Lo que
    montó el build (con lo que añade: residuo_hijo, las partidas de cada réplica), aparte: derivado_montado"""
    datos = leer_json(os.path.join(bdir, FICHERO), tipo=dict)
    if datos:
        return datos
    return derivado_montado(bdir)


def derivado_montado(bdir):
    """Lo que montó el build de un proyecto derivado (el "derivado" de su system.json: lo de derive.json más
    residuo_hijo y la partida de cada réplica), o None sin build. Lo que usan makep replicas, partidas y
    build_de_otro_derive"""
    d = (leer_sistema(bdir) or {}).get("derivado")
    return d if isinstance(d, dict) and d else None


def build_de_otro_derive(bdir):
    """Lo que cambió desde el build de un proyecto derivado (el "derivado" de system.json) en derive.json: un derive
    --overwrite con otra pose, otro ligando u otros frames, sin build después. makep replicas partía de las
    coordenadas del build de antes (build_terminado no lo ve: el parm7 es el mismo). -> ["the pose", ...] o []"""
    nuevo = leer_json(os.path.join(bdir, FICHERO), tipo=dict)
    hecho = derivado_montado(bdir)
    if not isinstance(nuevo, dict) or not isinstance(hecho, dict):
        return []

    def restarts(d):
        return {rep: (v or {}).get("sha256") for rep, v in (d.get("replicas") or {}).items() if isinstance(v, dict)}

    cambios = []
    if (nuevo.get("pose") or {}).get("sha256_pose") != (hecho.get("pose") or {}).get("sha256_pose"):
        cambios.append("the pose")
    if nuevo.get("ligando") != hecho.get("ligando"):
        cambios.append("the ligand")
    if restarts(nuevo) != restarts(hecho):
        cambios.append("the frames of the parent")
    return cambios


def es_derivado(bdir):
    """¿El proyecto de esa carpeta de build es derivado? (derive.json lo escribe makep system derive)"""
    return os.path.isfile(os.path.join(bdir, FICHERO))


def partidas(bdir):
    """{réplica: ruta de sus coordenadas de partida} de un build derivado hecho (system.json), o {}"""
    d = derivado_montado(bdir) or {}
    return {rep: os.path.join(bdir, v["partida"]) for rep, v in (d.get("replicas") or {}).items() if v.get("partida")}


def verificar(bdir, sistema):
    """makep system verify de un proyecto derivado (bdir: su 01_build; sistema: su system.json). Con la topología y
    los restarts del padre que se copiaron a 00_source/parent/ y lo que hay ahora en el hijo, no con lo que el build
    dio por bueno: el entorno sin cambios, la caja, los átomos y la carga, las moléculas enteras y una topología para
    todas las réplicas. -> (ok, notas, errores)"""
    ok, notas, errores = [], [], []
    d = sistema.get("derivado") or {}
    raiz = os.path.dirname(os.path.abspath(bdir))
    top_padre = os.path.join(raiz, d.get("padre", {}).get("top", ""))
    parm7 = os.path.join(bdir, sistema.get("top") or "")
    if not os.path.isfile(top_padre):
        return ok, notas, [f"the topology of the parent ({os.path.relpath(top_padre)}) is not there: the derived "
                           "system cannot be checked against it"]
    if sha256_fichero(top_padre) != d["padre"].get("sha256_top"):
        errores.append(f"{os.path.relpath(top_padre)} is not the topology of the parent it was derived from (its "
                       "sha256 is another)")
    padre = Padre(top_padre, d["padre"]["residuos_soluto"])
    hijo = Padre(parm7, sistema.get("residuos_soluto") or 0)
    plan = d.get("plan") or {}
    res_viejo = d["ligando"]["residuo_top"] - 1
    try:
        listas = ranuras(padre, res_viejo, plan)
    except (ValueError, KeyError) as e:
        return ok, notas, errores + [f"the record of the derivation cannot be followed: {e}"]
    n_lig = len(hijo.top.atomos(next(k for k, x in enumerate(next(iter(listas.values()))) if x[0] == "lig")))
    esperados = atomos_esperados(padre, res_viejo, plan, n_lig)
    hay = len(hijo.top.nombres)
    (ok if hay == esperados else errores).append(
        f"{hay} atoms" + (" (the parent without the old ligand and the waters and ions removed, with the new ligand "
                          "and the new ions)" if hay == esperados else f", {esperados} expected from the parent"))
    q = sum(hijo.cargas)
    (ok if abs(q) <= 0.01 else errores).append(f"neutral (total charge {q:+.3f})" if abs(q) <= 0.01
                                               else f"total charge {q:+.3f}: the system is not neutral")
    lig = next(k for k, x in enumerate(next(iter(listas.values()))) if x[0] == "lig")
    q_lig = hijo.carga(lig)
    if abs(q_lig - plan.get("carga", [0, q_lig])[1]) > 0.01:
        errores.append(f"the new ligand has charge {q_lig:+.3f} in the topology, {plan['carga'][1]:+.3f} when it was "
                       "derived")
    ifbox, ifbox_padre = ifbox_top(parm7), ifbox_top(top_padre)
    if ifbox != ifbox_padre:
        errores.append(f"the topology has IFBOX {ifbox} and the parent {ifbox_padre}: another kind of box")
    tops = set()
    for rep, lista in listas.items():
        info = (d.get("replicas") or {}).get(rep) or {}
        rst_padre = os.path.join(raiz, info.get("restart", ""))
        partida = os.path.join(bdir, info.get("partida", ""))
        if not os.path.isfile(rst_padre) or not os.path.isfile(partida):
            errores.append(f"{rep}: " + (f"{os.path.relpath(partida)} (its starting coordinates)"
                                         if os.path.isfile(rst_padre) else f"{os.path.relpath(rst_padre)} (the frame "
                                         "of the parent)") + " is not there")
            continue
        if sha256_fichero(rst_padre) != info.get("sha256"):
            errores.append(f"{rep}: {os.path.relpath(rst_padre)} is not the frame of the parent it was derived from "
                           "(its sha256 is another)")
        try:
            antes, ahora = leer_restart(rst_padre), leer_restart(partida)
        except ValueError as e:
            errores.append(f"{rep}: {e}")
            continue
        if len(ahora["xyz"]) != hay:
            errores.append(f"{rep}: {os.path.basename(partida)} has {len(ahora['xyz'])} atoms and the topology {hay}: "
                           "the replicas do not share the topology")
            continue
        malos, mirados = entorno_cambiado(padre, antes["xyz"], hijo, ahora["xyz"], lista)
        if malos:
            errores.append(f"{rep}: the environment is not the one of the parent frame: " + ". ".join(malos))
        else:
            ok.append(f"{rep}: the {mirados} atoms of the environment with the coordinates, name, type and charge "
                      "they have in the parent frame")
        if not antes["caja"] or not ahora["caja"] or max(abs(a - b) for a, b in zip(antes["caja"], ahora["caja"])) \
                > 1e-6:
            errores.append(f"{rep}: the box is not the one of the parent frame ({ahora['caja']} and {antes['caja']})")
        else:
            ok.append(f"{rep}: the box of the parent frame (" + " ".join(f"{x:.3f}" for x in ahora["caja"][:3])
                      + " A, angles " + " ".join(f"{x:.2f}" for x in ahora["caja"][3:]) + ")")
        partidos = moleculas_partidas(parm7, ahora["xyz"])
        if partidos:
            th = hijo.top
            errores.append(f"{rep}: bonds across the box (a molecule is split): " + ", ".join(
                f"{th.residuos[th.residuo_de[i]]} {th.residuo_de[i] + 1}@{th.nombres[i]} - "
                f"{th.residuos[th.residuo_de[j]]} {th.residuo_de[j] + 1}@{th.nombres[j]} at {x:.1f} A"
                for i, j, x in partidos))
        else:
            ok.append(f"{rep}: no molecule is split across the box (every bond near its length)")
        # la topología de la réplica que ya se haya creado: la del build
        for sub in ("eq", "prod"):
            copia = os.path.join(raiz, rep, sub, os.path.basename(parm7))
            if os.path.isfile(copia):
                tops.add((rep, sha256_fichero(copia)))
    otras = sorted({rep for rep, h in tops if h != sha256_fichero(parm7)})
    if otras:
        errores.append(f"the replicas {', '.join(otras)} run with another topology than the one of the build")
    elif len(listas) > 0:
        ok.append(f"the {len(listas)} replica{'s' if len(listas) > 1 else ''} ({', '.join(listas)}) share"
                  f"{'' if len(listas) > 1 else 's'} one topology")
    return ok, notas, errores


# ------------------------------------------------------------------------------------------------ textos
def texto_cambios(d):
    """Lo que cambia del padre, en una frase (system.conf, makep system, compare)"""
    lig = d.get("ligando") or {}
    return f"ligand {lig.get('viejo')} {lig.get('clave')} replaced by {lig.get('nuevo')}"


def _carga(q):
    return f"{q:+.0f}" if round(q) else "0"


def lineas_metodos(d):
    """El párrafo de methods.txt de un sistema derivado (lo que se hizo, con los números usados)"""
    plan, op, lig, reps = d.get("plan") or {}, d.get("opciones") or {}, d.get("ligando") or {}, d.get("replicas") or {}
    if not plan:
        return []
    primera = next(iter(plan["replicas"].values()))
    quitadas = len(primera["chocan"]) + len(primera["lejanas"])
    chocan = [len(v["chocan"]) for v in plan["replicas"].values()]
    nuevos, quitados = primera["iones"], plan.get("iones_quitados") or []
    tiempos = ", ".join(f"{rep} at {v['ns']:.1f} ns" if v.get("ns") is not None else rep for rep, v in reps.items())
    union = d.get("union") or {}
    texto = (f"The system was not built from the crystal structure: it was derived from the equilibrated simulations "
             f"of another makep project ({os.path.basename(d['padre']['ruta'])}), replacing the ligand "
             f"{lig.get('viejo')} {lig.get('clave')} by {lig.get('nuevo')}. Each replica starts from the end of a "
             f"production block of the same replica of that project ({tiempos}): the coordinates and the periodic "
             "box were taken from its restart file without reimaging, and the velocities were not kept. "
             f"The pose of {lig.get('nuevo')} was given on the frame of {d['pose']['replica']} and carried to the "
             + (f"other replicas by superposing the heavy atoms of the old ligand in each one (RMSD up to "
                f"{max((v.get('rmsd_ajuste') or 0.0) for v in reps.values()):.2f} A, the pocket within "
                f"{op.get('pocket_distance'):g} A up to "
                if any(v.get("por") == "ligando" for v in reps.values()) else
                f"other replicas by superposing the heavy atoms of the residues within "
                f"{op.get('pocket_distance'):g} A of the old ligand (pocket RMSD up to ")
             + f"{max((v.get('rmsd_bolsillo') or 0.0) for v in reps.values()):.2f} A). "
             f"The waters with an atom closer than {op.get('clash_heavy'):g} A (heavy atoms) or "
             f"{op.get('clash_h'):g} A (pairs with a hydrogen) to the new ligand were removed "
             f"({', '.join(str(n) for n in chocan)} in each replica)")
    fuera = {rep: u for rep, u in union.items() if u and not u.get("en_sitio")}
    if union and not fuera:
        texto = texto.replace(" without reimaging, and the velocities were not kept. ", (
            " without reimaging, and the velocities were not kept. In each of those frames the old ligand was still in "
            "its site (heavy-atom RMSD from its pose in the starting structure of that project, with its pocket "
            f"superposed, up to {max(u['rmsd'] for u in union.values() if u):.1f} A, and at least "
            f"{min(u['porcentaje'] for u in union.values() if u):.0f} % of its contacts kept). "), 1)
    elif fuera:
        texto = texto.replace(" without reimaging, and the velocities were not kept. ", (
            " without reimaging, and the velocities were not kept. The old ligand had left its site in the frame of "
            + ", ".join(f"{rep} (RMSD {u['rmsd']:.1f} A from its starting pose, {u['porcentaje']:.0f} % of its "
                        "contacts)" for rep, u in fuera.items())
            + ": the derivation was done anyway, so those replicas do not start from a bound complex. "), 1)
    if quitadas > min(chocan):
        texto += (f", and waters at {plan.get('distancia_bulk'):g} A or more from any other molecule were also "
                  f"removed so that every replica lost {quitadas} and they share one topology")
    texto += ". "
    q0, q1 = plan.get("carga", (0, 0))
    if nuevos or quitados:
        texto += (f"The charge of the ligand changes from {_carga(q0)} to {_carga(q1)}: the system was neutralised "
                  "without changing the box, "
                  + " and ".join(x for x in (
                      f"replacing {len(nuevos)} bulk water{'s' if len(nuevos) > 1 else ''} by "
                      f"{', '.join(sorted({n for n, _ in nuevos}))}" if nuevos else "",
                      f"removing {len(quitados)} counter-ion{'s' if len(quitados) > 1 else ''} far from the solute"
                      if quitados else "") if x) + ". ")
    texto += ("All the other atoms keep the coordinates, atom types and charges they had in the parent simulation. "
              f"Before the production, each replica was minimized for at most {op.get('min_cycles')} cycles with "
              "everything "
              f"farther than {op.get('min_free_distance'):g} A from the new ligand restrained "
              f"({op.get('min_restraint'):g} kcal/mol/A2), and relaxed for "
              f"{sum(op.get('relax_ps') or []):g} ps with new velocities and positional restraints released in "
              f"{len(op.get('relax_ps') or [])} steps, with the pressure coupling of the parent. There is no further "
              "unrestrained equilibration: the part of the production to discard is the one that the equilibration "
              "detection of the analysis gives.")
    return [texto]


def nota_compare(grupos):
    """compare entre proyectos: si uno es derivado de otro de los que se comparan, la frase que lo dice (sus réplicas
    parten de los frames del padre y comparten la historia de su entorno: no son independientes de las de él).
    grupos: {nombre: raíz del proyecto}. -> [frases]"""
    frases = []
    reales = {os.path.realpath(r): n for n, r in grupos.items() if r}
    for nombre, raiz in grupos.items():
        d = leer_derivado(os.path.join(raiz, "01_build")) if raiz else None
        if not d:
            continue
        padre = reales.get(os.path.realpath(d.get("padre", {}).get("ruta", "")))
        if padre and padre != nombre:
            reps = ", ".join(f"{rep} from {rep} at {v['ns']:.1f} ns" if v.get("ns") is not None else rep
                             for rep, v in (d.get("replicas") or {}).items())
            frases.append(f"{nombre} was derived from {padre} ({texto_cambios(d)}): its replicas start from frames of "
                          f"the production of {padre} ({reps}) and share the history of their environment "
                          "(protein, membrane and solvent) with them. The replicas of the two projects are not "
                          "independent samples of the environment, and each pair rN / rN is a paired comparison")
    return frases


RE_BLOQUE = re.compile(r"_md(\d+)$")
