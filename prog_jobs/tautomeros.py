# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later
"""
Tautómero de cada His (HID/HIE) y giros de los anillos de His y de las amidas de Asn/Gln por los puentes de H con todo
lo de alrededor: la proteína, los ligandos, las aguas del cristal y los iones (makep system review; Python 3.7, sin
numpy: lo usa también el portal para validar system.conf).

En rayos X no se distingue un C de un N (el anillo de la His) ni un O de un N (la amida de Asn/Gln): el que deposita la
estructura elige, y se equivoca a menudo. pdb2pqr gira anillos y amidas y elige el tautómero con su red de puentes de H,
pero solo con la proteína (sin ligandos ni aguas), y makep solo leía sus nombres: montaba con las coordenadas del
cristal, así que el H podía acabar donde pdb2pqr no lo puso. Medido en 10 PDB de review.sh (115 His neutras sin
metal): 15 con una opción mejor que la de pdb2pqr (4DST A:27 HID dejaba su NE2 libre a 2,7 Å del OE1 de la Gln25),
2 que solo están bien con un giro, y 31 que nada decide.

Puntuación como la de Reduce, simplificada a puentes de H entre átomos pesados con la dirección del H o del par libre
(los H del entorno no se conocen): +1 un H del residuo hacia un aceptor, +1 un par libre hacia un dador, -1 un H hacia
un átomo que solo es dador (dos H de frente), -1 un par libre hacia uno que solo es aceptor, y -1 un H a menos de
2 Å de un carbono. Un puente a más de 3,1 Å cuenta la mitad. Las aguas y los N/O de los ligandos pueden ser las dos
cosas (no se sabe dónde tienen sus H). Se elige la mejor opción; en un empate, sin girar, el tautómero de pdb2pqr y
si no HIE; si no hay nada alrededor, HIE (el de una His neutra en disolución, ~4:1: pdb2pqr deja casi todas HID).
Solo se gira si mejora claramente (>= 2, o >= 1 si la orientación del cristal tiene un choque)
"""
import math

from sistema_utils import GIROS, GIROS_CARBOXILO, METALES, ALCALINOS, FOSFATADOS

DIST_PUENTE = 3.5       # Å: N/O ... N/O de un puente de H (hasta 3,1 entero, de 3,1 a 3,5 medio)
DIST_ENTERO = 3.1
CONO = 60.0             # grados: el otro átomo, como mucho a esto de la dirección del H o del par libre (la bisectriz
                        # del anillo en una His, el eje C-O o C-N en una amida: sus dos H o pares a ~60° de él)
CHOQUE_H = 2.0          # Å: un H a menos de esto de un carbono de otro residuo
MEJORA_GIRO = 2.0       # lo que tiene que ganar un giro (o 1 si la orientación del cristal choca)
# El O que lleva el H de un ASH/GLH (Amber: OD2/OE2): el otro si sus puentes de H ganan al menos esto (un puente). El H
# de un carboxilo no está en el eje C-O (C-O-H ~110°): se mira un cono ancho alrededor de él
MEJORA_CARBOXILO = 1.0
CONO_CARBOXILO = 110.0
# Un O de un carboxilato (Asp/Glu cargado) a menos de esto de un átomo que solo acepta (sin H): uno de los dos tiene
# un H, y el pKa no lo ve (la Glu57 de 7BW1, OE1 a 2,87 Å del carbonilo O1 de la finasterida). Se avisa
DIST_SIN_H = 3.0
CARBOXILATOS = {"ASP": ("OD1", "OD2"), "GLU": ("OE1", "OE2")}
CON_H_CARBOXILO = {"ASH": "ASP", "GLH": "GLU"}

# Átomos de la proteína que pueden dar (D) o aceptar (A) un puente de H, por nombre
_DA = {"OG": "DA", "OG1": "DA", "OH": "DA", "SG": "DA", "ND1": "DA", "NE2": "DA"}
_SOLO_D = {"N", "NZ", "NE", "NH1", "NH2", "NE1", "ND2", "H"}
_SOLO_A = {"O", "OXT", "OD1", "OD2", "OE1", "OE2", "SD", "OT1", "OT2"}
# los cationes: los metales y los alcalinos de sistema_utils (una copia aquí no tenía MN3, 3CO ni 3NI: un Mn3+ no
# contaba como catión al puntuar giros y tautómeros)
METALES_CATION = METALES | ALCALINOS
ANIONES = {"CL", "BR", "IOD", "I", "F"}

_VECINOS_ANILLO = {"ND1": ("CG", "CE1"), "NE2": ("CD2", "CE1")}
_FOSFATADOS = FOSFATADOS


def _dist(a, b):
    return math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2)


def _sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _uni(a):
    n = math.sqrt(a[0] ** 2 + a[1] ** 2 + a[2] ** 2) or 1.0
    return (a[0] / n, a[1] / n, a[2] / n)


def _angulo(u, v):
    u, v = _uni(u), _uni(v)
    return math.degrees(math.acos(max(-1.0, min(1.0, u[0] * v[0] + u[1] * v[1] + u[2] * v[2]))))


def _pos(a):
    return (a["x"], a["y"], a["z"])


def _elemento(a):
    return (a.get("elemento") or a["nombre"].lstrip("0123456789")[:1]).upper()


def papel_ligando(elemento, n_h, n_vecinos, plano):
    """El papel de un N u O de un ligando por los H con que se monta: n_h los H que lleva, n_vecinos todos sus vecinos
    (con los H), plano si es un N conjugado (aromático, con un doble enlace, o unido a un átomo sp2: una amida, una
    anilina). Un O con H da y acepta, sin H solo acepta. Un N con H da (y acepta si es una amina neutra con su par
    libre), sin H acepta si tiene un par libre (dos vecinos, o una amina terciaria) y, si no (el N de una amida
    sustituida, el N9 de una adenina, un amonio cuaternario), ni da ni acepta (None)"""
    if elemento == "O":
        return "DA" if n_h else "A"
    if elemento != "N":
        return None
    if n_h:
        return "D" if n_vecinos >= 4 or (n_vecinos == 3 and plano) else "DA"
    if n_vecinos <= 2:
        return "A"
    return "A" if n_vecinos == 3 and not plano else None


def papel(r, a, papeles=None):
    """Lo que puede hacer en un puente de H un átomo del entorno: 'D', 'A', 'DA', '+' (catión), '-' (anión) o None.
    papeles: {(clave, nombre): papel} de los N y O de los ligandos, por los H con que se montan (papel_ligando: None,
    ni da ni acepta). Los que no están ahí, 'DA' (no se sabe dónde tienen sus H)"""
    el = _elemento(a)
    if r["tipo"] == "ion":
        n = r["resn"].upper()
        return "+" if n in METALES_CATION or n.endswith("+") else "-" if n in ANIONES or n.endswith("-") else None
    if el not in ("N", "O", "S"):
        return None
    if r["tipo"] == "ligando" and papeles and (r["clave"], a["nombre"]) in papeles:
        return papeles[(r["clave"], a["nombre"])]
    if r["tipo"] in ("agua", "ligando"):
        return "DA" if el in ("N", "O") else None
    if r["tipo"] != "proteina":
        return None
    nombre = a["nombre"]
    if nombre == "N" and r["resn"] == "PRO":
        return None
    # los O de un fosfato (SEP, TPO, PTR: también el del éster) y de un carbamato (KCX) solo aceptan: antes el fosfato
    # "daba" a la His87 de 1ATP
    if el == "O" and (r["resn"] in _FOSFATADOS or (r["resn"] == "KCX" and nombre in ("OQ1", "OQ2"))):
        return "A"
    if nombre == "NE2" and r["resn"] == "GLN":  # la amida de la Gln da (el NE2 de la His da o acepta)
        return "D"
    if nombre in _DA:
        return _DA[nombre]
    if nombre in _SOLO_D:
        return "D"
    if nombre in _SOLO_A:
        return "A"
    return "DA" if el in ("N", "O") else None


class Entorno:
    """Los átomos de alrededor en una rejilla de celdas: polares con su papel y los carbonos (choques de un H)"""

    def __init__(self, lista, tipos=("proteina", "ligando", "agua", "ion"), papeles=None):
        self.celda = 4.0
        self.polares, self.carbonos = {}, {}
        self.con_oxt = set()  # los residuos que traen su OXT: su O es del mismo carboxilato (carboxilatos_sin_h)
        for r in lista:
            if r["tipo"] not in tipos:
                continue
            if r["tipo"] == "proteina" and any(a["nombre"] == "OXT" for a in r["atomos"]):
                self.con_oxt.add(r["clave"])
            for a in r["atomos"]:
                if a.get("elemento") == "H" or a["nombre"].startswith("H") and r["tipo"] == "proteina":
                    continue
                p = papel(r, a, papeles)
                destino = self.polares if p else self.carbonos if _elemento(a) == "C" else None
                if destino is None:
                    continue
                k = self._celda(_pos(a))
                destino.setdefault(k, []).append((_pos(a), p, r["clave"], r["resn"], a["nombre"]))

    def actualizar(self, r, estado, giro):
        """La cadena lateral de r ya decidida (estado: HID/HIE/HIP o el aminoácido, giro): sus N y O, con lo que hacen
        ahora (el N con H da, el que no lo tiene acepta) y donde quedan, para decidir los vecinos con ella"""
        base = "HIS" if estado in ("HID", "HIE", "HIP", "HIS") else CON_H_CARBOXILO.get(estado, estado)
        nombres = {x for par in GIROS.get(base, GIROS_CARBOXILO.get(base, ())) for x in par}
        at = {a["nombre"]: _pos(a) for a in r["atomos"] if a["nombre"] in nombres}
        if len(at) != len(nombres):
            return
        for p in at.values():  # fuera lo de antes
            for tabla in (self.polares, self.carbonos):
                k = self._celda(p)
                if k in tabla:
                    tabla[k] = [x for x in tabla[k] if not (x[2] == r["clave"] and x[4] in nombres)]
        coords = girado(at, base) if giro else at
        if base == "HIS":
            papeles = {"ND1": "D" if estado in ("HID", "HIP") else "A", "NE2": "D" if estado in ("HIE", "HIP") else "A"}
        elif estado in CON_H_CARBOXILO:  # el O con el H (OD2/OE2, donde quede) da y acepta, el otro solo acepta
            papeles = {"OD1": "A", "OD2": "DA", "OE1": "A", "OE2": "DA"}
        else:
            papeles = {"OD1": "A", "ND2": "D", "OE1": "A", "NE2": "D"}
        for nombre, p in coords.items():
            papel_ = papeles.get(nombre)
            destino = self.polares if papel_ else self.carbonos
            destino.setdefault(self._celda(p), []).append((p, papel_, r["clave"], r["resn"], nombre))

    def _celda(self, p):
        return (int(math.floor(p[0] / self.celda)), int(math.floor(p[1] / self.celda)), int(math.floor(p[2] / self.celda)))

    def cerca(self, p, corte, que="polares"):
        cx, cy, cz = self._celda(p)
        tabla = self.polares if que == "polares" else self.carbonos
        for i in (cx - 1, cx, cx + 1):
            for j in (cy - 1, cy, cy + 1):
                for k in (cz - 1, cz, cz + 1):
                    for x in tabla.get((i, j, k), ()):
                        if _dist(p, x[0]) <= corte:
                            yield x


def _peso(d):
    return 1.0 if d <= DIST_ENTERO else 0.5


def _mejores(pesos, n):
    """La suma de los n mejores: un H (o un par libre) hace un puente de H, aunque tenga dos aceptores delante (antes un
    H hacia los dos O de un carboxilato contaba 2: la His57 de 1PPB, "HD1 to OD2, HD1 to OD1")"""
    return sum(sorted(pesos, reverse=True)[:n])


def _con_h(entorno, clave, n, h_dir, propios, que, cono=CONO):
    """Puntuación del N/O con H del residuo (h_dir: la dirección del H) y lo que hace. cono: lo que puede apartarse
    de h_dir el otro átomo. Con un cono más ancho que CONO (un carboxilo: no se sabe dónde queda su H) no se miran los
    choques del H"""
    s, a_favor = 0.0, []
    h = (n[0] + h_dir[0] * 1.01, n[1] + h_dir[1] * 1.01, n[2] + h_dir[2] * 1.01)
    for p, papel_, c, resn, nombre in entorno.cerca(n, DIST_PUENTE):
        if c == clave or (p, nombre) in propios:
            continue
        if _angulo(h_dir, _sub(p, n)) > cono:
            continue
        d = _dist(n, p)
        if papel_ in ("A", "DA", "-"):
            a_favor.append(_peso(d))
            que.append(f"to {nombre} {resn} {c}")
        elif papel_ in ("D", "+") and d <= DIST_ENTERO + 0.2:
            s -= 1.0
            que.append(f"against {nombre} {resn} {c}")
    for p, _, c, resn, nombre in (entorno.cerca(h, CHOQUE_H, "carbonos") if cono <= CONO else ()):
        if c != clave:
            s -= 1.0
            que.append(f"clashes with {nombre} {resn} {c}")
    return s + _mejores(a_favor, 1)


def _con_par(entorno, clave, n, par_dir, que, pares=1, cono=CONO):
    """Puntuación de un N/O sin H (un par libre hacia par_dir; pares: los que tiene hacia ese lado, 2 el O de una
    amida)"""
    s, a_favor = 0.0, []
    for p, papel_, c, resn, nombre in entorno.cerca(n, DIST_PUENTE):
        if c == clave:
            continue
        if _angulo(par_dir, _sub(p, n)) > cono:
            continue
        d = _dist(n, p)
        if papel_ in ("D", "DA", "+"):
            a_favor.append(_peso(d))
            que.append(f"from {nombre} {resn} {c}")
        elif papel_ in ("A", "-") and d <= DIST_ENTERO + 0.2:
            s -= 1.0
            que.append(f"lone pairs against {nombre} {resn} {c}")
    return s + _mejores(a_favor, pares)


def _bisectriz(at, n):
    c1, c2 = (at[x] for x in _VECINOS_ANILLO[n])
    return _uni(tuple(a + b for a, b in zip(_uni(_sub(at[n], c1)), _uni(_sub(at[n], c2)))))


def girado(at, resn):
    """Las coordenadas de la cadena lateral con los átomos del giro intercambiados (el anillo o la amida a 180°, o
    los dos O de un carboxilo)"""
    nuevo = dict(at)
    for a, b in GIROS.get(resn) or GIROS_CARBOXILO[resn]:
        nuevo[a], nuevo[b] = at[b], at[a]
    return nuevo


def opciones_his(entorno, r, estados=("HID", "HIE")):
    """{(estado, girado): (puntuación, [lo que hace])} de una His (HID, HIE y, si se pide, HIP)"""
    at = {a["nombre"]: _pos(a) for a in r["atomos"]}
    if not all(n in at for n in ("CG", "ND1", "CD2", "CE1", "NE2")):
        return {}
    res = {}
    for giro in (False, True):
        coords = girado(at, "HIS") if giro else at
        for est in estados:
            que = []
            con_h = {"HID": ("ND1",), "HIE": ("NE2",), "HIP": ("ND1", "NE2")}[est]
            s = 0.0
            for n in ("ND1", "NE2"):
                d = _bisectriz(coords, n)
                if n in con_h:
                    q = []
                    s += _con_h(entorno, r["clave"], coords[n], d, set(), q)
                    que += [f"{'HD1' if n == 'ND1' else 'HE2'} {x}" for x in q]
                else:
                    q = []
                    s += _con_par(entorno, r["clave"], coords[n], d, q)
                    que += [f"{n} {x}" for x in q]
            res[(est, giro)] = (s, que)
    return res


def opciones_amida(entorno, r):
    """{girado: (puntuación, [lo que hace])} de la amida de una Asn/Gln (el O acepta, el N da sus dos H)"""
    base = "ASN" if r["resn"] == "ASN" else "GLN"
    o, n, c = ("OD1", "ND2", "CG") if base == "ASN" else ("OE1", "NE2", "CD")
    at = {a["nombre"]: _pos(a) for a in r["atomos"]}
    if not all(x in at for x in (o, n, c)):
        return {}
    res = {}
    for giro in (False, True):
        coords = girado(at, base) if giro else at
        # el O acepta por su lado (lejos del C); el N da sus dos H hacia fuera (en el plano, a ~120° del C)
        q_o = []
        s = _con_par(entorno, r["clave"], coords[o], _uni(_sub(coords[o], coords[c])), q_o, pares=2)
        que = [f"{o} {x}" for x in q_o]
        a_favor = []
        for p, papel_, cl, resn, nombre in entorno.cerca(coords[n], DIST_PUENTE):
            if cl == r["clave"] or _angulo(_sub(coords[n], coords[c]), _sub(p, coords[n])) > CONO:
                continue
            d = _dist(coords[n], p)
            if papel_ in ("A", "DA", "-"):
                a_favor.append(_peso(d))
                que.append(f"{n} H to {nombre} {resn} {cl}")
            elif papel_ in ("D", "+") and d <= DIST_ENTERO + 0.2:
                s -= 1.0
                que.append(f"{n} H against {nombre} {resn} {cl}")
        res[giro] = (s + _mejores(a_favor, 2), que)  # los dos H del N
    return res


def opciones_carboxilo(entorno, r):
    """{girado: (puntuación, [lo que hace])} de un ASH/GLH: el H en el O de Amber (OD2/OE2, sin girar) o en el otro
    (girado: los nombres de los dos O intercambiados). El O con H da un puente de H (y sus pares libres no cuentan), el
    otro acepta dos"""
    base = CON_H_CARBOXILO.get(r["resn"]) or ("ASP" if r["resn"] in ("ASP", "ASH") else "GLU")
    (o1, o2), c = CARBOXILATOS[base], ("CG" if base == "ASP" else "CD")
    at = {a["nombre"]: _pos(a) for a in r["atomos"]}
    if not all(x in at for x in (o1, o2, c)):
        return {}
    res = {}
    for giro in (False, True):
        coords = girado(at, base) if giro else at
        q_h, q_o = [], []
        s = _con_h(entorno, r["clave"], coords[o2], _uni(_sub(coords[o2], coords[c])), set(), q_h, CONO_CARBOXILO)
        s += _con_par(entorno, r["clave"], coords[o1], _uni(_sub(coords[o1], coords[c])), q_o, 2, CONO_CARBOXILO)
        # (los nombres, los del fichero: con el giro el H queda en el O que el PDB llama o1)
        con_h, sin_h = (o1, o2) if giro else (o2, o1)
        res[giro] = (s, [f"H on {con_h} {x}" for x in q_h] + [f"{sin_h} {x}" for x in q_o])
    return res


def decidir_carboxilo(opciones):
    """(girado, por qué) de un ASH/GLH: el H en el otro O solo si gana MEJORA_CARBOXILO (un puente de H). Si no, en el
    de Amber"""
    if not opciones:
        return False, None
    s0, q0 = opciones[False]
    s1, q1 = opciones[True]
    return (True, q1) if s1 >= s0 + MEJORA_CARBOXILO else (False, q0)


def carboxilatos_sin_h(entorno, residuos, corte=DIST_SIN_H, protonados=(), ligandos=(), extremos_c=()):
    """Los O de los carboxilatos de residuos (Asp/Glu que se proponen cargados) a menos de corte de un átomo de otro
    residuo que solo acepta (papel 'A': el O del esqueleto, otro carboxilato, el O de una amida, un O de un ligando sin
    H): entre dos aceptores tan cerca hay un H, y el pKa no lo ve. No los que unen un catión (dos carboxilatos de un
    mismo metal están así de cerca), ni frente a un átomo que lo une, ni frente a los O del carboxilo de un ASH/GLH
    (protonados: sus claves; el H de ese carboxilo ya explica el contacto: la díada de 1HSG. Su O del esqueleto sí
    cuenta). [{"clave", "resn", "atomo", "d", "otro": 'O1 NDX A:602', "de": de qué es el aceptor: "ligando"
    (ligandos: sus claves), "carboxilato" (el de otro Asp/Glu, o los dos O de un extremo C libre: extremos_c, las
    claves de los residuos que acaban una cadena sin cap, y los que traen su OXT) u "otro" (el O del esqueleto, el
    de una amida)}], uno por residuo: el aceptor de un ligando o de otro carboxilato más cercano (los que marcan
    dudoso al residuo: un O del esqueleto más cerca en el otro O no lo tapa) y, si no hay, el más cercano"""
    def une_cation(p):
        return any(x[1] == "+" for x in entorno.cerca(p, 2.8))

    def del_carboxilo(resn, nombre):
        return nombre in CARBOXILATOS.get(CON_H_CARBOXILO.get(resn, resn), ())
    res = []
    for r in residuos:
        base = "ASP" if r["resn"] in ("ASP", "ASH") else "GLU" if r["resn"] in ("GLU", "GLH") else None
        if not base:
            continue
        mejor = None
        for a in r["atomos"]:
            if a["nombre"] not in CARBOXILATOS[base] or une_cation(_pos(a)):
                continue
            for p, papel_, c, resn, nombre in entorno.cerca(_pos(a), corte):
                if c == r["clave"] or papel_ != "A" or (c in protonados and del_carboxilo(resn, nombre)) \
                        or une_cation(p):
                    continue
                de = "ligando" if c in ligandos else "carboxilato" if nombre == "OXT" or del_carboxilo(resn, nombre) \
                    or (nombre == "O" and (c in extremos_c or c in entorno.con_oxt)) else "otro"
                orden = (de == "otro", _dist(_pos(a), p))
                if mejor is None or orden < mejor[0]:
                    mejor = (orden, {"clave": r["clave"], "resn": r["resn"], "atomo": a["nombre"],
                                     "d": round(orden[1], 2), "otro": f"{nombre} {resn} {c}", "de": de})
        if mejor:
            res.append(mejor[1])
    return res


def _choca(que):
    return any("against" in x or "clashes" in x for x in que)


def decidir_his(opciones, de_pdb2pqr=None):
    """(estado, girado, por qué) de una His neutra con sus opciones. Empate: sin girar, el de pdb2pqr y si no HIE"""
    if not opciones:
        return None
    sin_giro = {e: v for (e, g), v in opciones.items() if not g and e in ("HID", "HIE")}
    con_giro = {e: v for (e, g), v in opciones.items() if g and e in ("HID", "HIE")}
    preferidos = [e for e in (de_pdb2pqr, "HIE", "HID") if e in sin_giro]
    mejor_sin = max(sin_giro.values(), key=lambda v: v[0])[0]
    elegido = next(e for e in preferidos if sin_giro[e][0] == mejor_sin)
    giro = False
    if con_giro:
        mejor_con = max(con_giro.values(), key=lambda v: v[0])[0]
        choque = _choca(sin_giro[elegido][1])
        if mejor_con >= mejor_sin + MEJORA_GIRO or (choque and mejor_con >= mejor_sin + 1):
            elegido = next(e for e in preferidos if con_giro[e][0] == mejor_con)
            giro = True
    if all(v[0] == 0 and not v[1] for v in opciones.values()):
        return "HIE", False, None  # nada decide: el de una His neutra en disolución (pdb2pqr deja casi todas HID)
    que = opciones[(elegido, giro)][1]
    if not que:  # sin puentes propios: lo que haría el otro tautómero (por qué no es ese)
        otro = "HIE" if elegido == "HID" else "HID"
        que = [f"{otro} would put its {x}" for x in opciones.get((otro, giro), (0, []))[1]]
    return elegido, giro, que


def decidir_hip(opciones):
    """(girado, por qué) de una HIP (sus dos N con H): girar el anillo solo si mejora claramente"""
    s0, q0 = opciones.get(("HIP", False), (0, []))
    s1, q1 = opciones.get(("HIP", True), (0, []))
    if (s1 >= s0 + MEJORA_GIRO or (_choca(q0) and s1 >= s0 + 1)) and ("HIP", True) in opciones:
        return True, q1
    return False, q0


def decidir_amida(opciones):
    """(girado, por qué) de una Asn/Gln"""
    if not opciones:
        return False, None
    s0, q0 = opciones[False]
    s1, q1 = opciones[True]
    if s1 >= s0 + MEJORA_GIRO or (_choca(q0) and s1 >= s0 + 1):
        return True, q1
    return False, q0


def decidir(entorno, candidatos, pasadas=2):
    """Las His y Asn/Gln de candidatos ([(residuo, estado, el de pdb2pqr)]: estado HID/HIE/HIP en una His, el
    aminoácido en una Asn/Gln), juntas: cada decisión cambia lo que ven las vecinas (una His que dona a otra His), así
    que se pasa dos veces. -> {clave: (estado, girado, por qué)}"""
    res = {}
    for _ in range(pasadas):
        for r, estado, de_pdb2pqr in candidatos:
            if estado in ("HID", "HIE"):
                dec = decidir_his(opciones_his(entorno, r), de_pdb2pqr)
                if not dec:
                    continue
                e, giro, que = dec
            elif estado == "HIP":
                e = "HIP"
                giro, que = decidir_hip(opciones_his(entorno, r, ("HIP",)))
            elif estado in CON_H_CARBOXILO:  # ASH/GLH: en qué O va su H
                e = estado
                giro, que = decidir_carboxilo(opciones_carboxilo(entorno, dict(r, resn=estado)))
            else:
                e = estado
                giro, que = decidir_amida(opciones_amida(entorno, r))
            res[r["clave"]] = (e, giro, que)
            entorno.actualizar(r, e, giro)
    return res
