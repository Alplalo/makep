# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Hámsters de pixel art que acompañan a los menús de makep (solo decoración).

Cada menú tiene su compañero (según el título) con una frase; se dibuja a la derecha del
recuadro, o debajo si la terminal es estrecha. Los sprites se pintan con medios bloques
(modulos/pixelart.py), así que se ven como píxeles de verdad, no como ASCII.

Sprites propios: un PNG en core_37/sprites/<nombre>.png (pipas.png, canela.png, tofu.png,
turbo.png, llave.png, mirona.png, bolita.png, dormido.png) sustituye al dibujo de
ese compañero tal cual (fondo transparente; se recorta el margen y, si pasa de 32 píxeles de
ancho, se reduce). Sin PNG se usan los dibujos de aquí.

No salen si la salida no es una terminal o con MAKEP_HAMSTERS=0; NO_COLOR quita los colores.
"""

import os
import random
import re
import shutil
import sys

from modulos import pixelart

CARPETA_SPRITES = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "sprites")
MAX_ANCHO = 32

# Colores del texto (256 colores)
NARANJA, CREMA, CANELA = 215, 223, 180

_ANSI = re.compile(r"\033\[[0-9;]*m")

# Mitad izquierda del hámster (22x21 píxeles una vez reflejado). Letras: o contorno, a pelaje,
# w blanco, W sombra del blanco, p rosa, e ojo, h brillo del ojo, n nariz, m boca
MITAD = [
    "...ooo.....",
    "..oaaao....",
    ".oappaoooo.",
    ".oappaaaaaw",
    "..oaaaaaaaw",
    ".oaaaaaaaaw",
    "oaaaaaaaaaw",
    "oaaeeaaaaww",
    "oaaheawwwww",
    "oaaeewwwwww",
    "oappwwwwwwn",
    ".oppwwwwwmw",
    "..owwwwwwww",
    "...oaawwwww",
    "..oaaaawwww",
    ".oaaaaWWwww",
    ".oaaaaWWwww",
    ".oaaaawwwww",
    "..oaaawwwww",
    "...oWWWoooo",
    "....ooo....",
]

# Todos los colores existen tal cual en la paleta de 256 colores de xterm: se ven igual con color de
# 24 bits que sin él (por SSH lo normal es tener solo 256). Comentario: índice xterm
COLORES = {"o": (95, 0, 0),        # 52  contorno marrón oscuro
           "w": (255, 255, 255),   # 231 blanco
           "W": (208, 208, 208),   # 252 sombra del blanco (patitas)
           "p": (255, 175, 215),   # 218 rosa (orejas, mofletes)
           "e": (28, 28, 28),      # 234 ojo
           "h": (255, 255, 255),   # 231 brillo del ojo
           "n": (215, 95, 135),    # 168 nariz
           "m": (135, 95, 0),      # 94  boca
           "S": (68, 68, 68),      # 238 pipa
           "z": (228, 228, 228),   # 254 raya de la pipa
           "g": (38, 38, 38),      # 235 montura de las gafas
           "l": (215, 255, 255),   # 195 cristal
           "r": (215, 0, 0),       # 160 cinta
           "Y": (255, 215, 0),     # 220 amarillo (casco, letras del libro)
           "y": (215, 175, 0),     # 178 sombra del amarillo
           "G": (138, 138, 138),   # 245 metal (llave inglesa, lupa)
           "B": (95, 135, 215),    # 68  gorro de dormir
           "b": (175, 215, 255),   # 153 azul claro (zetas, gota de sudor)
           "R": (135, 0, 0),       # 88  tapas del libro
           "K": (255, 135, 175),   # 211 bufanda
           "k": (215, 95, 135),    # 168 sombra de la bufanda
           "L": (188, 188, 188),   # 250 rayas de velocidad, renglones del libro
           "P": (255, 255, 215)}   # 230 páginas del libro (color papel)

# El hámster base va en un lienzo más grande para que quepan gorros (arriba) y lo que llevan en
# las manos (a los lados): X0, Y0 = dónde empieza el hámster dentro del lienzo
ANCHO, ALTO, X0, Y0 = 30, 30, 4, 8


def _base():
    g = [["."] * ANCHO for _ in range(ALTO)]
    for y, fila in enumerate(MITAD):
        for x, c in enumerate(fila + fila[::-1]):
            g[Y0 + y][X0 + x] = c
    return g


def _sello(g, x, y, dibujo):
    """Pinta un dibujo (lista de filas; "." = no tocar) con su esquina en (x, y) del lienzo"""
    for dy, fila in enumerate(dibujo):
        for dx, c in enumerate(fila):
            if c != "." and 0 <= y + dy < ALTO and 0 <= x + dx < ANCHO:
                g[y + dy][x + dx] = c


def _en(x, y):
    """Coordenadas del hámster base (22x21) -> lienzo"""
    return X0 + x, Y0 + y


def _pipa(g):
    """Pipas, el protagonista: sujeta su pipa de girasol con las patitas"""
    for y in (15, 16):
        _sello(g, *_en(6, y), ["aWW"])
        _sello(g, *_en(13, y), ["WWa"])
    _sello(g, *_en(9, 13), [".oo.", "oSSo", "SzSS", "SzSS", "oSSo", ".oo."])


def _gafas(g):
    """Canela, la empollona: gafas redondas y un libro"""
    for x0 in (1, 15):
        _sello(g, *_en(x0, 6), [".gggg.", "gllllg", "gllllg", "gllllg", ".gggg."])
    _sello(g, *_en(3, 7), ["ee", "he", "ee"])
    _sello(g, *_en(17, 7), ["ee", "eh", "ee"])
    _sello(g, *_en(7, 7), ["gggggggg"])
    _sello(g, *_en(5, 14), [  # libro abierto: páginas color papel, pliegue en el lomo y tapas por debajo
        ".oo......oo.",
        "oPPoo..ooPPo",
        "oPPPPooPPPPo",
        "oPLLLWPLLLPo",
        "oPPPPWPPPPPo",
        "oPLLLWPLLLPo",
        "oRRRRRRRRRRo",
        ".oooooooooo.",
    ])
    _sello(g, *_en(4, 16), ["W", "W"])
    _sello(g, *_en(17, 16), ["W", "W"])


def _cocinero(g):
    """Tofu, el cocinero: gorro de chef y cuchara de palo"""
    _sello(g, *_en(4, -4), [
        "...oooooooo...",
        ".oowwwwwwwwoo.",
        "owwwwwwwwwwwwo",
        "owwwwwwwwwwwwo",
        ".owwwwwwwwwwo.",
        ".oWWWWWWWWWWo.",
        ".oooooooooooo.",
        "..............",
    ])
    _sello(g, *_en(17, 11), ["...oo", "..omo", ".omo.", "omo..", "Wo..."])


def _corredor(g):
    """Turbo, el corredor: cinta en la frente, gota de sudor y rayas de velocidad"""
    for x in range(2, 20):
        if g[Y0 + 4][X0 + x] != "o":
            g[Y0 + 4][X0 + x] = "r"
    _sello(g, *_en(21, 1), [".b", "bb", "bb"])
    for y in (9, 12, 15):
        _sello(g, *_en(-3, y), ["LL"])


def _manitas(g):
    """Llave, el manitas: casco amarillo y llave inglesa"""
    _sello(g, *_en(2, -4), [
        "......oooooo......",
        "....ooYYYYYYoo....",
        "...oYYYYYyYYYYo...",
        "..oYYYYYYyYYYYYo..",
        ".oYYYYYYYyYYYYYYo.",
        "oooooooooooooooooo",
        ".oyyyyyyyyyyyyyyo.",
    ])
    _sello(g, *_en(19, 11), ["G.G", "GGG", ".G.", ".G.", "WG."])


def _lupa(g):
    """Mirona, la exploradora: lupa para buscar nodos libres"""
    _sello(g, *_en(19, 8), [
        "..ooo..",
        ".olllo.",
        "olblllo",
        "olllllo",
        "olllllo",
        ".olllo.",
        "..ooo..",
        ".GG....",
        "GG.....",
        "W......",
    ])


def _bufanda(g):
    """Bolita, la mimosa: bufanda rosa"""
    _sello(g, *_en(2, 12), ["oKKKKKKKKKKKKKKKKo", ".okkKKkkKKkkKKkko."])
    _sello(g, *_en(4, 14), ["oKKo", "oKko", "oKKo", ".oo."])


def _dormido(g):
    """Dormido: ojos cerrados, gorro de dormir caído con borla y zetas"""
    _sello(g, *_en(3, 7), ["aa", "ee", "ww"])
    _sello(g, *_en(17, 7), ["aa", "ee", "ww"])
    _sello(g, *_en(1, -5), [
        "........oooo.........",
        "......ooBBBBoo.......",
        ".....oBBBBBBBBo......",
        "....oBBBBBBBBBBoo....",
        "...oBBBBBBBBBBBBBoo..",
        "..oBBBBBBBBBBBBBBBBo.",
        ".owwwwwwwwwwwwwwwwoBo",
        "..oooooooooooooooooBo",
        "..................owwo",
        "..................owwo",
        "...................oo.",
    ])
    _sello(g, *_en(21, -8), ["bbbbb", "...b.", "..b..", ".b...", "bbbbb"])
    _sello(g, *_en(17, -5), ["bbbb", "..b.", ".b..", "bbbb"])


# nombre -> (pelaje, contorno propio o None, accesorio, frases). Pelajes: xterm 215, 137, 223, 248, 241, 221, 255
HAMSTERS = {
    "pipas": ((255, 175, 95), None, _pipa,
              ["Pick a number!", "Seeds first, science later", "What are we simulating today?"]),
    "canela": ((175, 135, 95), None, _gafas,
               ["Let's crunch some frames", "RMSD? SASA? Your call", "I read trajectories for fun"]),
    "tofu": ((255, 215, 175), None, _cocinero,
             ["Min, eq, prod... step by step", "Inputs, fresh out of the oven", "Don't forget the restraints!"]),
    "turbo": ((168, 168, 168), None, _corredor,
              ["Chained jobs! I'll keep running", "One after another, no waiting", "afterok, afterok, afterok..."]),
    "llave": ((98, 98, 98), None, _manitas,
              ["Tools ready", "Let's see how it's going", "Reports, comparisons, queues..."]),
    "mirona": ((255, 215, 95), None, _lupa,
               ["Looking for free nodes...", "The queues look busy today", "Normal or low? Tough one"]),
    "bolita": ((238, 238, 238), None, _bufanda,
               ["Almost there!", "You've got this", "Take your time"]),
}
EXTRA = {"_dormido": ("tofu", _dormido)}
PNG = {"_dormido": "dormido"}
_despedido = False

# Título del menú (o una parte) -> hámster
POR_TITULO = [
    ("ANALYSIS", "canela"), ("CLUSTERING", "canela"), ("REFERENCE", "canela"),
    ("INPUTS", "tofu"), ("RESTRAINTS", "tofu"), ("MEMBRANE", "tofu"),
    ("PIPELINE", "turbo"), ("TOOLS", "llave"),
    ("QUEUE", "mirona"), ("QOS", "mirona"), ("MEMORY", "mirona"),
]

_cache = {}


def sprite(nombre):
    """Píxeles del hámster: el PNG de sprites/ si existe, si no el dibujo de aquí"""
    if nombre in _cache:
        return _cache[nombre]
    png = os.path.join(CARPETA_SPRITES, PNG.get(nombre, nombre) + ".png")
    pixeles = None
    if os.path.isfile(png):
        try:
            pixeles = pixelart.reducir(pixelart.recortar(pixelart.leer_png(png)), MAX_ANCHO)
        except (OSError, ValueError, IndexError):
            pixeles = None  # PNG raro: el dibujo de siempre
    if pixeles is None:
        base, accesorio = EXTRA.get(nombre, (nombre, None))
        pelaje, contorno, propio, _ = HAMSTERS[base]
        g = _base()
        for f in (propio if nombre not in EXTRA else None, accesorio):
            if f:
                f(g)
        colores = dict(COLORES, a=pelaje, **({"o": contorno} if contorno else {}))
        pixeles = pixelart.recortar(pixelart.desde_texto(["".join(fila) for fila in g], colores))
    _cache[nombre] = pixeles
    return pixeles


def activos():
    return os.environ.get("MAKEP_HAMSTERS", "1") != "0" and sys.stdout.isatty()


def _con_color():
    return sys.stdout.isatty() and "NO_COLOR" not in os.environ


def color(texto, codigo, negrita=False):
    if not _con_color():
        return texto
    return f"\033[{'1;' if negrita else ''}38;5;{codigo}m{texto}\033[0m"


def ancho_visible(texto):
    return len(_ANSI.sub("", texto))


def _elegir(titulo):
    titulo = (titulo or "").upper()
    if titulo != "OPTIONS":
        for clave, nombre in POR_TITULO:
            if clave in titulo:
                return nombre
        return "bolita"
    return "pipas"


def _dibujo(nombre):
    """Líneas del sprite (vacío sin color: el pixel art no tiene sentido en blanco y negro)"""
    return pixelart.dibujar(sprite(nombre)) if _con_color() else []


def _lado_a_lado(izquierda, derecha, abajo=True, separacion=3):
    """Pega dos bloques de líneas; el de la derecha alineado abajo (encima de la última línea)"""
    ancho = max((ancho_visible(l) for l in izquierda), default=0)
    n = max(len(izquierda), len(derecha) + (1 if abajo else 0))
    izquierda = izquierda + [""] * (n - len(izquierda))
    inicio = (n - 1 - len(derecha)) if abajo else 0
    salida = []
    for i, linea in enumerate(izquierda):
        j = i - inicio
        extra = derecha[j] if 0 <= j < len(derecha) else ""
        salida.append(linea + (" " * (ancho - ancho_visible(linea) + separacion) + extra if extra else ""))
    return salida


def junto_al_menu(lineas_menu, titulo):
    """Líneas del recuadro del menú -> líneas con el hámster a la derecha (o debajo si no cabe)"""
    if not activos():
        return lineas_menu
    nombre = _elegir(titulo)
    dibujo = _dibujo(nombre)
    if not dibujo:
        return lineas_menu
    bloque = [color(f"< {random.choice(HAMSTERS[nombre][3])} >", NARANJA)] + dibujo
    ancho_menu = max(ancho_visible(l) for l in lineas_menu)
    ancho_bloque = max(ancho_visible(l) for l in bloque)
    if ancho_menu + 3 + ancho_bloque > shutil.get_terminal_size((100, 24)).columns:
        return lineas_menu + ["   " + l for l in bloque]
    return _lado_a_lado(lineas_menu, bloque)


def sin_despedida():
    """Para salidas que no son una despedida (Gandalf): el hámster dormido no sale"""
    global _despedido
    _despedido = True


def despedida():
    """Hámster dormido (una sola vez por ejecución)"""
    global _despedido
    if _despedido:
        return []
    _despedido = True
    dibujo = _dibujo("_dormido") if activos() else []
    if not dibujo:
        return []
    medio = len(dibujo) // 2
    return [l + (color("   z z z  See you!", CREMA) if i == medio else "") for i, l in enumerate(dibujo)]


def confundido(texto):
    """Mensaje de opción equivocada, en color si se puede"""
    return color(texto, CANELA) if activos() else texto
