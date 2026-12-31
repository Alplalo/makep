# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Pixel art en la terminal: cada carácter "▀" pinta dos píxeles (arriba con el color de la letra,
abajo con el del fondo), así que un sprite de 16x16 ocupa 16 columnas y 8 líneas.

- leer_png(ruta): PNG -> filas de píxeles RGBA (solo biblioteca estándar: el portal no tiene PIL).
  PNG sin entrelazar, 8 bits (RGB, RGBA, gris, gris+alfa) o paleta de 1/2/4/8 bits (con tRNS).
- dibujar(pixeles): filas de píxeles -> líneas de texto con color.

Color de 24 bits si la terminal lo anuncia (COLORTERM=truecolor/24bit o MAKEP_TRUECOLOR=1); si no,
la paleta de 256 colores, que tienen todas las terminales (por SSH COLORTERM no suele llegar).
"""

import os
import struct
import zlib

# Píxel transparente
NADA = (0, 0, 0, 0)


def truecolor():
    return (os.environ.get("MAKEP_TRUECOLOR") == "1"
            or os.environ.get("COLORTERM", "").lower() in ("truecolor", "24bit"))


_PALETA_256 = []
_NIVELES = (0, 95, 135, 175, 215, 255)
for _r in _NIVELES:
    for _g in _NIVELES:
        for _b in _NIVELES:
            _PALETA_256.append((_r, _g, _b))
_PALETA_256 += [(8 + 10 * _i,) * 3 for _i in range(24)]  # grises 232-255
_CERCANO = {}


def _a_256(r, g, b):
    """RGB -> el color más parecido de la paleta xterm (16-255), pesando el verde como el ojo"""
    clave = (r, g, b)
    if clave not in _CERCANO:
        _CERCANO[clave] = 16 + min(range(len(_PALETA_256)), key=lambda i: (
            2 * (_PALETA_256[i][0] - r) ** 2 + 4 * (_PALETA_256[i][1] - g) ** 2 + 3 * (_PALETA_256[i][2] - b) ** 2))
    return _CERCANO[clave]


def _codigo(rgb, fondo=False):
    r, g, b = rgb[:3]
    if truecolor():
        return f"{48 if fondo else 38};2;{r};{g};{b}"
    return f"{48 if fondo else 38};5;{_a_256(r, g, b)}"


def _visible(p):
    return len(p) < 4 or p[3] >= 128


def dibujar(pixeles):
    """Filas de píxeles (r, g, b[, a]) -> líneas de texto; transparente = fondo de la terminal"""
    lineas = []
    alto = len(pixeles)
    ancho = max((len(f) for f in pixeles), default=0)
    for y in range(0, alto, 2):
        arriba = pixeles[y]
        abajo = pixeles[y + 1] if y + 1 < alto else []
        partes = []
        for x in range(ancho):
            p = arriba[x] if x < len(arriba) else NADA
            q = abajo[x] if x < len(abajo) else NADA
            vp, vq = _visible(p), _visible(q)
            if vp and vq:
                partes.append(f"\033[{_codigo(p)};{_codigo(q, fondo=True)}m▀\033[0m")
            elif vp:
                partes.append(f"\033[{_codigo(p)}m▀\033[0m")
            elif vq:
                partes.append(f"\033[{_codigo(q)}m▄\033[0m")
            else:
                partes.append(" ")
        lineas.append("".join(partes))
    return lineas


def reducir(pixeles, max_ancho):
    """Escala (vecino más cercano) para que el sprite no pase de max_ancho columnas"""
    ancho = max((len(f) for f in pixeles), default=0)
    if ancho <= max_ancho:
        return pixeles
    factor = ancho / max_ancho
    alto = int(len(pixeles) / factor)
    return [[pixeles[int(y * factor)][int(x * factor)] for x in range(max_ancho)] for y in range(alto)]


def recortar(pixeles):
    """Quita los bordes transparentes (los sprites suelen venir con margen)"""
    filas = [i for i, f in enumerate(pixeles) if any(_visible(p) for p in f)]
    if not filas:
        return pixeles
    cols = [x for f in pixeles for x, p in enumerate(f) if _visible(p)]
    x0, x1 = min(cols), max(cols)
    return [f[x0:x1 + 1] for f in pixeles[filas[0]:filas[-1] + 1]]


def _paeth(a, b, c):
    p = a + b - c
    pa, pb, pc = abs(p - a), abs(p - b), abs(p - c)
    return a if pa <= pb and pa <= pc else b if pb <= pc else c


def leer_png(ruta):
    """PNG -> filas de píxeles RGBA. ValueError si el formato no está soportado"""
    with open(ruta, "rb") as f:
        datos = f.read()
    if datos[:8] != b"\x89PNG\r\n\x1a\n":
        raise ValueError("not a PNG")
    pos, idat, paleta, trns = 8, b"", [], b""
    ancho = alto = profundidad = tipo = entrelazado = None
    while pos < len(datos):
        largo, clase = struct.unpack(">I4s", datos[pos:pos + 8])
        trozo = datos[pos + 8:pos + 8 + largo]
        pos += 12 + largo
        if clase == b"IHDR":
            ancho, alto, profundidad, tipo, _, _, entrelazado = struct.unpack(">IIBBBBB", trozo)
        elif clase == b"PLTE":
            paleta = [tuple(trozo[i:i + 3]) for i in range(0, len(trozo), 3)]
        elif clase == b"tRNS":
            trns = trozo
        elif clase == b"IDAT":
            idat += trozo
        elif clase == b"IEND":
            break
    if entrelazado or tipo not in (0, 2, 3, 4, 6) or (tipo != 3 and profundidad != 8):
        raise ValueError(f"unsupported PNG (type {tipo}, {profundidad} bits, interlaced {entrelazado})")

    canales = {0: 1, 2: 3, 3: 1, 4: 2, 6: 4}[tipo]
    bits_pixel = canales * profundidad
    por_fila = (ancho * bits_pixel + 7) // 8
    bpp = max(1, bits_pixel // 8)
    crudo = zlib.decompress(idat)
    filas, previa = [], bytearray(por_fila)
    for y in range(alto):
        inicio = y * (por_fila + 1)
        filtro, fila = crudo[inicio], bytearray(crudo[inicio + 1:inicio + 1 + por_fila])
        for i in range(por_fila):
            a = fila[i - bpp] if i >= bpp else 0
            b = previa[i]
            c = previa[i - bpp] if i >= bpp else 0
            if filtro == 1:
                fila[i] = (fila[i] + a) & 255
            elif filtro == 2:
                fila[i] = (fila[i] + b) & 255
            elif filtro == 3:
                fila[i] = (fila[i] + (a + b) // 2) & 255
            elif filtro == 4:
                fila[i] = (fila[i] + _paeth(a, b, c)) & 255
        filas.append(fila)
        previa = fila

    pixeles = []
    for fila in filas:
        salida = []
        for x in range(ancho):
            if tipo == 3:
                bit = x * profundidad
                indice = (fila[bit // 8] >> (8 - profundidad - bit % 8)) & ((1 << profundidad) - 1)
                r, g, b = paleta[indice] if indice < len(paleta) else (0, 0, 0)
                alfa = trns[indice] if indice < len(trns) else 255
                salida.append((r, g, b, alfa))
            elif tipo == 2:
                r, g, b = fila[3 * x:3 * x + 3]
                transparente = len(trns) == 6 and (r, g, b) == struct.unpack(">HHH", trns)
                salida.append((r, g, b, 0 if transparente else 255))
            elif tipo == 6:
                salida.append(tuple(fila[4 * x:4 * x + 4]))
            elif tipo == 0:
                v = fila[x]
                salida.append((v, v, v, 255))
            else:  # 4: gris + alfa
                v, alfa = fila[2 * x:2 * x + 2]
                salida.append((v, v, v, alfa))
        pixeles.append(salida)
    return pixeles


def desde_texto(dibujo, colores):
    """Sprite escrito como texto (una letra por píxel) + {letra: (r, g, b)} -> filas de píxeles"""
    return [[(*colores[c], 255) if c in colores else NADA for c in fila] for fila in dibujo]
