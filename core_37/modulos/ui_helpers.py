# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

import os
import re
import sys
import time

from modulos import hamsters

_NUMERO_OPCION = re.compile(r"^(\s*)(\d+\.)")


class UI:
    def __init__(self, nombre_usuario):
        self.nombre_usuario = nombre_usuario
        self.intentos = 0

    # Velocidad del efecto "máquina de escribir" (s por letra); solo se usa en el saludo
    VELOCIDAD_SALUDO = 0.02

    def escribir_lento(self, frase, velocidad=0):
        """Escribe un mensaje; con velocidad > 0, letra a letra (efecto del saludo)"""
        if velocidad <= 0:
            print(frase)
            return
        for letra in frase:
            sys.stdout.write(letra)
            sys.stdout.flush()
            time.sleep(velocidad)
        print()

    def limpiar(self, n=1):
        for _ in range(n):
            print("\033[F\033[K", end="")

    def limpiar_pantalla(self):
        os.system("clear")

    def validar_respuesta(self, input_dado, respuestas_posibles):
        if input_dado not in respuestas_posibles:
            self.intentos += 1
            self.respuestas_personalizadas(self.intentos)
            return False
        return True

    def respuestas_personalizadas(self, intentos):
        if intentos == 1:
            self.escribir_lento(hamsters.confundido("You typed it wrong, that option is not available"))

        elif intentos == 2:
            self.escribir_lento(hamsters.confundido("Still not an option... last try!"))

        elif intentos >= 3:
            self.castigo_errores()

    def castigo_errores(self):
        self.limpiar_pantalla()
        print("           YOU     SHALL     NOT     PASS!")
        hamsters.sin_despedida()
        sys.exit(1)

    def saludar(self, texto):
        """Saludo del menú principal, letra a letra (el hámster ya sale junto al menú)"""
        self.escribir_lento(texto, velocidad=self.VELOCIDAD_SALUDO)

    def despedir(self):
        """Hámster dormido. Se registra con atexit en core.py: sale con cualquier salida del menú"""
        for linea in hamsters.despedida():
            print(linea)

    def mostrar_menu(self, opciones, titulo=None):
        """Recuadro con las opciones (marco en color, números resaltados) y su hámster al lado"""
        h, v = "\u2500", "\u2502"
        tl, tr, bl, br = "\u256d", "\u256e", "\u2570", "\u256f"  # esquinas redondeadas

        def marco(texto):
            return hamsters.color(texto, hamsters.NARANJA)

        titulo_render = titulo if titulo is not None else "Menu"
        ancho = max(hamsters.ancho_visible(op) for op in opciones)
        ancho = max(ancho, len(titulo_render)) + 6

        def fila(texto="", centrado=False):
            visible = hamsters.ancho_visible(texto)
            if centrado:
                izq = (ancho - visible) // 2
                contenido = " " * izq + texto + " " * (ancho - visible - izq)
            else:
                contenido = "   " + texto + " " * (ancho - 3 - visible)
            return f"{marco(v)}{contenido}{marco(v)}"

        lineas = [marco(f"{tl}{h * ancho}{tr}"), fila(),
                  fila(hamsters.color(titulo_render, hamsters.NARANJA, negrita=True), centrado=True), fila()]
        for op in opciones:
            # "3. rmsd" -> el "3." resaltado
            op = _NUMERO_OPCION.sub(lambda m: m.group(1) + hamsters.color(m.group(2), hamsters.NARANJA, negrita=True), op, 1)
            lineas.append(fila(op))
        lineas += [fila(), marco(f"{bl}{h * ancho}{br}")]
        for linea in hamsters.junto_al_menu(lineas, titulo_render):
            print(linea)
