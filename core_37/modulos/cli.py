# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Opciones de la CLI con nombre en inglés y, ocultos, los nombres que tenían antes (en castellano).

    p.add_argument("--range", *alias("--tramo"), ...)   # --tramo sigue valiendo, pero no sale en -h
    argparse.ArgumentParser(..., formatter_class=Formato)

Lo que no sale en -h tampoco lo ofrece el autocompletado con Tab (lee la ayuda).
"""

import argparse

OCULTAS = set()  # option strings que valen pero no se enseñan


def alias(*nombres):
    """Nombres antiguos de una opción: se aceptan pero no salen en la ayuda"""
    OCULTAS.update(nombres)
    return nombres


class _Ocultar(object):
    def _format_action_invocation(self, action):
        todas = action.option_strings
        visibles = [o for o in todas if o not in OCULTAS]
        if len(visibles) == len(todas):
            return super()._format_action_invocation(action)
        action.option_strings = visibles
        try:
            return super()._format_action_invocation(action)
        finally:
            action.option_strings = todas


class Formato(_Ocultar, argparse.HelpFormatter):
    """HelpFormatter sin los alias"""


class FormatoRaw(_Ocultar, argparse.RawDescriptionHelpFormatter):
    """RawDescriptionHelpFormatter (description/epilog tal cual) sin los alias"""


def valor_con_alias(antiguos):
    """type= de argparse para choices con nombres antiguos: valor_con_alias({"revisar": "review"}) (antes de choices)"""
    def conv(valor):
        return antiguos.get(valor, valor)
    conv.__name__ = "valor"
    return conv


class Lista(argparse.Action):
    """Opción que se puede repetir y que toma varios valores (--site a b --site c -> [a, b, c]). Lo de la línea de
    órdenes sustituye a lo que viene de makep.conf (el default), no se suma. action="extend" es de Python 3.8"""

    def __call__(self, parser, namespace, values, option_string=None):
        marca = "_" + self.dest + "_cli"
        previos = getattr(namespace, self.dest) if getattr(namespace, marca, False) else None
        setattr(namespace, marca, True)
        setattr(namespace, self.dest, list(previos or []) + list(values))
