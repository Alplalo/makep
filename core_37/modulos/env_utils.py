# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

import os
import sys


def who_ejec(posibles_nombres, usuarios_permitidos):
    """(nombre, carpeta) de quien usa makep: el de su cuenta en el perfil ([user names]) o, sin él, la cuenta"""
    dir_trabajo = os.getenv("PWD")
    if not dir_trabajo:
        raise ValueError("Unable to obtain the working directory")

    usuario = os.getenv("USER")
    # sin cuentas en el perfil ([users] allowed), todas
    if usuarios_permitidos and usuario not in usuarios_permitidos:
        print("User not permitted")
        sys.exit(1)
    usuario = usuario or "unknown"
    return posibles_nombres.get(usuario, usuario), dir_trabajo
