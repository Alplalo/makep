# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

import os
import shutil
import sys
from analisis import AnalisisAP
from utils import guardar_meta

"""
Programa para convertir trayectorias de formato amber a gromacs usando cpptraj
"""
ap = AnalisisAP()

print(" ---------------------------")
print("|       AMBER2GROMACS       |")
print(" ---------------------------")
print("")

# Crear directorio de trabajo en scratch
output_dir = os.path.join(ap.scratch_dir, "amber2gromacs")
os.makedirs(output_dir, exist_ok=True)

# Archivo top
archivo_top_sin_agua = ap.busca_top_fulltraj()

############# TRAJECTORY #############

archivo_full = ap.busca_fulltraj()

if archivo_full is None:
    print("Error: Could not find trajectory file")
    sys.exit(1)

############# AMBER2GRO #############

# Cambiar al directorio de salida
original_dir = os.getcwd()
os.chdir(output_dir)

try:
    # Copiar solo el archivo de topology (es pequeño)
    shutil.copy(os.path.join(original_dir, archivo_top_sin_agua), ".")
    
    # Ejecutar conversión leyendo la trayectoria desde el directorio original
    ap.amber2gromcs(archivo_top_sin_agua, os.path.join(original_dir, archivo_full))

finally:
    # Volver al directorio original
    os.chdir(original_dir)

guardar_meta(output_dir, "amb2gro", archivo_full, 1, None, 1, ap.obtener_tiempo_por_frame())
print("\nConversion completed successfully!")
print(f"Output files are in: {output_dir}/")
ap.log_elapsed()
