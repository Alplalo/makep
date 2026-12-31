# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
La protonación a lo largo de la dinámica (makep submit-protonation): ¿siguen valiendo en la producción los estados de
protonación que eligió makep system review sobre la estructura de partida?

Lee los trozos de la producción (necesita los ligandos, y la *mdfull.nc puede no tenerlos): unos pocos frames
repartidos por el tramo (--max-frames, 50), con una pasada de cpptraj (autoimage y solo lo que el build montó de la
estructura: la proteína, los ligandos y los iones de numbering.txt, sin agua, contraiones ni membrana) y la estructura
de partida del build delante (frame 0). En cada frame, PROPKA como lo corre el review y la protonación sobre el
modelo del build (sistema_job.protonar: pdb2pqr con PROPKA sin ligandos y PROPKA con los ligandos, con
propka_rapido.py si la PROPKA es la 3.5.1), los frames repartidos entre las CPUs del job (cada frame, dos procesos).

Por cada titulable: el estado que se montó (el nombre del residuo en la topología), el pKa de cada frame (el de con
ligandos en el bolsillo de un ligando montado, la regla del review. Si no, el de sin ligandos), su mediana, cuartiles,
mínimo y máximo, el % de frames cuyo pKa da el estado montado al pH del proyecto y un veredicto (protonacion.py):
holds, doubtful o contradicts. Se siguen (van primero) los del bolsillo de un ligando en la partida, los que el review
dio por dudosos y los puestos a mano. Los unidos a un metal y los CYX no se juzgan (su estado no sale del pKa).

Resultados en protonation_results/: summary.json (cada residuo con sus series), residues.csv (una fila por residuo),
pka_frames.csv (el pKa de cada frame) y, en plots_protonation/, el pKa de los seguidos frente al tiempo con el pH.
No cambia nada del proyecto: dice lo que ve.
"""

import argparse
import csv
import json
import math
import os
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from analisis import AnalisisAP, IONES_SOLVENTE
from utils import (run_cpptraj, netcdf_variables, indices_to_cpptraj_mask, guardar_meta, AYUDA_TRAMO, etiqueta_pdb,
                   numeracion_proyecto, top_num_atoms, carpeta_build, review_build, ligandos_top, metales_top,
                   cortes_cadena, requested_cpus_from_env, CAPS)
import utils  # noqa: E402  (utils.leer_json: este módulo tiene su leer_json)
import protonacion as pr
import topologia
import sistema_job as sj
import sistema_utils as su

parser = argparse.ArgumentParser(description="Protonation along the dynamics: PROPKA on frames of the production, "
                                             "against the protonation states that were built")
parser.add_argument("--range", "--tramo", dest="tramo", default="all", help=AYUDA_TRAMO + " (default: all)")
parser.add_argument("--stride", type=int, default=None,
                    help="One frame out of N of the chunks (default: the smallest that leaves --max-frames)")
parser.add_argument("--max-frames", type=int, default=pr.MAX_FRAMES, dest="max_frames",
                    help=f"Frames analysed at most when --stride is not given (0 = all, default: {pr.MAX_FRAMES})")
parser.add_argument("--ph", type=float, default=None, help="pH (default: the one of the review of the project)")
parser.add_argument("--pka-margin", type=float, default=None, dest="pka_margin",
                    help="A median pKa closer than this to the pH is doubtful (default: pka_margin of the review of "
                         f"the project, {pr.MARGEN:g} without it)")
args = parser.parse_args()
if args.stride is not None and args.stride < 1:
    print("- ERROR: --stride must be >= 1")
    sys.exit(1)

ap = AnalisisAP()

print(" ------------------------------------")
print("|  PROTONATION ALONG THE DYNAMICS    |")
print(" ------------------------------------")
print("")

MAX_PANELES = 12      # residuos por figura
COLUMNAS = 3


def leer_json(ruta):
    return utils.leer_json(ruta, {}, dict)


############### TOP Y PROYECTO ################

archivo_top = ap.busca_top_original()
print(f"- Topology: {archivo_top}")
T = topologia.Top(archivo_top)
etiquetas = T.residuos
natom = top_num_atoms(archivo_top)
numeracion = numeracion_proyecto()
build = carpeta_build()
sistema = (utils.leer_sistema(build) or {}) if build else {}
ruta_review = review_build()
revision = (utils.leer_review(os.path.dirname(ruta_review)) or {}) if ruta_review else {}
# el review con el que se montó (system.json "review"): otro review.json en la carpeta (de otro PDB) no cuenta
del_build = sistema.get("review") or {}
if revision and del_build.get("sha256_pdb") != revision.get("sha256_pdb"):
    revision = {}


def del_proyecto(clave_review, clave_conf, defecto):
    """Un valor del review con el que se montó, de su review.json, de la configuración que leyó el build o el de
    siempre"""
    for origen, clave in ((del_build, clave_review), (revision, clave_review),
                          ((sistema.get("conf_leida") or {}).get("general") or {}, clave_conf)):
        if origen.get(clave) not in (None, ""):
            return origen[clave]
    return defecto


ph = float(args.ph if args.ph is not None else del_proyecto("ph", "ph", su.DEFECTOS["ph"]))
margen = float(args.pka_margin if args.pka_margin is not None
               else del_proyecto("margen_pka", "pka_margin", pr.MARGEN))
metodo = del_proyecto("protonacion", "protonation", "pdb2pqr")
if metodo not in ("pdb2pqr", "propka"):  # protonation = none: el review no predijo nada. Aquí, como por defecto
    metodo = "pdb2pqr"
# la regla del pKa del review: con REGLA_PKA (y sin review, la de ahora), el bolsillo de un ligando montado toma el
# estado del pKa con ligandos. Un review de antes de esa regla decidió con el de sin ligandos
regla = revision.get("regla_pka") if revision else sj.REGLA_PKA
if margen <= 0:
    print("- ERROR: --pka-margin must be > 0")
    sys.exit(1)

if metodo == "pdb2pqr" and not (sj.ejecutable("pdb2pqr30") or sj.ejecutable("pdb2pqr")):
    print("- ERROR: pdb2pqr is not in the environment of the job (the mol environment of makep system review: pip "
          "install pdb2pqr propka)")
    sys.exit(1)
if not sj.ejecutable("propka3"):
    print("- ERROR: propka3 is not in the environment of the job (the mol environment of makep system review: pip "
          "install pdb2pqr propka)")
    sys.exit(1)
versiones = sj.versiones(*(("pdb2pqr", "propka") if metodo == "pdb2pqr" else ("propka",)))
orden_rapida = sj.con_propka_rapido("propka3", sj.ejecutable("propka3"))
rapido = False
if len(orden_rapida) == 3:
    try:
        rapido = subprocess.run(orden_rapida[:2] + ["--check"], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                                timeout=300).returncode == 0
    except (OSError, subprocess.SubprocessError):
        rapido = False
print(f"- pH {ph:g}, doubtful within {margen:g} of the pH. PROPKA {versiones.get('propka', '?')}"
      + (f" with pdb2pqr {versiones.get('pdb2pqr', '?')}" if metodo == "pdb2pqr" else " (with the ligands only)")
      + (", with propka_rapido.py (the same numbers, faster)" if rapido else "")
      + (f". Review of {os.path.basename(str(revision.get('pdb')))}" if revision else
         ". No review of this build: the pH and the margin are the default ones unless given"))

# Lo que ve PROPKA: lo que el build montó de la estructura (numbering.txt). Sin build, la proteína, los ligandos y los
# metales del top, con el número del top
if numeracion:
    claves = pr.claves_soluto(etiquetas, numeracion)
    otros = sum(1 for r, x in numeracion.items() if r <= len(etiquetas) and x[1] != etiquetas[r - 1])
    if otros:
        print(f"- Warning: {otros} residues of numbering.txt do not have that name in {archivo_top} (another build?): "
              "left out")
else:
    proteina = [r for r in ap.proteina(etiquetas, archivo_top) if etiquetas[r - 1] not in CAPS]
    cortes = set(cortes_cadena(archivo_top, proteina))
    claves, letra = {}, 0
    for r in proteina:
        letra += r in cortes
        claves[r] = f"{su.LETRAS_CADENA[letra % len(su.LETRAS_CADENA)]}:{r}"
    for r, _ in ligandos_top(etiquetas, ap.AMINO_ACIDS, ap.RES_TO_AVOID, ap.MEMBRANE_RESIDUES, IONES_SOLVENTE,
                             archivo_top):
        claves[r] = f"A:{r}"
    for m in metales_top(archivo_top):
        if m[2] not in IONES_SOLVENTE:
            claves.setdefault(m[1], f"A:{m[1]}")
    print("- No numbering.txt of a build of makep: the protein, the ligands and the metals of the topology, with "
          "its residue numbers")
if not claves:
    print(f"- ERROR: nothing to give to PROPKA in {archivo_top}")
    sys.exit(1)
entran = np.array([i for r in sorted(claves) for i in range(T.primeros[r - 1], T.primeros[r])])
nombres_top = {r: [T.nombres[i].strip() for i in range(T.primeros[r - 1], T.primeros[r])] for r in claves}
titulables = {}  # residuo del top: (base, estado montado)
for r in sorted(claves):
    em = pr.estado_montado(etiquetas[r - 1], nombres_top[r])
    if em and len(nombres_top[r]) > 1:
        titulables[r] = em
if not titulables:
    print(f"- ERROR: there are no titratable residues (Asp, Glu, His, Lys, Cys, Tyr, Arg) in {archivo_top}")
    sys.exit(1)
print(f"- {len(claves)} residues for PROPKA ({len(entran)} atoms), {len(titulables)} of them titratable")

############### TROZOS, TRAMO Y PARTIDA ################

trozos, total, inicio, fin, stride, lecturas, globales, ns_frame = ap.tramo_trozos(args.tramo, args.stride,
                                                                                    args.max_frames)
partida, minimizada = ap.referencias_build(natom)
referencia = partida or minimizada
if referencia:
    print(f"- Start (frame 0): {os.path.relpath(referencia)} (" + ("the build: crystal or model" if partida else
                                                   "the minimized structure: there is no start of the build") + ")")
else:
    print("- Warning: no starting structure of the build nor minimized one with the atoms of the topology: the "
          "pockets of the ligands are those of the first frame analysed")

scratch = os.path.join(ap.scratch_dir, pr.RESULTADOS)
plots = os.path.join(ap.scratch_dir, pr.PLOTS)
tmp = os.path.join(scratch, "tmp")
os.makedirs(tmp, exist_ok=True)
os.makedirs(plots, exist_ok=True)

lineas = [f"parm {archivo_top}"] + ([f"trajin {referencia}"] if referencia else [])
for trozo, a, b, _ in lecturas:
    lineas.append(f"trajin {trozo} {a} {b} {stride}")
# autoimage antes de recortar: el ligando y las otras cadenas, en la imagen más cercana (PROPKA no sabe de la caja)
lineas += [ap.get_autoimage_cmd(archivo_top), f"strip !(:{indices_to_cpptraj_mask(sorted(claves))})",
           f"trajout {tmp}/soluto.nc netcdf", "run", "quit"]
entrada = os.path.join(tmp, "protonation.in")
with open(entrada, "w") as f:
    f.write("\n".join(lineas) + "\n")
print("- cpptraj on the chunks...")
run_cpptraj(entrada, os.path.join(tmp, "protonation.out"))
if not os.path.exists(os.path.join(tmp, "soluto.nc")):
    print(f"- ERROR: cpptraj did not write the frames (see {tmp}/protonation.out)")
    sys.exit(1)
xyz = np.asarray(netcdf_variables(os.path.join(tmp, "soluto.nc"))["coordinates"], dtype=float)
n_ref = 1 if referencia else 0
if xyz.shape[1] != len(entran) or xyz.shape[0] != len(globales) + n_ref:
    print(f"- ERROR: cpptraj wrote {xyz.shape[0]} frames of {xyz.shape[1]} atoms ({len(globales) + n_ref} of "
          f"{len(entran)} expected)")
    sys.exit(1)
n_md = len(globales)
tiempos = [round(g * ns_frame, 6) for g in globales] if ns_frame else [float(g) for g in globales]


def modelo(k):
    """Los residuos del frame k de xyz como los lee el review (un aditivo montado es un ligando más, como en el
    build)"""
    completo = np.full((natom, 3), np.nan)
    completo[entran] = xyz[k]
    return sj.aditivos_como_ligandos(pr.residuos_modelo(claves, etiquetas, T.primeros, T.nombres, T.z, completo))


############### PROPKA EN CADA FRAME ################


def calcular(k):
    """PROPKA sobre el frame k de xyz -> ({clave: (pKa, pKa con ligandos, estado de pdb2pqr)} o None, por qué no,
    avisos, segundos)"""
    carpeta = os.path.join(tmp, f"frame_{k}")
    os.makedirs(carpeta, exist_ok=True)
    t0 = time.time()
    try:
        estados, avisos = sj.protonar(modelo(k), metodo, ph, carpeta)
    except (SystemExit, OSError, ValueError) as error:  # una estructura rota: se dice y se sigue con las demás
        texto = [x for x in str(error).strip().splitlines() if x.strip()]
        return None, (texto[-1].strip()[:200] if texto else type(error).__name__), [], time.time() - t0
    finally:
        shutil.rmtree(carpeta, ignore_errors=True)
    res = {clave: (d["pka"], d["pka_ligando"], d["estado"]) for clave, d in estados.items()}
    if not any(v[0] is not None for v in res.values()):
        return None, "PROPKA gave no pKa", avisos, time.time() - t0
    return res, None, avisos, time.time() - t0


cpus = requested_cpus_from_env()
hilos = max(1, cpus // 2) if metodo == "pdb2pqr" else cpus  # cada frame lanza pdb2pqr y propka3 a la vez
print(f"- PROPKA on {n_md} frames" + (" and the start" if n_ref else "") + f", {hilos} at a time ({cpus} CPUs)...")
horas = pr.horas_estimadas(n_md + n_ref, len(claves), hilos)
if horas > pr.HORAS_AVISO:
    # con --max-frames 0 o un --stride pequeño no se decía: 200 000 frames eran unas 33 h con un --time de 2 h
    print(f"- Warning: about {horas:.1f} h of PROPKA ({n_md + n_ref} frames of {len(claves)} residues, {hilos} at a "
          f"time). The job asks for {pr.HORAS_AVISO:g} h by default: give a larger --time, or fewer frames "
          "(--max-frames, --stride)")
t_inicio = time.time()
with ThreadPoolExecutor(max_workers=hilos) as pool:
    calculos = list(pool.map(calcular, range(xyz.shape[0])))
pared = time.time() - t_inicio
por_frame = sum(c[3] for c in calculos) / len(calculos)
print(f"  {pared:.0f} s in all, {por_frame:.1f} s per frame")

de_partida = calculos[0] if n_ref else (None, None, [], 0.0)
md = calculos[n_ref:]
fallidos = [{"frame": g, "motivo": c[1]} for g, c in zip(globales, md) if c[0] is None]
sin_ligandos = [g for g, c in zip(globales, md) if c[0] is not None
                and any("with the ligands failed" in a or "no pKa with the ligands" in a for a in c[2])]
if n_ref and de_partida[0] is None:
    print(f"- Warning: PROPKA failed on the start ({de_partida[1]}): no pKa of the start")
if fallidos:
    print(f"- WARNING: PROPKA could not run on {len(fallidos)} of the {n_md} frames, which are left out: "
          + ", ".join(f"frame {x['frame']} ({x['motivo']})" for x in fallidos[:10])
          + (f" and {len(fallidos) - 10} more" if len(fallidos) > 10 else ""))
if sin_ligandos:
    print(f"- WARNING: PROPKA with the ligands failed on {len(sin_ligandos)} frames (no pKa with ligands there): "
          + ", ".join(str(g) for g in sin_ligandos[:20]) + (" ..." if len(sin_ligandos) > 20 else ""))
buenos = [(g, t, c[0]) for g, t, c in zip(globales, tiempos, md) if c[0] is not None]
if not buenos:
    print("- ERROR: PROPKA could not run on any frame")
    sys.exit(1)

############### QUÉ RESIDUOS SE SIGUEN (EN LA PARTIDA) ################

lista0 = modelo(0)
por_clave = {r["clave"]: r for r in lista0}
# con las reglas del review: fuera los unidos a un metal (su estado lo da el metal) y los CYX
fuera = {}
for clave, ats in su.unidos_a_metal(lista0).items():
    r = por_clave.get(clave)
    if r and r["tipo"] == "proteina" and (su.estado_coordinado(r["resn"], set(ats)) or {"ND1", "NE2"} <= set(ats)):
        fuera[clave] = "bound to " + ", ".join(sorted({x[:1] + x[1:].lower() for x in ats.values()}))
for r, (base, estado) in titulables.items():
    if estado == "CYX":
        fuera[claves[r]] = "disulfide"
# el bolsillo de los ligandos montados (sistema_job.residuos_por_ligandos: a BOLSILLO de un ligando sin metal, con
# los dos pKa, ni unido a un metal ni junto a un cluster), con los pKa del primer cálculo que haya salido
estados0 = de_partida[0] or buenos[0][2]
prot0 = {clave: {"base": su.BASE.get(por_clave[clave]["resn"], por_clave[clave]["resn"]), "estado": v[2],
                 "pka": v[0], "pka_ligando": v[1]} for clave, v in estados0.items() if clave in por_clave}
en_bolsillo = sj.residuos_por_ligandos(lista0, prot0, set(fuera))
bolsillo = {}
ligandos = [r for r in lista0 if r["tipo"] == "ligando"]
for lig in ligandos:
    if su.metales_de(lig):
        continue
    for r in su.cercanos(lista0, lig, sj.BOLSILLO):
        if r["clave"] in en_bolsillo:
            bolsillo.setdefault(r["clave"], []).append(f"{lig['resn']} {lig['clave']}")
# de qué pKa sale el estado: del de con ligandos en ese bolsillo si el review se hizo con esa regla (con propka solo
# hay uno: el de con ligandos)
por_ligandos = set(bolsillo) if regla == sj.REGLA_PKA and metodo == "pdb2pqr" else set()
pka_review = revision.get("pka") or {}
# (dudosos para el review: con su pH y su margen, no con los de --ph y --pka-margin)
dudosos = set(pr.dudosos_review(pka_review, float(del_proyecto("ph", "ph", ph)),
                                float(del_proyecto("margen_pka", "pka_margin", margen)), por_ligandos))
puestos = set(pr.a_mano(sistema)) if sistema else set()
claves_tit = [claves[r] for r in titulables]
seguidos = pr.seguidos([k for k in claves_tit if k not in fuera], bolsillo, dudosos, puestos)

############### RESUMEN POR RESIDUO ################

residuos = []
for r, (base, estado) in titulables.items():
    clave = claves[r]
    con_h = pr.protonado(base, estado)
    usa = "pka_ligandos" if clave in por_ligandos else "pka"
    serie = [c.get(clave, (None, None, None))[0] for _, _, c in buenos]
    serie_lig = [c.get(clave, (None, None, None))[1] for _, _, c in buenos]
    modelos = {}
    for _, _, c in buenos:
        e_m = c.get(clave, (None, None, None))[2]
        if e_m:
            modelos[e_m] = modelos.get(e_m, 0) + 1
    usada = serie_lig if usa == "pka_ligandos" else serie
    if usa == "pka_ligandos" and not any(v is not None for v in usada):  # PROPKA con ligandos no salió en ninguno
        usa, usada = "pka", serie
    resumen = pr.resumen_pka(usada, ph, con_h, margen)
    p0 = (de_partida[0] or {}).get(clave, (None, None, None))
    rev = pr.leer_pka_review(pka_review.get(clave))
    x = {"clave": clave if numeracion else None, "residuo": r,
         "etiqueta": etiqueta_pdb(etiquetas[r - 1], r, numeracion),
         "base": base, "montado": estado, "protonado": con_h, "seguido": seguidos.get(clave),
         "fuera": fuera.get(clave), "usa": usa, "pka_review": rev[0], "pka_ligandos_review": rev[1],
         "partida": {"pka": p0[0], "pka_ligandos": p0[1]} if n_ref and de_partida[0] else None,
         "pka": [None if v is None else round(v, 2) for v in serie],
         "pka_ligandos": [None if v is None else round(v, 2) for v in serie_lig], "estados_modelo": modelos}
    x.update(resumen)
    x["a_favor"] = round(pr.a_favor(resumen["mediana"], ph, con_h), 2) if resumen["n"] else None
    if x["fuera"]:
        x["veredicto"] = None  # su estado no sale del pKa: se da, no se juzga
    if base in pr.SOLO_UN_ESTADO:
        x["sin_otro_estado"] = True  # Amber no tiene TYM ni ARN
    residuos.append(x)
residuos = pr.orden_informe(residuos)
de_seguidos = [x for x in residuos if x["seguido"]]
cuenta = {v: sum(1 for x in residuos if x["veredicto"] == v) for v in pr.VEREDICTOS}
cuenta_seg = {v: sum(1 for x in de_seguidos if x["veredicto"] == v) for v in pr.VEREDICTOS}


def texto_pka(x):
    if not x["n"]:
        return "no pKa"
    return (f"median pKa {x['mediana']:.1f} (quartiles {x['q1']:.1f} to {x['q3']:.1f}, {x['min']:.1f} to "
            f"{x['max']:.1f}), {x['a_favor_pct']:.0f} % of the frames for {x['montado']}")


print(f"- {len(de_seguidos)} residues followed (in the pocket of a ligand in the start, doubtful in the review or "
      "set by hand)" + (":" if de_seguidos else ""))
for x in de_seguidos:
    print(f"  - {x['etiqueta']} ({pr.texto_seguido(x['seguido'])}): {texto_pka(x)}"
          + (" with the ligands" if x["usa"] == "pka_ligandos" else "")
          + (f". {x['veredicto'].upper()}" if x["veredicto"] else ""))
otros_mal = [x for x in residuos if not x["seguido"] and x["veredicto"] in (pr.CONTRADICE, pr.DUDOSO)]
if otros_mal:
    print(f"- The other {len(residuos) - len(de_seguidos)} titratable residues: "
          f"{sum(1 for x in otros_mal if x['veredicto'] == pr.CONTRADICE)} contradict, "
          f"{sum(1 for x in otros_mal if x['veredicto'] == pr.DUDOSO)} doubtful:")
    for x in otros_mal[:30]:
        print(f"  - {x['etiqueta']}: {texto_pka(x)}. {x['veredicto'].upper()}")
    if len(otros_mal) > 30:
        print(f"  ... and {len(otros_mal) - 30} more (residues.csv)")
print(f"- Verdicts of the {sum(cuenta.values())} residues judged: {cuenta[pr.SOSTIENE]} hold, {cuenta[pr.DUDOSO]} "
      f"doubtful, {cuenta[pr.CONTRADICE]} contradict the state that was built")

############### RESULTADOS ################

resumen_json = {
    "ph": ph, "margen": margen, "metodo": metodo, "versiones": versiones, "propka_rapido": rapido,
    "regla_pka": regla, "bolsillo": sj.BOLSILLO, "review": bool(revision), "numeracion": bool(numeracion),
    "partida": os.path.relpath(referencia) if referencia else None,
    "partida_es": ("start" if partida else "minimized") if referencia else None,
    "frames": [g for g, _, _ in buenos], "tiempos_ns": [t for _, t, _ in buenos], "stride": stride,
    "frames_pedidos": n_md, "fallidos": fallidos, "sin_ligandos": sin_ligandos,
    "ligandos": [f"{lig['resn']} {lig['clave']}" for lig in ligandos],
    "veredictos": cuenta, "veredictos_seguidos": cuenta_seg, "segundos_por_frame": round(por_frame, 2),
    "residuos": residuos}
with open(os.path.join(scratch, "summary.json"), "w") as f:
    json.dump(resumen_json, f, indent=1)
with open(os.path.join(scratch, "residues.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["residue", "topology_residue", "built", "followed", "pka_used", "pH", "review_pKa", "start_pKa",
                "frames", "median_pKa", "q1", "q3", "min", "max", "pct_frames_for_built", "verdict", "note"])
    for x in residuos:
        con_lig = x["usa"] == "pka_ligandos"
        p0 = (x["partida"] or {}).get(x["usa"])
        w.writerow([x["etiqueta"], x["residuo"], x["montado"], pr.texto_seguido(x["seguido"] or {}),
                    "with ligands" if con_lig else "without ligands", f"{ph:g}",
                    x["pka_ligandos_review" if con_lig else "pka_review"], "" if p0 is None else f"{p0:.2f}",
                    x["n"], x.get("mediana", ""), x.get("q1", ""), x.get("q3", ""), x.get("min", ""),
                    x.get("max", ""), x.get("a_favor_pct", ""), x["veredicto"] or "",
                    x["fuera"] or ("Amber has no other state" if x.get("sin_otro_estado") else "")])
with open(os.path.join(scratch, "pka_frames.csv"), "w", newline="") as f:
    w = csv.writer(f)
    con_datos = [x for x in residuos if x["n"]]
    w.writerow(["frame", "time_ns"] + [x["etiqueta"] for x in con_datos])
    for k, (g, t, _) in enumerate(buenos):
        w.writerow([g, f"{t:g}"] + ["" if x[x["usa"]][k] is None else x[x["usa"]][k] for x in con_datos])

# La figura: un panel por residuo seguido, su pKa frente al tiempo con el pH y la banda dudosa
dibujar = [x for x in de_seguidos if x["n"]]
try:
    import estilo
except ImportError as error:  # el entorno del review sin matplotlib: los números están, la figura no
    estilo = None
    print(f"- Warning: no figure ({error})")
if estilo and dibujar:
    estilo.aplicar()
    t_buenos = [t for _, t, _ in buenos]
    for hoja in range(0, len(dibujar), MAX_PANELES):
        grupo = dibujar[hoja:hoja + MAX_PANELES]
        filas = math.ceil(len(grupo) / COLUMNAS)
        fig, ejes = estilo.figura(estilo.DOS_COLUMNAS, 1.55 * filas + 0.5, nrows=filas, ncols=COLUMNAS, sharex=True,
                                  squeeze=False)
        for n, ax in enumerate(ejes.ravel()):
            if n >= len(grupo):
                ax.set_visible(False)
                continue
            x = grupo[n]
            puntos = [(t, v) for t, v in zip(t_buenos, x[x["usa"]]) if v is not None]
            ax.axhspan(ph - margen, ph + margen, color=estilo.GRIS_CLARO, alpha=0.3, linewidth=0, zorder=0)
            estilo.linea_referencia(ax, ph)
            ax.plot([p[0] for p in puntos], [p[1] for p in puntos], color=estilo.color(0), linewidth=0.8,
                    marker="o", markersize=2)
            p0 = (x["partida"] or {}).get(x["usa"])
            if p0 is not None:  # el de la estructura de partida, a la izquierda
                ax.plot([t_buenos[0]], [p0], marker="D", markersize=3.5, markerfacecolor="none",
                        markeredgecolor=estilo.color(1), linestyle="none", clip_on=False)
            estilo.rotulo(ax, f"{x['etiqueta']}: {x['veredicto'] or 'not judged'}")
            if n % COLUMNAS == 0:
                ax.set_ylabel("pKa")
            if n + COLUMNAS >= len(grupo):
                ax.tick_params(labelbottom=True)
                estilo.eje_tiempo(ax)
        estilo.guardar(fig, os.path.join(plots, "pka_followed" + (f"_{hoja // MAX_PANELES + 1}" if hoja else "")))

for fichero in os.listdir(tmp):
    ruta = os.path.join(tmp, fichero)
    shutil.rmtree(ruta, ignore_errors=True) if os.path.isdir(ruta) else os.remove(ruta)
os.rmdir(tmp)

descripcion = f"{len(trozos)} chunks ({trozos[0]} ... {trozos[-1]})" if len(trozos) > 1 else trozos[0]
guardar_meta(scratch, "protonation", descripcion, inicio, fin, stride, ns_frame,
             {"tramo": args.tramo, "ph": ph, "margen": margen, "metodo": metodo, "versiones": versiones,
              "regla_pka": regla, "bolsillo": sj.BOLSILLO, "frames_propka": len(buenos), "fallidos": len(fallidos),
              "seguidos": [x["etiqueta"] for x in de_seguidos], "titulables": len(residuos),
              "con_ligandos": sorted(x["etiqueta"] for x in residuos if x["usa"] == "pka_ligandos")},
             frames_trayectoria=total)

print(f"- Results in {pr.RESULTADOS}/ (summary.json, residues.csv, pka_frames.csv) and plots in {pr.PLOTS}/")
print("")
print("THE ANALYSIS HAS FINISHED")
ap.log_elapsed()
