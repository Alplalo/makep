# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
El agua de la proteína (`makep submit-hydration`): la densidad del agua alrededor y dentro de la proteína, los sitios
donde se sienta y cuánto se queda en ellos la misma agua (hidratacion.py): la densidad y los sitios con su ocupación, su
dispersión, sus aguas vecinas y lo que tienen alrededor, y su residencia (τ con sus cotas, las aguas distintas y la
clase); el interior, los canales, la red de saltos entre los sitios y las visitas a los canales.

El agua sale de los trozos de la producción (agua_md: fulltraj la quita de la completa), todos sus frames por
defecto (la residencia necesita el intervalo de verdad), cada uno en el marco de la completa: la rejilla es la
global de los bolsillos (0,5 Å). Una pasada por los frames, en procesos: las cuentas y los eventos (qué agua en qué
punto de la región, al scratch); la residencia sale de los eventos sin volver a leer la trayectoria. Resultados en
hydration_results/: water_density.dx (la densidad frente a la del agua de referencia), water_sites.pdb (un O por
sitio: la ocupación en su columna, log10 de la residencia en la del factor B y la clase en el nombre del residuo),
reference.pdb (el primer frame), water_map.json (el mapa a 1 Å para el visor del report), hydration.pml (para
PyMOL), summary.json y los metadatos.
"""

import argparse
import json
import math
import multiprocessing
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import agua_md
import canales_agua as ca
import hidratacion as hd
import motor_bolsillos as mb
from analisis import AnalisisAP, DEFAULT_STRIP_MASK, MEMBRANE_RESIDUES
from utils import (AYUDA_TRAMO, con_membrana, etiqueta_pdb, guardar_meta, netcdf_variables,
                   soltar_cpus,
                   numeracion_proyecto, numeros_atomicos, primer_atomo_residuos, requested_cpus_from_env,
                   run_cpptraj, _seccion_top, leer_atomos)
from agua_comun import pml_estilo_agua, texto_residencia

parser = argparse.ArgumentParser(description="The water of the protein: its density, the sites where it sits and how "
                                             "long the same water stays in them")
parser.add_argument("--range", "--tramo", dest="tramo", default="all", help=AYUDA_TRAMO + " (default: all)")
parser.add_argument("--stride", type=int, default=1,
                    help="One frame out of N of the chunks of the production (default: 1, every frame: the "
                         "residence of the waters needs the real time between frames)")
args = parser.parse_args()
if args.stride < 1:
    print("- ERROR: --stride must be >= 1")
    sys.exit(1)

ap = AnalisisAP()
print(" -------------------------")
print("|  HYDRATION              |")
print(" -------------------------")
print("")

RESULTADOS = "hydration_results"
MUESTRA_REGION = 200         # frames de los que sale la región (los átomos pesados de la proteína en cualquiera)
MUESTRA_CONTACTOS = 500      # frames de los que salen los átomos alrededor de cada sitio
MUESTRA_INTERIOR = 100       # frames en que se mira el interior con las máscaras del motor de bolsillos (fase 3)
MAX_SECAS = 50               # las cavidades secas que van en summary.json, como mucho (las más grandes)
T0 = time.time()


def reloj():
    """El tiempo desde que empezó el job, para el log de cada paso ([m:ss]): dice qué paso tarda (en BPTI, sin los
    trozos en la caché del nodo, la lectura del NFS triplicaba el tiempo)"""
    s = int(time.time() - T0)
    return f" [{s // 60}:{s % 60:02d}]"

############### TOP, TRAMO Y AGUA ################

archivo_top = ap.busca_top_fulltraj(DEFAULT_STRIP_MASK)
etiquetas_res = ap.leer_top(archivo_top)
_, ligandos, nombres_lig, nombres, proteina = ap.clasificar_residuos(etiquetas_res, ranges=[], top=archivo_top)
if not proteina:
    print("- No protein residues found.")
    sys.exit(1)
primeros = primer_atomo_residuos(archivo_top)
z_atomo = numeros_atomicos(archivo_top)
nombres_at = _seccion_top(archivo_top, "ATOM_NAME", 4)
numeracion = numeracion_proyecto()
archivo_full = ap.busca_fulltraj()
n_total, inicio, fin, tiempo_por_frame = ap.tramo_completa(archivo_full, args.tramo)
frames = list(range(inicio, fin + 1, args.stride))
dt_ps = tiempo_por_frame * 1000.0 * args.stride
print(f"- {archivo_full}: {n_total} frames. Range {args.tramo}: frames {inicio}-{fin}, one out of {args.stride} "
      f"({len(frames)} frames, {dt_ps:g} ps between them)")

originales = [f for f in ap.busca_top() if not ap.es_top_stripeado(f)]
if not originales:
    print("- ERROR: no topology with the water (the one of the production)")
    sys.exit(1)
agua, motivo = agua_md.preparar(originales[0], archivo_top, os.path.splitext(archivo_full)[0] + ".json", frames,
                                proteina, nombres)
if agua is None:
    print(f"- ERROR: no water: {motivo}")
    sys.exit(1)
puntos_agua = sorted({int(agua["primeros"][r + 1] - agua["primeros"][r]) for r in agua["o_id"][:50]})
print(f"- {len(agua['o'])} waters ({'/'.join(str(x) for x in puntos_agua)} points per water) and {len(agua['ion'])} "
      f"ions of {agua['top']}, from the chunks of the production fitted to the full trajectory")
if agua.get("mapa"):
    print(f"- No {os.path.splitext(archivo_full)[0]}.json of fulltraj (the full trajectory was not made by makep): the "
          f"chunks matched to its frames in the order fulltraj joins them, checked on {agua_md.MUESTRA_MAPA} frames "
          "(they fit, and it is aligned on the protein)")

coords = netcdf_variables(archivo_full)["coordinates"]
pesados_prot = np.array([a for r in proteina for a in range(primeros[r - 1], primeros[r]) if z_atomo[a] > 1])
pesados_lig = np.array([a for r in ligandos for a in range(primeros[r - 1], primeros[r]) if z_atomo[a] > 1], int)
# los lípidos de una membrana (no son ligandos): la capa de referencia, lejos de ellos también
lipidos = [r for r, n in nombres.items() if n in MEMBRANE_RESIDUES] \
    if con_membrana(list(nombres.values()), MEMBRANE_RESIDUES) else []
pesados_lipidos = np.array([a for r in lipidos for a in range(primeros[r - 1], primeros[r]) if z_atomo[a] > 1], int)

############### LA REGIÓN Y LA REJILLA ################

muestra = frames[::max(1, math.ceil(len(frames) / MUESTRA_REGION))]
otros_soluto = np.concatenate([pesados_lig, pesados_lipidos]).astype(int)
# cada frame de la muestra, una lectura del tramo de átomos que cubre la proteína, el resto del soluto y los Cα
leidos = [leer_atomos(coords, g - 1, pesados_prot, otros_soluto, agua["ca_full"]) for g in muestra]
centros = np.concatenate([p for p, _, _ in leidos])
origen, paso, forma = mb.rejilla(centros.min(axis=0), centros.max(axis=0), margen=hd.CAPA_REFERENCIA[1] + 1.0)
otros = np.concatenate([o for _, o, _ in leidos]) if len(otros_soluto) else None
region, capa = hd.region_y_capa(centros, origen, paso, forma, otros=otros)
# la capa de referencia, dentro de la esfera inscrita en la celda más pequeña (alrededor del centro de los Cα: el de
# la imagen del agua) con un margen: fuera, un vóxel de la capa sale medio vacío según cómo gire la proteína
from huella import matriz_celda
radios_celda = []
for i in range(0, len(frames), max(1, math.ceil(len(frames) / MUESTRA_REGION))):
    fichero, k = agua["trozo"][i]
    v = netcdf_variables(fichero)
    if "cell_lengths" in v:
        celda = matriz_celda(v["cell_lengths"][k], v["cell_angles"][k])
        if celda is not None:
            radios_celda.append(hd.radio_inscrito(celda))
centro_ca = np.mean([c.mean(axis=0) for _, _, c in leidos], axis=0)
del leidos
radio_celda = min(radios_celda) if radios_celda else None
if radio_celda is not None:
    idx_c = np.argwhere(capa)
    lejos = np.linalg.norm(origen + idx_c * paso - centro_ca, axis=1) > radio_celda - hd.MARGEN_CELDA
    capa[tuple(idx_c[lejos].T)] = False
num_r, nodos_r = hd.numeracion(region)
num_c, nodos_c = hd.numeracion(capa)
voxel = float(np.prod(paso))
# cada imagen de cada agua que cae en la esfera que contiene la región cuenta (agua_md.frame): la densidad
# periódica; con el radio de cada frame se quedaba corta donde la proteína se mueve
pos_r = origen + np.column_stack(np.unravel_index(nodos_r, forma)) * paso
agua["esfera"] = (centro_ca, float(np.linalg.norm(pos_r - centro_ca, axis=1).max() + np.linalg.norm(paso) / 2))
del pos_r
print(f"- Region: within {hd.REGION:g} Å of the protein in {len(muestra)} frames, {len(nodos_r) * voxel / 1000:.0f} "
      f"nm³ ({len(nodos_r)} points of {paso[0]:g} Å). Reference: the water {hd.CAPA_REFERENCIA[0]:g}-"
      f"{hd.CAPA_REFERENCIA[1]:g} Å from it" + (f" and more than {hd.CAPA_REFERENCIA[0]:g} Å from the "
      + " and the ".join(x for x, n in (("ligands", len(pesados_lig)), ("lipids", len(pesados_lipidos))) if n)
      if len(otros_soluto) else "") + f". Every periodic image of a water within {agua['esfera'][1]:.1f} Å of the "
      "centre of the protein counts")

############### LA PASADA POR LOS FRAMES ################

# cada parte, unos frames seguidos: sus eventos (qué agua cae en qué vóxel de la región en cada frame, para la
# residencia) van a su fichero del scratch, que no se copia
trabajo = os.path.join(ap.scratch_dir, "hydration_work")
os.makedirs(trabajo, exist_ok=True)
cpus = requested_cpus_from_env()
items = [(i, g - 1) + tuple(agua["trozo"][i]) for i, g in enumerate(frames)]
k_partes = max(1, min(cpus, len(items)))
cortes = np.linspace(0, len(items), k_partes + 1).astype(int)
tareas = [(archivo_full, items[a:b], agua, agua["ca_full"], origen, paso, forma, num_r, len(nodos_r), num_c,
           len(nodos_c), os.path.join(trabajo, f"events_{j}"))
          for j, (a, b) in enumerate(zip(cortes[:-1], cortes[1:])) if b > a]
print(f"- Reading the water of {len(items)} frames in {len(tareas)} part{'s' if len(tareas) > 1 else ''} with "
      f"{cpus} CPUs...")
total, eventos = None, []
# cada proceso, con las CPUs del job (soltar_cpus: el BLAS de numpy los ataba a todos a la misma al arrancar)
with ProcessPoolExecutor(max_workers=len(tareas), mp_context=multiprocessing.get_context("fork"),
                         initializer=soltar_cpus) as ex:
    for hecho in ex.map(hd.contar_trozo, tareas):     # en el orden de las partes: el de los frames
        eventos.append(hecho["eventos"])
        if total is None:
            total = hecho
        else:
            for k in ("cuentas", "suma", "suma2", "capa", "frames", "sin_casar", "cpus_soltadas"):
                total[k] = total[k] + hecho[k]
            total["rmsd_max"] = max(total["rmsd_max"], hecho["rmsd_max"])
n_ok = int(total["frames"])
if total["cpus_soltadas"]:
    print(f"- Warning: the parts of the pass were bound to one CPU again {total['cpus_soltadas']} times while running "
          "(a library): set back each time")
print(f"- {sum(hd.bytes_eventos(x) for x in eventos) / 1e6:.3g} MB of events (which water in which point of the "
      "region in each frame) in the scratch, for the residence" + reloj())
if total["sin_casar"]:
    print(f"- Warning: {total['sin_casar']} frames without water (their chunk does not fit the full trajectory "
          f"within {agua_md.MAX_RMSD:g} Å)")
if not n_ok:
    print("- ERROR: no frame with water")
    sys.exit(1)

############### LA DENSIDAD, LOS SITIOS Y LO QUE TIENEN ALREDEDOR ################

capa3d_cuentas = np.zeros(int(np.prod(forma)), np.int64)
capa3d_cuentas[nodos_c] = total["capa"]
rho, vox_ref, o_ref, medida = hd.densidad_referencia(capa3d_cuentas.reshape(forma), capa, n_ok, paso)
del capa3d_cuentas
lejos_de = [x for x, n in (("ligands", len(pesados_lig)), ("lipids", len(pesados_lipidos))) if n]
donde = f"{hd.CAPA_REFERENCIA[0]:g}-{hd.CAPA_REFERENCIA[1]:g} Å from the protein" + (
    f" and more than {hd.CAPA_REFERENCIA[0]:g} Å from the " + " and the ".join(lejos_de) if lejos_de else "")
print(f"- Reference density of the water: {rho:.4f} per Å³ " + (
    f"(measured {donde}, {o_ref} oxygens)" if medida
    else f"(that of pure water: {o_ref} oxygens {donde} inside the periodic cell, fewer than "
         f"{hd.MIN_CUENTAS_REFERENCIA}: the box is tight)"))
# lo de la región, en la caja que la contiene (no la rejilla entera, que llega a la capa)
idx_r = np.column_stack(np.unravel_index(nodos_r, forma))
lo, hi = idx_r.min(axis=0), idx_r.max(axis=0) + 1
caja = tuple(hi - lo)
local = np.ravel_multi_index(tuple((idx_r - lo).T), caja)
cu3d = np.zeros(int(np.prod(caja)))
cu3d[local] = total["cuentas"]
cu3d = cu3d.reshape(caja)
su3d = np.zeros((int(np.prod(caja)), 3))
su3d[local] = total["suma"]
su3d = su3d.reshape(caja + (3,))
s2_3d = np.zeros(int(np.prod(caja)))
s2_3d[local] = total["suma2"]
s2_3d = s2_3d.reshape(caja)
origen_caja = origen + lo * paso
g = (cu3d / (n_ok * voxel * rho)).astype(np.float32)
sitios_hallados = hd.buscar_sitios(cu3d, su3d, n_ok, origen_caja, paso)
print(f"- {len(sitios_hallados)} hydration sites (a {hd.RADIO_SITIO:g} Å sphere with a water in "
      f">= {100 * hd.OCUPACION_SITIO:.0f} % of the frames, >= {hd.SEPARACION_SITIOS:g} Å apart)" + reloj())

# lo que tiene alrededor cada sitio: los átomos pesados de la proteína y de los ligandos en una muestra de frames
atomos_c = np.concatenate([pesados_prot, pesados_lig]).astype(int)
residuo_de = np.zeros(len(z_atomo), int)
for r in range(1, len(primeros)):
    residuo_de[primeros[r - 1]:primeros[r]] = r
muestra_c = frames[::max(1, math.ceil(len(frames) / MUESTRA_CONTACTOS))]
centros_s = np.array([c for _, c in sitios_hallados]).reshape(-1, 3)
cuenta_c, n_c = hd.contactos(centros_s, (leer_atomos(coords, f - 1, atomos_c) for f in muestra_c)) \
    if len(centros_s) else (np.zeros((0, len(atomos_c)), np.int32), 0)
polar_c = np.isin(np.array([z_atomo[a] for a in atomos_c]), (7, 8))


def etiqueta(r):
    return etiqueta_pdb(nombres[r], r, numeracion)


sitios = []
for k, (_, centro) in enumerate(sitios_hallados, start=1):
    e = hd.estadisticos_sitio(centro, cu3d, su3d, s2_3d, n_ok, origen_caja, paso)
    frac = cuenta_c[k - 1] / max(n_c, 1)
    res_frac = {}
    for j in np.flatnonzero(frac >= hd.MIN_CONTACTO):
        r = int(residuo_de[atomos_c[j]])
        res_frac[r] = max(res_frac.get(r, 0.0), float(frac[j]))
    polares = [{"atomo": nombres_at[atomos_c[j]].strip(), "residuo": etiqueta(int(residuo_de[atomos_c[j]])),
                "frecuencia": round(float(frac[j]), 3)}
               for j in np.flatnonzero(polar_c & (frac >= hd.MIN_CONTACTO))[np.argsort(-frac[polar_c & (
                   frac >= hd.MIN_CONTACTO)], kind="stable")]]
    sitios.append({"id": k, "centro": [round(float(x), 3) for x in centro],
                   "ocupacion": round(float(e["ocupacion"]), 3),
                   "densidad_max": round(float(e["cuentas_max"]) / (voxel * rho), 2),
                   "rmsf": round(e["rmsf"], 3) if e["rmsf"] is not None else None,
                   "b": round(float(e["b"]), 1) if e["b"] is not None else None,
                   "vecinas": round(float(e["vecinas"]), 2),
                   "polares": round(float((cuenta_c[k - 1][polar_c]).sum()) / max(n_c, 1), 2),
                   "contactos_polares": polares,
                   "residuos": [{"residuo": r, "nombre": nombres[r], "etiqueta": etiqueta(r), "frecuencia":
                                 round(f, 3)} for r, f in sorted(res_frac.items(), key=lambda x: (-x[1], x[0]))]})

############### EL INTERIOR Y LOS CANALES (fase 3, canales_agua.py) ################

# el interior: lo que es bolsillo para el motor de bolsillos (su sonda de 1,4 Å sí, la de 3 Å desde fuera no) en la
# mitad de los frames o más, con la proteína, los ligandos y los lípidos como pared; en la caja de la región con el
# margen del motor (su sonda grande tiene que caber fuera)
pared = np.array([a for r in sorted(set(proteina) | set(ligandos) | set(lipidos))
                  for a in range(primeros[r - 1], primeros[r])], int)
pared_de = [x for x, hay in (("protein", True), ("ligands", bool(ligandos)), ("lipids", bool(lipidos))) if hay]
radios_pared, sin_radio = mb.radios_de([z_atomo[a] for a in pared])
m = int(np.ceil(mb.MARGEN / float(np.min(paso))))
forma_int = tuple(int(x) for x in np.array(caja) + 2 * m)
origen_int = origen_caja - m * paso
muestra_i = [g - 1 for g in frames[::max(1, math.ceil(len(frames) / MUESTRA_INTERIOR))]]
partes_i = [list(p) for p in np.array_split(muestra_i, max(1, min(cpus, len(muestra_i)))) if len(p)]
print(f"- The interior: a pocket of the engine of pockets (reached by a probe of {mb.SONDA:g} Å and not by one of "
      f"{mb.SONDA_GRANDE:g} Å from outside) in >= {100 * ca.FRECUENCIA_INTERIOR:.0f} % of {len(muestra_i)} frames, "
      f"with the protein{', the ligands' if ligandos else ''}{' and the lipids' if lipidos else ''} as its wall"
      + (f" ({', '.join(sin_radio)} without a radius of Bondi: {mb.RADIO_DESCONOCIDO:g} Å)" if sin_radio else "")
      + "...")
dentro_i, fuera_i, n_i = np.zeros(forma_int, np.int64), np.zeros(forma_int, np.int64), 0
with ProcessPoolExecutor(max_workers=len(partes_i), mp_context=multiprocessing.get_context("fork"),
                         initializer=soltar_cpus) as ex:
    for d_i, f_i, k_i in ex.map(ca.interior_trozo, [(archivo_full, p, pared, radios_pared, origen_int, paso,
                                                     forma_int) for p in partes_i]):
        dentro_i += d_i
        fuera_i += f_i
        n_i += k_i
recorte = tuple(slice(m, m + c) for c in caja)
interior = dentro_i[recorte] >= ca.FRECUENCIA_INTERIOR * n_i
fuera = fuera_i[recorte] >= ca.FRECUENCIA_INTERIOR * n_i
del dentro_i, fuera_i
gs, espacio = ca.espacio_con_agua(g, paso)
# y el agua enterrada: el espacio con agua que la sonda de 3 Å no alcanza, aunque no quepa la de 1,4 Å (un
# agua con puentes de H está más cerca de la proteína: W122 de BPTI no era interior en ningún frame)
enterrada = ca.agua_enterrada(gs, fuera, paso) & ~interior
interior = interior | enterrada
# las cavidades y los canales: las regiones del interior que guardan de media >= MIN_AGUAS_CANAL aguas
etiqueta_canal, canales, secas = ca.canales(g, gs, interior, fuera, paso, rho)
print(f"- Interior: {interior.sum() * voxel:.0f} Å³ ({enterrada.sum() * voxel:.0f} of it buried water, too close to "
      f"the protein for the probe of {mb.SONDA:g} Å), {(interior & espacio).sum() * voxel:.0f} of it with water (a "
      f"density of {ca.G_ESPACIO:g} or more). {len(canales)} cavities or channels holding {ca.MIN_AGUAS_CANAL:g} "
      f"waters or more on average ({sum(1 for x in canales if x['abierto'])} open to the water outside, "
      f"{sum(x['aguas'] for x in canales):.1f} waters in all), {len(secas)} dry ones of {ca.MIN_VOL_SECA:g} Å³ or more"
      + reloj())
# el canal de cada vóxel de la región (su número, de 1 en adelante; -1, ninguno) y de cada sitio
canal_de = etiqueta_canal.ravel()[local].astype(np.int32)
canal_de[canal_de == 0] = -1
for x in sitios:
    nodo = np.rint((np.array(x["centro"]) - origen_caja) / paso).astype(int)
    dentro_caja = bool(np.all((nodo >= 0) & (nodo < np.array(caja))))
    x["canal"] = int(etiqueta_canal[tuple(nodo)]) if dentro_caja and etiqueta_canal[tuple(nodo)] else None

# la residencia, la red de saltos y las visitas a los canales (sin volver a leer la trayectoria): los eventos de cada
# parte, en su orden, por bloques de frames
zona, dist = hd.zonas([x["centro"] for x in sitios], nodos_r, origen, paso, forma)
acumulado, red, visitas = hd.Residencia(len(sitios)), ca.Red(len(sitios)), ca.Visitas(canal_de, zona)
for prefijo in eventos:
    for pos, v, w, n in hd.bloques_eventos(prefijo):
        ocupa = hd.ocupantes(v, w, n, zona, dist, len(sitios))
        acumulado.bloque(pos, ocupa)
        red.bloque(pos, ocupa)
        visitas.bloque(pos, v, w, n)
    hd.borrar_eventos(prefijo)
del zona, dist
for i, (x, r) in enumerate(zip(sitios, acumulado.resultado(dt_ps))):
    x["residencia"], x["_i"] = r, i
clases = {c: sum(1 for x in sitios if x["residencia"]["clase"] == c) for c in hd.CLASES}
duracion_ps = len(frames) * dt_ps
print(f"- Residence of the water in each site (the same water within {hd.RADIO_RESIDENCIA:g} Å of its centre in "
      f"consecutive frames, {dt_ps:g} ps apart): " + ", ".join(f"{n} {c}" for c, n in clases.items()) + reloj())
for aviso in hd.avisos_residencia(dt_ps, duracion_ps):
    print(f"- Warning: {aviso}")

# el orden (hd.orden_sitios): primero los sitios junto a la proteína, de la residencia más larga a la más corta y,
# con la misma, por ocupación; después los del agua de alrededor. Así se numeran, se escriben y se ven
sitios.sort(key=hd.orden_sitios)
id_de = {}                   # el índice de cada sitio en la red y las visitas -> su número
for k, x in enumerate(sitios, start=1):
    x["id"] = k
    id_de[x.pop("_i")] = k
# la red: los saltos entre sitios con su residencia resuelta (τ > Δt/3; los demás cuentan como el agua de
# alrededor), con su número; el 0, el agua de alrededor
resuelto = {i: id_de[i] for i in id_de if sitios[id_de[i] - 1]["residencia"]["tipo"] in ("=", ">")}
saltos = {}
for (a, b), n_saltos in red.resultado().items():
    clave = (resuelto.get(a, 0), resuelto.get(b, 0))
    if clave[0] != clave[1]:
        saltos[clave] = saltos.get(clave, 0) + n_saltos
aristas = [{"de": a, "a": b, "saltos": n_saltos, "por_ns": round(n_saltos / (duracion_ps / 1000.0), 3)}
           for (a, b), n_saltos in sorted(saltos.items(), key=lambda x: (-x[1], x[0]))]
entre_sitios = sum(x["saltos"] for x in aristas if x["de"] and x["a"])
print(f"- Hops of the water: {entre_sitios} between sites with a resolved residence, "
      f"{sum(x['saltos'] for x in aristas if not x['de'])} into them from the water around and "
      f"{sum(x['saltos'] for x in aristas if not x['a'])} out of them")
# los canales: sus sitios, sus visitas, por qué sitios entran y salen, y los residuos de alrededor (un átomo de la
# proteína o de los ligandos a <= RADIO_CONTACTO de alguno de sus vóxeles en MIN_CONTACTO de los frames del interior
# o más; esos frames, leídos una vez)
resumen_vis = ca.resumen_visitas(visitas.resultado(), len(canales), dt_ps, duracion_ps)
planos_canal = etiqueta_canal.ravel()
xyz_i = [leer_atomos(coords, f, atomos_c) for f in muestra_i] if canales else []
for c, vis in zip(canales, resumen_vis):
    nodos_c3 = np.column_stack(np.unravel_index(np.flatnonzero(planos_canal == c["id"]), caja))
    cuenta_k, n_k = ca.revestimiento(origen_caja + nodos_c3 * paso, xyz_i, hd.RADIO_CONTACTO)
    res_k = sorted({int(residuo_de[atomos_c[j]]) for j in np.flatnonzero(cuenta_k >= hd.MIN_CONTACTO * n_k)})
    c.update({"centro": [round(float(x), 2) for x in origen_caja + np.array(c["centro"]) * paso],
              "sitios": [x["id"] for x in sitios if x.get("canal") == c["id"]],
              "residuos": [{"residuo": r, "etiqueta": etiqueta(r)} for r in res_k]})
    vis["entradas"] = [[id_de.get(z, 0), n_z] for z, n_z in vis["entradas"]]
    vis["salidas"] = [[id_de.get(z, 0), n_z] for z, n_z in vis["salidas"]]
    c["visitas"] = vis
del xyz_i
n_junto = sum(1 for x in sitios if x["residuos"])
print(f"- {n_junto} of them next to the protein (an atom of it within {hd.RADIO_CONTACTO:g} Å in "
      f">= {100 * hd.MIN_CONTACTO:.0f} % of the frames), "
      f"{sum(1 for x in sitios if x['residuos'] and x['vecinas'] < 2)} "
      "buried (fewer than 2 other waters next to them)")

############### LOS FICHEROS ################

scratch = os.path.join(ap.scratch_dir, RESULTADOS)
os.makedirs(scratch, exist_ok=True)
mb.escribir_dx(os.path.join(scratch, "water_density.dx"), g, origen_caja, paso,
               f"density of the water oxygens relative to the reference water ({rho:.4f} per A3), over {n_ok} frames "
               f"(makep hydration)")
# el del visor, la densidad media en la esfera de un sitio (gs): los picos de 0,5 Å de g, en una rejilla de 1 Å, eran
# un punto cada uno y la superficie casi no se veía; a 2 veces, donde un sitio llega a 0,28
mapa = hd.mapa_visor(gs, origen_caja, paso, capas={"canales": etiqueta_canal > 0} if canales else None)
if canales:
    mb.escribir_dx(os.path.join(scratch, "water_channels.dx"), (etiqueta_canal > 0).astype(np.float32), origen_caja,
                   paso, "the channels and cavities with water of the interior: 1 (makep hydration)")
with open(os.path.join(scratch, "water_network.json"), "w") as f:
    json.dump({"dt_ps": round(dt_ps, 4), "duracion_ps": round(duracion_ps, 4), "alrededor": 0,
               "sitios": {x["id"]: {"centro": x["centro"], "clase": x["residencia"]["clase"]}
                          for x in sitios if x["id"] in set(resuelto.values())},
               "aristas": aristas}, f)
if mapa:
    with open(os.path.join(scratch, "water_map.json"), "w") as f:
        json.dump(mapa, f)
with open(os.path.join(scratch, "water_sites.pdb"), "w") as f:
    f.write(hd.cabecera_sitios(dt_ps))
    for x in sitios:
        f.write(hd.linea_sitio(x["id"], x["centro"], x["ocupacion"], x["residencia"]) + "\n")
    f.write("END\n")
entrada = os.path.join(trabajo, "ref.in")
with open(entrada, "w") as f:
    f.write(f"parm {archivo_top}\ntrajin {archivo_full} {frames[0]} {frames[0]}\n"
            f"strip :WAT,HOH,Na+,Cl-,K+\ntrajout {os.path.join(scratch, 'reference.pdb')} pdb\nrun\nquit\n")
run_cpptraj(entrada, os.path.join(trabajo, "ref.out"))
# hydration.pml: los colores, las selecciones y las escenas del guion que descarga el visor del report
# (agua_comun.pml_estilo_agua), con el mapa de 0,5 Å sin promediar (sus picos, más altos: la malla a 2)
with open(os.path.join(scratch, "hydration.pml"), "w") as f:
    f.write("# makep hydration: the density of the water (relative to the reference water, on the 0.5 A grid) and "
            "its sites\n# Run: pymol hydration.pml (in hydration_results)\n"
            "load reference.pdb, prot\nload water_density.dx, water\nload water_sites.pdb, sites\n"
            + ("load water_channels.dx, channels\n" if canales else "")
            + pml_estilo_agua(2.0, cavidades=bool(canales), rotulos=[
                (*x["centro"], f"C{x['id']} {x['aguas']:g} waters {'open' if x['abierto'] else 'closed'}")
                for x in canales if x.get("centro")],
                lipidos=sorted({nombres[r] for r in lipidos})))

resumen = {"tramo": args.tramo, "inicio": inicio, "fin": fin, "stride": args.stride, "frames": len(frames),
           "frames_con_agua": n_ok, "sin_casar": int(total["sin_casar"]),
           "rmsd_max": round(float(total["rmsd_max"]), 3), "dt_ps": round(dt_ps, 4),
           "aguas": int(len(agua["o"])), "puntos_agua": puntos_agua, "top_agua": agua["top"],
           "rejilla": [float(x) for x in paso], "region": hd.REGION, "volumen_region": round(len(nodos_r) * voxel, 1),
           "referencia": {"densidad": round(rho, 5), "medida": medida, "capa": list(hd.CAPA_REFERENCIA),
                          "radio_celda": round(radio_celda, 2) if radio_celda is not None else None,
                          "voxeles": vox_ref, "oxigenos": o_ref, "pura": hd.DENSIDAD_AGUA,
                          "lejos_de": [x for x, n in (("ligandos", len(pesados_lig)),
                                                      ("lipidos", len(pesados_lipidos))) if n]},
           "parametros": {"radio_sitio": hd.RADIO_SITIO, "ocupacion_sitio": hd.OCUPACION_SITIO,
                          "separacion": hd.SEPARACION_SITIOS, "radio_vecinas": hd.RADIO_VECINAS,
                          "radio_contacto": hd.RADIO_CONTACTO, "min_contacto": hd.MIN_CONTACTO,
                          "frames_contactos": n_c},
           "residencia": {"dt_ps": round(dt_ps, 4), "duracion_ps": round(duracion_ps, 4),
                          "radio": hd.RADIO_RESIDENCIA, "p_minima": hd.P_MINIMA,
                          "resuelve_ps": [round(dt_ps / 3, 4), round(duracion_ps, 4)],
                          "umbrales_ps": {"transitoria": max(hd.TRANSITORIA_PS, dt_ps), "estable": hd.ESTABLE_PS,
                                          "estructural": hd.ESTRUCTURAL_PS},
                          "aguas_estructural": hd.ESTRUCTURAL_AGUAS, "clases": clases,
                          "avisos": hd.avisos_residencia(dt_ps, duracion_ps)},
           "interior": {"frames": n_i, "frecuencia": ca.FRECUENCIA_INTERIOR, "sonda": mb.SONDA,
                        "sonda_grande": mb.SONDA_GRANDE, "recorte": mb.RECORTE, "min_vol_frame": mb.MIN_VOL_FRAME,
                        "pared": pared_de, "volumen": round(float(interior.sum()) * voxel, 1),
                        "agua_enterrada": round(float(enterrada.sum()) * voxel, 1),
                        "con_agua": round(float((interior & espacio).sum()) * voxel, 1), "g_espacio": ca.G_ESPACIO,
                        "min_aguas": ca.MIN_AGUAS_CANAL, "min_seca": ca.MIN_VOL_SECA,
                        "secas": [dict(x, centro=[round(float(v), 2) for v in origen_caja + np.array(x["centro"])
                                                  * paso]) for x in secas[:MAX_SECAS]], "n_secas": len(secas)},
           "canales": canales,
           "red": {"entre_sitios": entre_sitios, "aristas": len(aristas),
                   "desde_alrededor": sum(x["saltos"] for x in aristas if not x["de"]),
                   "hacia_alrededor": sum(x["saltos"] for x in aristas if not x["a"])},
           "junto_a_la_proteina": n_junto, "sitios": sitios}
if agua.get("mapa"):  # sin el .json de fulltraj: el mapa de los trozos reconstruido y comprobado (agua_md)
    resumen["mapa_trozos"] = agua["mapa"]
with open(os.path.join(scratch, "summary.json"), "w") as f:
    json.dump(resumen, f, indent=1)
guardar_meta(scratch, "hydration", archivo_full, inicio, fin, args.stride, tiempo_por_frame,
             {"tramo": args.tramo, "region": hd.REGION, "sitio": [hd.RADIO_SITIO, hd.OCUPACION_SITIO,
                                                                  hd.SEPARACION_SITIOS],
              "residencia": [hd.RADIO_RESIDENCIA, hd.P_MINIMA], "referencia_medida": bool(medida),
              "cavidades": [ca.FRECUENCIA_INTERIOR, ca.MIN_AGUAS_CANAL, ca.G_ESPACIO],
              "interior": {"pared": pared_de, "recorte": mb.RECORTE, "min_vol_frame": mb.MIN_VOL_FRAME,
                           "agua_enterrada": True}})
for x in sitios[:10]:
    r = x["residencia"]
    print(f"  - Site {x['id']}: a water in {100 * x['ocupacion']:.0f} % of the frames, residence "
          f"{texto_residencia(r)} ({r['clase'] or '-'}, {r['aguas_distintas']} different "
          f"water{'s' if r['aguas_distintas'] != 1 else ''}), "
          f"{x['vecinas']:.1f} waters next to it, "
          + (", ".join(r["etiqueta"] for r in x["residuos"][:4]) or "no residue around"))
for c in canales[:5]:
    v_c = c["visitas"]
    print(f"  - Cavity {c['id']}: {c['volumen']:g} Å³ with {c['aguas']:g} water{'s' if c['aguas'] != 1 else ''}, "
          f"{'open' if c['abierto'] else 'closed'} (neck "
          f"{c['cuello'] if c['cuello'] is not None else '-'}), {len(c['sitios'])} site"
          f"{'s' if len(c['sitios']) != 1 else ''}, {v_c['visitas']} visit{'s' if v_c['visitas'] != 1 else ''} of "
          f"{v_c['aguas_distintas']} "
          f"water{'s' if v_c['aguas_distintas'] != 1 else ''} (median stay "
          f"{texto_residencia({'tau_ps': v_c['mediana_ps']})}), "
          + (f"touching cavit{'ies' if len(c['contiguas']) > 1 else 'y'} "
             f"{', '.join(str(k) for k in c['contiguas'])} by an edge or a corner of the grid, "
             if c.get("contiguas") else "")
          + (", ".join(r["etiqueta"] for r in c["residuos"][:5]) or "no residue around"))
print(f"- Results in {RESULTADOS}/ (hydration.pml opens them in PyMOL)" + reloj())
print("")
print("THE ANALYSIS HAS FINISHED")
ap.log_elapsed()
