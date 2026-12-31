#!/usr/bin/env python3
# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
makep system: montar el sistema desde un PDB o un mmCIF (protonación, ligandos, caja, iones) con tleap.

    cd 01_system
    makep system review 9mqy.pdb -q cpu [--ph 7] [--protonation pdb2pqr|propka|none]
        job corto: review.txt (qué hay en el PDB, huecos, átomos que faltan, metales, disulfuros, protonaciones
        dudosas) y system.conf con la propuesta (un PDB de 4 letras sin fichero se descarga del RCSB)
    (editas system.conf: lo dudoso de [protonation], qué ligandos entran y sus parámetros, campo de fuerzas...)
    makep system build -q cpu [--state N1H O2H]
        job corto: tleap con esas decisiones -> <name>.parm7/.rst7 (por estado, en su carpeta) + system.json
    makep system                  # en qué punto está: revisión, conf (con sus errores), lo montado y los jobs

Los jobs usan el Python del entorno mol (pdb2pqr, propka) y el módulo amber (tleap, antechamber). --here lo corre en
esta máquina, sin SLURM (si tiene esas herramientas). Los nombres de antes (makep sistema revisar/montar,
--protonacion, sistema.conf...) siguen valiendo.
"""

import argparse
import glob
import os
import re
import sys
from types import SimpleNamespace

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from modulos.config import (QUEUES, QOS_DEFECTO, QOS_ELEGIBLES, ayuda_qos, JOBS_PATH, GAUSSIAN, ORCA,  # noqa: E402
                            colas_validas, resolver_cola, cola_pedida, COLA_UNICA, cola_ejemplo)
from modulos.cli import alias, valor_con_alias, Formato  # noqa: E402
from modulos.sim_config import cola_desde_conf, CONF_FILE  # noqa: E402
from modulos.proyecto import BUILD  # noqa: E402
from modulos import proyecto, flujo  # noqa: E402
# lo de makep system por partes: enviar, las descargas del review, params y build
from modulos.sistema_envio import (build_en_cola_impide, confs_efectivas, en_cola_otro_conf, lanzar,  # noqa: E402
                                   opciones_dadas, sin_programas)
from modulos.sistema_red import (buscar_articulos, comprobar_nombres, desmontar, preparar_fuente,  # noqa: E402
                                 traer_pdb, trasplantar, uniprot_a_mano)
from modulos.sistema_params import (lineas_metales, lineas_parametros, motivo_fallo, parametros,  # noqa: E402
                                    parametros_cambiados)
from modulos.sistema_build import montar, texto_pendiente, verificar_builds  # noqa: E402

sys.path.insert(0, JOBS_PATH)
import sistema_utils as su  # noqa: E402
import fuente  # noqa: E402
import trasplante  # noqa: E402
import homologas  # noqa: E402
import derivacion  # noqa: E402
from utils import ruta_compat, sha256_fichero as sha256, leer_review, leer_sistema  # noqa: E402

ACCIONES_ANTIGUAS = {"revisar": "review", "montar": "build"}
# estado partida en fases: comparten un SimpleNamespace, _SIN es lo que una fase puede leer antes de que otra lo
# asigne y _SIGUE, que una fase con un return no ha salido
_SIN, _SIGUE = object(), object()


def estructuras(carpeta="."):
    """PDB/mmCIF de la carpeta (sin los que escribe makep system)"""
    todos = os.listdir(carpeta)
    return sorted(f for f in todos if f.lower().endswith(su.EXT_ESTRUCTURA)
                  and not f.startswith(("system_clean", "sistema_limpio", "propka_", "pdb2pqr"))
                  and not f.lower().endswith(("_tleap.pdb", trasplante.SUFIJO + ".pdb"))
                  and f != fuente.FICHERO_POSICION
                  and os.path.splitext(f)[0] + su.SUFIJO_INICIO + ".pdb" not in todos)  # un montado ya rehecho


def carpeta_trabajo():
    """Dónde trabaja makep system: en 01_build/ desde la carpeta del proyecto. Aquí mismo si ya se está en 01_build
    (o en la de un estado, 01_build/N1H: la de arriba) o si aquí hay un system.conf (o sistema.conf) de antes"""
    real = os.path.realpath(".")
    if os.path.basename(real) == BUILD or os.path.exists(su.ruta_conf()):
        return "."
    if os.path.basename(os.path.dirname(real)) == BUILD:
        return ".."
    r = proyecto.raiz()
    if r and r != real:  # en otra carpeta del proyecto (02_min, r1/prod...): su 01_build
        return os.path.relpath(os.path.join(r, BUILD))
    return BUILD


def ir_a_carpeta(args):
    """Entra en la carpeta de trabajo (01_build/, creándola en review). El PDB se busca o descarga aquí, en la carpeta
    del proyecto (allí se queda el original: a 01_build va una copia). False si no hay nada que hacer"""
    destino = carpeta_trabajo()
    if destino == ".":
        return True
    # (review --again toma el PDB de system.conf: aquí no se busca ni se baja)
    if args.accion == "review" and destino == BUILD and not getattr(args, "again", False):
        # un proyecto nuevo, no en una carpeta con proyectos debajo (~/sims): los tendría dentro. En uno que ya
        # está (con 01_build/), sí: un export descomprimido o una copia dentro no lo hacen la carpeta de todos
        debajo = [] if os.path.isdir(BUILD) else proyecto.proyectos_debajo()
        if debajo:
            print(f"This folder has projects below it ({', '.join(debajo)}): a project here would contain them, and "
                  "makep would take every folder below without its own project as part of this one. Make a folder "
                  "for the new project and run the review there (mkdir <name> && cd <name>)")
            return False
        if not args.pdb:
            candidatos = estructuras()
            if len(candidatos) == 1:
                args.pdb = candidatos[0]
                print(f"Structure: {args.pdb} (the only one in the folder)")
            elif candidatos:
                print(f"The PDB is missing: makep system review 9mqy.pdb -q {cola_ejemplo()}. "
                      f"There are several here: {', '.join(candidatos)}")
                return False
        if args.pdb and not os.path.isfile(args.pdb) and os.path.isfile(os.path.join(BUILD, args.pdb)):
            args.pdb = os.path.join(BUILD, args.pdb)  # uno de 01_build/ (el _start de un sistema montado)
        if args.pdb and not os.path.isfile(args.pdb):  # código de 4 letras: se descarga en 00_source/
            os.makedirs(proyecto.SOURCE, exist_ok=True)
            previa = os.getcwd()
            try:
                os.chdir(proyecto.SOURCE)
                nombre = traer_pdb(args.pdb)
            finally:
                os.chdir(previa)
            if not nombre:
                if not os.listdir(proyecto.SOURCE):
                    os.rmdir(proyecto.SOURCE)
                return False
            args.pdb = os.path.join(proyecto.SOURCE, nombre)
        if args.pdb:
            args.pdb = os.path.abspath(args.pdb)
        os.makedirs(BUILD, exist_ok=True)
    elif not os.path.isdir(destino):
        if args.accion == "build":
            print(f"There is no {BUILD}/ here. First: makep system review <pdb> -q <queue>")
            return False
        print(f"\n{os.getcwd()}\n\nNo {BUILD}/ here yet: makep system review <pdb or code> -q <queue>\n")
        return False
    elif getattr(args, "pdb", None) and os.path.isfile(args.pdb):  # el PDB se dio desde aquí
        args.pdb = os.path.abspath(args.pdb)
    os.chdir(destino)
    print(f"(working in {os.path.normpath(destino)}/)")
    return True


def revisar_again(args):
    """makep system review --again: [protonation], [flips] y los estados del fork otra vez, sobre lo que monta
    system.conf ahora (las cadenas, remove, [ligands], crystal_ions y [mutations] que el usuario cambió tras el
    review), con el pH, el método y el foco de ese review. El job solo rehace esas partes de system.conf y conserva lo
    puesto a mano"""
    conf = su.ruta_conf()
    rev = leer_review()  # o el revision.json de antes
    if not os.path.exists(conf) or not isinstance(rev, dict) or not rev.get("propuesta"):
        print(f"--again recomputes what the review proposed on what {su.FICHERO_CONF} builds now: it needs a review "
              "here first (makep system review <pdb> -q <queue>)")
        return 1
    if args.pdb or args.transplant or opciones_dadas(args):
        print(f"--again takes everything from {su.FICHERO_CONF} (the structure, the chains, the ligands...): change "
              f"{su.FICHERO_CONF} and run makep system review --again -q <queue>, without a PDB or options. A new "
              "review of another structure is makep system review <pdb>")
        return 1
    try:
        p = su.leer_conf(conf)
        base = su.conf_estado(p)
    except Exception as e:  # noqa: BLE001  (configparser: secciones o líneas mal escritas)
        print(f"ERROR: {e} (nothing submitted)" if isinstance(e, su.ConfMal) else f"Cannot read {conf}: {e}")
        return 1
    # solo lo que necesita para saber qué se monta (lo que solo para el build, como unos [parameters] que faltan, no)
    pdb = base["general"].get("pdb")
    errores = [] if pdb and os.path.isfile(pdb) else [f"pdb = {pdb or ''}: there is no such file here"]
    try:
        su.leer_remove(base["general"].get("remove"))
    except ValueError as e:
        errores.append(str(e))
    errores += [f"[mutations] {k} = {v}: not an amino acid (or an Amber state as HID)"
                for k, v in (base.get("mutations") or {}).items() if not su.objetivo_mutacion(v)]
    if errores:
        print(f"Errors in {conf} (nothing submitted):\n  " + "\n  ".join(errores))
        return 1
    comprobar_nombres(pdb, base["general"].get("model"))
    if build_en_cola_impide("--again", estricto=True):  # el build lee system.conf, y el job de --again lo reescribe
        return 1
    cambios = su.montaje_cambiado(p=p)
    print(f"Recomputing [protonation], [flips] and the states of the fork on what {os.path.basename(conf)} builds"
          + (": " + ", ".join(cambios) if cambios else " (the same as what the review computed on: nothing should "
             "change)") + f". pH {rev.get('ph', args.ph):g}, {rev.get('protonacion') or args.protonation} (those of "
          "the review)")
    argumentos = ["--pdb", pdb, "--ph", str(rev.get("ph", args.ph)),
                  "--protonation", rev.get("protonacion") or args.protonation,
                  "--pka-margin", str(rev.get("margen_pka", args.pka_margin)), "--again"]
    if os.path.basename(os.path.realpath(".")) == BUILD:
        argumentos += ["--source", os.path.join("..", proyecto.SOURCE)]
    foco = rev.get("foco") or {}
    focus = args.focus or (",".join(foco.get("claves") or []) if foco.get("de") == "--focus" else "")
    if focus:
        argumentos += ["--focus", focus]
    if args.library:
        argumentos += ["--library", args.library]
    if args.fork:
        argumentos.append("--fork")
    return lanzar("review", argumentos, args)


def revisar(args):
    if args.again:
        return revisar_again(args)
    # system.conf sin tocar (la propuesta del review anterior) se reescribe: un build en cola lo leería al empezar con
    # lo nuevo. Editado, la propuesta va a system_proposal.conf y no importa
    if os.path.exists(su.ruta_conf()) and su.destino_propuesta() == su.FICHERO_CONF \
            and build_en_cola_impide("the review", estricto=not args.here):
        return 1
    try:
        a_mano = uniprot_a_mano(getattr(args, "uniprot", None))
    except ValueError as e:
        print(f"ERROR: {e}")
        return 1
    if not args.pdb:
        candidatos = estructuras()
        if len(candidatos) != 1:
            print(f"The PDB is missing: makep system review 9mqy.pdb -q {cola_ejemplo()} (or .cif, or the code: "
                  "makep system "
                  "review 9MQY)" + (f". There are several here: {', '.join(candidatos)}" if candidatos else ""))
            return 1
        args.pdb = candidatos[0]
        print(f"Structure: {args.pdb} (the only one in the folder)")
    original = os.path.abspath(args.pdb) if os.path.isfile(args.pdb) else None
    pdb = traer_pdb(args.pdb)
    if not pdb:
        return 1
    comprobar_nombres(pdb, getattr(args, "model", None))  # antes de bajar nada: con esos nombres se arman las rutas
    en_proyecto = os.path.basename(os.path.realpath(".")) == BUILD
    fuente_dir = os.path.join("..", proyecto.SOURCE) if en_proyecto else None
    # la salida de tleap de otro (con agua, contraiones, nombres de MCPB.py...), o sin agua pero con los residuos que
    # renombró MCPB.py (CM1: una Cys del sitio)
    if su.sistema_montado(pdb) or su.renombrados_mcpb(pdb):
        pdb = desmontar(pdb, os.path.join(fuente_dir or ".", fuente.CARPETA_CCD))
        if not pdb:
            return 1
    hecho_antes = os.path.splitext(pdb)[0] + trasplante.SUFIJO + ".pdb"
    if args.transplant:  # los ligandos que le faltan al modelo, de otras estructuras
        pdb = trasplantar(pdb, args.transplant, fuente_dir or ".", getattr(args, "model", None))
        if not pdb:
            return 1
    elif os.path.exists(hecho_antes):
        print(f"(this review is of {pdb} as it is. {hecho_antes}, with ligands placed from other structures, is "
              f"reviewed with makep system review {pdb} --transplant ... or makep system review {hecho_antes})")
    argumentos = ["--pdb", pdb, "--ph", str(args.ph), "--protonation", args.protonation,
                  "--pka-margin", str(args.pka_margin)]
    if en_proyecto:  # proyecto: el original y lo que dice su cabecera, a 00_source/
        preparar_fuente(original or os.path.abspath(pdb), pdb, fuente_dir, a_mano)
        argumentos += ["--source", fuente_dir]
        if args.papers:  # los artículos sobre el sistema, si se piden (con lo que acaba de bajar: UniProt...)
            buscar_articulos(pdb, fuente_dir)
    elif a_mano:
        print(f"--uniprot works in a project (it goes to {proyecto.SOURCE}/{fuente.FICHERO_IDENTIDAD}): run the review "
              f"from the folder of the project or from {BUILD}/")
        return 1
    elif args.papers:
        print(f"--papers works in a project (it uses what the review downloads to {proyecto.SOURCE}/): run the review "
              f"from the folder of the project or from {BUILD}/")
    if args.library:
        argumentos += ["--library", args.library]
    if args.focus:
        argumentos += ["--focus", args.focus]
    if args.fork:
        argumentos.append("--fork")
    puestos = opciones_dadas(args)
    if puestos:
        argumentos += ["--set"] + [f"{k}={v}" for k, v in puestos.items()]
    if su.destino_propuesta() == su.FICHERO_PROPUESTA:
        print(f"{su.ruta_conf()} was edited after the previous review and is not touched. The new proposal will go to "
              f"{su.FICHERO_PROPUESTA}")
    elif os.path.exists(su.FICHERO_CONF):
        print(f"{su.FICHERO_CONF} is the proposal of the previous review, not edited: the new review replaces it")
    return lanzar("review", argumentos, args)


def resumen_cambios(cambios):
    """'1 removed, mutations A:12 ASP -> GLY, 1 cap' de system.json["cambios"] ('' si no hay)"""
    if not cambios:
        return ""
    partes = []
    if cambios.get("quitados"):
        partes.append(f"{cambios['quitados']} removed")
    if cambios.get("mutaciones"):
        partes.append("mutation" + ("s " if len(cambios["mutaciones"]) > 1 else " ") + ", ".join(cambios["mutaciones"]))
    caps = [x for x in cambios.get("caps") or [] if x not in (cambios.get("caps_pdb") or [])]
    if caps:
        partes.append(f"{len(caps)} cap" + ("s" if len(caps) > 1 else ""))
    return ", ".join(partes)


def cuantos(n, palabra):
    """'1 gap' / '3 gaps'"""
    return f"{n} {palabra}{'' if n == 1 else 's'}"


def _estado_fuente(es):
    """La carpeta, la estructura de partida y lo que se sabe de ella (00_source, review)"""
    print(f"\n{os.getcwd()}\n")
    d = derivacion.leer_derivado(".")
    if d:  # un proyecto derivado: de dónde sale (no tiene review)
        print(f"DERIVED from {d['padre']['ruta']}: {derivacion.texto_cambios(d)}")
        for rep, v in (d.get("replicas") or {}).items():
            print(f"  {rep}: from the production of {rep} of the parent, block {v.get('bloque')}"
                  + (f" ({v['ns']:.1f} ns)" if v.get("ns") is not None else "")
                  + (f", pocket RMSD {v['rmsd_bolsillo']:.2f} A from the frame of the pose"
                     if v.get("rmsd_bolsillo") is not None else ""))
        print()
    try:
        rev = leer_review()  # o el revision.json de antes
        if rev is None:
            raise OSError("no review.json")
        print(f"REVIEW ({rev['fecha'][:16].replace('T', ' ')}) of {rev['pdb']}")
        print(f"  in the PDB: {cuantos(len(rev['cadenas']), 'chain')} ({', '.join(rev['cadenas'])}), "
              f"{cuantos(rev['residuos'], 'residue')}, {cuantos(rev['huecos'], 'gap')}, "
              f"{cuantos(rev['faltan_atomos'], 'residue')} with missing atoms, {cuantos(rev['disulfuros'], 'disulfide')}")
        hace = {n: x for n, x in rev.get("parametros_makep", {}).items() if n in rev["sin_parametros"]}
        # los clusters con mcpb: sus parámetros los hace MCPB.py (un review.json de antes los tenía sin parámetros)
        mcpb = {m["resn"] for m in rev.get("metales", []) if m.get("modelo") == "mcpb"}
        sin = [n for n in rev["sin_parametros"] if n not in hace and n not in mcpb]
        por_makep = ", ".join([f"{n} {x['metodo']}" for n, x in hace.items()]
                              + [f"{n} mcpb" for n in sorted(mcpb) if n in su.CLUSTERS])
        print(f"  ligands: {', '.join(rev['ligandos']) or 'none'}"
              + (f"  parameters by makep: {por_makep}" if por_makep else "")
              + (f"  \033[33mno parameters: {', '.join(sin)}\033[0m" if sin else ""))
        print(f"  protonation ({rev['protonacion']}, pH {rev['ph']:g}): {rev['en_conf']} in {rev.get('conf', 'the conf')}, "
              f"{rev['dudosos']} doubtful (details: {os.path.basename(ruta_compat('review.txt'))})")
        pendiente = su.propuesta_pendiente()
        if pendiente:
            print(f"  \033[33m{texto_pendiente(pendiente)}\033[0m")
        fte = rev.get("fuente")
        if fte and (fte.get("cabecera") or fte.get("identificacion") or fte.get("modelo")):
            if fte.get("modelo"):
                partes = [f"\033[33m{fte['modelo']}\033[0m"]
            elif fte.get("cabecera"):
                nmr = fte.get("nmr") or {}
                metodo = re.sub(r"\bnmr\b", "NMR", (fte.get("metodo") or "").capitalize())
                partes = [", ".join(x for x in (fte.get("codigo"), metodo or None,
                                                f"{fte['resolucion']:g} Å" if fte.get("resolucion") else None,
                                                f"crystal pH {fte['ph_cristal']:g}" if fte.get("ph_cristal")
                                                is not None else None,
                                                f"model {fte['modelo_nmr']} of {fte['modelos']}"
                                                if fte.get("modelos") and fte.get("modelo_nmr") else None,
                                                f"\033[33min {nmr['muestra']}\033[0m" if nmr.get("muestra") else None)
                                if x)]
            else:
                partes = []
            if fte.get("identificacion"):
                partes.append("chains by their sequence: " + ", ".join(fte["identificacion"]))
            if fte.get("sitios_vacios"):
                partes.append(f"\033[33mnot in the model (UniProt binding sites): "
                              f"{', '.join(fte['sitios_vacios'])}\033[0m")
            faltan_h = [x for x in (rev.get("homologas") or {}).get("sitios") or [] if x["estado"] == "falta"
                        and not x.get("uniprot") and not x.get("fuera")]
            if faltan_h:
                partes.append("\033[33mnot in the model (homologous structures): "
                              + ", ".join(f"{homologas.nombre(x['codigo'])} at {fuente.tramos_claves(x['residuos'], 4)}"
                                          for x in faltan_h)
                              + "\033[0m")
            ens = fte.get("ensamblaje")
            if ens:
                partes.append(f"assembly {ens.get('oligomero') or '?'} ({', '.join(ens['cadenas'])}"
                              + (", needs crystal symmetry" if ens.get("simetria") and ens.get("movidas", 1) else "")
                              + (f", {', '.join(ens['fuera_fichero'])} not in the file" if ens.get("fuera_fichero")
                                 else "") + ")")
            if fte.get("chains"):
                partes.append(f"chains = {fte['chains']} proposed")
            if fte.get("mutaciones"):
                partes.append(f"\033[33m{len(fte['mutaciones'])} engineered mutation"
                              f"{'s' if len(fte['mutaciones']) > 1 else ''}\033[0m")
            if fte.get("extra"):
                partes.append(f"\033[33m{len(fte['extra'])} tag residue{'s' if len(fte['extra']) > 1 else ''} "
                              "in the model\033[0m")
            if fte.get("membrana"):
                partes.append(f"\033[33mmembrane protein ({fte['membrana']})\033[0m")
            print("  source: " + " · ".join(p for p in partes if p) + " (review.txt, SOURCE)")
        elif fte:
            print("  source: the PDB has no header (nothing to compare with UniProt or the biological assembly)")
    except (OSError, ValueError, KeyError):
        if not d:  # (un proyecto derivado no tiene review: su system.conf es el de su padre)
            print("Not reviewed yet: makep system review <pdb or code> -q <queue>")


def _estado_conf(es):
    """system.conf: cada estado montado, lo que ha cambiado desde su build y sus parámetros"""
    confs, desfasados, estereo, falta, protonacion = es.confs, es.desfasados, es.estereo, es.falta, es.protonacion
    sin_montar, montaje, paradas = es.sin_montar, [], []
    print()
    conf = su.ruta_conf()
    if os.path.exists(conf):
        try:
            confs = confs_efectivas()
        except Exception as e:  # noqa: BLE001  (lo de detrás vuelve a leer system.conf: hasta aquí)
            print(f"ERROR: {e}" if isinstance(e, su.ConfMal) else f"{conf}: cannot be read ({e})")
            return 1
        sin_montar = False
        desfasados = []  # [(estado, motivos)] montados con otra configuración o con otros parámetros
        protonacion = []  # los estados en los que makep min para por la protonación del modelo
        estereo = []  # y por un ligando con centros quirales con la otra configuración que en su CCD
        for e, c, errores in confs:
            destino = e or "."
            nombre = c["general"]["name"]
            m = leer_sistema(destino)
            texto = f"  {e or 'system':<10}"
            if m:
                texto += (f" built {m['fecha'][:16].replace('T', ' ')}: {nombre}.parm7, {m['atomos']} atoms, "
                          f"{m.get('aguas_topologia') or m['aguas_caja']} waters, charge {m['carga']:+.2f}"
                          + (f", {':'.join(m['membrana']['lipidos'])} membrane" if m.get("membrana") else ""))
                cambios = resumen_cambios(m.get("cambios"))
                if cambios:
                    texto += f" ({cambios})"
                # la configuración de este estado (no el sha256 de system.conf entero: al añadir un estado, todos
                # los demás salían cambiados)
                antes = m.get("conf_leida") or m.get("configuracion")
                cambios_c = su.cambios_conf(antes, c, m) if antes else None
                motivos = su.build_desfasado(destino, ".", e)
                if motivos:
                    desfasados.append((e, motivos))
                if cambios_c or (cambios_c is None and m.get("sha256_conf") and m["sha256_conf"] != sha256(conf)):
                    texto += (f"  \033[33m({conf} has changed since"
                              + (": " + ", ".join(cambios_c[:3]) + (" ..." if len(cambios_c) > 3 else "")
                                 if cambios_c else "") + ")\033[0m")
                # la protonación otra vez sobre lo que se montó: lo que para makep min y replicas, en amarillo, y los
                # dudosos, mutados o ya aceptados, sin color
                otros_pm = (m.get("protonacion_modelo") or {}).get("otro_estado") or []
                pendientes = su.protonacion_pendiente(destino)
                fichero_pm = os.path.normpath(os.path.join(destino, su.FICHERO_PROTONACION))
                if pendientes:
                    protonacion.append(e)
                    texto += ("  \033[33m(on the built model the pKa gives another charge state to "
                              + ", ".join(f"{x['clave']} {x['montado']} -> {x['modelo']}" for x in pendientes[:3])
                              + (" ..." if len(pendientes) > 3 else "")
                              + f": makep min stops until you decide, {fichero_pm})\033[0m")
                elif otros_pm:
                    texto += (f"  (protonation on the built model: {len(otros_pm)} doubtful, mutated or accepted, "
                              f"{fichero_pm})")
                est = su.estereo_pendiente(destino)
                if est:
                    estereo.append(e)
                    texto += ("  \033[33m(" + ", ".join(f"{x['resn']} {x['clave']} built with {su.texto_estereo(x)}"
                                                       for x in est[:2]) + (" ..." if len(est) > 2 else "")
                              + ": makep min stops until you decide)\033[0m")
                elif m.get("estereo"):  # aceptados con --ignore-stereo-check: sin color
                    texto += ("  (" + ", ".join(f"{x['resn']} {x['clave']}" for x in m["estereo"])
                              + f" another stereoisomer than in the CCD, accepted: {su.FICHERO_ESTEREO_ACEPTADO})")
                cambiados = parametros_cambiados(m)
                if cambiados:
                    texto += (f"  \033[33m(built with other parameters of {', '.join(cambiados)}: makep system "
                              "build -q <queue> --overwrite)\033[0m")
                parm7 = os.path.join(destino, nombre + ".parm7")
                if os.path.exists(parm7) and sha256(parm7) != m.get("sha256_top"):
                    texto += f"  \033[31m({nombre}.parm7 is not the one that was built)\033[0m"
            else:
                # lo que va a montar este system.conf (la REVIEW de arriba dice lo que tiene el PDB): antes no se veía
                # hasta el build
                g = c["general"]
                lig = [k for k, v in (c.get("ligands") or {}).items() if v == "yes"]
                texto += (f" not built (it builds chains {g.get('chains', 'all')}, ligands {', '.join(lig) or 'none'}"
                          + (f", remove {g['remove']}" if g.get("remove") else "")
                          + (f", mutations {', '.join(f'{k} = {v}' for k, v in c['mutations'].items())}"
                             if c.get("mutations") else "") + ")")
                if os.path.isfile(os.path.join(destino, su.BUILD_ANTERIOR, "system.json")):
                    texto += (f"  \033[31m(a build did not finish: the previous one is in "
                              f"{os.path.join(destino, su.BUILD_ANTERIOR)}/)\033[0m")
                sin_montar = True
            # el último build de este estado paró antes de tleap por la protonación (con esta misma configuración)
            parada = su.protonacion_parada(destino, c)
            if parada:
                paradas.append((e, parada))
                texto += ("  \033[33m(the last build stopped before tleap: on the built model "
                          + ", ".join(f"{x['clave']} {x['montado']} -> {x['modelo']}" for x in parada[:3])
                          + (" ..." if len(parada) > 3 else "") + ")\033[0m")
            if errores:
                texto += f"  \033[31m{len(errores)} errors in the conf: {errores[0]}\033[0m"
            print(texto)
        falta = lineas_parametros(confs) + lineas_metales()
        # lo que se monta cambiado desde que el review calculó [protonation], [flips] y el fork: makep system review
        # --again lo rehace, y el build no envía sin --as-is
        montaje = su.montaje_cambiado()
        if montaje:
            print(f"  \033[33m{su.texto_montaje(montaje)}\033[0m")
    else:
        print(f"No {su.FICHERO_CONF}")
    es.conf, es.confs, es.desfasados, es.estereo, es.falta = conf, confs, desfasados, estereo, falta
    es.protonacion, es.sin_montar, es.montaje, es.paradas = protonacion, sin_montar, montaje, paradas
    return _SIGUE


def _estado_cola(es):
    """Los jobs de esta carpeta en la cola y el último log"""
    # jobs de esta carpeta (los de antes se llamaban <u>_sistema_<acción>_<carpeta>)
    en_cola = False
    aqui = os.path.realpath(".")
    filas = proyecto.squeue("%i|%j|%T|%M|%Z")
    viejos = {i for i, _ in en_cola_otro_conf(filas)}
    for p in filas:
        m = re.search(r"_(?:system|sistema)_([a-z]+)", p[1])
        if m and p[4] == aqui:
            print(f"  job {p[0]} ({ACCIONES_ANTIGUAS.get(m.group(1), m.group(1))}): {p[2]} {p[3]}"
                  + (f"  \033[33m(submitted with another {su.FICHERO_CONF}: it will stop when it starts. scancel "
                     f"{p[0]} and send it again)\033[0m" if p[0] in viejos else ""))
            en_cola = True
    logs = glob.glob("system_*_[0-9]*.out") + glob.glob("sistema_*_[0-9]*.out")
    for log in sorted(logs, key=os.path.getmtime)[-1:]:
        error = motivo_fallo(log, primero=True)
        if error:
            print(f"  \033[31m{log}: {error[:150]}\033[0m")
    es.en_cola, = en_cola,


def _estado_siguiente(es):
    """El siguiente paso (Next)"""
    conf, confs, desfasados, en_cola, estereo = es.conf, es.confs, es.desfasados, es.en_cola, es.estereo
    falta, protonacion, sin_montar = es.falta, es.protonacion, es.sin_montar
    if os.path.exists(conf) and not en_cola:
        ruta = os.path.join(BUILD, os.path.basename(conf)) if os.path.basename(os.getcwd()) == BUILD else conf
        fallidos = [n or "the parameters" for n, error in falta if error]
        sobre = "" if sin_montar else " --overwrite"
        import ligandos  # aquí, como en plan_parametros
        sin_ccd = [error for _, error in falta if error and ligandos.SIN_CCD in error]
        if sin_ccd and len(sin_ccd) == len(fallidos):  # una copia sin 00_source/: el build no hay que rehacerlo
            print("\nNext: copy 00_source/ from where the project was made (or makep system review downloads it "
                  "again). Without it makep cannot check the parameters that were made from the CCD"
                  + ("" if sin_montar else ": the build itself does not need to be redone"))
        elif fallidos:  # repetirlo igual fallaría igual: primero lo que lo paró (antes "Next: makep min")
            print(f"\nNext: the ERROR above (what stopped {', '.join(dict.fromkeys(fallidos))}: most often something "
                  f"to change in {ruta}), then makep system build -q <queue>{sobre} (it makes the missing parameters "
                  "first)")
        elif es.paradas:  # el build paró antes de tleap por la protonación sobre el modelo
            estados_p = [e for e, _ in es.paradas]
            print("\nNext: the protonation that stopped the build (above, and protonation_check.txt in the log of the "
                  "build): makep system build -q <queue> --apply-protonation-check (it writes the states of the "
                  "built model in system.conf and builds) or --keep-protonation (it keeps them as they are, as your "
                  "decision, and builds)" + (f". They are of {', '.join(estados_p)}" if all(estados_p) else ""))
        elif sin_montar and es.montaje:  # [protonation] es de otra cosa: primero rehacerla
            print("\nNext: makep system review --again -q <queue> (it recomputes [protonation], [flips] and the "
                  f"states of the fork on what {ruta} builds now, keeping what you set by hand), then makep system "
                  "build -q <queue>")
        elif sin_montar and derivacion.es_derivado("."):
            print(f"\nNext: check [derive] in {ruta} (where it comes from and the numbers of the derivation), then "
                  "makep system build -q <queue> (it makes the parameters of the new ligand first)")
        elif sin_montar:
            avisos = su.avisos_review()
            print(f"\nNext: check {ruta} (above all what is flagged in [protonation]) and review.txt"
                  + (f" (its warnings, ! items {', '.join(str(x['n']) for x in avisos)})" if avisos else "")
                  + ", then makep system build -q <queue>")
        elif falta or desfasados:  # el .parm7 es de otra configuración o de otros parámetros: min partiría de él
            print("\nNext: makep system build -q <queue> --overwrite"
                  + (" --state " + " ".join(e for e, _ in desfasados) if desfasados and all(e for e, _ in desfasados)
                     and len(desfasados) < len(confs) and not falta else "")
                  + (" (it makes the missing parameters first)" if falta else "")
                  + (". makep system diff: what changed since the build" if desfasados else ""))
        elif protonacion:  # las compuertas del build: su Next, el de makep status (flujo.COMPUERTAS)
            print(f"\nNext: {flujo.siguiente('protonation', fichero=su.FICHERO_PROTONACION)}")
        elif estereo:
            print(f"\nNext: {flujo.siguiente('stereo')}")
        elif not flujo.tiene(flujo.tipo("."), "min"):  # un derivado: cada réplica minimiza al empezar (FLUJOS)
            if proyecto.raiz() and not proyecto.replicas_estado(proyecto.raiz()):
                d = derivacion.leer_derivado(".") or {}
                print(f"\nNext: {flujo.ordenes(flujo.tipo('.'), n=len(d.get('replicas') or []) or 1)} (each replica "
                      "minimizes around the new ligand, relaxes with restraints and goes on to production: there is no "
                      "makep min here)")
        elif proyecto.raiz() and any(  # montado y sin minimizar
                not flujo.restart_min2(proyecto.carpeta_min(proyecto.raiz(), e), proyecto.nombre(proyecto.raiz(), e))
                for e in proyecto.estados(proyecto.raiz()) or [None]):
            print(f"\nNext: {flujo.ordenes('normal')} (makep status: how the project is going)")
    print()
    return 0


def estado(args):
    es = SimpleNamespace(args=args)
    # lo que una fase puede leer antes de que otra lo asigne
    for _x in ['confs', 'desfasados', 'estereo', 'falta', 'protonacion', 'sin_montar', 'montaje', 'paradas']:
        setattr(es, _x, _SIN)
    _estado_fuente(es)
    r = _estado_conf(es)
    if r is not _SIGUE:
        return r
    _estado_cola(es)
    return _estado_siguiente(es)


def create_parser():
    p = argparse.ArgumentParser(
        prog="makep system", formatter_class=Formato,
        description=f"Build the system from a PDB: review (proposal in {su.FICHERO_CONF}) and build (tleap). "
                    "Without an action: where it stands. makep system derive --from <project> ...: a child project "
                    "from an equilibrated one, with another ligand (makep system derive -h)",
    )
    p.add_argument("accion", nargs="?", choices=["review", "params", "build", "verify", "diff", "export"],
                   type=valor_con_alias(ACCIONES_ANTIGUAS),
                   help="review <pdb> / params (the ligands with [parameters] RES = bcc or resp, and the metal sites "
                        "with mcpb) / build / verify (the "
                        "topology of each built state against what it asked for, here, without a queue) / diff (what "
                        f"{su.FICHERO_CONF} changes from the proposal of the review and since the build, and the "
                        "protonation on the built model) / export (a .tar.gz of the project to reproduce it: the "
                        "structure, the configuration, the parameters, the topologies, the inputs with their seeds and "
                        "MANIFEST.txt with the versions and the sha256 of each file)")
    p.add_argument("pdb", nargs="?", help="review: PDB or mmCIF (a file, or a 4-letter code that is downloaded. "
                                         "With nothing, the only .pdb/.cif of the folder)")
    p.add_argument("--queue", "-q", default=COLA_UNICA,
                   help=f"Queue: {colas_validas()} (default: 'queue =' in {CONF_FILE})")
    p.add_argument("--qos", choices=QOS_ELEGIBLES, default=None, help=ayuda_qos(f"'qos =' in {CONF_FILE}, or "))
    p.add_argument("--ph", type=su.ph_o_muestra, default=float(su.DEFECTOS["ph"]),
                   help="review: pH (default 7), or sample: the pH of the NMR sample or of the crystallization")
    p.add_argument("--protonation", *alias("--protonacion"), choices=su.VALIDOS["protonation"],
                   type=valor_con_alias(su.ANTIGUOS["valores"]), default=su.DEFECTOS["protonation"],
                   help="review: pdb2pqr (the pKa with PROPKA and the hydrogens with pdb2pqr: the review then chooses "
                        "the His tautomers and the flips by their H bonds), propka (pKa only) or none (default: "
                        "pdb2pqr)")
    p.add_argument("--pka-margin", *alias("--margen-pka"), type=float, default=float(su.DEFECTOS["pka_margin"]),
                   help="review: flag as doubtful the residues with the pKa closer than this to the pH (default "
                        f"{su.DEFECTOS['pka_margin']})")
    p.add_argument("--transplant", nargs="+", default=None, metavar="RES=PDB",
                   help="review: ligands that the model lacks, copied from a structure that has them, superposed on "
                        "their binding site: SF4=8FSI SAM=8FSI (SAM=8FSI:A, the copy bound to chain A. Or a file "
                        "instead of the code). oligomer=9FFC: the copies of a homo-oligomer that the model lacks, "
                        "from the biological assembly of that structure (oligomer=9FFC:2, its assembly 2). The "
                        "review uses <pdb>_transplant.pdb")
    p.add_argument("--uniprot", action="append", metavar="CHAIN=ACCESSION",
                   help="review: the UniProt of a chain identified by its sequence, when its sequence does not tell "
                        "several apart (A=P15207, or A,B=P15207). It stays in 00_source/identity.json")
    p.add_argument("--papers", action="store_true",
                   help="review: also search Europe PMC for papers about the system (the protein of each chain, its "
                        "substrates and cofactors, its structures, simulations and, for a membrane protein, the lipids "
                        "of its membrane) and write them by type (reviews, structure, reactivity, simulation, a bit "
                        f"of everything, inhibitors, membrane, other) to {proyecto.SOURCE}/papers/")
    p.add_argument("--library", *alias("--biblioteca"), default="",
                   help="review: extra folders with ligand parameters (<RES>.mol2/.lib/.prep + .frcmod)")
    p.add_argument("--focus", *alias("--foco"), default="",
                   help="review: what you study (DHT, A:25, A:20-30, comma-separated): what is near it goes first in "
                        "review.txt. Without it, the ligands and the metals, or the UniProt sites of the model")
    p.add_argument("--again", action="store_true",
                   help=f"review: after changing what {su.FICHERO_CONF} builds (chains, remove, [ligands], "
                        "crystal_ions, [mutations], pdb, model), compute [protonation], [flips] and the states of the "
                        "fork again on what it builds now, with the pH, method and focus of the review. Only those "
                        f"parts of {su.FICHERO_CONF} are rewritten (the rest as it is, the previous one in "
                        f"{su.COPIA_AGAIN}), and what you set by hand in them is kept. makep system says when it is "
                        "needed")
    p.add_argument("--fork", action="store_true",
                   help="review: the doubtful protonations near the focus as states of system.conf (the proposal and "
                        "the other state of each one, up to 3), to simulate both and compare. Without it they are "
                        "written commented")
    g = p.add_argument_group(f"system options ([general] of {su.FICHERO_CONF}: with review they go into the "
                             f"proposal, with build they are written to {su.FICHERO_CONF} before building). Only "
                             f"in {su.FICHERO_CONF}, written by hand: "
                             + ". ".join(f"{k} = {a}" for k, a in su.OPCIONALES.items()).replace("%", "%%"))
    ayudas = {k: (a, v) for k, _, v, a in su.OPCIONES}
    antiguas = {v: k for k, v in su.ANTIGUOS["claves"].items()}
    for clave in su.GENERALES:
        ayuda, validos = ayudas[clave]
        viejas = alias("--" + antiguas[clave].replace("_", "-")) if clave in antiguas else ()
        g.add_argument("--" + clave.replace("_", "-"), *viejas, dest=clave, default=None, choices=validos,
                       type=valor_con_alias(su.ANTIGUOS["valores"]),
                       # name: el review propone el del PDB (2reg.pdb -> 2reg); "system" solo sin review
                       help=(f"{ayuda} (default: the name of the PDB, 2reg for 2reg.pdb)" if clave == "name"
                             else f"{ayuda} (default: {su.DEFECTOS[clave]})" if su.DEFECTOS[clave] else ayuda)
                       .replace("%", "%%"))
    p.add_argument("--state", *alias("--estado"), nargs="+", default=None,
                   help=f"build, verify and diff: only these states of {su.FICHERO_CONF}")
    p.add_argument("--overwrite", *alias("--sobrescribir"), action="store_true",
                   help="build: rebuild even if the .parm7 already exists. params: remake them")
    p.add_argument("--as-is", action="store_true",
                   help="build: even if what is built changed after the review computed [protonation], [flips] and "
                        "the states of the fork (makep system says it). They are built as they are, and system.json "
                        "and methods.txt say so. Without it: makep system review --again first")
    p.add_argument("--apply-protonation-check", action="store_true",
                   help="build: after a build that stopped before tleap on the protonation check (makep system says "
                        f"it), write the states of the built model in {su.FICHERO_CONF} ([protonation] or [state X: "
                        "protonation]) and build those states again")
    p.add_argument("--keep-protonation", action="store_true",
                   help="build: after a build that stopped before tleap on the protonation check, keep the states as "
                        "they are built (recorded as your decision in protonation_accepted.json) and build those "
                        "states again")
    p.add_argument("--dry-run", action="store_true",
                   help="build: check system.conf against the PDB as the build does and say what it would submit "
                        "(ligand parameters, metal sites, the build of each state), without submitting or writing "
                        "anything (no queue needed)")
    p.add_argument("--repack", action="store_true",
                   help="build with a membrane: pack the lipids again with another seed (packmol-memgen --random) "
                        "instead of reusing the packing of the previous build. When the check of makep min finds "
                        "rings pierced by a lipid")
    p.add_argument("--ligand", nargs="+", default=None, help="params: only these ligands")
    p.add_argument("--metal", nargs="+", default=None, help="params: only these metal sites of [metals] (A500)")
    # sin [gaussian] ni [orca] en el perfil de sitio, sin ellos (antes, KeyError: makep system no arrancaba)
    cuanticos = ([f"Gaussian (RESP charges and the small and large models of MCPB.py, default {GAUSSIAN['cpus']}) "
                  f"with 2 GB each (at least {GAUSSIAN['mem_gb']} GB)"] if GAUSSIAN else []) \
        + ([f"ORCA with qm = orca (default {ORCA['cpus']}) with {ORCA['mem_gb_por_cpu']} GB each (at least 8 GB)"]
           if ORCA else [])
    p.add_argument("--cpus", "-c", type=int, default=None,
                   help="params and build: CPUs of the quantum jobs. " + (", or ".join(cuanticos) or "The site profile "
                        "has no [gaussian] nor [orca]: there are none"))
    p.add_argument("--output", "-o", default=None,
                   help="export: the .tar.gz to write (default: <project>_export_<date>.tar.gz in the project folder)")
    p.add_argument("--here", *alias("--aqui"), action="store_true", help="run it on this machine, without SLURM")
    return p


def main(argv=None):
    argv = sys.argv[1:] if argv is None else list(argv)
    # makep system derive: un proyecto hijo desde otro ya equilibrado (derivar.py, con sus opciones). La cola y la QOS
    # que pone el Makefile delante no le hacen falta: no envía nada
    resto = [a for k, a in enumerate(argv) if not (a in ("--queue", "-q", "--qos", "--cpus", "-c") or (
        k and argv[k - 1] in ("--queue", "-q", "--qos", "--cpus", "-c")))]
    if resto[:1] == ["derive"]:
        import derivar
        return derivar.main(resto[1:])
    args = create_parser().parse_args(argv)
    if args.transplant:  # una plantilla en un fichero: con su ruta absoluta (el review trabaja en 01_build/)
        args.transplant = trasplante.rutas_absolutas(args.transplant)
    # sin cola: lo leen aquí (y build --dry-run, que no envía)
    local = args.accion in ("verify", "diff", "export") or (args.accion == "build" and args.dry_run)
    if args.accion and not local and not args.here:  # antes de copiar o bajar nada
        cola_desde_conf(args, "system")  # -q y --qos, o los de makep.conf
        _, error = cola_pedida(args.queue, f"system {args.accion}")
        if error:
            print(error + ("\n  or --here to run it on this machine" if not args.queue else ""))
            return 1
    args.qos = args.qos or QOS_DEFECTO  # verify, diff, export, --here y build --dry-run: sin makep.conf
    cola = QUEUES.get(resolver_cola(args.queue))
    if args.accion and args.cpus is not None and not args.here and cola is not None:  # build --dry-run: quizá sin -q
        maximo = cola.get("max_cpus", 1)
        if not 1 <= args.cpus <= maximo:
            print(f"--cpus must be between 1 and {maximo} (the CPUs of a node of {args.queue}: Gaussian runs on one "
                  "node)")
            return 1
    if args.accion and not local and args.here and sin_programas(args.accion):
        return 1
    if args.accion == "export":  # desde cualquier carpeta del proyecto
        import exportar
        return exportar.exportar(args)
    if not ir_a_carpeta(args):
        return 1 if args.accion else 0
    if args.accion == "review":
        return revisar(args)
    if args.accion == "build":
        return montar(args)
    if args.accion == "params":
        return parametros(args)
    if args.accion == "verify":
        return verificar_builds(args)
    if args.accion == "diff":
        import exportar
        return exportar.diff(args)
    return estado(args)


if __name__ == "__main__":
    sys.exit(main())
