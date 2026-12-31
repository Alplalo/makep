# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
makep system build en el portal: las comprobaciones antes de enviar (lo pendiente del review, la protonación
por decidir, los parámetros, lo que ya está montado, un job en cola con otro system.conf), --dry-run
(simulacro_build), el envío del build de cada estado con sus params delante (enviar_build), el de un proyecto
derivado (montar_derivado) y makep system verify (verificar_builds). Estaba en core_37/sistema.py.
"""

import glob
import os
import sys

from modulos.config import JOBS_PATH
from modulos import proyecto
from modulos.sistema_envio import (builds_en_cola, confs_efectivas, en_cola_otro_conf, lanzar, meta_build,
                                   opciones_dadas, RENOMBRES, reviews_en_cola, texto_otro_conf)
from modulos.sistema_params import (enviar_metales, enviar_parametros, parametros_cambiados, plan_metales,
                                    plan_parametros)

if JOBS_PATH not in sys.path:
    sys.path.insert(0, JOBS_PATH)
import sistema_utils as su  # noqa: E402
import fuente  # noqa: E402
import derivacion  # noqa: E402
from utils import escribir_atomico  # noqa: E402


TIEMPO_MEMBRANA = "1-00:00:00"   # build con membrane: packmol-memgen



def texto_ya_montado(destino, c):
    """Lo que se dice de un estado ya montado: si system.conf o sus parámetros han cambiado desde su build"""
    m = meta_build(destino) or {}
    antes = m.get("conf_leida") or m.get("configuracion")
    cambios = su.cambios_conf(antes, c, m) if antes else []
    cambiados = parametros_cambiados(m)
    partes = ([f"{os.path.basename(su.ruta_conf())} changed for it since: " + ", ".join(cambios[:4])
               + (" ..." if len(cambios) > 4 else "")] if cambios else []) \
        + ([f"other parameters of {', '.join(cambiados)} since"] if cambiados else [])
    return (f" ({'. '.join(partes)}. To rebuild it: makep system build -q <queue> --overwrite --state "
            f"{os.path.basename(destino)})") if partes else ""



def verificar_builds(args):
    """makep system verify: la topología de cada estado montado frente a lo que pidió (verificar.py: lo mismo que
    comprueba el build al acabar) y si system.conf ha cambiado desde entonces. 1 si algo no cuadra o no hay nada"""
    import verificar
    try:
        p = su.leer_conf()
    except OSError:
        print(f"There is no {su.FICHERO_CONF} here: first makep system review <pdb> -q <queue>")
        return 1
    pedidos = args.state or su.estados(p) or [None]
    malos, vistos = 0, 0
    for e in pedidos:
        destino = e or "."
        m = meta_build(destino)
        if not m:
            print(f"{e or 'system'}: not built (no system.json in {destino})")
            continue
        vistos += 1
        ok, notas, errores = verificar.verificar(destino, m, ".")
        if m.get("derivado"):  # un proyecto derivado: además, frente a los frames y la topología del padre
            ok_d, notas_d, errores_d = derivacion.verificar(destino, m)
            ok, notas, errores = ok + ok_d, notas + notas_d, errores + errores_d
        print("\n".join(verificar.informe(e or "system", ok, notas, errores)))
        try:
            cambios = su.cambios_conf(m.get("conf_leida") or m.get("configuracion") or {}, su.conf_estado(p, e), m)
        except ValueError:
            cambios = []
        if cambios:
            print(f"  note: {su.FICHERO_CONF} has changed since this build ({', '.join(cambios[:6])}"
                  + (" ..." if len(cambios) > 6 else "") + "): makep system build -q <queue> --overwrite"
                  + (f" --state {e}" if e else ""))
        malos += bool(errores)
    return 1 if malos or not vistos else 0



def build_fallido(destino):
    """¿El .parm7 de destino es lo que dejó un build que falló? (sin system.json, que solo se escribe si todo cuadra,
    y el último log del build con un ERROR: la verificación, la carga..., o un build interrumpido, con el de antes en
    previous_build/). Entonces no hay dinámicas hechas con él"""
    if meta_build(destino) is not None:
        return False
    if os.path.isfile(os.path.join(destino, su.BUILD_ANTERIOR, "system.json")):  # SLURM lo mató: el de antes, ahí
        return True
    logs = sorted(set(glob.glob(os.path.join(destino, "system_build_*.out")) + glob.glob("system_build_*.out")),
                  key=os.path.getmtime)
    if not logs:
        return False
    try:
        with open(logs[-1], errors="replace") as f:
            return any(linea.startswith("ERROR") for linea in f)
    except OSError:
        return False



def decir_renombres(estado, sangria="  "):
    for x in RENOMBRES.get(estado) or []:
        print(f"{sangria}the build renames {su.texto_renombre(x)}")



def texto_pendiente(pendiente):
    """Lo que se dice de un system_proposal.conf más nuevo con otro PDB (su.propuesta_pendiente)"""
    conf = os.path.basename(su.ruta_conf())
    return (f"{conf} builds {pendiente[0]}, but the last review was of {pendiente[1]} and left its proposal in "
            f"{su.FICHERO_PROPUESTA} ({conf} had been edited). Copy what you want from it to {conf} (diff {conf} "
            f"{su.FICHERO_PROPUESTA}), or delete {su.FICHERO_PROPUESTA} to build {conf} as it is")



def montar(args):
    """makep system build, con el cerrojo de esta carpeta (01_build/): dos a la vez no envían dos builds ni cambian
    system.conf uno por debajo del otro. --dry-run, sin él"""
    if args.dry_run:
        return comprobar_y_montar(args)
    return proyecto.con_cerrojo(".", lambda: comprobar_y_montar(args))



def comprobar_y_montar(args):
    """Las comprobaciones del build y, si pasan, su envío (o, con --dry-run, lo que se enviaría)"""
    conf = su.ruta_conf()
    if not os.path.exists(conf):
        print(f"There is no {su.FICHERO_CONF} here. First: makep system review <pdb> -q <queue>")
        return 1
    # el review de un _transplant.pdb tras el del modelo, con system.conf editado: el build montaría el de antes
    pendiente = su.propuesta_pendiente()
    if pendiente:
        print(f"Not built: {texto_pendiente(pendiente)}")
        return 1
    if derivacion.es_derivado("."):  # un proyecto derivado: sin review ni orientación, la topología del padre
        return montar_derivado(args)
    puestos = opciones_dadas(args)
    # --apply-protonation-check / --keep-protonation: qué paró, ahora; la decisión se escribe al final, cuando ya se
    # sabe que se envía (antes se escribía aquí y un build que luego no se enviaba se quedaba sin su parada)
    paradas = None
    if args.apply_protonation_check or args.keep_protonation:
        paradas = paradas_protonacion(args)
        if not paradas:
            return 1
    try:
        malas = su.errores_secciones(su.leer_conf())
        if malas:
            print(f"Errors in {conf} (nothing submitted):\n  " + "\n  ".join(malas))
            return 1
        confs = confs_efectivas(con_pdb=True, cambios=puestos)
    except Exception as e:  # noqa: BLE001  (configparser: secciones o líneas mal escritas)
        print(f"ERROR: {e} (nothing submitted)" if isinstance(e, (su.ConfMal, su.NombreMal)) else
              f"Cannot read {conf}: {e}")
        return 1
    # lo que se monta, cambiado desde que el review calculó [protonation], [flips] y los estados del fork: esas partes
    # son de otra cosa. makep system review --again las rehace, o --as-is lo monta así (y system.json y methods.txt lo
    # dicen)
    p_montaje = su.leer_conf()
    if not p_montaje.has_section("general"):
        p_montaje.add_section("general")
    for k, v in puestos.items():
        p_montaje.set("general", k, str(v))
    montaje = su.montaje_cambiado(p=p_montaje)
    # una parada con este mismo system.conf (su.protonacion_parada lo exige) es de un build que ya pasó por aquí, con
    # --as-is o sin cambios: decidirla no lo vuelve a pedir
    if montaje and not args.as_is and not paradas:
        print(f"Nothing submitted: {su.texto_montaje(montaje, 8)}. To build it with them as they are: makep system "
              "build -q <queue> --as-is (system.json and methods.txt say so)")
        return 1
    if montaje:
        print(f"\033[33m--as-is: [protonation], [flips] and the states of the fork were computed by the review on "
              f"something else ({', '.join(montaje[:4])}{', ...' if len(montaje) > 4 else ''}), built as they "
              "are\033[0m")
    if args.state:
        nombres = [e for e, _, _ in confs]
        malos = [e for e in args.state if e not in nombres]
        if malos:
            print(f"There is no [state {' '.join(malos)}] in {conf} "
                  f"(there are: {', '.join(n for n in nombres if n) or 'none'})")
            return 1
        confs = [x for x in confs if x[0] in args.state]
    # Un build de esos estados ya en cola: los dos escribirían los mismos ficheros (antes se enviaba otro)
    try:
        # --dry-run no envía: sin squeue (fuera del portal), sin saber la cola
        en_cola = builds_en_cola(list(args.state) if args.state else None,
                                 estricto=not args.here and not args.dry_run)
    except RuntimeError as e:  # squeue no contesta: no se sabe
        print(e)
        return 1
    revisando = reviews_en_cola()
    if revisando:  # un review reescribe system.conf (el de --again, o la propuesta de uno sin editar)
        print(f"Nothing submitted: a review of this folder is in the queue (job {', '.join(revisando)}) and it writes "
              f"{su.FICHERO_CONF}. Wait for it (makep system says how it goes), or cancel it (scancel "
              f"{' '.join(revisando)}) and run this again")
        return 1
    if en_cola:
        viejos = {i for i, _ in en_cola_otro_conf()}
        uno = len(en_cola) == 1

        def de(i, st):  # job 1032 (state WT, submitted with another system.conf: ...)
            partes = ([("state " if len(st) == 1 else "states ") + " ".join(st)] if st else []) \
                + ([f"submitted with another {su.FICHERO_CONF}: it will stop when it starts"] if i in viejos else [])
            return f"job {i}" + (f" ({', '.join(partes)})" if partes else "")
        lo = "it" if uno else "them"
        print(f"Nothing submitted: {'a build' if uno else 'builds'} of this folder {'is' if uno else 'are'} already in "
              f"the queue: {', '.join(de(i, st) for i, st in en_cola)}. Two builds at once would write the same "
              f"files: wait for {lo} (makep system says how {'it goes' if uno else 'they go'}), or cancel {lo} "
              f"(scancel {' '.join(i for i, _ in en_cola)}) and run this again")
        return 1
    fallos, montados, fallidos, pdbs = False, [], False, {}
    for e, c, errores in confs:
        destino = e or "."
        parm7 = os.path.join(destino, f"{c['general']['name']}.parm7")
        pdb = c["general"].get("pdb") or ""
        fallido = os.path.exists(parm7) and not args.overwrite and build_fallido(destino)
        fallidos = fallidos or fallido
        if fallido:  # sin system.json: el build falló (la verificación...) y no hay nada hecho con ese .parm7
            print(f"{e or c['general']['name']}: {parm7} is what a build that failed left (no system.json): it is "
                  "built again")
        if os.path.isfile(pdb) and su.es_salida_tleap(pdb):
            fallos = True
            print(f"{e or c['general']['name']}: {pdb} is a system written by tleap (WAT, no chains), not the starting "
                  "structure: a makep build of before 17/10/2026 wrote <name>.pdb over it when name was the name of "
                  f"the PDB. Copy the original again ({proyecto.SOURCE}/ or the project folder) and build again")
            continue
        if errores:
            fallos = True
            print(f"{e or c['general']['name']}: errors in {conf}:\n  " + "\n  ".join(errores))
        elif os.path.exists(parm7) and not args.overwrite and not fallido and e and not args.state:
            # un estado ya montado, sin pedirlo: se deja como está y se montan los demás (antes: "Nothing submitted."
            # al añadir un estado a un proyecto montado, sin decir por qué)
            montados.append(e)
            print(f"{e}: already built ({parm7}), left as it is{texto_ya_montado(destino, c)}")
        elif os.path.exists(parm7) and not args.overwrite and not fallido:
            fallos = True
            cambiados = parametros_cambiados(meta_build(destino) or {})
            if cambiados:
                print(f"{e or c['general']['name']}: {parm7} was built with other parameters of "
                      f"{', '.join(cambiados)} (changed since). To rebuild it with the new ones: --overwrite (then "
                      "makep min and the replicas again: what was run with it has the old ones)")
            else:
                print(f"{e or c['general']['name']}: {parm7} already exists. If there are runs made with it, it should "
                      "not change. To rebuild it anyway: --overwrite")
        elif su.leer_membrana(c["general"].get("membrane")) and \
                orientacion_para_build(c, pdbs)["estado"] != "aceptada":
            # la misma decisión que tomará el job (fuente.orientacion_build): sin enviar uno que fallaría en el nodo
            fallos = True
            print(f"{e or c['general']['name']}: membrane = {c['general']['membrane']} needs the protein oriented in "
                  f"the membrane, and {fuente.texto_sin_orientacion(orientacion_para_build(c, pdbs))}. "
                  "membrane = no builds it in water")
        else:
            g = c["general"]
            membrana = su.leer_membrana(g.get("membrane"))
            print(f"{e or g['name']}: {g['force_field']} + {g['water']}, "
                  + (f"{':'.join(membrana[0])} membrane (packmol-memgen, oriented as in OPM "
                     f"{orientacion_para_build(c, pdbs)['elegida']['pdbid'].upper()}), {g['buffer']} Å around"
                     if membrana else f"{g['box']} with {g['buffer']} Å") + ", "
                  f"{g['salt']} M {g['cation']}/{g['anion']}, chains {g['chains']}, ligands "
                  f"{', '.join(k for k, v in c['ligands'].items() if v == 'yes') or 'none'}"
                  + (f", remove {g['remove']}" if g.get("remove") else "")
                  + (f", caps {g['caps']}" if g.get("caps", "no") != "no" else "")
                  + (f", mutations {', '.join(f'{k} = {v}' for k, v in c.get('mutations', {}).items())}"
                     if c.get("mutations") else "")
                  + (", HMR" if g.get("hmr") == "yes" else "") + f" -> {destino}/")
            decir_renombres(e)
            for x in su.avisos_conf(c):
                print(f"  \033[33mWARNING: {x}\033[0m")
    if montados and len(montados) == len(confs) and not fallos:
        print(f"Every state is built. Nothing submitted (--overwrite rebuilds them, with --state {montados[0]} only "
              "that one)")
        return 1
    if fallos:
        print("Nothing submitted.")
        return 1
    # todo en orden: la decisión, escrita; con --apply cambia system.conf, y se envía con lo escrito (--dry-run: nada)
    if paradas and not args.dry_run:
        decidir_protonacion(args, paradas)
        if args.apply_protonation_check:
            confs = [x for x in confs_efectivas(con_pdb=True, cambios=puestos)
                     if not args.state or x[0] in args.state]
    # La propuesta del review sin tocar con sus ! (la testosterona con el código DHT, un metal sin dador, los
    # dominios intercambiados...): se monta, pero se repiten aquí (antes nada los volvía a decir)
    avisos = su.avisos_review()
    if avisos:  # --dry-run no monta nada: lo dice en condicional
        como = ("It would be built as proposed: if one of them matters, change the line of system.conf it names "
                "before building" if args.dry_run else "Built as proposed: if one of them matters, change the line "
                "of system.conf it names and build again with --overwrite")
        print(f"\033[33m{conf} is the proposal of the review as it was written, and review.txt has "
              f"{len(avisos)} warning{'s' if len(avisos) > 1 else ''} (!) on it. {como}\033[0m")
        print("\n".join(su.texto_avisos_review(avisos)))
    if montados:  # solo los que faltan
        confs = [x for x in confs if x[0] not in montados]
        args.state = [e for e, _, _ in confs]
    solo_review = [k for k in su.SOLO_REVIEW if su.leer_conf().has_option("general", k)]
    if solo_review:  # system.conf de antes: el build no las lee
        print(f"(note: {', '.join(solo_review)} in {conf} only told makep system review what to propose. The build "
              "does not read them, they can be deleted)")
    if args.dry_run:  # tras los avisos de arriba, los mismos que el build de verdad
        return simulacro_build(args, confs, montados, paradas, puestos)
    rc, escritas = con_opciones(conf, puestos, lambda enviados: enviar_build(args, confs, fallidos, montados,
                                                                             enviados))
    if escritas:
        print(f"{conf}: " + ", ".join(f"{k} = {v}" for k, v in puestos.items())
              + (" (in [general]. What a [state] says still wins in that state)"
                 if any(e for e, _, _ in confs) else ""))
    elif puestos:
        print(f"({conf} left as it was: the options given were not written)")
    return rc



def montar_derivado(args):
    """makep system build en un proyecto derivado (makep system derive): los parámetros del ligando nuevo si faltan
    (makep system params, como siempre) y el job del build, que hace la topología del hijo desde los frames del padre
    (montar_derivado.py). Sin review, sin orientación en la membrana y sin las paradas de la protonación: lo
    que se monta es el entorno del padre"""
    conf = su.ruta_conf()
    try:
        p = su.leer_conf()
        malas = su.errores_secciones(p)
        derivacion.opciones(dict(p.items(derivacion.SECCION)) if p.has_section(derivacion.SECCION) else {})
        confs = [] if malas else confs_efectivas(con_pdb=True)
    except su.NombreMal as e:  # de la estructura, no de system.conf
        print(f"ERROR: {e} (nothing submitted)")
        return 1
    except ValueError as e:  # un número de [derive] que no vale
        malas, confs = [str(e)], []
    except Exception as e:  # noqa: BLE001  (configparser)
        print(f"ERROR: {e} (nothing submitted)" if isinstance(e, su.ConfMal) else f"Cannot read {conf}: {e}")
        return 1
    malas = malas or [x for _, _, errores in confs for x in errores]
    if len(confs) > 1 or any(e for e, _, _ in confs):
        malas.append("a derived project has no states")
    if malas:
        print(f"Errors in {conf} (nothing submitted):\n  " + "\n  ".join(malas))
        return 1
    d = derivacion.leer_derivado(".") or {}
    c = confs[0][1]
    g = c["general"]
    parm7 = f"{g['name']}.parm7"
    fallido = os.path.exists(parm7) and not args.overwrite and build_fallido(".")
    if os.path.exists(parm7) and not args.overwrite and not fallido:
        print(f"{g['name']}: {parm7} already exists. If there are runs made with it, it should not change. To "
              "rebuild it anyway: --overwrite")
        return 1
    try:
        en_cola = builds_en_cola(None, estricto=not args.here and not args.dry_run)
    except RuntimeError as e:
        print(e)
        return 1
    if en_cola:
        print(f"Nothing submitted: a build of this folder is already in the queue (job "
              f"{', '.join(i for i, _ in en_cola)}). Wait for it (makep system says how it goes)")
        return 1
    print(f"{g['name']}: derived from {os.path.basename((d.get('padre') or {}).get('ruta', '?'))} "
          f"({derivacion.texto_cambios(d)}), replicas {', '.join(d.get('replicas') or [])}. The topology of the "
          "parent with the new ligand, without solvating: the coordinates and the box of each replica from its frame")
    decir_renombres(None)
    if args.dry_run:
        pendientes, hechos, errores = plan_parametros(confs)
        for e in errores:
            print(f"ERROR: {e}")
        for resn, metodo, _, pl in pendientes:
            print(f"  it would make the parameters of {resn} ({metodo}, charge {pl['carga']:+d}) first")
        print("(--dry-run: nothing is submitted)")
        return 1 if errores else 0
    return enviar_build(args, confs, fallido, [], [], derivado=True)



def simulacro_build(args, confs, montados, paradas, puestos):
    """makep system build --dry-run, con las comprobaciones de montar ya hechas: lo que el build enviaría (los
    parámetros de los ligandos y los sitios metálicos que faltan, y el build de cada estado), sin enviar ni escribir
    nada (ni las opciones dadas en system.conf ni la decisión de --apply-protonation-check / --keep-protonation). Antes
    la única forma de saber si un system.conf editado montaba era enviar el build y esperar a la cola (lote 3 del
    consejo). -> 0 si se enviaría, 1 si no"""
    conf = os.path.basename(su.ruta_conf())
    # lo que enviar_build mira antes de enviar nada, con las opciones dadas ya escritas en system.conf (como el build)
    viejos = en_cola_otro_conf(puestos=puestos)
    if viejos:
        print(f"{texto_otro_conf(viejos)}. It would not be submitted (--dry-run: nothing submitted).")
        return 1
    pendientes, _, errores = plan_parametros(confs)  # confs: sin los estados ya montados (montar los ha quitado)
    pend_m, _, err_m = plan_metales(rehaciendo={x[0] for x in pendientes},
                                    estados=[e for e, _, _ in confs] if montados or args.state else None)
    if errores or err_m:
        print("\n".join(f"ERROR: {x}" for x in errores + err_m) + "\nIt would not be submitted (--dry-run: nothing "
              "submitted).")
        return 1
    print("--dry-run: nothing submitted and nothing written. Without it, makep system build would submit:")
    if pendientes:
        print("  - the ligand parameters of " + ", ".join(f"{r} ({m}" + (f", state {e})" if e else ")")
                                                          for r, m, e, _ in pendientes))
    if pend_m:
        print("  - the metal sites (MCPB.py) " + ", ".join(pl["grupo"]["nombre"] + (f" (state {e})" if e else "")
                                                         for pl, e in pend_m))
    estados = [e for e, _, _ in confs if e]
    print("  - the build of " + (", ".join(estados) if estados else "the system")
          + (", after them" if pendientes or pend_m else ""))
    if puestos:
        print(f"  and it would write in {conf}: " + ", ".join(f"{k} = {v}" for k, v in puestos.items()))
    if paradas:
        print("  and it would write the decision on the protonation check of "
              + ", ".join(e or "the system" for e, _ in paradas))
    return 0



def paradas_protonacion(args):
    """makep system build --apply-protonation-check / --keep-protonation: lo que paró el último build de cada estado
    antes de tleap (su.protonacion_parada, con la configuración de ahora), sin escribir nada todavía. Pone los estados
    que se montan (los que pararon) y --overwrite, que es lo que se pidió al build que paró. -> [(estado, pendientes)],
    o [] (y lo dice) si no hay nada que decidir"""
    if args.apply_protonation_check and args.keep_protonation:
        print("--apply-protonation-check or --keep-protonation, not both")
        return []
    p = su.leer_conf()
    paradas = []
    for e in su.estados(p) or [None]:
        if args.state and e not in args.state:
            continue
        pend = su.protonacion_parada(e or ".", su.conf_estado(p, e))
        if pend:
            paradas.append((e, pend))
    opcion = "--apply-protonation-check" if args.apply_protonation_check else "--keep-protonation"
    if not paradas:
        print(f"{opcion}: no build here stopped on the protonation check with this {su.FICHERO_CONF} (makep system "
              "says how each state stands)")
        return []
    args.state = [e for e, _ in paradas] if any(e for e, _ in paradas) else args.state
    args.overwrite = True
    return paradas



def decidir_protonacion(args, paradas):
    """Lo que paró (paradas_protonacion), decidido, cuando montar ya sabe que envía. --apply: las líneas con el estado
    del modelo en [protonation] o [state X: protonation] de system.conf (puestas a mano: ya no paran). --keep: los
    estados como se montan, apuntados como decisión (su.aceptar_protonacion). Y la parada, borrada"""
    conf = su.ruta_conf()
    for e, pend in paradas:
        quien = e or "system"
        if args.apply_protonation_check:
            seccion = f"state {e}: protonation" if e else "protonation"
            su.escribir_protonacion(conf, seccion, {x["clave"]: x["modelo"] for x in pend},
                                    {x["clave"]: "the state of the built model (makep system build "
                                                 "--apply-protonation-check)" for x in pend})
            print(f"{quien}: in [{seccion}] of {os.path.basename(conf)}: "
                  + ", ".join(f"{x['clave']} = {x['modelo']}" for x in pend))
        else:
            su.aceptar_protonacion(e or ".", pend, "makep system build --keep-protonation", decision=True)
            print(f"{quien}: kept as built (your decision, in {os.path.join(e or '.', su.FICHERO_PROTONACION_ACEPTADA)}"
                  "): " + ", ".join(f"{x['clave']} {x['montado']} (the model gives {x['modelo']})" for x in pend))
        os.remove(os.path.join(e or ".", su.FICHERO_PARADA_PROTONACION))  # decidido: ya no es lo que espera



def con_opciones(conf, puestos, enviar):
    """Las opciones de [general] dadas con flags (puestos) se escriben en system.conf antes de enviar: los jobs lo leen
    al empezar, y el fichero dice siempre con qué se montó. enviar(enviados) -> código de salida, y apunta en enviados
    los jobs que envía (o espera). Si acaba mal sin ninguno (un error de los parámetros, sbatch que falla, un --here que
    falla), system.conf vuelve a estar como estaba: antes se quedaban escritas sin que se montara nada.
    -> (código, si se han quedado escritas)"""
    antes = None
    if puestos:
        with open(conf) as f:
            antes = f.read()
        su.cambiar_general(conf, puestos)
    enviados, rc = [], 1
    try:
        rc = enviar(enviados)
    finally:
        if antes is not None and rc and not enviados:
            escribir_atomico(conf, antes)
    return rc, bool(puestos) and not (rc and not enviados)



def enviar_build(args, confs, fallidos, montados, enviados, derivado=False):
    """Lo de makep system build tras escribir system.conf: los parámetros de los ligandos, los sitios metálicos y el
    build detrás. enviados: los jobs que se han enviado (o que ya estaban en cola y se esperan)"""
    viejos = en_cola_otro_conf()  # (con las opciones dadas ya escritas: también cambian system.conf)
    if viejos:
        print(f"{texto_otro_conf(viejos)}. Nothing submitted.")
        return 1
    argumentos = ["--state"] + args.state if args.state else []
    if args.overwrite or fallidos:  # aquí solo llegan estados sin .parm7 o con el de un build que falló
        argumentos.append("--overwrite")
    if args.repack:
        argumentos.append("--repack")
    # Ligandos con [parameters] RES = bcc / resp: sus parámetros antes (el build espera a esos jobs)
    pendientes, _, errores = plan_parametros(confs)
    # los sitios de los estados que se montan: con --state o con estados ya montados, solo esos (antes, con --state X,
    # los de todos). Sus errores, antes de enviar nada (antes, después de los ligandos: un sitio que pide un programa
    # que el perfil no da dejaba los ligandos enviados y el build sin enviar)
    pend_m, _, err_m = plan_metales(rehaciendo={x[0] for x in pendientes},
                                    estados=[e for e, _, _ in confs] if montados or args.state else None)
    if errores or err_m:
        print("\n".join(f"ERROR: {e}" for e in errores + err_m) + "\nNothing submitted.")
        return 1
    if args.here:  # corre aquí, quizá horas, y no envía nada: con el cerrojo puesto parecería el de un makep muerto
        proyecto.soltar_cerrojo(".")
    dependencia = None
    if pendientes:
        print("Ligand parameters first (makep system params):")
        ids, ok = enviar_parametros(pendientes, args)
        enviados += list(ids.values())
        if not ok:
            return 1
        dependencia = list(ids.values()) or None
    if pend_m:
        print("Metal sites first (makep system params, MCPB.py):")
        ids_m, ok = enviar_metales(pend_m, args, dependencia=dependencia)
        enviados += list(ids_m.values())
        if not ok:
            return 1
        dependencia = (dependencia or []) + list(ids_m.values()) or None
    # packmol-memgen tarda (más de 10 min con dos hélices, horas con una proteína grande): un día
    # (un proyecto derivado no empaqueta: su membrana es la del frame del padre)
    con_membrana = not derivado and any(su.leer_membrana(c["general"].get("membrane")) for _, c, _ in confs)
    return lanzar("build", argumentos, args, dependencia=dependencia,
                  tiempo=TIEMPO_MEMBRANA if con_membrana else None)



_ORIENTACIONES = {}



def orientacion_para_build(c, pdbs):
    """La orientación en la membrana de un estado de system.conf (fuente.orientacion_build: la que decidirá el job, con
    los residuos que monta, lo de OPM de 00_source/ y lo de UniProt de review.json). pdbs: {pdb: residuos} ya leídos"""
    g = c["general"]
    clave = (g.get("pdb"), g.get("model"), g.get("chains"), g.get("remove"))
    if clave not in _ORIENTACIONES:
        if (g.get("pdb"), g.get("model")) not in pdbs:
            pdbs[g["pdb"], g.get("model")] = su.residuos_conf(g)
        _ORIENTACIONES[clave] = fuente.orientacion_build(c, pdbs[g["pdb"], g.get("model")], ".")
    return _ORIENTACIONES[clave]
