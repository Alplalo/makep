# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
El build de un proyecto derivado (makep system derive): la topología del padre con un ligando cambiado por
otro y las coordenadas de partida de cada réplica. Sale de sistema_job.py: sistema_job.montar_estado lo
llama con un system.conf con [derive], y de sistema_job toma lo del build que usa (va después en
tests/capas.py).
"""

import datetime
import json
import os
import re
import shutil
import sys
from types import SimpleNamespace

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from utils import sha256_fichero as sha256  # noqa: E402
from verificar import carga_parm7  # noqa: E402
import derivacion  # noqa: E402
import metales  # noqa: E402
import metodos  # noqa: E402
import sistema_utils as su  # noqa: E402
import utils as utils_top  # noqa: E402
import verificar  # noqa: E402
from sistema_job import (FICHERO_METODOS, _montar_estado_comprobar, _montar_estado_parametros, aplicar_1264,
                         catorce_sitios, errores_leap, escribir_sistema, gaff_del_log, leap_in, lipidos_ff,
                         metal_para_leap, preparar_1264, preparar_pdb, repartir_masa_h, terminos_enlace, tleap,
                         versiones)  # noqa: E402


# ---------------------------------------------------------------------------------------------------- proyecto derivado
PDB_DERIVADO = "derived.pdb"   # el sistema entero del hijo, para tleap (sin solvatar)


def partida_derivada(nombre, replica):
    """El fichero con las coordenadas de partida de una réplica de un proyecto derivado"""
    return f"{nombre}_start_{replica}.rst"


def montar_derivado(p, estado, carpeta):
    """El build de un proyecto derivado (makep system derive): la topología del padre con un
    ligando cambiado por otro, y las coordenadas de partida de cada réplica desde el frame de la misma réplica del
    padre. Sin solvatar ni empaquetar: el sistema entero se carga en tleap desde un PDB (como la membrana de packmol
    en el build de siempre), con la caja del frame. Los campos de fuerzas, la protonación, los cofactores y los
    parámetros son los de system.conf (los del padre), por las mismas funciones que el build"""
    dv = derivacion
    if estado:
        raise SystemExit("ERROR: a derived project has no states")
    t0 = datetime.datetime.now()

    def paso(texto):
        print(f"  derive: {texto} ({(datetime.datetime.now() - t0).total_seconds():.0f} s)", flush=True)

    mt = SimpleNamespace(p=p, estado=None, carpeta=carpeta, reempaquetar=False, derivado=True)
    _montar_estado_comprobar(mt)
    _montar_estado_parametros(mt)
    c, g, lista, destino, rel = mt.c, mt.g, mt.lista, mt.destino, mt.rel
    try:
        op = dv.opciones(dict(p.items(dv.SECCION)))
        with open(os.path.join(carpeta, dv.FICHERO)) as f:
            d = json.load(f)
    except (ValueError, OSError) as e:
        raise SystemExit(f"ERROR: {e}")
    raiz = os.path.dirname(os.path.abspath(carpeta))
    nuevo, viejo, clave = d["ligando"]["nuevo"], d["ligando"]["viejo"], d["ligando"]["clave"]
    res_viejo = d["ligando"]["residuo_top"] - 1
    top_padre = os.path.join(raiz, d["padre"]["top"])
    if not os.path.isfile(top_padre) or sha256(top_padre) != d["padre"]["sha256_top"]:
        raise SystemExit(f"ERROR: {os.path.relpath(top_padre)} is not the topology of the parent that makep system "
                         "derive copied (run makep system derive again)")
    numeracion_padre = utils_top.leer_numeracion(os.path.join(raiz, dv.CARPETA_PADRE, "numbering.txt"))
    padre = dv.Padre(top_padre, len(numeracion_padre))

    # El soluto como lo prepara el build de siempre desde el PDB (el del padre con el ligando nuevo): la numeración
    # tiene que ser la del padre, y de ahí salen la cabecera de leap.in y el ligando con sus H
    numeracion, hecho = preparar_pdb(c, lista, destino, mt.auto, mt.sitios_partida)
    # (sin las aguas del cristal: las que se quedan dependen de lo que choca con el ligando en el PDB, y las del hijo
    # son las del frame del padre. Van detrás de todo lo demás: no mueven el número de ningún otro residuo)
    esperada = [(n, k, nuevo if n == res_viejo + 1 else r) for n, (k, r) in sorted(numeracion_padre.items())
                if r not in su.AGUAS]
    if [x for x in numeracion if x[2] not in su.AGUAS] != esperada:
        distintos = [f"{k} {r}" for (_, k, r) in numeracion if (k, r) not in {(a, b) for _, a, b in esperada}][:6] \
            + [f"{k} {r} (only in the parent)" for (_, k, r) in esperada
               if (k, r) not in {(a, b) for _, a, b in numeracion}][:6]
        raise SystemExit(f"ERROR: {os.path.basename(su.ruta_conf(carpeta))} does not build the solute of the parent "
                         f"with {nuevo} in the place of {viejo} ({', '.join(distintos) or 'another order'}). A "
                         "derived project keeps the chains, the protonation, the mutations and the other ligands of "
                         "its parent: only the ligand changes")
    metal = metal_para_leap(mt.sitios_mcpb, numeracion, lista, destino)
    frcmod_1264, info_1264 = preparar_1264(c, lista, destino)
    membrana = su.leer_membrana(g.get("membrane"))
    de_membrana = {"lipid_ext": lipidos_ff(membrana[0])[1]} if membrana else None
    texto = leap_in(c, numeracion, rel, membrana=de_membrana, metal=metal, guardar_soluto="solute_h.pdb",
                    frcmod_1264=frcmod_1264)
    cabecera = texto[:texto.index("mol = loadpdb")].splitlines()[1:]
    rc, log = tleap(destino, texto.replace("savepdb mol", "charge mol\nsavepdb mol"), "leap_soluto.in")
    errores, _ = errores_leap(log)
    q_soluto = re.findall(r"Total (?:unperturbed )?charge:\s*(-?[\d.]+)", log)
    soluto_h = os.path.join(destino, "solute_h.pdb")
    if errores or not os.path.exists(soluto_h) or not q_soluto:
        raise SystemExit("ERROR: tleap (the solute with the new ligand):\n  "
                         + "\n  ".join((errores or log.splitlines())[-20:]))
    ligando = dv.leer_residuo_pdb(soluto_h, res_viejo + 1)
    for f in ("leap_soluto.in", "solute_h.pdb"):
        os.remove(os.path.join(destino, f))
    # la carga del ligando nuevo: la del viejo más lo que cambia la del soluto (la misma protonación en los dos)
    q_padre = sum(padre.carga(r) for r in range(padre.n_soluto))
    carga_nueva = padre.carga(res_viejo) + float(q_soluto[-1]) - q_padre
    paso(f"the solute with {nuevo} ({len(ligando)} atoms, charge {carga_nueva:+.2f}. {viejo}: "
         f"{len(padre.top.atomos(res_viejo))} atoms, {padre.carga(res_viejo):+.2f})")

    # Los frames del padre: el de la pose (la réplica de docking) y el de cada réplica
    def marco(info, que):
        ruta = os.path.join(raiz, info["restart"])
        if not os.path.isfile(ruta) or sha256(ruta) != info["sha256"]:
            raise SystemExit(f"ERROR: {os.path.relpath(ruta)} ({que}) is not the restart of the parent that makep "
                             "system derive copied (run makep system derive again)")
        try:
            m = dv.leer_restart(ruta)
        except ValueError as e:
            raise SystemExit(f"ERROR: {e}")
        if len(m["xyz"]) != len(padre.top.nombres) or not m["caja"]:
            raise SystemExit(f"ERROR: {os.path.relpath(ruta)} ({que}) " + (
                "has no box" if len(m["xyz"]) == len(padre.top.nombres) else
                f"has {len(m['xyz'])} atoms and the topology of the parent {len(padre.top.nombres)}"))
        return m

    docking = marco(d["pose"], "the frame of the pose")
    marcos = {rep: marco(info, rep) for rep, info in d["replicas"].items()}
    a_frame = dv.invertir(d["a_cristal"])  # del PDB (el cristal) al frame de la pose
    pose = [(n, dv.aplicar(a_frame, xyz), h) for n, xyz, h in ligando]
    residuos_b = dv.bolsillo(padre, docking["xyz"], docking["caja"], res_viejo, op["pocket_distance"])
    atomos_b = dv.atomos_bolsillo(padre, residuos_b)
    if len(atomos_b) < 12:
        raise SystemExit(f"ERROR: only {len(atomos_b)} heavy atoms of the protein within {op['pocket_distance']:g} A "
                         f"of {viejo} {clave} in the frame of the pose: there is no pocket to superpose (is the "
                         "ligand bound there?)")
    viejos = [i for i in padre.top.atomos(res_viejo) if padre.top.z[i] > 1]
    # el ligando viejo de cada frame en la imagen de su bolsillo (sin reimaginar puede estar en otra)
    viejo_docking, _ = dv.junto_al_bolsillo(docking["xyz"], viejos, atomos_b, docking["caja"])
    ligandos, info_rep, avisos = {}, {}, []
    for rep, m in marcos.items():
        # la pose sobre el ligando viejo de esta réplica, y el bolsillo para los avisos: su RMSD y dónde está el
        # ligando viejo en su bolsillo frente al frame de la pose
        viejo_m, _ = dv.junto_al_bolsillo(m["xyz"], viejos, atomos_b, m["caja"])
        ll = dv.llevar_a_replica([xyz for _, xyz, _ in pose], [viejo_docking[i] for i in viejos],
                                 [viejo_m[i] for i in viejos], [docking["xyz"][i] for i in atomos_b],
                                 [m["xyz"][i] for i in atomos_b])
        ligandos[rep] = [(n, xyz, h) for (n, _, h), xyz in zip(pose, ll["xyz"])]
        info_rep[rep] = {"por": ll["por"], "rmsd_bolsillo": round(ll["rmsd_bolsillo"], 3),
                         "rmsd_ligando_viejo": round(ll["rmsd_ligando_viejo"], 3),
                         "rmsd_ajuste": None if ll["rmsd_ajuste"] is None else round(ll["rmsd_ajuste"], 3)}
        avisos += dv.avisos_pose(rep, ll["rmsd_bolsillo"], ll["rmsd_ligando_viejo"], op, viejo,
                                 partida_derivada(g["name"], rep), len(residuos_b), len(atomos_b),
                                 rmsd_ajuste=ll["rmsd_ajuste"])
    paso("the pose in each replica, " + ("onto the old ligand of each one: " if all(
        v["por"] == "ligando" for v in info_rep.values()) else "by its pocket: ") + ", ".join(
        f"{rep} pocket RMSD {v['rmsd_bolsillo']:.2f} A, old ligand {v['rmsd_ligando_viejo']:.2f} A in its pocket"
        + (f" and {v['rmsd_ajuste']:.2f} A superposed on itself" if v["rmsd_ajuste"] is not None else "")
        for rep, v in info_rep.items()))
    try:
        plan = dv.planear(padre, marcos, {rep: [(xyz, h, dv.es_dador(n)) for n, xyz, h in lig]
                                          for rep, lig in ligandos.items()},
                          res_viejo, carga_nueva, g["cation"], g["anion"], op)
        listas = dv.ranuras(padre, res_viejo, plan, list(marcos))
    except ValueError as e:
        raise SystemExit(f"ERROR: {e}{dv.nota_choque_llevada(str(e), info_rep, d['pose'].get('replica'))}")
    avisos += plan["avisos"]
    primera = next(iter(marcos))
    lista_h = listas[primera]
    for rep, v in plan["replicas"].items():
        cerca = [f"{padre.nombre(r, numeracion_padre)}@{padre.top.nombres[i]} {x:.2f} A" for x, r, i in v["contactos"]]
        print(f"  derive: {rep}: waters that clash with {nuevo} and are removed: {len(v['chocan'])}"
              + (f", {len(v['lejanas'])} bulk waters too (the same number in every replica)" if v["lejanas"] else "")
              + (f", {len(v['iones'])} bulk waters replaced by {', '.join(sorted({n for n, _ in v['iones']}))}"
                 if v["iones"] else "")
              + (f". Close to the protein or a cofactor (left to the minimization): {', '.join(cerca[:5])}"
                 if cerca else ""), flush=True)
    if plan["iones_quitados"]:
        print(f"  derive: counter-ions far from the solute removed: {len(plan['iones_quitados'])} ("
              + ", ".join(padre.nombre(r) for r in plan["iones_quitados"]) + ")", flush=True)

    # La topología: el sistema entero de la primera réplica en tleap, con los enlaces del padre
    de_padre = {ranura[1]: k + 1 for k, ranura in enumerate(lista_h) if ranura[0] == "p"}
    k_lig = next(k for k, ranura in enumerate(lista_h) if ranura[0] == "lig") + 1
    numeracion_h = sorted([(de_padre[n - 1], k, r) for n, (k, r) in numeracion_padre.items() if n - 1 in de_padre]
                          + [(k_lig, clave, nuevo)])
    sets = [(k_lig if n == res_viejo + 1 else de_padre[n - 1], a, tipo, q) for n, a, tipo, q in metal["sets"]]
    enlaces, cortes = dv.enlaces_hijo(padre, lista_h)
    caja = marcos[primera]["caja"]
    residuos = dv.ensamblar(padre, marcos[primera]["xyz"], lista_h, [(n, xyz) for n, xyz, _ in ligandos[primera]],
                            nuevo)
    dv.escribir_pdb_leap(os.path.join(destino, PDB_DERIVADO), residuos, cortes, caja)
    parm7 = os.path.join(destino, f"{g['name']}.parm7")
    cristal = [n for n, _, r in numeracion_h if r == "WAT"]
    explicitos, quitar = {e for e in enlaces if e[2] != e[0] + 1}, set()
    for intento in (1, 2):
        rc, log = tleap(destino, dv.texto_leap(cabecera, PDB_DERIVADO, explicitos, sets, cristal, caja, g["name"],
                                               quitar))
        with open(os.path.join(destino, "leap.out"), "w") as f:
            f.write(log)
        errores, avisos_leap = errores_leap(log)
        if errores or not os.path.exists(parm7) or os.path.getsize(parm7) == 0:
            raise SystemExit("ERROR: tleap could not build the derived system:\n  "
                             + "\n  ".join(([terminos_enlace(log)] if terminos_enlace(log) else [])
                                            + (errores or ["(see leap.log)"])[:25]))
        hijo = dv.Padre(parm7, len(numeracion_h))
        malos, faltan, sobran = dv.comparar_topologia(padre, hijo, lista_h, nuevo)
        if malos:
            raise SystemExit("ERROR: the topology that tleap built is not the one of the parent with the new ligand:"
                             "\n  " + "\n  ".join(malos))
        if not faltan and not sobran:
            break
        if intento == 2:
            raise SystemExit("ERROR: the bonds between residues of the derived topology are not those of the parent: "
                             + ", ".join(f"{a}@{x}-{b}@{y}" for a, x, b, y in sorted(faltan | sobran)[:8]))
        # los enlaces entre residuos seguidos que tleap no pone solo, y los que pone y el padre no tiene
        explicitos, quitar = explicitos | faltan, sobran
    paso(f"tleap ({len(hijo.top.nombres)} atoms, the bonds between residues of the parent"
         + (", in two passes" if intento == 2 else "") + ")")
    sobra = os.path.join(destino, f"{g['name']}_tleap.rst7")
    if os.path.exists(sobra):
        os.remove(sobra)
    if info_1264:
        info_1264.update(aplicar_1264(parm7, info_1264))
    catorce = catorce_sitios(parm7, mt.sitios_mcpb, numeracion_h, g.get("mcpb_14", su.DEFECTOS["mcpb_14"]))
    hmr = None
    if g.get("hmr") == "yes":  # como el padre (makep no lo pone por su cuenta)
        sin_hmr = f"{g['name']}_nohmr.parm7"
        os.replace(parm7, os.path.join(destino, sin_hmr))
        repartir_masa_h(os.path.join(destino, sin_hmr), parm7)
        hmr = f"{g['name']}.parm7"
    try:
        dv.poner_caja_top(parm7, dv.ifbox_top(top_padre), caja)
    except ValueError as e:
        raise SystemExit(f"ERROR: {e}")
    hijo = dv.Padre(parm7, len(numeracion_h))
    carga = carga_parm7(parm7)
    if abs(carga) > 0.01:
        raise SystemExit(f"ERROR: the total charge of the derived system is {carga:.3f} e, not 0 (the parent was "
                         f"neutral? charge of {nuevo}: {carga_nueva:+.2f})")
    # Las coordenadas de partida de cada réplica: las del restart del padre tal cual (sin pasar por el PDB), el
    # ligando en el orden de su plantilla y la caja de su frame con sus ángulos
    orden_lig = [hijo.top.nombres[i] for i in hijo.top.atomos(k_lig - 1)]
    for rep, m in marcos.items():
        por_nombre = {n: xyz for n, xyz, _ in ligandos[rep]}
        if sorted(por_nombre) != sorted(orden_lig):
            raise SystemExit(f"ERROR: the atoms of {nuevo} in the topology are not those of its pose")
        res_rep = dv.ensamblar(padre, m["xyz"], listas[rep], [(n, por_nombre[n]) for n in orden_lig], nuevo)
        xyz = [x for _, atomos in res_rep for _, x, _ in atomos]
        partida = partida_derivada(g["name"], rep)
        dv.escribir_restart(os.path.join(destino, partida), xyz, m["caja"],
                            titulo=f"derived from {os.path.basename(d['padre']['ruta'])} {rep}")
        info_rep[rep].update(partida=partida, sha256_partida=sha256(os.path.join(destino, partida)))
        if rep == primera:
            res_primera = res_rep
    shutil.copyfile(os.path.join(destino, partida_derivada(g["name"], primera)),
                    os.path.join(destino, f"{g['name']}.rst7"))
    # system_clean.pdb y numbering.txt del hijo: el soluto de la primera réplica (lo que leen verify y los análisis)
    with open(os.path.join(destino, "system_clean.pdb"), "w") as f:
        f.write(f"REMARK   solute of the derived system ({primera}, frame of the parent), all atoms\n")
        serial = 0
        for n, k, _ in numeracion_h:
            resn, atomos = res_primera[n - 1]
            m_k = re.match(r"(\S*?):(-?\d+)", k)
            for nombre, x, _ in atomos:
                serial += 1
                f.write(dv._linea("ATOM", serial, nombre, resn, m_k.group(1) if m_k else "", int(m_k.group(2))
                                  if m_k else n, x))
            if n - 1 in cortes:
                f.write("TER\n")
        f.write("END\n")
    verificar.escribir_numeracion(os.path.join(destino, "numbering.txt"), numeracion_h)
    paso(f"{g['name']}.parm7 and the starting coordinates of {', '.join(marcos)}")

    # system.json: lo del hijo y, de lo que no cambia, cómo lo preparó el build del padre (HEREDADAS_DERIVADO)
    padre_sj = utils_top.leer_sistema(os.path.join(raiz, dv.CARPETA_PADRE)) or {}
    etiquetas = utils_top._seccion_top(parm7, "RESIDUE_LABEL", 4)
    tipo_de = {r["clave"]: r["tipo"] for r in lista}
    en_sitio = {x[0] for x in metal["sets"]}
    iones_cristal = [f"{resn} {k}" for n, k, resn in numeracion if tipo_de.get(k) == "ion" and n not in en_sitio]
    mas = {ion: sum(1 for r in etiquetas if r == ion) - sum(1 for x in iones_cristal if su.IONES.get(
        x.split()[0], x.split()[0]) == ion) for ion in (g["cation"], g["anion"])}
    pares = min(mas.values())
    neutro = max(mas.values()) - pares
    for r, v in (mt.auto or {}).items():
        params_json = metodos.leer_json(su.ficheros_auto(r, carpeta)[2])
        v["versiones"] = params_json.get("versiones")
        v["torsiones_anillo"] = params_json.get("torsiones_anillo")
    ficheros_param = sorted({f for k, v in c["ligands"].items() if v == "yes" for f in c["parameters"][k].split()
                             if f.lower() != "mcpb"})
    ficheros_param += [os.path.relpath(os.path.join(pl["carpeta"], x), carpeta) for pl, _ in mt.sitios_mcpb
                       for x in (metales.FICHERO_SITIO, metales.FICHERO_FRCMOD)]
    aguas_cristal = dict(padre_sj.get("aguas_cristal") or {})
    aguas_cristal["montadas"] = sum(1 for _, _, r in numeracion_h if r in su.AGUAS)
    derivado = dict(d, opciones=op, plan=plan, cambios=[dv.texto_cambios(d)],
                    replicas={rep: dict(d["replicas"][rep], **info_rep[rep]) for rep in marcos},
                    bolsillo=[padre.nombre(r, numeracion_padre) for r in residuos_b], avisos=avisos,
                    residuo_hijo=k_lig - 1)
    derivado["padre"] = dict(d["padre"], residuos_soluto=len(numeracion_padre))
    partes = {
        "estado": None, "fecha": datetime.datetime.now().isoformat(timespec="seconds"),
        "job_id": os.environ.get("SLURM_JOB_ID"), "amberhome": os.environ.get("AMBERHOME"),
        "configuracion": c, "pdb": g["pdb"], "sha256_pdb": sha256(os.path.join(carpeta, g["pdb"])),
        "conf_leida": su.conf_estado(p, None), "conf": os.path.basename(su.ruta_conf(carpeta)),
        "sha256_conf": sha256(su.ruta_conf(carpeta)),
        "parametros": {f: sha256(os.path.join(carpeta, f)) for f in ficheros_param},
        "top": f"{g['name']}.parm7", "sha256_top": sha256(parm7), "rst7": f"{g['name']}.rst7",
        "sha256_rst7": sha256(os.path.join(destino, f"{g['name']}.rst7")), "hmr": hmr,
        "atomos": len(hijo.top.nombres), "residuos_soluto": len(numeracion_h),
        "aguas_topologia": sum(1 for r in etiquetas if r in su.AGUAS),
        "pares_sal": pares, "neutralizan": {"ion": max(mas, key=mas.get), "n": neutro} if neutro > 0 else None,
        "iones_sal": dict(padre_sj.get("iones_sal") or {"metodo": "pares"}, cationes=mas[g["cation"]],
                          aniones=mas[g["anion"]]),
        "carga": round(carga, 4), "atomos_pesados_añadidos": 0, "reconstruidos_tleap": [],
        "min_free": [], "avisos_tleap": avisos_leap[:50], "aguas_cristal": aguas_cristal,
        "parametros_makep": {r: {"metodo": v["metodo"], "carga": v["carga"], "versiones": v.get("versiones")}
                             for r, v in (mt.auto or {}).items()},
        "iones_cristal": iones_cristal,
        "lj1264": info_1264, "review": None, "decisiones": None, "montaje_sin_recalcular": None,
        "versiones": dict(versiones("ambertools"), **gaff_del_log(log)),
        "metales": [dict(x, catorce=c14) for x, c14 in zip(padre_sj.get("metales") or [], catorce)],
        "estereo": su.estereo_ligandos(c, lista),
        "renombrados": [{k: x[k] for k in ("resn", "clave", "fichero", "mapa", "rmsd", "simetrias", "invertidos")}
                        for x in mt.renombres],
        # (la protonación sobre el modelo es la del build del padre: aquí no se vuelve a mirar)
        "protonacion_modelo": {}}
    salida = escribir_sistema(partes, destino, carpeta, mt.auto, mt.sitios_mcpb,
                              "the derived topology does not have what was asked for", padre=padre_sj,
                              derivado=derivado)
    prim = plan["replicas"][primera]
    print(f"system: {g['name']}.parm7 in {os.path.relpath(destino, carpeta)}/, derived from "
          f"{os.path.basename(d['padre']['ruta'])} ({dv.texto_cambios(d)}): {len(hijo.top.nombres)} atoms, "
          f"{len(prim['chocan']) + len(prim['lejanas']) + len(prim['iones'])} waters less than the parent, "
          f"{mas[g['cation']]} {g['cation']} and {mas[g['anion']]} {g['anion']}, charge {carga:+.3f}. Starting "
          f"coordinates: " + ", ".join(f"{partida_derivada(g['name'], rep)} ({rep} of the parent"
                                       + (f" at {d['replicas'][rep]['ns']:.1f} ns" if d["replicas"][rep].get("ns")
                                          is not None else "") + ")" for rep in marcos))
    for x in avisos:
        print(f"  WARNING: {x}")
    for x in salida["estereo"]:
        print(f"  WARNING: {x['resn']} {x['clave']} is built with {su.texto_estereo(x)}, as it is in the pose. "
              "makep replicas stops until you decide (makep system says how)")
    print(f"  {os.path.relpath(os.path.join(destino, FICHERO_METODOS), carpeta)}: a draft of the methods section")
    return 0
