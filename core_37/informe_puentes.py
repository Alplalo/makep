# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Los puentes salinos y de hidrógeno de la proteína (el job bridges: bridges_results/summary.json) en makep report y
makep compare: su ocupación en la dinámica; en compare, los que ganan o
pierden un estado frente a otro, con el intervalo de sus errores por bloques. Antes vivía en report.py y compare.py:
pares_puentes y corte_salino se quedan en compare (los usa también el
cambio de protonación). Solo biblioteca estándar (portal, Python 3.7).
"""

import glob
import os
import re
import statistics

import compare
import piezas
from piezas import figuras_job, plegable, tabla
from tema import e
from utils import leer_json
from metodos_proyecto import _opcion, _sobre

MAX_PARES = 25  # pares de la tabla de varias réplicas sin estados


def seccion(max_filas=25):
    """Puentes salinos y puentes de H de la proteína (makep submit-bridges): los principales"""
    datos = leer_json("bridges_results/summary.json", tipo=dict)
    if datos is None:
        return ""
    minimo = datos.get("min_ocupacion", 10)
    salinos = [x for x in datos.get("puentes_salinos") or [] if x["ocupacion"] >= minimo]
    # los de cadena lateral, por los frames con la cadena lateral en el puente (ocupacion_lateral): antes por todos
    # los del par, y uno con el puente de los esqueletos en 2 de 3 frames salía al 100 % en vez del 33 %. Un
    # bridges de antes no la tiene: su ocupación de todo el par, y la nota lo dice (status lo da por desactualizado)
    antiguo = any("ocupacion_lateral" not in x for x in datos.get("hbonds") or [])

    def lateral(x):
        return x["ocupacion"] if antiguo else x["ocupacion_lateral"]
    laterales = sorted((x for x in datos.get("hbonds") or [] if x.get("clase") != "bb-bb" and lateral(x) >= 50),
                       key=lambda x: -lateral(x))
    if not salinos and not laterales:
        return ""
    partes = ["<h2 id='bridges'>Salt bridges and H bonds of the protein</h2>"]
    if salinos:
        partes.append(tabla(["Acid", "Base", "Occupancy"],
                            [(e(x["acido"]), e(x["base"]), e(f"{x['ocupacion']:.0f} %")) for x in salinos[:max_filas]],
                            numericas=(2,)))
        partes.append(f"<p class='nota'>Salt bridges: the charged groups of the acid and the base with two atoms at "
                      f"most {datos.get('cutoff', 4):g} Å apart, "
                      f"those above {minimo:g} % ({len(salinos)}"
                      + (f", the first {max_filas} here" if len(salinos) > max_filas else "") + ").</p>")
    if laterales:
        partes.append(plegable(f"H bonds with side chains above 50 % ({len(laterales)})", tabla(
            ["Residues", "Type", "Occupancy", "With the backbones too", "Atoms"],
            [(e("–".join(x["par"])), e(x["clase"]), e(f"{lateral(x):.0f} %"), e(f"{x['ocupacion']:.0f} %"),
              e(", ".join(x.get("atomos") or []))) for x in laterales], numericas=(2, 3))
            + "<p class='nota'>" + ("⚠ An earlier bridges job: its occupancy counts also the frames with only a bond "
                                    "between the backbones of the two residues (makep pipeline --outdated redoes it). "
                                    if antiguo else "")
            + "Occupancy = % of frames with a side chain atom in the bond. With the backbones too = % of frames with "
              "any H bond between the two residues.</p>"))
    partes.append("<p class='nota'>All of them in bridges_results/ (saltbridges.dat, hbonds.dat). makep compare says "
                  "which ones are gained and lost from one state to another.</p>")
    partes.append(figuras_job(sorted(glob.glob("plots_bridges/*.png")), ("saltbridges",)))  # (repite la tabla)
    return "".join(partes)


def texto_cortes(cortes, nombres):
    """'4 Å in r1 · r2, 3.5 Å in r3' de {índice: corte} (los de cada corte, por sus nombres)"""
    por = {}
    for i, v in cortes.items():
        por.setdefault(v, []).append(nombres[i])
    return ", ".join((f"{v:g} Å" if v is not None else "not recorded") + " in " + " · ".join(ns)
                     for v, ns in por.items())


def tabla_puentes(cmp, tabla=piezas.tabla):
    """Los puentes salinos y de H de la proteína (makep submit-bridges) que se ganan y se pierden en cada grupo
    frente al de referencia (por los números del PDB de los dos residuos), o los principales si no hay grupos. Los
    salinos solo se comparan entre carpetas con el mismo corte (--cutoff): con 4 Å en una y 3,5 en otra, GLU23-TYR1
    salía perdido (92 -> 0 %) con los mismos frames. Los de H, siempre (el criterio de cpptraj, fijo)"""
    carpetas, nombres = cmp.carpetas, cmp.nombres
    datos = []
    for c in carpetas:
        datos.append(leer_json(os.path.join(c, "bridges_results", "summary.json")))
    con = [i for i, d in enumerate(datos) if d]
    if not con:
        return ""
    g = cmp.grupos
    ref = cmp.referencia
    por = {i: compare.pares_puentes(datos[i]) for i in con}
    corte = {i: compare.corte_salino(datos[i]) for i in con}
    criterio = (f" Salt bridge: the charged groups of the acid and the base with two atoms within "
                f"{next(iter(corte.values())):g} Å."
                if len(set(corte.values())) == 1 and None not in corte.values() else "")
    if not ref:  # sin grupos: los principales, con su ocupación en cada réplica
        def orden(k):
            """El de la regla (la mayor ocupación en una réplica), con la media en los empates y luego el par: por la
            media, uno al 100 % en una sola réplica se quedaba fuera de una tabla cuya nota lo prometía"""
            vs = [por[i].get(k, ("", 0, None))[1] for i in con]
            return -max(vs), -statistics.mean(vs), k
        pasan = sorted({k for i in con for k, (_, v, _) in por[i].items() if v >= 50}, key=orden)
        claves = pasan[:MAX_PARES]
        if not claves:
            return ""
        cuantos = (f"{len(pasan)} pair{'s' if len(pasan) != 1 else ''}, "
                   + (f"the first {MAX_PARES} here" if len(pasan) > MAX_PARES else "all here"))
        filas = [[e(k[0]), e(next(por[i][k][0] for i in con if k in por[i]))]
                 + [e(f"{por[i][k][1]:.0f} %") if k in por[i] else "0 %" for i in con] for k in claves]
        return ("<h2>Salt bridges and H bonds of the protein</h2>"
                + tabla(["Type", "Pair"] + [nombres[i] for i in con], filas)
                + f"<p class='nota'>Those at 50 % or more in some replica: {cuantos}, by their highest occupancy in "
                  "any replica and then by their mean (H bonds between backbones are left out: secondary structure)."
                + e(criterio)
                + ("" if criterio else e(" ⚠ The salt bridge cutoff is not the same in all the replicas ("
                                         + texto_cortes(corte, nombres) + "): their salt bridge occupancies are "
                                         "not comparable. makep submit-bridges --cutoff with one value in all"))
                + "</p>")
    grupos = list(dict.fromkeys(g["grupo"][i] for i in con))
    if ref not in grupos:
        return ""

    def ocupaciones(grupo, k):
        return [por[i].get(k, ("", 0.0, None))[1] for i in con if g["grupo"][i] == grupo]

    def errores(grupo, k):
        """Los errores por bloques de las réplicas del grupo (0 si el par no está: nunca, sin error), o None si
        alguna es de un bridges que no los da"""
        if not all(datos[i].get("errores") == "bloques" for i in con if g["grupo"][i] == grupo):
            return None
        return [por[i][k][2] or 0.0 if k in por[i] else 0.0 for i in con if g["grupo"][i] == grupo]
    import tarjeta_interacciones
    from utils import numeracion_proyecto
    numeracion = {i: numeracion_proyecto(carpetas[i]) for i in con}

    def ausente(et, grupo):
        """Lo que tiene el grupo en lugar de un residuo del par ('ASN A:70' en D70N), o None si los tiene los dos"""
        for r in re.sub(r" \(.*\)$", "", et).split("–"):
            for i in con:
                if g["grupo"][i] == grupo and numeracion[i]:
                    otro = compare.residuo_en(r.strip(), numeracion[i])
                    if otro is not None:
                        return otro or "nothing"
                    break
        return None
    claves = {k for i in con for k in por[i]}
    filas, sin_par, ausentes, otro_corte, de_donde_sale = [], False, [], [], set()
    for grupo in grupos:
        if grupo == ref:
            continue
        # los salinos, solo con el mismo corte en las réplicas de los dos grupos: con otro, la ocupación cambia sin
        # que cambie nada en la dinámica
        de_los_dos = {i: corte[i] for i in con if g["grupo"][i] in (grupo, ref)}
        salinos = len(set(de_los_dos.values())) == 1 and None not in de_los_dos.values()
        if not salinos:
            otro_corte.append(f"{grupo} against {ref}: " + texto_cortes(de_los_dos, nombres))
        cambios = []
        for k in claves:
            if k[0] == "salt bridge" and not salinos:
                continue
            vg, vr = ocupaciones(grupo, k), ocupaciones(ref, k)
            # más que el intervalo del 95 % de la diferencia: con 2 o más réplicas en los dos, la t de Welch (como el
            # ΔRMSF), y con una réplica en un grupo, el de los errores por bloques (tarjeta_interacciones.diferencia,
            # la regla de las interacciones). Antes, con una réplica bastaba |Δ| >= 30 puntos
            delta, ic, de_donde = tarjeta_interacciones.diferencia(vg, vr, errores(grupo, k), errores(ref, k))
            if abs(delta) < cmp.cambio or (ic is not None and abs(delta) <= ic):
                continue
            et_ref = next((por[i][k][0] for i in con if k in por[i] and g["grupo"][i] == ref), None)
            et = (next((por[i][k][0] for i in con if k in por[i] and g["grupo"][i] == grupo), None)
                  or et_ref or next(por[i][k][0] for i in con if k in por[i]))
            # un residuo del par que el grupo no tiene (la Asp70 en D70N): no es un puente perdido, no puede estar
            otro = ausente(et_ref, grupo) if delta < 0 and et_ref else None
            cambios.append((-(abs(delta)), k[0], et, delta, vr, vg, ic, otro, de_donde))
        for _, tipo, et, delta, vr, vg, ic, otro, de_donde in sorted(cambios)[:compare.MAX_CAMBIOS]:
            sin_par |= ic is None
            de_donde_sale.add(de_donde)
            if otro and otro not in ausentes:
                ausentes.append(otro)
            filas.append([e(grupo), e("absent" if otro else "gained" if delta > 0 else "lost"), e(tipo), e(et),
                          e(" · ".join(f"{v:.0f}" for v in vr)),
                          e(f"- ({otro})" if otro else " · ".join(f"{v:.0f}" for v in vg)),
                          e(f"{delta:+.0f}" + (f" ± {ic:.0f}" if ic is not None else ""))])
    aviso_corte = ("<p class='nota'>⚠ Salt bridges are not compared where the cutoff is not the same ("
                   + e(". ".join(otro_corte)) + "): with another cutoff the occupancy changes although the dynamics "
                   "does not. Only their H bonds are compared there. makep submit-bridges --cutoff with one value in "
                   "all to compare them.</p>") if otro_corte else ""
    if not filas:
        return (f"<h2>Salt bridges and H bonds against {e(ref)}</h2>{aviso_corte}<p class='nota'>No pair changes its "
                f"occupancy by {cmp.cambio:g} points or more (and more than its 95 % interval).{e(criterio)}</p>")
    notas = (f"From makep submit-bridges. Pairs of residues (by their PDB numbers) whose mean occupancy changes "
             f"{cmp.cambio:g} points or more against {e(ref)} and more than the 95 % interval of the "
             "difference")
    # de dónde sale el intervalo de las filas que hay (como en las interacciones)
    origen = [texto for clave, texto in (
        ("replicas", "Welch's t over the replicas"),
        ("mixed", "with one replica in a group, from the replicas of the other group and the block error of that one"),
        ("blocks", "with one replica in each group, from their block errors, which says nothing of the difference "
                   "between replicas")) if clave in de_donde_sale]
    notas += (f" ({'. '.join(origen)})" if origen else "") + (
        ", up to " + str(compare.MAX_CAMBIOS) + " per group. H bonds between backbones are left out (secondary structure). "
        "(bb-sc) = backbone with side chain, (sc-sc) = between side chains." + e(criterio))
    if sin_par:
        notas += (" Δ without ±: no interval (a group with one replica and a makep submit-bridges without block "
                  "errors, from before 12/2026: it may be noise).")
    if ausentes:
        notas += (" absent: the group does not have that residue (in parentheses, what it has there: "
                  + ", ".join(ausentes) + "), so it cannot make that bond.")
    return (f"<h2>Salt bridges and H bonds against {e(ref)}</h2>" + aviso_corte
            + tabla(["Group", "", "Type", "Pair", f"% in {ref} (each replica)", "% in the group", "Δ (95 % CI)"],
                    filas)
            + f"<p class='nota'>{notas}</p>")


def tabla_compare(cmp, tabla=piezas.tabla):
    """La sección de los puentes en makep compare (y en el report del proyecto): tabla_puentes"""
    return tabla_puentes(cmp, tabla=tabla)


# El criterio de hbond de cpptraj sin opciones (el de bridges.py, que no le da dist ni angle): D-A <= 3,0 Å y
# D-H...A >= 135 grados
HBOND_CPPTRAJ = (3.0, 135.0)


def parrafo_metodos(ms, n, cita):
    """Las frases de methods.txt de bridges (metodos_proyecto.texto_analisis las junta en el orden de
    ORDEN_PARRAFOS): ms, sus [(réplica, metadatos)]; n, las réplicas del proyecto; cita(clave), su referencia"""
    frases = []
    cortes = [x for x in _opcion(ms, "cutoff") if x is not None]
    con_fosfatos = any(x for x in _opcion(ms, "fosfatos"))
    # la versión 3: los grupos cargados por los enlaces de la topología (los de interactions)
    por_enlaces = all((m.get("metodo") or 1) >= 3 for _, m in ms)
    corte = f"{cortes[0]:g} Å" if len(cortes) == 1 else "the cutoff"
    frases.append(("Salt bridges within the protein were counted between its charged groups, found from the bonds "
                   "of the topology as for the ligand interactions (carboxylate, phosphate, sulfate, thiolate and "
                   "phenolate as acids, ammonium, guanidinium and imidazolium as bases), when an atom of an acidic "
                   f"group was within {corte} of one of a basic group, and the hydrogen bonds " if por_enlaces else
                   "Salt bridges within the protein were counted when a carboxylate oxygen of Asp, Glu or a C "
                   "terminus" + (", or a non-bridging phosphate oxygen of a phosphorylated residue,"
                                 if con_fosfatos else "")
                   + " was within " + corte
                   + " of a nitrogen of Lys, Arg, doubly protonated His or an N terminus, and the hydrogen bonds ")
                  + "between its residues were counted with cpptraj (donor-acceptor distance up to "
                  f"{HBOND_CPPTRAJ[0]:g} Å and donor-H-acceptor angle of at least {HBOND_CPPTRAJ[1]:g} degrees)"
                  f"{_sobre(ms, n)}, both as the % of frames in which each pair of residues is bridged"
                  # la versión 2: la ocupación de un puente de H con cadena lateral, con sus frames
                  + (" (for a hydrogen bond with a side chain, the frames with a side-chain atom in the bond)"
                     if all((m.get("metodo") or 1) >= 2 for _, m in ms) else "") + ".")
    return frases
