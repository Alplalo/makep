# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later
"""agua_comun.py: lo del agua (makep submit-hydration) que comparten el job (hydration.py, hidratacion.py) y
su informe en el portal (informe_agua.py): la residencia de un sitio en texto, el nombre de residuo de cada clase y los
colores del agua en 3D, y el estilo de los guiones de PyMOL.

Python 3.7 y la biblioteca estándar: lo importa el portal. Estaba en utils.py (lo de un solo job va a su <job>_comun.py,
no a utils)
"""


def texto_residencia(r):
    """La residencia de un sitio de agua (la de hidratacion.Residencia: {"tau_ps", "tipo"}) para el log del job y
    el report: "95.2 ps", "1.25 ns", con su cota ("< 3.33 ps": no se resuelve con el Δt; "> 49.9 ns": sin salidas en
    lo que estuvo ocupado), o "-" """
    tau = (r or {}).get("tau_ps")
    if tau is None:
        return "-"
    cota = {"<": "< ", ">": "> "}.get(r.get("tipo"), "")
    return cota + (f"{tau / 1000:.3g} ns" if tau >= 1000 else f"{tau:.3g} ps")


# El nombre de residuo de cada clase de residencia de un sitio de agua (hidratacion.CLASES), en water_sites.pdb y en
# los guiones de PyMOL del agua (hydration.pml del job y el que descarga el visor del report)
RESIDUO_CLASE = {"structural": "STR", "stable": "STB", "intermediate": "INT", "transient": "TRN"}

# El agua en 3D (el visor del report, el guion de PyMOL que descarga y hydration.pml del job), con los mismos colores
# en los tres (Okabe-Ito): cada clase de residencia un color, del azul (el agua se
# queda) al gris (cambia cada pocos ps); la densidad en gris pizarra (una malla azul se tragaba los sitios azules),
# las cavidades en púrpura y los saltos en bermellón. El radio de un sitio: RADIO_SITIO_AGUA[0] + [1] · su ocupación
COLOR_CLASE_AGUA = {"structural": "#0072B2", "stable": "#56B4E9", "intermediate": "#E69F00", "transient": "#BBBBBB"}

COLOR_SITIO_SIN_CLASE = "#8C8C8C"   # los sitios de resultados de antes de la residencia
COLOR_DENSIDAD_AGUA, COLOR_CAVIDAD_AGUA, COLOR_SALTO_AGUA = "#5F6B76", "#CC79A7", "#D55E00"

RADIO_SITIO_AGUA = (0.35, 0.45)


def pml_estilo_agua(nivel, cavidades=False, saltos=False, rotulos=(), lipidos=(), membrana=False):
    """Las órdenes de PyMOL del aspecto del agua en 3D, las mismas en hydration.pml del job y en el guion que descarga
    el visor del report, sobre los objetos prot (la proteína en cinta, los ligandos en varillas), sites (un O por
    sitio: su clase en el nombre del residuo, RESIDUO_CLASE, su ocupación en q, log10 de su residencia en ps en b, la
    cadena W junto a la proteína y X en el agua de alrededor), water (la densidad en veces el agua de referencia: una
    malla a `nivel`), channels (la capa de las cavidades, si cavidades) y hops (los saltos, un CGO, si saltos).
    rotulos: [(x, y, z, texto ASCII)], uno por cavidad. lipidos: los nombres de residuo de los lípidos que trae prot
    (hydration.pml carga reference.pdb): van aparte, en líneas y apagados (lipids), y sus fósforos son la membrana.
    membrana: el objeto membrane (los fósforos) ya está cargado (el guion del visor). Tres escenas: overview, long_lived
    y paths"""
    def hexa(c):
        return "0x" + c.lstrip("#")
    clases = ("structural", "stable", "intermediate", "transient")
    lineas = ["# the protein (the first frame) as a cartoon, its ligands in sticks", "hide everything, prot"]
    if lipidos:
        sel = "+".join(lipidos)
        lineas += ["# the lipids apart (lines, off) and their phosphorus atoms as the planes of the membrane",
                   f"create lipids, prot and resn {sel}", f"remove prot and resn {sel}",
                   "create membrane, lipids and elem P", "hide everything, lipids", "show lines, lipids",
                   "disable lipids"]
    if lipidos or membrana:
        lineas += ["hide everything, membrane", "show spheres, membrane", "set sphere_scale, 0.55, membrane",
                   "color grey70, membrane"]
    lineas += ["show cartoon, prot and polymer",
              "show sticks, prot and not polymer and not elem H", "color grey80, prot and (polymer or elem C)",
              "set cartoon_transparency, 0.25",
              f"# the density of the water (times the reference water) as a mesh at {nivel}",
              f"isomesh water_mesh, water, {nivel}", f"color {hexa(COLOR_DENSIDAD_AGUA)}, water_mesh",
              "set mesh_width, 0.6",
              "# the hydration sites: the colour is the class of their residence (structural, stable, intermediate,",
              "# transient), the size their occupancy (q), log10 of the residence in ps in b",
              "hide everything, sites", f"alter sites, vdw = {RADIO_SITIO_AGUA[0]} + {RADIO_SITIO_AGUA[1]} * q",
              "show spheres, sites", "set sphere_scale, 1.0, sites", f"color {hexa(COLOR_SITIO_SIN_CLASE)}, sites"]
    lineas += [f"color {hexa(COLOR_CLASE_AGUA[c])}, sites and resn {RESIDUO_CLASE[c]}" for c in clases]
    lineas += [f"select {c}_sites, sites and resn {RESIDUO_CLASE[c]}" for c in clases]
    lineas += ["select protein_sites, sites and chain W", "select bulk_sites, sites and chain X",
               "select site_residues, byres (prot and polymer within 4 of (sites and resn STR+STB))", "deselect"]
    if cavidades:
        lineas += ["# the cavities with water of the interior", "isosurface channels_surface, channels, 0.5",
                   f"color {hexa(COLOR_CAVIDAD_AGUA)}, channels_surface", "set transparency, 0.5, channels_surface"]
    lineas += [f'pseudoatom cavity_labels, pos=[{x:.2f}, {y:.2f}, {z:.2f}], label="{texto}"'
               for x, y, z, texto in rotulos]
    if rotulos:
        lineas += ["hide everything, cavity_labels", "show labels, cavity_labels",
                   "set label_color, black, cavity_labels"]
    lineas += ["# three scenes (the Scene menu, or Page Up and Page Down)", "bg_color white", "orient prot",
               "hide spheres, bulk_sites"] + (["disable hops"] if saltos else [])
    lineas += ["scene overview, store, The density of the water and the hydration sites next to the protein",
               "hide spheres, sites and not resn STR+STB", "show lines, site_residues and not name N+C+O",
               "disable water_mesh"] + (["disable channels_surface"] if cavidades else [])
    lineas += (["disable cavity_labels"] if rotulos else []) + [
        "scene long_lived, store, The structural and stable sites and the residues around them",
        "hide lines, site_residues", "show spheres, protein_sites"]
    lineas += (["enable channels_surface"] if cavidades else []) + (["enable cavity_labels"] if rotulos else [])
    lineas += (["enable hops"] if saltos else []) + [
        "scene paths, store, The cavities with water and the hops of the water between sites", "scene overview, recall"]
    return "\n".join(lineas) + "\n"
