#!/usr/bin/env python3
# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: GPL-3.0-or-later
"""
PROPKA (y pdb2pqr con PROPKA) más deprisa, con los mismos resultados (makep system review).

Uso: <python del entorno> propka_rapido.py propka3|pdb2pqr30 [argumentos del programa]

En un cristal con muchas copias de la proteína (5A0U, 8 cadenas: 5 min PROPKA y 6 pdb2pqr) casi todo el tiempo se va
en bucles de PROPKA que, para cada grupo, miran todos los átomos o todos los grupos del cristal, aunque solo cuenten
los de cerca. Aquí se llama al mismo código de PROPKA, pero solo con lo que puede contar, en el mismo orden (las sumas
salen idénticas, bit a bit):

- `energy.radial_volume_desolvation`: los átomos pesados a menos de `desolv_cutoff` (20 Å) del grupo
- `determinants.set_backbone_determinants`: los grupos de la cadena principal a menos del `cutoff2` del puente de H
  (como mucho 4 Å)
- `determinants.set_determinants`: las parejas de grupos de cadenas laterales a menos de `coulomb_cutoff2` (10 Å)
- `determinants.set_ion_determinants`: `get_ions()` una vez (PROPKA la rehace para cada grupo titulable)
- `energy.backbone_reorganization`: los C=O de la cadena principal a menos de 6 Å (`UNK_BACKBONE_DISTANCE1`)
- `coupled_groups.identify_non_covalently_coupled_groups`: las parejas de grupos con alguna interacción entre ellas
  (con las demás la energía de interacción es 0 y PROPKA vuelve sin hacer nada)
- `ConformationContainer.calculate_folding_energy`: solo los grupos titulables (los demás suman 0)
- `iterative.find_iterative` y `ConformationContainer.find_group` (dentro de `average_of_conformations`): con un índice
  por la etiqueta en vez de recorrer la lista

Todo con un margen (`MARGEN`): lo que se deja fuera está lejos de verdad. Solo si el código de esas funciones es el
de la PROPKA con el que se comprobó (`HUELLAS`, PROPKA 3.5.1): con otra, o sin numpy, PROPKA va como siempre
"""
import hashlib
import inspect
import sys

# Margen de lo que se mira de más (Å)
MARGEN = 1.0

# sha256 (12 cifras) del código de lo que se cambia o de lo que se da por supuesto, en PROPKA 3.5.1
HUELLAS = {
    'Group.__eq__': '14b2d4b1a005',
    'Group.calculate_folding_energy': 'f36e486230ae',
    'VersionA.get_backbone_hydrogen_bond_parameters': '39e60404bb68',
    'add_determinants': 'e4323ac3a738',
    'average_of_conformations': '4ecf5ef8f5b4',
    'backbone_reorganization': '9c9e7c77a384',
    'calculate_folding_energy': '2ad39591894a',
    'calculate_pka': 'db02b0148f55',
    'find_group': 'dacb7cee2ac7',
    'find_iterative': '2e787a928097',
    'get_interaction': '63c8c519b4c7',
    'get_non_hydrogen_atoms': 'e893e1bfe302',
    'identify_non_covalently_coupled_groups': '316f7dbcbb84',
    'is_coupled_protonation_state_probability': '98f8194db110',
    'radial_volume_desolvation': '743a6d53d3b9',
    'set_backbone_determinants': '217e3dee142c',
    'set_determinants': '5a70ae1d945c',
    'set_ion_determinants': '999a0d16316d',
    'swap_interactions': 'da33dd89c18f',
    'transfer_determinant': '391d1fcd33d0',
}

_original = {}
_contenedor = {}
_iterativos = {}


def _xyz(objetos):
    import numpy
    return numpy.array([[o.x, o.y, o.z] for o in objetos], dtype=float)


def _cerca(xyz, punto, corte):
    """Índices (en orden) de los puntos de xyz a menos de corte de punto"""
    import numpy
    d = xyz - numpy.asarray(punto, dtype=float)
    return numpy.nonzero(numpy.einsum("ij,ij->i", d, d) < corte * corte)[0]


def _desolvacion(parameters, group):
    """radial_volume_desolvation de PROPKA con solo los átomos pesados que pueden contar (en su orden)"""
    cont = group.atom.conformation_container
    datos = _contenedor.get("datos")
    if datos is None or datos[0] is not cont:
        return _original["desolvacion"](parameters, group)
    _, atomos, xyz = datos
    corte = max(parameters.desolv_cutoff_squared, parameters.buried_cutoff_squared) ** 0.5 + MARGEN
    lista = [atomos[i] for i in _cerca(xyz, (group.x, group.y, group.z), corte)]
    cont.get_non_hydrogen_atoms = lambda: lista
    try:
        return _original["desolvacion"](parameters, group)
    finally:
        del cont.get_non_hydrogen_atoms


def _calcular_pka(self, version, options):
    """ConformationContainer.calculate_pka con los átomos pesados de este contenedor a mano para la desolvatación"""
    atomos = self.get_non_hydrogen_atoms()
    _contenedor["datos"] = (self, atomos, _xyz(atomos)) if atomos else None
    try:
        return _original["calcular_pka"](self, version, options)
    finally:
        _contenedor.pop("datos", None)


def _esfera(atomos):
    """(centro, radio) de unos átomos"""
    import numpy
    xyz = _xyz(atomos)
    centro = xyz.mean(axis=0)
    return centro, float(numpy.sqrt(((xyz - centro) ** 2).sum(axis=1)).max())


def _puentes_cadena(titratable_groups, backbone_groups, version):
    """set_backbone_determinants de PROPKA, cada grupo titulable solo con los de la cadena principal que llegan"""
    import numpy
    from propka.version import VersionA
    original = _original["puentes_cadena"]
    p = getattr(version, "parameters", None)
    # Con otra versión de los parámetros el corte puede salir de otro sitio
    if type(version) is not VersionA or p is None or not backbone_groups:
        return original(titratable_groups, backbone_groups, version)
    cortes = [v[2] for d in (p.backbone_CO_hydrogen_bond, p.backbone_NH_hydrogen_bond) for v in d.values()]
    if not cortes:
        return original(titratable_groups, backbone_groups, version)
    corte = max(cortes) + MARGEN
    # Cada grupo de la cadena principal con la esfera de todos sus átomos de interacción (con ácidos y con bases)
    centros, radios, validos = [], [], []
    for g in backbone_groups:
        atomos = list(g.interaction_atoms_for_acids) + list(g.interaction_atoms_for_bases)
        c, r = _esfera(atomos) if atomos else (numpy.zeros(3), 0.0)
        centros.append(c)
        radios.append(r)
        validos.append(bool(atomos))
    centros, radios, validos = numpy.array(centros), numpy.array(radios), numpy.array(validos)
    for tg in titratable_groups:
        atomos = tg.interaction_atoms_for_acids
        if not atomos:
            continue
        c, r = _esfera(atomos)
        d = numpy.sqrt(((centros - c) ** 2).sum(axis=1))
        cerca = numpy.nonzero(validos & (d - radios - r < corte))[0]
        if len(cerca):
            original([tg], [backbone_groups[i] for i in cerca], version)


def _iones(conformation_container, version):
    """set_ion_determinants de PROPKA con get_ions() hecho una vez"""
    iones = conformation_container.get_ions()
    conformation_container.get_ions = lambda: iones
    try:
        return _original["iones"](conformation_container, version)
    finally:
        del conformation_container.get_ions


def _reorganizacion(parametros, conformation):
    """backbone_reorganization de PROPKA, cada grupo solo con los C=O de la cadena principal que llegan"""
    import propka.energy as energia
    original = _original["reorganizacion"]
    titulables = conformation.get_backbone_reorganisation_groups()
    bbc = conformation.get_backbone_co_groups()
    if not titulables or not bbc:
        return original(parametros, conformation)
    # El átomo que mira PROPKA es el primero de los de interacción con ácidos o con bases (según el grupo): los dos.
    # Un grupo sin ellos va siempre (PROPKA daría el mismo error)
    puntos, de_grupo, siempre = [], [], []
    for k, g in enumerate(bbc):
        listas = [x for x in (g.interaction_atoms_for_acids, g.interaction_atoms_for_bases) if x]
        if len(listas) < 2:
            siempre.append(k)
        for x in listas:
            puntos.append(x[0])
            de_grupo.append(k)
    xyz = _xyz(puntos) if puntos else None
    corte = energia.UNK_BACKBONE_DISTANCE1 + MARGEN
    try:
        for tg in titulables:
            cerca = set(siempre)
            if xyz is not None:
                cerca.update(de_grupo[i] for i in _cerca(xyz, (tg.x, tg.y, tg.z), corte))
            lista = [bbc[k] for k in sorted(cerca)]
            conformation.get_backbone_reorganisation_groups = lambda tg=tg: [tg]
            conformation.get_backbone_co_groups = lambda lista=lista: lista
            original(parametros, conformation)
    finally:
        for nombre in ("get_backbone_reorganisation_groups", "get_backbone_co_groups"):
            conformation.__dict__.pop(nombre, None)


def _acoplados(self, conformation, verbose=True):
    """
    identify_non_covalently_coupled_groups de PROPKA (cada pareja de grupos titulables) solo con las parejas que
    tienen alguna interacción (un determinante coulomb o sidechain de uno con el otro): con las demás la energía de
    interacción es 0, is_coupled_protonation_state_probability vuelve sin hacer nada y no se acoplan. Las mismas
    parejas en el mismo orden (cada llamada cambia y deja como estaban los determinantes de la pareja)
    """
    original = _original["acoplados"]
    p = conformation.parameters
    minimo = getattr(p, "min_interaction_energy", None)
    if (conformation.non_covalently_coupled_groups or not self.do_prot_stat
            or not isinstance(minimo, (int, float)) or minimo < 0.0):
        return original(self, conformation, verbose)
    self.parameters = p
    grupos = conformation.get_titratable_groups()
    por_etiqueta = {}
    for i, g in enumerate(grupos):
        por_etiqueta.setdefault(g.label, []).append(i)
    # unidos[i]: los j con un determinante de i cuyo grupo es j (como lo mira get_interaction: grupo_j == det.group)
    unidos = [set() for _ in grupos]
    for i, g in enumerate(grupos):
        for det in g.determinants["sidechain"] + g.determinants["coulomb"]:
            for j in por_etiqueta.get(getattr(det.group, "label", None), ()):
                if grupos[j] == det.group:
                    unidos[i].add(j)
    for i in range(len(grupos)):
        for j in list(unidos[i]):
            unidos[j].add(i)
    for i, grupo1 in enumerate(grupos):
        # el bucle de PROPKA para en el primer grupo2 igual a grupo1 (él mismo, o uno antes con su misma etiqueta)
        tope = next((j for j in por_etiqueta[grupo1.label] if grupo1 == grupos[j]), len(grupos))
        for j in sorted(unidos[i]):
            if j >= tope:
                break
            grupo2 = grupos[j]
            if grupo1 not in grupo2.non_covalently_coupled_groups and self.do_prot_stat:
                data = self.is_coupled_protonation_state_probability(
                    grupo1, grupo2, conformation.calculate_folding_energy)
                if data["coupling_factor"] > 0.0:
                    grupo1.couple_non_covalently(grupo2)
    # Lo de PROPKA sin grupos que mirar: escribe lo mismo (la cabecera no depende de esto, y lo de los acoplados ya
    # está hecho)
    conformation.get_titratable_groups = lambda: []
    try:
        return original(self, conformation, verbose)
    finally:
        del conformation.get_titratable_groups


def _determinantes(propka_groups, version, options=None):
    """
    set_determinants de PROPKA (cada pareja de grupos de cadenas laterales a menos de coulomb_cutoff2, 10 Å) con
    solo las parejas que están cerca, en el mismo orden: el bucle de PROPKA para, para cada grupo1, en el primer
    grupo2 igual a él o unido covalentemente a él, y hasta ahí solo hace algo con los que están a menos del corte
    """
    import propka.calculations as calculos
    import propka.determinants as determinantes
    import propka.iterative as iterativo
    corte = getattr(getattr(version, "parameters", None), "coulomb_cutoff2", None)
    grupos = propka_groups
    if not isinstance(grupos, list) or len(grupos) < 2 or not isinstance(corte, (int, float)):
        return _original["determinantes"](propka_groups, version, options)
    xyz = _xyz(grupos)
    por_etiqueta = {}
    for i, g in enumerate(grupos):
        por_etiqueta.setdefault(g.label, []).append(i)
    iterative_interactions = []
    for i, group1 in enumerate(grupos):
        # Group.__eq__ pide la misma etiqueta: el tope solo puede estar en los de esas etiquetas
        etiquetas = {group1.label} | {getattr(c, "label", None) for c in group1.covalently_coupled_groups}
        tope = len(grupos)
        for j in sorted(j for e in etiquetas for j in por_etiqueta.get(e, ())):
            group2 = grupos[j]
            if group1 == group2 or group2 in group1.covalently_coupled_groups:
                tope = j
                break
        for j in _cerca(xyz[:tope], (group1.x, group1.y, group1.z), corte + MARGEN):
            group2 = grupos[j]
            distance = calculos.distance(group1, group2)
            if distance < version.parameters.coulomb_cutoff2:
                interaction_type = version.parameters.interaction_matrix.get_value(group1.type, group2.type)
                if interaction_type == 'I':
                    iterativo.add_to_determinant_list(group1, group2, distance, iterative_interactions,
                                                      version=version)
                elif interaction_type == 'N':
                    determinantes.add_determinants(group1, group2, distance, version)
    iterativo.add_determinants(iterative_interactions, version)


def _energia_plegado(self, ph=None, reference=None):
    """ConformationContainer.calculate_folding_energy de PROPKA sin los grupos no titulables (dan 0.00)"""
    ddg = 0.0
    for group in self.groups:
        if group.titratable:
            ddg += group.calculate_folding_energy(self.parameters, ph=ph, reference=reference)
    return ddg


def _buscar_iterativo(pair, iteratives):
    """find_iterative de PROPKA (el último iterativo de cada grupo de la pareja) con un índice por la etiqueta"""
    if not isinstance(iteratives, list):
        return _original["iterativo"](pair, iteratives)
    c = _iterativos.get("indice")
    if c is None or c[0] is not iteratives or c[1] != len(iteratives):
        por = {}
        for k, it in enumerate(iteratives):
            por.setdefault(it.group.label, []).append(k)
        c = (iteratives, len(iteratives), por)
        _iterativos["indice"] = c
    por = c[2]
    # Group.__eq__ pide la misma etiqueta: solo pueden ser los de esa etiqueta
    iterative0 = iterative1 = None
    for k in por.get(pair[0].label, ()):
        if iteratives[k].group == pair[0]:
            iterative0 = iteratives[k]
    for k in por.get(pair[1].label, ()):
        it = iteratives[k]
        if not it.group == pair[0] and it.group == pair[1]:
            iterative1 = it
    if iterative0 is None or iterative1 is None:
        raise LookupError("iteratives not found")
    return iterative0, iterative1


def _promedio(self):
    """MolecularContainer.average_of_conformations de PROPKA con find_group por un índice (el primero, como PROPKA)"""
    puestos = []
    for nombre in self.conformation_names:
        conf = self.conformations[nombre]
        if "find_group" in conf.__dict__:
            continue
        indice = {}
        for g in conf.groups:
            indice.setdefault((g.atom.residue_label, g.type), g)
        conf.find_group = lambda group, indice=indice: indice.get((group.atom.residue_label, group.type), False)
        puestos.append(conf)
    try:
        return _original["promedio"](self)
    finally:
        for conf in puestos:
            conf.__dict__.pop("find_group", None)


def _modulos():
    import propka.energy
    import propka.version
    import propka.conformation_container as cc
    import propka.coupled_groups as cg
    import propka.determinants
    import propka.group
    import propka.iterative
    import propka.molecular_container as mc
    return propka.energy, propka.version, cc, cg, propka.determinants, propka.group, propka.iterative, mc


def _de_lo_que_depende():
    """{nombre: función} de lo que se cambia y de lo que se da por supuesto"""
    energia, version, cc, cg, determinantes, grupo, iterativo, mc = _modulos()
    return {
        "radial_volume_desolvation": energia.radial_volume_desolvation,
        "set_backbone_determinants": determinantes.set_backbone_determinants,
        "set_ion_determinants": determinantes.set_ion_determinants,
        "set_determinants": determinantes.set_determinants,
        "backbone_reorganization": energia.backbone_reorganization,
        "find_iterative": iterativo.find_iterative,
        "add_determinants": iterativo.add_determinants,
        "calculate_pka": cc.ConformationContainer.calculate_pka,
        "calculate_folding_energy": cc.ConformationContainer.calculate_folding_energy,
        "find_group": cc.ConformationContainer.find_group,
        "get_non_hydrogen_atoms": cc.ConformationContainer.get_non_hydrogen_atoms,
        "average_of_conformations": mc.MolecularContainer.average_of_conformations,
        "identify_non_covalently_coupled_groups": cg.NonCovalentlyCoupledGroups.identify_non_covalently_coupled_groups,
        "is_coupled_protonation_state_probability":
            cg.NonCovalentlyCoupledGroups.is_coupled_protonation_state_probability,
        "get_interaction": cg.NonCovalentlyCoupledGroups.get_interaction,
        "swap_interactions": cg.NonCovalentlyCoupledGroups.swap_interactions,
        "transfer_determinant": cg.NonCovalentlyCoupledGroups.transfer_determinant,
        "Group.__eq__": grupo.Group.__eq__,
        "Group.calculate_folding_energy": grupo.Group.calculate_folding_energy,
        "VersionA.get_backbone_hydrogen_bond_parameters": version.VersionA.get_backbone_hydrogen_bond_parameters,
    }


def huellas():
    """{nombre: sha256 (12 cifras) de su código} de la PROPKA instalada"""
    return {k: hashlib.sha256(inspect.getsource(f).encode()).hexdigest()[:12]
            for k, f in _de_lo_que_depende().items()}


def por_que_no():
    """None si se puede acelerar esta PROPKA; si no, por qué"""
    try:
        import numpy  # noqa: F401
        ahora = huellas()
    except (ImportError, AttributeError, OSError, TypeError) as e:
        return f"{type(e).__name__}: {e}"
    otras = sorted(k for k in set(ahora) | set(HUELLAS) if ahora.get(k) != HUELLAS.get(k))
    return f"the code of PROPKA is not the one it was checked with ({', '.join(otras)})" if otras else None


def acelerar():
    """Pone las versiones de arriba en PROPKA; False si no es la PROPKA que se espera (va como siempre)"""
    if por_que_no():
        return False
    energia, version, cc, cg, determinantes, grupo, iterativo, mc = _modulos()
    # Los nombres que usa PROPKA: los de los módulos que las importan, antes de crear sus objetos Version
    if not (version.radial_volume_desolvation is energia.radial_volume_desolvation
            and version.backbone_reorganization is energia.backbone_reorganization
            and cc.set_backbone_determinants is determinantes.set_backbone_determinants
            and cc.set_ion_determinants is determinantes.set_ion_determinants
            and cc.set_determinants is determinantes.set_determinants):
        return False
    _original.update({
        "desolvacion": energia.radial_volume_desolvation,
        "puentes_cadena": determinantes.set_backbone_determinants,
        "iones": determinantes.set_ion_determinants,
        "determinantes": determinantes.set_determinants,
        "reorganizacion": energia.backbone_reorganization,
        "calcular_pka": cc.ConformationContainer.calculate_pka,
        "acoplados": cg.NonCovalentlyCoupledGroups.identify_non_covalently_coupled_groups,
        "iterativo": iterativo.find_iterative,
        "promedio": mc.MolecularContainer.average_of_conformations,
    })
    version.radial_volume_desolvation = energia.radial_volume_desolvation = _desolvacion
    version.backbone_reorganization = energia.backbone_reorganization = _reorganizacion
    cc.set_backbone_determinants = _puentes_cadena
    cc.set_ion_determinants = _iones
    cc.set_determinants = _determinantes
    cc.ConformationContainer.calculate_pka = _calcular_pka
    cc.ConformationContainer.calculate_folding_energy = _energia_plegado
    cg.NonCovalentlyCoupledGroups.identify_non_covalently_coupled_groups = _acoplados
    iterativo.find_iterative = _buscar_iterativo
    mc.MolecularContainer.average_of_conformations = _promedio
    return True


def main():
    if len(sys.argv) == 2 and sys.argv[1] == "--huellas":
        for k, v in sorted(huellas().items()):
            print(f"    {k!r}: {v!r},")
        return 0
    if len(sys.argv) == 2 and sys.argv[1] == "--check":
        motivo = por_que_no()
        try:
            import propka
            cual = f"PROPKA {propka.__version__}"
        except (ImportError, AttributeError):
            cual = "no PROPKA"
        print(f"propka_rapido: {'not active, ' + motivo if motivo else 'active'} ({cual})")
        return 1 if motivo else 0
    if len(sys.argv) < 2 or sys.argv[1] not in ("propka3", "pdb2pqr30", "pdb2pqr"):
        raise SystemExit("usage: propka_rapido.py propka3|pdb2pqr30 [arguments], or --check")
    programa = sys.argv[1]
    acelerar()
    sys.argv = [programa] + sys.argv[2:]
    if programa == "propka3":
        from propka.run import main as principal
    else:
        from pdb2pqr.main import main as principal
    return principal()


if __name__ == "__main__":
    sys.exit(main())
