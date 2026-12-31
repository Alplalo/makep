# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Lo que se comprueba de un análisis antes de enviarlo, con el top y los ficheros de la carpeta (no al llegar al nodo):
si el sistema tiene algo para ese job (motivo_no_enviar, NadaQueHacer), sus opciones (validar_envio: los sitios de
pockets, los umbrales de las interacciones, las medidas, los ligandos de MM-GBSA) y lo que se prepara en el
portal (bajar_2d, el fichero de las medidas y su plantilla). Lo usan el menú y makep submit-<job> (jobs.envia_job) y
makep pipeline. Estaba en jobs.py, que escribe el SBATCH.
"""

import os
import re

from modulos.config import (JOBS_POR_SCRIPT, AMINO_ACIDS, RES_TO_AVOID, MEMBRANE_RESIDUES, STRIP_MASK, cola_ejemplo,
                            CRITERIOS_JOBS)
from modulos.validator import FileValidator
from modulos import proyecto
from modulos.sim_config import incoherencias_umbrales, CONF_FILE

# prog_jobs/utils.py, el mismo módulo que usan los scripts (proyecto pone prog_jobs en el path)
import utils as job_utils  # noqa: E402
import medidas_comun  # noqa: E402
import sitio_comun  # noqa: E402
import dibujo2d  # noqa: E402
import ca_pdb  # noqa: E402  (los CA de un PDB, sin numpy)


def ligandos_de(top, etiquetas):
    """[(número de residuo, nombre)] de los ligandos de ese top (utils.ligandos_top con las listas de config.py): la
    regla del portal, la misma que la de los jobs"""
    return job_utils.ligandos_top(etiquetas, AMINO_ACIDS, RES_TO_AVOID, MEMBRANE_RESIDUES, STRIP_MASK.split(","),
                                  top)


def fichas_ligandos_carpeta():
    """Fichas ('FAD', 'NAD#2'...) de los ligandos del top original de la carpeta, con el mismo criterio que el
    job mmgbsa (también para el autocompletado de --ligando)"""
    try:
        top = FileValidator.check_top_file()
        etiquetas = job_utils.residuos_top(top)
    except (ValueError, OSError):
        return []
    return job_utils.fichas_ligandos(ligandos_de(top, etiquetas))


class NadaQueHacer(str):
    """Un motivo de validar_envio que no es un error sino que el sistema no tiene nada para ese job (sin ligandos,
    lípidos o metales, o MM-GBSA con todos los ligandos enlazados, como un covalente): makep pipeline lo salta, lo dice
    y envía los demás (antes no enviaba nada: estudio de usuarios, la cruzaína con K777)"""


def motivo_no_enviar(job_script):
    """Por qué ese job no tendría nada que hacer con el top de la carpeta ("necesita" de JOBS_CONFIG: ligandos para
    ligand, interactions y mmgbsa, lípidos para membrane, metales para metals), o None. Antes se enviaban y fallaban
    en el nodo"""
    necesita = (JOBS_POR_SCRIPT.get(job_script) or {}).get("necesita")
    if not necesita:
        return None
    try:
        top = FileValidator.check_top_file()
        etiquetas = job_utils.residuos_top(top)
    except (ValueError, OSError):
        return None  # sin top: lo dice la validación de los ficheros
    if necesita == "lipidos" and not job_utils.con_membrana(etiquetas, MEMBRANE_RESIDUES):
        return NadaQueHacer(f"{os.path.basename(top)} has no lipids (residues of MEMBRANE_RESIDUES in config.py): "
                            "nothing for the membrane analysis")
    if necesita == "metales" and not [m for m in job_utils.metales_top(top) if m[2] not in STRIP_MASK.split(",")]:
        return NadaQueHacer(f"{os.path.basename(top)} has no metals (Mg, Ca, Mn, Fe, Co, Ni, Cu, Zn, Mo... that are "
                            "not ions of the solution): nothing for the metal sites")
    if necesita == "ligandos":
        pares = ligandos_de(top, etiquetas)
        if job_script == "ligand" and pares:  # la ficha deja fuera los de un átomo (un Zn sin enlazar), como ligand.py
            primeros = job_utils.primer_atomo_residuos(top)
            pares = [(r, n) for r, n in pares if primeros[r] - primeros[r - 1] > 1]
        if not pares:
            return NadaQueHacer(f"{os.path.basename(top)} has no ligands (residues that are not protein, water, "
                                "ions or membrane" + (", with more than one atom" if job_script == "ligand" else "")
                                + f"): nothing for {job_script}. {job_utils.PISTA_SIN_LIGANDOS}")
    return None


def bajar_2d():
    """Las coordenadas 2D de PDBe de los ligandos del top que falten en 00_source/depiction/ del proyecto, antes de
    enviar interactions: el job no tiene red, y un proyecto cuyo review es de antes no las tiene. Sin proyecto no se
    baja nada, y sin ellas (sin red, un ligando sin CCD) el job dibuja una proyección del 3D: se dice"""
    raiz = proyecto.raiz()
    if not raiz:
        return
    try:
        top = FileValidator.check_top_file()
        # el código del CCD de cada uno: su nombre o, con un nombre de MCPB.py (SM1), los cofactores posibles
        nombres = sorted({c for _, n in ligandos_de(top, job_utils.residuos_top(top)) for c in dibujo2d.codigos(n)})
    except (ValueError, OSError):
        return
    hechos, fallos = dibujo2d.bajar(os.path.join(raiz, proyecto.SOURCE), nombres)
    donde = f"{proyecto.SOURCE}/{dibujo2d.CARPETA}/"
    if hechos:
        print(f"(2D drawing of {', '.join(hechos)} downloaded from PDBe to {donde}, for the diagram of its "
              "interactions)")
    if fallos:
        print(f"(no 2D drawing of {', '.join(fallos)} from PDBe, not there or no network: the diagram of its "
              "interactions will be a projection of the 3D structure)")


def top_medidas():
    """El top con el que se comprueban las medidas antes de enviar: el de la trayectoria completa de la carpeta si ya
    está (utils.top_trayectoria_completa, la regla del job), y si no el de la carpeta. Antes siempre el de la carpeta:
    A:2402 (el Na+ de A2A, que fulltraj quita) pasaba aquí y el job paraba tras la cola"""
    top = FileValidator.check_top_file()
    trayectoria = (job_utils.trayectorias_completas() or [None])[0]
    if trayectoria:
        completo, _ = job_utils.top_trayectoria_completa(job_utils.ficheros(job_utils.EXT_TOP), top, trayectoria)
        return completo or top
    return top


def ligandos_enlazados_carpeta():
    """{ficha: [residuos a los que está enlazado]} de los ligandos del top de la carpeta con un enlace a otro
    residuo (utils.ligandos_enlazados: un sitio de MCPB.py, un glicano)"""
    try:
        top = FileValidator.check_top_file()
        etiquetas = job_utils.residuos_top(top)
        pares = ligandos_de(top, etiquetas)
        enlazados = job_utils.ligandos_enlazados(top, pares)
    except (ValueError, OSError, IndexError):
        return {}
    return {f: enlazados[n] for (n, _), f in zip(pares, job_utils.fichas_ligandos(pares)) if n in enlazados}


def validar_envio(job_script, job_params):
    """Por qué no se enviaría ese job con esos parámetros, o None: lo que el top no tiene (motivo_no_enviar), un
    --site de pockets que no se resuelve, measures.txt que falta o no vale, MM-GBSA sin ningún ligando que no esté
    enlazado. makep pipeline lo mira para todos los jobs antes de enviar el primero (antes se quedaba a medias: los
    de delante en cola y los de detrás sin enviar)"""
    motivo = motivo_no_enviar(job_script)
    if motivo:
        return motivo
    if job_script == "pockets" and (job_params.get("POCKETS") or {}).get("site"):
        try:
            top = FileValidator.check_top_file()
            etiquetas = job_utils.residuos_top(top)
            pares = ligandos_de(top, etiquetas)
            validos = set(job_utils.proteina_top(etiquetas, AMINO_ACIDS, top)) | {r for r, _ in pares}
            numeracion = job_utils.numeracion_proyecto()
            for texto in job_params["POCKETS"]["site"]:
                sitio_comun.resolver_sitio(texto, etiquetas, pares, validos, numeracion)
        except (ValueError, OSError) as e:
            return f"--site: {e}"
    pk = job_params.get("POCKETS") or {} if job_script == "pockets" else {}
    for texto in pk.get("site_points") or []:  # los ficheros de --site-points y --site-from, antes de enviar
        try:
            sitio_comun.puntos_pdb(sitio_comun.leer_sitio_puntos(texto)[1])
        except ValueError as e:
            return f"--site-points {texto}: {e}"
    if pk.get("site_from"):
        try:
            ca = ca_pdb.leer_ca(pk["site_from"])
        except ValueError as e:
            return f"--site-from: {e}"
        if len(ca) < ca_pdb.MIN_CA:
            return (f"--site-from: {pk['site_from']} has {len(ca)} CA, and at least {ca_pdb.MIN_CA} in common with "
                    "the protein are needed to superpose it")
        if not pk.get("site_points"):
            return "--site-from without --site-points: it is the structure on which the points were chosen"
    if job_script in CRITERIOS_JOBS:   # los umbrales de las interacciones, entre sí
        malos = incoherencias_umbrales(job_params.get(CRITERIOS_JOBS[job_script]) or {})
        if malos:
            return "the thresholds of the interactions: " + ". ".join(malos)
    if job_script == "measures":
        mp = job_params.get("MEDIDAS") or {}
        fichero = mp.get("fichero") or fichero_medidas()
        try:
            meds = medidas_comun.cargar_medidas(fichero, mp.get("medida") or [])
            medidas_comun.comprobar_medidas(meds, top_medidas())
            medidas_comun.cargar_fel(fichero, mp.get("fel") or [], meds)
        except (ValueError, OSError) as e:
            return "the measures: " + str(e).replace("\n", " ") + " (makep submit-measures --init writes a template)"
    if job_script == "mmgbsa":
        pedido = (job_params.get("MMGBSA") or {}).get("ligando")
        fichas = [x.strip() for x in pedido.split(",") if x.strip()] if pedido else fichas_ligandos_carpeta()
        enlazados = ligandos_enlazados_carpeta()
        if fichas and all(f in enlazados for f in fichas):
            a_que = ", ".join(f"{f} to {', '.join(enlazados[f])}" for f in fichas)
            libres = [f for f in fichas_ligandos_carpeta() if f not in enlazados] if pedido else []
            if libres:
                # no es que el sistema no tenga nada para MM-GBSA sino la opción pedida ([mmgbsa] ligand = K777, el
                # covalente, con otro ligando libre): un error, que para el pipeline (antes se saltaba con "every
                # ligand is bonded" y el libre se quedaba sin su MM-GBSA sin que nada lo dijera)
                return (f"the ligand asked for ({pedido}) is bonded to the rest ({a_que}): MM-GBSA cannot split it "
                        f"into receptor and ligand. Not bonded: {', '.join(libres)} (--ligand, or ligand of "
                        f"[mmgbsa] in {CONF_FILE})")
            return NadaQueHacer(f"every ligand is bonded to the rest ({a_que}): MM-GBSA cannot split them into "
                                "receptor and ligand")
    return None


def fichero_medidas():
    """
    measures.txt (o el medidas.txt de antes) de esta carpeta. En una réplica (rN o rN/prod) que no tiene el suyo, el
    de la carpeta de las réplicas o el de la raíz del proyecto: uno para todas. Sin ninguno, el de esta carpeta
    """
    aqui = job_utils.ruta_compat(medidas_comun.FICHERO_MEDIDAS)
    replica, paso = proyecto.replica_de()
    if os.path.exists(aqui) or not replica:
        return aqui
    real = os.path.realpath(".")
    sitios = [os.path.dirname(os.path.dirname(real) if paso else real), proyecto.raiz()]
    for sitio in dict.fromkeys(s for s in sitios if s):
        ruta = job_utils.ruta_compat(os.path.join(sitio, medidas_comun.FICHERO_MEDIDAS))
        if os.path.exists(ruta):
            return ruta
    return aqui


ANCLAJE = 3.5   # Å entre un N u O del ligando y uno de un residuo: un puente de H en la estructura de partida


def anclajes_ligando(num, prot, atomos):
    """[(distancia, residuo, átomo del ligando, átomo del residuo)] de los residuos de proteína (prot, números del top)
    con un N u O a <= ANCLAJE de un N u O del residuo num (un ligando) en la estructura de partida del build, los más
    cerca primero. Sin ninguno, el residuo con algún átomo pesado más cerca del ligando (uno, con sus átomos más
    cercanos). [] sin la estructura (o si no se lee: un NetCDF en el portal sin numpy)"""
    natom = sum(len(a) for a in atomos)
    coords = job_utils.coordenadas_restart(job_utils.estructura_build(".", natom) or "")
    if not coords or len(coords) != natom:
        return []
    inicio = [0]
    for a in atomos:
        inicio.append(inicio[-1] + len(a))

    def puntos(i, polares):
        return [(a, coords[inicio[i - 1] + k]) for k, a in enumerate(atomos[i - 1])
                if not a.startswith("H") and (not polares or a[:1] in "NO")]
    del_ligando = puntos(num, True)
    res = []
    for i in prot:
        mejor = min(((sum((x - y) ** 2 for x, y in zip(pl, pr)) ** 0.5, i, al, ar)
                     for al, pl in del_ligando for ar, pr in puntos(i, True)), default=None)
        if mejor and mejor[0] <= ANCLAJE:
            res.append(mejor)
    if res or not prot:
        return sorted(res)
    pesados = puntos(num, False)
    return [min((sum((x - y) ** 2 for x, y in zip(pl, pr)) ** 0.5, i, al, ar)
                for i in prot for al, pl in pesados for ar, pr in puntos(i, False))] if pesados else []


def plantilla_medidas():
    """
    Texto de un measures.txt de ejemplo para ESTE sistema (makep submit-measures --init): la sintaxis explicada, un
    ejemplo comentado de cada tipo con ligandos y átomos que existen en el top, y la lista de átomos pesados de
    cada ligando para copiarlos. Todo comentado: el usuario descomenta y edita lo que quiere.
    """
    top = FileValidator.check_top_file()
    residuos = job_utils.residuos_top(top)
    atomos = job_utils.atomos_por_residuo(top)
    pares = ligandos_de(top, residuos)
    fichas = job_utils.fichas_ligandos(pares)
    numeracion = job_utils.numeracion_proyecto()

    def pesados(i):
        return [a for a in atomos[i - 1] if not a.startswith("H")]

    def res(i):
        """El residuo i del top en una máscara: con su cadena y número del PDB si se sabe (A:54), si no :54"""
        x = numeracion.get(i)
        return x[0] if x and x[1] == residuos[i - 1] and "<" not in x[0] and ">" not in x[0] else f":{i}"

    def nombre(i):
        """'ASP54' (el número del PDB, si se sabe) para los nombres y comentarios"""
        x = res(i)
        return f"{residuos[i - 1]}{x.split(':')[-1]}"

    # Residuos de proteína con cadena lateral para los ejemplos (diedro chi1: N CA CB y CG/OG/SG/CG1/OG1)
    # (con N, CA y C: los remates ACE/NME no valen para estos ejemplos)
    prot = [i for i in job_utils.proteina_top(residuos, AMINO_ACIDS, top)
            if all(a in atomos[i - 1] for a in ("N", "CA", "C"))]
    r1 = prot[len(prot) // 2] if prot else 1
    r2 = prot[len(prot) // 2 + 1] if len(prot) > 1 else r1
    lig = [(num, ficha, pesados(num)) for (num, _), ficha in zip(pares, fichas)]
    # Los residuos que sujetan el primer ligando en la estructura de partida del build: sus N y O a <= ANCLAJE de un N u
    # O del ligando, los más cerca primero (antes, el residuo del medio de la proteína: en 2AMA la A:792, a 14 Å de la
    # DHT, y no la Asn705, la Thr877 y la Arg752, a 2,7-3,0 Å). Sin ninguno, el residuo más cercano
    anclajes = anclajes_ligando(lig[0][0], prot, atomos) if lig and prot else []
    if anclajes:
        r1 = anclajes[0][1]
        r2 = anclajes[1][1] if len(anclajes) > 1 else r2
    chi1 = None
    for i in [x[1] for x in anclajes] + prot:  # el de un residuo del bolsillo si lo tiene
        cuarto = next((a for a in ("CG", "OG", "SG", "CG1", "OG1") if a in atomos[i - 1]), None)
        if cuarto and all(a in atomos[i - 1] for a in ("N", "CA", "CB")):
            chi1 = (i, residuos[i - 1], cuarto)
            break

    def valida(linea):
        """Solo se escriben ejemplos que pasan la misma comprobación que al enviar"""
        try:
            medidas_comun.comprobar_medidas(medidas_comun.leer_medidas([linea]), top)
            return True
        except ValueError:
            return False

    l1 = lig[0] if lig else None
    l2 = lig[1] if len(lig) > 1 else None
    a1 = (l1[2] + ["C1", "C2", "C3"])[:3] if l1 else []

    lineas = [
        "# measures.txt: distances, angles and dihedrals for makep submit-measures",
        f"# Written by makep submit-measures --init for {top}. Lines starting with # are comments.",
        "# Remove the # of the ones you want (and edit them) or write your own. One measure per line:",
        "#",
        "#     name   mask1  mask2  [mask3  [mask4]]   [< threshold]",
        "#",
        "#   2 masks = distance (A)   3 = angle (deg)   4 = dihedral (deg)",
        "#   name: letters, digits and _ (starting with a letter). It is the one shown in the report and compare",
        "#   masks: A:54@OD1 (chain A, residue 54 of the PDB, atom OD1: needs the numbering.txt of makep system build),",
        "#   :45@CA (residue 45 of the topology), :45@OG,OG1 (several atoms), @1234 (atom), or any cpptraj mask",
        "#   NAME#n = the n-th copy of that residue (MOL#2: the second MOL), as in makep submit-mmgbsa",
        "#   several atoms in a mask = their geometric center (e.g. a ring or a whole ligand)",
        "#   threshold (optional): '< 3.5' or '> 120' -> % of the time it holds",
        "#   checked on submission: residues, copies and atoms that exist in the topology",
        "#   fel name1 name2: also the free energy surface of those two measures (at the end)",
        "#",
        f"# Run:  makep submit-measures -q {cola_ejemplo()} [--range 50%] [--stride 10]",
        "",
        "# --- Distances ------------------------------------------------------------------",
    ]
    if l1 and l2:
        lineas.append(f"# d_{l1[1].replace('#', '_')}_{l2[1].replace('#', '_')}   :{l1[1]}@{a1[0]}   "
                      f":{l2[1]}@{(l2[2] or ['C1'])[0]}   < 4.0       # between two ligands/cofactors, with a threshold")
    if l1 and anclajes and anclajes[0][0] <= ANCLAJE:
        for d, i, al, ar in anclajes[:3]:
            lineas.append(f"# d_{l1[1].replace('#', '_')}_{nombre(i)}   :{l1[1]}@{al:<4} {res(i)}@{ar}   < 3.5"
                          f"       # H bond of {l1[1]} in the start structure ({d:.2f} A)")
    elif l1:
        lineas.append(f"# d_{l1[1].replace('#', '_')}_{nombre(r1)}   :{l1[1]}@{a1[0]}   {res(r1)}@CA"
                      f"                 # ligand - residue {nombre(r1)}"
                      + (f" (the closest in the start structure)" if anclajes else ""))
    if l1:
        lineas.append(f"# d_centers   :{l1[1]}   {res(r1)}                        # ligand center - residue center")
    lineas.append(f"# d_CA        {res(r1)}@CA   {res(r2)}@CA                     # between two protein residues")
    lineas += ["", "# --- Angles (the middle one is the vertex) ----------------------------------------"]
    if l1:
        lineas.append(f"# ang_1       :{l1[1]}@{a1[0]}   :{l1[1]}@{a1[1]}   {res(r1)}@CA        > 120")
    lineas.append(f"# ang_2       {res(r1)}@N   {res(r1)}@CA   {res(r1)}@C")
    lineas += ["", "# --- Dihedrals (4 atoms, averaged as angles: -179 and 179 are 2 deg apart) -------"]
    if chi1:
        i, _, cuarto = chi1
        lineas.append(f"# chi1_{nombre(i)}  {res(i)}@N   {res(i)}@CA   {res(i)}@CB   {res(i)}@{cuarto}        "
                      f"# chi1 of {nombre(i)}")
    if r1 + 1 in prot:
        lineas.append(f"# phi_{nombre(r1 + 1)}      {res(r1)}@C   {res(r1 + 1)}@N   {res(r1 + 1)}@CA   {res(r1 + 1)}@C"
                      f"        # phi of {nombre(r1 + 1)}")
    if l1 and len(l1[2]) >= 4:
        lineas.append(f"# tor_{l1[1].replace('#', '_')}   " + "   ".join(f":{l1[1]}@{a}" for a in l1[2][:4])
                      + "   # torsion inside the ligand")
    lineas += ["", "# --- Free energy surface of two measures (-kT ln P, 2D figure) --------------------",
               "# fel  name1  name2      e.g. a distance against an angle (attack conformations)"]
    if l1:
        lineas.append(f"# fel  d_{l1[1].replace('#', '_')}_{nombre(r1)}  ang_2")
    if lig:
        lineas += ["", "# --- Heavy atoms of each ligand/cofactor (to copy the names) ---------------------"]
        for num, ficha, nombres in lig:
            lineas.append(f"# {ficha} (residue {num}): {' '.join(nombres)}")
    # Las líneas de ejemplo ("# nombre :máscara ...") que no pasarían la comprobación no se escriben
    lineas = [l for l in lineas if not re.match(r"# [A-Za-z][A-Za-z0-9_]*\s+([:@]|[A-Za-z0-9]{1,4}:\d)", l)
              or valida(l[2:])]
    return "\n".join(lineas) + "\n"
