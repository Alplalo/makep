# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later
"""
La vigencia de los análisis de una carpeta (lo que makep status, makep report y makep pipeline --outdated dicen de
cada uno): los datos del sistema (datos_sistema: tops, referencia, trozos y la trayectoria completa), sobre qué parte
de la dinámica está hecho cada análisis (sobre_que) y si está desactualizado y por qué, y lo que hay que rehacer
(desactualizados). Sin prints, sin la línea de órdenes y sin squeue: los jobs en cola los da quien llama
(status.jobs_en_cola), y lo que se hace con el plan (quitar los restos, enviar) es de status y de submit_job. Antes
estaba en status.py, mezclado con lo que pinta.

Se ejecuta en el portal: no usa Amber (en el portal no hay cpptraj ni ncdump).
"""

import collections
import contextlib
import glob
import io
import json
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from modulos.config import (JOBS_PATH, PRIORIDADES_REF, RESULTADOS, META_JOBS,  # noqa: E402
                            RELANZABLES, TROZOS_JOBS, AMINO_ACIDS_ANTES, AMINO_ACIDS, CRITERIOS_JOBS,
                            INTERACCIONES_UMBRALES, SELECCION_PARCIAL, lee_trayectoria)
from modulos import sim_config  # noqa: E402

sys.path.insert(0, JOBS_PATH)
from utils import (netcdf_num_frames, filtrar_chunks, ficheros, referencia_por_defecto,  # noqa: E402
                   trozos_dt,
                   es_top_stripeado, leer_meta, glob_preferente, ns_por_frame,
                   orden_trozos, trozo_cambiado, trozos_leidos_cambiados, referencia_cambiada, RMSD_LIGANDO, METODOS,
                   reloj_trozos, tiempo_frame,
                   texto_medida, etiquetas_de_cadena,
                   residuos_top, proteina_top, oxigenos_fosfato, tops_recortados, IONES_TOP, cortes_cadena,
                   iones_sueltos, numeros_atomicos,
                   bolsillos_de_ligandos, huecos_trozos, params_de, EXT_TOP, EXT_RESTART, EXT_TRAYECTORIA)
from medidas_comun import cargar_medidas, cargar_fel  # noqa: E402
import umbrales  # noqa: E402

META = META_JOBS


def cobertura(frames_trozos, frames_completa):
    """Cuántos trozos (en orden) suman los frames de la completa: None si no cuadra con ninguno"""
    suma = 0
    for k, n in enumerate(frames_trozos):
        if suma == frames_completa:
            return k
        suma += n
    return len(frames_trozos) if suma == frames_completa else None


def cantidad(n, ns_frame, de=None, reloj=None):
    """'1000 ns' / '1000/1100 ns' (o en frames si no se sabe el tiempo por frame): el tiempo del frame n, el de su trozo
    con reloj (utils.reloj_trozos: un bloque que guarda a otro ritmo; antes n·dt, 0,12 ns de una dinámica de 0,48)"""
    def ns(k):
        if reloj and 0 < k <= sum(x[0] for x in reloj):
            return tiempo_frame(reloj, k)
        return 0 if reloj and k == 0 else k * ns_frame
    if ns_frame:
        return f"{ns(n):g}" + (f"/{ns(de):g}" if de is not None else "") + " ns"
    return f"{n}" + (f"/{de}" if de is not None else "") + " frames"


def _rango(lista):
    return lista[0] if len(lista) == 1 else f"{lista[0]} ... {lista[-1]}"


def datos_sistema():
    """Todo lo de la carpeta que usan status y report: tops, referencia, trozos y trayectoria completa.
    completas: [{fichero, frames, fecha, parcial, aviso, alcance}] (alcance = '1000/1100 ns'...)"""
    tops = ficheros(EXT_TOP)
    rsts = ficheros(EXT_RESTART)
    ref, ref_respaldo = referencia_por_defecto(rsts, PRIORIDADES_REF)  # la de los jobs (analisis.busca_referencia)
    chunks = sorted(filtrar_chunks(ficheros(EXT_TRAYECTORIA)), key=orden_trozos)  # como fulltraj
    frames = {c: netcdf_num_frames(c) for c in chunks}
    llenos = [c for c in chunks if frames[c]]  # los vacíos aún se están escribiendo
    total = sum(frames[c] for c in llenos)
    # el tiempo por frame, con los trozos de los jobs (utils.trozos_dt: también los de texto, que no tienen frames en
    # una cabecera NetCDF); con llenos, unos trozos de texto daban el dt de otro input y status marcaba los análisis
    # como "its time axis is wrong" sin fin
    ns_frame = ns_por_frame(trozos_dt(frames=frames))[0]
    # el tiempo de cada frame, el de su trozo (lee el primero y el último; todos si no guardan igual)
    reloj = reloj_trozos(llenos, [frames[c] for c in llenos]) if ns_frame and llenos else None
    _FRAMES_TROZOS[os.getcwd()] = total  # frames_trozos: sin volver a leer las cabeceras de los trozos
    _NS_TROZOS[os.getcwd()] = ns_frame  # ns_frame_trozos, igual
    d = {"originales": [t for t in tops if not es_top_stripeado(t)],
         "stripeados": [t for t in tops if es_top_stripeado(t)],
         "rsts": rsts, "ref": ref,
         "ref_produccion": ref_respaldo,  # ninguno de PRIORIDADES_REF: los jobs cogen el primero de los trozos
         "chunks": chunks, "vacios": [c for c in chunks if not frames[c]], "total": total,
         "ns_frame": ns_frame, "reloj": reloj, "llenos": llenos, "completas": []}
    # los que faltan en la numeración (199 trozos hasta md200: 995 ns sin decir por qué fuera de makep prod), con lo
    # que dura un trozo (el de la mayoría) si se sabe
    d["huecos"] = huecos_trozos(chunks)
    if d["huecos"] and ns_frame and llenos:
        n_comun = max(set(frames[c] for c in llenos), key=[frames[c] for c in llenos].count)
        d["ns_trozo"] = n_comun * ns_frame

    for f in sorted(glob.glob("*mdfull.nc")):
        n = netcdf_num_frames(f) or 0
        c = {"fichero": f, "frames": n, "fecha": os.path.getmtime(f), "parcial": False, "aviso": None,
             "alcance": cantidad(n, ns_frame, reloj=reloj), "ns_frame": ns_frame}
        meta = leer_meta(f[:-len(".nc")] + ".json")  # trozos que concatenó fulltraj
        # cuándo la hizo (cada vez otra, aunque tenga los mismos frames): los análisis lo apuntan (fecha_completa)
        c["creada"] = meta.get("fecha") if meta and meta.get("job") == "fulltraj" else None
        if meta and isinstance(meta.get("trozos"), list):
            hechos = {t[0]: t[1] for t in meta["trozos"] if isinstance(t, list) and len(t) == 2}
            faltan = [t for t in llenos if t not in hechos or hechos[t] != frames[t]]
            # un trozo reescrito con los mismos frames (otro autoimage, otra dinámica copiada encima conservando la
            # fecha): por su huella, como fulltraj. Solo sin trozos que falten (si faltan,
            # el aviso es ese; antes 't not in faltan' con la lista, cuadrático con miles de trozos nuevos)
            cambiados = [] if faltan else [t for t in llenos if t in hechos and trozo_cambiado(meta, t)]
            # los que concatenó y ya no están (el último, apartado): fulltraj la recorta, y status la daba por al
            # día y --outdated no hacía nada
            quitados = [t for t in hechos if t not in frames]
            cambiada = referencia_cambiada(meta)
            if faltan:
                c["aviso"] = (f"only {cantidad(n, ns_frame, total, reloj)}: {len(faltan)} chunks missing "
                              f"({_rango(faltan)})")
            elif quitados:
                c["aviso"] = (f"has {len(quitados)} chunk{'s that are' if len(quitados) > 1 else ' that is'} no "
                              f"longer here ({_rango(quitados)})")
            elif cambiada:  # el mismo nombre con otro contenido: fulltraj la rehace entera
                c["aviso"] = f"{cambiada} (its reference) has changed since it was made"
            elif cambiados:
                c["aviso"] = (f"{len(cambiados)} chunk{'s' if len(cambiados) > 1 else ''} changed since it was made "
                              f"({_rango(cambiados)}: same frames, other content)")
            elif meta.get("frames") not in (None, n):  # el .json se copió y la .nc no (cuota): es la de antes
                c["aviso"] = (f"has {n} frames and {os.path.basename(f[:-len('.nc')])}.json says {meta['frames']} "
                              "(the copy of the new one failed?)")
        elif llenos and n != total:
            k = cobertura([frames[t] for t in llenos], n)
            if k is not None and k < len(llenos):
                c["aviso"] = (f"only {cantidad(n, ns_frame, total, reloj)}: {len(llenos) - k} chunks missing "
                              f"({_rango(llenos[k:])})")
            else:
                c["aviso"] = f"does not match the chunks ({total} frames)"
        if c["aviso"]:
            c["parcial"] = True
            c["alcance"] = cantidad(n, ns_frame, total, reloj)
        d["completas"].append(c)
    return d


def mas_reciente(ruta):
    """Fecha del fichero más nuevo de ruta (si es carpeta, de todo lo que tiene dentro)"""
    if not os.path.isdir(ruta):
        return os.path.getmtime(ruta)
    fechas = [os.path.getmtime(os.path.join(d, f)) for d, _, fs in os.walk(ruta) for f in fs]
    return max(fechas, default=os.path.getmtime(ruta))


def tramo(meta):
    """'880–1100 ns' (o 'frames 8801–11000') del tramo analizado según los metadatos."""
    if meta.get("tramo_ns"):
        a, b = meta["tramo_ns"]
        return f"{a:g}–{b:g} ns"
    return f"frames {meta.get('inicio')}–{meta.get('fin')}"


def metadatos(job, carpeta=""):
    """Metadatos que dejó el job en esa carpeta, por defecto la actual (uno por carpeta de resultados; en MM-GBSA, uno
    por ligando)"""
    return [m for p in META.get(job, [])
            for m in (leer_meta(r) for r in glob_preferente(os.path.join(glob.escape(carpeta), p))) if m]


def hay_resultados(job, carpeta):
    """¿Hay en esa carpeta resultados del job (los de JOBS_CONFIG, sin contar sus figuras)?"""
    return any(glob_preferente(os.path.join(glob.escape(carpeta), r)) for r in RESULTADOS[job]
               if not r.startswith("plots_"))


def tramos_leidos(metas):
    """Las partes de la dinámica, sin repetir, que leyeron unos análisis, de los que lo dicen en sus metadatos: por su
    texto en ns si lo tienen todos o si los que lo tienen ya no coinciden y, si no (de alguno no se sabe el tiempo por
    frame), por sus frames: los mismos frames guardados a otro ritmo son otra parte"""
    metas = [m for m in metas if m.get("tramo_ns") or (m.get("inicio") and m.get("fin"))]
    en_ns = {tramo(m) for m in metas if m.get("tramo_ns")}
    if len(en_ns) > 1 or all(m.get("tramo_ns") for m in metas):
        return en_ns
    return {(m.get("inicio"), m.get("fin")) for m in metas}


_FRAMES_TROZOS = {}


_NS_TROZOS = {}


def ns_frame_trozos():
    """El tiempo por frame (ns) de los trozos de esta carpeta (el de los jobs: trozos_dt), una vez por carpeta"""
    clave = os.getcwd()
    if clave not in _NS_TROZOS:
        _NS_TROZOS[clave] = ns_por_frame(trozos_dt())[0]
    return _NS_TROZOS[clave]


def frames_trozos():
    """Los frames que tienen ahora los trozos de la dinámica de esta carpeta (los que lee membrane)"""
    clave = os.getcwd()
    if clave not in _FRAMES_TROZOS:
        _FRAMES_TROZOS[clave] = sum(netcdf_num_frames(c) or 0 for c in filtrar_chunks(ficheros(EXT_TRAYECTORIA)))
    return _FRAMES_TROZOS[clave]


def distancias_por_masa(meta):
    """¿Medidas hechas antes de geom (measures.orden_cpptraj) con alguna distancia entre grupos de átomos? Esas son
    entre centros de masas (con HMR, otras masas), y ahora son entre centros geométricos"""
    opciones = meta.get("opciones") or {}
    if opciones.get("centro"):
        return False
    for linea in opciones.get("medidas") or []:
        mascaras = re.split(r"\s+[<>]", linea)[0].split()[1:]
        if len(mascaras) == 2 and any(not re.fullmatch(r"[^@,\-]*@[\w'\"]+", m) for m in mascaras):
            return True
    return False


def angulos_sin_imagen(meta):
    """¿Medidas hechas antes de la imagen mínima en los ángulos y diedros con alguno? Esos los daba angle
    o dihedral de cpptraj, sin la imagen periódica: entre moléculas a los dos lados de la caja salían otros"""
    opciones = meta.get("opciones") or {}
    if opciones.get("imagen"):
        return False
    return any(len(re.split(r"\s+[<>]", linea)[0].split()) > 3 for linea in opciones.get("medidas") or [])


def imagen_dentro_de_molecula(meta):
    """¿Medidas hechas con la imagen periódica también dentro de una molécula (antes de "por_molecula")? Una distancia
    o un vector de más de media caja dentro de una proteína salía el de la copia de al lado"""
    opciones = meta.get("opciones") or {}
    return bool(opciones.get("medidas")) and opciones.get("imagen") != "por_molecula"


_OPERADORES_UMBRAL = ("<", "<=", ">", ">=")


def _partes_medida(texto):
    """'d1 :1@CA :5@CA < 3.8' -> ('d1', ':1@CA :5@CA', '< 3.8') (texto_medida al revés)"""
    x = texto.split()
    if len(x) >= 4 and x[-2] in _OPERADORES_UMBRAL:
        return x[0], " ".join(x[1:-2]), " ".join(x[-2:])
    return x[0], " ".join(x[1:]), ""


def medidas_cambiadas(meta):
    """(lo que ha cambiado, error) en las medidas desde que se hizo measures: las de su fichero (measures.txt o su
    --file) y las --measure y --fel de su envío, las que leería al relanzarlo --outdated. Antes un umbral de 3,8 a 3,0 Å
    en measures.txt no lo daba por desactualizado y su % bajo el umbral era el de antes.
    ('', None) si es lo mismo o los metadatos no lo dicen; error si el fichero no se puede leer ahora"""
    opciones = meta.get("opciones") or {}
    hechas = opciones.get("medidas")
    if not isinstance(hechas, list):
        return "", None
    mp = (params_de(meta) or {}).get("MEDIDAS") or {}
    from modulos.validar_envio import fichero_medidas  # el que tomaría al relanzarlo (en una réplica, el del proyecto)
    fichero = mp.get("fichero") or fichero_medidas()
    try:
        ahora = cargar_medidas(fichero, mp.get("medida") or [])
        fel_ahora = cargar_fel(fichero, mp.get("fel") or [], ahora)
    except (ValueError, OSError) as e:
        return "", f"{fichero}: {str(e).splitlines()[0]}"
    antes = dict((_partes_medida(t)[0], _partes_medida(t)) for t in hechas if isinstance(t, str) and t.split())
    despues = dict((m["nombre"], _partes_medida(texto_medida(m))) for m in ahora)
    partes = []
    for nombre, (_, mascaras, umbral) in despues.items():
        if nombre not in antes or antes[nombre][1:] == (mascaras, umbral):
            continue
        if antes[nombre][1] != mascaras:
            partes.append(f"{nombre} (other atoms)")
        else:
            partes.append(f"{nombre} (threshold {antes[nombre][2] or 'none'} -> {umbral or 'none'})")
    nuevas = [n for n in despues if n not in antes]
    quitadas = [n for n in antes if n not in despues]
    if nuevas:
        partes.append("new " + ", ".join(nuevas))
    if quitadas:
        partes.append("removed " + ", ".join(quitadas))
    if isinstance(opciones.get("fel"), list) and \
            sorted(tuple(p) for p in opciones["fel"]) != sorted(tuple(p) for p in fel_ahora):
        partes.append("other fel pairs")
    return ", ".join(partes), None


def rmsd_ligando_viejo(meta):
    """El RMSD de los ligandos de un rmsd de antes con alguno hecho: "H" (sin "ligando" en las opciones: con sus H),
    "symmetry" (de los átomos pesados sin emparejar los equivalentes por simetría) o None si es el de ahora
    (utils.RMSD_LIGANDO, como la ficha del ligando)"""
    ligando = (meta.get("opciones") or {}).get("ligando")
    if ligando == RMSD_LIGANDO or not glob_preferente("rmsd_ligand_*.dat"):
        return None
    return "H" if ligando is None else "symmetry"


# Los análisis que cambian en un sistema con un residuo de la cadena que no estaba en la lista de aminoácidos de antes
# (una fosfoserina S2P: utils.residuos_de_cadena): era un ligando que partía su cadena (el RMSD y el RMSF, las cadenas
# de secstruct, los ligandos de sasa, cluster, las fichas y las interacciones, la proteína de bridges, pockets, metals y
# membrane). MM-GBSA no: el receptor de los demás ligandos ya lo llevaba. Los de ahora lo apuntan en "residuos_cadena"
# de sus metadatos. No es una versión del método (utils.METODOS): en los demás sistemas no cambia nada
CAMBIAN_CON_CADENA = ("rmsd", "sasa", "cluster", "pockets", "secstruct", "bridges", "membrane", "ligand", "metals")


_CADENA_CARPETA = {}


def residuos_cadena_carpeta():
    """['S2P306'] de los residuos de cadena por enlaces del top original de esta carpeta que no están en la lista de
    aminoácidos de antes (utils.etiquetas_de_cadena con config.AMINO_ACIDS_ANTES). Una vez por carpeta"""
    clave = os.getcwd()
    if clave not in _CADENA_CARPETA:
        tops = [f for f in ficheros(EXT_TOP) if not es_top_stripeado(f)]
        try:
            _CADENA_CARPETA[clave] = (etiquetas_de_cadena(tops[0], residuos_top(tops[0]), AMINO_ACIDS_ANTES)
                                      if tops else [])
        except (OSError, ValueError, IndexError):
            _CADENA_CARPETA[clave] = []
    return _CADENA_CARPETA[clave]


class ResiduosCadena(list):
    """Los residuos de cadena que un análisis de antes tomó por ligandos, con el job (texto_cadena dice otra cosa si
    el sistema ya no tiene nada para él: sin_nada_que_hacer)"""

    def __init__(self, residuos, job):
        super().__init__(residuos)
        self.job = job


# Los análisis que tomaban por ligando un ion de un átomo con un nombre que no estaba en IONES_TOP (un lantánido, el
# de otra base de parámetros): rmsd, sasa, cluster, pockets, hydration y mmgbsa. Ahora no lo es en ningún job, y los
# de ahora lo apuntan en "iones_sueltos" de sus metadatos. No es una versión del método
CAMBIAN_CON_IONES = ("rmsd", "sasa", "cluster", "pockets", "hydration", "mmgbsa")


_IONES_CARPETA = {}


def iones_sueltos_carpeta():
    """['GD301'] de los iones de un átomo con un nombre que no está en IONES_TOP del top original de esta carpeta
    (utils.iones_sueltos). Una vez por carpeta"""
    clave = os.getcwd()
    if clave not in _IONES_CARPETA:
        tops = [f for f in ficheros(EXT_TOP) if not es_top_stripeado(f)]
        try:
            _IONES_CARPETA[clave] = iones_sueltos(tops[0], residuos_top(tops[0])) if tops else []
        except (OSError, ValueError, IndexError):
            _IONES_CARPETA[clave] = []
    return _IONES_CARPETA[clave]


def iones_sin_apuntar(job, meta):
    """Los iones de un átomo de esta carpeta (iones_sueltos_carpeta) que un análisis de antes tomó por ligandos: los
    que hay, si el job es de los que cambian (CAMBIAN_CON_IONES) y sus metadatos no tienen "iones_sueltos". [] si no
    le toca"""
    if job not in CAMBIAN_CON_IONES or meta.get("iones_sueltos"):
        return []
    return iones_sueltos_carpeta()


def texto_iones(iones):
    """Lo que dice status de un análisis hecho con esos iones de un átomo como ligandos"""
    return (f"made with {', '.join(iones)} as a ligand (one atom: an ion, not a ligand since 12/2026, makep pipeline "
            "--outdated redoes it)")


def cadena_sin_apuntar(job, meta):
    """Los residuos de cadena de esta carpeta (residuos_cadena_carpeta) que un análisis de antes tomó por ligandos:
    los que hay, si el job es de los que cambian (CAMBIAN_CON_CADENA) y sus metadatos no tienen "residuos_cadena".
    [] si no le toca"""
    if job not in CAMBIAN_CON_CADENA or meta.get("residuos_cadena"):
        return []
    return ResiduosCadena(residuos_cadena_carpeta(), job)


_SIN_JOB = {}


def sin_nada_que_hacer(job):
    """¿Ese job ya no tiene nada que hacer con el top de esta carpeta (validar_envio.motivo_no_enviar da un
    NadaQueHacer: sin ligandos para ligand)? Una vez por carpeta y job. validar_envio se importa aquí: solo hace falta
    en una carpeta con un análisis de antes con un residuo de la cadena como ligando"""
    clave = (os.getcwd(), job)
    if clave not in _SIN_JOB:
        from modulos import validar_envio
        try:
            _SIN_JOB[clave] = isinstance(validar_envio.motivo_no_enviar(job), validar_envio.NadaQueHacer)
        except (OSError, ValueError, IndexError):
            _SIN_JOB[clave] = False
    return _SIN_JOB[clave]


def restos_sin_job(job, meta):
    """Los residuos de cadena que un análisis de antes tomó por ligandos (cadena_sin_apuntar) si el job ya no se puede
    rehacer en este sistema (sin_nada_que_hacer: esos residuos eran sus únicos ligandos, una fosfoproteína sin más).
    Todo lo que dejó es de un ligando que no lo es: --outdated no lo rehace, lo quita (quitar_restos_sin_job). Antes
    status lo daba por desactualizado para siempre y report seguía enseñando la S2P como ligando. [] si no es el caso"""
    de_cadena = cadena_sin_apuntar(job, meta)
    return de_cadena if de_cadena and sin_nada_que_hacer(job) else []


def texto_cadena(residuos, sin_job=None):
    """Lo que dice status de un análisis hecho con esos residuos de la cadena como ligandos (ResiduosCadena, de
    cadena_sin_apuntar). sin_job: el sistema ya no tiene nada para ese job (restos_sin_job) y --outdated quita sus
    resultados en vez de rehacerlo. Sin darlo, lo que diga sin_nada_que_hacer del job de residuos"""
    if sin_job is None:
        sin_job = bool(getattr(residuos, "job", None)) and sin_nada_que_hacer(residuos.job)
    texto = (f"made with {', '.join(residuos)} as a ligand and not as a residue of the protein ("
             f"{'it is' if len(residuos) == 1 else 'they are'} bonded to the chain by peptide bonds)")
    if sin_job:
        texto += ". This system has nothing else for this analysis: makep pipeline --outdated removes these results"
    return texto


_FOSFATOS_CARPETA = {}


def fosfatos_carpeta():
    """['SEP306'] de los residuos de proteína fosforilados del top original de esta carpeta (con algún O unido solo a
    un P: utils.oxigenos_fosfato), los que bridges cuenta como ácidos. Una vez por carpeta"""
    clave = os.getcwd()
    if clave not in _FOSFATOS_CARPETA:
        tops = [f for f in ficheros(EXT_TOP) if not es_top_stripeado(f)]
        try:
            etiquetas = residuos_top(tops[0]) if tops else []
            con_p = oxigenos_fosfato(tops[0]) if tops else {}
            _FOSFATOS_CARPETA[clave] = [f"{etiquetas[r - 1]}{r}" for r in proteina_top(etiquetas, AMINO_ACIDS, tops[0])
                                        if con_p.get(r)] if con_p else []
        except (OSError, ValueError, IndexError):
            _FOSFATOS_CARPETA[clave] = []
    return _FOSFATOS_CARPETA[clave]


def fosfatos_sin_contar(job, meta):
    """Los residuos fosforilados de esta carpeta (fosfatos_carpeta) cuyos puentes salinos no contó un bridges de
    antes (sin "fosfatos" en sus opciones: solo ASP, GLU y el extremo C eran ácidos). [] si no es bridges, si ya los
    contó o si el sistema no tiene ninguno: no es una versión del método (utils.METODOS), que marcaría todos los
    bridges ya hechos y en un sistema sin fosfatos dan lo mismo"""
    if job not in FOSFATOS_JOBS or (meta.get("opciones") or {}).get("fosfatos"):
        return []
    if cadena_sin_apuntar(job, meta):  # ya se rehace (o se quita) por eso, y status dice eso
        return []
    return fosfatos_carpeta()


# Los análisis que cuentan los O no puente del fosfato de un residuo de proteína como cargados, y lo que dice status
# de uno de antes: los puentes salinos de bridges
FOSFATOS_JOBS = {"bridges": "without the salt bridges of the phosphate of {} (now its oxygens count as acids, as "
                            "those of ASP and GLU)"}


def texto_fosfatos(job, fosfatos):
    """Lo que dice status de un análisis de antes que no contó los fosfatos de esos residuos"""
    return FOSFATOS_JOBS[job].format(", ".join(fosfatos))


# Los cambios de método de cada job (makep_meta.json "metodo", que apunta utils.guardar_meta; sin él, la 1): la versión
# a la que sube, lo que cambió (lo que dice status de un análisis de antes) y a cuáles de antes les toca. La versión de
# ahora es la del último, y utils.METODOS la tiene también (los jobs no importan este módulo; unit.py mira que
# cuadren). status junta los textos de los cambios que le tocan a un análisis y --outdated lo rehace. Antes estaban la
# versión y el texto de la última en utils.METODOS, la historia en sus comentarios y a quién le tocaba en un
# _cambia_<job> con las versiones a mano: un análisis tres versiones atrás salía con el texto de la última, aunque
# el cambio que le tocaba fuera otro. Subir una versión: su Cambio aquí (con su
# toca si solo cambia a algunos) y el número en utils.METODOS
#
# texto None: lo que cambió lo dice uno de después, que le toca a todo lo que tocaba este (el agua de pockets de la 5 y
# la 6 la rehízo la 7). toca(meta) -> bool, en la carpeta del análisis: si el cambio le toca (los demás darían lo
# mismo, y rehacerlos sería tiempo perdido: un cluster de horas). None: a todos. Sin poder leer lo que mira, no le toca
Cambio = collections.namedtuple("Cambio", "version texto toca")

POCKETS = os.path.join("pockets_results", "summary.json")
METALS = os.path.join("metals_results", "summary.json")
MEMBRANE = os.path.join("membrane_results", "summary.json")


def _algun_resumen(patron, prueba):
    """¿Algún summary.json del análisis (el de ahora o el de antes, glob_preferente) cumple prueba(datos)? Uno que no se
    puede leer o no tiene lo que mira, no"""
    for ruta in glob_preferente(patron):
        try:
            with open(ruta) as f:
                if prueba(json.load(f)):
                    return True
        except (OSError, ValueError, AttributeError, KeyError, TypeError):
            continue
    return False


def _sin_seguir(datos):
    """¿El bolsillo de algún ligando no se siguió frame a frame (no estaba entre los mayores)?"""
    bolsillos = datos.get("bolsillos") or []
    de = bolsillos_de_ligandos(bolsillos)
    return any(not b.get("seguido") for b in bolsillos if b.get("id") in de)


def _toca_pockets_2(meta):
    """La 2 sigue el bolsillo de cada ligando aunque no esté entre los mayores: uno en que el de algún ligando no se
    siguió (salvo con --pockets 0)"""
    return ((meta or {}).get("opciones") or {}).get("bolsillos") != 0 and _algun_resumen(POCKETS, _sin_seguir)


def _toca_pockets_3(meta):
    """La 3 mira lo que hay en cada bolsillo en todos los frames, no en 200: uno de más de 200 frames con algo en algún
    bolsillo o sitio"""
    return _algun_resumen(POCKETS, lambda d: (d.get("frames") or 0) > 200 and any(
        r.get("ocupacion") for r in (d.get("bolsillos") or []) + (d.get("sitios") or [])))


def _toca_pockets_4(meta):
    """La 4 define los puntos de un --site frame a frame, no con su posición media: uno con sitios"""
    return _algun_resumen(POCKETS, lambda d: bool(d.get("sitios")))


def _toca_pockets_7(meta):
    """La 7 (como la 5 y la 6) cuenta el agua de los trozos en sus imágenes: uno del motor de makep con agua"""
    return _algun_resumen(POCKETS, lambda d: d.get("motor") == "makep" and bool((d.get("agua") or {}).get("frames")))


def _toca_cluster_2(meta):
    """El cluster de la versión 2 solo cambió el de los ligandos: con --target protein o sin ligandos, el mismo"""
    if ((meta.get("opciones") or {}).get("target") or "all") == "protein":
        return False
    return any(os.path.isdir(d) for d in glob.glob(os.path.join("clustering_results", "no_protein_clustering", "*")))


def _cu_s_met(datos, renombrada):
    """¿Una distancia típica de un Cu al S de una Met (SD: el de una Cys es SG) en el summary.json de metals?
    renombrada: solo de una Met que MCPB.py renombra (MT1), que la versión 2 todavía daba como Cys"""
    return any(x.get("elemento_metal") == "CU" and x.get("elemento") == "S" and x.get("tipica")
               and str(x.get("dador") or "").endswith(" SD")
               and not (renombrada and str(x.get("dador") or "").startswith("MET"))
               for s in datos.get("sitios") or [] for x in s.get("distancias") or [])


def _toca_metals_2(meta):
    """metals de la versión 2 solo cambió la distancia típica (y el % de frames en su rango) del S de una Met con un
    Cu (sistema_utils.DISTANCIA_METAL_RESIDUO): solo un análisis con ese dador en su summary.json"""
    return _algun_resumen(METALS, lambda d: _cu_s_met(d, False))


def _toca_metals_3(meta):
    """La 3, lo mismo de una Met que MCPB.py renombra (MT1), por sus átomos"""
    return _algun_resumen(METALS, lambda d: _cu_s_met(d, True))


def _toca_rmsd_2(meta):
    """La 2 (el RMSD frente a la min2) no le toca a uno con super_ref: su referencia es la que se dio"""
    return not ((meta or {}).get("opciones") or {}).get("super_ref")


def _toca_rmsd_4(meta):
    """La 4 (el umbral de los picos del RMSF sin los extremos de cada cadena) solo cambia con varias cadenas de
    proteína"""
    tops = tops_recortados(ficheros(EXT_TOP, "."))
    if not tops:
        return False
    etiquetas = residuos_top(tops[0])
    return bool(cortes_cadena(tops[0], proteina_top(etiquetas, AMINO_ACIDS, tops[0])))


def _toca_rmsd_5(meta):
    """La 5 (la letra de cada copia de un homo-oligómero) solo cambia con el RMSD de cada cadena"""
    return bool(glob.glob("rmsd_chain_*.dat"))


def _toca_sasa_2(meta):
    """sasa de la versión 2 solo cambia con iones en el top de la completa (los metales que deja fulltraj): sin ellos,
    el complejo y el receptor son los mismos"""
    tops = tops_recortados(ficheros(EXT_TOP, "."))
    return bool(tops) and any(r in IONES_TOP for r in residuos_top(tops[0]))


def _toca_mmgbsa_2(meta):
    """mmgbsa de la versión 2 guarda los residuos de la descomposición con su número del top (antes el del complejo,
    sin el solvente, los iones o la membrana): solo cambia un ligando con descomposición y con algo quitado antes que
    él (su máscara del complejo no es su número del top). Los demás dan lo mismo"""
    def movido(x):
        m = re.fullmatch(r":(\d+)", str(x.get("mascara_complejo") or ""))
        n = str(x.get("ligando") or "")[len(str(x.get("nombre") or "")):]
        return bool(m and n.isdigit() and int(m.group(1)) != int(n) and x.get("residuos"))
    return _algun_resumen(os.path.join("mmgbsa_results", "*", "summary.json"),
                          lambda d: any(movido(x) for x in d.get("ligandos") or []))


def _toca_interactions_6(meta):
    """interactions de la versión 6 da al Sr y al Ba su propia distancia al dador (la de metals): solo cambia
    uno con Sr o Ba en el top de la carpeta (el de los trozos, que lee el job)"""
    tops = [t for t in ficheros(EXT_TOP, ".") if not es_top_stripeado(t)]
    return bool(tops) and bool({38, 56} & set(numeros_atomicos(tops[0])))


def _toca_membrane_3(meta):
    """membrane de la versión 3 añade el perfil radial alrededor de la proteína: solo cambia uno con proteína (los CA
    de su summary.json)"""
    return _algun_resumen(MEMBRANE, lambda d: bool(d.get("ca_proteina")))


CAMBIOS = {
    "pockets": [
        Cambio(2, "the pocket of each ligand followed frame by frame, also when it is not among the largest",
               _toca_pockets_2),
        Cambio(3, "what fills each pocket measured on all the frames (before, on 200 of them)", _toca_pockets_3),
        Cambio(4, "the points of each --site near its residues in 10 % of the frames or more (before, near their "
                  "mean position)", _toca_pockets_4),
        # la 5: con el motor de makep, el agua de los trozos en su imagen más cercana a la proteína (primer
        # arreglo). La 6: cada agua en cada imagen suya cerca de la proteína. Las rehízo la 7
        Cambio(5, None, None),
        Cambio(6, None, None),
        # la 7: en cada imagen suya que cae en la esfera de su rejilla (lejos del centro se perdía en una parte
        # de los frames)
        Cambio(7, "with the makep engine, each water of the chunks in every periodic image of it in the grid "
                  "(before, in one image: far from the centre, the water was missed in part of the frames)",
               _toca_pockets_7),
    ],
    "hydration": [
        # la 2: el agua en su imagen más cercana a la proteína (primer arreglo, lo rehízo la 4) y la referencia a
        # > 10 Å del soluto, también de los lípidos y los ligandos
        Cambio(2, "the reference water more than 10 A from the lipids and the ligands too (before, only from the "
                  "protein)", None),
        # la 3: cada agua en cada imagen suya cerca de la proteína. La rehízo la 4
        Cambio(3, None, None),
        # la 4: en cada imagen suya en la esfera de la región (la de cada frame se quedaba corta)
        Cambio(4, "each water in every periodic image of it in the region (before, in one image: far from the "
                  "centre, the water was missed in part of the frames)", None),
        # la 5: cada sitio con >= 0,28 en la esfera de su centro refinado (BPTI: siete quedaban en 0,27), y los canales
        # y la red de la fase 3
        Cambio(5, "every site with a water in at least 28 % of the frames in the sphere of its refined centre, the "
                  "one shown (before, some weak sites were below it), and the channels of the interior and the hops "
                  "of the water between sites", None),
        # la 6: las cavidades y los canales por el agua que guardan (con 30 Å³ de espacio con agua no salía
        # ninguna de BPTI)
        Cambio(6, "the cavities and channels of the interior by the water they hold, also those of one water "
                  "(before, by 30 A3 of space with water: small ones were missed)", None),
        # la 7: el agua enterrada también es interior (la sonda de 1,4 Å no cabía en la cavidad de W122)
        Cambio(7, "the buried waters that the probe of 1.4 A did not reach are interior too", None),
        # la 8: R1 de la residencia, estructural también con <= 3 aguas distintas en >= 10 ns ocupado
        Cambio(8, "a site that keeps the same few waters (at most 3 in 10 ns or more occupied) is structural, also "
                  "when they leave its sphere for a frame (before, stable or intermediate, marked trapped in the "
                  "report)", None),
    ],
    "rmsd": [
        Cambio(2, "the RMSD against the minimized structure (min2, or the equilibration without it) and not the "
                  "first frame of the range", _toca_rmsd_2),
        # la 3: cambia todos, también con super_ref
        Cambio(3, "the RMSF of each residue without weighting its atoms by mass, and the equilibrated part of the "
                  "run", None),
        Cambio(4, "the RMSF peaks with a threshold that leaves out the ends of each chain (before, of the whole "
                  "protein)", _toca_rmsd_4),
        # la 5: la letra de cada copia de un homo-oligómero en rmsd_chain_<letra>.dat, la del PDB también si la copia
        # empieza por un cap
        Cambio(5, "the RMSD of each chain of a homo-oligomer named by its chain in the PDB also when the copy starts "
                  "with a cap (before, by order: A and C for the chains B and C)", _toca_rmsd_5),
    ],
    "cluster": [
        Cambio(2, "each ligand clustered by its pose in the pocket (after superposing the protein), not by its "
                  "conformation alone", _toca_cluster_2),
    ],
    "ligand": [
        Cambio(2, "with the atom of each ligand that moves most", None),
        Cambio(3, "the atom of each ligand that moves most over the frames with it in the site", None),
        # la 4: sin los lípidos de una membrana en el bolsillo
        Cambio(4, "without the lipids of a membrane in the pocket (they exchange during the run: makep "
                  "submit-interactions gives them in one row per type)", None),
        # la 5: autoimage mode byvec
        Cambio(5, "the RMSD of a ligand that leaves the site without jumps to another periodic image", None),
        # la 6: la fracción de los contactos nativos (Q) y su ocupación, y sin la huella de interacciones ni las aguas
        # puente (las da interactions)
        Cambio(6, "with the fraction of native contacts (Q) and the native contacts kept, and without its own "
                  "fingerprint of interactions and bridging waters (makep submit-interactions gives them)", None),
        # la 7: un par nativo (a 4,0 Å) se pierde por encima de 5,0 Å, no de 4,0
        Cambio(7, "a native contact (a pair within 4.0 Å in the start) is lost only beyond 5.0 Å, so a pair that "
                  "breathes around 4 Å is kept (before, beyond 4.0 Å: Q came out lower)", None),
    ],
    "membrane": [
        # la 2: el orden de cada especie y cada cola por separado (membrane.nombre_cola)
        Cambio(2, "the order parameter of each lipid species and each tail apart (before, the same tail of two "
                  "species, or the two tails of a DPPC, were averaged together)", None),
        # la 3: el perfil radial alrededor de la proteína (radial.dat)
        Cambio(3, "the radial profile of the bilayer around the protein (the height of each leaflet and the "
                  "thickness by distance from the protein axis), which the analyses before did not have",
               _toca_membrane_3),
    ],
    "sasa": [
        # la 2: los iones de la completa en el complejo y en el receptor
        Cambio(2, "the metal ions of the full trajectory go in the complex and in the receptor of each ligand, as in "
                  "MM-GBSA: the buried % and the interface of a ligand next to a metal change", _toca_sasa_2),
    ],
    "metals": [
        # la 2: la típica por residuo del dador (sistema_utils.DISTANCIA_METAL_RESIDUO)
        Cambio(2, "the typical distance of the S of a Met to a Cu is 2.50 A, not the 2.20 A of a Cys thiolate: "
                  "another % of frames in the typical range", _toca_metals_2),
        # la 3: también de una Met que MCPB.py renombra (MT1), por sus átomos
        Cambio(3, "the typical distance of 2.50 A of the S of a Met to a Cu also for a Met renamed by MCPB.py (MT1): "
                  "another % of frames in the typical range", _toca_metals_3),
    ],
    "interactions": [
        # la 2: el frame representativo es el snapshot del umbral por defecto (huella.escalones), con el de cada
        # escalón del deslizador. Las ocupaciones no cambian: cambian el frame, su PDB, el guion de PyMOL y lo que se
        # dibuja
        Cambio(2, "the representative frame is the one with the interactions shown together (it could be one with "
                  "none of them), with a snapshot for each threshold of the report", None),
        # la 3: los lípidos de una membrana, una fila por tipo (huella.LIPIDOS)
        Cambio(3, "the lipids of a membrane go in one row per type of interaction (they exchange during the run)",
               None),
        # la 4: la fila de los lípidos da todos sus átomos del ligando, el % de cada clase (por_atomos_lig) y el de
        # cada sentido (sentidos)
        Cambio(4, "the row of the lipids with the % of each part of the ligand and of each direction", None),
        # la 5: los puentes de H con el criterio estricto por residuo (hbonds_strong de summary.json: lo que compara
        # makep compare)
        Cambio(5, "the H bonds with the strict criterion per residue, with their block error (what makep compare "
                  "compares)", None),
        # la 6: el Sr y el Ba con su propia distancia al dador, la de metals (3,1 y 3,2 Å, antes la del Ca, 3,0)
        Cambio(6, "the Sr and the Ba coordinate a donor up to 3.1 and 3.2 A, as in makep submit-metals (it was the "
                  "3.0 A of the Ca)", _toca_interactions_6),
    ],
    # protonation, en la 1: PROPKA como el review en frames de los trozos (protonacion.py)
    "landscape": [
        # la 1: PCA de los CA comunes con un peso por réplica y k-means sobre las primeras PC (paisaje.py). La 2: la
        # prueba de robustez (el índice de Rand ajustado y el emparejamiento de los clusters) con el peso de cada
        # réplica, como lo demás del mapa: antes contaba frames
        Cambio(2, "the robustness check of the clusters with the weight of each replica, as the rest of the map "
                  "(before, a replica with more frames weighed more there)", None),
    ],
    "mmgbsa": [
        Cambio(2, "the residues of the per-residue decomposition by their number in the topology (before, by their "
                  "number in the complex without the solvent: another residue if something removed came before)",
               _toca_mmgbsa_2),
    ],
    "bridges": [
        # la 2: la ocupación de un puente de H con una cadena lateral, solo con los frames en que la cadena lateral
        # está en el puente (ocupacion_lateral)
        Cambio(2, "the occupancy of an H bond with a side chain counts only the frames with a side chain atom in the "
                  "bond (before, also those with only a bond between the backbones of the two residues)", None),
        # la 3: los grupos cargados por los enlaces del top (interacciones.Quimica, como interactions: un CYM, un TYM
        # o un aminoácido modificado con carga) y el error por bloques de cada ocupación (makep compare)
        Cambio(3, "the charged groups by the bonds of the topology, as in interactions (a CYM, a TYM or a charged "
                  "modified residue too), and the block error of each occupancy (makep compare gives an interval "
                  "with one replica per state)", None),
    ],
}


def _le_toca(cambio, meta):
    """¿El cambio le toca al análisis de esta carpeta? Sin poder leer lo que mira su toca, no"""
    if cambio.toca is None:
        return True
    try:
        return bool(cambio.toca(meta or {}))
    except (OSError, ValueError, AttributeError, KeyError, TypeError, IndexError):
        return False


def cambios_de(job, meta):
    """Los cambios del método de job desde la versión con la que se hizo un análisis (meta, sus metadatos: sin
    "metodo", la 1) que le tocan (CAMBIOS), en orden"""
    antes = (meta or {}).get("metodo") or 1
    return [c for c in CAMBIOS.get(job, ()) if c.version > antes and c.texto and _le_toca(c, meta)]


def metodo_viejo(job, meta):
    """Lo que dice status de un análisis hecho con una versión anterior del método a la que le toca algún cambio
    (cambios_de): 'with an earlier method (version 7, now 8: <lo que cambió>)', y con varios, cada uno con su versión.
    None si es de la de ahora o si no le toca ninguno"""
    cambios = cambios_de(job, meta)
    if not cambios:
        return None
    antes, ahora = (meta or {}).get("metodo") or 1, METODOS[job]
    if len(cambios) == 1:
        return f"with an earlier method (version {antes}, now {ahora}: {cambios[0].texto})"
    return (f"with an earlier method (version {antes}, now {ahora}). "
            + ". ".join(f"Version {c.version}: {c.texto}" for c in cambios))


_CRITERIOS_CARPETA = {}


_ERROR_CONF = {}


def criterios_conf(job):
    """Los umbrales de las interacciones que el makep.conf de esta carpeta (en cascada) cambia para ese job:
    {clave: valor}. Una vez por carpeta. None si makep.conf tiene errores (error_conf dice el primero):
    sim_config.cargar los imprime y sale, y status se cortaba a mitad de su tabla"""
    clave = (os.getcwd(), job)
    if clave not in _CRITERIOS_CARPETA:
        salida = io.StringIO()
        try:
            with contextlib.redirect_stdout(salida):
                valores = sim_config.valores_job(sim_config.cargar(), job)
            _CRITERIOS_CARPETA[clave] = {k: valores[k] for k in INTERACCIONES_UMBRALES
                                         if valores.get(k) is not None}
        except SystemExit:
            lineas = [x.strip().lstrip("- ").strip() for x in salida.getvalue().splitlines()[1:] if x.strip()]
            _ERROR_CONF[os.getcwd()] = lineas[0] if lineas else "it cannot be read"
            _CRITERIOS_CARPETA[clave] = None
    return _CRITERIOS_CARPETA[clave]


def error_conf():
    """El primer error del makep.conf de esta carpeta, si criterios_conf no lo pudo leer ('' si no)"""
    return _ERROR_CONF.get(os.getcwd(), "")


def umbrales_cli(job, meta):
    """{constante: valor} de los umbrales de un análisis que se dieron a mano en la línea de órdenes de su envío
    (makep submit-interactions --hbond-da-max 3.3: "UMBRALES_CLI" de sus parámetros, submit_job.build_job_params).
    Son suyos, como cualquier otra opción dada a mano: status no los compara con makep.conf y --outdated los
    conserva"""
    if job not in CRITERIOS_JOBS:
        return {}
    a_mano = (params_de(meta) or {}).get("UMBRALES_CLI") or []
    criterios = ((meta or {}).get("opciones") or {}).get("criterios") or {}
    return {umbrales.CLAVES_CONF[k]: criterios[umbrales.CLAVES_CONF[k]] for k in a_mano
            if k in umbrales.CLAVES_CONF and umbrales.CLAVES_CONF[k] in criterios}


def criterios_distintos(job, meta):
    """{constante: (el del análisis, el de ahora)} de los umbrales de las interacciones con que se hizo un análisis
    (los de sus metadatos, opciones "criterios") que no son los de ahora: los de makep con lo que cambia el
    makep.conf de esta carpeta. Cambiar un umbral en makep.conf deja el análisis desactualizado, y --outdated lo
    rehace con los de ahora. Los que se dieron a mano en su envío (umbrales_cli) no se comparan. {} si el job no usa
    esos criterios, si son los mismos o si makep.conf no se puede leer (error_conf)"""
    if job not in CRITERIOS_JOBS:
        return {}
    de_conf = criterios_conf(job)
    if de_conf is None:
        return {}
    ahora = umbrales.defecto()
    ahora.update({umbrales.CLAVES_CONF[k]: v for k, v in de_conf.items()})
    ahora.update(umbrales_cli(job, meta))
    return umbrales.distintos((meta.get("opciones") or {}).get("criterios"), ahora)


def params_relanzar(job, meta):
    """Los parámetros con los que --outdated rehace un análisis: los de su envío (sus metadatos), sin la selección de
    una parte (config.SELECCION_PARCIAL, el "seleccion_parcial" de JOBS_CONFIG: lo rehace todo. Con `makep
    submit-ligand --ligand 9LI` guardado, --outdated rehacía solo el 9LI y las fichas de los demás, de otro tramo o de
    otro método, se descartaban: se perdían y status ya no avisaba, ronda 11b del cluster). Los umbrales de las
    interacciones (CRITERIOS_JOBS) no son los de su envío: los del makep.conf de ahora (un análisis hecho con otros es
    justo lo que --outdated rehace), salvo los que se dieron a mano en la línea de órdenes ("UMBRALES_CLI"), que se
    conservan"""
    params = params_de(meta)
    if params is not None and job in CRITERIOS_JOBS:
        grupo = CRITERIOS_JOBS[job]
        a_mano = set(params.get("UMBRALES_CLI") or [])
        mios = {k: v for k, v in (params.get(grupo) or {}).items()
                if k not in INTERACCIONES_UMBRALES or k in a_mano}
        mios.update({k: v for k, v in (criterios_conf(job) or {}).items() if k not in a_mano})
        params = {k: v for k, v in params.items() if k != grupo}
        if mios:
            params[grupo] = mios
    if not params:
        return params
    grupo, opcion = SELECCION_PARCIAL.get(job, (None, None))
    if isinstance(params.get(grupo), dict) and opcion in params[grupo]:
        resto = {k: v for k, v in params[grupo].items() if k != opcion}
        params = {k: v for k, v in params.items() if k != grupo}
        if resto:
            params[grupo] = resto
    return params


def fichas_que_faltan(meta, que="the card"):
    """Lo que le falta a un ligand hecho, o '': las fichas que se descartaron sin rehacer ("sin_rehacer" de sus
    metadatos: con --ligand, las de los demás ligandos de otro tramo, método u opciones). Uno de antes de apuntarlas
    hecho con --ligand pudo perderlas sin decirlo (el r1 de la ronda 11b): se avisa, y --outdated lo rehace con todos.
    No avisa de los ligandos que no se pidieron nunca ni de los que fallaron (el job acabó con error)"""
    opciones = meta.get("opciones") or {}
    if "sin_rehacer" in opciones:
        faltan = opciones["sin_rehacer"] or []
        return f"without {que} of {', '.join(faltan)}" if faltan else ""
    seleccion = ((params_de(meta) or {}).get("LIGAND") or {}).get("ligand")
    if seleccion:
        return f"made with --ligand {seleccion} by an earlier makep, the cards of the other ligands may be missing"
    return ""


def de_otra_completa(m, completa):
    """Los metadatos m de un análisis son de otra *mdfull.nc que la de ahora: otro nombre u otros frames, o la misma
    rehecha después por fulltraj (con --full y otro --super-ref, con los mismos frames: antes no se veía y --outdated
    no la rehacía). Por la fecha que fulltraj apunta en su .json: la que guardó el análisis
    (fecha_completa) o, en uno de antes, si el análisis acabó antes de que se hiciera"""
    if m.get("trayectoria") != completa["fichero"] or m.get("frames_trayectoria") != completa["frames"]:
        return True
    creada = completa.get("creada")
    if not creada:
        return False
    if m.get("fecha_completa"):
        return m["fecha_completa"] != creada
    return bool(m.get("fecha")) and m["fecha"] < creada


def texto_otro_dt(meta, ahora):
    """Lo que dice status de un análisis hecho con otro tiempo por frame que el de ahora (más de un 1 %), o ''"""
    antes = meta.get("ns_por_frame")
    if ahora and antes and abs(antes - ahora) > 0.01 * ahora:
        return f"{tramo(meta)}, with {antes * 1000:g} ps per frame (it is {ahora * 1000:g}): its time axis is wrong"
    return ""


def sobre_que(job, patrones, completa):
    """(texto, aviso): sobre qué parte de la dinámica está hecho el análisis y, si está desactualizado, por qué (el
    primer motivo de _sobre_que). Un método anterior se dice siempre: con otro motivo delante, después de él (una
    completa de antes escondía el desglose de lo que cambió en el método)"""
    texto, aviso = _sobre_que(job, patrones, completa)
    if aviso:
        metas = metadatos(job)
        cambio = metodo_viejo(job, metas[0]) if metas else None
        if cambio and cambio not in texto:
            texto = f"{texto}, {cambio}"
    return texto, aviso


def _sobre_que(job, patrones, completa):
    """(texto, aviso): sobre qué parte de la dinámica está hecho el análisis. Con metadatos, el tramo
    exacto y si la *mdfull.nc ha cambiado desde entonces; sin ellos (jobs anteriores), por fechas:
    resultados más viejos que la *mdfull.nc = hechos antes de volver a concatenar. Los que leen los trozos
    (TROZOS_JOBS: membrane), si cubren los frames que hay ahora"""
    if job in TROZOS_JOBS:
        metas = metadatos(job)
        if not metas:
            return "", False
        m, total = metas[0], frames_trozos()
        if total and m.get("frames_trayectoria") and m["frames_trayectoria"] < total:
            return f"{tramo(m)} of {m['frames_trayectoria']} frames (now {total})", True
        # un trozo que leyó con otro contenido o que ya no está (los mismos frames: antes no se veía, y --outdated
        # rehacía la completa y no este análisis). En todas sus fichas
        cambiados = sorted({t for x in metas for t in trozos_leidos_cambiados(x)}, key=orden_trozos)
        if cambiados:
            return (f"{tramo(m)}, {len(cambiados)} of the chunks it read changed or gone since "
                    f"({_rango(cambiados)})"), True
        # con otro tiempo por frame, como los de la completa (antes la rama de los trozos no
        # lo miraba, aunque guardar_meta lo apunta en todos)
        otro_dt = texto_otro_dt(m, ns_frame_trozos())
        if otro_dt:
            return otro_dt, True
        cambio = metodo_viejo(job, m)
        if cambio:
            return f"{tramo(m)}, {cambio}", True
        de_cadena = cadena_sin_apuntar(job, m)
        if de_cadena:
            return f"{tramo(m)}, {texto_cadena(de_cadena)}", True
        iones = iones_sin_apuntar(job, m)
        if iones:
            return f"{tramo(m)}, {texto_iones(iones)}", True
        otros = criterios_distintos(job, m)
        if otros:
            return (f"{tramo(m)}, with other interaction thresholds: {umbrales.texto_distintos(otros)}"), True
        faltan = (fichas_que_faltan(m, "the card" if job == "ligand" else "the interactions")
                  if job in SELECCION_PARCIAL else "")
        if faltan:
            return f"{tramo(m)}, {faltan} (--outdated redoes all of them)", True
        if job in CRITERIOS_JOBS and criterios_conf(job) is None:
            return f"{tramo(m)}, thresholds not compared: makep.conf has errors ({error_conf()})", False
        a_mano = umbrales_cli(job, m)
        if a_mano:   # no está desactualizado: son los que se pidieron, y se dice
            return (f"{tramo(m)}, with " + ", ".join(f"{k.lower()} {umbrales.texto_valor(k, v)}"
                                                    for k, v in a_mano.items())
                    + " given on the command line"), False
        return tramo(m), False
    if completa is None or job == "rst2pdb":
        return "", False
    if job == "fulltraj":
        return completa["alcance"], completa["parcial"]
    metas = metadatos(job)
    if metas and not lee_trayectoria(job, metas[0].get("opciones")):
        # hecho sin la completa: no se queda desactualizado con ella
        return tramo(metas[0]), False
    if metas:
        viejas = [m for m in metas if de_otra_completa(m, completa)]
        if viejas and len(viejas) < len(metas):  # MM-GBSA: algún ligando relanzado
            return f"{len(viejas)}/{len(metas)} ligands from an earlier full trajectory", True
        if viejas:
            rehecha = viejas[0].get("trayectoria") == completa["fichero"] \
                and viejas[0].get("frames_trayectoria") == completa["frames"]
            return (f"earlier full trajectory{' (made again since, with the same frames)' if rehecha else ''}: "
                    f"{tramo(viejas[0])}"), True
        if completa["parcial"]:
            return f"{tramo(metas[0])} (partial full trajectory)", True
        # hecho con otro tiempo por frame (antes de leerlo de los NetCDF: en CHARMM-GUI salía el de step6.1, 5 ps)
        otro_dt = texto_otro_dt(metas[0], completa.get("ns_frame"))
        if otro_dt:
            return otro_dt, True
        m0 = metas[0]
        if job == "pca" and "t0_xtc" not in (m0.get("opciones") or {}) and (
                (m0.get("inicio") or 1) > 1 or (m0.get("fin") and m0.get("frames_trayectoria")
                                                 and m0["fin"] < m0["frames_trayectoria"])):
            # antes, -b/-e contados desde 0 ps y el .xtc con el tiempo de Amber: otra ventana que la pedida
            return (f"{tramo(m0)}, but its time window counted from 0 ps and the run does not start there: it may "
                    "be of other frames"), True
        viejo = rmsd_ligando_viejo(metas[0]) if job == "rmsd" else None
        if viejo:
            antes = ("on all their atoms, H included" if viejo == "H"
                     else "without matching their symmetric atoms (a ring flip counted as movement)")
            return (f"{tramo(metas[0])}, with the RMSD of the ligands {antes} (now the heavy atoms with the symmetric "
                    "ones matched, as the ligand cards)"), True
        if job == "measures" and distancias_por_masa(metas[0]):
            return (f"{tramo(metas[0])}, with the distances between groups of atoms from their centre of mass (now "
                    "the geometric centre)"), True
        if job == "measures" and angulos_sin_imagen(metas[0]):
            return (f"{tramo(metas[0])}, with its angles and dihedrals without the periodic image (now with it: "
                    "between molecules across the box they were other values)"), True
        if job == "measures" and imagen_dentro_de_molecula(metas[0]):
            return (f"{tramo(metas[0])}, with the periodic image also inside a molecule (now only between molecules: a "
                    "distance or a vector longer than half the box inside a protein came out shorter)"), True
        cambio, error_medidas = medidas_cambiadas(metas[0]) if job == "measures" else ("", None)
        if cambio:
            return f"{tramo(metas[0])}, with other measures than now: {cambio}", True
        cambio = metodo_viejo(job, metas[0])
        if cambio:
            return f"{tramo(metas[0])}, {cambio}", True
        de_cadena = cadena_sin_apuntar(job, metas[0])
        if de_cadena:
            return f"{tramo(metas[0])}, {texto_cadena(de_cadena)}", True
        iones = iones_sin_apuntar(job, metas[0])
        if iones:
            return f"{tramo(metas[0])}, {texto_iones(iones)}", True
        fosfatos = fosfatos_sin_contar(job, metas[0])
        if fosfatos:
            return f"{tramo(metas[0])}, {texto_fosfatos(job, fosfatos)}", True
        if error_medidas:  # no está desactualizado por esto, y se dice (relanzado, fallaría igual)
            return f"{tramo(metas[0])}, measures not compared ({error_medidas})", False
        return tramo(metas[0]), False
    rutas = [r for p in patrones for r in glob_preferente(p)]
    viejas = [r for r in rutas if mas_reciente(r) < completa["fecha"]]
    if not viejas:
        return completa["alcance"], completa["parcial"]
    if job == "mmgbsa" and len(viejas) < len(rutas):  # un resumen.json por ligando
        return f"{len(viejas)}/{len(rutas)} ligands from an earlier full trajectory", True
    return "from an earlier full trajectory", True


# Orden en que se relanzan (el del pipeline) y quién usa la *mdfull.nc: de JOBS_CONFIG
ORDEN_RELANZAR = RELANZABLES


def orden_relanzar(job):
    """Posición del job al relanzar: la de ORDEN_RELANZAR y, los que leen los trozos (membrane), al final"""
    return ORDEN_RELANZAR.index(job) if job in ORDEN_RELANZAR else len(ORDEN_RELANZAR)


def desactualizados(en_cola, d=None):
    """
    Lo que no cubre la dinámica actual o está hecho de otra manera (lo que enseña makep status; no toca nada):
    [{"job", "params", "motivo"}], params = los del envío anterior (metadatos del job) o None (makep.conf/
    valores por defecto, para resultados de antes de los metadatos). Solo análisis que ya tienen resultados. Con
    "quitar" (los residuos de cadena que tomó por ligandos), los que no se rehacen sino que se quitan (restos_sin_job).
    d: lo de datos_sistema(), si ya se ha leído (makep status lo lee una vez: antes, dos veces cada cabecera)
    """
    d = d or datos_sistema()
    if not d["chunks"] or d["total"] == 0:
        return []
    if "fulltraj" in en_cola:  # ya se está rehaciendo la completa: lo demás, cuando acabe
        return []
    completa = d["completas"][0] if d["completas"] else None
    plan = []

    def restos_de(job):
        """La entrada del plan de un análisis que no se rehace sino que se quita (restos_sin_job), o None"""
        metas = metadatos(job)
        residuos = restos_sin_job(job, metas[0]) if metas else []
        return {"job": job, "params": None, "motivo": texto_cadena(residuos, True), "quitar": residuos} \
            if residuos else None

    rehacer_completa = completa is None or completa["parcial"]
    if rehacer_completa:
        meta = leer_meta(completa["fichero"][:-len(".nc")] + ".json") if completa else None
        plan.append({"job": "fulltraj", "params": params_de(meta),
                     "motivo": completa["aviso"] if completa else "no *mdfull.nc"})

    for job in ORDEN_RELANZAR[1:]:
        patrones = RESULTADOS[job]
        if job in en_cola or not any(glob_preferente(p) for p in patrones):
            continue
        restos = restos_de(job)
        if restos:
            plan.append(restos)
            continue
        if rehacer_completa:
            motivo, aviso = "the *mdfull.nc is being redone", True
        else:
            motivo, aviso = sobre_que(job, patrones, completa)
        if not aviso:
            continue
        metas = metadatos(job)
        if job == "mmgbsa" and metas and not rehacer_completa:
            # Solo los ligandos hechos con otra completa (cada uno, con sus parámetros)
            metas = [m for m in metas if de_otra_completa(m, completa)] or metas
        if job == "mmgbsa" and metas and all(params_de(m) for m in metas):
            plan += [{"job": job, "params": params_de(m), "motivo": motivo} for m in metas]
        else:
            plan.append({"job": job, "params": (params_relanzar(job, metas[0]) if len(metas) == 1 else None),
                         "motivo": motivo})

    # Los que leen los trozos (membrane): si no cubren los frames que hay ahora, con sus mismos parámetros
    for job in TROZOS_JOBS:
        if job in en_cola or not any(glob_preferente(p) for p in RESULTADOS[job]):
            continue
        restos = restos_de(job)
        if restos:
            plan.append(restos)
            continue
        motivo, aviso = sobre_que(job, RESULTADOS[job], completa)
        if aviso:
            metas = metadatos(job)
            plan.append({"job": job, "params": params_relanzar(job, metas[0]) if metas else None, "motivo": motivo})

    # pca lee el .xtc de amb2gro: si se rehace pca con otra completa, amb2gro también
    if any(p["job"] == "pca" for p in plan) and not any(p["job"] == "amb2gro" for p in plan):
        if rehacer_completa or not glob.glob("amber2gromacs/*.xtc"):
            meta = leer_meta("amber2gromacs")
            plan.append({"job": "amb2gro", "params": params_de(meta), "motivo": "needed by pca"})
    plan.sort(key=lambda p: orden_relanzar(p["job"]))
    return plan
