# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
Los umbrales de las interacciones no covalentes: una sola tabla para el motor (interacciones.py, en los nodos) y para
el portal (makep.conf, status, methods.txt), sin numpy (Python 3.7).
"""

import textwrap

# La única tabla de umbrales: constante -> (valor, unidad, uso, qué mide, referencia). Es la del expediente de
# criterios (sus 36 constantes con el mismo nombre, más METAL_D_MAX_SR y METAL_D_MAX_BA, que añade makep,
# las distancias de metals.py para el Sr y el Ba), adoptada como los criterios de makep. Son valores por defecto científicos: el de aquí no
# se cambia por cuenta propia (cambiaría los resultados de todo lo que use el motor: subir entonces la versión del
# método, utils.METODOS, de sus jobs). Quien quiera otro en su simulación lo pone en su makep.conf
# Uso: "exige" (el umbral del tipo), "deriva" (sale de lo guardado, no decide si la interacción está), "guarda" (hasta
# dónde se guarda el candidato), "opcional" (apagado por defecto) y "percepcion" (una vez, sobre el top)
UMBRALES = {
    "RING_PLANAR_MAX": (0.25, "A", "percepcion", "desviación máxima de un átomo del plano medio de un anillo de 5 o 6 "
                        "en la estructura de referencia", "medido en el expediente: en la dinámica, 0,12 A como mucho"),
    "TOPO_MIN_BONDS": (4, "enlaces", "percepcion", "separación mínima por enlaces entre los dos átomos de un par (se "
                       "excluyen 1-2, 1-3 y 1-4)", "convenio de los campos de fuerza; McDonald y Thornton 1994"),
    "CHARGE_CHECK_TOL": (0.35, "e", "percepcion", "diferencia máxima entre la carga formal percibida de un residuo y "
                         "la suma de sus cargas parciales: si se pasa, aviso en el log",
                         "medido en el expediente: 0 fallos en 11.687 residuos fuera de los unidos a un metal"),
    "HBOND_DA_MAX": (3.5, "A", "exige", "puente de H: distancia D···A entre el dador (N, O) y el aceptor (N, O)",
                     "Jeffrey 1997; Steiner 2002"),
    "HBOND_DHA_MIN": (120.0, "grados", "exige", "puente de H: ángulo D-H···A en el hidrógeno",
                      "Baker y Hubbard 1984; IUPAC 2011"),
    "HBOND_HAX_MIN": (90.0, "grados", "exige", "puente de H: ángulo H···A-X en el aceptor, con cada vecino pesado X. "
                      "Solo para los aceptores sueltos (carbonilo, hidroxilo, éter, N). No se aplica a un agua ni a "
                      "un O terminal de un grupo oxo (carboxilato, fosfato, sulfato): ahí, de cada dador cuenta solo "
                      "el O del grupo con el H···A más corto, sin ángulo, y el grupo acepta como uno",
                      "McDonald y Thornton 1994 (H-A-AA > 90); medido en el expediente (3.6): en un grupo con varios "
                      "O, el 99 % de los otros O queda por debajo de 90 y también el 4-8 % de los más cercanos"),
    "HBOND_STRONG_DA_MAX": (3.0, "A", "deriva", "D···A de la columna 'strong' (el criterio de cpptraj hbond)",
                            "cpptraj hbond (Roe y Cheatham 2013)"),
    "HBOND_STRONG_DHA_MIN": (135.0, "grados", "deriva", "D-H···A de la columna 'strong'", "cpptraj hbond"),
    "HBOND_STORE_DA_MAX": (3.9, "A", "guarda", "hasta dónde se guarda el candidato de puente de H, para aplicar "
                           "después otro criterio sin releer", "McDonald y Thornton 1994 (D···A < 3,9, ángulos > 90)"),
    "HBOND_STORE_DHA_MIN": (90.0, "grados", "guarda", "ángulo mínimo del candidato que se guarda",
                            "McDonald y Thornton 1994"),
    "HBOND_S_DA_MAX": (4.0, "A", "opcional", "D···A cuando el dador o el aceptor es un S (Cys S-H, Met S, tiolato)",
                       "Zhou et al. 2009"),
    "CHO_HA_MAX": (2.7, "A", "opcional", "H···O de un C-H···O (no se calcula: la constante queda preparada)",
                   "Derewenda et al. 1995; Horowitz y Trievel 2012"),
    "CHO_CHA_MIN": (120.0, "grados", "opcional", "ángulo C-H···O (no se calcula)", "Derewenda et al. 1995"),
    "SALT_D_MAX": (4.0, "A", "exige", "puente salino: distancia mínima entre un átomo con carga del catión y uno del "
                   "anión", "Barlow y Thornton 1983; Kumar y Nussinov 2002"),
    "SALT_CONTACT_D_MAX": (3.5, "A", "deriva", "N···O para contar cuántos N y cuántos O hacen contacto (monodentado "
                           "o bidentado): no cambia la ocupación", "Donald, Kulp y DeGrado 2011"),
    "SALT_STORE_D_MAX": (6.0, "A", "guarda", "hasta dónde se guarda el par iónico (más allá ya no cabe un agua entre "
                         "los dos grupos)", "medido en el expediente"),
    "HYD_D_MAX": (4.5, "A", "exige", "contacto hidrofóbico: distancia mínima entre un C apolar de cada residuo (C "
                  "unido solo a C o H)", "Bouysset y Fiorucci 2021 (ProLIF, 4,5); medido en el expediente"),
    "HYD_PLIP_D_MAX": (4.0, "A", "deriva", "el corte de PLIP, para comparar la partida (un cristal) con PLIP",
                       "Salentin 2015 (PLIP); Ferreira de Freitas y Schapira 2017"),
    "PI_D_MAX": (5.5, "A", "exige", "apilamiento π paralelo: distancia entre los centros de los dos anillos",
                 "Salentin 2015 (PLIP); McGaughey 1998"),
    "PI_PAR_ANG_MAX": (30.0, "grados", "exige", "apilamiento π paralelo: ángulo entre las normales de los dos planos",
                       "Salentin 2015 (PLIP)"),
    "PI_PAR_OFFSET_MAX": (3.0, "A", "exige", "apilamiento π paralelo: desplazamiento lateral (del centro de un anillo "
                          "al eje normal del otro, el menor de los dos)", "medido en el expediente"),
    "PI_T_D_MAX": (6.0, "A", "exige", "apilamiento π en T: distancia entre los centros",
                   "entre PLIP (5,5) y ProLIF (6,5); medido en el expediente"),
    "PI_T_ANG_MIN": (50.0, "grados", "exige", "apilamiento π en T: ángulo entre las normales de los dos planos",
                     "Bouysset y Fiorucci 2021 (ProLIF, 50 a 90)"),
    "PI_T_OFFSET_MAX": (2.0, "A", "exige", "apilamiento π en T: desplazamiento del centro de un anillo sobre el plano "
                        "del otro (el menor)", "Salentin 2015 (PLIP)"),
    "CATPI_D_MAX": (6.0, "A", "exige", "catión-π: distancia del centro de carga (el N de un amonio, el C central de un "
                    "guanidinio o un amidinio, el centro de un imidazolio) al centro del anillo",
                    "Gallivan y Dougherty 1999"),
    "CATPI_THETA_MAX": (45.0, "grados", "exige", "catión-π: ángulo entre el vector del centro del anillo al catión y "
                        "la normal", "Marshall et al. 2009; medido en el expediente"),
    "XB_D_EXTRA": (0.2, "A", "exige", "enlace de halógeno: margen sobre la suma de los radios de Bondi de X y A",
                   "Auffinger 2004 (suma de radios); medido en el expediente"),
    "XB_CXA_MIN": (140.0, "grados", "exige", "enlace de halógeno: ángulo C-X···A", "Scholfield 2013; Auffinger 2004"),
    "XB_XAY_MIN": (90.0, "grados", "deriva", "enlace de halógeno: ángulo X···A-Y en el aceptor (se guarda, no se "
                   "exige)", "Auffinger 2004 (media 113); Salentin 2015 (120 +- 30)"),
    "XB_XAY_MAX": (150.0, "grados", "deriva", "enlace de halógeno: ángulo X···A-Y en el aceptor (se guarda, no se "
                   "exige)", "Salentin 2015"),
    "METAL_D_MAX": (2.8, "A", "exige", "metal: distancia al dador (N, O, S) de la primera capa",
                    "Harding 2001 y 2006; Zheng 2017; MCPB.py (cut_off 2,8)"),
    "METAL_D_MAX_CA": (3.0, "A", "exige", "lo mismo para el Ca", "Harding 2006; makep (metals.py)"),
    "METAL_D_MAX_SR": (3.1, "A", "exige", "lo mismo para el Sr (su esfera es más ancha que la del Ca)",
                       "Harding 2006; makep (metals.py)"),
    "METAL_D_MAX_BA": (3.2, "A", "exige", "lo mismo para el Ba", "Harding 2006; makep (metals.py)"),
    "METAL_NEAR_D_MAX": (4.0, "A", "guarda", "hasta dónde se guarda un dador cerca del metal ('near', como metals.py)",
                         "makep (metals.py)"),
    "WATER_ORDER_MAX": (2, "aguas", "exige", "número máximo de aguas de un agua puente: cada eslabón es un puente de "
                        "H con el criterio de hbond", "Bouysset y Fiorucci 2021 (ProLIF); GetContacts"),
    "LIFE_TOL_FRAMES": (1, "frames", "deriva", "frames seguidos sin la interacción que no cortan un tramo (vida y "
                        "tiempo de residencia)", "Impey, Madden y McDonald 1983"),
    "CONTACT_D_MAX": (4.5, "A", "exige", "contacto: distancia mínima entre átomos pesados de dos residuos (define la "
                      "interfaz, no se enseña como interacción)", "Melo et al. 2020 (dynetan)"),
}

# ---------------------------------------------------------------------------------------- makep.conf y metadatos
# Cada umbral se puede poner en makep.conf con su nombre en minúsculas ([interactions] hbond_da_max = 3.3). Aquí, el
# intervalo razonable de cada uno: fuera de él es un error (un 35 por 3.5, un ángulo en radianes), no un criterio
LIMITES = {
    "RING_PLANAR_MAX": (0.05, 1.0), "TOPO_MIN_BONDS": (1, 6), "CHARGE_CHECK_TOL": (0.05, 1.0),
    "HBOND_DA_MAX": (2.5, 4.5), "HBOND_DHA_MIN": (90.0, 180.0), "HBOND_HAX_MIN": (0.0, 150.0),
    "HBOND_STRONG_DA_MAX": (2.5, 4.5), "HBOND_STRONG_DHA_MIN": (90.0, 180.0),
    "HBOND_STORE_DA_MAX": (2.5, 5.0), "HBOND_STORE_DHA_MIN": (60.0, 180.0),
    "SALT_D_MAX": (2.5, 6.0), "SALT_CONTACT_D_MAX": (2.5, 6.0), "SALT_STORE_D_MAX": (2.5, 8.0),
    "HYD_D_MAX": (3.0, 6.0), "HYD_PLIP_D_MAX": (3.0, 6.0),
    "PI_D_MAX": (3.0, 8.0), "PI_PAR_ANG_MAX": (0.0, 45.0), "PI_PAR_OFFSET_MAX": (0.0, 5.0),
    "PI_T_D_MAX": (3.0, 8.0), "PI_T_ANG_MIN": (45.0, 90.0), "PI_T_OFFSET_MAX": (0.0, 5.0),
    "CATPI_D_MAX": (3.0, 8.0), "CATPI_THETA_MAX": (0.0, 90.0),
    "XB_D_EXTRA": (-0.5, 1.0), "XB_CXA_MIN": (90.0, 180.0),
    "METAL_D_MAX": (1.5, 3.5), "METAL_D_MAX_CA": (1.5, 4.0), "METAL_D_MAX_SR": (1.5, 4.0),
    "METAL_D_MAX_BA": (1.5, 4.0), "METAL_NEAR_D_MAX": (1.5, 6.0),
    "WATER_ORDER_MAX": (0, 2), "LIFE_TOL_FRAMES": (0, 10),
}
# Los que no tienen clave en makep.conf, porque cambiarlos no cambia nada y una clave que no hace nada es una trampa
# (dejaba el análisis desactualizado, y salía en methods.txt y en la tarjeta como un umbral cambiado): el S y el
# C-H···O no se calculan (sus constantes quedan preparadas), el ángulo en el aceptor de un enlace de halógeno se
# guarda y no se exige (solo el juego de PLIP lo exige, para comparar) y ningún job calcula contactos (CONTACT_D_MAX
# es de la interfaz, que no está)
SIN_CLAVE = ("HBOND_S_DA_MAX", "CHO_HA_MAX", "CHO_CHA_MIN", "XB_XAY_MIN", "XB_XAY_MAX", "CONTACT_D_MAX")
# clave de makep.conf (y opción del job: --hbond-da-max) -> constante
CLAVES_CONF = {k.lower(): k for k in UMBRALES if k not in SIN_CLAVE}
UNIDAD = {"A": "A", "grados": "deg", "e": "e", "enlaces": "bonds", "aguas": "waters", "frames": "frames"}
# Qué tiene que cumplir un juego de criterios entre sus umbrales: (menor, mayor, por qué, en inglés). Que un par de
# anillos no sea paralelo y en T a la vez ya lo dan los intervalos (paralelo hasta 45 grados, en T desde 45)
ORDEN = (
    ("HBOND_DA_MAX", "HBOND_STORE_DA_MAX", "the H bond candidates are stored up to hbond_store_da_max"),
    ("HBOND_STORE_DHA_MIN", "HBOND_DHA_MIN", "the H bond candidates are stored from hbond_store_dha_min"),
    ("HBOND_STRONG_DA_MAX", "HBOND_DA_MAX", "the strong H bonds are taken from the H bonds"),
    ("HBOND_DHA_MIN", "HBOND_STRONG_DHA_MIN", "the strong H bonds are taken from the H bonds"),
    ("SALT_D_MAX", "SALT_STORE_D_MAX", "the ion pairs are stored up to salt_store_d_max"),
    ("SALT_CONTACT_D_MAX", "SALT_D_MAX", "the atoms in contact are counted inside the salt bridge"),
    # el puente de H entre dos grupos de carga opuesta no sale como fila (es de su puente salino): más allá del
    # puente salino no saldría en ninguna parte
    ("HBOND_DA_MAX", "SALT_D_MAX", "an H bond between two groups of opposite charge is counted in their salt "
     "bridge, not as another row"),
    ("HYD_PLIP_D_MAX", "HYD_D_MAX", "the PLIP cutoff is taken from the stored hydrophobic contacts"),
    ("METAL_D_MAX", "METAL_NEAR_D_MAX", "the donors near a metal are stored up to metal_near_d_max"),
    ("METAL_D_MAX_CA", "METAL_NEAR_D_MAX", "the donors near a metal are stored up to metal_near_d_max"),
    ("METAL_D_MAX_SR", "METAL_NEAR_D_MAX", "the donors near a metal are stored up to metal_near_d_max"),
    ("METAL_D_MAX_BA", "METAL_NEAR_D_MAX", "the donors near a metal are stored up to metal_near_d_max"),
)


def defecto():
    """{constante: valor} de la tabla"""
    return {k: v[0] for k, v in UMBRALES.items()}


def entero(constante):
    """¿Es un umbral entero (enlaces, aguas, frames)?"""
    return isinstance(UMBRALES[constante][0], int)


def texto_valor(constante, valor):
    """'3.3 A', '120 deg', '2 waters' (ASCII: para los mensajes, el log y methods.txt)"""
    return f"{valor:g} {UNIDAD[UMBRALES[constante][1]]}"


def convertir(clave, texto):
    """El valor de un umbral dado como texto (makep.conf, la línea de órdenes), comprobado contra su intervalo
    (LIMITES). clave: la de makep.conf o la constante. ValueError (en inglés, sin la clave) si no vale"""
    constante = CLAVES_CONF.get(str(clave).lower()) or str(clave).upper()
    if constante not in LIMITES:
        raise ValueError("unknown interaction threshold")
    minimo, maximo = LIMITES[constante]
    try:
        valor = int(str(texto).strip()) if entero(constante) else float(str(texto).strip())
    except ValueError:
        raise ValueError("must be an integer" if entero(constante) else "must be a number")
    if not minimo <= valor <= maximo:   # también fuera un nan
        raise ValueError(f"must be between {minimo:g} and {maximo:g} {UNIDAD[UMBRALES[constante][1]]} "
                         f"(default: {UMBRALES[constante][0]:g})")
    return valor


def conversor(clave):
    """El conversor de una clave de makep.conf (sim_config.CLAVES)"""
    def conv(texto):
        return convertir(clave, texto)
    conv.__name__ = clave
    return conv


def incoherencias(c):
    """Lo que no cuadra entre los umbrales de un juego (ORDEN): ['hbond_da_max (3.8 A) cannot be greater than
    hbond_store_da_max (3.6 A): the H bond candidates are stored up to hbond_store_da_max']"""
    return [f"{a.lower()} ({texto_valor(a, c[a])}) cannot be greater than {b.lower()} ({texto_valor(b, c[b])}): "
            f"{porque}" for a, b, porque in ORDEN if c[a] > c[b]]


def juego(cambios=None):
    """El juego de criterios: los de la tabla con los cambios ({clave de makep.conf o constante: valor}, los None
    no cuentan), cada uno comprobado contra su intervalo y todos entre sí (incoherencias). ValueError con todos los
    errores, en inglés"""
    c, errores = defecto(), []
    for clave, valor in (cambios or {}).items():
        if valor is None:
            continue
        constante = CLAVES_CONF.get(str(clave).lower()) or str(clave).upper()
        try:
            c[constante] = convertir(constante, valor)
        except ValueError as e:
            errores.append(f"{str(clave).lower()} = {valor}: {e}")
    errores += incoherencias(c)
    if errores:
        raise ValueError(". ".join(errores))
    return c


def cambiados(c):
    """{constante: valor} de los umbrales de un juego que no son los de la tabla (los de makep.conf), en su orden. Un
    juego de antes sin una constante nueva: esa no cuenta"""
    return {k: c[k] for k in UMBRALES if k in c and c[k] != UMBRALES[k][0]}


def distintos(a, b):
    """{constante: (valor en a, valor en b)} de los umbrales en que dos juegos no coinciden (lo que falta en uno es
    el de la tabla)"""
    res = {}
    for k, v in UMBRALES.items():
        va, vb = (a or {}).get(k, v[0]), (b or {}).get(k, v[0])
        if va != vb:
            res[k] = (va, vb)
    return res


def texto_distintos(dif, maximo=3, otro="now"):
    """'hbond_da_max 3.3 A (now 3.5 A), salt_d_max 4.5 A (now 4 A) and 2 more' de distintos(a, b). otro: cómo se
    llama el segundo juego ("now": el de ahora)"""
    partes = [f"{k.lower()} {texto_valor(k, va)} ({otro} {texto_valor(k, vb)})" for k, (va, vb) in dif.items()]
    return ", ".join(partes[:maximo]) + (f" and {len(partes) - maximo} more" if len(partes) > maximo else "")


# Qué mide cada umbral, en inglés y en ASCII (lo que ve el usuario: la plantilla de makep.conf, la ayuda del job y
# methods.txt). La tabla de arriba lo dice en castellano, con su referencia
AYUDA = {
    "RING_PLANAR_MAX": "aromatic ring: largest distance of an atom to the mean plane of the ring in the start "
                       "structure",
    "TOPO_MIN_BONDS": "fewest bonds between the two atoms of a pair (4: no 1-2, 1-3 nor 1-4 pairs)",
    "CHARGE_CHECK_TOL": "warning in the log if the formal charge perceived of a residue and the sum of its partial "
                        "charges differ by this or more",
    "HBOND_DA_MAX": "H bond: largest donor-acceptor distance",
    "HBOND_DHA_MIN": "H bond: smallest D-H...A angle",
    "HBOND_HAX_MIN": "H bond: smallest H...A-X angle at a lone acceptor (carbonyl, hydroxyl, ether, N). Not for a "
                     "carboxylate, phosphate or sulfate (the O closest to the H counts) nor a water",
    "HBOND_STRONG_DA_MAX": "strong H bond (the column 'strong', the criterion of cpptraj hbond): D...A",
    "HBOND_STRONG_DHA_MIN": "strong H bond: D-H...A angle",
    "HBOND_STORE_DA_MAX": "H bond candidates are stored up to this D...A (to apply another criterion later)",
    "HBOND_STORE_DHA_MIN": "H bond candidates are stored from this D-H...A angle",
    "SALT_D_MAX": "salt bridge: closest charged atoms of the cation and the anion (also the repulsion warning "
                  "between groups of the same charge)",
    "SALT_CONTACT_D_MAX": "salt bridge: N...O to count how many atoms of each group are in contact (mono or "
                          "bidentate). It does not change the occupancy",
    "SALT_STORE_D_MAX": "ion pairs are stored up to this distance",
    "HYD_D_MAX": "hydrophobic contact: closest apolar carbons (bound only to C or H) of the two residues",
    "HYD_PLIP_D_MAX": "the hydrophobic cutoff of PLIP, to compare the start structure with PLIP",
    "PI_D_MAX": "parallel pi stacking: distance between the ring centres",
    "PI_PAR_ANG_MAX": "parallel pi stacking: largest angle between the two planes",
    "PI_PAR_OFFSET_MAX": "parallel pi stacking: largest lateral offset",
    "PI_T_D_MAX": "T-shaped pi stacking: distance between the ring centres",
    "PI_T_ANG_MIN": "T-shaped pi stacking: smallest angle between the two planes",
    "PI_T_OFFSET_MAX": "T-shaped pi stacking: largest offset of one centre over the plane of the other ring",
    "CATPI_D_MAX": "cation-pi: distance from the centre of charge to the ring centre",
    "CATPI_THETA_MAX": "cation-pi: largest angle between the ring normal and the line to the cation",
    "XB_D_EXTRA": "halogen bond: margin over the sum of the Bondi radii of X and the acceptor",
    "XB_CXA_MIN": "halogen bond: smallest C-X...A angle",
    "METAL_D_MAX": "metal: largest distance to a donor (N, O, S) of the first shell",
    "METAL_D_MAX_CA": "the same for Ca",
    "METAL_D_MAX_SR": "the same for Sr",
    "METAL_D_MAX_BA": "the same for Ba",
    "METAL_NEAR_D_MAX": "donors near a metal are stored up to this distance",
    "WATER_ORDER_MAX": "water bridges: most waters in a bridge (0: none). Each link is an H bond",
    "LIFE_TOL_FRAMES": "lifetimes: frames in a row without the interaction that do not end a stretch",
}


def ayuda_umbral(clave):
    """La ayuda de la opción de un umbral (--hbond-da-max): qué mide y su valor por defecto"""
    k = CLAVES_CONF[clave]
    return f"{AYUDA[k][0].upper()}{AYUDA[k][1:]} (default: {texto_valor(k, UMBRALES[k][0])})"


def lineas_plantilla(ancho=29):
    """Las líneas comentadas de la plantilla de makep.conf, una por umbral con clave: '# hbond_da_max = 3.5   # A.
    H bond: largest donor-acceptor distance'"""
    lineas = []
    for clave, k in CLAVES_CONF.items():
        izq = f"# {clave} = {UMBRALES[k][0]:g}"
        partes = textwrap.wrap(f"{UNIDAD[UMBRALES[k][1]]}. {AYUDA[k]}", 118 - ancho - 4)
        lineas.append(f"{izq:<{ancho}}  # {partes[0]}")
        lineas += [f"#{'':<{ancho - 1}}  # {x}" for x in partes[1:]]
    return lineas
