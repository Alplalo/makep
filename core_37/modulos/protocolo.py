# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
El protocolo de la minimización y la equilibración que escribe makep: min0/min1/min2.in y sub_min.sh, los <paso>.in
de la equilibración y sub_eq.sh, su --time, el barostato y el cut, y cómo se leen de una carpeta (pasos_carpeta,
leer_protocolo). Lo usan el menú (input_manager), makep min, replicas, prod, status y derivar. Estaba en
input_manager.py junto al menú.
"""

import os
import re
import stat

from modulos.config import (
    mem_por_cpu,
    motor_md,
    motor_min,
    mem_md,
    orden_amber,
    PARA_SANDER_SH,
    modulo_amber,
    purgar_modulos,
    cabecera_sbatch,
    lineas_scratch,
    trap_salida,
    APUNTAR_MONITOR,
    PARAR_MONITOR,
    tiempo_job,
    TIEMPO_INPUTS,
    MARGEN_EQ,
    MIN_EQ_H,
    ENERGIA_ROTA_SH,
    formato_tiempo,
    JOBS_PATH,
    MOL_ENV_PATH,
    MEMBRANE_RESIDUES,
)
# (config pone prog_jobs en el path)
from utils import (residuos_top, estructura_build, restart_num_atoms, top_num_atoms, con_membrana,  # noqa: E402
                   linea_huella_in, valor_namelist)
from seguir_paso import MAX_PARTES  # noqa: E402
from restricciones import texto_min0, PROTOCOLOS  # noqa: E402


def tiene_membrana(top):
    """¿Hay una membrana (MEMBRANE_RESIDUES, también los de Lipid21, al menos utils.LIPIDOS_MINIMO residuos) en el
    top? Entonces la equilibración es la de CHARMM-GUI y la presión va semiisotrópica"""
    try:
        return con_membrana(residuos_top(top), MEMBRANE_RESIDUES)
    except OSError:
        return False


# Barostato de un sistema con membrana: x e y juntos, z aparte (ntp=3), sin tensión superficial (csurften=3,
# gamma_ten=0, dos interfaces). Berendsen (barostat=1) escrito, no por defecto: es el de pmemd si no se dice, y con el
# que se validaron Lipid14/Lipid21 (con Monte Carlo el área por lípido sale ~3 Å² más baja, según sus autores en la
# lista de Amber, y Monte Carlo con ntp=3 está poco probado). En agua la producción va en NVT
BAROSTATO_MEMBRANA = "ntb=2, ntp=3, barostat=1, csurften=3, gamma_ten=0.0, ninterface=2, taup=1.0,"
BAROSTATO_AGUA = "ntb=2, ntp=1, barostat=1, taup=2.0,"
# El de Monte Carlo (barostat=2: el NPT exacto), como opción en agua (makep replicas --barostat montecarlo, barostat =
# en makep.conf); por defecto Berendsen hasta medirlo, y una membrana sigue con el suyo
BAROSTATO_AGUA_MC = "ntb=2, ntp=1, barostat=2, mcbarint=100, taup=2.0,"
BAROSTATOS = ("berendsen", "montecarlo")


def barostato_de(membrana, barostato="berendsen"):
    """La línea del barostato de un paso NPT: el de la membrana, o en agua Berendsen o Monte Carlo"""
    if membrana:
        return BAROSTATO_MEMBRANA
    return BAROSTATO_AGUA_MC if barostato == "montecarlo" else BAROSTATO_AGUA
TEMPERATURA = 300.0   # K: equilibración y producción (--temperature / temperature = en makep.conf)
# El cut (Å) de la equilibración y la producción: 8 en agua (el de Amber con PME; pmemd corrige el Lennard-Jones de
# largo alcance con su vdwmeth=1 de por defecto) y 10 con membrana (Lipid21 se validó así). En la ronda 9 del cluster,
# 4DST a 8 Å tardaba un 18 % menos. Sin top no se sabe si hay membrana: 10. La minimización sigue a 10
CORTE_SOLUBLE = 8.0
CORTE_MEMBRANA = 10.0
CORTES = (CORTE_SOLUBLE, CORTE_MEMBRANA)


def corte_de(membrana):
    """El cut de makep para un sistema con o sin membrana"""
    return CORTE_MEMBRANA if membrana else CORTE_SOLUBLE


def corte_bajo_membrana(corte, membrana):
    """¿Un cut (el de unas entradas, o None) por debajo del de la membrana en un sistema con membrana? makep
    replicas les daba el del agua a las réplicas nuevas de un sistema con membrana (de 7c6b80b, el 06/11/2026, a la
    tercera ronda de derive, el 21/11/2026, por buscar el top desde rN/eq): no se hereda y status lo dice"""
    return bool(membrana) and corte is not None and corte < CORTE_MEMBRANA


def corte_entradas(carpetas):
    """El cut de los inputs de makep que ya hay en esas carpetas (el eq_press.in de una eq, el mdin de una prod), si
    es uno de los de makep (CORTES), o None: una réplica nueva de un proyecto lleva el de las que ya tiene (las de
    antes del corte a 8 Å siguen a 10 y siguen siendo comparables). Con varios, el menor (una réplica del 06/11 con la
    eq a 8 y la prod a 10: el que hay que avisar). Leído como Amber (valor_namelist): sin los comentarios (un mdin
    arreglado a mano con la línea vieja comentada daba 8) y sin caerse con un valor que no es un número"""
    cortes = []
    for carpeta in carpetas:
        for nombre in ("eq_press.in", "mdin"):
            try:
                with open(os.path.join(carpeta, nombre)) as f:
                    corte = valor_namelist(f.read(), "cut")
            except OSError:
                continue
            if corte in CORTES:
                cortes.append(corte)
    return min(cortes) if cortes else None
# El Python de los jobs que necesitan algo más que bash (restricciones.py, y con numpy comprobar_min.py y
# comprobar_eq.py): el del entorno mol (el de makep system), o el python3 del nodo
PYTHON_JOB = f'PY="{MOL_ENV_PATH}/bin/python"; [[ -x $PY ]] || PY=python3'
CHECK_PROBLEMAS = 3   # código de salida de comprobar_min.py cuando encuentra algo (1: no ha podido comprobar)
# La carpeta de scratch del job: sin TMPDIR, `cd $SCRATCH_DIR` iba al HOME y el rsync del final copiaba el HOME entero
# en la carpeta del job
COMPROBAR_SCRATCH = ('[[ -n $SCRATCH_DIR && -d $SCRATCH_DIR ]] || { echo "ERROR: no scratch folder (TMPDIR is not '
                     'set)"; exit 1; }\n')
SUB_EQ = "sub_eq.sh"


SUB_MIN = "sub_min.sh"


CICLOS_MIN2 = 5000  # maxcyc del último paso (todo el sistema), y de cada makep min --continue


RE_CICLOS_PREVIOS = re.compile(r"after (\d+) cycles of this step before")


def ciclos_hechos(carpeta="."):
    """Los ciclos del último paso (todo el sistema) que lleva la minimización de una carpeta, para el makep min
    --continue que sigue desde ella: los que hizo su último sander (el NSTEP del final de min2.o: menos que los
    pedidos si convergió o falló la búsqueda en línea) más los de antes que apunta su min2.in si era ya de un
    --continue. Sin un min2.o acabado: si su min2.in es de un --continue (uno que falló), solo los de antes; si no,
    los que pedía. Antes se sumaban siempre los pedidos, y methods.txt daba más pasos de los que hubo"""
    import comprobar_min  # aquí: solo lo usa makep min --continue
    try:
        with open(os.path.join(carpeta, "min2.in")) as f:
            texto = f.read()
    except OSError:
        texto = ""
    m, previos = re.search(r"maxcyc\s*=\s*(\d+)", texto), RE_CICLOS_PREVIOS.search(texto)
    final = comprobar_min.leer_mdout(os.path.join(carpeta, "min2.o"))
    hechos = final["pasos"] if final else 0 if previos else int(m.group(1)) if m else 0
    return hechos + (int(previos.group(1)) if previos else 0)


def texto_min2(diedros=("", ""), ciclos=CICLOS_MIN2, previos=0):
    """min2.in: todo el sistema, ciclos pasos (los 4/5 primeros de máximo descenso). diedros: las dos líneas de las
    restricciones de los diedros de los lípidos (con membrana). previos: los ciclos de este paso hechos antes (makep
    min --continue), en un comentario que leen ciclos_hechos y methods.txt"""
    return ("#\n# Minimization of the whole system\n"
            + (f"# makep min --continue: after {previos} cycles of this step before\n" if previos else "")
            + "#\n&cntrl\n"
            f"  imin=1, maxcyc={ciclos}, ncyc={ciclos * 4 // 5},\n"
            f"  drms=0.01, ntb=1, ntp=0, cut=10.0,\n{diedros[0]}&end\n{diedros[1]}")


def escribir_min(top, crd, n_cpus, queue_config, qos_name, nombre_job, mascara_h, mascara_agua, traer=(),
                 membrana=False, build=None, continuar=None, ciclos=CICLOS_MIN2, previos=0, libres=None,
                 en_proyecto=False):
    """min0.in (H de la proteína), min1.in (aguas), min2.in (todo) y sub_min.sh en esta carpeta, con el min_engine de
    la cola (config.motor_min: sander.MPI con n_cpus procesos, o sander en una CPU).
    mascara_h / mascara_agua: las bellymask de los dos primeros pasos. traer: [(ruta relativa, nombre)] que sub_min.sh
    copia a la carpeta al arrancar, siempre (makep min encadenado a un build que aún no ha acabado: con --overwrite la
    carpeta tiene los de antes). build: la carpeta del build (relativa a esta), si estaba en cola al enviar:
    sub_min.sh rehace min0.in al empezar, con el top y las cadenas laterales que reconstruyó tleap (restricciones.py
    min0). membrana:
    min1 y min2 con los diedros de los lípidos restringidos (cis, centros quirales: como el step6.0 de CHARMM-GUI;
    sub_min.sh escribe min.rest con restricciones.py). Al final, comprobar_min.py: anillos atravesados, centros
    quirales invertidos o cis/trans que cambian -> el job acaba con error (min_check.json), con cómo acabó cada paso
    (sus salidas: el GMAX y su átomo, si paró por pasos). continuar (makep min --continue): el restart de la
    minimización de antes (su ruta relativa a esta carpeta, en previous_min_<fecha>/): solo el último paso, ciclos
    pasos más de todo el sistema desde él, con las mismas restricciones y la misma comprobación frente al build
    (min0.in y min1.in no se tocan: son los de la minimización que se continúa). previos: los ciclos de ese paso que
    lleva ya (ciclos_hechos, antes de apartarla). libres: (¿van en la máscara las cadenas laterales de tleap?, las
    claves de las de min_free que van), para la cabecera de min0.in. en_proyecto: lo llama makep min (la comprobación
    aconseja makep min --continue: el menú 5.1 no lo tiene)"""
    prefijo = os.path.splitext(top)[0]
    # con membrana: los diedros de los lípidos (sander lee DISANG tras &wt; min.rest lo escribe el job)
    diedros = ("  nmropt=1,\n" if membrana else "", "&wt type='END' /\nDISANG=min.rest\n" if membrana else "")
    amber_module = modulo_amber(queue_config)
    programa = motor_min(queue_config)
    if not programa.endswith(".MPI"):  # sander, en una CPU
        n_cpus = 1
    if not continuar:
        with open("min0.in", "w") as f:
            f.write(texto_min0(mascara_h, *(libres or (None, ()))))
        with open("min1.in", "w") as f:
            f.write("#\n# Minimization of the waters\n#\n&cntrl\n  imin=1, maxcyc=10000, ncyc=2000,\n"
                    "  drms=0.01, ntb=1, ntp=0, cut=10.0,\n  ibelly=1,\n"
                    f"  bellymask='{mascara_agua}',\n{diedros[0]}&end\n{diedros[1]}")
    with open("min2.in", "w") as f:
        f.write(texto_min2(diedros, ciclos, previos))
    with open(SUB_MIN, "w") as f:
        # --mem como todos los jobs: lo que da SLURM sin él, pero dicho (sander no pide más)
        f.write(cabecera_sbatch(nombre_job, "min.out", "min.err", queue_config, qos_name,
                                tiempo_job(queue_config, defecto=TIEMPO_INPUTS["min"])[0], tareas=n_cpus,
                                mem_gb=max(8, int(mem_por_cpu(queue_config) * n_cpus))))
        f.write("\n# Load modules\nsource /etc/profile\n")
        f.write(f"{purgar_modulos(queue_config)}\n")
        f.write(f"{amber_module}\n\nexport OMP_NUM_THREADS=1\n\n")
        f.write("WORK_DIR=${SLURM_SUBMIT_DIR}\n")
        f.write(lineas_scratch() + "\n" + COMPROBAR_SCRATCH + "\n")
        if traer:
            # siempre: con un build --overwrite en cola, 02_min tiene el top de antes (antes se minimizaba ese)
            f.write("# Topology and coordinates of the build (it had not finished when this was submitted)\n")
            for ruta, nombre in traer:  # (la carpeta, entre comillas en todo el guion: puede tener espacios)
                f.write(f"cp -p \"$WORK_DIR\"/{ruta} \"$WORK_DIR\"/{nombre} || "
                        f"{{ echo \"ERROR: cannot find {ruta}\"; exit 1; }}\n")
            f.write("\n")
        f.write("# Copy input files and files needed\ncd \"$SCRATCH_DIR\" || exit 1\n")
        f.write("rsync -au \"$WORK_DIR\"/*.in .\n")
        f.write(f"rsync -au \"$WORK_DIR\"/{top} .\nrsync -au \"$WORK_DIR\"/{crd} .\n\n")
        inicio = f"{prefijo}_min2_start.rst"
        if continuar:
            f.write("# makep min --continue: the last step again, from the minimized structure of before\n"
                    f"cp -p \"$WORK_DIR\"/{continuar} {inicio} || "  # (lo lee exportar.ficheros_proyecto)
                    f"{{ echo \"ERROR: cannot find {continuar}\"; exit 1; }}\n\n")
        f.write(f"{PYTHON_JOB}\n")
        if build:
            f.write("# min0.in with the topology and the side chains rebuilt by tleap (system.json of the build,\n"
                    "# which had not finished when this was submitted): they move in the first step\n")
            f.write(f'"$PY" {JOBS_PATH}/restricciones.py min0 --top {top} --build "$WORK_DIR"/{build} || exit 1\n\n')
        if membrana:
            f.write("# Lipid dihedral restraints (cis double bonds, chiral centres) at their values in the build\n")
            f.write(f'"$PY" {JOBS_PATH}/restricciones.py diedros --top {top} --coords {crd} --out min.rest || '
                    '{ echo "ERROR: could not write the lipid dihedral restraints"; exit 1; }\n\n')
        f.write("# Run the job. A step that fails stops the job with an error (its outputs are copied back): a restart\n"
                "# that is there does not say that sander finished\n")
        pasos = [(0, crd, crd), (1, f"{prefijo}_min0.rst", f"{prefijo}_min0.rst"),
                 (2, f"{prefijo}_min1.rst", f"{prefijo}_min1.rst")]
        if continuar:
            pasos = [(2, inicio, inicio)]
        for k, entrada, ref in pasos:  # antes no se miraba lo que devolvía mpirun
            f.write(f"{orden_amber(programa, n_cpus)} -O -i min{k}.in -o min{k}.o -p {top} -c {entrada} "
                    f"-r {prefijo}_min{k}.rst -ref {ref} -inf min{k}.inf \\\n"
                    f"    || {{ echo \"ERROR: min{k} failed ({programa} exit code $?)\"; "
                    + (f"rm -f {inicio}; " if continuar else "") + "rsync -au * \"$WORK_DIR\"/; exit 1; }\n")
        f.write("\n")
        f.write("# Check of the minimized structure: rings pierced by a bond, chiral centres inverted and cis/trans\n"
                "# flips with respect to the build (min_check.json). Minimizing does not fix them, MD does not undo them\n")
        f.write(f"CHECK=0\n[[ -s {prefijo}_min2.rst ]] && {{ \"$PY\" {JOBS_PATH}/comprobar_min.py --top {top} "
                f"--initial {crd} --final {prefijo}_min2.rst --mdout "
                + " ".join(f"min{k}.o" for k, _, _ in pasos) + (" --project" if en_proyecto else "")
                + "; CHECK=$?; }\n\n")
        if continuar:  # (el de partida no vuelve a la carpeta: está en la de la minimización de antes)
            f.write(f"rm -f {inicio}\n")
        f.write("# Copy output files to the original directory\nrsync -au * \"$WORK_DIR\"/\n")
        f.write("# No final restart = error: what waits for it with afterok (makep replicas) is cancelled. The one\n"
                "# written here, in the scratch folder (with makep min --overwrite the folder had the one of before)\n")
        f.write(f"[[ -s {prefijo}_min2.rst ]] || {{ echo \"ERROR: {prefijo}_min2.rst was not written\"; exit 1; }}\n")
        f.write(f"if (( CHECK == {CHECK_PROBLEMAS} )); then\n"
                "    echo \"ERROR: the structure check found problems (min_check.json): the replicas are not started\"\n"
                "    exit 1\nelif (( CHECK != 0 )); then\n"
                "    echo \"WARNING: the structure check could not run (see above)\"\nfi\n")
    os.chmod(SUB_MIN, stat.S_IRWXU)


# pmemd.cuda, átomos x pasos por segundo para estimar un bloque sin ninguno medido, algo por debajo del más lento medido
# (RTX 3080, 2 fs). Con membrana, con cut 10 o sin cut en el mdin, el de la ronda 9 (cut 10: POPC con OPC 4,7e7, con
# TIP3P 4,7e7, 1CZP 5,7e7, 3CB8 6,7e7, 4DST 6,6e7). En agua con el cut de makep (8 Å), el de la ronda 10 (4DST, el
# bloque más lento 7,2e7; con 4,5e7 los jobs de "20 h" duraban 10,4), con margen para un sistema pequeño, que rinde
# menos (1CZP frente a 4DST a cut 10, x 0,86). Las RTX 4090 de gpu2 van más deprisa: la estimación se queda corta de
# bloques, no se pasa del --time (y por_job_auto deja 4 h de margen hasta las 24 de la cola)
ATOMOS_PASOS_S = 4.5e7
ATOMOS_PASOS_S_AGUA = 6.0e7
# Por debajo del sistema más pequeño medido (1CZP, 26 661 átomos) la GPU rinde menos y no hay datos: el ritmo, a la baja
# con la raíz del tamaño (un péptido de 5 000 átomos, x 0,43). Quedarse corto solo cuesta jobs más cortos; pasarse deja
# la cadena con bloques sin hacer (cada job hace los que caben en el --time)
ATOMOS_MEDIDO_MIN = 27000


def es_agua(corte, membrana):
    """El tipo de un sistema para su velocidad: en agua con un cut de CORTE_SOLUBLE o menos (True), o los demás (con
    membrana, con cut 10, el de un proyecto de antes, o sin cut). De él salen el ritmo de la regla (ritmo_base) y los
    bloques medidos que le valen (rendimiento.factor_cola)"""
    return corte is not None and corte <= CORTE_SOLUBLE and not membrana


def ritmo_base(corte, membrana, natom=None):
    """Los átomos x pasos por segundo de la regla de makep: ATOMOS_PASOS_S_AGUA en agua con el cut de makep (es_agua),
    ATOMOS_PASOS_S si no; con menos de ATOMOS_MEDIDO_MIN átomos, por la raíz de lo que le falta. La usan la estimación
    de un bloque (ritmo_estimado) y la velocidad medida de cada nodo frente a ella (rendimiento.py)"""
    ritmo = ATOMOS_PASOS_S_AGUA if es_agua(corte, membrana) else ATOMOS_PASOS_S
    return ritmo * min(1.0, (natom or ATOMOS_MEDIDO_MIN) / ATOMOS_MEDIDO_MIN) ** 0.5


def entorno_mdin(top, texto_mdin, membrana=None):
    """(cut del mdin, membrana), lo que piden es_agua y ritmo_base. membrana: si ya se sabe (si no, del top, y solo
    cuando importa: un cut de CORTE_SOLUBLE o menos)"""
    corte = valor_namelist(texto_mdin, "cut")
    if membrana is None and corte is not None and corte <= CORTE_SOLUBLE:
        membrana = tiene_membrana(top)
    return corte, membrana


def ritmo_estimado(top, texto_mdin, natom=None, membrana=None):
    """Los átomos x pasos por segundo con los que estimar un bloque: ritmo_base con el cut del mdin. membrana: si ya se
    sabe (entorno_mdin)"""
    return ritmo_base(*entorno_mdin(top, texto_mdin, membrana), natom)


def pasos_en_agua(top, pasos, membrana=None):
    """El tipo de una equilibración para la velocidad de la cola (es_agua): True si lo es el de cada <paso>.in. Con uno
    a cut 10, el de los demás, que va más despacio; sin alguno no se estima (tiempo_eq) y da igual"""
    for paso in pasos:
        try:
            with open(f"{paso}.in") as f:
                texto = f.read()
        except OSError:
            return False
        if not es_agua(*entorno_mdin(top, texto, membrana)):
            return False
    return True


# La minimización localizada de una réplica derivada corre en una CPU del job de la equilibración: segundos por
# átomo y ciclo que se le dan en su --time (pmemd en serie, con margen: ~1 s por ciclo con 100 000 átomos)
S_ATOMO_CICLO_MIN = 1e-5


def tiempo_eq(top, pasos, membrana=None, factor=1.0):
    """El --time de la equilibración ('H:MM:SS') o None (el límite de la cola) si no se sabe: lo que tardan sus pasos
    por los átomos del top y los pasos de MD de cada <paso>.in de la carpeta (ritmo_estimado, la regla de los
    bloques de la producción, entre factor: la velocidad de la cola, rendimiento.factor_cola), por MARGEN_EQ (las
    continuaciones de un NPT que para, un nodo más lento) y nunca menos de MIN_EQ_H horas. Antes siempre el límite
    (24 h) para unos 35 min de trabajo en agua: el planificador no podía meterla en un hueco (backfill), y la
    producción la espera"""
    natom = top_num_atoms(top) if top and os.path.isfile(top) else None
    if not natom:
        return None
    segundos = 0.0
    for paso in pasos:
        try:
            with open(f"{paso}.in") as f:
                texto = f.read()
        except OSError:
            return None
        nstlim = valor_namelist(texto, "nstlim", entero=True)
        if not nstlim or nstlim <= 0:
            return None
        # membrana: la que ya sabe escribir_sub_eq (si no, ritmo_estimado leía el top otra vez en cada paso)
        segundos += natom * nstlim / ritmo_estimado(top, texto, natom, membrana)
    segundos /= factor  # la minimización localizada de abajo va en una CPU: sin el factor de la cola
    if os.path.isfile("eq_min.in"):  # una réplica derivada: su minimización localizada, antes de los pasos
        with open("eq_min.in") as f:
            segundos += natom * (valor_namelist(f.read(), "maxcyc", entero=True) or 0) * S_ATOMO_CICLO_MIN
    return formato_tiempo(max(MIN_EQ_H * 3600, segundos * MARGEN_EQ))


def escribir_min_derivado(top, partida, residuo, opciones, corte):
    """eq_min.in de una réplica de un proyecto derivado (makep system derive): la minimización localizada con la que
    empieza su sub_eq.sh. Se mueven el ligando nuevo (residuo, desde 0, del top) y los residuos con algún átomo a
    menos de min_free_distance de él en las coordenadas de partida (por la imagen periódica más cercana), y todo lo
    demás va sujeto a su posición de partida con min_restraint (la entrada de grupos de Amber: un solo grupo, por
    rangos de átomos). -> (átomos libres, residuos libres)"""
    import derivacion as dv
    import restricciones as R
    t = R.Top(top)
    m = dv.leer_restart(partida)
    malla = dv.Malla(m["xyz"], m["caja"], opciones["min_free_distance"])
    libres = {residuo}
    for i in t.atomos(residuo):
        libres |= {t.residuo_de[k] for k, _ in malla.cerca(m["xyz"][i])}
    sujetos = [i for i in range(len(t.nombres)) if t.residuo_de[i] not in libres]
    rangos = R.tramos(sujetos)
    ciclos = int(opciones["min_cycles"])
    with open(dv.MIN_IN, "w") as f:
        f.write("#\n")
        f.write(f"# Minimization of {t.residuos[residuo]} {residuo + 1} (the new ligand of a derived system) and the "
                f"{len(libres) - 1} residues with an\n# atom within {opciones['min_free_distance']:g} A of it "
                f"({len(t.nombres) - len(sujetos)} atoms)\n")
        f.write(f"# Positional restraints (kcal/mol/A2, to the starting structure): everything else "
                f"{opciones['min_restraint']:g}\n")
        f.write(linea_huella_in(top))
        f.write("#\n&cntrl\n")
        f.write(f"  imin=1, maxcyc={ciclos}, ncyc={ciclos // 2},\n")
        f.write(f"  drms=0.01, ntb=1, ntp=0, cut={corte:.1f}, ntxo=2,\n")
        f.write("  ntr=1,\n/\n")
        f.write("makep everything away from the new ligand\n")
        f.write(f"{opciones['min_restraint']:.1f}\n")
        for k in range(0, len(rangos), 4):
            f.write("ATOM " + " ".join(f"{a} {b}" for a, b in rangos[k:k + 4]) + "\n")
        f.write("END\nEND\n")
    return len(t.nombres) - len(sujetos), len(libres)


def escribir_sub_eq(prefijo, top, min2, queue_config, qos_name, nombre_job, restraints=False, traer=(),
                    membrana=False, pasos=None, derivado=None, protocolo=None):
    """sub_eq.sh: los pasos de la equilibración (los que escribió escribir_in_eq, o los de los .in de la carpeta,
    pasos_carpeta) con pmemd.cuda desde la minimización: los que llevan restricciones posicionales con la minimización
    de referencia y después eq_press (con membrana, antes, restricciones.py escribe los .rest con los diedros de los
    lípidos en la estructura de partida). Sin restricciones (los .in de antes o los propios): eq_heat y eq_press.
    Acaba con error si no sale <prefijo>_eq_press.rst: así lo que espere con afterok (la producción) se cancela.
    traer: [(ruta relativa, nombre)] que copia a la carpeta al arrancar, siempre (la minimización aún corría
    cuando se envió: makep replicas en un proyecto). Cada paso acabado se copia a la carpeta al acabar, y otra vez
    sub_eq.sh sigue desde el último paso acabado (un TIMEOUT, un nodo que cae). derivado (una réplica de un proyecto
    derivado, makep system derive): el fichero con sus coordenadas de partida (el frame del padre con el ligando
    nuevo). Antes de los pasos, la minimización localizada de eq_min.in desde ellas (pmemd en la CPU del job) deja
    <prefijo>_min2.rst, comprobada como la de makep min, y de ahí todo sigue igual (la referencia de las
    restricciones, también en el último paso, que en un derivado las lleva). protocolo: su id en
    restricciones.PROTOCOLOS (por defecto, protocolo_de), que va con sus pasos en la línea del protocolo
    (linea_protocolo: la lee pasos_carpeta)"""
    pasos = list(pasos or pasos_carpeta())
    protocolo = protocolo or protocolo_de(pasos, membrana, derivado)
    amber = modulo_amber(queue_config)
    motor = motor_md(queue_config)
    # --time: lo que tardan sus pasos a la velocidad de la cola para su tipo de sistema (tiempo_eq por
    # rendimiento.factor_cola: en la GPU, la medida en sus nodos, gpu_speed del perfil o la regla de makep); en CPUs sin
    # bloques medidos, el límite de la cola
    from modulos.rendimiento import factor_cola  # aquí: rendimiento importa este módulo
    # con los .in propios, membrana solo dice si lleva los .rest de los lípidos (makep replicas): la hay o no por el top
    con_lipidos = tiene_membrana(top) if protocolo == "own" else membrana
    factor = factor_cola(queue_config, pasos_en_agua(top, pasos, con_lipidos))[0]
    estimado = tiempo_eq(top, pasos, membrana, factor) if factor else None
    sander = motor["programa"].startswith("sander")
    with open(SUB_EQ, "w") as f:
        f.write(cabecera_sbatch(nombre_job, "eq.out", "eq.err", queue_config, qos_name,
                                tiempo_job(queue_config, defecto=estimado or TIEMPO_INPUTS["eq"])[0],
                                tareas=motor["procesos"], mem_gb=mem_md(motor, queue_config), gpu=motor["gpu"]))
        f.write("\n")
        f.write(linea_protocolo(protocolo, pasos))
        f.write(f"name={prefijo}\nTOP={top}\nMIN2={min2}\n\n")
        f.write("# Load modules\nsource /etc/profile\n")
        f.write(f"{purgar_modulos(queue_config)}\n")
        f.write(f"{amber}\n\n")
        f.write("export OMP_NUM_THREADS=1\n")
        f.write(f"{PYTHON_JOB}\n\n")
        f.write("WORK_DIR=${SLURM_SUBMIT_DIR}\n")
        f.write(lineas_scratch() + "\n" + COMPROBAR_SCRATCH + "\n")
        if traer:
            # siempre: la minimización se rehízo (makep min --overwrite) y la carpeta tenía la de antes
            f.write("# Starting structure (the minimization had not finished when this was submitted)\n")
            for ruta, nombre in traer:
                f.write(f"cp -p \"$WORK_DIR\"/{ruta} \"$WORK_DIR\"/{nombre} || "
                        f"{{ echo \"ERROR: cannot find {ruta}\"; exit 1; }}\n")
            f.write("\n")
        f.write("# Copy input files and files needed\ncd \"$SCRATCH_DIR\" || exit 1\n")
        f.write("rsync -au --exclude='*_part[0-9]*.in' \"$WORK_DIR\"/*.in .\nrsync -au \"$WORK_DIR\"/$TOP .\n")
        f.write(f"rsync -au \"$WORK_DIR\"/{derivado} .\n" if derivado else "rsync -au \"$WORK_DIR\"/$MIN2 .\n")
        if restraints:
            f.write("rsync -au \"$WORK_DIR\"/*.list .\n")
            # los DISANG de otra carpeta o con otro nombre (restraints/x.list), en el scratch en su misma ruta, como
            # sub_prod.sh; los .rest de los lípidos los escribe el job; uno absoluto se lee de donde está
            f.write(r"""for f in $(sed -n 's/^[[:space:]]*DISANG[[:space:]]*=[[:space:]]*\([^[:space:],]*\).*/\1/p' """
                    r""""$WORK_DIR"/*.in | sort -u); do
    [[ $f == /* || $f == eq_*.rest || ! -f $WORK_DIR/$f ]] && continue
    mkdir -p "$(dirname "$f")" && cp -p "$WORK_DIR/$f" "$f" || exit 1
done
""")
        f.write("\n# The restraint groups of the .in are atom numbers of one topology: nothing runs if they were "
                "written\n# for another one (inputs copied from another system)\n")
        f.write(f'"$PY" {JOBS_PATH}/comprobar_eq.py --check-inputs --top $TOP --steps {" ".join(pasos)} || exit 1\n')
        f.write("\n# Progress for makep status: job and node, and the pmemd .inf files in the folder every 2 min\n")
        f.write("echo \"job=$SLURM_JOB_ID nodo=$SLURMD_NODENAME inicio=$(date +%s)\" > \"$WORK_DIR\"/eq.info\n")
        f.write(f"( while sleep 120; do for i in {' '.join(p + '.inf' for p in pasos)}; do [[ -f $i ]] && "
                "cp -f $i \"$WORK_DIR\"/; done; done ) >/dev/null 2>&1 &\n")
        f.write(APUNTAR_MONITOR + "\n" + trap_salida(PARAR_MONITOR) + "\n")
        f.write("\n# A step is done if pmemd ended with 0 and wrote its Final Performance Info. A pmemd that stops "
                "halfway\n# (the box changed too much in the first NPT...) leaves the restart of ntwr, and before the "
                "step\n# looked done and the production started from it\n")
        # cada paso acabado se copia a la carpeta en cuanto acaba: un TIMEOUT o un nodo que cae ya no se lleva lo hecho
        # (antes solo se copiaba al final), y sub_eq.sh otra vez sigue desde el último paso acabado (correr_paso)
        # una energía en NaN o en **** (la dinámica explotó) tampoco es un paso hecho: pmemd.cuda puede acabar con 0
        f.write(ENERGIA_ROTA_SH)
        f.write("paso_hecho() {  # $1 = exit code of pmemd, $2 = step\n"
                "    if [[ $1 -eq 0 && -s ${name}_$2.rst ]] && grep -q \"Final Performance Info\" ${name}_$2.o \\\n"
                "            && ! energia_rota ${name}_$2.o; then\n"
                "        rsync -au * \"$WORK_DIR\"/  # what is done is kept if the job stops later (time limit, node)\n"
                "        return 0\n"
                "    fi\n"
                "    echo \"ERROR: step $2 did not finish (exit code $1, see ${name}_$2.o)\"\n"
                "    energia_rota ${name}_$2.o && echo \"       NaN or overflowed (****) temperature or energies: "
                "the run blew up\"\n"
                "    grep -m2 -E \"ERROR|Error|changed too much|vlimit exceeded| NaN\" ${name}_$2.o | sed 's/^/       /'\n"
                "    [[ -f ${name}_$2.rst ]] && mv -f ${name}_$2.rst ${name}_$2.rst.incomplete\n"
                "    rsync -au * \"$WORK_DIR\"/\n"
                "    exit 1\n"
                "}\n")
        f.write("\n# pmemd.cuda stops an NPT step when the box has changed too much from the start of the run (\"Periodic "
                "box\n# dimensions have changed too much\": the GPU code does not rebuild its grid cells). As the Amber "
                "manual says,\n# the step goes on from its last restart, as many times as needed: the run that stopped is "
                "kept as\n# <name>_<step>_partN.o/.x/.rst and the next one runs <step>_part<N+1>.in (seguir_paso.py: "
                "the steps\n# that are left, irest=1, another seed). The last one has the usual names\n")
        f.write(f"MAX_PARTES={MAX_PARTES}\n")
        if sander:
            f.write(PARA_SANDER_SH)
        f.write("correr_paso() {  # $1 = step, $2 = starting structure, $3 = reference of the positional restraints\n"
                "    local paso=$1 partida=$2 inicio=$2 ref=$3 parte=0 entrada=$1.in rc\n"
                "    # done in an earlier run of this script (it stopped: time limit, node): not run again\n"
                "    if [[ -s $WORK_DIR/${name}_$paso.rst ]] && grep -qs \"Final Performance Info\" "
                "\"$WORK_DIR\"/${name}_$paso.o; then\n"
                "        echo \"Step $paso was done by an earlier run of sub_eq.sh: it is not run again\"\n"
                "        rsync -au \"$WORK_DIR\"/${name}_$paso.* \"$WORK_DIR\"/${name}_${paso}_part* . 2>/dev/null\n"
                "        return 0\n"
                "    fi\n"
                "    while true; do\n"
                + ("        para_sander $entrada .$entrada.sander\n" if sander else "")
                + f"        {motor['orden']} -O -i {'.$entrada.sander' if sander else '$entrada'} -o ${{name}}_$paso.o "
                "-p $TOP -c $inicio -r ${name}_$paso.rst -x ${name}_$paso.x -ref $ref -inf $paso.inf "
                "> pmemd_$paso.log 2>&1\n"
                "        rc=$?\n"
                "        cat pmemd_$paso.log\n"
                "        if (( parte < MAX_PARTES )) && [[ -s ${name}_$paso.rst ]] "
                "&& ! grep -qs \"Final Performance Info\" ${name}_$paso.o \\\n"
                "                && grep -qs \"changed too much\" ${name}_$paso.o pmemd_$paso.log \\\n"
                "                && \"$PY\" " + JOBS_PATH + "/seguir_paso.py --input $paso.in --start $partida "
                "--restart ${name}_$paso.rst \\\n"
                "                   --part $((parte + 1)) --out ${paso}_part$((parte + 2)).in; then\n"
                "            parte=$((parte + 1))\n"
                "            for ext in o x rst; do\n"
                "                [[ -f ${name}_$paso.$ext ]] && mv -f ${name}_$paso.$ext ${name}_${paso}_part$parte.$ext\n"
                "            done\n"
                "            entrada=${paso}_part$((parte + 1)).in\n"
                "            inicio=${name}_${paso}_part$parte.rst\n"
                "            cp -f $entrada \"$WORK_DIR\"/  # makep status: the steps done before this part\n"
                "            continue\n"
                "        fi\n"
                "        break\n"
                "    done\n"
                "    # pmemd.cuda does not run with <= 2 cells of its grid in a direction (a box that shrinks in NPT)\n"
                "    grep -qs \"Small box detected\" ${name}_$paso.o pmemd_$paso.log && echo \"ERROR: the box is too "
                "small for pmemd.cuda with this cutoff (Small box detected: it shrinks in NPT). Build the system with a "
                "larger buffer (buffer in system.conf, makep system build --overwrite) and start the replica again "
                "(makep replicas --redo)\"\n"
                "    rm -f pmemd_$paso.log\n"
                "    paso_hecho $rc $paso\n"
                "}\n")
        f.write("\n# Run the job\n")
        if derivado:
            f.write("# Derived project (makep system derive): first the localized minimization around the new "
                    "ligand, from the\n# frame of the parent (everything else restrained to it). It leaves the "
                    "minimized structure the steps start\n# from, checked as makep min does (rings pierced by a "
                    "bond, chiral centres inverted: min_check.json)\n")
            f.write(f"START={derivado}\n")
            f.write("if [[ -s $WORK_DIR/$MIN2 ]] && grep -qs \"5.  TIMINGS\" \"$WORK_DIR\"/${name}_eq_min.o; then\n"
                    "    echo \"The localized minimization was done by an earlier run of sub_eq.sh: it is not run "
                    "again\"\n"
                    "    rsync -au \"$WORK_DIR\"/$MIN2 .\n"
                    "else\n"
                    "    MIN_EXE=$(command -v pmemd || command -v sander)\n"
                    "    $MIN_EXE -O -i eq_min.in -o ${name}_eq_min.o -p $TOP -c $START -ref $START -r $MIN2 "
                    "-inf eq_min.inf \\\n"
                    "        || { echo \"ERROR: the localized minimization failed (see ${name}_eq_min.o)\"; "
                    "rm -f $MIN2; rsync -au * \"$WORK_DIR\"/; exit 1; }\n"
                    "    [[ -s $MIN2 ]] || { echo \"ERROR: $MIN2 was not written\"; rsync -au * \"$WORK_DIR\"/; "
                    "exit 1; }\n"
                    f"    CHECK_MIN=0\n    \"$PY\" {JOBS_PATH}/comprobar_min.py --top $TOP --initial $START --final "
                    "$MIN2 --mdout ${name}_eq_min.o; CHECK_MIN=$?\n"
                    "    rsync -au * \"$WORK_DIR\"/\n"
                    f"    if (( CHECK_MIN == {CHECK_PROBLEMAS} )); then\n"
                    "        echo \"ERROR: the structure check of the localized minimization found problems "
                    "(min_check.json): look at the pose of the new ligand\"\n"
                    "        mv -f \"$WORK_DIR\"/$MIN2 \"$WORK_DIR\"/$MIN2.failed_check\n        exit 1\n    fi\n"
                    f"    [[ -d $WORK_DIR/../{PROD_DERIVADO} ]] && cp -p $MIN2 \"$WORK_DIR\"/../{PROD_DERIVADO}/  "
                    "# the reference of the analyses\n"
                    "fi\n")
        if len(pasos) > len(PASOS_SIN_RESTRICCIONES):
            if membrana and not derivado:
                f.write("# Lipid dihedral restraints (cis double bonds, chiral centres) at their values in the "
                        "minimized\n# structure, for each step (<step>.rest)\n")
                f.write(f'"$PY" {JOBS_PATH}/restricciones.py eq --top $TOP --coords $MIN2'
                        + (" --extra restraints_k10.list" if restraints else "")
                        + ' || { echo "ERROR: could not write the lipid dihedral restraints"; exit 1; }\n')
            f.write("# Positional restraints to the minimized structure (-ref), released step by step\n")
            f.write("previo=$MIN2\n")
            f.write(f"for paso in {' '.join(pasos[:-1])}; do\n")
            f.write("    correr_paso $paso $previo $MIN2\n")
            f.write("    previo=${name}_$paso.rst\ndone\n")
            # (el último paso de un derivado lleva restricciones a la minimizada, como los demás)
            f.write("correr_paso eq_press $previo $MIN2\n" if derivado else "correr_paso eq_press $previo $previo\n")
        else:
            f.write("correr_paso eq_heat $MIN2 $MIN2\n")
            f.write("correr_paso eq_press ${name}_eq_heat.rst ${name}_eq_heat.rst\n")
        f.write("\n# Check of the equilibration (eq_check.json): the restraint groups as written, eq_press at a plateau of\n"
                "# density and temperature, no ring pierced nor chiral centre inverted. With problems the production\n"
                "# (afterok) is not started\n")
        f.write(f"CHECK=0\n\"$PY\" {JOBS_PATH}/comprobar_eq.py --top $TOP --min $MIN2 --name $name --steps "
                f"{' '.join(pasos)}; CHECK=$?\n")
        f.write("\n")
        f.write("# Copy output files\nrsync -au * \"$WORK_DIR\"/\n")
        f.write("# No final restart = error: the chained production (afterok) cannot start without a structure\n")
        f.write("[[ -s ${name}_eq_press.rst ]] || { echo \"ERROR: ${name}_eq_press.rst was not written\"; exit 1; }\n")
        f.write("# Text restart (ntxo=1) with coordinates that do not fit (****): pmemd could not read it\n")
        f.write("if [[ \"$(head -c 3 ${name}_eq_press.rst)\" != CDF ]] && n=$(grep -n -m1 '[*][*][*][*]' ${name}_eq_press.rst); then\n")
        f.write("    echo \"ERROR: ${name}_eq_press.rst has overflowed coordinates (line ${n%%:*}), -1000 A or\"\n")
        f.write("    echo \"       less does not fit with ntxo=1.\"\n")
        f.write("    echo \"       Set ntxo=2 (NetCDF restart) in the .in files and redo the equilibration\"\n")
        f.write("    exit 1\n")
        f.write("fi\n")
        f.write(f"if (( CHECK == {CHECK_PROBLEMAS} )); then\n"
                "    echo \"ERROR: the equilibration check found problems (eq_check.json): the production is not "
                "started\"\n    exit 1\nelif (( CHECK != 0 )); then\n"
                "    echo \"WARNING: the equilibration check could not run (see above)\"\nfi\n")
    os.chmod(SUB_EQ, stat.S_IRWXU)


IG_ALEATORIA = -1
PROD_DERIVADO = "prod"  # (proyecto.PROD: la carpeta de la producción de la réplica, al lado de la de la eq)


def escribir_in_eq(restraints=False, ig_heat=IG_ALEATORIA, ig_press=IG_ALEATORIA, membrana=False, top=None,
                   temperatura=TEMPERATURA, coords=None, clasico=False, corte=None, barostato="berendsen"):
    """Los .in de la equilibración a la temperatura (K): con el top, los pasos con restricciones posicionales
    (escribir_in_pasos: con membrana los de CHARMM-GUI, restricciones.PASOS; en agua calentar con el soluto sujeto y
    soltarlo en dos pasos de NPT, restricciones.PASOS_AGUA) y eq_press (5 ns NPT libre; semiisotrópico con membrana,
    BAROSTATO_MEMBRANA). Sin top, los de antes: eq_heat.in (0 -> T en 1 ns NVT, sin restricciones) y eq_press.in. ig =
    semilla del termostato (-1: del reloj; makep replicas pone una distinta y apuntada en cada réplica). restraints: el
    .list de --restraints (DISANG) en todos los pasos y @CA a 10 kcal/mol/Å² en los que no llevan otras. Los pasos que
    se escriben, en orden. coords: la estructura de partida (la minimización o la del build), para sujetar las aguas
    que coordinan un metal (restricciones.atomos_restringidos). clasico: los dos de antes aunque haya top (el menú 5.2
    lo pregunta: quien lanza la eq por su cuenta puede querer el protocolo de siempre), con el barostato
    semiisotrópico en eq_press si hay membrana. corte: el cut (Å); por defecto, corte_de(membrana) con top y
    CORTE_MEMBRANA sin él (no se sabe si hay membrana)"""
    t = f"{float(temperatura):.1f}"
    membrana = bool(membrana and top)
    if corte is None:
        corte = corte_de(membrana) if top else CORTE_MEMBRANA
    if top and not clasico:
        escribir_in_pasos(top, restraints, ig_heat, temperatura, membrana, coords, corte, barostato=barostato)
    else:
        with open("eq_heat.in", "w") as f:
            f.write("#\n")
            f.write(f"# Heating 0 -> {float(temperatura):g} K (1 ns, NVT)\n")
            f.write("#\n")
            f.write("&cntrl\n")
            f.write("      imin=0, ntx=1, irest=0,\n")
            f.write("      ntxo=2, ntpr=500, ntwr=500, ntwx=500, ntwe=500,\n")
            f.write(f"      cut={corte:.1f}, ioutfm=1,\n")
            f.write("      nstlim=500000, dt=0.002,\n")
            f.write("      ntf=2, ntc=2, tol=0.00001,\n")
            f.write("      ntb=1, ntp=0,\n")
            f.write("      ntt=3, gamma_ln=1.0,\n")
            f.write("      nscm=100, nmropt=1,\n")
            f.write(f"      temp0={t}, tempi=0.0, ig={ig_heat},\n")
            if restraints:
                f.write("      ntr=1, restraintmask=\"@CA\", restraint_wt=10.0,\n")
            f.write("/\n")
            f.write(f"&wt type='TEMP0', istep1=0, istep2=500000, value1=0.0, value2={t} /\n")
            if restraints:
                f.write("&wt type='DUMPFREQ', istep1=500 /\n")
                f.write("&wt type='END' /\n")
                f.write("LISTOUT=restraints_k10_heat.md\n")
                f.write("DISANG=restraints_k10.list\n")
                f.write("DUMPAVE=restraints_k10_heat.ave.md\n")
            else:
                f.write("&wt type='END' /\n")

    with open("eq_press.in", "w") as f:
        f.write("#\n")
        f.write(f"# NPT equilibration at {float(temperatura):g} K (5 ns, NPT"
                + (", semi-isotropic: membrane" if membrana else "") + ")\n")
        f.write("#\n")
        f.write("&cntrl\n")
        f.write("      imin=0, ntx=5, irest=1,\n")
        f.write("      ntxo=2, ntpr=500, ntwr=1000, ntwx=500, ntwe=500,\n")
        f.write(f"      cut={corte:.1f}, ioutfm=1,\n")
        f.write("      nstlim=2500000, dt=0.002,\n")
        f.write("      ntf=2, ntc=2, tol=0.00001,\n")
        f.write(f"      {barostato_de(membrana, barostato)}\n")
        f.write("      ntt=3, gamma_ln=1.0,\n")
        if restraints:
            f.write("      nscm=100, nmropt=1,\n")
        else:
            f.write("      nscm=100,\n")
        f.write(f"      temp0={t}, ig={ig_press},\n")
        if restraints:
            f.write("      ntr=1, restraintmask=\"@CA\", restraint_wt=10.0,\n")
        f.write("/\n")
        if restraints:
            f.write("&wt type='DUMPFREQ', istep1=500 /\n")
            f.write("&wt type='END' /\n")
            f.write("LISTOUT=restraints_k10_press.md\n")
            f.write("DISANG=restraints_k10.list\n")
            f.write("DUMPAVE=restraints_k10_press.ave.md\n")
    return pasos_eq(membrana) if top and not clasico else PASOS_SIN_RESTRICCIONES


# Los de antes (sin top) y los .in propios de la carpeta del sistema (makep replicas)
PASOS_SIN_RESTRICCIONES = list(PROTOCOLOS["classic"]["pasos"])


def pasos_eq(membrana=False):
    """Los pasos de la equilibración con restricciones, en orden (los .in y las salidas <nombre>_<paso>.o/.rst/.x):
    con membrana los de CHARMM-GUI, en agua los de PASOS_AGUA, y eq_press (restricciones.PROTOCOLOS)"""
    return list(PROTOCOLOS["membrane" if membrana else "water"]["pasos"])


def quitar_pasos_intermedios(carpeta="."):
    """Quita los .in de los pasos entre eq_heat y eq_press (eq_step2... de pasos_eq) que haya en la carpeta: al
    escribir ahí el protocolo clásico (menú 5.2), unos de antes harían que pasos_carpeta (makep status) los esperase.
    Los que quita, en orden"""
    intermedios = [p for m in (False, True) for p in pasos_eq(m) if p not in PASOS_SIN_RESTRICCIONES]
    quitados = []
    for paso in dict.fromkeys(intermedios):
        ruta = os.path.join(carpeta, f"{paso}.in")
        if os.path.exists(ruta):
            os.remove(ruta)
            quitados.append(f"{paso}.in")
    return quitados


# La línea de sub_eq.sh con el protocolo de su equilibración (su id en restricciones.PROTOCOLOS) y sus pasos en orden
RE_PROTOCOLO = re.compile(r"^# makep equilibration protocol: (\w+) \(([\w ]+)\)$", re.M)


def linea_protocolo(protocolo, pasos):
    return f"# makep equilibration protocol: {protocolo} ({' '.join(pasos)})\n"


def protocolo_de(pasos, membrana=False, derivado=None):
    """El id (restricciones.PROTOCOLOS) del protocolo de esos pasos: derived (una réplica de un proyecto derivado),
    classic (los dos de antes, sin restricciones), membrane o water. own (los .in propios) lo dice quien lo sabe"""
    if derivado:
        return "derived"
    if list(pasos) == PASOS_SIN_RESTRICCIONES:
        return "classic"
    return "membrane" if membrana else "water"


def leer_protocolo(carpeta="."):
    """(id, [pasos]) de la línea del protocolo del sub_eq.sh de esa carpeta, o None (sin sub_eq.sh, o uno de antes
    del 03/12/2026)"""
    try:
        with open(os.path.join(carpeta, SUB_EQ)) as f:
            m = RE_PROTOCOLO.search(f.read())
    except OSError:
        return None
    return (m.group(1), m.group(2).split()) if m else None


def pasos_carpeta(carpeta="."):
    """Los pasos de la equilibración de una carpeta: los de la línea del protocolo de su sub_eq.sh (leer_protocolo)
    o, en una carpeta de antes, por sus .in: los de membrana, los de un sistema en agua con restricciones o los de
    antes (eq_heat y eq_press: equilibraciones hechas antes y .in propios). Por los .in, un eq_step2.in que quedara de
    otro protocolo hacía esperar sus pasos (quitar_pasos_intermedios)"""
    leido = leer_protocolo(carpeta)
    if leido:
        return leido[1]
    for membrana in (True, False):
        pasos = pasos_eq(membrana)
        if all(os.path.exists(os.path.join(carpeta, f"{p}.in")) for p in pasos):
            return pasos
    return PASOS_SIN_RESTRICCIONES


def coordenadas_partida(top, coords):
    """Las coordenadas de coords (un restart o el rst7 del build) si tiene los átomos del top, o None"""
    import restricciones as R
    if not coords or not os.path.isfile(coords):
        return None
    try:
        xyz = R.leer_coordenadas(coords)
    except (OSError, ValueError, IndexError, KeyError):
        return None
    return xyz if len(xyz) == len(R.Top(top).nombres) else None


def partida_eq(top, *candidatas):
    """La primera de candidatas (la minimización de la que parte la eq, que puede no existir aún: makep replicas con
    la min en cola) que existe y tiene los átomos del top o, si no, la estructura de partida del build del proyecto
    (estructura_build): de ella salen las aguas de los metales que se sujetan. None si no hay ninguna"""
    natom = top_num_atoms(top)
    for c in candidatas:
        if c and os.path.isfile(c) and restart_num_atoms(c) == natom:
            return c
    return estructura_build(".", natom)


def escribir_in_pasos(top, restraints, ig_heat, temperatura, membrana, coords=None, corte=None, derivado=None,
                      ig_press=None, barostato="berendsen"):
    """Los pasos de la equilibración que sueltan poco a poco las restricciones posicionales (la cadena principal, el
    resto de la proteína y los ligandos y, con membrana, las cabezas de los lípidos: entrada de grupos de Amber tras
    &end, como en los .mdin de CHARMM-GUI para pmemd). Con membrana, los de CHARMM-GUI Membrane Builder
    (restricciones.PASOS: NVT con dt 1 fs, NPT, dt 2 fs) con las restricciones de diedros de los lípidos (DISANG
    <paso>.rest, que escribe el job con restricciones.py, con el .list de --restraints detrás). En agua
    (restricciones.PASOS_AGUA), el .list de --restraints como DISANG si lo hay. El primero sube de 0 K a la
    temperatura (CALENTAR_PS / CALENTAR_AGUA_PS). ig: el del primero, ig + k el k-ésimo. Con coords (la estructura de
    partida), también las aguas que coordinan un metal (restricciones.atomos_restringidos). corte: el cut (Å), por
    defecto el de corte_de(membrana). derivado: los pasos de la relajación de una réplica de un proyecto derivado
    (derivacion.pasos_relajacion: los nombres de siempre, eq_press el último), en vez de los de arriba. Todos en NPT
    con el barostato del sistema, velocidades nuevas a la temperatura en el primero (sin rampa: el entorno viene de
    una dinámica a esa temperatura), sin diedros de los lípidos, e ig_press en eq_press"""
    import restricciones as R
    corte = corte_de(membrana) if corte is None else corte
    pasos = derivado or (R.PASOS if membrana else R.PASOS_AGUA)
    calentar_ps = R.CALENTAR_PS if membrana else R.CALENTAR_AGUA_PS
    grupos = R.atomos_restringidos(R.Top(top), coordenadas_partida(top, coords))
    huella = linea_huella_in(top)  # los grupos son números de átomo de este top: sub_eq.sh lo comprueba
    t = f"{float(temperatura):.1f}"
    for k, paso in enumerate(pasos):
        nstlim = int(round(paso["ps"] / paso["dt"]))
        primero = k == 0
        bloque = R.texto_grupos(grupos, paso)
        pesos = ", ".join(f"{texto} {paso[clave]:g}" for clave, texto in
                          (("bb", "backbone"), ("sc", R.nombre_sc(grupos)), ("lip", "lipid heads"))
                          if paso[clave] and (clave != "lip" or grupos["lip"]))
        with open(f"{paso['nombre']}.in", "w") as f:
            f.write("#\n")
            if derivado:
                f.write(f"# Relaxation {k + 1}/{len(pasos)} of a derived system (makep system derive) with "
                        "positional restraints\n")
            elif membrana:
                f.write(f"# Membrane equilibration {k + 1}/{len(pasos)} (as step6.{k + 1} of CHARMM-GUI)\n")
            else:
                f.write(f"# Equilibration {k + 1}/{len(pasos) + 1} with the solute restrained (then eq_press, "
                        "free)\n")
            f.write(f"# {('NPT semi-isotropic' if membrana else 'NPT') if paso['npt'] else 'NVT'}, {paso['ps']} ps, "
                    f"dt {paso['dt'] * 1000:g} fs"
                    + (f", new velocities at {float(temperatura):g} K" if primero and derivado else
                       f", 0 -> {float(temperatura):g} K in {calentar_ps} ps" if primero else
                       f", {float(temperatura):g} K") + "\n")
            f.write(f"# Positional restraints (kcal/mol/A2, to the minimized structure): {pesos or 'none'}\n")
            if membrana and not derivado:
                f.write(f"# Lipid dihedrals (cis C=C, chiral centres): {paso['fc']:g} kcal/mol/rad2\n")
            f.write(huella)
            f.write("#\n")
            f.write("&cntrl\n")
            f.write("      imin=0, ntx=1, irest=0,\n" if primero else "      imin=0, ntx=5, irest=1,\n")
            # ntwr 1000 (seguir_paso.NTWR): un paso NPT que pmemd.cuda para por la caja antes de su primer restart
            # (con 5000, 10 ps del primer NPT en agua) no tenía desde dónde seguir y la equilibración moría
            f.write("      ntxo=2, ntpr=1000, ntwr=1000, ntwx=5000, ntwe=1000,\n")
            f.write(f"      cut={corte:.1f}, ioutfm=1,\n")
            f.write(f"      nstlim={nstlim}, dt={paso['dt']},\n")
            f.write("      ntf=2, ntc=2, tol=0.00001,\n")
            f.write(f"      {barostato_de(membrana, barostato)}\n" if paso["npt"] else "      ntb=1, ntp=0,\n")
            f.write("      ntt=3, gamma_ln=1.0,\n")
            f.write(f"      nscm=100, nmropt=1, ntr={1 if bloque else 0},\n")
            ig = ig_heat + k if ig_heat > 0 else ig_heat
            if derivado and paso["nombre"] == "eq_press" and ig_press is not None:
                ig = ig_press
            tempi = f"tempi={t}, " if primero and derivado else "tempi=0.0, " if primero else ""
            f.write(f"      temp0={t}, {tempi}ig={ig},\n")
            f.write("/\n")
            if primero and not derivado:
                calentar = int(round(calentar_ps / paso["dt"]))
                f.write(f"&wt type='TEMP0', istep1=0, istep2={calentar}, value1=0.0, value2={t} /\n")
                f.write(f"&wt type='TEMP0', istep1={calentar + 1}, istep2={nstlim}, value1={t}, value2={t} /\n")
            if restraints and not membrana:
                f.write("&wt type='DUMPFREQ', istep1=500 /\n")
            f.write("&wt type='END' /\n")
            if membrana and not derivado:
                f.write(f"DISANG={paso['nombre']}.rest\n")
                f.write("LISTOUT=POUT\n")
            elif restraints:
                f.write(f"LISTOUT=restraints_k10_{paso['nombre']}.md\n")
                f.write("DISANG=restraints_k10.list\n")
                f.write(f"DUMPAVE=restraints_k10_{paso['nombre']}.ave.md\n")
            else:
                f.write("LISTOUT=POUT\n")
            if bloque:  # pmemd lee los grupos tras &end (sander no: el pmemd.cuda falso de tests lo quita)
                f.write("&end\n")
                f.write(bloque)
    return [p["nombre"] for p in pasos]
