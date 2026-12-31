# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later
"""
La cola local: los jobs de makep en este ordenador, sin planificador (scheduler = local en [site] del perfil de sitio).
Hace lo que makep pide a SLURM (planificador.py): guarda cada job que se envía (su guion, de qué depende, las CPUs y
las GPUs que pide); un corredor en segundo plano lanza cada uno cuando le toca (sus dependencias acabaron y cabe en
las CPUs y las GPUs que el perfil da a makep) y apunta cómo acabó; y dice lo que hay en cola, cómo acabaron y cancela.

Como sbatch: el guion se copia al enviar (cambiarlo después no cambia el job) y corre con bash en la carpeta desde la
que se envió, con sus --output y --error (%j, %x, %u) y las variables que pone SLURM (SLURM_JOB_ID, SLURM_SUBMIT_DIR,
SLURM_CPUS_PER_TASK, SLURM_JOB_PARTITION...), y CUDA_VISIBLE_DEVICES con sus GPUs (vacía en uno sin GPU: no usa una
que no pidió). afterok y afterany como en SLURM, y uno que falla o se cancela cancela los que esperan a él con afterok
(makep envía siempre con --kill-on-invalid-dep=yes). El entorno del job es el de quien lo envió (en un ordenador, el
de la terminal desde la que se trabaja). Sin --time ni --mem: un job corre hasta que acaba o se cancela. El orden: el
primero que puede correr y cabe; uno que no cabe guarda para él lo que le falta, y los de detrás solo usan lo que
sobra (si no, uno de 8 CPUs no correría nunca con jobs de 1 CPU llegando).

La carpeta de la cola: ~/.makep/local/<este ordenador> (una por cuenta y ordenador). jobs/<id>.json (el job y su
estado, que se cambia solo con el cerrojo cola.lock), jobs/<id>.sh (la copia del guion), jobs/<id>.rc (el código de
salida, que escribe el propio job: se sabe aunque el corredor se haya parado), recursos.json (las CPUs y las GPUs que
da el perfil, del último envío) y corredor.log. El corredor (cola_local.py --run <carpeta>) se arranca al enviar si
no hay otro (el cerrojo corredor.lock, que tiene mientras vive) y se va cuando la cola se vacía. Los acabados se
olvidan a los DIAS_GUARDADOS días.

De quién es un pid: con él se guarda la identidad del proceso (su hora de arranque y el arranque del ordenador), y sin
que coincida no cuenta como el job ni se le manda ninguna señal. Lo que cuenta es su grupo de procesos, y los de cada
vuelta se apuntan ("miembros"): uno que sobrevive a su bash se conoce aunque haya limpiado su entorno. Uno cancelado
tiene sus CPUs y sus GPUs hasta que se va su grupo ("parando" en su fichero), con SIGKILL a los ESPERA_KILL segundos, y
uno que acaba y deja procesos también ("restos"), sin señales: su estado y su código son los de siempre. Los que dejó
acabados un makep anterior, sin esas claves, se miran una vez (_al_dia). Un job se escribe RUNNING antes de arrancarlo,
y su guion no empieza hasta que está escrito su pid: si el disco falla o el corredor muere en medio, no corre dos veces
ni corre sin que se sepa. Y CANCELLED se escribe antes de su SIGTERM: si no se puede, el job sigue como estaba.

Python 3.7 y solo la biblioteca estándar: lo carga el portal y corre suelto (el corredor).
"""
import fcntl
import json
import os
import re
import shlex
import shutil
import signal
import socket
import subprocess
import sys
import time

ESPERA = 2.0  # s entre dos vueltas del corredor
ESPERA_KILL = 30  # s entre el SIGTERM de un cancelado y el SIGKILL
INTENTOS = 5  # vueltas seguidas con un error de disco antes de que el corredor acabe
PAUSA_ERROR = 10.0  # s entre dos de esos intentos
ESPERA_ARRANQUE = 5.0  # s, como mucho, hasta que un corredor recién arrancado tiene su cerrojo
PROC = "/proc"  # sin él (macOS), los procesos se miran con ps
PERDIDO = "the computer restarted, or its process is gone"
DIAS_GUARDADOS = 30
VIVOS = ("PENDING", "RUNNING")
ACABADOS = ("COMPLETED", "FAILED", "CANCELLED")


def nodo():
    """El nombre corto de este ordenador (el %N de squeue de un job que corre)"""
    return socket.gethostname().split(".")[0]


def carpeta_defecto():
    """~/.makep/local/<este ordenador>: con el HOME compartido entre ordenadores, cada uno con su cola"""
    return os.path.join(os.path.expanduser("~"), ".makep", "local", nodo())


class _Cerrojo:
    """El cerrojo de la carpeta de la cola (flock): quien cambia un job lo tiene"""

    def __init__(self, carpeta):
        self.ruta = os.path.join(carpeta, "cola.lock")

    def __enter__(self):
        os.makedirs(os.path.join(os.path.dirname(self.ruta), "jobs"), exist_ok=True)
        self.f = open(self.ruta, "a")
        fcntl.flock(self.f, fcntl.LOCK_EX)
        return self

    def __exit__(self, *_):
        fcntl.flock(self.f, fcntl.LOCK_UN)
        self.f.close()


def _ruta(carpeta, jid, ext=".json"):
    return os.path.join(carpeta, "jobs", f"{jid}{ext}")


def _escribir(ruta, texto, modo=0o600):
    """Escribe de una vez (un fichero a medias no se lee nunca: os.replace)"""
    tmp = ruta + ".tmp"
    fd = os.open(tmp, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, modo)
    with os.fdopen(fd, "w") as f:
        f.write(texto)
    os.replace(tmp, ruta)


def leer(carpeta=None):
    """{id: job} de la cola (lo que se lee sin el cerrojo: cada job se escribe de una vez)"""
    d = os.path.join(carpeta or carpeta_defecto(), "jobs")
    jobs = {}
    try:
        nombres = os.listdir(d)
    except OSError:
        return {}
    for n in nombres:
        if not (n.endswith(".json") and n[:-5].isdigit()):
            continue
        try:
            with open(os.path.join(d, n)) as f:
                j = json.load(f)
        except (OSError, ValueError):
            continue
        jobs[j["id"]] = j
    return jobs


def _guardar(carpeta, job):
    _escribir(_ruta(carpeta, job["id"]), json.dumps(job))


def leer_recursos(carpeta=None):
    """{"cpus": N, "gpus": [los números de las GPUs], "particion": ...} del último envío, o None"""
    try:
        with open(os.path.join(carpeta or carpeta_defecto(), "recursos.json")) as f:
            return json.load(f)
    except (OSError, ValueError):
        return None


# ---- Lo que pide un guion: sus #SBATCH

def opciones_sbatch(texto):
    """Las opciones de las líneas #SBATCH del principio del guion (sbatch deja de leerlas en la primera orden)"""
    ops = []
    for linea in texto.splitlines():
        s = linea.strip()
        if s.startswith("#SBATCH"):
            try:
                ops += shlex.split(s[len("#SBATCH"):], comments=True)
            except ValueError:
                ops += s[len("#SBATCH"):].split()
        elif s and not s.startswith("#"):
            break
    return ops


def valor_opcion(ops, *nombres):
    """El último valor de una opción: --nombre=valor, --nombre valor o -x valor (None si no está)"""
    v = None
    for i, o in enumerate(ops):
        for n in nombres:
            if n.startswith("--") and o.startswith(n + "="):
                v = o[len(n) + 1:]
            elif o == n and i + 1 < len(ops):
                v = ops[i + 1]
    return v


def _entero(texto, defecto=1):
    m = re.match(r"\s*(\d+)", texto or "")
    return int(m.group(1)) if m else defecto


def gpus_pedidas(ops):
    """Las GPUs que pide el job: --gres=gpu[:tipo]:N, --gpus[-per-node|-per-task]=[tipo:]N o -G N"""
    n = 0
    gres = valor_opcion(ops, "--gres")
    for parte in (gres or "").split(","):
        p = parte.split(":")
        if p[0] == "gpu":
            n = max(n, int(p[-1]) if len(p) > 1 and p[-1].isdigit() else 1)
    for clave in ("--gpus", "--gpus-per-node", "--gpus-per-task", "-G"):
        v = valor_opcion(ops, clave)
        if v:
            ultimo = v.split(":")[-1]
            n = max(n, int(ultimo) if ultimo.isdigit() else 1)
    return n


def leer_dependencia(texto):
    """'afterok:12:13,afterany:14' -> {"afterok": [12, 13], "afterany": [14]} (los tipos que no son estos dos, como
    los de SLURM que makep no usa, son un error)"""
    deps = {}
    for parte in re.split(r"[,?]", texto or ""):
        if not parte.strip():
            continue
        tipo, _, ids = parte.strip().partition(":")
        if tipo not in ("afterok", "afterany") or not ids:
            raise ValueError(f"the local queue does not know the dependency {parte.strip()}")
        deps.setdefault(tipo, []).extend(int(i.split("+")[0]) for i in ids.split(":") if i)
    return deps


def texto_dependencia(deps):
    return ",".join(f"{t}:{':'.join(str(i) for i in ids)}" for t, ids in deps.items() if ids) or "(null)"


def _nombre_salida(patron, jid, nombre, carpeta):
    """El --output de un job (%j su id, %x su nombre, %u el usuario), desde su carpeta"""
    trozos = re.split(r"(%%|%[a-zA-Z])", patron)
    valores = {"%j": str(jid), "%J": str(jid), "%x": nombre, "%u": os.environ.get("USER", ""), "%%": "%"}
    ruta = "".join(valores.get(t, t) for t in trozos)
    return ruta if os.path.isabs(ruta) else os.path.join(carpeta, ruta)


# ---- Enviar

def enviar(guion, despues=None, recursos=None, carpeta=None, arrancar=True, entorno=None):
    """Un guion a la cola, como sbatch --parsable (despues: el id o los ids que espera con afterok). recursos: las
    CPUs y las GPUs que da el perfil ({"cpus", "gpus", "particion"}). -> (id, None) o (None, el error). Arranca el
    corredor si no hay uno (arrancar: las pruebas lo corren ellas)"""
    carpeta = carpeta or carpeta_defecto()
    try:
        with open(guion) as f:
            texto = f.read()
    except OSError as e:
        return None, f"cannot read {guion}: {e.strerror}"
    ops = opciones_sbatch(texto)
    tareas = _entero(valor_opcion(ops, "--ntasks", "-n"))
    por_tarea = _entero(valor_opcion(ops, "--cpus-per-task", "-c"))
    cpus, gpus = tareas * por_tarea, gpus_pedidas(ops)
    recursos = recursos or leer_recursos(carpeta) or {"cpus": os.cpu_count() or 1, "gpus": [], "particion": "local"}
    if cpus > recursos["cpus"]:
        return None, (f"the job asks for {cpus} CPUs and the site profile gives makep {recursos['cpus']} on this "
                      "computer (cpus_per_node of its queue)")
    if gpus > len(recursos["gpus"]):
        return None, (f"the job asks for {gpus} GPU{'s' if gpus > 1 else ''} and the site profile gives makep "
                      f"{len(recursos['gpus']) or 'none'} on this computer (gpus of its queue)")
    try:
        deps = leer_dependencia(valor_opcion(ops, "--dependency", "-d"))
        if despues:
            ids = despues if isinstance(despues, (list, tuple)) else [despues]
            deps.setdefault("afterok", []).extend(int(i) for i in ids)
    except ValueError as e:
        return None, f"Job dependency problem: {e}"
    nombre = valor_opcion(ops, "--job-name", "-J") or os.path.basename(guion)
    dir_envio = os.path.realpath(os.getcwd())
    with _Cerrojo(carpeta):
        jobs = leer(carpeta)
        faltan = [i for ids in deps.values() for i in ids if i not in jobs]
        if faltan:
            return None, f"Job dependency problem: {', '.join(map(str, faltan))} is not in the local queue"
        ruta_n = os.path.join(carpeta, "ultimo")
        try:
            with open(ruta_n) as f:
                ultimo = int(f.read().strip() or 0)
        except (OSError, ValueError):
            ultimo = 0
        jid = max([ultimo] + list(jobs)) + 1
        _escribir(ruta_n, f"{jid}\n", 0o644)
        copia = _ruta(carpeta, jid, ".sh")
        shutil.copyfile(guion, copia)
        salida = valor_opcion(ops, "--output", "-o") or "slurm-%j.out"
        job = {
            "id": jid, "nombre": nombre, "carpeta": dir_envio, "guion": copia, "deps": deps,
            "cpus": cpus, "tareas": tareas, "por_tarea": por_tarea, "gpus": gpus,
            "particion": valor_opcion(ops, "--partition", "-p") or recursos.get("particion", "local"),
            "out": _nombre_salida(salida, jid, nombre, dir_envio),
            "err": _nombre_salida(valor_opcion(ops, "--error", "-e") or salida, jid, nombre, dir_envio),
            "entorno": dict(os.environ if entorno is None else entorno), "usuario": os.environ.get("USER", ""),
            "estado": "PENDING", "envio": time.time(), "inicio": None, "fin": None, "pid": None,
            "gpu_ids": [], "rc": None, "motivo": "",
        }
        _guardar(carpeta, job)
        _escribir(os.path.join(carpeta, "recursos.json"), json.dumps(recursos), 0o644)
        if arrancar:
            arrancar_corredor(carpeta)
    return str(jid), None


def asegurar_corredor(carpeta=None):
    """Arranca el corredor si la cola tiene jobs que esperan o corren y ninguno los lleva (el ordenador se apagó con
    ellos en cola, o el corredor se cayó): lo hace makep cada vez que mira la cola. Los que corrían y ya no están,
    sin su código de salida, se dan por fallados en su primera vuelta. Si el anterior dejó algo en corredor.log, su
    última línea (por stderr: la salida es de quien pregunta)"""
    carpeta = carpeta or carpeta_defecto()
    if not os.path.isdir(os.path.join(carpeta, "jobs")):
        return
    with _Cerrojo(carpeta):
        if any(_pendiente(j) for j in _al_dia(carpeta, guardar=True).values()) and not corredor_vivo(carpeta):
            linea = ultima_linea(carpeta)
            if linea:
                print(f"Warning: the local queue was not running and starts again. Last line of its log: {linea}",
                      file=sys.stderr)
            arrancar_corredor(carpeta)


def _al_dia(carpeta, guardar=False):
    """Los jobs de la cola (leer), con los que dejó acabados un makep anterior ya mirados: tienen pid y no tienen
    "parando" ni "restos". Si queda algo de su grupo y es suyo, un cancelado está parando desde su fin (el SIGKILL
    cuenta desde ahí) y los otros dejan restos. Si no, las dos claves vacías. Con guardar (y el cerrojo), en su fichero:
    se miran una vez"""
    jobs = leer(carpeta)
    for j in jobs.values():
        if j["estado"] in VIVOS or not j.get("pid") or "parando" in j or "restos" in j:
            continue
        siguen = _existe(-j["pid"]) and _es_suyo(carpeta, j)  # -pid: su grupo (casi nunca está, y no se busca más)
        cancelado = j["estado"] == "CANCELLED"
        j.update(parando=j["fin"] if siguen and cancelado else None, restos=siguen and not cancelado)
        if guardar:
            try:
                _guardar(carpeta, j)
            except OSError:  # el disco: se mira otra vez la próxima
                pass
    return jobs


def _deja_procesos(j):
    """True si el job ya no corre (se canceló, o acabó) y la última vez que se miró quedaban procesos suyos: tiene sus
    CPUs y sus GPUs hasta que se van. Los jobs, de _al_dia"""
    return bool(j.get("parando") or j.get("restos"))


def _pendiente(j):
    """True si el corredor tiene algo que hacer con ese job: espera, corre, o ya no corre y sus procesos siguen"""
    return j["estado"] in VIVOS or _deja_procesos(j)


def ultima_linea(carpeta):
    """La última línea escrita de corredor.log ("" si no hay)"""
    try:
        with open(os.path.join(carpeta, "corredor.log"), "rb") as f:
            f.seek(max(0, os.fstat(f.fileno()).st_size - 4096))
            lineas = f.read().decode("utf-8", "replace").splitlines()
    except OSError:
        return ""
    return next((x.strip() for x in reversed(lineas) if x.strip()), "")


def corredor_vivo(carpeta):
    """True si un corredor tiene corredor.lock"""
    ruta = os.path.join(carpeta, "corredor.lock")
    with open(ruta, "a") as f:
        try:
            fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError:
            return True
        fcntl.flock(f, fcntl.LOCK_UN)
    return False


def arrancar_corredor(carpeta):
    """El corredor en segundo plano si no hay otro (con el cerrojo de la cola: uno que se va lo suelta con él, así
    que no se va con un job recién enviado sin lanzar). Sobrevive a la terminal (su propia sesión). Espera a que tenga
    su cerrojo: quien pregunta justo después no lo da por muerto"""
    if corredor_vivo(carpeta):
        return
    with open(os.path.join(carpeta, "corredor.log"), "a") as log:
        p = subprocess.Popen([sys.executable, os.path.abspath(__file__), "--run", carpeta], cwd=carpeta,
                             stdin=subprocess.DEVNULL, stdout=log, stderr=log, close_fds=True,
                             start_new_session=True)
    fin = time.time() + ESPERA_ARRANQUE
    while p.poll() is None and not corredor_vivo(carpeta) and time.time() < fin:
        time.sleep(0.02)


# ---- De quién es un proceso

def _stat(pid):
    """Los campos de /proc/<pid>/stat desde el tercero (el estado), o None si no está (o no se puede leer: es de otro
    usuario). Se lee tras el último paréntesis: el segundo es el nombre del programa, que puede llevar espacios y
    paréntesis"""
    try:
        with open(os.path.join(PROC, str(pid), "stat"), "rb") as f:
            return f.read().decode("utf-8", "replace").rpartition(")")[2].split() or None
    except (FileNotFoundError, ProcessLookupError, PermissionError):
        return None


def _con_proc():
    return os.path.exists(os.path.join(PROC, "self", "stat"))


def _ps(*args):
    """La salida de ps, sin depender del idioma ni de la zona horaria (un portátil que viaja)"""
    return subprocess.run(["ps"] + list(args), stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                          universal_newlines=True, env=dict(os.environ, LC_ALL="C", TZ="UTC")).stdout


def _boot():
    """El arranque del ordenador (su boot_id), o None en macOS"""
    if not _con_proc():
        return None
    with open(os.path.join(PROC, "sys", "kernel", "random", "boot_id")) as f:
        return f.read().strip()


def _identidad(pid):
    """Lo que distingue a un proceso de otro que tenga después su pid: {"inicio": su hora de arranque, "boot": el
    arranque del ordenador}, o None si no está. En Linux, el campo 22 de /proc/<pid>/stat y el boot_id. En macOS, el
    lstart de ps (con su fecha: sin boot_id)"""
    if _con_proc():
        inicio = (_stat(pid) or [None] * 20)[19]
    else:
        inicio = _ps("-o", "lstart=", "-p", str(pid)).strip()
    return {"inicio": inicio, "boot": _boot()} if inicio else None


def _misma_identidad(guardada, actual):
    """True si las dos son del mismo proceso"""
    return all(guardada.get(k) == actual.get(k) for k in ("inicio", "boot"))


def _miembros(grupo):
    """{pid: su hora de arranque} de los del grupo de procesos que siguen (un zombi ya no usa nada)"""
    if _con_proc():
        filas = [(p, _stat(p)) for p in os.listdir(PROC) if p.isdigit()]
        filas = [(p, c[2], c[0], c[19]) for p, c in filas if c]
    else:
        filas = [x.split(None, 3) for x in _ps("-A", "-o", "pid=", "-o", "pgid=", "-o", "stat=", "-o",
                                               "lstart=").splitlines()]
        filas = [x for x in filas if len(x) == 4]
    return {int(p): inicio.strip() for p, g, estado, inicio in filas if g == str(grupo) and estado[0] not in "ZX"}


def _lanzado_por_makep(carpeta, jid, pid):
    """True si ese proceso es de ese job de esta cola: por su entorno (SLURM_JOB_ID y MAKEP_LOCAL_QUEUE, de _empezar),
    que heredan sus hijos. En macOS ps no enseña el de los programas del sistema, y vale la línea de órdenes de su
    bash"""
    if _con_proc():
        try:
            with open(os.path.join(PROC, str(pid), "environ"), "rb") as f:
                entorno = dict(x.split("=", 1) for x in os.fsdecode(f.read()).split("\0") if "=" in x)
        except (FileNotFoundError, ProcessLookupError, PermissionError):
            return False
        return (entorno.get("SLURM_JOB_ID") == str(jid)
                and os.path.realpath(entorno.get("MAKEP_LOCAL_QUEUE") or os.sep) == os.path.realpath(carpeta))
    texto, guion = f" {_ps('-E', '-ww', '-o', 'command=', '-p', str(pid)).strip()} ", _ruta(carpeta, jid, ".sh")
    return ((f" SLURM_JOB_ID={jid} " in texto and f" MAKEP_LOCAL_QUEUE={carpeta} " in texto)
            or texto.startswith(f" bash {guion} ") or f" makep_job {guion} " in texto)


def _suyos(carpeta, j):
    """Lo que queda del grupo de procesos del job, si es suyo ({pid: su hora de arranque}, como _miembros): lo que
    cuenta es el grupo, no solo su líder (un hijo que sobrevive a su bash sigue usando la GPU). Con el líder (también
    de zombi), por la identidad guardada. Sin líder, o con el job de un makep anterior (sin identidad), con que uno
    sea de los apuntados (_anotar) o tenga el entorno del job. El pid del líder no se repite mientras quede alguien en
    su grupo: si uno es suyo lo son todos, y si ahora es de otro proceso, del job no queda nada"""
    pid, guardada = j.get("pid"), j.get("identidad")
    if not pid:
        return {}
    actual, quedan = _identidad(pid), _miembros(pid)
    if guardada and actual:
        suyo = _misma_identidad(guardada, actual)
    else:
        boot, apuntados = _boot(), j.get("miembros") or []
        suyo = (any(_misma_identidad(m, {"inicio": quedan.get(m["pid"]), "boot": boot}) for m in apuntados)
                or any(_lanzado_por_makep(carpeta, j["id"], p) for p in quedan))
    return quedan if suyo else {}


def _es_suyo(carpeta, j):
    """True si queda algo del grupo de procesos del job y es suyo"""
    return bool(_suyos(carpeta, j))


def _anotar(carpeta, j):
    """Apunta en el job la identidad de los de su grupo ("miembros"), si hay alguno nuevo: cuando se vaya el líder se
    conoce a los que quedan, aunque hayan limpiado su entorno. -> los que quedan (_suyos)"""
    suyos = _suyos(carpeta, j)
    boot = _boot()
    ahora = [{"pid": p, "inicio": inicio, "boot": boot} for p, inicio in sorted(suyos.items())]
    if any(m not in (j.get("miembros") or []) for m in ahora):
        j["miembros"] = ahora
        try:
            _guardar(carpeta, j)
        except OSError:  # el disco: el job sigue igual, y se apuntan en la vuelta que se pueda
            pass
    return suyos


def _senal(carpeta, j, cual):
    """La señal al grupo de procesos del job, solo si es suyo. -> si lo es"""
    if not _es_suyo(carpeta, j):
        return False
    try:
        os.killpg(j["pid"], cual)
    except (ProcessLookupError, PermissionError):  # se acaba de ir
        pass
    return True


# ---- El estado de cada job

def _dependencias(job, jobs):
    """'ok' si puede correr, 'espera' si alguna de las que espera no acabó, 'nunca' si una de afterok falló o se
    canceló. Una que la cola ya olvidó (DIAS_GUARDADOS) cuenta como acabada bien"""
    espera = False
    for tipo, ids in job["deps"].items():
        for i in ids:
            d = jobs.get(i)
            if d is None:
                continue
            if d["estado"] in VIVOS:
                espera = True
            elif tipo == "afterok" and d["estado"] != "COMPLETED":
                return "nunca"
    return "espera" if espera else "ok"


def _acabar(carpeta, j, **claves):
    """Cambia el job en su fichero, y en j solo si se pudo escribir (si no, OSError y j sigue como estaba)"""
    _guardar(carpeta, dict(j, **claves))
    j.update(claves)


def _cancelar_en_cascada(carpeta, jobs, ahora):
    """Los que esperan con afterok a uno que falló o se canceló, también a través de otros: cancelados (como
    --kill-on-invalid-dep=yes). -> sus ids"""
    caidos = []
    cambio = True
    while cambio:
        cambio = False
        for j in sorted(jobs.values(), key=lambda x: x["id"]):
            if j["estado"] == "PENDING" and _dependencias(j, jobs) == "nunca":
                _acabar(carpeta, j, estado="CANCELLED", fin=ahora, motivo="DependencyNeverSatisfied")
                caidos.append(j["id"])
                cambio = True
    return caidos


def _existe(pid):
    """True si hay un proceso con ese pid, sea de quien sea (-pid: si hay alguno en ese grupo de procesos)"""
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    return True


def _sin_identidad(j):
    """True si el job lo lanzó un makep que no guardaba la identidad y hay un proceso con su pid"""
    return bool(j.get("pid")) and not j.get("identidad") and _existe(j["pid"])


def _vivo(carpeta, j):
    """True si el job que corría sigue (y apunta sus procesos). El de un makep anterior, con que haya un proceso con su
    pid"""
    return bool(_anotar(carpeta, j)) or _sin_identidad(j)


def _rematar(carpeta, jobs, procesos, ahora):
    """Los que ya no corren y cuyos procesos siguen. Los cancelados: SIGKILL a los ESPERA_KILL segundos del SIGTERM.
    Los que ya se fueron sueltan sus CPUs y sus GPUs. A su líder se le recoge al final: de zombi guarda su pid"""
    for j in jobs.values():
        if not _deja_procesos(j):
            continue
        if not _anotar(carpeta, j):
            j.update(parando=None, restos=False)
            _guardar(carpeta, j)
            p = procesos.pop(j["id"], None)
            if p is not None:
                p.poll()
        elif j.get("parando") and ahora - j["parando"] >= ESPERA_KILL:
            _senal(carpeta, j, signal.SIGKILL)


def _recoger(carpeta, jobs, procesos, ahora):
    """Los que corrían y acabaron: su código (jobs/<id>.rc) y su estado, y si dejan procesos ("restos": _rematar). Uno
    sin código que ya no está (el ordenador se apagó con él corriendo, o su pid es de otro proceso), FAILED. Y uno a
    medio arrancar (sin pid: su corredor murió en _empezar), también: su guion no empezó, y no se lanza otra vez"""
    for j in jobs.values():
        if j["estado"] != "RUNNING":
            continue
        p = procesos.get(j["id"])
        terminado = not _vivo(carpeta, j) and (p is None or p.poll() is not None)
        rc = None
        try:
            with open(_ruta(carpeta, j["id"], ".rc")) as f:
                rc = int(f.read().strip())
        except (OSError, ValueError):
            if not terminado:
                continue
        if rc is not None:
            j.update(estado="COMPLETED" if rc == 0 else "FAILED", rc=rc)
        elif p is not None:
            j.update(estado="FAILED", rc=p.returncode,
                     motivo="it ended without its exit code (the computer or the local queue stopped)")
        elif not j.get("pid"):
            j.update(estado="FAILED", motivo="the local queue stopped while it was starting this job, and it was not "
                                             "started again. It can be sent again")
        else:
            j.update(estado="FAILED", motivo=PERDIDO)
        # el líder no cuenta: tras escribir el código solo le queda salir
        restos = any(x != j["pid"] for x in _suyos(carpeta, j))
        j.update(fin=ahora, arrancando=False, restos=restos)
        _guardar(carpeta, j)
        if not restos:
            procesos.pop(j["id"], None)


def _lanzar(carpeta, jobs, procesos, recursos, ahora):
    """Los que pueden correr y caben, por orden. Uno que no cabe guarda lo que le falta (las CPUs, las GPUs o las dos):
    los de detrás corren con lo que sobra. Uno de 8 CPUs no espera para siempre con jobs de 1 CPU llegando, y uno que
    espera una GPU no para los análisis (cuando la suelta otro job de GPU, suelta con ella sus CPUs). Uno que se canceló
    o acabó cuenta como los que corren hasta que se van sus procesos (_rematar)"""
    corriendo = [j for j in jobs.values() if j["estado"] == "RUNNING" or _deja_procesos(j)]
    cpus = recursos["cpus"] - sum(j["cpus"] for j in corriendo)
    usadas = {g for j in corriendo for g in j["gpu_ids"]}
    libres = [g for g in recursos["gpus"] if g not in usadas]
    for j in sorted(jobs.values(), key=lambda x: x["id"]):
        if j["estado"] != "PENDING":
            continue
        if j["cpus"] > recursos["cpus"] or j["gpus"] > len(recursos["gpus"]):
            j.update(estado="CANCELLED", fin=ahora, motivo="it asks for more than the site profile gives makep now")
            _guardar(carpeta, j)
            continue
        if _dependencias(j, jobs) != "ok":
            continue
        falta_cpus, falta_gpus = j["cpus"] > cpus, j["gpus"] > len(libres)
        if falta_cpus or falta_gpus:  # guarda para él lo que le falta: los de detrás, con lo que sobra
            if falta_cpus:
                cpus -= j["cpus"]
            if falta_gpus:
                libres = []
            continue
        suyas, libres = libres[:j["gpus"]], libres[j["gpus"]:]
        cpus -= j["cpus"]
        _empezar(carpeta, j, suyas, procesos, ahora)


def _empezar(carpeta, j, gpus, procesos, ahora):
    """Lanza un job: bash con su guion en su carpeta, con sus --output y --error, y su código a jobs/<id>.rc. Su
    fichero dice RUNNING antes de arrancarlo (arrancando, sin pid) y después con su pid: si la primera escritura
    falla no arranca nada, y si falla la segunda se para lo que arrancó. Su bash espera una línea antes de correr el
    guion, y el corredor se la da con su pid ya escrito: si muere antes, la tubería se cierra y el bash se va. Nunca
    corre uno que su fichero no dice"""
    entorno = dict(j["entorno"])
    entorno.update({
        "SLURM_JOB_ID": str(j["id"]), "SLURM_JOBID": str(j["id"]), "SLURM_JOB_NAME": j["nombre"],
        "SLURM_SUBMIT_DIR": j["carpeta"], "SLURM_CPUS_PER_TASK": str(j["por_tarea"]),
        "SLURM_NTASKS": str(j["tareas"]), "SLURM_JOB_CPUS_PER_NODE": str(j["cpus"]), "SLURM_JOB_NUM_NODES": "1",
        "SLURM_JOB_PARTITION": j["particion"], "SLURMD_NODENAME": nodo(), "SLURM_JOB_NODELIST": nodo(),
        "CUDA_VISIBLE_DEVICES": ",".join(str(g) for g in gpus), "MAKEP_LOCAL_QUEUE": carpeta,
    })
    rc = _ruta(carpeta, j["id"], ".rc")
    j.update(estado="RUNNING", inicio=ahora, pid=None, identidad=None, arrancando=True, gpu_ids=list(gpus), motivo="")
    _guardar(carpeta, j)  # antes del Popen
    try:
        for f in {j["out"], j["err"]}:
            open(f, "w").close()
        p = subprocess.Popen(
            ["bash", "-c", 'read -r ya || exit 1; exec < /dev/null; '
             'bash "$1" >> "$2" 2>> "$3"; echo $? > "$4.tmp" && mv "$4.tmp" "$4"', "makep_job",
             j["guion"], j["out"], j["err"], rc],
            cwd=j["carpeta"], env=entorno, stdin=subprocess.PIPE, stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL, bufsize=0, close_fds=True, start_new_session=True)
    except OSError as e:
        j.update(estado="FAILED", fin=ahora, arrancando=False, gpu_ids=[], motivo=f"it could not start: {e}")
        _guardar(carpeta, j)
        return
    try:
        j.update(pid=p.pid, identidad=_identidad(p.pid), arrancando=False)
        _guardar(carpeta, j)
    except OSError as e:
        try:
            os.killpg(p.pid, signal.SIGKILL)  # es hijo de este proceso y nadie lo ha recogido: su pid es suyo
        except (ProcessLookupError, PermissionError):
            pass
        p.wait()
        p.stdin.close()
        j.update(estado="FAILED", fin=ahora, pid=None, identidad=None, arrancando=False, gpu_ids=[],
                 motivo=f"its state could not be written, so it did not run: {e}. It can be sent again")
        _guardar(carpeta, j)  # si tampoco se puede, su fichero dice arrancando: FAILED en la vuelta que pueda
        return
    procesos[j["id"]] = p
    try:
        p.stdin.write(b"\n")  # ya está escrito: que corra
    except OSError:  # se fue mientras esperaba (un kill): FAILED en la vuelta siguiente
        pass
    p.stdin.close()


def _olvidar_viejos(carpeta, ahora):
    for j in _al_dia(carpeta).values():
        if not _pendiente(j) and (j["fin"] or 0) < ahora - DIAS_GUARDADOS * 86400:
            for ext in (".json", ".sh", ".rc"):
                try:
                    os.remove(_ruta(carpeta, j["id"], ext))
                except OSError:
                    pass


def vuelta(carpeta, procesos, recursos=None):
    """Una vuelta del corredor (con el cerrojo): recoge los que acabaron, remata los cancelados que no se van, cancela
    los que ya no correrán y lanza los que pueden. -> cuántos quedan en cola, corriendo o con procesos sin irse"""
    ahora = time.time()
    jobs = _al_dia(carpeta, guardar=True)
    _recoger(carpeta, jobs, procesos, ahora)
    _rematar(carpeta, jobs, procesos, ahora)
    _cancelar_en_cascada(carpeta, jobs, ahora)
    _lanzar(carpeta, jobs, procesos, recursos or leer_recursos(carpeta) or {"cpus": 0, "gpus": []}, ahora)
    return sum(_pendiente(j) for j in jobs.values())


def _apuntar(carpeta, texto):
    """Una línea con su fecha en corredor.log (si el disco está lleno, puede que tampoco se pueda)"""
    try:
        with open(os.path.join(carpeta, "corredor.log"), "a") as f:
            f.write(f"{time.strftime('%Y-%m-%d %H:%M:%S')} {texto}\n")
    except OSError:
        pass


def _tomar_corredor(yo):
    """El cerrojo del corredor, o False si lo tiene otro. Con varios intentos: quien mira si hay uno (corredor_vivo) lo
    tiene un momento"""
    for _ in range(20):
        try:
            fcntl.flock(yo, fcntl.LOCK_EX | fcntl.LOCK_NB)
            return True
        except OSError:
            time.sleep(0.05)
    return False


def correr(carpeta, espera=ESPERA):
    """El corredor: vueltas hasta que la cola se vacía. Si ya hay otro, se va. Suelta su cerrojo con el de la cola
    (arrancar_corredor lo mira con el de la cola: un envío o ve que se va y arranca otro, o lo ve con su job). Un error
    del disco (lleno, sin permiso) va a corredor.log, y lo intenta otra vez: tras INTENTOS seguidos, acaba (1)"""
    os.makedirs(carpeta, exist_ok=True)
    with open(os.path.join(carpeta, "corredor.lock"), "a") as yo:
        if not _tomar_corredor(yo):
            return 0
        procesos, errores = {}, 0
        _olvidar_viejos(carpeta, time.time())
        while True:
            try:
                with _Cerrojo(carpeta):
                    if not vuelta(carpeta, procesos):
                        fcntl.flock(yo, fcntl.LOCK_UN)
                        return 0
                errores = 0
            except OSError as e:
                errores += 1
                if errores == INTENTOS:
                    _apuntar(carpeta, f"the local queue stopped after {errores} tries: {e}")
                    return 1
                _apuntar(carpeta, f"the local queue could not go on and tries again in {PAUSA_ERROR:g} s: {e}")
                time.sleep(PAUSA_ERROR)
                continue
            time.sleep(espera)


# ---- Lo que se pregunta: squeue, sacct, scancel

def duracion(segundos, sacct=False):
    """Como el %M de squeue (M:SS, H:MM:SS, D-HH:MM:SS) o el Elapsed de sacct (HH:MM:SS, D-HH:MM:SS)"""
    s = max(0, int(segundos))
    d, s = divmod(s, 86400)
    h, s = divmod(s, 3600)
    m, s = divmod(s, 60)
    if d:
        return f"{d}-{h:02d}:{m:02d}:{s:02d}"
    if sacct or h:
        return f"{h:02d}:{m:02d}:{s:02d}" if sacct else f"{h}:{m:02d}:{s:02d}"
    return f"{m}:{s:02d}"


def _tiempo(j, ahora):
    if not j["inicio"]:
        return 0
    return (j["fin"] or ahora) - j["inicio"]


def motivo(j, jobs):
    """El %r de squeue: None si corre, Dependency si espera a otro, Resources si espera CPUs o GPUs"""
    if j["estado"] == "RUNNING":
        return "None"
    return "Dependency" if _dependencias(j, jobs) == "espera" else "Resources"


def _campo(letra, j, jobs, ahora):
    corre = j["estado"] == "RUNNING"
    valores = {
        "i": str(j["id"]), "A": str(j["id"]), "j": j["nombre"], "T": j["estado"], "t": j["estado"][:2],
        "Z": j["carpeta"], "M": duracion(_tiempo(j, ahora)), "r": motivo(j, jobs), "N": nodo() if corre else "",
        "R": nodo() if corre else f"({motivo(j, jobs)})", "E": texto_dependencia(j["deps"]), "P": j["particion"],
        "C": str(j["cpus"]), "u": j["usuario"], "b": f"gpu:{j['gpus']}" if j["gpus"] else "N/A", "q": "N/A",
        "D": "1", "l": "UNLIMITED", "m": "0", "%": "%",
    }
    return valores.get(letra, "")


def consultar(campos, carpeta=None):
    """Lo que daría squeue -h -o <campos> con los jobs de la cola que esperan o corren, una línea cada uno"""
    jobs = leer(carpeta)
    ahora = time.time()
    lineas = []
    for j in sorted(jobs.values(), key=lambda x: x["id"]):
        if j["estado"] in VIVOS:
            lineas.append(re.sub(r"%[.\d]*([a-zA-Z%])", lambda m: _campo(m.group(1), j, jobs, ahora), campos))
    return "".join(linea + "\n" for linea in lineas)


def estados(ids, carpeta=None):
    """{id: (estado, duración)} de los que conoce la cola, como planificador.estados_sacct"""
    jobs = leer(carpeta)
    ahora = time.time()
    return {int(i): (jobs[int(i)]["estado"], duracion(_tiempo(jobs[int(i)], ahora), sacct=True))
            for i in ids if str(i).isdigit() and int(i) in jobs}


def _cancelar_uno(carpeta, j, ahora):
    """Cancela un job que espera o corre. Si quedan procesos suyos, CANCELLED con "parando" hasta que se vayan y, ya
    escrito, SIGTERM a su grupo: sin poder escribirlo no hay señal (OSError), y si makep muere entre las dos cosas lo
    acaba el SIGKILL del corredor. Uno que corría y del que no queda nada (sin su código de salida), FAILED. -> None, o
    lo que hay que decir de él"""
    aviso = None
    cancelado = {"estado": "CANCELLED", "fin": ahora, "motivo": "cancelled", "parando": None, "restos": False}
    if j["estado"] == "RUNNING" and j.get("pid"):
        if _anotar(carpeta, j):
            # el de un makep anterior no tiene identidad: ya se sabe que es él
            cancelado.update(parando=ahora, identidad=j.get("identidad") or _identidad(j["pid"]))
            _acabar(carpeta, j, **cancelado)
            _senal(carpeta, j, signal.SIGTERM)
            return None
        if not os.path.exists(_ruta(carpeta, j["id"], ".rc")):
            if not _sin_identidad(j):
                _acabar(carpeta, j, estado="FAILED", fin=ahora, motivo=PERDIDO, restos=False)
                return f"{PERDIDO}. No signal was sent"
            aviso = (f"an older makep started it and process {j['pid']} does not look like its own, so no signal was "
                     f"sent. Look at it with ps -fp {j['pid']} and, if it is of this job, stop it by hand with "
                     f"kill -- -{j['pid']}")
    _acabar(carpeta, j, **cancelado)
    return aviso


def cancelar(ids, carpeta=None):
    """scancel: los que esperan, cancelados; los que corren, su grupo de procesos con SIGTERM y cancelados (sus CPUs y
    sus GPUs, cuando se vayan sus procesos: de eso se ocupa el corredor, que se arranca si no hay uno); y los que
    esperaban a ellos con afterok. -> (código, el error de los que no se pudo, como scancel)"""
    carpeta = carpeta or carpeta_defecto()
    errores = []
    with _Cerrojo(carpeta):
        jobs = _al_dia(carpeta, guardar=True)
        ahora = time.time()
        for i in ids:
            j = jobs.get(int(i)) if str(i).isdigit() else None
            if j is None:
                errores.append(f"scancel: error: Kill job error on job id {i}: Invalid job id specified")
            elif j["estado"] in ACABADOS:
                errores.append(f"scancel: error: Kill job error on job id {i}: Job/step already completing or "
                               "completed")
            else:
                try:
                    aviso = _cancelar_uno(carpeta, j, ahora)
                except OSError as e:
                    aviso = f"its state could not be written, so it was not cancelled: {e}"
                if aviso:
                    errores.append(f"scancel: error: Kill job error on job id {i}: {aviso}")
        try:
            _cancelar_en_cascada(carpeta, jobs, ahora)
        except OSError as e:  # el corredor lo hace en su vuelta
            errores.append(f"scancel: error: the jobs that wait for a cancelled one could not be cancelled yet: {e}")
        if any(_pendiente(j) for j in jobs.values()):
            arrancar_corredor(carpeta)
    return (1 if errores else 0), "\n".join(errores)


def carga(carpeta=None):
    """{"cpus": las de los que corren, "gpus": las suyas, "corriendo": cuántos, "esperando": cuántos}. Las CPUs y las
    GPUs, también las de los que ya no corren (cancelados o acabados) y cuyos procesos siguen"""
    carpeta = carpeta or carpeta_defecto()
    todos = _al_dia(carpeta).values()
    corriendo = [j for j in todos if j["estado"] == "RUNNING"]
    usan = corriendo + [j for j in todos if _deja_procesos(j) and _es_suyo(carpeta, j)]
    return {"cpus": sum(j["cpus"] for j in usan), "gpus": sum(len(j["gpu_ids"]) for j in usan),
            "corriendo": len(corriendo), "esperando": sum(j["estado"] == "PENDING" for j in todos)}


def ids_que_siguen(carpeta=None):
    """Los ids de los jobs que esperan o corren y de los que ya no corren (cancelados o acabados) y cuyos procesos
    siguen, como los COMPLETING de squeue: una producción pregunta si el job que tiene su carpeta (prod.running) sigue,
    y uno cancelado aún copia sus ficheros"""
    carpeta = carpeta or carpeta_defecto()
    return [i for i, j in sorted(_al_dia(carpeta).items())
            if j["estado"] in VIVOS or (_deja_procesos(j) and _es_suyo(carpeta, j))]


def _aviso_parado(carpeta, jobs):
    """Lo que dice makep queues si hay jobs en cola y ningún corredor los lleva, o "" (con el cerrojo de la cola:
    corredor_vivo tiene un momento el del corredor, y otro que mirase a la vez lo daría por vivo)"""
    if not any(_pendiente(j) for j in jobs.values()):
        return ""
    with _Cerrojo(carpeta):
        if corredor_vivo(carpeta):
            return ""
    linea = ultima_linea(carpeta)
    return ("\n\nThe local queue is not running: the next makep command that looks at it starts it again"
            + (f". Last line of its log: {linea}" if linea else ""))


def tabla(carpeta=None):
    """makep queues en el modo local: los jobs de la cola de este ordenador"""
    carpeta = carpeta or carpeta_defecto()
    jobs = _al_dia(carpeta)
    ahora = time.time()
    filas = [("JobID", "Name", "State", "CPUs", "GPUs", "Time", "Folder or reason")]
    vivos = sorted((j for j in jobs.values() if j["estado"] in VIVOS), key=lambda x: x["id"])
    for j in vivos:
        donde = j["carpeta"] if j["estado"] == "RUNNING" else f"({motivo(j, jobs)}) {j['carpeta']}"
        # cuántas y, si corre, cuáles (los números de CUDA_VISIBLE_DEVICES): "1 (0)"
        gpus = (str(j["gpus"]) + (f" ({','.join(str(g) for g in j['gpu_ids'])})" if j["gpu_ids"] else "")
                if j["gpus"] else "-")
        filas.append((str(j["id"]), j["nombre"], j["estado"], str(j["cpus"]), gpus, duracion(_tiempo(j, ahora)),
                      donde))
    anchos = [max(len(f[c]) for f in filas) for c in range(len(filas[0]) - 1)]
    texto = "\n".join("  ".join(f[c].ljust(anchos[c]) for c in range(len(anchos))) + "  " + f[-1] for f in filas)
    recursos = leer_recursos(carpeta)
    c = carga(carpeta)
    pie = (f"\n\nJobs in the local queue of {nodo()}: {len(vivos)} ({c['corriendo']} running)"
           + (f", using {c['cpus']} of {recursos['cpus']} CPUs and {c['gpus']} of {len(recursos['gpus'])} GPUs"
              if recursos else ""))
    paran = [str(i) for i, j in sorted(jobs.items()) if j.get("parando")]
    if paran:
        pie += f"\nCancelled, with their CPUs and GPUs in use until their processes are gone: {' '.join(paran)}"
    dejan = [f"{i} (to stop them: kill -- -{j['pid']})" for i, j in sorted(jobs.items())
             if j.get("restos") and _es_suyo(carpeta, j)]
    if dejan:
        pie += f"\nEnded, with their CPUs and GPUs in use until the processes they left are gone: {', '.join(dejan)}"
    return texto + pie + _aviso_parado(carpeta, jobs)


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) == 2 and argv[0] == "--run":
        return correr(argv[1])
    if argv[:1] == ["--list"]:
        carpeta = argv[1] if len(argv) > 1 else None
        asegurar_corredor(carpeta)
        print(tabla(carpeta))
        return 0
    if argv == ["--ids"]:  # el Tab de --after, y prod.RESERVA_SH
        print(" ".join(str(i) for i in ids_que_siguen()))
        return 0
    print("Usage: cola_local.py --run <folder> | --list [folder] | --ids", file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main())
