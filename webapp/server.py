#!/usr/bin/env python3
# =============================================================================
# server.py - Painel web para orquestrar as simulacoes GROMACS.
#
# Roda num container separado com o socket do Docker do host montado
# ("Docker-fora-do-Docker"): lanca/pausa/retoma os containers que rodam
# run_md.sh, e expoe uma API + paina para acompanhar tudo pelo navegador.
#
# O estado "de verdade" de cada simulacao vive no sistema de arquivos (os
# proprios arquivos que o pipeline ja produz) e no `docker ps`; nao ha banco
# de dados. Isso e o que permite recuperar tudo depois de uma queda de
# energia: os dados dos containers ficam no disco do host (bind mount), e
# este servidor so precisa reler os arquivos para saber onde cada replica
# parou.
# =============================================================================
import json
import os
import queue
import re
import shutil
import socket
import subprocess
import threading
import time
import uuid
import zipfile
from datetime import datetime, timezone

import markdown
import requests
from flask import Flask, Response, jsonify, request, send_file, send_from_directory, abort, after_this_request

import ligante
import estrutura2d
from gro import gro_para_pdb

# ----------------------------- Configuracao ----------------------------------
# Opcional: caminho de DATA_DIR visto pelo daemon do Docker. Vazio (o caso da
# volume nomeado) = descoberto sozinho em
# origem_dos_dados(). Informar so quando DATA_DIR e um bind mount e o caminho
# do host nao puder ser lido pelo `docker inspect`.
HOST_PROJECT_DIR = os.environ.get("HOST_PROJECT_DIR", "")
DATA_DIR = os.environ.get("DATA_DIR", "/data")              # mesmo diretorio, visto por este container
GROMACS_IMAGE = os.environ.get("GROMACS_IMAGE", "gromacs-md:2025.5-gpu")
# Definidos pelo iniciar_painel (Linux/macOS/Windows): GPU NVIDIA no host, e o
# usuario do sistema para os arquivos gerados nao ficarem com dono root (so Linux).
HOST_GPU = os.environ.get("HOST_GPU", "0") == "1"
HOST_UID = os.environ.get("HOST_UID", "")
HOST_GID = os.environ.get("HOST_GID", "")
PORT = int(os.environ.get("PORT", "8787"))

JOBS_DIR = os.path.join(DATA_DIR, "web_jobs")
os.makedirs(JOBS_DIR, exist_ok=True)

app = Flask(__name__, static_folder="static", static_url_path="")

DEFAULT_PARAMS = {
    "ff": "amber99sb-ildn", "water": "tip3p", "box_type": "dodecahedron",
    "box_dist": 1.0, "salt_conc": 0.15, "temp": 300, "press": 1.0,
    "nvt_ps": 100, "npt_ps": 100, "md_ns": 1, "gpu": True,
    "ensemble": "npt", "mode": "auto", "chains": "", "ph": 7.0,
    "add_sidechains": True, "add_loops": False, "lang": "en",
    "storage": "enxuto",
}

AGUAS_NOMES = {"HOH", "WAT", "DOD", "TIP3", "SOL"}

# Versao, ano e data da ultima atualizacao: uma unica fonte (webapp/versao.json),
# lida aqui e repassada aos containers para o relatorio e o pacote de download.
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "versao.json"),
          encoding="utf-8") as _f:
    INFO_APP = json.load(_f)

STAGES = [
    ("topologia", "Topologia / ligante", "topol.top"),
    ("caixa", "Caixa, solvatacao e ions", "solv_ions.gro"),
    ("minimizacao", "Minimizacao de energia", "em.gro"),
    ("nvt", "Equilibracao NVT", "nvt.gro"),
    ("npt", "Equilibracao NPT", "npt.gro"),
    ("producao", "Producao", "md.gro"),
    ("analise", "Analises e relatorio", "relatorio_analise.md"),
]

# ----------------------------- Fila / worker ----------------------------------
# Um unico worker processa a fila em serie: ha so 1 GPU, entao as replicas
# (inclusive as de uma triplicata) rodam uma de cada vez, nunca em paralelo.
_queue: "queue.Queue[tuple[str,int]]" = queue.Queue()
_in_flight: set[tuple[str, int]] = set()
_lock = threading.Lock()


def job_dir(job_id):
    return os.path.join(JOBS_DIR, job_id)


def rep_dir(job_id, n):
    return os.path.join(job_dir(job_id), f"rep{n}")


_origem_dados = ""


def origem_dos_dados():
    """Caminho de DATA_DIR como o DAEMON do Docker o enxerga.

    O container da simulacao e lancado pelo daemon (container-irmao), nao por
    este processo, entao o volume dele precisa de um caminho do lado do
    daemon, nao o "/data" daqui. Antes isso exigia HOST_PROJECT_DIR passado
    por script, com caminho do Windows e espacos ("C:\\Users\\Nome Sobrenome\\...").
    Agora, sem HOST_PROJECT_DIR, pergunta-se ao proprio Docker onde o /data
    deste container esta montado: vale para volume nomeado
    (/var/lib/docker/volumes/<nome>/_data) e para bind mount, em Linux, macOS
    e Docker Desktop. O hostname de um container e o prefixo do id dele.
    """
    global _origem_dados
    if HOST_PROJECT_DIR:
        return HOST_PROJECT_DIR
    if _origem_dados:
        return _origem_dados
    ident = os.environ.get("HOSTNAME") or socket.gethostname()
    modelo = ('{{range .Mounts}}{{if eq .Destination "%s"}}{{.Source}}{{end}}{{end}}'
              % DATA_DIR.rstrip("/"))
    r = subprocess.run(["docker", "inspect", ident, "--format", modelo],
                       capture_output=True, text=True)
    origem = r.stdout.strip()
    if r.returncode != 0 or not origem:
        raise RuntimeError(
            f"nao consegui descobrir onde {DATA_DIR} esta montado no Docker "
            f"(docker inspect {ident}: {(r.stderr or r.stdout).strip()[:200]}). "
            "Confira se o socket do Docker esta montado neste container, ou "
            "defina HOST_PROJECT_DIR.")
    _origem_dados = origem
    return origem


def rep_host_dir(job_id, n):
    # O separador usado no volume do container-irmao precisa ser o mesmo que o
    # daemon espera: caminho do Windows ("C:\..." em HOST_PROJECT_DIR, uso
    # avulso) usa "\", todo o resto usa "/". Detectado pelo conteudo do
    # caminho em vez de fixo.
    origem = origem_dos_dados()
    sep = "\\" if "\\" in origem else "/"
    base = origem.rstrip("\\/")
    return f"{base}{sep}web_jobs{sep}{job_id}{sep}rep{n}"


def container_name(job_id, n):
    return f"mdweb_{job_id}_r{n}"


def load_job(job_id):
    path = os.path.join(job_dir(job_id), "job.json")
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def save_job(job):
    path = os.path.join(job_dir(job["id"]), "job.json")
    with open(path, "w", encoding="utf-8") as f:
        json.dump(job, f, indent=2, ensure_ascii=False)


def state_path(job_id):
    return os.path.join(job_dir(job_id), "state.json")


def load_state(job_id):
    try:
        with open(state_path(job_id), encoding="utf-8") as f:
            return json.load(f)
    except FileNotFoundError:
        return {}


def set_replica_request(job_id, n, value):
    with _lock:
        st = load_state(job_id)
        st[str(n)] = value
        with open(state_path(job_id), "w", encoding="utf-8") as f:
            json.dump(st, f)


def get_replica_request(job_id, n):
    return load_state(job_id).get(str(n), "run")


def set_replica_exit(job_id, n, codigo):
    """Código de saída do último container da réplica ("" = desconhecido).

    Sem isso, uma falha do pipeline era indistinguível de uma pausa: o
    container sai (é --rm) e a réplica fica parada com progresso parcial.
    """
    with _lock:
        st = load_state(job_id)
        st[f"saida_{n}"] = codigo
        with open(state_path(job_id), "w", encoding="utf-8") as f:
            json.dump(st, f)


def get_replica_exit(job_id, n):
    return load_state(job_id).get(f"saida_{n}", "")


def set_replica_launch_error(job_id, n, texto):
    """Causa de uma falha ao LANÇAR o contêiner da réplica ("" = nenhuma).

    Sem isto, um `docker run` recusado (imagem do motor ausente, `--gpus all`
    sem o NVIDIA Container Toolkit, socket sem permissão) só ia para o log do
    painel e a réplica ficava em "Na fila" para sempre, sem causa visível.
    """
    with _lock:
        st = load_state(job_id)
        st[f"lancamento_{n}"] = texto
        with open(state_path(job_id), "w", encoding="utf-8") as f:
            json.dump(st, f)


def get_replica_launch_error(job_id, n):
    return load_state(job_id).get(f"lancamento_{n}", "")


def explicar_falha_de_lancamento(texto):
    """Troca a saída crua do Docker por uma causa e um caminho de correção."""
    bruto = (texto or "").strip()
    baixo = bruto.lower()
    if "could not select device driver" in baixo or "nvidia" in baixo and "runtime" in baixo:
        dica = ("O Docker não tem suporte a GPU NVIDIA. Instale o NVIDIA Container Toolkit "
                "(e reinicie o Docker) ou simule em CPU, com GPU=0 nos scripts executar_*.")
    elif "unable to find image" in baixo or "pull access denied" in baixo or "no such image" in baixo:
        dica = (f"A imagem do motor ({GROMACS_IMAGE}) não existe neste computador. "
                f"Construa com: docker build -t {GROMACS_IMAGE} . (na pasta do projeto; leva de 20 a 60 minutos).")
    elif "permission denied" in baixo and "docker.sock" in baixo:
        dica = "O painel não tem permissão no socket do Docker."
    else:
        dica = "O Docker recusou iniciar o contêiner da simulação."
    return f"{dica} Detalhe: {bruto[-400:]}" if bruto else dica


def list_jobs():
    jobs = []
    if not os.path.isdir(JOBS_DIR):
        return jobs
    for name in sorted(os.listdir(JOBS_DIR), reverse=True):
        p = os.path.join(JOBS_DIR, name, "job.json")
        if os.path.isfile(p):
            try:
                with open(p, encoding="utf-8") as f:
                    jobs.append(json.load(f))
            except (OSError, json.JSONDecodeError):
                continue
    return jobs


# ----------------------------- Docker helpers ---------------------------------
def docker(*args, check=False, capture=True):
    cmd = ["docker", *args]
    try:
        return subprocess.run(cmd, check=check, capture_output=capture, text=True)
    except FileNotFoundError as exc:
        # Sem o cliente docker no PATH, devolve uma falha comum (127) em vez de
        # levantar: antes, isto derrubava a consulta de andamento e a thread do
        # worker. check=True mantém a exceção, para quem pediu por ela.
        if check:
            raise
        return subprocess.CompletedProcess(cmd, 127, stdout="", stderr=f"docker não encontrado: {exc}")


def container_running(name):
    r = docker("inspect", "-f", "{{.State.Running}}", name)
    return r.returncode == 0 and r.stdout.strip() == "true"


def any_simulation_running(excluir=None):
    """Verdadeiro se ha QUALQUER container mdweb_* rodando (visao global via
    `docker ps`, nao so a fila em memoria deste processo). Isso importa
    porque um restart da webapp zera a fila em memoria, mas um container
    lancado antes do restart pode continuar rodando sozinho - sem essa
    checagem, duas simulacoes acabariam disputando a mesma GPU."""
    r = docker("ps", "--filter", "name=mdweb_", "--format", "{{.Names}}")
    if r.returncode != 0:
        return False
    nomes = [n for n in r.stdout.splitlines() if n.strip()]
    if excluir:
        nomes = [n for n in nomes if n != excluir]
    return len(nomes) > 0


def launch_replica(job, n):
    name = container_name(job["id"], n)
    p = job["params"]
    env = {
        "PDB": "protein.pdb",
        "GPU": "1" if (p.get("gpu", True) and HOST_GPU) else "0",
        "FF": p["ff"], "WATER": p["water"], "BOX_TYPE": p["box_type"],
        "BOX_DIST": str(p["box_dist"]), "SALT_CONC": str(p["salt_conc"]),
        "TEMP": str(p["temp"]), "PRESS": str(p["press"]),
        "NVT_PS": str(p["nvt_ps"]), "NPT_PS": str(p["npt_ps"]), "MD_NS": str(p["md_ns"]),
        "SEED": str(job["seed_base"] + n - 1),
    }
    if job.get("ligand"):
        env["LIGAND"] = job["ligand"]
    env["LIGAND_CHARGE"] = str(job.get("ligand_charge", 0))
    env["MODE"] = p.get("mode", "auto")
    env["ENSEMBLE"] = p.get("ensemble", "npt")
    env["ARMAZENAMENTO"] = p.get("storage", "enxuto")
    env["CHAINS"] = p.get("chains", "")
    env["PH"] = str(p.get("ph", 7.0))
    env["ADD_SIDECHAINS"] = "1" if p.get("add_sidechains", True) else "0"
    env["ADD_LOOPS"] = "1" if p.get("add_loops", False) else "0"
    env["REPORT_LANG"] = p.get("lang", "en")
    env["APP_VERSION"] = INFO_APP["versao"]
    env["APP_YEAR"] = str(INFO_APP["ano"])
    env["APP_UPDATED"] = INFO_APP["ultima_atualizacao"]
    env["APP_AUTHOR"] = INFO_APP["autor"]
    env["APP_INSTITUTION"] = INFO_APP["instituicao"]

    cmd = ["run", "-d", "--rm", "--name", name]
    if env["GPU"] == "1":
        cmd += ["--gpus", "all"]
    if HOST_UID and HOST_GID:
        cmd += ["--user", f"{HOST_UID}:{HOST_GID}"]
    cmd += ["-v", f"{rep_host_dir(job['id'], n)}:/work"]
    for k, v in env.items():
        cmd += ["-e", f"{k}={v}"]
    cmd += [GROMACS_IMAGE]
    r = docker(*cmd)
    return r


def pause_replica(job_id, n):
    name = container_name(job_id, n)
    if container_running(name):
        # SIGINT direto no binario gmx: o mdrun termina de forma graciosa
        # (grava checkpoint no proximo passo) em vez de matar o container.
        docker("exec", name, "pkill", "-INT", "-x", "gmx")
        return True
    return False


def worker_loop():
    while True:
        job_id, n = _queue.get()
        try:
            if get_replica_request(job_id, n) != "run":
                continue  # foi pausado enquanto esperava na fila
            try:
                job = load_job(job_id)
            except (OSError, json.JSONDecodeError):
                continue
            out = find_outdir(rep_dir(job_id, n))
            if out and os.path.isfile(os.path.join(out, "relatorio_analise.md")):
                continue  # ja concluida

            # So existe 1 GPU: espera qualquer outro container mdweb_* (mesmo
            # um sobrevivente de antes de um restart da webapp) terminar antes
            # de lancar este, para nunca disputar a GPU com outra simulacao.
            try:
                while any_simulation_running():
                    if get_replica_request(job_id, n) != "run":
                        break
                    time.sleep(3)
            except OSError as exc:  # sem o binário docker no PATH, por exemplo
                set_replica_exit(job_id, n, "falha_ao_lancar")
                set_replica_launch_error(job_id, n, explicar_falha_de_lancamento(str(exc)))
                continue
            if get_replica_request(job_id, n) != "run":
                continue

            # Sem o try, um erro ao montar o comando (ex.: origem_dos_dados
            # sem o socket do Docker) matava a thread do worker: a fila parava
            # para sempre e as simulacoes seguintes ficavam "na fila".
            try:
                result = launch_replica(job, n)
            except Exception as exc:  # noqa: BLE001
                print(f"[worker] falha ao lancar {job_id} rep{n}: {exc}", flush=True)
                set_replica_exit(job_id, n, "falha_ao_lancar")
                set_replica_launch_error(job_id, n, explicar_falha_de_lancamento(str(exc)))
                continue
            if result.returncode != 0:
                print(f"[worker] falha ao lancar {job_id} rep{n}: {result.stderr}", flush=True)
                set_replica_exit(job_id, n, "falha_ao_lancar")
                set_replica_launch_error(
                    job_id, n, explicar_falha_de_lancamento(result.stderr or result.stdout))
                continue
            espera = docker("wait", container_name(job_id, n))
            set_replica_exit(job_id, n,
                             espera.stdout.strip() if espera.returncode == 0 else "")
        finally:
            with _lock:
                _in_flight.discard((job_id, n))
            _queue.task_done()


def enqueue(job_id, n):
    with _lock:
        key = (job_id, n)
        if key in _in_flight:
            return
        _in_flight.add(key)
    _queue.put((job_id, n))


threading.Thread(target=worker_loop, daemon=True).start()


# ----------------------------- Progresso ---------------------------------------
def find_outdir(rdir):
    if not os.path.isdir(rdir):
        return None
    for name in os.listdir(rdir):
        if name.startswith("md_") and os.path.isdir(os.path.join(rdir, name)):
            return os.path.join(rdir, name)
    return None


def tail_text(path, n=16384):
    try:
        with open(path, "rb") as f:
            f.seek(0, os.SEEK_END)
            size = f.tell()
            f.seek(max(0, size - n))
            return f.read().decode("utf-8", "ignore")
    except OSError:
        return ""


_ANSI_RE = re.compile(r"\x1b\[[0-9;?]*[a-zA-Z]")  # cursor/cor (ex.: barra do gmx_MMPBSA)


def sem_ansi(texto):
    """Tira os códigos de escape ANSI (cor, mover cursor) de um texto de log.

    Sem isso, a barra de progresso do gmx_MMPBSA (que usa esses códigos para
    reescrever a mesma linha no terminal de verdade) aparece como texto cru
    tipo "[1A[2K..." - cada quadro da animação some como linha, em vez de
    uma linha só se atualizando (o que exigiria interpretar o cursor, não só
    tirar o código; não feito aqui).
    """
    return _ANSI_RE.sub("", texto)


_STEP_RE = re.compile(r"Step\s+Time\s*\n\s*(\d+)\s+[\d.eE+-]+")
_NSTEPS_RE = re.compile(r"(NVT_ps|NPT_ps|MD_ns)\s*=.*nsteps\s*=\s*(\d+)")


def read_targets(outdir):
    text = tail_text(os.path.join(outdir, "parametros_execucao.txt"), n=4096)
    targets = {}
    for m in _NSTEPS_RE.finditer(text):
        key = {"NVT_ps": "nvt", "NPT_ps": "npt", "MD_ns": "producao"}[m.group(1)]
        targets[key] = int(m.group(2))
    return targets


_LOGFILE = {"nvt": "nvt.log", "npt": "npt.log", "producao": "md.log"}


def motivo_falha(outdir):
    """Causa de uma falha, tirada do pipeline.log.

    O pdb2gmx e o GROMACS escrevem "Fatal error:" e a mensagem nas linhas
    seguintes; o run_md.sh escreve "ERRO:" quando ele mesmo para.
    """
    texto = sem_ansi(tail_text(os.path.join(outdir, "pipeline.log"), n=60000))
    linhas = texto.splitlines()
    for i, linha in enumerate(linhas):
        if "Fatal error" in linha:
            for prox in linhas[i + 1:i + 6]:
                if prox.strip():
                    return prox.strip()[:300]
    for linha in reversed(linhas):
        if "ERRO:" in linha:
            return linha.strip()[:300]
    return ""


def replica_status(job, n):
    """Estado da réplica, com falha visível.

    Se o último container terminou com código diferente de 0 e ninguém pediu
    pausa, a réplica é "falhou", com a causa do log. Antes ela saía como
    "pausada", e um pipeline abortado parecia travado.
    """
    estado = _estado_replica(job, n)
    codigo = get_replica_exit(job["id"], n)
    pediu = get_replica_request(job["id"], n)
    if pediu == "cancel" and not estado["done"]:
        # Cancelada pelo usuario: definitiva (nao ha retomada), e nao e falha.
        estado.update({"running": False, "paused": False, "cancelada": True,
                       "stage": "cancelado", "label": "Cancelada"})
        return estado
    if pediu == "pause" and not estado["running"] and not estado["done"]:
        # Pausada ANTES de começar a produção (ainda na fila ou na preparação).
        # Sem isto o estado voltava a "Na fila" (paused=False, porque nenhuma
        # etapa tinha terminado) e nem o painel nem a lista de jobs
        # ofereciam "Continuar": a réplica pausada na fila não tinha volta.
        estado["paused"] = True
        if estado["stage"] in ("fila", "iniciando"):
            estado["label"] = "Pausada antes de começar"
        return estado
    if estado["running"] or estado["done"] or pediu != "run":
        return estado
    lancamento = get_replica_launch_error(job["id"], n)
    if lancamento:
        estado.update({
            "stage": "falhou", "label": "Falhou: não foi possível iniciar a simulação",
            "paused": False, "erro": lancamento, "codigo_saida": codigo,
        })
        return estado
    out = find_outdir(rep_dir(job["id"], n))
    causa = motivo_falha(out) if out else ""
    # Sem código gravado (jobs anteriores a esta versão), a causa do log basta.
    falhou = codigo not in ("", "0") or (codigo == "" and causa != "")
    if falhou:
        estado.update({
            "stage": "falhou", "label": "Falhou: veja a causa no log",
            "paused": False, "erro": causa, "codigo_saida": codigo,
        })
        return estado
    with _lock:
        na_fila = (job["id"], n) in _in_flight
    if codigo == "" and not na_fila:
        # Pediram "run", não terminou, não falhou, não está no worker nem num
        # contêiner: o contêiner morreu junto com o computador ou com o Docker
        # (ou a fila em memória se perdeu num reinício do painel). Sem esta
        # marca, a réplica aparecia "Na fila" (se não passou da primeira
        # etapa) ou "Pausada" (se passou), sem dizer que foi cortada, e na
        # lista de jobs a primeira nem tinha o botão de continuar.
        estado.update({"paused": True, "interrompida": True,
                       "label": "Interrompida: continue de onde parou"})
    return estado


def _estado_replica(job, n):
    rdir = rep_dir(job["id"], n)
    name = container_name(job["id"], n)
    running = container_running(name)
    outdir = find_outdir(rdir)
    if outdir is None:
        return {"stage": "fila" if not running else "iniciando",
                "label": "Na fila" if not running else "Preparando (topologia/ligante)...",
                "pct": 0, "pct_in_stage": 0, "running": running, "done": False,
                "paused": False, "seed": job["seed_base"] + n - 1}

    completed_idx = -1
    for i, (_key, _label, marker) in enumerate(STAGES):
        if os.path.isfile(os.path.join(outdir, marker)):
            completed_idx = i
    done = completed_idx == len(STAGES) - 1
    seed = job["seed_base"] + n - 1
    if done:
        return {"stage": "concluido", "label": "Concluido", "pct": 100, "pct_in_stage": 100,
                "running": False, "done": True, "paused": False, "seed": seed}

    current_idx = completed_idx + 1
    key, label, _marker = STAGES[current_idx]
    pct_in_stage = 0.0
    if key in _LOGFILE:
        logtext = tail_text(os.path.join(outdir, _LOGFILE[key]))
        matches = _STEP_RE.findall(logtext)
        if matches:
            step = int(matches[-1])
            target = read_targets(outdir).get(key)
            if target:
                pct_in_stage = min(99.0, step / target * 100)
    overall_pct = (current_idx + pct_in_stage / 100.0) / len(STAGES) * 100
    paused = (not running) and current_idx > 0
    return {
        "stage": key, "label": label, "pct": round(overall_pct, 1),
        "pct_in_stage": round(pct_in_stage, 1), "running": running, "done": False,
        "paused": paused, "seed": seed,
    }


def job_summary(job):
    reps = [replica_status(job, n) for n in range(1, job["replicas"] + 1)]
    return {**job, "reps": reps}


# ----------------------------- xvg parsing (p/ graficos) -----------------------
def read_xvg(path):
    x, y = [], []
    try:
        with open(path) as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith(("#", "@", "&")):
                    continue
                parts = line.split()
                x.append(float(parts[0]))
                y.append(float(parts[1]))
    except (OSError, ValueError, IndexError):
        return None
    return {"x": x, "y": y}


# ----------------------------- Rotas: paina/estaticos --------------------------
def resumo_pdb(texto):
    """Cadeias (com contagem de resíduos e átomos) e HETATM não-água do PDB.

    Usado pela tela antes de criar a simulação, para o usuário escolher
    quais cadeias manter e qual ligante usar.
    """
    cadeias = {}
    ligantes = {}
    for linha in texto.splitlines():
        if linha.startswith("ATOM"):
            ch = linha[21] if len(linha) > 21 and linha[21] != " " else "-"
            info = cadeias.setdefault(ch, {"id": ch, "residuos": set(), "atomos": 0})
            info["atomos"] += 1
            info["residuos"].add(linha[22:27].strip())
        elif linha.startswith("HETATM"):
            nome = linha[17:20].strip()
            if nome and nome not in AGUAS_NOMES:
                ligantes[nome] = ligantes.get(nome, 0) + 1
        if linha.startswith("ENDMDL"):
            break
    return {
        "cadeias": [{"id": c["id"], "residuos": len(c["residuos"]), "atomos": c["atomos"]}
                    for c in cadeias.values()],
        "ligantes": [{"nome": n, "atomos": a} for n, a in sorted(ligantes.items())],
    }


@app.post("/api/inspect")
def api_inspect():
    """Lê o PDB enviado (arquivo ou código do RCSB) sem criar simulação."""
    pdb_file = request.files.get("pdb_file")
    pdb_code = (request.form.get("pdb_code") or "").strip().upper()
    lig_file = request.files.get("ligand_file")
    tem_lig = bool(lig_file and lig_file.filename)
    if pdb_file and pdb_file.filename:
        texto = pdb_file.read().decode("utf-8", errors="replace")
    elif pdb_code:
        try:
            resp = requests.get(f"https://files.rcsb.org/download/{pdb_code}.pdb", timeout=30)
        except requests.RequestException as e:
            return jsonify({"error": f"falha de rede ao baixar {pdb_code}: {e}"}), 502
        if resp.status_code != 200:
            return jsonify({"error": f"PDB '{pdb_code}' não encontrado no RCSB"}), 404
        texto = resp.text
    else:
        return jsonify({"error": "envie um arquivo .pdb ou um código PDB"}), 400
    aviso = ""
    if tem_lig:
        # Ligante à parte: a tela precisa ver o complexo já montado, e o
        # resumo deve listar o ligante como se viesse no mesmo PDB.
        try:
            texto, info = ligante.combinar(
                texto, lig_file.read().decode("utf-8", errors="replace"), lig_file.filename,
                (request.form.get("ligand") or "").strip() or "LIG",
                request.form.get("ligand_model") or 1)
        except ValueError as e:
            return jsonify({"error": f"ligante: {e}"}), 400
        aviso = info.get("aviso", "")
    resumo = resumo_pdb(texto)
    if tem_lig:
        resumo["ligante_codigo"] = info["codigo"]
        # Poses do arquivo (PDBQT do Vina, PDB com MODEL): a tela deixa escolher.
        resumo["ligante_modelo"] = info["modelo"]
        resumo["ligante_modelos"] = info["modelos"]
        if "carga_sugerida" in info:
            resumo["ligante_carga_sugerida"] = info["carga_sugerida"]
        if aviso:
            resumo["aviso"] = aviso
    # Com código do RCSB o painel já baixou o arquivo aqui; devolver o texto
    # evita o navegador buscar o mesmo código por conta própria (rcsb:// do NGL),
    # o que falhava onde o navegador não alcança o RCSB ou o bloqueia. Com
    # arquivo enviado e sem ligante à parte a tela já tem o texto.
    if tem_lig or not (pdb_file and pdb_file.filename):
        resumo["pdb"] = texto
    return jsonify(resumo)


def gravar_ligante_2d(pasta, caminho_pdb, codigo, carga):
    """Grava na pasta da replica o desenho 2D do ligante (PNG para o relatorio,
    JSON com SMILES/formula para o relatorio e a tela). Nunca interrompe o job:
    se o RDKit falhar, so registra um aviso no log."""
    if not codigo:
        return
    try:
        with open(caminho_pdb, encoding="utf-8", errors="replace") as fp:
            texto = fp.read()
        r = estrutura2d.desenhar(texto, codigo, int(carga or 0))
    except Exception as e:
        app.logger.warning("estrutura 2D do ligante %s nao gerada: %s", codigo, e)
        return
    with open(os.path.join(pasta, "ligante_2d.png"), "wb") as fp:
        fp.write(r["png"])
    info = {k: r[k] for k in ("svg", "smiles", "formula", "atomos", "carga", "aviso")}
    info["codigo"] = codigo
    with open(os.path.join(pasta, "ligante_2d.json"), "w", encoding="utf-8") as fp:
        json.dump(info, fp, ensure_ascii=False)


@app.post("/api/ligante-2d")
def api_ligante_2d():
    """Desenha o ligante de um PDB enviado (a tela manda o complexo ja montado)."""
    pdb_file = request.files.get("pdb_file")
    codigo = (request.form.get("ligand") or "").strip().upper()
    if not (pdb_file and pdb_file.filename):
        return jsonify({"error": "envie o PDB do complexo"}), 400
    try:
        carga = int(request.form.get("ligand_charge") or 0)
    except ValueError:
        return jsonify({"error": "carga do ligante inválida"}), 400
    texto = pdb_file.read().decode("utf-8", errors="replace")
    try:
        r = estrutura2d.desenhar(texto, codigo, carga)
    except estrutura2d.ErroQuimica as e:
        return jsonify({"error": str(e)}), 422
    return jsonify({k: r[k] for k in ("svg", "smiles", "formula", "atomos", "carga", "aviso")})


@app.get("/api/jobs/<job_id>/ligante-2d")
def api_job_ligante_2d(job_id):
    """Desenho 2D do ligante do job (gravado na criacao). 404 se o job nao tem ligante."""
    caminho = os.path.join(rep_dir(job_id, 1), "ligante_2d.json")
    if not os.path.exists(caminho):
        return jsonify({"error": "sem estrutura 2D para este job"}), 404
    with open(caminho, encoding="utf-8") as fp:
        return jsonify(json.load(fp))


@app.get("/")
def index():
    return send_from_directory(app.static_folder, "index.html")


# ----------------------------- Rotas: API ---------------------------------------
@app.get("/api/jobs")
def api_list_jobs():
    return jsonify([job_summary(j) for j in list_jobs()])


@app.get("/api/jobs/<job_id>")
def api_job_detail(job_id):
    try:
        job = load_job(job_id)
    except (OSError, json.JSONDecodeError):
        abort(404)
    return jsonify(job_summary(job))


@app.post("/api/jobs")
def api_create_job():
    form = request.form
    job_id = datetime.now(timezone.utc).strftime("%Y%m%d_%H%M%S") + "_" + uuid.uuid4().hex[:6]
    jdir = job_dir(job_id)
    os.makedirs(jdir)

    pdb_file = request.files.get("pdb_file")
    pdb_code = (form.get("pdb_code") or "").strip().upper()
    protein_label = None
    protein_path = os.path.join(jdir, "protein.pdb")
    if pdb_file and pdb_file.filename:
        pdb_file.save(protein_path)
        protein_label = pdb_file.filename
    elif pdb_code:
        resp = requests.get(f"https://files.rcsb.org/download/{pdb_code}.pdb", timeout=30)
        if resp.status_code != 200 or not resp.text.strip():
            shutil.rmtree(jdir, ignore_errors=True)
            return jsonify({"error": f"nao foi possivel baixar o PDB '{pdb_code}' do RCSB"}), 400
        with open(protein_path, "w", encoding="utf-8") as f:
            f.write(resp.text)
        protein_label = pdb_code
    else:
        shutil.rmtree(jdir, ignore_errors=True)
        return jsonify({"error": "envie um arquivo .pdb ou um codigo PDB (ex. 3HTB)"}), 400

    replicas = max(1, min(5, int(form.get("replicas", 1))))
    ligand = (form.get("ligand") or "").strip().upper()

    # Ligante em arquivo à parte: entra no PDB da proteína como HETATM e o resto
    # do fluxo é o do PDB único (ver ligante.py).
    lig_file = request.files.get("ligand_file")
    if lig_file and lig_file.filename:
        if (form.get("mode") or "auto") in ("protein-protein", "apo"):
            shutil.rmtree(jdir, ignore_errors=True)
            return jsonify({"error": "um arquivo de ligante só vale nos modos automático ou proteína-ligante"}), 400
        try:
            with open(protein_path, encoding="utf-8", errors="replace") as fp:
                texto_prot = fp.read()
            combinado, info_lig = ligante.combinar(
                texto_prot, lig_file.read().decode("utf-8", errors="replace"), lig_file.filename,
                ligand or "LIG", form.get("ligand_model") or 1)
        except ValueError as e:
            shutil.rmtree(jdir, ignore_errors=True)
            return jsonify({"error": f"ligante: {e}"}), 400
        with open(protein_path, "w", encoding="utf-8") as fp:
            fp.write(combinado)
        ligand = info_lig["codigo"]
        protein_label = f"{protein_label} + {ligand}"
        if len(info_lig["modelos"]) > 1:
            protein_label += f" (pose {info_lig['modelo']})"   # quem olha a lista vê qual conformação

    def f(key, cast, default):
        v = form.get(key)
        return cast(v) if v not in (None, "") else default

    modo = f("mode", str, DEFAULT_PARAMS["mode"])
    if modo not in ("auto", "ligand", "protein-protein", "apo"):
        shutil.rmtree(jdir, ignore_errors=True)
        return jsonify({"error": f"modo de interacao invalido: {modo}"}), 400
    ensemble = f("ensemble", str, DEFAULT_PARAMS["ensemble"])
    if ensemble not in ("nvt", "npt"):
        shutil.rmtree(jdir, ignore_errors=True)
        return jsonify({"error": f"ensemble invalido: {ensemble}"}), 400
    armazenamento = f("storage", str, DEFAULT_PARAMS["storage"])
    if armazenamento not in ("enxuto", "completo"):
        shutil.rmtree(jdir, ignore_errors=True)
        return jsonify({"error": f"armazenamento invalido: {armazenamento}"}), 400
    ff_escolhido = f("ff", str, DEFAULT_PARAMS["ff"])
    if ff_escolhido.startswith("charmm36") and modo == "ligand":
        shutil.rmtree(jdir, ignore_errors=True)
        return jsonify({"error": "CHARMM36 nao aceita ligante neste pipeline (o ligante usa GAFF2, do AMBER). Use proteina-proteina ou apo."}), 400
    chains = ",".join(c.strip() for c in (form.get("chains") or "").split(",") if c.strip())
    if modo == "ligand" or modo == "auto":
        ligand_usado = ligand
    else:
        ligand_usado = ""
    if modo == "protein-protein" and chains and len(chains.split(",")) != 2:
        shutil.rmtree(jdir, ignore_errors=True)
        return jsonify({"error": "protein-protein exige exatamente 2 cadeias (ex.: A,B)"}), 400

    params = {
        "ff": f("ff", str, DEFAULT_PARAMS["ff"]),
        "water": f("water", str, DEFAULT_PARAMS["water"]),
        "box_type": f("box_type", str, DEFAULT_PARAMS["box_type"]),
        "box_dist": f("box_dist", float, DEFAULT_PARAMS["box_dist"]),
        "salt_conc": f("salt_conc", float, DEFAULT_PARAMS["salt_conc"]),
        "temp": f("temp", float, DEFAULT_PARAMS["temp"]),
        "press": f("press", float, DEFAULT_PARAMS["press"]),
        "nvt_ps": f("nvt_ps", int, DEFAULT_PARAMS["nvt_ps"]),
        "npt_ps": f("npt_ps", int, DEFAULT_PARAMS["npt_ps"]),
        "md_ns": f("md_ns", float, DEFAULT_PARAMS["md_ns"]),
        "gpu": (form.get("gpu", "on") == "on"),
        "mode": modo,
        "ensemble": ensemble,
        "storage": armazenamento,
        "chains": chains,
        "ph": f("ph", float, DEFAULT_PARAMS["ph"]),
        "add_sidechains": (form.get("add_sidechains") == "on"),
        "add_loops": (form.get("add_loops") == "on"),
        "lang": f("lang", str, DEFAULT_PARAMS["lang"]),
    }

    job = {
        "id": job_id,
        "created_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "protein_label": protein_label,
        "ligand": ligand_usado,
        "ligand_charge": f("ligand_charge", int, 0),
        "replicas": replicas,
        "seed_base": f("seed", int, 2026),
        "params": params,
    }
    save_job(job)

    for n in range(1, replicas + 1):
        os.makedirs(rep_dir(job_id, n), exist_ok=True)
        shutil.copy(protein_path, os.path.join(rep_dir(job_id, n), "protein.pdb"))
        gravar_ligante_2d(rep_dir(job_id, n), protein_path, ligand_usado, job["ligand_charge"])
        set_replica_request(job_id, n, "run")
        enqueue(job_id, n)

    return jsonify(job_summary(job)), 201


@app.post("/api/jobs/<job_id>/replicas/<int:n>/pause")
def api_pause(job_id, n):
    set_replica_request(job_id, n, "pause")
    acted = pause_replica(job_id, n)
    return jsonify({"ok": True, "signalled": acted})


@app.post("/api/jobs/<job_id>/replicas/<int:n>/cancel")
def api_cancel(job_id, n):
    """Cancela a replica de vez: tira da fila e, se estiver rodando, mata o
    container. Diferente da pausa, nao grava ponto de retomada para continuar:
    o pedido "cancel" vale ate o fim e o resume o recusa. Os arquivos ja
    gerados ficam no disco. Replica concluida nao se cancela."""
    try:
        job = load_job(job_id)
    except (OSError, json.JSONDecodeError):
        abort(404)
    if replica_status(job, n)["done"]:
        return jsonify({"error": "A replica ja foi concluida."}), 409
    set_replica_request(job_id, n, "cancel")
    parou = False
    name = container_name(job_id, n)
    if container_running(name):
        # `rm -f` envia SIGKILL: nao ha o que salvar, a execucao nao sera retomada.
        parou = docker("rm", "-f", name).returncode == 0
    return jsonify({"ok": True, "stopped": parou})


@app.post("/api/jobs/<job_id>/replicas/<int:n>/resume")
def api_resume(job_id, n):
    if get_replica_request(job_id, n) == "cancel":
        return jsonify({"error": "A replica foi cancelada e nao pode ser retomada."}), 409
    set_replica_request(job_id, n, "run")
    set_replica_exit(job_id, n, "")  # a tentativa anterior não vale mais
    set_replica_launch_error(job_id, n, "")
    enqueue(job_id, n)
    return jsonify({"ok": True})


def _safe_outdir(job_id, n):
    out = find_outdir(rep_dir(job_id, n))
    if out is None:
        abort(404)
    return out


@app.get("/api/jobs/<job_id>/replicas/<int:n>/log")
def api_log(job_id, n):
    # Cauda de pipeline.log: TODO o que o run_md.sh e os comandos do GROMACS
    # escrevem (stdout+stderr), capturado la dentro por "exec > >(tee -a
    # pipeline.log) 2>&1". E literalmente o que apareceria num terminal rodando
    # o pipeline a mao - inclusive os blocos de energia que o mdrun imprime
    # periodicamente (intervalo definido por nstlog no .mdp). Sem _safe_outdir
    # (que aborta 404): a tela comeca a sondar isto assim que abre o painel,
    # antes de "md_<nome>" existir, e so quer um "ainda sem nada" nesse caso.
    out = find_outdir(rep_dir(job_id, n))
    if out is None:
        return jsonify({"log": "", "disponivel": False})
    texto = sem_ansi(tail_text(os.path.join(out, "pipeline.log"), n=60000))
    return jsonify({"log": texto, "disponivel": True})


@app.get("/api/info")
def api_info():
    return jsonify(INFO_APP)


@app.get("/api/jobs/<job_id>/replicas/<int:n>/download")
def api_download(job_id, n):
    """Compacta TODOS os resultados da replica (entrada, trajetoria, graficos,
    relatorio, parametros) em um .zip. Os arquivos sao gravados num temporario
    dentro da pasta de dados e removidos depois do envio."""
    out = _safe_outdir(job_id, n)
    tmp_dir = os.path.join(DATA_DIR, "tmp_downloads")
    os.makedirs(tmp_dir, exist_ok=True)
    nome = f"resultados_{job_id}_replica{n}.zip"
    caminho = os.path.join(tmp_dir, f"{uuid.uuid4().hex}.zip")
    info = INFO_APP
    manifesto = [
        f"{info['nome']} v{info['versao']} ({info['ano']})",
        f"Última atualização / last update: {info['ultima_atualizacao']}",
        f"Desenvolvido por / developed by: {info['autor']}",
        f"{info['instituicao']}",
        "",
        "Conteúdo / contents: entrada (PDB, parâmetros, estrutura inicial), trajetória,",
        "gráficos (PNG), relatório (PDF e Markdown), energia de ligação e logs.",
    ]
    with zipfile.ZipFile(caminho, "w", zipfile.ZIP_DEFLATED, compresslevel=6) as z:
        z.writestr("LEIA-ME_README.txt", "\n".join(manifesto) + "\n")
        jobfile = os.path.join(job_dir(job_id), "job.json")
        if os.path.isfile(jobfile):
            z.write(jobfile, "entrada/job.json")
        pdb_entrada = os.path.join(job_dir(job_id), "protein.pdb")
        if os.path.isfile(pdb_entrada):
            z.write(pdb_entrada, "entrada/protein_entrada.pdb")
        for raiz_dir, _dirs, arquivos in os.walk(out):
            for arq in arquivos:
                if arq.endswith((".tmp", ".lock")):
                    continue
                completo = os.path.join(raiz_dir, arq)
                rel = os.path.relpath(completo, out).replace(os.sep, "/")
                z.write(completo, f"resultados/{rel}")

    @after_this_request
    def _limpar(resposta):
        try:
            os.remove(caminho)
        except OSError:
            pass
        return resposta

    return send_file(caminho, as_attachment=True, download_name=nome)


@app.get("/api/jobs/<job_id>/replicas/<int:n>/report")
def api_report(job_id, n):
    out = _safe_outdir(job_id, n)
    path = os.path.join(out, "relatorio_analise.md")
    if not os.path.isfile(path):
        return jsonify({"html": "<p><em>Relatorio ainda nao disponivel.</em></p>"})
    with open(path, encoding="utf-8") as f:
        text = f.read()
    html = markdown.markdown(text, extensions=["tables"])
    return jsonify({"html": html})


@app.get("/api/jobs/<job_id>/replicas/<int:n>/images")
def api_images(job_id, n):
    out = _safe_outdir(job_id, n)
    adir = os.path.join(out, "analise")
    imgs = []
    if os.path.isdir(adir):
        imgs = sorted(fn for fn in os.listdir(adir) if fn.endswith(".png"))
    structure = None
    for cand in ("complexo_final.pdb", "proteina_final.pdb"):
        if os.path.isfile(os.path.join(out, cand)):
            structure = cand
            break
    trajetoria = os.path.isfile(os.path.join(out, "trajetoria_visual.pdb"))
    estrutura_inicial = os.path.isfile(os.path.join(out, "estrutura_inicial.pdb"))
    # Sistema preparado (caixa, agua e ions): existe depois da etapa "caixa".
    sistema_preparado = os.path.isfile(os.path.join(out, "solv_ions.gro"))
    traj_dt_ps = None
    try:
        with open(os.path.join(out, "parametros_execucao.txt"), encoding="utf-8") as f:
            m = re.search(r"TRAJ_DT_PS\s*=\s*([\d.]+)", f.read())
            traj_dt_ps = float(m.group(1)) if m else None
    except OSError:
        pass
    mmpbsa_text = None
    mmpbsa_path = os.path.join(out, "mmpbsa", "FINAL_RESULTS_MMPBSA.dat")
    if os.path.isfile(mmpbsa_path):
        with open(mmpbsa_path, encoding="utf-8", errors="replace") as f:
            mmpbsa_text = f.read()
    pdf = os.path.isfile(os.path.join(out, "relatorio_analise.pdf"))
    return jsonify({"images": imgs, "structure": structure, "trajetoria": trajetoria,
                     "estrutura_inicial": estrutura_inicial, "traj_dt_ps": traj_dt_ps,
                     "sistema_preparado": sistema_preparado,
                     "mmpbsa_text": mmpbsa_text, "pdf": pdf})


@app.get("/api/jobs/<job_id>/replicas/<int:n>/system")
def api_system(job_id, n):
    """Sistema preparado (proteina, ligante, caixa, agua e ions) em PDB com CRYST1.

    E o solv_ions.gro convertido: o visualizador desenha a caixa triclinica
    (dodecaedro) certa so a partir do CRYST1. Ver gro.py.
    """
    out = _safe_outdir(job_id, n)
    caminho = os.path.join(out, "solv_ions.gro")
    if not os.path.isfile(caminho):
        abort(404)
    try:
        with open(caminho, encoding="utf-8", errors="replace") as f:
            pdb = gro_para_pdb(f.read())
    except ValueError as exc:
        return jsonify({"error": f"Nao foi possivel ler o sistema preparado: {exc}"}), 422
    resposta = Response(pdb, mimetype="chemical/x-pdb")
    resposta.headers["Cache-Control"] = "private, max-age=300"   # o arquivo nao muda depois da etapa
    return resposta


@app.get("/api/jobs/<job_id>/replicas/<int:n>/file/<path:name>")
def api_file(job_id, n, name):
    out = _safe_outdir(job_id, n)
    if "/" in name or "\\" in name or ".." in name:
        candidates = [os.path.join(out, "analise", os.path.basename(name)),
                      os.path.join(out, "mmpbsa", os.path.basename(name)),
                      os.path.join(out, "analises_extra", os.path.basename(name))]
    else:
        candidates = [os.path.join(out, "analise", name), os.path.join(out, name),
                      os.path.join(out, "mmpbsa", name), os.path.join(out, "analises_extra", name)]
    for c in candidates:
        rp = os.path.realpath(c)
        if rp.startswith(os.path.realpath(out)) and os.path.isfile(rp):
            return send_file(rp)
    abort(404)


# ----------------------------- Analises extras --------------------------------
# Analises adicionais (MDAnalysis) que a pessoa marca DEPOIS que a simulacao
# terminou. O relatorio automatico ficou so com o essencial e o MM-GBSA; o resto
# roda sob demanda, num contêiner da MESMA imagem do motor (que tem o conda e o
# MDAnalysis), sobre a trajetoria pronta. Sem GPU: o nome do contêiner NAO
# comeca com "mdweb_", senao any_simulation_running() o contaria como simulacao
# e seguraria a fila.
EXTRAS_PY = "/opt/conda/bin/python3"
EXTRAS_SCRIPT = "/usr/local/bin/analises_extra.py"
_catalogo_extras = {"chave": None, "dados": None}
_lock_catalogo = threading.Lock()


def extras_container(job_id, n):
    return f"mdextra_{job_id}_r{n}"


def catalogo_extras():
    """Catalogo de analises, lido do proprio script da imagem do motor (uma
    unica fonte; nao ha copia no painel para divergir). Fica em memoria."""
    chave = (GROMACS_IMAGE, INFO_APP.get("versao"))
    with _lock_catalogo:
        if _catalogo_extras["chave"] == chave and _catalogo_extras["dados"]:
            return _catalogo_extras["dados"]
    r = docker("run", "--rm", "--entrypoint", EXTRAS_PY, GROMACS_IMAGE, EXTRAS_SCRIPT, "--catalogo")
    if r.returncode != 0:
        raise RuntimeError(explicar_falha_de_lancamento((r.stderr or "") + (r.stdout or "")))
    try:
        dados = json.loads(r.stdout)
    except json.JSONDecodeError:
        raise RuntimeError("A imagem do motor não trouxe o catálogo de análises: reconstrua com "
                           f"docker build -t {GROMACS_IMAGE} .")
    with _lock_catalogo:
        _catalogo_extras.update(chave=chave, dados=dados)
    return dados


def _estado_extras(out, rodando):
    """estado.json das analises extras. Se o contêiner morreu no meio (reinicio,
    falta de memoria), o que ficou como pendente/executando vira erro EXPLICITO
    na resposta, em vez de girar para sempre."""
    caminho = os.path.join(out, "analises_extra", "estado.json")
    try:
        with open(caminho, encoding="utf-8") as f:
            est = json.load(f)
    except (OSError, json.JSONDecodeError):
        return None
    if not rodando:
        for dados in est.get("analises", {}).values():
            if dados.get("estado") in ("pendente", "executando"):
                dados["estado"] = "erro"
                dados["mensagem"] = "Interrompida antes de terminar (o contêiner parou). Peça de novo."
    return est


def _aplicabilidade(job, out, entrada):
    """O que o painel consegue saber sem abrir a trajetoria. O que depende do
    numero de cadeias o proprio script decide e marca como 'pulada'."""
    requer = entrada.get("requer")
    if requer == "ligante" and not job.get("ligand"):
        return False, "Precisa de um ligante."
    if requer == "energia" and not os.path.isfile(os.path.join(out, "mmpbsa", "grupos.json")):
        return False, "Esta simulação não tem MM-GBSA (sem ligante e sem complexo de duas cadeias)."
    return True, ""


@app.get("/api/jobs/<job_id>/replicas/<int:n>/extras")
def api_extras(job_id, n):
    out = _safe_outdir(job_id, n)
    try:
        job = load_job(job_id)
    except (OSError, json.JSONDecodeError):
        abort(404)
    pronta = replica_status(job, n)["done"]
    try:
        cat = catalogo_extras() if pronta else None
    except RuntimeError as exc:
        return jsonify({"error": str(exc)}), 503
    rodando = container_running(extras_container(job_id, n))
    analises = []
    for a in (cat or {}).get("analises", []):
        ok, motivo = _aplicabilidade(job, out, a)
        analises.append(dict(a, aplicavel=ok, motivo=motivo))
    return jsonify({
        "pronta": pronta, "rodando": rodando,
        "catalogo": {"grupos": (cat or {}).get("grupos", {}), "analises": analises},
        "estado": _estado_extras(out, rodando),
        "relatorio_pdf": os.path.isfile(os.path.join(out, "relatorio_extras.pdf")),
        "relatorio_md": os.path.isfile(os.path.join(out, "relatorio_extras.md")),
    })


@app.post("/api/jobs/<job_id>/replicas/<int:n>/extras")
def api_extras_rodar(job_id, n):
    out = _safe_outdir(job_id, n)
    try:
        job = load_job(job_id)
    except (OSError, json.JSONDecodeError):
        abort(404)
    if not replica_status(job, n)["done"]:
        return jsonify({"error": "A simulação ainda não terminou: as análises adicionais usam a trajetória pronta."}), 409
    corpo = request.get_json(silent=True) or {}
    pedidas = corpo.get("analises")
    if not isinstance(pedidas, list) or not pedidas or not all(isinstance(x, str) for x in pedidas):
        return jsonify({"error": "Marque ao menos uma análise."}), 400
    try:
        validas = {a["id"] for a in catalogo_extras().get("analises", [])}
    except RuntimeError as exc:
        return jsonify({"error": str(exc)}), 503
    desconhecidas = [x for x in pedidas if x not in validas]
    if desconhecidas:
        return jsonify({"error": "Análise desconhecida: " + ", ".join(desconhecidas[:3])}), 400
    nome = extras_container(job_id, n)
    if container_running(nome):
        return jsonify({"error": "Já há análises rodando para esta réplica. Espere terminarem ou cancele."}), 409
    try:
        max_q = int(corpo.get("max_quadros") or 400)
    except (TypeError, ValueError):
        max_q = 400
    max_q = max(50, min(2000, max_q))
    idioma = corpo.get("lang") if corpo.get("lang") in ("en", "pt") else job["params"].get("lang", "en")
    cmd = ["run", "-d", "--rm", "--name", nome, "--entrypoint", EXTRAS_PY]
    if HOST_UID and HOST_GID:
        cmd += ["--user", f"{HOST_UID}:{HOST_GID}"]
    cmd += ["-v", f"{rep_host_dir(job_id, n)}:/work", "-e", "MPLBACKEND=Agg", "-e", "HOME=/tmp",
            GROMACS_IMAGE, EXTRAS_SCRIPT, "--raiz", f"/work/{os.path.basename(out)}",
            "--analises", ",".join(dict.fromkeys(pedidas)), "--idioma", idioma,
            "--max-quadros", str(max_q)]
    if job.get("ligand"):
        cmd += ["--ligante", job["ligand"]]
    r = docker(*cmd)
    if r.returncode != 0:
        return jsonify({"error": explicar_falha_de_lancamento((r.stderr or "") + (r.stdout or ""))}), 502
    return jsonify({"ok": True, "container": nome}), 202


@app.post("/api/jobs/<job_id>/replicas/<int:n>/extras/cancel")
def api_extras_cancelar(job_id, n):
    _safe_outdir(job_id, n)
    nome = extras_container(job_id, n)
    parou = container_running(nome) and docker("rm", "-f", nome).returncode == 0
    return jsonify({"ok": True, "stopped": parou})


@app.get("/api/jobs/<job_id>/compare")
def api_compare(job_id):
    job = load_job(job_id)
    metrics = ["rmsd_backbone.xvg", "raio_de_giro.xvg", "rmsd_ligante.xvg",
               "sasa_total.xvg", "sasa_ligante.xvg"]
    out = {}
    for metric in metrics:
        series = {}
        for n in range(1, job["replicas"] + 1):
            rdir = rep_dir(job_id, n)
            outdir = find_outdir(rdir)
            if not outdir:
                continue
            data = read_xvg(os.path.join(outdir, "analise", metric))
            if data:
                series[f"replica {n}"] = data
        if series:
            out[metric] = series
    return jsonify(out)


# Marca gravada no volume de dados: a limpeza abaixo roda uma vez por volume.
MARCA_LIMPEZA_INICIAL = os.path.join(DATA_DIR, ".limpeza_inicial_feita")


def limpeza_inicial():
    """Na primeira subida de um volume de dados novo, apaga qualquer simulação
    (e contêiner de simulação) que já exista: são restos de teste, de quando o
    ambiente era montado e experimentado antes de ir para uso.

    Só roda com ``MDEEP_LIMPEZA_INICIAL=1``, variável que não é definida por
    padrão: sem ela o painel nunca apaga nada. A marca no volume
    impede que uma reinicialização apague simulações de verdade.

    Devolve quantas simulações foram removidas.
    """
    if os.environ.get("MDEEP_LIMPEZA_INICIAL", "") != "1" or os.path.exists(MARCA_LIMPEZA_INICIAL):
        return 0
    removidas = 0
    try:
        r = docker("ps", "-aq", "--filter", "name=mdweb_")
        if r.returncode == 0:
            for cid in r.stdout.split():
                docker("rm", "-f", cid)
    except OSError:
        pass                              # sem docker no PATH: não há contêiner a tirar
    if os.path.isdir(JOBS_DIR):
        for nome in os.listdir(JOBS_DIR):
            caminho = os.path.join(JOBS_DIR, nome)
            if os.path.isdir(caminho):
                shutil.rmtree(caminho, ignore_errors=True)
                removidas += 1
    os.makedirs(DATA_DIR, exist_ok=True)
    with open(MARCA_LIMPEZA_INICIAL, "w", encoding="utf-8") as f:
        f.write(datetime.now(timezone.utc).isoformat(timespec="seconds") + "\n")
    print(f"[limpeza inicial] {removidas} simulação(ões) de teste removida(s).", flush=True)
    return removidas


def recuperar_interrompidas():
    """Recoloca na fila as réplicas que um reinício deixou órfãs.

    A fila do worker vive em memória: reiniciar o painel (ou o computador, ou
    o Docker) a esvaziava, e toda réplica que estava na fila, ou cujo contêiner
    morreu junto, ficava parada para sempre sem ninguém a relançar. Aqui se
    relança só o que pediu "run", não terminou, não falhou (sem código de saída
    nem erro de lançamento) e não tem contêiner vivo. O que falhou de verdade
    NÃO é relançado sozinho (rodaria em ciclo): fica "Falhou" até a pessoa
    clicar em continuar. O mdrun retoma do checkpoint, então nada se refaz.

    Desligável com MDEEP_RETOMAR_AO_INICIAR=0. Devolve quantas voltaram à fila.
    """
    if os.environ.get("MDEEP_RETOMAR_AO_INICIAR", "1") != "1" or not os.path.isdir(JOBS_DIR):
        return 0
    pendentes = []
    for nome in os.listdir(JOBS_DIR):
        try:
            job = load_job(nome)
        except (OSError, json.JSONDecodeError):
            continue
        for n in range(1, int(job.get("replicas") or 1) + 1):
            if get_replica_request(nome, n) != "run":
                continue
            if get_replica_exit(nome, n) != "" or get_replica_launch_error(nome, n):
                continue
            try:
                if container_running(container_name(nome, n)) or _estado_replica(job, n)["done"]:
                    continue
            except OSError:
                continue
            pendentes.append((job.get("created_at") or "", nome, n))
    for _criado, nome, n in sorted(pendentes):        # a mais antiga primeiro
        enqueue(nome, n)
    if pendentes:
        print(f"[recuperação] {len(pendentes)} réplica(s) interrompida(s) voltaram à fila.", flush=True)
    return len(pendentes)


if __name__ == "__main__":
    from waitress import serve
    limpeza_inicial()
    recuperar_interrompidas()
    print(f"Servindo em http://0.0.0.0:{PORT}", flush=True)
    serve(app, host="0.0.0.0", port=PORT)
