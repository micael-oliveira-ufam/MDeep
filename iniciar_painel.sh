#!/usr/bin/env bash
# =============================================================================
# iniciar_painel.sh - Constroi (se preciso) e sobe o painel web da dinamica
# molecular em http://localhost:8787
#
# Uso:
#   ./iniciar_painel.sh                   # usa a porta 8787
#   ./iniciar_painel.sh --porta=9000      # outra porta
#   ./iniciar_painel.sh --reconstruir     # forca rebuild das imagens
#
# Requisitos: Docker instalado e rodando (Docker Desktop no Windows/WSL ou o
# daemon nativo no Linux/Mac). As imagens gromacs-md e gromacs-webapp sao
# construidas automaticamente aqui, se ainda nao existirem.
#
# Equivalente ao iniciar_painel.ps1, para quem roda este projeto fora do
# PowerShell (Linux, WSL, macOS).
# =============================================================================
set -euo pipefail

PORTA=8787
RECONSTRUIR=0
for arg in "$@"; do
    case "$arg" in
        --porta=*) PORTA="${arg#--porta=}" ;;
        --reconstruir) RECONSTRUIR=1 ;;
        *) echo "Argumento desconhecido: $arg" >&2; exit 2 ;;
    esac
done

RAIZ="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
IMAGEM_GROMACS="gromacs-md:2025.5-gpu"
IMAGEM_WEBAPP="gromacs-webapp:latest"

command -v docker >/dev/null 2>&1 || { echo "ERRO: Docker nao encontrado no PATH. Instale/abra o Docker primeiro." >&2; exit 1; }
docker info >/dev/null 2>&1       || { echo "ERRO: o daemon do Docker nao esta em execucao (ou falta permissao)." >&2; exit 1; }

if [ "$RECONSTRUIR" = "1" ] || ! docker image inspect "$IMAGEM_GROMACS" >/dev/null 2>&1; then
    echo ">> Construindo a imagem $IMAGEM_GROMACS (pode demorar na primeira vez)..."
    docker build -t "$IMAGEM_GROMACS" "$RAIZ"
fi

if [ "$RECONSTRUIR" = "1" ] || ! docker image inspect "$IMAGEM_WEBAPP" >/dev/null 2>&1; then
    echo ">> Construindo a imagem $IMAGEM_WEBAPP..."
    docker build -t "$IMAGEM_WEBAPP" "$RAIZ/webapp"
fi

docker rm -f gromacs-webapp >/dev/null 2>&1 || true

# GPU NVIDIA no host? Sem ela (macOS, maquinas sem placa) as simulacoes rodam em
# CPU; o servidor so passa --gpus all quando HOST_GPU=1.
if command -v nvidia-smi >/dev/null 2>&1 && nvidia-smi -L >/dev/null 2>&1; then
    HOST_GPU=1
else
    HOST_GPU=0
fi

# Linux: painel e simulacoes rodam com o usuario de quem executou o script, para
# os arquivos em web_jobs nao ficarem com dono root. Grupo do socket do docker
# para o usuario conseguir falar com o daemon. No macOS o Docker Desktop cuida
# das permissoes dos bind mounts, entao nada e acrescentado.
EXTRA_ARGS=()
if [ "$(uname -s)" = "Linux" ]; then
    EXTRA_ARGS+=(-e "HOST_UID=$(id -u)" -e "HOST_GID=$(id -g)" --user "$(id -u):$(id -g)")
    GID_DOCKER="$(stat -c '%g' /var/run/docker.sock 2>/dev/null || true)"
    if [ -n "$GID_DOCKER" ]; then EXTRA_ARGS+=(--group-add "$GID_DOCKER"); fi
fi

echo ">> Subindo o painel em http://localhost:$PORTA ..."
# HOST_PROJECT_DIR vai em formato POSIX (este script roda num host Linux/Mac
# ou dentro do WSL); server.py detecta o separador pelo conteudo do caminho
# (ver rep_host_dir em webapp/server.py) para tambem aceitar o formato
# Windows que o iniciar_painel.ps1 passa.
docker run -d --name gromacs-webapp -p "${PORTA}:8787" \
    -v /var/run/docker.sock:/var/run/docker.sock \
    -v "${RAIZ}:/data" \
    -e HOST_PROJECT_DIR="$RAIZ" \
    -e DATA_DIR=/data \
    -e GROMACS_IMAGE="$IMAGEM_GROMACS" \
    -e HOST_GPU="$HOST_GPU" \
    ${EXTRA_ARGS[@]+"${EXTRA_ARGS[@]}"} \
    "$IMAGEM_WEBAPP" >/dev/null

sleep 2
echo
echo "Painel pronto: http://localhost:$PORTA"
echo "(para parar: docker stop gromacs-webapp)"
