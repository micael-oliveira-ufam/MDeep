#!/usr/bin/env bash
# =============================================================================
# executar_md.sh - Constroi a imagem Docker e roda a dinamica molecular
#
# Uso:
#   ./executar_md.sh [DIRETORIO_COM_O_PDB]
#
# Se o diretorio nao for informado, usa o diretorio atual. O .pdb e detectado
# automaticamente (se houver mais de um, informe PDB=arquivo.pdb).
#
# Exemplos:
#   ./executar_md.sh                                # .pdb do diretorio atual, 1 ns
#   MD_NS=10 ./executar_md.sh ~/simulacoes/lisozima # 10 ns
#   PDB=1aki.pdb TEMP=310 NT=8 ./executar_md.sh .
#   RECONSTRUIR=1 ./executar_md.sh                  # forca o rebuild da imagem
#
# Variaveis aceitas (padroes entre parenteses):
#   PDB, FF (amber99sb-ildn), WATER (tip3p), BOX_TYPE (dodecahedron),
#   BOX_DIST (1.0 nm), SALT_CONC (0.15 M), TEMP (300 K), PRESS (1.0 bar),
#   NVT_PS (100), NPT_PS (100), MD_NS (1), SEED (2026), NT (0 = automatico),
#   GPU (1 = usa a GPU via --gpus all; 0 = forca CPU), KEEP_HETATM (0),
#   LIGAND (vazio = autodeteccao de um HETATM que nao seja agua/ion/aditivo;
#           defina o codigo de 3 letras do ligante, ex. LIGAND=JZ4, para
#           escolher manualmente ou desambiguar), LIGAND_CHARGE (0 = carga
#           liquida formal do ligante), OUTDIR (md_<nome do pdb>),
#   ARMAZENAMENTO (enxuto = guarda proteina+ligante a cada 10 ps e sistema
#           completo a cada 100 ps; completo = mantem md.xtc inteiro),
#   INTERVALO_PROGRESSO (60 s, frequencia do progresso no console),
#   ANALISE_NP (numero de processos das analises automaticas; padrao: todos)
#
# Requer GPU NVIDIA + driver + NVIDIA Container Toolkit no host para GPU=1.
# =============================================================================
set -euo pipefail

IMAGEM="${IMAGEM:-gromacs-md:2025.5-gpu}"
if [ -z "${GPU:-}" ]; then
    # Detecta a GPU NVIDIA no host: sem ela (macOS, maquinas sem placa), roda em CPU
    if command -v nvidia-smi >/dev/null 2>&1 && nvidia-smi -L >/dev/null 2>&1; then GPU=1; else GPU=0; fi
fi
DIR_SCRIPT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DIR_TRABALHO="$(cd "${1:-.}" && pwd)"

command -v docker >/dev/null 2>&1 || { echo "ERRO: Docker nao encontrado no PATH." >&2; exit 1; }
docker info >/dev/null 2>&1       || { echo "ERRO: o daemon do Docker nao esta em execucao (ou falta permissao)." >&2; exit 1; }

# Constroi a imagem se ainda nao existir (ou se RECONSTRUIR=1)
if [ "${RECONSTRUIR:-0}" = "1" ] || ! docker image inspect "$IMAGEM" >/dev/null 2>&1; then
    echo ">> Construindo a imagem $IMAGEM ..."
    docker build -t "$IMAGEM" "$DIR_SCRIPT"
fi

# Repassa ao container apenas as variaveis que estiverem definidas no host
ENV_ARGS=(-e "GPU=$GPU")
for v in PDB FF WATER BOX_TYPE BOX_DIST SALT_CONC TEMP PRESS NVT_PS NPT_PS MD_NS SEED NT KEEP_HETATM LIGAND LIGAND_CHARGE OUTDIR ARMAZENAMENTO INTERVALO_PROGRESSO ANALISE_NP; do
    if [ -n "${!v:-}" ]; then ENV_ARGS+=(-e "$v=${!v}"); fi
done

GPU_ARGS=()
if [ "$GPU" = "1" ]; then
    command -v nvidia-smi >/dev/null 2>&1 || echo "AVISO: nvidia-smi nao encontrado no host; a GPU pode nao estar disponivel." >&2
    GPU_ARGS=(--gpus all)
fi

echo ">> Diretorio de trabalho: $DIR_TRABALHO"
# --user: os arquivos gerados ficam com o dono do usuario atual, nao com root
docker run --rm \
    --user "$(id -u):$(id -g)" \
    "${GPU_ARGS[@]+"${GPU_ARGS[@]}"}" \
    -v "$DIR_TRABALHO":/work \
    ${ENV_ARGS[@]+"${ENV_ARGS[@]}"} \
    "$IMAGEM"
