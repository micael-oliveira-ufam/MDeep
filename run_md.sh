#!/usr/bin/env bash
# =============================================================================
# run_md.sh - Pipeline automatizado de dinamica molecular no GROMACS
#
# Executado DENTRO do container (e o ENTRYPOINT da imagem). Etapas:
#   0. Limpeza do PDB            5. Equilibracao NVT (restricao de posicao)
#   1. Topologia (pdb2gmx)       6. Equilibracao NPT (restricao de posicao)
#   1b. Ligante (opcional)       7. Producao (sem restricao)
#   2. Caixa (editconf)          8. Analises (RMSD, RMSF, Rg, SASA, pontes de H)
#   3. Solvatacao (solvate)
#   4. Ions (genion) + minimizacao de energia
#
# Todos os parametros sao controlados por variaveis de ambiente (ver abaixo).
#
# Ligante (farmaco) co-cristalizado: se o .pdb contiver um HETATM que nao seja
# agua/ion/aditivo comum de cristalizacao, ele e detectado automaticamente (ou
# definido via LIGAND=<codigo de 3 letras, ex. JZ4>) e parametrizado com
# GAFF2 + cargas AM1-BCC (AmberTools/antechamber via acpype), depois inserido
# na topologia e nas coordenadas do sistema antes da solvatacao. O ligante
# fica restrito (POSRES) junto com a proteina durante NVT/NPT e acoplado ao
# mesmo grupo de temperatura (Protein_LIG) na producao.
#
# Limitacao: o sistema deve ser PROTEINA (+ no maximo 1 ligante) com residuos
# padrao. Cofatores metalicos, multiplas copias do ligante ou residuos
# modificados nao sao tratados automaticamente (os demais HETATM, alem do
# ligante escolhido, continuam sendo removidos por padrao - ver KEEP_HETATM).
# =============================================================================
set -euo pipefail

# Disponibiliza o gmx/libs instalados em /usr/local/gromacs (build com CUDA).
# GMXRC referencia variaveis internas nao definidas antes do uso; desativa
# "set -u" apenas durante o source para nao quebrar com "unbound variable".
if [ -f /usr/local/gromacs/bin/GMXRC ]; then
    set +u
    . /usr/local/gromacs/bin/GMXRC
    set -u
fi

# ----------------------------- Parametros ------------------------------------
PDB="${PDB:-}"                        # nome do .pdb (vazio = detecta o unico .pdb do diretorio)
FF="${FF:-amber99sb-ildn}"            # campo de forca (nome aceito por pdb2gmx -ff)
WATER="${WATER:-tip3p}"               # modelo de agua (pdb2gmx -water)
BOX_TYPE="${BOX_TYPE:-dodecahedron}"  # tipo de caixa (editconf -bt)
BOX_DIST="${BOX_DIST:-1.0}"           # distancia minima soluto-borda (nm)
SALT_CONC="${SALT_CONC:-0.15}"        # concentracao de NaCl (mol/L), alem da neutralizacao
TEMP="${TEMP:-300}"                   # temperatura (K)
PRESS="${PRESS:-1.0}"                 # pressao (bar)
NVT_PS="${NVT_PS:-100}"               # duracao da equilibracao NVT (ps, inteiro)
NPT_PS="${NPT_PS:-100}"               # duracao da equilibracao NPT (ps, inteiro)
MD_NS="${MD_NS:-1}"                   # duracao da producao (ns, aceita decimal)
SEED="${SEED:-2026}"                  # semente (genion, velocidades iniciais, termostato)
NT="${NT:-0}"                         # threads do mdrun (0 = automatico)
GPU="${GPU:-1}"                       # 1 = descarrega non-bonded/PME/bonded para a GPU
KEEP_HETATM="${KEEP_HETATM:-0}"       # 1 = manter HETATM que nao sejam o ligante (ver acima)
LIGAND="${LIGAND:-}"                  # codigo de residuo (3 letras) do ligante; vazio = autodeteccao
LIGAND_CHARGE="${LIGAND_CHARGE:-0}"   # carga liquida formal do ligante (inteiro)
OUTDIR="${OUTDIR:-}"                  # diretorio de saida (vazio = md_<nome do pdb>)
MODE="${MODE:-auto}"                  # auto | ligand | protein-protein | apo (ver README)
ENSEMBLE="${ENSEMBLE:-npt}"           # ensemble da producao: npt (pressao constante) | nvt
CHAINS="${CHAINS:-}"                  # cadeias a manter, separadas por virgula (vazio = todas; '-' = cadeia sem ID)
PH="${PH:-7.0}"                       # pH para atribuir protonacao (Modeller/OpenMM)
ADD_SIDECHAINS="${ADD_SIDECHAINS:-1}" # 1 = completar atomos pesados faltantes em residuos existentes
ADD_LOOPS="${ADD_LOOPS:-0}"           # 1 = modelar loops/residuos inteiros ausentes (experimental)
REPORT_LANG="${REPORT_LANG:-en}"      # idioma do relatorio PDF: en | pt

DT=0.002                              # passo de integracao (ps)
ACPYPE=/opt/conda/bin/acpype          # AmberTools/acpype (parametrizacao do ligante)

# ----------------------------- Utilitarios -----------------------------------
msg()  { printf '\n[%s] %s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "$*"; }

# Progresso no console (3.80.2). Sem terminal, o mdrun so imprime o desempenho no fim da etapa; este
# monitor le o md.log (um registro a cada nstlog passos) e escreve uma linha por minuto:
# passo, tempo simulado, percentual, ns/dia e tempo restante. INTERVALO_PROGRESSO muda a frequencia.
monitorar_dinamica() {   # $1 nome (nvt|npt|md)   $2 passos totais
    local nome="$1" passos="$2" intervalo="${INTERVALO_PROGRESSO:-60}"
    local total_ns ultimo_passo="" ultimo_ns="" ultimo_seg="" ritmo="calculando" eta="--" aviso=0
    local linha passo tps agora ns pct
    set +e   # o monitor nao pode morrer por um registro ainda ausente: a etapa e o mdrun, nao ele
    total_ns=$(awk -v n="$passos" -v dt="$DT" 'BEGIN { printf "%.3f", n * dt / 1000 }')
    while true; do
        sleep "$intervalo"
        linha=$(tail -n 4000 "$nome.log" 2>/dev/null \
                | awk '/^ *Step +Time *$/ { getline; s = $1; t = $2 } END { if (s != "") print s, t }')
        if [ -z "$linha" ]; then
            if [ "$aviso" = 0 ]; then msg "[$nome] aguardando o primeiro registro de energia (md.log)"; aviso=1; fi
            continue
        fi
        passo=$(echo "$linha" | awk '{print $1}')
        tps=$(echo "$linha" | awk '{print $2}')
        agora=$(date +%s)
        ns=$(awk -v t="$tps" 'BEGIN { printf "%.3f", t / 1000 }')
        pct=$(awk -v s="$passo" -v n="$passos" 'BEGIN { printf "%.1f", (n > 0 ? 100 * s / n : 0) }')
        if [ "$passo" != "$ultimo_passo" ]; then
            # ritmo medido entre dois registros distintos (o md.log so tem um a cada nstlog passos)
            if [ -n "$ultimo_seg" ] && [ "$agora" -gt "$ultimo_seg" ]; then
                ritmo=$(awk -v a="$ns" -v b="$ultimo_ns" -v w="$((agora - ultimo_seg))" \
                            'BEGIN { if (a > b) printf "%.2f", (a - b) * 86400 / w; else printf "0.00" }')
                eta=$(awk -v r="$ritmo" -v a="$ns" -v T="$total_ns" \
                          'BEGIN { if (r > 0) printf "%.1f h", (T - a) * 24 / r; else printf "--" }')
            fi
            ultimo_passo="$passo"; ultimo_ns="$ns"; ultimo_seg="$agora"
            msg "[$nome] passo $passo | $ns / $total_ns ns ($pct %) | $ritmo ns/dia | restam ~ $eta"
        else
            msg "[$nome] passo $passo | $ns / $total_ns ns ($pct %) | $ritmo ns/dia (sem registro novo) | restam ~ $eta"
        fi
    done
}

# Roda uma etapa de dinamica com o monitor de progresso ao lado. Mantem o codigo de saida do mdrun.
rodar_dinamica() {   # $1 nome   $2 passos totais   resto: argumentos do gmx mdrun
    local nome="$1" passos="$2" rc=0 mon
    shift 2
    monitorar_dinamica "$nome" "$passos" &
    mon=$!
    gmx mdrun "$@" || rc=$?
    kill "$mon" 2>/dev/null || true
    wait "$mon" 2>/dev/null || true
    return "$rc"
}

# Armazenamento da trajetoria (3.80.0):
#   enxuto    (padrao): ao final, guarda md_proteina.xtc (proteina + ligante, 10 ps, para as
#                       analises finas) e md_agua_100ps.xtc (sistema completo, 1 quadro a cada
#                       100 ps, para analises de agua e energia). Remove md.xtc e md_centralizada.xtc.
#   completo: mantem md.xtc e md_centralizada.xtc como antes (volume ~10 a 30 vezes maior).
ARMAZENAMENTO="${ARMAZENAMENTO:-enxuto}"
erro() { printf '\nERRO: %s\n' "$*" >&2; exit 1; }
gmx()  { command gmx -quiet -nobackup "$@"; }

MDRUN_OPTS=(-cpt 5)                   # checkpoint a cada 5 min (limita perda em queda de energia)
if [ "$NT" -gt 0 ] 2>/dev/null; then MDRUN_OPTS+=(-nt "$NT"); fi
if [ "$GPU" = "1" ]; then MDRUN_OPTS+=(-nb gpu -pme gpu -bonded gpu -pin on); fi
# -update gpu (3.80.1): integracao e restricoes (LINCS, ligacoes H) tambem na GPU. Sem isso a GPU
# espera a CPU a cada passo e fica com uso baixo (~70%). Muda o resultado numerico um pouco
# (ordem das somas em ponto flutuante), por isso fica registrado em parametros_execucao.txt.
# MDRUN_UPDATE_GPU=0 volta ao comportamento anterior.
MDRUN_UPDATE_GPU="${MDRUN_UPDATE_GPU:-1}"
UPD_EFETIVO=0
if [ "$GPU" = "1" ] && [ "$MDRUN_UPDATE_GPU" = "1" ]; then MDRUN_OPTS+=(-update gpu); UPD_EFETIVO=1; fi

# Mais trabalho na GPU (3.82.0). Cada item tem chave propria para desligar se algo falhar na sua placa.
#  - FFT do PME na GPU (-pmefft gpu): sem isso a FFT do PME continua na CPU, mesmo com -pme gpu.
#  - CUDA Graphs (GMX_CUDA_GRAPH=1): a GPU recebe o passo inteiro como um grafo e a CPU deixa de
#    lancar dezenas de kernels por passo. Exige -update gpu e uma GPU so; se as condicoes nao forem
#    atendidas o proprio mdrun desliga e avisa no md.log.
#  - nstlist=100 na dinamica (lista de vizinhos refeita a cada 100 passos em vez de 10): a lista e
#    refeita na CPU; o buffer de Verlet e dimensionado pelo mdrun, entao a fisica nao muda.
#  - Threads: com integracao na GPU, threads extras so ficam girando. Limita a GPU_THREADS_MAX (8)
#    quando NT nao foi escolhido. Mexer so se o seu teste mostrar que mais threads ajudam.
MDRUN_PMEFFT_GPU="${MDRUN_PMEFFT_GPU:-1}"
MDRUN_CUDA_GRAPH="${MDRUN_CUDA_GRAPH:-1}"
NSTLIST_GPU="${NSTLIST_GPU:-100}"
GPU_THREADS_MAX="${GPU_THREADS_MAX:-8}"
PMEFFT_EFETIVO=0; GRAPH_EFETIVO=0; NSTLIST_EFETIVO=10; NTOMP_EFETIVO=0
if [ "$GPU" = "1" ]; then
    if [ "$MDRUN_PMEFFT_GPU" = "1" ]; then MDRUN_OPTS+=(-pmefft gpu); PMEFFT_EFETIVO=1; fi
    if [ "$UPD_EFETIVO" = "1" ] && [ "$MDRUN_CUDA_GRAPH" = "1" ]; then
        export GMX_CUDA_GRAPH=1; GRAPH_EFETIVO=1
    fi
    NSTLIST_EFETIVO="$NSTLIST_GPU"
    if ! [ "$NT" -gt 0 ] 2>/dev/null; then
        NTOMP_EFETIVO=$(nproc 2>/dev/null || echo 1)
        [ "$NTOMP_EFETIVO" -gt "$GPU_THREADS_MAX" ] && NTOMP_EFETIVO="$GPU_THREADS_MAX"
        MDRUN_OPTS+=(-ntomp "$NTOMP_EFETIVO")
    fi
fi

# A minimizacao de energia (integrator=steep) nao e "dinamica": o mdrun do
# GROMACS nao aceita PME na GPU (nem bonded) fora de integradores md/sd/etc.
# Mantem so o non-bonded na GPU para o "em".
EM_MDRUN_OPTS=()
if [ "$NT" -gt 0 ] 2>/dev/null; then EM_MDRUN_OPTS+=(-nt "$NT"); fi
if [ "$GPU" = "1" ]; then EM_MDRUN_OPTS+=(-nb gpu -pin on); fi

# ----------------------------- Entrada ---------------------------------------
if [ -z "$PDB" ]; then
    shopt -s nullglob
    candidatos=( *.pdb )
    shopt -u nullglob
    [ "${#candidatos[@]}" -eq 0 ] && erro "nenhum arquivo .pdb encontrado em $(pwd)."
    if [ "${#candidatos[@]}" -gt 1 ]; then
        printf 'Arquivos .pdb encontrados:\n' >&2
        printf '  %s\n' "${candidatos[@]}" >&2
        erro "ha mais de um .pdb no diretorio; escolha um com PDB=arquivo.pdb"
    fi
    PDB="${candidatos[0]}"
fi
[ -f "$PDB" ] || erro "arquivo '$PDB' nao encontrado em $(pwd)."

NOME="$(basename "$PDB" .pdb)"
OUTDIR="${OUTDIR:-md_${NOME}}"
PDB_ABS="$(readlink -f "$PDB")"
mkdir -p "$OUTDIR"
cd "$OUTDIR"

# Tudo o que for impresso tambem vai para pipeline.log
exec > >(tee -a pipeline.log) 2>&1

# ----------------------- Deteccao do ligante ---------------------------------
# Se LIGAND nao foi definido, procura no .pdb um HETATM que nao seja
# agua/ion/aditivo comum de cristalizacao (buffers, crioprotetores, etc.).
case "$MODE" in
    auto|ligand) ;;
    apo|protein-protein) LIGAND="" ;;
    *) erro "MODE invalido: '$MODE' (use auto, ligand, protein-protein ou apo)" ;;
esac
case "$ENSEMBLE" in
    npt|nvt) ;;
    *) erro "ENSEMBLE invalido: '$ENSEMBLE' (use npt ou nvt)" ;;
esac

if [ -z "$LIGAND" ] && [ "$MODE" = "auto" -o "$MODE" = "ligand" ]; then
    excluir_regex='^(HOH|WAT|DOD|NA|CL|K|MG|CA|ZN|MN|FE|FE2|CU|CU1|CO|NI|CD|SR|BA|CS|LI|RB|AG|AU|HG|PB|AL|SO4|PO4|GOL|EDO|PEG|PG4|P6G|1PE|2PE|MPD|BME|DTT|TRS|ACT|FMT|CIT|IPA|EOH|MOH|DMS|BOG|ACE|NH4|UNK|UNX|UNL)$'
    candidatos="$(grep '^HETATM' "$PDB_ABS" 2>/dev/null | cut -c18-20 | sed 's/^ *//; s/ *$//' | sort -u | grep -Ev "$excluir_regex" || true)"
    n_cand=0
    [ -n "$candidatos" ] && n_cand=$(printf '%s\n' "$candidatos" | wc -l)
    if [ "$n_cand" -eq 1 ]; then
        LIGAND="$candidatos"
        echo "Ligante detectado automaticamente no PDB de entrada: $LIGAND"
    elif [ "$n_cand" -gt 1 ]; then
        echo "AVISO: varios HETATM nao reconhecidos como agua/ion/aditivo comum de cristalizacao:" >&2
        printf '%s\n' "$candidatos" | sed 's/^/  /' >&2
        echo "AVISO: defina LIGAND=<codigo> para tratar um deles como ligante; prosseguindo SEM ligante." >&2
    fi
fi
COM_LIGANTE=0
[ -n "$LIGAND" ] && COM_LIGANTE=1
# O ligante e parametrizado com GAFF2 (AMBER); misturado a proteina em CHARMM36
# nao ha conjunto de parametros consistente (o CHARMM exige CGenFF para ligantes).
if [ "$COM_LIGANTE" = "1" ] && [[ "$FF" == charmm36* ]]; then
    erro "o campo $FF nao aceita ligante neste pipeline (ligante usa GAFF2, do AMBER). Use o modo proteina-proteina ou apo com CHARMM36."
fi
if [ "$COM_LIGANTE" = "1" ]; then
    TC_GRPS="Protein_LIG Water_and_ions"
else
    TC_GRPS="Protein Non-Protein"
fi

NVT_STEPS=$(( NVT_PS * 500 ))                                   # ps / 0.002
NPT_STEPS=$(( NPT_PS * 500 ))
MD_STEPS=$(awk -v ns="$MD_NS" 'BEGIN { printf "%d", ns * 500000 + 0.5 }')
[ "$MD_STEPS" -gt 0 ] || erro "MD_NS invalido: '$MD_NS'"

# Registro para reprodutibilidade
{
    echo "data_inicio      = $(date '+%Y-%m-%d %H:%M:%S %Z')"
    echo "gromacs          = $(command gmx --version | awk -F': *' '/^GROMACS version/ {print $2}')"
    echo "pdb_entrada      = $(basename "$PDB_ABS")"
    echo "pdb_sha256       = $(sha256sum "$PDB_ABS" | cut -d' ' -f1)"
    echo "FF               = $FF"
    echo "WATER            = $WATER"
    echo "BOX_TYPE         = $BOX_TYPE"
    echo "BOX_DIST_nm      = $BOX_DIST"
    echo "SALT_CONC_M      = $SALT_CONC"
    echo "TEMP_K           = $TEMP"
    echo "PRESS_bar        = $PRESS"
    echo "NVT_ps           = $NVT_PS  (nsteps = $NVT_STEPS)"
    echo "NPT_ps           = $NPT_PS  (nsteps = $NPT_STEPS)"
    echo "MD_ns            = $MD_NS  (nsteps = $MD_STEPS)"
    echo "dt_ps            = $DT"
    echo "SEED             = $SEED"
    echo "NT               = $NT"
    echo "GPU              = $GPU"
    echo "UPDATE_GPU       = $UPD_EFETIVO"
    echo "PMEFFT_GPU       = $PMEFFT_EFETIVO"
    echo "CUDA_GRAPH       = $GRAPH_EFETIVO"
    echo "NSTLIST          = $NSTLIST_EFETIVO"
    echo "NTOMP_GPU        = $NTOMP_EFETIVO"
    echo "gpu_info         = $(nvidia-smi --query-gpu=name,driver_version,compute_cap --format=csv,noheader 2>/dev/null || echo 'nvidia-smi indisponivel')"
    echo "KEEP_HETATM      = $KEEP_HETATM"
    echo "LIGAND           = ${LIGAND:-nenhum}"
    echo "MODE             = $MODE"
    echo "ENSEMBLE         = $ENSEMBLE"
    echo "CHAINS           = ${CHAINS:-todas}"
    echo "PH               = $PH"
    echo "ADD_SIDECHAINS   = $ADD_SIDECHAINS"
    echo "ADD_LOOPS        = $ADD_LOOPS"
} > parametros_execucao.txt
msg "Parametros da execucao:"; cat parametros_execucao.txt

# ----------------------------- Arquivos .mdp ---------------------------------
mkdir -p mdp

# Usado apenas para gerar o .tpr do genion
cat > mdp/ions.mdp <<EOF
integrator      = steep
emtol           = 1000.0
emstep          = 0.01
nsteps          = 50000
nstlist         = 10
cutoff-scheme   = Verlet
coulombtype     = cutoff
rcoulomb        = 1.0
rvdw            = 1.0
pbc             = xyz
EOF

cat > mdp/em.mdp <<EOF
; Minimizacao de energia - steepest descent
integrator      = steep
emtol           = 1000.0        ; kJ/mol/nm
emstep          = 0.01
nsteps          = 50000
nstlist         = 10
cutoff-scheme   = Verlet
coulombtype     = PME
rcoulomb        = 1.0
vdwtype         = cutoff
rvdw            = 1.0
DispCorr        = EnerPres
pbc             = xyz
EOF

# Bloco comum a NVT, NPT e producao
COMUM=$(cat <<EOF
integrator              = md
dt                      = $DT
nstenergy               = 5000      ; 10 ps
nstlog                  = 5000      ; 10 ps
constraint_algorithm    = lincs
constraints             = h-bonds
lincs_iter              = 1
lincs_order             = 4
cutoff-scheme           = Verlet
nstlist                 = $NSTLIST_EFETIVO
rcoulomb                = 1.0
vdwtype                 = cutoff
rvdw                    = 1.0
DispCorr                = EnerPres
coulombtype             = PME
pme_order               = 4
fourierspacing          = 0.16
tcoupl                  = V-rescale
tc-grps                 = $TC_GRPS
tau_t                   = 0.1 0.1
ref_t                   = $TEMP $TEMP
ld-seed                 = $SEED
pbc                     = xyz
EOF
)

cat > mdp/nvt.mdp <<EOF
; Equilibracao NVT com restricao de posicao nos atomos pesados da proteina
define                  = -DPOSRES
nsteps                  = $NVT_STEPS
nstxout-compressed      = 5000
continuation            = no
$COMUM
pcoupl                  = no
gen_vel                 = yes
gen_temp                = $TEMP
gen_seed                = $SEED
EOF

cat > mdp/npt.mdp <<EOF
; Equilibracao NPT com restricao de posicao nos atomos pesados da proteina
define                  = -DPOSRES
nsteps                  = $NPT_STEPS
nstxout-compressed      = 5000
continuation            = yes
$COMUM
pcoupl                  = C-rescale
pcoupltype              = isotropic
tau_p                   = 2.0
ref_p                   = $PRESS
compressibility         = 4.5e-5
refcoord_scaling        = com
gen_vel                 = no
EOF

if [ "$ENSEMBLE" = "nvt" ]; then
    PCOUPL_MD="no"
    PCOUPL_EXTRA=""
else
    PCOUPL_MD="C-rescale"
    PCOUPL_EXTRA="pcoupltype              = isotropic
tau_p                   = 2.0
ref_p                   = $PRESS
compressibility         = 4.5e-5"
fi
cat > mdp/md.mdp <<EOF
; Producao sem restricao de posicao (ensemble: $ENSEMBLE)
nsteps                  = $MD_STEPS
nstxout-compressed      = 5000      ; 1 quadro a cada 10 ps
compressed-x-grps       = System
continuation            = yes
$COMUM
pcoupl                  = $PCOUPL_MD
$PCOUPL_EXTRA
gen_vel                 = no
EOF

# ----------------------- 0b. Extracao do ligante (opcional) ------------------
if [ -n "$LIGAND" ] && [ ! -f ligante_bruto.pdb ]; then
    msg "Etapa 0b - Extraindo ligante ($LIGAND) do PDB de entrada"
    awk -v lig="$LIGAND" '
        /^HETATM/ {
            resname = substr($0, 18, 3); gsub(/ /, "", resname)
            alt = substr($0, 17, 1)
            if (resname == lig && (alt == " " || alt == "A")) print
        }
    ' "$PDB_ABS" > ligante_bruto.pdb
    n_lig_atomos=$(grep -c . ligante_bruto.pdb || true)
    [ "$n_lig_atomos" -gt 0 ] || erro "LIGAND=$LIGAND definido, mas nenhum HETATM com esse residuo foi encontrado em $PDB."
    echo "END" >> ligante_bruto.pdb
    echo "Ligante '$LIGAND': $n_lig_atomos atomos (pesados, sem H) extraidos para ligante_bruto.pdb"
fi

# ----------------------------- 0. Limpeza do PDB -----------------------------
if [ ! -f topol.top ] || [ ! -f processed.gro ]; then
    msg "Etapa 0/8 - Limpeza do PDB"
    # Mantem apenas o primeiro modelo, a conformacao alternativa ' ' ou 'A',
    # e descarta HETATM (aguas, ligantes, ions) salvo se KEEP_HETATM=1.
    # CHAINS filtra as cadeias mantidas ('-' representa cadeia sem ID, como
    # o campo em branco do PDB). Vazio = mantem todas.
    awk -v keep="$KEEP_HETATM" -v chains="$CHAINS" '
        BEGIN {
            filtrar = (chains != "")
            n = split(chains, arr, ",")
            for (i = 1; i <= n; i++) { c = arr[i]; if (c == "-") c = " "; sel[c] = 1 }
        }
        /^ENDMDL/ { exit }
        /^ATOM  / || (keep == 1 && /^HETATM/) {
            alt = substr($0, 17, 1)
            ch = substr($0, 22, 1)
            if ((alt == " " || alt == "A") && (!filtrar || (ch in sel))) print
            next
        }
        /^TER/ {
            ch = substr($0, 22, 1)
            if (!filtrar || (ch in sel)) print
        }
    ' "$PDB_ABS" > clean.pdb
    echo "END" >> clean.pdb
    [ -n "$CHAINS" ] && echo "Cadeias mantidas: $CHAINS"

    # Estrutura de partida (antes de qualquer reparo): proteina + ligante, para
    # a visualizacao inicial do painel. O ligante vem do ligante_bruto.pdb.
    { grep -v '^END' clean.pdb; [ -f ligante_bruto.pdb ] && grep -v '^END' ligante_bruto.pdb; echo "END"; } > estrutura_inicial.pdb

    n_atom=$(grep -c '^ATOM  ' clean.pdb || true)
    n_het=$(grep -c '^HETATM' "$PDB_ABS" || true)
    [ "$n_atom" -gt 0 ] || erro "nenhum registro ATOM encontrado em $PDB."
    echo "Atomos (ATOM) mantidos: $n_atom | registros HETATM no arquivo original: $n_het"
    if [ "$n_het" -gt 0 ] && [ "$KEEP_HETATM" != "1" ]; then
        echo "AVISO: $n_het registros HETATM foram REMOVIDOS. Residuos/moleculas removidos:"
        grep '^HETATM' "$PDB_ABS" | cut -c18-20 | sort | uniq -c | sed 's/^/    /'
    fi

    # --------------- 0c. Reparo de atomos pesados faltantes (PDBFixer) ------
    # Estruturas de raio-X tem cadeias laterais flexiveis (ex. Arg/Lys
    # expostas ao solvente) com frequencia parcialmente resolvidas; o
    # pdb2gmx so completa hidrogenios e falha ("atom X not found") quando
    # falta um atomo pesado no meio de um residuo. Reparado aqui ANTES da
    # topologia, com geometria padrao (sem inserir residuos/loops ausentes -
    # ver reparar_pdb.py).
    msg "Etapa 0c - Reparo e protonacao (PDBFixer/OpenMM, pH $PH)"
    PATH="/opt/conda/bin:$PATH" python3 /usr/local/bin/reparar_pdb.py clean.pdb clean.pdb \
        --ph "$PH" --sidechains "$ADD_SIDECHAINS" --loops "$ADD_LOOPS" --ff "$FF" \
        || erro "PDBFixer falhou ao reparar clean.pdb."

    # ------------------------- 1. Topologia ----------------------------------
    # -ignh: o pdb2gmx refaz os hidrogenios a partir das variantes de nome
    # escolhidas no reparo (ASH/GLH/HIP/CYM/LYN/ARN conforme o pH).
    msg "Etapa 1/8 - Topologia (pdb2gmx | $FF | $WATER)"
    gmx pdb2gmx -f clean.pdb -o processed.gro -p topol.top -i posre.itp \
                -ff "$FF" -water "$WATER" -ignh
fi

# ----------------------- 1b. Parametrizacao do ligante (opcional) ------------
if [ "$COM_LIGANTE" = "1" ] && [ ! -f ligante.itp ]; then
    msg "Etapa 1b - Parametrizacao do ligante $LIGAND (GAFF2 + AM1-BCC via acpype)"
    [ -x "$ACPYPE" ] || erro "acpype nao encontrado em $ACPYPE (imagem sem suporte a ligantes?)."

    # Estruturas de raio-X raramente tem hidrogenios explicitos no ligante;
    # o antechamber NAO os adiciona sozinho (precisa de valencias corretas
    # para as cargas AM1-BCC), entao completa-os com o obabel antes.
    PATH="/opt/conda/bin:$PATH" obabel ligante_bruto.pdb -O ligante_h.pdb -h \
        || erro "obabel falhou ao adicionar hidrogenios ao ligante ($LIGAND)."

    rm -rf ligante_prep
    mkdir -p ligante_prep
    ( cd ligante_prep \
      && PATH="/opt/conda/bin:$PATH" "$ACPYPE" -i ../ligante_h.pdb -b LIG -c bcc -n "$LIGAND_CHARGE" -a gaff2 )

    saida_acpype="ligante_prep/LIG.acpype"
    [ -f "$saida_acpype/LIG_GMX.itp" ] && [ -f "$saida_acpype/LIG_GMX.gro" ] \
        || erro "acpype nao gerou a topologia do ligante; veja ligante_prep/ para detalhes."
    cp "$saida_acpype/LIG_GMX.itp" ligante.itp
    cp "$saida_acpype/LIG_GMX.gro" ligante.gro
    cp "$saida_acpype/posre_LIG.itp" posre_ligante.itp

    # Restringe as posicoes do ligante junto com a proteina durante NVT/NPT
    {
        echo ""
        echo "; Restricao de posicao do ligante (equilibracao NVT/NPT)"
        echo "#ifdef POSRES"
        echo '#include "posre_ligante.itp"'
        echo "#endif"
    } >> ligante.itp

    # Inclui a topologia do ligante logo apos o campo de forca da proteina
    awk '
        { print }
        /^#include ".*forcefield\.itp"$/ && !feito {
            print ""
            print "; Topologia do ligante (GAFF2 + AM1-BCC, gerada por acpype/antechamber)"
            print "#include \"ligante.itp\""
            feito = 1
        }
    ' topol.top > topol.top.novo
    mv topol.top.novo topol.top

    # Adiciona o ligante a lista de moleculas do sistema (logo apos a proteina)
    echo "LIG                 1" >> topol.top

    # Combina as coordenadas: proteina + ligante num unico .gro
    python3 /usr/local/bin/combinar_gro.py processed.gro ligante.gro complexo.gro \
            "Complexo proteina + ligante ($LIGAND)"

    echo "Ligante $LIGAND parametrizado e inserido na topologia (ligante.itp) e nas coordenadas (complexo.gro)."
fi

# ----------------------------- 2. Caixa --------------------------------------
if [ ! -f solv_ions.gro ]; then
    ESTRUTURA_INICIAL="processed.gro"
    [ -f complexo.gro ] && ESTRUTURA_INICIAL="complexo.gro"
    msg "Etapa 2/8 - Caixa ($BOX_TYPE, $BOX_DIST nm) a partir de $ESTRUTURA_INICIAL"
    gmx editconf -f "$ESTRUTURA_INICIAL" -o boxed.gro -c -d "$BOX_DIST" -bt "$BOX_TYPE"

    # ------------------------- 3. Solvatacao ---------------------------------
    msg "Etapa 3/8 - Solvatacao"
    # O molde de coordenadas do solvente precisa ter o MESMO numero de atomos
    # por molecula que o modelo de agua da topologia (3/4/5 sitios), senao
    # grompp falha com "numero de coordenadas nao bate com a topologia".
    case "$WATER" in
        tip4p|tip4pew) SOLVENTE_GRO=tip4p.gro ;;
        tip5p|tip5pe)  SOLVENTE_GRO=tip5p.gro ;;
        *)             SOLVENTE_GRO=spc216.gro ;;  # spc, spce, tip3p, tips3p (3 sitios)
    esac
    # Recomeca de uma copia da topologia original caso esta etapa seja repetida
    [ -f topol_seco.top ] || cp topol.top topol_seco.top
    cp topol_seco.top topol.top
    gmx solvate -cp boxed.gro -cs "$SOLVENTE_GRO" -o solv.gro -p topol.top

    # ------------------------- 4a. Ions --------------------------------------
    msg "Etapa 4/8 - Ions (neutralizacao + $SALT_CONC M NaCl)"
    gmx grompp -f mdp/ions.mdp -c solv.gro -p topol.top -o ions.tpr -po mdp/ions_out.mdp
    echo "SOL" | gmx genion -s ions.tpr -o solv_ions.gro -p topol.top \
                            -pname NA -nname CL -neutral -conc "$SALT_CONC" -seed "$SEED"
fi

# ----------------------------- 4b. Minimizacao -------------------------------
if [ ! -f em.gro ]; then
    msg "Etapa 4/8 - Minimizacao de energia"
    gmx grompp -f mdp/em.mdp -c solv_ions.gro -p topol.top -o em.tpr -po mdp/em_out.mdp
    gmx mdrun -deffnm em "${EM_MDRUN_OPTS[@]}"
    if grep -q "converged to Fmax" em.log; then
        grep -A4 "converged to Fmax" em.log
    else
        echo "AVISO: a minimizacao NAO atingiu Fmax < 1000 kJ/mol/nm em 50000 passos. Verifique em.log."
    fi
fi

# ----------------------- Indice Protein_LIG (opcional) -----------------------
# tc-grps precisa de um grupo que una proteina + ligante (senao o ligante cai
# no grupo do solvente/ions, separado fisicamente do bolso de ligacao).
NDX_ARGS=()
num_prot=""
num_lig=""
if [ "$COM_LIGANTE" = "1" ]; then
    # make_ndx lista grupos como "  N nome             : X atoms" (sem
    # parenteses, diferente de rms/trjconv/etc.). O grupo do ligante e
    # nomeado pelo RESNAME original (ex. JZ4), nao pelo nome do
    # moleculetype usado no acpype (LIG). num_prot/num_lig sao recalculados
    # sempre (nao so na primeira vez) porque a etapa 9 (MM-PBSA) tambem
    # precisa deles, mesmo quando o pipeline e retomado e index.ndx ja existe.
    listagem="$(echo q | gmx make_ndx -f solv_ions.gro -o /tmp/_descartar.ndx)"
    num_prot=$(printf '%s\n' "$listagem" | awk '$2 == "Protein" {print $1; exit}')
    num_lig=$(printf '%s\n' "$listagem"  | awk -v r="$LIGAND" '$2 == r {print $1; exit}')
    [ -n "$num_prot" ] && [ -n "$num_lig" ] \
        || erro "nao foi possivel localizar os grupos 'Protein' e '$LIGAND' em make_ndx."

    if [ ! -f index.ndx ]; then
        msg "Preparando indice Protein_LIG para o termostato/barostato"
        total_grupos=$(printf '%s\n' "$listagem" | grep -cE '^ *[0-9]+ ')
        printf '%s | %s\nname %s Protein_LIG\nq\n' "$num_prot" "$num_lig" "$total_grupos" \
            | gmx make_ndx -f solv_ions.gro -o index.ndx
    fi
    NDX_ARGS=(-n index.ndx)
fi

# ----------------------------- 5. NVT ----------------------------------------
# Suporta pausa/retomada: se foi interrompido (ex. SIGINT no mdrun, queda de
# energia), nvt.tpr/nvt.cpt ficam no disco e a producao e retomada do
# checkpoint em vez de reiniciar a etapa inteira.
if [ ! -f nvt.gro ]; then
    msg "Etapa 5/8 - Equilibracao NVT ($NVT_PS ps, $TEMP K)"
    if [ -f nvt.tpr ] && [ -f nvt.cpt ]; then
        echo "Checkpoint encontrado (nvt.cpt): retomando o NVT interrompido."
        rodar_dinamica nvt "$NVT_STEPS" -deffnm nvt -cpi nvt.cpt "${MDRUN_OPTS[@]}"
    else
        gmx grompp -f mdp/nvt.mdp -c em.gro -r em.gro -p topol.top -o nvt.tpr -po mdp/nvt_out.mdp \
                   "${NDX_ARGS[@]+"${NDX_ARGS[@]}"}"
        rodar_dinamica nvt "$NVT_STEPS" -deffnm nvt "${MDRUN_OPTS[@]}"
    fi
    # mdrun pode ter sido interrompido de proposito (pausa) e sair com codigo 0
    # mesmo sem terminar; para nao seguir para a proxima etapa com dados
    # incompletos, para aqui com uma mensagem clara (retomavel no proximo run).
    [ -f nvt.gro ] || erro "NVT nao foi concluido (pausado ou interrompido). Execute novamente para retomar do checkpoint."
fi

# ----------------------------- 6. NPT ----------------------------------------
if [ ! -f npt.gro ]; then
    msg "Etapa 6/8 - Equilibracao NPT ($NPT_PS ps, $PRESS bar)"
    if [ -f npt.tpr ] && [ -f npt.cpt ]; then
        echo "Checkpoint encontrado (npt.cpt): retomando o NPT interrompido."
        rodar_dinamica npt "$NPT_STEPS" -deffnm npt -cpi npt.cpt "${MDRUN_OPTS[@]}"
    else
        gmx grompp -f mdp/npt.mdp -c nvt.gro -r nvt.gro -t nvt.cpt -p topol.top -o npt.tpr -po mdp/npt_out.mdp \
                   "${NDX_ARGS[@]+"${NDX_ARGS[@]}"}"
        rodar_dinamica npt "$NPT_STEPS" -deffnm npt "${MDRUN_OPTS[@]}"
    fi
    [ -f npt.gro ] || erro "NPT nao foi concluido (pausado ou interrompido). Execute novamente para retomar do checkpoint."
fi

# ----------------------------- 7. Producao -----------------------------------
if [ ! -f md.gro ]; then
    msg "Etapa 7/8 - Producao ($MD_NS ns)"
    if [ -f md.tpr ] && [ -f md.cpt ]; then
        echo "Checkpoint encontrado (md.cpt): retomando a producao interrompida."
        rodar_dinamica md "$MD_STEPS" -deffnm md -cpi md.cpt "${MDRUN_OPTS[@]}"
    else
        gmx grompp -f mdp/md.mdp -c npt.gro -t npt.cpt -p topol.top -o md.tpr -po mdp/md_out.mdp \
                   "${NDX_ARGS[@]+"${NDX_ARGS[@]}"}"
        rodar_dinamica md "$MD_STEPS" -deffnm md "${MDRUN_OPTS[@]}"
    fi
    [ -f md.gro ] || erro "Producao nao foi concluida (pausada ou interrompida). Execute novamente para retomar do checkpoint."
fi

# ----------------------------- 8. Analises -----------------------------------
msg "Etapa 8/8 - Analises"
mkdir -p analise

# Energia potencial (minimizacao), temperatura (NVT), pressao e densidade (NPT)
echo "Potential"            | gmx energy -f em.edr  -o analise/em_potencial.xvg
echo "Temperature"          | gmx energy -f nvt.edr -o analise/nvt_temperatura.xvg
printf 'Pressure\nDensity\n' | gmx energy -f npt.edr -o analise/npt_pressao_densidade.xvg

# Complexo inteiro e agrupado, centralizado.
#
# O que estava errado: aqui se usava `trjconv -pbc mol -center -ur compact`. O
# `-pbc mol` recoloca o centro de massa de CADA MOLECULA da topologia dentro da
# caixa, uma por uma. O pdb2gmx (sem -merge) faz de cada cadeia uma molecula
# propria (Protein_chain_A, Protein_chain_B), entao num complexo proteina-
# proteina a cadeia menor, cujo centro de massa fica longe do centro do
# complexo, pode cair fora da celula e ser deslocada para OUTRA imagem
# periodica: as cadeias saem inteiras, mas separadas, e o video as mostra se
# afastando sem que a fisica tenha mudado. Medido com o 5USF (cadeias B e D,
# caixa dodecaedrica a 1,0 nm): o contato real entre as cadeias e 2,79 A e,
# depois do `-pbc mol`, as cadeias apareciam a 36 A uma da outra.
#
# O que se faz agora (fluxo recomendado para complexos de varias moleculas na
# documentacao do GROMACS, gmx trjconv -pbc cluster): 1) `-pbc whole` deixa
# cada molecula inteira; 2) `-pbc cluster -center` reune as moleculas do grupo
# (proteina, ou proteina + ligante) em torno do centro de massa do complexo.
# Medido nos mesmos dados: contato visual = contato real = 2,79 A, cadeias
# inteiras. NAO se acrescenta `-pbc nojump`: ele toma como referencia a
# estrutura do .tpr e devolve a separacao.
if [ "$COM_LIGANTE" = "1" ]; then GRUPO_COMPLEXO="Protein_LIG"; else GRUPO_COMPLEXO="Protein"; fi

agrupar_complexo() {   # $1 entrada (.xtc/.gro)  $2 saida  $3 grupo gravado
    local entrada="$1" saida="$2" grupo_saida="$3" tmp="_inteira.${1##*.}" rc
    printf 'System\n' | gmx trjconv -s md.tpr -f "$entrada" "${NDX_ARGS[@]+"${NDX_ARGS[@]}"}" \
                                    -o "$tmp" -pbc whole \
        && printf '%s\n%s\n%s\n' "$GRUPO_COMPLEXO" "$GRUPO_COMPLEXO" "$grupo_saida" \
            | gmx trjconv -s md.tpr -f "$tmp" "${NDX_ARGS[@]+"${NDX_ARGS[@]}"}" \
                          -o "$saida" -pbc cluster -center -ur compact
    rc=$?
    rm -f "$tmp"
    return $rc
}

# Trajetoria com moleculas inteiras e o complexo agrupado e centralizado
agrupar_complexo md.xtc md_centralizada.xtc System

# As ferramentas gmx de analise sao de um nucleo so e independentes entre si (leem a mesma
# trajetoria, cada uma grava os seus arquivos). Rodam em paralelo, ate ANALISE_NP ao mesmo
# tempo (padrao: todos os nucleos). ANALISE_NP=1 volta ao modo serial. (3.83.0)
ANALISE_NP="${ANALISE_NP:-$(nproc 2>/dev/null || echo 1)}"
[ "$ANALISE_NP" -ge 1 ] 2>/dev/null || ANALISE_NP=1
OBRIGATORIAS=(); OPCIONAIS=()
lancar() {   # $1 = obr|opc   $2 = rotulo   resto: funcao (roda em segundo plano, 1 thread)
    local tipo="$1" rot="$2"; shift 2
    while [ "$(jobs -rp | wc -l)" -ge "$ANALISE_NP" ]; do wait -n 2>/dev/null || true; done
    ( export OMP_NUM_THREADS=1; "$@" ) &
    if [ "$tipo" = "obr" ]; then OBRIGATORIAS+=("$!:$rot"); else OPCIONAIS+=("$!:$rot"); fi
}
esperar_analises() {
    local item pid
    for item in "${OPCIONAIS[@]+"${OPCIONAIS[@]}"}"; do
        pid=${item%%:*}; wait "$pid" || echo "AVISO: ${item#*:} falhou; veja pipeline.log." >&2
    done
    local falhou=0
    for item in "${OBRIGATORIAS[@]+"${OBRIGATORIAS[@]}"}"; do
        pid=${item%%:*}; wait "$pid" || { echo "ERRO: ${item#*:} falhou." >&2; falhou=1; }
    done
    [ "$falhou" = 0 ] || exit 1
}
an_rmsd()    { printf 'Backbone\nBackbone\n' | gmx rms -s md.tpr -f md_centralizada.xtc -o analise/rmsd_backbone.xvg -tu ns; }
an_rmsf()    { echo "C-alpha" | gmx rmsf -s md.tpr -f md_centralizada.xtc -o analise/rmsf_calpha.xvg -res; }
an_giro()    { echo "Protein" | gmx gyrate -s md.tpr -f md_centralizada.xtc -o analise/raio_de_giro.xvg; }
an_sasa()    { gmx sasa -s md.tpr -f md_centralizada.xtc -surface 'group "Protein"' \
                        -o analise/sasa_total.xvg -or analise/sasa_residuo.xvg; }
an_hb_intra(){ gmx hbond -s md.tpr -f md_centralizada.xtc -r 'group "Protein"' -t 'group "Protein"' \
                         -num analise/hbonds_intra.xvg -o analise/hbonds_intra.ndx; }
an_hb_agua() { gmx hbond -s md.tpr -f md_centralizada.xtc -r 'group "Protein"' -t 'group "Water"' \
                         -num analise/hbonds_prot_agua.xvg -o analise/hbonds_prot_agua.ndx; }
an_rmsd_lig(){ printf 'Backbone\n%s\n' "$LIGAND" | gmx rms -s md.tpr -f md_centralizada.xtc \
                                                  -o analise/rmsd_ligante.xvg -tu ns; }
an_sasa_lig(){ gmx sasa -s md.tpr -f md_centralizada.xtc -surface "group \"$LIGAND\"" -o analise/sasa_ligante.xvg; }
an_hb_lig()  { gmx hbond -s md.tpr -f md_centralizada.xtc -r 'group "Protein"' -t "group \"$LIGAND\"" \
                         -num analise/hbonds_prot_ligante.xvg -o analise/hbonds_prot_ligante.ndx; }

lancar obr "RMSD do backbone" an_rmsd
lancar obr "RMSF por residuo" an_rmsf
lancar obr "raio de giro" an_giro
lancar obr "SASA" an_sasa
lancar obr "pontes de H intramoleculares" an_hb_intra
lancar obr "pontes de H proteina-agua" an_hb_agua
if [ "$COM_LIGANTE" = "1" ]; then
    # Best effort: uma falha pontual (ex. gmx hbond nao reconhecer doadores/aceptores num
    # ligante GAFF) nao derruba um pipeline que ja produziu a trajetoria com sucesso.
    lancar opc "RMSD do ligante" an_rmsd_lig
    lancar opc "SASA do ligante" an_sasa_lig
    lancar opc "pontes de H proteina-ligante (gmx hbond nao achou doador/aceptor no ligante)" an_hb_lig
fi

# Estrutura final (somente proteina) em PDB, para visualizacao
agrupar_complexo md.gro proteina_final.pdb Protein

esperar_analises

if [ "$COM_LIGANTE" = "1" ]; then
    # Estrutura final do complexo (proteina + ligante), para visualizacao
    agrupar_complexo md.gro complexo_final.pdb Protein_LIG \
        || echo "AVISO: geracao de complexo_final.pdb falhou; veja pipeline.log." >&2
fi

# Trajetoria reduzida (poucos quadros, sem agua) para o visualizador 3D do
# painel (NGL): PDB multi-modelo, que o NGL anima quadro a quadro. So
# proteina (+ ligante, se houver) - a agua deixaria o arquivo enorme e a
# visualizacao ilegivel. NFRAMES_VIS_MAX limita o tamanho no navegador;
# -dt calculado a partir da duracao da producao para nao depender do
# intervalo de gravacao (INTERVALO_SAIDA_PS) nem do numero real de quadros.
NFRAMES_VIS_MAX="${NFRAMES_VIS_MAX:-80}"
DT_VIS=$(awk -v ns="$MD_NS" -v n="$NFRAMES_VIS_MAX" 'BEGIN { v = ns * 1000.0 / n; if (v < 1) v = 1; printf "%.0f", v }')
echo "TRAJ_DT_PS       = $DT_VIS" >> parametros_execucao.txt
if [ "$COM_LIGANTE" = "1" ]; then
    printf 'Protein_LIG\n' | gmx trjconv -s md.tpr -f md_centralizada.xtc -n index.ndx \
                                          -o trajetoria_visual.pdb -dt "$DT_VIS" \
        || echo "AVISO: trajetoria_visual.pdb (com ligante) falhou; veja pipeline.log." >&2
else
    echo "Protein" | gmx trjconv -s md.tpr -f md_centralizada.xtc \
                                  -o trajetoria_visual.pdb -dt "$DT_VIS" \
        || echo "AVISO: trajetoria_visual.pdb falhou; veja pipeline.log." >&2
fi

echo "data_fim         = $(date '+%Y-%m-%d %H:%M:%S %Z')" >> parametros_execucao.txt

# ----------------------------- 9. MM-PBSA/MM-GBSA ------------------------------
# Energia livre de ligacao (receptor-ligante): soma MM + solvatacao implicita
# (PB e GB) sobre a trajetoria de producao, via gmx_MMPBSA (AmberTools).
# Funciona para proteina-ligante (usa os grupos Protein/$LIGAND ja existentes)
# ou proteina-proteina (detecta 2 cadeias no PDB de entrada e separa os
# fragmentos via "splitch" usando a conectividade covalente do md.tpr).
MMPBSA="${MMPBSA:-1}"
MMPBSA_INTERVAL="${MMPBSA_INTERVAL:-5}"   # usa 1 a cada N quadros da trajetoria
# O que roda por padrao e o MM-GBSA (Generalized Born). O PB (Poisson-Boltzmann)
# leva varios segundos POR QUADRO e deixava a etapa final muito mais longa; ele
# agora e uma analise extra, pedida DEPOIS da simulacao (analises_extra.py,
# "mmpbsa_pb"). MMPBSA_PB=1 o inclui aqui, como antes (uso avulso do script).
MMPBSA_PB="${MMPBSA_PB:-0}"
# O intervalo (1 a cada 5 quadros) equilibra custo x precisao; use 1 para todos
# os quadros (mais lento) ou aumente para sistemas grandes/producoes longas.
if [ "$MMPBSA" = "1" ] && [ ! -f mmpbsa/FINAL_RESULTS_MMPBSA.dat ]; then
    msg "Etapa 9/9 - Energia de ligacao (MM-GBSA)"
    mkdir -p mmpbsa
    OUTDIR_ABS="$(pwd)"
    MMPBSA_NDX=""; MMPBSA_G1=""; MMPBSA_G2=""; MMPBSA_MODO=""

    if [ "$COM_LIGANTE" = "1" ]; then
        MMPBSA_MODO="proteina-ligante ($LIGAND)"
        MMPBSA_NDX="$OUTDIR_ABS/index.ndx"
        MMPBSA_G1="$num_prot"
        MMPBSA_G2="$num_lig"
    else
        n_cadeias=$(awk '/^ATOM/{c=substr($0,22,1); if (c!=" ") print c}' clean.pdb | sort -u | wc -l)
        if [ "$n_cadeias" -eq 2 ]; then
            msg "Detectadas 2 cadeias proteicas - separando grupos para MM-PBSA proteina-proteina"
            listagem_p="$(echo q | gmx make_ndx -f md.tpr -o /tmp/_descartar3.ndx)"
            num_prot_total=$(printf '%s\n' "$listagem_p" | awk '$2 == "Protein" {print $1; exit}')
            total_antes=$(printf '%s\n' "$listagem_p" | grep -cE '^ *[0-9]+ ')
            if [ -n "$num_prot_total" ]; then
                # a linha em branco apos o splitch forca o make_ndx a listar os
                # grupos atualizados (senao so imprime um resumo tipo
                # "1: 1441 atoms (1 to 1441)", sem numero de grupo/indice).
                listagem_split="$(printf 'splitch %s\n\nq\n' "$num_prot_total" \
                                  | gmx make_ndx -f md.tpr -o mmpbsa/complex.ndx)"
                # grupos novos = indice >= total_antes (append no final da lista)
                novos=$(printf '%s\n' "$listagem_split" \
                        | awk -v a="$total_antes" '$1+0 >= a+0 && $3 == ":" {print $1}')
                n_novos=$(printf '%s\n' "$novos" | grep -c . || true)
                if [ "$n_novos" -eq 2 ]; then
                    MMPBSA_MODO="proteina-proteina (2 cadeias)"
                    MMPBSA_NDX="$OUTDIR_ABS/mmpbsa/complex.ndx"
                    MMPBSA_G1=$(printf '%s\n' "$novos" | sed -n '1p')
                    MMPBSA_G2=$(printf '%s\n' "$novos" | sed -n '2p')
                else
                    echo "AVISO: MM-PBSA pulado - esperava 2 fragmentos de cadeia apos separar por conectividade, encontrou $n_novos (cadeias ligadas entre si por dissulfeto?)." >&2
                fi
            fi
        else
            echo "MM-PBSA pulado: sem ligante e sem exatamente 2 cadeias proteicas ($n_cadeias encontrada(s)). Defina um ligante ou forneca um complexo de 2 cadeias para calcular energia de ligacao." >&2
        fi
    fi

    if [ -n "$MMPBSA_MODO" ]; then
        msg "Calculando MM-GBSA: $MMPBSA_MODO (grupos $MMPBSA_G1 e $MMPBSA_G2)"
        # Grupos usados, para as analises extras (MM-PBSA, decomposicao por
        # residuo) repetirem exatamente o mesmo complexo depois da simulacao.
        printf '{"modo": "%s", "ndx": "%s", "g1": "%s", "g2": "%s"}\n' \
            "$MMPBSA_MODO" "$MMPBSA_NDX" "$MMPBSA_G1" "$MMPBSA_G2" > mmpbsa/grupos.json
        cat > mmpbsa/mmpbsa.in <<EOF
Entrada gmx_MMPBSA gerada automaticamente ($MMPBSA_MODO)
&general
sys_name="Complexo",
startframe=1,
endframe=9999999,
interval=$MMPBSA_INTERVAL,
temperature=$TEMP,
/
&gb
igb=5,
saltcon=$SALT_CONC,
/
EOF
        if [ "$MMPBSA_PB" = "1" ]; then
            printf '&pb\nistrng=%s,\n/\n' "$SALT_CONC" >> mmpbsa/mmpbsa.in
        fi
        # O AmberTools nao tem GPU para MM-GBSA: o que da para fazer e usar todos os nucleos
        # (MPI, ja instalado em /opt/conda). MMPBSA_NP=1 volta ao modo serial.
        MMPBSA_NP="${MMPBSA_NP:-$(nproc 2>/dev/null || echo 1)}"
        MMPBSA_RUN=()
        if [ "$MMPBSA_NP" -gt 1 ] 2>/dev/null && [ -x /opt/conda/bin/mpirun ]; then
            export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1
            MMPBSA_RUN=(/opt/conda/bin/mpirun --oversubscribe -np "$MMPBSA_NP")
            msg "MM-GBSA em paralelo: $MMPBSA_NP processos"
        fi
        (
            cd mmpbsa
            PATH="/opt/conda/bin:$PATH" "${MMPBSA_RUN[@]}" gmx_MMPBSA -O -i mmpbsa.in \
                -cs "$OUTDIR_ABS/md.tpr" -ci "$MMPBSA_NDX" -cg "$MMPBSA_G1" "$MMPBSA_G2" \
                -ct "$OUTDIR_ABS/md_centralizada.xtc" -cp "$OUTDIR_ABS/topol.top" \
                -o FINAL_RESULTS_MMPBSA.dat -eo FINAL_RESULTS_MMPBSA.csv -nogui
        ) || echo "AVISO: MM-GBSA falhou (sistema muito grande ou instavel pode nao convergir); veja mmpbsa/gmx_MMPBSA.log para detalhes." >&2
    fi
fi

# ----------------------- Graficos e relatorio automatizado -------------------
# Roda por ultimo (depois do MM-PBSA) para poder incluir o resultado de
# energia de ligacao no relatorio final.
msg "Analise automatizada - gerando graficos e relatorio"
# PATH do conda na frente: alem de numpy/matplotlib, agora tambem precisa do
# MDAnalysis (PCA, paisagem de energia livre, frequencia de contato por
# residuo) e do numpy/matplotlib DESSE MESMO ambiente - misturar com o
# numpy/matplotlib do sistema (apt) arrisca incompatibilidade binaria.
PATH="/opt/conda/bin:$PATH" python3 /usr/local/bin/analise_md.py "$(pwd)" "$LIGAND"

# ----------------------- Arquivamento da trajetoria (3.80.0) -----------------
# So depois de TODAS as analises automaticas e do MM-GBSA: elas usam a
# trajetoria completa de 10 ps. Aqui o volume final e reduzido (ver ARMAZENAMENTO).
if [ "$ARMAZENAMENTO" = "enxuto" ] && [ -f md_centralizada.xtc ]; then
    msg "Arquivamento enxuto: proteina+ligante em 10 ps e sistema completo em 100 ps"
    if [ "$COM_LIGANTE" = "1" ]; then
        GRUPO_ARQ="Protein_LIG"; NDX_ARQ=(-n index.ndx)
    else
        GRUPO_ARQ="Protein";     NDX_ARQ=()
    fi
    # 1) proteina (+ligante) em todos os quadros, sem agua nem ions
    printf '%s\n' "$GRUPO_ARQ" | gmx trjconv -s md.tpr -f md_centralizada.xtc "${NDX_ARQ[@]}" \
                                             -o md_proteina.xtc \
        || erro "nao foi possivel gerar md_proteina.xtc (arquivamento)."
    # 2) referencia de topologia (PDB do 1o quadro, com as cadeias A/B preservadas) para
    #    abrir o md_proteina.xtc. Um md_proteina.tpr via convert-tpr perdia os segmentos.
    printf '%s\n' "$GRUPO_ARQ" | gmx trjconv -s md.tpr -f md_centralizada.xtc "${NDX_ARQ[@]}" -e 0 \
                                             -o md_proteina_ref.pdb >/dev/null 2>&1 \
        || erro "nao foi possivel gerar md_proteina_ref.pdb (arquivamento)."
    # 3) sistema completo a cada 100 ps (com agua), para analises de agua e energia
    echo "System" | gmx trjconv -s md.tpr -f md_centralizada.xtc -dt 100 -o md_agua_100ps.xtc \
        || erro "nao foi possivel gerar md_agua_100ps.xtc (arquivamento)."
    # 4) so apaga depois que os tres arquivos novos existem
    if [ -s md_proteina.xtc ] && [ -s md_proteina_ref.pdb ] && [ -s md_agua_100ps.xtc ]; then
        rm -f md.xtc md_centralizada.xtc
        echo "ARMAZENAMENTO = enxuto (md.xtc e md_centralizada.xtc removidos)" >> parametros_execucao.txt
    fi
else
    echo "ARMAZENAMENTO = completo" >> parametros_execucao.txt
fi

msg "Concluido. Resultados em: $(pwd)"
cat <<EOF
  md_centralizada.xtc            trajetoria completa corrigida para PBC (modo completo)
  md_proteina.xtc + md_proteina_ref.pdb  proteina+ligante a cada 10 ps (modo enxuto)
  md_agua_100ps.xtc              sistema completo a cada 100 ps (modo enxuto)
  md.xtc                         trajetoria bruta (modo completo)
  md.tpr, md.gro, md.edr, md.log arquivos da producao
  proteina_final.pdb             ultima conformacao da proteina
  trajetoria_visual.pdb          trajetoria reduzida (sem agua) p/ visualizacao 3D animada no painel
  analise/*.xvg                  RMSD, RMSF, raio de giro, SASA, pontes de H, energia, T, P, densidade
  analise/*.png                  graficos correspondentes a cada .xvg
  analise/*.ndx                  pares atomo doador/aceptor de cada ponte de hidrogenio
  relatorio_analise.md           relatorio com estatisticas e principais interacoes/residuos
  mdp/                           parametros usados (*_out.mdp = todos os valores efetivos)
  parametros_execucao.txt        registro da execucao (versao, sementes, sha256 do PDB)
  pipeline.log                   log completo
EOF
if [ "$COM_LIGANTE" = "1" ]; then
cat <<EOF
  --- ligante ($LIGAND) ---
  ligante.itp, ligante.gro       topologia/coordenadas GAFF2+AM1-BCC (via acpype)
  complexo_final.pdb             ultima conformacao do complexo proteina+ligante
  analise/rmsd_ligante.xvg       RMSD da pose do ligante (fit no backbone da proteina)
  analise/sasa_ligante.xvg       SASA do ligante (exposicao no bolso de ligacao)
  analise/hbonds_prot_ligante.*  pontes de hidrogenio proteina-ligante
EOF
fi
if [ -f mmpbsa/FINAL_RESULTS_MMPBSA.dat ]; then
cat <<EOF
  --- energia de ligacao (MM-GBSA; o PB e uma analise extra) ---
  mmpbsa/FINAL_RESULTS_MMPBSA.dat  relatorio completo (dG por termo)
  mmpbsa/FINAL_RESULTS_MMPBSA.csv  mesmo resultado em CSV
EOF
fi
