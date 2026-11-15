# =============================================================================
# executar_dinamica.ps1 - Constroi a imagem Docker (se preciso) e roda uma
# dinamica molecular completa, do zero, em Windows (sem precisar de WSL/bash).
#
# Pensado para reprodutibilidade: rodado numa maquina nova, com so o Docker
# instalado, baixa o .pdb se precisar, constroi a imagem (compila o GROMACS
# com suporte a GPU) e roda a simulacao, sem nenhum passo manual.
#
# Uso:
#   .\executar_dinamica.ps1 -Pdb 1AKI                       # baixa o 1AKI do RCSB, 1 ns
#   .\executar_dinamica.ps1 -Pdb 1AKI -MdNs 10              # 10 ns de producao
#   .\executar_dinamica.ps1 -Pasta .\minha_pasta -Pdb meu.pdb
#   .\executar_dinamica.ps1 -Pdb 3HTB -Ligante JZ4 -LiganteCarga 0   # com ligante
#   .\executar_dinamica.ps1 -Pdb 1AKI -SemGpu               # forca CPU
#   .\executar_dinamica.ps1 -Pdb 1AKI -Reconstruir          # forca rebuild da imagem
#
# Sem -Pdb, usa o unico .pdb que achar em -Pasta (erro se houver mais de um,
# ou nenhum). Com -Pdb de 4 letras (codigo do PDB, sem ".pdb"), baixa o
# arquivo do RCSB para dentro de -Pasta se ele ainda nao estiver ali.
#
# Requisitos: Docker Desktop instalado e rodando. GPU NVIDIA e opcional (o
# driver do Windows + Docker Desktop com WSL2 expoe a GPU automaticamente);
# sem GPU, a simulacao roda em CPU, so mais lenta.
# =============================================================================
param(
    [string]$Pdb = "",
    [string]$Pasta = ".",
    [string]$Outdir = "",
    [double]$MdNs = 1.0,
    [string]$Ligante = "",
    [double]$LiganteCarga = 0,
    [string]$FF = "amber99sb-ildn",
    [string]$Water = "tip3p",
    [string]$BoxType = "dodecahedron",
    [double]$BoxDist = 1.0,
    [double]$SaltConc = 0.15,
    [double]$Temp = 300,
    [double]$Press = 1.0,
    [double]$NvtPs = 100,
    [double]$NptPs = 100,
    [int]$Seed = 2026,
    [int]$Nt = 0,
    [switch]$SemGpu,
    [switch]$Reconstruir
)

$ErrorActionPreference = "Stop"
$raizScript = $PSScriptRoot
$imagem = "gromacs-md:2025.5-gpu"

# Roda um comando nativo com a saida (stdout+stderr) descartada, sem que
# $ErrorActionPreference = "Stop" (valido no resto do script) transforme uma
# saida de erro ESPERADA (ex.: "docker info" com o Docker parado) num erro
# terminante antes do "if ($LASTEXITCODE...)" poder tratar isso com uma
# mensagem clara. So baixar $ErrorActionPreference nao basta: ele precisa
# estar baixo no exato momento em que o PowerShell processa a saida nativa.
function Invoke-Silencioso {
    param([Parameter(ValueFromRemainingArguments = $true)][string[]]$Args)
    $anterior = $ErrorActionPreference
    $ErrorActionPreference = "Continue"
    try { & $Args[0] @($Args[1..($Args.Count - 1)]) *> $null } finally { $ErrorActionPreference = $anterior }
    return $LASTEXITCODE
}

# ---- 1. Docker ---------------------------------------------------------
if (-not (Get-Command docker -ErrorAction SilentlyContinue)) {
    throw "Docker nao encontrado no PATH. Instale/abra o Docker Desktop primeiro."
}
if ((Invoke-Silencioso docker info) -ne 0) { throw "O Docker Desktop nao parece estar rodando." }

# ---- 2. Imagem: constroi se faltar (ou se -Reconstruir) ---------------
# "docker images -q" (em vez de "docker image inspect"): nao escreve nada em
# stderr quando a imagem nao existe, so devolve a lista vazia. Com
# $ErrorActionPreference = "Stop", QUALQUER saida de erro de um comando
# nativo e tratada como erro terminante mesmo redirecionada (ex.: "2>$null"
# ou "*> $null" NAO evitam isso) - por isso evitar aqui um comando que
# escreveria "No such image" em stderr no caso normal da imagem nao existir.
$temImagem = [bool](docker images -q $imagem)
if ($Reconstruir -or -not $temImagem) {
    Write-Host ">> Construindo a imagem $imagem (compila o GROMACS do zero; demora na primeira vez)..." -ForegroundColor Cyan
    docker build -t $imagem "$raizScript"
    if ($LASTEXITCODE -ne 0) { throw "Falha ao construir a imagem $imagem (ver saida acima)." }
}

# ---- 3. Pasta de trabalho e o .pdb -------------------------------------
$dirTrabalho = (Resolve-Path $Pasta).Path

if (-not $Pdb) {
    $achados = Get-ChildItem $dirTrabalho -Filter *.pdb -File
    if ($achados.Count -eq 0) {
        throw "Nenhum .pdb em '$dirTrabalho'. Informe -Pdb (um arquivo na pasta, ou um codigo de 4 letras do PDB para baixar, ex. -Pdb 1AKI)."
    }
    if ($achados.Count -gt 1) {
        throw "Mais de um .pdb em '$dirTrabalho' ($($achados.Name -join ', ')). Informe -Pdb com o nome certo."
    }
    $Pdb = $achados[0].Name
} elseif ($Pdb -notmatch '\.(pdb|ent)$') {
    # Pareceu um codigo do PDB (ex. "1AKI"), nao um nome de arquivo: baixa do RCSB.
    $codigo = $Pdb
    $Pdb = "$codigo.pdb"
    $caminhoPdb = Join-Path $dirTrabalho $Pdb
    if (-not (Test-Path $caminhoPdb)) {
        Write-Host ">> Baixando $codigo.pdb do RCSB (files.rcsb.org)..." -ForegroundColor Cyan
        try {
            Invoke-WebRequest -Uri "https://files.rcsb.org/download/$codigo.pdb" -OutFile $caminhoPdb -UseBasicParsing
        } catch {
            throw "Nao foi possivel baixar '$codigo.pdb' do RCSB: $($_.Exception.Message). Baixe manualmente e coloque em '$dirTrabalho', ou confira o codigo."
        }
    }
}

if (-not (Test-Path (Join-Path $dirTrabalho $Pdb))) {
    throw "'$Pdb' nao existe em '$dirTrabalho'."
}

# ---- 4. GPU -------------------------------------------------------------
$usarGpu = -not $SemGpu
if ($usarGpu -and -not (Get-Command nvidia-smi -ErrorAction SilentlyContinue)) {
    Write-Warning "nvidia-smi nao encontrado no host: rodando em CPU (use -SemGpu para tirar este aviso)."
    $usarGpu = $false
}
$gpuArgs = @()
if ($usarGpu) { $gpuArgs = @("--gpus", "all") }

# ---- 5. Variaveis de ambiente do run_md.sh (ver README.md) -------------
$envArgs = @(
    "-e", "PDB=$Pdb",
    "-e", "FF=$FF",
    "-e", "WATER=$Water",
    "-e", "BOX_TYPE=$BoxType",
    "-e", "BOX_DIST=$BoxDist",
    "-e", "SALT_CONC=$SaltConc",
    "-e", "TEMP=$Temp",
    "-e", "PRESS=$Press",
    "-e", "NVT_PS=$NvtPs",
    "-e", "NPT_PS=$NptPs",
    "-e", "MD_NS=$MdNs",
    "-e", "SEED=$Seed",
    "-e", "NT=$Nt",
    "-e", "GPU=$(if ($usarGpu) { 1 } else { 0 })"
)
if ($Ligante) {
    $envArgs += @("-e", "LIGAND=$Ligante", "-e", "LIGAND_CHARGE=$LiganteCarga")
}
if ($Outdir) {
    $envArgs += @("-e", "OUTDIR=$Outdir")
}

# ---- 6. Roda ------------------------------------------------------------
Write-Host ">> Pasta de trabalho: $dirTrabalho" -ForegroundColor Cyan
Write-Host ">> PDB: $Pdb | FF: $FF | agua: $Water | caixa: $BoxType | producao: $MdNs ns | GPU: $usarGpu" -ForegroundColor Cyan
docker run --rm @gpuArgs -v "${dirTrabalho}:/work" @envArgs $imagem
if ($LASTEXITCODE -ne 0) { throw "A simulacao terminou com erro (codigo $LASTEXITCODE). Veja a saida do GROMACS acima." }

Write-Host ""
Write-Host "Concluido. Resultados em '$dirTrabalho\md_<nome do pdb>\' (ou em OUTDIR, se foi informado)." -ForegroundColor Green
