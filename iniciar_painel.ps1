# =============================================================================
# iniciar_painel.ps1 - Constroi (se preciso) e sobe o painel web da dinamica
# molecular em http://localhost:8787
#
# Uso:
#   .\iniciar_painel.ps1                 # usa a porta 8787
#   .\iniciar_painel.ps1 -Porta 9000      # outra porta
#   .\iniciar_painel.ps1 -Reconstruir     # forca rebuild da imagem da webapp
#
# Requisitos: Docker Desktop instalado e rodando, e a imagem gromacs-md
# (Dockerfile na raiz deste diretorio) ja construida pelo menos uma vez -
# ela e construida automaticamente aqui se ainda nao existir.
# =============================================================================
param(
    [int]$Porta = 8787,
    [switch]$Reconstruir
)

$ErrorActionPreference = "Stop"
$raiz = $PSScriptRoot
$imagemGromacs = "gromacs-md:2025.5-gpu"
$imagemWebapp = "gromacs-webapp:latest"

# Roda um comando nativo com a saida descartada, sem que
# $ErrorActionPreference = "Stop" (valido no resto do script) transforme uma
# saida de erro ESPERADA (ex.: "docker info" com o Docker parado) num erro
# terminante antes do "if ($LASTEXITCODE...)" poder dar uma mensagem clara.
function Invoke-Silencioso {
    param([Parameter(ValueFromRemainingArguments = $true)][string[]]$Args)
    $anterior = $ErrorActionPreference
    $ErrorActionPreference = "Continue"
    try { & $Args[0] @($Args[1..($Args.Count - 1)]) *> $null } finally { $ErrorActionPreference = $anterior }
    return $LASTEXITCODE
}

if (-not (Get-Command docker -ErrorAction SilentlyContinue)) {
    throw "Docker nao encontrado no PATH. Instale/abra o Docker Desktop primeiro."
}
if ((Invoke-Silencioso docker info) -ne 0) { throw "O Docker Desktop nao parece estar rodando." }

# "docker images -q" (em vez de "docker image inspect"): nao escreve nada em
# stderr quando a imagem nao existe, so devolve a lista vazia. Com
# $ErrorActionPreference = "Stop", QUALQUER saida de erro de um comando
# nativo e tratada como erro terminante mesmo redirecionada ("2>$null" e
# "*> $null" NAO evitam isso) - por isso evitar aqui um comando que
# escreveria "No such image" em stderr no caso normal da imagem nao existir.
$temGromacs = [bool](docker images -q $imagemGromacs)
if ($Reconstruir -or -not $temGromacs) {
    Write-Host ">> Construindo a imagem $imagemGromacs (pode demorar na primeira vez)..." -ForegroundColor Cyan
    docker build -t $imagemGromacs "$raiz"
    if ($LASTEXITCODE -ne 0) { throw "Falha ao construir a imagem $imagemGromacs (ver saida acima)." }
}

$temWebapp = [bool](docker images -q $imagemWebapp)
if ($Reconstruir -or -not $temWebapp) {
    Write-Host ">> Construindo a imagem $imagemWebapp..." -ForegroundColor Cyan
    docker build -t $imagemWebapp "$raiz\webapp"
    if ($LASTEXITCODE -ne 0) { throw "Falha ao construir a imagem $imagemWebapp (ver saida acima)." }
}

# Mesmo motivo acima: so remove se o container existir, para nao chamar um
# "docker rm" que escreveria "No such container" em stderr no caso normal
# dele nao existir ainda.
if ([bool](docker ps -aq --filter "name=^gromacs-webapp$")) {
    docker rm -f gromacs-webapp *> $null
}

# GPU NVIDIA no host? Sem ela, as simulacoes rodam em CPU.
$hostGpu = if (Get-Command nvidia-smi -ErrorAction SilentlyContinue) { "1" } else { "0" }
Write-Host ">> Subindo o painel em http://localhost:$Porta ..." -ForegroundColor Cyan
docker run -d --name gromacs-webapp -p "${Porta}:8787" `
    -v //var/run/docker.sock:/var/run/docker.sock `
    -v "${raiz}:/data" `
    -e HOST_PROJECT_DIR="$raiz" `
    -e DATA_DIR=/data `
    -e GROMACS_IMAGE=$imagemGromacs `
    -e HOST_GPU=$hostGpu `
    $imagemWebapp | Out-Null
if ($LASTEXITCODE -ne 0) { throw "Falha ao subir o container gromacs-webapp (ver saida acima)." }

Start-Sleep -Seconds 2
Write-Host ""
Write-Host "Painel pronto: http://localhost:$Porta" -ForegroundColor Green
Write-Host "(para parar: docker stop gromacs-webapp)"
