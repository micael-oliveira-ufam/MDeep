# Dinâmica molecular com GROMACS (Docker + GPU)

Desenvolvido por Micael Davi Lima de Oliveira.

Ambiente Docker para rodar dinâmica molecular com o GROMACS, acelerado por
GPU NVIDIA (CUDA), com suporte a ligante (fármaco) via GAFF2/AM1-BCC, escolha
de campo de força/modelo de água/geometria da caixa, energia de ligação por
MM-GBSA (com MM-PBSA como análise extra) e análise automatizada publicação-pronta: RMSD, RMSF, raio
de giro, SASA, pontes de hidrogênio, **PCA da dinâmica essencial, paisagem
de energia livre conformacional, frequência de contato por resíduo com o
ligante (quais aminoácidos predominam no sítio de ligação e em que % dos
quadros)**, gráficos num tema limpo/moderno (300 dpi) e um **relatório em
PDF** reunindo tudo. Tem também um painel web (navegador) para rodar sem
linha de comando, com triplicata automática, acompanhamento do progresso,
**um terminal em tempo real** (a saída do GROMACS e do resto do pipeline,
igual a acompanhar pelo terminal, atualizada a cada ~2,5s, inclusive os
blocos de energia que o `mdrun` imprime periodicamente) e pausa/recuperação
em caso de queda de energia.

Antes da topologia, o pipeline também repara automaticamente átomos pesados
faltantes em cadeias laterais (comum em resíduos flexíveis/expostos ao
solvente em estruturas de raio-X, ex. argininas e lisinas) usando o
[PDBFixer](https://github.com/openmm/pdbfixer) seguido de uma minimização de
energia local a vácuo (OpenMM/AMBER14) — sem esse reparo, o `gmx pdb2gmx`
recusa a estrutura com "atom X ... not found". Não insere resíduos/loops
inteiros ausentes do cristal (isso mudaria a sequência simulada, uma decisão
que o pipeline não toma em silêncio).

Três formas de usar:

* **Painel web** (`iniciar_painel.ps1` / `.bat` / `.sh`) — sobe uma
  interface em `http://localhost:8787` onde dá para subir a proteína/ligante,
  escolher os parâmetros, rodar 1 ou 3 réplicas, acompanhar o progresso,
  pausar/retomar e ver os resultados. **Recomendado para a maioria dos
  casos.**
* **Um comando no Windows, sem WSL/bash** (`executar_dinamica.ps1` / `.bat`)
  — constrói a imagem Docker (se faltar) e roda uma simulação completa num
  só comando; baixa o `.pdb` do RCSB automaticamente se for só o código.
  Pensado para rodar numa máquina nova, sem passo manual nenhum — ver
  [Reprodutibilidade em outra máquina](#reprodutibilidade-em-outra-máquina).
* **Linha de comando em Linux/macOS/WSL** (`executar_md.sh`) — o mesmo,
  mas em bash, com os parâmetros em variáveis de ambiente.

As duas formas usam a mesma imagem Docker (`gromacs-md:2025.5-gpu`,
construída a partir do `Dockerfile` deste diretório) — o painel só lança essa
imagem automaticamente, um container por réplica.

## Sistemas operacionais: Windows, Linux e macOS

A ferramenta roda dentro de contêineres Docker, então o mesmo código funciona
nos três sistemas. O que muda é o launcher e a parte de GPU.

| Sistema | Instalar | Iniciar o painel | GPU |
|---|---|---|---|
| **Windows** 10/11 | Docker Desktop com WSL2 | `iniciar_painel.bat` (duplo-clique) | NVIDIA, com driver do Windows |
| **Linux** | Docker Engine, usuário no grupo `docker` | `./iniciar_painel.sh` | NVIDIA + NVIDIA Container Toolkit |
| **macOS** | Docker Desktop | `./iniciar_painel.sh` | não há CUDA no macOS: roda em CPU |

Detalhes por sistema:

* **Windows:** os scripts `.ps1`/`.bat` detectam a GPU com `nvidia-smi` e
  passam essa informação ao painel. Sem GPU, a simulação roda em CPU.
* **Linux:** o painel e as simulações rodam com o seu usuário (`id -u`/`id -g`),
  para os arquivos de `web_jobs/` não ficarem com dono `root`. O grupo do
  socket do Docker é adicionado automaticamente. Se o `docker` exigir `sudo`,
  adicione seu usuário ao grupo com `sudo usermod -aG docker $USER` e faça
  logout/login.
* **macOS:** no Mac não há GPU NVIDIA, então `GPU` cai para CPU
  automaticamente. Em Macs com chip Apple Silicon (M1 em diante) as imagens
  são x86_64 e rodam por emulação, o que deixa a compilação do GROMACS e as
  simulações mais lentas. O Docker Desktop precisa ter a pasta do projeto
  liberada em *Settings → Resources → File sharing* (por padrão, `/Users` já é).

Em qualquer sistema, a linha de comando (`executar_md.sh` no Linux/macOS e
`executar_dinamica.ps1` no Windows) também detecta a GPU sozinha.

**Testado:** este pacote foi validado apenas no Windows, com GPU NVIDIA. Linux
e macOS estão implementados e os scripts de shell passam na checagem de
sintaxe, mas o fluxo completo ainda não foi executado nesses sistemas.

## Requisitos

* **Docker** instalado e em execução.
  * **Windows**: [Docker Desktop](https://www.docker.com/products/docker-desktop/),
    com o backend **WSL2** (padrão nas instalações recentes). Não precisa de
    WSL para nada além disso — os scripts `.ps1` rodam direto no PowerShell.
  * **Linux**: Docker Engine (`docker.io`/`docker-ce`) + o usuário no grupo
    `docker` (ou `sudo`).
  * **macOS**: Docker Desktop (sem GPU NVIDIA disponível — ver abaixo).
* **GPU NVIDIA** (opcional, mas fortemente recomendada — a dinâmica roda
  várias vezes mais rápido com GPU do que só em CPU):
  * Driver NVIDIA atualizado no host (não dentro de nenhum container).
  * **Windows**: o Docker Desktop com WSL2 já expõe a GPU automaticamente ao
    container quando o driver NVIDIA para Windows está instalado — não é
    preciso instalar nada a mais dentro do WSL.
  * **Linux nativo**: o [NVIDIA Container
    Toolkit](https://docs.nvidia.com/datacenter/cloud-native/container-toolkit/latest/install-guide.html)
    (`nvidia-ctk`), que ensina o Docker a enxergar a GPU (`docker run --gpus all`).
  * Sem GPU, tudo funciona do mesmo jeito, só mais lento (a imagem foi
    compilada com suporte a CUDA, mas cai para CPU quando `GPU=0` ou quando
    não há GPU visível).
* Espaço em disco: a imagem com GROMACS + AmberTools + acpype + gmx_MMPBSA
  fica em torno de alguns GB; cada simulação gera, em geral, algumas
  centenas de MB a poucos GB de trajetória, dependendo da duração.

## Uso rápido: painel web

### Windows, com duplo-clique (sem abrir terminal)

Dê duplo-clique em **`iniciar_painel.bat`**. Ele chama o `iniciar_painel.ps1`
com `-ExecutionPolicy Bypass`, então funciona mesmo que a execução de
scripts PowerShell esteja desabilitada no resto do sistema; a janela do
`cmd` fica aberta se der erro, para dar tempo de ler a mensagem.

### Windows (PowerShell)

```powershell
.\iniciar_painel.ps1
```

### Linux, macOS ou dentro do WSL (bash)

```bash
./iniciar_painel.sh
```

Todos têm o mesmo comportamento: constroem as imagens `gromacs-md` e
`gromacs-webapp` na primeira vez (demora alguns minutos; depois disso é
reaproveitada), sobem o container `gromacs-webapp` e deixam o painel em
**http://localhost:8787**.

Opções (equivalentes nos três):

```bat
iniciar_painel.bat -Porta 9000          # outra porta
iniciar_painel.bat -Reconstruir         # força rebuild das imagens
```

```powershell
.\iniciar_painel.ps1 -Porta 9000        # outra porta
.\iniciar_painel.ps1 -Reconstruir       # força rebuild das imagens
```

```bash
./iniciar_painel.sh --porta=9000        # outra porta
./iniciar_painel.sh --reconstruir       # força rebuild das imagens
```

Para parar o painel:

```bash
docker stop gromacs-webapp
```

No painel: envie a proteína (arquivo `.pdb` ou código do PDB, ex. `1aki`),
opcionalmente um ligante (arquivo PDB, PDBQT, MOL2 ou SDF/MOL, ou um `HETATM`
co-cristalizado, ou pelo código de 3 letras do resíduo), escolha campo de força, modelo de água,
geometria da caixa, se quer calcular MM-PBSA/MM-GBSA e se quer 1 ou 3
réplicas (triplicata). O progresso de cada réplica é mostrado em tempo real;
dá para pausar (grava o checkpoint do GROMACS e some o container) e retomar
depois — inclusive depois de uma queda de energia ou reinício do computador,
já que o estado fica em disco, não em memória.

Em "📊 Ver resultados" de qualquer réplica, a seção "Execução em tempo real"
mostra a saída bruta do pipeline (igual a um terminal: cada comando do
GROMACS, os grupos de átomos, os blocos de energia do `mdrun`, o progresso
do MM-PBSA/MM-GBSA quando habilitado), rolando automaticamente, desde a
primeira etapa — não precisa esperar ter gráfico ou relatório para acompanhar.

## Uso rápido: um comando no Windows (sem WSL/bash)

```powershell
.\executar_dinamica.ps1 -Pdb 1AKI
```

ou, por duplo-clique / `cmd.exe`:

```bat
executar_dinamica.bat -Pdb 1AKI
```

Constrói a imagem `gromacs-md:2025.5-gpu` se ainda não existir (compila o
GROMACS do zero — demora só na primeira vez), baixa `1AKI.pdb` do RCSB para
a pasta atual se ele ainda não estiver lá, e roda a dinâmica. Outros
exemplos:

```powershell
.\executar_dinamica.ps1 -Pdb 1AKI -MdNs 10                        # 10 ns de produção
.\executar_dinamica.ps1 -Pasta .\minha_pasta -Pdb meu.pdb         # .pdb já em disco
.\executar_dinamica.ps1 -Pdb 3HTB -Ligante JZ4 -LiganteCarga 0    # com ligante
.\executar_dinamica.ps1 -Pdb 1AKI -FF oplsaa -Water tip4p -BoxType cubic
.\executar_dinamica.ps1 -Pdb 1AKI -SemGpu                         # força CPU
.\executar_dinamica.ps1 -Pdb 1AKI -Reconstruir                    # força rebuild da imagem
```

Sem `-Pdb`, usa o único `.pdb` que achar em `-Pasta` (erro se houver mais de
um, ou nenhum). Os parâmetros (`-FF`, `-Water`, `-BoxType`, `-BoxDist`,
`-SaltConc`, `-Temp`, `-Press`, `-NvtPs`, `-NptPs`, `-Seed`, `-Nt`) têm os
mesmos nomes e padrões das variáveis de ambiente do `executar_md.sh`, só com
a primeira letra maiúscula.

## Uso rápido: linha de comando em Linux/macOS/WSL (sem o painel)

```bash
./executar_md.sh CAMINHO_COM_O_PDB
```

Sem argumento, usa o diretório atual; o `.pdb` é detectado automaticamente
(se houver mais de um na pasta, informe `PDB=arquivo.pdb`). Parâmetros vêm
por variável de ambiente:

```bash
MD_NS=10 ./executar_md.sh ~/simulacoes/lisozima        # 10 ns de produção
PDB=1aki.pdb TEMP=310 NT=8 ./executar_md.sh .
LIGAND=JZ4 LIGAND_CHARGE=0 ./executar_md.sh .           # com ligante
RECONSTRUIR=1 ./executar_md.sh .                        # força rebuild da imagem
```

Variáveis aceitas (padrão entre parênteses): `PDB`, `FF` (amber99sb-ildn),
`WATER` (tip3p), `BOX_TYPE` (dodecahedron), `BOX_DIST` (1.0 nm), `SALT_CONC`
(0.15 M), `TEMP` (300 K), `PRESS` (1.0 bar), `NVT_PS` (100), `NPT_PS` (100),
`MD_NS` (1), `SEED` (2026), `NT` (0 = automático), `GPU` (1 = usa a GPU via
`--gpus all`; 0 = força CPU), `KEEP_HETATM` (0), `LIGAND` (vazio =
autodetecção de um HETATM que não seja água/íon/aditivo de cristalização;
ou o código de 3 letras do resíduo, ex. `LIGAND=JZ4`), `LIGAND_CHARGE` (0 =
carga líquida formal do ligante), `OUTDIR` (`md_<nome do pdb>`).

Variáveis novas: `ARMAZENAMENTO` (`enxuto`; `completo` mantém `md.xtc` inteiro),
`INTERVALO_PROGRESSO` (`60`, segundos entre as linhas de progresso), `ANALISE_NP`
(todos os núcleos; `1` = serial), `MMPBSA` (`1`: o MM-GBSA roda no fluxo principal;
`0` = pula) e `MMPBSA_PB` (`0`: o MM-PBSA é opcional, como análise extra ou com
`MMPBSA_PB=1`).

Este script também é executável em WSL; no Windows "puro" (sem WSL/bash),
use o `executar_dinamica.ps1`/`.bat` da seção anterior.

## Reprodutibilidade em outra máquina

Para rodar isto numa máquina nova (outro computador Windows), sem nenhum
passo manual além de instalar o Docker Desktop:

1. Copie esta pasta (ou o zip do projeto) para a máquina nova.
2. Instale e abra o Docker Desktop (com o backend WSL2, que é o padrão).
   Com GPU NVIDIA, instale o driver NVIDIA normal do Windows — não precisa
   de mais nada dentro do WSL para a GPU aparecer no container.
3. Rode `executar_dinamica.bat -Pdb <código ou arquivo>` (ou
   `iniciar_painel.bat` para usar pelo navegador).

O script constrói a imagem Docker do zero na primeira vez (todas as
dependências — GROMACS, AmberTools, acpype, gmx_MMPBSA, PDBFixer/OpenMM,
MDAnalysis, matplotlib — ficam fixadas no `Dockerfile`, puxadas de fontes
públicas: ftp.gromacs.org e conda-forge/PyPI),
baixa o `.pdb` que faltar e roda a simulação, sem precisar editar nada à
mão. **O que não é garantido** nessa reprodução: a velocidade (depende da
GPU/CPU da máquina) e, se o GROMACS 2025.5 ou alguma dependência saírem do
ar nas fontes originais, o build pode falhar — não há um espelho local das
dependências.

**Testado nesta máquina** (Windows 11, Docker Desktop, GPU RTX 5060 Ti):
`executar_dinamica.ps1` rodou de ponta a ponta — build da imagem, GPU
detectada e usada no `mdrun`, as 9 etapas do pipeline (limpeza do PDB,
topologia, caixa, solvatação, íons, minimização, NVT, NPT, produção) e a
análise automatizada (RMSD, RMSF, raio de giro, SASA, pontes de hidrogênio,
relatório), terminando com código de saída 0. `iniciar_painel.ps1` também
foi testado de ponta a ponta: build da imagem `gromacs-webapp`, container
sobe e responde `HTTP 200` na porta escolhida. **Não testado**: uma máquina
Windows totalmente nova e sem nenhum cache de camadas Docker (aqui o build
reaproveitou cache de uma imagem construída antes nesta mesma máquina, então
o tempo real do primeiro build — que compila o GROMACS do zero — não foi
medido); o `iniciar_painel.sh`/`.bat` em Linux/macOS/WSL; e uma simulação com
ligante ou com MM-PBSA calculado de fato (testada à parte, em sessões
anteriores, com 3HTB+JZ4 e com o complexo Barnase-Barstar).

## O que sai no final

Na pasta de saída (`md_<nome>/` por padrão): os arquivos do GROMACS de cada
etapa (`em.*`, `nvt.*`, `npt.*`, `md.*`), a pasta `analise/` com os gráficos
e `relatorio_analise.md`/`relatorio_analise.pdf` com tudo reunido. Os
gráficos incluem RMSD, RMSF, raio de giro, SASA, pontes de hidrogênio e,
quando há trajetória suficiente (`md.tpr`+`md_centralizada.xtc`):

* **PCA da dinâmica essencial** (`analise/pca.png`) — projeção da trajetória
  nos dois primeiros componentes principais das coordenadas C-alfa, coloridos
  pelo tempo (Amadei, Linssen & Berendsen, *Proteins* 17(4):412-425, 1993).
* **Paisagem de energia livre conformacional** (`analise/paisagem_energia_livre.png`)
  — inversão de Boltzmann (ΔG = -kT·ln P) da densidade (KDE gaussiano) no
  plano PC1×PC2; indicador visual de quantos "poços" conformacionais a
  trajetória visitou, não uma energia livre absoluta.
* **Resíduos que mais interagem com o ligante** (`analise/interacoes_residuos.png`,
  só quando há ligante) — % dos quadros da trajetória em que cada resíduo
  tem algum átomo pesado a menos de 4 Å do ligante; um indicador de
  frequência espacial, não um critério químico (não distingue ponte de H,
  hidrofóbico, empilhamento aromático etc.).
* **Energia de ligação MM-PBSA/MM-GBSA em gráfico** (`analise/mmpbsa_energia.png`,
  pasta `mmpbsa/`) — média ± SEM (em bloco, a estimativa que o próprio
  gmx_MMPBSA recomenda) de cada método, e a convergência quadro a quadro,
  em vez do `.dat` bruto do gmx_MMPBSA (que continua disponível para quem
  quiser os números completos).

O `relatorio_analise.pdf` reúne a página de resumo (parâmetros da execução,
médias de energia de ligação, resíduos mais frequentes no contato) e todos
os gráficos acima, prontos para anexar a um relatório ou apresentação.

Também sai `trajetoria_visual.pdb` — a trajetória de produção reduzida
(até 80 quadros, sem água, para o arquivo não ficar enorme) usada pelo
visualizador 3D do painel.

A trajetória segue o modo de armazenamento. No padrão, `enxuto`, o pipeline grava
`md_proteina.xtc` com `md_proteina_ref.pdb` (proteína e ligante a cada 10 ps) e
`md_agua_100ps.xtc` (sistema completo a cada 100 ps). No modo `completo`, mantém
`md.xtc` e `md_centralizada.xtc`, que são de 10 a 30 vezes maiores. No modo `enxuto`,
`md.xtc` e `md_centralizada.xtc` só são apagados depois que os três arquivos novos
existem e depois de todas as análises automáticas e do MM-GBSA. As análises extras
usam a trajetória que estiver disponível.

## Interface: etapas, idioma e opções

O formulário do painel segue quatro etapas:

1. **Estrutura** — envie um `.pdb` ou digite um código do RCSB e clique em
   *Inspecionar*. O painel lista as cadeias (com resíduos e átomos) e os
   grupos HETATM que não são água, e mostra a estrutura de partida com o
   ligante em bola-e-bastão.
2. **Interação a analisar** — *Detectar automaticamente*, *Proteína–ligante*,
   *Proteína–proteína* (exige exatamente 2 cadeias) ou *Só proteína (apo)*.
   Desmarcar uma cadeia a deixa de fora da simulação.
3. **Preparação** — pH para protonação, completar átomos faltantes das
   cadeias laterais, e modelagem de loops faltantes (experimental, desligada
   por padrão, pois altera a sequência simulada).
4. **Simulação** — ensemble da produção (NPT ou NVT), réplicas, duração e
   parâmetros avançados. O idioma do relatório PDF é escolhido aqui.

A interface está em inglês por padrão; o seletor **EN / PT** no topo troca
tudo e a escolha fica salva no navegador.

Sobre o **pH**: o pKa de cada resíduo titulável (Asp, Glu, His, Cys, Lys, Arg)
é previsto pelo **PROPKA 3** (Olsson et al., *J Chem Theory Comput* 7:525–537,
2011; Søndergaard et al., *J Chem Theory Comput* 7:2284–2295, 2011), a mesma
ferramenta usada pelo PDB2PQR. Com o pKa de cada resíduo, o estado de
protonação é escolhido no pH pedido (protonado quando pH < pKa para ácidos e
bases; neutro quando pH > pKa para bases e tióis). Se o PROPKA falhar, o
reparo falha: não há fallback para valores tabelados. A tabela
`protonacao_propka.tsv` (cadeia, resíduo, pKa e estado escolhido) fica na pasta
de saída e aparece no relatório. Cisteínas em ponte dissulfeto e as
extremidades (N/C-terminal) seguem o padrão do pdb2gmx.

## Campo de força CHARMM36

O campo de força **CHARMM36 (jul2022)** está incluído na imagem (diretório
`charmm36-jul2022.ff/`, obtido do MacKerell Lab). Ele vale para proteína
sozinha (modo apo) e proteína–proteína. **Não aceita ligante neste pipeline:**
o ligante é parametrizado com GAFF2, do AMBER, e não há um conjunto consistente
para misturar com proteína em CHARMM (o CHARMM exige CGenFF para ligantes).
Para ligante, use AMBER99SB-ILDN ou outro campo AMBER.

## Download dos resultados e versão

Em cada réplica, o botão **⬇ Baixar todos os resultados (.zip)** compacta a
pasta inteira da execução: entrada (PDB, parâmetros, estrutura inicial),
trajetória, gráficos, relatórios (PDF e Markdown), energia de ligação e logs,
com um `LEIA-ME_README.txt` que traz versão, ano e data da última atualização.
A versão fica em `webapp/versao.json` (versão 2.4.0, ano 2026, última
atualização 2026-11-27) e aparece no rodapé, no relatório e no pacote.

## Relatório em PDF

O relatório traz, para cada gráfico, o texto que explica o que a grandeza
é e como lê-la: parâmetros da simulação com o significado de cada um,
composição do sistema (átomos, resíduos, águas, íons, ligante e volume da
caixa), estrutura inicial, equilíbrio, RMSD, RMSF, raio de giro, SASA,
pontes de hidrogênio, resíduos em contato com o ligante, PCA e paisagem
de energia livre, e MM-PBSA/MM-GBSA com a tabela de médias e erros.

## Visualizador 3D (NGL) e vídeo da trajetória

O painel mostra a estrutura (e a trajetória, quando `trajetoria_visual.pdb`
existe) com o [NGL](https://github.com/nglviewer/ngl) — o mesmo visualizador
por trás do NGLView (Jupyter) e do tipo usado pelo RCSB PDB desde que
substituiu o applet antigo. O arquivo `ngl.js` é servido pelo próprio painel
(`webapp/static/ngl.js`), não baixado de um CDN externo: numa tentativa
anterior com outra biblioteca carregada por CDN, a tela as vezes ficava
preta — fica mais confiável sem depender de um domínio externo responder.

Com trajetória disponível, aparecem dois botões:

* **▶ Reproduzir / ⏸ Pausar** — anima os quadros em loop.
* **Barra de tempo** — mostra o instante atual em ns (o tempo real de cada
  quadro, lido da linha `TITLE` do PDF gerado pelo GROMACS) e permite
  arrastar para qualquer ponto da trajetória.
* **🎬 Exportar vídeo (.webm)** e **🎬 Exportar vídeo (.mp4)** — gravam uma
  volta completa da animação (`MediaRecorder` + `canvas.captureStream`, tudo
  no navegador) e baixam o arquivo. O `.mp4` depende do navegador: Chrome e
  Edge recentes gravam direto; onde não houver suporte, o botão fica
  desabilitado e o `.webm` continua disponível (converta com
  `ffmpeg -i trajetoria.webm trajetoria.mp4`).

## Estrutura química 2D do ligante

O ligante aparece desenhado em 2D, com SMILES e fórmula, na tela de inspeção (e ao trocar o ligante ou a carga), no painel de resultados e no relatório (seção 4b). Serve para conferir se é a molécula que você pretendia simular. As ordens de ligação são inferidas a partir das coordenadas 3D e da carga líquida: confira a carga, porque ela muda o desenho.

## Análises adicionais

Depois que a simulação termina, o painel oferece 20 análises extras. Elas rodam
sobre a trajetória pronta, uma requisição de cada vez, e entram num relatório
separado (PDF e Markdown). As análises essenciais e o MM-GBSA já fazem parte da
execução.

| Análise | Grupo | Custo | Exige |
|---|---|---|---|
| Convergência e deriva | dinâmica | rápida | qualquer |
| Estrutura secundária no tempo (DSSP) | estrutura | média | qualquer |
| Ramachandran (phi/psi) | estrutura | rápida | qualquer |
| Forma: asfericidade e anisotropia | estrutura | rápida | qualquer |
| Contatos nativos (Q) | estrutura | média | qualquer |
| Flexibilidade como fator B (PDB para colorir em 3D) | dinâmica | rápida | qualquer |
| Matriz de RMSD 2D | dinâmica | média | qualquer |
| Agrupamento conformacional | dinâmica | média | qualquer |
| Dinâmica essencial (PCA) e paisagem | dinâmica | média | qualquer |
| Correlação cruzada dinâmica (DCCM) | dinâmica | média | qualquer |
| RMSD por cadeia | dinâmica | rápida | duas ou mais cadeias proteicas |
| Ocupação das pontes de hidrogênio | interação | lenta | qualquer |
| Pontes salinas | interação | média | qualquer |
| Interface entre cadeias | interação | média | duas ou mais cadeias proteicas |
| Camada de hidratação | solvente | média | qualquer |
| Distribuição radial da água (g(r)) | solvente | média | qualquer |
| Mobilidade do ligante | ligante | rápida | ligante |
| Ligante no bolso | ligante | rápida | ligante |
| MM-PBSA (Poisson-Boltzmann) | energia | lenta | complexo (grupos de energia) |
| Decomposição do MM-GBSA por resíduo (experimental) | energia | lenta | complexo (grupos de energia) |

## Origem desta versão

Esta cópia foi tirada da pasta `mdeep/` da GAIA 3.86.0, que guarda o código mais recente
do MDeep disponível aqui. Em relação à cópia avulsa anterior (última atualização
2026-11-15), as mudanças são as registradas nas notas de versão da GAIA 3.76.0 a 3.83.0.
Esses números são da GAIA, não do MDeep. Referências à plataforma GAIA em comentários e
mensagens de erro foram trocadas por instruções do pacote avulso, e os lançadores e
exemplos do pacote avulso foram mantidos.

**Atenção:** esta versão não foi executada de ponta a ponta neste pacote. Os testes
descritos acima valem para a versão anterior. Antes de usar em produção, rode uma
simulação curta (com e sem ligante) e confira os resultados.

## Observações

* A primeira execução demora mais porque a imagem Docker é construída do
  zero (compila o GROMACS com CUDA, baixa o AmberTools etc.); as próximas são
  rápidas, a imagem já fica pronta.
* O painel web lança um container por réplica no mesmo daemon Docker do
  host (monta `/var/run/docker.sock`), por isso as simulações continuam
  rodando mesmo que a aba do navegador seja fechada — o painel só mostra o
  estado, não é quem está rodando a dinâmica.
* Todas as simulações (inclusive as de uma triplicata) são enfileiradas e
  rodam uma de cada vez, nunca em paralelo, para não disputar a mesma GPU.
