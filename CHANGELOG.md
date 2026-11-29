# Histórico de versões do MDeep

Versão atual: **2.4.0** (ver também `VERSION` e `webapp/versao.json`, que o painel lê).

Convenção: `MAIOR.MENOR.CORREÇÃO`. A versão de cada release fica em `VERSION` e em
`webapp/versao.json`, que alimenta o rodapé do painel, o relatório e o pacote de download.

---

## 2.4.0 — 2026-11-27

### Novidades

- **Estrutura química 2D do ligante.** O ligante é desenhado em 2D, com SMILES, fórmula e número de
  átomos pesados, para conferir se é a molécula que se pretende simular:
  - na tela de inspeção, ao escolher o ligante ou trocar a carga (`POST /api/ligante-2d`);
  - no painel de resultados de cada simulação (`GET /api/jobs/<id>/ligante-2d`);
  - no relatório, na seção 4b, com o desenho e o SMILES.
  O desenho é gerado na criação da simulação, com RDKit, a partir dos mesmos átomos que vão para
  a simulação. As ordens de ligação são inferidas pela geometria e pela carga líquida informada.
  Se o RDKit falhar, a simulação segue normalmente e o painel mostra uma mensagem.

### Testado

- Encadeamento do servidor (endpoints, gravação do desenho na pasta da réplica, erros e resposta
  sem ligante), com o RDKit substituído por uma versão falsa, só para isso.
- Sintaxe de `app.js`, `i18n.js` e `analise_md.py`.

### Não testado

- **A química em si não foi testada:** o RDKit não estava disponível no ambiente de preparo. Antes
  de confiar no desenho, rode uma simulação conhecida e confira o SMILES e o desenho contra a
  estrutura original.
- Não houve teste em navegador nem geração de relatório com o desenho.

---

## 2.3.0 — 2026-11-27

### Correção

- **Estrutura inicial não carregava ao informar um código PDB.** O visualizador abria o código com
  `rcsb://`, deixando o próprio navegador buscar o arquivo no RCSB, o que falhava onde o RCSB não
  era alcançado ou era bloqueado. Agora o painel baixa o PDB pelo servidor, que devolve o texto, e o
  visualizador abre esse texto (`Blob`). Com arquivo enviado, o comportamento não muda.

### Testado

- Sintaxe de `webapp/static/app.js` verificada com Node.
- `/api/inspect` com código PDB, com o download do RCSB simulado pelo `1aki.pdb` do pacote: devolve o
  texto completo e a lista de cadeias. Com arquivo enviado, não devolve texto extra.
- Não houve teste no navegador com acesso real ao RCSB.

---

## 2.2.0 — 2026-11-27

### Correção

- **Vídeo da trajetória com resolução baixa.** O vídeo era gravado do canvas do NGL, que tem o
  tamanho da caixa na tela (420 px de altura). Durante a gravação, o desenho passa a ter pelo menos
  1920 px de largura (no máximo 3840), com o mesmo enquadramento. Só a resolução interna do renderer
  muda; o layout da página não. O bitrate passa a ser de 12 Mbps. Ao terminar, o visualizador volta
  ao tamanho da tela.

### Testado

- Sintaxe JavaScript de `webapp/static/app.js` verificada com Node.
- Não houve teste em navegador: a causa foi identificada pelo código. Confira a resolução do vídeo
  baixado depois de uma gravação.

---

## 2.1.0 — 2026-11-27

Primeira versão do MDeep avulso a receber o código desenvolvido dentro da plataforma GAIA
(releases 3.76.0 a 3.83.0 da GAIA; esses números são da GAIA, não do MDeep).

### Mudanças de comportamento (atenção para quem usa a 2.0.0)

- **MM-PBSA fora do fluxo principal.** Na 2.0.0, MM-PBSA e MM-GBSA rodavam sempre.
  Agora roda só o MM-GBSA (`MMPBSA=1`). O MM-PBSA é análise extra, ou pode voltar ao fluxo
  principal com `MMPBSA_PB=1`. *(GAIA 3.79.0)*
- **Armazenamento enxuto por padrão.** Ao final, `md.xtc` e `md_centralizada.xtc` são
  apagados, e ficam `md_proteina.xtc` (proteína e ligante a cada 10 ps) e `md_agua_100ps.xtc`
  (sistema completo a cada 100 ps). Para manter a trajetória inteira, use
  `ARMAZENAMENTO=completo`. *(GAIA 3.80.0)*
- **Opções de GPU ligadas por padrão:** `-update gpu`, `-pmefft gpu`, grafos CUDA e
  `NSTLIST_GPU`/`GPU_THREADS_MAX` (cada uma pode ser desligada com `0`).
  *(GAIA 3.80.1 e 3.82.0)*

### Novidades

- **20 análises extras**, escolhidas depois da simulação e gravadas em relatório separado
  (PDF e Markdown). Inclui MM-PBSA e uma decomposição do MM-GBSA por resíduo (experimental).
  *(GAIA 3.79.0)*
- **Análises em paralelo:** as automáticas usam `ANALISE_NP` processos; o MM-GBSA usa
  `MMPBSA_NP` processos MPI. *(GAIA 3.83.0)*
- **Progresso ao vivo no console:** passo, tempo simulado, percentual, ns/dia e tempo restante,
  a cada `INTERVALO_PROGRESSO` segundos (padrão 60). *(GAIA 3.80.2)*
- **Ligante em PDBQT, MOL2, SDF/MOL e PDB**, com escolha da conformação quando o arquivo traz
  várias poses. *(GAIA 3.76.3)*
- **Ligante em arquivo à parte**, junto com a estrutura. *(GAIA 3.76.2)*
- **Visualização da caixa:** o sistema preparado abre numa segunda janela 3D (conversão de
  `.gro` para PDB em `webapp/gro.py`). *(GAIA 3.76.1)*
- **Controle de jobs desde o início** e **retomada automática** ao reiniciar o painel
  (`MDEEP_RETOMAR_AO_INICIAR`, ligada por padrão). *(GAIA 3.78.0)*
- **Cadeias que não se separam** corrigidas na preparação. *(GAIA 3.78.0)*
- **Réplica que fica "Na fila" para sempre** corrigida. *(GAIA 3.76.4)*
- **Reparo de PDB sem renomear arginina:** a arginina não muda de nome (ARN/ARGN) em
  `reparar_pdb.py`, porque renomeá-la abortava o `pdb2gmx` com AMBER99SB-ILDN e neutralizava
  arginina sem motivo no CHARMM36. *(cópia da GAIA, entre as releases 3.76.0 e 3.83.0)*
- **Painel mostra cancelada e falhou** como estados próprios, com a causa tirada de
  `pipeline.log`. *(cópia da GAIA)*

### Empacotamento

- Removidas as referências à plataforma GAIA em comentários e mensagens de erro.
- Lançadores avulsos (`iniciar_painel.*`, `executar_*`) e PDBs de exemplo mantidos.
- `executar_md.sh` passa a repassar `ARMAZENAMENTO`, `INTERVALO_PROGRESSO` e `ANALISE_NP`.
  O `executar_dinamica.ps1` ainda **não** repassa essas variáveis.
- Incluídos `.dockerignore`, `VERSION` e este changelog.

### Pendências conhecidas

- Não executada de ponta a ponta neste pacote (sem Docker no ambiente de preparo). Teste com
  uma simulação curta, com e sem ligante, antes de usar em produção.
- Sem arquivo de licença. A pasta `charmm36-jul2022.ff/` tem termos próprios do MacKerell Lab.

---

## 2.0.0 — 2026-11-15

Versão avulsa de referência, anterior à integração com a GAIA. Rodava MM-PBSA e MM-GBSA no
fluxo principal, com armazenamento completo da trajetória, sem análises extras e sem leitura de
ligante em PDBQT.
