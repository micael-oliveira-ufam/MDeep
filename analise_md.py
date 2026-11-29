#!/usr/bin/env python3
# =============================================================================
# analise_md.py - Graficos (PNG), relatorio (Markdown) e PDF detalhado a partir
# dos arquivos do pipeline run_md.sh.
#
# Uso: analise_md.py <diretorio_da_execucao> [codigo_do_ligante]
# Idioma do relatorio: variavel de ambiente REPORT_LANG (en | pt, padrao en).
#
# Um unico modelo de "blocos" (titulo, paragrafo, tabela, grafico com texto
# explicativo) alimenta o Markdown e o PDF, para os dois nunca divergirem.
#
# Metodos e referencias:
# - PCA / dinamica essencial: Amadei, Linssen & Berendsen, Proteins 17(4):412-425, 1993.
# - Paisagem de energia livre: inversao de Boltzmann (G = -kT ln P) da densidade
#   (KDE gaussiano) no plano PC1xPC2; indicador visual, nao energia livre absoluta.
# - Contatos proteina-ligante: qualquer atomo pesado do residuo a < 4 A de
#   qualquer atomo pesado do ligante; frequencia espacial, nao criterio quimico.
# - MM-PBSA/MM-GBSA: gmx_MMPBSA 1.7.1 (Valdes-Tresanco et al., JCTC 17:6281, 2021);
#   media e SEM em bloco, a estimativa primaria recomendada pelo proprio programa.
# =============================================================================
import json
import os
import re
import sys
import textwrap
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np


IDIOMA = os.environ.get("REPORT_LANG", "en").lower()
if IDIOMA not in ("en", "pt"):
    IDIOMA = "en"

PALETA = ["#2563eb", "#16a34a", "#ea580c", "#7c3aed", "#db2777", "#0d9488", "#ca8a04"]

AMINOACIDOS = {
    "ALA", "ARG", "ARN", "ASN", "ASP", "ASH", "CYS", "CYM", "CYX", "GLN", "GLU", "GLH",
    "GLY", "HIS", "HID", "HIE", "HIP", "ILE", "LEU", "LYS", "LYN", "MET", "PHE", "PRO",
    "SER", "THR", "TRP", "TYR", "VAL",
}
AGUAS = {"SOL", "HOH", "WAT"}
IONS = {"NA", "CL", "K", "MG", "CA", "ZN"}


# ---------------------------------------------------------------------------
# Textos (en/pt). Explicacoes escritas para ler um relatorio sem conhecer o
# GROMACS: o que e a grandeza, como interpretar e o que nao afirma.
# ---------------------------------------------------------------------------
TX = {
"en": {
 "title": "Molecular dynamics report",
 "generated": "Generated automatically by the GROMACS pipeline.",
 "sec_summary": "1. Summary",
 "sec_params": "2. Simulation settings",
 "sec_system": "3. System composition",
 "sec_start": "4. Starting structure",
 "sec_chem": "4b. Chemical structure of the ligand",
 "p_chem": "2D depiction of the ligand built from the simulated coordinates, with bond orders inferred from the ligand net charge ({carga}). SMILES: {smiles}. Formula: {formula}. Check that this is the molecule you intended to simulate.",
 "sec_equil": "5. Equilibration (energy, temperature, pressure, density)",
 "sec_rmsd": "6. Backbone RMSD (structural stability)",
 "sec_rmsf": "7. Per-residue fluctuation (RMSF)",
 "sec_rg": "8. Radius of gyration (global compactness)",
 "sec_sasa": "9. Solvent-accessible surface area (SASA)",
 "sec_hb": "10. Hydrogen bonds",
 "sec_lig": "11. Protein–ligand interaction",
 "sec_contacts": "12. Residues in contact with the ligand",
 "sec_pca": "13. Essential dynamics (PCA) and free-energy landscape",
 "sec_mmpbsa": "14. Binding free energy (MM-PBSA / MM-GBSA)",
 "sec_mmgbsa": "14. Binding free energy (MM-GBSA)",
 "summary_mmgbsa": "Binding free energy (MM-GBSA): {gb} kcal/mol (more negative = more favourable).",
 "extras_note": "More analyses (secondary structure, cross-correlation, clustering, salt bridges, hydration, MM-PBSA, and others) can be requested after the run, from the results panel.",
 "pca_extra": "Not computed in the automatic report. Request \"Essential dynamics (PCA) and landscape\" in the additional analyses of the results panel.",
 "sec_notes": "15. Limitations and notes",
 "lbl_param": "Parameter", "lbl_value": "Value", "lbl_meaning": "Meaning",
 "lbl_item": "Item", "lbl_count": "Count", "lbl_residue": "Residue",
 "lbl_pct": "% of frames in contact", "lbl_stat": "Statistic", "lbl_mean": "Mean",
 "lbl_sd": "SD", "lbl_min": "Min", "lbl_max": "Max", "lbl_final": "Final",
 "lbl_term": "Term", "lbl_dg": "ΔG (kcal/mol)", "lbl_sem": "SEM (block)",
 "lbl_method": "Method", "lbl_frames": "Frames analysed",
 "lbl_resid": "Residue", "lbl_flex": "RMSF (nm)", "lbl_sasa_res": "SASA (nm²)",
 "summary_intro": "This report summarises one molecular dynamics run: how the system was prepared, how it equilibrated, and the stability and interactions observed during production.",
 "summary_ligand": "Ligand {lig} was parametrised with GAFF2 and AM1-BCC charges and simulated bound to the protein.",
 "summary_apo": "No ligand was simulated: this is a protein-only run.",
 "summary_pp": "The analysis targets the interface between two protein chains.",
 "summary_mmpbsa": "Binding free energy: GB {gb} and PB {pb} kcal/mol (more negative = more favourable).",
 "p_settings": "The table lists every parameter that defines this run and what it controls. Values are the ones actually used by the pipeline.",
 "p_system": "Composition of the final solvated system (md.gro). Atoms are counted from the coordinate file; amino acids are counted as distinct residues.",
 "p_start": "This is the structure as it entered the pipeline, after chain selection and before the topology step. It shows the ligand (if any) in ball-and-stick. Hydrogens added at the chosen pH are not shown here.",
 "p_equil": "Equilibration confirms that the system was stable before production. Potential energy should decrease during minimisation; temperature should settle near the target during NVT; pressure and density should fluctuate around their averages during NPT.",
 "p_rmsd": "RMSD measures how far the backbone moves from its starting conformation after optimal superposition. A plateau means the protein settled; a steady rise means it is still drifting and production may need to be longer.",
 "p_rmsf": "RMSF measures how much each residue fluctuates around its average position. Peaks typically mark flexible loops and termini; low values mark secondary structure and the core.",
 "p_rg": "The radius of gyration is the mass-weighted root-mean-square distance of atoms from the centre. Stable values mean the protein keeps its overall size; a rising trend suggests unfolding or extension.",
 "p_sasa": "SASA is the surface area reachable by a solvent probe. Total SASA shows overall exposure; per-residue SASA shows which residues are exposed (large) and which are buried (small).",
 "p_hb": "Hydrogen bonds are counted per frame with a geometric cut-off. Intra-protein bonds reflect secondary and tertiary structure; protein–water bonds reflect hydration.",
 "p_lig": "Ligand metrics: its RMSD (fit on the protein backbone) shows whether the pose is kept; its SASA shows how buried it is; its protein hydrogen bonds show specific polar anchoring.",
 "p_contacts": "For each residue, the share of production frames in which any of its heavy atoms lies within 4 Å of any heavy atom of the ligand. This is a spatial frequency: it does not distinguish hydrogen bonds, hydrophobic or aromatic contacts.",
 "p_pca": "PCA finds the large-amplitude collective motions of the C-alpha atoms. The projection shows how the trajectory moves through those modes (coloured by time). The landscape is the Boltzmann inversion ΔG = −kT·ln P of the density in PC1×PC2: low-ΔG basins are conformations the run visited often. It is not an absolute free energy and depends on sampling.",
 "p_mmpbsa": "MM-PBSA/MM-GBSA estimates the binding free energy as the molecular-mechanics energy plus implicit solvation (Poisson–Boltzmann or Generalized Born), averaged over frames. More negative ΔG suggests tighter binding. Values are an end-state estimate with its own approximations and are best compared between related ligands, not read as experimental affinities.",
 "p_notes": "This run is produced by an automated pipeline. Results depend on the force field, the protonation chosen, and the simulated time. A short production (below ~10 ns) mainly samples local motions. Contact and energy analyses are frequencies and estimates, not measurements.",
 "ex_em": "Potential energy during steepest-descent minimisation. A fast drop followed by a plateau means the initial clashes were relaxed.",
 "ex_nvt": "Temperature during NVT equilibration. It should oscillate around the target temperature (set in the parameters) once the thermostat has acted.",
 "ex_npt": "Pressure (left) and density (right) during NPT equilibration. Both should fluctuate around stable averages; a drift indicates the system has not equilibrated.",
 "ex_rmsd": "Backbone RMSD over production. Stable plateau = stable fold.",
 "ex_rmsf": "Per-residue RMSF of C-alpha atoms. Tall peaks are flexible regions.",
 "ex_rg": "Radius of gyration of the protein over production.",
 "ex_sasa_total": "Total protein SASA over production.",
 "ex_sasa_res": "Average SASA per residue. High bars = exposed; low = buried.",
 "ex_hb_intra": "Number of intra-protein hydrogen bonds per frame.",
 "ex_hb_water": "Number of protein–water hydrogen bonds per frame.",
 "ex_rmsd_lig": "Ligand RMSD after fitting on the protein backbone. Low, flat values = pose maintained.",
 "ex_sasa_lig": "Ligand SASA. Low values = ligand buried in the pocket.",
 "ex_hb_lig": "Protein–ligand hydrogen bonds per frame.",
 "ex_contacts": "Share of production frames in which each residue is within 4 Å of the ligate (in 0–100%). Residues near 100% form a persistent contact shell around the ligand.",
 "ex_pca": "Each point is one frame projected on PC1 and PC2; colour = time (dark = start, light = end).",
 "ex_fel": "Free-energy-like landscape (kJ/mol) from the smoothed PC1×PC2 density; dark basins = frequently visited states. White dots are the actual frames.",
 "ex_mmpbsa": "Left: mean ΔG ± SEM (block) for GB and PB. Right: ΔTOTAL for each analysed frame with the mean (dashed).",
 "pc1": "PC1 explains {a}% and PC2 explains {b}% of the C-alpha variance (cumulative {c}%).",
 "pca_frames": "{n} frames projected.",
 "lig_note": "Ligand {lig}: {n} atoms in the final system.",
 "no_data": "Not available for this run.",
 "img_missing": "Figure not generated.",
 "yes": "yes", "no": "no",
 "param_ff": "Force field protein / ligand",
 "param_water": "Water model",
 "param_box": "Box geometry and margin",
 "param_salt": "Ion concentration (NaCl, neutralising ions included)",
 "param_temp": "Target temperature (thermostat V-rescale, τ 0.1 ps)",
 "param_press": "Target pressure (C-rescale barostat, τ 2.0 ps; NPT only)",
 "param_ensemble": "Production ensemble (NVT = fixed volume, NPT = fixed pressure)",
 "param_nvt": "NVT equilibration duration",
 "param_npt": "NPT equilibration duration",
 "param_md": "Production duration",
 "param_dt": "Integration time step (LINCS on H bonds, PME electrostatics, 1.0 nm cut-offs)",
 "param_seed": "Random seed (velocities, ion placement)",
 "param_gpu": "Compute device (GPU offload of non-bonded/PME/bonded forces when available)",
 "param_mode": "Interaction analysed (auto / protein-ligand / protein-protein / apo)",
 "param_chains": "Chains kept (empty = all)",
 "param_ph": "pH used to assign titratable residue states (Asp/Glu/His/Cys/Lys/Arg)",
 "param_sc": "Missing side-chain heavy atoms completed",
 "param_loops": "Missing loops modelled (experimental)",
 "param_traj": "Frame interval used for the visualisation trajectory (ps)",
},
"pt": {
 "title": "Relatório de dinâmica molecular",
 "generated": "Gerado automaticamente pelo pipeline GROMACS.",
 "sec_summary": "1. Resumo",
 "sec_params": "2. Configurações da simulação",
 "sec_system": "3. Composição do sistema",
 "sec_start": "4. Estrutura inicial",
 "sec_chem": "4b. Estrutura química do ligante",
 "p_chem": "Desenho 2D do ligante a partir das coordenadas simuladas, com ordens de ligação inferidas pela carga líquida do ligante ({carga}). SMILES: {smiles}. Fórmula: {formula}. Confira se é a molécula que você pretendia simular.",
 "sec_equil": "5. Equilibração (energia, temperatura, pressão, densidade)",
 "sec_rmsd": "6. RMSD do backbone (estabilidade estrutural)",
 "sec_rmsf": "7. Flutuação por resíduo (RMSF)",
 "sec_rg": "8. Raio de giro (compactação global)",
 "sec_sasa": "9. Área de superfície acessível ao solvente (SASA)",
 "sec_hb": "10. Pontes de hidrogênio",
 "sec_lig": "11. Interação proteína–ligante",
 "sec_contacts": "12. Resíduos em contato com o ligante",
 "sec_pca": "13. Dinâmica essencial (PCA) e paisagem de energia livre",
 "sec_mmpbsa": "14. Energia livre de ligação (MM-PBSA / MM-GBSA)",
 "sec_mmgbsa": "14. Energia livre de ligação (MM-GBSA)",
 "summary_mmgbsa": "Energia livre de ligação (MM-GBSA): {gb} kcal/mol (mais negativo = mais favorável).",
 "extras_note": "Mais análises (estrutura secundária, correlação cruzada, agrupamento, pontes salinas, hidratação, MM-PBSA e outras) podem ser pedidas depois da simulação, no painel de resultados.",
 "pca_extra": "Não calculada no relatório automático. Peça \"Dinâmica essencial (PCA) e paisagem\" nas análises adicionais do painel de resultados.",
 "sec_notes": "15. Limitações e observações",
 "lbl_param": "Parâmetro", "lbl_value": "Valor", "lbl_meaning": "Significado",
 "lbl_item": "Item", "lbl_count": "Contagem", "lbl_residue": "Resíduo",
 "lbl_pct": "% dos quadros em contato", "lbl_stat": "Estatística", "lbl_mean": "Média",
 "lbl_sd": "DP", "lbl_min": "Mín", "lbl_max": "Máx", "lbl_final": "Final",
 "lbl_term": "Termo", "lbl_dg": "ΔG (kcal/mol)", "lbl_sem": "SEM (bloco)",
 "lbl_method": "Método", "lbl_frames": "Quadros analisados",
 "lbl_resid": "Resíduo", "lbl_flex": "RMSF (nm)", "lbl_sasa_res": "SASA (nm²)",
 "summary_intro": "Este relatório resume uma execução de dinâmica molecular: como o sistema foi preparado, como equilibrou e a estabilidade e as interações observadas durante a produção.",
 "summary_ligand": "O ligante {lig} foi parametrizado com GAFF2 e cargas AM1-BCC e simulado ligado à proteína.",
 "summary_apo": "Nenhum ligante foi simulado: esta é uma execução só da proteína.",
 "summary_pp": "A análise tem como alvo a interface entre duas cadeias proteicas.",
 "summary_mmpbsa": "Energia livre de ligação: GB {gb} e PB {pb} kcal/mol (mais negativo = mais favorável).",
 "p_settings": "A tabela lista cada parâmetro que define esta execução e o que ele controla. Os valores são os realmente usados pelo pipeline.",
 "p_system": "Composição do sistema final solvatado (md.gro). Os átomos são contados no arquivo de coordenadas; aminoácidos são contados como resíduos distintos.",
 "p_start": "Esta é a estrutura como entrou no pipeline, após a seleção de cadeias e antes da topologia. Mostra o ligante (se houver) em bola-e-bastão. Os hidrogênios adicionados no pH escolhido não aparecem aqui.",
 "p_equil": "A equilibração confirma que o sistema estava estável antes da produção. A energia potencial deve cair durante a minimização; a temperatura deve se estabilizar perto do alvo no NVT; pressão e densidade devem oscilar em torno de médias no NPT.",
 "p_rmsd": "O RMSD mede quanto o backbone se afasta da conformação inicial após superposição ótima. Um platô indica que a proteína se acomodou; uma subida contínua indica que ainda deriva e a produção pode precisar ser mais longa.",
 "p_rmsf": "O RMSF mede quanto cada resíduo oscila em torno da sua posição média. Picos costumam marcar alças flexíveis e extremidades; valores baixos marcam estrutura secundária e o núcleo.",
 "p_rg": "O raio de giro é a distância quadrática média, ponderada pela massa, dos átomos ao centro. Valores estáveis indicam que a proteína mantém o tamanho global; tendência de alta sugere desdobramento ou extensão.",
 "p_sasa": "A SASA é a área de superfície alcançável por uma sonda de solvente. A SASA total mostra a exposição geral; a SASA por resíduo mostra quais estão expostos (grandes) e quais estão enterrados (pequenos).",
 "p_hb": "As pontes de hidrogênio são contadas por quadro com um critério geométrico. As intraproteína refletem estrutura secundária e terciária; as proteína–água refletem a hidratação.",
 "p_lig": "Métricas do ligante: o RMSD (ajuste no backbone da proteína) mostra se a pose é mantida; a SASA mostra o quanto ele está enterrado; as pontes de H com a proteína mostram ancoragem polar específica.",
 "p_contacts": "Para cada resíduo, a fração dos quadros de produção em que algum átomo pesado dele fica a menos de 4 Å de algum átomo pesado do ligante. É uma frequência espacial: não distingue ponte de H, contato hidrofóbico ou aromático.",
 "p_pca": "A PCA encontra os movimentos coletivos de maior amplitude dos átomos C-alfa. A projeção mostra como a trajetória percorre esses modos (colorida pelo tempo). A paisagem é a inversão de Boltzmann ΔG = −kT·ln P da densidade em PC1×PC2: vales de ΔG baixo são conformações visitadas com frequência. Não é uma energia livre absoluta e depende da amostragem.",
 "p_mmpbsa": "O MM-PBSA/MM-GBSA estima a energia livre de ligação como energia de mecânica molecular mais solvatação implícita (Poisson–Boltzmann ou Generalized Born), média sobre os quadros. ΔG mais negativo sugere ligação mais firme. São estimativas de estado final, com aproximações próprias; comparam-se melhor entre ligantes relacionados do que se leem como afinidades experimentais.",
 "p_notes": "Esta execução foi gerada por um pipeline automatizado. Os resultados dependem do campo de força, da protonação escolhida e do tempo simulado. Uma produção curta (abaixo de ~10 ns) amostra sobretudo movimentos locais. As análises de contato e energia são frequências e estimativas, não medições.",
 "ex_em": "Energia potencial durante a minimização (descida mais íngreme). Queda rápida seguida de platô indica que choques iniciais foram aliviados.",
 "ex_nvt": "Temperatura durante a equilibração NVT. Deve oscilar em torno da temperatura alvo depois que o termostato atuou.",
 "ex_npt": "Pressão (esquerda) e densidade (direita) durante a equilibração NPT. Ambas devem oscilar em torno de médias estáveis; deriva indica equilíbrio incompleto.",
 "ex_rmsd": "RMSD do backbone na produção. Platô estável = dobramento estável.",
 "ex_rmsf": "RMSF por resíduo dos átomos C-alfa. Picos altos são regiões flexíveis.",
 "ex_rg": "Raio de giro da proteína durante a produção.",
 "ex_sasa_total": "SASA total da proteína durante a produção.",
 "ex_sasa_res": "SASA média por resíduo. Barras altas = expostos; baixas = enterrados.",
 "ex_hb_intra": "Número de pontes de H intraproteína por quadro.",
 "ex_hb_water": "Número de pontes de H proteína–água por quadro.",
 "ex_rmsd_lig": "RMSD do ligante após ajuste no backbone da proteína. Valores baixos e planos = pose mantida.",
 "ex_sasa_lig": "SASA do ligante. Valores baixos = ligante enterrado no bolso.",
 "ex_hb_lig": "Pontes de H proteína–ligante por quadro.",
 "ex_contacts": "Fração dos quadros de produção em que cada resíduo está a menos de 4 Å do ligante (0–100%). Resíduos próximos de 100% formam uma camada de contato persistente ao redor do ligante.",
 "ex_pca": "Cada ponto é um quadro projetado em PC1 e PC2; cor = tempo (escuro = início, claro = fim).",
 "ex_fel": "Paisagem tipo energia livre (kJ/mol) a partir da densidade suavizada em PC1×PC2; vales escuros = estados visitados com frequência. Os pontos brancos são os quadros reais.",
 "ex_mmpbsa": "Esquerda: ΔG médio ± SEM (bloco) para GB e PB. Direita: ΔTOTAL de cada quadro analisado, com a média (tracejada).",
 "pc1": "PC1 explica {a}% e PC2 explica {b}% da variância dos C-alfa (acumulado {c}%).",
 "pca_frames": "{n} quadros projetados.",
 "lig_note": "Ligante {lig}: {n} átomos no sistema final.",
 "no_data": "Não disponível nesta execução.",
 "img_missing": "Figura não gerada.",
 "yes": "sim", "no": "não",
 "param_ff": "Campo de força proteína / ligante",
 "param_water": "Modelo de água",
 "param_box": "Geometria da caixa e margem",
 "param_salt": "Concentração de íons (NaCl, íons de neutralização incluídos)",
 "param_temp": "Temperatura alvo (termostato V-rescale, τ 0,1 ps)",
 "param_press": "Pressão alvo (barostato C-rescale, τ 2,0 ps; só NPT)",
 "param_ensemble": "Ensemble da produção (NVT = volume fixo, NPT = pressão fixa)",
 "param_nvt": "Duração da equilibração NVT",
 "param_npt": "Duração da equilibração NPT",
 "param_md": "Duração da produção",
 "param_dt": "Passo de integração (LINCS nas ligações com H, eletrostática PME, cortes de 1,0 nm)",
 "param_seed": "Semente aleatória (velocidades, posição dos íons)",
 "param_gpu": "Dispositivo de cálculo (descarga das forças não ligadas/PME/ligadas na GPU, quando disponível)",
 "param_mode": "Interação analisada (auto / proteína-ligante / proteína-proteína / apo)",
 "param_chains": "Cadeias mantidas (vazio = todas)",
 "param_ph": "pH usado para definir o estado dos resíduos tituláveis (Asp/Glu/His/Cys/Lys/Arg)",
 "param_sc": "Átomos pesados faltantes das cadeias laterais completados",
 "param_loops": "Loops faltantes modelados (experimental)",
 "param_traj": "Intervalo entre quadros da trajetória de visualização (ps)",
},
}


def fmt_num(v, casas=1):
    return f"{v:.{casas}f}" if v == v and abs(v) != float('inf') else 'n/a'


def T(chave, **kw):
    texto = TX[IDIOMA].get(chave, TX["en"].get(chave, chave))
    return texto.format(**kw) if kw else texto


# ---------------------------------------------------------------------------
# Tema visual dos graficos (publicacao: 300 dpi, sem bordas superior/direita)
# ---------------------------------------------------------------------------
def aplicar_tema():
    plt.rcParams.update({
        "figure.dpi": 110,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
        "font.family": "DejaVu Sans",
        "font.size": 10.5,
        "axes.titlesize": 12.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 10.5,
        "axes.edgecolor": "#555555",
        "axes.labelcolor": "#1f2430",
        "axes.facecolor": "#fbfbfe",
        "axes.grid": True,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "grid.color": "#dcdfe6",
        "grid.linewidth": 0.6,
        "figure.facecolor": "white",
        "legend.frameon": False,
        "legend.fontsize": 9,
        "axes.prop_cycle": plt.cycler(color=PALETA),
    })


# ---------------------------------------------------------------------------
# Leitura de arquivos
# ---------------------------------------------------------------------------
def ler_xvg(caminho):
    """Le um .xvg do GROMACS: retorna (x, [y1, y2, ...], labels, legendas)."""
    x, colunas = [], []
    labels = {}
    legendas = []
    with open(caminho) as f:
        for linha in f:
            linha = linha.strip()
            if not linha:
                continue
            if linha.startswith("@"):
                partes = linha.split('"')
                valor = partes[1] if len(partes) > 1 else ""
                if " title " in linha:
                    labels["title"] = valor
                elif "xaxis" in linha and "label" in linha:
                    labels["xlabel"] = valor
                elif "yaxis" in linha and "label" in linha:
                    labels["ylabel"] = valor
                elif linha.startswith("@ s") and "legend" in linha:
                    legendas.append(valor)
                continue
            if linha.startswith(("#", "&")):
                continue
            valores = [float(v) for v in linha.split()]
            if not colunas:
                colunas = [[] for _ in valores[1:]]
            x.append(valores[0])
            for i, v in enumerate(valores[1:]):
                colunas[i].append(v)
    return (np.array(x), [np.array(c) for c in colunas], labels, legendas)


def estatisticas(y):
    return {
        "media": float(np.mean(y)),
        "desvio": float(np.std(y)),
        "min": float(np.min(y)),
        "max": float(np.max(y)),
        "final": float(y[-1]),
    }


def ler_parametros(raiz):
    """Pares chave = valor de parametros_execucao.txt, sem os cabecalhos."""
    p = {}
    caminho = os.path.join(raiz, "parametros_execucao.txt")
    if not os.path.isfile(caminho):
        return p
    for linha in Path(caminho).read_text(encoding="utf-8", errors="replace").splitlines():
        if "=" in linha:
            chave, _, valor = linha.partition("=")
            p[chave.strip()] = valor.split("(")[0].strip()
    return p


def composicao_sistema(raiz):
    """Contagens do md.gro final: atomos, residuos, aguas, ions, ligante."""
    caminho = os.path.join(raiz, "md.gro")
    if not os.path.isfile(caminho):
        caminho = os.path.join(raiz, "solv_ions.gro")
    if not os.path.isfile(caminho):
        return None
    linhas = Path(caminho).read_text(encoding="utf-8", errors="replace").splitlines()
    try:
        n_total = int(linhas[1].strip())
    except (IndexError, ValueError):
        return None
    atomos = linhas[2:2 + n_total]
    caixa = linhas[2 + n_total].split() if len(linhas) > 2 + n_total else []

    res_proteina = set()
    n_atomos_proteina = n_pesados_proteina = 0
    n_agua = n_ions = n_ligante = n_atomos_ligante = 0
    residuos_lig = set()
    nomes_lig = {}
    for l in atomos:
        resid = l[0:5].strip()
        resname = l[5:10].strip()
        atomo = l[10:15].strip()
        if resname in AMINOACIDOS:
            res_proteina.add((resid, resname))
            n_atomos_proteina += 1
            if not atomo.startswith("H"):
                n_pesados_proteina += 1
        elif resname in AGUAS:
            n_agua += 1
        elif resname in IONS:
            n_ions += 1
        else:
            nomes_lig[resname] = nomes_lig.get(resname, 0) + 1
            residuos_lig.add((resid, resname))

    volume_nm3 = None
    if len(caixa) >= 9:
        v = [float(x) for x in caixa[:9]]
        a = np.array([v[0], v[3], v[5]])
        b = np.array([v[4], v[1], v[6]])
        c = np.array([v[7], v[8], v[2]])
        volume_nm3 = float(abs(np.dot(a, np.cross(b, c))))

    return {
        "atomos_total": n_total,
        "atomos_proteina": n_atomos_proteina,
        "atomos_pesados_proteina": n_pesados_proteina,
        "residuos_proteina": len(res_proteina),
        "aguas": n_agua // 3 if n_agua else 0,
        "ions": n_ions,
        "ligantes": nomes_lig,
        "residuos_ligante": len(residuos_lig),
        "volume_nm3": volume_nm3,
    }


def ler_mmpbsa_resumo(caminho_dat):
    """Media, SD e SEM em bloco do DELTA TOTAL de cada metodo (GB e PB)."""
    try:
        texto = Path(caminho_dat).read_text(encoding="utf-8", errors="replace")
    except OSError:
        return {}
    resultado = {}
    metodo_atual = None
    dentro_delta = False
    for linha in texto.splitlines():
        s = linha.strip()
        if s == "GENERALIZED BORN:":
            metodo_atual, dentro_delta = "GB", False
        elif s == "POISSON BOLTZMANN:":
            metodo_atual, dentro_delta = "PB", False
        elif s.startswith("Delta (Complex"):
            dentro_delta = True
        elif dentro_delta and metodo_atual and metodo_atual not in resultado \
                and re.match(r"^.?TOTAL\s", s):
            partes = s.split()
            try:
                resultado[metodo_atual] = {
                    "media": float(partes[1]), "sd": float(partes[3]),
                    "sem": float(partes[5]), "sd_bloco": float(partes[6]),
                    "sem_bloco": float(partes[7]),
                }
            except (IndexError, ValueError):
                pass
    return resultado


def ler_mmpbsa_por_quadro(caminho_csv):
    resultado = {"GB": [], "PB": []}
    try:
        linhas = Path(caminho_csv).read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError:
        return resultado
    metodo_atual, bloco_atual, cabecalho = None, None, None
    for linha in linhas:
        if linha == "GENERALIZED BORN:":
            metodo_atual, bloco_atual, cabecalho = "GB", None, None
        elif linha == "POISSON BOLTZMANN:":
            metodo_atual, bloco_atual, cabecalho = "PB", None, None
        elif linha in ("Complex Energy Terms", "Receptor Energy Terms", "Ligand Energy Terms"):
            bloco_atual, cabecalho = "outro", None
        elif linha == "Delta Energy Terms":
            bloco_atual, cabecalho = "delta", None
        elif bloco_atual == "delta" and metodo_atual:
            partes = linha.split(",")
            if partes and partes[0] == "Frame #":
                cabecalho = partes
            elif cabecalho and len(partes) == len(cabecalho):
                try:
                    resultado[metodo_atual].append(float(partes[cabecalho.index("TOTAL")]))
                except (ValueError, IndexError):
                    pass
    return resultado


def topo(x, y, n=5, maior=True):
    idx = np.argsort(y)
    idx = idx[::-1] if maior else idx
    idx = idx[:n]
    return [(float(x[i]), float(y[i])) for i in idx]


# ---------------------------------------------------------------------------
# Graficos
# ---------------------------------------------------------------------------
def plotar(x, colunas, labels, legendas, destino, tipo="linha", titulo=None):
    fig, ax = plt.subplots(figsize=(7.5, 4.3))
    if tipo == "barra":
        ax.bar(x, colunas[0], width=max(x) / max(len(x), 1) if len(x) else 1,
               color=PALETA[0], linewidth=0)
    else:
        for i, col in enumerate(colunas):
            legenda = legendas[i] if i < len(legendas) else None
            cor = PALETA[i % len(PALETA)]
            ax.plot(x, col, label=legenda, linewidth=1.4, color=cor)
            if len(colunas) == 1:
                ax.fill_between(x, col, np.min(col), color=cor, alpha=0.08, linewidth=0)
        if legendas:
            ax.legend()
    ax.set_xlabel(labels.get("xlabel", ""))
    ax.set_ylabel(labels.get("ylabel", ""))
    ax.set_title(titulo or labels.get("title", os.path.basename(destino)))
    fig.tight_layout()
    fig.savefig(destino)
    plt.close(fig)


# (arquivo xvg, tipo, chave do texto explicativo, titulo)
METRICAS = [
    ("em_potencial.xvg",          "linha", "ex_em",          "Energy minimisation - potential" if IDIOMA == "en" else "Minimização de energia - potencial"),
    ("nvt_temperatura.xvg",       "linha", "ex_nvt",         "NVT equilibration - temperature" if IDIOMA == "en" else "Equilibração NVT - temperatura"),
    ("npt_pressao_densidade.xvg", "linha", "ex_npt",         "NPT equilibration - pressure and density" if IDIOMA == "en" else "Equilibração NPT - pressão e densidade"),
    ("rmsd_backbone.xvg",         "linha", "ex_rmsd",        "Backbone RMSD" if IDIOMA == "en" else "RMSD do backbone"),
    ("rmsf_calpha.xvg",           "barra", "ex_rmsf",        "RMSF per residue (C-alpha)" if IDIOMA == "en" else "RMSF por resíduo (C-alfa)"),
    ("raio_de_giro.xvg",          "linha", "ex_rg",          "Radius of gyration" if IDIOMA == "en" else "Raio de giro"),
    ("sasa_total.xvg",            "linha", "ex_sasa_total",  "Total SASA" if IDIOMA == "en" else "SASA total"),
    ("sasa_residuo.xvg",          "barra", "ex_sasa_res",    "SASA per residue" if IDIOMA == "en" else "SASA por resíduo"),
    ("hbonds_intra.xvg",          "linha", "ex_hb_intra",    "Intra-protein hydrogen bonds" if IDIOMA == "en" else "Pontes de H intraproteína"),
    ("hbonds_prot_agua.xvg",      "linha", "ex_hb_water",    "Protein–water hydrogen bonds" if IDIOMA == "en" else "Pontes de H proteína–água"),
    ("rmsd_ligante.xvg",          "linha", "ex_rmsd_lig",    "Ligand RMSD" if IDIOMA == "en" else "RMSD do ligante"),
    ("sasa_ligante.xvg",          "linha", "ex_sasa_lig",    "Ligand SASA" if IDIOMA == "en" else "SASA do ligante"),
    ("hbonds_prot_ligante.xvg",   "linha", "ex_hb_lig",      "Protein–ligand hydrogen bonds" if IDIOMA == "en" else "Pontes de H proteína–ligante"),
]


def secao_estabilidade(x, y):
    meio = len(y) // 2
    if meio < 2:
        return "short series." if IDIOMA == "en" else "série curta demais."
    m1, m2 = np.mean(y[:meio]), np.mean(y[meio:])
    diff_rel = abs(m2 - m1) / (abs(m1) + 1e-9) * 100
    if IDIOMA == "en":
        if diff_rel < 10:
            return f"stable (first-half mean {m1:.3f}, second-half {m2:.3f}, difference {diff_rel:.1f}%)."
        return (f"still drifting (first-half mean {m1:.3f}, second-half {m2:.3f}, "
                f"difference {diff_rel:.1f}%) - consider a longer production.")
    if diff_rel < 10:
        return f"estável (média 1ª metade {m1:.3f}, 2ª metade {m2:.3f}, diferença {diff_rel:.1f}%)."
    return (f"ainda em deriva (média 1ª metade {m1:.3f}, 2ª metade {m2:.3f}, "
            f"diferença {diff_rel:.1f}%) - considere estender a produção.")


def grafico_mmpbsa(pasta_mmpbsa, destino_png):
    dat = os.path.join(pasta_mmpbsa, "FINAL_RESULTS_MMPBSA.dat")
    csv = os.path.join(pasta_mmpbsa, "FINAL_RESULTS_MMPBSA.csv")
    resumo = ler_mmpbsa_resumo(dat)
    por_quadro = ler_mmpbsa_por_quadro(csv)
    if not resumo:
        return None

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.3))
    metodos = [m for m in ("GB", "PB") if m in resumo]
    cores = {"GB": PALETA[0], "PB": PALETA[2]}
    medias = [resumo[m]["media"] for m in metodos]
    erros = [resumo[m]["sem_bloco"] for m in metodos]
    barras = ax1.bar(metodos, medias, yerr=erros, capsize=6,
                     color=[cores[m] for m in metodos], width=0.55)
    ax1.axhline(0, color="#888888", linewidth=0.8)
    ax1.set_ylabel("ΔG (kcal/mol)")
    ax1.set_title("Binding free energy (mean ± SEM)" if IDIOMA == "en" else "Energia de ligação (média ± SEM)")
    for b, m in zip(barras, metodos):
        ax1.annotate(f"{resumo[m]['media']:.1f}", (b.get_x() + b.get_width() / 2, b.get_height()),
                     textcoords="offset points", xytext=(0, -14 if b.get_height() < 0 else 6),
                     ha="center", fontsize=9, color="#1f2430")
    for m in metodos:
        serie = por_quadro.get(m) or []
        if serie:
            ax2.plot(range(1, len(serie) + 1), serie, marker="o", markersize=3,
                     linewidth=1.1, color=cores[m], label=f"{m} per frame")
            ax2.axhline(resumo[m]["media"], color=cores[m], linestyle="--", linewidth=1, alpha=0.7)
    ax2.set_xlabel("Frame" if IDIOMA == "en" else "Quadro")
    ax2.set_ylabel("ΔTOTAL (kcal/mol)")
    ax2.set_title("Convergence per frame" if IDIOMA == "en" else "Convergência por quadro")
    if metodos:
        ax2.legend()
    fig.tight_layout()
    fig.savefig(destino_png)
    plt.close(fig)
    return resumo


def analisar_pca_fel(tpr, xtc, temperatura_k, destino_pca_png, destino_fel_png):
    try:
        import MDAnalysis as mda
        from MDAnalysis.analysis.pca import PCA as PCA_MDA
    except ImportError as e:
        print(f"AVISO: MDAnalysis indisponivel, pulando PCA/FEL: {e}", file=sys.stderr)
        return None

    u = mda.Universe(tpr, xtc)
    ca = u.select_atoms("protein and name CA")
    if len(ca) < 3 or u.trajectory.n_frames < 5:
        print("AVISO: poucos atomos C-alfa ou poucos quadros para PCA; pulando.", file=sys.stderr)
        return None

    pca = PCA_MDA(u, select="protein and name CA", align=True, mean=None).run()
    espaco = pca.transform(ca, n_components=2)
    n = espaco.shape[0]
    tempo = np.linspace(0, n - 1, n)
    variancia = pca.results.cumulated_variance[:2]

    fig, ax = plt.subplots(figsize=(6.4, 5.2))
    disp = ax.scatter(espaco[:, 0], espaco[:, 1], c=tempo, cmap="viridis", s=14, edgecolors="none")
    cbar = fig.colorbar(disp, ax=ax)
    cbar.set_label("Frame order" if IDIOMA == "en" else "Ordem no tempo (quadro)")
    ax.set_xlabel(f"PC1 ({variancia[0] * 100:.1f}% cumulative variance)" if IDIOMA == "en"
                  else f"PC1 ({variancia[0] * 100:.1f}% da variância acumulada)")
    ax.set_ylabel(f"PC2 ({variancia[1] * 100:.1f}% cumulative variance)" if IDIOMA == "en"
                  else f"PC2 ({variancia[1] * 100:.1f}% da variância acumulada)")
    ax.set_title("Essential dynamics (C-alpha PCA)" if IDIOMA == "en" else "PCA da dinâmica essencial (C-alfa)")
    fig.tight_layout()
    fig.savefig(destino_pca_png)
    plt.close(fig)

    kB = 8.314462618e-3
    kT = kB * temperatura_k
    mx = (espaco[:, 0].max() - espaco[:, 0].min()) * 0.15 or 1.0
    my = (espaco[:, 1].max() - espaco[:, 1].min()) * 0.15 or 1.0
    xx, yy = np.mgrid[espaco[:, 0].min() - mx:espaco[:, 0].max() + mx:120j,
                      espaco[:, 1].min() - my:espaco[:, 1].max() + my:120j]
    try:
        from scipy.stats import gaussian_kde
        kde = gaussian_kde(espaco.T)
        dens = np.reshape(kde(np.vstack([xx.ravel(), yy.ravel()])), xx.shape)
    except Exception:
        nbins = max(8, min(30, int(np.sqrt(n))))
        hist, xedges, yedges = np.histogram2d(espaco[:, 0], espaco[:, 1], bins=nbins)
        dens = hist.T
        xx, yy = np.meshgrid(0.5 * (xedges[:-1] + xedges[1:]), 0.5 * (yedges[:-1] + yedges[1:]))
    with np.errstate(divide="ignore", invalid="ignore"):
        g = -kT * np.log(dens / dens.max())
    g[np.isinf(g)] = np.nan
    fig, ax = plt.subplots(figsize=(6.6, 5.2))
    cf = ax.contourf(xx, yy, g, levels=18, cmap="viridis")
    ax.contour(xx, yy, g, levels=18, colors="white", linewidths=0.25, alpha=0.4)
    ax.scatter(espaco[:, 0], espaco[:, 1], s=4, color="white", alpha=0.35, linewidths=0)
    cbar = fig.colorbar(cf, ax=ax)
    cbar.set_label(f"ΔG apparent (kJ/mol, T={temperatura_k:g} K)")
    ax.set_xlabel("PC1")
    ax.set_ylabel("PC2")
    ax.set_title("Free-energy-like landscape (PC1 × PC2)" if IDIOMA == "en"
                 else "Paisagem de energia livre (PC1 × PC2)")
    fig.tight_layout()
    fig.savefig(destino_fel_png)
    plt.close(fig)

    return {"variancia_pc1": float(variancia[0]), "variancia_pc2": float(variancia[1]),
            "n_quadros": int(n)}


def grafico_estrutura(pdb, lig, destino_png):
    """Projecao 2D (plano XY) da estrutura inicial: CA em cinza, ligante em destaque."""
    ca, het_lig = [], []
    with open(pdb, encoding="utf-8", errors="replace") as f:
        for linha in f:
            if linha.startswith("ATOM") and linha[12:16].strip() == "CA":
                ca.append((float(linha[30:38]), float(linha[38:46])))
            elif linha.startswith("HETATM") and lig and linha[17:20].strip() == lig:
                het_lig.append((float(linha[30:38]), float(linha[38:46]), linha[76:78].strip() or "C"))
    if not ca:
        return None
    fig, ax = plt.subplots(figsize=(6.4, 5.0))
    ax.plot([p[0] for p in ca], [p[1] for p in ca], "-", color="#94a3b8", linewidth=0.8, alpha=0.8,
            label="C-alpha trace" if IDIOMA == "en" else "Traço C-alfa")
    if het_lig:
        xs = [p[0] for p in het_lig]
        ys = [p[1] for p in het_lig]
        ax.scatter(xs, ys, s=38, color=PALETA[2], edgecolors="#1f2430", linewidths=0.5, zorder=3,
                   label=(f"Ligand {lig}" if IDIOMA == "en" else f"Ligante {lig}"))
    ax.set_aspect("equal", adjustable="datalim")
    ax.set_xlabel("x (Å)")
    ax.set_ylabel("y (Å)")
    ax.set_title("Starting structure (XY projection)" if IDIOMA == "en" else "Estrutura inicial (projeção XY)")
    ax.legend()
    fig.tight_layout()
    fig.savefig(destino_png)
    plt.close(fig)
    return destino_png


def analisar_contatos_ligante(tpr, xtc, resname_ligante, destino_png, cutoff=4.0):
    try:
        import MDAnalysis as mda
    except ImportError as e:
        print(f"AVISO: MDAnalysis indisponivel, pulando contatos: {e}", file=sys.stderr)
        return None

    u = mda.Universe(tpr, xtc)
    ligante = u.select_atoms(f"resname {resname_ligante} and not name H*")
    if len(ligante) == 0:
        print(f"AVISO: resname {resname_ligante} nao encontrado; pulando contatos.", file=sys.stderr)
        return None

    contagem = {}
    n_quadros = 0
    for _ in u.trajectory:
        n_quadros += 1
        vizinhos = u.select_atoms(
            f"(protein and not name H*) and around {cutoff:g} global group lig", lig=ligante)
        for res in vizinhos.residues:
            chave = f"{res.resname}{res.resid}"
            contagem[chave] = contagem.get(chave, 0) + 1
    if n_quadros == 0 or not contagem:
        return None

    itens = sorted(contagem.items(), key=lambda kv: kv[1], reverse=True)
    pcts = [(nome, cont / n_quadros * 100.0) for nome, cont in itens]
    top = pcts[:12]

    fig, ax = plt.subplots(figsize=(7.5, max(3.2, 0.38 * len(top))))
    nomes = [t[0] for t in top][::-1]
    valores = [t[1] for t in top][::-1]
    ax.barh(nomes, valores, color=PALETA[1])
    ax.set_xlabel("Frames in contact (%)" if IDIOMA == "en" else "Quadros em contato (%)")
    ax.set_title(("Residues most often in contact with the ligand" if IDIOMA == "en"
                  else "Resíduos mais frequentes no contato com o ligante")
                 + f" (< {cutoff:g} Å, {n_quadros} frames)")
    ax.set_xlim(0, 100)
    for i, v in enumerate(valores):
        ax.annotate(f"{v:.0f}%", (v, i), textcoords="offset points", xytext=(4, 0),
                    va="center", fontsize=8.5)
    fig.tight_layout()
    fig.savefig(destino_png)
    plt.close(fig)
    return {"pcts": pcts, "n_quadros": n_quadros}


# ---------------------------------------------------------------------------
# Modelo de blocos do relatorio
# ---------------------------------------------------------------------------
class Relatorio:
    def __init__(self):
        self.blocos = []

    def h1(self, t): self.blocos.append(("h1", t))
    def h2(self, t): self.blocos.append(("h2", t))
    def p(self, t): self.blocos.append(("p", t))
    def nota(self, t): self.blocos.append(("nota", t))
    def tabela(self, cabecalho, linhas): self.blocos.append(("tabela", cabecalho, linhas))
    def imagem(self, caminho, legenda=None, texto=None):
        if caminho and os.path.isfile(caminho):
            self.blocos.append(("imagem", caminho, legenda, texto))
        else:
            self.blocos.append(("p", T("img_missing")))

    def markdown(self):
        out = []
        for b in self.blocos:
            if b[0] == "h1":
                out += [f"# {b[1]}", ""]
            elif b[0] == "h2":
                out += [f"## {b[1]}", ""]
            elif b[0] in ("p", "nota"):
                out += [b[1], ""]
            elif b[0] == "tabela":
                cab, linhas = b[1], b[2]
                out.append("| " + " | ".join(cab) + " |")
                out.append("|" + "---|" * len(cab))
                for l in linhas:
                    out.append("| " + " | ".join(str(c) for c in l) + " |")
                out.append("")
            elif b[0] == "imagem":
                caminho, legenda, texto = b[1], b[2], b[3]
                rel = os.path.relpath(caminho, RAIZ_GLOBAL).replace(os.sep, "/")
                out += [f"![{legenda or ''}]({rel})", ""]
                if legenda:
                    out += [f"*{legenda}*", ""]
                if texto:
                    out += [texto, ""]
        return "\n".join(out).rstrip() + "\n"


RAIZ_GLOBAL = "."


def paginar_pdf(relatorio, destino):
    largura, altura = 8.27, 11.69
    margem_x = 0.075
    linha = 0.0185
    fundo = 0.06
    with PdfPages(destino) as pdf:
        estado = {"fig": None, "y": 0.0}

        def nova_pagina():
            if estado["fig"] is not None:
                pdf.savefig(estado["fig"])
                plt.close(estado["fig"])
            fig = plt.figure(figsize=(largura, altura))
            fig.text(0.5, 0.025, f"{T('title')} · {Path(destino).stem}",
                     ha="center", fontsize=7.5, color="#777777")
            estado["fig"] = fig
            estado["y"] = 0.94

        def garantir(espaco):
            if estado["fig"] is None or estado["y"] - espaco < fundo:
                nova_pagina()

        def escrever(texto, tamanho=9.5, peso="normal", cor="#1f2430", largura_chars=104, espaco_extra=0.0):
            for trecho in texto.split("\n"):
                for ln in (textwrap.wrap(trecho, largura_chars) or [""]):
                    garantir(linha * tamanho / 9.5)
                    estado["fig"].text(margem_x, estado["y"], ln, fontsize=tamanho,
                                       weight=peso, color=cor, va="top")
                    estado["y"] -= linha * (tamanho / 9.5)
            estado["y"] -= espaco_extra

        nova_pagina()
        for b in relatorio.blocos:
            if b[0] == "h1":
                escrever(b[1], 18, "bold", "#0b1220", 60, 0.012)
            elif b[0] == "h2":
                garantir(0.05)
                estado["y"] -= 0.012
                escrever(b[1], 12.5, "bold", "#1d4ed8", 80, 0.006)
            elif b[0] == "p":
                escrever(b[1], 9.5, espaco_extra=0.008)
            elif b[0] == "nota":
                escrever(b[1], 8.5, "normal", "#555555", espaco_extra=0.006)
            elif b[0] == "tabela":
                cab, linhas = b[1], b[2]
                n_col = len(cab)
                pesos = [min(max([len(str(cab[i]))] + [len(str(l[i])) for l in linhas]), 70) for i in range(n_col)]
                pesos = [max(p, 8) + 5 for p in pesos]
                total = float(sum(pesos))
                larguras = [0.85 * p / total for p in pesos]
                xs = [margem_x]
                for w in larguras[:-1]:
                    xs.append(xs[-1] + w)

                def linha_tabela(valores, tam, peso, cor):
                    quebras = [textwrap.wrap(str(v), max(4, int(larguras[i] / 0.0078))) or [""]
                               for i, v in enumerate(valores)]
                    altura = max(len(q) for q in quebras)
                    garantir(linha * (tam / 9.5) * altura)
                    for k in range(altura):
                        for i, q in enumerate(quebras):
                            if k < len(q):
                                estado["fig"].text(xs[i], estado["y"], q[k], fontsize=tam,
                                                   weight=peso, color=cor, va="top")
                        estado["y"] -= linha * (tam / 9.5)

                linha_tabela(cab, 8.6, "bold", "#0b1220")
                for l in linhas:
                    linha_tabela(l, 8.2, "normal", "#1f2430")
                estado["y"] -= 0.008
            elif b[0] == "imagem":
                caminho, legenda, texto = b[1], b[2], b[3]
                garantir(0.62)
                if estado["fig"] is None:
                    nova_pagina()
                img = plt.imread(caminho)
                alto = min(0.5, estado["y"] - fundo - 0.12)
                ax = estado["fig"].add_axes([margem_x, estado["y"] - alto, 0.85, alto])
                ax.imshow(img)
                ax.axis("off")
                estado["y"] = estado["y"] - alto - 0.01
                if legenda:
                    escrever(legenda, 9, "bold", "#0b1220", 100, 0.002)
                if texto:
                    escrever(texto, 8.8, "normal", "#333333", 110, 0.012)
        if estado["fig"] is not None:
            pdf.savefig(estado["fig"])
            plt.close(estado["fig"])


def main():
    global RAIZ_GLOBAL
    if len(sys.argv) not in (2, 3):
        print("uso: analise_md.py <diretorio_da_execucao> [codigo_do_ligante]", file=sys.stderr)
        sys.exit(1)

    aplicar_tema()
    raiz = sys.argv[1]
    RAIZ_GLOBAL = raiz
    ligante_codigo = sys.argv[2].strip() if len(sys.argv) == 3 else ""
    pasta_analise = os.path.join(raiz, "analise")
    if not os.path.isdir(pasta_analise):
        print(f"ERRO: pasta nao encontrada: {pasta_analise}", file=sys.stderr)
        sys.exit(1)

    parametros = ler_parametros(raiz)
    sistema = composicao_sistema(raiz)
    modo = parametros.get("MODE", "auto")
    ensemble = parametros.get("ENSEMBLE", "npt")
    temp_k = float(parametros.get("TEMP_K", "300") or 300)
    tem_trajetoria = os.path.isfile(os.path.join(raiz, "md.tpr")) and \
        os.path.isfile(os.path.join(raiz, "md_centralizada.xtc"))
    pasta_mmpbsa = os.path.join(raiz, "mmpbsa")

    # ----- graficos xvg -----
    dados = {}
    graficos = {}
    for nome_arquivo, tipo, chave_txt, titulo in METRICAS:
        caminho = os.path.join(pasta_analise, nome_arquivo)
        if not os.path.isfile(caminho):
            continue
        try:
            x, colunas, labels, legendas = ler_xvg(caminho)
            if len(x) == 0 or not colunas:
                continue
            png = os.path.splitext(caminho)[0] + ".png"
            plotar(x, colunas, labels, legendas, png, tipo=tipo, titulo=titulo)
            dados[nome_arquivo] = (x, colunas, labels)
            graficos[nome_arquivo] = (png, chave_txt, titulo)
            print(f"grafico gerado: {png}")
        except Exception as e:
            print(f"AVISO: falha ao processar {nome_arquivo}: {e}", file=sys.stderr)

    # ----- analises que dependem da trajetoria -----
    contatos = None
    resumo_pca = None
    if ligante_codigo and tem_trajetoria and modo not in ("apo", "protein-protein"):
        png_c = os.path.join(pasta_analise, "interacoes_residuos.png")
        try:
            contatos = analisar_contatos_ligante(
                os.path.join(raiz, "md.tpr"), os.path.join(raiz, "md_centralizada.xtc"),
                ligante_codigo, png_c)
        except Exception as e:
            print(f"AVISO: falha nos contatos com o ligante: {e}", file=sys.stderr)
    png_pca = os.path.join(pasta_analise, "pca.png")
    png_fel = os.path.join(pasta_analise, "paisagem_energia_livre.png")
    # PCA/paisagem saem do relatorio automatico: ficam como analise adicional,
    # pedida depois da simulacao (analises_extra.py). INCLUIR_PCA=1 as traz de volta.
    pca_no_relatorio = os.environ.get("INCLUIR_PCA", "0") == "1"
    if tem_trajetoria and pca_no_relatorio:
        try:
            resumo_pca = analisar_pca_fel(os.path.join(raiz, "md.tpr"),
                                          os.path.join(raiz, "md_centralizada.xtc"),
                                          temp_k, png_pca, png_fel)
        except Exception as e:
            print(f"AVISO: falha na PCA/paisagem: {e}", file=sys.stderr)
            resumo_pca = None

    resumo_mmpbsa = None
    png_mmpbsa = os.path.join(pasta_analise, "mmpbsa_energia.png")
    if os.path.isdir(pasta_mmpbsa):
        try:
            resumo_mmpbsa = grafico_mmpbsa(pasta_mmpbsa, png_mmpbsa)
        except Exception as e:
            print(f"AVISO: falha no grafico MM-PBSA/MM-GBSA: {e}", file=sys.stderr)

    # ----- montagem do relatorio -----
    R = Relatorio()
    R.h1(T("title"))
    R.nota(T("generated"))
    R.nota(
        f"MDeep v{os.environ.get('APP_VERSION', '?')} · "
        f"{os.environ.get('APP_YEAR', '')} · "
        + ("last update " if IDIOMA == "en" else "última atualização ")
        + os.environ.get("APP_UPDATED", "") + " · "
        + os.environ.get("APP_AUTHOR", "") + " · "
        + os.environ.get("APP_INSTITUTION", "")
    )

    # 1. Resumo
    R.h2(T("sec_summary"))
    R.p(T("summary_intro"))
    if modo == "apo":
        R.p(T("summary_apo"))
    elif modo == "protein-protein":
        R.p(T("summary_pp"))
    elif ligante_codigo:
        R.p(T("summary_ligand", lig=ligante_codigo))
    if resumo_mmpbsa and "PB" not in resumo_mmpbsa and "GB" in resumo_mmpbsa:
        R.p(T("summary_mmgbsa", gb=f"{resumo_mmpbsa['GB']['media']:.1f} ± {fmt_num(resumo_mmpbsa['GB']['sem_bloco'], 1)}"))
    elif resumo_mmpbsa:
        R.p(T("summary_mmpbsa", gb=f"{resumo_mmpbsa['GB']['media']:.1f} ± {fmt_num(resumo_mmpbsa['GB']['sem_bloco'], 1)}"
              if "GB" in resumo_mmpbsa else "—",
              pb=f"{resumo_mmpbsa['PB']['media']:.1f} ± {fmt_num(resumo_mmpbsa['PB']['sem_bloco'], 1)}"
              if "PB" in resumo_mmpbsa else "—"))

    # 2. Configuracoes
    R.h2(T("sec_params"))
    R.p(T("p_settings"))
    sim_nao = lambda b: T("yes") if b else T("no")
    chaves = [
        ("FF", parametros.get("FF", "?") + (" / GAFF2 + AM1-BCC" if ligante_codigo else ""), "param_ff"),
        ("WATER", parametros.get("WATER", "?"), "param_water"),
        ("BOX_TYPE", parametros.get("BOX_TYPE", "?") + ", " + parametros.get("BOX_DIST_nm", "?") + " nm", "param_box"),
        ("SALT_CONC_M", parametros.get("SALT_CONC_M", "?") + " M", "param_salt"),
        ("TEMP_K", parametros.get("TEMP_K", "?") + " K", "param_temp"),
        ("PRESS_bar", parametros.get("PRESS_bar", "?") + " bar", "param_press"),
        ("ENSEMBLE", ensemble.upper(), "param_ensemble"),
        ("NVT_ps", parametros.get("NVT_ps", "?") + " ps", "param_nvt"),
        ("NPT_ps", parametros.get("NPT_ps", "?") + " ps", "param_npt"),
        ("MD_ns", parametros.get("MD_ns", "?") + " ns", "param_md"),
        ("dt_ps", parametros.get("dt_ps", "0.002") + " ps", "param_dt"),
        ("SEED", parametros.get("SEED", "?"), "param_seed"),
        ("GPU", sim_nao(parametros.get("GPU") == "1"), "param_gpu"),
        ("MODE", modo, "param_mode"),
        ("CHAINS", parametros.get("CHAINS") or ("all" if IDIOMA == "en" else "todas"), "param_chains"),
        ("PH", parametros.get("PH", "7.0"), "param_ph"),
        ("ADD_SIDECHAINS", sim_nao(parametros.get("ADD_SIDECHAINS") == "1"), "param_sc"),
        ("ADD_LOOPS", sim_nao(parametros.get("ADD_LOOPS") == "1"), "param_loops"),
        ("TRAJ_DT_PS", parametros.get("TRAJ_DT_PS", "?"), "param_traj"),
    ]
    R.tabela([T("lbl_param"), T("lbl_value"), T("lbl_meaning")],
             [(nome, valor, T(chave)) for nome, valor, chave in chaves])

    # Protonacao dos residuos titulaveis (PROPKA 3), gravada pelo reparo do PDB
    tabela_prot = os.path.join(raiz, "protonacao_propka.tsv")
    if os.path.isfile(tabela_prot):
        linhas_prot = [l.rstrip("\n").split("\t") for l in
                       Path(tabela_prot).read_text(encoding="utf-8").splitlines()
                       if l and not l.startswith(("#", "cadeia"))]
        mudaram = [l for l in linhas_prot if len(l) == 5 and l[2] != l[4]]
        pH_usado = parametros.get("PH", "7.0")
        if IDIOMA == "en":
            R.p(f"Protonation states were assigned at pH {pH_usado} from pKa values predicted by "
                f"PROPKA 3 (Olsson et al., JCTC 2011; Søndergaard et al., JCTC 2011). "
                f"{len(linhas_prot)} titratable residues were evaluated; {len(mudaram)} differ from their "
                f"default state at this pH.")
            cab = ["Chain", "Residue", "Default", "pKa (PROPKA)", "State at pH"]
        else:
            R.p(f"Os estados de protonação foram definidos em pH {pH_usado} a partir dos pKa previstos "
                f"pelo PROPKA 3 (Olsson et al., JCTC 2011; Søndergaard et al., JCTC 2011). "
                f"{len(linhas_prot)} resíduos tituláveis foram avaliados; {len(mudaram)} diferem do estado "
                f"padrão nesse pH.")
            cab = ["Cadeia", "Resíduo", "Padrão", "pKa (PROPKA)", "Estado no pH"]
        if mudaram:
            R.tabela(cab, [(l[0], l[1], l[2], l[3], l[4]) for l in mudaram[:60]])


    # 3. Sistema
    R.h2(T("sec_system"))
    R.p(T("p_system"))
    if sistema:
        ligs = ", ".join(f"{k} ({v} atoms)" for k, v in sistema["ligantes"].items()) or "—"
        linhas_sis = [
            ("Total atoms" if IDIOMA == "en" else "Átomos totais", sistema["atomos_total"]),
            ("Protein residues" if IDIOMA == "en" else "Resíduos de aminoácidos", sistema["residuos_proteina"]),
            ("Protein atoms (all)" if IDIOMA == "en" else "Átomos da proteína (todos)", sistema["atomos_proteina"]),
            ("Protein heavy atoms" if IDIOMA == "en" else "Átomos pesados da proteína", sistema["atomos_pesados_proteina"]),
            ("Water molecules" if IDIOMA == "en" else "Moléculas de água", sistema["aguas"]),
            ("Ions (Na+/Cl- and others)" if IDIOMA == "en" else "Íons (Na+/Cl- e outros)", sistema["ions"]),
            ("Ligand" if IDIOMA == "en" else "Ligante", ligs),
            ("Box volume (nm³)" if IDIOMA == "en" else "Volume da caixa (nm³)",
             f"{sistema['volume_nm3']:.1f}" if sistema["volume_nm3"] else "—"),
        ]
        R.tabela([T("lbl_item"), T("lbl_count")], linhas_sis)
    else:
        R.p(T("no_data"))

    # 4. Estrutura inicial
    R.h2(T("sec_start"))
    R.p(T("p_start"))
    estrutura_png = os.path.join(pasta_analise, "estrutura_inicial.png")
    try:
        grafico_estrutura(os.path.join(raiz, "estrutura_inicial.pdb"), ligante_codigo, estrutura_png)
    except Exception as e:
        print(f"AVISO: falha ao desenhar a estrutura inicial: {e}", file=sys.stderr)
    R.imagem(estrutura_png, T("sec_start"), None)

    # 4b. Estrutura quimica 2D do ligante (desenhada pelo painel com RDKit)
    if ligante_codigo:
        caminho_json = os.path.join(raiz, "ligante_2d.json")
        caminho_png = os.path.join(raiz, "ligante_2d.png")
        if os.path.exists(caminho_json) and os.path.exists(caminho_png):
            try:
                with open(caminho_json, encoding="utf-8") as f:
                    info_2d = json.load(f)
            except (OSError, ValueError):
                info_2d = {}
            R.h2(T("sec_chem"))
            R.p(T("p_chem", smiles=info_2d.get("smiles", "-"), formula=info_2d.get("formula", "-"),
                  carga=info_2d.get("carga", 0)))
            R.imagem(caminho_png, T("sec_chem"), None)

    # 5. Equilibracao
    R.h2(T("sec_equil"))
    R.p(T("p_equil"))
    for nome in ("em_potencial.xvg", "nvt_temperatura.xvg", "npt_pressao_densidade.xvg"):
        if nome in graficos:
            png, chave, titulo = graficos[nome]
            R.imagem(png, titulo, T(chave))

    # 6-9. Estabilidade e compactacao
    R.h2(T("sec_rmsd"))
    R.p(T("p_rmsd"))
    if "rmsd_backbone.xvg" in dados:
        x, col, _ = dados["rmsd_backbone.xvg"]
        s = estatisticas(col[0])
        R.tabela([T("lbl_stat"), T("lbl_value")], [
            (T("lbl_mean") + " (nm)", f"{s['media']:.3f}"),
            (T("lbl_sd") + " (nm)", f"{s['desvio']:.3f}"),
            (T("lbl_min") + " / " + T("lbl_max") + " (nm)", f"{s['min']:.3f} / {s['max']:.3f}"),
            (T("lbl_final") + " (nm)", f"{s['final']:.3f}"),
        ])
        R.p(("Assessment: " if IDIOMA == "en" else "Avaliação: ") + secao_estabilidade(x, col[0]))
        R.imagem(graficos["rmsd_backbone.xvg"][0], graficos["rmsd_backbone.xvg"][2], T(graficos["rmsd_backbone.xvg"][1]))

    R.h2(T("sec_rmsf"))
    R.p(T("p_rmsf"))
    if "rmsf_calpha.xvg" in dados:
        x, col, _ = dados["rmsf_calpha.xvg"]
        flex = topo(x, col[0], 5, True)
        rig = topo(x, col[0], 5, False)
        R.tabela([(T("lbl_resid") + " (" + ("most flexible" if IDIOMA == "en" else "mais flexíveis") + ")"), T("lbl_flex")],
                 [(int(r), f"{v:.3f}") for r, v in flex])
        R.tabela([(T("lbl_resid") + " (" + ("most rigid" if IDIOMA == "en" else "mais rígidos") + ")"), T("lbl_flex")],
                 [(int(r), f"{v:.3f}") for r, v in rig])
        R.imagem(graficos["rmsf_calpha.xvg"][0], graficos["rmsf_calpha.xvg"][2], T(graficos["rmsf_calpha.xvg"][1]))

    R.h2(T("sec_rg"))
    R.p(T("p_rg"))
    if "raio_de_giro.xvg" in dados:
        x, col, _ = dados["raio_de_giro.xvg"]
        s = estatisticas(col[0])
        variacao = (col[0][-1] - col[0][0]) / (abs(col[0][0]) + 1e-9) * 100
        R.tabela([T("lbl_stat"), T("lbl_value")], [
            (T("lbl_mean") + " (nm)", f"{s['media']:.3f}"),
            (T("lbl_sd") + " (nm)", f"{s['desvio']:.3f}"),
            ("Change first→last frame" if IDIOMA == "en" else "Variação 1º→último quadro", f"{variacao:+.1f}%"),
        ])
        R.imagem(graficos["raio_de_giro.xvg"][0], graficos["raio_de_giro.xvg"][2], T(graficos["raio_de_giro.xvg"][1]))

    R.h2(T("sec_sasa"))
    R.p(T("p_sasa"))
    if "sasa_total.xvg" in dados:
        x, col, _ = dados["sasa_total.xvg"]
        s = estatisticas(col[0])
        R.tabela([T("lbl_stat"), T("lbl_value")], [
            (T("lbl_mean") + " (nm²)", f"{s['media']:.2f}"),
            (T("lbl_sd") + " (nm²)", f"{s['desvio']:.2f}"),
        ])
        R.imagem(graficos["sasa_total.xvg"][0], graficos["sasa_total.xvg"][2], T(graficos["sasa_total.xvg"][1]))
    if "sasa_residuo.xvg" in dados:
        xr, colr, _ = dados["sasa_residuo.xvg"]
        expostos = topo(xr, colr[0], 5, True)
        enterrados = topo(xr, colr[0], 5, False)
        R.tabela([(T("lbl_residue") + " (" + ("exposed" if IDIOMA == "en" else "expostos") + ")"), T("lbl_sasa_res")],
                 [(int(r), f"{v:.2f}") for r, v in expostos])
        R.tabela([(T("lbl_residue") + " (" + ("buried" if IDIOMA == "en" else "enterrados") + ")"), T("lbl_sasa_res")],
                 [(int(r), f"{v:.2f}") for r, v in enterrados])
        R.imagem(graficos["sasa_residuo.xvg"][0], graficos["sasa_residuo.xvg"][2], T(graficos["sasa_residuo.xvg"][1]))

    # 10. Pontes de H
    R.h2(T("sec_hb"))
    R.p(T("p_hb"))
    linhas_hb = []
    for nome, rot in (("hbonds_intra.xvg", "intra"), ("hbonds_prot_agua.xvg", "water")):
        if nome in dados:
            _, col, _ = dados[nome]
            s = estatisticas(col[0])
            rot_txt = ("Intra-protein" if IDIOMA == "en" else "Intraproteína") if rot == "intra" \
                else ("Protein–water" if IDIOMA == "en" else "Proteína–água")
            linhas_hb.append((rot_txt, f"{s['media']:.1f}", f"{s['desvio']:.1f}", f"{s['min']:.0f}–{s['max']:.0f}"))
    if linhas_hb:
        R.tabela([T("lbl_item"), T("lbl_mean"), T("lbl_sd"), T("lbl_min") + "–" + T("lbl_max")], linhas_hb)
    for nome in ("hbonds_intra.xvg", "hbonds_prot_agua.xvg"):
        if nome in graficos:
            R.imagem(graficos[nome][0], graficos[nome][2], T(graficos[nome][1]))

    # 11. Ligante
    R.h2(T("sec_lig"))
    R.p(T("p_lig"))
    if ligante_codigo and any(k in dados for k in ("rmsd_ligante.xvg", "sasa_ligante.xvg", "hbonds_prot_ligante.xvg")):
        linhas_lig = []
        for nome, rotulo in (("rmsd_ligante.xvg", "RMSD (nm)" if IDIOMA == "en" else "RMSD (nm)"),
                             ("sasa_ligante.xvg", "SASA (nm²)"),
                             ("hbonds_prot_ligante.xvg", "H-bonds" if IDIOMA == "en" else "Pontes de H")):
            if nome in dados:
                _, col, _ = dados[nome]
                s = estatisticas(col[0])
                linhas_lig.append((rotulo, f"{s['media']:.2f}", f"{s['desvio']:.2f}", f"{s['min']:.2f}–{s['max']:.2f}"))
        R.tabela([T("lbl_item"), T("lbl_mean"), T("lbl_sd"), T("lbl_min") + "–" + T("lbl_max")], linhas_lig)
        for nome in ("rmsd_ligante.xvg", "sasa_ligante.xvg", "hbonds_prot_ligante.xvg"):
            if nome in graficos:
                R.imagem(graficos[nome][0], graficos[nome][2], T(graficos[nome][1]))
    else:
        R.p(T("no_data"))

    # 12. Contatos
    R.h2(T("sec_contacts"))
    R.p(T("p_contacts"))
    if contatos and contatos["pcts"]:
        R.tabela([T("lbl_residue"), T("lbl_pct")],
                 [(nome, f"{pct:.1f}%") for nome, pct in contatos["pcts"][:15]])
        R.imagem(os.path.join(pasta_analise, "interacoes_residuos.png"), None, T("ex_contacts"))
    else:
        R.p(T("no_data"))

    # 13. PCA e paisagem
    R.h2(T("sec_pca"))
    R.p(T("p_pca"))
    if resumo_pca:
        a = resumo_pca["variancia_pc1"] * 100
        b = (resumo_pca["variancia_pc2"] - resumo_pca["variancia_pc1"]) * 100
        R.p(T("pc1", a=f"{a:.1f}", b=f"{b:.1f}", c=f"{resumo_pca['variancia_pc2'] * 100:.1f}"))
        R.p(T("pca_frames", n=resumo_pca["n_quadros"]))
        R.imagem(png_pca, "PCA" if IDIOMA == "en" else "PCA", T("ex_pca"))
        R.imagem(png_fel, "Free-energy-like landscape" if IDIOMA == "en" else "Paisagem de energia livre", T("ex_fel"))
    else:
        R.p(T("no_data") if pca_no_relatorio else T("pca_extra"))

    # 14. MM-PBSA
    R.h2(T("sec_mmpbsa" if (resumo_mmpbsa and "PB" in resumo_mmpbsa) else "sec_mmgbsa"))
    R.p(T("p_mmpbsa"))
    if resumo_mmpbsa:
        nomes = {"GB": "MM-GBSA (Generalized Born)", "PB": "MM-PBSA (Poisson–Boltzmann)"}
        R.tabela([T("lbl_method"), T("lbl_mean") + " " + T("lbl_dg"), T("lbl_sem")],
                 [(nomes[m], f"{resumo_mmpbsa[m]['media']:.2f}", f"± {fmt_num(resumo_mmpbsa[m]['sem_bloco'], 2)}")
                  for m in ("GB", "PB") if m in resumo_mmpbsa])
        R.imagem(png_mmpbsa, "MM-PBSA / MM-GBSA", T("ex_mmpbsa"))
    else:
        R.p(T("no_data"))

    # 15. Notas
    R.h2(T("sec_notes"))
    R.p(T("p_notes"))
    R.p(T("extras_note"))

    with open(os.path.join(raiz, "relatorio_analise.md"), "w", encoding="utf-8") as f:
        f.write(R.markdown())
    print(f"relatorio gerado: {os.path.join(raiz, 'relatorio_analise.md')}")

    try:
        paginar_pdf(R, os.path.join(raiz, "relatorio_analise.pdf"))
        print(f"pdf gerado: {os.path.join(raiz, 'relatorio_analise.pdf')}")
    except Exception as e:
        print(f"AVISO: falha ao gerar o PDF: {e}", file=sys.stderr)


if __name__ == "__main__":
    main()
