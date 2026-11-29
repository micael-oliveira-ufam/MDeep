#!/usr/bin/env python3
# =============================================================================
# analises_extra.py - Analises ADICIONAIS de dinamica molecular (MDAnalysis),
# escolhidas pela pessoa DEPOIS que a simulacao terminou.
#
# Uso (dentro da imagem do motor, que tem o conda em /opt/conda):
#   python3 analises_extra.py --catalogo
#       imprime o catalogo em JSON (nao importa MDAnalysis nem matplotlib);
#   python3 analises_extra.py --raiz <pasta_da_execucao> --analises id1,id2 \
#           [--ligante LIG] [--idioma pt|en] [--max-quadros 400]
#       roda so as analises pedidas e grava tudo em <raiz>/analises_extra/.
#
# Por que existe: o relatorio automatico (analise_md.py) ficou com o essencial e
# o MM-GBSA. O resto (estrutura secundaria, correlacao cruzada, agrupamento,
# pontes salinas, hidratacao, RDF...) custa tempo e so interessa a quem pediu,
# entao roda sob demanda sobre a trajetoria pronta (md.tpr + md_centralizada.xtc,
# que o run_md.sh grava ja com as cadeias juntas, ver "agrupar_complexo").
#
# Saida por analise: <id>_*.png, <id>_*.csv, (<id>_*.pdb quando ha estrutura),
# estado.json (andamento, lido pelo painel) e relatorio_extras.md/.pdf.
#
# Limitacoes gerais (repetidas no relatorio): sao analises de UMA trajetoria,
# sem replicas nem barras de erro entre simulacoes; limiares (4,0 A, 3,5 A,
# 2,0 A...) sao ESCOLHAS DO PROJETO quando nao ha referencia citada; a amostra
# de quadros e uniforme (--max-quadros) para limitar tempo e memoria.
#
# Referencias dos metodos (cada funcao cita a sua):
# - MDAnalysis: Michaud-Agrawal et al., J Comput Chem 32:2319, 2011;
#   Gowers et al., Proc. 15th Python in Science Conf., 98-105, 2016.
# - Amostragem e incerteza: Grossfield & Zuckerman, Annu Rep Comput Chem 5:23, 2009.
# =============================================================================
import argparse
import json
import os
import sys
import time
import traceback

# ---------------------------------------------------------------------------
# Catalogo. So dados (sem importar nada pesado): o painel o le sem MDAnalysis.
#   requer:  "qualquer" | "ligante" | "cadeias" (2 ou mais cadeias proteicas)
#   custo:   "rapida" (segundos) | "media" (minutos) | "lenta" (muitos minutos)
# ---------------------------------------------------------------------------
GRUPOS = {
    "estrutura": {"en": "Structure and conformation", "pt": "Estrutura e conformação"},
    "dinamica": {"en": "Motions and sampling", "pt": "Movimentos e amostragem"},
    "interacao": {"en": "Interactions", "pt": "Interações"},
    "solvente": {"en": "Solvent", "pt": "Solvente"},
    "ligante": {"en": "Ligand", "pt": "Ligante"},
    "energia": {"en": "Binding energy", "pt": "Energia de ligação"},
}

CATALOGO = [
    {"id": "convergencia", "grupo": "dinamica", "requer": "qualquer", "custo": "rapida",
     "titulo": {"en": "Convergence and drift", "pt": "Convergência e deriva"},
     "descricao": {
         "en": "C-alpha RMSD and radius of gyration with cumulative mean, drift slope and block means. "
               "Tells whether the run looks equilibrated or still drifting. An indicator, not proof.",
         "pt": "RMSD de C-alfa e raio de giro com média acumulada, inclinação da deriva e médias por bloco. "
               "Mostra se a corrida parece equilibrada ou ainda à deriva. Indicador, não prova."}},
    {"id": "ss_dssp", "grupo": "estrutura", "requer": "qualquer", "custo": "media",
     "titulo": {"en": "Secondary structure over time (DSSP)", "pt": "Estrutura secundária no tempo (DSSP)"},
     "descricao": {
         "en": "Helix, strand and coil per residue and frame. Shows unfolding, helix loss or gain.",
         "pt": "Hélice, fita e alça por resíduo e por quadro. Mostra desenovelamento, perda ou ganho de hélice."}},
    {"id": "ramachandran", "grupo": "estrutura", "requer": "qualquer", "custo": "rapida",
     "titulo": {"en": "Ramachandran (phi/psi)", "pt": "Ramachandran (phi/psi)"},
     "descricao": {
         "en": "Backbone dihedral density over the whole trajectory, glycine and proline apart.",
         "pt": "Densidade dos diedros do esqueleto em toda a trajetória, glicina e prolina à parte."}},
    {"id": "forma", "grupo": "estrutura", "requer": "qualquer", "custo": "rapida",
     "titulo": {"en": "Shape: asphericity and anisotropy", "pt": "Forma: asfericidade e anisotropia"},
     "descricao": {
         "en": "Asphericity and shape parameter of the protein over time (compaction and elongation).",
         "pt": "Asfericidade e parâmetro de forma da proteína no tempo (compactação e alongamento)."}},
    {"id": "contatos_nativos", "grupo": "estrutura", "requer": "qualquer", "custo": "media",
     "titulo": {"en": "Native contacts (Q)", "pt": "Contatos nativos (Q)"},
     "descricao": {
         "en": "Fraction of the starting residue-residue contacts kept over time; interface Q between chains when there are two or more.",
         "pt": "Fração dos contatos resíduo-resíduo iniciais mantidos no tempo; Q da interface entre cadeias quando há duas ou mais."}},
    {"id": "rmsf_bfator", "grupo": "dinamica", "requer": "qualquer", "custo": "rapida",
     "titulo": {"en": "Flexibility as B-factor (PDB to colour in 3D)", "pt": "Flexibilidade como fator B (PDB para colorir em 3D)"},
     "descricao": {
         "en": "Per-residue RMSF converted to B-factor and written into a PDB, ready to colour by B-factor in a viewer.",
         "pt": "RMSF por resíduo convertido em fator B e gravado num PDB, pronto para colorir por fator B num visualizador."}},
    {"id": "rmsd_matriz", "grupo": "dinamica", "requer": "qualquer", "custo": "media",
     "titulo": {"en": "2D RMSD matrix", "pt": "Matriz de RMSD 2D"},
     "descricao": {
         "en": "C-alpha RMSD between every pair of frames. Blocks along the diagonal are stable states; off-diagonal blocks are returns.",
         "pt": "RMSD de C-alfa entre todos os pares de quadros. Blocos na diagonal são estados estáveis; blocos fora dela são retornos."}},
    {"id": "agrupamento", "grupo": "dinamica", "requer": "qualquer", "custo": "media",
     "titulo": {"en": "Conformational clustering", "pt": "Agrupamento conformacional"},
     "descricao": {
         "en": "Average-linkage clusters of frames by C-alpha RMSD; populations, timeline and one representative PDB per main cluster.",
         "pt": "Grupos (ligação média) de quadros por RMSD de C-alfa; populações, linha do tempo e um PDB representativo por grupo principal."}},
    {"id": "pca_fel", "grupo": "dinamica", "requer": "qualquer", "custo": "media",
     "titulo": {"en": "Essential dynamics (PCA) and landscape", "pt": "Dinâmica essencial (PCA) e paisagem"},
     "descricao": {
         "en": "C-alpha principal components, variance by component and a free-energy-like landscape on PC1 x PC2.",
         "pt": "Componentes principais de C-alfa, variância por componente e paisagem tipo energia livre em PC1 x PC2."}},
    {"id": "dccm", "grupo": "dinamica", "requer": "qualquer", "custo": "media",
     "titulo": {"en": "Dynamic cross-correlation (DCCM)", "pt": "Correlação cruzada dinâmica (DCCM)"},
     "descricao": {
         "en": "Which residues move together (+1) or against each other (-1), from C-alpha displacements.",
         "pt": "Quais resíduos se movem juntos (+1) ou em oposição (-1), a partir dos deslocamentos de C-alfa."}},
    {"id": "rmsd_cadeias", "grupo": "dinamica", "requer": "cadeias", "custo": "rapida",
     "titulo": {"en": "RMSD per chain", "pt": "RMSD por cadeia"},
     "descricao": {
         "en": "Each chain fitted on itself (internal change) and under the global fit (relative motion between chains).",
         "pt": "Cada cadeia ajustada em si mesma (mudança interna) e sob o ajuste global (movimento relativo entre cadeias)."}},
    {"id": "hbonds_ocupacao", "grupo": "interacao", "requer": "qualquer", "custo": "lenta",
     "titulo": {"en": "Hydrogen-bond occupancy", "pt": "Ocupação das pontes de hidrogênio"},
     "descricao": {
         "en": "Occupancy of each donor-acceptor pair: protein-ligand, between chains, or inside the protein.",
         "pt": "Ocupação de cada par doador-aceptor: proteína-ligante, entre cadeias ou dentro da proteína."}},
    {"id": "ponte_salina", "grupo": "interacao", "requer": "qualquer", "custo": "media",
     "titulo": {"en": "Salt bridges", "pt": "Pontes salinas"},
     "descricao": {
         "en": "Asp/Glu carboxylate to Lys/Arg nitrogen pairs within 4 A: persistence and count over time.",
         "pt": "Pares carboxilato de Asp/Glu e nitrogênio de Lys/Arg a menos de 4 Å: persistência e contagem no tempo."}},
    {"id": "interface_cadeias", "grupo": "interacao", "requer": "cadeias", "custo": "media",
     "titulo": {"en": "Interface between chains", "pt": "Interface entre cadeias"},
     "descricao": {
         "en": "Minimum and centre-of-mass distance, number of residue contacts and most persistent interface residues.",
         "pt": "Distância mínima e entre centros de massa, número de contatos resíduo-resíduo e resíduos de interface mais persistentes."}},
    {"id": "hidratacao", "grupo": "solvente", "requer": "qualquer", "custo": "media",
     "titulo": {"en": "Hydration shell", "pt": "Camada de hidratação"},
     "descricao": {
         "en": "Waters within 3.5 A of the protein, of the ligand and bridging waters between chains.",
         "pt": "Águas a menos de 3,5 Å da proteína, do ligante e águas em ponte entre cadeias."}},
    {"id": "rdf_agua", "grupo": "solvente", "requer": "qualquer", "custo": "media",
     "titulo": {"en": "Radial distribution of water (g(r))", "pt": "Distribuição radial da água (g(r))"},
     "descricao": {
         "en": "g(r) and coordination number of water oxygens around the ligand, or around protein N/O when there is none.",
         "pt": "g(r) e número de coordenação dos oxigênios da água ao redor do ligante, ou dos N/O da proteína se não houver ligante."}},
    {"id": "ligante_dinamica", "grupo": "ligante", "requer": "ligante", "custo": "rapida",
     "titulo": {"en": "Ligand mobility", "pt": "Mobilidade do ligante"},
     "descricao": {
         "en": "RMSF per ligand atom, radius of gyration and centre-of-mass displacement (fit on the protein backbone).",
         "pt": "RMSF por átomo do ligante, raio de giro e deslocamento do centro de massa (ajuste no esqueleto da proteína)."}},
    {"id": "ligante_bolso", "grupo": "ligante", "requer": "ligante", "custo": "rapida",
     "titulo": {"en": "Ligand in the pocket", "pt": "Ligante no bolso"},
     "descricao": {
         "en": "Distance from the ligand to the pocket defined at the start, and number of contacts within 4 A.",
         "pt": "Distância do ligante ao bolso definido no início e número de contatos a menos de 4 Å."}},
    {"id": "mmpbsa_pb", "grupo": "energia", "requer": "energia", "custo": "lenta",
     "titulo": {"en": "MM-PBSA (Poisson-Boltzmann)", "pt": "MM-PBSA (Poisson-Boltzmann)"},
     "descricao": {
         "en": "Adds the PB estimate to the MM-GBSA already computed. Much slower than GB (seconds per frame).",
         "pt": "Acrescenta a estimativa PB ao MM-GBSA já calculado. Muito mais lenta que a GB (segundos por quadro)."}},
    {"id": "mmgbsa_decomp", "grupo": "energia", "requer": "energia", "custo": "lenta", "experimental": True,
     "titulo": {"en": "MM-GBSA per-residue decomposition", "pt": "Decomposição do MM-GBSA por resíduo"},
     "descricao": {
         "en": "Contribution of each residue to the binding free energy. Not validated here: the raw file is always kept.",
         "pt": "Contribuição de cada resíduo à energia livre de ligação. Não validada aqui: o arquivo bruto é sempre mantido."}},
]
IDS = [a["id"] for a in CATALOGO]
PASTA = "analises_extra"
ARQ_ESTADO = "estado.json"


def catalogo_json():
    return {"grupos": GRUPOS, "analises": CATALOGO}


# ---------------------------------------------------------------------------
# Estado (lido pelo painel enquanto roda)
# ---------------------------------------------------------------------------
class Estado:
    """estado.json: o que o painel le. Pedidos sucessivos se ACUMULAM: o resultado
    de uma analise anterior continua listado (e no relatorio) ate ela ser pedida
    de novo; antes, cada pedido apagava o estado dos anteriores."""

    def __init__(self, pasta, ids):
        self.caminho = os.path.join(pasta, ARQ_ESTADO)
        antigas = {}
        try:
            with open(self.caminho, encoding="utf-8") as f:
                antigas = json.load(f).get("analises", {})
        except (OSError, ValueError):
            pass
        self.dados = {"iniciado": time.time(), "terminado": None, "pid": os.getpid(),
                      "pedidas": list(ids), "analises": dict(antigas)}
        for i in ids:
            self.dados["analises"][i] = {"estado": "pendente", "mensagem": "", "arquivos": [],
                                         "resumo": [], "figuras": [], "nota": "", "segundos": None}
        self.gravar()

    def gravar(self):
        tmp = self.caminho + ".tmp"
        with open(tmp, "w", encoding="utf-8") as f:
            json.dump(self.dados, f, ensure_ascii=False)
        os.replace(tmp, self.caminho)       # atomico: o painel nunca le o arquivo pela metade

    def marcar(self, ident, **campos):
        self.dados["analises"][ident].update(campos)
        self.gravar()

    def fim(self):
        self.dados["terminado"] = time.time()
        self.gravar()


# ---------------------------------------------------------------------------
# Contexto compartilhado pelas analises
# ---------------------------------------------------------------------------
class Contexto:
    def __init__(self, raiz, ligante, idioma, max_quadros):
        self.raiz = raiz
        self.ligante = (ligante or "").strip()
        self.idioma = idioma if idioma in ("en", "pt") else "en"
        self.max_quadros = max(20, int(max_quadros))
        self.saida = os.path.join(raiz, PASTA)
        os.makedirs(self.saida, exist_ok=True)
        self.tpr, self.xtc = pares_trajetoria(raiz)[0]
        self.completa = False       # True quando a analise corrente usa o sistema completo
        self._u = None
        self.arquivos = []          # arquivos da analise corrente
        self.resumo = []            # [(rotulo, valor)] da analise corrente
        self.figuras = []           # [(png, legenda)] da analise corrente
        self.nota = ""              # aviso de limitacao da analise corrente

    def t(self, en, pt):
        return pt if self.idioma == "pt" else en

    def usar(self, completa):
        """Escolhe o par de trajetoria da analise: proteina+ligante (padrao) ou sistema completo
        (agua e energia). Trocar de par descarta a abertura anterior."""
        par = pares_trajetoria(self.raiz)[1 if completa else 0]
        if (par[0], par[1]) != (self.tpr, self.xtc):
            self._u = None
        self.tpr, self.xtc = par
        self.completa = completa

    def universo(self):
        if self._u is None:
            import MDAnalysis as mda
            self._u = abrir_universo(self.tpr, self.xtc)
        return self._u

    def quadros(self, limite=None):
        """Indices uniformes de quadros (no maximo ``limite`` ou --max-quadros)."""
        import numpy as np
        n = self.universo().trajectory.n_frames
        cap = min(limite or self.max_quadros, self.max_quadros)
        if n <= cap:
            return list(range(n))
        return [int(i) for i in np.unique(np.linspace(0, n - 1, cap).round().astype(int))]

    def tempos_ns(self, idx):
        u = self.universo()
        out = []
        for i in idx:
            out.append(u.trajectory[i].time / 1000.0)
        return out

    def caminho(self, ident, sufixo):
        nome = sufixo if sufixo.startswith(ident) else f"{ident}_{sufixo}"
        return os.path.join(self.saida, nome)

    def registrar(self, caminho):
        self.arquivos.append(os.path.basename(caminho))
        return caminho

    def figura(self, ident, sufixo, legenda):
        p = self.caminho(ident, sufixo)
        self.figuras.append((p, legenda))
        return self.registrar(p)

    def linha(self, rotulo, valor):
        self.resumo.append((rotulo, str(valor)))


# Armazenamento enxuto (3.80.0): proteina+ligante a cada 10 ps (md_proteina.*) e sistema completo a cada
# 100 ps (md_agua_100ps.xtc). Execucoes completas (ou antigas) guardam md_centralizada.xtc: usado nos dois casos.
ANALISES_COMPLETAS = frozenset({"hidratacao", "rdf_agua", "mmpbsa_pb", "mmgbsa_decomp"})


def pares_trajetoria(raiz):
    """(par padrao, par completo) de (tpr, xtc) para a pasta da execucao."""
    def caminho(nome):
        return os.path.join(raiz, nome)
    completo_tpr = caminho("md.tpr")
    if os.path.isfile(caminho("md_proteina.xtc")) and os.path.isfile(caminho("md_proteina_ref.pdb")) \
            and os.path.isfile(caminho("md_agua_100ps.xtc")):
        return ((caminho("md_proteina_ref.pdb"), caminho("md_proteina.xtc")),
                (completo_tpr, caminho("md_agua_100ps.xtc")))
    par = (completo_tpr, caminho("md_centralizada.xtc"))
    return (par, par)


def abrir_universo(tpr, xtc):
    """Ponto unico de abertura da trajetoria (os testes o substituem)."""
    import MDAnalysis as mda
    return mda.Universe(tpr, xtc)


class Pulada(Exception):
    """A analise nao se aplica a este sistema (nao e erro)."""


def seg_proteicos(u):
    """Cadeias proteicas = segmentos do tpr com resíduos de aminoacido."""
    out = []
    for seg in u.segments:
        ag = seg.atoms.select_atoms("protein")
        if len(ag) > 0:
            out.append(ag)
    return out


def sel_ligante(ctx, hidrogenios=False):
    u = ctx.universo()
    if not ctx.ligante:
        raise Pulada(ctx.t("This analysis needs a ligand and none was defined.",
                           "Esta análise precisa de um ligante e nenhum foi definido."))
    h = "" if hidrogenios else " and not name H*"
    ag = u.select_atoms(f"resname {ctx.ligante}{h}")
    if len(ag) == 0:
        raise Pulada(ctx.t(f"Residue {ctx.ligante} not found in the topology.",
                           f"Resíduo {ctx.ligante} não encontrado na topologia."))
    return ag


def pesados_proteina(u):
    return u.select_atoms("protein and not name H*")


def salvar_csv(caminho, cabecalho, linhas):
    import csv
    with open(caminho, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(cabecalho)
        w.writerows(linhas)


def estilo():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"figure.dpi": 110, "savefig.dpi": 130, "axes.grid": True,
                         "grid.alpha": 0.25, "axes.spines.top": False,
                         "axes.spines.right": False, "font.size": 9.5})
    return plt


def salvar(fig, caminho):
    fig.tight_layout()
    fig.savefig(caminho)
    import matplotlib.pyplot as plt
    plt.close(fig)


def media_dp(v):
    import numpy as np
    v = np.asarray(v, dtype=float)
    return f"{v.mean():.3g} ± {v.std(ddof=1) if len(v) > 1 else 0.0:.2g}"


# ---------------------------------------------------------------------------
# Superposicao de C-alfa (compartilhada)
# ---------------------------------------------------------------------------
def posicoes_ca_alinhadas(ctx, idx):
    """Coordenadas de C-alfa (n_quadros, n_ca, 3) ajustadas ao primeiro quadro
    da amostra (ajuste de corpo rigido, Kabsch via QCP: Theobald, Acta Cryst A
    61:478, 2005, implementacao do MDAnalysis)."""
    import numpy as np
    from MDAnalysis.analysis import align
    u = ctx.universo()
    ca = u.select_atoms("protein and name CA")
    if len(ca) < 3:
        raise Pulada(ctx.t("Fewer than 3 C-alpha atoms.", "Menos de 3 átomos de C-alfa."))
    u.trajectory[idx[0]]
    ref = ca.positions.copy()
    ref_centro = ref.mean(axis=0)
    pos = np.empty((len(idx), len(ca), 3), dtype=np.float32)
    for k, i in enumerate(idx):
        u.trajectory[i]
        mob = ca.positions - ca.positions.mean(axis=0)
        R, _ = align.rotation_matrix(mob, ref - ref_centro)
        pos[k] = mob @ R.T + ref_centro
    return pos, ca


def rmsd_pares(pos):
    """RMSD de todos os pares (Kabsch por par). pos: (n, m, 3)."""
    import numpy as np
    from MDAnalysis.analysis.rms import rmsd
    n = pos.shape[0]
    M = np.zeros((n, n), dtype=np.float32)
    for i in range(n):
        for j in range(i + 1, n):
            M[i, j] = M[j, i] = rmsd(pos[i], pos[j], center=True, superposition=True)
    return M


# =============================================================================
# Analises. Cada uma recebe o Contexto, preenche resumo/figuras/arquivos e
# levanta Pulada quando nao se aplica. Ficam em ordem do catalogo.
# =============================================================================

def a_convergencia(ctx):
    """RMSD de C-alfa e raio de giro: media acumulada, deriva e blocos.

    O que se mede e so descritivo: inclinacao da reta ajustada (A/ns), media por
    5 blocos e diferenca entre a 1a e a 2a metade. Uma trajetoria que parece
    estavel pode estar presa num minimo local; amostragem e incerteza:
    Grossfield & Zuckerman, Annu Rep Comput Chem 5:23, 2009.
    """
    import numpy as np
    from MDAnalysis.analysis.rms import rmsd
    plt = estilo()
    u = ctx.universo()
    idx = ctx.quadros()
    pos, _ca = posicoes_ca_alinhadas(ctx, idx)
    prot = pesados_proteina(u)
    t = np.array(ctx.tempos_ns(idx))
    r = np.array([rmsd(p, pos[0], center=False, superposition=False) for p in pos])
    rg = []
    for i in idx:
        u.trajectory[i]
        rg.append(prot.radius_of_gyration())
    rg = np.array(rg)

    def acumulada(v):
        return np.cumsum(v) / np.arange(1, len(v) + 1)

    fig, (a1, a2) = plt.subplots(2, 1, figsize=(7.4, 6.2), sharex=True)
    for ax, v, rot in ((a1, r, ctx.t("C-alpha RMSD (Å)", "RMSD de C-alfa (Å)")),
                       (a2, rg, ctx.t("Radius of gyration (Å)", "Raio de giro (Å)"))):
        ax.plot(t, v, color="#2563eb", linewidth=1.0, label=ctx.t("instantaneous", "instantâneo"))
        ax.plot(t, acumulada(v), color="#ea580c", linewidth=1.6, label=ctx.t("cumulative mean", "média acumulada"))
        ax.set_ylabel(rot)
        ax.legend()
    a2.set_xlabel(ctx.t("Time (ns)", "Tempo (ns)"))
    ctx.figura("convergencia", "convergencia.png", ctx.t("RMSD and Rg with cumulative mean",
                                                        "RMSD e Rg com média acumulada"))
    salvar(fig, ctx.caminho("convergencia", "convergencia.png"))
    salvar_csv(ctx.registrar(ctx.caminho("convergencia", "serie.csv")),
               ["tempo_ns", "rmsd_ca_A", "rmsd_media_acumulada_A", "rg_A", "rg_media_acumulada_A"],
               zip(t, r, acumulada(r), rg, acumulada(rg)))
    for nome, v, un in (("RMSD", r, "Å"), ("Rg", rg, "Å")):
        if len(t) >= 5 and t[-1] > t[0]:
            ctx.linha(f"{nome}: " + ctx.t("drift slope", "inclinação da deriva"),
                      f"{np.polyfit(t, v, 1)[0]:+.3f} {un}/ns")
        blocos = np.array_split(v, 5)
        ctx.linha(f"{nome}: " + ctx.t("mean of 5 blocks", "média de 5 blocos"),
                  " | ".join(f"{b.mean():.2f}" for b in blocos if len(b)))
        meio = len(v) // 2
        if meio >= 2:
            ctx.linha(f"{nome}: " + ctx.t("2nd half − 1st half", "2ª metade − 1ª metade"),
                      f"{v[meio:].mean() - v[:meio].mean():+.2f} {un}")
    ctx.nota = ctx.t("Descriptive indicators only; one trajectory can look converged and still be stuck in a local minimum.",
                     "Indicadores descritivos; uma trajetória pode parecer convergida e estar presa num mínimo local.")


def a_ss_dssp(ctx):
    """Estrutura secundaria por residuo e quadro (DSSP).

    DSSP: Kabsch & Sander, Biopolymers 22:2577, 1983. O MDAnalysis devolve a
    classificacao simplificada H (helice), E (fita) e - (alca).
    """
    import numpy as np
    from MDAnalysis.analysis.dssp import DSSP
    plt = estilo()
    from matplotlib.colors import ListedColormap
    u = ctx.universo()
    prot = u.select_atoms("protein")
    if len(prot.residues) < 4:
        raise Pulada(ctx.t("Too few residues for DSSP.", "Poucos resíduos para o DSSP."))
    idx = ctx.quadros(400)
    # O C-terminal do AMBER no GROMACS tem OC1/OC2 em vez de O; sem listar esses
    # nomes o DSSP recusa o sistema ("numeros desiguais de N, CA, C, O").
    run = DSSP(prot, heavyatom_names=("N", "CA", "C", "O O1 OT1 OC1")).run(frames=idx)
    ss = np.asarray(run.results.dssp)                 # (n_quadros, n_residuos)
    n_q, n_r = ss.shape
    t = np.array(ctx.tempos_ns(idx))
    cod = np.zeros(ss.shape, dtype=int)
    cod[ss == "E"] = 1
    cod[ss == "H"] = 2
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(8.0, 7.0), gridspec_kw={"height_ratios": [1, 1.6]})
    fh, fe, fc = (ss == "H").mean(axis=1) * 100, (ss == "E").mean(axis=1) * 100, (ss == "-").mean(axis=1) * 100
    a1.stackplot(t, fh, fe, fc, colors=["#2563eb", "#16a34a", "#cbd5e1"],
                 labels=[ctx.t("helix", "hélice"), ctx.t("strand", "fita"), ctx.t("coil", "alça")])
    a1.set_ylabel(ctx.t("Residues (%)", "Resíduos (%)"))
    a1.set_xlabel(ctx.t("Time (ns)", "Tempo (ns)"))
    a1.legend(loc="upper right", ncol=3)
    a1.set_xlim(t[0], t[-1] if t[-1] > t[0] else t[0] + 1)
    a1.set_ylim(0, 100)
    a2.imshow(cod.T, aspect="auto", origin="lower", interpolation="nearest",
              cmap=ListedColormap(["#cbd5e1", "#16a34a", "#2563eb"]),
              extent=[t[0], t[-1] if t[-1] > t[0] else t[0] + 1, 0.5, n_r + 0.5], vmin=0, vmax=2)
    a2.grid(False)
    a2.set_xlabel(ctx.t("Time (ns)", "Tempo (ns)"))
    a2.set_ylabel(ctx.t("Residue (order in the system)", "Resíduo (ordem no sistema)"))
    ctx.figura("ss_dssp", "ss_dssp.png", ctx.t("Secondary structure over time (blue helix, green strand, grey coil)",
                                               "Estrutura secundária no tempo (azul hélice, verde fita, cinza alça)"))
    salvar(fig, ctx.caminho("ss_dssp", "ss_dssp.png"))
    linhas = []
    for k, res in enumerate(prot.residues):
        linhas.append((res.resid, res.resname, res.segid, f"{(ss[:, k] == 'H').mean():.3f}",
                       f"{(ss[:, k] == 'E').mean():.3f}", f"{(ss[:, k] == '-').mean():.3f}"))
    salvar_csv(ctx.registrar(ctx.caminho("ss_dssp", "por_residuo.csv")),
               ["resid", "resname", "segmento", "fracao_helice", "fracao_fita", "fracao_alca"], linhas)
    ctx.linha(ctx.t("Helix (mean of frames)", "Hélice (média dos quadros)"), f"{fh.mean():.1f}%")
    ctx.linha(ctx.t("Strand (mean of frames)", "Fita (média dos quadros)"), f"{fe.mean():.1f}%")
    ctx.linha(ctx.t("Coil (mean of frames)", "Alça (média dos quadros)"), f"{fc.mean():.1f}%")
    ctx.linha(ctx.t("Helix, first → last frame", "Hélice, primeiro → último quadro"), f"{fh[0]:.1f}% → {fh[-1]:.1f}%")
    ctx.linha(ctx.t("Frames analysed", "Quadros analisados"), n_q)


def a_ramachandran(ctx):
    """Densidade de phi/psi de toda a trajetoria (Ramachandran, Ramakrishnan &
    Sasisekharan, J Mol Biol 7:95, 1963). Glicina e prolina saem a parte porque
    ocupam regioes proprias. Sem percentuais de 'regiao permitida': os limites
    dessas regioes variam de fonte para fonte e nao foram arbitrados aqui."""
    import numpy as np
    from MDAnalysis.analysis.dihedrals import Ramachandran
    plt = estilo()
    idx = ctx.quadros(300)
    angulos, nomes, ids = [], [], []
    for cadeia in seg_proteicos(ctx.universo()):
        if len(cadeia.residues) < 3:
            continue
        ram = Ramachandran(cadeia, check_protein=False).run(frames=idx)
        a = np.asarray(ram.results.angles)             # (quadros, residuos, 2) em graus
        angulos.append(a)
        residuos = ram.ag3.residues
        nomes += list(residuos.resnames)
        ids += [(r.segid, r.resid) for r in residuos]
    if not angulos:
        raise Pulada(ctx.t("No residue with phi and psi.", "Nenhum resíduo com phi e psi."))
    ang = np.concatenate(angulos, axis=1)
    nomes = np.array(nomes)
    grupos = [("geral", ctx.t("All except Gly/Pro", "Todos menos Gly/Pro"), (nomes != "GLY") & (nomes != "PRO")),
              ("gly", "Gly", nomes == "GLY"), ("pro", "Pro", nomes == "PRO")]
    fig, eixos = plt.subplots(1, 3, figsize=(11.0, 3.9), sharey=True)
    for ax, (_, rot, mask) in zip(eixos, grupos):
        x = ang[:, mask, 0].ravel()
        y = ang[:, mask, 1].ravel()
        ax.set_title(f"{rot} (n={mask.sum()})")
        if len(x) > 0:
            ax.hist2d(x, y, bins=72, range=[[-180, 180], [-180, 180]], cmap="viridis", cmin=1)
        ax.set_xlim(-180, 180)
        ax.set_ylim(-180, 180)
        ax.set_xlabel("φ (°)")
    eixos[0].set_ylabel("ψ (°)")
    ctx.figura("ramachandran", "ramachandran.png", ctx.t("Backbone dihedral density (all frames)",
                                                         "Densidade dos diedros do esqueleto (todos os quadros)"))
    salvar(fig, ctx.caminho("ramachandran", "ramachandran.png"))
    rad = np.deg2rad(ang)
    linhas = []
    for k in range(ang.shape[1]):
        phi, psi = rad[:, k, 0], rad[:, k, 1]
        linhas.append((ids[k][0], ids[k][1], nomes[k],
                       f"{np.rad2deg(np.arctan2(np.sin(phi).mean(), np.cos(phi).mean())):.1f}",
                       f"{np.rad2deg(np.arctan2(np.sin(psi).mean(), np.cos(psi).mean())):.1f}"))
    salvar_csv(ctx.registrar(ctx.caminho("ramachandran", "por_residuo.csv")),
               ["segmento", "resid", "resname", "phi_medio_graus", "psi_medio_graus"], linhas)
    ctx.linha(ctx.t("Residues with φ/ψ", "Resíduos com φ/ψ"), ang.shape[1])
    ctx.linha(ctx.t("Frames analysed", "Quadros analisados"), ang.shape[0])
    ctx.nota = ctx.t("Density only; the figure does not classify residues as allowed or outlier.",
                     "Só densidade; a figura não classifica resíduos como permitidos ou fora do esperado.")


def a_forma(ctx):
    """Asfericidade e parametro de forma (tensor de giro). Dima & Thirumalai,
    J Phys Chem B 108:6564, 2004; implementacao do MDAnalysis."""
    import numpy as np
    plt = estilo()
    u = ctx.universo()
    prot = pesados_proteina(u)
    idx = ctx.quadros()
    asf, forma, rg = [], [], []
    for i in idx:
        u.trajectory[i]
        asf.append(prot.asphericity())
        forma.append(prot.shape_parameter())
        rg.append(prot.radius_of_gyration())
    t = np.array(ctx.tempos_ns(idx))
    fig, eixos = plt.subplots(3, 1, figsize=(7.2, 7.4), sharex=True)
    for ax, v, rot in zip(eixos, (asf, forma, rg),
                          (ctx.t("Asphericity (0 = sphere)", "Asfericidade (0 = esfera)"),
                           ctx.t("Shape parameter (<0 oblate, >0 prolate)", "Parâmetro de forma (<0 oblato, >0 prolato)"),
                           ctx.t("Radius of gyration (Å)", "Raio de giro (Å)"))):
        ax.plot(t, v, color="#7c3aed", linewidth=1.0)
        ax.set_ylabel(rot)
    eixos[-1].set_xlabel(ctx.t("Time (ns)", "Tempo (ns)"))
    ctx.figura("forma", "forma.png", ctx.t("Protein shape over time", "Forma da proteína no tempo"))
    salvar(fig, ctx.caminho("forma", "forma.png"))
    salvar_csv(ctx.registrar(ctx.caminho("forma", "serie.csv")),
               ["tempo_ns", "asfericidade", "parametro_de_forma", "rg_A"], zip(t, asf, forma, rg))
    ctx.linha(ctx.t("Asphericity", "Asfericidade"), media_dp(asf))
    ctx.linha(ctx.t("Shape parameter", "Parâmetro de forma"), media_dp(forma))
    ctx.linha(ctx.t("Radius of gyration (Å)", "Raio de giro (Å)"), media_dp(rg))


def a_contatos_nativos(ctx):
    """Fracao de contatos nativos Q(t).

    Definicao DESTE projeto (variante simples do Q de Best, Hummer & Eaton,
    PNAS 110:17874, 2013, que usa funcao suave sobre atomos pesados): pares de
    residuos com Cbeta (Calfa na glicina) a menos de 8,0 A no primeiro quadro e
    separacao de sequencia > 3 na mesma cadeia (ou cadeias diferentes) sao
    'nativos'; o contato conta como mantido enquanto a distancia <= 1,2 x a
    inicial. Limiar de 8 A e tolerancia de 20% sao escolhas do projeto.
    """
    import numpy as np
    from MDAnalysis.lib.distances import distance_array
    plt = estilo()
    u = ctx.universo()
    pts = u.select_atoms("protein and (name CB or (resname GLY and name CA))")
    if len(pts) < 8:
        raise Pulada(ctx.t("Too few residues.", "Poucos resíduos."))
    cadeia = np.array([a.segindex for a in pts])
    ordem = np.arange(len(pts))
    mesma = cadeia[:, None] == cadeia[None, :]
    sep_ok = np.abs(ordem[:, None] - ordem[None, :]) > 3
    valido = np.triu(np.where(mesma, sep_ok, True), k=1)
    idx = ctx.quadros(400)
    u.trajectory[idx[0]]
    d0 = distance_array(pts.positions, pts.positions, box=u.dimensions)
    nativo = valido & (d0 < 8.0)
    if nativo.sum() == 0:
        raise Pulada(ctx.t("No native contact found.", "Nenhum contato nativo encontrado."))
    inter = nativo & ~mesma
    intra = nativo & mesma
    q_tot, q_intra, q_inter = [], [], []
    for i in idx:
        u.trajectory[i]
        d = distance_array(pts.positions, pts.positions, box=u.dimensions)
        mant = d <= 1.2 * d0
        q_tot.append((mant & nativo).sum() / nativo.sum())
        q_intra.append((mant & intra).sum() / intra.sum() if intra.sum() else np.nan)
        q_inter.append((mant & inter).sum() / inter.sum() if inter.sum() else np.nan)
    t = np.array(ctx.tempos_ns(idx))
    fig, ax = plt.subplots(figsize=(7.2, 4.0))
    ax.plot(t, q_tot, color="#2563eb", label=ctx.t("all native contacts", "todos os contatos nativos"))
    if inter.sum():
        ax.plot(t, q_intra, color="#16a34a", label=ctx.t("within chains", "dentro das cadeias"))
        ax.plot(t, q_inter, color="#ea580c", label=ctx.t("between chains (interface)", "entre cadeias (interface)"))
    ax.set_ylim(0, 1.02)
    ax.set_xlabel(ctx.t("Time (ns)", "Tempo (ns)"))
    ax.set_ylabel("Q")
    ax.legend()
    ctx.figura("contatos_nativos", "q.png", ctx.t("Fraction of native contacts", "Fração de contatos nativos"))
    salvar(fig, ctx.caminho("contatos_nativos", "q.png"))
    salvar_csv(ctx.registrar(ctx.caminho("contatos_nativos", "serie.csv")),
               ["tempo_ns", "Q_total", "Q_dentro_das_cadeias", "Q_interface"], zip(t, q_tot, q_intra, q_inter))
    ctx.linha(ctx.t("Native contacts (pairs)", "Contatos nativos (pares)"), int(nativo.sum()))
    ctx.linha("Q " + ctx.t("mean ± SD", "média ± DP"), media_dp(q_tot))
    ctx.linha("Q " + ctx.t("last frame", "último quadro"), f"{q_tot[-1]:.3f}")
    if inter.sum():
        ctx.linha(ctx.t("Interface pairs / Q interface (mean)", "Pares na interface / Q interface (média)"),
                  f"{int(inter.sum())} / {np.nanmean(q_inter):.3f}")
    ctx.nota = ctx.t("Residue-level definition (8 Å, ×1.2) chosen by the project; not the atomic soft Q of the literature.",
                     "Definição por resíduo (8 Å, ×1,2) escolhida pelo projeto; não é o Q suave atômico da literatura.")


def a_rmsf_bfator(ctx):
    """RMSF de C-alfa por residuo e fator B equivalente, B = 8*pi^2/3 * RMSF^2
    (relacao padrao entre flutuacao isotropica e fator de temperatura). O PDB sai
    com o fator B no campo de temperatura, para colorir no visualizador."""
    import numpy as np
    plt = estilo()
    u = ctx.universo()
    idx = ctx.quadros()
    pos, ca = posicoes_ca_alinhadas(ctx, idx)
    media = pos.mean(axis=0)
    rmsf = np.sqrt(((pos - media) ** 2).sum(axis=2).mean(axis=0))
    bfator = 8.0 * np.pi ** 2 / 3.0 * rmsf ** 2
    prot = u.select_atoms("protein")
    if not hasattr(u.atoms, "tempfactors"):
        u.add_TopologyAttr("tempfactors")
    por_res = {r.resindex: min(float(b), 999.99) for r, b in zip(ca.residues, bfator)}
    u.trajectory[idx[-1]]
    prot.tempfactors = np.array([por_res.get(a.resindex, 0.0) for a in prot])
    caminho_pdb = ctx.registrar(ctx.caminho("rmsf_bfator", "bfator.pdb"))
    prot.write(caminho_pdb)
    fig, ax = plt.subplots(figsize=(8.0, 3.8))
    x = np.arange(1, len(rmsf) + 1)
    ax.plot(x, bfator, color="#db2777", linewidth=1.2)
    ax.set_xlabel(ctx.t("Residue (order in the system)", "Resíduo (ordem no sistema)"))
    ax.set_ylabel(ctx.t("B-factor (Å²)", "Fator B (Å²)"))
    ctx.figura("rmsf_bfator", "bfator.png", ctx.t("Flexibility as B-factor per residue", "Flexibilidade como fator B por resíduo"))
    salvar(fig, ctx.caminho("rmsf_bfator", "bfator.png"))
    salvar_csv(ctx.registrar(ctx.caminho("rmsf_bfator", "por_residuo.csv")),
               ["segmento", "resid", "resname", "rmsf_A", "fator_B_A2"],
               [(r.segid, r.resid, r.resname, f"{a:.3f}", f"{b:.2f}") for r, a, b in zip(ca.residues, rmsf, bfator)])
    top = np.argsort(rmsf)[::-1][:5]
    ctx.linha(ctx.t("Most flexible residues", "Resíduos mais flexíveis"),
              ", ".join(f"{ca.residues[k].resname}{ca.residues[k].resid} ({rmsf[k]:.2f} Å)" for k in top))
    ctx.linha(ctx.t("Mean RMSF", "RMSF médio"), f"{rmsf.mean():.2f} Å")
    ctx.nota = ctx.t("This is the simulation's B-factor, not a crystallographic one; the PDB carries it in the temperature column.",
                     "É o fator B da simulação, não o cristalográfico; o PDB o traz na coluna de temperatura.")


def a_rmsd_matriz(ctx):
    """RMSD de C-alfa entre todos os pares de quadros (QCP: Theobald, Acta
    Cryst A 61:478, 2005). Amostra de ate 150 quadros: o custo cresce com o
    quadrado do numero de quadros."""
    import numpy as np
    plt = estilo()
    idx = ctx.quadros(150)
    pos, _ = posicoes_ca_alinhadas(ctx, idx)
    M = rmsd_pares(pos)
    t = np.array(ctx.tempos_ns(idx))
    fig, ax = plt.subplots(figsize=(6.2, 5.4))
    im = ax.imshow(M, origin="lower", cmap="viridis", extent=[t[0], t[-1], t[0], t[-1]])
    fig.colorbar(im, ax=ax).set_label("RMSD (Å)")
    ax.grid(False)
    ax.set_xlabel(ctx.t("Time (ns)", "Tempo (ns)"))
    ax.set_ylabel(ctx.t("Time (ns)", "Tempo (ns)"))
    ctx.figura("rmsd_matriz", "matriz.png", ctx.t("C-alpha RMSD between frames", "RMSD de C-alfa entre quadros"))
    salvar(fig, ctx.caminho("rmsd_matriz", "matriz.png"))
    salvar_csv(ctx.registrar(ctx.caminho("rmsd_matriz", "matriz.csv")),
               ["tempo_ns"] + [f"{x:.4f}" for x in t],
               [[f"{t[i]:.4f}"] + [f"{v:.3f}" for v in M[i]] for i in range(len(t))])
    off = M[np.triu_indices(len(t), 1)]
    ctx.linha(ctx.t("Frames in the matrix", "Quadros na matriz"), len(t))
    ctx.linha(ctx.t("Mean / maximum RMSD between frames", "RMSD médio / máximo entre quadros"),
              f"{off.mean():.2f} / {off.max():.2f} Å")


CORTE_AGRUPAMENTO_A = 2.0     # escolha do projeto: RMSD de C-alfa, em angstrom


def a_agrupamento(ctx):
    """Agrupamento hierarquico (ligacao media) de quadros por RMSD de C-alfa.

    Metodo: Shao, Cheatham et al., J Chem Theory Comput 3:2312, 2007 (compara
    algoritmos de agrupamento de trajetorias; a ligacao media esta entre os que
    melhor se saem); conceito do corte em RMSD: Daura et al., Angew Chem Int Ed
    38:236, 1999. O corte (2,0 A) e escolha do projeto. Amostra de ate 250
    quadros (custo quadratico)."""
    import numpy as np
    from scipy.cluster.hierarchy import fcluster, linkage
    from scipy.spatial.distance import squareform
    plt = estilo()
    u = ctx.universo()
    idx = ctx.quadros(250)
    pos, _ = posicoes_ca_alinhadas(ctx, idx)
    M = rmsd_pares(pos)
    t = np.array(ctx.tempos_ns(idx))
    if len(idx) < 3:
        raise Pulada(ctx.t("Too few frames.", "Poucos quadros."))
    Z = linkage(squareform(M, checks=False), method="average")
    rot = fcluster(Z, t=CORTE_AGRUPAMENTO_A, criterion="distance")
    ordem = sorted(set(rot), key=lambda c: -(rot == c).sum())
    novo = {c: k + 1 for k, c in enumerate(ordem)}
    grupo = np.array([novo[c] for c in rot])
    n_grupos = len(ordem)
    pop = [(k, int((grupo == k).sum())) for k in range(1, n_grupos + 1)]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10.4, 4.0), gridspec_kw={"width_ratios": [1.6, 1]})
    a1.scatter(t, grupo, c=grupo, cmap="tab10", s=16)
    a1.set_xlabel(ctx.t("Time (ns)", "Tempo (ns)"))
    a1.set_ylabel(ctx.t("Cluster", "Grupo"))
    a1.set_yticks(range(1, min(n_grupos, 12) + 1))
    top = pop[:10]
    a2.bar([str(k) for k, _ in top], [100.0 * n / len(idx) for _, n in top], color="#2563eb")
    a2.set_xlabel(ctx.t("Cluster", "Grupo"))
    a2.set_ylabel(ctx.t("Population (%)", "População (%)"))
    ctx.figura("agrupamento", "agrupamento.png",
               ctx.t(f"Clusters at {CORTE_AGRUPAMENTO_A:g} Å", f"Grupos com corte de {CORTE_AGRUPAMENTO_A:g} Å"))
    salvar(fig, ctx.caminho("agrupamento", "agrupamento.png"))
    salvar_csv(ctx.registrar(ctx.caminho("agrupamento", "quadros.csv")),
               ["indice_quadro", "tempo_ns", "grupo"], zip(idx, t, grupo))
    conteudo = u.select_atoms("protein" + (f" or resname {ctx.ligante}" if ctx.ligante else ""))
    for k, n in pop[:3]:
        membros = np.where(grupo == k)[0]
        sub = M[np.ix_(membros, membros)]
        medoide = int(membros[np.argmin(sub.mean(axis=1))])
        u.trajectory[idx[medoide]]
        conteudo.write(ctx.registrar(ctx.caminho("agrupamento", f"representativo_grupo{k}.pdb")))
        ctx.linha(ctx.t(f"Cluster {k}", f"Grupo {k}"),
                  ctx.t(f"{100.0 * n / len(idx):.1f}% of frames; representative frame {idx[medoide]} "
                        f"({t[medoide]:.3f} ns)",
                        f"{100.0 * n / len(idx):.1f}% dos quadros; quadro representativo {idx[medoide]} "
                        f"({t[medoide]:.3f} ns)"))
    ctx.linha(ctx.t("Number of clusters", "Número de grupos"), n_grupos)
    ctx.nota = ctx.t("Cutoff chosen by the project; a different cutoff gives a different number of clusters.",
                     "Corte escolhido pelo projeto; outro corte dá outro número de grupos.")


def a_pca_fel(ctx):
    """PCA de C-alfa e paisagem tipo energia livre: reaproveita as funcoes do
    relatorio automatico (analise_md.py): Amadei, Linssen & Berendsen, Proteins
    17:412, 1993; paisagem por inversao de Boltzmann, indicador visual."""
    am = importar_analise_md(ctx)
    am.aplicar_tema()
    temp = float(am.ler_parametros(ctx.raiz).get("TEMP_K", "300") or 300)
    png_pca = ctx.figura("pca_fel", "pca.png", ctx.t("PCA of C-alpha", "PCA de C-alfa"))
    png_fel = ctx.figura("pca_fel", "paisagem.png", ctx.t("Free-energy-like landscape (PC1 × PC2)",
                                                          "Paisagem tipo energia livre (PC1 × PC2)"))
    res = am.analisar_pca_fel(ctx.tpr, ctx.xtc, temp, png_pca, png_fel)
    if not res:
        ctx.figuras.clear()
        ctx.arquivos.clear()
        raise Pulada(ctx.t("Too few C-alpha atoms or frames for PCA.", "Poucos C-alfa ou quadros para a PCA."))
    ctx.linha(ctx.t("Variance in PC1", "Variância em PC1"), f"{res['variancia_pc1'] * 100:.1f}%")
    ctx.linha(ctx.t("Cumulative variance PC1+PC2", "Variância acumulada PC1+PC2"), f"{res['variancia_pc2'] * 100:.1f}%")
    ctx.linha(ctx.t("Frames", "Quadros"), res["n_quadros"])
    ctx.nota = ctx.t("The landscape is a visual indicator of occupancy, not an absolute free energy.",
                     "A paisagem é um indicador visual de ocupação, não uma energia livre absoluta.")


def importar_analise_md(ctx):
    os.environ["REPORT_LANG"] = ctx.idioma
    aqui = os.path.dirname(os.path.abspath(__file__))
    if aqui not in sys.path:
        sys.path.insert(0, aqui)
    import analise_md
    return analise_md


def a_dccm(ctx):
    """Correlacao cruzada dinamica de C-alfa: C_ij = <dr_i . dr_j> /
    sqrt(<dr_i^2><dr_j^2>), com dr = deslocamento em relacao a estrutura media
    apos ajuste (Ichiye & Karplus, Proteins 11:205, 1991; Hunenberger, Mark &
    van Gunsteren, J Mol Biol 252:492, 1995). Ate 600 quadros e 1500 C-alfa."""
    import numpy as np
    plt = estilo()
    idx = ctx.quadros(600)
    pos, ca = posicoes_ca_alinhadas(ctx, idx)
    if pos.shape[1] > 1500:
        raise Pulada(ctx.t("More than 1500 C-alpha: matrix too large.", "Mais de 1500 C-alfa: matriz grande demais."))
    from MDAnalysis.analysis import align
    for _ in range(2):                      # reajusta a media (duas passadas bastam para estabilizar)
        media = pos.mean(axis=0)
        mc = media.mean(axis=0)
        for k in range(pos.shape[0]):
            c = pos[k].mean(axis=0)
            R, _ = align.rotation_matrix(pos[k] - c, media - mc)
            pos[k] = (pos[k] - c) @ R.T + mc
    desl = pos - pos.mean(axis=0)
    cov = np.einsum("fid,fjd->ij", desl, desl) / desl.shape[0]
    d = np.sqrt(np.diag(cov))
    d[d == 0] = 1.0
    C = cov / np.outer(d, d)
    fig, ax = plt.subplots(figsize=(6.6, 5.6))
    im = ax.imshow(C, origin="lower", cmap="RdBu_r", vmin=-1, vmax=1)
    fig.colorbar(im, ax=ax).set_label("C_ij")
    ax.grid(False)
    fronteiras = np.where(np.diff(ca.segindices) != 0)[0] + 0.5
    for f in fronteiras:
        ax.axhline(f, color="k", linewidth=0.5)
        ax.axvline(f, color="k", linewidth=0.5)
    ax.set_xlabel(ctx.t("Residue (order in the system)", "Resíduo (ordem no sistema)"))
    ax.set_ylabel(ctx.t("Residue (order in the system)", "Resíduo (ordem no sistema)"))
    ctx.figura("dccm", "dccm.png", ctx.t("Dynamic cross-correlation (C-alpha)", "Correlação cruzada dinâmica (C-alfa)"))
    salvar(fig, ctx.caminho("dccm", "dccm.png"))
    nomes = [f"{r.resname}{r.resid}" for r in ca.residues]
    salvar_csv(ctx.registrar(ctx.caminho("dccm", "matriz.csv")), [""] + nomes,
               [[nomes[i]] + [f"{v:.3f}" for v in C[i]] for i in range(len(nomes))])
    n = len(nomes)
    ii, jj = np.triu_indices(n, k=10)
    if len(ii):
        v = C[ii, jj]
        for rot, ordem in ((ctx.t("Strongest correlated pairs (|i−j|≥10)", "Pares mais correlacionados (|i−j|≥10)"), np.argsort(v)[::-1][:3]),
                           (ctx.t("Strongest anti-correlated pairs (|i−j|≥10)", "Pares mais anticorrelacionados (|i−j|≥10)"), np.argsort(v)[:3])):
            ctx.linha(rot, "; ".join(f"{nomes[ii[k]]}–{nomes[jj[k]]} ({v[k]:+.2f})" for k in ordem))
    ctx.linha(ctx.t("Frames / C-alpha", "Quadros / C-alfa"), f"{pos.shape[0]} / {n}")
    ctx.nota = ctx.t("Correlation of displacements in one trajectory; it does not show causality or allostery by itself.",
                     "Correlação de deslocamentos numa trajetória; não mostra causalidade nem alosteria por si só.")


def a_rmsd_cadeias(ctx):
    """RMSD por cadeia: (1) cada cadeia ajustada nela mesma (mudanca interna) e
    (2) ajuste global em todos os C-alfa e RMSD da cadeia sem novo ajuste
    (movimento relativo entre as cadeias). Ajuste: QCP, Theobald 2005."""
    import numpy as np
    from MDAnalysis.analysis.rms import rmsd
    plt = estilo()
    u = ctx.universo()
    cadeias = [c for c in seg_proteicos(u) if len(c.select_atoms("name CA")) >= 3]
    if len(cadeias) < 2:
        raise Pulada(ctx.t("Only one protein chain.", "Há uma só cadeia proteica."))
    idx = ctx.quadros()
    pos, ca = posicoes_ca_alinhadas(ctx, idx)          # ajuste global
    seg = ca.segindices
    t = np.array(ctx.tempos_ns(idx))
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(7.4, 6.2), sharex=True)
    colunas, cab = [t], ["tempo_ns"]
    for k, cad in enumerate(cadeias):
        m = seg == cad.segindices[0]
        nome = cad.segids[0]
        interno = [rmsd(p[m], pos[0][m], center=True, superposition=True) for p in pos]
        glob = [rmsd(p[m], pos[0][m], center=False, superposition=False) for p in pos]
        a1.plot(t, interno, label=nome)
        a2.plot(t, glob, label=nome)
        colunas += [interno, glob]
        cab += [f"{nome}_ajuste_proprio_A", f"{nome}_ajuste_global_A"]
        ctx.linha(nome, ctx.t(f"self-fit {media_dp(interno)} Å; global fit {media_dp(glob)} Å",
                              f"ajuste próprio {media_dp(interno)} Å; ajuste global {media_dp(glob)} Å"))
    a1.set_ylabel(ctx.t("RMSD, own fit (Å)", "RMSD, ajuste próprio (Å)"))
    a2.set_ylabel(ctx.t("RMSD, global fit (Å)", "RMSD, ajuste global (Å)"))
    a2.set_xlabel(ctx.t("Time (ns)", "Tempo (ns)"))
    a1.legend()
    ctx.figura("rmsd_cadeias", "rmsd_cadeias.png", ctx.t("RMSD per chain", "RMSD por cadeia"))
    salvar(fig, ctx.caminho("rmsd_cadeias", "rmsd_cadeias.png"))
    salvar_csv(ctx.registrar(ctx.caminho("rmsd_cadeias", "serie.csv")), cab, zip(*colunas))


def a_hbonds_ocupacao(ctx):
    """Ocupacao das pontes de hidrogenio por par doador-aceptor.

    Criterio geometrico (Luzar & Chandler, Nature 379:55, 1996): distancia
    doador-aceptor <= 3,0 A e angulo doador-H-aceptor >= 150 graus, os padroes do
    HydrogenBondAnalysis do MDAnalysis (Michaud-Agrawal et al., 2011). Doadores e
    aceptores: N, O e S dos grupos analisados, hidrogenios por nome (H*) e par
    por distancia. Grupos: proteina-ligante, cadeia contra cadeia, ou dentro da
    proteina (pares de residuos vizinhos, |i-j| <= 1, ficam de fora)."""
    import numpy as np
    from MDAnalysis.analysis.hydrogenbonds import HydrogenBondAnalysis
    plt = estilo()
    u = ctx.universo()
    cadeias = seg_proteicos(u)
    if ctx.ligante and len(u.select_atoms(f"resname {ctx.ligante}")) > 0:
        g1, g2 = "protein", f"resname {ctx.ligante}"
        modo = ctx.t("protein–ligand", "proteína–ligante")
    elif len(cadeias) >= 2:
        g1, g2 = f"segid {cadeias[0].segids[0]}", f"segid {cadeias[1].segids[0]}"
        modo = ctx.t(f"chain {cadeias[0].segids[0]} – chain {cadeias[1].segids[0]}",
                     f"cadeia {cadeias[0].segids[0]} – cadeia {cadeias[1].segids[0]}")
    else:
        g1 = g2 = "protein"
        modo = ctx.t("inside the protein", "dentro da proteína")
    escopo = f"({g1}) or ({g2})"
    hb = HydrogenBondAnalysis(
        universe=u,
        donors_sel=f"({escopo}) and (name N* O* S*)",
        hydrogens_sel=f"({escopo}) and name H*",
        acceptors_sel=f"({escopo}) and (name N* O* S*)",
        between=None if g1 == g2 else [g1, g2],
        d_a_cutoff=3.0, d_h_a_angle_cutoff=150, update_selections=False)
    idx = ctx.quadros(300)
    hb.run(frames=idx)
    dados = np.asarray(hb.results.hbonds)
    n_q = len(idx)
    if dados.size == 0:
        raise Pulada(ctx.t("No hydrogen bond found with the geometric criterion.",
                           "Nenhuma ponte de hidrogênio encontrada pelo critério geométrico."))
    ocupacao = {}
    for quadro, d, h, a, *_ in dados:
        rd, ra = u.atoms[int(d)].residue, u.atoms[int(a)].residue
        if g1 == g2 and abs(rd.resindex - ra.resindex) <= 1:
            continue
        chave = (int(d), int(a))
        ocupacao.setdefault(chave, set()).add(int(quadro))
    if not ocupacao:
        raise Pulada(ctx.t("Only neighbouring-residue bonds were found.", "Só foram achadas pontes entre resíduos vizinhos."))

    def rotulo(i):
        at = u.atoms[i]
        return f"{at.resname}{at.resid}:{at.name}"

    linhas = sorted(((rotulo(d), rotulo(a), len(q) / n_q * 100.0) for (d, a), q in ocupacao.items()),
                    key=lambda x: -x[2])
    salvar_csv(ctx.registrar(ctx.caminho("hbonds_ocupacao", "pares.csv")),
               ["doador", "aceptor", "ocupacao_pct"], [(a, b, f"{c:.1f}") for a, b, c in linhas])
    top = linhas[:15]
    por_quadro = {}
    for quadro, *_ in dados:
        por_quadro[int(quadro)] = por_quadro.get(int(quadro), 0) + 1
    t = np.array(ctx.tempos_ns(idx))
    cont = [por_quadro.get(i, 0) for i in idx]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11.0, 4.6), gridspec_kw={"width_ratios": [1.1, 1]})
    a1.barh([f"{a} → {b}" for a, b, _ in top][::-1], [c for *_, c in top][::-1], color="#0d9488")
    a1.set_xlabel(ctx.t("Occupancy (% of frames)", "Ocupação (% dos quadros)"))
    a1.set_xlim(0, 100)
    a2.plot(t, cont, color="#2563eb", linewidth=1.0)
    a2.set_xlabel(ctx.t("Time (ns)", "Tempo (ns)"))
    a2.set_ylabel(ctx.t("Hydrogen bonds per frame", "Pontes de hidrogênio por quadro"))
    ctx.figura("hbonds_ocupacao", "hbonds.png", ctx.t(f"Hydrogen bonds, {modo}", f"Pontes de hidrogênio, {modo}"))
    salvar(fig, ctx.caminho("hbonds_ocupacao", "hbonds.png"))
    ctx.linha(ctx.t("Group", "Grupo"), modo)
    ctx.linha(ctx.t("Pairs found / with occupancy ≥ 50%", "Pares encontrados / com ocupação ≥ 50%"),
              f"{len(linhas)} / {sum(1 for *_, c in linhas if c >= 50)}")
    ctx.linha(ctx.t("Bonds per frame (mean ± SD)", "Pontes por quadro (média ± DP)"), media_dp(cont))
    for a, b, c in top[:5]:
        ctx.linha(f"{a} → {b}", f"{c:.1f}%")


def a_ponte_salina(ctx):
    """Pontes salinas: oxigenios de carboxilato (Asp OD1/OD2, Glu OE1/OE2) e
    nitrogenios de base (Lys NZ, Arg NE/NH1/NH2) a menos de 4,0 A (Barlow &
    Thornton, J Mol Biol 168:867, 1983). O par de residuos conta como ponte no
    quadro em que QUALQUER par de atomos esta dentro do corte. Pares presentes em
    pelo menos 10% dos quadros entram na tabela (limiar do projeto)."""
    import numpy as np
    from MDAnalysis.lib.distances import distance_array
    plt = estilo()
    u = ctx.universo()
    acido = u.select_atoms("protein and ((resname ASP and name OD1 OD2) or (resname GLU and name OE1 OE2))")
    base = u.select_atoms("protein and ((resname LYS and name NZ) or (resname ARG and name NE NH1 NH2))")
    if len(acido) == 0 or len(base) == 0:
        raise Pulada(ctx.t("No Asp/Glu together with Lys/Arg in the system.", "Sem Asp/Glu junto com Lys/Arg no sistema."))

    def inicios(ag):
        r = ag.resindices
        return np.r_[0, np.where(np.diff(r) != 0)[0] + 1], ag.residues
    ia, res_a = inicios(acido)
    ib, res_b = inicios(base)
    idx = ctx.quadros(400)
    mat = np.zeros((len(idx), len(res_a), len(res_b)), dtype=bool)
    for k, i in enumerate(idx):
        u.trajectory[i]
        d = distance_array(acido.positions, base.positions, box=u.dimensions)
        d = np.minimum.reduceat(d, ia, axis=0)
        d = np.minimum.reduceat(d, ib, axis=1)
        mat[k] = d < 4.0
    occ = mat.mean(axis=0) * 100.0
    pares = [(f"{res_a[i].resname}{res_a[i].resid}", f"{res_b[j].resname}{res_b[j].resid}", occ[i, j])
             for i in range(occ.shape[0]) for j in range(occ.shape[1]) if occ[i, j] > 0]
    pares.sort(key=lambda x: -x[2])
    salvar_csv(ctx.registrar(ctx.caminho("ponte_salina", "pares.csv")),
               ["acido", "base", "ocupacao_pct"], [(a, b, f"{c:.1f}") for a, b, c in pares])
    t = np.array(ctx.tempos_ns(idx))
    cont = mat.sum(axis=(1, 2))
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10.4, 4.2), gridspec_kw={"width_ratios": [1.1, 1]})
    top = [p for p in pares if p[2] >= 10.0][:12] or pares[:5]
    if top:
        a1.barh([f"{a} – {b}" for a, b, _ in top][::-1], [c for *_, c in top][::-1], color="#db2777")
    else:
        a1.text(0.5, 0.5, ctx.t("no pair within 4 Å in any frame", "nenhum par a menos de 4 Å em qualquer quadro"),
                ha="center", va="center", transform=a1.transAxes, color="#666666")
        a1.set_yticks([])
    a1.set_xlabel(ctx.t("Occupancy (% of frames)", "Ocupação (% dos quadros)"))
    a1.set_xlim(0, 100)
    a2.plot(t, cont, color="#7c3aed", linewidth=1.0)
    a2.set_xlabel(ctx.t("Time (ns)", "Tempo (ns)"))
    a2.set_ylabel(ctx.t("Salt bridges per frame", "Pontes salinas por quadro"))
    ctx.figura("ponte_salina", "pontes_salinas.png", ctx.t("Salt bridges (< 4 Å)", "Pontes salinas (< 4 Å)"))
    salvar(fig, ctx.caminho("ponte_salina", "pontes_salinas.png"))
    ctx.linha(ctx.t("Acidic / basic residues", "Resíduos ácidos / básicos"), f"{len(res_a)} / {len(res_b)}")
    ctx.linha(ctx.t("Pairs with occupancy ≥ 50%", "Pares com ocupação ≥ 50%"), sum(1 for *_, c in pares if c >= 50))
    ctx.linha(ctx.t("Salt bridges per frame (mean ± SD)", "Pontes salinas por quadro (média ± DP)"), media_dp(cont))
    for a, b, c in pares[:5]:
        ctx.linha(f"{a} – {b}", f"{c:.1f}%")


def a_interface_cadeias(ctx):
    """Interface entre cadeias proteicas: distancia minima e entre centros de
    massa, numero de pares de residuos em contato (qualquer par de atomos pesados
    a menos de 4,5 A, corte do projeto) e residuos mais persistentes. Com tres ou
    mais cadeias, o grafico mostra o par com mais contatos; o CSV traz todos."""
    import itertools
    import numpy as np
    from MDAnalysis.lib.distances import capped_distance
    plt = estilo()
    u = ctx.universo()
    cadeias = [c.select_atoms("not name H*") for c in seg_proteicos(u)][:6]
    if len(cadeias) < 2:
        raise Pulada(ctx.t("Only one protein chain.", "Há uma só cadeia proteica."))
    idx = ctx.quadros(300)
    pares = list(itertools.combinations(range(len(cadeias)), 2))
    serie = {p: {"min": [], "com": [], "n": []} for p in pares}
    persist = {}
    for i in idx:
        u.trajectory[i]
        for (a, b) in pares:
            A, B = cadeias[a], cadeias[b]
            cp, dist = capped_distance(A.positions, B.positions, 15.0, box=u.dimensions, return_distances=True)
            serie[(a, b)]["min"].append(float(dist.min()) if len(dist) else 15.0)
            com_a = A.center_of_mass()
            com_b = B.center_of_mass()
            serie[(a, b)]["com"].append(float(np.linalg.norm(com_a - com_b)))
            perto = cp[dist < 4.5] if len(dist) else cp
            res = {(A.resindices[x], B.resindices[y]) for x, y in perto}
            serie[(a, b)]["n"].append(len(res))
            # cada residuo conta UMA vez por quadro (antes contava uma vez por par
            # em contato e a persistencia passava de 100%)
            for r in {int(ra) for ra, _ in res} | {int(rb) for _, rb in res}:
                persist[(a, b, r)] = persist.get((a, b, r), 0) + 1
    t = np.array(ctx.tempos_ns(idx))
    principal = max(pares, key=lambda p: np.mean(serie[p]["n"]))
    nome = lambda k: cadeias[k].segids[0]
    salvar_csv(ctx.registrar(ctx.caminho("interface_cadeias", "serie.csv")),
               ["tempo_ns"] + [f"{nome(a)}-{nome(b)}_{c}" for (a, b) in pares for c in ("dist_min_A", "dist_com_A", "pares_residuos")],
               zip(t, *[serie[p][c] for p in pares for c in ("min", "com", "n")]))
    sa, sb = principal
    fig, (a1, a2, a3) = plt.subplots(1, 3, figsize=(13.0, 3.9))
    a1.plot(t, serie[principal]["min"], color="#2563eb", label=ctx.t("minimum", "mínima"))
    a1.plot(t, serie[principal]["com"], color="#ea580c", label=ctx.t("centres of mass", "centros de massa"))
    a1.set_xlabel(ctx.t("Time (ns)", "Tempo (ns)"))
    a1.set_ylabel(ctx.t("Distance (Å)", "Distância (Å)"))
    a1.legend()
    a1.set_title(f"{nome(sa)} – {nome(sb)}")
    a2.plot(t, serie[principal]["n"], color="#16a34a")
    a2.set_xlabel(ctx.t("Time (ns)", "Tempo (ns)"))
    a2.set_ylabel(ctx.t("Residue pairs in contact", "Pares de resíduos em contato"))
    linhas = []
    for (a, b, r), c in persist.items():
        if (a, b) == principal:
            alvo = u.residues[r]
            linhas.append((f"{alvo.resname}{alvo.resid}", nome(a if alvo.segid == nome(a) else b), c / len(idx) * 100.0))
    linhas.sort(key=lambda x: -x[2])
    top = linhas[:12]
    if top:
        a3.barh([f"{n} ({ch})" for n, ch, _ in top][::-1], [c for *_, c in top][::-1], color="#7c3aed")
    a3.set_xlabel(ctx.t("Frames at the interface (%)", "Quadros na interface (%)"))
    a3.set_xlim(0, 100)
    ctx.figura("interface_cadeias", "interface.png", ctx.t("Interface between chains", "Interface entre cadeias"))
    salvar(fig, ctx.caminho("interface_cadeias", "interface.png"))
    salvar_csv(ctx.registrar(ctx.caminho("interface_cadeias", "residuos.csv")),
               ["residuo", "cadeia", "quadros_na_interface_pct"], [(a, b, f"{c:.1f}") for a, b, c in linhas])
    for (a, b) in pares:
        ctx.linha(f"{nome(a)} – {nome(b)}",
                  ctx.t(f"min. distance {media_dp(serie[(a, b)]['min'])} Å; centres {media_dp(serie[(a, b)]['com'])} Å; "
                        f"residue pairs {media_dp(serie[(a, b)]['n'])}",
                        f"dist. mínima {media_dp(serie[(a, b)]['min'])} Å; centros {media_dp(serie[(a, b)]['com'])} Å; "
                        f"pares de resíduos {media_dp(serie[(a, b)]['n'])}"))
    for n, ch, c in top[:5]:
        ctx.linha(ctx.t("Persistent interface residue", "Resíduo de interface persistente") + f" {ch}", f"{n}: {c:.0f}%")


RAIO_HIDRATACAO_A = 3.5      # escolha do projeto (perto do 1o minimo do g(r) proteina-agua)


def _aguas_perto(agua, alvo, box, raio=RAIO_HIDRATACAO_A):
    from MDAnalysis.lib.distances import capped_distance
    pares = capped_distance(agua.positions, alvo.positions, raio, box=box, return_distances=False)
    return set(int(i) for i in pares[:, 0]) if len(pares) else set()


def a_hidratacao(ctx):
    """Aguas na primeira camada (oxigenio a menos de 3,5 A de atomo pesado).
    Raio escolhido pelo projeto. Com duas ou mais cadeias, 'em ponte' = agua que
    toca a cadeia 1 e a cadeia 2 no mesmo quadro."""
    import numpy as np
    plt = estilo()
    u = ctx.universo()
    agua = u.select_atoms("resname SOL HOH WAT and name OW O")
    if len(agua) == 0:
        raise Pulada(ctx.t("No water in the trajectory.", "Sem água na trajetória."))
    prot = pesados_proteina(u)
    lig = u.select_atoms(f"resname {ctx.ligante} and not name H*") if ctx.ligante else None
    cadeias = [c.select_atoms("not name H*") for c in seg_proteicos(u)]
    idx = ctx.quadros(400)
    s_prot, s_lig, s_ponte = [], [], []
    for i in idx:
        u.trajectory[i]
        s_prot.append(len(_aguas_perto(agua, prot, u.dimensions)))
        if lig is not None and len(lig):
            s_lig.append(len(_aguas_perto(agua, lig, u.dimensions)))
        if len(cadeias) >= 2:
            s_ponte.append(len(_aguas_perto(agua, cadeias[0], u.dimensions) &
                               _aguas_perto(agua, cadeias[1], u.dimensions)))
    t = np.array(ctx.tempos_ns(idx))
    series = [(ctx.t("around the protein", "ao redor da proteína"), s_prot)]
    if s_lig:
        series.append((ctx.t("around the ligand", "ao redor do ligante"), s_lig))
    if s_ponte:
        series.append((ctx.t("bridging chains 1 and 2", "em ponte entre as cadeias 1 e 2"), s_ponte))
    fig, eixos = plt.subplots(len(series), 1, figsize=(7.2, 2.6 * len(series) + 0.6), sharex=True, squeeze=False)
    for ax, (rot, v) in zip(eixos[:, 0], series):
        ax.plot(t, v, color="#0d9488", linewidth=1.0)
        ax.set_title(ctx.t(f"Waters {rot}", f"Águas {rot}"), fontsize=9.5, loc="left")
        ax.set_ylabel(ctx.t("Waters", "Águas"))
    eixos[-1, 0].set_xlabel(ctx.t("Time (ns)", "Tempo (ns)"))
    ctx.figura("hidratacao", "hidratacao.png", ctx.t(f"Waters within {RAIO_HIDRATACAO_A:g} Å",
                                                     f"Águas a menos de {RAIO_HIDRATACAO_A:g} Å"))
    salvar(fig, ctx.caminho("hidratacao", "hidratacao.png"))
    cab = ["tempo_ns", "aguas_proteina"] + (["aguas_ligante"] if s_lig else []) + (["aguas_em_ponte"] if s_ponte else [])
    salvar_csv(ctx.registrar(ctx.caminho("hidratacao", "serie.csv")), cab,
               zip(t, s_prot, *([s_lig] if s_lig else []), *([s_ponte] if s_ponte else [])))
    for rot, v in series:
        ctx.linha(ctx.t(f"Waters {rot} (mean ± SD)", f"Águas {rot} (média ± DP)"), media_dp(v))


def a_rdf_agua(ctx):
    """g(r) e numero de coordenacao de oxigenios de agua ao redor do ligante
    (atomos pesados) ou, sem ligante, dos N/O da proteina. g(r) por
    InterRDF do MDAnalysis; n(r) = 4*pi*rho * integral de g(r) r^2 dr, com rho =
    numero de aguas / volume medio da caixa (Hansen & McDonald, Theory of Simple
    Liquids). n(r) e a media POR atomo do primeiro grupo."""
    import numpy as np
    from MDAnalysis.analysis.rdf import InterRDF
    plt = estilo()
    u = ctx.universo()
    agua = u.select_atoms("resname SOL HOH WAT and name OW O")
    if len(agua) == 0:
        raise Pulada(ctx.t("No water in the trajectory.", "Sem água na trajetória."))
    if ctx.ligante and len(u.select_atoms(f"resname {ctx.ligante} and not name H*")):
        alvo = u.select_atoms(f"resname {ctx.ligante} and not name H*")
        rotulo = ctx.t("ligand heavy atoms", "átomos pesados do ligante")
    else:
        alvo = u.select_atoms("protein and (name N* O*) and not name H*")
        rotulo = ctx.t("protein N and O atoms", "átomos N e O da proteína")
    idx = ctx.quadros(300)
    rdf = InterRDF(alvo, agua, nbins=100, range=(0.0, 10.0), verbose=False).run(frames=idx)
    r, g = np.asarray(rdf.results.bins), np.asarray(rdf.results.rdf)
    vol = np.mean([u.trajectory[i].volume for i in idx])
    rho = len(agua) / vol
    dr = r[1] - r[0]
    n_r = 4.0 * np.pi * rho * np.cumsum(g * r ** 2) * dr
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10.0, 3.9))
    a1.plot(r, g, color="#2563eb")
    a1.axhline(1, color="#888888", linewidth=0.8)
    a1.set_xlabel("r (Å)")
    a1.set_ylabel("g(r)")
    a2.plot(r, n_r, color="#ea580c")
    a2.set_xlabel("r (Å)")
    a2.set_ylabel(ctx.t("Coordination number n(r) per atom", "Número de coordenação n(r) por átomo"))
    ctx.figura("rdf_agua", "rdf.png", ctx.t(f"Water oxygens around {rotulo}", f"Oxigênios da água ao redor de {rotulo}"))
    salvar(fig, ctx.caminho("rdf_agua", "rdf.png"))
    salvar_csv(ctx.registrar(ctx.caminho("rdf_agua", "rdf.csv")), ["r_A", "g_r", "n_r"], zip(r, g, n_r))
    # Pico procurado so entre 2,0 e 4,5 A: o maximo global pode cair no fim da
    # faixa, onde g(r) ainda sobe rumo ao valor de volume.
    janela = np.where((r >= 2.0) & (r <= 4.5))[0]
    k = int(janela[np.argmax(g[janela])])
    ctx.linha(ctx.t("Group", "Grupo"), rotulo)
    ctx.linha(ctx.t("First peak of g(r) (2.0–4.5 Å)", "Primeiro pico de g(r) (2,0–4,5 Å)"), f"{g[k]:.2f} @ {r[k]:.2f} Å")
    for corte in (3.5, 5.0):
        ctx.linha(f"n({corte:g} Å)", f"{n_r[np.searchsorted(r, corte)]:.2f}")
    ctx.nota = ctx.t("g(r) is averaged over every atom of the group, buried ones included, and normalised by the whole box volume, "
                     "so it stays below bulk-water values near the protein; a short run also makes it noisy.",
                     "O g(r) é a média sobre todos os átomos do grupo, enterrados inclusive, e normalizado pelo volume total da caixa; "
                     "por isso fica abaixo dos valores da água livre perto da proteína, e uma corrida curta o deixa ruidoso.")


def _alinhar_ligante(ctx, idx):
    """Posicoes do ligante apos ajuste no esqueleto (C-alfa) da proteina."""
    import numpy as np
    from MDAnalysis.analysis import align
    u = ctx.universo()
    lig = sel_ligante(ctx)
    ca = u.select_atoms("protein and name CA")
    u.trajectory[idx[0]]
    ref = ca.positions.copy()
    ref_c = ref.mean(axis=0)
    saida = np.empty((len(idx), len(lig), 3), dtype=np.float32)
    for k, i in enumerate(idx):
        u.trajectory[i]
        c = ca.positions.mean(axis=0)
        R, _ = align.rotation_matrix(ca.positions - c, ref - ref_c)
        saida[k] = (lig.positions - c) @ R.T + ref_c
    return lig, saida


def a_ligante_dinamica(ctx):
    """Mobilidade do ligante: RMSF por atomo pesado, raio de giro e deslocamento
    do centro de massa, depois do ajuste no C-alfa da proteina (QCP, Theobald
    2005). O RMSF inclui o movimento do ligante DENTRO do bolso, nao so a
    flexibilidade interna."""
    import numpy as np
    plt = estilo()
    idx = ctx.quadros()
    lig, pos = _alinhar_ligante(ctx, idx)
    u = ctx.universo()
    media = pos.mean(axis=0)
    rmsf = np.sqrt(((pos - media) ** 2).sum(axis=2).mean(axis=0))
    massas = lig.masses / lig.masses.sum()
    com = (pos * massas[None, :, None]).sum(axis=1)
    desloc = np.linalg.norm(com - com[0], axis=1)
    rg = []
    for i in idx:
        u.trajectory[i]
        rg.append(lig.radius_of_gyration())
    t = np.array(ctx.tempos_ns(idx))
    fig = plt.figure(figsize=(10.4, 6.0))
    ax1 = fig.add_subplot(2, 1, 1)
    ax1.bar(range(len(rmsf)), rmsf, color="#ea580c")
    ax1.set_xticks(range(len(rmsf)))
    ax1.set_xticklabels(lig.names, rotation=90, fontsize=7)
    ax1.set_ylabel("RMSF (Å)")
    ax2 = fig.add_subplot(2, 2, 3)
    ax2.plot(t, rg, color="#7c3aed")
    ax2.set_xlabel(ctx.t("Time (ns)", "Tempo (ns)"))
    ax2.set_ylabel(ctx.t("Ligand Rg (Å)", "Rg do ligante (Å)"))
    ax3 = fig.add_subplot(2, 2, 4)
    ax3.plot(t, desloc, color="#2563eb")
    ax3.set_xlabel(ctx.t("Time (ns)", "Tempo (ns)"))
    ax3.set_ylabel(ctx.t("COM displacement (Å)", "Deslocamento do CM (Å)"))
    ctx.figura("ligante_dinamica", "ligante.png", ctx.t("Ligand mobility", "Mobilidade do ligante"))
    salvar(fig, ctx.caminho("ligante_dinamica", "ligante.png"))
    salvar_csv(ctx.registrar(ctx.caminho("ligante_dinamica", "rmsf_por_atomo.csv")),
               ["atomo", "rmsf_A"], zip(lig.names, [f"{x:.3f}" for x in rmsf]))
    salvar_csv(ctx.registrar(ctx.caminho("ligante_dinamica", "serie.csv")),
               ["tempo_ns", "rg_A", "deslocamento_cm_A"], zip(t, rg, desloc))
    ctx.linha(ctx.t("Heavy atoms", "Átomos pesados"), len(lig))
    ctx.linha(ctx.t("Mean RMSF", "RMSF médio"), f"{rmsf.mean():.2f} Å")
    ctx.linha(ctx.t("Most mobile atoms", "Átomos mais móveis"),
              ", ".join(f"{lig.names[k]} ({rmsf[k]:.2f} Å)" for k in np.argsort(rmsf)[::-1][:3]))
    ctx.linha(ctx.t("Maximum COM displacement", "Deslocamento máximo do CM"), f"{desloc.max():.2f} Å")
    ctx.linha(ctx.t("Ligand Rg (mean ± SD)", "Rg do ligante (média ± DP)"), media_dp(rg))


def a_ligante_bolso(ctx):
    """Ligante no bolso: o bolso e definido NO PRIMEIRO QUADRO da producao (nao
    na pose do docking) como os residuos com atomo pesado a menos de 4,0 A do
    ligante (corte do projeto). Medem-se a distancia entre o centro de massa do
    ligante e o dos C-alfa do bolso e o numero de atomos pesados da proteina a
    menos de 4,0 A do ligante."""
    import numpy as np
    from MDAnalysis.lib.distances import capped_distance
    plt = estilo()
    u = ctx.universo()
    lig = sel_ligante(ctx)
    prot = pesados_proteina(u)
    idx = ctx.quadros(400)
    u.trajectory[idx[0]]
    pares = capped_distance(lig.positions, prot.positions, 4.0, box=u.dimensions, return_distances=False)
    if len(pares) == 0:
        raise Pulada(ctx.t("The ligand has no protein atom within 4 Å at the first frame.",
                           "O ligante não tem átomo da proteína a menos de 4 Å no primeiro quadro."))
    pocket_res = sorted({int(prot.resindices[j]) for _, j in pares})
    ca_bolso = u.select_atoms("protein and name CA and resindex " + " ".join(map(str, pocket_res)))
    if len(ca_bolso) == 0:
        raise Pulada(ctx.t("Pocket without C-alpha.", "Bolso sem C-alfa."))
    dist, cont, res_cont = [], [], []
    for i in idx:
        u.trajectory[i]
        dist.append(float(np.linalg.norm(lig.center_of_mass() - ca_bolso.center_of_mass())))
        p = capped_distance(lig.positions, prot.positions, 4.0, box=u.dimensions, return_distances=False)
        cont.append(len({int(j) for _, j in p}))
        res_cont.append(len({int(prot.resindices[j]) for _, j in p}))
    t = np.array(ctx.tempos_ns(idx))
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(7.4, 6.0), sharex=True)
    a1.plot(t, dist, color="#ea580c")
    a1.set_ylabel(ctx.t("Ligand – pocket distance (Å)", "Distância ligante – bolso (Å)"))
    a2.plot(t, cont, color="#2563eb", label=ctx.t("protein atoms", "átomos da proteína"))
    a2.plot(t, res_cont, color="#16a34a", label=ctx.t("residues", "resíduos"))
    a2.set_ylabel(ctx.t("Within 4 Å of the ligand", "A menos de 4 Å do ligante"))
    a2.set_xlabel(ctx.t("Time (ns)", "Tempo (ns)"))
    a2.legend()
    ctx.figura("ligante_bolso", "bolso.png", ctx.t("Ligand in the pocket", "Ligante no bolso"))
    salvar(fig, ctx.caminho("ligante_bolso", "bolso.png"))
    salvar_csv(ctx.registrar(ctx.caminho("ligante_bolso", "serie.csv")),
               ["tempo_ns", "dist_ligante_bolso_A", "atomos_proteina_4A", "residuos_4A"], zip(t, dist, cont, res_cont))
    ctx.linha(ctx.t("Residues in the pocket (first frame)", "Resíduos do bolso (primeiro quadro)"), len(pocket_res))
    ctx.linha(ctx.t("Ligand–pocket distance (mean ± SD)", "Distância ligante–bolso (média ± DP)"), media_dp(dist) + " Å")
    ctx.linha(ctx.t("Maximum distance", "Distância máxima"), f"{max(dist):.2f} Å @ {t[int(np.argmax(dist))]:.3f} ns")
    ctx.linha(ctx.t("Protein atoms within 4 Å (mean ± SD)", "Átomos da proteína a menos de 4 Å (média ± DP)"), media_dp(cont))
    ctx.linha(ctx.t("Frames with at least one contact", "Quadros com pelo menos um contato"),
              f"{100.0 * sum(1 for c in cont if c > 0) / len(cont):.0f}%")
    ctx.nota = ctx.t("The pocket is defined on the first production frame, not on the docking pose.",
                     "O bolso é definido no primeiro quadro da produção, não na pose do docking.")


# ---------------------------------------------------------------------------
# Energia de ligacao (gmx_MMPBSA, nao MDAnalysis): complementam o MM-GBSA
# automatico. Usam os grupos gravados pelo run_md.sh em mmpbsa/grupos.json.
# gmx_MMPBSA: Valdes-Tresanco et al., J Chem Theory Comput 17:6281, 2021.
# ---------------------------------------------------------------------------
def _grupos_mmpbsa(ctx):
    caminho = os.path.join(ctx.raiz, "mmpbsa", "grupos.json")
    if not os.path.isfile(caminho):
        raise Pulada(ctx.t("This run has no MM-GBSA groups (no ligand and no two-chain complex, or it ran before 3.79).",
                           "Esta corrida não tem grupos de MM-GBSA (sem ligante e sem complexo de duas cadeias, ou rodou antes da 3.79)."))
    with open(caminho, encoding="utf-8") as f:
        return json.load(f)


def _rodar_gmx_mmpbsa(ctx, pasta, entrada, extras_cli):
    import subprocess
    g = _grupos_mmpbsa(ctx)
    os.makedirs(pasta, exist_ok=True)
    with open(os.path.join(pasta, "entrada.in"), "w", encoding="utf-8") as f:
        f.write(entrada)
    cmd = ["gmx_MMPBSA", "-O", "-i", "entrada.in", "-cs", os.path.join(ctx.raiz, "md.tpr"),
           "-ci", g["ndx"], "-cg", str(g["g1"]), str(g["g2"]),
           "-ct", ctx.xtc, "-cp", os.path.join(ctx.raiz, "topol.top"), "-nogui"] + extras_cli
    env = dict(os.environ, PATH="/opt/conda/bin:" + os.environ.get("PATH", ""))
    np_mpi = nucleos_disponiveis()
    if np_mpi > 1 and os.path.isfile("/opt/conda/bin/mpirun"):
        # AmberTools nao tem GPU para MM-PBSA/GBSA; usa todos os nucleos via MPI (3.83.0).
        env.update(OMPI_ALLOW_RUN_AS_ROOT="1", OMPI_ALLOW_RUN_AS_ROOT_CONFIRM="1")
        cmd = ["/opt/conda/bin/mpirun", "--oversubscribe", "-np", str(np_mpi)] + cmd
    with open(os.path.join(pasta, "gmx_MMPBSA.log"), "w", encoding="utf-8") as log:
        rc = subprocess.run(cmd, cwd=pasta, env=env, stdout=log, stderr=subprocess.STDOUT).returncode
    if rc != 0:
        with open(os.path.join(pasta, "gmx_MMPBSA.log"), encoding="utf-8", errors="replace") as f:
            cauda = f.read()[-600:]
        ultima = cauda.strip().splitlines()[-1] if cauda.strip() else f"rc={rc}"
        raise RuntimeError(ctx.t("gmx_MMPBSA failed: ", "gmx_MMPBSA falhou: ") + ultima)
    return g


def a_mmpbsa_pb(ctx):
    """MM-PBSA (Poisson-Boltzmann) junto com o GB, nos MESMOS quadros, para
    comparar. Intervalo escolhido para no maximo ~100 quadros (PB leva segundos
    por quadro); minimo 5, como no GB automatico."""
    am = importar_analise_md(ctx)
    am.aplicar_tema()
    p = am.ler_parametros(ctx.raiz)
    salt = p.get("SALT_CONC_M", "0.15")
    temp = p.get("TEMP_K", "300")
    n = ctx.universo().trajectory.n_frames
    intervalo = max(5, -(-n // 100))
    pasta = os.path.join(ctx.saida, "mmpbsa_pb")
    entrada = (f"Entrada gmx_MMPBSA (GB e PB) gerada pelas analises extras\n&general\nsys_name=\"Complexo\",\n"
               f"startframe=1,\nendframe=9999999,\ninterval={intervalo},\ntemperature={temp},\n/\n"
               f"&gb\nigb=5,\nsaltcon={salt},\n/\n&pb\nistrng={salt},\n/\n")
    _rodar_gmx_mmpbsa(ctx, pasta, entrada, ["-o", "FINAL_RESULTS_MMPBSA.dat", "-eo", "FINAL_RESULTS_MMPBSA.csv"])
    png = ctx.figura("mmpbsa_pb", "mmpbsa_gb_pb.png", ctx.t("MM-GBSA and MM-PBSA on the same frames",
                                                           "MM-GBSA e MM-PBSA nos mesmos quadros"))
    res = am.grafico_mmpbsa(pasta, png)
    for nome in ("FINAL_RESULTS_MMPBSA.dat", "FINAL_RESULTS_MMPBSA.csv"):
        ctx.registrar(os.path.join(pasta, nome))
    if not res:
        raise RuntimeError(ctx.t("gmx_MMPBSA finished but the result file could not be read.",
                                 "O gmx_MMPBSA terminou mas o arquivo de resultado não pôde ser lido."))
    for m, rot in (("GB", "MM-GBSA"), ("PB", "MM-PBSA")):
        if m in res:
            ctx.linha(rot + " ΔG (kcal/mol)", f"{res[m]['media']:.2f} ± {res[m]['sem_bloco']:.2f} (SEM)")
    ctx.linha(ctx.t("Frame interval", "Intervalo de quadros"), intervalo)
    ctx.nota = ctx.t("End-state estimates with their own approximations; compare between related ligands, do not read as experimental affinity.",
                     "Estimativas de estado final, com aproximações próprias; compare entre ligantes parecidos, não leia como afinidade experimental.")


def a_mmgbsa_decomp(ctx):
    """Decomposicao por residuo (gmx_MMPBSA, idecomp=2, so o total). NAO VALIDADA
    aqui: o formato do arquivo de saida varia entre versoes. O arquivo bruto e
    sempre guardado; a tabela e o grafico so saem se o arquivo tiver o formato
    esperado (18 numeros por residuo: 6 termos com media, DP e erro)."""
    import re
    import numpy as np
    am = importar_analise_md(ctx)
    am.aplicar_tema()
    plt = estilo()
    p = am.ler_parametros(ctx.raiz)
    salt = p.get("SALT_CONC_M", "0.15")
    temp = p.get("TEMP_K", "300")
    n = ctx.universo().trajectory.n_frames
    intervalo = max(5, -(-n // 100))
    pasta = os.path.join(ctx.saida, "mmgbsa_decomp")
    entrada = (f"Entrada gmx_MMPBSA (decomposicao) gerada pelas analises extras\n&general\nsys_name=\"Complexo\",\n"
               f"startframe=1,\nendframe=9999999,\ninterval={intervalo},\ntemperature={temp},\n/\n"
               f"&gb\nigb=5,\nsaltcon={salt},\n/\n&decomp\nidecomp=2,\ndec_verbose=0,\n/\n")
    _rodar_gmx_mmpbsa(ctx, pasta, entrada, ["-o", "FINAL_RESULTS_MMPBSA.dat", "-do", "FINAL_DECOMP_MMPBSA.dat",
                                            "-eo", "FINAL_RESULTS_MMPBSA.csv", "-deo", "FINAL_DECOMP_MMPBSA.csv"])
    for nome in ("FINAL_DECOMP_MMPBSA.dat", "FINAL_DECOMP_MMPBSA.csv"):
        if os.path.isfile(os.path.join(pasta, nome)):
            ctx.registrar(os.path.join(pasta, nome))
    bruto = os.path.join(pasta, "FINAL_DECOMP_MMPBSA.csv")
    linhas = []
    if os.path.isfile(bruto):
        dentro = False
        with open(bruto, encoding="utf-8", errors="replace") as f:
            for linha in f:
                s = linha.strip()
                if s.upper().startswith("DELTAS"):
                    dentro = True
                    continue
                if dentro and re.match(r"^[A-Z]:[A-Za-z0-9]:[A-Za-z0-9]{3}:\d+", s):
                    campos = s.split(",")
                    nums = []
                    for c in campos[1:]:
                        try:
                            nums.append(float(c))
                        except ValueError:
                            pass
                    if len(nums) == 18:
                        linhas.append((campos[0], nums[15]))
    if not linhas:
        ctx.nota = ctx.t("The raw decomposition files were kept, but their format was not the expected one, so no table or plot was made.",
                         "Os arquivos brutos da decomposição foram mantidos, mas o formato não era o esperado; não se fez tabela nem gráfico.")
        ctx.linha(ctx.t("Raw files", "Arquivos brutos"), "FINAL_DECOMP_MMPBSA.dat / .csv")
        return
    linhas.sort(key=lambda x: x[1])
    salvar_csv(ctx.registrar(ctx.caminho("mmgbsa_decomp", "por_residuo.csv")),
               ["residuo", "delta_total_kcal_mol"], [(a, f"{b:.2f}") for a, b in linhas])
    mais = linhas[:10] + linhas[-5:]
    fig, ax = plt.subplots(figsize=(7.6, 5.4))
    ax.barh([a for a, _ in mais][::-1], [b for _, b in mais][::-1],
            color=["#16a34a" if b < 0 else "#ea580c" for _, b in mais][::-1])
    ax.set_xlabel("ΔG (kcal/mol)")
    ctx.figura("mmgbsa_decomp", "decomposicao.png", ctx.t("Residues that contribute most (and least)",
                                                          "Resíduos que mais (e menos) contribuem"))
    salvar(fig, ctx.caminho("mmgbsa_decomp", "decomposicao.png"))
    for a, b in linhas[:5]:
        ctx.linha(a, f"{b:.2f} kcal/mol")
    ctx.nota = ctx.t("Experimental: parsing not validated against reference output.",
                     "Experimental: a leitura não foi validada contra uma saída de referência.")


FUNCOES = {
    "convergencia": a_convergencia, "ss_dssp": a_ss_dssp, "ramachandran": a_ramachandran, "forma": a_forma,
    "contatos_nativos": a_contatos_nativos, "rmsf_bfator": a_rmsf_bfator, "rmsd_matriz": a_rmsd_matriz,
    "agrupamento": a_agrupamento, "pca_fel": a_pca_fel, "dccm": a_dccm, "rmsd_cadeias": a_rmsd_cadeias,
    "hbonds_ocupacao": a_hbonds_ocupacao, "ponte_salina": a_ponte_salina, "interface_cadeias": a_interface_cadeias,
    "hidratacao": a_hidratacao, "rdf_agua": a_rdf_agua, "ligante_dinamica": a_ligante_dinamica,
    "ligante_bolso": a_ligante_bolso, "mmpbsa_pb": a_mmpbsa_pb, "mmgbsa_decomp": a_mmgbsa_decomp,
}
assert set(FUNCOES) == set(IDS), "catalogo e funcoes divergem"
ORDEM_CUSTO = {"rapida": 0, "media": 1, "lenta": 2}


# ---------------------------------------------------------------------------
# Execucao, relatorio e linha de comando
# ---------------------------------------------------------------------------
def aplicavel(ctx, requer):
    """Levanta Pulada quando o sistema nao tem o que a analise exige."""
    if requer == "ligante":
        sel_ligante(ctx)
    elif requer == "cadeias":
        if len(seg_proteicos(ctx.universo())) < 2:
            raise Pulada(ctx.t("Needs two or more protein chains.", "Precisa de duas ou mais cadeias proteicas."))
    elif requer == "energia":
        _grupos_mmpbsa(ctx)


def montar_relatorio(ctx, analises):
    """Relatorio (Markdown e PDF) das analises extras, reaproveitando o modelo de
    blocos do relatorio automatico para os dois nunca divergirem."""
    am = importar_analise_md(ctx)
    am.RAIZ_GLOBAL = ctx.raiz
    am.aplicar_tema()
    R = am.Relatorio()
    R.h1(ctx.t("Additional molecular dynamics analyses", "Análises adicionais de dinâmica molecular"))
    R.nota(ctx.t("Generated on demand from the finished trajectory (MDAnalysis).",
                 "Geradas sob demanda a partir da trajetória pronta (MDAnalysis)."))
    for a in CATALOGO:                       # ordem do catalogo, so as que ja deram certo
        r = analises.get(a["id"])
        if not r or r["estado"] != "ok":
            continue
        R.h2(a["titulo"][ctx.idioma])
        R.p(a["descricao"][ctx.idioma])
        if r["resumo"]:
            R.tabela([ctx.t("Quantity", "Grandeza"), ctx.t("Value", "Valor")], r["resumo"])
        for nome_png, legenda in r["figuras"]:
            R.imagem(os.path.join(ctx.saida, nome_png), legenda, None)
        if r["nota"]:
            R.p(ctx.t("Limitation: ", "Limitação: ") + r["nota"])
    R.h2(ctx.t("Notes", "Notas"))
    R.p(ctx.t("All analyses use a single trajectory, without replicates; thresholds not tied to a reference are project choices "
              "stated beside each result. Frames are sampled uniformly to limit time and memory.",
              "Todas as análises usam uma única trajetória, sem réplicas; limiares sem referência são escolhas do projeto, "
              "ditas junto de cada resultado. Os quadros são amostrados de modo uniforme para limitar tempo e memória."))
    with open(os.path.join(ctx.raiz, "relatorio_extras.md"), "w", encoding="utf-8") as f:
        f.write(R.markdown())
    try:
        am.paginar_pdf(R, os.path.join(ctx.raiz, "relatorio_extras.pdf"))
    except Exception as exc:                                  # PDF e conveniencia; o .md e as figuras ja existem
        print(f"AVISO: falha ao gerar o PDF das analises extras: {exc}", file=sys.stderr)


def nucleos_disponiveis():
    """Nucleos que as analises podem usar: todos, ou ANALISE_NP se definido."""
    try:
        n = int(os.environ.get("ANALISE_NP", "0"))
    except ValueError:
        n = 0
    if n <= 0:
        try:
            n = len(os.sched_getaffinity(0))      # respeita o limite do container
        except (AttributeError, OSError):
            n = os.cpu_count() or 1
    return max(1, n)


GB_POR_PROCESSO = 2.0       # estimativa de memoria por processo de analise (nao medida)
EXCLUSIVAS = frozenset({"mmpbsa_pb", "mmgbsa_decomp"})   # usam os nucleos todos via MPI: rodam sozinhas


def processos_de_analise(n_tarefas):
    """Quantas analises leves rodam ao mesmo tempo: um processo por nucleo, limitado pela
    memoria livre (cada processo abre a trajetoria por conta propria)."""
    n = min(nucleos_disponiveis(), n_tarefas)
    try:
        with open("/proc/meminfo", encoding="utf-8") as f:
            kb = next(int(l.split()[1]) for l in f if l.startswith("MemAvailable:"))
        n = min(n, max(1, int(kb / 1024 / 1024 / GB_POR_PROCESSO)))
    except (OSError, StopIteration, ValueError):
        pass
    return max(1, n)


def _rodar_uma(ctx, ident, por_id):
    """Roda uma analise no contexto dado e devolve o dicionario de resultado."""
    raiz = ctx.raiz
    ctx.arquivos, ctx.resumo, ctx.figuras, ctx.nota = [], [], [], ""
    t0 = time.time()
    try:
        aplicavel(ctx, por_id[ident]["requer"])
        ctx.usar(completa=ident in ANALISES_COMPLETAS)
        FUNCOES[ident](ctx)
        fim = "ok"
        msg = ctx.nota
        if ctx.completa and len(set(pares_trajetoria(raiz)[0] + pares_trajetoria(raiz)[1])) > 2:
            aviso = ctx.t("Water and energy use one frame every 100 ps (economy storage).",
                          "Água e energia usam 1 quadro a cada 100 ps (armazenamento enxuto).")
            msg = f"{msg} {aviso}".strip()
    except Pulada as exc:
        fim, msg = "pulada", str(exc)
    except Exception as exc:     # amplo de proposito: qualquer falha de uma analise vira "erro" so dela
        traceback.print_exc()
        fim, msg = "erro", f"{type(exc).__name__}: {exc}"
    return {"estado": fim, "mensagem": msg, "arquivos": list(ctx.arquivos), "resumo": [list(x) for x in ctx.resumo],
            "figuras": [[os.path.basename(p), leg] for p, leg in ctx.figuras], "nota": ctx.nota,
            "segundos": round(time.time() - t0, 1)}


def _trabalhador(args):
    """Processo filho: contexto proprio (abre a sua trajetoria) e um nucleo por biblioteca numerica."""
    raiz, ligante, idioma, max_quadros, ident = args
    os.environ["OMP_NUM_THREADS"] = os.environ["OPENBLAS_NUM_THREADS"] = os.environ["MKL_NUM_THREADS"] = "1"
    por_id = {a["id"]: a for a in CATALOGO}
    return ident, _rodar_uma(Contexto(raiz, ligante, idioma, max_quadros), ident, por_id)


def executar(raiz, ids, ligante="", idioma="en", max_quadros=400):
    """Roda as analises pedidas atualizando estado.json. As leves rodam em paralelo, um processo por
    nucleo (3.83.0); as de energia (MM-PBSA/GBSA) rodam depois, uma de cada vez, com MPI em todos os
    nucleos. Uma que falha NAO derruba as outras (AGENTS.md 3.4)."""
    desconhecidas = [i for i in ids if i not in FUNCOES]
    if desconhecidas:
        raise ValueError("analises desconhecidas: " + ", ".join(desconhecidas))
    por_id = {a["id"]: a for a in CATALOGO}
    ids = sorted(dict.fromkeys(ids), key=lambda i: (ORDEM_CUSTO[por_id[i]["custo"]], IDS.index(i)))
    ctx = Contexto(raiz, ligante, idioma, max_quadros)
    estado = Estado(ctx.saida, ids)
    resultados = []

    def concluir(ident, r):
        estado.marcar(ident, **r)
        resultados.append((ident, r))

    leves = [i for i in ids if i not in EXCLUSIVAS]
    pesadas = [i for i in ids if i in EXCLUSIVAS]
    n_proc = processos_de_analise(len(leves)) if leves else 1
    if n_proc > 1 and len(leves) > 1:
        import multiprocessing as mp
        from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED
        print(f"Analises em paralelo: {n_proc} processos para {len(leves)} analises.", flush=True)
        fila = list(leves)
        with ProcessPoolExecutor(max_workers=n_proc, mp_context=mp.get_context("fork")) as pool:
            ativos = {}
            while fila or ativos:
                while fila and len(ativos) < n_proc:
                    ident = fila.pop(0)
                    estado.marcar(ident, estado="executando")
                    ativos[pool.submit(_trabalhador, (raiz, ligante, idioma, max_quadros, ident))] = ident
                prontos, _ = wait(list(ativos), return_when=FIRST_COMPLETED)
                for fut in prontos:
                    ident = ativos.pop(fut)
                    try:
                        _, r = fut.result()
                    except Exception as exc:            # o processo filho morreu (ex.: memoria)
                        r = {"estado": "erro", "mensagem": f"{type(exc).__name__}: {exc}", "arquivos": [],
                             "resumo": [], "figuras": [], "nota": "", "segundos": None}
                    concluir(ident, r)
    else:
        for ident in leves:
            estado.marcar(ident, estado="executando")
            concluir(ident, _rodar_uma(ctx, ident, por_id))
    for ident in pesadas:
        estado.marcar(ident, estado="executando")
        concluir(ident, _rodar_uma(ctx, ident, por_id))
    if any(r["estado"] == "ok" for _, r in resultados):
        try:
            montar_relatorio(ctx, estado.dados["analises"])
        except Exception as exc:
            traceback.print_exc()
            print(f"AVISO: relatorio das analises extras nao gerado: {exc}", file=sys.stderr)
    estado.fim()
    return estado.dados


def main(argv=None):
    ap = argparse.ArgumentParser(description="Analises adicionais de dinamica molecular (MDAnalysis)")
    ap.add_argument("--catalogo", action="store_true", help="imprime o catalogo em JSON")
    ap.add_argument("--raiz", help="pasta da execucao (com md.tpr e a trajetoria)")
    ap.add_argument("--analises", default="", help="ids separados por virgula")
    ap.add_argument("--ligante", default="")
    ap.add_argument("--idioma", default="en")
    ap.add_argument("--max-quadros", type=int, default=400)
    a = ap.parse_args(argv)
    if a.catalogo:
        print(json.dumps(catalogo_json(), ensure_ascii=False))
        return 0
    if not a.raiz or not a.analises:
        ap.error("informe --raiz e --analises (ou --catalogo)")
    if not os.path.isfile(os.path.join(a.raiz, "md.tpr")):
        print(f"ERRO: md.tpr nao encontrado em {a.raiz}: a simulacao ainda nao terminou?", file=sys.stderr)
        return 2
    padrao, completo = pares_trajetoria(a.raiz)
    if not all(os.path.isfile(x) for x in (*padrao, completo[1])):
        print(f"ERRO: nenhuma trajetoria encontrada em {a.raiz} (md_centralizada.xtc ou md_proteina.xtc).", file=sys.stderr)
        return 2
    executar(a.raiz, [i for i in a.analises.split(",") if i.strip()], a.ligante, a.idioma, a.max_quadros)
    return 0


if __name__ == "__main__":
    sys.exit(main())
