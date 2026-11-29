#!/usr/bin/env python3
"""Reparo do PDB e protonacao por pH, antes do pdb2gmx.

Uso: reparar_pdb.py entrada.pdb saida.pdb [--ph 7.0] [--sidechains 1] [--loops 0]

* --sidechains 1: completa atomos PESADOS faltantes dentro de residuos ja
  existentes (cadeias laterais parcialmente resolvidas no cristal). O
  pdb2gmx so completa hidrogenios e falha com "atom X not found" sem isso.
  Referencia do PDBFixer: Eastman et al., PLoS Comput Biol 13(7):e1005659, 2017.
* --loops 1: tenta modelar residuos inteiros ausentes (loops nao resolvidos).
  EXPERIMENTAL: altera a sequencia simulada em relacao ao depositado.
* --ph: estado de protonacao de cada residuo titulavel (Asp, Glu, His, Cys,
  Lys, Arg) a partir do pKa PREVISTO pelo PROPKA 3 (Olsson et al.,
  J Chem Theory Comput 7:525-537, 2011; Søndergaard et al., J Chem Theory
  Comput 7:2284-2295, 2011), a ferramenta usada pelo PDB2PQR. Um residuo e
  protonado quando pH < pKa para acidos e bases, e neutro quando pH > pKa
  para bases e tiois. Variantes de nome do pdb2gmx: ASH, GLH, HIP, CYM, LYN.
  A arginina NAO entra aqui: o pKa dela e ~12, entao nao muda de estado em pH
  fisiologico. Renomear para ARN (AMBER) ou ARGN (CHARMM) abortava ou neutralizava
  a arginina sem motivo; o AMBER99SB-ILDN nao tem arginina neutra (so ARG).
  Se o PROPKA falhar, o reparo falha: nao ha fallback para valores tabelados.

Hidrogenios sao adicionados (OpenMM) so para o PROPKA, que os usa; os
hidrogenios nao sao gravados: o pdb2gmx (-ignh) os recria a partir das
variantes de nome escolhidas. A minimizacao local a vacuo (AMBER14) so roda
se atomos pesados foram adicionados, para relaxar a geometria nova.
"""
import argparse
import os
import re
import shutil
import subprocess
import sys
import tempfile

# Residuo -> (variante usada quando PROTONADO/neutro conforme o caso,
#             lado: "abaixo" = forma protonada quando pH < pKa;
#                   "acima"   = forma neutra/desprotonada quando pH > pKa)
REGRAS_AMBER = {
    "ASP": ("ASH", "abaixo"),
    "GLU": ("GLH", "abaixo"),
    "HIS": ("HIP", "abaixo"),
    "CYS": ("CYM", "acima"),
    "LYS": ("LYN", "acima"),
}
# CHARMM36: nomes das variantes no aminoacids.rtp do campo de forca (verificados
# no arquivo charmm36-jul2022.ff). HIS neutra fica como HIS: o pdb2gmx escolhe
# HSD/HSE pelas ligacoes de hidrogenio.
REGRAS_CHARMM = {
    "ASP": ("ASPP", "abaixo"),
    "GLU": ("GLUP", "abaixo"),
    "HIS": ("HSP", "abaixo"),
    "CYS": ("CYM", "acima"),
    "LYS": ("LSN", "acima"),
}


def regras_do_campo(ff: str) -> dict:
    return REGRAS_CHARMM if ff.startswith("charmm36") else REGRAS_AMBER
LINHA_PKA = re.compile(r"^\s*(ASP|GLU|HIS|CYS|TYR|LYS|ARG)\s+(-?\d+)\s+(\S)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)")


def pka_propka(topologia, posicoes):
    """pKa previstos pelo PROPKA para cada residuo titulavel: {(cadeia, resid): (resname, pka)}."""
    from openmm.app import PDBFile
    with tempfile.TemporaryDirectory(prefix="propka_") as tmp:
        entrada = os.path.join(tmp, "entrada.pdb")
        with open(entrada, "w", encoding="utf-8") as f:
            PDBFile.writeFile(topologia, posicoes, f)
        propka = shutil.which("propka3") or os.path.join(os.path.dirname(sys.executable), "propka3")
        resultado = subprocess.run([propka, "-q", "entrada.pdb"], cwd=tmp,
                                   capture_output=True, text=True)
        arquivo_pka = os.path.join(tmp, "entrada.pka")
        if resultado.returncode != 0 or not os.path.isfile(arquivo_pka):
            raise RuntimeError("PROPKA falhou ao prever os pKa: "
                               + (resultado.stderr or resultado.stdout)[-400:])
        pkas = {}
        dentro_resumo = False
        with open(arquivo_pka, encoding="utf-8", errors="replace") as f:
            for linha in f:
                if "SUMMARY OF THIS PREDICTION" in linha:
                    dentro_resumo = True
                    continue
                if not dentro_resumo:
                    continue
                m = LINHA_PKA.match(linha)
                if not m:
                    continue
                # colunas do PROPKA: grupo, pKa, pKa do modelo; o pKa e o 1o numero
                pkas[(m.group(3), m.group(2))] = (m.group(1), float(m.group(4)))
    return pkas


def aplicar_protonacao(topologia, pkas, ph: float, regras: dict):
    """Renomeia os residuos conforme o pH. Devolve (contagem por tipo, linhas da tabela)."""
    contagem = {}
    linhas = []
    for residuo in topologia.residues():
        if residuo.name not in regras:
            continue
        chave = (residuo.chain.id, residuo.id)
        if chave not in pkas:
            continue
        original = residuo.name
        pka = pkas[chave][1]
        variante, lado = regras[original]
        mudar = (ph < pka) if lado == "abaixo" else (ph > pka)
        if mudar:
            contagem[original] = contagem.get(original, 0) + 1
            residuo.name = variante
        linhas.append((chave[0], chave[1], original, pka, residuo.name))
    return contagem, linhas


def main() -> None:
    from pdbfixer import PDBFixer
    from openmm.app import PDBFile, ForceField, Modeller, Simulation, NoCutoff, HBonds
    from openmm import LangevinMiddleIntegrator
    from openmm.unit import kelvin, picosecond, picoseconds

    ap = argparse.ArgumentParser()
    ap.add_argument("entrada")
    ap.add_argument("saida")
    ap.add_argument("--ph", type=float, default=7.0)
    ap.add_argument("--sidechains", type=int, default=1)
    ap.add_argument("--loops", type=int, default=0)
    ap.add_argument("--ff", default="amber99sb-ildn")
    args = ap.parse_args()

    fixer = PDBFixer(filename=args.entrada)
    fixer.findMissingResidues()
    if not args.loops:
        fixer.missingResidues = {}
    fixer.findNonstandardResidues()

    n_atomos = 0
    if args.sidechains or args.loops:
        fixer.findMissingAtoms()
        n_atomos = sum(len(v) for v in fixer.missingAtoms.values())
        n_terminais = sum(len(v) for v in fixer.missingTerminals.values())
        if n_atomos or n_terminais or (args.loops and fixer.missingResidues):
            fixer.addMissingAtoms()
        n_atomos += n_terminais

    forcefield = ForceField("amber14-all.xml")
    modeller = Modeller(fixer.topology, fixer.positions)
    modeller.addHydrogens(forcefield)

    if n_atomos:
        sistema = forcefield.createSystem(modeller.topology, nonbondedMethod=NoCutoff,
                                           constraints=HBonds)
        integrador = LangevinMiddleIntegrator(300 * kelvin, 1 / picosecond, 0.002 * picoseconds)
        simulacao = Simulation(modeller.topology, sistema, integrador)
        simulacao.context.setPositions(modeller.positions)
        simulacao.minimizeEnergy(maxIterations=500)
        modeller.positions = simulacao.context.getState(getPositions=True).getPositions()

    pkas = pka_propka(modeller.topology, modeller.positions)

    hidrogenios = [a for a in modeller.topology.atoms() if a.element is not None
                   and a.element.symbol == "H"]
    modeller.delete(hidrogenios)
    contagem, linhas = aplicar_protonacao(modeller.topology, pkas, args.ph, regras_do_campo(args.ff))

    with open(args.saida, "w", encoding="utf-8") as f:
        PDBFile.writeFile(modeller.topology, modeller.positions, f)
    tabela = os.path.join(os.path.dirname(os.path.abspath(args.saida)), "protonacao_propka.tsv")
    with open(tabela, "w", encoding="utf-8") as f:
        f.write(f"# pH {args.ph:g}; pKa previstos pelo PROPKA 3; estado escolhido pela regra pH < pKa (acidos) / pH > pKa (bases, tiois)\n")
        f.write("cadeia\tresiduo\tnome_original\tpKa_PROPKA\tnome_no_pH\n")
        for c, r, nome, pka, final in linhas:
            f.write(f"{c}\t{r}\t{nome}\t{pka:.2f}\t{final}\n")
    resumo_pH = ", ".join(f"{k}->{v}" for k, v in sorted(contagem.items())) or "nenhum"
    print(f"reparo: {n_atomos} atomo(s) pesado(s) completado(s); pH {args.ph:g}; "
          f"pKa por PROPKA 3 para {len(pkas)} residuo(s) titulavel(eis); "
          f"variantes de protonacao aplicadas: {resumo_pH}; "
          f"{'minimizacao local' if n_atomos else 'sem minimizacao (nada pesado foi adicionado)'}.")


if __name__ == "__main__":
    main()
