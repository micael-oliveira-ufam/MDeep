"""Estrutura quimica 2D do ligante, para conferir se e a molecula certa.

A partir dos atomos do ligante no PDB (o mesmo que vai para a simulacao),
infere as ordens de ligacao com a carga informada e gera o desenho 2D (SVG e
PNG), o SMILES e a formula. Usa RDKit, importado so quando precisa: se ele nao
estiver instalado, a funcao levanta ErroQuimica e o restante do painel segue.
"""
from __future__ import annotations

import io

LARGURA, ALTURA = 480, 360


class ErroQuimica(ValueError):
    """Nao foi possivel desenhar o ligante (RDKit ausente ou estrutura ilegivel)."""


def bloco_do_ligante(texto_pdb: str, codigo: str) -> str:
    """Bloco PDB so com os atomos do residuo `codigo` (primeiro modelo)."""
    cod = (codigo or "").strip().upper()
    if not cod:
        raise ErroQuimica("informe o código do ligante")
    linhas = []
    for linha in texto_pdb.splitlines():
        if linha.startswith("ENDMDL") and linhas:
            break
        if linha.startswith(("HETATM", "ATOM")) and linha[17:20].strip().upper() == cod:
            linhas.append(linha[:80])
    if not linhas:
        raise ErroQuimica(f"nenhum átomo com o código '{cod}' no PDB")
    return "\n".join(linhas) + "\nEND\n"


def _rdkit():
    try:
        from rdkit import Chem
        from rdkit.Chem import Draw, rdDepictor, rdMolDescriptors
        from rdkit.Chem import rdDetermineBonds
        from rdkit.Chem.Draw import rdMolDraw2D
    except ImportError as e:  # pragma: no cover - depende do ambiente
        raise ErroQuimica("RDKit não está instalado neste ambiente") from e
    return Chem, Draw, rdDepictor, rdMolDescriptors, rdDetermineBonds, rdMolDraw2D


def desenhar(texto_pdb: str, codigo: str, carga: int = 0) -> dict:
    """Devolve {svg, png, smiles, formula, atomos, carga, aviso}."""
    bloco = bloco_do_ligante(texto_pdb, codigo)
    Chem, Draw, rdDepictor, rdMD, rdDB, rdMolDraw2D = _rdkit()
    aviso = ""
    mol = Chem.MolFromPDBBlock(bloco, removeHs=False, sanitize=False, proximityBonding=False)
    if mol is None:
        raise ErroQuimica("o RDKit não conseguiu ler os átomos do ligante")
    try:
        rdDB.DetermineBonds(mol, charge=int(carga))
    except Exception as e:  # geometria ambigua ou carga incompativel
        # Sem ordens de ligacao: desenha so as ligacoes simples por distancia.
        mol = Chem.MolFromPDBBlock(bloco, removeHs=False, sanitize=True, proximityBonding=True)
        if mol is None:
            raise ErroQuimica("o RDKit não conseguiu montar a estrutura do ligante")
        aviso = (f"Não foi possível inferir as ordens de ligação com a carga {carga} ({e}). "
                 "O desenho mostra só ligações simples: confira a carga.")
    try:
        mol = Chem.RemoveHs(mol)
    except Exception:
        pass
    Chem.SanitizeMol(mol)
    rdDepictor.Compute2DCoords(mol)
    d = rdMolDraw2D.MolDraw2DSVG(LARGURA, ALTURA)
    d.DrawMolecule(mol)
    d.FinishDrawing()
    svg = d.GetDrawingText()
    buf = io.BytesIO()
    Draw.MolToImage(mol, size=(LARGURA, ALTURA)).save(buf, format="PNG")
    return {
        "svg": svg,
        "png": buf.getvalue(),
        "smiles": Chem.MolToSmiles(mol),
        "formula": rdMD.CalcMolFormula(mol),
        "atomos": mol.GetNumHeavyAtoms(),
        "carga": int(carga),
        "aviso": aviso,
    }
