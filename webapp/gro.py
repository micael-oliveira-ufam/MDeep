"""
gro.py - converte o ``solv_ions.gro`` do GROMACS em PDB com a caixa (CRYST1).

Para que serve: a segunda janela 3D do resultado mostra o SISTEMA PREPARADO, já
com a caixa, a água e os íons (o ``solv_ions.gro``, gerado depois do ``genion``
e antes da minimização). O visualizador NGL lê GRO, mas desenha a caixa só como
paralelepípedo reto: lê os três primeiros números da linha da caixa e descarta os
seis seguintes, que são os vetores fora da diagonal. A caixa padrão do MDeep é o
dodecaedro rômbico, triclínico, então desenhada assim ela sairia errada. No PDB
a caixa vai como ``CRYST1`` (comprimentos e ângulos), que o NGL desenha certo.

O GRO guarda a caixa como ``v1(x) v2(y) v3(z) [v1(y) v1(z) v2(x) v2(z) v3(x)
v3(y)]``, em nm (Manual do GROMACS, "File formats: gro"). Posições também em nm;
o PDB usa angstrom.

Só biblioteca padrão: roda no painel do MDeep, sem dependências externas.
"""
from __future__ import annotations

import math
from typing import List, Tuple

AGUA = {"SOL", "WAT", "HOH", "TIP3", "TIP4"}
# Íons que o GROMACS grava com o nome do resíduo igual ao do elemento (AMBER)
# ou com carga no nome (CHARMM).
IONS = {"NA": "Na", "NA+": "Na", "CL": "Cl", "CL-": "Cl", "K": "K", "K+": "K",
        "MG": "Mg", "ZN": "Zn", "CA": "Ca"}


def _caixa_para_cryst1(valores: List[float]) -> str:
    """Linha CRYST1 a partir dos 3 ou 9 números da última linha do GRO (nm)."""
    if len(valores) >= 9:
        v1x, v2y, v3z, v1y, v1z, v2x, v2z, v3x, v3y = valores[:9]
    elif len(valores) >= 3:
        v1x, v2y, v3z = valores[:3]
        v1y = v1z = v2x = v2z = v3x = v3y = 0.0
    else:
        raise ValueError("linha da caixa incompleta no .gro")
    a, b, c = (v1x, v1y, v1z), (v2x, v2y, v2z), (v3x, v3y, v3z)

    def norma(v: Tuple[float, float, float]) -> float:
        return math.sqrt(sum(t * t for t in v))

    def angulo(u, v) -> float:
        d = norma(u) * norma(v)
        if d == 0:
            return 90.0
        cos = max(-1.0, min(1.0, sum(p * q for p, q in zip(u, v)) / d))
        return math.degrees(math.acos(cos))

    return ("CRYST1%9.3f%9.3f%9.3f%7.2f%7.2f%7.2f P 1           1"
            % (norma(a) * 10, norma(b) * 10, norma(c) * 10,
               angulo(b, c), angulo(a, c), angulo(a, b)))


def _elemento(nome: str, resnome: str) -> str:
    """Símbolo do elemento, só para o visualizador colorir."""
    if resnome in IONS:
        return IONS[resnome]
    limpo = nome.strip()
    # Nome em caixa mista ("Cl1", "Br2") é átomo de dois símbolos, como o
    # ligante vindo do docking grava; "CA" de carbono alfa é só carbono.
    if len(limpo) >= 2 and limpo[0].isupper() and limpo[1].islower():
        return limpo[:2]
    letras = [c for c in limpo if c.isalpha()]
    return letras[0].upper() if letras else "C"


def gro_para_pdb(texto: str) -> str:
    """PDB com CRYST1 a partir do texto de um ``.gro``. Levanta ValueError se não for um GRO."""
    linhas = texto.splitlines()
    try:
        n = int(linhas[1].strip())
        atomos = linhas[2:2 + n]
        caixa = [float(v) for v in linhas[2 + n].split()]
    except (IndexError, ValueError) as exc:
        raise ValueError("arquivo .gro inválido") from exc
    if len(atomos) != n or n == 0:
        raise ValueError("arquivo .gro sem os átomos declarados")

    # Largura de cada coordenada: a distância entre os dois primeiros pontos
    # decimais (8 para o padrão %8.3f, maior quando a precisão é maior).
    resto = atomos[0][20:]
    p1 = resto.find(".")
    p2 = resto.find(".", p1 + 1)
    if p1 < 0 or p2 < 0:
        raise ValueError("coordenadas ilegíveis no .gro")
    w = p2 - p1

    saida = [_caixa_para_cryst1(caixa), "REMARK   convertido de solv_ions.gro (sistema preparado, antes da minimizacao)"]
    for i, l in enumerate(atomos, start=1):
        resnum = int(l[0:5])
        resnome = l[5:10].strip()
        nome = l[10:15].strip()
        x, y, z = (float(l[20 + k * w:20 + (k + 1) * w]) * 10 for k in range(3))
        if resnome in AGUA:
            # Nomes padrão do PDB: o NGL só reconhece água como "HOH".
            nome = {"OW": "O", "HW1": "H1", "HW2": "H2"}.get(nome, nome)
            resnome, registro, cadeia = "HOH", "HETATM", "W"
        elif resnome in IONS:
            registro, cadeia = "HETATM", "I"
        elif resnome == "LIG":
            registro, cadeia = "HETATM", "X"
        else:
            registro, cadeia = "ATOM  ", "A"
        el = _elemento(nome, l[5:10].strip())
        campo = f" {nome:<3}" if len(el) == 1 and len(nome) < 4 else f"{nome[:4]:<4}"
        saida.append(
            f"{registro}{i % 100000:>5} {campo} {resnome[:3]:>3} {cadeia}{resnum % 10000:>4}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {el:>2}"
        )
    saida.append("END")
    return "\n".join(saida) + "\n"
