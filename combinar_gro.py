#!/usr/bin/env python3
# =============================================================================
# combinar_gro.py - Concatena um .gro de proteina com um .gro de ligante num
# unico arquivo .gro (coordenadas preservadas), renumerando residuo/atomo.
#
# Uso: combinar_gro.py <proteina.gro> <ligante.gro> <saida.gro> [titulo]
#
# Formato .gro (largura fixa): colunas 1-5 resnum, 6-10 resname, 11-15
# atomname, 16-20 atomnum, 21+ coordenadas (e opcionalmente velocidades).
# Preserva as colunas de coordenadas tal como estao no arquivo de origem;
# apenas os 20 primeiros caracteres (numeracao) sao reescritos.
# =============================================================================
import sys


def ler_gro(caminho):
    with open(caminho) as f:
        linhas = f.read().splitlines()
    titulo = linhas[0]
    natoms = int(linhas[1].strip())
    atomos = linhas[2:2 + natoms]
    box = linhas[2 + natoms]
    if len(atomos) != natoms:
        raise ValueError(f"{caminho}: esperava {natoms} atomos, encontrou {len(atomos)}")
    return titulo, atomos, box


def renumerar(linha, resnum, atomnum):
    resname_atomname = linha[5:15]
    resto = linha[20:]
    return f"{resnum:>5}{resname_atomname}{atomnum:>5}{resto}"


def main():
    if len(sys.argv) < 4:
        print("uso: combinar_gro.py <proteina.gro> <ligante.gro> <saida.gro> [titulo]",
              file=sys.stderr)
        sys.exit(1)

    caminho_prot, caminho_lig, caminho_saida = sys.argv[1:4]
    titulo = sys.argv[4] if len(sys.argv) > 4 else "Complexo proteina-ligante"

    _, atomos_prot, box = ler_gro(caminho_prot)
    _, atomos_lig, _ = ler_gro(caminho_lig)

    if not atomos_prot:
        raise ValueError(f"{caminho_prot}: nenhum atomo lido")

    ultimo_resnum_prot = int(atomos_prot[-1][0:5])
    ultimo_atomnum_prot = len(atomos_prot)
    resnum_ligante = ultimo_resnum_prot + 1

    atomos_lig_renumerados = [
        renumerar(linha, resnum_ligante, ultimo_atomnum_prot + i + 1)
        for i, linha in enumerate(atomos_lig)
    ]

    total = len(atomos_prot) + len(atomos_lig_renumerados)
    with open(caminho_saida, "w") as f:
        f.write(f"{titulo}\n")
        f.write(f"{total}\n")
        for linha in atomos_prot:
            f.write(linha + "\n")
        for linha in atomos_lig_renumerados:
            f.write(linha + "\n")
        f.write(box + "\n")

    print(f"combinado: {len(atomos_prot)} atomos (proteina) + "
          f"{len(atomos_lig_renumerados)} atomos (ligante) = {total} -> {caminho_saida}")


if __name__ == "__main__":
    main()
