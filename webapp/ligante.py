"""Junta o ligante, enviado à parte, ao PDB da proteína.

O pipeline (``run_md.sh``) espera UM PDB com a proteína em ATOM e o ligante em
HETATM com um código de resíduo de 3 letras. Quem tem os dois em arquivos
separados (o resultado de um docking, um ligante baixado do PubChem ou do
ZINC) não precisa montar o complexo à mão: aqui o ligante é lido de PDB, PDBQT,
MOL2 ou SDF/MOL e entra no PDB da proteína como HETATM.

**PDBQT e conformações.** A saída do AutoDock Vina traz várias poses no mesmo
arquivo (``MODEL``/``ENDMDL``, cada uma com ``REMARK VINA RESULT`` e a
afinidade). ``combinar`` recebe ``modelo`` (1, 2, ...) e usa só essa pose; a
tela lista as poses com a afinidade para a pessoa escolher. O mesmo vale para um
PDB com vários ``MODEL``.

Só coordenadas e elementos são aproveitados. Ordens de ligação e hidrogênios
o próprio pipeline refaz: extrai o ligante, o ``obabel -h`` completa os
hidrogênios que faltam e o ``acpype`` parametriza com a carga informada.

Biblioteca padrão apenas, como ``gro.py``: a imagem do painel não ganha
dependência.
"""

import math
import re

# Símbolos que o formato SDF usa para "qualquer átomo" ou grupo genérico: não
# são elementos, e coordenar um deles não tem como ser parametrizado.
_GENERICOS = {"R", "R#", "*", "A", "Q", "X", "L", "LP", "G", "GH", "AH", "QH", "XH", "MH", "M"}
_CODIGO = re.compile(r"^[A-Z0-9]{3}$")
MAX_ATOMOS_LIGANTE = 999          # o nome do átomo (elemento + número) cabe em 4 colunas
DISTANCIA_AVISO_A = 5.0           # escolha do projeto: ligante mais longe que isto não toca a proteína
MAX_MODELOS = 200                 # o Vina grava até dezenas de poses; mais que isto não é lista de poses

# Tipos de átomo do AutoDock (colunas finais do PDBQT) que NÃO são o símbolo do
# elemento. "A" é carbono aromático (e não "qualquer átomo", como no SDF) e "HD"
# é hidrogênio polar: ler o tipo como elemento daria carbono e háfnio. Os demais
# tipos (C, N, O, S, P, F, I, Cl, Br, Mg, Zn, ...) já são o próprio elemento.
_TIPO_AUTODOCK = {"A": "C", "OA": "O", "OS": "O", "NA": "N", "NS": "N", "SA": "S",
                  "HD": "H", "HS": "H"}


def codigo_valido(texto):
    return bool(_CODIGO.match((texto or "").strip().upper()))


def _elemento(simbolo):
    """Símbolo no formato PDB (primeira letra maiúscula). 'D' (deutério) vira H."""
    s = (simbolo or "").strip()
    if not s or s.upper() in _GENERICOS:
        raise ValueError(f"o ligante tem um átomo genérico ou sem elemento ({simbolo!r})")
    if not s.isalpha():
        raise ValueError(f"elemento inválido no ligante: {simbolo!r}")
    if s.upper() == "D":
        return "H"
    return s[0].upper() + s[1:].lower()


def _elemento_do_tipo_autodock(tipo):
    t = (tipo or "").strip()
    return _elemento(_TIPO_AUTODOCK.get(t.upper(), t))


def _formato(texto, nome_arquivo):
    nome = (nome_arquivo or "").lower()
    if nome.endswith(".pdbqt"):
        return "pdbqt"
    if nome.endswith(".mol2") or "@<TRIPOS>MOLECULE" in texto:
        return "mol2"
    linhas = texto.splitlines()
    if nome.endswith((".sdf", ".mol")) or (len(linhas) > 3 and ("V2000" in linhas[3] or "V3000" in linhas[3])):
        return "sdf"
    # PDBQT sem a extensão: o Vina sempre deixa ROOT/TORSDOF ou REMARK VINA.
    if re.search(r"^(ROOT|TORSDOF|REMARK VINA)", texto, re.M):
        return "pdbqt"
    return "pdb"


def _elemento_pelo_nome_pdb(linha):
    """Sem coluna de elemento: deduz do nome, que no PDB começa na coluna 13
    para elemento de 2 letras e na 14 para o de 1 letra."""
    nome = linha[12:16]
    letras = re.sub(r"[^A-Za-z]", "", nome)
    dois = {"Cl", "Br", "Na", "Mg", "Zn", "Fe", "Se", "Si", "Li", "Ca", "Mn", "Cu", "Co", "Ni"}
    if nome[0:1] != " " and len(letras) > 1 and letras[:2].capitalize() in dois:
        return letras[:2]
    return letras[:1]


def _modelos_pdb(texto, pdbqt):
    """Poses de um PDB/PDBQT: ``[{"atomos", "afinidade", "carga"}]``.

    ``MODEL``/``ENDMDL`` separam as poses; sem eles há uma só. ``afinidade`` vem
    de ``REMARK VINA RESULT`` (kcal/mol) e ``carga`` é a soma das cargas parciais
    do PDBQT (carga líquida aproximada do ligante, já que os hidrogênios apolares
    fundidos somam a carga ao carbono).
    """
    modelos = []

    def novo():
        return {"atomos": [], "afinidade": None, "carga": 0.0}

    atual = novo()
    for linha in texto.splitlines():
        if linha.startswith(("MODEL", "ENDMDL")):
            if atual["atomos"]:
                modelos.append(atual)
            atual = novo()
            continue
        if pdbqt and linha.startswith("REMARK VINA RESULT"):
            partes = linha.split()
            try:
                atual["afinidade"] = float(partes[3])
            except (IndexError, ValueError):
                pass
            continue
        if not linha.startswith(("ATOM", "HETATM")):
            continue
        if len(linha) > 16 and linha[16] not in (" ", "A"):
            continue                    # posição alternativa que não a principal
        try:
            x, y, z = float(linha[30:38]), float(linha[38:46]), float(linha[46:54])
        except ValueError:
            raise ValueError(f"coordenada ilegível no {'PDBQT' if pdbqt else 'PDB'} do ligante: {linha[:60]!r}")
        if pdbqt:
            partes = linha.split()
            elem = _elemento_do_tipo_autodock(partes[-1] if len(partes) > 8 else _elemento_pelo_nome_pdb(linha))
            try:
                atual["carga"] += float(partes[-2])
            except (IndexError, ValueError):
                pass
        else:
            elem = linha[76:78].strip() if len(linha) >= 78 else ""
            elem = _elemento(elem or _elemento_pelo_nome_pdb(linha))
        atual["atomos"].append((elem, x, y, z))
    if atual["atomos"]:
        modelos.append(atual)
    return modelos


def _atomos_sdf(texto):
    linhas = texto.splitlines()
    if len(linhas) > 3 and "V3000" in linhas[3]:
        raise ValueError("SDF V3000 não é suportado: salve como V2000, MOL2 ou PDB")
    if len(linhas) < 5:
        raise ValueError("arquivo SDF/MOL curto demais")
    try:
        n = int(linhas[3][0:3])
    except ValueError:
        raise ValueError("cabeçalho SDF/MOL ilegível (linha de contagem)")
    atomos = []
    for linha in linhas[4:4 + n]:
        try:
            x, y, z = float(linha[0:10]), float(linha[10:20]), float(linha[20:30])
        except ValueError:
            raise ValueError(f"coordenada ilegível no SDF/MOL: {linha[:40]!r}")
        atomos.append((_elemento(linha[31:34]), x, y, z))
    if len(atomos) != n:
        raise ValueError("o SDF/MOL declara mais átomos do que traz")
    return atomos


def _atomos_mol2(texto):
    atomos, dentro = [], False
    for linha in texto.splitlines():
        if linha.startswith("@<TRIPOS>"):
            if dentro:
                break                   # só a primeira molécula e só o bloco de átomos
            dentro = linha.startswith("@<TRIPOS>ATOM")
            continue
        if not dentro or not linha.strip():
            continue
        c = linha.split()
        if len(c) < 6:
            raise ValueError(f"linha de átomo MOL2 ilegível: {linha[:60]!r}")
        try:
            x, y, z = float(c[2]), float(c[3]), float(c[4])
        except ValueError:
            raise ValueError(f"coordenada ilegível no MOL2: {linha[:60]!r}")
        atomos.append((_elemento(c[5].split(".")[0]), x, y, z))
    return atomos


def ler_modelos(texto, nome_arquivo=""):
    """Todas as poses do arquivo do ligante: ``[{"atomos", "afinidade", "carga"}]``.

    SDF e MOL2 valem pela primeira molécula (uma pose); PDB e PDBQT valem por
    cada ``MODEL``. Levanta ``ValueError`` com mensagem para o usuário.
    """
    formato = _formato(texto, nome_arquivo)
    if formato in ("pdb", "pdbqt"):
        modelos = _modelos_pdb(texto, formato == "pdbqt")
    else:
        atomos = _atomos_sdf(texto) if formato == "sdf" else _atomos_mol2(texto)
        modelos = [{"atomos": atomos, "afinidade": None, "carga": 0.0}] if atomos else []
    if not modelos:
        raise ValueError("o arquivo do ligante não tem átomos")
    if len(modelos) > MAX_MODELOS:
        raise ValueError(f"o arquivo tem {len(modelos)} conformações (limite {MAX_MODELOS})")
    for m in modelos:
        if len(m["atomos"]) > MAX_ATOMOS_LIGANTE:
            raise ValueError(f"o ligante tem {len(m['atomos'])} átomos (limite {MAX_ATOMOS_LIGANTE}): "
                             "isto parece uma proteína, não um ligante")
    for m in modelos:
        m["formato"] = formato
    return modelos


def ler_ligante(texto, nome_arquivo="", modelo=1):
    """Lista ``[(elemento, x, y, z)]`` (em angstrom) da pose ``modelo`` (a partir de 1)."""
    modelos = ler_modelos(texto, nome_arquivo)
    return _escolher(modelos, modelo)["atomos"]


def _escolher(modelos, modelo):
    try:
        n = int(modelo)
    except (TypeError, ValueError):
        raise ValueError(f"conformação inválida: {modelo!r}")
    if not 1 <= n <= len(modelos):
        raise ValueError(f"a conformação {n} não existe: o arquivo tem {len(modelos)}")
    return modelos[n - 1]


def _linhas_hetatm(atomos, codigo, cadeia, serie_inicial):
    contagem, linhas = {}, []
    for i, (el, x, y, z) in enumerate(atomos):
        contagem[el] = contagem.get(el, 0) + 1
        nome = f"{el.upper()}{contagem[el]}"      # único por átomo: o GROMACS lê (resíduo, nome)
        campo = f" {nome:<3}" if len(el) == 1 else f"{nome:<4}"
        linhas.append(
            f"HETATM{(serie_inicial + i) % 100000:5d} {campo} {codigo:>3} {cadeia}{1:4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}{1.0:6.2f}{0.0:6.2f}          {el:>2}")
    return linhas


def _cadeia_livre(proteina):
    usadas = {l[21] for l in proteina.splitlines()
              if l.startswith(("ATOM", "HETATM")) and len(l) > 21}
    for c in "XYZWVUTSRQPONMLKJIHGFEDCBA0123456789":
        if c not in usadas:
            return c
    return "X"


def _protegidos(proteina, codigo):
    for l in proteina.splitlines():
        if l.startswith("HETATM") and l[17:20].strip() == codigo:
            return True
    return False


def distancia_minima(proteina, atomos):
    """Menor distância (Å) entre o ligante e qualquer átomo ATOM da proteína; ``None`` sem proteína."""
    pontos = []
    for l in proteina.splitlines():
        if l.startswith("ENDMDL"):
            break
        if l.startswith("ATOM"):
            try:
                pontos.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
            except ValueError:
                continue
    if not pontos:
        return None
    melhor = math.inf
    for _, x, y, z in atomos:
        for px, py, pz in pontos:
            d = (x - px) ** 2 + (y - py) ** 2 + (z - pz) ** 2
            if d < melhor:
                melhor = d
    return math.sqrt(melhor)


def combinar(proteina, texto_ligante, nome_arquivo="", codigo="LIG", modelo=1):
    """PDB da proteína com o ligante (pose ``modelo``) acrescentado como HETATM.

    Devolve ``(pdb, info)``; ``info`` traz ``codigo``, ``atomos``, ``cadeia``,
    ``modelo`` e ``modelos`` (``[{"n", "afinidade"}]``, para a tela listar as
    poses), ``carga_sugerida`` (só PDBQT, quando as cargas parciais somam um
    inteiro) e, se o ligante não encosta na proteína, ``aviso`` (provavelmente
    os dois arquivos não estão no mesmo referencial de coordenadas). Levanta
    ``ValueError`` com mensagem para o usuário.
    """
    codigo = (codigo or "LIG").strip().upper()
    if not _CODIGO.match(codigo):
        raise ValueError(f"código do ligante inválido: {codigo!r} (use 3 letras ou números)")
    if _protegidos(proteina, codigo):
        raise ValueError(f"a proteína já tem um resíduo HETATM chamado {codigo}: "
                         "escolha outro código para o ligante")
    modelos = ler_modelos(texto_ligante, nome_arquivo)
    escolhido = _escolher(modelos, modelo)
    atomos = escolhido["atomos"]
    cadeia = _cadeia_livre(proteina)
    series = [int(l[6:11]) for l in proteina.splitlines()
              if l.startswith(("ATOM", "HETATM")) and l[6:11].strip().isdigit()]
    novas = _linhas_hetatm(atomos, codigo, cadeia, (max(series) if series else 0) + 1)

    linhas = proteina.splitlines()
    corte = next((i for i, l in enumerate(linhas) if l.startswith(("ENDMDL", "END"))), len(linhas))
    antes = linhas[:corte]
    if antes and not antes[-1].startswith("TER"):
        antes.append("TER")
    # Modelos além do primeiro seguem como vieram: o pipeline só lê o primeiro.
    pdb = "\n".join(antes + novas + linhas[corte:]) + "\n"
    if corte == len(linhas):
        pdb += "END\n"
    info = {"codigo": codigo, "atomos": len(atomos), "cadeia": cadeia,
            "modelo": int(modelo),
            "modelos": [{"n": i, "afinidade": m["afinidade"]} for i, m in enumerate(modelos, start=1)]}
    if escolhido["formato"] == "pdbqt":
        # Cargas de Gasteiger do preparo do docking: a soma é a carga líquida
        # (a menos de arredondamento). Fora de ±0,15 do inteiro mais próximo não
        # há como confiar, e não se sugere nada.
        soma = escolhido["carga"]
        if abs(soma - round(soma)) <= 0.15:
            info["carga_sugerida"] = int(round(soma))
    d = distancia_minima(proteina, atomos)
    if d is not None and d > DISTANCIA_AVISO_A:
        info["aviso"] = (f"o ligante fica a {d:.1f} Å do átomo mais próximo da proteína: confira se os dois "
                         "arquivos estão no mesmo sistema de coordenadas (por exemplo, a pose veio do docking "
                         "deste mesmo receptor)")
    return pdb, info
