# =============================================================================
# Ambiente GROMACS para dinamica molecular acelerada por GPU (CUDA)
# GROMACS e compilado a partir do codigo-fonte oficial (pacote Ubuntu nao tem
# suporte a GPU). Build multi-estagio:
#   1) builder: imagem CUDA devel, compila o GROMACS com -DGMX_GPU=CUDA
#   2) imagem final: imagem CUDA runtime (menor), so com o binario instalado
#
# Requisitos no host: GPU NVIDIA + driver + NVIDIA Container Toolkit, e rodar
# o container com `docker run --gpus all ...` (ja feito por executar_md.sh).
#
# Variaveis de build (padroes entre parenteses):
#   CUDA_TAG          (12.9.1)  tag das imagens nvidia/cuda (devel/runtime)
#   GROMACS_VERSION   (2025.5)  versao do GROMACS a compilar
#   CUDA_ARCH         (120)     CMAKE_CUDA_ARCHITECTURES (120 = Blackwell/RTX 50xx;
#                               veja `nvidia-smi --query-gpu=compute_cap --format=csv`
#                               e multiplique por 10, ex.: 8.9 -> 89, 9.0 -> 90)
# =============================================================================
ARG CUDA_TAG=12.9.1
ARG GROMACS_VERSION=2025.5
ARG CUDA_ARCH=120

FROM nvidia/cuda:${CUDA_TAG}-devel-ubuntu24.04 AS builder
ARG GROMACS_VERSION
ARG CUDA_ARCH
ENV DEBIAN_FRONTEND=noninteractive

RUN apt-get update \
 && apt-get install -y --no-install-recommends \
        cmake build-essential wget ca-certificates \
 && rm -rf /var/lib/apt/lists/*

WORKDIR /src
RUN wget -q "https://ftp.gromacs.org/gromacs/gromacs-${GROMACS_VERSION}.tar.gz" \
 && tar xzf "gromacs-${GROMACS_VERSION}.tar.gz" \
 && rm "gromacs-${GROMACS_VERSION}.tar.gz"

WORKDIR /src/gromacs-${GROMACS_VERSION}/build
RUN cmake .. \
        -DCMAKE_BUILD_TYPE=Release \
        -DCMAKE_INSTALL_PREFIX=/usr/local/gromacs \
        -DGMX_GPU=CUDA \
        -DCMAKE_CUDA_ARCHITECTURES=${CUDA_ARCH} \
        -DGMX_MPI=OFF \
        -DGMX_BUILD_OWN_FFTW=ON \
        -DGMX_SIMD=AUTO \
        -DREGRESSIONTEST_DOWNLOAD=OFF \
 && make -j"$(nproc)" \
 && make install

# ----------------------------------------------------------------------------
FROM nvidia/cuda:${CUDA_TAG}-runtime-ubuntu24.04

ENV DEBIAN_FRONTEND=noninteractive \
    LC_ALL=C.UTF-8 \
    LANG=C.UTF-8

RUN apt-get update \
 && apt-get install -y --no-install-recommends \
        libgomp1 python3 python3-numpy python3-matplotlib curl ca-certificates bzip2 \
 && rm -rf /var/lib/apt/lists/*

# AmberTools (antechamber, parmchk2, sqm, tleap) + acpype: parametrizacao de
# ligantes (GAFF2 + cargas AM1-BCC) para simulacao com o campo de forca AMBER.
# Instalado via micromamba em /opt/conda; NAO fica no PATH padrao para nao
# conflitar com o python3/matplotlib do sistema usados pela analise automatizada
# (ver AMBERHOME/ACPYPE_BIN em run_md.sh).
RUN curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest \
        | tar -xj -C /usr/local/bin/ --strip-components=1 bin/micromamba \
 && micromamba create -y -p /opt/conda -c conda-forge ambertools openbabel openmpi mpi4py openmm pdbfixer propka \
        mdanalysis scipy matplotlib numpy python=3.11 \
 && /opt/conda/bin/pip install --no-cache-dir acpype gmx_MMPBSA \
 && micromamba clean -a -y \
 && rm -rf /opt/conda/pkgs

COPY --from=builder /usr/local/gromacs /usr/local/gromacs

# Campo de forca CHARMM36 (MacKerell Lab, versao jul2022), que nao vem no
# pacote do GROMACS. Copiado para o diretorio de campos de forca do pdb2gmx.
COPY charmm36-jul2022.ff /usr/local/gromacs/share/gromacs/top/charmm36-jul2022.ff

ENV PATH="/usr/local/gromacs/bin:${PATH}" \
    LD_LIBRARY_PATH="/usr/local/gromacs/lib:/usr/local/gromacs/lib64:${LD_LIBRARY_PATH}"

COPY run_md.sh /usr/local/bin/run_md.sh
COPY analise_md.py /usr/local/bin/analise_md.py
COPY analises_extra.py /usr/local/bin/analises_extra.py
COPY combinar_gro.py /usr/local/bin/combinar_gro.py
COPY reparar_pdb.py /usr/local/bin/reparar_pdb.py
RUN chmod 755 /usr/local/bin/run_md.sh /usr/local/bin/analise_md.py /usr/local/bin/analises_extra.py \
              /usr/local/bin/combinar_gro.py /usr/local/bin/reparar_pdb.py

# O diretorio do host que contem o .pdb e montado aqui
WORKDIR /work
ENTRYPOINT ["/usr/local/bin/run_md.sh"]
