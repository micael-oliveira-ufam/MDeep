# =============================================================================
# Webapp de orquestracao das simulacoes GROMACS (painel no navegador).
# Roda em um container separado, com acesso ao socket do Docker do host
# ("Docker-fora-do-Docker") para lancar/pausar/retomar os containers de MD.
# =============================================================================
FROM python:3.12-slim

ENV DEBIAN_FRONTEND=noninteractive \
    PYTHONUNBUFFERED=1

# Cliente Docker (binario estatico oficial) - so o cliente, sem o daemon.
ARG DOCKER_CLI_VERSION=29.9.3
RUN apt-get update \
 && apt-get install -y --no-install-recommends curl ca-certificates \
 && curl -Ls "https://download.docker.com/linux/static/stable/x86_64/docker-${DOCKER_CLI_VERSION}.tgz" \
        | tar -xz -C /usr/local/bin --strip-components=1 docker/docker \
 && rm -rf /var/lib/apt/lists/*

WORKDIR /app
COPY requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt

COPY server.py gro.py ligante.py versao.json ./
COPY static ./static

EXPOSE 8787
CMD ["python", "server.py"]
