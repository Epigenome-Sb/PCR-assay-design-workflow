# ============================================================
# PCR Assay Design and In Silico Validation Workflow
# Multi-stage Dockerfile
# ============================================================


# ------------------------------------------------------------
# 1. BUILD STAGE
# ------------------------------------------------------------

FROM anaconda/miniconda:26.7.1@sha256:e73e49c19eb003fa7268e565950119e696953343c5ac20b626f81e1b04b06652 AS builder

ARG DEBIAN_FRONTEND=noninteractive

SHELL ["/bin/bash", "-o", "pipefail", "-c"]

RUN set -eux; \
    test "$(uname -m)" = "x86_64"; \
    apt-get update; \
    apt-get install -y --no-install-recommends \
        build-essential \
        ca-certificates \
        cmake \
        curl \
        git \
        unzip \
        zlib1g-dev; \
    rm -rf /var/lib/apt/lists/*


# ------------------------------------------------------------
# 2. BUILD MARS
# ------------------------------------------------------------

ARG MARS_VERSION=cbf8f594e96db8f757f1d84edf773406b4c72701
ARG MARS_SHA256=a9c2fbc5b1e9042ba04e3c40729c7513c0cb039f284aaa8de1e2710636274e19

WORKDIR /tmp/mars-build

RUN set -eux; \
    mkdir -p /out/bin /out/lib; \
    curl -fsSL \
        "https://codeload.github.com/lorrainea/MARS/tar.gz/${MARS_VERSION}" \
        -o mars.tar.gz; \
    echo "${MARS_SHA256}  mars.tar.gz" | sha256sum -c -; \
    mkdir source; \
    tar -xzf mars.tar.gz --strip-components=1 -C source; \
    cd source; \
    bash -e pre-install.sh; \
    make -f Makefile -j2; \
    test -f mars; \
    install -m 0755 mars /out/bin/mars; \
    if [ -d libsdsl/lib ]; then \
        cp -a libsdsl/lib/. /out/lib/; \
    fi


# ------------------------------------------------------------
# BUILD MFEPRIMER
# ------------------------------------------------------------

ARG MFEPRIMER_VERSION=3.1.0
ARG MFEPRIMER_SHA256=ee3962e38993465647cea615d6ea5d24682eb9bc8d0e36706693351231d650ec

RUN set -eux; \
    curl -fsSL \
        "https://github.com/quwubin/MFEprimer-3.0/releases/download/v${MFEPRIMER_VERSION}/mfeprimer-${MFEPRIMER_VERSION}-linux-amd64.gz" \
        -o /tmp/mfeprimer.gz; \
    echo "${MFEPRIMER_SHA256}  /tmp/mfeprimer.gz" | sha256sum -c -; \
    gzip -dc /tmp/mfeprimer.gz > /out/bin/mfeprimer; \
    chmod 0755 /out/bin/mfeprimer; \
    rm -f /tmp/mfeprimer.gz


# ------------------------------------------------------------
# 3. RUNTIME STAGE
# ------------------------------------------------------------

FROM anaconda/miniconda:26.7.1@sha256:e73e49c19eb003fa7268e565950119e696953343c5ac20b626f81e1b04b06652 AS runtime

LABEL org.opencontainers.image.title="PCR Assay Design Workflow" \
      org.opencontainers.image.licenses="GPL-3.0-or-later"

ARG DEBIAN_FRONTEND=noninteractive

SHELL ["/bin/bash", "-o", "pipefail", "-c"]

RUN set -eux; \
    test "$(uname -m)" = "x86_64"; \
    apt-get update; \
    apt-get install -y --no-install-recommends \
        ca-certificates \
        libgomp1 \
        libstdc++6; \
    rm -rf /var/lib/apt/lists/*


# ------------------------------------------------------------
# 4. INSTALL MARS
# ------------------------------------------------------------

COPY --from=builder /out/bin/mars /usr/local/bin/mars

COPY --from=builder /out/lib/ /usr/local/lib/

RUN set -eux; \
    chmod 0755 /usr/local/bin/mars; \
    ldconfig


# ------------------------------------------------------------
# 5. INSTALL MFEPRIMER
# ------------------------------------------------------------

COPY --from=builder /out/bin/mfeprimer /usr/local/bin/mfeprimer


# ------------------------------------------------------------
# 6. INSTALL CONDA ENVIRONMENT
# ------------------------------------------------------------

WORKDIR /app

COPY environment.yml /tmp/environment.yml

RUN set -eux; \
    conda config --system --remove channels defaults; \
    sed -i -E '/^[[:space:]]*-[[:space:]]*nodefaults[[:space:]]*$/d' /tmp/environment.yml; \
    conda config --show-sources; \
    conda env create --file /tmp/environment.yml; \
    conda clean --all --yes; \
    install -d -o root -g root -m 0755 /opt/workflow-manifests; \
    conda list --explicit --name pcr-assay-design-workflow > /opt/workflow-manifests/conda-explicit.txt; \
    conda run --no-capture-output --name pcr-assay-design-workflow python -m pip freeze > /opt/workflow-manifests/pip-freeze.txt; \
    dpkg-query -W > /opt/workflow-manifests/dpkg-packages.txt; \
    rm -f /tmp/environment.yml


# ------------------------------------------------------------
# 7. COPY WORKFLOW SOURCE CODE
# ------------------------------------------------------------

COPY pcr_workflow/ /app/pcr_workflow/

RUN set -eux; \
    chown -R root:root /app/pcr_workflow; \
    chmod -R a-w /app/pcr_workflow; \
    install -d -o root -g root -m 0755 \
        /app/data \
        /app/work \
        /app/results \
        /opt/workflow-manifests


# ------------------------------------------------------------
# 8. RUNTIME ENVIRONMENT
# ------------------------------------------------------------

ENV PYTHONUNBUFFERED=1 \
    PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUTF8=1 \
    MPLBACKEND=Agg \
    LANG=C.UTF-8 \
    LC_ALL=C.UTF-8


# ------------------------------------------------------------
# 9. CREATE NON-ROOT USER
# ------------------------------------------------------------

ARG WORKFLOW_UID=1000
ARG WORKFLOW_GID=1000

RUN set -eux; \
    [[ "${WORKFLOW_UID}" =~ ^[1-9][0-9]*$ ]] || \
        { echo "ERROR: Invalid WORKFLOW_UID"; exit 1; }; \
    [[ "${WORKFLOW_GID}" =~ ^[1-9][0-9]*$ ]] || \
        { echo "ERROR: Invalid WORKFLOW_GID"; exit 1; }; \
    if getent passwd "${WORKFLOW_UID}" >/dev/null; then \
        echo "ERROR: UID already allocated"; exit 1; \
    fi; \
    if getent group "${WORKFLOW_GID}" >/dev/null; then \
        echo "ERROR: GID already allocated"; exit 1; \
    fi; \
    if getent passwd workflow >/dev/null; then \
        echo "ERROR: Username workflow already exists"; exit 1; \
    fi; \
    if getent group workflow >/dev/null; then \
        echo "ERROR: Group workflow already exists"; exit 1; \
    fi; \
    groupadd --gid "${WORKFLOW_GID}" workflow; \
    useradd \
        --uid "${WORKFLOW_UID}" \
        --gid "${WORKFLOW_GID}" \
        --create-home \
        --shell /bin/bash \
        workflow


# ------------------------------------------------------------
# 10. FILE PERMISSIONS
# ------------------------------------------------------------

# Writable runtime directories
RUN chown -R workflow:workflow \
        /home/workflow \
        /app/work \
        /app/results \
    && chmod 750 /home/workflow

# Protect original input data
RUN chown -R root:root /app/data \
    && find /app/data -type d -exec chmod 755 {} + \
    && find /app/data -type f -exec chmod 644 {} +

# Protect dependency manifests
RUN chown -R root:root /opt/workflow-manifests \
    && find /opt/workflow-manifests -type d -exec chmod 755 {} + \
    && find /opt/workflow-manifests -type f -exec chmod 644 {} +


# ------------------------------------------------------------
# 11. SWITCH TO NON-ROOT USER
# ------------------------------------------------------------

ENV HOME=/home/workflow

USER workflow:workflow


# ------------------------------------------------------------
# 12. BUILD-TIME VALIDATION
# ------------------------------------------------------------

RUN set -eux; \
    conda run --no-capture-output \
        --name pcr-assay-design-workflow \
        python -c \
        "import sys; assert sys.version_info[:3] == (3, 11, 11), sys.version"; \
    conda run --no-capture-output \
        --name pcr-assay-design-workflow \
        python -c \
        "import Bio, pandas, numpy, matplotlib, PIL, fitz, primer3, seqfold, varvamp"; \
    conda run --no-capture-output \
        --name pcr-assay-design-workflow \
        python -m pip check; \
    conda run --no-capture-output --name pcr-assay-design-workflow \
        bash -c 'for tool in mafft cd-hit-est seqkit trimal blastn makeblastdb; do command -v "$tool"; done'; \
    for tool in mars mfeprimer; do command -v "${tool}"; done; \
    if ldd /usr/local/bin/mars | grep -q 'not found'; then exit 1; fi; \
    conda run --no-capture-output \
        --name pcr-assay-design-workflow \
        python -m pcr_workflow.design --help; \
    conda run --no-capture-output \
        --name pcr-assay-design-workflow \
        python -m pcr_workflow.validation --help; \
    test "$(id -u)" -ne 0


# ------------------------------------------------------------
# 13. ENTRYPOINT AND DEFAULT COMMAND
# ------------------------------------------------------------

ENTRYPOINT ["conda", "run", "--no-capture-output", "-n", "pcr-assay-design-workflow"]

CMD ["bash"]
