# Diff-Splice-Finder (DSF) image: the full pipeline, including the R/Bioconductor
# statistical engines (DEXSeq/DESeq2, edgeR, sva) and the plotting script.
#
# Layers are ordered from least to most frequently changed, so that a new DSF
# release only re-runs the final clone layer:
#   1. system packages (apt)
#   2. R + Bioconductor + python interpreter + samtools (conda-forge/bioconda)
#   3. Python package dependencies (pip, pinned)
#   4. DSF clone at DSF_REF
#
# Base: micromamba on Debian slim, pinned by digest. conda-forge/bioconda give
# the same R/Bioconductor builds as the environment used for the DSF paper
# (R 4.5.3, Bioconductor 3.22), plus samtools and python, from one solver.
FROM mambaorg/micromamba:2.10.0-debian13-slim@sha256:e1476182cd40eb1f7c0cfae4adec9bfd78f3d7f05c61368306abfdc8939c1198

USER root
SHELL ["/bin/bash", "-o", "pipefail", "-c"]

# ---- 1. System packages ------------------------------------------------------
# git for the DSF clone; make for the repo's test targets.
RUN apt-get update \
    && apt-get install -y --no-install-recommends git make ca-certificates procps \
    && rm -rf /var/lib/apt/lists/*

# ---- 2. R + Bioconductor (+ python interpreter, samtools) --------------------
# Versions match the DSF paper environment. samtools is required by
# util/depth_windows.py (`samtools depth`).
ENV PATH="/opt/conda/bin:${PATH}"
RUN micromamba install -y -n base -c conda-forge -c bioconda --strict-channel-priority \
        python=3.12 \
        samtools=1.25 \
        r-base=4.5.3 \
        bioconductor-dexseq=1.56.0 \
        bioconductor-deseq2=1.50.2 \
        bioconductor-edger=4.8.2 \
        bioconductor-limma=3.66.0 \
        bioconductor-sva=3.58.0 \
        bioconductor-rtracklayer=1.70.1 \
        r-optparse=1.8.2 \
        r-ggplot2=4.0.3 \
        r-ggrepel \
        r-patchwork \
        r-dplyr=1.2.1 \
        r-tidyr=1.3.2 \
        r-readr \
        r-stringr=1.6.0 \
        r-tibble=3.3.1 \
    && micromamba clean --all --yes \
    && Rscript -e 'for (p in c("DEXSeq","DESeq2","edgeR","limma","sva","rtracklayer","optparse","ggplot2","ggrepel","patchwork","dplyr","tidyr","readr","stringr","tibble")) suppressPackageStartupMessages(library(p, character.only=TRUE))'

# ---- 3. Python dependencies --------------------------------------------------
# Pinned here (not read from the cloned repo) so this layer is cached across DSF
# releases. Keep consistent with requirements.txt (which gives lower bounds).
RUN pip install --no-cache-dir \
        pandas==3.1.0 \
        numpy==2.5.4 \
        scipy==1.18.1 \
        statsmodels==0.15.0 \
        pysam==0.24.1 \
    && python -c "import pandas, numpy, scipy, statsmodels, pysam"

# ---- 4. DSF code -------------------------------------------------------------
# Declared here so that changing them only invalidates the layers below.
# Docker/build_docker.sh passes the release tag (v<VERSION>); a bare
# `docker build` tracks master.
ARG DSF_REPO_URL=https://github.com/MethodsDev/Diff-Splice-Finder.git
ARG DSF_REF=master
ARG DSF_VERSION=unknown
# Commit DSF_REF is expected to resolve to (set by build_docker.sh); optional.
ARG DSF_COMMIT=

LABEL org.opencontainers.image.title="Diff-Splice-Finder" \
      org.opencontainers.image.source="https://github.com/MethodsDev/Diff-Splice-Finder" \
      org.opencontainers.image.licenses="BSD-3-Clause" \
      org.opencontainers.image.version="${DSF_VERSION}" \
      org.opencontainers.image.revision="${DSF_COMMIT}" \
      org.opencontainers.image.ref.name="${DSF_REF}"

WORKDIR /opt
RUN git clone --depth 1 --branch "${DSF_REF}" "${DSF_REPO_URL}" Diff-Splice-Finder \
    && head_commit="$(git -C Diff-Splice-Finder rev-parse HEAD)" \
    && echo "DSF ${DSF_REF} -> ${head_commit}" \
    && if [[ -n "${DSF_COMMIT}" && "${head_commit}" != "${DSF_COMMIT}" ]]; then \
           echo "ERROR: ${DSF_REF} cloned as ${head_commit}, expected ${DSF_COMMIT}" >&2; exit 1; \
       fi

ENV PATH="/opt/Diff-Splice-Finder:/opt/Diff-Splice-Finder/util:${PATH}"

WORKDIR /data

CMD ["/bin/bash"]
