FROM rocker/r-ver:4.5.0

# Never add the SIGNATURE models or reference data here: they cannot be shared, and the
# image is public. They are given at run time (--resources), see README.md.

# python3 is needed by the R package argparse
RUN apt-get update && apt-get install -y --no-install-recommends \
    ca-certificates \
    curl \
    cmake \
    python3 \
    libcurl4-openssl-dev \
    libssl-dev \
    libxml2-dev \
    libpng-dev \
    libjpeg-dev \
    libfontconfig1-dev \
    libfreetype6-dev \
    liblzma-dev \
    libbz2-dev \
    zlib1g-dev \
    && rm -rf /var/lib/apt/lists/*

# rv installs the exact R package versions of rv.lock (build time only)
ARG RV_VERSION=0.24.0
ARG RV_SHA256=449dcf436e23535c5716476a6ed7cae68116c2738f97d85f703f8adf90f5e586
RUN curl -fsSL -o /tmp/rv.tar.gz https://github.com/A2-ai/rv/releases/download/v${RV_VERSION}/rv-v${RV_VERSION}-x86_64-unknown-linux-musl.tar.gz \
    && echo "${RV_SHA256}  /tmp/rv.tar.gz" | sha256sum -c - \
    && mkdir /tmp/rv && tar -xzf /tmp/rv.tar.gz -C /tmp/rv \
    && install -m 755 "$(find /tmp/rv -type f -name rv)" /usr/local/bin/rv \
    && rm -r /tmp/rv /tmp/rv.tar.gz

COPY rproject.toml rv.lock /opt/signature/
RUN cd /opt/signature \
    && rv sync \
    && ln -s "$(realpath "$(rv library)")" /opt/signature/library \
    && rm -rf /root/.cache/rv
ENV R_LIBS_SITE=/opt/signature/library

# Fail the build if a package of the runner is missing
RUN Rscript -e 'for (p in c("argparse","xml2","rvest","DESeq2","Biobase","pheatmap","RColorBrewer","sva","limma","ggplot2","mygene","gridExtra","gtable","BiocParallel","Rtsne","nnet")) library(p, character.only = TRUE)'

COPY scripts/SIGNATURE_runner.R /opt/scripts/SIGNATURE_runner.R
RUN chmod +x /opt/scripts/SIGNATURE_runner.R

WORKDIR /opt
