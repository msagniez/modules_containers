# quanTIseq (quantiseqr, Bioconductor) and MCP-counter. The package immunedeconv, which also runs them, is not used:
# it installs EPIC, whose licence does not allow its distribution
FROM mambaorg/micromamba:2.3.2-debian12-slim

USER root

# ps is needed by Nextflow to measure the resources used by the tasks
RUN apt-get update \
    && apt-get install -y --no-install-recommends ca-certificates curl procps \
    && rm -rf /var/lib/apt/lists/*

RUN micromamba install -y -n base -c conda-forge -c bioconda \
        r-base=4.5 bioconductor-quantiseqr=1.18.0 r-curl r-ggplot2 \
    && micromamba clean -a -y

ENV PATH="/opt/conda/bin:$PATH"

# MCP-counter 1.2.0, with its marker genes: it would otherwise download them at each run
RUN curl -fsSL https://github.com/ebecht/MCPcounter/archive/b6eac73e91c246fcff0bb1a5c68a816cd588fc48.tar.gz | tar -xz -C /tmp \
    && R CMD INSTALL /tmp/MCPcounter-*/Source \
    && mkdir -p /opt/mcpcounter \
    && cp /tmp/MCPcounter-*/Signatures/genes.txt /tmp/MCPcounter-*/Signatures/License.txt /opt/mcpcounter/ \
    && rm -rf /tmp/MCPcounter-*

COPY scripts/ /opt/scripts/
RUN chmod 755 /opt/scripts/*

ENV PATH="$PATH:/opt/scripts"
ENTRYPOINT []
CMD ["/bin/bash"]
