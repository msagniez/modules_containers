# R script and its reference: see reference/README.md
FROM mambaorg/micromamba:2.3.2-debian12-slim

USER root

# ps is needed by Nextflow to measure the resources used by the tasks
RUN apt-get update \
    && apt-get install -y --no-install-recommends ca-certificates procps \
    && rm -rf /var/lib/apt/lists/*

RUN micromamba install -y -n base -c conda-forge r-base=4.5 r-ggplot2 \
    && micromamba clean -a -y

ENV PATH="/opt/conda/bin:$PATH"

COPY reference/ /opt/reference/
COPY scripts/ /opt/scripts/
RUN chmod 755 /opt/scripts/*

ENV PATH="$PATH:/opt/scripts"
ENTRYPOINT []
CMD ["/bin/bash"]
