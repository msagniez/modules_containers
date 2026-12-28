# Only the scripts of this repository, which read the results of JAFFAL. JAFFAL itself is run from
# the image of its authors (docker.io/davidsongroup/jaffa)
FROM python:3.12-slim

# ps is needed by Nextflow to measure the resources used by the tasks
RUN apt-get update \
    && apt-get install -y --no-install-recommends procps \
    && rm -rf /var/lib/apt/lists/*

COPY scripts/ /opt/scripts/
RUN chmod 755 /opt/scripts/*
ENV PATH="$PATH:/opt/scripts"
