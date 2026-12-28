# LongGF, compiled with the htslib of Debian
FROM python:3.12-slim-bookworm

# ps is needed by Nextflow to measure the resources used by the tasks
RUN apt-get update \
    && apt-get install -y --no-install-recommends g++ git ca-certificates libhts-dev procps \
    && rm -rf /var/lib/apt/lists/*

# Version 0.1.2 with its later corrections
RUN git clone https://github.com/WGLab/LongGF.git /opt/LongGF \
    && cd /opt/LongGF/bin \
    && git checkout -q b8e20aea56e6a06dab7eb569a70e9b142b21cc6b \
    && rm -rf lib include \
    && g++ -O3 -std=c++11 -o LongGF _com_fun_.c _gtf_struct_.c get_gfFrombam.c -lhts

# Input and output of LongGF for the Nextflow process
COPY scripts/ /opt/scripts/
RUN chmod 755 /opt/scripts/*

ENV PATH="$PATH:/opt/LongGF/bin:/opt/scripts"
