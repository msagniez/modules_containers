FROM condaforge/mambaforge:latest

# Install system dependencies
RUN apt-get update && apt-get install -y \
    git \
    make \
    gcc \
    g++ \
    build-essential \
    zlib1g-dev \
    && rm -rf /var/lib/apt/lists/*

# FusionSeeker 1.0.1
RUN git clone https://github.com/Maggi-Chen/FusionSeeker.git /opt/fusionseeker \
    && git -C /opt/fusionseeker checkout -q d33b11b26205910cb4d9865ca0e14fce8eef6f7b

# Install conda dependencies into base environment
RUN mamba install -c bioconda -c conda-forge \
    minimap2=2.30 \
    pysam=0.24.0 \
    samtools=1.23.1 \
    -y

# Build bsalign and install to /usr/local/bin
RUN git clone https://github.com/ruanjue/bsalign.git /opt/bsalign \
    && git -C /opt/bsalign checkout -q 1707aabea62f03eca77bdc059c5a02ccb7f9c0fa
RUN cd /opt/bsalign && make
RUN cp /opt/bsalign/bsalign /usr/local/bin/

# Input and output of FusionSeeker for the Nextflow process
COPY scripts/ /opt/scripts/
RUN chmod 755 /opt/scripts/*

ENV PATH="$PATH:/opt/fusionseeker:/opt/scripts"

WORKDIR /opt/fusionseeker
