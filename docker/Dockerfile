# Image published by the authors of CTAT-LR-fusion, version 1.7.1: CTAT-LR-fusion, ctat-minimap2 and samtools
FROM docker.io/trinityctat/ctat_lr_fusion:1.7.1@sha256:1cdc545abc31cdc9f34e752a27f04dfbe09bdd8d1efd5400fc41e4ee4851b083

# Library, input and output of CTAT-LR-fusion for the Nextflow processes
COPY scripts/ /opt/scripts/
RUN chmod 755 /opt/scripts/*

ENV PATH="$PATH:/opt/scripts"
