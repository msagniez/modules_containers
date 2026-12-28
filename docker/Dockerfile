FROM python:3.12-slim

# ps is needed by Nextflow to measure the resources used by the tasks
RUN apt-get update \
    && apt-get install -y --no-install-recommends procps \
    && rm -rf /var/lib/apt/lists/*

# Every version is fixed: AGFusion 1.5.0 can't read the Ensembl files with some other versions of
# its dependencies (e.g. datacache 1.1.5, as in its biocontainer)
COPY docker/requirements.txt /opt/agfusion/requirements.txt
RUN pip install --no-cache-dir --no-deps -r /opt/agfusion/requirements.txt && pip check

COPY scripts/agfusion_runner.py /usr/local/bin/agfusion_runner.py
RUN chmod 755 /usr/local/bin/agfusion_runner.py
