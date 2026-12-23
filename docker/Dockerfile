FROM condaforge/mambaforge:latest

# Clone the repository, at a fixed commit so that the image can be rebuilt with the same version
ARG FUSILLI_COMMIT=e8b2ddcd94ea7b5409cf7a97599c01685904d642
RUN git clone https://github.com/jwanglab/fusilli.git /opt/fusilli \
    && git -C /opt/fusilli checkout --quiet ${FUSILLI_COMMIT}

# Install dependencies into base environment
RUN pip install --ignore-installed -r /opt/fusilli/requirements.txt

WORKDIR /opt/fusilli
