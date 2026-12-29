FROM rocker/r-ver:4.5.0



RUN apt-get update && apt-get install -y \
    cmake \
    libcurl4-gnutls-dev \
    libssl-dev \
    libxml2-dev \
    libgit2-dev \
    libfontconfig1-dev \
    libfreetype6-dev \
    libpng-dev \
    libtiff5-dev \
    libjpeg-dev \
    libharfbuzz-dev \
    libfribidi-dev \
    libwebp-dev \
    libglpk-dev \
    pandoc \
    pkg-config \
    wget \
    && rm -rf /var/lib/apt/lists/*


WORKDIR /opt/models/
RUN wget -O createdModelsMajority.rds "https://zenodo.org/records/14167359/files/createdModelsMajority.rds?download=1"
RUN wget -O createdModelsMinority.rds "https://zenodo.org/records/14167359/files/createdModelsMinority.rds?download=1"

WORKDIR /opt

# Install R packages layer by layer to respect dependency order.
# CRAN packages come from the dated repository set in the base image (2025-06-12), so that a rebuild gives the
# same versions: do not set repos to the current CRAN, whose packages may need other system libraries
RUN Rscript -e "install.packages(c('tidyverse', 'remotes', 'BiocManager'))"
RUN Rscript -e "BiocManager::install(version = '3.22', update = FALSE, ask = FALSE)"
RUN Rscript -e "BiocManager::install('impute', update = FALSE, ask = FALSE)"
# MnM 1.2.1
RUN Rscript -e "remotes::install_github('princessmaximacenter/MnM@85fa08243cd2f164db2e82c57ae03f47bd2258cb', dependencies = TRUE, upgrade = 'never')"

# R only gives a warning when a package can't be installed: stop the build here instead
RUN Rscript -e "library(tidyverse); library(MnM); library(impute)"

# Copy the prediction script into the container
COPY scripts/MnM_predict.R /opt/scripts/MnM_predict.R
RUN chmod +x /opt/scripts/MnM_predict.R

# Set the working directory
WORKDIR /opt
