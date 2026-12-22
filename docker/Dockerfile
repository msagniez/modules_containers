FROM rocker/r-ver:4.4.2

RUN apt-get update && apt-get install -y --no-install-recommends \
    libcurl4-openssl-dev \
    libssl-dev \
    libxml2-dev \
    libglpk-dev \
    && rm -rf /var/lib/apt/lists/*

# Uses the image's default repo (Posit Package Manager binaries pinned to this R release).
# Each step checks that its packages actually installed: install.packages() only warns on failure.
RUN Rscript -e "install.packages(c('remotes', 'BiocManager')); \
    stopifnot(all(sapply(c('remotes', 'BiocManager'), requireNamespace)))"
RUN Rscript -e "BiocManager::install('singscore', update = FALSE, ask = FALSE); \
    stopifnot(requireNamespace('singscore'))"

# Install ALLCatchR packages from GitHub (CRAN dependencies such as caret, ranger, glmnet are pulled automatically)
RUN Rscript -e "remotes::install_github(c('ThomasBeder/ALLCatchR', 'ThomasBeder/ALLCatchR2', 'ThomasBeder/ALLCatchR_bcrabl1'), upgrade = 'never'); \
    stopifnot(all(sapply(c('ALLCatchR', 'ALLCatchR2', 'ALLCatchRbcrabl1'), requireNamespace)))"

# Copy the prediction script into the container
COPY scripts/ALLcatchR_predict.R /opt/scripts/ALLcatchR_predict.R
RUN chmod +x /opt/scripts/ALLcatchR_predict.R

# Set the working directory
WORKDIR /opt
