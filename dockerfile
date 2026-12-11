FROM rocker/r-ver:4.6.1

# rocker/r-ver points CRAN at Posit Package Manager, so pak pulls prebuilt
# Linux binaries and installs only the system libraries those packages need.
ENV PKG_SYSREQS=true \
    MAKEFLAGS="-j4"

# Install utanos as described in the README (plus doMC, which utanos calls
# for parallel signature/HRD functions), then clear all caches in the same
# layer so they don't end up in the image.
RUN Rscript -e 'install.packages("pak", repos = sprintf("https://r-lib.github.io/p/pak/stable/%s/%s/%s", .Platform$pkgType, R.Version()$os, R.Version()$arch))' \
 && Rscript -e 'pak::pkg_install(c("stephenturner/annotables", "hrbrmstr/ggalt", "Huntsmanlab/utanos", "doMC"), upgrade = FALSE)' \
 && Rscript -e 'library(utanos)' \
 && Rscript -e 'pak::cache_clean(); pak::meta_clean(force = TRUE)' \
 && Rscript -e 'remove.packages("pak")' \
 && apt-get clean \
 && rm -rf /var/lib/apt/lists/* /tmp/* /root/.cache

WORKDIR /work
CMD ["R"]
