FROM rocker/tidyverse:4.4

# Install dependencies first so changes to screenproject do not invalidate this layer.
COPY install_r_packages.R /tmp/install_r_packages.R
RUN Rscript /tmp/install_r_packages.R \
    && rm /tmp/install_r_packages.R

# Build a fresh source archive whenever the package source changes, then install it
# into R's default site library so it is available to container users.
COPY screenproject/ /tmp/screenproject-build/screenproject/
RUN cd /tmp/screenproject-build \
    && R CMD build screenproject \
    && R CMD INSTALL screenproject_*.tar.gz \
    && Rscript -e 'library(screenproject)' \
    && rm -rf /tmp/screenproject-build
