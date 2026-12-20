# Copyright (c) 2012-2026, QORE Lab, Imperial College London
# All rights reserved.
#
# A stock R for testing the package against something other than this box.
#
# THE TAG IS PINNED AND MUST STAY PINNED. rocker/r-base tracks Debian testing,
# so `:latest` moves both R and libstdc++ underneath the tree with nothing in
# the repository recording that it moved, and a prebuilt libline_capi built on a
# 22.04 host then fails to load inside it with a GLIBCXX version message that
# reads as a packaging bug.
FROM rocker/r-base:4.4.2

# cmake and a compiler are here for the from-source fallback, which is the path
# a user without a prebuilt library takes. They are NOT needed for the R-only
# half of the suite.
RUN apt-get update && apt-get install -y --no-install-recommends \
        build-essential cmake pkg-config libboost-dev \
        liblapack-dev libblas-dev ca-certificates libuv1-dev \
    && rm -rf /var/lib/apt/lists/*

# libuv1-dev is for `fs`, which testthat reaches through pkgload: without it fs
# fails to configure (uv.h), and install.packages only WARNS when a package
# fails, so the image used to build with no testthat in it and every run then
# refused the container's R as unusable. The second line turns any missing
# package into a failed build instead.
RUN Rscript -e 'install.packages(c("R6","jsonlite","testthat","pkgload","knitr","rmarkdown","BH"), repos="https://cloud.r-project.org")' \
 && Rscript -e 'p <- c("R6","jsonlite","testthat","pkgload","knitr","rmarkdown","BH"); m <- p[!vapply(p, requireNamespace, NA, quietly = TRUE)]; if (length(m)) stop("not installed: ", paste(m, collapse = ", "))'

WORKDIR /work
CMD ["/work/run-tests.sh", "--no-check"]
