# Compare using one immutable image ID. Optionally pin BASE to a registry digest.
ARG BASE=debian:bookworm-slim
FROM ${BASE}
RUN apt-get update \
    && apt-get install -y --no-install-recommends ca-certificates git python3 tcsh time \
       r-base-dev r-cran-jsonlite r-cran-digest r-cran-filelock r-cran-stringi \
       r-cran-yaml r-cran-xml2 r-cran-dbi r-cran-rsqlite \
    && rm -rf /var/lib/apt/lists/*
ENV LANG=C.UTF-8 LC_ALL=C.UTF-8
