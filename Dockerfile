# Build stage: create the conda environment and strip what is not needed at runtime
FROM condaforge/miniforge3:latest AS build

COPY environment.yml /tmp/environment.yml

RUN mamba env create -f /tmp/environment.yml -p /opt/env \
    && mamba clean -afy \
    && find /opt/env -type f -name '*.a' -delete

# Runtime stage: slim base with only the environment copied over (no conda, no package cache)
FROM debian:bookworm-slim

# procps provides `ps`, which Nextflow uses to collect task metrics
RUN apt-get update \
    && apt-get install -y --no-install-recommends procps \
    && rm -rf /var/lib/apt/lists/*

COPY --from=build /opt/env /opt/env
COPY bin/ /opt/bdbv-pipeline/bin/

# bin/ is copied for standalone use (call scripts by full path). It is deliberately not on PATH:
# Nextflow supplies the project's own bin/, which must not be shadowed by this copy.
ENV PATH=/opt/env/bin:$PATH

ENV MPLCONFIGDIR="."

# On Apple Silicon this image runs under Rosetta (see container_platform in nextflow.config). Rosetta only
# shows AVX/AVX2 to the programs inside when this is set; without it IQ-TREE falls back to its much slower
# SSE kernel. Docker Desktop already shows AVX2 without it. Ignored on machines that do not use Rosetta.
ENV ROSETTA_ADVERTISE_AVX=1

# How long (ms) IQ-TREE's OpenMP threads keep spinning after a parallel section before sleeping. 200 is the
# runtime's default; it is set here so the value is explicit and easy to change.
ENV KMP_BLOCKTIME=200

CMD ["/bin/bash"]
