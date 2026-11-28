FROM mambaorg/micromamba:2.0

COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml /tmp/environment.yml
RUN micromamba install -y -n base -f /tmp/environment.yml && \
    micromamba clean --all --yes

WORKDIR /app
COPY --chown=$MAMBA_USER:$MAMBA_USER . /app

ENV PYTHONUNBUFFERED=1
CMD ["pytest", "-q", "-p", "no:cacheprovider"]
