FROM python:3.12-slim

LABEL org.opencontainers.image.title="protein-pair-compare" \
      org.opencontainers.image.description="Reproducible core CLI container (sequence, TM-align, 0p C-alpha, conformal CPR, reports; no PyTorch)." \
      org.opencontainers.image.source="https://github.com/KarelBerka/protein-pair-compare" \
      org.opencontainers.image.licenses="MIT"

WORKDIR /app

COPY pyproject.toml README.md LICENSE ./
COPY src/ ./src/

RUN pip install --no-cache-dir --upgrade pip \
    && pip install --no-cache-dir . \
    && useradd --create-home --shell /bin/bash ppc \
    && chown -R ppc:ppc /app

USER ppc
WORKDIR /data

ENTRYPOINT ["protein-pair-compare"]
CMD ["--help"]
