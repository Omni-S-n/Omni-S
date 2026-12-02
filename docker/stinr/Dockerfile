FROM pytorch/pytorch:2.5.1-cuda12.4-cudnn9-runtime

LABEL org.opencontainers.image.title="omni-s/stinr" \
      org.opencontainers.image.version="0.1.0" \
      org.opencontainers.image.description="Omni-S STINR spatial transcriptomics runtime image" \
      org.opencontainers.image.source="https://github.com/Omni-S-n/Omni-S"

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    MPLCONFIGDIR=/tmp/matplotlib

RUN apt-get update \
    && apt-get install -y --no-install-recommends libgomp1 \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /workspace

COPY components/algorithms/stinr/requirements.txt /tmp/requirements.txt

RUN pip install --no-cache-dir -r /tmp/requirements.txt matplotlib \
    && rm -f /tmp/requirements.txt

CMD ["python", "--version"]
