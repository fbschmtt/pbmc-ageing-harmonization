ARG PYTHON_BASE_IMAGE=pbmc-ageing-python:latest
FROM ${PYTHON_BASE_IMAGE}

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1

WORKDIR /work

RUN apt-get update \
    && apt-get install -y --no-install-recommends git make \
    && rm -rf /var/lib/apt/lists/*

COPY requirements.lock requirements.dev.lock ./
RUN python -m pip install --no-cache-dir -r requirements.dev.lock

CMD ["python", "--version"]
