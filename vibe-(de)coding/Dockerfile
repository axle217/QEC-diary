FROM python:3.12-slim
RUN apt-get update && apt-get install -y --no-install-recommends \
        build-essential cmake git pkg-config \
    && rm -rf /var/lib/apt/lists/*
COPY requirements.lock /tmp/requirements.lock
RUN pip install --no-cache-dir --root-user-action=ignore -r /tmp/requirements.lock
ENV PYTHONPATH=/work/src \
    MPLCONFIGDIR=/tmp/mpl \
    HOME=/tmp \
    PYTHONDONTWRITEBYTECODE=1
WORKDIR /work
