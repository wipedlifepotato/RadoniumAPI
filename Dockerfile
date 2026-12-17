FROM python:3.13-slim

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1

WORKDIR /app

# reqs.txt is the project's dependency file; SQLAlchemy and numpy are imported
# by the application but are missing from that file.
# OSRA is used for optional local image->SMILES recognition (no ML/DL).
RUN apt-get update && apt-get install -y --no-install-recommends \
    osra \
  && rm -rf /var/lib/apt/lists/*

COPY reqs.txt ./
RUN pip install --no-cache-dir -r reqs.txt SQLAlchemy numpy python-multipart

COPY . .

EXPOSE 1235

CMD ["python3", "main.py", "--host", "0.0.0.0", "--port", "1235"]
