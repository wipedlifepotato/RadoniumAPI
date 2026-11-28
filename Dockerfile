FROM python:3.13-slim

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1

WORKDIR /app

# reqs.txt is the project's dependency file; SQLAlchemy and numpy are imported
# by the application but are missing from that file.
COPY reqs.txt ./
RUN pip install --no-cache-dir -r reqs.txt SQLAlchemy numpy

COPY . .

EXPOSE 1235

CMD ["python3", "main.py", "--host", "0.0.0.0", "--port", "1235"]
