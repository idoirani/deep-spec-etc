FROM python:3.11-slim

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    MPLBACKEND=Agg \
    MPLCONFIGDIR=/tmp/matplotlib \
    IS_AWS=1

# The app loads its data files using relative paths, so it must run from here.
WORKDIR /app

COPY requirements.txt .
RUN pip install --no-cache-dir --disable-pip-version-check -r requirements.txt

COPY . .

# With IS_AWS=1 the app writes "Save Output As" files to
# "d:/soc/temp/deep-spec-etc/output.txt". On Linux this is a path relative to
# /app, so create it and make it the only directory the app user can write to.
RUN useradd --system --uid 10001 --no-create-home app \
    && mkdir -p "/app/d:/soc/temp/deep-spec-etc" \
    && chown -R app "/app/d:"

USER app

EXPOSE 8091

HEALTHCHECK --interval=30s --timeout=5s --start-period=30s --retries=3 \
    CMD ["python", "-c", "import urllib.request; urllib.request.urlopen('http://127.0.0.1:8091/', timeout=4)"]

# Keep exactly ONE worker process: the app stores the last calculation in module
# globals (parameters.py), which "Save Output As" reads in a later request.
CMD ["gunicorn", "--bind", "0.0.0.0:8091", "--workers", "1", "--threads", "8", \
     "--timeout", "300", "--access-logfile", "-", "wsgi:server"]
