# Running the DeepSpec/MAST ETC with Docker

The container serves the same Dash app as `python app.py`, on port **8091**.
The application source code is unchanged, and running it directly with Python
still works as before.

## Requirements

- Docker with the Compose plugin
- Internet access while building (Python base image and packages)
- Viewers' browsers load the Bootstrap stylesheet from a public CDN (as before)

## Build and run

From the repository root:

```bash
docker compose up -d --build
```

Then open `http://localhost:8091/`.

## Daily operations

| Task | Command |
|------|---------|
| Status and health | `docker compose ps` |
| Follow logs | `docker compose logs -f` |
| Restart | `docker compose restart` |
| Stop and remove | `docker compose down` |
| Deploy new code | `git pull && docker compose up -d --build` |

The container restarts automatically after a crash or a reboot (provided the
Docker service starts at boot), unless it was stopped manually.

The code and data files are copied into the image, so **any change requires a
rebuild** (`docker compose up -d --build`).

## Files

| File | Purpose |
|------|---------|
| `Dockerfile` | Image definition |
| `docker-compose.yml` | Port, restart policy, log rotation |
| `requirements.txt` | Pinned Python package versions |
| `wsgi.py` | Entry point used by the production web server (gunicorn) |
| `.dockerignore` | Files left out of the image |

## How it differs from `python app.py`

- **Web server:** gunicorn instead of the built-in development server. Dash
  debug mode is therefore off: no debug toolbar in the page, no auto-reload, and
  no interactive debugger exposed to the network. Error details appear in
  `docker compose logs`.
- **Server mode:** the image sets `IS_AWS=1`, the app's existing switch for
  server deployments. On Linux, the output path that `app.py` selects in this
  mode resolves to `/app/d:/soc/temp/deep-spec-etc/output.txt` inside the
  container. It is a temporary file; users receive it as a browser download.
- **One worker process:** do not raise `--workers` and do not run several
  replicas behind a load balancer. The app keeps the last calculation in memory,
  and "Save Output As" reads it in a later request.

## Behind a reverse proxy or load balancer

- Forward HTTP to port `8091`.
- Health check: `GET /` on the same port, expecting status 200.
- "Spectra per hour" takes tens of seconds, so keep the proxy timeout at 60
  seconds or more.

## Quick check after deployment

1. `docker compose ps` shows `healthy`.
2. The page loads and shows a plot.
3. Choose each calculation type and press **Refresh Plot**.
4. Press **Save Output As** and confirm that a text file downloads.

The log line `Error computing saturation info: ...` is expected for the
"Limiting magnitude" and "Spectra per hour" calculations, which produce no pixel
counts.

## Updating packages

Change the versions in `requirements.txt`, rebuild, and run the quick check.
`app.py` and the calculation code use APIs removed in newer major versions (for
example `app.run_server` in Dash and `np.trapz` in NumPy), so do not upgrade
without testing.
