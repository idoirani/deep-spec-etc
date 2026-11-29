"""
Production WSGI entry point (used by gunicorn inside the Docker image).

Running `python app.py` still works as before; this module only exposes the
Flask server behind the Dash app, so that the Werkzeug development server and
its interactive debugger are not exposed to the network.
"""

from app import app

server = app.server
