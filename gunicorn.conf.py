bind = "0.0.0.0:5000"
workers = 8
worker_class = "sync"        # explicit
timeout = 600                # allow heavy jobs
graceful_timeout = 90
keepalive = 5

max_requests = 1000
max_requests_jitter = 100

# --- logging ---
accesslog = "/home/chevrollier/pepedit/pypept-api/logs/gunicorn-access.log"
errorlog  = "/home/chevrollier/pepedit/pypept-api/logs/gunicorn-error.log"
import os


def _gunicorn_loglevel() -> str:
	# Shared with the app:
	# - PYPEPT_LOG_LEVEL=INFO|DEBUG|... (preferred)
	# - PYPEPT_VERBOSE=1 -> debug
	level = os.getenv("PYPEPT_LOG_LEVEL")
	if level:
		return level.strip().lower()
	verbose = os.getenv("PYPEPT_VERBOSE", "").strip().lower()
	if verbose in {"1", "true", "yes", "y", "on"}:
		return "debug"
	return "info"


loglevel = _gunicorn_loglevel()  # debug, info, warning, error, critical