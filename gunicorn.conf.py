bind = "0.0.0.0:5000"
workers = 4
worker_class = "sync"        # explicit
timeout = 600                # allow heavy jobs
graceful_timeout = 90
keepalive = 5

max_requests = 1000
max_requests_jitter = 100

# --- logging ---
accesslog = "/home/chevrollier/pepedit/pypept-api/logs/gunicorn-access.log"
errorlog  = "/home/chevrollier/pepedit/pypept-api/logs/gunicorn-error.log"
loglevel  = "debug"  # debug, info, warning, error, critical