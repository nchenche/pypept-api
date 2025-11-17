bind = "0.0.0.0:5000"
workers = 4
timeout = 120
keepalive = 2
max_requests = 1000
max_requests_jitter = 100

# --- logging ---
accesslog = "/home/chevrollier/pepedit/pypept-api/logs/gunicorn-access.log"
errorlog  = "/home/chevrollier/pepedit/pypept-api/logs/gunicorn-error.log"
loglevel  = "debug"  # debug, info, warning, error, critical