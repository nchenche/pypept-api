```bash
# Development installation
pip install -e .

# With development dependencies
pip install -e ".[dev]"

# With test dependencies only
pip install -e ".[test]"

#For production deployment
pip install -e ".[prod]"

#For development with production tools
pip install -e ".[dev,prod]"

#All dependencies at once
pip install -e ".[dev,test,prod]"
```

```bash
# Format code
black app/

# Sort imports
isort app/

# Run tests
pytest

# Type checking
mypy app/
```


```bash
#Running with Gunicorn

#Basic usage:
gunicorn --bind 0.0.0.0:8000 wsgi:app

#With more production-ready settings:
gunicorn --bind 0.0.0.0:8000 --workers 4 --timeout 120 wsgi:app

#You can also create a 'gunicorn.conf.py' configuration file:
bind = "0.0.0.0:8000"
workers = 4
timeout = 120
keepalive = 2
max_requests = 1000
max_requests_jitter = 100

#Then run:
gunicorn -c gunicorn.conf.py wsgi:application

```

## Redis (Docker) for background jobs

Slice 1 introduces Celery/Redis plumbing for upcoming async conformer jobs.

Start a local Redis with Docker:

```bash
docker run -d --name pypept-redis -p 6379:6379 redis:7-alpine
```

Environment variables:

```bash
export REDIS_URL=redis://localhost:6379/0

# Optional (defaults to REDIS_URL)
export CELERY_BROKER_URL=$REDIS_URL
export CELERY_RESULT_BACKEND=$REDIS_URL
```
