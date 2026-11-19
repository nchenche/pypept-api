
## Install openbabel 
```bash
# install openbabel dependencies
sudo apt install libopenbabel-dev swig python3-dev build-essential

#Create the directory the installer is looking for:
#The installer wants /usr/local/include/openbabel3. Let's create that path and link your system files into it:
sudo mkdir -p /usr/local/include/openbabel3
sudo ln -s /usr/include/openbabel3/openbabel /usr/local/include/openbabel3/openbabel
```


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

## Running the Celery worker

Run the Celery worker in a separate terminal (Redis must be running):

```bash
export REDIS_URL=redis://localhost:6379/0
celery -A app.tasks.celery_app.celery_app worker -l INFO --concurrency=1
```

Notes:
- For reliable immediate cancellation (`revoke(terminate=True)`), the worker must use the default **prefork** pool (avoid gevent/eventlet).
- Keep `--concurrency` low initially: RDKit conformer generation is CPU/RAM heavy.


## Dev loop (Redis + API + worker)

1) Start Redis:

```bash
docker run -d --name pypept-redis -p 6379:6379 redis:7-alpine
export REDIS_URL=redis://localhost:6379/0
```

2) Start the API:

```bash
export FLASK_ENV=dev
python wsgi.py --host 0.0.0.0 --port 5000 --verbose
```

3) Start the Celery worker (new terminal):

```bash
export REDIS_URL=redis://localhost:6379/0
celery -A app.tasks.celery_app.celery_app worker -l INFO --concurrency=1
```

3.1) To Run Celery Beat
Start the beat scheduler alongside your worker:
```bash
# Worker (handles conformer jobs + cleanup tasks)
celery -A app.tasks.celery_app.celery_app worker -l INFO

# Beat (triggers periodic tasks)
celery -A app.tasks.celery_app.celery_app beat -l INFO
```

Or combined:
```bash
celery -A app.tasks.celery_app.celery_app worker --beat -l INFO
```


## GeoLite2 — IP geolocation for analytics

The analytics system uses [MaxMind GeoLite2](https://dev.maxmind.com/geoip/geolite2-free-geolocation-data) to resolve client IPs to country/city. The database is a local `.mmdb` file — lookups are sub-millisecond with no external API calls at runtime.

### 1. Get credentials

1. Create a free account at https://www.maxmind.com/en/geolite2/signup
2. Log in → **My Account** → **Manage License Keys** → **Generate New License Key**
3. Note your **Account ID** (visible on the account page) and **License Key**

### 2. Configure

Add to your `.env`:

```bash
MAXMIND_ACCOUNT_ID=123456
MAXMIND_LICENSE_KEY=your_license_key
```

Optional — override the default database path (`data/GeoLite2-City.mmdb`):

```bash
GEOIP_DB_PATH=/path/to/GeoLite2-City.mmdb
```

### 3. Initial download

**Option A** — trigger the Celery task (requires a running worker):

```bash
celery -A app.tasks.celery_app.celery_app call analytics.geoip_update
```

**Option B** — download manually:

```bash
cd data/
curl -u "YOUR_ACCOUNT_ID:YOUR_LICENSE_KEY" \
  -o GeoLite2-City.tar.gz \
  "https://download.maxmind.com/geoip/databases/GeoLite2-City/download?suffix=tar.gz"
tar xzf GeoLite2-City.tar.gz
mv GeoLite2-City_*/GeoLite2-City.mmdb .
rm -rf GeoLite2-City_* GeoLite2-City.tar.gz
```

### 4. Automatic updates

When Celery beat is running and credentials are set, the database is **automatically refreshed every two weeks** (1st and 15th of each month at 03:00 UTC) via the `analytics.geoip_update` task.

The update is atomic (write to temp file → `os.replace`) and the in-memory reader is hot-reloaded — no process restart needed.

### 5. Without GeoLite2

If the `.mmdb` file is absent or credentials are not set, the analytics system still works — events are stored without geographic data and a warning is logged once. You can add the database at any time; new events will include geo data immediately.

> **Note**: `*.mmdb` is gitignored. The database file is not committed to the repository.


## How async conformer jobs work (Celery + MongoDB)

The conformer generation endpoint is asynchronous: the HTTP request enqueues work and returns immediately with a `job_id`. Your client (React/Vite) polls Mongo-backed status endpoints until completion.

### Components

- **HTTP API**: Core endpoints live under `/api/core` in [app/api/pypept.py](app/api/pypept.py).
- **Celery**: Task app is created/configured in [app/tasks/celery_app.py](app/tasks/celery_app.py) and initialized from the Flask factory in [app/__init__.py](app/__init__.py).
- **Worker task**: The conformer job task is [app/tasks/conformer_tasks.py](app/tasks/conformer_tasks.py).
- **Mongo job storage**: Job documents are stored in the `conformer_jobs` collection via [app/services/conformer_jobs_service.py](app/services/conformer_jobs_service.py).

### Request/processing flow

1) **Client submits a job**
	- `POST /api/core/molecules/generate_conformer` (or `/generate_3d_from_template`)
	- Optional `embedding_options` (see `GET /api/core/molecules/embedding_options/schema`); the legacy `embed_params` is still accepted. Invalid options are rejected with `400` and `data.errors = [{path, message}]` before any job is created. Requests without options use the defaults.
	- Template jobs (`/generate_3d_from_template`) run the **local rebuild** by default: unchanged residues keep their template coordinates and only the edited residues (± `template.flank_size` neighbours) are re-embedded and grafted. Send `embedding_options.template.template_mode = "global_restrained"` for the former whole-molecule embedding restrained to the template backbone. `GET .../embedding_options/schema` returns the default mode per endpoint in `endpoint_modes`.
	- Server creates a Mongo `conformer_jobs` document with state `queued` and enqueues a Celery task.
	- Response is `202 Accepted` with `{job_id, status_url, cancel_url}`.

2) **Worker runs the task**
	- Celery worker consumes the task `pypept.conformer.generate`.
	- The task calls `pypept_service.generate_conformer(...)` and periodically updates the Mongo job doc:
	  - `state`: `running` → `success`/`failed` (or `canceled` if you cancel)
	  - `progress`: phase + message (and embedding attempt progress)
	  - `result_ref`: stores output metadata (currently: RDKit props dict)
	  - `embedding_options`: options actually used (mode, values, source of each value, fingerprint)
	  - `embed_log_summary`: embedding calls, failure counts by cause, hints, outcome
	- Every RDKit embedding call is also recorded in the `conformer_job_logs` collection (one document per job).

3) **Client polls status**
	- `GET /api/core/molecules/conformer_jobs/<job_id>` returns the job state/progress/result.
	- `GET /api/core/molecules/conformer_jobs/<job_id>/embed_log?since_seq=<n>` returns the embedding log (new entries only with `since_seq`); add `download=1` to get it as a JSON file.

4) **Client lists jobs (owner/anonymous)**
	- `GET /api/core/molecules/conformer_jobs?owner_id=<...>&limit=50&before=<ISO>`
	- or `GET /api/core/molecules/conformer_jobs?scope=anonymous`

5) **Cancellation (immediate termination)**
	- `POST /api/core/molecules/conformer_jobs/<job_id>/cancel`
	- Server marks the job as `canceled` in Mongo and calls Celery `revoke(terminate=True)`.
	- This relies on Celery prefork workers to actually terminate the running child process.

### API examples (curl + HTTPie)

Set a base URL once:

```bash
export API=http://localhost:5000
```

#### 1) Start a conformer job

curl:

```bash
curl -sS -X POST "$API/api/core/molecules/generate_conformer?db_name=pepedit" \
	-H 'Content-Type: application/json' \
	-d '{
		"biln": "A-A-dI-A-A.A-C",
		"ss_constraints": ["-----", "HH"],
		"embed_params": {"use_random_coords": true, "timeout": 50},
		"owner_id": "optional-owner-id"
	}'
```

HTTPie:

```bash
http POST :5000/api/core/molecules/generate_conformer db_name==pepedit \
	biln="A-A-dI-A-A.A-C" \
	ss_constraints:='["-----","HH"]' \
	embed_params:='{"use_random_coords":true,"timeout":50}' \
	owner_id="optional-owner-id"
```

You’ll get `202` and a JSON body containing `data.job_id`, `data.status_url`, `data.cancel_url`.

#### 2) Poll job status

curl:

```bash
JOB_ID="<paste-job-id-here>"
curl -sS "$API/api/core/molecules/conformer_jobs/$JOB_ID?db_name=pepedit"
```

HTTPie:

```bash
http :5000/api/core/molecules/conformer_jobs/$JOB_ID db_name==pepedit
```

Typical status payloads (examples):

Queued:

```json
{
	"status": "success",
	"data": {
		"job_id": "7b3c...",
		"state": "queued",
		"progress": null,
		"result_ref": null,
		"error": null
	},
	"meta": {"timestamp": "2025-12-25T12:00:00Z"}
}
```

Running (progress updates during embedding attempts):

```json
{
	"status": "success",
	"data": {
		"job_id": "7b3c...",
		"state": "running",
		"progress": {
			"stage": "embedding",
			"message": "Embedding (12/75, ratio=0.8, seed=123456)",
			"raw": {"stage": "embedding", "current": 12, "total": 75, "mapping_ratio": 0.8, "seed": 123456}
		},
		"result_ref": null,
		"error": null
	},
	"meta": {"timestamp": "2025-12-25T12:00:10Z"}
}
```

Success (result available):

Molecular file properties (including `SDF2` and `SDF3D`) preserve their original
whitespace. An unnamed molecule has an empty first molfile header line, so its
SDF string starts with `\n`. Do not trim these strings before saving or parsing
them; doing so shifts the required header lines.

```json
{
	"status": "success",
	"data": {
		"job_id": "7b3c...",
		"state": "success",
		"progress": {"stage": "success", "message": "Done"},
		"result_ref": {
			"properties": {
				"BILN": "A-A-dI-A-A.A-C",
				"SMILES": "...",
				"PDB": "...",
				"SDF": "..."
			}
		},
		"error": null
	},
	"meta": {"timestamp": "2025-12-25T12:01:00Z"}
}
```

Failed:

```json
{
	"status": "success",
	"data": {
		"job_id": "7b3c...",
		"state": "failed",
		"progress": {"stage": "failed", "message": "Unhandled exception"},
		"result_ref": null,
		"error": {"type": "ConformerGenerationError", "message": "Embedding failed"}
	},
	"meta": {"timestamp": "2025-12-25T12:01:00Z"}
}
```

#### 3) List jobs

Anonymous jobs:

```bash
curl -sS "$API/api/core/molecules/conformer_jobs?db_name=pepedit&scope=anonymous&limit=50"
```

Owner jobs:

```bash
OWNER_ID="<your-owner-id>"
curl -sS "$API/api/core/molecules/conformer_jobs?db_name=pepedit&owner_id=$OWNER_ID&limit=50"
```

Pagination (use the returned `data.next.before`):

```bash
BEFORE="2025-12-25T10:00:00Z"
curl -sS "$API/api/core/molecules/conformer_jobs?db_name=pepedit&owner_id=$OWNER_ID&limit=50&before=$BEFORE"
```

HTTPie equivalents:

```bash
http :5000/api/core/molecules/conformer_jobs db_name==pepedit scope==anonymous limit==50
http :5000/api/core/molecules/conformer_jobs db_name==pepedit owner_id==$OWNER_ID limit==50
http :5000/api/core/molecules/conformer_jobs db_name==pepedit owner_id==$OWNER_ID limit==50 before==$BEFORE
```

#### 4) Cancel a running job (immediate termination)

curl:

```bash
curl -sS -X POST "$API/api/core/molecules/conformer_jobs/$JOB_ID/cancel?db_name=pepedit"
```

HTTPie:

```bash
http POST :5000/api/core/molecules/conformer_jobs/$JOB_ID/cancel db_name==pepedit
```


## Prod server update: Core Procedure

1. Sync Code: Pull your latest changes (e.g., `git pull`).

2. Reload Systemd: Run `sudo systemctl daemon-reload`. This is only strictly required if you edited the .service file itself, but it’s a safe "habit" to ensure the system is in sync.

3. Restart Services: Run `sudo systemctl restart <service_name>`. This kills the old process and starts a new one with your updated code.

```bash
# If you modified any files in /etc/systemd/system/ (like pypeptapi.service or pypept-celery.service), notify the system:
sudo systemctl daemon-reload

# To restart the redis database (Redis):
sudo systemctl restart pypept-redis

# To restart the background workers (Celery):
sudo systemctl restart pypept-celery

# To restart the API (Gunicorn):
sudo systemctl restart pypeptapi

# Check if services are active
sudo systemctl status pypeptapi pypept-celery

# One-liner
sudo systemctl daemon-reload && sudo systemctl restart pypept-redis pypept-celery pypeptapi 


# Monitor live logs for errors
journalctl -u pypeptapi -u pypept-celery -u pypept-redis.service -f
```