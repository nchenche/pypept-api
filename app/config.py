from dotenv import load_dotenv
load_dotenv()
from pathlib import Path
import os


ROOT_PATH =  Path(__file__).parent.parent
APP_PATH = ROOT_PATH / 'app'
STATIC_PATH = APP_PATH / 'static'
# Default data dir: project_root / "data"
DATA_ROOT = Path(os.getenv("DATA_ROOT", ROOT_PATH / "data"))


def _get_env_bool(name: str, default: bool = False) -> bool:
    value = os.getenv(name)
    if value is None:
        return default
    try:
        v = str(value).strip().lower()
        if v in {"1", "true", "yes", "y", "on"}:
            return True
        if v in {"0", "false", "no", "n", "off"}:
            return False
        return default
    except Exception:
        return default


def _normalize_log_level(level: str) -> str:
    level = (level or "").strip().upper()
    if level in {"CRITICAL", "ERROR", "WARNING", "INFO", "DEBUG"}:
        return level
    return "INFO"

class Config:
    SECRET_KEY = os.getenv('SECRET_KEY', 'my_secret_key')
    # Optional guard for public monomer administration endpoints.
    # If unset/empty, public update/delete remain unguarded (backwards compatible).
    PUBLIC_ADMIN_TOKEN = os.getenv("PUBLIC_ADMIN_TOKEN")
    DEBUG = False

    # Logging:
    # - Set `PYPEPT_LOG_LEVEL=INFO|DEBUG|...` to force a specific level
    # - Or set `PYPEPT_VERBOSE=1` to get DEBUG ("debug and more")
    _ENV_LOG_LEVEL = os.getenv("PYPEPT_LOG_LEVEL")
    LOG_LEVEL = (
        _normalize_log_level(_ENV_LOG_LEVEL)
        if _ENV_LOG_LEVEL
        else ("DEBUG" if _get_env_bool("PYPEPT_VERBOSE", False) else "INFO")
    )

    UPLOAD_FOLDER = DATA_ROOT / 'uploads'
    SCAFFOLD_FOLDER = DATA_ROOT / 'scaffold_files'
    EXPORT_FOLDER = DATA_ROOT / 'export' / "archives"
    TEMPLATES_FOLDER = STATIC_PATH / 'templates'

    ALLOWED_EXTENSIONS = [".pdb", "*"]
    MAX_CONTENT_LENGTH = 50 * 1024 * 1024  # maximum size a request body can have

    MAIL_DEFAULT_SENDER = "pep-edit@rpbs.univ-paris-diderot.fr" # "nicolas.chevrollier@inserm.fr"
    MAIL_SERVER = "get-away.rpbs.univ-paris-diderot.fr"
    MAIL_PORT = 25
    MAIL_USE_TLS = False
    MAIL_USE_SSL = False

    # Mail routing for generic contact / monomer submission.
    # Can be overridden via environment-specific config.
    MAIL_CONTACT_RECIPIENTS = ["nicolas.chevrollier@u-paris.fr", "pierre.tuffery@u-paris.fr"]
    MAIL_MONOMER_SUBMISSION_RECIPIENTS = MAIL_CONTACT_RECIPIENTS
    MAIL_MAX_SDF_BYTES = 2 * 1024 * 1024  # set to 2 MB

    # Contact form: optional override for recipient(s).  Accepts a
    # comma-separated string or list.  Falls back to MAIL_CONTACT_RECIPIENTS.
    CONTACT_RECIPIENT_EMAIL = os.getenv("CONTACT_RECIPIENT_EMAIL") or None

    # Contact form rate limits (per hour).
    CONTACT_RATE_SESSION_PER_HOUR = int(os.getenv("CONTACT_RATE_SESSION_PER_HOUR", "3"))
    CONTACT_RATE_IP_PER_HOUR = int(os.getenv("CONTACT_RATE_IP_PER_HOUR", "5"))

    # SDF validation endpoint: max payload size (bytes).
    MAX_VALIDATE_SDF_BYTES = int(
        os.getenv("MAX_VALIDATE_SDF_BYTES", 10 * 1024 * 1024)  # 10 MB default
    )

    CORS_KWARGS = {
        "resources": {r"/api/*": {"origins": ["http://localhost:5174"]}},
        "methods": ["GET", "POST", "PUT", "DELETE", "OPTIONS"],
        "allow_headers": ["Content-Type", "Authorization", "X-Admin-Token", "X-Session-Id"],
        "expose_headers": ["Content-Length", "X-Response-Time"],
        "supports_credentials": False,
        "max_age": 600,
    }

    # --- Celery / Redis (async jobs) ---
    # These are not used by the HTTP app directly yet (Slice 1), but they define
    # the default configuration for the upcoming background job system.
    REDIS_URL = os.getenv("REDIS_URL", "redis://localhost:6379/0")
    CELERY_BROKER_URL = os.getenv("CELERY_BROKER_URL", REDIS_URL)
    CELERY_RESULT_BACKEND = os.getenv("CELERY_RESULT_BACKEND", REDIS_URL)

    # Time limits (seconds). Use a hard limit for runaway jobs.
    CELERY_TASK_SOFT_TIME_LIMIT = int(os.getenv("CELERY_TASK_SOFT_TIME_LIMIT", "1800"))
    CELERY_TASK_TIME_LIMIT = int(os.getenv("CELERY_TASK_TIME_LIMIT", "2100"))

    # Reliability tuning. For CPU-bound RDKit work, keep prefetch low.
    CELERY_WORKER_PREFETCH_MULTIPLIER = int(
        os.getenv("CELERY_WORKER_PREFETCH_MULTIPLIER", "1")
    )
    CELERY_TASK_ACKS_LATE = _get_env_bool("CELERY_TASK_ACKS_LATE", True)
    CELERY_TASK_TRACK_STARTED = _get_env_bool("CELERY_TASK_TRACK_STARTED", True)

    # Testing/dev option: execute tasks inline in-process.
    CELERY_TASK_ALWAYS_EAGER = _get_env_bool("CELERY_TASK_ALWAYS_EAGER", False)
    CELERY_TASK_EAGER_PROPAGATES = _get_env_bool("CELERY_TASK_EAGER_PROPAGATES", False)

    # Mongo job retention (days) for conformer job documents.
    CONFORMER_JOBS_TTL_DAYS = int(os.getenv("CONFORMER_JOBS_TTL_DAYS", "30"))

    # Scaffold template retention (days). Should be >= CONFORMER_JOBS_TTL_DAYS
    # so templates remain available for job restoration.
    SCAFFOLD_TEMPLATES_TTL_DAYS = int(os.getenv("SCAFFOLD_TEMPLATES_TTL_DAYS", "30"))

    # Grace period (days) after user-initiated template deletion.
    # Templates are soft-deleted and remain recoverable during this period.
    SCAFFOLD_DELETED_GRACE_DAYS = int(os.getenv("SCAFFOLD_DELETED_GRACE_DAYS", "30"))

    # Session (owner_id) retention (days). Extended on each "touch".
    SESSION_TTL_DAYS = int(os.getenv("SESSION_TTL_DAYS", "30"))

    # --- Analytics ---
    ANALYTICS_TTL_DAYS = int(os.getenv("ANALYTICS_TTL_DAYS", "90"))
    ANALYTICS_COLLECTION = "analytics_events"
    ANALYTICS_ROLLUPS_COLLECTION = "analytics_rollups"
    GEOIP_DB_PATH = os.getenv(
        "GEOIP_DB_PATH", str(DATA_ROOT / "GeoLite2-City.mmdb")
    )
    # MaxMind credentials for automatic GeoLite2 database updates.
    # Obtain free credentials at https://www.maxmind.com/en/geolite2/signup
    MAXMIND_ACCOUNT_ID = os.getenv("MAXMIND_ACCOUNT_ID", "")
    MAXMIND_LICENSE_KEY = os.getenv("MAXMIND_LICENSE_KEY", "")

    # Celery result backend TTL (seconds). Aligned with CONFORMER_JOBS_TTL_DAYS
    # so Redis results don't outlive the Mongo job docs they relate to.
    CELERY_RESULT_EXPIRES = int(
        os.getenv("CELERY_RESULT_EXPIRES", str(CONFORMER_JOBS_TTL_DAYS * 86400))
    )


class DevelopmentConfig(Config):
    DEBUG = True
    MAIL_DEFAULT_SENDER = "pep-edit-dev@rpbs.univ-paris-diderot.fr"

class TestingConfig(Config):
    DEBUG = True
    TESTING = True
    PRESERVE_CONTEXT_ON_EXCEPTION = False

class ProductionConfig(Config):
    DEBUG = False
    CORS_KWARGS = {
        "resources": {r"/api/*": {"origins": ["http://172.27.7.106:4173"]}},
        "origins": ["*"],
        "methods": ["GET", "POST", "PUT", "DELETE", "OPTIONS"],
        "allow_headers": ["Content-Type", "Authorization", "X-Admin-Token", "X-Session-Id"],
        "expose_headers": ["Content-Length", "X-Response-Time"],
        "supports_credentials": False,
        "max_age": 600,
    }


config_by_name = dict(
    dev=DevelopmentConfig,
    test=TestingConfig,
    production=ProductionConfig
)
