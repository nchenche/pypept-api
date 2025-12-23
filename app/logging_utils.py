import logging
import os
from typing import Optional


def _normalize_log_level(level: Optional[str]) -> str:
    level = (level or "").strip().upper()
    if level in {"CRITICAL", "ERROR", "WARNING", "INFO", "DEBUG"}:
        return level
    return "INFO"


def configure_logging(level: Optional[str] = None) -> None:
    """Configure Python logging globally.

    - `level` overrides env/config.
    - Otherwise uses `PYPEPT_LOG_LEVEL`.

    This is intentionally lightweight and safe to call multiple times.
    """

    level_name = _normalize_log_level(level or os.getenv("PYPEPT_LOG_LEVEL"))
    numeric_level = getattr(logging, level_name, logging.INFO)

    root = logging.getLogger()

    # If basicConfig already ran (handlers exist), don't duplicate handlers.
    if not root.handlers:
        logging.basicConfig(
            level=numeric_level,
            format="%(asctime)s %(levelname)s %(name)s: %(message)s",
        )
    else:
        root.setLevel(numeric_level)

    # Keep app + dependency loggers consistent.
    logging.getLogger("app").setLevel(numeric_level)
    logging.getLogger("pypeptdb").setLevel(numeric_level)
    # Gunicorn loggers (when running under gunicorn).
    logging.getLogger("gunicorn.error").setLevel(numeric_level)
    logging.getLogger("gunicorn.access").setLevel(numeric_level)
