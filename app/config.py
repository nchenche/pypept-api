from pathlib import Path
import os


ROOT_PATH =  Path(__file__).parent.parent
APP_PATH = ROOT_PATH / 'app'
STATIC_PATH = APP_PATH / 'static'
# Default data dir: project_root / "data"
DATA_ROOT = Path(os.getenv("DATA_ROOT", ROOT_PATH / "data"))

class Config:
    SECRET_KEY = os.getenv('SECRET_KEY', 'my_secret_key')
    DEBUG = False
    
    UPLOAD_FOLDER = DATA_ROOT / 'uploads'
    SCAFFOLD_FOLDER = DATA_ROOT / 'scaffold_files'
    EXPORT_FOLDER = DATA_ROOT / 'export' / "archives"

    ALLOWED_EXTENSIONS = [".pdb", "*"]
    MAX_CONTENT_LENGTH = 50 * 1024 * 1024  # maximum size a request body can have

    CORS_KWARGS = {
        "resources": {r"/api/*": {"origins": ["http://localhost:5174"]}},
        "methods": ["GET", "POST", "PUT", "DELETE", "OPTIONS"],
        "allow_headers": ["Content-Type", "Authorization"],
        "expose_headers": ["Content-Length"],
        "supports_credentials": False,
        "max_age": 600,
    }


class DevelopmentConfig(Config):
    DEBUG = True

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
        "allow_headers": ["Content-Type", "Authorization"],
        "expose_headers": ["Content-Length"],
        "supports_credentials": False,
        "max_age": 600,
    }


config_by_name = dict(
    dev=DevelopmentConfig,
    test=TestingConfig,
    production=ProductionConfig
)
