from pathlib import Path
from flask import Flask, render_template, send_from_directory, abort, current_app, request, jsonify
from flask_mail import Message
from flask_cors import CORS
from flask_mail import Mail 

from app.config import config_by_name, STATIC_PATH

from app.logging_utils import configure_logging

from pypeptdb.log import get_logger

logger = get_logger(__name__)
mail = Mail()  # add


def create_app(config_name):
    app = Flask(__name__, instance_relative_config=True, static_folder=STATIC_PATH)
    app.config.from_object(config_by_name[config_name])

    # Trust reverse-proxy headers (X-Forwarded-For, X-Forwarded-Proto, etc.)
    # x_for=1 means one proxy between client and app (nginx).
    from werkzeug.middleware.proxy_fix import ProxyFix
    app.wsgi_app = ProxyFix(app.wsgi_app, x_for=1, x_proto=1, x_host=1)

    # Configure logging early so all subsequent imports/handlers respect the level.
    configure_logging(app.config.get("LOG_LEVEL"))

    # Initialize Celery config from Flask config (async jobs).
    try:
        from app.tasks.celery_app import init_celery

        init_celery(app)
    except Exception:
        # Celery wiring should not prevent the HTTP app from starting.
        logger.exception("Failed to initialize Celery")

    # Ensure data directories exist
    Path(app.config["UPLOAD_FOLDER"]).mkdir(parents=True, exist_ok=True)
    Path(app.config["EXPORT_FOLDER"]).mkdir(parents=True, exist_ok=True)
    Path(app.config["SCAFFOLD_FOLDER"]).mkdir(parents=True, exist_ok=True)
    Path(app.config["TEMPLATES_FOLDER"]).mkdir(parents=True, exist_ok=True)

    CORS(app, **app.config.get("CORS_KWARGS", {}))
    mail.init_app(app)  # init mail

    # Register Blueprints
    from app.api import molecules, pypept, monomers, structures, owners, mailer, contact, analytics
    app.register_blueprint(pypept.bp, url_prefix="/api/core")
    app.register_blueprint(molecules.bp, url_prefix="/api/molecules")
    app.register_blueprint(monomers.bp, url_prefix="/api/db")
    app.register_blueprint(owners.bp, url_prefix="/api/db")
    app.register_blueprint(structures.bp, url_prefix="/api/structures")
    app.register_blueprint(mailer.bp, url_prefix="/api/mail")
    app.register_blueprint(contact.bp, url_prefix="/api")
    app.register_blueprint(analytics.bp, url_prefix="/api/usage")

    # Install request-timing middleware (measures duration, auto-records 5xx errors)
    analytics.register_timing_middleware(app)

    # Ensure analytics indexes exist (idempotent, runs once at startup)
    try:
        from app.services import analytics_service
        analytics_service.ensure_indexes()
    except Exception:
        logger.warning("Failed to ensure analytics indexes at startup", exc_info=True)

    @app.route("/status", methods=(["GET"]))
    def status():
        response = {"status": 200, "message": "pyPept API is running..."}
        return response

    @app.route("/download/uploads/<path:filename>", methods=["GET"])
    def download_uploaded(filename):
        return _safe_download(filename, current_app.config["UPLOAD_FOLDER"])

    @app.route("/download/exports/<path:filename>", methods=["GET"])
    def download_export(filename):
        return _safe_download(filename, current_app.config["EXPORT_FOLDER"])

    @app.route("/download/templates/<path:filename>", methods=["GET"])
    def download_template(filename):
        """Serve static doc templates (PDB, etc.) from app/static/templates/."""
        return _safe_download(filename, current_app.config["TEMPLATES_FOLDER"])

    def _safe_download(filename, base_folder):
        # optional: check user / token / job ownership here

        if ".." in filename or filename.startswith("/"):
            abort(400, description="Invalid filename")
        full_path = Path(base_folder) / filename
        if not full_path.exists():
            abort(404, description="File not found")
        return send_from_directory(base_folder, filename, as_attachment=True)
    

    @app.route("/mail/test", methods=["POST"])
    def mail_test():
        """ 
        Test mail sending endpoint.

        JSON body:
          - to: str (recipient email address)
        
        HTTPIE example:
          http POST :5000/mail/test to="recipient@example.com"
        """
        data = request.get_json(silent=True) or {}
        to = data.get("to")
        if not to:
            return jsonify({"status": "error", "message": "Missing 'to'"}), 400

        msg = Message(
            subject="pyPept API mail test",
            recipients=[to],
            body="Test email from pyPept API",
        )
        mail.send(msg)
        return jsonify({"status": "success"}), 200

    return app
