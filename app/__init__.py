from pathlib import Path
from flask import Flask, render_template, send_from_directory, abort, current_app
from flask_cors import CORS

from app.config import config_by_name, STATIC_PATH

from pypeptdb.log import get_logger

logger = get_logger(__name__)


def create_app(config_name):
    app = Flask(__name__, instance_relative_config=True, static_folder=STATIC_PATH)
    app.config.from_object(config_by_name[config_name])

    # Ensure data directories exist
    Path(app.config["UPLOAD_FOLDER"]).mkdir(parents=True, exist_ok=True)
    Path(app.config["EXPORT_FOLDER"]).mkdir(parents=True, exist_ok=True)
    Path(app.config["SCAFFOLD_FOLDER"]).mkdir(parents=True, exist_ok=True)

    CORS(app, **app.config.get("CORS_KWARGS", {}))

    # Register Blueprints
    from app.api import molecules, pypept, monomers, structures, owners
    app.register_blueprint(pypept.bp, url_prefix="/api/core")
    app.register_blueprint(molecules.bp, url_prefix="/api/molecules")
    app.register_blueprint(monomers.bp, url_prefix="/api/db")
    app.register_blueprint(owners.bp, url_prefix="/api/db")
    app.register_blueprint(structures.bp, url_prefix="/api/structures")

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

    def _safe_download(filename, base_folder):
        # optional: check user / token / job ownership here

        if ".." in filename or filename.startswith("/"):
            abort(400, description="Invalid filename")
        full_path = Path(base_folder) / filename
        if not full_path.exists():
            abort(404, description="File not found")
        return send_from_directory(base_folder, filename, as_attachment=True)

    return app
