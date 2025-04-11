from pathlib import Path
from flask import Flask, render_template, send_from_directory, abort
from flask_cors import CORS

from app.config import config_by_name, STATIC_PATH

from pypeptdb.log import get_logger
logger = get_logger(__name__)


def create_app(config_name):
    app = Flask(__name__, instance_relative_config=True, static_folder=STATIC_PATH)
    CORS(app=app)

    app.config.from_object(config_by_name[config_name])

    from app.api import molecules, pypept, monomers
    app.register_blueprint(pypept.bp, url_prefix='/api/core')
    app.register_blueprint(molecules.bp, url_prefix='/api/molecules')
    app.register_blueprint(monomers.bp, url_prefix='/api/db')


    @app.route('/status', methods=(['GET']))
    def status():
        response = {
            "status": 200,
            "message": "pyPept API is running..."
        }
        return response
    
    @app.route('/download/<path:filename>')
    def download(filename):
        directory = app.config['UPLOAD_FOLDER']
            
        return send_from_directory(directory, filename, as_attachment=False)
  

    @app.route('/download/<path:filename>', methods=['GET'])
    def download_structure(filename):
        upload_dir = app.config['UPLOAD_FOLDER']

        # Security check: prevent directory traversal
        if ".." in filename or filename.startswith("/"):
            logger.error(f"Invalid filename: {filename}")
            abort(400, description="Invalid filename.")

        full_path = Path(upload_dir) / filename

        if not full_path.exists():
            logger.error(f"File not found: {full_path}")
            abort(404, description="File not found.")

        return send_from_directory(upload_dir, filename, as_attachment=True)

    return app 