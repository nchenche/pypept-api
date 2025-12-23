import argparse
import os

import app


def _build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="pyPept API")
    parser.add_argument(
        "-v",
        "--verbose",
        action="store_true",
        help="Enable DEBUG logging (debug and more).",
    )
    parser.add_argument(
        "--log-level",
        choices=["debug", "info", "warning", "error", "critical"],
        help="Set log level explicitly (overrides --verbose).",
    )
    parser.add_argument(
        "--host",
        default=os.getenv("HOST", "0.0.0.0"),
        help="Host to bind (default: 0.0.0.0)",
    )
    parser.add_argument(
        "--port",
        type=int,
        default=int(os.getenv("PORT", "5000")),
        help="Port to bind (default: 5000)",
    )
    return parser


def _apply_verbosity_env(args: argparse.Namespace) -> None:
    if args.log_level:
        os.environ["PYPEPT_LOG_LEVEL"] = args.log_level.upper()
        os.environ.pop("PYPEPT_VERBOSE", None)
        return
    if args.verbose:
        os.environ["PYPEPT_VERBOSE"] = "1"


application = app.create_app(config_name=os.getenv("FLASK_ENV", "production"))


if __name__ == "__main__":
    parser = _build_arg_parser()
    args = parser.parse_args()

    # Apply env overrides before app startup.
    _apply_verbosity_env(args)
    application = app.create_app(config_name=os.getenv("FLASK_ENV", "production"))
    application.run(
        host=args.host,
        port=args.port,
        debug=bool(application.config.get("DEBUG", False)),
    )