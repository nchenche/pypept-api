#!/usr/bin/env bash
# Starts the community OpenProject MCP server (stdio) with OPENPROJECT_URL and
# OPENPROJECT_API_KEY loaded from the repo's .env (gitignored).
# Setup: docs/dev/work/project-management/status.md, "Environment and commands".
set -euo pipefail
repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
server_dir="${OPENPROJECT_MCP_DIR:-$HOME/tools/openproject-mcp-server}"
if [[ -f "$repo_root/.env" ]]; then
  set -a
  # shellcheck disable=SC1091
  . "$repo_root/.env"
  set +a
fi
: "${OPENPROJECT_URL:=https://openproject.rpbs.univ-paris-diderot.fr}"
export OPENPROJECT_URL
if [[ -z "${OPENPROJECT_API_KEY:-}" ]]; then
  echo "OPENPROJECT_API_KEY is not set (add it to $repo_root/.env)" >&2
  exit 1
fi
exec "$server_dir/.venv/bin/python" "$server_dir/openproject-mcp-fastmcp.py"
