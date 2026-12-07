#!/usr/bin/env python3
"""Manual OpenProject operations for the PEP-EDIT project (`pep-edit`, id 67).

Stdlib only. Reads OPENPROJECT_URL and OPENPROJECT_API_KEY from the environment, else from the repo's
`.env` (only those two keys are parsed; the file is never sourced or echoed). Handles the
OpenProject 17.9 quirks: `targetVersions` instead of `version`, lockVersion on PATCH, encoded operators.

Usage (from the repo root):
  python3 scripts/openproject/op.py get 410
  python3 scripts/openproject/op.py list open|progress|recent|backlog
  python3 scripts/openproject/op.py create bug "Subject" [--parent 409] [--relates 409] [--version 2026-12] [--description "..."]
  python3 scripts/openproject/op.py status 410 progress|testing|closed|new|hold|rejected
  python3 scripts/openproject/op.py version 410 2026-12|Backlog
  python3 scripts/openproject/op.py comment 410 "Markdown text"
  python3 scripts/openproject/op.py relate 466 459
  python3 scripts/openproject/op.py versions
  python3 scripts/openproject/op.py new-version 2027-01
Add --dry-run to any write command to print the request instead of sending it.
"""
from __future__ import annotations

import argparse
import calendar
import json
import os
import sys
import urllib.error
import urllib.parse
import urllib.request
from base64 import b64encode
from pathlib import Path

PROJECT_ID = 67
PROJECT_SLUG = "pep-edit"
TYPES = {"task": 1, "feature": 4, "epic": 5, "bug": 7}
STATUSES = {"new": 1, "progress": 7, "testing": 9, "closed": 12, "hold": 13, "rejected": 14}
QUERIES = {"open": 66, "progress": 67, "recent": 68}
BACKLOG_VERSION = 6
REPO_ROOT = Path(__file__).resolve().parents[2]


def load_config() -> tuple[str, str]:
    cfg = {k: os.environ.get(k) for k in ("OPENPROJECT_URL", "OPENPROJECT_API_KEY")}
    env_file = REPO_ROOT / ".env"
    if not all(cfg.values()) and env_file.exists():
        for line in env_file.read_text().splitlines():
            key, sep, value = line.partition("=")
            key = key.strip().removeprefix("export ").strip()
            if sep and key in cfg and not cfg[key]:
                cfg[key] = value.strip().strip("'\"")
    missing = [k for k, v in cfg.items() if not v]
    if missing:
        sys.exit(f"error: {', '.join(missing)} not set (environment or {env_file})")
    return cfg["OPENPROJECT_URL"].rstrip("/"), cfg["OPENPROJECT_API_KEY"]


class Client:
    def __init__(self, dry_run: bool = False):
        self.base, key = load_config()
        self.auth = "Basic " + b64encode(f"apikey:{key}".encode()).decode()
        self.dry_run = dry_run

    def request(self, method: str, path: str, body: dict | None = None, write: bool = False) -> dict:
        url = path if path.startswith("http") else f"{self.base}/api/v3{path}"
        if write and self.dry_run:
            print(f"[dry-run] {method} {url}")
            print(json.dumps(body, indent=2))
            return {}
        data = json.dumps(body).encode() if body is not None else None
        req = urllib.request.Request(url, data=data, method=method)
        req.add_header("Authorization", self.auth)
        req.add_header("Content-Type", "application/json")
        try:
            with urllib.request.urlopen(req) as resp:
                raw = resp.read()
        except urllib.error.HTTPError as exc:
            try:
                msg = json.loads(exc.read()).get("message", "")
            except Exception:
                msg = ""
            if exc.code == 401:
                msg += " (token expired or revoked? see docs/dev/project-management.md, Agent setup)"
            sys.exit(f"error: HTTP {exc.code} on {method} {path}: {msg}")
        return json.loads(raw) if raw else {}

    def wp(self, wp_id: int) -> dict:
        return self.request("GET", f"/work_packages/{wp_id}")

    def patch_wp(self, wp_id: int, changes: dict) -> dict:
        body = {"lockVersion": self.wp(wp_id)["lockVersion"], **changes}
        return self.request("PATCH", f"/work_packages/{wp_id}", body, write=True)

    def versions(self) -> list[dict]:
        return self.request("GET", f"/projects/{PROJECT_ID}/versions")["_embedded"]["elements"]

    def version_id(self, name_or_id: str) -> int:
        if name_or_id.isdigit():
            return int(name_or_id)
        for v in self.versions():
            if v["name"].lower() == name_or_id.lower():
                return v["id"]
        sys.exit(f"error: no version '{name_or_id}' in {PROJECT_SLUG}; create it with: new-version {name_or_id}")


def link_title(wp: dict, key: str) -> str:
    link = wp["_links"].get(key)
    if isinstance(link, list):
        return ",".join(x.get("title") or "" for x in link) or "-"
    return (link or {}).get("title") or "-"


def show(wp: dict) -> None:
    print(f"#{wp['id']:<5} {link_title(wp, 'type'):<8} {link_title(wp, 'status'):<12} "
          f"{link_title(wp, 'targetVersions'):<9} {wp['subject']}")


def wp_url(base: str, wp_id: int) -> str:
    return f"{base}/projects/{PROJECT_SLUG}/work_packages/{wp_id}"


def cmd_get(c: Client, a) -> None:
    wp = c.wp(a.id)
    show(wp)
    parent = wp["_links"].get("parent", {}).get("href")
    print(f"  parent: {parent.rsplit('/', 1)[-1] if parent else '-'}   updated: {wp['updatedAt']}")
    print(f"  {wp_url(c.base, wp['id'])}")


def cmd_list(c: Client, a) -> None:
    if a.view == "backlog":
        filters = [{"version": {"operator": "=", "values": [str(BACKLOG_VERSION)]}},
                   {"status": {"operator": "o", "values": []}}]
        q = urllib.parse.quote(json.dumps(filters))
        res = c.request("GET", f"/projects/{PROJECT_ID}/work_packages?pageSize=200&filters={q}")
        elements = res["_embedded"]["elements"]
    else:
        res = c.request("GET", f"/queries/{QUERIES[a.view]}?pageSize=200")
        elements = res["_embedded"]["results"]["_embedded"]["elements"]
    for wp in elements:
        show(wp)
    print(f"({len(elements)} work packages)")


def cmd_create(c: Client, a) -> None:
    links = {"type": {"href": f"/api/v3/types/{TYPES[a.type]}"},
             "project": {"href": f"/api/v3/projects/{PROJECT_ID}"}}
    if a.parent:
        links["parent"] = {"href": f"/api/v3/work_packages/{a.parent}"}
    if a.version:
        links["targetVersions"] = [{"href": f"/api/v3/versions/{c.version_id(a.version)}"}]
    body = {"subject": a.subject, "_links": links}
    if a.description:
        body["description"] = {"format": "markdown", "raw": a.description}
    wp = c.request("POST", "/work_packages", body, write=True)
    if not wp:
        return
    print(f"created #{wp['id']}  {wp_url(c.base, wp['id'])}")
    if a.relates:
        relate(c, wp["id"], a.relates, "relates")


def cmd_status(c: Client, a) -> None:
    wp = c.patch_wp(a.id, {"_links": {"status": {"href": f"/api/v3/statuses/{STATUSES[a.status]}"}}})
    if wp:
        show(wp)


def cmd_version(c: Client, a) -> None:
    vid = c.version_id(a.version)
    wp = c.patch_wp(a.id, {"_links": {"targetVersions": [{"href": f"/api/v3/versions/{vid}"}]}})
    if wp:
        show(wp)


def cmd_comment(c: Client, a) -> None:
    res = c.request("POST", f"/work_packages/{a.id}/activities",
                    {"comment": {"format": "markdown", "raw": a.text}}, write=True)
    if res:
        print(f"commented on #{a.id} (activity {res['id']})")


def relate(c: Client, from_id: int, to_id: int, kind: str) -> None:
    body = {"type": kind, "_links": {"to": {"href": f"/api/v3/work_packages/{to_id}"}}}
    res = c.request("POST", f"/work_packages/{from_id}/relations", body, write=True)
    if res:
        print(f"relation {res['id']}: #{from_id} {kind} #{to_id}")


def cmd_relate(c: Client, a) -> None:
    relate(c, a.id, a.other, a.kind)


def cmd_versions(c: Client, a) -> None:
    for v in c.versions():
        print(f"{v['id']:<4} {v['name']:<10} {v['status']:<7} {v.get('startDate') or '-'} → {v.get('endDate') or '-'}")


def cmd_new_version(c: Client, a) -> None:
    if any(v["name"] == a.name for v in c.versions()):
        sys.exit(f"version {a.name} already exists")
    try:
        year, month = (int(x) for x in a.name.split("-"))
    except ValueError:
        sys.exit("error: version name must be YYYY-MM")
    last = calendar.monthrange(year, month)[1]
    body = {"name": a.name, "startDate": f"{a.name}-01", "endDate": f"{a.name}-{last:02d}",
            "_links": {"definingProject": {"href": f"/api/v3/projects/{PROJECT_ID}"}}}
    v = c.request("POST", "/versions", body, write=True)
    if v:
        print(f"created version {v['name']} (id {v['id']})")


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--dry-run", action="store_true", help="print write requests instead of sending them")
    sub = p.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("get"); s.add_argument("id", type=int); s.set_defaults(fn=cmd_get)
    s = sub.add_parser("list"); s.add_argument("view", choices=[*QUERIES, "backlog"]); s.set_defaults(fn=cmd_list)
    s = sub.add_parser("create"); s.add_argument("type", choices=TYPES); s.add_argument("subject")
    s.add_argument("--parent", type=int); s.add_argument("--relates", type=int)
    s.add_argument("--version"); s.add_argument("--description"); s.set_defaults(fn=cmd_create)
    s = sub.add_parser("status"); s.add_argument("id", type=int); s.add_argument("status", choices=STATUSES)
    s.set_defaults(fn=cmd_status)
    s = sub.add_parser("version"); s.add_argument("id", type=int); s.add_argument("version"); s.set_defaults(fn=cmd_version)
    s = sub.add_parser("comment"); s.add_argument("id", type=int); s.add_argument("text"); s.set_defaults(fn=cmd_comment)
    s = sub.add_parser("relate"); s.add_argument("id", type=int); s.add_argument("other", type=int)
    s.add_argument("kind", nargs="?", default="relates"); s.set_defaults(fn=cmd_relate)
    s = sub.add_parser("versions"); s.set_defaults(fn=cmd_versions)
    s = sub.add_parser("new-version"); s.add_argument("name"); s.set_defaults(fn=cmd_new_version)
    a = p.parse_args()
    a.fn(Client(dry_run=a.dry_run), a)


if __name__ == "__main__":
    main()
