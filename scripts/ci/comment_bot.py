#!/usr/bin/env python3
"""Handle authorized VecGeom MR /ci commands from a GitLab Note Hook."""

import hmac
import json
import os
import re
import shlex
import sqlite3
import urllib.error
import urllib.parse
import urllib.request
from http.server import BaseHTTPRequestHandler, HTTPServer
from pathlib import Path

PROJECT = 981
API = "https://gitlab.cern.ch/api/v4"
GROUPS = {"alice": "ALICE", "lcg_cpu": "lcg_cpu", "lcg_cuda": "lcg_cuda", "all": "all"}
SELECTORS = {
    "compiler": ("COMPILER", {"gcc13", "gcc14", "gcc16", "clang22"}),
    "build": ("BUILD_TYPE", {"Debug", "Release"}),
    "backend": ("BACKEND", {"scalar", "vc"}),
    "option": ("OPTION", {"default", "AVX", "GDML"}),
}
ALICE_CONFIGS = {
    "NOSURF_NAVINDEX_ROOT",
    "NOSURF_NAVTUPLE_ROOT_GDML",
    "NOSURF_NAVINDEX_ROOT_GDML",
    "SURF_NAVINDEX_ROOT_GDML_BENCH_COVERAGE",
    "SURF_NAVTUPLE4_GDML_BENCH_COVERAGE",
}


class GitLab:
    def __init__(self, token):
        self.token = token

    def request(self, method, path, data=None, raw=False):
        body = None if data is None else json.dumps(data).encode()
        request = urllib.request.Request(
            API + f"/projects/{PROJECT}/" + path,
            data=body,
            method=method,
            headers={"PRIVATE-TOKEN": self.token, "Content-Type": "application/json"},
        )
        with urllib.request.urlopen(request, timeout=30) as response:
            result = response.read().decode()
        return result if raw else json.loads(result)


def parse_command(text):
    words = shlex.split(text.strip())
    if not words or words[0] != "/ci":
        return None
    if len(words) < 3 or words[1] not in {"run", "retry"}:
        raise ValueError(
            "Use /ci run|retry GROUP [compiler=... build=... backend=... option=...]."
        )
    action, target = words[1:3]
    if target.isdecimal():
        if action != "retry" or len(words) != 3:
            raise ValueError("A numeric job ID is supported only by /ci retry JOB_ID.")
        return action, int(target), {}
    group = GROUPS.get(target.lower())
    if group is None:
        raise ValueError("Group must be ALICE, lcg_cpu, lcg_cuda or all.")
    selectors = {}
    for word in words[3:]:
        key, separator, value = word.partition("=")
        if not separator or key in selectors:
            raise ValueError("Selectors must be distinct key=value arguments.")
        allowed = (
            ALICE_CONFIGS
            if group == "ALICE" and key == "config"
            else SELECTORS.get(key, (None, set()))[1]
        )
        if (
            value not in allowed
            or group == "all"
            or (group == "ALICE") != (key == "config")
        ):
            raise ValueError(f"Unsupported selector: {word}")
        selectors[key] = value
    if group.startswith("lcg_"):
        rows = (
            [
                ("gcc13", "default", "scalar"),
                ("gcc13", "default", "vc"),
                ("gcc14", "AVX", "scalar"),
                ("gcc14", "AVX", "vc"),
                ("gcc16", "GDML", "scalar"),
                ("gcc16", "GDML", "vc"),
                ("clang22", "default", "scalar"),
                ("clang22", "default", "vc"),
            ]
            if group == "lcg_cpu"
            else [("gcc13", "AVX", "vc"), ("gcc13", "GDML", "scalar")]
        )
        if not any(
            all(
                selectors.get(key, value) == value
                for key, value in zip(("compiler", "option", "backend"), row)
            )
            for row in rows
        ):
            raise ValueError("Selectors do not match an existing matrix configuration.")
    return action, group, selectors


def matches(job, group, selectors):
    if group == "all":
        return True
    prefix = group + ": ["
    if not job["name"].startswith(prefix) or not job["name"].endswith("]"):
        return False
    fields = job["name"][len(prefix) : -1].split(", ")
    if group == "ALICE":
        return not selectors or fields[0] == selectors["config"]
    values = dict(
        zip(("compiler", "option", "backend", "build"), (fields[0], *fields[-3:]))
    )
    return all(values[key] == value for key, value in selectors.items())


class Bot:
    def __init__(self, gitlab, state):
        self.api = gitlab
        self.db = sqlite3.connect(state)
        self.db.execute(
            "CREATE TABLE IF NOT EXISTS commands (note INTEGER PRIMARY KEY, result TEXT NOT NULL)"
        )
        self.db.commit()

    def handle(self, payload):
        attrs = payload.get("object_attributes", {})
        if (
            payload.get("object_kind") != "note"
            or attrs.get("noteable_type") != "MergeRequest"
        ):
            return {"ignored": "Not an MR comment."}
        if attrs.get("action", "create") != "create":
            return {"ignored": "Edited comments do not execute commands."}
        if payload.get("project", {}).get("id") != PROJECT:
            raise ValueError("This bot is scoped to VecGeom/VecGeom.")
        note_id = int(attrs["id"])
        iid = int(payload["merge_request"]["iid"])
        # Fetch the actual note; webhook author/body fields do not confer authority.
        note = self.api.request("GET", f"merge_requests/{iid}/notes/{note_id}")
        if note["body"] != attrs.get("note"):
            raise ValueError("Comment changed before dispatch; post a fresh command.")
        command = parse_command(note["body"])
        if command is None:
            return {"ignored": "No /ci command."}
        member = self.api.request("GET", f"members/all/{note['author']['id']}")
        if member.get("access_level", 0) < 30:
            raise ValueError("CI commands require Developer access or higher.")
        mr = self.api.request("GET", f"merge_requests/{iid}")
        if (
            mr["state"] != "opened"
            or mr["source_project_id"] != PROJECT
            or mr["target_project_id"] != PROJECT
        ):
            raise ValueError("An open same-project VecGeom MR is required.")
        previous = self.db.execute(
            "SELECT result FROM commands WHERE note=?", (note_id,)
        ).fetchone()
        if previous:
            return json.loads(previous[0])
        # Reserve before changing CI state. A crash cannot cause an automatic duplicate.
        pending = {
            "state": "pending",
            "note": note_id,
            "detail": "Inspect CI before posting a fresh command.",
        }
        self.db.execute(
            "INSERT INTO commands VALUES (?, ?)", (note_id, json.dumps(pending))
        )
        self.db.commit()
        try:
            result = self.execute(mr, command)
        except Exception as error:
            result = {"state": "error", "detail": str(error)}
            self.db.execute(
                "UPDATE commands SET result=? WHERE note=?",
                (json.dumps(result), note_id),
            )
            self.db.commit()
            raise
        self.db.execute(
            "UPDATE commands SET result=? WHERE note=?", (json.dumps(result), note_id)
        )
        self.db.commit()
        return result

    def execute(self, mr, command):
        action, target, selectors = command
        sha = mr["sha"]
        if action == "run":
            query = urllib.parse.urlencode({"ref": sha})
            config = self.api.request(
                "GET", f"repository/files/.gitlab-ci.yml/raw?{query}", raw=True
            )
            if not re.search(
                r'^  VECGEOM_CI_CONTROL_VERSION: "1"$', config, re.MULTILINE
            ):
                raise ValueError(
                    "Rebase this MR to include CI group selectors before using /ci run."
                )
            variables = [
                {"key": "VECGEOM_CI_GROUP", "value": target},
                {"key": "VECGEOM_LCG_CI", "value": "full"},
            ]
            for key, value in selectors.items():
                suffix = "ALICE_CONFIG" if key == "config" else SELECTORS[key][0]
                variables.append({"key": "VECGEOM_CI_" + suffix, "value": value})
            pipeline = self.api.request(
                "POST", "pipeline", {"ref": mr["source_branch"], "variables": variables}
            )
            if pipeline["sha"] != sha:
                raise ValueError(
                    "MR head moved during pipeline creation; inspect the new pipeline."
                )
            return {"state": "started", "pipeline": pipeline["web_url"], "sha": sha}
        if isinstance(target, int):
            candidates = [self.api.request("GET", f"jobs/{target}")]
        else:
            query = urllib.parse.urlencode(
                {"sha": sha, "ref": mr["source_branch"], "per_page": 1}
            )
            pipelines = self.api.request("GET", "pipelines?" + query)
            if not pipelines:
                raise ValueError("No pipeline at the MR head; use /ci run first.")
            candidates = []
            page = 1
            while True:
                batch = self.api.request(
                    "GET",
                    f"pipelines/{pipelines[0]['id']}/jobs?per_page=100&page={page}",
                )
                candidates.extend(
                    job for job in batch if matches(job, target, selectors)
                )
                if len(batch) < 100:
                    break
                page += 1
        if not candidates:
            raise ValueError(
                "No matching jobs in the latest head pipeline; use /ci run."
            )
        for job in candidates:
            if (
                job.get("ref") != mr["source_branch"]
                or job["commit"]["id"] != sha
                or job["status"]
                not in {
                    "success",
                    "failed",
                    "canceled",
                }
            ):
                raise ValueError(
                    "Retry requires finished jobs on the MR source branch at its current head."
                )
        retried = [
            self.api.request("POST", f"jobs/{job['id']}/retry") for job in candidates
        ]
        return {
            "state": "retried",
            "jobs": [job["web_url"] for job in retried],
            "sha": sha,
        }


def serve():
    secret = os.environ["VECGEOM_CI_WEBHOOK_SECRET"]
    token = os.environ["VECGEOM_CI_BOT_TOKEN"]
    if not secret or not token:
        raise ValueError("Webhook secret and bot token must be nonempty.")
    state = Path(os.environ.get("VECGEOM_CI_BOT_STATE", "/data/ci-bot.sqlite3"))
    state.parent.mkdir(parents=True, exist_ok=True)
    bot = Bot(GitLab(token), state)

    class Handler(BaseHTTPRequestHandler):
        def do_GET(self):
            self.send_response(200 if self.path == "/healthz" else 404)
            self.end_headers()

        def do_POST(self):
            if self.path != "/gitlab-note":
                self.send_error(404)
                return
            if not hmac.compare_digest(self.headers.get("X-Gitlab-Token", ""), secret):
                self.send_error(403)
                return
            try:
                size = int(self.headers.get("Content-Length", "0"))
                if not 0 < size <= 2 * 1024 * 1024:
                    raise ValueError("Invalid payload size.")
                result = bot.handle(json.loads(self.rfile.read(size)))
                status = 200
            except (ValueError, KeyError, json.JSONDecodeError) as error:
                result, status = {"error": str(error)}, 400
            except Exception as error:
                result, status = {"error": str(error)}, 502
            body = json.dumps(result).encode()
            self.send_response(status)
            self.send_header("Content-Type", "application/json")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

    try:
        HTTPServer(
            (
                os.environ.get("VECGEOM_CI_BOT_BIND_ADDRESS", "0.0.0.0"),
                int(os.environ.get("PORT", "8080")),
            ),
            Handler,
        ).serve_forever()
    finally:
        bot.db.close()


if __name__ == "__main__":
    serve()
