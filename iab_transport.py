"""Loopback-only IAB form and restartable spool for the workspace capture worker."""

from __future__ import annotations

import argparse
import base64
from copy import deepcopy
from email import policy
from email.parser import BytesParser
from errno import EACCES
import gzip
from hashlib import sha256
from html import escape
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import io
import json
from pathlib import Path
import re
from secrets import token_urlsafe
import sys
import time
from urllib.parse import parse_qs, urlsplit

from capture import ROOT, digest, read_object
from iab_evidence import WINDOWS_SHARING_ERRORS, atomic_json, write_once


PART_LIMIT = 384 * 1024
MAX_PARTS = 768
# Includes the complete DOM, MHTML and associated evidence. This decoded
# limit fits the existing 768-part protocol at 192 KiB raw per browser part.
EVENT_LIMIT = 128 * 1024 * 1024
TICKET = re.compile(r"[0-9a-f]{32}")
FINGERPRINT = re.compile(r"[0-9a-f]{64}")


def setup(control: Path) -> tuple[Path, Path]:
    control.mkdir(exist_ok=True)
    if control.resolve() != control:
        raise ValueError("The campaign directory is indirect")
    folders = (control / "incoming", control / "replies")
    for folder in folders:
        folder.mkdir(exist_ok=True)
        if folder.resolve() != folder:
            raise ValueError("The browser spool directory is indirect")
    return folders


def envelope(fields: dict) -> dict:
    ticket, fingerprint = fields["ticket"], fields["sha256"]
    part, total = int(fields["part"]), int(fields["total"])
    codec, value = fields["codec"], fields["data"]
    if (not TICKET.fullmatch(ticket) or not FINGERPRINT.fullmatch(fingerprint)
            or not 1 <= part <= total <= MAX_PARTS or codec not in {"gzip", "raw"}):
        raise ValueError("Invalid browser proof manifest")
    if not 1 <= len(value) <= PART_LIMIT or not re.fullmatch(r"[A-Za-z0-9+/=]+", value):
        raise ValueError("Invalid or oversized browser proof part")
    return {"ticket": ticket, "sha256": fingerprint, "part": part, "total": total, "codec": codec, "data": value}


def multipart(handler: BaseHTTPRequestHandler) -> dict:
    count = int(handler.headers["Content-Length"])
    if not 1 <= count <= PART_LIMIT + 4096 or handler.headers.get_content_type() != "multipart/form-data":
        raise ValueError("Use the current local proof form")
    body = handler.rfile.read(count)
    media_type = handler.headers["Content-Type"].encode("ascii")
    message = BytesParser(policy=policy.default).parsebytes(
        b"Content-Type: " + media_type + b"\r\nMIME-Version: 1.0\r\n\r\n" + body,
    )
    if not message.is_multipart():
        raise ValueError("Malformed local proof form")
    fields = {}
    for part in message.iter_parts():
        field = part.get_param("name", header="content-disposition")
        if field in fields:
            raise ValueError("Duplicate local proof form field")
        fields[field] = part.get_payload(decode=True).decode("ascii").strip()
    return fields


def body(route: str, state: dict, reply: dict, message: str) -> bytes:
    status = escape(json.dumps(state, ensure_ascii=False, separators=(",", ":")))
    outcome = escape(json.dumps(reply, ensure_ascii=False, separators=(",", ":")))
    return f"""<!doctype html><html lang="zh-Hans"><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>ISODISTORT 内置浏览器收件</title>
<style>body{{font:16px system-ui;margin:2rem auto;padding:0 1rem;max-width:50rem}}
label,textarea{{display:block;margin:.5rem 0}}textarea{{width:100%;box-sizing:border-box}}
pre{{white-space:pre-wrap;overflow-wrap:anywhere}}input{{max-width:100%}}</style>
<main><h1>ISODISTORT 收件</h1><p role="status" id="ack">{escape(message)}</p>
<form method="post" enctype="multipart/form-data" action="{route}">
<label>提交编号 <input id="ticket" name="ticket" required></label>
<label>SHA-256 <input id="sha256" name="sha256" required></label>
<label>分块编号 <input id="part" name="part" value="1" required></label>
<label>分块总数 <input id="total" name="total" value="1" required></label>
<label>编码 <input id="codec" name="codec" value="raw" required></label>
<label>网页证据 <textarea id="data" name="data" rows="3" required></textarea></label>
<button type="submit">保存证据</button></form>
<pre id="reply">{outcome}</pre><pre id="state">{status}</pre></main></html>""".encode("utf-8")


def bridge_file(path: Path, content: bytes, reply: Path, event_hash: str) -> None:
    """The approved host PowerShell pipeline performs the workspace write."""
    if path.exists():
        try:
            if path.read_bytes() != content:
                raise ValueError("An existing proof part has different content")
            return
        except FileNotFoundError:
            pass  # The worker may already have consumed the transport copy.
    if reply.is_file():
        if read_object(reply)["sha256"] != event_hash:
            raise ValueError("An existing confirmation has different content")
        return
    wanted = sha256(content).hexdigest()
    encoded = base64.b64encode(content).decode("ascii")
    print(f"IAB_PART {path.name} {wanted} {encoded}", flush=True)
    until = time.monotonic() + 8
    while time.monotonic() < until:
        if reply.is_file():
            if read_object(reply)["sha256"] != event_hash:
                raise ValueError("An existing confirmation has different content")
            return
        try:
            if digest(path) == wanted:
                return
        except FileNotFoundError:
            pass
        time.sleep(0.05)
    raise OSError("Workspace writer did not acknowledge the queued proof part")


def read_receipt_view(path: Path, missing: dict, busy: dict) -> dict:
    for delay in (0.025, 0.05, 0.1, 0.2, None):
        try:
            return read_object(path)
        except FileNotFoundError:
            return missing
        except PermissionError as error:
            if error.errno != EACCES and getattr(error, "winerror", None) not in WINDOWS_SHARING_ERRORS:
                raise
            if delay is None:
                return busy
            time.sleep(delay)


def serve(control: Path, *, stdout_relay: bool = False) -> None:
    incoming, replies = setup(control) if not stdout_relay else (control / "incoming", control / "replies")
    if any(folder.resolve(strict=True) != folder or not folder.is_dir() for folder in (incoming, replies)):
        raise ValueError("Start the workspace worker before the host receiver")
    route = "/" + token_urlsafe(24)

    class Handler(BaseHTTPRequestHandler):
        def setup(self):
            super().setup()
            self.connection.settimeout(15)

        def allowed_url(self):
            return urlsplit(self.path).path == route and self.headers.get("Host") == host

        def response(self, code, message, ticket=None):
            status_path = control / "status.json"
            state = read_receipt_view(status_path, {"action": {"kind": "starting"}},
                                      {"action": {"kind": "waiting", "reason": "local_io"}})
            reply = {}
            if ticket and TICKET.fullmatch(ticket):
                reply = read_receipt_view(replies / (ticket + ".json"), {}, {})
            content = body(route, state, reply, message)
            self.send_response(code)
            self.send_header("Content-Type", "text/html; charset=utf-8")
            self.send_header("Cache-Control", "no-store")
            self.send_header("Content-Security-Policy",
                             "default-src 'none'; style-src 'unsafe-inline'; form-action 'self'; "
                             "frame-ancestors 'none'; base-uri 'none'")
            # Chromium needs the same-origin referrer policy to retain Origin on a form navigation.
            self.send_header("Referrer-Policy", "same-origin")
            self.send_header("Content-Length", str(len(content)))
            self.end_headers()
            self.wfile.write(content)

        def do_GET(self):
            if not self.allowed_url():
                self.send_error(404)
                return
            query = parse_qs(urlsplit(self.path).query)
            self.response(200, "等待 IAB 证据", query.get("ticket", [None])[0])

        def do_POST(self):
            if not self.allowed_url():
                self.send_error(404)
                return
            if self.headers.get("Origin") != f"http://{host}":
                self.response(403, "提交需来自本机收件页")
                return
            try:
                packet = envelope(multipart(self))
                ticket = packet["ticket"]
                reply = replies / (ticket + ".json")
                if reply.is_file():
                    if read_object(reply)["sha256"] != packet["sha256"]:
                        raise ValueError("An existing confirmation has different content")
                else:
                    path = incoming / f"{ticket}-{packet['part']:03d}.json"
                    encoded = json.dumps(packet, ensure_ascii=True, separators=(",", ":")).encode("ascii")
                    if stdout_relay:
                        bridge_file(path, encoded, reply, packet["sha256"])
                    else:
                        write_once(path, encoded)
            except (ValueError, OSError, KeyError, UnicodeError) as error:
                self.response(409, str(error))
                return
            self.response(200, f"已收 {ticket} {packet['part']}/{packet['total']}", ticket)

        def log_message(self, *_args):
            pass

    with ThreadingHTTPServer(("127.0.0.1", 0), Handler) as server:
        host = f"127.0.0.1:{server.server_port}"
        print(f"http://{host}{route}", flush=True)
        server.serve_forever()


def read_event(incoming: Path, first: dict) -> tuple[dict, list[Path]] | None:
    paths = [incoming / f"{first['ticket']}-{part:03d}.json" for part in range(1, first["total"] + 1)]
    if not all(path.is_file() for path in paths):
        return None
    pieces = []
    for number, path in enumerate(paths, 1):
        piece = envelope(read_object(path))
        if piece["part"] != number or any(piece[key] != first[key] for key in ("ticket", "total", "sha256", "codec")):
            raise ValueError("Browser proof parts belong to different submissions")
        pieces.append(piece["data"])
    data = base64.b64decode("".join(pieces), validate=True)
    if sha256(data).hexdigest() != first["sha256"]:
        raise ValueError("Assembled browser proof does not match its declared SHA-256")
    if first["codec"] == "gzip":
        with gzip.GzipFile(fileobj=io.BytesIO(data)) as compressed:
            data = compressed.read(EVENT_LIMIT + 1)
    if len(data) > EVENT_LIMIT:
        raise ValueError("Decoded browser event exceeds the configured transfer limit")
    event = json.loads(data)
    if not isinstance(event, dict):
        raise ValueError("Expected a browser event object")
    return event, paths


def write_status(path: Path, current: dict) -> bool:
    try:
        atomic_json(path, {**current, "heartbeat": time.time(), "event_limit_bytes": EVENT_LIMIT})
    except PermissionError as error:
        if getattr(error, "winerror", None) not in WINDOWS_SHARING_ERRORS:
            raise
        return False
    return True


def worker_status(campaign) -> dict:
    try:
        return campaign.status()
    except (FileExistsError, KeyError, TypeError, ValueError) as error:
        action = {"kind": "blocked", "reason": "evidence_validation", "message": str(error)}
    except OSError as error:
        action = {"kind": "waiting", "reason": "local_io", "message": str(error)}
    return {"action": action, "last_event": campaign.state.get("last_event")}


def work(campaign) -> None:
    incoming, replies = setup(campaign.control)
    status_path = campaign.control / "status.json"
    latest = None
    refresh = 0.0
    while True:
        current = worker_status(campaign)
        if current != latest or time.monotonic() >= refresh:
            if not write_status(status_path, current):
                time.sleep(0.25)
                continue
            latest = deepcopy(current)
            refresh = time.monotonic() + 5
        if current["action"].get("reason") == "local_io":
            time.sleep(2)
            continue
        for first_path in sorted(incoming.glob("*-001.json")):
            ticket = first_path.name[:-9]
            if not TICKET.fullmatch(ticket):
                continue
            reply_file = replies / f"{ticket}.json"
            first = envelope(read_object(first_path))
            paths = [incoming / f"{ticket}-{part:03d}.json" for part in range(1, first["total"] + 1)]
            if not reply_file.exists():
                before = deepcopy(campaign.state)
                try:
                    event = read_event(incoming, first)
                    if event is None:
                        continue
                    payload, paths = event
                    if (campaign.state["last_event"] or {}).get("id") != ticket:
                        campaign.apply(current["action"], ticket, payload)
                    reply = {"ok": True, "sha256": first["sha256"], "ticket": ticket}
                except (ValueError, KeyError, TypeError, OSError, EOFError) as error:
                    campaign.state = before
                    reply = {"ok": False, "sha256": first["sha256"], "ticket": ticket, "message": str(error)}
                current = worker_status(campaign)
                if not write_status(status_path, current):
                    latest = None
                    break
                atomic_json(reply_file, reply, immutable=True)
            for path in paths:
                # Spool parts are temporary transport copies. Raw accepted observations live with the run.
                path.unlink(missing_ok=True)
        if latest is not None and (current["action"]["kind"] == "done" or
                                   current["action"].get("reason") == "evidence_validation"):
            return
        time.sleep(0.25)


def main() -> int:
    from iab_capture import session_directory

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--session", required=True)
    parser.add_argument("--stdout-relay", action="store_true")
    args = parser.parse_args()
    serve(session_directory(ROOT, args.session) / "iab-campaign", stdout_relay=args.stdout_relay)
    return 0


if __name__ == "__main__":
    sys.exit(main())
