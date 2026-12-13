"""Freeze live IAB evidence and stage it for the existing archive validator."""

from __future__ import annotations

import base64
from datetime import datetime, timezone
from email import policy
from email.parser import BytesParser
from hashlib import sha256
from html import unescape
from html.parser import HTMLParser
import json
from pathlib import Path
import re
from tempfile import TemporaryDirectory
from time import sleep
from urllib.parse import quote, urljoin, urlsplit

from capture import (
    DETAILS_NAME, OFFICIAL_DETAILS_END_SCRIPTS, Page, bind_iab_fields, browser_action_time, candidate_path,
    check_method2_k_context, compact, digest, local_file, name_component, official_url, page_resources, read_object,
)


REFERENCE = re.compile(r"(<(?:script|link)\b[^>]*?\s(?:src|href)=)([\"'])(.*?)\2", re.I | re.S)
WINDOWS_SHARING_ERRORS = {5, 32, 33}


def write_once(path: Path, content: bytes) -> None:
    if path.resolve() != path:
        raise ValueError("Capture evidence path is indirect")
    if path.exists():
        if digest(path) != sha256(content).hexdigest():
            raise FileExistsError(f"Capture evidence differs at {path.name}")
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".iab-write-", dir=path.parent) as temp:
        pending = Path(temp) / "content"
        pending.write_bytes(content)
        pending.rename(path)


def atomic_json(path: Path, value: dict, *, immutable: bool = False) -> None:
    content = (json.dumps(value, ensure_ascii=False, indent=2) + "\n").encode("utf-8")
    if immutable:
        write_once(path, content)
        return
    with TemporaryDirectory(prefix=".iab-state-", dir=path.parent) as temp:
        pending = Path(temp) / "state.json"
        pending.write_bytes(content)
        for delay in (0.025, 0.05, 0.1, 0.2, 0.4, 0.8):
            try:
                pending.replace(path)
                return
            except PermissionError as error:
                if getattr(error, "winerror", None) not in WINDOWS_SHARING_ERRORS:
                    raise
                sleep(delay)
        pending.replace(path)


def observation(page: dict) -> dict:
    evidence = {key: page[key] for key in ("tab_id", "source_url", "after")}
    if not official_url(evidence["source_url"]):
        raise ValueError("Expected a real ISODISTORT page")
    if browser_action_time(evidence) > datetime.now(timezone.utc):
        raise ValueError("Browser observation is in the future")
    for key in ("frame_id", "loader_id"):
        if not isinstance(page.get(key), str) or not page[key]:
            raise ValueError(f"Browser observation lacks {key}")
        evidence[key] = page[key]
    return evidence


def saved_html(source: str, url: str) -> bytes:
    if not isinstance(source, str) or not source.strip():
        raise ValueError("Missing browser document")
    if "codex-agent-overlay-root" in source:
        raise ValueError("Browser evidence contains an automation overlay")
    source = re.sub(r'\s*<div id="codex-browser-sidebar-comments-root"[^>]*></div>(?=\s*</html>)',
                    "", source, flags=re.I)
    marker = f"<!-- saved from url=({len(url):04d}){url} -->\n"
    doctype = re.match(r"\s*<!doctype[^>]*>\s*", source, re.I)
    bound = doctype.end() if doctype else 0
    return (source[:bound] + "\n" + marker + source[bound:]).encode("utf-8")


class IrOptions(HTMLParser):
    """Read the actual single-IR choices rather than guessing IR labels."""

    def __init__(self, source: str):
        super().__init__(convert_charrefs=True)
        self.in_menu = False
        self.value = None
        self.label = []
        self.options = []
        self.feed(source)
        self.close()

    def handle_starttag(self, tag, attributes):
        attrs = dict(attributes)
        if tag == "select":
            self.in_menu = attrs.get("name") == "irrep1"
        if tag == "option" and self.in_menu:
            self.close_option()
            self.value = attrs.get("value")

    def handle_endtag(self, tag):
        if tag in {"option", "select"} and self.in_menu:
            self.close_option()
        if tag == "select":
            self.in_menu = False

    def handle_data(self, data):
        if self.value is not None:
            self.label.append(data)

    def close_option(self):
        if self.value:
            label = " ".join("".join(self.label).split())
            self.options.append({"ir": name_component(label.split(",", 1)[0].strip()),
                                 "label": label, "value": self.value})
        self.value = None
        self.label = []


def check_query_page(page: Page, point: dict, ir: str) -> None:
    check_method2_k_context({**point, "ir": ir}, page)
    ir_header = page.fields.get("irrep1", [])
    if len(ir_header) != 1 or ir_header[0].split(",", 1)[0].strip() != ir:
        raise ValueError("The candidate page IR differs from the registered point")


def accepted_fields(page: Page, source: str, captured: dict, query: dict, *, listing: bool) -> dict:
    """Keep rendered official headings and submitted controls separate from original markup."""
    result = dict(captured)
    bind_iab_fields(page, result)
    visible = {"kvec1": r"(?im)^\s*k point:\s*([^<\r\n]+)"}
    if listing:
        visible.update({"irrep1": r"(?im)^\s*IR:\s*([^<\r\n]+)",
                        "lattparam": r"(?im)^\s*Lattice parameters:\s*([^<\r\n]+)"})
    required = {"kvec1", "irrepcount", "nmodstar1"}
    if listing:
        required |= {"origintype", "irrep1", "lattparam"}
    for field, pattern in visible.items():
        if not any(value.strip().lower() not in {"", "<redacted>"} for value in page.fields.get(field, ())):
            match = re.search(pattern, source)
            if not match:
                raise ValueError(f"Official response has no verifiable {field} heading")
            result[field] = [unescape(match[1]).strip()]
    accepted = {"irrepcount": ["1"], "nmodstar1": [str(query["nmod"])]}
    if listing:
        accepted["origintype"] = ["method2"]
    for field, values in accepted.items():
        if field in required and not any(value.strip().lower() not in {"", "<redacted>"}
                                         for value in page.fields.get(field, ())):
            result[field] = values
    bind_iab_fields(page, result)
    return result


def disk_index(run: Path, job: dict) -> tuple[dict, Page]:
    index = read_object(local_file(run, "候选索引.json"))
    source = local_file(run, index["source"])
    page = Page(source)
    rows = [entry["row"] for entry in index["candidates"]]
    if (index["sha256"] != digest(source) or page.source_url != index["url"] or not official_url(index["url"])
            or rows != page.rows or not rows or len(set(rows)) != len(rows) or index["count"] != len(rows)
            or [entry["row_number"] for entry in index["candidates"]] != list(range(1, len(rows) + 1))):
        raise ValueError("Frozen candidate index, official URL and actual rows differ")
    capture = index.get("browser_capture", {})
    raw = capture.get("raw", capture.get("response"))
    if raw and digest(local_file(run, raw)) != capture["response_sha256"]:
        raise ValueError("Frozen live IAB document changed")
    if "evidence" in capture and digest(local_file(run, capture["evidence"])) != capture["evidence_sha256"]:
        raise ValueError("Frozen official candidate response attachment changed")
    if "document" in capture and digest(local_file(run, capture["document"])) != capture["document_sha256"]:
        raise ValueError("The raw browser Document response changed")
    if "context" in capture:
        path = local_file(run, capture["context"])
        saved = read_object(path)
        if digest(path) != capture["context_sha256"] or saved["listing_sha256"] != index["sha256"]:
            raise ValueError("Live candidate form values differ from the frozen listing")
        bind_iab_fields(page, saved["fields"])
    for row in page.rows:
        candidate_path(job, page, row)
    check_query_page(page, job["query"], job["query"]["ir"])
    return index, page


def browser_document(page: dict, browser: dict) -> bytes | None:
    document = page.get("document")
    if document is not None:
        original = base64.b64decode(document["base64"], validate=True)
        if (sha256(original).hexdigest() != document["sha256"] or document["loader_id"] != browser["loader_id"]
                or document["frame_id"] != browser["frame_id"] or document["url"] != browser["source_url"]):
            raise ValueError("The raw browser document response differs from the actual listing frame or export frame")
        return original
    return None


def freeze_listing(run: Path, job: dict, page: dict, event_id: str) -> tuple[dict, Page]:
    browser = observation(page)
    raw = f"snapshots-iab/list-{event_id}.html"
    checked = f"snapshots-iab/list-{event_id}-marked.html"
    original = browser_document(page, browser)
    source_html = page["html"]
    provenance = "live_iab_dom"
    if original is not None:
        write_once(run / f"snapshots-iab/list-{event_id}-response.bin", original)
        try:
            source_html = original.decode("utf-8-sig")
            provenance = "iab_document_response"
        except UnicodeDecodeError:
            pass
    write_once(run / raw, page["html"].encode("utf-8"))
    write_once(run / checked, saved_html(source_html, browser["source_url"]))
    source = Page(run / checked)
    observed_fields = accepted_fields(source, source_html, page.get("fields", {}), job["query"], listing=True)
    rows = source.rows
    if provenance == "iab_document_response" and Page(run / raw).rows != rows:
        raise ValueError("The Document response and the live selected results differ")
    if not rows or len(set(rows)) != len(rows):
        raise ValueError("The official candidate list has no verifiable rows or duplicate identities")
    destinations = [candidate_path(job, source, row)[0] for row in rows]
    if len(set(destinations)) != len(destinations):
        raise ValueError("Official candidates collide in the registered archive layout")
    check_query_page(source, job["query"], job["query"]["ir"])
    if (run / "候选索引.json").is_file():
        index, frozen = disk_index(run, job)
        if set(frozen.rows) != set(rows):
            raise ValueError("Fresh official full candidate identities differ from the frozen list")
        return index, frozen
    form_values = f"snapshots-iab/list-{event_id}-fields.json"
    atomic_json(run / form_values, {"browser": browser, "listing_sha256": digest(run / checked),
                                   "fields": observed_fields}, immutable=True)
    index = {
        "source": checked, "url": browser["source_url"], "sha256": digest(run / checked), "count": len(rows),
        "candidates": [{"row_number": n, "row": row} for n, row in enumerate(rows, 1)],
        "browser_capture": {**browser, "kind": provenance, "raw": raw, "response_sha256": digest(run / raw),
                            "context": form_values, "context_sha256": digest(run / form_values)},
    }
    if original is not None:
        index["browser_capture"]["document"] = f"snapshots-iab/list-{event_id}-response.bin"
        index["browser_capture"]["document_sha256"] = page["document"]["sha256"]
    atomic_json(run / "候选索引.json", index, immutable=True)
    return index, source


def mime_parts(content: bytes, url: str) -> dict[str, bytes]:
    message = BytesParser(policy=policy.default).parsebytes(content)
    if not message.is_multipart() or str(message["Snapshot-Content-Location"]) != url:
        raise ValueError("MHTML does not match the actual IAB tab")
    parts = {}
    for part in message.walk():
        if not part.is_multipart() and part["Content-Location"]:
            location = str(part["Content-Location"])
            body = part.get_payload(decode=True)
            if not body or location in parts:
                raise ValueError("Missing or ambiguous captured MHTML resource")
            parts[location] = body
    return parts


def resource_bytes(resource: dict, cache: Path) -> bytes:
    expected = resource["sha256"]
    if not re.fullmatch(r"[0-9a-f]{64}", expected):
        raise ValueError("Invalid browser resource fingerprint")
    path = cache / (expected + ".bin")
    if "base64" in resource:
        data = base64.b64decode(resource["base64"], validate=True)
        if sha256(data).hexdigest() != expected or not data:
            raise ValueError("The actual browser resource bytes do not match their fingerprint")
        write_once(path, data)
    data = local_file(cache, path.name).read_bytes()
    if sha256(data).hexdigest() != expected:
        raise ValueError("Previously captured browser asset changed")
    return data


def stage_details(run: Path, package: Path, cache: Path, packet: dict, event_id: str, identity: str) -> dict:
    browser = observation(packet)
    url = browser["source_url"]
    source = packet["html"]
    raw_dir = run / "snapshots-iab" / event_id
    live_path = raw_dir / "live.html"
    mhtml_path = raw_dir / "page.mhtml"
    write_once(live_path, source.encode("utf-8"))
    write_once(mhtml_path, packet["mhtml"].encode("utf-8"))
    page = Page(live_path)
    if (page.title.lower() != "isodistort: complete modes details" or page.base_href or not page.preformatted
            or compact(identity) not in compact(" ".join(page.text))):
        raise ValueError("The official details page is empty, incomplete or has the wrong role")
    parts = mime_parts(mhtml_path.read_bytes(), url)
    write_once(raw_dir / "mhtml-document.html", parts[url])
    if Page(raw_dir / "mhtml-document.html").preformatted != page.preformatted:
        raise ValueError("Live DOM and MHTML mode tables differ")
    resources = {}
    for resource in packet["resources"]:
        address = resource["url"]
        if address in resources or resource["frame_id"] != browser["frame_id"]:
            raise ValueError("Browser resources must belong to the actual details document frame")
        resources[address] = resource
    needed = {urljoin(url, value) for value in page.embedded_resources}
    if not resources.keys() <= needed:
        raise ValueError("The browser supplied unrelated resources")
    files = {}
    contents = {}
    child = DETAILS_NAME[:-5] + "_files"
    for address in sorted(needed):
        if urlsplit(address)[:2] != urlsplit(url)[:2]:
            raise ValueError("Details link contains a different resource origin")
        name = name_component(urlsplit(address).path.rsplit("/", 1)[-1])
        if name in OFFICIAL_DETAILS_END_SCRIPTS:
            if address not in resources:
                raise ValueError("Required official script is missing from the live frame")
            name += ".download"
        destination = Path(child) / name
        if destination in files.values():
            raise ValueError("Official resource names collide")
        contents[destination] = resource_bytes(resources[address], cache) if address in resources else parts[address]
        files[address] = destination

    def localize(match):
        prefix, delimiter, ref = match.groups()
        resource = files.get(urljoin(url, unescape(ref)))
        return (prefix + delimiter + quote(resource.as_posix()) + delimiter
                if resource is not None else match.group())

    contents[Path(DETAILS_NAME)] = saved_html(REFERENCE.sub(localize, source), url)
    if package.resolve() != package:
        raise ValueError("Details package path is indirect")
    package.parent.mkdir(parents=True, exist_ok=True)
    if package.exists():
        if any(digest(local_file(package, name.as_posix())) != sha256(data).hexdigest()
               for name, data in contents.items()):
            raise ValueError("An existing details package differs from the current browser evidence")
    else:
        with TemporaryDirectory(prefix=".iab-package-", dir=package.parent) as temp:
            current = Path(temp) / "details"
            for name, data in contents.items():
                write_once(current / name, data)
            destination = current / DETAILS_NAME
            archived = Page(destination)
            if ((archived.preformatted, compact("".join(archived.text))) !=
                    (page.preformatted, compact("".join(page.text)))
                    or set(page_resources(destination, archived, require_details_end=True)) !=
                    {current / name for name in files.values()}):
                raise ValueError("Offline details package differs from the live page or resource set")
            current.rename(package)
    proof = {
        "browser": browser,
        "files": {path.relative_to(run).as_posix(): digest(path)
                  for path in (live_path, mhtml_path, *(package / name for name in contents))},
    }
    proof_path = raw_dir / "details.json"
    atomic_json(proof_path, proof, immutable=True)
    return {"proof": proof_path.relative_to(run).as_posix(), "sha256": digest(proof_path), "browser": browser,
            "details_path": (package / DETAILS_NAME).relative_to(run).as_posix()}


def recheck_details(run: Path, reference: dict) -> dict:
    proof_file = local_file(run, reference["proof"])
    proof = read_object(proof_file)
    if digest(proof_file) != reference["sha256"] or any(
            digest(local_file(run, name)) != expected for name, expected in proof["files"].items()):
        raise ValueError("Saved original details or related resources changed")
    return proof
