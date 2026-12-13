"""Submit the public BYU forms and retain the original HTTP responses."""

from __future__ import annotations

from argparse import ArgumentParser, Namespace
from dataclasses import dataclass
from hashlib import sha256
from http.client import RemoteDisconnected
from math import isfinite
from pathlib import Path
from ssl import SSLEOFError
from tempfile import TemporaryDirectory
from time import monotonic, sleep
from urllib.parse import quote, urljoin, urlsplit
from uuid import uuid4
import re
import shutil

from lxml import html
import requests
from urllib3.exceptions import MaxRetryError, NameResolutionError, ProtocolError, ReadTimeoutError
from urllib3.exceptions import SSLError as Urllib3SSLError

from capture import (
    DETAILS_NAME, HTTP_EXPORT_OPTIONS, OFFICIAL, RESULT_FILES, ROOT, Page, archive, batch_lock, candidate_path,
    capture_run, check_http_parent_sites, check_parent_cell, cif_input, digest, local_file, name_component, now, official_url,
    page_resources, read_object, require_legacy_method2_owner, start, write_json,
)


OFFICIAL_HOST = urlsplit(OFFICIAL).netloc
DEFAULT_REQUEST_INTERVAL = 1.2
CONNECTION_RETRY_DELAYS = (0, 45, 90)


class OfficialResponseError(ValueError):
    def __init__(self, status: int, path: Path):
        self.status = status
        self.path = path
        super().__init__(f"BYU returned HTTP {status}; response saved to {path}")


class GenerationNeeded(ValueError):
    def __init__(self, path: Path):
        self.path = path
        super().__init__(f"BYU offers generation of further OPDs: {path}")


def official_asset(url: str) -> bool:
    address = urlsplit(url)
    return address.scheme == "https" and address.netloc == OFFICIAL_HOST and bool(address.path)


def connection_retry_reason(error: requests.RequestException) -> str | None:
    if isinstance(error, requests.ConnectTimeout):
        return "connect-timeout"
    cause = error.args[0] if error.args else None
    if isinstance(error, requests.ReadTimeout) and isinstance(cause, ReadTimeoutError):
        origin = cause.__cause__
        if isinstance(origin, TimeoutError) and "handshake operation timed out" in str(origin).casefold():
            return "tls-handshake-timeout"
    if isinstance(cause, ProtocolError) and any(isinstance(part, RemoteDisconnected) for part in cause.args):
        return "remote-disconnected"
    if isinstance(cause, MaxRetryError):
        if isinstance(cause.reason, NameResolutionError):
            return "dns-resolution"
        if isinstance(cause.reason, Urllib3SSLError) and cause.reason.args and isinstance(cause.reason.args[0], SSLEOFError):
            return "tls-eof"
    return None


@dataclass(frozen=True)
class Reply:
    path: Path
    record: dict

    def document(self):
        return html.fromstring(self.path.read_bytes(), base_url=self.record["url"])

    def evidence(self, root: Path) -> dict:
        record = self.path.with_name(self.path.name + ".http.json")
        return {**self.record, "path": self.path.relative_to(root).as_posix(),
                "record_sha256": digest(record)}


class Website:
    def __init__(self, request_interval: float = DEFAULT_REQUEST_INTERVAL):
        if not isfinite(request_interval) or request_interval < DEFAULT_REQUEST_INTERVAL:
            raise ValueError(f"Use a request interval of at least {DEFAULT_REQUEST_INTERVAL} seconds")
        self.session = requests.Session()
        self.session.headers["User-Agent"] = "CRIS-download (BYU ISODISTORT research exports)"
        self.assets = {}
        self.next_request = 0.0
        self.request_interval = request_interval

    def close(self) -> None:
        self.session.close()

    def request(self, method: str, url: str, path: Path, *, asset=False, fields=None,
                upload: Path | None = None, source: Reply | None = None, timeout=100) -> Reply:
        if (not official_asset(url) if asset else not official_url(url)):
            raise ValueError(f"Unexpected BYU destination: {url}")
        path.parent.mkdir(parents=True, exist_ok=True)
        if path.exists():
            raise FileExistsError(path)
        files = None
        upload_hash = None
        if upload is not None:
            original = upload.read_bytes()
            upload_hash = sha256(original).hexdigest()
            files = {"toProcess": (upload.name, original, "application/octet-stream")}
        headers = {"Referer": source.record["url"]} if source is not None else None
        for attempt, delay in enumerate(CONNECTION_RETRY_DELAYS, start=1):
            sleep(max(self.next_request - monotonic(), delay))
            started = now()
            timer = monotonic()
            self.next_request = timer + self.request_interval
            try:
                response = self.session.request(
                    method, url, data=fields, files=files, headers=headers,
                    timeout=(15, timeout), allow_redirects=False,
                )
            except (requests.ConnectionError, requests.ReadTimeout) as error:
                problem = connection_retry_reason(error)
                if problem is None:
                    raise
                write_json(path.with_name(f"{path.name}.{problem}-{attempt}.json"), {
                    "method": method, "url": url, "requested_at": started,
                    "elapsed_seconds": round(monotonic() - timer, 3), "error": str(error),
                })
                if attempt == len(CONNECTION_RETRY_DELAYS):
                    raise
                print(f"{path.name}: 官网连接失败（{problem}），{CONNECTION_RETRY_DELAYS[attempt]} 秒后复试", flush=True)
            else:
                break
        with path.open("xb") as stream:
            stream.write(response.content)
        record = {
            "method": method, "url": response.url, "status": response.status_code,
            "requested_at": started, "elapsed_seconds": round(monotonic() - timer, 3),
            "content_type": response.headers.get("Content-Type"),
            "content_disposition": response.headers.get("Content-Disposition"),
            "retry_after": response.headers.get("Retry-After"),
            "sha256": digest(path), "bytes": len(response.content),
        }
        if source is not None:
            record["form_source_sha256"] = source.record["sha256"]
            record["form_source_path"] = str(source.path)
        if fields:
            record["fields"] = fields
        if upload is not None:
            record["upload"] = {"name": upload.name, "sha256": upload_hash}
        write_json(path.with_name(path.name + ".http.json"), record)
        if response.status_code != 200:
            raise OfficialResponseError(response.status_code, path)
        return Reply(path, record)

    def submit(self, source: Reply, operation: str, destination: Path, *,
               choices=None, upload=None, timeout=100) -> Reply:
        forms = [form for form in source.document().forms
                 if form.xpath(".//input[@name='input' and @value=$operation]", operation=operation)]
        if len(forms) != 1 or forms[0].get("method", "get").lower() != "post":
            raise ValueError(f"Expected one BYU POST form for {operation!r} in {source.path}")
        form = forms[0]
        choices = choices or {}
        controls = {control.get("name") for control in form.inputs}
        if not choices.keys() <= controls:
            raise ValueError(f"Unknown controls for {operation}: {choices.keys() - controls}")
        fields = [(name, value) for name, value in form.form_values() if name not in choices]
        fields.extend(choices.items())
        return self.request(
            "POST", urljoin(source.record["url"], form.get("action")), destination,
            fields=fields, upload=upload, source=source, timeout=timeout,
        )

    def export(self, source: Reply, role: str, destination: Path) -> Reply:
        value = HTTP_EXPORT_OPTIONS[role]
        if not source.document().xpath("//input[@name='origintype' and @value=$value]", value=value):
            raise ValueError(f"BYU does not show the {role} export in {source.path}")
        return self.submit(source, "displaydistort", destination, choices={"origintype": value})

    def asset(self, url: str, raw: Path, source: Reply) -> Reply:
        if url not in self.assets:
            bucket = sha256(url.encode()).hexdigest()[:16]
            self.assets[url] = self.request("GET", url, raw.parent / bucket / raw.name, asset=True, source=source)
        return self.assets[url]


def option_entries(source: Reply, name: str) -> list[tuple[str, str]]:
    return [(" ".join(option.text_content().split()), option.get("value"))
            for option in source.document().xpath("//select[@name=$name]/option[@value]", name=name)]


def complete_page(site: Website, source: Reply, target: Path, raw_assets: Path) -> dict:
    """Materialize an offline view from the recorded response and its real assets."""
    original = Page(source.path)
    document = source.document()
    if original.base_href:
        raise ValueError(f"Unexpected base URL in {source.path}")
    companion = target.with_name(target.stem + "_files")
    companion.mkdir(parents=True)
    assets = {}
    seen_urls = {}
    for node in document.iter():
        for attr in ("src", "href", "data", "poster"):
            reference = node.get(attr)
            if reference not in original.embedded_resources or reference.startswith("data:"):
                continue
            url = urljoin(source.record["url"], reference.strip())
            if url not in seen_urls:
                basename = Path(urlsplit(url).path).name
                if not basename or "/" in basename or "\\" in basename:
                    raise ValueError(f"Invalid BYU resource name: {url}")
                if basename.casefold() in {name.casefold() for name in assets}:
                    basename = f"{len(assets)}-{basename}"
                destination = companion / basename
                saved = site.asset(url, raw_assets / basename, source)
                shutil.copyfile(saved.path, destination)
                assets[basename] = {**saved.record, "references": []}
                seen_urls[url] = basename
            references = assets[seen_urls[url]]["references"]
            if reference not in references:
                references.append(reference)
            node.set(attr, f"./{quote(companion.name)}/{quote(seen_urls[url])}")
    accounted = {ref for asset in assets.values() for ref in asset["references"]}
    if accounted != {ref for ref in original.embedded_resources if not ref.startswith("data:")}:
        raise ValueError(f"Unlocalized embedded BYU resources in {source.path}")
    with target.open("xb") as stream:
        stream.write(html.tostring(document, encoding="utf-8", method="html"))
    saved = Page(target)
    if (saved.fields, saved.rows, saved.title) != (original.fields, original.rows, original.title):
        raise ValueError(f"Saving the complete page changed the BYU form content: {source.path}")
    resources = page_resources(target, saved)
    if {path.name: digest(path) for path in resources} != {
        name: record["sha256"] for name, record in assets.items()
    }:
        raise ValueError(f"Complete webpage resources differ from BYU responses: {target}")
    return {path.relative_to(target.parent).as_posix(): assets[path.name] for path in resources}


def restore_reply(path: Path) -> Reply:
    record = read_object(path.with_name(path.name + ".http.json"))
    if path.stat().st_size != record["bytes"] or digest(path) != record["sha256"] or record["status"] != 200:
        raise ValueError(f"Stored BYU response differs from its record: {path}")
    return Reply(path, record)


def store_reply(source: Reply, path: Path) -> Reply:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("xb") as stream:
        stream.write(source.path.read_bytes())
    write_json(path.with_name(path.name + ".http.json"), source.record)
    return restore_reply(path)


def store_form_sources(listing: Reply, run: Path, attempt: Path) -> list[dict]:
    upstream = []
    current = listing
    while "form_source_path" in current.record:
        parent = Path(current.record["form_source_path"]).resolve(strict=True)
        if not parent.is_relative_to(run.parent) or parent in {entry.path for entry in upstream}:
            raise ValueError(f"The form source chain escapes its capture session: {parent}")
        previous = restore_reply(parent)
        if previous.record["sha256"] != current.record["form_source_sha256"]:
            raise ValueError(f"BYU form source changed before capture: {parent}")
        upstream.append(previous)
        current = previous
    return [store_reply(reply, attempt / "forms" / f"{number:02d}-{reply.path.name}").evidence(run)
            for number, reply in enumerate(reversed(upstream), start=1)]


def prepare_run(parent: Path, *, method: int, query: dict, session: str, run_id: str) -> Path:
    folder = ROOT / ".capture_runs" / name_component(session)
    run = folder / name_component(run_id)
    if run.exists():
        _, saved = capture_run(run, ROOT)
        if saved["query"] != query or saved["method"] != method or Path(saved["parent"]["path"]) != parent:
            raise ValueError(f"The existing run has a different registered query: {run}")
        return run
    argument = folder / f"{run.name}-inputs.json"
    if argument.exists():
        if read_object(argument) != query:
            raise ValueError(f"The existing input registration differs: {argument}")
    else:
        write_json(argument, query)
    metadata = start(Namespace(
        parent=parent, daughter=None, method=method, track="official",
        query=argument, run_id=run.name, session=session,
    ), ROOT)
    return Path(metadata["run"])


def replay_pointer(run: Path, pointer: Path, row: str, destination: Path) -> dict:
    record = read_object(pointer)
    if record["candidate_row"] != row:
        raise ValueError(f"The recorded candidate differs from the frozen official row: {pointer}")
    saved = archive(run, local_file(run, record["receipt"]), ROOT)
    if saved["candidate_row"] != row or Path(saved["destination"]) != destination:
        raise ValueError(f"The archived candidate differs from the frozen official row: {pointer}")
    return saved


def replay_complete(run: Path, state: dict, archive_root: Path) -> None:
    frozen = read_object(run / "http-rows.json")
    rows = list(zip(frozen["rows"], frozen["destinations"], strict=True))
    pointers = [run / f"http-c{number:03d}.json" for number in range(1, len(rows) + 1)]
    if set(pointers) != set(run.glob("http-c*.json")) or state["candidate_count"] != len(rows):
        raise ValueError(f"A completed HTTP run requires one verified pointer for each frozen row: {run}")
    archives = [replay_pointer(run, pointer, row, archive_root / destination)["destination"]
                for pointer, (row, destination) in zip(pointers, rows, strict=True)]
    if archives != state["archives"]:
        raise ValueError(f"The completed HTTP run does not match the verified archive: {run}")


def continued_edge_groups(run: Path, job: dict, edge_run: Path, rows: dict) -> dict:
    """Verify and reference new Edge results already archived in this capture session."""
    edge_run, edge_job = capture_run(edge_run, ROOT)
    if (edge_run == run or edge_run.parent != run.parent or job["method"] != 1
            or any(edge_job[key] != job[key] for key in ("track", "method", "parent", "query"))):
        raise ValueError("The Edge continuation must be the same official Method 1 query in this capture session")
    index = read_object(local_file(edge_run, "候选索引.json"))
    listing = local_file(edge_run, index["source"])
    page = Page(listing)
    paired = list(zip(rows["rows"], rows["destinations"], strict=True))
    if (digest(listing) != index["sha256"] or page.source_url != index["url"] or not official_url(page.source_url)
            or page.rows != rows["rows"] or index["count"] != len(paired)
            or [(item["row"], item["formal_relative_path"]) for item in index["candidates"]] != paired):
        raise ValueError("The new BYU candidate list differs from the frozen Edge candidate list")
    groups = {}
    archive_root = ROOT / "official_output" / job["parent"]["name"] / "官网"
    for number, (row, relative) in enumerate(paired, start=1):
        name = f"receipt-c{number:03d}.json"
        verified = edge_run / (name + ".verified.json")
        if not verified.is_file():
            continue
        verified = local_file(edge_run, verified.name)
        receipt = local_file(edge_run, name)
        record = read_object(verified)
        destination = archive_root / relative
        if (Path(record["run"]) != edge_run or Path(record["receipt"]) != receipt
                or digest(receipt) != record["receipt_json_sha256"]
                or digest(local_file(edge_run, "run.json")) != record["run_json_sha256"]
                or Path(record["destination"]) != destination or record["candidate_row"] != row
                or record["source_url"] != page.source_url
                or record["result_page"] != {"path": str(listing), "sha256": index["sha256"]}):
            raise ValueError(f"The current Edge receipt differs from its live candidate: {verified}")
        if (len(record.get("transfer_receipts_sha256", {})) != 3
                or any(digest(local_file(edge_run, path)) != value
                       for path, value in record["transfer_receipts_sha256"].items())
                or any(digest(local_file(destination, path)) != value for path, value in record["sha256"].items())
                or {path.relative_to(destination).as_posix() for path in destination.rglob("*") if path.is_file()}
                != set(record["sha256"])):
            raise ValueError(f"The current Edge archive differs from its verified file set: {destination}")
        groups[number] = {"destination": str(destination), "verified_receipt": str(verified),
                          "verified_receipt_sha256": digest(verified)}
    return groups


def collect_listing(site: Website, listing: Reply, run: Path, edge_run: Path | None = None) -> dict:
    """Collect one complete live list, resuming already verified candidates."""
    run, job = capture_run(run, ROOT)
    page = Page(listing.path)
    choices = page.row_values
    if not page.rows or len(choices) != len(page.rows) or len(set(choices)) != len(choices):
        raise ValueError(f"BYU candidate rows differ from the selected controls: {listing.path}")
    if any("generate isotropy subgroups" in item.lower()
           for item in listing.document().xpath("//form//text() | //form//input/@value")):
        raise GenerationNeeded(listing.path)
    names = [candidate_path(job, page, row)[0].as_posix() for row in page.rows]
    if len({name.casefold() for name in names}) != len(names):
        raise ValueError(f"The full candidate identities collide in the archive layout: {listing.path}")
    freeze = run / "http-rows.json"
    rows = {"rows": page.rows, "destinations": names}
    continued = continued_edge_groups(run, job, edge_run, rows) if edge_run is not None else {}
    if freeze.is_file():
        if read_object(freeze) != rows:
            raise ValueError(f"The complete BYU listing changed for {run}")
    else:
        for earlier in run.glob("downloads/http-*/candidate-index.json"):
            previous = read_object(earlier)["candidates"]
            if [(item["row"], item["destination"]) for item in previous] != list(zip(page.rows, names, strict=True)):
                raise ValueError(f"The complete BYU listing differs from preserved evidence: {earlier}")
        write_json(freeze, rows)
    form_sources = store_form_sources(listing, run, run / "downloads" / f"source-{uuid4().hex[:10]}")
    attempt = run / "downloads" / f"http-{uuid4().hex[:10]}"
    listing = store_reply(listing, attempt / "official-candidates.raw.html")
    views = complete_page(site, listing, attempt / "official-candidates.html", attempt / "assets")
    write_json(attempt / "candidate-index.json", {
        "source": listing.evidence(run), "complete_view": "official-candidates.html",
        "resources": views, "candidate_count": len(names),
        "candidates": [{"row": row, "destination": name} for row, name in zip(page.rows, names, strict=True)],
    })
    if continued:
        write_json(attempt / "continued-edge-groups.json", {str(number): group for number, group in continued.items()})
    accepted = []
    pending = []
    archive_root = ROOT / "official_output" / job["parent"]["name"] / "官网"
    for number, (row, order) in enumerate(zip(page.rows, choices, strict=True), start=1):
        pointer = run / f"http-c{number:03d}.json"
        if number in continued:
            if pointer.exists():
                raise ValueError(f"The same candidate has both HTTP and Edge proofs: {run.name}/{number}")
            accepted.append(continued[number]["destination"])
            continue
        if pointer.is_file():
            saved = replay_pointer(run, pointer, row, archive_root / names[number - 1])
        else:
            blocked = [path for path in run.glob(f"downloads/http-*/c{number:03d}/*.http.json")
                       if read_object(path)["status"] == 403]
            if blocked:
                pending.append({"number": number, "row": row, "status": 403, "evidence": [str(p) for p in blocked]})
                break
            try:
                saved = collect_candidate(site, run, job, listing, form_sources, row, order, attempt, number)
            except OfficialResponseError as error:
                if error.status != 403:
                    raise
                pending.append({"number": number, "row": row, "status": error.status, "evidence": str(error.path)})
                print(f"{run.name} {number}/{len(names)} 官网拒绝导出，已保留响应", flush=True)
                break
            write_json(pointer, {"candidate_row": row,
                                 "receipt": Path(saved["receipt"]).relative_to(run).as_posix()})
        accepted.append(saved["destination"])
        print(f"{run.name} {number}/{len(names)} 已归档", flush=True)
    result = {
        "state": "access_denied" if pending else "complete", "source": listing.evidence(run),
        "candidate_count": len(names), "archives": accepted, "pending": pending,
    }
    if continued:
        result["continued_edge_count"] = len(continued)
    write_json(attempt / ("partial.json" if pending else "complete.json"), result)
    return result


def collect_candidate(site: Website, run: Path, job: dict, listing: Reply, form_sources: list[dict],
                      row: str, order: str, attempt: Path, number: int) -> dict:
    slot = attempt / f"c{number:03d}"
    distortion = site.submit(listing, "distort", slot / "distortion.html", choices={"orderparam": order})
    replies = {}
    for role in RESULT_FILES:
        name = "details.raw.html" if role == "details" else RESULT_FILES[role]
        replies[role] = site.export(distortion, role, slot / name)
    details_file = slot / DETAILS_NAME
    resources = complete_page(site, replies["details"], details_file, attempt / "assets")
    proof = slot / "http-evidence.json"
    write_json(proof, {
        "schema": 2, "parent_sha256": job["parent"]["sha256"], "form_sources": form_sources,
        "responses": {role: response.evidence(run) for role, response in {
            "listing": listing, "distortion": distortion, **replies,
        }.items()},
        "details_assets": resources,
    })
    files = {role: (details_file if role == "details" else reply.path).relative_to(run).as_posix()
             for role, reply in replies.items()}
    receipt = slot / "receipt.json"
    write_json(receipt, {
        "source_url": listing.record["url"], "uploaded_parent": job["parent"]["name"],
        "candidate_row": row, "result_page": listing.path.relative_to(run).as_posix(),
        "files": files, "official_http": proof.relative_to(run).as_posix(),
    })
    return archive(run, receipt, ROOT)


def status_file(path: Path, report: dict) -> None:
    with TemporaryDirectory(prefix=".http-status-", dir=path.parent) as stage:
        pending = Path(stage) / path.name
        write_json(pending, report)
        pending.replace(path)


def upload_parent(site: Website, parent: Path, expected: str, raw: Path) -> Reply:
    if digest(parent) != expected:
        raise ValueError(f"Original mother CIF changed: {parent}")
    home = site.request("GET", OFFICIAL, raw / "home.html")
    bridge = site.submit(home, "uploadparentcif", raw / "upload.html", upload=parent)
    search = site.submit(bridge, "uploadparentcif", raw / "search.html")
    page = Page(search.path)
    if page.title.lower() != "isodistort: search":
        raise ValueError(f"BYU did not return the mother structure search page: {search.path}")
    lattice = {value.strip() for value in page.fields["lattparam"]}
    if len(lattice) != 1:
        raise ValueError("Search page contains conflicting mother lattices")
    lattice = lattice.pop()
    page.fields["lattparam"] = [lattice]
    original = cif_input(parent, ROOT)
    check_parent_cell(page, "# Lattice parameters: " + lattice, original)
    check_http_parent_sites(page, original)
    distortions = [
        control for control in search.document().xpath("//input[@name]")
        if control.get("type", "").casefold() == "checkbox" and (
            control.get("name") == "includestrain" or (
                control.get("name").startswith("includedisplacive")
                and control.get("name").removeprefix("includedisplacive").isdecimal()
            )
        )
    ]
    if len(distortions) < 2 or any("checked" not in item.attrib for item in distortions):
        raise ValueError(f"BYU does not show the registered strain and all-site displacement defaults: {search.path}")
    return search


def method2_choices(query: dict, option: str) -> dict:
    parameters = query["parameters"]
    return {
        "kvec1": option, "kparam11": parameters.get("a", ""), "kparam21": parameters.get("b", ""),
        "kparam31": parameters.get("g", ""), "nmodstar1": str(query["nmod"]), "irrepcount": "1",
    }


def run_ir(site: Website, irs: Reply, raw: Path, parent: Path, query: dict, selected: tuple[str, str],
           session: str, prefix: str) -> dict:
    label, value = selected
    ir = label.split(",", 1)[0].strip()
    registered = {key: query[key] for key in ("k_folder", "k_point", "parameters", "nmod")}
    registered["ir"] = ir
    run = prepare_run(parent, method=2, query=registered, session=session, run_id=f"{prefix}-{query['label']}-{ir}")
    completed = sorted(run.glob("downloads/http-*/complete.json"))
    if completed:
        state = read_object(completed[-1])
        replay_complete(run, state, ROOT / "official_output" / parent.name / "官网")
        print(f"{run.name} 已有 {state['candidate_count']} 个核对过的候选", flush=True)
        return state
    listing = site.submit(irs, "irrep", raw / f"{name_component(ir)}-opds.html",
                          choices={"irrep1": value, "irrepopd1": ""})
    return collect_listing(site, listing, run)


def collect_mother(scope_path: Path, mother_name: str, skip_labels: set[str], selected_labels: set[str],
                   request_interval: float = DEFAULT_REQUEST_INTERVAL, edge_run: Path | None = None) -> dict:
    session = scope_path.parent.name
    if scope_path.parent.parent != ROOT / ".capture_runs":
        raise ValueError("Use a registered scope under .capture_runs/<session>")
    require_legacy_method2_owner(scope_path.parent)
    scope = read_object(scope_path)
    mother, = [item for item in scope["collection_order"] if Path(item["parent"]).name == mother_name]
    known = {item["label"] for item in mother["method2"]}
    unknown = (skip_labels | selected_labels) - known
    if unknown or skip_labels & selected_labels:
        raise ValueError(f"Unknown or conflicting k selections: {sorted(unknown | (skip_labels & selected_labels))}")
    planned = {item["label"] for item in mother["method2"] if item["state"] != "previously_complete"}
    if selected_labels and not selected_labels <= planned:
        raise ValueError("The selected k point already has an independent completed scope")
    if edge_run is not None and (selected_labels or mother["method1"] == "outside_this_batch"):
        raise ValueError("An Edge continuation requires a Method 1 query")
    parent = local_file(ROOT, mother["parent"])
    prefix = "http-" + re.sub(r"[^A-Za-z0-9]+", "", parent.stem.split()[0]).lower()
    raw = scope_path.parent / f"{prefix}-source-{uuid4().hex[:10]}"
    report_path = scope_path.parent / f"{prefix}-status.json"
    site = Website(request_interval)
    report = {"parent": mother["parent"], "state": "running", "method2": {}, "source": str(raw),
              "request_interval_seconds": request_interval}
    status_file(report_path, report)
    try:
        search = upload_parent(site, parent, mother["sha256"], raw)
        if mother["method1"] != "outside_this_batch" and not selected_labels:
            listing = site.submit(search, "isosubgroup", raw / "method1-opds.html")
            run = prepare_run(parent, method=1, query={}, session=session, run_id=f"{prefix}-method1")
            report["method1"] = collect_listing(site, listing, run, edge_run)
            status_file(report_path, report)
            if report["method1"]["state"] == "access_denied":
                report["state"] = "access_denied"
                return report
        menu = dict(option_entries(search, "kvec1"))
        if set(menu) != {item["k_point"] for item in mother["method2"]}:
            raise ValueError(f"The live k menu differs from the registered menu: {search.path}")
        for query in mother["method2"]:
            label = query["label"]
            if label in skip_labels or query["state"] == "previously_complete":
                report["method2"][label] = {"state": "excluded_from_this_http_run"}
                continue
            if selected_labels and label not in selected_labels:
                continue
            point = raw / name_component(query["k_folder"])
            result = {"query": query, "state": "running", "irreps": {}}
            report["method2"][label] = result
            try:
                irs = site.submit(search, "kvector", point / "irreps.html",
                                  choices=method2_choices(query, menu[query["k_point"]]))
                entries = option_entries(irs, "irrep1")
                if not entries:
                    raise ValueError(f"No live IR menu for the registered point: {irs.path}")
                result["ir_list"] = str(irs.path)
                result["ir_options"] = [entry[0] for entry in entries]
                for entry in entries:
                    try:
                        result["irreps"][entry[0]] = run_ir(
                            site, irs, point, parent, query, entry, session, prefix,
                        )
                    except GenerationNeeded as error:
                        result["irreps"][entry[0]] = {
                            "state": "edge_generation_pending", "discovery_page": str(error.path),
                        }
                        print(f"{query['label']} {entry[0]} 等待通过 Edge 生成完整 OPD 清单", flush=True)
                    except (OSError, ValueError) as error:
                        if isinstance(error, requests.RequestException) or (
                            isinstance(error, OfficialResponseError) and error.status in (403, 429)
                        ):
                            raise
                        result["irreps"][entry[0]] = {"state": "pending", "error": str(error)}
                        print(f"{query['label']} {entry[0]} 待复核：{error}", flush=True)
                    status_file(report_path, report)
                    if result["irreps"][entry[0]]["state"] == "access_denied":
                        result["state"] = "access_denied"
                        report["state"] = "access_denied"
                        return report
                result["state"] = "complete" if all(
                    entry["state"] == "complete" for entry in result["irreps"].values()
                ) else "partial"
            except (OSError, ValueError) as error:
                if isinstance(error, requests.RequestException) or (
                    isinstance(error, OfficialResponseError) and error.status in (403, 429)
                ):
                    raise
                result.update(state="pending", error=str(error))
                print(f"{query['label']} 待复核：{error}", flush=True)
            status_file(report_path, report)
        report["state"] = "finished" if all(
            entry["state"] in {"complete", "excluded_from_this_http_run"} for entry in report["method2"].values()
        ) and report.get("method1", {}).get("state", "complete") == "complete" else "partial"
    except (OSError, ValueError, requests.RequestException) as error:
        report.update(state="stopped", error=str(error))
        raise
    finally:
        site.close()
        status_file(report_path, report)
    return report


def main() -> int:
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--scope", required=True, type=Path)
    parser.add_argument("--mother", required=True, help="Original CIF filename from the registered scope")
    parser.add_argument("--skip-k", action="append", default=[], help="A point owned by an independent recorded batch")
    parser.add_argument("--only-k", action="append", default=[], help="Limit this invocation to chosen Method 2 points")
    parser.add_argument("--request-interval", type=float, default=DEFAULT_REQUEST_INTERVAL,
                        help="Minimum seconds between requests to the official site")
    parser.add_argument("--continue-edge-method1", type=Path,
                        help="Reference already verified new Method 1 Edge results from this capture session")
    args = parser.parse_args()
    scope = args.scope.resolve(strict=True)
    if scope.parent.parent != ROOT / ".capture_runs":
        parser.error("Use a registered scope under .capture_runs/<session>")
    with batch_lock(scope.parent):
        report = collect_mother(scope, args.mother, set(args.skip_k),
                                set(args.only_k), args.request_interval, args.continue_edge_method1)
    print(f"{report['parent']} · {report['state']}", flush=True)
    return 0 if report["state"] == "finished" else 2


if __name__ == "__main__":
    raise SystemExit(main())
