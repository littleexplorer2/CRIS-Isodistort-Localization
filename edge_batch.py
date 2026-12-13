"""Receive an explicitly bounded Edge batch from browser confirmations."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
from html import escape
from http.server import BaseHTTPRequestHandler, HTTPServer
import json
from pathlib import Path
import re
from secrets import token_urlsafe
from tempfile import TemporaryDirectory
from time import perf_counter
from urllib.parse import parse_qs

from capture import (
    ROOT, DETAILS_NAME, RESULT_FILES, Page, archive, browser_action_time, browser_download_is_new,
    candidate_path, capture_run, download_inbox,
    check_transfer_receipt, digest, legacy_run_lock, local_file, name_component, official_url, page_resources,
    read_object, receive, write_json,
)


DOWNLOADS = ("cif", "isoviz", "topas")


class EdgeBatch:
    def __init__(self, args: argparse.Namespace, root: Path):
        self.root = root
        self.run, self.job = capture_run(args.run, root)
        if self.job["method"] not in (1, 2, 3):
            raise ValueError("本入口用于有候选索引的三维采集运行")
        index = read_object(local_file(self.run, "候选索引.json"))
        self.listing = local_file(self.run, index["source"])
        self.list_hash = digest(self.listing)
        self.list_page = Page(self.listing)
        if (self.list_hash != index["sha256"] or self.list_page.source_url != index["url"]
                or not official_url(index["url"]) or index["count"] != len(self.list_page.rows)
                or [item["row"] for item in index["candidates"]] != self.list_page.rows):
            raise ValueError("候选索引与冻结的 Edge 官网清单不一致")
        if not 1 <= args.first <= args.last <= len(self.list_page.rows):
            raise ValueError("批次必须明确指定清单内的首尾候选")
        self.first = args.first
        self.last = args.last
        self.number = args.first
        self.browser_file_receipts = getattr(args, "browser_file_receipts", False)
        self._inbox = download_inbox(args.inbox, root) if args.inbox is not None else None
        self.recovery = self.load_checkpoint(args.checkpoint, index) if args.checkpoint else None
        self.events = self.run / f"edge-batch-{args.first:03d}-{args.last:03d}.jsonl"
        if self.events.resolve() != self.events:
            raise ValueError("批次日志必须留在本实验运行内")
        self.advance_verified()

    @property
    def inbox(self):
        return self.slot if self._inbox is None else self._inbox

    def load_checkpoint(self, basename: str, index: dict) -> dict | None:
        record = read_object(local_file(self.run.parent, name_component(basename)))
        method = record["method1"]
        resume = method["resume"]
        if (self.job["method"] != 1 or record["state"] != "paused" or method["list_sha256"] != self.list_hash
                or method["listed_candidates"] != index["count"] or resume["row_number"] != self.first
                or resume["row"] != self.row or (self.run.parent / resume["slot"]) != self.slot):
            raise ValueError("断点的候选或实验槽与本次批次不一致")
        pending = resume.get("pending_topas")
        if pending is not None and Path(pending["source_path"]) != self.inbox / pending["name"]:
            raise ValueError("断点下载不在已登记的 Edge 下载目录")
        return pending

    @property
    def done(self) -> bool:
        return self.number > self.last

    @property
    def row(self) -> str:
        return self.list_page.rows[self.number - 1]

    @property
    def slot(self) -> Path:
        return self.run / "downloads" / f"c{self.number:03d}-attempt-01"

    @property
    def receipt(self) -> Path:
        return self.run / f"receipt-c{self.number:03d}.json"

    def advance_verified(self) -> None:
        while not self.done and self.receipt.with_suffix(".json.verified.json").is_file():
            self.verify_listing()
            self.require_received()
            self.check_existing_receipt(self.expected_receipt())
            archive(self.run, self.receipt, self.root)
            self.number += 1
        if not self.done:
            if self.slot.resolve() != self.slot:
                raise ValueError("下载槽必须留在本运行内")
            self.slot.mkdir(exist_ok=True)

    def verify_listing(self) -> None:
        if digest(self.listing) != self.list_hash:
            raise ValueError("冻结的官网清单已变化")
        candidate_path(self.job, self.list_page, self.row)

    def received_roles(self) -> set[str]:
        received = set()
        for role in DOWNLOADS:
            path = self.slot / RESULT_FILES[role]
            if path.exists():
                path = local_file(self.slot, path.name)
                fingerprint = digest(path)
                receipt = check_transfer_receipt(self.run, path, fingerprint, self.job["track"])
                if receipt is None and self.inbox == self.slot:
                    continue  # Manual Save As, awaiting the browser confirmation.
                if receipt is None:
                    raise ValueError(f"{role} 已存在，缺少对应移交收据")
                if self.recovery is not None and self.number == self.first and role == "topas":
                    download = read_object(receipt)
                    if (fingerprint != self.recovery["sha256"] or download["source"] != self.recovery["source_path"]
                            or datetime.fromisoformat(download["after"])
                            != datetime.fromisoformat(self.recovery["pre_click_utc"])):
                        raise ValueError("已移交的 TOPAS 与暂停断点中的原下载不符")
                    if not self.recovery_confirmed(download):
                        raise ValueError("已移交的断点 TOPAS 缺少 Edge 完成确认")
                received.add(role)
        return received

    def recovery_confirmed(self, download: dict) -> bool:
        edge_id = download.get("edge_id")
        if (type(edge_id) is int and edge_id > 0) or "browser_file" in download:
            return True
        if not self.events.is_file():
            return False
        after = datetime.fromisoformat(download["after"])
        with self.events.open(encoding="utf-8") as handle:
            for line in handle:
                if not line.endswith("\n"):
                    break
                event = json.loads(line)
                if (event["event"] == "received" and event["candidate"] == self.first
                        and event.get("role") == "topas" and type(event.get("edge_id")) is int
                        and event["edge_id"] > 0 and datetime.fromisoformat(event["after"]) == after):
                    return True
        return False

    def require_received(self) -> None:
        received = self.received_roles()
        missing = [role for role in DOWNLOADS if role not in received]
        if missing:
            raise ValueError(f"还未移交 {', '.join(missing)}")

    def log(self, event: str, candidate: int, **facts) -> None:
        timestamp = datetime.now(timezone.utc).isoformat(timespec="milliseconds")
        with self.events.open("a", encoding="utf-8") as handle:
            handle.write(json.dumps(dict(event=event, candidate=candidate, at=timestamp, **facts),
                                    ensure_ascii=False) + "\n")

    def confirmation_evidence(self, confirmation: dict) -> dict:
        edge_id = confirmation.get("edge_id")
        browser = confirmation.get("browser")
        if not self.browser_file_receipts:
            if type(edge_id) is int and edge_id > 0 and browser is None:
                return {"edge_id": edge_id}
            raise ValueError("请登记 Edge 已完成下载的条目 ID")
        if not isinstance(browser, dict):
            raise ValueError("本批次须登记实际官网操作和保存文件证据")
        if browser.get("source_url") != self.list_page.source_url:
            raise ValueError("请登记实际官网导出标签及来源 URL")
        evidence = {"tab_id": browser.get("tab_id"), "source_url": browser["source_url"],
                    "after": confirmation.get("after")}
        browser_action_time(evidence)
        event_path = browser.get("download_event_path")
        if edge_id is not None:
            if (confirmation["kind"] != "download" or type(edge_id) is not int or edge_id < 1
                    or event_path is not None or browser.get("download_completed") is not True
                    or not isinstance(confirmation.get("name"), str)):
                raise ValueError("已完成的 Edge 下载条目须登记实际 ID、文件名和官网标签")
            return {"edge_id": edge_id, "visible_edge_download": {**evidence, "download_completed": True}}
        if event_path is not None:
            if confirmation["kind"] != "download" or not isinstance(event_path, str):
                raise ValueError("浏览器下载事件仅用于原始导出")
            source = Path(event_path)
            if source.parent != self.inbox:
                raise ValueError("浏览器事件的文件须在已登记的下载目录")
            evidence["download_event_path"] = str(source)
        return {"browser_file": evidence}

    def confirm(self, confirmation: dict) -> str:
        if (not isinstance(confirmation, dict) or self.done or type(confirmation.get("candidate")) is not int
                or confirmation["candidate"] != self.number):
            raise ValueError("确认必须对应当前候选")
        if confirmation.get("kind") not in ("download", "details"):
            raise ValueError("请确认原始下载或完整详情网页")
        evidence = self.confirmation_evidence(confirmation)
        self.verify_listing()
        candidate = self.number
        started = perf_counter()
        if confirmation["kind"] == "download":
            role = self.receive_download(confirmation, evidence)
            self.log("received", candidate, role=role, after=confirmation["after"], **evidence,
                     milliseconds=round((perf_counter() - started) * 1000))
            return f"第 {candidate} 项 {role} 已移交"
        self.finish_candidate(confirmation, evidence)
        self.log("archived", candidate, **evidence,
                 milliseconds=round((perf_counter() - started) * 1000))
        self.number += 1
        self.advance_verified()
        message = f"第 {candidate} 项已归档"
        return f"{message}，批次完成" if self.done else message

    def receive_download(self, confirmation: dict, evidence: dict) -> str:
        role = confirmation.get("role")
        if role not in DOWNLOADS:
            raise ValueError("下载类型只包括 CIF、IsoVIZ 和 TOPAS")
        canonical = RESULT_FILES[role]
        stem, suffix = Path(canonical).stem, Path(canonical).suffix
        pattern = re.compile(re.escape(stem) + r"(?: \(\d+\))?" + re.escape(suffix), re.I)
        after = confirmation.get("after")
        if not isinstance(after, str) or datetime.fromisoformat(after).utcoffset() is None:
            raise ValueError("请使用带时区的实际提交前时间")
        if role in self.received_roles():
            raise ValueError("该文件已有成功移交记录")
        name = confirmation.get("name")
        browser = evidence.get("browser_file")
        if browser:
            clicked = datetime.fromisoformat(after)
            event_path = browser.get("download_event_path")
            event_source = Path(event_path) if event_path else None
            fresh = [item.name for item in self.inbox.glob(f"{stem}*{suffix}")
                     if pattern.fullmatch(item.name) and item.is_file()
                     and browser_download_is_new(item.stat(), clicked, has_download_event=item == event_source)]
            if len(fresh) != 1:
                raise ValueError("已登记下载目录尚未出现唯一完成的本项导出")
            if event_source and event_source != self.inbox / fresh[0]:
                raise ValueError("浏览器下载事件的实际文件名不符")
            if name is not None and name_component(name).casefold() != fresh[0].casefold():
                raise ValueError("登记的文件名与本次新增的实际导出不符")
            name = fresh[0]
        basename = name_component(name)
        if pattern.fullmatch(basename) is None:
            raise ValueError("Edge 文件名与待移交结果类型不一致")
        expected_hash = None
        if self.recovery is not None and self.number == self.first and role == "topas":
            expected = self.recovery
            if (basename != expected["name"] or datetime.fromisoformat(after)
                    != datetime.fromisoformat(expected["pre_click_utc"])):
                raise ValueError("恢复的 TOPAS 须使用断点记录里的原文件名和原提交时间")
            expected_hash = expected["sha256"]
        receive(argparse.Namespace(run=self.run, inbox=self.inbox, slot=self.slot.name,
                                   browser_name=basename, save_as=canonical, after=after,
                                   expected_sha256=expected_hash, **evidence), self.root)
        return role

    def finish_candidate(self, confirmation: dict, evidence: dict) -> None:
        if not isinstance(confirmation.get("row"), str) or " ".join(confirmation["row"].split()) != self.row:
            raise ValueError("浏览器核对的候选行与冻结清单不一致")
        self.require_received()
        details = local_file(self.slot, DETAILS_NAME)
        browser = evidence.get("browser_file")
        if browser and not (datetime.fromisoformat(browser["after"]).timestamp()
                            <= details.stat().st_mtime <= datetime.now(timezone.utc).timestamp()):
            raise ValueError("详情网页早于本次另存或晚于本次确认")
        page = Page(details)
        if page.source_url != self.list_page.source_url:
            raise ValueError("详情网页需要实际 Edge 官网来源")
        if self.job["track"] == "official" and self.job["method"] in (1, 2):
            page_resources(details, page, require_details_end=True)
        receipt = self.expected_receipt()
        details_evidence = {f"details_{key}": value for key, value in evidence.items()}
        if self.receipt.exists():
            saved = self.check_existing_receipt(receipt)
            if any(saved.get(key) != value for key, value in details_evidence.items()):
                if browser:
                    raise ValueError("重试须沿用已登记的详情另存证据")
                raise ValueError("重试须使用已登记的详情网页 Edge 条目 ID")
        else:
            with TemporaryDirectory(prefix=".edge-batch-", dir=self.run) as temporary:
                pending = Path(temporary) / "receipt.json"
                write_json(pending, {**receipt, **details_evidence})
                pending.rename(self.receipt)
        archive(self.run, self.receipt, self.root)

    def expected_receipt(self) -> dict:
        return {
            "source_url": self.list_page.source_url,
            "uploaded_parent": self.job["parent"]["name"],
            "candidate_row": self.row,
            "result_page": self.listing.relative_to(self.run).as_posix(),
            "files": {role: (self.slot / filename).relative_to(self.run).as_posix()
                      for role, filename in RESULT_FILES.items()},
        }

    def check_existing_receipt(self, expected: dict) -> dict:
        saved = read_object(local_file(self.run, self.receipt.name))
        if any(saved.get(key) != value for key, value in expected.items()):
            raise ValueError("已有归档收据与当前候选或实验槽不一致")
        return saved


def confirmation_page(batch: EdgeBatch, status: str) -> bytes:
    body = f'<p role="status" id="status">{escape(status)}</p>'
    if not batch.done:
        received = batch.received_roles()
        roles = "　".join(f"{role} {'已移交' if role in received else '待确认'}" for role in DOWNLOADS)
        body += (
            f"<p>浏览器直接另存至 <code>{escape(str(batch.inbox))}</code>，使用导出的原文件名。</p>"
            f"<h2>第 {batch.number} 项</h2><p>{escape(batch.row)}</p><p>{roles}</p>"
            f"<p>完整模式详情保存到 <code>{escape(str(batch.slot / DETAILS_NAME))}</code></p>"
            '<form method="post"><label for="evidence">Edge 完成确认（JSON）</label>'
            '<textarea name="evidence" id="evidence" rows="5" required></textarea>'
            '<button type="submit">提交确认</button></form>'
        )
    return (
        '<!doctype html><html lang="zh-Hans"><meta charset="utf-8">'
        '<meta name="viewport" content="width=device-width, initial-scale=1">'
        '<title>ISODISTORT 批次收件</title><style>'
        'body{font:16px/1.55 system-ui;margin:32px auto;padding:0 16px;max-width:760px;color:#161c24}'
        'code{overflow-wrap:anywhere} label,textarea{display:block} textarea{box-sizing:border-box;width:100%;'
        'margin:8px 0 12px;font:inherit} button{font:inherit}'
        '</style><main><h1>ISODISTORT 批次收件</h1>' + body + '</main></html>'
    ).encode("utf-8")


def serve(batch: EdgeBatch) -> None:
    route = "/" + token_urlsafe(24)
    if batch.done:
        print("批次已完成")
        return

    class Handler(BaseHTTPRequestHandler):
        def is_confirmation_route(self):
            return self.path == route and self.headers.get("Host") == host

        def reply(self, code, status):
            try:
                content = confirmation_page(batch, status)
            except (OSError, ValueError) as error:
                content = escape(f"当前候选暂停：{error}").encode("utf-8")
                code = 409
            self.send_response(code)
            self.send_header("Content-Type", "text/html; charset=utf-8")
            self.send_header("Cache-Control", "no-store")
            self.send_header("Content-Security-Policy", "default-src 'none'; style-src 'unsafe-inline'; "
                             "form-action 'self'; frame-ancestors 'none'; base-uri 'none'")
            self.send_header("Referrer-Policy", "same-origin")
            self.send_header("Content-Length", str(len(content)))
            self.end_headers()
            self.wfile.write(content)

        def do_GET(self):
            if self.is_confirmation_route():
                self.reply(200, "等待 Edge 完成确认")
            else:
                self.send_error(404)

        def do_POST(self):
            if not self.is_confirmation_route():
                self.send_error(404)
                return
            origin = self.headers.get("Origin")
            if origin != f"http://{host}":
                state = "absent" if origin is None else "opaque" if origin == "null" else "different"
                batch.log("rejected_origin", batch.number, origin=state)
                print(f"异常 c{batch.number:03d} Edge 确认来源 {state}", flush=True)
                self.reply(403, "提交需来自当前本机确认页")
                return
            candidate = batch.number
            try:
                if self.headers.get_content_type() != "application/x-www-form-urlencoded":
                    raise ValueError("请使用当前 Edge 确认表单")
                size = int(self.headers.get("Content-Length", 0))
                if not 1 <= size <= 8192:
                    raise ValueError("确认表单长度无效")
                fields = parse_qs(self.rfile.read(size).decode("utf-8"), strict_parsing=True)
                confirmation, = fields["evidence"]
                status = batch.confirm(json.loads(confirmation))
            except (KeyError, OSError, TypeError, ValueError, ZeroDivisionError) as error:
                batch.log("error", candidate, message=str(error))
                print(f"异常 c{candidate:03d} {error}", flush=True)
                self.reply(409, f"第 {candidate} 项暂停。{error}")
            else:
                self.reply(200, status)

        def log_message(self, *args):
            pass

    with HTTPServer(("127.0.0.1", 0), Handler) as server:
        host = f"127.0.0.1:{server.server_port}"
        print(f"http://{host}{route}", flush=True)
        print(f"候选 {batch.number}–{batch.last}。事件记录 {batch.events}", flush=True)
        batch.log("started", batch.number, last=batch.last)
        while not batch.done:
            server.handle_request()
        print(f"批次 {batch.first}–{batch.last} 已完成", flush=True)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", required=True, type=Path)
    parser.add_argument("--first", required=True, type=int)
    parser.add_argument("--last", required=True, type=int)
    parser.add_argument("--inbox", type=Path, help="仅允许项目内收件目录，默认直接另存到候选槽")
    parser.add_argument("--checkpoint", help="同一实验会话下的暂停断点文件名")
    parser.add_argument("--browser-file-receipts", action="store_true",
                        help="同时接收实际官网操作和新保存文件的联合证据")
    try:
        args = parser.parse_args()
        run, job = capture_run(args.run, ROOT)
        with legacy_run_lock(run, job):
            serve(EdgeBatch(args, ROOT))
    except KeyboardInterrupt:
        print("批次已暂停", flush=True)
        return 130
    except (KeyError, OSError, TypeError, ValueError) as error:
        parser.exit(2, f"实验批次暂停 {error}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
